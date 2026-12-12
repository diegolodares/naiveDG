#ifndef _NAIVEDG_BASIC_MESH_H_
#define _NAIVEDG_BASIC_MESH_H_
#pragma once


#include "calling_helpers.h"
#include "ode.h"


//
// Defines the Basic_mesh base class, which represents the time-dependent ODE that arises after the
// spatial discretization of an hyperbolic PDE in 3 space dimensions. Will serve as the base class
// for our meshes. Its operator() describes the order in which we evaluate the PDE-related equations
// at each timestep, it is the "simulation script". If we use MPI, Basic_mesh would represent a single
// mesh partition.
//
// NOTE: the following #includes are not strictly needed in this file, but I'll make "basic_mesh.h" provide
//       them to ensure that they are correctly #included in our codes:
//

#include "threed/elements.h"
#include "threed/faces.h"
#include "threed/externals.h"
#ifdef _MPI
#include "threed/mpi_mesh_components.h"
#endif
#include "threed/riemann_solvers.h"


namespace naiveDG
{
    template<class Element,
             class ElementHolder = Element>
    class Basic_mesh : public ODE<typename Element::state_type>
    {
        //
        // Represents the time-dependent ODE that arises after the spatial
        // discretization of a PDE (in 3d). If you want to mix different kinds
        // of elements in the same mesh, set
        // ElementHolder = std::unique_ptr<Element>, with Element being a
        // common base class of all of them. Remember that all Elements
        // should share the same state representation.
        //

    public:

        using base_type = ODE<typename Element::state_type>;
        using typename base_type::state_type;
        using typename base_type::state_vector_type;

        using element_type = Element;
        using element_interface_type = typename element_type::interface_type;
        using element_holder_type = ElementHolder;
        using external_type = External_interface<element_interface_type>;
        using external_interface_type = external_type;
        using face_type = Mesh_component;
        using face_interface_type = typename element_type::face_interface_type;
        using gradient_type = typename element_interface_type::gradient_type;


        // static coherence checks
        static_assert(std::is_same<element_holder_type, element_type>::value || std::is_same<element_holder_type, std::unique_ptr<element_type>>::value,
            "naiveDG::Basic_mesh: template parameter 'ElementHolder' can only be be equal to 'Element' (used for meshes that only make use of one type "
            "of element) or to std::unique_ptr<Element> (used for meshes that employ more than one type of element).");


        // ODE impl
        const state_vector_type& states() const override { return _states; }

        const state_vector_type& operator()(scalar t) override;

        state_vector_type&& pull_states() override { return std::move(_states); }
        void push_states(state_vector_type &&x, scalar) override { _states = std::forward<state_vector_type>(x); }

        void initialize(scalar t) override;


        // calculate & query current (global) residuals
        void update_residuals(bool reset_normalized_residuals = false);
        const state_type& residual() const { return _residual; }
        const scalar& scalar_residual() const { return _scalar_residual; }
        const state_type& normalized_residual() const { return _normalized_residual; }
        const scalar& normalized_scalar_residual() const { return _normalized_scalar_residual; }


        // query (partition) characteristics
        std::size_t num_states() const;
        std::size_t num_elements() const;
        std::size_t num_faces() const;
        std::size_t num_externals() const { return externals.size(); }


        // query the maximum sample time of the system, for fixed cfl numbers (returns [dt_advection, dt_diffusion])
        std::pair<scalar, scalar> max_sample_time(scalar cfl_advection, scalar cfl_diffusion) const;


        // query L2 error (when an analytical solution is known, the elements can provide it,
        // see class Manufactured_element)
        state_type L2_error(scalar t) const;


    protected:

        Basic_mesh() = default;


        // component containers
        std::vector<element_holder_type> elements;  // elements that don't send info through an MPI_border
        std::vector<std::unique_ptr<face_type>> faces;
        std::vector<std::unique_ptr<external_type>> externals;
#ifdef _MPI
        std::vector<element_holder_type> sender_elements; // elements that send info through an MPI_border

        using MPI_border_type = MPI_border<element_interface_type>;
        std::vector<MPI_border_type> borders; // each one holds a container of MPI_faces and is in charge of running them.

        template<class RiemannSolver>
        using MPI_face_type_T = MPI_face<MPI_border_type, RiemannSolver>; // helper template to be used by child meshes

#endif

        // general chunks for time integration
        state_vector_type _states;
        state_vector_type _statedots;

        // general chunk for gradients
        std::vector<gradient_type> _gradients;

        // residual & normalized residuals (global)
        state_type _residual{ 0. };                // = maxabsval(_statedots), per statevar
        scalar _scalar_residual{ 0. };             // = maxabsval(_statedots), seeing _statedots as a chunk of scalars
        state_type _normalized_residual{ 1. };     // = max(norm2(_statedots) / norm2(_statedots_0), maxabs(_statedots) / maxabs(_statedots_0)), per statevar
        scalar _normalized_scalar_residual{ 1. };  // = max(norm2(_statedots) / norm2(_statedots_0), maxabs(_statedots) / maxabs(_statedots_0)), seeing _statedots as a chunk of scalars
        //scalar _residual_norm2RMS;                // if we wanted to calculate the residual as RMS(statedots),
                                                    // RMS(x) = norm(x) * norm2RMS, where norm2RMS = 1. / sqrt(size(x))

        // omp signed indices (do not use for anything else!)
        int _num_states;
        int _num_nonsender_elements;
        int _num_nonMPI_faces;
        int _num_externals;
#ifdef _MPI
        int _num_sender_elements;
#endif


        // helper functions for reductions accross elements (we pass an int for omp loops)
        std::pair<scalar, scalar> max_sample_time_impl(scalar cfl_advection,
                                                       scalar cfl_diffusion,
                                                       const std::vector<element_holder_type> &elements_container,
                                                       int size_of_container) const;

        state_type L2_errorsqr_impl(scalar t,
                                    const std::vector<element_holder_type> &elements_container,
                                    int size_of_container) const;


        // helper functions for construction
        template<typename ElementType, typename... ElementArgs,
                 typename EH = ElementHolder,
                 typename std::enable_if_t<std::is_same<EH, Element>::value>* = nullptr>
        ElementType& emplace_element(bool is_sender, ElementArgs&&... element_args);

        template<typename ElementChildType, typename... ElementArgs,
                 typename EH = ElementHolder,
                 typename std::enable_if_t<std::is_same<EH, std::unique_ptr<Element>>::value &&
                                           std::is_base_of<Element, ElementChildType>::value>* = nullptr>
        ElementChildType& emplace_element(bool is_sender, ElementArgs&&... element_args);


    };


    //
    // Basic_mesh impl
    //

    template<class Element,
             class ElementHolder>
    void Basic_mesh<Element, ElementHolder>::initialize(scalar t)
    {
        (void)t;

        // signed indices for omp loops
        _num_states = static_cast<int>(num_states());
        _num_nonsender_elements = static_cast<int>(elements.size());
#ifdef _MPI
        _num_sender_elements = static_cast<int>(sender_elements.size());
#endif
        _num_nonMPI_faces = static_cast<int>(faces.size());
        _num_externals = static_cast<int>(externals.size());


//#ifdef _MPI
//        // reduce num_states across all of the partitions
//        int global_num_states;
//        MPI_Allreduce(&_num_states, &global_num_states, MPI_SUM, MPI_process::get().comm());
//        _residual_norm2RMS = 1. / std::sqrt(static_cast<scalar>(global_num_states));
//
//#else
//        _residual_norm2RMS = 1. / std::sqrt(static_cast<scalar>(_num_states));
//
//#endif


        // initialize all components
#ifdef _MPI
#pragma omp parallel for schedule(runtime)
        for (auto count = 0; count < _num_sender_elements; ++count) {
            call<element_holder_type>([](element_type &el, scalar t) { return el.initialize(t); }, sender_elements[count], t);
        }
        for (auto &&border : borders) {
            border.initialize_ping(t);
        }
#endif


#pragma omp parallel
        {
#pragma omp for schedule(runtime)
            for (auto count = 0; count < _num_nonsender_elements; ++count) {
                call<element_holder_type>([](element_type &el, scalar t) { return el.initialize(t); }, elements[count], t);
            }
#pragma omp for schedule(runtime)
            for (auto count = 0; count < _num_externals; ++count) {
                externals[count]->initialize(t);
            }

#pragma omp for schedule(runtime)
            for (auto count = 0; count < _num_nonMPI_faces; ++count) {
                faces[count]->initialize(t);
            }
        }


#ifdef _MPI
        for (auto &&border : borders) {
            border.initialize_wait(t);
        }

        // synchronize everybody
        MPI_process::get().barrier();
#endif


        // evaluate the inital residual, and refresh the
        // residual calculations resetting the normalized ones
        this->operator()(t);
        this->update_residuals(true);
    }


    template<class Element,
             class ElementHolder>
    auto Basic_mesh<Element, ElementHolder>::operator()(scalar t) -> const state_vector_type&
    {
        // reset statedots & gradients chunks, in the future, we'll be able to write (with #include <execution>)
        // std::fill(std::execution::par_unseq, _chunk.begin(), _chunk.end(), 0.);
#pragma omp parallel
        {
#pragma omp for schedule(static) nowait
            for (auto count = 0; count < _num_states; ++count) {
                _statedots[count] = 0.;
            }
#pragma omp for schedule(static)
            for (auto count = 0; count < _num_states; ++count) {
                _gradients[count] = 0.;
            }
        }


#ifdef _MPI

        // *** "Alternative": take the following 6 loops
        //     from here and copy them at the end of "initialize"
        //     and "push_states"

#pragma omp parallel for schedule(runtime)
        for (auto count = 0; count < _num_sender_elements; ++count) {
            call<element_holder_type>([](element_type &el, scalar t) { return el.state(t); }, sender_elements[count], t);
        }

        for (auto &&border : borders) {
            border.state_ping(t);
        }
#endif


#pragma omp parallel
        {
#pragma omp for schedule(runtime)
            for (auto count = 0; count < _num_nonsender_elements; ++count) {
                call<element_holder_type>([](element_type &el, scalar t) { return el.state(t); }, elements[count], t);
            }

#pragma omp for schedule(runtime)
            for (auto count = 0; count < _num_externals; ++count) {
                externals[count]->state(t);
            }

#pragma omp for schedule(runtime)
            for (auto count = 0; count < _num_nonMPI_faces; ++count) {
                faces[count]->state(t);
            }

        }


#ifdef _MPI
        for (auto &&border : borders) {
            border.state_wait(t);
        }
        // *** end of "Alternative"


#pragma omp parallel for schedule(runtime)
        for (auto count = 0; count < _num_sender_elements; ++count) {
            call<element_holder_type>([](element_type &el, scalar t) { return el.outputs(t); }, sender_elements[count], t);
        }

        for (auto &&border : borders) {
            border.outputs_ping(t);
        }
#endif


#pragma omp parallel
        {
#pragma omp for schedule(runtime)
            for (auto count = 0; count < _num_nonsender_elements; ++count) {
                call<element_holder_type>([](element_type &el, scalar t) { return el.outputs(t); }, elements[count], t);
            }

#pragma omp for schedule(runtime)
            for (auto count = 0; count < _num_externals; ++count) {
                externals[count]->outputs(t);
            }

#pragma omp for schedule(runtime)
            for (auto count = 0; count < _num_nonMPI_faces; ++count) {
                faces[count]->outputs(t);
            }

#pragma omp for schedule(runtime)
            for (auto count = 0; count < _num_nonsender_elements; ++count) {
                call<element_holder_type>([](element_type &el, scalar t) { return el(t); }, elements[count], t);
            }
        }


#ifdef _MPI
        for (auto &&border : borders) {
            border.outputs_wait(t);
        }

#pragma omp parallel for schedule(runtime)
        for (auto count = 0; count < _num_sender_elements; ++count) {
            call<element_holder_type>([](element_type &el, scalar t) { return el(t); }, sender_elements[count], t);
        }

        // synchronize everybody
        MPI_process::get().barrier();
#endif

        return _statedots;

    }


    template<class Element,
             class ElementHolder>
    std::size_t Basic_mesh<Element, ElementHolder>::num_states() const
    {
        //
        // Counts the number of states in this partition (one state is an array of statevars).
        //

        static const auto count_states = [](const std::vector<element_holder_type>& els) -> std::size_t
        {
            // static const auto counter = [](const element_type &el) { return el.total_points(); }; --> can be less updated if p-adaptation happens

            static const auto counter =
                [](const element_type &el) -> std::size_t
                { return el.interp_x().num_points() * el.interp_y().num_points() * el.interp_z().num_points(); }; // the most reliable/updated form of counting states

            const auto num_els = static_cast<int>(els.size());
            std::size_t n = 0u;
#pragma omp parallel for schedule(static) reduction(+ : n)
            for (auto count = 0; count < num_els; ++count) {
                n += call<element_holder_type>(counter, els[count]);
            }
            return n;

        };

#ifdef _MPI
        return count_states(elements) + count_states(sender_elements);
#else
        return count_states(elements);
#endif
    }

    template<class Element,
             class ElementHolder>
    std::size_t Basic_mesh<Element, ElementHolder>::num_elements() const
    {
        //
        // Counts number of elements in this partition.
        //

#ifdef _MPI
        return elements.size() + sender_elements.size();
#else
        return elements.size();
#endif
    }

    template<class Element,
             class ElementHolder>
    std::size_t Basic_mesh<Element, ElementHolder>::num_faces() const
    {
        //
        // Counts number of faces in this partition.
        //

#ifdef _MPI
        std::size_t num_MPIfaces = 0u;
        for (const auto &border : borders) {
            num_MPIfaces += border.num_faces();
        }
        return faces.size() + num_MPIfaces;
#else
        return faces.size();
#endif
    }


    template<class Element,
             class ElementHolder>
    void Basic_mesh<Element, ElementHolder>::update_residuals(bool reset_normalized_residuals)
    {
        //
        // Refreshes the value of the mesh's residuals, taking the current _statedots vector.
        //

        // calculate residual as maxabsval(statedots in all partitions)
        _residual = base_type::distributed_state_maxabsval(_statedots, _num_states);
        _scalar_residual = *std::max_element(_residual.cbegin(), _residual.cend(), [](auto a, auto b) { return std::abs(a) < std::abs(b); });

        // calculate residual as RMS(statedots in all partitions)
        //_residual = base_type::distributed_state_norm(_statedots, _num_states) * _residual_norm2RMS;
        // constexpr auto inv_sqrtstatesize = 1. / std::sqrt(state_type::size);
        //_scalar_residual = norm(_residual) * inv_sqrtstatesize;


        // calculate normalized residuals
        const auto residual_maxabs = abs(_residual);
        const auto scalar_residual_maxabs = std::abs(_scalar_residual);
        const auto residual_norm = base_type::distributed_state_norm(_statedots, _num_states);
        const auto scalar_residual_norm = norm(residual_norm);

        static state_type residual_maxabs_0{ residual_maxabs };
        static scalar scalar_residual_maxabs_0{ scalar_residual_maxabs };
        static state_type residual_norm_0{ residual_norm };
        static scalar scalar_residual_norm_0{ scalar_residual_norm };
        if (reset_normalized_residuals) {
            residual_maxabs_0 = residual_maxabs;
            scalar_residual_maxabs_0 = scalar_residual_maxabs;
            residual_norm_0 = residual_norm;
            scalar_residual_norm_0 = scalar_residual_norm;

            // check out for zeros
            for (auto i = 0u; i < state_type::size; ++i) {
                residual_maxabs_0[i] = std::max(residual_maxabs_0[i], eps);
                residual_norm_0[i] = std::max(residual_norm_0[i], eps);
            }
            scalar_residual_maxabs_0 = std::max(scalar_residual_maxabs_0, eps);
            scalar_residual_norm_0 = std::max(scalar_residual_norm_0, eps);

        }

        const auto ratio_maxabs = residual_maxabs / residual_maxabs_0;
        const auto ratio_norm = residual_norm / residual_norm_0;
        for (auto i = 0u; i < state_type::size; ++i) {
            _normalized_residual[i] = std::max(ratio_maxabs[i], ratio_norm[i]);
        }
        _normalized_scalar_residual = std::max(scalar_residual_maxabs / scalar_residual_maxabs_0,
            scalar_residual_norm / scalar_residual_norm_0);

    }


    template<class Element,
             class ElementHolder>
    std::pair<scalar, scalar> Basic_mesh<Element, ElementHolder>::max_sample_time(scalar cfl_advection, scalar cfl_diffusion) const
    {
        //
        // Returns [dt_advection, dt_diffusion]
        //

#ifdef _MSC_VER
        scalar dt_advection;
        scalar dt_diffusion;
        std::tie(dt_advection, dt_diffusion)
#else
        auto [dt_advection, dt_diffusion]
#endif
            = max_sample_time_impl(cfl_advection, cfl_diffusion, elements, _num_nonsender_elements);


#if defined(_MPI) && !defined(_MPI_STUBS)
        // consider the sender elements
#ifdef _MSC_VER
        scalar dt_advection_senders;
        scalar dt_diffusion_senders;
        std::tie(dt_advection_senders, dt_diffusion_senders)
#else
        const auto [dt_advection_senders, dt_diffusion_senders]
#endif
            = max_sample_time_impl(cfl_advection, cfl_diffusion, sender_elements, _num_sender_elements);

        dt_advection = std::min(dt_advection, dt_advection_senders);
        dt_diffusion = std::min(dt_diffusion, dt_diffusion_senders);


        // do the MPI reduction, using Allreduce so that every MPI process gets the result
        scalar dt_advection_global;
        scalar dt_diffusion_global;
        MPI_Allreduce(&dt_advection, &dt_advection_global, MPI_MIN, MPI_process::get().comm());
        MPI_Allreduce(&dt_diffusion, &dt_diffusion_global, MPI_MIN, MPI_process::get().comm());

        return std::make_pair(dt_advection_global, dt_diffusion_global);

#else
        return std::make_pair(dt_advection, dt_diffusion);
#endif


    }

    template<class Element,
             class ElementHolder>
    std::pair<scalar, scalar> Basic_mesh<Element, ElementHolder>::max_sample_time_impl(scalar cfl_advection,
                                                                                       scalar cfl_diffusion,
                                                                                       const std::vector<element_holder_type> &elements_container,
                                                                                       int size_of_container) const
    {
        auto dt_advection = std::numeric_limits<scalar>::max();
        auto dt_diffusion = std::numeric_limits<scalar>::max();

        // get the minimum of the max_sample_time for every element in the container
#ifndef _MSC_VER
#pragma omp parallel for schedule(runtime) reduction(min: dt_advection, dt_diffusion)
#else
        // Visual Studio 2015 does not support "min" reductions, so we'll do it by "double-checked locking"
#pragma omp parallel for schedule(runtime)
#endif
        for (auto count = 0; count < size_of_container; ++count) {
#ifdef _MSC_VER
            scalar dt_advection_element;
            scalar dt_diffusion_element;
            std::tie(dt_advection_element, dt_diffusion_element)
#else
            const auto [dt_advection_element, dt_diffusion_element]
#endif
                = call<const element_holder_type>([cfl_advection, cfl_diffusion](const element_type &el)
                                                  {
                                                      return el.max_sample_time(cfl_advection, cfl_diffusion);
                                                  },
                                                  elements_container[count]);

#ifndef _MSC_VER
            dt_advection = std::min(dt_advection, dt_advection_element);
            dt_diffusion = std::min(dt_diffusion, dt_diffusion_element);

#else
            if (dt_advection_element < dt_advection) {
#pragma omp critical
                if (dt_advection_element < dt_advection) { dt_advection = dt_advection_element; }
            }

            if (dt_diffusion_element < dt_diffusion) {
#pragma omp critical
                if (dt_diffusion_element < dt_diffusion) { dt_diffusion = dt_diffusion_element; }
            }
#endif

        }

        return std::make_pair(dt_advection, dt_diffusion);

    }


    template<class Element,
             class ElementHolder>
    auto Basic_mesh<Element, ElementHolder>::L2_error(scalar t) const -> state_type
    {
        //
        // Returns the value of the L2 error, this function can only be used when
        // the mesh's elements can provide it (see Manufactured_element in "elements.h")
        //        

        auto L2_errsqr = L2_errorsqr_impl(t, elements, _num_nonsender_elements);

#if defined(_MPI) && !defined(_MPI_STUBS)
        // consider the sender elements
        L2_errsqr += L2_errorsqr_impl(t, sender_elements, _num_sender_elements);

        // do the MPI reduction, using Allreduce so that every MPI process gets the result
        state_type L2_errsqr_global;
        MPI_Allreduce(&L2_errsqr, &L2_errsqr_global, MPI_SUM, MPI_process::get().comm());

        return sqrt(L2_errsqr_global);

#else
        return sqrt(L2_errsqr);
#endif

    }

    template<class Element,
             class ElementHolder>
    auto Basic_mesh<Element, ElementHolder>::L2_errorsqr_impl(scalar t,
                                                              const std::vector<element_holder_type> &elements_container,
                                                              int size_of_container) const -> state_type
    {
        // add the square of the error across the elements.
        state_type L2_errsqr{ 0. };
#ifndef _MSC_VER

#pragma omp parallel for schedule(runtime) reduction(detail::omp_declare_reduction<state_type>::sum: L2_errsqr)
        for (auto count = 0; count < size_of_container; ++count) {

            L2_errsqr += call<const element_holder_type>([t](const element_type &el)
                                                          {
                                                              return el.L2_errorsqr(t);
                                                          },
                                                          elements_container[count]);
        }

#else
        // Visual Studio 2015 does not support user-defined reductions, we have to do it manually
        // with a thread-private variable
#pragma omp parallel
{
            state_type L2_errsqr_thread{ 0. };
#pragma omp for schedule(runtime) nowait
            for (auto count = 0; count < size_of_container; ++count) {

                L2_errsqr_thread += call<const element_holder_type>([t](const element_type &el)
                                                                 {
                                                                     return el.L2_errorsqr(t);
                                                                 },
                                                                 elements_container[count]);
            }

            // we have two options... I've tested and the atomic one is better
//#pragma omp critical
//            {
//                L2_errsqr += L2_errsqr_thread;
//            }

            for (auto i = 0u; i < state_type::size; ++i) {
#pragma omp atomic
                L2_errsqr[i] += L2_errsqr_thread[i];
            }

}

#endif

        return L2_errsqr;

    }


    template<class Element,
             class ElementHolder>
    template<typename ElementType, typename... ElementArgs,
             typename EH,
             typename std::enable_if_t<std::is_same<EH, Element>::value>*>
    auto Basic_mesh<Element, ElementHolder>::emplace_element(bool is_sender,
                                                             ElementArgs&&... element_args)
        -> ElementType&
    {
        //
        // Emplaces a new element in one of our 2 element containers (either "elements" or "sender_elements").
        // Version to be enabled when ElementHolder == Element (meshes with only one type of element)
        //

        static_assert(std::is_same<ElementType, Element>::value, "naiveGD::Basic_mesh::emplace_elements:t emplate parameter ElementType "
            "MUST be == Element. In reality, this is an unnecessary and redundant template parameter that only exists so that the two "
            "emplace_element() versions that Basic_mesh has (one for when ElementHolder == Element, the other for when "
            "ElementHolder == std::unique_ptr<Element>) share the same interface.");

#ifndef _MPI
        (void) is_sender;
        auto &my_container_of_elements = this->elements;
#else
        auto &my_container_of_elements = (is_sender) ? this->sender_elements : this->elements;
#endif
        my_container_of_elements.emplace_back(std::forward<ElementArgs>(element_args)...);

        return my_container_of_elements.back();

    }

    template<class Element,
             class ElementHolder>
    template<typename ElementChildType, typename... ElementArgs,
             typename EH,
             typename std::enable_if_t<std::is_same<EH, std::unique_ptr<Element>>::value &&
                                       std::is_base_of<Element, ElementChildType>::value>*>
    auto Basic_mesh<Element, ElementHolder>::emplace_element(bool is_sender,
                                                             ElementArgs&&... element_args)
        -> ElementChildType&
    {
        //
        // Emplaces a new element in one of our 2 element containers (either "elements" or "sender_elements").
        // Version to be enabled when ElementHolder == std::unique_ptr<Element> (meshes that contain different
        // types of elements, we now want to emplace one of type ElementChildType, which should inherit from
        // Element).
        //

#ifndef _MPI
        (void) is_sender;
        auto &my_container_of_elements = this->elements;
#else
        auto &my_container_of_elements = (is_sender) ? this->sender_elements : this->elements;
#endif
        my_container_of_elements.emplace_back(std::make_unique<ElementChildType>(std::forward<ElementArgs>(element_args)...));

        return static_cast<ElementChildType &>(my_container_of_elements.back());

    }


}


#endif

