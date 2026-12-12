#ifndef _NAIVEDG_MESHES_H_
#define _NAIVEDG_MESHES_H_
#pragma once


#include "cfl_number.h"
#include "solvers.h"
#include "threed/basic_mesh.h"
#include "threed/mesh_preprocessor.h"
#include "threed/numerical_options.h"
#include "threed/jacobian_options.h"
#include "threed/jacobian_colorer.h"
#include "threed/initialization_callables.h"
#include "threed/mesh_restarter.h"
#include "threed/mesh_integrals_helper.h"
#include "threed/implicit_laplacian_smoother.h"


//
// Defines the Hexamesh class, a derivation of Basic_mesh that
// is specified via a Meshfile, and that can take timesteps via
// its "step" member functions. It also defines a helper child
// mesh to be used in a RANS context.
//


namespace naiveDG
{
    template<class Element,
             class RiemannSolver>
    class Hexamesh : public Basic_mesh<Element>
    {
        //
        // An h-conforming mesh made out of Hexas, and specified through a Meshfile.
        // Can take time-steps via its "step" member functions.
        //

    public:

        static constexpr const bool nondimensional = Element::nondimensional;

        static constexpr bool log_build = true;

        using base_type = Basic_mesh<Element>;
        using typename base_type::element_holder_type;
        using typename base_type::element_type;
        using typename base_type::state_vector_type;
        using typename base_type::state_type;
        using typename base_type::gradient_type;
        using typename base_type::element_interface_type;
        using typename base_type::face_interface_type;
        using typename base_type::external_interface_type;
        using typename base_type::linear_system_type;
        using typename base_type::linear_system_size_type;
        using typename base_type::linear_system_vector_type;

        using spatial_group_type = typename element_type::spatial_group_type;
        using thermo_type = typename element_type::thermo_type;
        using linear_system_scalar_type = typename linear_system_type::scalar_type;

        using Riemann_solver_type = RiemannSolver;


        // static checks: splitform_method (if used) and gradient_method should be coherent between the elements and the Riemann solver
        static_assert(Riemann_solver_type::chosen_gradient_method == element_type::chosen_gradient_method, "naiveDG::Hexamesh: inconsistent gradient_method.");

        static_assert((element_type::chosen_DG_method != DG_method::splitform) ||
                      (Riemann_solver_type::chosen_averaging_formula == element_type::chosen_splitform_method), "naiveDG::Hexamesh: inconsistent splitform_method.");


        // define our mesh component types
#ifdef _MPI
        using MPI_face_type = typename base_type::template MPI_face_type_T<Riemann_solver_type>;
#endif
        using conforming_face_type = Conforming_face<element_interface_type, Riemann_solver_type>;
        using pmortar_face_type = Pmortar_face<element_interface_type, Riemann_solver_type>;
        using dead_face_type = Dead_face<element_interface_type, typename Riemann_solver_type::contraflux_star_type>;

        template<typename External>
        using boundary_face_type = Boundary_face<element_interface_type, External, Riemann_solver_type>;

        using Dirichlet_bc = Dirichlet<element_interface_type>;
        using inner_state_bc = Inner_state<element_interface_type>;
        using inflow_bc = compressible_Navier_Stokes::Inflow<element_interface_type, nondimensional, thermo_type>;
        using outflow_bc = compressible_Navier_Stokes::Outflow<element_interface_type, nondimensional, thermo_type>;
        using Euler_wall_bc = compressible_Navier_Stokes::Euler_wall<element_interface_type, nondimensional, thermo_type>;
        using adiabatic_wall_bc = compressible_Navier_Stokes::No_slip_wall<element_interface_type, nondimensional, thermo_type, compressible_Navier_Stokes::wall_nature::adiabatic>;
        using isothermal_wall_bc = compressible_Navier_Stokes::No_slip_wall<element_interface_type, nondimensional, thermo_type, compressible_Navier_Stokes::wall_nature::isothermal>;
        using farfield_Riemann_bc = compressible_Navier_Stokes::Farfield_Riemann<element_interface_type, nondimensional, thermo_type, inflow_bc>;


        // for the MPI_faces creation, we store two element indices and their corresponding sides, and a boolean
        // that is true if the face represents a periodic connection. This container must be ordered, since the
        // MPI_faces have to be created in the same order for two neighbouring ranks; that's why we choose std::set.
        using mpi_faceset_type = std::set<std::tuple<std::pair<std::size_t, side>, std::pair<std::size_t, side>, bool>>;


        // each mesh element will have a "global index" (its index in the entire mesh) and a "local index" (its
        // index with respect to the mesh partition)
        static constexpr const auto invalid_element_index = std::numeric_limits<std::size_t>::max(); // a local index that may be assigned to elements
                                                                                                     // that don't live in this partition


        template<typename... Args>
        Hexamesh(const References &refs_, const thermo_type &thermo_, Args&&... args) :
            Hexamesh(refs_, thermo_)
        {
            build(std::forward<Args>(args)...);
        }


        //
        // Step routines
        //

        virtual void step(scalar t, scalar sample_time)
        {
            //
            // Takes a step with a fixed sample time. Can be used for time-accurate
            // simulations, for example.
            //

            _solver->step(*this, t, sample_time);

        }

        virtual std::tuple<scalar, scalar, scalar> step(scalar t, CFL_number &cfl_advection, CFL_number &cfl_diffusion, scalar remaining_time)
        {
            //
            // Takes a step of size that depends on the input CFL numbers and
            // the remaining simulation time. It also will update the residuals
            // and the input CFL numbers (it is better to do it here, trust me, I'm
            // thinking about p-multigrid and things like that). Returns 
            // [actual_sample_time, advection_sample_time, diffusion_sample_time].
            //

            scalar dt_advection, dt_diffusion, sample_time;

            if (_local_timestepping.off) {
                std::tie(dt_advection, dt_diffusion) = this->max_sample_time(cfl_advection, cfl_diffusion);
                sample_time = std::min(remaining_time, std::min(dt_advection, dt_diffusion));

                step(t, sample_time); // now we can take the fixed-sample-time step

            }
            else {
                // save the current cfl numbers (will be used later), and call
                // the fixed-sample-time step with a dummy value for the
                // sample_time, since it will have no effect
                _local_timestepping.current_cfl_advection = cfl_advection;
                _local_timestepping.current_cfl_diffusion = cfl_diffusion;

                step(t, -1.);

                // these ones don't make much sense in this context... we'll give them
                // a characteristic value
                dt_advection = _local_timestepping.characteristic_sample_time;
                dt_diffusion = _local_timestepping.characteristic_sample_time;
                sample_time = _local_timestepping.characteristic_sample_time;

            }


            // update the CFLs, they will query the residuals' values, so we
            // need to update them (in reality, we are not getting the most updated
            // one, but the last one that got evaluated to take the step)
            this->update_residuals();
            cfl_advection.update(*this);
            cfl_diffusion.update(*this);

            return std::make_tuple(sample_time, dt_advection, dt_diffusion); // we want the last two just for info...

        }


        //
        // ODE public implementation
        //

        void initialize(scalar t) override
        {
            base_type::initialize(t);
            _solver->prepare(this->_num_states, *this);
        }


        //
        // Public functions that describe the mesh (so that we can write it down,
        // calculate integral quantities, etc)
        //

        constexpr const References& references() const { return _refs; }

        constexpr const thermo_type& thermo() const { return _thermo; }

        template<typename T = std::size_t>
        std::vector<T> local_element_list() const
        {
            //
            // Returns a list with the global indices of the elements that
            // live in this partition. These indices are of type T.
            //

#ifndef _MPI
            std::vector<T> ret(this->num_elements());
            std::iota(ret.begin(), ret.end(), T(0));
            return ret;
#else

#ifndef _MSC_VER
            if_constexpr (std::is_same<T, std::size_t>::value) {
                return _local_element_list;
            }
            else {
                return std::vector<T>(_local_element_list.cbegin(), _local_element_list.cend());
            }
#else
            // Visual Studio 2015 gives a horrible warning when using std::vector's range ctor
            std::vector<T> ret(_local_element_list.size());
            std::transform(_local_element_list.cbegin(), _local_element_list.cend(), ret.begin(),
                [](std::size_t index) -> T { return static_cast<T>(index); });
            return ret;
#endif
#endif
        }

        template<typename T = unsigned short>
        std::vector<std::array<T, 3>> local_element_node_modes() const
        {
            //
            // Returns a list of triplets (nm_x, nm_y, nm_z) with the
            // node_modes of the elements that live in this partition.
            // nm_x, nm_y, and nm_z will be of type T.
            //

            const auto nels = this->num_elements();
            std::vector<std::array<T, 3>> ret(nels);

            auto ecount = 0u;
            for (auto &&r : ret) {
                const auto &element = retrieve_element(ecount++);
                r = { T(element.interp_x().mode()),
                      T(element.interp_y().mode()),
                      T(element.interp_z().mode()) };
            }

            return ret;

        }

        template<typename T = std::size_t>
        std::vector<std::array<T, 3>> local_element_polydegs() const
        {
            //
            // Returns a list of triplets (p_x, p_y, p_z) with the polynomial
            // degrees along each dimension of the elements that live in
            // this partition.
            // p_x, p_y, and p_z will be of type T.
            //

            const auto nels = this->num_elements();
            std::vector<std::array<T, 3>> ret(nels);

            auto ecount = 0u;
            for (auto &&r : ret) {
                const auto &element = retrieve_element(ecount++);
                r = { T(element.interp_x().num_points() - 1),
                      T(element.interp_y().num_points() - 1),
                      T(element.interp_z().num_points() - 1) };
            }

            return ret;

        }

        std::vector<Vector3d> local_element_points() const
        {
            //
            // Returns a list of Vector3d (x, y, z) with the global (cartesian)
            // coordinates of the nodes of the elements that live in this
            // partition.
            //

            std::vector<Vector3d> ret;
            ret.reserve(this->_num_states);

            const auto nels = this->num_elements();
            for (auto ecount = 0u; ecount < nels; ++ecount) {
                const auto &coords = retrieve_element(ecount).coordinates();
                ret.insert(ret.end(), coords.cbegin(), coords.cend());
            }

            return ret;

        }

        constexpr const std::vector<gradient_type>& gradients() const
        {
            //
            // Returns the gradients vector.
            // REMEMBER: use this function only for describing the mesh.
            // (writing them down, etc). This is why we put this function here,
            // neither a Basic_mesh nor an ODE need this function to
            // work perfectly.
            //

            return this->_gradients;

        }

        constexpr const state_vector_type& statedots() const
        { 
            //
            // Returns the statedots vector, with its current value.
            // REMEMBER: use this function only for describing the mesh
            // (writing them down, etc), it shouldn't be necessary for
            // anything else. This is why we put this function here,
            // neither a Basic_mesh nor an ODE need this function to
            // work perfectly.
            //

            return this->_statedots;
        }

        std::vector<std::string> domain_boundaries_names() const
        {
            std::vector<std::string> ret(_domain_boundaries_info.size());
            std::transform(_domain_boundaries_info.cbegin(), _domain_boundaries_info.cend(), ret.begin(), [](const std::pair<std::string, boundary_census> &dbinfo) { return dbinfo.first; });
            return ret;
        }


        template<typename SingleIntegralFun, typename... Args>
        auto domain_boundary_reduction(const std::string &boundary_name, SingleIntegralFun single_integral, Args&&... args) const
        {
            //
            // Obtains a total surface integral of a property along a non-periodic domain boundary. The
            // "single_integral" function should provide a surface integral of the property along a
            // single face/element_side/external, having the following signature:
            //
            //    I = single_integral(const element_type&, side, const face_interface_type&, const external_interface_type&, Args&&...),
            //
            // for example, the Mesh_integrals_helper class class defines many of these functions.
            //

            using result_type =
#ifndef _MSC_VER
                typename std::invoke_result<SingleIntegralFun, const element_type &, side, const face_interface_type &, const external_interface_type &, Args&&...>::type;
#else
                typename std::result_of<SingleIntegralFun(const element_type &, side, const face_interface_type &, const external_interface_type &, Args&&...)>::type;
#endif

            result_type ret{ 0. };

            const auto &binfo = _domain_boundaries_info.find(boundary_name);
            if (binfo != _domain_boundaries_info.cend()) {
                // if there is part of the boundary in this partition, perform the reduction
                const auto &census = binfo->second;

#ifndef _MSC_VER
#pragma omp parallel for schedule(runtime) reduction(detail::omp_declare_reduction<result_type>::sum: ret)
                for (auto count = 0; count < census.size; ++count) {
                    const auto &element = retrieve_element(census.list_of_elements[count]);
                    const auto &side_of_element = census.sides_of_elements[count];
                    const auto &face = this->faces[census.list_of_faces[count]];
                    const auto &external = this->externals[census.list_of_externals[count]];

                    ret += single_integral(static_cast<const element_type &>(element), side_of_element,
                        dynamic_cast<face_interface_type &>(*face),
                        static_cast<const external_interface_type &>(*external),
                        std::forward<Args>(args)...);

                }
#else
                // Visual Studio 2015 does not support our user-defined reduction, so we'll do it with a thread-private variable
#pragma omp parallel
                {
                    result_type ret_thread{ 0. };
#pragma omp for schedule(runtime) nowait
                    for (auto count = 0; count < census.size; ++count) {
                        const auto &element = retrieve_element(census.list_of_elements[count]);
                        const auto &side_of_element = census.sides_of_elements[count];
                        const auto &face = this->faces[census.list_of_faces[count]];
                        const auto &external = this->externals[census.list_of_externals[count]];

                        ret_thread += single_integral(static_cast<const element_type &>(element), side_of_element,
                            dynamic_cast<face_interface_type &>(*face),
                            static_cast<const external_interface_type &>(*external),
                            std::forward<Args>(args)...);

                    }

                    // to avoid the code duplication between scalar and array versions of the function
                    // we'll go with the "critical" form, despite it being a bit slower... (see class Basic_mesh, function L2_errorsqr_impl())
#pragma omp critical
                    {
                        ret += ret_thread;
                    }

                }

#endif

            }


#ifdef _MPI
            // reduce across all the MPI processes
            result_type global_ret;
            MPI_Allreduce(&ret, &global_ret, MPI_SUM, MPI_process::get().comm());
            return global_ret;
#else
            return ret;
#endif

        }

        template<typename SingleIntegralFun, typename... Args>
        auto domain_volumetric_reduction(SingleIntegralFun single_integral, Args&&... args) const
        {
            //
            // Obtains a total volume integral of a property along the domain volume.
            // The "single_integral" function should provide a volumetric integral of
            // the property along a single element, having the following signature:
            //
            //          I = single_integral(const element_type &, Args&&...),
            //
            // for example, the Mesh_integrals_helper class defines many of these functions.
            //

            using result_type =
#ifndef _MSC_VER
                typename std::invoke_result<SingleIntegralFun, const element_type &, Args&&...>::type;
#else
                typename std::result_of<SingleIntegralFun(const element_type &, Args&&...)>::type;
#endif


            result_type ret{ 0. };

#ifndef _MSC_VER
#pragma omp parallel
            {
#pragma omp for schedule(runtime) nowait reduction(detail::omp_declare_reduction<result_type>::sum: ret)
                for (auto count = 0; count < this->_num_nonsender_elements; ++count) {
                    ret += single_integral(this->elements[count], std::forward<Args>(args)...);
                }

#ifdef _MPI
                // consider also the sender elements
#pragma omp for schedule(runtime) nowait reduction(detail::omp_declare_reduction<result_type>::sum: ret)
                for (auto count = 0; count < this->_num_sender_elements; ++count) {
                    ret += single_integral(this->sender_elements[count], std::forward<Args>(args)...);
                }

#endif
            }

#else
            // Visual Studio 2015 does not support our user-defined reduction, so we'll do it with a thread-private variable
#pragma omp parallel
            {
                result_type ret_thread{ 0. };
#pragma omp for schedule(runtime) nowait
                for (auto count = 0; count < this->_num_nonsender_elements; ++count) {
                    ret_thread += single_integral(this->elements[count], std::forward<Args>(args)...);
                }

#ifdef _MPI
                // consider also the sender elements
#pragma omp for schedule(runtime) nowait
                for (auto count = 0; count < this->_num_sender_elements; ++count) {
                    ret_thread += single_integral(this->sender_elements[count], std::forward<Args>(args)...);
                }
#endif

                // to avoid the code duplication between scalar and array versions of the function
                // we'll go with the "critical" form, despite it being a bit slower... (see basic_mesh.h, L2_error_impl())
#pragma omp critical
                {
                    ret += ret_thread;
                }

            }

#endif

#ifdef _MPI
            // reduce across all the MPI processes
            result_type ret_global;
            MPI_Allreduce(&ret, &ret_global, MPI_SUM, MPI_process::get().comm());
            return ret_global;
#else
            return ret;
#endif

        }


        template<typename PropertyEvaluator, typename... Args>
        auto element_point_probe(const element_interface_type *element_ptr, int element_rank,
                                 const std::vector<scalar> &l_x, const std::vector<scalar> &l_y, const std::vector<scalar> &l_z,
                                 PropertyEvaluator propeval, Args&&... args) const
        {
            //
            // Returns the result evaluating the property prop = propeval(ijk, state, grad, args...) at the common grid of a mesh element
            // and interpolating it to a point (chi*, eta*, zeta*) determined by input interpolants l_x, l_y, l_z (l_x is the
            // interpolation matrix from the chi-nodes of the element's common grid to point chi*, etc.).
            //
            // NOTE: this function works with an input element pointer, which will be null if the element does not live in the partition,
            //       and an input rank that denotes the process in which the element lives (so that we can Bcast the results).
            //       The process in which the element lives will do the calculations and share the result with the rest of processes.
            //

#ifndef _MPI
            (void)element_rank;
#endif


            using result_type =
#ifndef _MSC_VER
                typename std::invoke_result<PropertyEvaluator, std::size_t, const state_type &, const gradient_type &, Args&&...>::type;
#else
                typename std::result_of<PropertyEvaluator(std::size_t, const state_type &, const gradient_type &, Args&&...)>::type;
#endif

            result_type ret{ 0. };

            if (element_ptr) {

#ifdef _MPI
                // sanity check
                if (element_rank != MPI_process::get().rank()) {
                    std::runtime_error excp("naiveDG::Hexamesh::element_point_probe: inconsistent rank specification.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
#endif

                // calculate the property value by interpolation
                const auto &N = element_ptr->interp_x().num_points();
                const auto &M = element_ptr->interp_y().num_points();
                const auto &R = element_ptr->interp_z().num_points();

                const auto &element_states = element_ptr->states();
                const auto &element_grads = element_ptr->gradients();

                for (auto k = 0u; k < R; ++k) {
                    for (auto j = 0u; j < M; ++j) {
                        for (auto i = 0u; i < N; ++i) {
                            const auto ijk = i + N * (j + M * k);

                            ret += (l_x[i] * l_y[j] * l_z[k]) * propeval(ijk, element_states[ijk], element_grads[ijk], std::forward<Args>(args)...);

                        }
                    }
                }

#ifdef _MPI
                // share result amongst the other processes
                MPI_Bcast(&ret, element_rank, MPI_process::get().comm());
#endif

            }
            else {
#ifdef _MPI
                // get the result form the process that calculated it
                MPI_Bcast(&ret, element_rank, MPI_process::get().comm());
#else
                std::runtime_error excp("naiveDG::Hexamesh::local_domain_probe: invalid input element pointer.");
                std::cerr << excp.what() << std::endl;
                throw excp;
#endif

            }

            return ret;

        }


        std::tuple<const element_interface_type *, int,
                   std::vector<scalar>, std::vector<scalar>, std::vector<scalar>> locate_point(const Vector3d &xyz) const noexcept(false)
        {
            //
            // Returns [element_ptr, element_rank, l_x, l_y, l_z] for a point with coordinates (x, y, z):
            //
            //  * element_ptr: pointer to the element that contains the point (x, y, z). Will be = nullptr if the element
            //                 does not live in this partition.
            //
            //  * element_rank: identifies the partition in which the element lives. Has a valid value for all processes.
            //
            //  * l_x, l_y, l_z: Lagrange interpolating polynomials from the element's common grid to point (x, y, z), so that
            //                   whatever(x, y, z) = sum(l_x[i] * l_y[j] * l_z[k] * whatever[ijk]). Will be empty vectors if
            //                   the element isn't found in this partition.
            //

            const element_interface_type *element_ptr{ nullptr };
            Vector3d xi{ 0. };


            // helper to find the owner element
            const auto find_owner_element = [&](bool approx_by_polyhedral)
                                            {
                                                const auto nels = this->num_elements();
                                                for (auto ecount = 0u; ecount < nels; ++ecount) {
                                                    const auto &element = retrieve_element(ecount);
                                            
                                                    bool found;
                                                    std::tie(found, xi) = element.mapping().is_inside(xyz, approx_by_polyhedral);
                                                    if (found) {
                                                        element_ptr = &element;
                                                        break;
                                                    }
                                                
                                                }
                                            };


            // start by searching in the polyhedral approximation of the mesh, and then
            // look inside the true element and its neighbours (within the partition),
            // and get the point's local coordinates xi(chi, eta, zeta) inside the element's
            // mapping
            find_owner_element(true);
            if (element_ptr) {
                // element search
                bool found;
                std::tie(found, xi) = element_ptr->mapping().is_inside(xyz);
                if(!found) {
                    // neighbour search
                    const auto &neighbours = element_ptr->neighbours();

                    for (const auto &n : neighbours) {
                        if (n.element_handle && (n.element_handle != element_ptr)) { // boundary elements have nullptr neighbours. Also, in periodic situations,
                                                                                     // an element may have itself as neighbour
                            const auto neighbouring_element = n.element_handle;

                            bool foundn;
                            std::tie(foundn, xi) = neighbouring_element->mapping().is_inside(xyz);
                            if (foundn) {
                                element_ptr = neighbouring_element;
                                break;
                            }

                        }
                    }

                    // not found amongst the neighbours
                    element_ptr = nullptr;

                }

            }


#ifdef _MPI
            // see if any partition found it
            auto prefound_here{ static_cast<int>(element_ptr != nullptr) };
            auto pretotal_founds{ 0 };
            MPI_Allreduce(&prefound_here, &pretotal_founds, MPI_SUM, MPI_process::get().comm());
            if (pretotal_founds == 0 && !element_ptr) {
#else
            if (!element_ptr) {
#endif
                // revert to looking in the true mesh
                find_owner_element(false);
            }


            // we've finished looking for the element
#ifdef _MPI
            // ensure that only ONE partition found the element!
            auto found_here{ static_cast<int>(element_ptr != nullptr) };
            auto total_founds{ 0 };
            MPI_Allreduce(&found_here, &total_founds, MPI_SUM, MPI_process::get().comm());
            if (total_founds > 1) {
                // this can happen in rectilinear meshes... I don't know, move the point with numerical gibberish...
                std::cerr << "naiveDG::Hexamesh::locate_point: WARNING, input point " << xyz << " was found in multiple partitions..." << std::endl;
                return locate_point(xyz + Vector3d{ 1., 0., 1. } * 1e-7);
            }

#endif


            // if the point was 100% found, calculate the interpolation matrices
            std::vector<scalar> l_x;
            std::vector<scalar> l_y;
            std::vector<scalar> l_z;
#ifdef _MPI
            static constexpr auto ranktag = 111;
            auto element_rank{ -1 };
#else
            auto element_rank{ 0 };
#endif

            if (element_ptr) {
                const auto &chi_grid = element_ptr->interp_x().points();
                const auto &eta_grid = element_ptr->interp_y().points();
                const auto &zeta_grid = element_ptr->interp_z().points();

                l_x = Lagrange_interpolant<scalar>(chi_grid).M(xi.x());
                l_y = Lagrange_interpolant<scalar>(eta_grid).M(xi.y());
                l_z = Lagrange_interpolant<scalar>(zeta_grid).M(xi.z());

#ifdef _MPI
                element_rank = MPI_process::get().rank();

                // send the element_rank to everyone
                const auto group_size = MPI_process::get().group_size();
                std::vector<MPI_Request> requests(group_size - 1);
                auto count = 0u;
                for (auto rank = 0; rank < group_size; ++rank) {
                    if (rank != element_rank) {
                        MPI_Isend(&element_rank, rank, &requests[count++], MPI_process::get().comm(), ranktag);
                    }
                }
                MPI_Waitall_(group_size - 1, &requests[0], MPI_STATUSES_IGNORE);
#endif

            }
#ifndef _MPI
            else // not found
#else
            else if (total_founds == 0) // not found by any process
#endif
            {
                std::runtime_error excp("naiveDG::Hexamesh::locate_point: input point not found.");
                std::cerr << excp.what() << std::endl;
                throw excp;

            }
#ifdef _MPI
            else {
                // get element_rank from the rank that found the element
                MPI_Recv(&element_rank, MPI_ANY_SOURCE, MPI_process::get().comm(), ranktag);

            }
#endif

            return std::make_tuple(element_ptr, element_rank, l_x, l_y, l_z);

        }


        std::size_t element_local_index(std::size_t global_index) const
        {
            //
            // Returns the local index (its index in this mesh partition) of an element from
            // its global index (its index in the entire mesh). Returns an invalid_element_index
            // if the element does not belong to this partition.
            //

#ifndef _MPI
            // without MPI, the mesh isn't partitioned, so global_index == local_index
            return element_global_index(global_index);

#else
            // with MPI, we have to find the element within our local list of elements
            const auto el = binary_find(_local_element_list.cbegin(), _local_element_list.cend(), global_index);
            if (el != _local_element_list.cend()) {
                return std::distance(_local_element_list.cbegin(), el);
            }

            return invalid_element_index;

#endif

        }

        std::size_t element_global_index(std::size_t local_index) const
        {
            //
            // Returns the global index of an element (its index in the entire mesh) from
            // its local index (its index in this partition). Returns an invalid_element_index
            // if the local_index is greater than the number of elements in this partition.
            //

            if (local_index < this->num_elements()) {
                return element_global_index_unchecked(local_index);
            }

            return invalid_element_index;

        }

        const element_interface_type& local_element_interface(std::size_t local_index) const noexcept(false)
        {
            //
            // Returns a handle to the local element at position local_index. Throws if the local
            // index is invalid.
            //

            if (local_index < this->num_elements()) {
                return retrieve_element(local_index);
            }

            std::runtime_error excp("naiveDG::Hexamesh::local_element: invalid input local index.");
            std::cerr << excp.what() << std::endl;
            throw excp;

        }


    protected:

        // a helper ctor to delay the call to build() (could be needed by child meshes that
        // want to do something before building)
        Hexamesh(const References &refs_, const thermo_type &thermo_) :
            _refs{ refs_ },
            _thermo{ thermo_ }
        {
            // the child type must remember to call build()!.
        }

        template<typename... Args>
        void build(const std::string &mesh_filename,
                   solveropts solver_opt,
                   const bc_specification &bc_spec,
                   const spatial_specification *spatial_spec,
                   const dimensions_specification &dims_spec,
                   Args&&... args)
        {
            //
            // The call to build() when we pass a filename instead of an already created Mesh_preprocessor.
            //

            const auto mpp = Mesh_preprocessor(mesh_filename,
                                               ternary_constexpr<nondimensional>(_refs.L, 1.), // the reference length is the scale of the mesh (in the nondimensional case)
                                               bc_spec,
                                               is_implicit(solver_opt), // do we need to color the mesh?
                                               element_type::chosen_gradient_method,
                                               is_GLobatto_mesh(*spatial_spec, dims_spec));

            build(mpp, solver_opt, bc_spec, spatial_spec, dims_spec, std::forward<Args>(args)...);

        }

        template<typename... Args>
        void build(std::size_t num_elements_along_x, std::size_t num_elements_along_y, std::size_t num_elements_along_z,
                   std::array<scalar, 2> xlimits, std::array<scalar, 2> ylimits, std::array<scalar, 2> zlimits,
                   solveropts solver_opt,
                   const bc_specification &bc_spec,
                   const spatial_specification *spatial_spec,
                   const dimensions_specification &dims_spec,
                   Args&&... args)
        {
            //
            // The call to build() when we pass a description of a cubic mesh instead of an already created Mesh_preprocessor.
            //

            const auto mpp = Mesh_preprocessor(num_elements_along_x, num_elements_along_y, num_elements_along_z,
                                               xlimits, ylimits, zlimits,
                                               ternary_constexpr<nondimensional>(_refs.L, 1.), // the reference length is the scale of the mesh (in the nondimensional case)
                                               bc_spec,
                                               is_implicit(solver_opt), // do we need to color the mesh?
                                               element_type::chosen_gradient_method,
                                               is_GLobatto_mesh(*spatial_spec, dims_spec));

            build(mpp, solver_opt, bc_spec, spatial_spec, dims_spec, std::forward<Args>(args)...);

        }

        template<typename InitialStateSpec, typename... AdditionalElementArgs>
        void build(const Mesh_preprocessor &mpp,
                   solveropts solver_opt,
                   const bc_specification &bc_spec,
                   const spatial_specification *spatial_spec,
                   const dimensions_specification &dims_spec,
                   const InitialStateSpec &initial_state_spec,
                   const Initialization_callable<state_type> &source_fcn,
                   const Frame_kinematics<nondimensional> &frame_kinematics_,
                   numerical_options num_opts = {},
                   jacobian_options jac_opts = {},
                   AdditionalElementArgs&&... additional_element_args)
        {
            //
            // Main construction routine. Should be called either by Hexamesh's ctor or by the
            // ctor of a Hexamesh child.
            //

            // start timing & login
            const auto wtbegin = Timer::start();
            if_constexpr (log_build) {
                Console_logger::get() << "naiveDG::Hexamesh: building the computational mesh... " << std::endl;
            }


            // get the number of elements in this partition
            const auto local_num_elements = mpp.local_num_elements();

#ifdef _MPI
            // copy some containers that we'll always need from the mesh preprocessor
            _local_element_list = mpp.local_element_list();
            _elements_container_positions = mpp.elements_container_positions();
            _is_nonsender = mpp.is_nonsender();

#endif

            // some trivial initializations
            _frame_kinematics = frame_kinematics_;
            _penalty_sigma0 = num_opts.penalty_sigma0;
            const auto artificial_viscosity_slope = num_opts.artificial_viscosity_slope / ternary_constexpr<nondimensional>(_refs.mu_artificial, 1.);
            const auto artificial_viscosity_bias = num_opts.artificial_viscosity_bias / ternary_constexpr<nondimensional>(_refs.mu_artificial, 1.);


            // TEMP: we'll use for now a single spatial_group shared by all of the elements, per dimension
            _with_variable_polydegs = false;
            std::size_t points_per_element_along_x;
            std::size_t points_per_element_along_y;
            std::size_t points_per_element_along_z;
            std::size_t num_states_;
            std::vector<std::size_t> variable_polydegs_x(mpp.meshfile().num_elements());
            std::vector<std::size_t> variable_polydegs_y(mpp.meshfile().num_elements());
            std::vector<std::size_t> variable_polydegs_z(mpp.meshfile().num_elements());
            if (std_filesystem::exists(std_filesystem::path(mpp.meshfile().filename() + ".variable_polydegs"))) {
                points_per_element_along_x = std::numeric_limits<std::size_t>::max();
                points_per_element_along_y = std::numeric_limits<std::size_t>::max();
                points_per_element_along_z = std::numeric_limits<std::size_t>::max();

#ifdef _MPI
                if (MPI_process::get().master()) {
#endif
                    std::cout << "READING VARIABLE POLYDEGS FROM " << mpp.meshfile().filename() << ".variable_polydegs..." << std::endl;
#ifdef _MPI
                }
#endif

                _with_variable_polydegs = true;
                std::ifstream file_polydegs(mpp.meshfile().filename() + ".variable_polydegs");
                std::size_t elementcount = 0u;
                for (std::string line; std::getline(file_polydegs, line); ) {
                    if (!line.empty()) {
                        std::istringstream(line) >> variable_polydegs_x[elementcount] >> variable_polydegs_y[elementcount] >> variable_polydegs_z[elementcount];
                        ++elementcount;
                    }
                }

                if (elementcount != mpp.meshfile().num_elements()) {
                    throw std::runtime_error("BAD VARIABLE POLYDEGS!!");
                }

                _interps_variable_polydegs_x.reserve(*std::max_element(variable_polydegs_x.cbegin(), variable_polydegs_x.cend()) + 1u);
                _interps_variable_polydegs_y.reserve(*std::max_element(variable_polydegs_y.cbegin(), variable_polydegs_y.cend()) + 1u);
                _interps_variable_polydegs_z.reserve(*std::max_element(variable_polydegs_z.cbegin(), variable_polydegs_z.cend()) + 1u);

                for (auto e = 0u; e < elementcount; ++e) {
                    while (variable_polydegs_x.at(e) >= _interps_variable_polydegs_x.size()) {
                        _interps_variable_polydegs_x.emplace_back(std::make_unique<spatial_group_type>(_interps_variable_polydegs_x.empty() ? node_mode::Gauss : spatial_spec->node_mode_at(0)[0],
                                                                                                       _interps_variable_polydegs_x.size() + 1u));
                    }
                    while (variable_polydegs_y.at(e) >= _interps_variable_polydegs_y.size()) {
                        _interps_variable_polydegs_y.emplace_back(std::make_unique<spatial_group_type>(_interps_variable_polydegs_y.empty() ? node_mode::Gauss : spatial_spec->node_mode_at(0)[1],
                                                                                                       _interps_variable_polydegs_y.size() + 1u));
                    }
                    while (variable_polydegs_z.at(e) >= _interps_variable_polydegs_z.size()) {
                        _interps_variable_polydegs_z.emplace_back(std::make_unique<spatial_group_type>(_interps_variable_polydegs_z.empty() ? node_mode::Gauss : spatial_spec->node_mode_at(0)[2],
                                                                                                       _interps_variable_polydegs_z.size() + 1u));
                    }
                }


                num_states_ = 0u;
                for (auto ecount = 0u; ecount < local_num_elements; ++ecount) {
                    const auto N = variable_polydegs_x.at(element_global_index_unchecked(ecount)) + 1u;
                    const auto M = variable_polydegs_y.at(element_global_index_unchecked(ecount)) + 1u;
                    const auto R = variable_polydegs_z.at(element_global_index_unchecked(ecount)) + 1u;
                    num_states_ += N * M * R;
                }

#ifdef _MPI
                if (MPI_process::get().master()) {
#endif
                    std::cout << "MAX VARIABLE POLYDEG X/Y/Z = " << _interps_variable_polydegs_x.size() - 1u << '/'
                                                                 << _interps_variable_polydegs_y.size() - 1u << '/'
                                                                 << _interps_variable_polydegs_z.size() - 1u << std::endl;
#ifdef _MPI
                }
#endif

            }
            else {
                if (!dynamic_cast<const uniform_spatial_specification *>(spatial_spec)) {
                    std::runtime_error excp("naiveDG::Hexamesh::build: for now, we only support uniform polynomial order and node_mode across the whole mesh "
                                            "(though they can be different for each dimension).");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
                constexpr auto unique_spatial_group = 0u; // there will be only one spatial_group defined in the spatial spec, with index 0
                
                if (!dims_spec.x() || spatial_spec->polydeg_at(unique_spatial_group)[0] == 0) {
                    // the mesh's x-dimension is inactive, place a single Gauss node along it
                    points_per_element_along_x = 1;
                    _interp_x = std::make_unique<spatial_group_type>(node_mode::Gauss, 1);
                }
                else {
                    points_per_element_along_x = spatial_spec->polydeg_at(unique_spatial_group)[0] + 1;
                    _interp_x = std::make_unique<spatial_group_type>(spatial_spec->node_mode_at(unique_spatial_group)[0], points_per_element_along_x);
                }
                
                if (!dims_spec.y() || spatial_spec->polydeg_at(unique_spatial_group)[1] == 0) {
                    // the mesh's y-dimension is inactive, place a single Gauss node along it
                    points_per_element_along_y = 1;
                    _interp_y = std::make_unique<spatial_group_type>(node_mode::Gauss, 1);
                }
                else {
                    points_per_element_along_y = spatial_spec->polydeg_at(unique_spatial_group)[1] + 1;
                    _interp_y = std::make_unique<spatial_group_type>(spatial_spec->node_mode_at(unique_spatial_group)[1], points_per_element_along_y);
                }
                
                if (!dims_spec.z() || spatial_spec->polydeg_at(unique_spatial_group)[2] == 0) {
                    // the mesh's z-dimension is inactive, place a single Gauss node along it
                    points_per_element_along_z = 1;
                    _interp_z = std::make_unique<spatial_group_type>(node_mode::Gauss, 1);
                }
                else {
                    points_per_element_along_z = spatial_spec->polydeg_at(unique_spatial_group)[2] + 1;
                    _interp_z = std::make_unique<spatial_group_type>(spatial_spec->node_mode_at(unique_spatial_group)[2], points_per_element_along_z);
                }
                
                num_states_ = local_num_elements * points_per_element_along_x * points_per_element_along_y * points_per_element_along_z;

            }


            // allocate the general chunks
            {
                // time integration chunks
                this->_statedots.resize(num_states_, state_type{ 0. });
                this->_states.resize(num_states_, state_type{ 0. });

                // gradients chunk
                this->_gradients.resize(num_states_, gradient_type{ 0. });

                // source term chunks
                _sources.resize(num_states_, state_type{ 0. });

            }


            // element creation loop: create all elements, both the sender (the ones that
            // lay at an MPI_border) and the nonsender ones
            {
                _hexas.reserve(local_num_elements);
                this->elements.reserve(mpp.local_num_nonsender_elements());
#ifdef _MPI
                this->sender_elements.reserve(mpp.local_num_sender_elements());
#endif

                std::size_t first_integration_point = 0u;
                for (auto ecount = 0u; ecount < local_num_elements; ++ecount) {

                    std::size_t N;
                    std::size_t M;
                    std::size_t R;
                    const spatial_group_type *_interp_x_element;
                    const spatial_group_type *_interp_y_element;
                    const spatial_group_type *_interp_z_element;
                    if (!_with_variable_polydegs) {
                        // TEMP: points per element is the same for everyone, since
                        // all elements use the same spatial groups
                        N = points_per_element_along_x;
                        M = points_per_element_along_y;
                        R = points_per_element_along_z;
                        _interp_x_element = _interp_x.get();
                        _interp_y_element = _interp_y.get();
                        _interp_z_element = _interp_z.get();
                    }
                    else {
                        N = variable_polydegs_x.at(element_global_index_unchecked(ecount)) + 1u;
                        M = variable_polydegs_y.at(element_global_index_unchecked(ecount)) + 1u;
                        R = variable_polydegs_z.at(element_global_index_unchecked(ecount)) + 1u;
                        _interp_x_element = _interps_variable_polydegs_x.at(N - 1u).get();
                        _interp_y_element = _interps_variable_polydegs_y.at(M - 1u).get();
                        _interp_z_element = _interps_variable_polydegs_z.at(R - 1u).get();
                    }


                    // get the faces from the meshfile and build the Hexa mapping
                    const auto &element_global_index_ = element_global_index_unchecked(ecount); // we cannot call element_global_index until the container of elements is created...
                    const auto &element_info = mpp.meshfile().element_infos()[element_global_index_];

                    sixsides<Surface> surfaces([_interp_x_element, _interp_y_element, _interp_z_element, &element_info, &mpp](side s) -> Surface
                    {
                        if (element_info.face_flags[s]) {
                            // curved face, construct from points & surface nodes
                            // we'll force the polynomial degree of the surface to be
                            // equal to the element's one (curved surfaces MUST be
                            // defined with a degree <= to the solution's polynomial
                            // degree, see Kopriva's book, page 242)

                            // original surface given described by the meshfile
                            const auto surf_original = Surface(mpp.meshfile().surfaces_nodes_along_x(),
                                                               mpp.meshfile().surfaces_nodes_along_y(),
                                                               element_info.surface_points[s]);

                            // get the element's polydeg along the current face
                            const spatial_group_type *interp_x_face{ nullptr };
                            const spatial_group_type *interp_y_face{ nullptr };
                            switch (s) {
                            case side::front: case side::back:
                                interp_x_face = _interp_x_element;
                                interp_y_face = _interp_z_element;
                                break;

                            case side::bottom: case side::top:
                                interp_x_face = _interp_x_element;
                                interp_y_face = _interp_y_element;
                                break;

                            case side::right: case side::left:
                                interp_x_face = _interp_y_element;
                                interp_y_face = _interp_z_element;
                                break;

                            }

                            const bool surface_needs_adaptation = (mpp.meshfile().surfaces_nodes_along_x().size() > interp_x_face->num_points()) ||
                                                                  (mpp.meshfile().surfaces_nodes_along_y().size() > interp_y_face->num_points());

                            if (surface_needs_adaptation) {
                                // evaluate the original surface on the element's CGL nodes (stored in the "support_grid") to re-generate
                                // the surface with the element's polydeg.

                                // account for 2D meshes
                                static const vector nodes2d{ -1., 1. };

                                const auto &nodes_x = interp_x_face->num_points() > 1 ? interp_x_face->support_grid().points() : nodes2d;
                                const auto &nodes_y = interp_y_face->num_points() > 1 ? interp_y_face->support_grid().points() : nodes2d;

                                return Surface(nodes_x,
                                               nodes_y,
                                               surf_original(nodes_x, nodes_y));

                            }
                            else {
                                // the original surface is fine for direct use
                                return surf_original;
                            }

                        }
                        else {
                            // flat face, can be constructed from corner coordinates. These points are not
                            // written in the file, since they can be taken from the mesh nodes.
                            const auto corner_list = Hexamesh::side_corner_list(element_info, s);
                            const auto &southwest_corner = mpp.meshfile().nodes()[corner_list[0]];
                            const auto &southeast_corner = mpp.meshfile().nodes()[corner_list[1]];
                            const auto &northeast_corner = mpp.meshfile().nodes()[corner_list[2]];
                            const auto &northwest_corner = mpp.meshfile().nodes()[corner_list[3]];

                            return Surface(southwest_corner, southeast_corner, northeast_corner, northwest_corner);

                        }

                    });

                    _hexas.emplace_back(surfaces.front(),
                        surfaces.back(),
                        surfaces.bottom(),
                        surfaces.right(),
                        surfaces.top(),
                        surfaces.left());


                    // identify the element's domain, with respect to the global chunks (mesh states, statedots, and sources)
                    const auto total_points_element = N * M * R;
                    const auto last_integration_point = first_integration_point + total_points_element - 1;
                    const auto range_of_integration_points = range(first_integration_point, last_integration_point);

                    first_integration_point = last_integration_point + 1;


                    // emplace a new element in the appropriate container
#ifdef _MPI
                    const bool is_sender = !_is_nonsender[ecount];
#else
                    const bool is_sender = false;
#endif

                    this->template emplace_element<element_type>(is_sender,
                                                                 std::forward<AdditionalElementArgs>(additional_element_args)...,
                                                                 _hexas.back(),
                                                                 *_interp_x_element, *_interp_y_element, *_interp_z_element,
                                                                 _refs,
                                                                 _thermo,
                                                                 _frame_kinematics,
                                                                 make_view(this->_states, range_of_integration_points),
                                                                 make_view(this->_statedots, range_of_integration_points),
                                                                 make_view(this->_gradients, range_of_integration_points),
                                                                 make_const_view(_sources, range_of_integration_points),
                                                                 artificial_viscosity_slope, artificial_viscosity_bias);

                }

            }


            // evaluate sources and initial conditions for each element
            {
                evaluate_initial_conditions_and_source_terms(initial_state_spec,
                                                             source_fcn);
            }


            // prepare how we'll keep our account of the MPI_faces: each MPI_border will
            // have an ordered set of them. We store these sets in a map whose key is
            // the border's neighbouring rank
            std::unordered_map<int, mpi_faceset_type> mpi_borders_facesets;
#ifdef _MPI
            mpi_borders_facesets.reserve(MPI_process::get().group_size());
#endif


            // internal faces & non-periodic boundaries creation loop: we also exploit this loop
            // to gather info about the mpi_borders_facesets, for later use
            {
                for (auto ecount = 0u; ecount < local_num_elements; ++ecount) {

                    // get neighbours from the adjacency info
                    auto &element = retrieve_element(ecount);
                    const auto &element_global_index_ = element_global_index(ecount);
                    const auto &element_info = mpp.meshfile().element_infos()[element_global_index_];

                    // marks the sides of the element that become established
                    sixsides<bool> established_sides{ false };


                    // look for collapsed faces (the element could be a tetrahedron, a pyramid, a prism, etc).
                    // We will test if the coordinates/indices of the nodes that form it represent a collapsed
                    // face (southwest == northwest && southeast == northeast), or (southwest == southeast && northwest == northeast),
                    // or (southwest == southeast == northwest == northeast). In this case, connect a Dead_face to the element.
                    // The case (southwest == northeast || southeast == northwest)  makes the mesh ill-formed.
                    //
                    // NOTE: elements with collapsed faces always require Gauss nodes. I will not enforce this in any way, the user
                    // is completely responsible for it.
                    for (auto se : side_enumeration) {

                        // cycle if the side was established (leave this here, maybe we'll add a new loop before this)
                        if (established_sides[se]) {
                            continue;
                        }

                        const auto corner_list = side_corner_list(element_info, se);
                        const auto &southwest_corner = mpp.meshfile().nodes()[corner_list[0]];
                        const auto &southeast_corner = mpp.meshfile().nodes()[corner_list[1]];
                        const auto &northeast_corner = mpp.meshfile().nodes()[corner_list[2]];
                        const auto &northwest_corner = mpp.meshfile().nodes()[corner_list[3]];

                        // a helper to compare two Vector3d (the type of the corners)
                        static const auto eq_fp_v = [](const Vector3d &v1, const Vector3d &v2)
                        {
                            return eq_fp<scalar>(v1.x(), v2.x()) && eq_fp<scalar>(v1.y(), v2.y()) && eq_fp<scalar>(v1.z(), v2.z());
                        };

                        // (southwest == southeast == northwest == northeast)
                        bool is_collapsed_face = (corner_list[0] == corner_list[1] && corner_list[0] == corner_list[2] && corner_list[0] == corner_list[3]) ||
                                                 (eq_fp_v(southwest_corner, southeast_corner) && eq_fp_v(southwest_corner, northeast_corner) && eq_fp_v(southwest_corner, northwest_corner));

                        // (southwest == northwest && southeast == northeast)
                        is_collapsed_face = is_collapsed_face || (corner_list[0] == corner_list[3] && corner_list[1] == corner_list[2] && corner_list[0] != corner_list[2]) ||
                                                                 (eq_fp_v(southwest_corner, northwest_corner) && eq_fp_v(southeast_corner, northeast_corner) && !eq_fp_v(southwest_corner, northeast_corner));

                        // (southwest == northwest && southeast == northeast)
                        is_collapsed_face = is_collapsed_face || (corner_list[0] == corner_list[1] && corner_list[2] == corner_list[3] && corner_list[0] != corner_list[2]) ||
                                                                 (eq_fp_v(southwest_corner, southeast_corner) && eq_fp_v(northeast_corner, northwest_corner) && !eq_fp_v(southwest_corner, northeast_corner));

                        // ill-formed mesh (southwest == northeast || southeast == northwest)
                        const auto ill_formed = !is_collapsed_face && ((corner_list[0] == corner_list[2] || corner_list[1] == corner_list[3]) ||
                                                                      (eq_fp_v(southwest_corner, northeast_corner) || eq_fp_v(southeast_corner, northwest_corner)));
                        if (ill_formed) {
                            std::runtime_error excp("naiveDG::Hexamesh::build: while determining the collapsed faces, an invalid equality between face nodes was detected");
                            std::cerr << excp.what() << std::endl;
                            throw excp;
                        }

                        if (is_collapsed_face) {
                            null_face.connect_neighbour(&element, se);
                            element.connect_neighbouring_face(se, &null_face);
                            established_sides[se] = true;
                        }

                    }


                    // visit all the neighbours and all the sides in order to establish the faces
                    // that we'll have to build.
                    const auto list_of_neighbours = mpp.mesh_partitioner().list_of_neighbours(element_global_index_);
                    for (auto ncount = 0u; ncount < list_of_neighbours.size(); ++ncount) {

                        const auto &neighbour_global_index = list_of_neighbours[ncount];

                        try_create_internal_face(mpi_borders_facesets,
                            established_sides,
                            element, element_info, element_global_index_,
                            neighbour_global_index,
                            mpp.mesh_partitioner(), mpp.meshfile());

                    }


                    // after creating the collapsed and internal faces, loop the faces of the element and create
                    // the necessary non-periodic boundaries
                    for (auto s : side_enumeration) {

                        // cycle if the side was established
                        if (established_sides[s]) {
                            continue;
                        }

                        // cycle if the side is not a domain boundary
                        const auto &side_name = element_info.boundarynames[s];
                        if (side_name == Meshfile::not_a_domain_boundary) {
                            continue;
                        }

                        // if this is a non-periodic situation, we can create an External and
                        // a Boundary_face
                        const auto bc = bc_spec.find(side_name);
                        if (bc == bc_spec.end()) {
                            std::runtime_error excp("naiveDG::Hexamesh::build: domain boundary \"" + side_name + "\" has not been assigned a boundary condition type. "
                                "Check the input bc_specification.");
                            std::cerr << excp.what() << std::endl;
                            throw excp;
                        }

                        if (!bc->second->is_periodic()) {
                            emplace_nonperiodic_boundary(bc->second.get(), element, s);
                            established_sides[s] = true;

                            // increment our boundary face census
                            _domain_boundaries_info[side_name].list_of_elements.emplace_back(ecount);                      // the local index of the current element
                            _domain_boundaries_info[side_name].sides_of_elements.emplace_back(s);                          // its side
                            _domain_boundaries_info[side_name].list_of_externals.emplace_back(this->externals.size() - 1); // the local index of the new external we've just emplaced (see emplace_nonperiodic_boundary())
                            _domain_boundaries_info[side_name].list_of_faces.emplace_back(this->faces.size() - 1);         // the local index of the new face we've just emplaced (see emplace_nonperiodic_boundary())

                        }

                    }


                }


                // resize the null_face so that it has a sufficient number of points (which will be equal to
                // max(number of side points of the elements that are connected to it))
                null_face.resize();

            }


            // periodic faces creation loop: skip if no periodic bc's were specified.
            // we also exploit this loop to gather info about the mpi_borders_facesets,
            // for later use
            {
                if (!mpp.periodic_adjacency_generator().empty()) {
                    periodic_faces_creation_loop(mpi_borders_facesets, mpp.periodic_adjacency_generator(), mpp.mesh_partitioner(),
                        mpp.periodic_elements_local_indices(),
                        bc_spec, mpp.meshfile());
                }
            }


            // shrink_to_fit all the containers that have been growing
            // without an inaugural reserve()
            {
                this->faces.shrink_to_fit();
                this->externals.shrink_to_fit();

                // same for the boundary info containers
                for (auto &&dbinfo : _domain_boundaries_info) {
                    dbinfo.second.list_of_elements.shrink_to_fit();
                    dbinfo.second.sides_of_elements.shrink_to_fit();
                    dbinfo.second.list_of_faces.shrink_to_fit();
                    dbinfo.second.list_of_externals.shrink_to_fit();

                    // get the integer size for future omp loops
                    dbinfo.second.size = static_cast<int>(dbinfo.second.list_of_elements.size());
                }

            }


            // MPI_borders creation loop
            {
                mpi_borders_creation_loop(mpi_borders_facesets, mpp.mesh_partitioner(), mpp.meshfile());
            }


            // set time solver
            _solver = Solver<state_type>::make(solver_opt);

            if (is_implicit(solver_opt)) {
                // prepare to calculate the mesh jacobian (numerical jacobian by finite differences), start by
                // copying the input options
                _numjac.define(jac_opts.numjac_dx0,
                               jac_opts.numjac_finite_difference_formula,
                               jac_opts.linear_solver,
                               jac_opts.preconditioner,
                               jac_opts.num_Krylov_directions,
                               jac_opts.apply_linsolve_Knoll_trick);

                // allocate the numjac storage
                _numjac.resize(*this, mpp.mesh_colorer(), num_states_);

                // see if we want local timestepping. We only support it in implicit methods
                _local_timestepping.off = !num_opts.use_local_timestepping;
                _local_timestepping.mode = num_opts.local_timestepping_mode;
                if (num_opts.max_local_timestep_factor < 1.) {
                    std::runtime_error excp("naiveDG::Hexamesh::build: invalid numerical option max_local_timestep_factor. It cannot be less than one.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
                _local_timestepping.inv_max_local_timestep_factor = 1. / num_opts.max_local_timestep_factor;


                if (num_opts.use_residual_smoothing) {
                    if (_with_variable_polydegs) {
                        throw std::runtime_error("use_residual_smoothing VARIABLE POLYDEGS NOT SUPPORTED HERE");
                    }

                    // residual smoothing TEMP: we only support p-uniform meshes for now, so we only need 1 smoother matrix
                    _residual_smoothing_matrix = implicit_laplacian_smoother(num_opts.residual_smoothing_factor,
                                                                             points_per_element_along_x,
                                                                             points_per_element_along_y,
                                                                             points_per_element_along_z);
                }

                // set parameters for the implicit solver... 
                // TEMP: for now we only have one, so...
                auto &implicit_solver = dynamic_cast<Steady_state_implicit_Euler<state_type> &>(*_solver.get()); // TEMP

                implicit_solver.parameters(jac_opts.min_linsolve_relative_tolerance,
                                           jac_opts.max_linsolve_relative_tolerance,
                                           jac_opts.update_linsolve_relative_tolerance,
                                           jac_opts.linsolve_absolute_tolerance,
                                           jac_opts.max_linsolve_iters,
                                           jac_opts.linsolve_damping_factor,
                                           num_opts.use_local_timestepping,
                                           jac_opts.recycle,
                                           jac_opts.recycle_preconditioner,
                                           jac_opts.reject_failed_recycled_steps,
                                           jac_opts.min_convergence_factor_to_recycle,
                                           num_opts.use_residual_smoothing);

            }
            else {
                if (num_opts.use_local_timestepping) {
                    std::runtime_error excp("naiveDG::Hexamesh::build: local timestepping is only supported for implicit time solvers.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
                if (num_opts.use_residual_smoothing) {
                    std::runtime_error excp("naiveDG::Hexamesh::build: residual smoothing is only supported for implicit time solvers.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

            }


#ifdef _DEBUG
            // assign id's to all of the mesh components
            {
                auto ecount = 0u;
                for (auto &&e : this->elements) { e.id(ecount); ++ecount; }

#ifdef _MPI
                for (auto &&e : this->sender_elements) { e.id(ecount); ++ecount; }
#endif

                auto fcount = 0u;
                for (auto &&f : this->faces) { f->id(fcount); ++fcount; }

                auto excount = 0u;
                for (auto &&ex : this->externals) { ex->id(excount); ++excount; }

#ifdef _MPI
                for (auto &&bor : this->borders) {
                    for (auto fbcount = 0u; fbcount < bor.num_faces(); ++fbcount) {
                        bor.face_id(fbcount, fbcount);
                    }
                }
#endif

            }
#endif

            // stop timing & logout
            const auto cpu_wtime = Timer::stop(wtbegin);
            if_constexpr (log_build) {
                Console_logger::get() << "naiveDG::Hexamesh: done in " << cpu_wtime << " seconds." << std::endl;
            }

        }


        //
        // build() helper routines
        //

        std::size_t element_global_index_unchecked(std::size_t local_index) const
        {
#ifndef _MPI
                return local_index;
#else
                return _local_element_list[local_index];
#endif
        }

        const element_type& retrieve_element(std::size_t local_index) const
        {
            // retrieves the element with the queried local index from
            // the element container to which it belongs
#ifndef _MPI
            return this->elements[local_index];

#else
            const auto &container_index = _elements_container_positions[local_index];

            return _is_nonsender[local_index] ? this->elements[container_index] : this->sender_elements[container_index];
#endif

        }

        element_type& retrieve_element(std::size_t local_index)
        {
            return const_cast<element_type &>(static_cast<const Hexamesh *>(this)->retrieve_element(local_index));
        }

        virtual void emplace_nonperiodic_boundary(const bc_description *bc_description,
                                                  element_holder_type &current_element, side current_element_side) noexcept(false)
        {
            //
            // We have to create an external an a boundary_face at the side of the current element. This function
            // can be overriden by child meshes that work with other bc's.
            //

            if (const auto *bif = dynamic_cast<const inflow_bc_description *>(bc_description)) {
                if (const auto *bff = dynamic_cast<const farfield_Riemann_bc_description *>(bif)) {
                    this->externals.emplace_back(std::make_unique<farfield_Riemann_bc>(_thermo, _refs, bff->density, bff->pressure, bff->Mach, bff->aoa_deg, bff->aos_deg));
                    this->faces.emplace_back(std::make_unique<boundary_face_type<farfield_Riemann_bc>>(current_element, current_element_side, *this->externals.back(), _thermo, _penalty_sigma0));
                }
                else {
                    this->externals.emplace_back(std::make_unique<inflow_bc>(_thermo, _refs, bif->density, bif->pressure, bif->Mach, bif->aoa_deg, bif->aos_deg));
                    this->faces.emplace_back(std::make_unique<boundary_face_type<inflow_bc>>(current_element, current_element_side, *this->externals.back(), _thermo, _penalty_sigma0));
                }

            }
            else if (const auto *bof = dynamic_cast<const outflow_bc_description *>(bc_description)) {
                this->externals.emplace_back(std::make_unique<outflow_bc>(_thermo, _refs, bof->pressure));
                this->faces.emplace_back(std::make_unique<boundary_face_type<outflow_bc>>(current_element, current_element_side, *this->externals.back(), _thermo, _penalty_sigma0));

            }
            else if (dynamic_cast<const symmetry_bc_description *>(bc_description)) {
                // the symmetry bc is just an Euler wall for which wall_velocity can only be zero.
                this->externals.emplace_back(std::make_unique<Euler_wall_bc>(_thermo, _refs, Vector3d::zeros()));
                this->faces.emplace_back(std::make_unique<boundary_face_type<Euler_wall_bc>>(current_element, current_element_side, *this->externals.back(), _thermo, _penalty_sigma0));

            }
            else if (const auto *bew = dynamic_cast<const Euler_wall_bc_description *>(bc_description)) {
                this->externals.emplace_back(std::make_unique<Euler_wall_bc>(_thermo, _refs, bew->wall_velocity));
                this->faces.emplace_back(std::make_unique<boundary_face_type<Euler_wall_bc>>(current_element, current_element_side, *this->externals.back(), _thermo, _penalty_sigma0));

            }
            else if (const auto *baw = dynamic_cast<const adiabatic_wall_bc_description *>(bc_description)) {
                this->externals.emplace_back(std::make_unique<adiabatic_wall_bc>(_thermo, _refs, baw->wall_velocity));
                this->faces.emplace_back(std::make_unique<boundary_face_type<adiabatic_wall_bc>>(current_element, current_element_side, *this->externals.back(), _thermo, _penalty_sigma0));

            }
            else if (const auto *biw = dynamic_cast<const isothermal_wall_bc_description *>(bc_description)) {
                this->externals.emplace_back(std::make_unique<isothermal_wall_bc>(_thermo, _refs, biw->wall_temperature, biw->wall_velocity));
                this->faces.emplace_back(std::make_unique<boundary_face_type<isothermal_wall_bc>>(current_element, current_element_side, *this->externals.back(), _thermo, _penalty_sigma0));

            }
            else if (dynamic_cast<const dead_bc_description *>(bc_description)) {
                // a special boundary that is just a "Dead_face". Note that we do a "null_face.resize()" after the boundaries creation loop
                null_face.connect_neighbour(&current_element, current_element_side);
                current_element.connect_neighbouring_face(current_element_side, &null_face);

            }
            else if (dynamic_cast<const inner_state_bc_description *>(bc_description)) {
                this->externals.emplace_back(std::make_unique<inner_state_bc>());
                this->faces.emplace_back(std::make_unique<boundary_face_type<inner_state_bc> >(current_element, current_element_side, *this->externals.back(), _thermo, _penalty_sigma0));

            }
            else if (dynamic_cast<const Dirichlet_bc_description *>(bc_description)) {
                // for the Dirichlet bc, we evaluate the initial state along the boundary (by interpolating it),
                // and that will be our prescribed state value
                const auto &element_states = current_element.states();

                const auto &N = current_element.interp_x().num_points();
                const auto &M = current_element.interp_y().num_points();
                const auto &R = current_element.interp_z().num_points();

                switch (current_element_side) {
                case side::front: case side::back: {
                    std::vector<state_type> bcstates(N * R, state_type{ 0. });
                    const auto &l_y = current_element_side == side::front ? current_element.interp_y().l_m() : current_element.interp_y().l_p();
                    for (auto k = 0u; k < R; ++k) {
                        for (auto j = 0u; j < M; ++j) {
                            for (auto i = 0u; i < N; ++i) {
                                bcstates[i + k * N] += l_y[j] * element_states[i + N * (j + M * k)];
                            }
                        }
                    }

                    this->externals.emplace_back(std::make_unique<Dirichlet_bc>(std::move(bcstates), N, R, _projector));

                    break;
                }
                case side::bottom: case side::top: {
                    std::vector<state_type> bcstates(N * M, state_type{ 0. });
                    const auto &l_z = current_element_side == side::bottom ? current_element.interp_z().l_m() : current_element.interp_z().l_p();
                    for (auto k = 0u; k < R; ++k) {
                        for (auto j = 0u; j < M; ++j) {
                            for (auto i = 0u; i < N; ++i) {
                                bcstates[i + j * N] += l_z[k] * element_states[i + N * (j + M * k)];
                            }
                        }
                    }

                    this->externals.emplace_back(std::make_unique<Dirichlet_bc>(std::move(bcstates), N, M, _projector));

                    break;
                }
                case side::right: case side::left: {
                    std::vector<state_type> bcstates(M * R, state_type{ 0. });
                    const auto &l_x = current_element_side == side::right ? current_element.interp_x().l_p() : current_element.interp_x().l_m();
                    for (auto k = 0u; k < R; ++k) {
                        for (auto j = 0u; j < M; ++j) {
                            for (auto i = 0u; i < N; ++i) {
                                bcstates[j + k * M] += l_x[i] * element_states[i + N * (j + M * k)];
                            }
                        }
                    }

                    this->externals.emplace_back(std::make_unique<Dirichlet_bc>(std::move(bcstates), M, R, _projector));

                    break;
                }
                }

                this->faces.emplace_back(std::make_unique<boundary_face_type<Dirichlet_bc>>(current_element, current_element_side, *this->externals.back(), _thermo, _penalty_sigma0));

            }
            else {
                std::runtime_error excp("naiveDG::Hexamesh::create_nonperiodic_boundary: invalid boundary description type.");
                std::cerr << excp.what() << std::endl;
                throw excp;

            }

        }


    private:

        void evaluate_initial_conditions_and_source_terms(const Initialization_callable<state_type> &initial_state_fcn,
                                                          const Initialization_callable<state_type> &source_fcn)
        {
            //
            // Evaluates the supplied source terms and the initial conditions, when all of them are Initialization_callables
            //

            // if sources are zero, we'll skip their evaluation
            const auto sources_need_evaluation = !dynamic_cast<const Zero_source<state_type> *>(&source_fcn);

            const auto local_num_elements = this->num_elements();

            auto q = this->_states.begin();
            auto s = _sources.begin();
            for (auto ecount = 0u; ecount < local_num_elements; ++ecount) {
                const auto &e = retrieve_element(ecount);

                const auto &N = e.interp_x().num_points();
                const auto &M = e.interp_y().num_points();
                const auto &R = e.interp_z().num_points();


                // evaluate the state and source fields at the element's common grid
                const auto &coords = e.coordinates();

                for (auto k = 0u; k < R; ++k) {
                    for (auto j = 0u; j < M; ++j) {
                        for (auto i = 0u; i < N; ++i) {
                            const auto point = coords[i + N * (j + M * k)] * ternary_constexpr<nondimensional>(_refs.L, 1.); // supplied initial condition and source functions are dimensional

                            *q = initial_state_fcn(point.x(), point.y(), point.z());
                            if_constexpr (nondimensional) {
                                *q = *q / _refs;
                            }
                            ++q;

                            if (sources_need_evaluation) {
                                *s = source_fcn(point.x(), point.y(), point.z());
                                if_constexpr (nondimensional) {
                                    *s = (*s / _refs) / _refs.t;
                                }
                                ++s;
                            }

                        }
                    }
                }

            }


        }

        void evaluate_initial_conditions_and_source_terms(const Mesh_restarter &mesh_restarter,
                                                          const Initialization_callable<state_type> &source_fcn)
        {
            //
            // Evaluates the supplied source terms and the initial conditions, when the initial conditions are given through a Mesh_restarter
            //

            // if all sources are zero, we'll skip their evaluation
            const auto sources_need_evaluation = !dynamic_cast<const Zero_source<state_type> *>(&source_fcn);

            const auto local_num_elements = this->num_elements();

            auto q = this->_states.begin();
            auto s = _sources.begin();
            for (auto ecount = 0u; ecount < local_num_elements; ++ecount) {
                const auto &e = retrieve_element(ecount);

                const auto &N = e.interp_x().num_points();
                const auto &M = e.interp_y().num_points();
                const auto &R = e.interp_z().num_points();


                // retrieve the element's states from the Mesh_restarter, adapted to its polynomial degree, and assign them to the
                // states global chunk
                {
                    const auto element_states = mesh_restarter.states_of_element<state_type>(element_global_index(ecount), e.interp_x(), e.interp_y(), e.interp_z());

                    std::copy(element_states.cbegin(), element_states.cend(), q);
                    q += N * M * R; // element_states.size() will be == N * M * R

                }


                // evaluate the source fields at the element's common grid
                if (sources_need_evaluation) {
                    const auto &coords = e.coordinates();

                    for (auto k = 0u; k < R; ++k) {
                        for (auto j = 0u; j < M; ++j) {
                            for (auto i = 0u; i < N; ++i) {
                                const auto point = coords[i + N * (j + M * k)] * ternary_constexpr<nondimensional>(_refs.L, 1.); // supplied source functions are dimensional

                                *s = source_fcn(point.x(), point.y(), point.z());
                                if_constexpr (nondimensional) {
                                    *s = (*s / _refs) / _refs.t;
                                }
                                ++s;

                            }
                        }
                    }

                }

            }


        }

        void evaluate_initial_conditions_and_source_terms(const std::tuple<const Mesh_restarter &, const Initialization_callable<state_type> &> &ic_spec,
                                                          const Initialization_callable<state_type> &source_fcn)
        {
            //
            // Evaluates the supplied source terms and the initial conditions, when the initial conditions are a mesh_restarter + an initial condition
            // for the states that the Mesh_restarter does not have.
            //

            // the mesh restarter
            const auto &mesh_restarter = std::get<0>(ic_spec);
            const auto state_size_in_mesh_restarter = mesh_restarter.written_state_size();


            // the field(x, y, z) for the remaining states
            const auto &initial_state_fcn = std::get<1>(ic_spec);


            // if all sources are zero, we'll skip their evaluation
            const auto sources_need_evaluation = !dynamic_cast<const Zero_source<state_type> *>(&source_fcn);

            const auto local_num_elements = this->num_elements();

            auto q = this->_states.begin();
            auto s = _sources.begin();
            for (auto ecount = 0u; ecount < local_num_elements; ++ecount) {
                const auto &e = retrieve_element(ecount);

                const auto &N = e.interp_x().num_points();
                const auto &M = e.interp_y().num_points();
                const auto &R = e.interp_z().num_points();


                // retrieve the element's states from the Mesh_restarter, adapted to its polynomial degree, and assign them to the
                // states global chunk.
                {
                    const auto element_states = mesh_restarter.template states_of_element<state_type>(element_global_index(ecount), e.interp_x(), e.interp_y(), e.interp_z());

                    std::copy(element_states.cbegin(), element_states.cend(), q);

                }

                // evaluate the state and source fields at the element's common grid
                const auto &coords = e.coordinates();
                for (auto k = 0u; k < R; ++k) {
                    for (auto j = 0u; j < M; ++j) {
                        for (auto i = 0u; i < N; ++i) {
                            const auto point = coords[i + N * (j + M * k)] * ternary_constexpr<nondimensional>(_refs.L, 1.); // supplied source functions are dimensional

                            if (sources_need_evaluation) {
                                *s = source_fcn(point.x(), point.y(), point.z());
                                if_constexpr (nondimensional) {
                                    *s = (*s / _refs) / _refs.t;
                                }
                                ++s;
                            }

                            // evaluate the trailing states that were not present in the Mesh_restarter
                            auto q_rest = initial_state_fcn(point.x(), point.y(), point.z());
                            if_constexpr (nondimensional) {
                                q_rest = q_rest / _refs;
                            }
                            for (auto scount = state_size_in_mesh_restarter; scount < state_type::size; ++scount) {
                                (*q)[scount] = q_rest[scount];
                            }
                            ++q;
                        }
                    }
                }

            }


        }

        void try_create_internal_face(std::unordered_map<int, mpi_faceset_type> &mpi_borders_facesets,
                                      sixsides<bool> &element_established_sides,
                                      element_type &element,
                                      const Meshfile::element_info &element_info,
                                      std::size_t element_global_index_,
                                      std::size_t neighbour_global_index,
                                      const Mesh_partitioner &mprt,
                                      const Meshfile &meshfile)
        {

#ifndef _MPI
            (void)mpi_borders_facesets;
            (void)mprt;
            static constexpr bool neighbour_lives_here = true;

#else
            // see if the neighbour lives inside this partition
            const bool neighbour_lives_here = (mprt.elements_partition()[neighbour_global_index] == MPI_process::get().rank());
#endif

            // fetch the info we need about the neighbour we're considering
            const auto &neighbour_info = meshfile.element_infos()[neighbour_global_index];


            if (neighbour_lives_here && (element_global_index_ < neighbour_global_index)) {
                // create an internal face only if it was not already created: we control this by
                // only creating it if the neighbour's index is greater than the element's one,
                // this is like traversing a symmetric table of connections.
                // The current element will be the "minus" element.

                // get the neighbour's local index
                const auto neighbour_local_index = element_local_index(neighbour_global_index);

                // identify their common side
                side element_side, neighbour_side;
                bool found;
                std::tie(element_side, neighbour_side, found) = identify_common_side(element_info, neighbour_info, element_established_sides);

                if (!found) {
                    // common side not found, maybe because it has been previously established (for example, as a collapsed face). At least
                    // check that both elements are neighbours, if not, the mesh is ill-formed.
                    std::tie(std::ignore, std::ignore, found) = identify_common_side(element_info, neighbour_info, element_established_sides, true);
                    if (!found) {
                        std::runtime_error excp("naiveDG::Hexamesh::try_create_internal_face: this routine should only be called for pairs of neighbouring elements. "
                                                "The mesh specification could be ill-formed");
                        std::cerr << excp.what() << std::endl;
                        throw excp;
                    }

                    // return since we don't need an internal face here, the side was already well established
                    return;
                }

                // gather variables
                auto &plus_element = retrieve_element(neighbour_local_index);
                const auto &plus_element_info = neighbour_info;
                const auto &side_of_the_plus_element = neighbour_side;

                auto &minus_element = element;
                const auto &minus_element_info = element_info;
                const auto &side_of_the_minus_element = element_side;

                // corners of the minus element side, with his order
                const auto minus_face_corner_list = side_corner_list(minus_element_info, side_of_the_minus_element);

                // corners of the plus neighbour side, with his order
                const auto plus_face_corner_list = side_corner_list(plus_element_info, side_of_the_plus_element);

                // emplace the new internal face
                emplace_internal_face(minus_element, side_of_the_minus_element, minus_face_corner_list,
                                      plus_element, side_of_the_plus_element, plus_face_corner_list);


            }
#ifdef _MPI
            else if (!neighbour_lives_here) {
                // there will be an MPI face between them, increment the  mpi_faces_set that
                // corresponds to his partition for later use
                const int his_rank = static_cast<int>(mprt.elements_partition()[neighbour_global_index]);

                // identify their common side
                side element_side, neighbour_side;
                bool found;
                std::tie(element_side, neighbour_side, found) = identify_common_side(element_info, neighbour_info, element_established_sides);

                if (!found) {
                    // common side not found, maybe because it has been previously established (for example, as a collapsed face). At least
                    // check that both elements are neighbours, if not, the mesh is ill-formed.
                    std::tie(std::ignore, std::ignore, found) = identify_common_side(element_info, neighbour_info, element_established_sides, true);
                    if (!found) {
                        std::runtime_error excp("naiveDG::Hexamesh::try_create_internal_face: this routine should only be called for pairs of neighbouring elements. "
                                                "The mesh specification could be ill-formed");
                        std::cerr << excp.what() << std::endl;
                        throw excp;
                    }

                    // return since we don't need an internal face here, the side was already well established
                    return;
                }

                // increment the info we have about MPI borders & faces
                increment_mpi_face_info(mpi_borders_facesets,
                                        element_global_index_, element_side,
                                        neighbour_global_index, neighbour_side,
                                        his_rank, false);

            }
#endif

        }

        void emplace_internal_face(element_type &minus_neighbour, side side_of_the_minus_neighbour, const std::array<std::size_t, 4> &minus_face_corner_list,
                                   element_type &plus_neighbour, side side_of_the_plus_neighbour, const std::array<std::size_t, 4> &plus_face_corner_list)
        {

            // get the relative orientation: the minus neighbour defines the face
            static constexpr bool minus_neighbour_is_transposed = false;
            static constexpr bool minus_neighbour_is_reversed_along_x = false;
            static constexpr bool minus_neighbour_is_reversed_along_y = false;

#ifdef _MSC_VER
            bool plus_neighbour_is_transposed;
            bool plus_neighbour_is_reversed_along_x;
            bool plus_neighbour_is_reversed_along_y;
            std::tie(plus_neighbour_is_transposed,
                plus_neighbour_is_reversed_along_x,
                plus_neighbour_is_reversed_along_y)
#else
            const auto [plus_neighbour_is_transposed,
                plus_neighbour_is_reversed_along_x,
                plus_neighbour_is_reversed_along_y]
#endif
                = get_internal_face_relative_orientation(minus_face_corner_list, plus_face_corner_list);


            // create the internal face: if both elements are correctly aligned and share their
            // spatial_groups along the face, it is safe to use a conforming face, since they
            // are being forced to always have the same polynomial degree. Else, we'll use a
            // Pmortar_face (maybe now they have the same polynomial degree, but future p-adaptations could
            // change that).
            const auto quadras_minus = minus_neighbour.interp(side_of_the_minus_neighbour);
            const auto quadras_plus = plus_neighbour.interp(side_of_the_plus_neighbour);

            const bool safely_conforming = (!plus_neighbour_is_transposed &&
                                           &std::get<0>(quadras_minus) == &std::get<0>(quadras_plus) &&
                                           &std::get<1>(quadras_minus) == &std::get<1>(quadras_plus)) ||
                                           (plus_neighbour_is_transposed &&
                                            &std::get<0>(quadras_minus) == &std::get<1>(quadras_plus) &&
                                            &std::get<1>(quadras_minus) == &std::get<0>(quadras_plus));

            if (safely_conforming) {
                this->faces.emplace_back(std::make_unique<conforming_face_type>(minus_neighbour, side_of_the_minus_neighbour,
                                                                                minus_neighbour_is_transposed, minus_neighbour_is_reversed_along_x, minus_neighbour_is_reversed_along_y,
                                                                                plus_neighbour, side_of_the_plus_neighbour,
                                                                                plus_neighbour_is_transposed, plus_neighbour_is_reversed_along_x, plus_neighbour_is_reversed_along_y,
                                                                                _thermo, _penalty_sigma0));

            }
            else {
                this->faces.emplace_back(std::make_unique<pmortar_face_type>(minus_neighbour, side_of_the_minus_neighbour,
                                                                             minus_neighbour_is_transposed, minus_neighbour_is_reversed_along_x, minus_neighbour_is_reversed_along_y,
                                                                             plus_neighbour, side_of_the_plus_neighbour,
                                                                             plus_neighbour_is_transposed, plus_neighbour_is_reversed_along_x, plus_neighbour_is_reversed_along_y,
                                                                             _projector,
                                                                             _thermo, _penalty_sigma0));

            }

        }


        static std::array<std::size_t, 4> side_corner_list(const Meshfile::element_info &element_info, side element_side)
        {
            // returns the list of corners of the queried side of an element
            const auto vf = Hexa::vertices_of_face(element_side);
            return std::array<std::size_t, 4>{ element_info.corner_list[vf[0]],
                                               element_info.corner_list[vf[1]],
                                               element_info.corner_list[vf[2]],
                                               element_info.corner_list[vf[3]] };
        }

        static std::tuple<side, side, bool> identify_common_side(const Meshfile::element_info &element_info,
                                                                 const Meshfile::element_info &neighbour_info,
                                                                 sixsides<bool> &element_established_sides, 
                                                                 bool force_search_all_sides = false)
        {
            //
            // Identifies the common side between an element and its neighbour, neglecting the
            // already established sides (if force_search_all_sides is false, else, it will not 
            // neglect the established sides), and updating the established sides when the common
            // side is found. Returns [element_side, neighbour_side, found]
            //

            // loop the element's sides
            for (auto se : side_enumeration) {

                if (element_established_sides[se] && !force_search_all_sides) {
                    continue;
                }

                const auto vf_el = Hexa::vertices_of_face(se);
                const auto el_corners = std::set<std::size_t>{ element_info.corner_list[vf_el[0]],
                                                               element_info.corner_list[vf_el[1]],
                                                               element_info.corner_list[vf_el[2]],
                                                               element_info.corner_list[vf_el[3]] };


                // loop the neighbour's sides and compare the corner indices
                for (auto sn : side_enumeration) {

                    const auto vf_ne = Hexa::vertices_of_face(sn);
                    const auto ne_corners = std::set<std::size_t>{ neighbour_info.corner_list[vf_ne[0]],
                                                                   neighbour_info.corner_list[vf_ne[1]],
                                                                   neighbour_info.corner_list[vf_ne[2]],
                                                                   neighbour_info.corner_list[vf_ne[3]] };

                    if (el_corners == ne_corners) {
                        element_established_sides[se] = true;
                        return std::make_tuple(se, sn, true);
                    }

                }

            }

            // common side not found
            return std::make_tuple(side::front, side::front, false);

        }

        static std::tuple<bool, bool, bool> get_internal_face_relative_orientation(std::array<std::size_t, 4> minus_corner_list,
                                                                                   std::array<std::size_t, 4> plus_corner_list)
        {
            //
            // Returns [plus_neighbour_is_transposed, plus_neighbour_is_reversed_along_x, plus_neighbour_is_reversed_along_y] with respect to the
            // face orientation (which is defined by the minus neighbour)
            //

            // organize the corner lists in space-aware 2 x 2 col-major matrices (x varies along rows, y along cols),
            // by switching from a "southwest-southeast-northeast-northwest" ordering to a
            // "southwest-southeast-northwest-northeast" ordering
            std::swap(minus_corner_list[3], minus_corner_list[2]);
            std::swap(plus_corner_list[3], plus_corner_list[2]);


            // now compare them
            bool plus_neighbour_is_transposed = false;
            bool plus_neighbour_is_reversed_along_x = false;
            bool plus_neighbour_is_reversed_along_y = false;

            if (plus_corner_list != minus_corner_list) {

                static const auto check_if_revy = [](decltype(plus_corner_list) p, const decltype(minus_corner_list) &original) -> bool
                {
                    fliplr(p, 2, 2);
                    return p == original; // reversed along y?
                };

                static const auto check_if_revx_revy = [](decltype(plus_corner_list) p, const decltype(minus_corner_list) &original) -> std::tuple<bool, bool>
                {
                    bool rev_x = false;
                    bool rev_y = false;

                    flipud(p, 2, 2);
                    if (p == original) {
                        rev_x = true; // only reversed along x
                    }
                    else if (check_if_revy(p, original)) {
                        rev_x = true; // reversed along x and y
                        rev_y = true;
                    }
                    return std::make_tuple(rev_x, rev_y);

                };

                static const auto check_if_transp_revx_revy = [](decltype(plus_corner_list) p, const decltype(minus_corner_list) &original) -> std::tuple<bool, bool, bool>
                {
                    bool transp = false;
                    bool rev_x = false;
                    bool rev_y = false;

                    transpose(p, 2, 2);
                    if (p == original) {
                        transp = true; // only transposed
                    }
                    else {
                        std::tie(rev_x, rev_y) = check_if_revx_revy(p, original);
                        if (rev_x) {
                            transp = true; // transposed and reversed along x (and maybe also reversed along y, depends on result of previous call)
                        }
                        else {
                            rev_y = check_if_revy(p, original);
                            if (rev_y) {
                                transp = true; // transposed and reversed along y
                            }
                        }
                    }
                    return std::make_tuple(transp, rev_x, rev_y);

                };


                // check orientation
                std::tie(plus_neighbour_is_transposed,
                    plus_neighbour_is_reversed_along_x,
                    plus_neighbour_is_reversed_along_y) = check_if_transp_revx_revy(plus_corner_list, minus_corner_list);

                if (!plus_neighbour_is_transposed) {
                    std::tie(plus_neighbour_is_reversed_along_x,
                        plus_neighbour_is_reversed_along_y) = check_if_revx_revy(plus_corner_list, minus_corner_list);

                    if (!plus_neighbour_is_reversed_along_x) {
                        plus_neighbour_is_reversed_along_y = check_if_revy(plus_corner_list, minus_corner_list);
                    }

                }

                // if none are true, there must be an error in our algorithm
                if (!plus_neighbour_is_transposed && !plus_neighbour_is_reversed_along_x && !plus_neighbour_is_reversed_along_y) {
                    std::runtime_error excp("naiveDG::Hexamesh::check_face_orientation: algorithm failed.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }


            }

            return std::make_tuple(plus_neighbour_is_transposed, plus_neighbour_is_reversed_along_x, plus_neighbour_is_reversed_along_y);

        }

        void periodic_faces_creation_loop(std::unordered_map<int, mpi_faceset_type> &mpi_borders_facesets,
                                          const Periodic_adjacency_generator &padj, const Mesh_partitioner &mprt,
                                          const std::vector<std::size_t> &periodic_elements_local_indices,
                                          const bc_specification &bc_spec,
                                          const Meshfile &meshfile)
        {
            // for periodic bcs what we have to do is add internal faces
            // (conforming or pmortar, we'll see) between partnered elements.
            // Some of these faces could be MPI_faces, so we have to keep incrementing
            // the mpi_borders_facesets

            for (auto pecount : periodic_elements_local_indices) {

                // gather info about the element
                auto &element = retrieve_element(pecount);
                const auto &element_global_index_ = element_global_index(pecount);
                const auto &element_info = meshfile.element_infos()[element_global_index_];

                const auto list_of_periodic_neighbours = padj.list_of_periodic_neighbours(element_global_index_);
                const auto list_of_periodic_sides = padj.list_of_periodic_sides(element_global_index_);

                sixsides<bool> established_autosides{ false }; // used for elements periodically connected with themselves

                // loop the list of periodic neighbours
                for (auto pncount = 0u; pncount < list_of_periodic_neighbours.size(); ++pncount) {
                    const auto &periodic_neighbour_global_index = list_of_periodic_neighbours[pncount];

                    const auto element_periodic_side = static_cast<side>(list_of_periodic_sides[pncount]);

                    if (periodic_neighbour_global_index != element_global_index_) {
                        // the element is not paired with itself, try to create a periodic face between elements
                        try_create_periodic_face(mpi_borders_facesets,
                                                 element, element_info, element_global_index_, element_periodic_side,
                                                 periodic_neighbour_global_index,
                                                 padj, mprt, meshfile);

                    }
                    else if (!established_autosides[element_periodic_side]) {
                        // the element is periodically paired with itself, this can happen in small meshes or 2d ones.
                        // The best we can do is look in the general bc_specification to create the periodic face.

                        established_autosides[element_periodic_side] = true;

                        const auto &name_of_side = element_info.boundarynames[element_periodic_side];
                        const auto &name_of_other_side = static_cast<periodic_bc_description *>(bc_spec.at(name_of_side).get())->periodic_partner;

                        // find the side that is periodic with this one
                        side element_other_side{ static_cast<side>(0u) };
                        for (auto s : side_enumeration) {
                            if (element_info.boundarynames[s] == name_of_other_side) {
                                element_other_side = s;
                                break;
                            }
                        }
                        established_autosides[element_other_side] = true;

                        // emplace an internal face: we know that it is trivially oriented, and that it is conforming,
                        // since it connects an element with itself
                        this->faces.emplace_back(std::make_unique<conforming_face_type>(element, element_periodic_side, false, false, false,
                                                                                        element, element_other_side, false, false, false,
                                                                                        _thermo, _penalty_sigma0));

                    }

                }

            }

        }

        void try_create_periodic_face(std::unordered_map<int, mpi_faceset_type> &mpi_borders_facesets,
                                      element_type &element,
                                      const Meshfile::element_info &element_info,
                                      std::size_t element_global_index_,
                                      side element_side,
                                      std::size_t periodic_neighbour_global_index,
                                      const Periodic_adjacency_generator &padj,
                                      const Mesh_partitioner &mprt,
                                      const Meshfile &meshfile)
        {

#ifndef _MPI
            (void)mpi_borders_facesets;
            (void)mprt;
            static constexpr bool periodic_neighbour_lives_here = true;

#else
            // see if the neighbour lives inside this partition
            const auto periodic_neighbour_lives_here = (mprt.elements_partition()[periodic_neighbour_global_index] == MPI_process::get().rank());
#endif


            // fetch the global mesh info we need about the neighbour
            const auto &periodic_neighbour_info = meshfile.element_infos()[periodic_neighbour_global_index];


            if (periodic_neighbour_lives_here && (element_global_index_ < periodic_neighbour_global_index)) {
                // create an periodic face only if it was not already created: we control this by
                // only creating it if the neighbour's index is greater to the element's one,
                // this is like traversing a symmetric table of connections.

                // get the neighbour's local index
                const auto neighbour_local_index = element_local_index(periodic_neighbour_global_index);


                // get his periodic side in common with the current element
                const auto periodic_neighbour_side = identify_side_of_periodic_neighbour(element_global_index_, periodic_neighbour_global_index, padj);


                // create an internal face where the "plus" element is the periodic neighbour, and
                // the "minus" one is the current element
                auto &minus_element = element;
                const auto &minus_element_info = element_info;
                const auto &side_of_the_minus_element = element_side;

                auto &plus_element = retrieve_element(neighbour_local_index);
                const auto &plus_element_info = periodic_neighbour_info;
                const auto &side_of_the_plus_element = periodic_neighbour_side;

                // corners of the minus element side, with his order
                const auto minus_element_face_corner_list = side_corner_list(minus_element_info, side_of_the_minus_element);

                // calculate the transformation that converts the plus neighbour's corners into the minus neighbour's corners, but maintains the
                // plus neighbour's order
                const auto transformed_plus_element_face_corner_list = periodic_plus_element_face_corner_list(minus_element_info, side_of_the_minus_element,
                                                                                                              plus_element_info, side_of_the_plus_element,
                                                                                                              meshfile);

                // emplace the new internal face
                emplace_internal_face(minus_element, side_of_the_minus_element, minus_element_face_corner_list,
                                      plus_element, side_of_the_plus_element, transformed_plus_element_face_corner_list);

            }
#ifdef _MPI
            else if (!periodic_neighbour_lives_here) {
                // there will be an MPI face between them, increment the  mpi_faces_set that
                // corresponds to his partition for later use
                const int his_rank = static_cast<int>(mprt.elements_partition()[periodic_neighbour_global_index]);

                // get his periodic side in common with the current element
                const auto periodic_neighbour_side = identify_side_of_periodic_neighbour(element_global_index_, periodic_neighbour_global_index, padj);

                // increment the info we have about MPI borders & faces
                increment_mpi_face_info(mpi_borders_facesets,
                                        element_global_index_, element_side,
                                        periodic_neighbour_global_index, periodic_neighbour_side,
                                        his_rank,
                                        true);

            }
#endif

        }

        static side identify_side_of_periodic_neighbour(std::size_t current_element_global_index, std::size_t periodic_neighbour_global_index,
                                                        const Periodic_adjacency_generator &padj)
        {
            //
            // Identifies the periodic side that a periodic neighbour has in common with the current element
            //

            const auto his_list_of_periodic_neighbours = padj.list_of_periodic_neighbours(periodic_neighbour_global_index);
            const auto his_list_of_periodic_sides = padj.list_of_periodic_sides(periodic_neighbour_global_index);

            for (auto count = 0u; count < his_list_of_periodic_neighbours.size(); ++count) {

                if (his_list_of_periodic_neighbours[count] == current_element_global_index) {
                    return static_cast<side>(his_list_of_periodic_sides[count]);
                }

            }

            // we should never get here...
            std::runtime_error excp("naiveDG::Hexamesh::identify_side_of_periodic_neighbour: the two considered elements are not periodic neighbours.");
            std::cerr << excp.what() << std::endl;
            throw excp;


        }

        static std::array<std::size_t, 4> periodic_plus_element_face_corner_list(const Meshfile::element_info &minus_element_info, side side_of_the_minus_element,
                                                                                 const Meshfile::element_info &plus_element_info, side side_of_the_plus_element,
                                                                                 const Meshfile &meshfile)
        {
            //
            // For a periodic face, calculates the "transformed" corner list of the plus element: this is a description
            // of the list of corners of the plus element, but with the indices of the corresponding corners of the minus
            // neighbour. The order of the corners that the plus neighbour had is maintained, so that one can later check
            // their relative orientation.
            //

            // corners of the minus element side, with his order
            const auto minus_element_face_corner_list = side_corner_list(minus_element_info, side_of_the_minus_element);

            // corners of the plus neighbour side, with his order
            const auto plus_element_face_corner_list = side_corner_list(plus_element_info, side_of_the_plus_element);


            // get the coordinates and compare them
            using periodic_face_coords_type = Periodic_adjacency_generator::periodic_faces_coordinates_type;

            const auto minus_element_face_coordinates = periodic_face_coords_type{ &meshfile.nodes()[minus_element_face_corner_list[0]],
                                                                                   &meshfile.nodes()[minus_element_face_corner_list[1]],
                                                                                   &meshfile.nodes()[minus_element_face_corner_list[2]],
                                                                                   &meshfile.nodes()[minus_element_face_corner_list[3]] };

            const auto plus_element_face_coordinates = periodic_face_coords_type{ &meshfile.nodes()[plus_element_face_corner_list[0]],
                                                                                  &meshfile.nodes()[plus_element_face_corner_list[1]],
                                                                                  &meshfile.nodes()[plus_element_face_corner_list[2]],
                                                                                  &meshfile.nodes()[plus_element_face_corner_list[3]] };

#ifdef _MSC_VER
            bool match;
            std::array<std::size_t, 4> transformation;
            std::tie(match, transformation, std::ignore)
#else
            const auto [match, transformation, __ignore]
#endif
                = Periodic_adjacency_generator::compare_periodic_faces_coordinates(minus_element_face_coordinates,
                                                                                   plus_element_face_coordinates);

            // should never happen, but...
            if (!match) {
                std::runtime_error excp("naiveDG::Hexamesh::periodic_plus_corner_list: the two considered elements are not periodic neighbours.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            // transformed coordinate list: it has the indices of the corners of the minus element, but with the order of the plus element.
            const auto vf_m = Hexa::vertices_of_face(side_of_the_minus_element);
            const auto transformed_plus_face_corner_list = std::array<std::size_t, 4>{ minus_element_info.corner_list[vf_m[transformation[0]]],
                                                                                       minus_element_info.corner_list[vf_m[transformation[1]]],
                                                                                       minus_element_info.corner_list[vf_m[transformation[2]]],
                                                                                       minus_element_info.corner_list[vf_m[transformation[3]]] };

            return transformed_plus_face_corner_list;


        }

        static void increment_mpi_face_info(std::unordered_map<int, mpi_faceset_type> &mpi_borders_facesets,
                                            std::size_t inner_element_global_index, side inner_element_side,
                                            std::size_t outer_element_global_index, side outer_element_side,
                                            int outer_element_rank,
                                            bool periodic_connection)
        {
            //
            // Increments the info in the mpi_borders_facesets when the need for a new MPI_face
            // is identified (it will connect an "inner_element" that lives in this process with
            // an "outer_element" from another process). This is done in a sorted manner so
            // that the MPI_faces of two neighbouring processes will be created in the same order.
            //

#ifndef _MPI
            (void) mpi_borders_facesets;
            (void)inner_element_global_index;
            (void)inner_element_side;
            (void)outer_element_global_index;
            (void)outer_element_side;
            (void)outer_element_rank;
            (void)periodic_connection;

            return;

#else
            // sort everything so that when we create the MPI_faces they are equally created
            // in the other process
            std::size_t first_index, second_index;
            side first_side, second_side;

            if (outer_element_global_index < inner_element_global_index) {
                first_index = outer_element_global_index;
                first_side = outer_element_side;

                second_index = inner_element_global_index;
                second_side = inner_element_side;

            }
            else {
                first_index = inner_element_global_index;
                first_side = inner_element_side;

                second_index = outer_element_global_index;
                second_side = outer_element_side;

            }

            mpi_borders_facesets[outer_element_rank].emplace(typename mpi_faceset_type::value_type{ std::make_pair(first_index, first_side),
                                                                                                    std::make_pair(second_index, second_side), periodic_connection });
#endif
        }

        void mpi_borders_creation_loop(const std::unordered_map<int, mpi_faceset_type> &mpi_borders_facesets,
                                       const Mesh_partitioner &mprt,
                                       const Meshfile &meshfile)
        {
#ifndef _MPI
            (void)mpi_borders_facesets;
            (void)mprt;
            (void)meshfile;
            return;

#else
            const auto &p = MPI_process::get();

            this->borders.reserve(mpi_borders_facesets.size());
            for (const auto &border_info : mpi_borders_facesets) {

                // get the border's twin rank and faceset
                const auto &rank_of_twin = border_info.first;
                const auto &border_faceset = border_info.second;

                // emplace a new MPI_border
                this->borders.emplace_back(rank_of_twin, _projector);

                // reserve space for its faces
                this->borders.back().reserve_faces(border_faceset.size());

                // emplace its faces in an ordered manner
                for (const auto &face_info : border_faceset) {

                    const auto &first_element_global_index = std::get<0>(face_info).first;
                    const auto &second_element_global_index = std::get<1>(face_info).first;

                    const auto first_element_lives_here{ mprt.elements_partition()[first_element_global_index] == p.rank() };
                    const auto second_element_lives_here{ mprt.elements_partition()[second_element_global_index] == p.rank() };


                    std::size_t inner_element_local_index;
                    side side_of_the_inner_element;
                    bool inner_element_is_the_minus_neighbour;
                    bool inner_element_is_transposed;
                    bool inner_element_is_reversed_along_x;
                    bool inner_element_is_reversed_along_y;

                    if (first_element_lives_here && second_element_lives_here) {
                        // if we find both elements in the local list, there must be an error!
                        std::runtime_error excp("naiveDG::Hexamesh::mpi_borders_creation_loop: an MPI_face should never conect 2 elements that live on the same partition.");
                        std::cerr << excp.what() << std::endl;
                        throw excp;

                    }
                    else if (first_element_lives_here) {

                        // ensure that the second element lives in the other rank
                        if (mprt.elements_partition()[second_element_global_index] != rank_of_twin) {
                            std::runtime_error excp("naiveDG::Hexamesh::mpi_borders_creation_loop: the mesh is ill-formed, an element identified as laying at an MPI_border "
                                "does not belong to the partition where that MPI_border exists.");
                            std::cerr << excp.what() << std::endl;
                            throw excp;
                        }

                        // the first element is the inner element: we'll say that
                        // the first element defines the face orientation, for example.
                        const auto &inner_element_global_index = first_element_global_index;
                        const auto &outer_element_global_index = second_element_global_index;

                        inner_element_local_index = element_local_index(inner_element_global_index);

                        side_of_the_inner_element = std::get<0>(face_info).second;

                        inner_element_is_transposed = false;
                        inner_element_is_reversed_along_x = false;
                        inner_element_is_reversed_along_y = false;


                        // he is the "minus" neighbour of the face if his global index is the smaller one
                        inner_element_is_the_minus_neighbour = inner_element_global_index < outer_element_global_index;

                    }
                    else if (second_element_lives_here) {

                        // ensure that the first element lives in the other rank
                        if (mprt.elements_partition()[first_element_global_index] != rank_of_twin) {
                            std::runtime_error excp("naiveDG::Hexamesh::mpi_borders_creation_loop: the mesh is ill-formed, an element identified as laying at an MPI_border "
                                "does not belong to the partition where that MPI_border exists.");
                            std::cerr << excp.what() << std::endl;
                            throw excp;
                        }


                        // the second element is the inner element (and the "plus" neighbour
                        // of the face): we have to establish its orientation with respect to the
                        // first element, since it is the latter the one that defines the face
                        // orientation
                        const auto &inner_element_global_index = second_element_global_index;
                        const auto &outer_element_global_index = first_element_global_index;

                        inner_element_local_index = element_local_index(inner_element_global_index);

                        side_of_the_inner_element = std::get<1>(face_info).second;

                        const auto &side_of_the_outer_element = std::get<0>(face_info).second;

                        const auto &inner_element_info = meshfile.element_infos()[inner_element_global_index];
                        const auto &outer_element_info = meshfile.element_infos()[outer_element_global_index];


                        // corners of the outer element side, with his ordering
                        const auto outer_element_face_corner_list = side_corner_list(outer_element_info, side_of_the_outer_element);


                        // they can be periodic neighbours or be directly connected, we have to distinguish
                        // the case in order to know how to get the relative orientation. We already stored
                        // if the connection was periodic in the last member tuple
                        auto &periodic_connection = std::get<2>(face_info);

                        std::array<std::size_t, 4> inner_element_face_corner_list;
                        if (!periodic_connection) {
                            // standard corner list
                            inner_element_face_corner_list = side_corner_list(inner_element_info, side_of_the_inner_element);

                        }
                        else {
                            // we need the transformed corner list
                            inner_element_face_corner_list = periodic_plus_element_face_corner_list(outer_element_info, side_of_the_outer_element,
                                                                                                    inner_element_info, side_of_the_inner_element,
                                                                                                    meshfile);
                        }

                        // calculate relative orientation
                        std::tie(inner_element_is_transposed,
                            inner_element_is_reversed_along_x,
                            inner_element_is_reversed_along_y) = get_internal_face_relative_orientation(outer_element_face_corner_list,
                                                                                                        inner_element_face_corner_list);


                        // he is the "minus" neighbour of the face if his global index is the smaller one
                        inner_element_is_the_minus_neighbour = inner_element_global_index < outer_element_global_index;

                    }
                    else {
                        // if don't find anyone in the local list, there must be an error!
                        std::runtime_error excp("naiveDG::Hexamesh::mpi_borders_creation_loop: while creating an MPI_face, none of the candidate elements where found in the current partition.");
                        std::cerr << excp.what() << std::endl;
                        throw excp;

                    }

                    this->borders.back().template emplace_face<MPI_face_type>(retrieve_element(inner_element_local_index),
                                                                              side_of_the_inner_element,
                                                                              inner_element_is_the_minus_neighbour,
                                                                              inner_element_is_transposed, inner_element_is_reversed_along_x, inner_element_is_reversed_along_y,
                                                                              _thermo, _penalty_sigma0);

                }


            }
#endif

        }


        //
        // ODE private impl (jacobian routines)
        //

        linear_system_type define_associated_linear_system() const noexcept(false) override
        {
            //
            // Define the linear system we need. We only have a numerical jacobian.
            //

            // this function should always be called by
            // implicit solvers, but we'll check nonetheless...
            if (!is_implicit(_solver->id())) {
                std::runtime_error excp("naiveDG::Hexamesh::define_associated_linear_system: this function should only be called when using "
                    " an implicit time solver.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            // get the linear system especially taylored (preallocated, mainly)
            // for the jacobian we'll calculate
            auto linsys = numjac_linear_system();

            // set its linear solver & preconditioner
            linsys.solver_type(_numjac.linear_solver);
            linsys.preconditioner_type(_numjac.preconditioner);

            // decide if we want to use Knoll's trick
            if (_numjac.apply_linsolve_Knoll_trick) {
                linsys.apply_Knoll_trick();
            }

            // set the number of Krylov directions (if applicable)
            if (linsys.num_Krylov_directions_is_tunable()) {
                linsys.num_Krylov_directions(_numjac.num_Krylov_directions);
            }

            // set some options for efficiency, relevant to our "inverting the jacobian of a cfd mesh" scenario
            linsys.cfdcode_efficiency_options();

            if_constexpr (std::is_same<scalar, linear_system_scalar_type>::value) {
                // another efficiency tweak: make the linear system's rhs vector share memory with the _statedots vector
                linsys.replace_rhs_with_array(const_cast<linear_system_scalar_type *>(&this->_statedots[0][0]), this->_num_states * state_type::size);
            }

            return linsys;

        }


        void put_local_minus_inv_sample_times(linear_system_vector_type &minus_inv_sample_times_vector) const override
        {
            //
            // Shifts the matrix of the input linear system with the (-1. / dt)
            // that correspond to each state by separate (local timestepping
            // method). We trust the caller to pass a vector with the correct
            // size (== this->_num_states * state_type::size).
            //

            // we prefer to see the input "linear system vector" as a chunk of scalar values
            auto *const minus_inv_sample_times_chunk = linear_system_type::write_local_vector_as_chunk(minus_inv_sample_times_vector);


            // fill the chunk with the local (-1. / dt) corresponding to each of the elements
            // or their nodes, depending on the local timestep mode
            const auto nels = static_cast<int>(this->num_elements());

#define _LTS_FROM_ELEMENTS(_MODE) for (auto el = 0; el < nels; ++el) { \
                                      const auto &element = this->retrieve_element(el); \
                                      element.template put_minus_inv_sample_times<_MODE>(&minus_inv_sample_times_chunk[state_type::size * element.offset()], \
                                                                                         _local_timestepping.current_cfl_advection, \
                                                                                         _local_timestepping.current_cfl_diffusion); \
                                  }

            switch (_local_timestepping.mode) {
            case local_timestep_mode::per_node:
#pragma omp parallel for schedule (runtime)
                _LTS_FROM_ELEMENTS(local_timestep_mode::per_node)
                break;

            case local_timestep_mode::per_element:
#pragma omp parallel for schedule (runtime)
                _LTS_FROM_ELEMENTS(local_timestep_mode::per_element)
                break;

            }

#undef _LTS_FROM_ELEMENTS


            // now calculate the minimum timestep, which is given by min(minus_inv_sample_times_chunk)
            // sample times are repeated per statevar, so we can take state_type::size jumps
            const auto local_size = static_cast<int>(this->_num_states * state_type::size);
            scalar minus_inv_sample_times_min = std::numeric_limits<scalar>::max();
#ifndef _MSC_VER
#pragma omp parallel for schedule (static) reduction (min: minus_inv_sample_times_min)
            for (auto count = 0; count < local_size; count += state_type::size) {
                minus_inv_sample_times_min = std::min(minus_inv_sample_times_min, minus_inv_sample_times_chunk[count]);
            }

#else
            // Visual Studio 2015 does not support "min" reductions, so we'll do it by "double-checked locking"
#pragma omp parallel for schedule(static)
            for (auto count = 0; count < local_size; count += state_type::size) {
                const auto &val = minus_inv_sample_times_chunk[count];
                if (val < minus_inv_sample_times_min) {
#pragma omp critical
                    if (val < minus_inv_sample_times_min) minus_inv_sample_times_min = val;
                }
            }

#endif

#ifdef _MPI
            // do the MPI reduction, using Allreduce so that every MPI process gets the result
            scalar minus_inv_sample_times_global_min;
            MPI_Allreduce(&minus_inv_sample_times_min, &minus_inv_sample_times_global_min, MPI_MIN, MPI_process::get().comm());
            minus_inv_sample_times_min = minus_inv_sample_times_global_min;
#endif


            // take this minimum dt value and divide it by max_local_timestep_factor to limit the local timesteps. Apply it to
            // the calculated chunk of sample times
            const auto upper_sample_time_bound = minus_inv_sample_times_min * _local_timestepping.inv_max_local_timestep_factor;
#pragma omp parallel for schedule (static)
            for (auto count = 0; count < local_size; count += state_type::size) {
                if (minus_inv_sample_times_chunk[count] > upper_sample_time_bound) {
                    std::fill_n(&minus_inv_sample_times_chunk[count], state_type::size, upper_sample_time_bound);
                }

            }


            // save a characteristic sample time to print to console... we'll take the min dt, but we could also take the upper
            // bound, for example
            const_cast<Hexamesh *>(this)->_local_timestepping.characteristic_sample_time = -1. / minus_inv_sample_times_min;


            // return the storage ownership back
            linear_system_type::restore_write_local_vector_as_chunk(minus_inv_sample_times_vector, minus_inv_sample_times_chunk);

        }

        void residual_smoothing(linear_system_vector_type &statedots_vector) const override
        {
            //
            // Applies a smoother matrix to the input vector, which should hold the
            // current statedots, in an element-wise fashion. We trust the caller to
            // pass a vector with the correct size (== this->_num_states * state_type::size).
            //

            // we prefer to see the input "linear system vector" as a chunk of state_type values
            auto *const statedots_chunk = linear_system_type::write_local_vector_as_chunk(statedots_vector); // chunk of scalars
            auto *const statedots = reinterpret_cast<state_type *>(statedots_chunk); //chunk of state_types


            // we need a temporary storage to work with. This one is
            // 100% usable because we only use this function with
            // implicit solvers. We can const_cast it because this container
            // is only a helper, we should never trust its contents before
            // setting it
            auto &work = const_cast<state_vector_type &>(_numjac.statedots_prev);

            // copy the input unsmoothed statedots onto our work vector
#pragma omp parallel for schedule(static)
            for (auto i = 0; i < this->_num_states; ++i) {
                work[i] = statedots[i];
            }


            // apply the smoother matrix in an element-wise fashion. TEMP: for now, we only have one...
            const auto nels = static_cast<int>(this->num_elements());
#pragma omp parallel for schedule (runtime)
            for (auto el = 0; el < nels; ++el) {
                const auto &element = this->retrieve_element(el);
                const auto element_offset = element.offset();

                auto *const statedots_element = &statedots[element_offset];
                const auto *const work_element = &work[element_offset];
                const auto n = element.total_points();
                for (auto i = 0u; i < n; ++i) {
                    statedots_element[i] = 0.;
                    for (auto j = 0u; j < n; ++j) {
                        const auto ij = i + j * n;
                        statedots_element[i] += _residual_smoothing_matrix[ij] * work_element[j];
                    }
                }

            }


            // return the storage ownership back, it now contains the smoothed statedots
            linear_system_type::restore_write_local_vector_as_chunk(statedots_vector, statedots_chunk);

        }


        //
        // numerical jacobian
        //

        linear_system_type numjac_linear_system() const noexcept(false)
        {
            //
            // Define the linear system that inverts the shifted jacobian. We'll try to get a perfect
            // preallocation by counting the number of nonzeros per row. We'll ALWAYS ENSURE that the
            // diagonal of the matrix is preallocated (this is not necessary for the typical mesh, but
            // can be necessary for child meshes that may alter the jacobian coloring).
            //

            std::vector<linear_system_size_type> d_nnz(this->_num_states, linear_system_size_type{ 1 }); // block-nonzeros per row in the (process-wise) diagonal matrix section (or in the whole matrix for the sequential case).
                                                                                                         // We force the preallocation of the matrix's diagonal by initializing this vector to 1
#ifdef  _MPI
            std::vector<linear_system_size_type> o_nnz(this->_num_states, linear_system_size_type{ 0 }); // block-nonzeros per row in the (process-wise) non-diagonal matrix section (doesn't exist for sequential matrices)
#endif

            // count per color
            for (const auto &color : _numjac.jac_colorer.statewise_colors()) {
#ifndef _MPI
                // columns in the color
                for (auto colcount = 0; colcount < color.num_cols_of_jac; ++colcount) {
                    const auto rows_offset = color.rows_of_jac_displs[colcount];

                    // rows affected by the column (they add a non-zero entry)
                    const auto num_rows = color.rows_of_jac_displs[colcount + 1] - rows_offset;
                    const auto col = color.cols_of_jac_local_numbering[colcount];
                    for (auto rowcount = 0; rowcount < num_rows; ++rowcount) {
                        const auto row = color.rows_of_jac_global_numbering[rows_offset + rowcount];
                        if (row != col) { // skip the diagonal, if present (we already counted it)
                            ++d_nnz[row];
                        }
                    }

                }

#else
                // all columns in the color
                const auto rank_state_offset = _numjac.jac_colorer.rank_state_offset();
                for (auto colcount = 0; colcount < color.num_cols_of_jac_affecting_this_rank; ++colcount) {
                    const auto rows_offset = color.rows_of_jac_displs[colcount];

                    const auto col = color.cols_of_jac_affecting_this_rank_global_numbering[colcount];
                    const auto column_lives_in_this_rank = std::find(color.cols_of_jac_local_numbering.cbegin(), color.cols_of_jac_local_numbering.cend(), col - rank_state_offset) != color.cols_of_jac_local_numbering.cend();
                    const auto num_rows = color.rows_of_jac_displs[colcount + 1] - rows_offset;
                    if (column_lives_in_this_rank) {
                        // add entries to the (process-wise) diagonal matrix section
                        for (auto rowcount = 0; rowcount < num_rows; ++rowcount) {
                            const auto row_global = color.rows_of_jac_global_numbering[rows_offset + rowcount];
                            if (row_global != col) { // skip the diagonal, if present (we already counted it)
                                const auto row_local = row_global - rank_state_offset;
                                ++d_nnz[row_local];
                            }
                        }

                    }
                    else {
                        // add entries to the (process-wise) non-diagonal matrix section
                        for (auto rowcount = 0; rowcount < num_rows; ++rowcount) {
                            const auto row_local = color.rows_of_jac_global_numbering[rows_offset + rowcount] - rank_state_offset;
                            ++o_nnz[row_local];
                        }
                    }

                }

#endif
            }


            // build the linear system, with preallocation
#ifndef _MPI
            return linear_system_type(this->_num_states, 0, d_nnz);
#else
            return linear_system_type(this->_num_states, 0, d_nnz, 0, o_nnz);
#endif

        }

        void put_numjac_forward(linear_system_type &linsys, scalar t)
        {
            //
            // Calculate & put the numerical jacobian in the matrix of linsys, forward finite differences
            //

            // calculate the magnitude of the finite difference perturbation
//#ifndef _MSC_VER
//            constexpr
//#else
//            static const
//#endif
//                auto inv_sqrt_statesize = 1. / std::sqrt(static_cast<scalar>(state_type::size));
//
//            const auto all_states_rms = norm(base_type::distributed_state_norm(this->_states, this->_num_states)) * this->_residual_norm2RMS * inv_sqrt_statesize;
//            const auto dx = _numjac.dx0 * (all_states_rms + 1.);
              const auto dx = _numjac.dx0;


            // save current statedots
#pragma omp parallel for schedule(static)
            for (auto i = 0; i < this->_num_states; ++i) {
                _numjac.statedots_prev[i] = this->_statedots[i];
            }


            // each color provides several Jacobian columns (which can be merged into a "pseudo-column", since
            // they're "structurally orthogonal", this means that they never share non-zero elements)
            const auto rank_state_offset = _numjac.jac_colorer.rank_state_offset();
            for (const auto &color : _numjac.jac_colorer.statewise_colors()) {

                // perturb per state variable (rho, rhou, etc)
                for (auto Dvar = 0u; Dvar < state_type::size; ++Dvar) {
                    // perturb state
#pragma omp parallel for schedule(static)
                    for (auto statecount = 0; statecount < color.num_cols_of_jac; ++statecount) {
                        const auto statepos = color.cols_of_jac_local_numbering[statecount];
                        this->_states[statepos][Dvar] += dx;
                    }

                    // evaluate the color and fill the pseudo-column
                    this->operator()(t);

#pragma omp parallel
                    {
#pragma omp for schedule(static) nowait
                        for (auto statecount = 0; statecount < color.num_rows_of_jac; ++statecount) {
                            const auto statepos = color.rows_of_jac_global_numbering[statecount] - rank_state_offset;
                            const auto Df = (this->_statedots[statepos] - _numjac.statedots_prev[statepos]) / dx;

                            for (auto j = 0u; j < state_type::size; ++j) {
                                _numjac.pseudocolumn_rowmaj[(statecount * state_type::size + j) * state_type::size + Dvar] = Df[j];
                            }

                        }

                        // perturb back to retrieve the original state
#pragma omp for schedule(static)
                        for (auto statecount = 0; statecount < color.num_cols_of_jac; ++statecount) {
                            const auto statepos = color.cols_of_jac_local_numbering[statecount];
                            this->_states[statepos][Dvar] -= dx;
                        }

                    }

                }


                // assign the pseudo-column to the jacobian (with OpenMP PETSc goes crazy...)
                constexpr auto state_size_sqr{ state_type::size * state_type::size };
#ifdef _MPI
                for (auto colcount = 0; colcount < color.num_cols_of_jac_affecting_this_rank; ++colcount)
#else
                for (auto colcount = 0; colcount < color.num_cols_of_jac; ++colcount)
#endif
                {
                    const auto rows_offset = color.rows_of_jac_displs[colcount];
                    const auto num_rows = color.rows_of_jac_displs[colcount + 1] - rows_offset;
                    linsys.set_matrix_values_blocked(&_numjac.pseudocolumn_rowmaj[rows_offset *  state_size_sqr],
                        num_rows, &color.rows_of_jac_global_numbering[rows_offset],
                        1,
#ifdef _MPI
                        &color.cols_of_jac_affecting_this_rank_global_numbering[colcount]);
#else
                        &color.cols_of_jac_local_numbering[colcount]);
#endif


                    // how this would work if the jacobian was a col-major matrix
                    // "J" of scalars, of size = (state_type::size * this->_num_states)^2,
                    // in a sequential code (where local_numbering == global_numbering):
                    //constexpr auto nrowsblock = state_type::size;
                    //constexpr auto ncolsblock = state_type::size;
                    //const auto Nrowsmat = this->_num_states;
                    //const auto col = color.cols_of_jac_local_numbering[colcount];
                    //for (auto rowcount = 0; rowcount < num_rows; ++rowcount) {
                    //    const auto row = color.rows_of_jac_global_numbering[rows_offset + rowcount];
                    //    for (auto j = 0u; j < ncolsblock; ++j) {
                    //        for (auto i = 0u; i < nrowsblock; ++i) {
                    //            const auto pos = i + nrowsblock * (row + Nrowsmat * (j + col * ncolsblock));
                    //            J[pos] = _numjac.pseudocolumn_rowmaj[((rows_offset + rowcount) * state_type::size + i) * state_type::size + j];
                    //        }
                    //    }
                    //}

                }

            }


            if_constexpr (std::is_same<scalar, linear_system_scalar_type>::value) {
                // return statedots (only necessary if we did the performance trick of replacing
                // the memory of the rhs vector of the linear system by our _statedots array)
#pragma omp parallel for schedule(static)
                for (auto i = 0; i < this->_num_states; ++i) {
                    this->_statedots[i] = _numjac.statedots_prev[i];
                }
            }


        }

        void put_numjac_central(linear_system_type &linsys, scalar t)
        {
            //
            // Calculate & put the numerical jacobian in the matrix of linsys, central finite differences
            //

            // calculate the magnitude of the finite difference perturbation
//#ifndef _MSC_VER
//            constexpr
//#else
//            static const
//#endif
//                auto inv_sqrt_statesize = 1. / std::sqrt(static_cast<scalar>(state_type::size));

            //const auto all_states_rms = norm(base_type::distributed_state_norm(this->_states, this->_num_states)) * this->_residual_norm2RMS * inv_sqrt_statesize;
            //const auto dx = _numjac.dx0 * (all_states_rms + 1.);
            const auto dx = _numjac.dx0;

            const auto dxtwo = 2. * dx;


            // save current statedots
#pragma omp parallel for schedule(static)
            for (auto i = 0; i < this->_num_states; ++i) {
                _numjac.statedots_prev[i] = this->_statedots[i];
            }


            // each color provides several Jacobian columns (which can be merged into a "pseudo-column", since
            // they're "structurally orthogonal", this means that they never share non-zero elements)
            const auto rank_state_offset = _numjac.jac_colorer.rank_state_offset();
            for (const auto &color : _numjac.jac_colorer.statewise_colors()) {

                // perturb per state variable (rho, rhou, etc)
                for (auto Dvar = 0u; Dvar < state_type::size; ++Dvar) {
                    // perturb state in the plus direction
#pragma omp parallel for schedule(static)
                    for (auto statecount = 0; statecount < color.num_cols_of_jac; ++statecount) {
                        const auto statepos = color.cols_of_jac_local_numbering[statecount];
                        this->_states[statepos][Dvar] += dx;
                    }

                    // evaluate the color and fill the pseudo-column
                    this->operator()(t);

#pragma omp parallel for schedule(static)
                    for (auto i = 0; i < this->_num_states; ++i) {
                        _numjac.statedots_plus[i] = this->_statedots[i];
                    }

                    // perturb state in the minus direction
#pragma omp parallel for schedule(static)
                    for (auto statecount = 0; statecount < color.num_cols_of_jac; ++statecount) {
                        const auto statepos = color.cols_of_jac_local_numbering[statecount];
                        this->_states[statepos][Dvar] -= dxtwo;
                    }

                    this->operator()(t);

#pragma omp parallel
                    {
#pragma omp for schedule(static) nowait
                        for (auto statecount = 0; statecount < color.num_rows_of_jac; ++statecount) {
                            const auto statepos = color.rows_of_jac_global_numbering[statecount] - rank_state_offset;
                            const auto Df = (_numjac.statedots_plus[statepos] - this->_statedots[statepos]) / dxtwo;

                            for (auto j = 0u; j < state_type::size; ++j) {
                                _numjac.pseudocolumn_rowmaj[(statecount * state_type::size + j) * state_type::size + Dvar] = Df[j] * (STATES_SCALING[Dvar] / STATES_SCALING[j]) * TIME_SCALING;
                            }

                        }

                        // perturb back to retrieve the original state
#pragma omp for schedule(static)
                        for (auto statecount = 0; statecount < color.num_cols_of_jac; ++statecount) {
                            const auto statepos = color.cols_of_jac_local_numbering[statecount];
                            this->_states[statepos][Dvar] += dx;
                        }

                    }

                }


                // assign the pseudo-column to the jacobian (with OpenMP PETSc goes crazy...)
                constexpr auto state_size_sqr{ state_type::size * state_type::size };
#ifdef _MPI
                for (auto colcount = 0; colcount < color.num_cols_of_jac_affecting_this_rank; ++colcount)
#else
                for (auto colcount = 0; colcount < color.num_cols_of_jac; ++colcount)
#endif
                {
                    const auto rows_offset = color.rows_of_jac_displs[colcount];
                    const auto num_rows = color.rows_of_jac_displs[colcount + 1] - rows_offset;
                    linsys.set_matrix_values_blocked(&_numjac.pseudocolumn_rowmaj[rows_offset *  state_size_sqr],
                        num_rows, &color.rows_of_jac_global_numbering[rows_offset],
                        1,
#ifdef _MPI
                        &color.cols_of_jac_affecting_this_rank_global_numbering[colcount]);
#else
                        &color.cols_of_jac_local_numbering[colcount]);
#endif


                    // how this would work if the jacobian was a col-major matrix
                    // "J" of scalars, of size = (state_type::size * this->_num_states)^2,
                    // in a sequential code (where local_numbering == global_numbering):
                    //constexpr auto nrowsblock = state_type::size;
                    //constexpr auto ncolsblock = state_type::size;
                    //const auto Nrowsmat = this->_num_states;
                    //const auto col = color.cols_of_jac_local_numbering[colcount];
                    //for (auto rowcount = 0; rowcount < num_rows; ++rowcount) {
                    //    const auto row = color.rows_of_jac_global_numbering[rows_offset + rowcount];
                    //    for (auto j = 0u; j < ncolsblock; ++j) {
                    //        for (auto i = 0u; i < nrowsblock; ++i) {
                    //            const auto pos = i + nrowsblock * (row + Nrowsmat * (j + col * ncolsblock));
                    //            J[pos] = _numjac.pseudocolumn_rowmaj[((rows_offset + rowcount) * state_type::size + i) * state_type::size + j];
                    //        }
                    //    }
                    //}

                }

            }


            if_constexpr (std::is_same<scalar, linear_system_scalar_type>::value) {
                // return statedots (only necessary if we did the performance trick of replacing
                // the memory of the rhs vector of the linear system by our _statedots array)
#pragma omp parallel for schedule(static)
                for (auto i = 0; i < this->_num_states; ++i) {
                    this->_statedots[i] = _numjac.statedots_prev[i];
                }
            }


        }


    protected:

        //
        // ODE protected impl (jacobian routines)
        //

        void put_jacobian(linear_system_type &linsys, scalar t, bool statedots_are_up_to_date = false) override
        {
            //
            // Calculate the jacobian and put it in the linear system.
            // We only have a numerical jacobian.
            //

            // we want the statedots to be totally updated!
            if (!statedots_are_up_to_date) {
                this->operator()(t);
            }

            // put the jacobian in the linear system's matrix
            switch (_numjac.finite_difference_formula) {
            case finite_difference_formula::forward:
                put_numjac_forward(linsys, t);
                return;
            case finite_difference_formula::central:
                put_numjac_central(linsys, t);
                return;
            }

        }


        //
        // p-adaptation
        //

        virtual void p_adapt(const spatial_specification *spatial_spec,
                             scalar t,
                             const Mesh_colorer *mesh_colorer = nullptr,
                             bool possible_return = false)
        {
            //
            // p-adaptation of the mesh (for now we work with uniform p, so we only
            // input the new polydegs and a bool that, if true, will make the _projector
            // also store the projection matrices to return back to the original polydeg)
            // Input mesh_colorer is only necessary if we are using implicit methods.
            //

            // update the desired spatial_groups
            const auto new_num_states = p_adapt_spatial_groups(spatial_spec, possible_return);

            // resize and re-sample states and source global chunks, and make the elements aware of them.
            // Also resize the jacobian storage (if necessary). Remember that up to this point, only the spatial groups
            // have been updated.
            p_adapt_general_chunks(new_num_states);

            // resize the afected mesh components
            p_adapt_components_and_jacobian_storage(new_num_states, mesh_colorer);

            // reinitialize the affected components to refresh connections between them
            p_adapt_reinitialize(t);

        }

        std::size_t p_adapt_spatial_groups(const spatial_specification *spatial_spec,
                                           bool possible_return) noexcept(false)
        {
            //
            // p-adaptation: updates the desired spatial_groups.
            // Returns the new total number of states.
            //
            // TEMP: we only have one per dim, update them all.
            //

if (_with_variable_polydegs) {
std::runtime_error excp("naiveDG::Hexamesh::p_adapt_spatial_groups: DOES NOT WORK WITH VARIABLE POLYDEGS.");
std::cerr << excp.what() << std::endl;
throw excp;
}

            if (!dynamic_cast<const uniform_spatial_specification *>(spatial_spec)) {
                std::runtime_error excp("naiveDG::Hexamesh::p_adapt_spatial_groups: for now, we only support uniform polynomial order and node_mode across the whole mesh "
                                        "(though they can be different for each dimension).");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
            constexpr auto unique_spatial_group = 0u; // there will be only one spatial_group defined in the spatial spec, with index 0


            const auto &new_polydeg_xyz = spatial_spec->polydeg_at(unique_spatial_group);

            const quadrature_group interp_x_old{ *_interp_x };
            _interp_x->resize(new_polydeg_xyz[0] + 1);
            _projector.insert(interp_x_old, *_interp_x);
            if (possible_return) {
                _projector.insert(*_interp_x, interp_x_old);
            }

            const quadrature_group interp_y_old{ *_interp_y };
            _interp_y->resize(new_polydeg_xyz[1] + 1);
            _projector.insert(interp_y_old, *_interp_y);
            if (possible_return) {
                _projector.insert(*_interp_y, interp_y_old);
            }

            const quadrature_group interp_z_old{ *_interp_z };
            _interp_z->resize(new_polydeg_xyz[2] + 1);
            _projector.insert(interp_z_old, *_interp_z);
            if (possible_return) {
                _projector.insert(*_interp_z, interp_z_old);
            }

            return this->num_states(); // reliable since it counts the states using the updated spatial_groups

        }

        void p_adapt_general_chunks(std::size_t new_num_states)
        {
            //
            // p-adaptation: resizes and resamples the states, statedots, and sources chunks.
            // MUST be called after resize_spatial_groups: the function relies on the fact
            // that only the spatial_groups have been updated, and the elements still hold
            // some outdated info about their size...
            //

            const auto old_states = std::move(this->_states);
            const auto old_sources = std::move(_sources);

            this->_states.resize(new_num_states);
            this->_states.shrink_to_fit();

            this->_statedots.resize(new_num_states);
            this->_statedots.shrink_to_fit();

            this->_gradients.resize(new_num_states);
            this->_gradients.shrink_to_fit();

            this->_sources.resize(new_num_states);
            this->_sources.shrink_to_fit();


            std::size_t first_integration_point = 0u;
            const auto local_num_elements = this->num_elements();
            for (auto ecount = 0u; ecount < local_num_elements; ++ecount) {
                auto &element = retrieve_element(ecount);

                // use the updated spatial_groups to get the number of points along each dim
                const auto new_Nx = element.interp_x().num_points();
                const auto new_Ny = element.interp_y().num_points();
                const auto new_Nz = element.interp_z().num_points();
                const auto new_num_points = new_Nx * new_Ny * new_Nz;

                // new views
                auto last_integration_point = first_integration_point + new_num_points - 1;
                const auto new_range_of_integration_points = range(first_integration_point, last_integration_point);

                first_integration_point = last_integration_point + 1;

                auto new_states_view = make_view(this->_states, new_range_of_integration_points);
                auto new_statedots_view = make_view(this->_statedots, new_range_of_integration_points);
                auto new_gradients_view = make_view(this->_gradients, new_range_of_integration_points);
                auto new_sources_view = make_view(_sources, new_range_of_integration_points);

                // these ones will not be updated until we call element.resize() (that re-evaluates the mapping on the
                // element's common grid) so we can use them to get the old number of points
                const auto old_num_points = element.total_points();
                const auto old_Nx = old_num_points / element.total_points(side::right);  // Nx * Ny * Nz / (Ny * Nz)
                const auto old_Ny = old_num_points / element.total_points(side::front);  // Nx * Ny * Nz / (Nx * Nz)
                const auto old_Nz = old_num_points / element.total_points(side::bottom); // Nx * Ny * Nz / (Nx * Ny)

                // old views
                const auto old_range_of_integration_points = range(element.offset(), element.offset() + old_num_points - 1);
                const auto old_states_view = make_const_view(old_states, old_range_of_integration_points);
                const auto old_sources_view = make_const_view(old_sources, old_range_of_integration_points);

                // project from old number of points to new number of points (we only need to project states & sources),
                // since statedots & gradients get calculated on-the-loop
                const auto &Tx = _projector(old_Nx, element.interp_x().mode(), new_Nx, element.interp_x().mode());
                const auto &Ty = _projector(old_Ny, element.interp_y().mode(), new_Ny, element.interp_y().mode());
                const auto &Tz = _projector(old_Nz, element.interp_z().mode(), new_Nz, element.interp_z().mode());

                for (auto k = 0u; k < new_Nz; ++k) {
                    for (auto j = 0u; j < new_Ny; ++j) {
                        for (auto i = 0u; i < new_Nx; ++i) {
                            const auto ijk = i + new_Nx * (j + new_Ny * k);

                            new_states_view[ijk] = 0.;
                            new_sources_view[ijk] = 0.;

                            for (auto ko = 0u; ko < old_Nz; ++ko) {
                                for (auto jo = 0u; jo < old_Ny; ++jo) {
                                    for (auto io = 0u; io < old_Nx; ++io) {
                                        const auto ijk_o = io + old_Nx * (jo + old_Ny * ko);
                                        const auto T = Tx[i + new_Nx * io] * Ty[j + new_Ny * jo] * Tz[k + new_Nz * ko];

                                        new_states_view[ijk] += T * old_states_view[ijk_o];
                                        new_sources_view[ijk] += T * old_sources_view[ijk_o];

                                    }
                                }
                            }

                        }
                    }
                }

                // set the new views of the chunks
                element.reset_views(new_states_view,
                                    new_statedots_view,
                                    new_gradients_view,
                                    new_sources_view);

            }

        }

        void p_adapt_components_and_jacobian_storage(std::size_t new_num_states,
                                                     const Mesh_colorer *mesh_colorer) noexcept(false)
        {
            //
            // p-adaptation: reallocates in-component storage, and also refreshes the
            // jacobian storage (if necessary). MUST be called after
            // resize_and_resample_general_chunks.
            //

            // resize the affected components. We resize everybody. They'll get resized by looking
            // into the spatial group they're linked to.
            {
#pragma omp parallel
                {
#ifdef _MPI
#pragma omp for schedule(runtime) nowait
                    for (auto count = 0; count < this->_num_sender_elements; ++count) {
                        call<element_holder_type>([](element_type &el) { return el.resize(); }, this->sender_elements[count]);
                    }
#endif

#pragma omp for schedule(runtime)
                    for (auto count = 0; count < this->_num_nonsender_elements; ++count) {
                        call<element_holder_type>([](element_type &el) { return el.resize(); }, this->elements[count]);
                    }

#pragma omp for schedule(runtime)
                    for (auto count = 0; count < this->_num_externals; ++count) {
                        this->externals[count]->resize();
                    }
#pragma omp for schedule(runtime)
                    for (auto count = 0; count < this->_num_nonMPI_faces; ++count) {
                        this->faces[count]->resize();
                    }

                }

#ifdef _MPI
                for (auto &&border : this->borders) {
                    border.resize();
                }
#endif

            }


            // resize the null_face
            null_face.resize();


            // resize the numerical jacobian storage, if necessary
            if (is_implicit(_solver->id())) {
                if (!mesh_colorer) {
                    std::runtime_error excp("naiveDG::Hexamesh::p_adapt_components_and_jacobian_storage: a valid Mesh_colorer object "
                                            "must be provided when using an implicit solver.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

                _numjac.resize(*this, *mesh_colorer, new_num_states);
            }

        }

        void p_adapt_reinitialize(scalar t)
        {
            // re-initialize the affected components to refresh connections. Since for now
            // we p-adapt everything, we can call the complete initialize. If we do not call
            // the complete initialize, remember to:
            //     * re-prepare the solver.
            //     * update two variables that live in the Basic_mesh: _num_states and _residual_norm2RMS
            this->initialize(t);
        }


#ifdef _MPI
        // organization: a list of the global indices of the elements
        // that live in this partition
        std::vector<std::size_t> _local_element_list;

        // organization: sender (== connected to an MPI_border) and
        // nonsender elements. To get a handle to an element from
        // its local index, use element = retrieve_element(local_index)
        std::vector<bool> _is_nonsender; // at position "i", = true if the element
                                         // with local index "i" is not a sender,
                                         // = false otherwise

        std::vector<std::size_t> _elements_container_positions; // at position "i", stores the position of the element
                                                                // (whose local index is "i") in the container that
                                                                // stores it (either this->elements or this->sender_elements)
#endif

        // a solver to take time steps
        std::unique_ptr<Solver<state_type>> _solver;

        // non-dimensionalization values & thermo
        const References _refs;
        const thermo_type _thermo;
        Frame_kinematics<nondimensional> _frame_kinematics;

        // general chunk for source terms
        std::vector<state_type> _sources;

        // polynomial projections
        projection_group _projector;

        // a null face to connect to the elements with collapsed faces (tetras, ect)
        dead_face_type null_face;

        // TEMP: for now, all elements share the spatial groups
        std::unique_ptr<spatial_group_type> _interp_x;
        std::unique_ptr<spatial_group_type> _interp_y;
        std::unique_ptr<spatial_group_type> _interp_z;


bool _with_variable_polydegs;
std::vector<std::unique_ptr<spatial_group_type> > _interps_variable_polydegs_x;
std::vector<std::unique_ptr<spatial_group_type> > _interps_variable_polydegs_y;
std::vector<std::unique_ptr<spatial_group_type> > _interps_variable_polydegs_z;



        // container of hexas
        std::vector<Hexa> _hexas;

        // info about the domain's boundaries (the non-periodic ones):
        // we are interesting in having a list of the local indices of
        // the faces that lay at it, of the elements that lay at it
        // (and their corresponding side), and of the externals that lay at it
        struct boundary_census
        {
            std::vector<std::size_t> list_of_elements;    // non-periodic boundary elements' local indices
            std::vector<side> sides_of_elements;          // their sides in contact with the boundary
            std::vector<std::size_t> list_of_faces;       // non-periodic boundary faces' local indices
            std::vector<std::size_t> list_of_externals;   // non-periodic boundary externals' local indices

            int size;                                     // omp-style (int) size of the above containers
        };

        std::unordered_map<std::string, boundary_census> _domain_boundaries_info;  // the keys are the boundary names

        // diffusion flux penalty factor at the faces
        scalar _penalty_sigma0;

        // numerical jacobian
        struct numjac
        {
            void define(scalar dx0_,
                        naiveDG::finite_difference_formula finite_difference_formula_,
                        const std::string &linear_solver_,
                        const std::string &preconditioner_,
                        std::size_t num_Krylov_directions_,
                        bool apply_linsolve_Knoll_trick_)
            {
                dx0 = dx0_;
                finite_difference_formula = finite_difference_formula_;
                linear_solver = linear_solver_;
                preconditioner = preconditioner_;
                num_Krylov_directions = static_cast<linear_system_size_type>(num_Krylov_directions_);
                apply_linsolve_Knoll_trick = apply_linsolve_Knoll_trick_;
            }

            template<typename Mesh>
            void resize(const Mesh &mesh, const Mesh_colorer &mesh_colorer, std::size_t num_states)
            {
                // color the jacobian matrix (state-wise coloring, also depends on the polynomial order of the mesh's elements)
                jac_colorer = Jacobian_colorer<linear_system_size_type>(mesh, mesh_colorer);

                // allocate enough storage to fit the largest possible jacobian pseudocolumn
                const auto max_pseudocolumn_rows = std::max_element(jac_colorer.statewise_colors().cbegin(),
                   jac_colorer.statewise_colors().cend(),
                   [](const auto &ca, const auto &cb) { return ca.num_rows_of_jac < cb.num_rows_of_jac; })->num_rows_of_jac;

                pseudocolumn_rowmaj.resize(max_pseudocolumn_rows * state_type::size * state_type::size);
                pseudocolumn_rowmaj.shrink_to_fit();

                // storage to save the statedots_prev we use for the finite differences
                statedots_prev.resize(num_states);
                statedots_prev.shrink_to_fit();

                // storage to save the statedots_plus we use for the (central) finite differences
                if (finite_difference_formula == naiveDG::finite_difference_formula::central) {
                    statedots_plus.resize(num_states);
                    statedots_plus.shrink_to_fit();
                }

            }


            // fixed options
            scalar dx0;
            naiveDG::finite_difference_formula finite_difference_formula;
            std::string linear_solver;
            std::string preconditioner;
            linear_system_size_type num_Krylov_directions;
            bool apply_linsolve_Knoll_trick;

            // resizable storage
            Jacobian_colorer<linear_system_size_type> jac_colorer;
            std::vector<linear_system_scalar_type> pseudocolumn_rowmaj;
            std::vector<state_type> statedots_prev;
            std::vector<state_type> statedots_plus; // only needed for central finite differences

        };
        numjac _numjac;

        // local timestepping
        struct local_timestepping
        {
            bool off{ true };
            local_timestep_mode mode;
            scalar inv_max_local_timestep_factor;
            scalar current_cfl_advection;
            scalar current_cfl_diffusion;
            scalar characteristic_sample_time;
        };
        local_timestepping _local_timestepping;

        // TEMP: residual smoothing matrix. For now, since we only have a single
        // spatial_group per dimension, we only need one
        std::vector<scalar> _residual_smoothing_matrix;

    };


    namespace compressible_RANS
    {
        template<class ParentMeshType,
                 typename clip_wall_distances_ = std::false_type>
        class RANS_mesh : public ParentMeshType
        {
            //
            // Adds the functionality of calculating the wall distances (necessary for RANS turbulence models)
            // to the ParentMeshType (for example, a Hexamesh specialization). Meshes that solve a RANS problem
            // (for example, the SA_mesh) should inherit from it.
            //
            // If template parameter clip_wall_distances_ = std::true_type, then each of the mesh elements' wall
            // distances will be clipped to the minimum value that is greater than a supplied tolerance, or, if
            // none are greater, to that same tolerance. If clip_wall_distances_ = std::false_type, nothing will
            // be done.
            //

        public:

            using base_type = ParentMeshType;
            using typename ParentMeshType::thermo_type;

            static constexpr bool clip_wall_distances = clip_wall_distances_::value;


            // static coherence check
            static_assert(tr7::is_specialization<typename base_type::element_type, RANS_element>::value ||
                          tr7::is_derived_from_template<RANS_element, typename base_type::element_type>::value,
                "naiveDG::RANS_mesh: the chosen element type must be a specialization of class RANS_element.");


        protected:

            // a ctor for when we do not want to clip the wall distances
            template<typename... BaseTypeArgs,
                     bool CWD = clip_wall_distances,
                     typename std::enable_if_t<!CWD>* = nullptr>
            RANS_mesh(BaseTypeArgs&&... args) :
                base_type(std::forward<BaseTypeArgs>(args)...)
            {
                //
                // The child mesh should remember to call establish_wall_distances(), after retrieving
                // the input bc_specification from the args pack:
                //
                // const auto &bc_spec = get_const_ref_from_pack<bc_specification>(std::forward<Args>(args...));
                // establish_wall_distances(bc_spec);
                //
            }

            // a ctor for when we want to clip the wall distances
            template<typename... BaseTypeArgs,
                     bool CWD = clip_wall_distances,
                     typename std::enable_if_t<CWD>* = nullptr>
            RANS_mesh(BaseTypeArgs&&... args, scalar tol_wall_distance) :
                base_type(std::forward<BaseTypeArgs>(args)...),
                _tol_wall_distance{ tol_wall_distance }
            {
                //
                // The child mesh should remember to call establish_wall_distances(), after retrieving
                // the input bc_specification from the args pack:
                //
                // const auto &bc_spec = get_const_ref_from_pack<bc_specification>(std::forward<Args>(args...));
                // establish_wall_distances(bc_spec);
                //
            }


            template<typename WallDistanceField>
            void establish_wall_distances(const WallDistanceField &wdf)
            {
                //
                // Sets the wall distances of every element in the mesh, attending to
                // the supplied field, wall_distance = wdf(x, y, z)
                //

                // resize the general wall distances chunk
                _wall_distances.resize(this->_states.size());


std::vector<scalar> xs(this->_states.size());
std::vector<scalar> ys(this->_states.size());
std::vector<scalar> zs(this->_states.size());
std::vector<scalar> wds(this->_states.size());

#pragma omp parallel for schedule(static)
                for (auto ecount = 0; ecount < static_cast<int>(this->num_elements()); ++ecount) {
                    auto &element = this->retrieve_element(ecount);
                    const auto &element_offset = element.offset();

                    // evaluate the field inside the element's common grid
                    auto wcount = element_offset;
                    for (const auto &element_point : element.coordinates()) {

xs[wcount] = element_point.x();
ys[wcount] = element_point.y();
zs[wcount] = element_point.z();
wds[wcount] = wdf(element_point.x(), element_point.y(), element_point.z());


                        _wall_distances[wcount++] = wdf(element_point.x(), element_point.y(), element_point.z());
                    }

                    auto wall_distances_view = make_view(_wall_distances, range(element_offset, wcount - 1));

                    // apply the wall distances clipping before passing them to the element, if necessary
                    if_constexpr (clip_wall_distances) {
                        wall_distance_clipping(wall_distances_view, _tol_wall_distance);
                    }

                    // set the view that the element has of the general wall distances chunk
                    element.reset_wall_distances_view(wall_distances_view);

                }

std::ofstream filewd("WALL_DISTANCES.dat");
for (auto i = 0u; i < this->_states.size(); ++i) {
filewd << xs[i] << ", " << ys[i] << ", " << zs[i] << ", " << wds[i] << '\n';
}


            }

            void establish_wall_distances(const bc_specification &bc_spec)
            {
                //
                // Sets the wall distances of every element in the mesh, attending to
                // the boundary conditions
                //

                // get which boundaries are walls, and store all of the coordinates
                // (we don't mind about the order or anything, just store what we find!)
                std::vector<Vector3d> local_wall_coordinates;
                for (auto &bc : bc_spec) {
                    const auto &bc_description = bc.second;

                    if (bc_description->is_wall()) {
                        const auto &bc_name = bc.first;

                        // fetch its census (if the wall exists in this partition)
                        const auto bit = this->_domain_boundaries_info.find(bc_name);
                        if (bit != this->_domain_boundaries_info.cend()) {
                            const auto &bc_census = bit->second;

                            // get the boundary element's wall coordinates and add them to our container
                            for (auto wecount = 0u; wecount < bc_census.list_of_elements.size(); ++wecount) {

                                const auto &wall_element_local_index = bc_census.list_of_elements[wecount];
                                const auto &wall_element_side = bc_census.sides_of_elements[wecount];

                                const auto wall_element_side_coords = this->retrieve_element(wall_element_local_index).side_coordinates(wall_element_side);

                                local_wall_coordinates.insert(local_wall_coordinates.cend(),
                                    wall_element_side_coords.cbegin(), wall_element_side_coords.cend());

                            }

                        }

                    }

                }


                // get all wall coordinates in every partition
                const auto all_wall_coordinates = gather_all_wall_coordinates(std::move(local_wall_coordinates));

                // resize the general wall distances chunk
                _wall_distances.resize(this->_states.size());


                // now calculate, for each element in this partition, its wall distances (for each of the points of its common grid,
                // the minimum distance that we find between it and the all_wall_coordinates we've calculated)
                const auto nels = static_cast<int>(this->num_elements());
#pragma omp parallel for schedule(static)
                for (auto ecount = 0; ecount < nels; ++ecount) {
                    auto &element = this->retrieve_element(ecount);
                    const auto &element_offset = element.offset();

                    auto wcount = element_offset;
                    for (const auto &element_point : element.coordinates()) {

                        auto min_distance = inf;
                        for (const auto &wall_point : all_wall_coordinates) {
                            min_distance = std::min(min_distance, distance(element_point, wall_point));
                        }

                        _wall_distances[wcount++] = std::max(0., min_distance);

                    }

                    auto wall_distances_view = make_view(_wall_distances, range(element_offset, wcount - 1));

                    // apply the wall distances clipping before passing them to the element, if necessary
                    if_constexpr (clip_wall_distances) {
                        wall_distance_clipping(wall_distances_view, _tol_wall_distance);
                    }

                    // set the view that the element has of the general wall distances chunk
                    element.reset_wall_distances_view(wall_distances_view);

                }


            }


            void p_adapt(const spatial_specification *spatial_spec,
                         scalar t,
                         const Mesh_colorer *mesh_colorer = nullptr,
                         bool possible_return = false) override
            {
                //
                // p-adaptation for the mesh with wall distances... it must be done
                // in a particular order, sadly, we cannot call base_type::p_adapt
                // and then do our thing (because we need the outdated info about
                // the old sizes of the elements, to re-sample the wall distances).
                //

                // base type updates its desired spatial_groups
                const auto new_num_states = base_type::p_adapt_spatial_groups(spatial_spec, possible_return);

                // base type resizes and re-samples states and source global chunks, and makes the elements aware of them
                base_type::p_adapt_general_chunks(new_num_states);

                // resize and resample wall distances, and make the elements aware of them
                p_adapt_wall_distances(new_num_states);

                // base type resizes the afected components and the jacobian storage (if necessary)
                base_type::p_adapt_components_and_jacobian_storage(new_num_states, mesh_colorer);

                // base type reinitializes affected components to refresh connections between them
                base_type::p_adapt_reinitialize(t);

            }

            void p_adapt_wall_distances(std::size_t new_num_states)
            {
                //
                // Resizes and resamples the wall_distances vector that each element holds,
                // to the new polynomial degree. MUST be called before resizing the elements,
                // we rely on them storing outdated info about their old polynomial degree.
                //

                // move the wall distances chunk, keep in mind that elements will be
                // still pointing to it!
                const auto old_wall_distances = std::move(_wall_distances);

                _wall_distances.resize(new_num_states);


                const auto nels = static_cast<int>(this->num_elements());
#pragma omp parallel for schedule(static)
                for (auto ecount = 0; ecount < nels; ++ecount) {
                    auto &element = this->retrieve_element(ecount);

                    // use the updated spatial_groups to get the number of points along each dim
                    const auto new_Nx = element.interp_x().num_points();
                    const auto new_Ny = element.interp_y().num_points();
                    const auto new_Nz = element.interp_z().num_points();
                    const auto new_num_points = new_Nx * new_Ny * new_Nz;

                    // get the outdated size info, which will not get refreshed until we call element.resize()
                    const auto old_num_points = element.total_points();
                    const auto old_Nx = old_num_points / element.total_points(side::right);  // Nx * Ny * Nz / (Ny * Nz)
                    const auto old_Ny = old_num_points / element.total_points(side::front);  // Nx * Ny * Nz / (Nx * Nz)
                    const auto old_Nz = old_num_points / element.total_points(side::bottom); // Nx * Ny * Nz / (Nx * Ny)

                    // the new view of the wall distances, we can obtain it easily since element.offset() was updated when we called
                    // base_type::p_adapt_general_chunks
                    auto new_wall_distances_view = make_view(this->_wall_distances, range(element.offset(), element.offset() + new_num_points - 1));

                    // get the old wall distances view: we can get it since the element's view of the
                    // wall distance is outdated, so it still holds a pointer to the old_wall_distances
                    // container
                    const auto old_wall_distances_view = element.wall_distances();

                    // projection to the new p-degree
                    const auto &Tx = this->_projector(old_Nx, element.interp_x().mode(), new_Nx, element.interp_x().mode());
                    const auto &Ty = this->_projector(old_Ny, element.interp_y().mode(), new_Ny, element.interp_y().mode());
                    const auto &Tz = this->_projector(old_Nz, element.interp_z().mode(), new_Nz, element.interp_z().mode());

                    for (auto k = 0u; k < new_Nz; ++k) {
                        for (auto j = 0u; j < new_Ny; ++j) {
                            for (auto i = 0u; i < new_Nx; ++i) {
                                const auto ijk = i + new_Nx * (j + new_Ny * k);

                                new_wall_distances_view[ijk] = 0.;

                                for (auto ko = 0u; ko < old_Nz; ++ko) {
                                    for (auto jo = 0u; jo < old_Ny; ++jo) {
                                        for (auto io = 0u; io < old_Nx; ++io) {
                                            const auto ijk_o = io + old_Nx * (jo + old_Ny * ko);
                                            const auto T = Tx[i + new_Nx * io] * Ty[j + new_Ny * jo] * Tz[k + new_Nz * ko];

                                            new_wall_distances_view[ijk] += T * old_wall_distances_view[ijk_o];

                                        }
                                    }
                                }

                            }
                        }
                    }

                    // apply the wall distances clipping before passing them to the element, if necessary
                    if_constexpr (clip_wall_distances) {
                        wall_distance_clipping(new_wall_distances_view, _tol_wall_distance);
                    }

                    // refresh the view that the element has of the general wall distances chunk
                    element.reset_wall_distances_view(new_wall_distances_view);

                }

            }


            template<typename T, typename... Args,
                typename std::enable_if_t<std::disjunction<std::is_same<T &, Args>...>::value>* = nullptr>
            static const T& get_const_ref_from_pack(Args&&... args)
            {
                //
                // Returns a const ref to the object of type T that lives in a parameter pack
                // (there must only be one T in the pack)
                //

                return std::get<T &>(std::forward_as_tuple(args...));
            }

            template<typename T, typename... Args,
                typename std::enable_if_t<std::disjunction<std::is_same<const T &, Args>...>::value>* = nullptr>
            static const T& get_const_ref_from_pack(Args&&... args)
            {
                //
                // Returns a const ref to the object of type T that lives in a parameter pack
                // (there must only be one T in the pack)
                //

                return std::get<const T &>(std::forward_as_tuple(args...));
            }


            // general chunk of wall distances
            std::vector<scalar> _wall_distances;

            // only active if clip_wall_distances = true
            scalar _tol_wall_distance{ 0. };


        private:

            std::vector<Vector3d> gather_all_wall_coordinates(std::vector<Vector3d> &&local_wall_coordinates) const
            {
#ifndef _MPI
                return std::forward<std::vector<Vector3d>>(local_wall_coordinates);

#else
                // now that we have all of the coordinates, we need to share them with the rest of partitions
                // (use MPI_Allgatherv for this)
                const auto &p = MPI_process::get();

                // firt of all get the size we'll need to allocate
                const auto num_local_wall_coordinates = static_cast<int>(local_wall_coordinates.size());

                std::vector<int> num_wall_coordinates_per_rank(p.group_size());
                MPI_Allgather(&num_local_wall_coordinates, &num_wall_coordinates_per_rank, p.comm());

                const auto num_global_wall_coordinates = std::accumulate(num_wall_coordinates_per_rank.cbegin(), num_wall_coordinates_per_rank.cend(),
                    static_cast<std::size_t>(0));

                // change to a perpective where we see a buffer of scalars, this is how we'll send info through MPI
                std::for_each(num_wall_coordinates_per_rank.begin(), num_wall_coordinates_per_rank.end(), [](auto &n) { n *= Vector3d::size; });

                // perform an exclusive scan to generate the input "displs" to MPI_Allgatherv
                std::vector<int> displs(p.group_size());
                exclusive_scan(num_wall_coordinates_per_rank.cbegin(), num_wall_coordinates_per_rank.cend(), displs.begin(), 0);

                // get the whole collection of wall coordinates
                std::vector<Vector3d> global_wall_coordinates(num_global_wall_coordinates);

                MPI_Allgatherv_(&local_wall_coordinates[0][0], num_wall_coordinates_per_rank[p.rank()], get_mpi_type<scalar>::type,
                    &global_wall_coordinates[0][0], &num_wall_coordinates_per_rank[0], &displs[0], get_mpi_type<scalar>::type,
                    p.comm());


                return global_wall_coordinates;

#endif
            }


            static void wall_distance_clipping(view<std::vector<scalar>> &wall_distances, scalar tol)
            {
                //
                // Given a set of wall distances (those corresponding to a single element), clips their values
                // to the smallest one that is greater than the given tolerance. If none are greater, it will
                // clip them to the given tolerance.
                //

                // get minimum wall distance that is greater than _tol_wall_distance
                auto dmin = std::numeric_limits<scalar>::max();
                bool found = false;
                for (auto count = 0u; count < wall_distances.size(); ++count) {
                    const auto d = wall_distances[count];
                    if ((d > tol) && (d < dmin)) {
                        dmin = d;
                        found = true;
                    }
                }

                // clip to dmin the wall distances that are smaller than _tol_wall_distance
                if (!found) {
                    dmin = tol; // if all distances were smaller than tol_wall_distance, clip all of them to tol_wall_distance
                }
                for (auto count = 0u; count < wall_distances.size(); ++count) {
                    wall_distances[count] = std::max(wall_distances[count], dmin);
                }

            }

        };

    }


    //
    // A type trait to distinguish RANS meshes. A mesh is a RANS mesh if it is
    // a specialization of class RANS_mesh, or if it is derived from it. The
    // existance of this type trait is the reason why all template parameters
    // of class RANS_mesh MUST be types (for example, clip_wall_distances_ cannot
    // be a bool), since the traits we'll use are only valid for templates with
    // type-parameters.
    //

    template<class Mesh, typename = void>
    struct is_RANS_mesh : std::false_type {};

    template<class Mesh>
    struct is_RANS_mesh<Mesh,
                        std::void_t<
                        std::enable_if_t<
                        std::disjunction<tr7::is_specialization<Mesh, compressible_RANS::RANS_mesh>,
                                         tr7::is_derived_from_template<compressible_RANS::RANS_mesh, Mesh>>::value>>> : std::true_type {};


}


#endif

