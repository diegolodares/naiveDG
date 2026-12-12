#ifndef _NAIVEDG_FACES_H_
#define _NAIVEDG_FACES_H_
#pragma once


#include "mesh_component.h"
#include "threed/projections.h"
#include "threed/geometry.h"


//
// Defines the different kinds of faces that our meshes can have, and their common base class which
// serves as the interface of a face with the outside world. Remember that all faces have two "planes",
// the "minus" plane and the "plus" plane (see "geometry.h", enum class plane)
//


namespace naiveDG
{
    template<class ElementInterface,
             typename ContraFluxStarType>
    class Face_interface
    {
        //
        // Interface that every face must have. Represents what an element can see from its
        // neighbours. Its job is to calculate and share the contravariant fluxes. All
        // faces will inherit from it.
        //

    public:

        using element_interface_type = ElementInterface;
        using state_type = typename element_interface_type::state_type;
        using output_state_type = typename element_interface_type::output_state_type;
        using contraflux_star_type = ContraFluxStarType;
        using contrastate_star_type = typename output_state_type::gradient_type;


        // provides the neighbouring element the local face frame (normal, tangent1, tangent2) it needs
        virtual const std::vector<Vector3d::basis>& normal_tan1_tan2(const element_interface_type *caller = nullptr) const = 0;

        // provides the neighbouring element the scales (scale = abs(Ja)) it needs
        virtual const std::vector<scalar>& scales(const element_interface_type *caller = nullptr) const = 0;

        // provides the neighbouring element the contravariant numerical fluxes and contravariant states it needs
        virtual const std::vector<contraflux_star_type>& contrafluxes_star(const element_interface_type *caller = nullptr) const = 0;
        virtual const std::vector<contrastate_star_type>& contrastates_star(const element_interface_type *caller = nullptr) const = 0;

        // query area
        virtual scalar area() const = 0;


        // diffusion treatment
        // integral of (state jump)^2 along the edge. A state jump is defined by 2. * (q_minus - q_plus) / (q_minus + q_plus)
        virtual const state_type& state_jumpsqr() const = 0;


        virtual bool is_at_mesh_boundary() const { return false; }
    };


    template<class ElementInterface,
             class RiemannSolver,
             template<typename> class normally_const = std::add_const_t>
    class Face_interface_conforming_impl : public Face_interface<ElementInterface, typename RiemannSolver::contraflux_star_type>, public RiemannSolver
    {
        //
        // Derivation of the Face_interface for (p-h) conforming faces (those that only see 2 neighbours that also have equal polynomial degree).
        // We consider the "leading" neighbour the one we calculate geometric info (scales, normals, tangents) from.
        //
        // NOTE: the normally_const template parameter is a tweak due to our MPI_border implementation. For non-MPI-related faces, its value
        //       should be std::add_const_t, but for faces connected to an MPI_border, it should be = std::remove_const_t. This happens
        //       because, in an MPI context, some initialization info can only be accquired after communicating with another process, and
        //       thus cannot be const.
        //

    public:

        using face_interface_base_type = Face_interface<ElementInterface, typename RiemannSolver::contraflux_star_type>;
        using typename face_interface_base_type::state_type;
        using typename face_interface_base_type::output_state_type;
        using typename face_interface_base_type::contraflux_star_type;
        using typename face_interface_base_type::contrastate_star_type;
        using typename face_interface_base_type::element_interface_type;

        using flux_type = typename face_interface_base_type::element_interface_type::flux_type;

        using Riemann_solver_type = RiemannSolver;
        using typename Riemann_solver_type::thermo_type;


        // communication of a conforming face with its 2 neighbouring elements
        struct neighcomms
        {
            const twoplanes<const surface_cuview<const std::vector<state_type>>> states;
            const twoplanes<const surface_cuview<const std::vector<flux_type>>> diffusion_fluxes;
        };


    protected:

        Face_interface_conforming_impl(const element_interface_type &leading_neighbour, side leading_neighbour_side,
                                       bool leading_neighbour_is_the_minus_neighbour,
                                       bool leading_neighbour_is_transposed, bool leading_neighbour_is_reversed_along_x, bool leading_neighbour_is_reversed_along_y,
                                       const std::size_t &num_points_along_x, const std::size_t &num_points_along_y,
                                       const std::tuple<const quadrature_group&, const quadrature_group&> quadras_me_,
                                       const thermo_type &thermo, scalar penalty_sigma0 = 0.) :
            Riemann_solver_type(thermo),
            _num_points_along_x{ &num_points_along_x },
            _num_points_along_y{ &num_points_along_y },
            quadras_me{ quadras_me_ },
            _state_jumpsqr{ 0. },
            _penalty_sigma0{ penalty_sigma0 },
            _penalty_factor{ 0. }
        {
            // resize me
            resize(leading_neighbour, leading_neighbour_side,
                   leading_neighbour_is_the_minus_neighbour,
                   leading_neighbour_is_transposed, leading_neighbour_is_reversed_along_x, leading_neighbour_is_reversed_along_y);
        }


        void resize(const element_interface_type &leading_neighbour, side leading_neighbour_side,
                    bool leading_neighbour_is_the_minus_neighbour,
                    bool leading_neighbour_is_transposed, bool leading_neighbour_is_reversed_along_x, bool leading_neighbour_is_reversed_along_y)
        {

            // resize my containers
            const auto total_points = (*_num_points_along_x) * (*_num_points_along_y);
            _contrafluxes_star_minus.resize(total_points);
            _contrastates_star_minus.resize(total_points);


            // refresh side characterization
            std::tie(_normal_tan1_tan2, _scales, _area) = leading_neighbour.conforming_side_evaluation(leading_neighbour_side,
                                                                                                       leading_neighbour_is_transposed,
                                                                                                       leading_neighbour_is_reversed_along_x,
                                                                                                       leading_neighbour_is_reversed_along_y);

            if (!leading_neighbour_is_the_minus_neighbour) {
                // normals are always defined from "minus" plane to "plus" plane, so if the leading neighbour is the
                // one at the "plus" plane, we'll have to invert the normals calculated from its face (and also tan2,
                // since face orientations are always defined by tan2 = cross(normal, tan1))
                for (auto &&n_t1_t2 : _normal_tan1_tan2) {
                    auto &n = std::get<0>(n_t1_t2);
                    auto &t2 = std::get<2>(n_t1_t2);
                    t2 *= -1.;
                    n *= -1.;
                }

            }


        }


        void numerical_state()
        {
            // calculates _contrastates_star_minus, and the total state jump (artificial diffusion treatment)
            const auto &N = *_num_points_along_x;
            const auto &M = *_num_points_along_y;

            _state_jumpsqr = 0.;
            for (auto j = 0u; j < M; ++j) {
                for (auto i = 0u; i < N; ++i) {
                    const auto ij = i + N * j;

                    const auto &n = std::get<0>(_normal_tan1_tan2[ij]);
                    const auto &absJa = _scales[ij];
                    const auto &q_m = comms->states.minus()(i, j);
                    const auto &q_p = comms->states.plus()(i, j);

                    const auto q_m_out = output_state_type(q_m, this->_thermo);
                    const auto q_p_out = output_state_type(q_p, this->_thermo);
                    _contrastates_star_minus[ij] = outer(this->state_star(q_m_out, q_p_out), n) * absJa;

                    // diffusion treatment
                    const auto &w_i = std::get<0>(quadras_me).weights()[i];
                    const auto &w_j = std::get<1>(quadras_me).weights()[j];
                    const auto q_sum = q_m + q_p;
                    const auto twojump = 2. * (q_m - q_p);
                    std::remove_const_t<decltype(q_sum)> nodal_jump;
                    for (auto count = 0u; count < decltype(q_sum)::size; ++count) {
                        nodal_jump[count] = twojump[count] / std::max(std::abs(q_sum[count]), eps) * sign(q_sum[count]);
                    }
                    _state_jumpsqr += (w_i * w_j * absJa) * (nodal_jump * nodal_jump);
                }
            }

        }

        void numerical_fluxes(scalar mu_average, scalar mu_artificial)
        {
            //
            // mu_average and mu_artificial are te dynamic viscosities employed in the contradiffusion flux
            // calculation. mu_average is part of the classic IP penalty, mu_artificial is an additional
            // increment (laplace-type extra numerical diffusion).
            //

            const auto &N = *_num_points_along_x;
            const auto &M = *_num_points_along_y;

            // penalty sigma
            const auto penalty_sigma = _penalty_factor * mu_average + mu_artificial * _area;

            // calculates _contraadvection_star_minus, _contradiffusion_star_minus
            for (auto j = 0u; j < M; ++j) {
                for (auto i = 0u; i < N; ++i) {
                    const auto ij = i + N * j;

                    const auto &q_m = comms->states.minus()(i, j);
                    const auto &q_p = comms->states.plus()(i, j);
                    const auto &dff_m = comms->diffusion_fluxes.minus()(i, j);
                    const auto &dff_p = comms->diffusion_fluxes.plus()(i, j);
                    const auto &n = std::get<0>(_normal_tan1_tan2[ij]);
                    const auto &t1 = std::get<1>(_normal_tan1_tan2[ij]);
                    const auto &t2 = std::get<2>(_normal_tan1_tan2[ij]);
                    const auto &absJa = _scales[ij];
                    const auto jump = q_m - q_p; // NEVER touch this

                    // contraflux = advection + diffusion
                    const auto cadv_star = this->advection_flux_star(q_m, q_p, n, t1, t2);

                    const auto cdiff_star = this->mean_flux(dff_m, dff_p) * n + penalty_sigma * jump;

                    _contrafluxes_star_minus[ij] = (cadv_star + cdiff_star) * absJa;

                }
            }

        }


        // data members
        normally_const<const std::size_t *> _num_points_along_x;
        normally_const<const std::size_t *> _num_points_along_y;

        std::vector<contraflux_star_type> _contrafluxes_star_minus;
        std::vector<contrastate_star_type> _contrastates_star_minus;
        std::vector<Vector3d::basis> _normal_tan1_tan2;
        std::vector<scalar> _scales;
        scalar _area;

        // communications with neighbouring elements
        std::unique_ptr<const neighcomms> comms;

        // diffusion treatment
        const std::tuple<const quadrature_group &, const quadrature_group &> quadras_me;
        state_type _state_jumpsqr;
        const scalar _penalty_sigma0;
        scalar _penalty_factor;


    private:

        const std::vector<contraflux_star_type>& contrafluxes_star(const element_interface_type *caller = nullptr) const override { (void)caller; return _contrafluxes_star_minus; }

        const std::vector<contrastate_star_type>& contrastates_star(const element_interface_type *caller = nullptr) const override { (void)caller; return _contrastates_star_minus; }

        const std::vector<Vector3d::basis>& normal_tan1_tan2(const element_interface_type *caller = nullptr) const override { (void)caller; return _normal_tan1_tan2; }

        const std::vector<scalar>& scales(const element_interface_type *caller = nullptr) const override { (void)caller; return _scales; }

        scalar area() const override { return _area; }

        const state_type& state_jumpsqr() const override { return _state_jumpsqr; }


    protected:

        // ctor helpers
        static const std::size_t& get_Nx_face_from_the_leading_neighbour(const element_interface_type &leading_neighbour, side leading_neighbour_side, bool leading_neighbour_is_transposed)
        {
            const auto &np = leading_neighbour.num_points(leading_neighbour_side);

            return leading_neighbour_is_transposed ? std::get<1>(np) : std::get<0>(np);
        }

        static const std::size_t& get_Ny_face_from_the_leading_neighbour(const element_interface_type &leading_neighbour, side leading_neighbour_side, bool leading_neighbour_is_transposed)
        {
            const auto &np = leading_neighbour.num_points(leading_neighbour_side);

            return leading_neighbour_is_transposed ? std::get<0>(np) : std::get<1>(np);
        }

        static decltype(quadras_me) get_quadras_from_the_leading_neighbour(const element_interface_type &leading_neighbour, side leading_neighbour_side, bool leading_neighbour_is_transposed)
        {
            const auto &quadras = leading_neighbour.interp(leading_neighbour_side);

            return leading_neighbour_is_transposed ?
                decltype(quadras_me){ std::get<1>(quadras), std::get<0>(quadras) } :
                decltype(quadras_me){ std::get<0>(quadras), std::get<1>(quadras) };
        }


    };


    template<class FaceInterfaceImpl,
             typename ElementHandleType,
             typename SideType = naiveDG::side,
             typename BoolType = bool>
    class Basic_internal_face : public FaceInterfaceImpl, public Mesh_component
    {
        //
        // Represents an interior face of a mesh, conforming or not. Serves as base class.
        //

        // type traits helpers
        template<typename T, typename = void>
        struct get_value_type_from_ptr
        {
            using type = typename std::remove_pointer<T>::type; // when T = const Type *
        };

        template<typename T>
        struct get_value_type_from_ptr<T, std::void_t<typename std::enable_if_t<!std::is_scalar<T>::value>>>
        {
            using type = typename std::remove_pointer<typename T::value_type>::type; // when T = container<const Type *>
        };

        template<typename T, typename = void>
        struct has_const_contents : std::false_type {};

        template<typename T>
        struct has_const_contents<T,
            std::void_t<typename std::enable_if_t<std::is_const<typename get_value_type_from_ptr<T>::type>::value>>> : std::true_type {};


    public:

        using element_interface_type = typename std::remove_cv<typename get_value_type_from_ptr<ElementHandleType>::type>::type;
        using face_interface_type = typename element_interface_type::face_interface_type;
        using face_interface_implementation_type = FaceInterfaceImpl;
        using element_handle_type = ElementHandleType;
        using side_type = SideType;
        using bool_type = BoolType;


        // static coherence checks
        static_assert(has_const_contents<element_handle_type>::value,
            "naiveDG::Basic_internal_face: a face should never be allowed to modify its neighbours!");

        static_assert(std::is_base_of<face_interface_type, face_interface_implementation_type>::value || std::is_same<face_interface_type, face_interface_implementation_type>::value,
            "naiveDG::Basic_internal_face: template parameter 'FaceInterfaceImpl' is not coherent with template parameter 'ElementHandleType'. "
            "This error is typically caused by an incorrect Riemann solver type.");

        static_assert((std::is_scalar<element_handle_type>::value && std::is_scalar<side_type>::value && std::is_scalar<bool_type>::value) ||
            (!std::is_scalar<element_handle_type>::value && !std::is_scalar<side_type>::value && !std::is_scalar<bool_type>::value),
            "naiveDG::Basic_internal_face: template parameters 'ElementHandleType', 'SideType' and 'BoolType' should all share the same nature, being either scalars of containers.");


        struct neighinfo
        {
            // gathers info about the neighbouring elements

            element_handle_type handle;             // handle to the neighbouring element
            side_type side;                         // side of the neighbouring element

            bool_type is_transposed;                // element's face orientation with respect to my own orientation
            bool_type is_reversed_along_x;
            bool_type is_reversed_along_y;
        };


        void connect_neighbour(plane my_plane, const element_handle_type &n, side_type the_side_of_the_neighbour,
                               bool_type neighbour_is_transposed,
                               bool_type neighbour_is_reversed_along_x,
                               bool_type neighbour_is_reversed_along_y)
        {
            _neighbours[my_plane].handle = n;
            _neighbours[my_plane].side = the_side_of_the_neighbour;

            _neighbours[my_plane].is_transposed = neighbour_is_transposed;
            _neighbours[my_plane].is_reversed_along_x = neighbour_is_reversed_along_x;
            _neighbours[my_plane].is_reversed_along_y = neighbour_is_reversed_along_y;
        }


    protected:

        template<typename... Args>
        Basic_internal_face(Args&&... args) : face_interface_implementation_type(std::forward<Args>(args)...) {}


        // data members
        twoplanes<neighinfo> _neighbours; // the neighbouring elements that exist at my two planes


    };


    template<class FaceInterfaceImpl,
             class ExternalHandleType>
    class Basic_external_face : public FaceInterfaceImpl, public Mesh_component
    {
        //
        // Represents an exterior face of a mesh. Connects one element
        // with one external. Serves as base class.
        //

    public:

        using external_interface_type = typename std::remove_cv_t<typename std::remove_reference_t<typename std::remove_pointer_t<ExternalHandleType>>>;
        using external_handle_type = ExternalHandleType;

        using element_interface_type = typename external_interface_type::element_interface_type;
        using face_interface_type = typename external_interface_type::element_interface_type::face_interface_type;

        using face_interface_implementation_type = FaceInterfaceImpl;


        // static coherence checks
        static_assert(std::is_base_of<face_interface_type, face_interface_implementation_type>::value || std::is_same<face_interface_type, face_interface_implementation_type>::value,
            "naiveDG::Basic_external_face: template parameter 'FaceInterfaceImpl' is not coherent with template parameter 'External'. "
            "This error is typically caused by an incorrect Riemann solver type.");


        virtual void connect_neighbour(plane my_plane, const element_interface_type *n, side the_side_of_the_neighbour)
        {
            (void)my_plane;
            _internal_neighbour = n;
            side_of_the_internal_neighbour = the_side_of_the_neighbour;
        }

        virtual void connect_neighbour(plane my_plane, external_handle_type n)
        {
            (void)my_plane;
            _external_neighbour = n;
        }


    protected:

        template<typename... Args>
        Basic_external_face(Args&&... args) : face_interface_implementation_type(std::forward<Args>(args)...) {}


        // data members
        const element_interface_type *_internal_neighbour{ nullptr };
        side side_of_the_internal_neighbour;

        external_handle_type _external_neighbour{ nullptr };

    };


    template<class ElementInterface,
             class RiemannSolver>
    class Conforming_face final : public Basic_internal_face<Face_interface_conforming_impl<ElementInterface, RiemannSolver>, const ElementInterface *>
    {
        //
        // Represents the final interior conforming face. The "leading" neighbour (the one we get geometric info from) is the "minus" neighbour.
        //

    public:

        using base_type = Basic_internal_face<Face_interface_conforming_impl<ElementInterface, RiemannSolver>, const ElementInterface *>;
        using typename base_type::element_interface_type;

        using face_interface_implementation_type = typename base_type::face_interface_implementation_type;
        using thermo_type = typename face_interface_implementation_type::thermo_type;
        using neighcomms = typename face_interface_implementation_type::neighcomms;


        Conforming_face(element_interface_type& minus_neighbour, side minus_neighbour_side,
                        bool minus_neighbour_is_transposed, bool minus_neighbour_is_reversed_along_x, bool minus_neighbour_is_reversed_along_y,
                        element_interface_type& plus_neighbour, side plus_neighbour_side,
                        bool plus_neighbour_is_transposed, bool plus_neighbour_is_reversed_along_x, bool plus_neighbour_is_reversed_along_y,
                        const thermo_type &thermo, scalar penalty_sigma0) :
            base_type(minus_neighbour, minus_neighbour_side,
                      true,
                      minus_neighbour_is_transposed, minus_neighbour_is_reversed_along_x, minus_neighbour_is_reversed_along_y,
                      base_type::get_Nx_face_from_the_leading_neighbour(minus_neighbour, minus_neighbour_side, minus_neighbour_is_transposed),
                      base_type::get_Ny_face_from_the_leading_neighbour(minus_neighbour, minus_neighbour_side, minus_neighbour_is_transposed),
                      base_type::get_quadras_from_the_leading_neighbour(minus_neighbour, minus_neighbour_side, minus_neighbour_is_transposed),
                      thermo, penalty_sigma0)
        {

            this->connect_neighbour(plane::minus, &minus_neighbour, minus_neighbour_side,
                                    minus_neighbour_is_transposed, minus_neighbour_is_reversed_along_x, minus_neighbour_is_reversed_along_y);

            minus_neighbour.connect_neighbouring_face(minus_neighbour_side, this, plane::minus,
                                                      minus_neighbour_is_transposed, minus_neighbour_is_reversed_along_x, minus_neighbour_is_reversed_along_y);
            minus_neighbour.connect_neighbouring_element(minus_neighbour_side, &plus_neighbour, plus_neighbour_side);


            this->connect_neighbour(plane::plus, &plus_neighbour, plus_neighbour_side,
                                    plus_neighbour_is_transposed, plus_neighbour_is_reversed_along_x, plus_neighbour_is_reversed_along_y);

            plus_neighbour.connect_neighbouring_face(plus_neighbour_side, this, plane::plus,
                                                     plus_neighbour_is_transposed, plus_neighbour_is_reversed_along_x, plus_neighbour_is_reversed_along_y);
            plus_neighbour.connect_neighbouring_element(plus_neighbour_side, &minus_neighbour, minus_neighbour_side);


            // resize me
            resize_me();

        }


    private:

        void resize() override
        {
            // fetch minus neighbour
            const auto &minus_neighbour = this->_neighbours.minus();

            // resize my father
            face_interface_implementation_type::resize(*minus_neighbour.handle, minus_neighbour.side,
                                                       true,
                                                       minus_neighbour.is_transposed, minus_neighbour.is_reversed_along_x, minus_neighbour.is_reversed_along_y);

            // resize me
            resize_me();

        }

        void initialize(scalar t) override
        {
            (void)t;

            // fetch neighbours
            const auto &minus_neighbour = this->_neighbours.minus();
            const auto &plus_neighbour = this->_neighbours.plus();

            // check if actually conforming
            const auto &N = *this->_num_points_along_x;
            const auto &M = *this->_num_points_along_y;
            const auto &num_points_plus = plus_neighbour.handle->num_points(plus_neighbour.side);
            const auto &N_plus = plus_neighbour.is_transposed ? std::get<1>(num_points_plus) : std::get<0>(num_points_plus);
            const auto &M_plus = plus_neighbour.is_transposed ? std::get<0>(num_points_plus) : std::get<1>(num_points_plus);

            if ((N_plus != N) || (M_plus != M)) {
                std::runtime_error excp("naiveDG::Conforming_face::initialize: "
                    "this face is defined as conforming, but is currently connecting elements of different polynomial degree.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            // create comms
            this->comms = std::make_unique<const neighcomms>(
                create_my_comms(*minus_neighbour.handle, minus_neighbour.side,
                                minus_neighbour.is_transposed, minus_neighbour.is_reversed_along_x, minus_neighbour.is_reversed_along_y,
                                *plus_neighbour.handle, plus_neighbour.side,
                                plus_neighbour.is_transposed, plus_neighbour.is_reversed_along_x, plus_neighbour.is_reversed_along_y));

        }

        void outputs(scalar t) override
        {
            (void)t;

            // average and artificial viscosities: the mean of the neighbours
            const auto mu_average = 0.5 * (this->_neighbours.plus().handle->average_viscosity() + this->_neighbours.minus().handle->average_viscosity());
            const auto mu_artificial = 0.5 * (this->_neighbours.plus().handle->artificial_viscosity() + this->_neighbours.minus().handle->artificial_viscosity());

            // calculate numerical fluxes
            this->numerical_fluxes(mu_average, mu_artificial);

        }

        void state(scalar t) override
        {
            (void)t;
            this->numerical_state();
        }


        void resize_me()
        {
            // diffusion treatment
            const auto &minus_neighbour = this->_neighbours.minus();
            const auto &plus_neighbour = this->_neighbours.plus();
            const auto &N = *this->_num_points_along_x;
            const auto &M = *this->_num_points_along_y;

            const auto face_max_polydeg_plus2 = std::max(N, M) + 1;

            // before
            //const auto inv_normal_distance = _area / std::min(minus_neighbour.volume(), plus_neighbour.volume());

            // new form
            const auto inv_normal_distance = *std::max_element(this->_scales.cbegin(), this->_scales.cend()) *
                std::max(*std::max_element(minus_neighbour.handle->inv_jacobians().cbegin(), minus_neighbour.handle->inv_jacobians().cend(), [](scalar a, scalar b) { return std::abs(a) < std::abs(b); }),
                         *std::max_element(plus_neighbour.handle->inv_jacobians().cbegin(), plus_neighbour.handle->inv_jacobians().cend(), [](scalar a, scalar b) { return std::abs(a) < std::abs(b); }));

            this->_penalty_factor = this->_penalty_sigma0 * inv_normal_distance * face_max_polydeg_plus2;

        }


        static neighcomms create_my_comms(const element_interface_type &minus_neighbour, side minus_neighbour_side,
                                          bool minus_neighbour_is_transposed, bool minus_neighbour_is_reversed_along_x, bool minus_neighbour_is_reversed_along_y,
                                          const element_interface_type &plus_neighbour, side plus_neighbour_side,
                                          bool plus_neighbour_is_transposed, bool plus_neighbour_is_reversed_along_x, bool plus_neighbour_is_reversed_along_y)
        {
            // Communications for the internal face: links with the neighbours, establishing comms
            const auto &num_points_along_x = base_type::get_Nx_face_from_the_leading_neighbour(minus_neighbour, minus_neighbour_side, minus_neighbour_is_transposed);
            const auto &num_points_along_y = base_type::get_Ny_face_from_the_leading_neighbour(minus_neighbour, minus_neighbour_side, minus_neighbour_is_transposed);

            const twoplanes<range> ranges_x_face{
                minus_neighbour_is_reversed_along_x ? range(num_points_along_x - 1, 0, -1) : range(0, num_points_along_x - 1),
                plus_neighbour_is_reversed_along_x ? range(num_points_along_x - 1, 0, -1) : range(0, num_points_along_x - 1),
            };

            const twoplanes<range> ranges_y_face{
                minus_neighbour_is_reversed_along_y ? range(num_points_along_y - 1, 0, -1) : range(0, num_points_along_y - 1),
                plus_neighbour_is_reversed_along_y ? range(num_points_along_y - 1, 0, -1) : range(0, num_points_along_y - 1),
            };

            const twoplanes<bool> transp{
                minus_neighbour_is_transposed,
                plus_neighbour_is_transposed,
            };

            const twoplanes<std::size_t> nrows{
                std::get<0>(minus_neighbour.num_points(minus_neighbour_side)),
                std::get<0>(plus_neighbour.num_points(plus_neighbour_side))
            };

            return neighcomms{
                decltype(neighcomms::states){ make_const_surface_view(minus_neighbour.sides(minus_neighbour_side).states, nrows.minus(), ranges_x_face.minus(), ranges_y_face.minus(), transp.minus()),
                                              make_const_surface_view(plus_neighbour.sides(plus_neighbour_side).states, nrows.plus(), ranges_x_face.plus(), ranges_y_face.plus(), transp.plus())
                },

                decltype(neighcomms::diffusion_fluxes){ make_const_surface_view(minus_neighbour.sides(minus_neighbour_side).diffusion_fluxes, nrows.minus(), ranges_x_face.minus(), ranges_y_face.minus(), transp.minus()),
                                                        make_const_surface_view(plus_neighbour.sides(plus_neighbour_side).diffusion_fluxes, nrows.plus(), ranges_x_face.plus(), ranges_y_face.plus(), transp.plus())
                }
            };

        }

    };


    template<class ElementInterface,
             class External,
             class RiemannSolver>
    class Boundary_face final : public Basic_external_face<Face_interface_conforming_impl<ElementInterface, RiemannSolver>, const typename External::interface_type *>
    {
        //
        // The conforming face at the domain boundaries, only a small variation over the Conforming_face class. The orientation
        // is always defined by the inner element, which is at the same time the "minus" neighbour and the leading one (we get
        // the geometric info from it).
        //

    public:

        using base_type = Basic_external_face<Face_interface_conforming_impl<ElementInterface, RiemannSolver>, const typename External::interface_type *>;
        using typename base_type::element_interface_type;
        using typename base_type::external_interface_type;


        using face_interface_implementation_type = typename base_type::face_interface_implementation_type;
        using Riemann_solver_type = typename face_interface_implementation_type::Riemann_solver_type;
        using neighcomms = typename face_interface_implementation_type::neighcomms;
        using thermo_type = typename face_interface_implementation_type::thermo_type;
        using output_state_type = typename face_interface_implementation_type::output_state_type;

        using external_type = External;


        Boundary_face(element_interface_type& internal_neighbour, side internal_neighbour_side,
                      external_interface_type& external_neighbour,
                      const thermo_type &thermo, scalar penalty_sigma0) :
            base_type(internal_neighbour, internal_neighbour_side,
                      true,
                      false, false, false,
                      base_type::get_Nx_face_from_the_leading_neighbour(internal_neighbour, internal_neighbour_side, false),
                      base_type::get_Ny_face_from_the_leading_neighbour(internal_neighbour, internal_neighbour_side, false),
                      base_type::get_quadras_from_the_leading_neighbour(internal_neighbour, internal_neighbour_side, false),
                      thermo, penalty_sigma0)
        {
            this->connect_neighbour(plane::minus, &internal_neighbour, internal_neighbour_side);

            internal_neighbour.connect_neighbouring_face(internal_neighbour_side, this);


            this->connect_neighbour(plane::plus, &external_neighbour);

            external_neighbour.connect_neighbouring_face(plane::plus, this);
            external_neighbour.connect_neighbouring_element(internal_neighbour_side, &internal_neighbour);


            // resize me
            resize_me();

        }


    private:

        void resize() override
        {
            // fetch minus neighbour
            const auto &internal_neighbour = *this->_internal_neighbour;

            // resize my father
            face_interface_implementation_type::resize(internal_neighbour, this->side_of_the_internal_neighbour,
                                                       true,
                                                       false, false, false);

            // resize me
            resize_me();

        }

        void initialize(scalar t) override
        {
            (void)t;

            // fetch neighbours
            const auto &internal_neighbour = *this->_internal_neighbour;
            const auto &external_neighbour = *this->_external_neighbour;

            // check if actually conforming
            const auto &N = *this->_num_points_along_x;
            const auto &M = *this->_num_points_along_y;
            const auto total_points = N * M;
            const auto &external_states = external_neighbour.side().states;
            const auto &external_diffusion_fluxes = external_neighbour.side().diffusion_fluxes;

            if ((external_states.size() != total_points) || (external_diffusion_fluxes.size() != total_points)) {
                std::runtime_error excp("naiveDG::Boundary_face::initialize: "
                    "this face is defined as conforming, but is currently connecting Mesh_components of different polynomial degree.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            // create comms
            this->comms = std::make_unique<const neighcomms>(create_my_comms(internal_neighbour, this->side_of_the_internal_neighbour,
                                                                             external_neighbour));

        }

        void outputs(scalar t) override
        {
            (void)t;

            // average & artificial viscosities: take the internal values
            const auto mu_average = this->_internal_neighbour->average_viscosity();
            const auto mu_artificial = this->_internal_neighbour->artificial_viscosity();

            if_constexpr (!external_type::prescribes_flux) {
                // use the Riemann solver to create a numerical flux, just as with the internal edges
                this->numerical_fluxes(mu_average, mu_artificial);
            }
            else {
                // if the External ("plus" neighbour) explicitly prescribes flux, its contravariant advection flux
                // should be stored in its "state" vector
              const auto &N = *this->_num_points_along_x;
              const auto &M = *this->_num_points_along_y;
                for (auto j = 0u; j < M; ++j) {
                    for (auto i = 0u; i < N; ++i) {
                      const auto ij = i + N * j;
                        const auto &n = std::get<0>(this->_normal_tan1_tan2[ij]);
                        const auto &absJa = this->_scales[ij];

                        const auto &cadv = this->comms->states.plus()(i, j);
                        const auto &dff = this->comms->diffusion_fluxes.plus()(i, j);

                        this->_contrafluxes_star_minus[ij] = (cadv + dff * n) * absJa;
                    }
                }

            }

        }

        void state(scalar t) override
        {
            (void)t;

            if_constexpr (external_type::active_for_numerical_state) {
                // create a numerical state by mixing the neighbouring ones, just as with internal edges
                this->numerical_state();
            }
            else {
                // simply grab the state from the internal neighbour ("minus" neighbour). The _state_jumpsqr
                // factor used for numerical diffusion is zero.
                const auto &N = *this->_num_points_along_x;
                const auto &M = *this->_num_points_along_y;

                for (auto j = 0u; j < M; ++j) {
                    for (auto i = 0u; i < N; ++i) {
                        const auto ij = i + N * j;

                        const auto &n = std::get<0>(this->_normal_tan1_tan2[ij]);
                        const auto &absJa = this->_scales[ij];

                        const auto q_m_out = output_state_type(this->comms->states.minus()(i, j), this->_thermo);

                        if_constexpr (Riemann_solver_type::chosen_gradient_method == gradient_method::BR1) {
                            this->_contrastates_star_minus[ij] = outer(q_m_out, n) * absJa;
                        }
                        else {
                            // q* - q_inner = 0
                            this->_contrastates_star_minus[ij] = 0.;
                        }

                    }
                }

            }


        }


        void resize_me()
        {
            // diffusion treatment
            const auto &internal_neighbour = *this->_internal_neighbour;
            const auto &N = *this->_num_points_along_x;
            const auto &M = *this->_num_points_along_y;

            const auto face_max_polydeg_plus2 = std::max(N, M) + 1;

            // before
            //const auto inv_normal_distance = _area / internal_neighbour.volume();

            // new form
            const auto inv_normal_distance = *std::max_element(this->_scales.cbegin(), this->_scales.cend()) *
                (*std::max_element(internal_neighbour.inv_jacobians().cbegin(), internal_neighbour.inv_jacobians().cend(), [](scalar a, scalar b) { return std::abs(a) < std::abs(b); }));

            this->_penalty_factor = this->_penalty_sigma0 * inv_normal_distance * face_max_polydeg_plus2;

        }


        bool is_at_mesh_boundary() const override { return true; }


        static neighcomms create_my_comms(const element_interface_type& internal_neighbour, side internal_neighbour_side,
                                          const external_interface_type& external_neighbour)
        {
            // Communications for the external face: links with the neighbours, establishing comms.
            // With boundary faces we have the freedom to never reverse axes and never transpose.
            const auto &num_points_along_x = base_type::get_Nx_face_from_the_leading_neighbour(internal_neighbour, internal_neighbour_side, false);
            const auto &num_points_along_y = base_type::get_Ny_face_from_the_leading_neighbour(internal_neighbour, internal_neighbour_side, false);

            const auto range_x_face = range(0, num_points_along_x - 1);
            const auto range_y_face = range(0, num_points_along_y - 1);

            const auto &external_states = external_neighbour.side().states;
            const auto &external_diffusion_fluxes = external_neighbour.side().diffusion_fluxes;

            return neighcomms{
                decltype(neighcomms::states){ make_const_surface_view(internal_neighbour.sides(internal_neighbour_side).states, num_points_along_x, range_x_face, range_y_face, false),
                                              make_const_surface_view(external_states, num_points_along_x, range_x_face, range_y_face, false)
                },

                decltype(neighcomms::diffusion_fluxes){ make_const_surface_view(internal_neighbour.sides(internal_neighbour_side).diffusion_fluxes, num_points_along_x, range_x_face, range_y_face, false),
                                                        make_const_surface_view(external_diffusion_fluxes, num_points_along_x, range_x_face, range_y_face, false)
                }

            };

        }

    };


    template<class ElementInterface,
             class RiemannSolver>
    class Pmortar_face final : public Basic_internal_face<Face_interface<ElementInterface, typename RiemannSolver::contraflux_star_type>, const ElementInterface *>, public RiemannSolver
    {
        //
        // Mortar that acts as an (internal) face between 2 elements of different polynomial degree.
        //

    public:

        using base_type = Basic_internal_face<Face_interface<ElementInterface, typename RiemannSolver::contraflux_star_type>, const ElementInterface *>;
        using typename base_type::element_interface_type;
        using face_interface_type = typename base_type::face_interface_type;
        using face_interface_implementation_type = typename base_type::face_interface_implementation_type;

        using Riemann_solver_type = RiemannSolver;
        using typename Riemann_solver_type::thermo_type;

        using state_type = typename face_interface_implementation_type::state_type;
        using output_state_type = typename face_interface_implementation_type::output_state_type;
        using contraflux_star_type = typename face_interface_implementation_type::contraflux_star_type;
        using contrastate_star_type = typename face_interface_implementation_type::contrastate_star_type;
        using flux_type = typename element_interface_type::flux_type;

        using neighcomms = typename Face_interface_conforming_impl<ElementInterface, RiemannSolver>::neighcomms; // communication with neighbours is done the same way as in the conforming edge

        using surface_projection_mode = projection_group::surface_projection_mode;


        Pmortar_face(element_interface_type& minus_neighbour, side minus_neighbour_side,
                     bool minus_neighbour_is_transposed, bool minus_neighbour_is_reversed_along_x, bool minus_neighbour_is_reversed_along_y,
                     element_interface_type& plus_neighbour, side plus_neighbour_side,
                     bool plus_neighbour_is_transposed, bool plus_neighbour_is_reversed_along_x, bool plus_neighbour_is_reversed_along_y,
                     projection_group &projector_,
                     const thermo_type &thermo, scalar penalty_sigma0) :

            Riemann_solver_type(thermo),
            _num_points_along_x_face{ get_neighbours_Nx_face(minus_neighbour, minus_neighbour_side, minus_neighbour_is_transposed,
                                                             plus_neighbour, plus_neighbour_side, plus_neighbour_is_transposed) },
            _node_modes_along_x_face{ get_neighbours_node_modes_along_x_face(minus_neighbour, minus_neighbour_side, minus_neighbour_is_transposed,
                                                                             plus_neighbour, plus_neighbour_side, plus_neighbour_is_transposed) },
            _num_points_along_y_face{ get_neighbours_Ny_face(minus_neighbour, minus_neighbour_side, minus_neighbour_is_transposed,
                                                             plus_neighbour, plus_neighbour_side, plus_neighbour_is_transposed) },
            _node_modes_along_y_face{ get_neighbours_node_modes_along_y_face(minus_neighbour, minus_neighbour_side, minus_neighbour_is_transposed,
                                                                             plus_neighbour, plus_neighbour_side, plus_neighbour_is_transposed) },
            _projector{ projector_ },
            _state_jumpsqr{ 0. },
            _penalty_sigma0{ penalty_sigma0 },
            _penalty_factor{ 0. }
        {

            // connect with both neighbours
            this->connect_neighbour(plane::minus, &minus_neighbour, minus_neighbour_side,
                                    minus_neighbour_is_transposed, minus_neighbour_is_reversed_along_x, minus_neighbour_is_reversed_along_y);

            minus_neighbour.connect_neighbouring_face(minus_neighbour_side, this, plane::minus,
                                                      minus_neighbour_is_transposed, minus_neighbour_is_reversed_along_x, minus_neighbour_is_reversed_along_y);
            minus_neighbour.connect_neighbouring_element(minus_neighbour_side, &plus_neighbour, plus_neighbour_side);


            this->connect_neighbour(plane::plus, &plus_neighbour, plus_neighbour_side,
                                    plus_neighbour_is_transposed, plus_neighbour_is_reversed_along_x, plus_neighbour_is_reversed_along_y);

            plus_neighbour.connect_neighbouring_face(plus_neighbour_side, this, plane::plus,
                                                     plus_neighbour_is_transposed, plus_neighbour_is_reversed_along_x, plus_neighbour_is_reversed_along_y);
            plus_neighbour.connect_neighbouring_element(plus_neighbour_side, &minus_neighbour, minus_neighbour_side);


            // resize me
            resize();

        }


    private:

        void resize() noexcept(false) override
        {
            // resize my containers
            const auto total_points_minus = (*_num_points_along_x_face.minus()) * (*_num_points_along_y_face.minus());
            _contrafluxes_star.minus().resize(total_points_minus);
            _contrastates_star.minus().resize(total_points_minus);

            const auto total_points_plus = (*_num_points_along_x_face.plus()) * (*_num_points_along_y_face.plus());
            _contrafluxes_star.plus().resize(total_points_plus);
            _contrastates_star.plus().resize(total_points_plus);

            // refresh conforming characterization of the minus neighbour's face
            const auto &minus_neighbour = this->_neighbours.minus();
            scalar area_minus;
            std::tie(_normal_tan1_tan2.minus(), _scales.minus(), area_minus) =
                minus_neighbour.handle->conforming_side_evaluation(minus_neighbour.side,
                                                                   minus_neighbour.is_transposed,
                                                                   minus_neighbour.is_reversed_along_x,
                                                                   minus_neighbour.is_reversed_along_y);

            // refresh conforming characterization of the plus neighbour's face
            const auto &plus_neighbour = this->_neighbours.plus();
            scalar area_plus;
            std::tie(_normal_tan1_tan2.plus(), _scales.plus(), area_plus) =
                plus_neighbour.handle->conforming_side_evaluation(plus_neighbour.side,
                                                                  plus_neighbour.is_transposed,
                                                                  plus_neighbour.is_reversed_along_x,
                                                                  plus_neighbour.is_reversed_along_y);

            // change sign of the plus() normals, since we ALWAYS define them from minus face to plus face.
            // this means that we also have to change the sign of tan2 to maintain a coherent local face
            // frame orientation, which should be defined by tan2 = cross(normal, tan1)
            for (auto &&n_t1_t2 : _normal_tan1_tan2.plus()) {
                auto &n = std::get<0>(n_t1_t2);
                n *= -1.;

                auto &t2 = std::get<2>(n_t1_t2);
                t2 *= -1.;
            }

            // sanity check: all areas should be the same
            static constexpr const scalar tol = 1e5;
            if (eq_fp<scalar>(area_minus, area_plus, tol)) {
                _area = area_minus;
            }
            else {
                std::cerr << "naiveDG::Pmortar_face::resize: WARNING face areas calculated from the two contiguous mappings are not the same ("
                          << area_minus << " vs " << area_plus << ", err = " << std::abs(area_minus - area_plus) << ")..." << std::endl;

                _area = 0.5 * (area_minus + area_plus);
            }


            // build the mortar
            mortar = build_mortar();


            // diffusion treatment
            const auto face_max_polydeg_plus2 = std::max(mortar.num_points_along_x, mortar.num_points_along_y) + 1;

            // before
            //const auto inv_normal_distance = _area / std::min((minus_neighbour.handle->volume(), plus_neighbour.handle->volume());

            // new form
            const auto inv_normal_distance = *std::max_element(mortar.scales.cbegin(), mortar.scales.cend()) *
                std::max(*std::max_element(minus_neighbour.handle->inv_jacobians().cbegin(), minus_neighbour.handle->inv_jacobians().cend(), [](scalar a, scalar b) { return std::abs(a) < std::abs(b); }),
                         *std::max_element(plus_neighbour.handle->inv_jacobians().cbegin(), plus_neighbour.handle->inv_jacobians().cend(), [](scalar a, scalar b) { return std::abs(a) < std::abs(b); }));

            _penalty_factor = _penalty_sigma0 * inv_normal_distance * face_max_polydeg_plus2;


        }

        void initialize(scalar t) override
        {
            (void)t;

            // fetch neighbours
            const auto &minus_neighbour = this->_neighbours.minus();
            const auto &plus_neighbour = this->_neighbours.plus();


            // create comms
            comms = std::make_unique<const neighcomms>(
                create_my_comms(_num_points_along_x_face, _num_points_along_y_face,
                                *minus_neighbour.handle, minus_neighbour.side,
                                minus_neighbour.is_transposed, minus_neighbour.is_reversed_along_x, minus_neighbour.is_reversed_along_y,
                                *plus_neighbour.handle, plus_neighbour.side,
                                plus_neighbour.is_transposed, plus_neighbour.is_reversed_along_x, plus_neighbour.is_reversed_along_y));

        }

        void state(scalar t) override
        {
            (void)t;

            // project the neighbours' states
            take2mortar(mortar.states, comms->states);

            // diffusion treatment
            _state_jumpsqr = 0.;

            // calculation of the face's contrastates_star
            for (auto jm = 0u; jm < mortar.num_points_along_y; ++jm) {
                for (auto im = 0u; im < mortar.num_points_along_x; ++im) {
                    const auto ij_m = im + mortar.num_points_along_x * jm;

                    // calculate the contrastate at the mortar
                    const auto &q_m = mortar.states.minus()[ij_m];
                    const auto &q_p = mortar.states.plus()[ij_m];
                    const auto &n = std::get<0>(mortar.normal_tan1_tan2[ij_m]);
                    const auto &absJa = mortar.scales[ij_m];

                    const auto q_m_out = output_state_type(q_m, this->_thermo);
                    const auto q_p_out = output_state_type(q_p, this->_thermo);
                    mortar.contrastates_star[ij_m] = outer(this->state_star(q_m_out, q_p_out), n) * absJa;


                    // diffusion treatment
                    const auto &w_i = std::get<0>(mortar.quadras)->weights()[im];
                    const auto &w_j = std::get<1>(mortar.quadras)->weights()[jm];
                    const auto q_sum = q_m + q_p;
                    const auto twojump = 2. * (q_m - q_p);
                    std::remove_const_t<decltype(q_sum)> nodal_jump;
                    for (auto count = 0u; count < decltype(q_sum)::size; ++count) {
                        nodal_jump[count] = twojump[count] / std::max(std::abs(q_sum[count]), eps) * sign(q_sum[count]);
                    }
                    _state_jumpsqr += (w_i * w_j * absJa) * (nodal_jump * nodal_jump);

                }
            }

            // project from mortar onto minus and plus planes
            take2planes(_contrastates_star, mortar.contrastates_star);

        }

        void outputs(scalar t) override
        {
            (void)t;

            // penalty sigma for contradiffusion calculation
            const auto mu_artificial = 0.5 * (this->_neighbours.plus().handle->artificial_viscosity() + this->_neighbours.minus().handle->artificial_viscosity());
            const auto mu_average = 0.5 * (this->_neighbours.plus().handle->average_viscosity() + this->_neighbours.minus().handle->average_viscosity());
            const auto penalty_sigma = _penalty_factor * mu_average + mu_artificial * _area;

            // project the neighbours' diffusion fluxes
            take2mortar(mortar.diffusion_fluxes, comms->diffusion_fluxes);

            // calculation of the edge's contrafluxes
            for (auto ij_m = 0u; ij_m < mortar.total_points; ++ij_m) {

                // calculate the contraflux at the mortar
                const auto &q_m = mortar.states.minus()[ij_m];
                const auto &q_p = mortar.states.plus()[ij_m];
                const auto &dff_m = mortar.diffusion_fluxes.minus()[ij_m];
                const auto &dff_p = mortar.diffusion_fluxes.plus()[ij_m];
                const auto &n = std::get<0>(mortar.normal_tan1_tan2[ij_m]);
                const auto &t1 = std::get<1>(mortar.normal_tan1_tan2[ij_m]);
                const auto &t2 = std::get<2>(mortar.normal_tan1_tan2[ij_m]);
                const auto &absJa = mortar.scales[ij_m];
                const auto jump = q_m - q_p; // NEVER touch this

                const auto cadv_star = this->advection_flux_star(q_m, q_p, n, t1, t2);
                const auto cdiff_star = this->mean_flux(dff_m, dff_p) * n + penalty_sigma * jump;

                mortar.contrafluxes_star[ij_m] = (cadv_star + cdiff_star) * absJa;

            }

            // project back from mortar onto minus and plus planes
            take2planes(_contrafluxes_star, mortar.contrafluxes_star);

        }


        // interface functions
        const std::vector<Vector3d::basis>& normal_tan1_tan2(const element_interface_type *caller) const override final { return return_from_face(_normal_tan1_tan2, caller); }

        const std::vector<scalar>& scales(const element_interface_type *caller) const override final { return return_from_face(_scales, caller); }

        const std::vector<contraflux_star_type>& contrafluxes_star(const element_interface_type *caller) const override final { return return_from_face(_contrafluxes_star, caller); }

        const std::vector<contrastate_star_type>& contrastates_star(const element_interface_type *caller) const override final { return return_from_face(_contrastates_star, caller); }

        scalar area() const override final { return _area; }

        const state_type& state_jumpsqr() const override final { return _state_jumpsqr; }

        template<typename T>
        const T& return_from_face(const twoplanes<T> &my_property, const element_interface_type *caller) const noexcept(false)
        {
            if (caller == this->_neighbours.plus().handle) {
                return my_property.plus();
            }
            else if (caller == this->_neighbours.minus().handle) {
                return my_property.minus();
            }
            else {
                std::runtime_error excp("naiveDG::Pmortar_face::return_from_face: the caller element is not a neighbour.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
        }


        // info to distribute to the neighbours,
        // now we need to store both faces since they'll have different sizes
        twoplanes<std::vector<contraflux_star_type>> _contrafluxes_star;
        twoplanes<std::vector<contrastate_star_type>> _contrastates_star;
        twoplanes<std::vector<Vector3d::basis>> _normal_tan1_tan2;
        twoplanes<std::vector<scalar>> _scales;
        scalar _area;

        // info about the neighbours' polynomial degree
        const twoplanes<const std::size_t *const> _num_points_along_x_face;
        const twoplanes<const node_mode *const> _node_modes_along_x_face;
        const twoplanes<const std::size_t *const> _num_points_along_y_face;
        const twoplanes<const node_mode *const> _node_modes_along_y_face;

        // handle to the projection_group that contains all of the projection matrices. On
        // initialization, the face will insert into the _projector all the necessary projection
        // matrices that were not already precalculated.
        projection_group &_projector;

        // mortar data (projected magnitudes from the neighbours to the mortar), never distributed
        struct mortardata
        {
            twoplanes<std::vector<state_type>> states;
            twoplanes<std::vector<flux_type>> diffusion_fluxes;

            std::vector<contraflux_star_type> contrafluxes_star;
            std::vector<contrastate_star_type> contrastates_star;

            twoplanes<surface_projection_mode> projection_mode;

            std::vector<Vector3d::basis> normal_tan1_tan2;
            std::vector<scalar> scales;

            std::size_t num_points_along_x; // these determine the true mortar degree
            node_mode node_mode_along_x;
            std::size_t num_points_along_y;
            node_mode node_mode_along_y;
            std::size_t total_points;

            // (only needed for artificial diffusion treatment...)
            std::tuple<const quadrature_group *, const quadrature_group *> quadras;

        };
        mortardata mortar;

        // communication with the neighbouring elements, works the same as for the conforming edge
        std::unique_ptr<const neighcomms> comms;

        // diffusion treatment
        state_type _state_jumpsqr;
        const scalar _penalty_sigma0;
        scalar _penalty_factor;


        template<typename SourceType, typename DestType>
        void take2mortar(DestType &mortar_properties, const SourceType &neighs_property) const
        {
            // minus plane solution onto mortar
            _projector.project_surface_property(mortar.projection_mode.minus(),
                                                neighs_property.minus(), mortar_properties.minus(),
                                                *_num_points_along_x_face.minus(), *_node_modes_along_x_face.minus(),
                                                *_num_points_along_y_face.minus(), *_node_modes_along_y_face.minus(),
                                                mortar.num_points_along_x, mortar.node_mode_along_x,
                                                mortar.num_points_along_y, mortar.node_mode_along_y);

            // plus plane solution onto mortar
            _projector.project_surface_property(mortar.projection_mode.plus(),
                                                neighs_property.plus(), mortar_properties.plus(),
                                                *_num_points_along_x_face.plus(), *_node_modes_along_x_face.plus(),
                                                *_num_points_along_y_face.plus(), *_node_modes_along_y_face.plus(),
                                                mortar.num_points_along_x, mortar.node_mode_along_x,
                                                mortar.num_points_along_y, mortar.node_mode_along_y);
        }

        template<typename SourceType, typename DestType>
        void take2planes(DestType &faces_property, const SourceType &mortar_property) const
        {
            // mortar solution onto minus plane
            _projector.project_surface_property(mortar.projection_mode.minus(),
                                                mortar_property, faces_property.minus(),
                                                mortar.num_points_along_x, mortar.node_mode_along_x,
                                                mortar.num_points_along_y, mortar.node_mode_along_y,
                                                *_num_points_along_x_face.minus(), *_node_modes_along_x_face.minus(),
                                                *_num_points_along_y_face.minus(), *_node_modes_along_y_face.minus());
            // mortar solution onto plus plane
            _projector.project_surface_property(mortar.projection_mode.plus(),
                                                mortar_property, faces_property.plus(),
                                                mortar.num_points_along_x, mortar.node_mode_along_x,
                                                mortar.num_points_along_y, mortar.node_mode_along_y,
                                                *_num_points_along_x_face.plus(), *_node_modes_along_x_face.plus(),
                                                *_num_points_along_y_face.plus(), *_node_modes_along_y_face.plus());

        }


        mortardata build_mortar() const
        {
            //
            // Now we have to build the mortar, whose degrees along x/y are given by the maximum neighbour degrees
            // along x/y
            //
            mortardata ret;


            // mortar criteria: get the highest degree
            if (*_num_points_along_x_face.minus() >= *_num_points_along_x_face.plus()) {
                ret.num_points_along_x = *_num_points_along_x_face.minus();
                ret.node_mode_along_x = *_node_modes_along_x_face.minus();
            }
            else {
                ret.num_points_along_x = *_num_points_along_x_face.plus();
                ret.node_mode_along_x = *_node_modes_along_x_face.plus();
            }

            if (*_num_points_along_y_face.minus() >= *_num_points_along_y_face.plus()) {
                ret.num_points_along_y = *_num_points_along_y_face.minus();
                ret.node_mode_along_y = *_node_modes_along_y_face.minus();
            }
            else {
                ret.num_points_along_y = *_num_points_along_y_face.plus();
                ret.node_mode_along_y = *_node_modes_along_y_face.plus();
            }

            ret.total_points = ret.num_points_along_x * ret.num_points_along_y;


            // resize storage
            ret.states.resize(ret.total_points);
            ret.diffusion_fluxes.resize(ret.total_points);
            ret.contrastates_star.resize(ret.total_points);
            ret.contrafluxes_star.resize(ret.total_points);


            // quadras
            const auto &minus_neighbour = this->_neighbours.minus();
            const auto &plus_neighbour = this->_neighbours.plus();

            const auto &quadras_minus = minus_neighbour.handle->interp(minus_neighbour.side);
            const auto &quadras_plus = plus_neighbour.handle->interp(plus_neighbour.side);

            const auto &quadra_mortar_x = (*_num_points_along_x_face.minus() >= *_num_points_along_x_face.plus()) ?
                                          (minus_neighbour.is_transposed ? std::get<1>(quadras_minus) : std::get<0>(quadras_minus)) :
                                          (plus_neighbour.is_transposed ? std::get<1>(quadras_plus) : std::get<0>(quadras_plus));

            const auto &quadra_mortar_y = (*_num_points_along_y_face.minus() >= *_num_points_along_y_face.plus()) ?
                                          (minus_neighbour.is_transposed ? std::get<0>(quadras_minus) : std::get<1>(quadras_minus)) :
                                          (plus_neighbour.is_transposed ? std::get<0>(quadras_plus) : std::get<1>(quadras_plus));

            ret.quadras = std::tuple<const quadrature_group *, const quadrature_group *>{ &quadra_mortar_x, &quadra_mortar_y };


            // get projection types
            ret.projection_mode.minus() = projection_group::establish_surface_projection_mode(*_num_points_along_x_face.minus(), *_node_modes_along_x_face.minus(),
                                                                                              *_num_points_along_y_face.minus(), *_node_modes_along_y_face.minus(),
                                                                                              ret.num_points_along_x, ret.node_mode_along_x,
                                                                                              ret.num_points_along_y, ret.node_mode_along_y);

            ret.projection_mode.plus() = projection_group::establish_surface_projection_mode(*_num_points_along_x_face.plus(), *_node_modes_along_x_face.plus(),
                                                                                             *_num_points_along_y_face.plus(), *_node_modes_along_y_face.plus(),
                                                                                             ret.num_points_along_x, ret.node_mode_along_x,
                                                                                             ret.num_points_along_y, ret.node_mode_along_y);


            // check that all the required projection matrices exist!
            for (auto plane_ : std::array<plane, 2>{ plane::minus, plane::plus }) {
                const auto &p = ret.projection_mode[plane_];

                const auto quadras_neighbour = this->_neighbours[plane_].handle->interp(this->_neighbours[plane_].side);

                if (p != surface_projection_mode::none) {
                    const auto &quadra_neighbour_x = (this->_neighbours[plane_].is_transposed) ? std::get<1>(quadras_neighbour) : std::get<0>(quadras_neighbour);
                    _projector.insert(quadra_mortar_x, quadra_neighbour_x);
                    _projector.insert(quadra_neighbour_x, quadra_mortar_x);

                    const auto &quadra_neighbour_y = (this->_neighbours[plane_].is_transposed) ? std::get<0>(quadras_neighbour) : std::get<1>(quadras_neighbour);
                    _projector.insert(quadra_mortar_y, quadra_neighbour_y);
                    _projector.insert(quadra_neighbour_y, quadra_mortar_y);

                }

            }


            // get the mortar's mapping info: normals, tangents1, tangents2, scales
            if (ret.projection_mode.minus() == surface_projection_mode::none) {
                ret.normal_tan1_tan2 = _normal_tan1_tan2.minus();
                ret.scales = _scales.minus();
            }
            else if (ret.projection_mode.plus() == surface_projection_mode::none) {
                ret.normal_tan1_tan2 = _normal_tan1_tan2.plus();
                ret.scales = _scales.plus();
            }
            else {
                // The mortar scales and local frame (normal_tan1_tan2) arise from adapting the neighbour's magnitudes to the
                // mortar's polynomial degree. To do this, we adapt the higher degree neighbour to the mortar degree
                const auto degree_minus = *_num_points_along_x_face.minus() * *_num_points_along_y_face.minus();
                const auto degree_plus = *_num_points_along_x_face.plus() * *_num_points_along_y_face.plus();

                const plane hio_plane = (degree_minus >= degree_plus) ? plane::minus : plane::plus;

                std::tie(ret.normal_tan1_tan2, ret.scales) =
                    _projector.project_surface_mapping(_normal_tan1_tan2[hio_plane], _scales[hio_plane],
                                                       *_num_points_along_x_face[hio_plane], *_node_modes_along_x_face[hio_plane],
                                                       *_num_points_along_y_face[hio_plane], *_node_modes_along_y_face[hio_plane],
                                                       ret.num_points_along_x, ret.node_mode_along_x,
                                                       ret.num_points_along_y, ret.node_mode_along_y);
            }


            return ret;

        }


        // ctor helpers
        static decltype(_num_points_along_x_face) get_neighbours_Nx_face(const element_interface_type &minus_neighbour, side minus_neighbour_side, bool minus_neighbour_is_transposed,
                                                                         const element_interface_type &plus_neighbour, side plus_neighbour_side, bool plus_neighbour_is_transposed)
        {
            const auto &np_minus = minus_neighbour.num_points(minus_neighbour_side);
            const auto &Nx_minus = minus_neighbour_is_transposed ?
                                   std::get<1>(np_minus) : std::get<0>(np_minus);

            const auto &np_plus = plus_neighbour.num_points(plus_neighbour_side);
            const auto &Nx_plus = plus_neighbour_is_transposed ?
                                   std::get<1>(np_plus) : std::get<0>(np_plus);

            return decltype(_num_points_along_x_face){ &Nx_minus, &Nx_plus };

        }

        static decltype(_node_modes_along_x_face) get_neighbours_node_modes_along_x_face(const element_interface_type &minus_neighbour, side minus_neighbour_side, bool minus_neighbour_is_transposed,
                                                                                         const element_interface_type &plus_neighbour, side plus_neighbour_side, bool plus_neighbour_is_transposed)
        {
            const auto &quadras_minus = minus_neighbour.interp(minus_neighbour_side);
            const auto &node_mode_x_minus = minus_neighbour_is_transposed ?
                                            std::get<1>(quadras_minus).mode() : std::get<0>(quadras_minus).mode();

            const auto &quadras_plus = plus_neighbour.interp(plus_neighbour_side);
            const auto &node_mode_x_plus = plus_neighbour_is_transposed ?
                                           std::get<1>(quadras_plus).mode() : std::get<0>(quadras_plus).mode();

            return decltype(_node_modes_along_x_face){ &node_mode_x_minus, &node_mode_x_plus };

        }

        static decltype(_num_points_along_y_face) get_neighbours_Ny_face(const element_interface_type &minus_neighbour, side minus_neighbour_side, bool minus_neighbour_is_transposed,
                                                                         const element_interface_type &plus_neighbour, side plus_neighbour_side, bool plus_neighbour_is_transposed)
        {
            const auto &np_minus = minus_neighbour.num_points(minus_neighbour_side);
            const auto &Ny_minus = minus_neighbour_is_transposed ?
                                   std::get<0>(np_minus) : std::get<1>(np_minus);

            const auto &np_plus = plus_neighbour.num_points(plus_neighbour_side);
            const auto &Ny_plus = plus_neighbour_is_transposed ?
                                  std::get<0>(np_plus) : std::get<1>(np_plus);

            return decltype(_num_points_along_y_face){ &Ny_minus, &Ny_plus };

        }

        static decltype(_node_modes_along_y_face) get_neighbours_node_modes_along_y_face(const element_interface_type &minus_neighbour, side minus_neighbour_side, bool minus_neighbour_is_transposed,
                                                                                         const element_interface_type &plus_neighbour, side plus_neighbour_side, bool plus_neighbour_is_transposed)
        {
            const auto &quadras_minus = minus_neighbour.interp(minus_neighbour_side);
            const auto &node_mode_y_minus = minus_neighbour_is_transposed ?
                                            std::get<0>(quadras_minus).mode() : std::get<1>(quadras_minus).mode();

            const auto &quadras_plus = plus_neighbour.interp(plus_neighbour_side);
            const auto &node_mode_y_plus = plus_neighbour_is_transposed ?
                                           std::get<0>(quadras_plus).mode() : std::get<1>(quadras_plus).mode();

            return decltype(_node_modes_along_y_face){ &node_mode_y_minus, &node_mode_y_plus };

        }

        static neighcomms create_my_comms(const twoplanes<const std::size_t *const> &num_points_along_x_face, const twoplanes<const std::size_t *const> &num_points_along_y_face,
                                          const element_interface_type& minus_neighbour, side minus_neighbour_side,
                                          bool minus_neighbour_is_transposed, bool minus_neighbour_is_reversed_along_x, bool minus_neighbour_is_reversed_along_y,
                                          const element_interface_type& plus_neighbour, side plus_neighbour_side,
                                          bool plus_neighbour_is_transposed, bool plus_neighbour_is_reversed_along_x, bool plus_neighbour_is_reversed_along_y)
        {

            // link with the neighbours, establishing comms
            const twoplanes<range> ranges_x_face{
                minus_neighbour_is_reversed_along_x ? range(*num_points_along_x_face.minus() - 1, 0, -1) : range(0, *num_points_along_x_face.minus() - 1),
                plus_neighbour_is_reversed_along_x ? range(*num_points_along_x_face.plus() - 1, 0, -1) : range(0, *num_points_along_x_face.plus() - 1),
            };

            const twoplanes<range> ranges_y_face{
                minus_neighbour_is_reversed_along_y ? range(*num_points_along_y_face.minus() - 1, 0, -1) : range(0, *num_points_along_y_face.minus() - 1),
                plus_neighbour_is_reversed_along_y ? range(*num_points_along_y_face.plus() - 1, 0, -1) : range(0, *num_points_along_y_face.plus() - 1),
            };

            const twoplanes<bool> transp{
                minus_neighbour_is_transposed,
                plus_neighbour_is_transposed
            };

            const twoplanes<std::size_t> nrows{
                std::get<0>(minus_neighbour.num_points(minus_neighbour_side)),
                std::get<0>(plus_neighbour.num_points(plus_neighbour_side))
            };

            return neighcomms{
                decltype(neighcomms::states){ make_const_surface_view(minus_neighbour.sides(minus_neighbour_side).states, nrows.minus(), ranges_x_face.minus(), ranges_y_face.minus(), transp.minus()),
                                              make_const_surface_view(plus_neighbour.sides(plus_neighbour_side).states, nrows.plus(), ranges_x_face.plus(), ranges_y_face.plus(), transp.plus()) },

                decltype(neighcomms::diffusion_fluxes){ make_const_surface_view(minus_neighbour.sides(minus_neighbour_side).diffusion_fluxes, nrows.minus(), ranges_x_face.minus(), ranges_y_face.minus(), transp.minus()),
                                                        make_const_surface_view(plus_neighbour.sides(plus_neighbour_side).diffusion_fluxes, nrows.plus(), ranges_x_face.plus(), ranges_y_face.plus(), transp.plus()) }
            };

        }


    };


    template<class ElementInterface,
             typename ContraFluxStarType>
    class Dead_face final : public Face_interface<ElementInterface, ContraFluxStarType>
    {
        //
        // A dummy conforming face to place at the collapsed faces of pyramidal/tetrahedral/prismatic
        // elements (remember to use Gauss nodes for the elements with collapsed faces).
        // It returns zero for everything.
        //
        // NOTE: a Dead_face does not count as a Mesh_component, since it does not need "simulation"
        //       functions (state, outputs).
        //

    public:

        using base_type = Face_interface<ElementInterface, ContraFluxStarType>;
        using typename base_type::element_interface_type;
        using typename base_type::state_type;
        using typename base_type::contraflux_star_type;
        using typename base_type::contrastate_star_type;


        Dead_face() : zero_area{ 0. }, zero_state_jumpsqr{ state_type{ 0. } } {}


        void connect_neighbour(const element_interface_type *neighbouring_element, side side_of_neighbouring_element)
        {
            neighbours_and_sides.emplace_back(neighbouring_element, side_of_neighbouring_element);
        }


        void resize()
        {
            // our containers will be of size = max number of side points of the neighbours connected to the face
            neighbours_and_sides.shrink_to_fit();

            auto necessary_num_points = std::size_t{ 0u };
            for (const auto &n : neighbours_and_sides) {
                const auto &neighbouring_element = n.first;
                const auto &side_of_neighbouring_element = n.second;

                const auto neighbour_side_points = neighbouring_element->total_points(side_of_neighbouring_element);
                necessary_num_points = std::max(necessary_num_points, neighbour_side_points);

            }

            zero_normal_tan1_tan2.resize(necessary_num_points, Vector3d::basis{ Vector3d{ 0. }, Vector3d{ 0. }, Vector3d{ 0. } });
            zero_scales.resize(necessary_num_points, 0.);
            zero_cfluxes.resize(necessary_num_points, contraflux_star_type{ 0. });
            zero_cstates.resize(necessary_num_points, contrastate_star_type{ 0. });

        }


    private:

        const std::vector<Vector3d::basis>& normal_tan1_tan2(const element_interface_type *caller) const override final { (void)caller;  return zero_normal_tan1_tan2; }

        const std::vector<scalar>& scales(const element_interface_type *caller) const override final { (void)caller; return zero_scales; }

        const std::vector<contraflux_star_type>& contrafluxes_star(const element_interface_type *caller) const override final { (void)caller; return zero_cfluxes; }

        const std::vector<contrastate_star_type>& contrastates_star(const element_interface_type *caller) const override final { (void)caller; return zero_cstates; }

        scalar area() const override final { return zero_area; }

        const state_type& state_jumpsqr() const override final { return zero_state_jumpsqr; }


        std::vector<std::pair<const element_interface_type*, side>> neighbours_and_sides;
        std::vector<Vector3d::basis> zero_normal_tan1_tan2;
        std::vector<scalar> zero_scales;
        std::vector<contraflux_star_type> zero_cfluxes;
        std::vector<contrastate_star_type> zero_cstates;
        scalar zero_area;
        state_type zero_state_jumpsqr;


    };


}


#endif


