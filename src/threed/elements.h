#ifndef _NAIVEDG_ELEMENTS_H_
#define _NAIVEDG_ELEMENTS_H_
#pragma once


#include "cuviews.h"
#include "ode.h"
#include "mesh_component.h"
#include "numerical_options.h"
#include "threed/thermo.h"
#include "threed/frame_kinematics.h"
#include "threed/mapping_evaluator.h"
#include "threed/fluxes.h"


//
// Defines the different kinds of elements that our meshes can have, and their common base class which
// serves as the interface of an element with the outside world.
//


namespace naiveDG
{
    template<template<class> class FaceInterface,
             typename StateType,
             typename OutputStateType,
             bool nondimensional_,
             typename ThermoType>
    class Element_interface : public Mesh_component, public Mapping_evaluator
    {
        //
        // An basic element type. It also is the type that faces and externals will see.
        //

    public:

        using base_type = Mesh_component;

        using interface_type = Element_interface;
        using face_interface_type = FaceInterface<interface_type>;

        using state_type = StateType;
        using state_vector_type = typename ODE<state_type>::state_vector_type;
        using output_state_type = OutputStateType;
        using gradient_type = typename output_state_type::gradient_type;
        using flux_type = typename state_type::flux_type;

        using thermo_type = ThermoType;

        static constexpr bool nondimensional = nondimensional_;


        // static coherence checks
        static_assert(nondimensional == thermo_type::nondimensional,
            "naiveDG::Element: thermo_type::nondimensional is not coherent with the one chosen for the element.");

        static_assert(is_valid_state_representation<state_type>::value,
            "naiveDG::Element: state_type is not a valid type to represent a state in a fluid dynamics context.");

        static_assert(is_valid_output_state_representation<output_state_type>::value,
            "naiveDG::Element: output_state_type is not a valid type to represent an output state in a fluid dynamics context.");

        static_assert(is_valid_gradient_representation<gradient_type>::value,
            "naiveDG::Element: gradient_type is not a valid type to represent a gradient in a fluid dynamics context.");


        // evaluate the ODE (statedot calculation)
        virtual void operator()(scalar t) = 0;


        // manage neighbours and sides
        struct neighinfo
        {
            // the info I have about my neighbouring faces & elements
            const face_interface_type *face_handle{ nullptr };
            const Element_interface *element_handle{ nullptr }; // this should have to change in the future, for non-conforming faces

            bool i_am_transposed;       // my orientation with respect to the face's axes: remember that
            bool i_am_reversed_along_x; // transposition takes precedence over axis reversion
            bool i_am_reversed_along_y;

#ifdef ENTROPY_STABILITY_ANALYSIS
            plane plane_of_the_neighbouring_face;
            side side_of_the_neighbouring_element;
#endif

        };

        struct sideinfo
        {
            
            
            
            //
            // TODO NOTA DIEGO: por qué no guardar (diffusion * normal) en vez de el flujo entero???
            //
            
            
            
            
            
            
            
            // state and diffusion flux, evaluated along one of my sides. They're the primary things that the
            // neighbours see from me, since it is what I'll interpolate to my sides.
            std::vector<state_type> states;
            std::vector<flux_type> diffusion_fluxes;

            sideinfo() = default;
            explicit sideinfo(std::size_t size) { resize(size); }

            void resize(std::size_t newsize) { states.resize(newsize); diffusion_fluxes.resize(newsize); }

            void zero_out()
            {
                std::fill(states.begin(), states.end(), 0);
                std::fill(diffusion_fluxes.begin(), diffusion_fluxes.end(), 0);
            }

        };

        void connect_neighbouring_face(side my_side, const face_interface_type *fn, plane plane_of_the_neighbour = plane::minus,
                                       bool i_am_transposed = false, bool i_am_reversed_along_x = false, bool i_am_reversed_along_y = false)
        {
            _neighbours[my_side].face_handle = fn;
            _neighbours[my_side].i_am_transposed = i_am_transposed;
            _neighbours[my_side].i_am_reversed_along_x = i_am_reversed_along_x;
            _neighbours[my_side].i_am_reversed_along_y = i_am_reversed_along_y;

            _sidesigns[my_side] = (plane_of_the_neighbour == plane::minus ? 1.f : -1.f) * _framesign;

#ifndef ENTROPY_STABILITY_ANALYSIS
            (void)plane_of_the_neighbour;
#else
            _neighbours[my_side].plane_of_the_neighbouring_face = plane_of_the_neighbour;
#endif

        }

        void connect_neighbouring_element(side my_side, const Element_interface *en, side side_of_the_neighbour)
        {
            _neighbours[my_side].element_handle = en;

#ifndef ENTROPY_STABILITY_ANALYSIS
            (void)side_of_the_neighbour;
#else
            _neighbours[my_side].side_of_the_neighbouring_element = side_of_the_neighbour;
#endif
        }

        constexpr const sixsides<neighinfo>& neighbours() const { return _neighbours; }
        sixsides<neighinfo>& neighbours() { return _neighbours; }

        constexpr const neighinfo& neighbours(side s) const { return _neighbours[s]; }
        constexpr const sideinfo& sides(side s) const { return _sides[s]; }


        // manage the "states", "statedots", "gradients" and "sources" chunks
        // (which are owned by the mesh) that the element sees.
        void reset_views(const view<state_vector_type> &states_,
                         const view<state_vector_type> &statedots_,
                         const view<std::vector<gradient_type>> &gradients_,
                         const view<const state_vector_type> &sources_) noexcept(false)
        {
            _offset = states_.index();
            if (_offset != statedots_.index() || _offset != gradients_.index() || _offset != sources_.index()) {
                std::runtime_error excp("naiveDG::Element_interface::reset_views: the element's offset with respect to the mesh's containers "
                    "is not coherent. All container views that an element has should have the same offsets.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            _states.reset(states_);
            _statedots.reset(statedots_);
            _gradients.reset(gradients_);
            _sources.reset(sources_);

        }

        constexpr const std::size_t& offset() const { return _offset; }
        constexpr const cuview<state_vector_type>& states() const { return _states; }
        constexpr const cuview<state_vector_type>& statedots() const { return _statedots; }
        constexpr const cuview<std::vector<gradient_type>>& gradients() const { return _gradients; }
        constexpr const cuview<const state_vector_type>& sources() const { return _sources; }


#ifdef ENTROPY_STABILITY_ANALYSIS
        // only for entropy stability analysis (each element saves all of the source terms that finally act
        // on its equations, in a local vector)
        constexpr const state_vector_type& allsources() const { return _allsources; }

        // only for entropy stability analysis (have a public diffusion flux for the entropy balance
        // monitor to call)
        virtual flux_type diffusion_flux(std::size_t ijk, const state_type &q, const gradient_type &g,
                                         std::pair<scalar, scalar> mu_and_kappa, scalar mu_artificial) const = 0;

        const auto& sidesigns(side s) const { return _sidesigns[s]; }

#endif


        // viscosity & conductivity (diffusion treatment): total visc. and conductivity at node "ijk",
        // average and artificial viscosity for the whole element
        virtual std::pair<scalar, scalar> total_viscosity_and_conductivity(std::size_t ijk, const state_type &q, const gradient_type &grad) const
        {
            (void)ijk;
            (void)grad;
            return std::make_pair(_thermo.viscosity(q), _thermo.thermal_conductivity(q));
        }
        constexpr const scalar& average_viscosity() const { return _average_viscosity; }
        constexpr const scalar& artificial_viscosity() const { return _artificial_viscosity; }


        // element sample time
        std::pair<scalar, scalar> max_sample_time(scalar cfl_advection, scalar cfl_diffusion) const
        {
            //
            // Estimates the maximum admissible time-step of the element from the given cfl numbers,
            // returns [dt_advection, dt_diffusion].
            //

            auto dt_advection_element = std::numeric_limits<scalar>::max();
            auto dt_diffusion_element = std::numeric_limits<scalar>::max();

            cfl2sample_time(cfl_advection, cfl_diffusion,
                            [&dt_advection_element, &dt_diffusion_element](auto ijk, auto dt_advection_ijk, auto dt_diffusion_ijk)
                            {
                                (void)ijk;
                                dt_advection_element = std::min(dt_advection_element, dt_advection_ijk);
                                dt_diffusion_element = std::min(dt_diffusion_element, dt_diffusion_ijk);
                            });

            return std::make_pair(dt_advection_element, dt_diffusion_element);

        }

        template<local_timestep_mode mode,
                 typename It,
                 typename std::enable_if_t<mode == local_timestep_mode::per_node>* = nullptr>
        void put_minus_inv_sample_times(It minus_inv_sample_times_begin, scalar cfl_advection, scalar cfl_diffusion) const
        {
            //
            // Fills the input container with (-1. / sample_time) corresponding to each of the element's nodes,
            // which is the minimum between the advective and diffusive timesteps of the node. Sample times are
            // calculated in accordance with the input cfl numbers. This routine is used in local timestepping.
            //

            cfl2sample_time(cfl_advection, cfl_diffusion,
                            [minus_inv_sample_times_begin](auto ijk, auto dt_advection_ijk, auto dt_diffusion_ijk)
                            {
                                // the sample time is the same for all the statevars of a single state
                                const auto minus_inv_dt_ijk = -1. / std::min(dt_advection_ijk, dt_diffusion_ijk);
                                std::fill_n(&minus_inv_sample_times_begin[state_type::size * ijk], state_type::size, minus_inv_dt_ijk);

                            });

        }

        template<local_timestep_mode mode,
                 typename It,
                 typename std::enable_if_t<mode == local_timestep_mode::per_element>* = nullptr>
        void put_minus_inv_sample_times(It minus_inv_sample_times_begin, scalar cfl_advection, scalar cfl_diffusion) const
        {
            //
            // Fills the input container with (-1. / maximum admissible timestep for the element),
            // for the given input cfl numbers. This routine is used in local timestepping.
            //

#ifdef _MSC_VER
            scalar dt_advection_element, dt_diffusion_element;
            std::tie(dt_advection_element, dt_diffusion_element)
#else
            const auto [dt_advection_element, dt_diffusion_element]
#endif
                = max_sample_time(cfl_advection, cfl_diffusion);

            const auto minus_inv_dt_element = -1. / std::min(dt_advection_element, dt_diffusion_element);

            std::fill_n(minus_inv_sample_times_begin, state_type::size * this->_total_points.volume, minus_inv_dt_element);

        }


        void initialize(scalar t) override
        {
            (void)t;

            // diffusion treatment
            _surface_area = this->_neighbours.front().face_handle->area() +
                this->_neighbours.back().face_handle->area() +
                this->_neighbours.bottom().face_handle->area() +
                this->_neighbours.right().face_handle->area() +
                this->_neighbours.top().face_handle->area() +
                this->_neighbours.left().face_handle->area();
        }

        void resize() override
        {
            // resize my father
            Mapping_evaluator::resize();

            // resize me
            resize_me();
        }


    protected:

        Element_interface(const Mapping &m,
                          const interpolation_group &interp_x_,
                          const interpolation_group &interp_y_,
                          const interpolation_group &interp_z_,
                          const References &refs_,
                          const thermo_type &thermo_,
                          const Frame_kinematics<nondimensional> &frame_kinematics_,
                          const view<state_vector_type> &states_,
                          const view<state_vector_type> &statedots_,
                          const view<std::vector<gradient_type>> &gradients_,
                          const view<const state_vector_type> &sources_,
                          scalar artificial_viscosity_slope = 0.,
                          scalar artificial_viscosity_bias = 0.) :
            Mapping_evaluator(m, interp_x_, interp_y_, interp_z_),
            _thermo{ thermo_ },
            _frame_kinematics{ frame_kinematics_ },
            _refs{ refs_ },
            _artificial_viscosity_slope{ artificial_viscosity_slope },
            _artificial_viscosity_bias{ artificial_viscosity_bias },
            _max_artificial_viscosity{ std::sqrt(this->_volume) / std::min(this->_interp_x.num_points(), std::min(this->_interp_y.num_points(), this->_interp_z.num_points())) },
            _s0_artificial_viscosity{ std::log10(1. / std::pow(std::min(this->_interp_x.num_points(), std::min(this->_interp_y.num_points(), this->_interp_z.num_points())), 4.)) + 1. }
        {
            reset_views(states_,
                        statedots_,
                        gradients_,
                        sources_);

            resize_me();
        }


        scalar artificial_viscosity_formula() const
        {
            //
            // Jumps-based element viscosity
            //

            static constexpr scalar tol = 1e-8;
            static constexpr scalar k = 5.0;

            // the jumps indicator is computed squaring all interface jumps
            const auto gk_rho = this->_neighbours.front().face_handle->state_jumpsqr().rho() +
                this->_neighbours.back().face_handle->state_jumpsqr().rho() +
                this->_neighbours.bottom().face_handle->state_jumpsqr().rho() +
                this->_neighbours.right().face_handle->state_jumpsqr().rho() +
                this->_neighbours.top().face_handle->state_jumpsqr().rho() +
                this->_neighbours.left().face_handle->state_jumpsqr().rho();

            const auto gk_E = this->_neighbours.front().face_handle->state_jumpsqr().E() +
                this->_neighbours.back().face_handle->state_jumpsqr().E() +
                this->_neighbours.bottom().face_handle->state_jumpsqr().E() +
                this->_neighbours.right().face_handle->state_jumpsqr().E() +
                this->_neighbours.top().face_handle->state_jumpsqr().E() +
                this->_neighbours.left().face_handle->state_jumpsqr().E();

            auto gk = std::max(gk_rho, gk_E) / this->_surface_area;
            if (gk > tol) {
                gk = std::log10(gk);
            }
            else {
                gk = std::numeric_limits<decltype(gk)>::lowest();
            }

            // compute the smooth discrete jumps indicator
            decltype(gk) capitalGk;
            if (gk < (_s0_artificial_viscosity - k)) {
                capitalGk = 0.0;
            }
            else if (gk < (_s0_artificial_viscosity + k)) {
                capitalGk = 0.5 * std::sin(0.5 * pi * (gk - _s0_artificial_viscosity) / k) + 0.5;
            }
            else {
                capitalGk = 1.0;
            }

            return _artificial_viscosity_slope * _max_artificial_viscosity * capitalGk + _artificial_viscosity_bias;

        }


        // views of general data owned by the mesh
        cuview<state_vector_type> _statedots;           // statesdots at each common grid point -> the elements set them

        cuview<std::vector<gradient_type>> _gradients;  // gradients at each common grid point -> the elements set them

        cuview<const state_vector_type> _sources;       // EXTERNAL sources at each common grid point (these are sources that a user may set from outside, since there are other source terms that will get calculated by the
                                                        // element, e.g. inertia forces, Spalart-Allmaras, etc.)

        cuview<state_vector_type> _states;              // states at each common grid point -> NOTE: in principle, an element should not touch its states (_states could be a cuview<const state_vector_type>),
                                                        // but I'll leave it like this to add flexibility (maybe we'll want to implement a filter or something like that)

        std::size_t _offset;                            // the offset of the element's states/statedots/gradients/sources with respect to the mesh's containers


#ifdef ENTROPY_STABILITY_ANALYSIS
        state_vector_type _allsources;        // only for entropy stability analysis (each element saves ALL of the source terms that finally act
                                              // on its equations, in a local vector)
#endif


        // const references to general data owned by the mesh
        const thermo_type &_thermo;                                 // thermodynamic relationships
        const Frame_kinematics<nondimensional> &_frame_kinematics;  // applies the volumetric specific inertia force
        const References &_refs;                                    // non-dimensionalization quantities


        // neighbours and sides
        sixsides<sideinfo> _sides;  // information at the element sides

        sixsides<float> _sidesigns;  // signs to apply when receiving a contravariant flux/state:
                                     // sidesign = neighbour_plane_is_minus * _framesign,
                                     // where neighbour_plane_is_minus = 1. if the neighbouring faces's plane is minus, -1. otherwise,
                                     // and _framesign = 1. if the element's local axes form a right-hand-sided frame, -1. otherwise.
                                     // Each sidesign has to multiply its corresponding contravariant flux/state.

        sixsides<neighinfo> _neighbours;  // the six neighbouring faces


        // diffusion treatment
        scalar _average_viscosity;
        scalar _artificial_viscosity;
        const scalar _artificial_viscosity_slope;
        const scalar _artificial_viscosity_bias;
        const scalar _max_artificial_viscosity;
        const scalar _s0_artificial_viscosity;
        scalar _surface_area;


    private:

        void resize_me()
        {
            // resize the side info containers
            _sides.front().resize(this->_total_points.frontback);
            _sides.back().resize(this->_total_points.frontback);
            _sides.bottom().resize(this->_total_points.bottomtop);
            _sides.right().resize(this->_total_points.rightleft);
            _sides.top().resize(this->_total_points.bottomtop);
            _sides.left().resize(this->_total_points.rightleft);


#ifdef ENTROPY_STABILITY_ANALYSIS
            // only for entropy stability analysis: resize the _allsources
            // local container to hold ALL source terms that act on the
            // element's equations
            _allsources.resize(this->total_points());
#endif

        }


        template<typename PostCalculationFcn>
        void cfl2sample_time(scalar cfl_advection, scalar cfl_diffusion, PostCalculationFcn post_calculation_fcn) const
        {
            //
            // Converts cfl to sample time. This routine computes an
            // heuristic based on the smallest mesh spacing (which goes
            // as 1 / N ^ 2) AND the eigenvalues of the particular hyperbolic
            // system being solved. This is not the only way to estimate the
            // time-step, but it works in practice. Other people use variations
            // on this and we make no assertions that it is the only or best
            // way. Other variations look only at the smallest mesh values,
            // other account for differences across the element.
            //
            // After the sample times of each state (dt_advection_ijk and dt_diffusion_ijk)
            // are calculated, the input function
            // post_calculation_fcn(ijk, dt_advection_ijk, dt_diffusion_ijk) is applied to them.
            //


            const auto &N = _interp_x.num_points();
            const auto &M = _interp_y.num_points();
            const auto &R = _interp_z.num_points();

            const auto dx = N > 1u ? 1. / std::abs(_interp_x.points()[1] - _interp_x.points()[0]) : 0.5;
            const auto dy = M > 1u ? 1. / std::abs(_interp_y.points()[1] - _interp_y.points()[0]) : 0.5;
            const auto dz = R > 1u ? 1. / std::abs(_interp_z.points()[1] - _interp_z.points()[0]) : 0.5;

#define _NEW_FORM
#ifndef _NEW_FORM
            const auto dx2 = dx * dx;
            const auto dy2 = dy * dy;
            const auto dz2 = dz * dz;
#endif

            for (auto k = 0u; k < R; ++k) {
                for (auto j = 0u; j < M; ++j) {
                    for (auto i = 0u; i < N; ++i) {
                        const auto ijk = i + N * (j + M * k);

                        // the maximum eigenvalues for a particular state are determined by the physics.
                        const auto &q = _states[ijk];
                        const auto veigs = compressible_Navier_Stokes::velocity_eigenvalues(q, _thermo);

                        const auto absinvjac = std::abs(_invJ[ijk]);
                        const auto absjac = 1. / absinvjac;

                        const auto &Ja_x = std::get<0>(_contravariant_basis[ijk]);
                        const auto &Ja_y = std::get<1>(_contravariant_basis[ijk]);
                        const auto &Ja_z = std::get<2>(_contravariant_basis[ijk]);

                        // calculate contravariant values
                        const auto lambda_advection = std::abs(dot(Ja_x, veigs)) * dx + std::abs(dot(Ja_y, veigs)) * dy + std::abs(dot(Ja_z, veigs)) * dz;

                        // calculate advection timestep
                        const auto dt_advection = cfl_advection * absjac / std::max(eps, lambda_advection);


                        // calculate diffusion timestep
                        const auto &g = _gradients[ijk];
#ifdef _MSC_VER
                        scalar mu;
                        std::tie(mu, std::ignore)
#else
                        const auto [mu, __ignore]
#endif
                            = total_viscosity_and_conductivity(ijk, q, g);

#ifdef _NEW_FORM
                        const auto inv_dX = absinvjac * (abs(Ja_x) * dx + abs(Ja_y) * dy + abs(Ja_z) * dz);
                        const auto lambda_diffusion = mu * (std::abs(dot(Ja_x, inv_dX)) * dx + std::abs(dot(Ja_y, inv_dX)) * dy + std::abs(dot(Ja_z, inv_dX)) * dz);
#else
                        const auto lambda_diffusion = mu * (std::abs(sum(Ja_x)) * dx2 + std::abs(sum(Ja_y)) * dy2 + std::abs(sum(Ja_z)) * dz2);
#endif
                        const auto dt_diffusion = cfl_diffusion * absjac / std::max(eps, lambda_diffusion);


                        // apply the input function, it will know what to do with the calculated timesteps (where to place them, etc)
                        post_calculation_fcn(ijk, dt_advection, dt_diffusion);

                    }
                }
            }


            // macro cleanup
#undef _NEW_FORM
        }


    };


    template<template<class> class FaceInterface,
             typename StateType,
             typename OutputStateType = StateType,
             DG_method chosen_DG_method_ = DG_method::standard,
             gradient_method chosen_gradient_method_ = gradient_method::BR1,
             splitform_method chosen_splitform_method_ = splitform_method::Pirozzoli,
             bool nondimensional_ = true,
             typename ThermoType = Ideal_gas_thermo<Constant_viscosity_law, nondimensional_>>
    class Element : public Element_interface<FaceInterface, StateType, OutputStateType, nondimensional_, ThermoType>
    {
        //
        // Our implementation of a mesh element based on the Discontinuous Galerkin Method.
        // Performs the volume and face loops to calculate the time derivative of an array of states whose type is
        // given by template parameter StateType, and calculates the gradient of a state represented by template
        // parameter OutputStateType (which can be the same as StateType, or have extra additional variables).
        // The time derivative gets assigned to the general statedot chunk, owned by the mesh object.
        //
        // User-defined types inheriting from Element may override the way in which the advection flux, diffusion
        // flux and source term are calculated. The default behaviour solves the compressible Navier-Stokes 3D problem.
        //

    public:

        using base_type = Element_interface<FaceInterface, StateType, OutputStateType, nondimensional_, ThermoType>;
        using typename base_type::face_interface_type;
        using typename base_type::state_type;
        using typename base_type::state_vector_type;
        using typename base_type::output_state_type;
        using typename base_type::flux_type;
        using typename base_type::gradient_type;
        using typename base_type::thermo_type;

        using interface_type = base_type;

        using contraflux_star_type = typename face_interface_type::contraflux_star_type;
        using contrastate_star_type = typename face_interface_type::contrastate_star_type;

        static constexpr bool nondimensional = base_type::nondimensional;
        static constexpr DG_method chosen_DG_method = chosen_DG_method_;
        static constexpr gradient_method chosen_gradient_method = chosen_gradient_method_;
        static constexpr splitform_method chosen_splitform_method = chosen_splitform_method_;

        using spatial_group_type = spatial_group<chosen_DG_method, chosen_gradient_method>;


        // communication with neighbouring faces
        struct neighcomms
        {
            const sixsides<const surface_cuview<const std::vector<contraflux_star_type>>> contrafluxes_star;
            const sixsides<const surface_cuview<const std::vector<contrastate_star_type>>> contrastates_star;
        };


        template<typename... Args>
        Element(Args&&... args) : base_type(std::forward<Args>(args)...),
            N{ this->_interp_x.num_points() }, M{ this->_interp_y.num_points() }, R{ this->_interp_z.num_points() }
        {}

        void initialize(scalar t) override
#ifndef VIB
            final
#endif
        {
            // initialize my father
            base_type::initialize(t);


            // organize how we will see magnitudes that are owned by our neighbouring edges
            const sixsides<bool> transp{
                this->_neighbours.front().i_am_transposed,
                this->_neighbours.back().i_am_transposed,
                this->_neighbours.bottom().i_am_transposed,
                this->_neighbours.right().i_am_transposed,
                this->_neighbours.top().i_am_transposed,
                this->_neighbours.left().i_am_transposed
            };

            const sixsides<std::size_t> nrows{
                this->_neighbours.front().i_am_transposed ? R : N,
                this->_neighbours.back().i_am_transposed ? R : N,
                this->_neighbours.bottom().i_am_transposed ? M : N,
                this->_neighbours.right().i_am_transposed ? R : M,
                this->_neighbours.top().i_am_transposed ? M : N,
                this->_neighbours.left().i_am_transposed ? R : M
            };


            // get the inverse transformation (the transformation problem can be seen as applying
            // Ry * Rx * T where if i_am_transposed == true, then T = [0, 1; 1, 0] (else, T = eye(2));
            // if i_am_reversed along x == true, then Rx = [-1, 0; 0, 1] (else, Rx = eye(2)); and if
            // i_am_reversed_along_y == true, then Ry = [1, 0; 0, -1] (else, Ry = eye(2)). It can be
            // shown that Ry * Rx * T != inv(Ry * Rx * T) only if i_am_transposed == true and
            // i_am_reversed_along_x != i_am_reversed_along_x. In this case, the inverse transformation
            // can be obtained by negating the reversions.
            const sixsides<bool> face_is_reversed_along_x([](side s, const sixsides<typename base_type::neighinfo>& n) -> bool
                                                          {
                                                              return n[s].i_am_transposed && (n[s].i_am_reversed_along_x != n[s].i_am_reversed_along_y) ?
                                                                  !n[s].i_am_reversed_along_x : n[s].i_am_reversed_along_x;
                                                          },
                                                          this->_neighbours);

            const sixsides<bool> face_is_reversed_along_y([](side s, const sixsides<typename base_type::neighinfo>& n) -> bool
                                                          {
                                                              return n[s].i_am_transposed && (n[s].i_am_reversed_along_x != n[s].i_am_reversed_along_y) ?
                                                                   !n[s].i_am_reversed_along_y : n[s].i_am_reversed_along_y;
                                                          },
                                                          this->_neighbours);

            const sixsides<range> ranges_x_face{
                face_is_reversed_along_x.front() ? range(N - 1, 0, -1) : range(0, N - 1),
                face_is_reversed_along_x.back() ? range(N - 1, 0, -1) : range(0, N - 1),
                face_is_reversed_along_x.bottom() ? range(N - 1, 0, -1) : range(0, N - 1),
                face_is_reversed_along_x.right() ? range(M - 1, 0, -1) : range(0, M - 1),
                face_is_reversed_along_x.top() ? range(N - 1, 0, -1) : range(0, N - 1),
                face_is_reversed_along_x.left() ? range(M - 1, 0, -1) : range(0, M - 1)
            };

            const sixsides<range> ranges_y_face{
                face_is_reversed_along_y.front() ? range(R - 1, 0, -1) : range(0, R - 1),
                face_is_reversed_along_y.back() ? range(R - 1, 0, -1) : range(0, R - 1),
                face_is_reversed_along_y.bottom() ? range(M - 1, 0, -1) : range(0, M - 1),
                face_is_reversed_along_y.right() ? range(R - 1, 0, -1) : range(0, R - 1),
                face_is_reversed_along_y.top() ? range(M - 1, 0, -1) : range(0, M - 1),
                face_is_reversed_along_y.left() ? range(R - 1, 0, -1) : range(0, R - 1)
            };


            // link with the neighbouring edges
            comms = std::make_unique<const neighcomms>(neighcomms{
                decltype(neighcomms::contrafluxes_star)([&](side s) { return make_const_surface_view(this->_neighbours[s].face_handle->contrafluxes_star(this), nrows[s], ranges_x_face[s], ranges_y_face[s], transp[s]); }),
                decltype(neighcomms::contrastates_star)([&](side s) { return make_const_surface_view(this->_neighbours[s].face_handle->contrastates_star(this), nrows[s], ranges_x_face[s], ranges_y_face[s], transp[s]); })
            });

        }

        void outputs(scalar t) override
#ifndef VIB
            final
#endif
        {
            (void)t;

            // calculate artificial viscosity & initialize average viscosity
            this->_artificial_viscosity = this->artificial_viscosity_formula();
            this->_average_viscosity = 0.;

            // calculate gradient: the way we do it dependes on the chosen_gradient_method template parameter
            gradient_formula<chosen_gradient_method>();

            // at this point, the _gradients array holds grad(states) if chosen_gradient_method == gradient_method::BR1,
            // and nabla(states) if (chosen_gradient_method == gradient_method::BR2 || chosen_gradient_method == gradient_method::IP)

            // volume loop: the way we do it depends on the chosen_DG_method template parameter
            volume_loop<chosen_DG_method>();

            // at this point, the _gradients array holds grad(states)

        }

        void operator()(scalar t) override
#ifndef VIB
            final
#endif
        {
            // perform face loop of the total flux
            // complete calculation of _statedots by calculating and adding the source term
            for (auto k = 0u; k < R; ++k) {
                const auto kNM = k * N * M;

                // top/bottom hat interpolant
                const auto lhat_z_p = this->_interp_z.lhat_p()[k] * this->_sidesigns.top();
                const auto lhat_z_m = this->_interp_z.lhat_m()[k] * this->_sidesigns.bottom();

                for (auto j = 0u; j < M; ++j) {
                    const auto jN = j * N;

                    // front/back hat interpolant
                    const auto lhat_y_p = this->_interp_y.lhat_p()[j] * this->_sidesigns.back();
                    const auto lhat_y_m = this->_interp_y.lhat_m()[j] * this->_sidesigns.front();

                    // total right/left numerical contraflux (total flux = advection + diffusion)
                    const auto cfluxstar_right = comms->contrafluxes_star.right()(j, k) * this->_sidesigns.right();
                    const auto cfluxstar_left = comms->contrafluxes_star.left()(j, k) * this->_sidesigns.left();

                    for (auto i = 0u; i < N; ++i) {
                        const auto ijk = i + jN + kNM;

                        // right/left hat interpolant
                        const auto &lhat_x_p = this->_interp_x.lhat_p()[i];
                        const auto &lhat_x_m = this->_interp_x.lhat_m()[i];

                        // total front/back numerical contraflux (total flux = advection + diffusion)
                        const auto &cfluxstar_front = comms->contrafluxes_star.front()(i, k);
                        const auto &cfluxstar_back = comms->contrafluxes_star.back()(i, k);

                        // total bottom/top numerical contraflux (total flux = advection + diffusion)
                        const auto &cfluxstar_bottom = comms->contrafluxes_star.bottom()(i, j);
                        const auto &cfluxstar_top = comms->contrafluxes_star.top()(i, j);

                        // get _statedots's current value (we performed the flux volume loop in the previous call to "outputs")
                        auto &qdot = this->_statedots[ijk];

                        // total flux face loop
                        qdot += cfluxstar_front * lhat_y_m +
                                cfluxstar_back * lhat_y_p +
                                cfluxstar_bottom * lhat_z_m +
                                cfluxstar_right * lhat_x_p +
                                cfluxstar_top * lhat_z_p +
                                cfluxstar_left * lhat_x_m;


                        // divide by mapping jacobian
                        qdot *= -this->_invJ[ijk];


                        // calculate and add all the source terms (external "_sources" + frame inertia forces + possible terms defined by child classes)
#ifdef ENTROPY_STABILITY_ANALYSIS
// only for entropy stability analysis (each element stores locally ALL
// of the source terms that act on its equations)
#define DEFINE_ALLSOURCES this->_allsources[ijk]
#define ASSIGN_ALLSOURCES DEFINE_ALLSOURCES
#else
#define DEFINE_ALLSOURCES const auto allsources_
#define ASSIGN_ALLSOURCES allsources_
#endif

                        DEFINE_ALLSOURCES = source_term(ijk, this->_sources[ijk], this->_states[ijk], this->_gradients[ijk], this->_coordinates[ijk], t);
                        qdot += ASSIGN_ALLSOURCES;

#undef DEFINE_ALLSOURCES
#undef ASSIGN_ALLSOURCES

                    }
                }
            }


        }

        void state(scalar t) override final
        {
            (void)t;

            // reset side containers
            this->_sides.front().zero_out();
            this->_sides.back().zero_out();
            this->_sides.bottom().zero_out();
            this->_sides.right().zero_out();
            this->_sides.top().zero_out();
            this->_sides.left().zero_out();

            if (this->_interp_x.mode() != node_mode::GLobatto ||
                this->_interp_y.mode() != node_mode::GLobatto ||
                this->_interp_z.mode() != node_mode::GLobatto) {
                // interpolate state to sides
                for (auto k = 0u; k < R; ++k) {
                    const auto kN = k * N;
                    const auto kM = k * M;
                    const auto kNM = kN * M;

                    // top/bottom interpolant
                    const auto &l_z_p = this->_interp_z.l_p()[k];
                    const auto &l_z_m = this->_interp_z.l_m()[k];

                    for (auto j = 0u; j < M; ++j) {
                        const auto jN = j * N;
                        const auto jk = j + kM;

                        // front/back interpolant
                        const auto &l_y_p = this->_interp_y.l_p()[j];
                        const auto &l_y_m = this->_interp_y.l_m()[j];

                        for (auto i = 0u; i < N; ++i) {
                            const auto ij = i + jN;
                            const auto ik = i + kN;
                            const auto ijk = ij + kNM;

                            // right/left interpolant
                            const auto &l_x_p = this->_interp_x.l_p()[i];
                            const auto &l_x_m = this->_interp_x.l_m()[i];

                            const auto &q = this->_states[ijk];

                            // interpolate state
                            this->_sides.front().states[ik] += l_y_m * q;
                            this->_sides.back().states[ik] += l_y_p * q;
                            this->_sides.bottom().states[ij] += l_z_m * q;
                            this->_sides.right().states[jk] += l_x_p * q;
                            this->_sides.top().states[ij] += l_z_p * q;
                            this->_sides.left().states[jk] += l_x_m * q;

                        }
                    }
                }

            }
            else {
                // with a 100% Gauss-Lobatto element, instead of interpolating, we'll fill the
                // sides with the state values at the extreme nodes

                // front/back
                const auto jlastN = N * (M - 1);
                for (auto k = 0u; k < R; ++k) {
                    const auto kN = k * N;
                    const auto kNM = kN * M;
                    for (auto i = 0u; i < N; ++i) {
                        const auto ik = i + kN;
                        const auto i_p_kNM = i + kNM;
                        this->_sides.front().states[ik] = this->_states[i_p_kNM];
                        this->_sides.back().states[ik] = this->_states[i_p_kNM + jlastN];
                    }
                }

                // bottom/top
                const auto klastNM = N * M * (R - 1);
                for (auto j = 0u; j < M; ++j) {
                    for (auto i = 0u; i < N; ++i) {
                        const auto ij = i + N * j;
                        this->_sides.bottom().states[ij] = this->_states[ij];
                        this->_sides.top().states[ij] = this->_states[ij + klastNM];
                    }
                }

                // right/left
                const auto ilast = N - 1;
                for (auto k = 0u; k < R; ++k) {
                    for (auto j = 0u; j < M; ++j) {
                        const auto jk = j + k * M;
                        const auto Njk = N * jk;
                        this->_sides.right().states[jk] = this->_states[ilast + Njk];
                        this->_sides.left().states[jk] = this->_states[Njk];
                    }
                }

            }

        }


    protected:

        // just a helper struct for the default
        // behaviour (compressible Navier Stokes)
        struct Primitive_state_variables
        {
            // just a convenient struct to gather variables [u, v, w, p, H]
            Primitive_state_variables(const state_type &q, const thermo_type &thermo) :
                u{ q.rhou() / q.rho() },
                v{ q.rhov() / q.rho() },
                w{ q.rhow() / q.rho() },
                p{ thermo.pressure(q) },
                H{ thermo.enthalpy(p, q.E()) } {}

            const scalar u;
            const scalar v;
            const scalar w;
            const scalar p;
            const scalar H;

        };


        // fluxes
         virtual flux_type diffusion_flux(std::size_t ijk, const state_type &q, const gradient_type &g, std::pair<scalar, scalar> mu_and_kappa, scalar mu_artificial) const
#ifdef ENTROPY_STABILITY_ANALYSIS
            // only for entropy stability analysis: the "diffusion flux" member
            // function is publicly defined in parent class "Element_interface"
            override
#endif
        {
            (void)ijk;

            // default behaviour for the diffusion flux: compressible Navier-Stokes + Laplace artificial diffusion
            const auto inv_rho = 1. / q.rho();
            const auto grad_vel = g.velocity_gradient(q, this->_thermo);

            return compressible_Navier_Stokes::diffusion_flux(q.rhou() * inv_rho, q.rhov() * inv_rho, q.rhow() * inv_rho,
                                                              mu_and_kappa.first, this->_thermo.second_viscosity(q), mu_and_kappa.second,
                                                              grad_vel, g.temperature_gradient(q, this->_thermo, grad_vel)) - mu_artificial * g.artificial_Laplace_gradient();

        }

        virtual flux_type advection_flux(std::size_t ijk, const state_type &q, const Primitive_state_variables &w) const
        {
            (void)ijk;

            // default behaviour for the advection flux: compressible Navier-Stokes
            return compressible_Navier_Stokes::advection_flux(q.rhou(), q.rhov(), q.rhow(), w.u, w.v, w.w, w.p, w.H);

        }

        virtual flux_type advection_flux_sharp(std::size_t ijk_a, std::size_t ijk_b,
                                               const state_type &q_a, const Primitive_state_variables &w_a,
                                               const state_type &q_b, const Primitive_state_variables &w_b) const
        {
            // default behaviour: compressible Navier Stokes
            (void)ijk_a;
            (void)ijk_b;
            return compressible_Navier_Stokes::advection_flux_sharp<chosen_splitform_method>(q_a, w_a, q_b, w_b, this->_thermo);

        }


        // source term
        virtual state_type source_term(std::size_t ijk, state_type source_ext,
                                       const state_type &q, const gradient_type &grad,
                                       const Vector3d &node_coordinates, scalar t) const
        {
            //  Default behaviour for the source term. Applies:
            //
            // * source: source term at the common grid node      [nondimensional]
            // * frame_kinematics.force(): specific inertia force in a non-inertial frame [nondimensional]
            //

            (void)t;
            (void)ijk;
            (void)grad;

            // calculate the inertia force
            const auto velocity_at_node = Vector3d{ q.rhou() / q.rho(), q.rhov() / q.rho(), q.rhow() / q.rho() };
            const auto force_inertia = q.rho() * this->_frame_kinematics.specific_force(node_coordinates, velocity_at_node);

            // increment the external source
            source_ext.rhou() += force_inertia.x();
            source_ext.rhov() += force_inertia.y();
            source_ext.rhow() += force_inertia.z();
            source_ext.E() += dot(force_inertia, velocity_at_node);

            return source_ext;

        }


        // handy aliases for num_points along each dimension
        const std::size_t &N;
        const std::size_t &M;
        const std::size_t &R;


        // communication with the neighbouring faces
        std::unique_ptr<const neighcomms> comms;


#ifndef VIB
    private:
#else
    protected:
#endif

        // volume loop: calculation of the volumetric fluxes, their contribution to
        // the statedots, and their interpolation to the element's sides, depending on
        // which DG_method we use.
        template<DG_method DgM = chosen_DG_method,
                 typename std::enable_if_t<DgM == DG_method::standard>* = nullptr>
        void volume_loop()
        {
            // fetch useful data
            const auto &Dhat_x = static_cast<const spatial_group_type &>(this->_interp_x).Dhat();
            const auto &Dhat_y = static_cast<const spatial_group_type &>(this->_interp_y).Dhat();
            const auto &Dhat_z = static_cast<const spatial_group_type &>(this->_interp_z).Dhat();


            // standard DG method: calculate total flux, perform its volume loop,
            // interpolate fluxes to the sides
            for (auto k = 0u; k < R; ++k) {
                const auto kN = k * N;
                const auto kM = k * M;
                const auto kNM = kN * M;

                // top/bottom interpolant
                const auto &l_z_p = this->_interp_z.l_p()[k];
                const auto &l_z_m = this->_interp_z.l_m()[k];

                for (auto j = 0u; j < M; ++j) {
                    const auto jN = j * N;
                    const auto jk = j + kM;

                    // front/back interpolant
                    const auto &l_y_p = this->_interp_y.l_p()[j];
                    const auto &l_y_m = this->_interp_y.l_m()[j];

                    for (auto i = 0u; i < N; ++i) {
                        const auto ij = i + jN;
                        const auto ik = i + kN;
                        const auto ijk = ij + kNM;

                        // right/left interpolant
                        const auto &l_x_p = this->_interp_x.l_p()[i];
                        const auto &l_x_m = this->_interp_x.l_m()[i];

                        // advection flux formula
                        const auto &q = this->_states[ijk];
                        const auto adv = advection_flux(ijk, q, Primitive_state_variables(q, this->_thermo));

                        // interpolate advection flux to sides --> NOT NECESSARY
                        //this->_sides.front().advection_fluxes[ik] += l_y_m * adv;
                        //this->_sides.back().advection_fluxes[ik] += l_y_p * adv;
                        //this->_sides.bottom().advection_fluxes[ij] += l_z_m * adv;
                        //this->_sides.right().advection_fluxes[jk] += l_x_p * adv;
                        //this->_sides.top().advection_fluxes[ij] += l_z_p * adv;
                        //this->_sides.left().advection_fluxes[jk] += l_x_m * adv;

                        // diffusion flux & its interpolation to faces (we also want the evaluated viscosity
                        // for the average viscosity integral)
#ifdef _MSC_VER
                        flux_type diff;
                        scalar mu;
                        std::tie(diff, mu)
#else
                        const auto [diff, mu]
#endif
                            = diffusion_treatment<chosen_gradient_method, true>(this->_gradients[ijk],
                                                                                i, j, k,
                                                                                ij, ik, jk,
                                                                                ijk,
                                                                                l_x_p, l_x_m,
                                                                                l_y_p, l_y_m,
                                                                                l_z_p, l_z_m,
                                                                                q);

                        // volume contributions of the total flux, standard DG method
                        const auto flux = adv + diff;
                        const auto &Ja_x = std::get<0>(this->_contravariant_basis[ijk]);
                        const auto &Ja_y = std::get<1>(this->_contravariant_basis[ijk]);
                        const auto &Ja_z = std::get<2>(this->_contravariant_basis[ijk]);

                        const auto cflux_x = flux * Ja_x;
                        const auto cflux_y = flux * Ja_y;
                        const auto cflux_z = flux * Ja_z;

                        for (auto n = 0u; n < N; ++n) {
                            const auto njk = n + jN + kNM;
                            this->_statedots[njk] += Dhat_x[n + N * i] * cflux_x;
                        }
                        for (auto m = 0u; m < M; ++m) {
                            const auto imk = i + N * m + kNM;
                            this->_statedots[imk] += Dhat_y[m + M * j] * cflux_y;
                        }
                        for (auto r = 0u; r < R; ++r) {
                            const auto ijr = ij + N * M * r;
                            this->_statedots[ijr] += Dhat_z[r + R * k] * cflux_z;
                        }

                        // increment the average viscosity integral
                        this->_average_viscosity += this->_interp_x.weights()[i] * this->_interp_y.weights()[j] * this->_interp_z.weights()[k] * mu / this->_invJ[ijk];

                    }
                }
            }

            // finalize the average viscosity integral
            this->_average_viscosity /= this->_volume;

        }

        template<DG_method DgM = chosen_DG_method,
                 typename std::enable_if_t<DgM == DG_method::splitform>* = nullptr>
        void volume_loop()
        {
            // fetch useful data
            const auto &Dsharp_x = static_cast<const spatial_group_type &>(this->_interp_x).Dsharp();
            const auto &Dsharp_y = static_cast<const spatial_group_type &>(this->_interp_y).Dsharp();
            const auto &Dsharp_z = static_cast<const spatial_group_type &>(this->_interp_z).Dsharp();
            const auto &Dhat_x = static_cast<const spatial_group_type &>(this->_interp_x).Dhat();
            const auto &Dhat_y = static_cast<const spatial_group_type &>(this->_interp_y).Dhat();
            const auto &Dhat_z = static_cast<const spatial_group_type &>(this->_interp_z).Dhat();

            // splitform DG method: calculate total flux, perform its volume loop,
            // interpolate fluxes to the sides
            for (auto k = 0u; k < R; ++k) {
                const auto kN = k * N;
                const auto kM = k * M;
                const auto kNM = kN * M;

                // top/bottom interpolant
                const auto &l_z_p = this->_interp_z.l_p()[k];
                const auto &l_z_m = this->_interp_z.l_m()[k];

                for (auto j = 0u; j < M; ++j) {
                    const auto jN = j * N;
                    const auto jk = j + kM;

                    // front/back interpolant
                    const auto &l_y_p = this->_interp_y.l_p()[j];
                    const auto &l_y_m = this->_interp_y.l_m()[j];

                    for (auto i = 0u; i < N; ++i) {
                        const auto ij = i + jN;
                        const auto ik = i + kN;
                        const auto ijk = ij + kNM;

                        // right/left interpolant
                        const auto &l_x_p = this->_interp_x.l_p()[i];
                        const auto &l_x_m = this->_interp_x.l_m()[i];

                        // gather node info
                        const auto &q = this->_states[ijk];
                        const auto w = Primitive_state_variables(q, this->_thermo);

                        // diffusion flux & its interpolation to faces (we also want the evaluated viscosity
                        // for the average viscosity integral)
#ifdef _MSC_VER
                        flux_type diff;
                        scalar mu;
                        std::tie(diff, mu)
#else
                        const auto [diff, mu]
#endif
                            = diffusion_treatment<chosen_gradient_method, true>(this->_gradients[ijk],
                                                                                i, j, k,
                                                                                ij, ik, jk,
                                                                                ijk,
                                                                                l_x_p, l_x_m,
                                                                                l_y_p, l_y_m,
                                                                                l_z_p, l_z_m,
                                                                                q);

                        // volume contributions: splitform DG method for the advection flux,
                        // standard DG method for the diffusion flux. This means that the row-wise,
                        // column-wise and depth-wise loops should be rectangular for the diffusion
                        // flux, and triangular for the advection flux (by definition, flux_sharp(qa, qb) = flux_sharp(qb, qa))
                        const auto &Ja_x = std::get<0>(this->_contravariant_basis[ijk]);
                        const auto &Ja_y = std::get<1>(this->_contravariant_basis[ijk]);
                        const auto &Ja_z = std::get<2>(this->_contravariant_basis[ijk]);

                        const auto cdiff_x = diff * Ja_x;
                        const auto cdiff_y = diff * Ja_y;
                        const auto cdiff_z = diff * Ja_z;

                        // diagonal term: by definition, flux_sharp(q, q) = flux(q)
                        auto &qdot_ijk = this->_statedots[ijk];
                        const auto adv = advection_flux(ijk, q, w);

                        // interpolate advection flux to sides --> NOT NECESSARY
                        //this->_sides.front().advection_fluxes[ik] += l_y_m * adv;
                        //this->_sides.back().advection_fluxes[ik] += l_y_p * adv;
                        //this->_sides.bottom().advection_fluxes[ij] += l_z_m * adv;
                        //this->_sides.right().advection_fluxes[jk] += l_x_p * adv;
                        //this->_sides.top().advection_fluxes[ij] += l_z_p * adv;
                        //this->_sides.left().advection_fluxes[jk] += l_x_m * adv;

                        {
                            const auto Dsharp_t_cadv = adv * (Dsharp_x[i + i * N] * Ja_x + Dsharp_y[j + j * M] * Ja_y + Dsharp_z[k + k * R] * Ja_z);
                            const auto Dhat_t_cdiff = Dhat_x[i + i * N] * cdiff_x + Dhat_y[j + j * M] * cdiff_y + Dhat_z[k + k * R] * cdiff_z;
                            qdot_ijk += Dsharp_t_cadv + Dhat_t_cdiff;
                        }

                        // row-wise loop
                        for (auto n = 0u; n < i; ++n) {
                            const auto njk = n + jN + kNM;
                            this->_statedots[njk] += Dhat_x[n + N * i] * cdiff_x;
                        }
                        for (auto n = i + 1; n < N; ++n) {
                            const auto njk = n + jN + kNM;

                            const auto &q_row = this->_states[njk];
                            const auto adv_split = advection_flux_sharp(ijk, njk, q, w, q_row, Primitive_state_variables(q_row, this->_thermo));
                            const auto cadv_x_split = adv_split * (0.5 * (std::get<0>(this->_contravariant_basis[njk]) + Ja_x));

                            qdot_ijk += Dsharp_x[i + N * n] * cadv_x_split;
                            this->_statedots[njk] += Dsharp_x[n + N * i] * cadv_x_split + Dhat_x[n + N * i] * cdiff_x;

                        }

                        // column-wise loop
                        for (auto m = 0u; m < j; ++m) {
                            const auto imk = i + N * m + kNM;
                            this->_statedots[imk] += Dhat_y[m + M * j] * cdiff_y;
                        }
                        for (auto m = j + 1; m < M; ++m) {
                            const auto imk = i + N * m + kNM;

                            const auto &q_col = this->_states[imk];
                            const auto adv_split = advection_flux_sharp(ijk, imk, q, w, q_col, Primitive_state_variables(q_col, this->_thermo));
                            const auto cadv_y_split = adv_split * (0.5 * (std::get<1>(this->_contravariant_basis[imk]) + Ja_y));

                            qdot_ijk += Dsharp_y[j + M * m] * cadv_y_split;
                            this->_statedots[imk] += Dsharp_y[m + M * j] * cadv_y_split + Dhat_y[m + M * j] * cdiff_y;

                        }

                        // depth-wise loop
                        for (auto r = 0u; r < k; ++r) {
                            const auto ijr = ij + N * M * r;
                            this->_statedots[ijr] += Dhat_z[r + R * k] * cdiff_z;
                        }
                        for (auto r = k + 1; r < R; ++r) {
                            const auto ijr = ij + N * M * r;

                            const auto &q_depth = this->_states[ijr];
                            const auto adv_split = advection_flux_sharp(ijk, ijr, q, w, q_depth, Primitive_state_variables(q_depth, this->_thermo));
                            const auto cadv_z_split = adv_split * (0.5 * (std::get<2>(this->_contravariant_basis[ijr]) + Ja_z));

                            qdot_ijk += Dsharp_z[k + R * r] * cadv_z_split;
                            this->_statedots[ijr] += Dsharp_z[r + R * k] * cadv_z_split + Dhat_z[r + R * k] * cdiff_z;

                        }

                        // increment the average viscosity integral
                        this->_average_viscosity += this->_interp_x.weights()[i] * this->_interp_y.weights()[j] * this->_interp_z.weights()[k] * mu / this->_invJ[ijk];

                    }
                }
            }

            // finalize the average viscosity integral
            this->_average_viscosity /= this->_volume;


        }

        template<DG_method DgM = chosen_DG_method,
                 typename std::enable_if_t<DgM == DG_method::overintegration>* = nullptr>
        void volume_loop()
        {
            // fetch useful data
            const auto &N_ov = static_cast<const spatial_group_type &>(this->_interp_x).quadra_ov().num_points();
            const auto &M_ov = static_cast<const spatial_group_type &>(this->_interp_y).quadra_ov().num_points();
            const auto &R_ov = static_cast<const spatial_group_type &>(this->_interp_z).quadra_ov().num_points();

            const auto &wx_ov = static_cast<const spatial_group_type &>(this->_interp_x).quadra_ov().weights();
            const auto &wy_ov = static_cast<const spatial_group_type &>(this->_interp_y).quadra_ov().weights();
            const auto &wz_ov = static_cast<const spatial_group_type &>(this->_interp_z).quadra_ov().weights();

            const auto &Lx_ov = static_cast<const spatial_group_type &>(this->_interp_x).L_ov();
            const auto &Ly_ov = static_cast<const spatial_group_type &>(this->_interp_y).L_ov();
            const auto &Lz_ov = static_cast<const spatial_group_type &>(this->_interp_z).L_ov();

            const auto &dLx_ov = static_cast<const spatial_group_type &>(this->_interp_x).dL_ov();
            const auto &dLy_ov = static_cast<const spatial_group_type &>(this->_interp_y).dL_ov();
            const auto &dLz_ov = static_cast<const spatial_group_type &>(this->_interp_z).dL_ov();


            // interpolate fluxes to sides
            for (auto k = 0u; k < R; ++k) {
                const auto kN = k * N;
                const auto kM = k * M;
                const auto kNM = kN * M;

                // top/bottom interpolant
                const auto &l_z_p = this->_interp_z.l_p()[k];
                const auto &l_z_m = this->_interp_z.l_m()[k];

                for (auto j = 0u; j < M; ++j) {
                    const auto jN = j * N;
                    const auto jk = j + kM;

                    // front/back interpolant
                    const auto &l_y_p = this->_interp_y.l_p()[j];
                    const auto &l_y_m = this->_interp_y.l_m()[j];

                    for (auto i = 0u; i < N; ++i) {
                        const auto ij = i + jN;
                        const auto ik = i + kN;
                        const auto ijk = ij + kNM;

                        // right/left interpolant
                        const auto &l_x_p = this->_interp_x.l_p()[i];
                        const auto &l_x_m = this->_interp_x.l_m()[i];

                        // state
                        const auto &q = this->_states[ijk];

                        // interpolate advection flux to sides --> NOT NECESSARY
                        // const auto adv = advection_flux(ijk, q, Primitive_state_variables(q, this->_thermo));
                        //this->_sides.front().advection_fluxes[ik] += l_y_m * adv;
                        //this->_sides.back().advection_fluxes[ik] += l_y_p * adv;
                        //this->_sides.bottom().advection_fluxes[ij] += l_z_m * adv;
                        //this->_sides.right().advection_fluxes[jk] += l_x_p * adv;
                        //this->_sides.top().advection_fluxes[ij] += l_z_p * adv;
                        //this->_sides.left().advection_fluxes[jk] += l_x_m * adv;

                        // interpolation to faces of the diffusion flux (we also want the evaluated viscosity
                        // for the average viscosity integral)
                        const auto mu = diffusion_treatment<chosen_gradient_method, false>(this->_gradients[ijk],
                                                                                           i, j, k,
                                                                                           ij, ik, jk,
                                                                                           ijk,
                                                                                           l_x_p, l_x_m,
                                                                                           l_y_p, l_y_m,
                                                                                           l_z_p, l_z_m,
                                                                                           q);

                        // increment average viscosity integral in the common grid
                        this->_average_viscosity += this->_interp_x.weights()[i] * this->_interp_y.weights()[j] * this->_interp_z.weights()[k] * mu / this->_invJ[ijk];

                    }
                }
            }

            // finalize average viscosity
            this->_average_viscosity /= this->_volume;


            // over-integration method: calculate total flux, perform its volume loop
            for (auto k_ov = 0u; k_ov < R_ov; ++k_ov) {
                for (auto j_ov = 0u; j_ov < M_ov; ++j_ov) {
                    for (auto i_ov = 0u; i_ov < N_ov; ++i_ov) {

                        // over-integration weight = -wx * wy * wz
                        const auto weight_ov = -wx_ov[i_ov] * wy_ov[j_ov] * wz_ov[k_ov];

                        // interpolate the following variables to the over-integration node
                        Vector3d Ja_x{ 0. };
                        Vector3d Ja_y{ 0. };
                        Vector3d Ja_z{ 0. };
                        state_type q{ 0. };
                        gradient_type g{ 0. };
                        for (auto k = 0u; k < R; ++k) {
                            const auto &l_z_ov = Lz_ov[k_ov + R_ov * k];

                            for (auto j = 0u; j < M; ++j) {
                                const auto l_yz_ov = Ly_ov[j_ov + M_ov * j] * l_z_ov;

                                for (auto i = 0u; i < N; ++i) {
                                    const auto l_xyz_ov = Lx_ov[i_ov + N_ov * i] * l_yz_ov;

                                    const auto ijk = i + N * (j + M * k);
                                    Ja_x += l_xyz_ov * std::get<0>(this->_contravariant_basis[ijk]);
                                    Ja_y += l_xyz_ov * std::get<1>(this->_contravariant_basis[ijk]);
                                    Ja_z += l_xyz_ov * std::get<2>(this->_contravariant_basis[ijk]);

                                    q += l_xyz_ov * this->_states[ijk];
                                    g += l_xyz_ov * this->_gradients[ijk];

                                }
                            }
                        }

                        // advection flux at the over-integration node
                        static constexpr auto not_at_common_grid_point = std::numeric_limits<std::size_t>::max();
                        const auto adv = advection_flux(not_at_common_grid_point, q, Primitive_state_variables(q, this->_thermo));

                        // diffusion flux at the over-integration node
                        const auto mu_and_kappa = this->total_viscosity_and_conductivity(not_at_common_grid_point, q, g);
                        const auto diff = diffusion_flux(not_at_common_grid_point, q, g, mu_and_kappa, this->_artificial_viscosity);

                        // contravariant fluxes at the over-integration node
                        const auto flux = adv + diff;
                        const auto cflux_x = flux * (weight_ov * Ja_x);
                        const auto cflux_y = flux * (weight_ov * Ja_y);
                        const auto cflux_z = flux * (weight_ov * Ja_z);

                        // volume loop
                        for (auto k = 0u; k < R; ++k) {
                            const auto kk = k_ov + R_ov * k;
                            const auto &l_z_ov = Lz_ov[kk];
                            const auto &dl_z_ov = dLz_ov[kk];

                            for (auto j = 0u; j < M; ++j) {
                                const auto jj = j_ov + M_ov * j;
                                const auto &l_y_ov = Ly_ov[jj];
                                const auto &dl_y_ov = dLy_ov[jj];

                                for (auto i = 0u; i < N; ++i) {
                                    const auto ijk = i + N * (j + M * k);

                                    const auto ii = i_ov + N_ov * i;
                                    const auto &l_x_ov = Lx_ov[ii];
                                    const auto &dl_x_ov = dLx_ov[ii];

                                    // overintegrated numerical divergence
                                    const auto dx_ov = dl_x_ov * l_y_ov * l_z_ov;
                                    const auto dy_ov = l_x_ov * dl_y_ov * l_z_ov;
                                    const auto dz_ov = l_x_ov * l_y_ov * dl_z_ov;
                                    const auto weight = this->_interp_x.weights()[i] * this->_interp_y.weights()[j] * this->_interp_z.weights()[k];

                                    this->_statedots[ijk] += (cflux_x * dx_ov + cflux_y * dy_ov + cflux_z * dz_ov) / weight;

                                }
                            }
                        }

                    }
                }
            }

        }


        // gradient formulas: calculation of the state gradient, depending on which gradient_method
        // we use.
        template<gradient_method GM = chosen_gradient_method,
                 typename std::enable_if_t<GM == gradient_method::BR1>* = nullptr>
        void gradient_formula()
        {
            //
            // Calculates state gradient g via the weak formula (integrating by parts once):
            //
            // integral(g * testfcn * dV) = integral(nabla(state) * testfcn * dV) = integral(statestar * testfcn * n * dS) - integral(nabla(testfcn) * state * dV)
            //
            // When grad_method == BR1, we use g (== grad(state)) to calculate the diffusion volume terms and we also interpolate it to the sides.
            //
            // NOTE: the element's gradients MUST be zero on input (the mesh zeroes all gradients out).
            //

            // fetch useful data
            const auto &Dhat_x = static_cast<const spatial_group_type &>(this->_interp_x).Dhat();
            const auto &Dhat_y = static_cast<const spatial_group_type &>(this->_interp_y).Dhat();
            const auto &Dhat_z = static_cast<const spatial_group_type &>(this->_interp_z).Dhat();

            // perform volume and face loops on the gradient equation
            for (auto k = 0u; k < R; ++k) {
                const auto kNM = k * N * M;

                // top/bottom hat interpolant
                const auto lhat_z_p = this->_interp_z.lhat_p()[k] * this->_sidesigns.top();
                const auto lhat_z_m = this->_interp_z.lhat_m()[k] * this->_sidesigns.bottom();

                for (auto j = 0u; j < M; ++j) {
                    const auto jN = j * N;

                    // front/back hat interpolant
                    const auto lhat_y_p = this->_interp_y.lhat_p()[j] * this->_sidesigns.back();
                    const auto lhat_y_m = this->_interp_y.lhat_m()[j] * this->_sidesigns.front();

                    // right/left numerical contrastate
                    const auto cstatestar_right = comms->contrastates_star.right()(j, k) * this->_sidesigns.right();
                    const auto cstatestar_left = comms->contrastates_star.left()(j, k) * this->_sidesigns.left();

                    for (auto i = 0u; i < N; ++i) {
                        const auto ij = i + jN;
                        const auto ijk = ij + kNM;

                        // right/left hat interpolant
                        const auto &lhat_x_p = this->_interp_x.lhat_p()[i];
                        const auto &lhat_x_m = this->_interp_x.lhat_m()[i];

                        // front/back numerical contrastate
                        const auto &cstatestar_front = comms->contrastates_star.front()(i, k);
                        const auto &cstatestar_back = comms->contrastates_star.back()(i, k);

                        // bottom/top numerical contrastate
                        const auto &cstatestar_bottom = comms->contrastates_star.bottom()(i, j);
                        const auto &cstatestar_top = comms->contrastates_star.top()(i, j);

                        // volume contributions, standard DG method
                        const auto q_out = output_state_type(this->_states[ijk], this->_thermo);
                        const auto &Ja_x = std::get<0>(this->_contravariant_basis[ijk]);
                        const auto &Ja_y = std::get<1>(this->_contravariant_basis[ijk]);
                        const auto &Ja_z = std::get<2>(this->_contravariant_basis[ijk]);

                        const auto cstate_x = outer(q_out, Ja_x);
                        const auto cstate_y = outer(q_out, Ja_y);
                        const auto cstate_z = outer(q_out, Ja_z);

                        for (auto n = 0u; n < N; ++n) {
                            const auto njk = n + jN + kNM;
                            this->_gradients[njk] += (Dhat_x[n + N * i] * this->_invJ[njk]) * cstate_x;
                        }
                        for (auto m = 0u; m < M; ++m) {
                            const auto imk = i + N * m + kNM;
                            this->_gradients[imk] += (Dhat_y[m + M * j] * this->_invJ[imk]) * cstate_y;
                        }
                        for (auto r = 0u; r < R; ++r) {
                            const auto ijr = ij + r * N * M;
                            this->_gradients[ijr] += (Dhat_z[r + R * k] * this->_invJ[ijr]) * cstate_z;
                        }

                        // face contributions
                        const auto &invJ = this->_invJ[ijk];
                        this->_gradients[ijk] += cstatestar_front * (lhat_y_m * invJ) +
                                                 cstatestar_back * (lhat_y_p * invJ) +
                                                 cstatestar_bottom * (lhat_z_m * invJ) +
                                                 cstatestar_right * (lhat_x_p * invJ) +
                                                 cstatestar_top * (lhat_z_p * invJ) +
                                                 cstatestar_left * (lhat_x_m * invJ);

                    }
                }
            }

        }

        template<gradient_method GM = chosen_gradient_method,
                 typename std::enable_if_t<GM == gradient_method::IP ||
                                           GM == gradient_method::BR2>* = nullptr>
        void gradient_formula()
        {
            //
            // Calculates nabla(states) for the IP and BR2 methods. After obtaining nabla(states) (also called the "interior gradient"),
            // one can calculate the true g = grad(states) by using the strong formula (integrating by parts twice)
            //
            //    integral(g * testfcn * dV) = integral([statestar - state] * testfcn * n * dS) + integral(testfcn * nabla(state) * dV),
            //
            // In reality, grad(state) and nabla(state) represent the two ways one could consider the gradient of a state, either
            // by following a variational formula that takes into account the boundary state (grad) or simply applying a pure interpolant
            // interpolant differientiation to the volumetric contrastate (nabla).
            //
            // When grad_method == IP, we use grad(states) to calculate the diffusion volume terms, and nabla(states) is the value that gets
            // interpolated to the sides.
            //
            // When grad_method == BR2, we use grad(states) to calculate the diffusion volume terms, and the value that gets interpolated to
            // each face is "nabla(state) + face_correction_term".
            //
            // So NOTE that at the end of this function, the _gradients container will hold nabla(states), we'll obtain grad(states) later,
            // during the volume_loop.
            //

            // fetch useful data
            const auto &D_x = static_cast<const spatial_group_type &>(this->_interp_x).D();
            const auto &D_y = static_cast<const spatial_group_type &>(this->_interp_y).D();
            const auto &D_z = static_cast<const spatial_group_type &>(this->_interp_z).D();

            // calculate nabla via interpolant differentiation of the volumetric contrastate
            for (auto k = 0u; k < R; ++k) {
                const auto kNM = k * N * M;

                for (auto j = 0u; j < M; ++j) {
                    const auto jN = j * N;

                    for (auto i = 0u; i < N; ++i) {
                        const auto ij = i + jN;
                        const auto ijk = ij + kNM;

                        // volume contributions to nabla (only has volume terms) by the standard DG method
                        const auto q_out = output_state_type(this->_states[ijk], this->_thermo);
                        const auto &Ja_x = std::get<0>(this->_contravariant_basis[ijk]);
                        const auto &Ja_y = std::get<1>(this->_contravariant_basis[ijk]);
                        const auto &Ja_z = std::get<2>(this->_contravariant_basis[ijk]);

                        const auto cstate_x = outer(q_out, Ja_x);
                        const auto cstate_y = outer(q_out, Ja_y);
                        const auto cstate_z = outer(q_out, Ja_z);

                        for (auto n = 0u; n < N; ++n) {
                            const auto njk = n + jN + kNM;
                            const auto vol = (D_x[n + N * i] * this->_invJ[njk]) * cstate_x;
                            this->_gradients[njk] += vol;
                        }
                        for (auto m = 0u; m < M; ++m) {
                            const auto imk = i + N * m + kNM;
                            const auto vol = (D_y[m + M * j] * this->_invJ[imk]) * cstate_y;
                            this->_gradients[imk] += vol;
                        }
                        for (auto r = 0u; r < R; ++r) {
                            const auto ijr = ij + N * M * r;
                            const auto vol = (D_z[r + R * k] * this->_invJ[ijr]) * cstate_z;
                            this->_gradients[ijr] += vol;
                        }

                    }
                }
            }

        }


        // diffusion treatment: calculation of the volumetric diffusion flux & its
        // interpolation to the element's sides, depending on which gradient_method
        // we're using.
        template<gradient_method GM = chosen_gradient_method,
                 bool calculate_volumetric_diffusion_flux = true,
                 typename std::enable_if_t<GM == gradient_method::BR1>* = nullptr>
        constexpr_ auto diffusion_treatment(const gradient_type &g,
                                            std::size_t, std::size_t, std::size_t,
                                            std::size_t ij, std::size_t ik, std::size_t jk,
                                            std::size_t ijk,
                                            scalar l_x_p, scalar l_x_m,
                                            scalar l_y_p, scalar l_y_m,
                                            scalar l_z_p, scalar l_z_m,
                                            const state_type &q)
        {
            //
            // For BR1, we receive grad(states) and use it to calculate the volumetric diffusion flux, which is
            // the same one we need to interpolate to the sides.
            //
            // NOTE: this function can either be void of return the volumetric diffusion flux at node ijk,
            // depending on template parameter "calculate_volumetric_diffusion_flux". The reason is that
            // for the DG_method::overintegration we don't need the volumetric diffusion flux, so we'll
            // use the void version.
            //

            // interpolate the volumetric diffusion flux to the sides and return it (if necessary)
            const auto mu_and_kappa = this->total_viscosity_and_conductivity(ijk, q, g);

            const auto diff_vol = diffusion_flux(ijk, q, g, mu_and_kappa, this->_artificial_viscosity);
            this->_sides.front().diffusion_fluxes[ik] += l_y_m * diff_vol;
            this->_sides.back().diffusion_fluxes[ik] += l_y_p * diff_vol;
            this->_sides.bottom().diffusion_fluxes[ij] += l_z_m * diff_vol;
            this->_sides.right().diffusion_fluxes[jk] += l_x_p * diff_vol;
            this->_sides.top().diffusion_fluxes[ij] += l_z_p * diff_vol;
            this->_sides.left().diffusion_fluxes[jk] += l_x_m * diff_vol;


            if_constexpr (calculate_volumetric_diffusion_flux) {
                return std::make_tuple(diff_vol, mu_and_kappa.first);
            }
            else {
#ifndef _MSC_VER
                return mu_and_kappa.first;
#else
                // return a dummy, unused value, since in Visual Studio 2015 we don't have if constexpr
                return std::make_tuple(flux_type{ 0. }, mu_and_kappa.first);
#endif
            }

        }

        template<gradient_method GM = chosen_gradient_method,
                 bool calculate_volumetric_diffusion_flux = true,
                 typename std::enable_if_t<GM == gradient_method::BR2>* = nullptr>
        constexpr_ auto diffusion_treatment(gradient_type &nabla,
                                            std::size_t i, std::size_t j, std::size_t k,
                                            std::size_t ij, std::size_t ik, std::size_t jk,
                                            std::size_t ijk,
                                            scalar l_x_p, scalar l_x_m,
                                            scalar l_y_p, scalar l_y_m,
                                            scalar l_z_p, scalar l_z_m,
                                            const state_type &q)
        {
            //
            // For BR2, we receive nabla(states). We need to calculate each face contribution from the
            // strong gradient formula separately, and apply them only to the face we're interpolating to.
            // After this, we "lift" nabla with all the faces contributions so that on output, we have
            // grad(states).
            //
            // NOTE: this function can either be void of return the volumetric diffusion flux at node ijk,
            // depending on template parameter "calculate_volumetric_diffusion_flux". The reason is that
            // for the DG_method::overintegration we don't need the volumetric diffusion flux, so we'll
            // use the void version.
            //

            // we obtain grad(states) by applying all the face contributions of the strong gradient formula,
            // and use that for the volumetric diffusion flux
            constexpr scalar eta_BR2 = 1.; // some articles put a number here (2, 3, 6...)
            const auto eta_sinvJ = eta_BR2 * this->_framesign * this->_invJ[ijk];
            const auto reta_front = comms->contrastates_star.front()(i, k) * (this->_interp_y.lhat_m()[j] * eta_sinvJ);
            const auto reta_back = comms->contrastates_star.back()(i, k) * (this->_interp_y.lhat_p()[j] * eta_sinvJ);
            const auto reta_bottom = comms->contrastates_star.bottom()(i, j) * (this->_interp_z.lhat_m()[k] * eta_sinvJ);
            const auto reta_right = comms->contrastates_star.right()(j, k) * (this->_interp_x.lhat_p()[i] * eta_sinvJ);
            const auto reta_top = comms->contrastates_star.top()(i, j) * (this->_interp_z.lhat_p()[k] * eta_sinvJ);
            const auto reta_left = comms->contrastates_star.left()(j, k) * (this->_interp_x.lhat_m()[i] * eta_sinvJ);

            const auto g = nabla + (reta_front + reta_back + reta_bottom + reta_right + reta_top + reta_left) / eta_BR2;
            const auto mu_and_kappa = this->total_viscosity_and_conductivity(ijk, q, g);


            // the surface diffusion fux uses nabla plus each face contribution
            auto diff_surf = diffusion_flux(ijk, q, nabla + reta_front, mu_and_kappa, this->_artificial_viscosity);
            this->_sides.front().diffusion_fluxes[ik] += l_y_m * diff_surf;

            diff_surf = diffusion_flux(ijk, q, nabla + reta_back, mu_and_kappa, this->_artificial_viscosity);
            this->_sides.back().diffusion_fluxes[ik] += l_y_p * diff_surf;

            diff_surf = diffusion_flux(ijk, q, nabla + reta_bottom, mu_and_kappa, this->_artificial_viscosity);
            this->_sides.bottom().diffusion_fluxes[ij] += l_z_m * diff_surf;

            diff_surf = diffusion_flux(ijk, q, nabla + reta_right, mu_and_kappa, this->_artificial_viscosity);
            this->_sides.right().diffusion_fluxes[jk] += l_x_p * diff_surf;

            diff_surf = diffusion_flux(ijk, q, nabla + reta_top, mu_and_kappa, this->_artificial_viscosity);
            this->_sides.top().diffusion_fluxes[ij] += l_z_p * diff_surf;

            diff_surf = diffusion_flux(ijk, q, nabla + reta_left, mu_and_kappa, this->_artificial_viscosity);
            this->_sides.left().diffusion_fluxes[jk] += l_x_m * diff_surf;


            // on output, nabla becomes g
            nabla = g;


            if_constexpr (calculate_volumetric_diffusion_flux) {
                return std::make_tuple(diffusion_flux(ijk, q, nabla, mu_and_kappa, this->_artificial_viscosity), mu_and_kappa.first);
            }
            else {
#ifndef _MSC_VER
                return mu_and_kappa.first;
#else
                // return a dummy, unused diffusion flux, since in Visual Studio 2015 we don't have if constexpr
                return std::make_tuple(flux_type{ 0. }, mu_and_kappa.first);
#endif
            }

        }

        template<gradient_method GM = chosen_gradient_method,
                 bool calculate_volumetric_diffusion_flux = true,
                 typename std::enable_if_t<GM == gradient_method::IP>* = nullptr>
        constexpr_ auto diffusion_treatment(gradient_type &nabla,
                                            std::size_t i, std::size_t j, std::size_t k,
                                            std::size_t ij, std::size_t ik, std::size_t jk,
                                            std::size_t ijk,
                                            scalar l_x_p, scalar l_x_m,
                                            scalar l_y_p, scalar l_y_m,
                                            scalar l_z_p, scalar l_z_m,
                                            const state_type &q)
        {
            //
            // For IP, we receive nabla(states), and interpolate it to the sides. After this,
            // we "lift" it with the faces contributions from the strong gradient formula so
            // that on output, we have grad(states).
            //
            // NOTE: this function can either be void of return the volumetric diffusion flux at node ijk,
            // depending on template parameter "calculate_volumetric_diffusion_flux". The reason is that
            // for the DG_method::overintegration we don't need the volumetric diffusion flux, so we'll
            // use the void version.
            //

            // we obtain grad(states) and store by applying the face contributions of the strong gradient
            // formula, and use that for the volumetric diffusion flux
            const auto sinvJ = this->_framesign * this->_invJ[ijk];
            const auto g = nabla + comms->contrastates_star.front()(i, k) * (this->_interp_y.lhat_m()[j] * sinvJ) +
                           comms->contrastates_star.back()(i, k) * (this->_interp_y.lhat_p()[j] * sinvJ) +
                           comms->contrastates_star.bottom()(i, j) * (this->_interp_z.lhat_m()[k] * sinvJ) +
                           comms->contrastates_star.right()(j, k) * (this->_interp_x.lhat_p()[i] * sinvJ) +
                           comms->contrastates_star.top()(i, j) * (this->_interp_z.lhat_p()[k] * sinvJ) +
                           comms->contrastates_star.left()(j, k) * (this->_interp_x.lhat_m()[i] * sinvJ);
            const auto mu_and_kappa = this->total_viscosity_and_conductivity(ijk, q, g);


            // the surface diffusion flux uses nabla
            const auto diff_surf = diffusion_flux(ijk, q, nabla, mu_and_kappa, this->_artificial_viscosity);
            this->_sides.front().diffusion_fluxes[ik] += l_y_m * diff_surf;
            this->_sides.back().diffusion_fluxes[ik] += l_y_p * diff_surf;
            this->_sides.bottom().diffusion_fluxes[ij] += l_z_m * diff_surf;
            this->_sides.right().diffusion_fluxes[jk] += l_x_p * diff_surf;
            this->_sides.top().diffusion_fluxes[ij] += l_z_p * diff_surf;
            this->_sides.left().diffusion_fluxes[jk] += l_x_m * diff_surf;


            // on output, nabla becomes g
            nabla = g;


            if_constexpr (calculate_volumetric_diffusion_flux) {
                return std::make_tuple(diffusion_flux(ijk, q, nabla, mu_and_kappa, this->_artificial_viscosity), mu_and_kappa.first);
            }
            else {
#ifndef _MSC_VER
                return mu_and_kappa.first;
#else
                // return a dummy, unused diffusion flux, since in Visual Studio 2015 we don't have if constexpr
                return std::make_tuple(flux_type{ 0. }, mu_and_kappa.first);
#endif
            }

        }


    };


    namespace compressible_RANS
    {
        template<class ParentElementType>
        class RANS_element : public ParentElementType
        {
            //
            // Adds the functionality of dealing with wall distances (necessary for RANS turbulence models)
            // to the ParentElementType (for example, an Element specialization). Elements that solve a RANS problem
            // (for example, the SA_element) will inherit from it.
            //

        public:

            using base_type = ParentElementType;


            void reset_wall_distances_view(const view<const std::vector<scalar>> &wall_distances_)
            {
                //
                // Sets the element's wall distances, this method is called on the
                // element by the mesh (see class RANS_mesh).
                //

                _wall_distances.reset(wall_distances_);

            }

            constexpr const cuview<const std::vector<scalar>>& wall_distances() const { return _wall_distances; }


        protected:

            using base_type::base_type;


            // view of the general chunk of wall distances, owned by the mesh, that the element has
            cuview<const std::vector<scalar>> _wall_distances;


        };

    }


    template<class ManuSolHelper,
             class ParentElementType>
    class Manufactured_element : public ParentElementType
    {
        //
        // An element for which the source term is taken from a manufactured solution = f(x, t).
        // It also provides the integral of its L2 error, by comparing its state with the analytical one
        // used to generate the manufactured solution.
        //
        // ManuSolHelper should be a child of class Manufactured_solution_helper (see "manufactured_solution_helpers.h").
        // It has 2 public member functions: state() (provides the analytical state of the manusol) and source()
        // (provides the source term). It also has the static constexpr bool member "neglect_other_source_terms":
        // if neglect_other_source_terms = false, the manufactured source term is ADDED to the original
        // source term of the ParentElementType. Else, the source term of the ParentElementType is NOT
        // calculated, and only the manufactured one will be applied.
        //

    public:

        using base_type = ParentElementType;
        using manusol_helper_type = ManuSolHelper;

        using typename base_type::state_type;
        using typename base_type::gradient_type;


        template<typename... BaseTypeArgs>
        Manufactured_element(const manusol_helper_type &manusol_helper,
                             BaseTypeArgs&&... base_type_args) :
            base_type(std::forward<BaseTypeArgs>(base_type_args)...),
            _manusol_helper{ manusol_helper }
        {}


        state_type source_term(std::size_t ijk, state_type source_ext,
                               const state_type &q, const gradient_type &grad,
                               const Vector3d &node_coordinates, scalar t) const override
        {
            //
            // Overrides the base member to apply the manufactured solution source term.
            //

            if_constexpr (manusol_helper_type::neglect_other_source_terms) {
                // apply only the manufactured RHS
                return _manusol_helper.source(node_coordinates, t);

            }
            else {
                // apply both RHS terms
                return _manusol_helper.source(node_coordinates, t) +
                    base_type::source_term(ijk, source_ext, q, grad, node_coordinates, t);
            }

        }

        state_type L2_errorsqr(scalar t) const
        {
            //
            // Calculates the integral of (state - analytical_state)^2 within the element
            //

            state_type L2_errsqr{ 0. };

            for (auto k = 0u; k < this->R; ++k) {
                for (auto j = 0u; j < this->M; ++j) {
                    for (auto i = 0u; i < this->N; ++i) {
                        const auto ijk = i + this->N * (j + this->M * k);

                        const auto err_ijk = this->_states[ijk] - _manusol_helper.state(this->_coordinates[ijk], t);

                        const auto w_ijk = this->_interp_x.weights()[i] * this->_interp_y.weights()[j] * this->_interp_z.weights()[k];
                        L2_errsqr += (w_ijk / this->_invJ[ijk]) * (err_ijk * err_ijk);

                    }
                }
            }

            return L2_errsqr;

        }


    private:

        const manusol_helper_type &_manusol_helper;


    };

}


#endif
