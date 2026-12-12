#ifndef _NAIVEDG_EXTERNALS_H_
#define _NAIVEDG_EXTERNALS_H_
#pragma once


#include "mesh_component.h"
#include "threed/projections.h"
#include "threed/thermo.h"
#include "threed/geometry.h"
#include "threed/states.h"


//
// Defines the different kinds of "externals" (boundary conditions) that our meshes can have, and their
// common base class which serves as the interface of an external with the outside world.
//


namespace naiveDG
{
    template<class NeighbouringElementInterface>
    class External_interface : public Mesh_component
    {
        //
        // Represents a boundary condition in a mesh. Serves as base class,
        // it is what elements and edges will be able to see from a bc.
        //

    public:

        using interface_type = External_interface;
        using element_interface_type = NeighbouringElementInterface;
        using face_interface_type = typename element_interface_type::face_interface_type;
        using state_type = typename element_interface_type::state_type;
        using sideinfo = typename element_interface_type::sideinfo;


        // If true, the external calculates an advection_contraflux and a diffusion_flux,
        // and they are the ones imposed by the neighbouring face (the advection_contraflux should get
        // stored in the External's state vector). This is the default value, child externals that
        // want to change this behaviour shoud redefine this member
        static constexpr bool prescribes_flux = false;

        // If true, the External's (contra)state is used to calculate the numerical state at the neighbouring face,
        // else, the numerical (contra)state will only take info from the inner element's (contra)state.
        // This is the default value, child externals that want to change this behaviour shoud redefine this member.
        static constexpr bool active_for_numerical_state = true;


        static_assert(!(prescribes_flux && active_for_numerical_state), "naiveDG::External_interface: a boundary condition cannot prescribe a flux "
            "and at the same time intervene in the numerical state formula at the boundary edge.");


        void connect_neighbouring_element(naiveDG::side the_side_of_the_element, const element_interface_type *el)
        {
            _neighbouring_element = el;
            _side_of_the_neighbouring_element = the_side_of_the_element;

            const auto &np = _neighbouring_element->num_points(_side_of_the_neighbouring_element);
            _num_points_along_x = &std::get<0>(np);
            _num_points_along_y = &std::get<1>(np);

            _element_side = &(_neighbouring_element->sides(_side_of_the_neighbouring_element));

            resize();

        }

        void connect_neighbouring_face(plane the_plane_of_the_face, const face_interface_type *fa)
        {
            if (the_plane_of_the_face != plane::plus) {
                std::runtime_error excp("naiveDG::External_interface: boundary condition "
                    "is ill-formed. Externals MUST connect with the \"plus\" plane of a face.");
                std::cerr << excp.what() << std::endl;
                throw excp;

            }
            _neighbouring_face = fa;

        }


        constexpr const sideinfo& side() const { return my_side; }


        void initialize(scalar t) override { (void)t; }

        void resize() override
        {
            my_side.resize((*_num_points_along_x) * (*_num_points_along_y));
        }


    protected:

        External_interface() = default;

      // data members
        sideinfo my_side;                                               // I'll store here my state and diffusion flux

        const element_interface_type *_neighbouring_element{ nullptr }; // my nearest neighbouring element
        naiveDG::side _side_of_the_neighbouring_element;                // the side I'm on
        const sideinfo *_element_side;                                  // handy ptr to his sideinfo

        const std::size_t *_num_points_along_x{ nullptr };
        const std::size_t *_num_points_along_y{ nullptr };

        const face_interface_type *_neighbouring_face{ nullptr };       // my nearest neighbouring face

    };


    //
    // General purpose bc's
    //

    template<class NeighbouringElementInterface>
    class Dirichlet final : public External_interface<NeighbouringElementInterface>
    {
        //
        // Basic Dirichlet boundary condition, the state is a known and constant prescribed value,
        // usually got from the initial condition.
        //

    public:

        using base_type = External_interface<NeighbouringElementInterface>;
        using interface_type = base_type;
        using typename base_type::element_interface_type;
        using typename base_type::state_type;

        using surface_projection_mode = projection_group::surface_projection_mode;

        static constexpr bool prescribes_flux = false;
        static constexpr bool active_for_numerical_state = true;
        static_assert(!(prescribes_flux && active_for_numerical_state), "naiveDG::Dirichlet: a boundary condition cannot prescribe a flux "
            "and at the same time intervene in the numerical state formula at the boundary edge.");


        Dirichlet(std::vector<state_type> &&value, std::size_t value_num_points_along_x, std::size_t value_num_points_along_y,
            projection_group &projector) :
            _projector{ &projector },
            N_current{ value_num_points_along_x },
            M_current{ value_num_points_along_y }
        {

            const auto total_points = N_current * M_current;
            if (total_points != value.size()) {
                std::runtime_error excp("naiveDG::Dirichlet::Dirichlet: inconsistent input arguments.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            this->my_side.states = std::move(value);

        }


    private:

        void resize() override
        {
            // re-sample my fixed state value via projection.
            const auto &N_new = *this->_num_points_along_x;
            const auto &M_new = *this->_num_points_along_y;

            // node_mode is the neighbour's one
            const auto quadras = this->_neighbouring_element->interp(this->_side_of_the_neighbouring_element);
            const auto &quadra_x = std::get<0>(quadras);
            const auto &quadra_y = std::get<1>(quadras);

            // ensure that the required projection matrices exist...
            const auto p = projection_group::establish_surface_projection_mode(N_current, quadra_x.mode(),
                                                                               M_current, quadra_y.mode(),
                                                                               N_new, quadra_x.mode(),
                                                                               M_new, quadra_y.mode());
            if (p != surface_projection_mode::none) {
                const auto old_value = std::move(this->my_side.states);

                // resize my father after saving the old state value, so that we never lose info
                base_type::resize();

                const auto needs_x = (p == surface_projection_mode::x_and_y) || (p == surface_projection_mode::x_only);
                const auto needs_y = (p == surface_projection_mode::x_and_y) || (p == surface_projection_mode::y_only);

                if (needs_x && !_projector->contains(N_current, quadra_x.mode(), N_new, quadra_x.mode())) {
                    _projector->insert(quadrature_group(quadra_x.mode(), N_current), quadra_x);
                }
                if (needs_y && !_projector->contains(M_current, quadra_y.mode(), M_new, quadra_y.mode())) {
                    _projector->insert(quadrature_group(quadra_y.mode(), M_current), quadra_y);
                }

                _projector->project_surface_property(p,
                                                    old_value, this->my_side.states,
                                                    N_current, quadra_x.mode(),
                                                    M_current, quadra_y.mode(),
                                                    N_new, quadra_x.mode(),
                                                    M_new, quadra_y.mode());

            }
            else {
                base_type::resize();
            }

            // store them for a possible future resize
            N_current = *this->_num_points_along_x;
            M_current = *this->_num_points_along_y;

        }

        void state(scalar t) override { (void)t; }

        void outputs(scalar t) override
        {
            (void)t;
            this->my_side.diffusion_fluxes = this->_element_side->diffusion_fluxes;

        }


        projection_group *const _projector;

        // my current num_points, I save them in case of a resize
        std::size_t N_current;
        std::size_t M_current;

    };


    template<class NeighbouringElementInterface>
    class Inner_state final : public External_interface<NeighbouringElementInterface>
    {
        //
        // Just grabs the inner state.
        //

    public:

        using base_type = External_interface<NeighbouringElementInterface>;
        using interface_type = base_type;
        using typename base_type::element_interface_type;
        using typename base_type::state_type;

        static constexpr bool prescribes_flux = false;
        static constexpr bool active_for_numerical_state = true;
        static_assert(!(prescribes_flux && active_for_numerical_state), "naiveDG::Dirichlet: a boundary condition cannot prescribe a flux "
            "and at the same time intervene in the numerical state formula at the boundary edge.");


        Inner_state() {}


    private:

        void resize() override
        {
            // resize my father
            base_type::resize();

            _total_points = (*this->_num_points_along_x) * (*this->_num_points_along_y);
        }

        void state(scalar t) override
        {
            (void)t;
            this->my_side.states = this->_element_side->states;
            for (auto p = 0u; p < _total_points; ++p) {
                this->my_side.states[p].E() -= 0.5 * (this->my_side.states[p].rhou() * this->my_side.states[p].rhou() +
                                                      this->my_side.states[p].rhov() * this->my_side.states[p].rhov() +
                                                      this->my_side.states[p].rhow() * this->my_side.states[p].rhow()) / this->my_side.states[p].rho();
                this->my_side.states[p].rhou() = 0.;
                this->my_side.states[p].rhov() = 0.;
                this->my_side.states[p].rhow() = 0.;
                this->my_side.states[p].rhonu_tilde() = 0.;
            }
        }

        void outputs(scalar t) override
        {
            (void)t;
            this->my_side.diffusion_fluxes = this->_element_side->diffusion_fluxes;
        }

        std::size_t _total_points;
    };


    //
    // Specialized bc's for the compressible NS equations
    //

    namespace compressible_Navier_Stokes
    {

        template<class NeighbouringElementInterface,
                 class ThermoType>
        class Basic_compressible_Navier_Stokes_external : public External_interface<NeighbouringElementInterface>
        {

            //
            // Class from which all Externals in this namespace should inherit, since it provides
            // common utilities and members
            //

        public:

            using base_type = External_interface<NeighbouringElementInterface>;
            using interface_type = base_type;
            using typename base_type::element_interface_type;
            using typename base_type::face_interface_type;

            using typename base_type::state_type;

            using thermo_type = ThermoType;


        protected:

            Basic_compressible_Navier_Stokes_external(const thermo_type &thermo_) :
                _thermo{ &thermo_ }
            {}


            void resize() override
            {
                // resize my father
                base_type::resize();

                _total_points = (*this->_num_points_along_x) * (*this->_num_points_along_y);
            }


            void outputs_cancels_normal_diffusion_fluxes()
            {
                //
                // cancels the normal component of the inner neighbour's diffusion flux, such that
                // (my_diff_flux + inner_diff_flux) / 2 = inner_diff_flux - normal_diff_flux
                // This function can be called by the "outputs()" member of the child externals.
                //

                const auto &normal_tan1_tan2 = this->_neighbouring_face->normal_tan1_tan2(this->_neighbouring_element);
                for (auto count = 0u; count < this->_total_points; ++count) {
                    const auto &n = std::get<0>(normal_tan1_tan2[count]);

                    const auto &inner_diff_flux = this->_element_side->diffusion_fluxes[count];
                    const auto normal_diff_flux = outer(inner_diff_flux * n, n);

                    this->my_side.diffusion_fluxes[count] = inner_diff_flux - 2. * normal_diff_flux;

                }

            }


            const thermo_type *const _thermo;
            std::size_t _total_points;


        };


        //
        // Classic inflow and outflow boundary conditions. More or less, an
        // inflow prescribes a whole state, a subsonic outflow prescribes a
        // pressure, and a supersonic outflow does nothing.
        //

        template<class NeighbouringElementInterface,
                 bool nondimensional = true,
                 class ThermoType = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>>
        class Inflow : public Basic_compressible_Navier_Stokes_external<NeighbouringElementInterface, ThermoType>
        {
            //
            // Inflow BC:
            //
            //  * Enforces a state value.
            //  * Cancels the inner normal diffusion flux.
            //
            // NOTE: ctor inputs ARE ALWAYS dimensional
            //

        public:

            using base_type = Basic_compressible_Navier_Stokes_external<NeighbouringElementInterface, ThermoType>;
            using interface_type = typename base_type::interface_type;
            using typename base_type::thermo_type;
            using typename base_type::state_type;

            static_assert(nondimensional == thermo_type::nondimensional,
                "naiveDG::Inflow: thermo_type::nondimensional is not coherent with the one chosen for the boundary condition.");

            static constexpr bool prescribes_flux = false;
            static constexpr bool active_for_numerical_state = true;
            static_assert(!(prescribes_flux && active_for_numerical_state), "naiveDG::Inflow: a boundary condition cannot prescribe a flux "
                "and at the same time intervene in the numerical state formula at the boundary edge.");


            // NOTE: aoa_deg and aos_deg are the angles of attack & sideslip of the body the inflow is directed towards. They follow the classic flight
            //       mechanics convention (the body's z-body axis points downwards, its x-body axis points towards the inflow, and its y-body
            //       axis forms a right-hand-sided frame). The typical aerodynamic global reference axes (the ones the solver will use) are a
            //       z-axis pointing upwards and a x-axis pointing towards the body, with the y-axis forming a rhs frame. The flow velocity this
            //       boundary condition prescribes will have to be projected onto the latter set of axes.
            Inflow(const thermo_type &thermo_, const References &refs_, scalar density, scalar pressure, scalar Mach, scalar aoa_deg, scalar aos_deg) :
                Inflow(thermo_, calculate_ref_state(thermo_, refs_, density, pressure, Mach, aoa_deg, aos_deg))
            {}

            Inflow(const thermo_type &thermo_, const state_type &ref_state) :
                base_type(thermo_),
                _ref_state{ ref_state }
            {}


        protected:

            const state_type _ref_state;


        private:

            void resize() override
            {
                // resize my father
                base_type::resize();

                std::fill(this->my_side.states.begin(), this->my_side.states.end(), _ref_state);
            }

            void state(scalar t) override
            {
                (void)t;
            }

            void outputs(scalar t) override
            {
                (void)t;

                this->outputs_cancels_normal_diffusion_fluxes();
            }


            // ctor helper
            static state_type calculate_ref_state(const thermo_type &thermo, const References &refs,
                                                 scalar density, scalar pressure, scalar Mach, scalar aoa_deg, scalar aos_deg)
            {
                // inputs should be dimensional
                const auto rho = ternary_constexpr<nondimensional>(density / refs.rho, density);
                const auto press = ternary_constexpr<nondimensional>(pressure / refs.p, pressure);

                const auto aoa = deg2rad(aoa_deg);
                const auto aos = deg2rad(aos_deg);
                const auto caos = std::cos(aos);
                const auto vel = Mach * thermo.soundspeed(rho, press) * Vector3d { std::cos(aoa) * caos, -std::sin(aos), caos * std::sin(aoa) };


                state_type state_{ 0. };
                state_.rho() = rho;
                state_.rhou() = rho * vel.x();
                state_.rhov() = rho * vel.y();
                state_.rhow() = rho * vel.z();
                state_.E() = thermo.total_energy(rho, press, vel.x(), vel.y(), vel.z());

                return state_;

            }


        };


        template<class NeighbouringElementInterface,
                 bool nondimensional = true,
                 class ThermoType = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>>
        class Outflow final : public Basic_compressible_Navier_Stokes_external<NeighbouringElementInterface, ThermoType>
        {
            //
            // Outflow BC:
            //
            //    * If it is supersonic, it grabs the inner state. If it is subsonic, it enforces a pressure by the
            //      method of characteristics.
            //    * Cancels the inner normal diffusion flux.
            //
            // NOTE: ctor inputs ARE ALWAYS dimensional
            //

        public:

            using base_type = Basic_compressible_Navier_Stokes_external<NeighbouringElementInterface, ThermoType>;
            using interface_type = typename base_type::interface_type;
            using typename base_type::thermo_type;
            using typename base_type::state_type;

            static_assert(nondimensional == thermo_type::nondimensional,
                "naiveDG::outflow: thermo_type::nondimensional is not coherent with the one chosen for the boundary condition.");

            static constexpr bool prescribes_flux = false;
            static constexpr bool active_for_numerical_state = true;
            static_assert(!(prescribes_flux && active_for_numerical_state), "naiveDG::Outflow: a boundary condition cannot prescribe a flux "
                "and at the same time intervene in the numerical state formula at the boundary edge.");


            Outflow(const thermo_type &thermo_, const References &refs, scalar pressure_) :
                base_type(thermo_),
                _outflow_pressure{ ternary_constexpr<nondimensional>(pressure_ / refs.p, pressure_) }
            {}


        private:

            void state(scalar t) override
            {
                (void)t;

                const auto &normal_tan1_tan2 = this->_neighbouring_face->normal_tan1_tan2(this->_neighbouring_element);

                for (auto count = 0u; count < this->_total_points; ++count) {
                    const auto &n = std::get<0>(normal_tan1_tan2[count]);
                    const auto &inner_state = this->_element_side->states[count];

                    //
                    // The supersonic outflow does not touch the inner state,
                    // while the subsonic outflow prescribes a pressure. We
                    // start by setting it to zero, after this we'll apply
                    // the necessary modifications.
                    //

                    state_type &outflow_state = this->my_side.states[count];
                    outflow_state = 0.;


                    // calculate normal Mach number
                    const auto vel_n_inner = (inner_state.rhou() * n.x() + inner_state.rhov() * n.y() + inner_state.rhow() * n.z()) / inner_state.rho();
                    const auto a_inner = this->_thermo->soundspeed(inner_state);
                    const auto is_subsonic = std::abs(vel_n_inner / a_inner) <= static_cast<scalar>(1.);

                    if (is_subsonic) {
                        // subsonic outflow, solve a Riemann characteristics problem
                        const auto pressure_inner = this->_thermo->pressure(inner_state);
                        const auto a2_inner = a_inner * a_inner;

                        const auto cv_hat = this->_thermo->cv_hat(inner_state);
                        const auto r_plus = vel_n_inner + 2. * a_inner * cv_hat;
                        const auto entropy_constant = pressure_inner - a2_inner * inner_state.rho();

                        const auto rho_outflow = (_outflow_pressure - entropy_constant) / a2_inner;
                        const auto a_outflow = this->_thermo->soundspeed(rho_outflow, _outflow_pressure);
                        const auto vel_n_outflow = r_plus - 2. * a_outflow * cv_hat;

                        const auto u_tan_inner = inner_state.rhou() / inner_state.rho() - vel_n_inner * n.x();
                        const auto v_tan_inner = inner_state.rhov() / inner_state.rho() - vel_n_inner * n.y();
                        const auto w_tan_inner = inner_state.rhow() / inner_state.rho() - vel_n_inner * n.z();

                        const auto u_outflow = u_tan_inner + vel_n_outflow * n.x();
                        const auto v_outflow = v_tan_inner + vel_n_outflow * n.y();
                        const auto w_outflow = w_tan_inner + vel_n_outflow * n.z();

                        // assign the outflow state variables
                        outflow_state.rho() = rho_outflow;
                        outflow_state.rhou() = rho_outflow * u_outflow;
                        outflow_state.rhov() = rho_outflow * v_outflow;
                        outflow_state.rhow() = rho_outflow * w_outflow;
                        outflow_state.E() = this->_thermo->total_energy(rho_outflow, _outflow_pressure, u_outflow, v_outflow, w_outflow);

                    }
                    else {
                        outflow_state = inner_state;
                    }

                }

            }

            void outputs(scalar t) override
            {
                (void)t;

                this->outputs_cancels_normal_diffusion_fluxes();
            }


            const scalar _outflow_pressure;


        };


        //
        // Riemann-invariant based boundary conditions (they are inflows and outflows
        // at the same time)
        //

        template<class NeighbouringElementInterface,
                 bool nondimensional = true,
                 class ThermoType = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>,
                 class InflowParent = Inflow<NeighbouringElementInterface, nondimensional, ThermoType>>
        class Farfield_Riemann final : public InflowParent
        {
            //
            // Farfield boundary condition based on Riemann invariants. Plagiarized from
            // "Inflow/Outflow Boundary Conditions with Application to FUN3D", by
            // Jan-Rene Carlson:
            //
            //  * Constructs an exterior state using a reference state (at \infty) and
            //    the inner one, by the method of Riemann characteristics.
            //  * Cancels the inner normal diffusion flux.
            //
            // NOTE: inherits from an InflowParent, which could be compressible_Navier_Stokes::Inflow,
            //       or another inflow bc defined for another system of equations (for example, RANS-SA).
            //       This is done like this because the farfield Riemann bc uses a reference state to calculate
            //       the exterior state (the inflow bc simply does exterior_state = reference_state) so they
            //       are similar with respect to the data members they must store, and their ctors. Nevertheless,
            //       this bc can behave both as an inflow and an outflow, depending on the state of the inner fluid.
            //

        public:

            using base_type = InflowParent;
            using interface_type = typename base_type::interface_type;
            using typename base_type::thermo_type;
            using typename base_type::state_type;

            static constexpr bool prescribes_flux = false;
            static constexpr bool active_for_numerical_state = true;
            static_assert(!(prescribes_flux && active_for_numerical_state), "naiveDG::Farfield_Riemann: a boundary condition cannot prescribe a flux "
                "and at the same time intervene in the numerical state formula at the boundary edge.");


            template<typename... Args>
            Farfield_Riemann(Args&&... args) : base_type(std::forward<Args>(args)...),
                _ref_velocity{ this->_ref_state.rhou() / this->_ref_state.rho(), this->_ref_state.rhov() / this->_ref_state.rho(), this->_ref_state.rhow() / this->_ref_state.rho() },
                _ref_ssterm{ 2. * this->_thermo->soundspeed(this->_ref_state) * this->_thermo->cv_hat(this->_ref_state) },
                _ref_entropyvar{ this->_thermo->pressure(this->_ref_state) / std::pow(this->_ref_state.rho(),  this->_thermo->gamma(this->_ref_state)) } {}


        private:

            void state(scalar t) override
            {
                (void)t;

                // fetch wall normals
                const auto &normal_tan1_tan2 = this->_neighbouring_face->normal_tan1_tan2(this->_neighbouring_element);

                for (auto count = 0u; count < this->_total_points; ++count) {
                    const auto &inner_state = this->_element_side->states[count];
                    const auto &n = std::get<0>(normal_tan1_tan2[count]);

                    // normal velocities
                    const auto vel_n_ref = dot(n, _ref_velocity);
                    const auto vel_n_inner = (inner_state.rhou() * n.x() + inner_state.rhov() * n.y() + inner_state.rhow() * n.z()) / inner_state.rho();
                    const bool is_inflow = vel_n_inner <= 0.;

                    // normal Mach number
                    const auto gamma = this->_thermo->gamma(inner_state);
                    const auto cv_hat = this->_thermo->cv_hat(inner_state);
                    const auto a_inner = this->_thermo->soundspeed(inner_state);
                    const auto inner_ssterm = 2. * a_inner * cv_hat;
                    const bool is_subsonic = std::abs(vel_n_inner / a_inner) <= static_cast<scalar>(1.);


                    //
                    // For this boundary, exterior soundspeed, entropy and velocity depend on the inflow/outflow nature.
                    // This nature also affects the way we'll initialize the exterior state (thinking of possible extra
                    // variables apart from the Euler state ones).
                    //

                    scalar a2_exterior;
                    Vector3d vel_exterior;
                    scalar entropyvar_exterior;
                    state_type &exterior_state = this->my_side.states[count];
                    if (is_inflow) {
                        exterior_state = this->_ref_state;

                        const auto R_minus = vel_n_ref - _ref_ssterm;
                        const auto R_plus = is_subsonic ? vel_n_inner + inner_ssterm : vel_n_ref + _ref_ssterm;

                        const auto vel_n_exterior = 0.5 * (R_plus + R_minus);
                        const auto a_exterior = 0.25 * (R_plus - R_minus) / cv_hat;

                        a2_exterior = a_exterior * a_exterior;
                        vel_exterior = _ref_velocity + (vel_n_exterior - vel_n_ref) * n;
                        entropyvar_exterior = _ref_entropyvar;

                    }
                    else {
                        exterior_state = inner_state;

                        const auto R_plus = vel_n_inner + inner_ssterm;
                        const auto R_minus = is_subsonic ? vel_n_ref - _ref_ssterm : vel_n_inner - inner_ssterm;

                        const auto vel_n_exterior = 0.5 * (R_plus + R_minus);
                        const auto a_exterior = 0.25 * (R_plus - R_minus) / cv_hat;

                        a2_exterior = a_exterior * a_exterior;
                        vel_exterior = Vector3d{ inner_state.rhou(), inner_state.rhov(), inner_state.rhow() } / inner_state.rho() + (vel_n_exterior - vel_n_inner) * n;
                        entropyvar_exterior = a_inner * a_inner / (gamma * std::pow(inner_state.rho(), gamma - 1.));

                    }

                    // exterior density and pressure
                    const auto rho_exterior = std::pow(a2_exterior / (gamma * entropyvar_exterior), cv_hat);
                    const auto p_exterior = rho_exterior * a2_exterior / gamma;


                    // Euler part of the exterior state
                    exterior_state.rho() = rho_exterior;

                    exterior_state.rhou() = rho_exterior * vel_exterior.x();
                    exterior_state.rhov() = rho_exterior * vel_exterior.y();
                    exterior_state.rhow() = rho_exterior * vel_exterior.z();

                    exterior_state.E() = this->_thermo->total_energy(rho_exterior, p_exterior, vel_exterior.x(), vel_exterior.y(), vel_exterior.z());

                }

            }


            const Vector3d _ref_velocity;   // velocity of the reference state
            const scalar _ref_ssterm;       // Riemann invariant soundspeed term of the reference state (= 2. * a_ref / (gamma - 1))
            const scalar _ref_entropyvar;   // entropyvar of the reference state ("entropyvar" == a^2 / gamma / rho^(gamma - 1) = p / rho^gamma)

        };


        //
        // Wall boundary conditions: Euler (free-slip) and no-slip (viscous). They can be
        // adiabatic (cannot absorb heat fluxes) or isothermal (absorb the heat they need
        // in order to remain at a fixed temperature).
        //

        enum_class wall_nature
        {
            adiabatic,
            isothermal
        };


        template<wall_nature wn, typename = void>
        struct desired_wall_quantities {};

        template<wall_nature wn>
        struct desired_wall_quantities<wn,
                                       std::void_t<std::enable_if_t<wn == wall_nature::adiabatic>>>
        {
            constexpr desired_wall_quantities(const Vector3d &velocity) : velocity{ velocity } {}

            const Vector3d velocity;

        };

        template<wall_nature wn>
        struct desired_wall_quantities<wn,
                                       std::void_t<std::enable_if_t<wn == wall_nature::isothermal>>>
        {
            constexpr desired_wall_quantities(const Vector3d &velocity, scalar temperature) : velocity{ velocity }, temperature{ temperature } {}

            const Vector3d velocity;
            const scalar temperature;

        };


        template<wall_nature wn,
                 typename StateType,
                 typename ThermoType,
                 typename... Args,
                 typename std::enable_if_t<wn == wall_nature::adiabatic>* = nullptr>
        constexpr scalar wall_internal_energy(const StateType &inner_state, const ThermoType &thermo, Args&&...)
        {
            // for the adiabatic wall, we want to have the internal energy of the inner state
            return thermo.internal_energy(inner_state);
        }

        template<wall_nature wn,
                 typename StateType,
                 typename ThermoType,
                 typename std::enable_if_t<wn == wall_nature::isothermal>* = nullptr>
        constexpr scalar wall_internal_energy(const StateType&, const ThermoType &thermo, scalar wall_rho, const desired_wall_quantities<wn> &desired_quantities)
        {
            // for the isothermal wall, we want to have the internal energy given by the desired temperature
            return thermo.internal_energy(wall_rho, desired_quantities.temperature);
        }


        template<class NeighbouringElementInterface,
                 bool nondimensional = true,
                 class ThermoType = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>,
                 wall_nature nature = wall_nature::adiabatic>
        class Euler_wall final : public Basic_compressible_Navier_Stokes_external<NeighbouringElementInterface, ThermoType>
        {
            //
            // Euler_wall: a non-viscous wall boundary condition for the compressible NS equations (slip condition).
            //
            //    * Can be adiabatic or isothermal.
            //
            //    * Constructs a state by subtracting the normal velocity from the neighbouring element's state.
            //      The isothermal wall also imposes an internal energy (fixed temperature).
            //
            //    * Constructs a diffusion flux by subtracting the heat conduction term from the neighbouring element's diffusion flux.
            //      The adiabatic wall eliminates the normal heat flux, the isothermal one eliminates the tangent heat flux.
            //
            // NOTE: ctor inputs ARE ALWAYS dimensional.
            //

        public:

            using base_type = Basic_compressible_Navier_Stokes_external<NeighbouringElementInterface, ThermoType>;
            using interface_type = typename base_type::interface_type;
            using typename base_type::thermo_type;
            using typename base_type::state_type;

            static_assert(nondimensional == thermo_type::nondimensional,
                "naiveDG::Euler_wall: thermo_type::nondimensional is not coherent with the one chosen for the boundary condition.");

            static constexpr bool prescribes_flux = false;
            static constexpr bool active_for_numerical_state = true;
            static_assert(!(prescribes_flux && active_for_numerical_state), "naiveDG::Euler_wall: a boundary condition cannot prescribe a flux "
                "and at the same time intervene in the numerical state formula at the boundary edge.");


            template<wall_nature wn = nature,
                     typename std::enable_if_t<wn == wall_nature::adiabatic>* = nullptr>
            Euler_wall(const thermo_type &thermo_, const References &refs, Vector3d wall_velocity_ = Vector3d{ 0. }) :
                base_type(thermo_),
                _desired_quantities{ ternary_constexpr<nondimensional>(wall_velocity_ / refs.vel, wall_velocity_) } {}


            template<wall_nature wn = nature,
                     typename std::enable_if_t<wn == wall_nature::isothermal>* = nullptr>
            Euler_wall(const thermo_type &thermo_, const References &refs, scalar wall_temperature_, Vector3d wall_velocity_ = Vector3d{ 0. }) :
                base_type(thermo_),
                _desired_quantities{ ternary_constexpr<nondimensional>(wall_velocity_ / refs.vel, wall_velocity_),
                                     ternary_constexpr<nondimensional>(wall_temperature_ / refs.T, wall_temperature_) } {}


        private:

            void state(scalar t) override
            {
                (void)t;

                // we start by copying the inner diffusion state, and change the adequate terms later
                this->my_side.states = this->_element_side->states;

                for (auto count = 0u; count < this->_total_points; ++count) {
                    const auto &inner_state = this->_element_side->states[count];

                    //
                    // Numerical state for the gradient equation (viscous world): enforce the temperature in the isothermal
                    // case. The slip condition is non-viscous, so it should only be enforced when calculating the statedot
                    // equation, as an input to the Riemann solver (see member function outputs()).
                    //

                    auto &wall_state = this->my_side.states[count];

                    // internal energy depends on the wall nature
                    const auto desired_internal_energy = wall_internal_energy<nature>(inner_state, *this->_thermo, wall_state.rho(), _desired_quantities);

                    // we take the interior kinetic energy
                    const auto desired_kinetic_energy = this->_thermo->kinetic_energy(inner_state);

                    wall_state.E() = 2. * (desired_internal_energy + desired_kinetic_energy) - inner_state.E();

                }

            }

            void outputs(scalar t) override
            {
                (void)t;

                // fetch wall normals
                const auto &normal_tan1_tan2 = this->_neighbouring_face->normal_tan1_tan2(this->_neighbouring_element);

                for (auto count = 0u; count < this->_total_points; ++count) {
                    const auto &inner_state = this->_element_side->states[count];
                    const auto &inner_diffusion_flux = this->_element_side->diffusion_fluxes[count];
                    const auto &n = std::get<0>(normal_tan1_tan2[count]);

                    //
                    // Wall state for the statedot equation (Riemann solver, inviscid world): enforce the slip condition.
                    //

                    auto &wall_state = this->my_side.states[count];

                    // retrieve the inner internal energy (the energy condition we enforce in the state() function is viscous)
                    wall_state.E() = inner_state.E();

                    // we want to remove the normal component of the velocity (slip condition, it cannot control the tangent velocity of the fluid)
                    const auto normal_relative_rhovel = (wall_state.rho() * _desired_quantities.velocity.x() - inner_state.rhou()) * n.x() +
                                                        (wall_state.rho() * _desired_quantities.velocity.y() - inner_state.rhov()) * n.y() +
                                                        (wall_state.rho() * _desired_quantities.velocity.z() - inner_state.rhow()) * n.z();

                    // we want (wall_momentum + inner_momentum) / 2 = desired_slip_momentum = inner_tangent_momentum + wall_rho * desired_normal_velocity
                    wall_state.rhou() = 2. * normal_relative_rhovel * n.x() + inner_state.rhou();
                    wall_state.rhov() = 2. * normal_relative_rhovel * n.y() + inner_state.rhov();
                    wall_state.rhow() = 2. * normal_relative_rhovel * n.z() + inner_state.rhow();


                    //
                    // The desired stress tensor is zero, so the desired energy diffusion flux can only be a heat flux, (an adiabatic wall should have zero
                    // normal heat flux; an isothermal wall should have zero tangent heat flux), calculated from the inner one.
                    //

                    const auto &inner_energy_flux_x = inner_diffusion_flux(4, 0);
                    const auto &inner_energy_flux_y = inner_diffusion_flux(4, 1);
                    const auto &inner_energy_flux_z = inner_diffusion_flux(4, 2);

                    const auto &minus_tau_xx = inner_diffusion_flux(1, 0);
                    const auto &minus_tau_xy = inner_diffusion_flux(1, 1);
                    const auto &minus_tau_xz = inner_diffusion_flux(1, 2);
                    const auto &minus_tau_yy = inner_diffusion_flux(2, 1);
                    const auto &minus_tau_yz = inner_diffusion_flux(2, 2);
                    const auto &minus_tau_zz = inner_diffusion_flux(3, 2);

                    const auto inv_innerrho = 1. / inner_state.rho();
                    const auto inner_minus_viscous_work_x = (minus_tau_xx * inner_state.rhou() + minus_tau_xy * inner_state.rhov() + minus_tau_xz * inner_state.rhow()) * inv_innerrho;
                    const auto inner_minus_viscous_work_y = (minus_tau_xy * inner_state.rhou() + minus_tau_yy * inner_state.rhov() + minus_tau_yz * inner_state.rhow()) * inv_innerrho;
                    const auto inner_minus_viscous_work_z = (minus_tau_xz * inner_state.rhou() + minus_tau_yz * inner_state.rhov() + minus_tau_zz * inner_state.rhow()) * inv_innerrho;

                    const auto inner_minus_heat_flux_x = inner_energy_flux_x - inner_minus_viscous_work_x;
                    const auto inner_minus_heat_flux_y = inner_energy_flux_y - inner_minus_viscous_work_y;
                    const auto inner_minus_heat_flux_z = inner_energy_flux_z - inner_minus_viscous_work_z;
                    const auto inner_minus_heat_flux_n = inner_minus_heat_flux_x * n.x() + inner_minus_heat_flux_y * n.y() + inner_minus_heat_flux_z * n.z();

                    // we want to cancel the inner stress tensor
                    this->my_side.diffusion_fluxes[count](1, 0) = -minus_tau_xx;
                    this->my_side.diffusion_fluxes[count](1, 1) = -minus_tau_xy;
                    this->my_side.diffusion_fluxes[count](1, 2) = -minus_tau_xz;

                    this->my_side.diffusion_fluxes[count](2, 0) = -minus_tau_xy;
                    this->my_side.diffusion_fluxes[count](2, 1) = -minus_tau_yy;
                    this->my_side.diffusion_fluxes[count](2, 2) = -minus_tau_yz;

                    this->my_side.diffusion_fluxes[count](3, 0) = -minus_tau_xz;
                    this->my_side.diffusion_fluxes[count](3, 1) = -minus_tau_yz;
                    this->my_side.diffusion_fluxes[count](3, 2) = -minus_tau_zz;


                    // we want a heat flux calculated from the inner one
                    scalar desired_minus_heat_flux_x, desired_minus_heat_flux_y, desired_minus_heat_flux_z;
                    if_constexpr (nature == wall_nature::adiabatic) {
                        // we only retain the tangent heat flux
                        desired_minus_heat_flux_x = inner_minus_heat_flux_x - inner_minus_heat_flux_n * n.x();
                        desired_minus_heat_flux_y = inner_minus_heat_flux_y - inner_minus_heat_flux_n * n.y();
                        desired_minus_heat_flux_z = inner_minus_heat_flux_z - inner_minus_heat_flux_n * n.z();
                    }
                    else if (nature == wall_nature::isothermal) {
                        // we only retain the normal heat flux
                        desired_minus_heat_flux_x = inner_minus_heat_flux_n * n.x();
                        desired_minus_heat_flux_y = inner_minus_heat_flux_n * n.y();
                        desired_minus_heat_flux_z = inner_minus_heat_flux_n * n.z();
                    }

                    // the desired viscous work is zero, so...
                    this->my_side.diffusion_fluxes[count](4, 0) = 2. * desired_minus_heat_flux_x - inner_energy_flux_x;
                    this->my_side.diffusion_fluxes[count](4, 1) = 2. * desired_minus_heat_flux_y - inner_energy_flux_y;
                    this->my_side.diffusion_fluxes[count](4, 2) = 2. * desired_minus_heat_flux_z - inner_energy_flux_z;


                }


            }


            const desired_wall_quantities<nature> _desired_quantities;


        };


        template<class NeighbouringElementInterface,
                 bool nondimensional = true,
                 class ThermoType = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>,
                 wall_nature nature = wall_nature::adiabatic>
        class No_slip_wall final : public Basic_compressible_Navier_Stokes_external<NeighbouringElementInterface, ThermoType>
        {
            //
            // No_slip_wall: a viscous wall boundary condition for the compressible NS equations (noslip condition).
            //
            //    * Can be adiabatic or isothermal.
            //
            //    * Constructs a state by subtracting the total velocity from the neighbouring element's state (imposing a velocity).
            //      The isothermal wall also imposes an internal energy (fixed temperature).
            //
            //    * Constructs a diffusion flux by subtracting the heat conduction term from the neighbouring element's diffusion flux.
            //      The adiabatic wall eliminates the normal heat flux, the isothermal one eliminates the tangent heat flux.
            //
            // NOTE: ctor inputs ARE ALWAYS dimensional.
            //

        public:

            using base_type = Basic_compressible_Navier_Stokes_external<NeighbouringElementInterface, ThermoType>;
            using interface_type = typename base_type::interface_type;
            using typename base_type::thermo_type;
            using typename base_type::state_type;


            static_assert(nondimensional == thermo_type::nondimensional,
                "naiveDG::No_slip_wall: thermo_type::nondimensional is not coherent with the one chosen for the boundary condition.");

            static constexpr bool prescribes_flux = false;
            static constexpr bool active_for_numerical_state = true;
            static_assert(!(prescribes_flux && active_for_numerical_state), "naiveDG::No_slip_wall: a boundary condition cannot prescribe a flux "
                "and at the same time intervene in the numerical state formula at the boundary edge.");


            template<wall_nature wn = nature,
                     typename std::enable_if_t<wn == wall_nature::adiabatic>* = nullptr>
            No_slip_wall(const thermo_type &thermo_, const References &refs, Vector3d wall_velocity_ = Vector3d{ 0. }) :
                base_type(thermo_),
                _desired_quantities{ ternary_constexpr<nondimensional>(wall_velocity_ / refs.vel, wall_velocity_) } {}


            template<wall_nature wn = nature,
                     typename std::enable_if_t<wn == wall_nature::isothermal>* = nullptr>
            No_slip_wall(const thermo_type &thermo_, const References &refs, scalar wall_temperature_, Vector3d wall_velocity_ = Vector3d{ 0. }) :
                base_type(thermo_),
                _desired_quantities{ ternary_constexpr<nondimensional>(wall_velocity_ / refs.vel, wall_velocity_),
                                     ternary_constexpr<nondimensional>(wall_temperature_ / refs.T, wall_temperature_) } {}


        private:

            void state(scalar t) override
            {
                (void)t;

                for (auto count = 0u; count < this->_total_points; ++count) {
                    const auto &inner_state = this->_element_side->states[count];

                    //
                    // Numerical state for the gradient equation (viscous world): we can cancel the inner velocity, and
                    // enforce the temperature in the isothermal case.
                    //

                    // initialize by cancelling the complete inner state
                    auto &wall_state = this->my_side.states[count];
                    wall_state = -inner_state;

                    // we want the inner density
                    wall_state.rho() = inner_state.rho();

                    // we want a momentum of the no-slip type, such that (inner_momentum + wall_momentum) / 2 = wall_rho * desired_velocity
                    const auto desired_momentum = wall_state.rho() * _desired_quantities.velocity;
                    wall_state.rhou() = 2. * desired_momentum.x() - inner_state.rhou();
                    wall_state.rhov() = 2. * desired_momentum.y() - inner_state.rhov();
                    wall_state.rhow() = 2. * desired_momentum.z() - inner_state.rhow();

                    // internal energy depends on the wall nature
                    const auto desired_internal_energy = wall_internal_energy<nature>(inner_state, *this->_thermo, wall_state.rho(), _desired_quantities);

                    // we take the interior kinetic energy
                    const auto desired_kinetic_energy = this->_thermo->kinetic_energy(inner_state);

                    wall_state.E() = 2. * (desired_internal_energy + desired_kinetic_energy) - inner_state.E();


                }

            }

            void outputs(scalar t) override
            {
                (void)t;

                // fetch wall normals
                const auto &normal_tan1_tan2 = this->_neighbouring_face->normal_tan1_tan2(this->_neighbouring_element);

                // we start by copying the inner diffusion flux, and change the adequate terms later
                this->my_side.diffusion_fluxes = this->_element_side->diffusion_fluxes;

                for (auto count = 0u; count < this->_total_points; ++count) {
                    const auto &inner_state = this->_element_side->states[count];
                    const auto &inner_diffusion_flux = this->_element_side->diffusion_fluxes[count];
                    const auto &n = std::get<0>(normal_tan1_tan2[count]);

                    //
                    // Wall state for the statedot equation (Riemann solver, inviscid world): enforce the slip condition.
                    //

                    auto &wall_state = this->my_side.states[count];

                    // retrieve the inner internal energy (the energy condition we enforce in the state() function is viscous)
                    wall_state.E() = inner_state.E();

                    // we want to remove the normal component of the velocity (slip condition, it cannot control the tangent velocity of the fluid)
                    const auto normal_relative_rhovel = (wall_state.rho() * _desired_quantities.velocity.x() - inner_state.rhou()) * n.x() +
                                                        (wall_state.rho() * _desired_quantities.velocity.y() - inner_state.rhov()) * n.y() +
                                                        (wall_state.rho() * _desired_quantities.velocity.z() - inner_state.rhow()) * n.z();

                    // we want (wall_momentum + inner_momentum) / 2 = desired_slip_momentum = inner_tangent_momentum + wall_rho * desired_normal_velocity
                    wall_state.rhou() = 2. * normal_relative_rhovel * n.x() + inner_state.rhou();
                    wall_state.rhov() = 2. * normal_relative_rhovel * n.y() + inner_state.rhov();
                    wall_state.rhow() = 2. * normal_relative_rhovel * n.z() + inner_state.rhow();


                    //
                    // The desired stress tensor is the inner one, so the desired energy diffusion flux is a viscous work + a heat flux (an adiabatic wall
                    // should have zero normal heat flux; an isothermal wall should have zero tangent heat flux), calculated with the inner stress tensor,
                    // the desired velocity, and the inner heat flux.
                    //

                    const auto &inner_energy_flux_x = inner_diffusion_flux(4, 0);
                    const auto &inner_energy_flux_y = inner_diffusion_flux(4, 1);
                    const auto &inner_energy_flux_z = inner_diffusion_flux(4, 2);

                    const auto &minus_tau_xx = inner_diffusion_flux(1, 0);
                    const auto &minus_tau_xy = inner_diffusion_flux(1, 1);
                    const auto &minus_tau_xz = inner_diffusion_flux(1, 2);
                    const auto &minus_tau_yy = inner_diffusion_flux(2, 1);
                    const auto &minus_tau_yz = inner_diffusion_flux(2, 2);
                    const auto &minus_tau_zz = inner_diffusion_flux(3, 2);

                    const auto inv_innerrho = 1. / inner_state.rho();
                    const auto inner_minus_viscous_work_x = (minus_tau_xx * inner_state.rhou() + minus_tau_xy * inner_state.rhov() + minus_tau_xz * inner_state.rhow()) * inv_innerrho;
                    const auto inner_minus_viscous_work_y = (minus_tau_xy * inner_state.rhou() + minus_tau_yy * inner_state.rhov() + minus_tau_yz * inner_state.rhow()) * inv_innerrho;
                    const auto inner_minus_viscous_work_z = (minus_tau_xz * inner_state.rhou() + minus_tau_yz * inner_state.rhov() + minus_tau_zz * inner_state.rhow()) * inv_innerrho;

                    const auto inner_minus_heat_flux_x = inner_energy_flux_x - inner_minus_viscous_work_x;
                    const auto inner_minus_heat_flux_y = inner_energy_flux_y - inner_minus_viscous_work_y;
                    const auto inner_minus_heat_flux_z = inner_energy_flux_z - inner_minus_viscous_work_z;
                    const auto inner_minus_heat_flux_n = inner_minus_heat_flux_x * n.x() + inner_minus_heat_flux_y * n.y() + inner_minus_heat_flux_z * n.z();

                    // we want a viscous work given by the inner stress tensor and the desired velocity
                    const auto desired_minus_viscous_work_x = minus_tau_xx * _desired_quantities.velocity.x() + minus_tau_xy * _desired_quantities.velocity.y() + minus_tau_xz * _desired_quantities.velocity.z();
                    const auto desired_minus_viscous_work_y = minus_tau_xy * _desired_quantities.velocity.x() + minus_tau_yy * _desired_quantities.velocity.y() + minus_tau_yz * _desired_quantities.velocity.z();
                    const auto desired_minus_viscous_work_z = minus_tau_xz * _desired_quantities.velocity.x() + minus_tau_yz * _desired_quantities.velocity.y() + minus_tau_zz * _desired_quantities.velocity.z();

                    // we want a heat flux calculated from the inner one
                    scalar desired_minus_heat_flux_x, desired_minus_heat_flux_y, desired_minus_heat_flux_z;
                    if_constexpr (nature == wall_nature::adiabatic) {
                        // we only retain the tangent heat flux
                        desired_minus_heat_flux_x = inner_minus_heat_flux_x - inner_minus_heat_flux_n * n.x();
                        desired_minus_heat_flux_y = inner_minus_heat_flux_y - inner_minus_heat_flux_n * n.y();
                        desired_minus_heat_flux_z = inner_minus_heat_flux_z - inner_minus_heat_flux_n * n.z();
                    }
                    else if (nature == wall_nature::isothermal) {
                        // we only retain the normal heat flux
                        desired_minus_heat_flux_x = inner_minus_heat_flux_n * n.x();
                        desired_minus_heat_flux_y = inner_minus_heat_flux_n * n.y();
                        desired_minus_heat_flux_z = inner_minus_heat_flux_n * n.z();
                    }

                    this->my_side.diffusion_fluxes[count](4, 0) = 2. * (desired_minus_heat_flux_x + desired_minus_viscous_work_x) - inner_energy_flux_x;
                    this->my_side.diffusion_fluxes[count](4, 1) = 2. * (desired_minus_heat_flux_y + desired_minus_viscous_work_y) - inner_energy_flux_y;
                    this->my_side.diffusion_fluxes[count](4, 2) = 2. * (desired_minus_heat_flux_z + desired_minus_viscous_work_z) - inner_energy_flux_z;

                }


            }


            const desired_wall_quantities<nature> _desired_quantities;


        };


    }


}


#endif
