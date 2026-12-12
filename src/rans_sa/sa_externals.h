#ifndef _NAIVEDG_SA_EXTERNALS_H_
#define _NAIVEDG_SA_EXTERNALS_H_
#pragma once


//
// Defines new boundary conditions for the RANS-Spalart-Allmaras system
//


#include "threed/externals.h"
#include "threed/bc_specification.h"


namespace naiveDG
{
    struct sa_inflow_bc_description : bc_description
    {
        static constexpr auto nu_tilde_factor_NASA = 3.; // https://turbmodels.larc.nasa.gov/flatplate_sa.html

        sa_inflow_bc_description(scalar pressure, scalar density, scalar Mach, scalar nu_tilde_factor = nu_tilde_factor_NASA, scalar aoa_deg = 0., scalar aos_deg = 0.) :
            pressure{ pressure }, density{ density }, Mach{ Mach }, nu_tilde_factor{ nu_tilde_factor }, aoa_deg { aoa_deg }, aos_deg{ aos_deg } {}

        sa_inflow_bc_description(const References &refs, scalar Mach, scalar nu_tilde_factor = nu_tilde_factor_NASA, scalar aoa_deg = 0., scalar aos_deg = 0.) :
            sa_inflow_bc_description(refs.p, refs.rho, Mach, nu_tilde_factor, aoa_deg, aos_deg) {}

        scalar pressure;
        scalar density;
        scalar Mach;
        scalar nu_tilde_factor;
        scalar aoa_deg;
        scalar aos_deg;

    };

    struct sa_farfield_Riemann_bc_description : sa_inflow_bc_description
    {
        using sa_inflow_bc_description::sa_inflow_bc_description;
    };


    namespace compressible_RANS
    {
        template<class NeighbouringElementInterface,
                 bool nondimensional = true,
                 class ThermoType = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>>
        class SA_inflow : public compressible_Navier_Stokes::Basic_compressible_Navier_Stokes_external<NeighbouringElementInterface, ThermoType>
        {
            //
            // Inflow BC for the RANS-SA system:
            //
            //  * Enforces a state value. It is different from the NS inflow because it also needs to prescribe a value for nu_tilde
            //    (a factor times the inflow's molecular viscosity).
            //  * Cancels the inner normal diffusion flux.
            //
            // NOTE: ctor inputs ARE ALWAYS dimensional
            //

        public:

            using base_type = compressible_Navier_Stokes::Basic_compressible_Navier_Stokes_external<NeighbouringElementInterface, ThermoType>;
            using interface_type = typename base_type::interface_type;
            using typename base_type::thermo_type;
            using typename base_type::state_type;


            static_assert(nondimensional == thermo_type::nondimensional,
                "naiveDG::SA_Inflow: thermo_type::nondimensional is not coherent with the one chosen for the boundary condition.");

            static constexpr bool prescribes_flux = false;
            static constexpr bool active_for_numerical_state = true;
            static_assert(!(prescribes_flux && active_for_numerical_state), "naiveDG::SA_Inflow: a boundary condition cannot prescribe a flux "
                "and at the same time intervene in the numerical state formula at the boundary edge.");


            // NOTE: aoa_deg and aos_deg are the angles of attack & sideslip of the body the inflow is directed towards. They follow the classic flight
            //       mechanics convention (the body's z-body axis points downwards, its x-body axis points towards the inflow, and its y-body
            //       axis forms a right-hand-sided frame). The typical aerodynamic global reference axes (the ones the solver will use) are a
            //       z-axis pointing upwards and a x-axis pointing towards the body, with the y-axis forming a rhs frame. The flow velocity this
            //       boundary condition prescribes will have to be projected onto the latter set of axes.
            SA_inflow(const thermo_type &thermo_, const References &refs_,
                      scalar nu_tilde_factor, scalar density, scalar pressure, scalar Mach, scalar aoa_deg, scalar aos_deg) :
                base_type(thermo_),
                _ref_state{ calculate_ref_state(thermo_, refs_, nu_tilde_factor, density, pressure, Mach, aoa_deg, aos_deg) }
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
                //this->my_side.diffusion_fluxes = this->element_side->diffusion_fluxes;
            }


            // ctor helper
            static state_type calculate_ref_state(const thermo_type &thermo, const References &refs,
                                                 scalar nu_tilde_factor,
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

                // evaluate the molecular viscosity
                const auto mu = thermo.viscosity(state_);

                // the rhonu_tilde is a factor times mu
                state_.rhonu_tilde() = mu * nu_tilde_factor;

                return state_;

            }


        };


    }


}


#endif
