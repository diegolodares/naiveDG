#ifndef _NAIVEDG_SST_THERMO_H_
#define _NAIVEDG_SST_THERMO_H_


#include "threed/thermo.h"
#include "rans_sst/sst_states.h"


//
// Defines the thermo type we'll use to solve the RANS-SST system.
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        template<class ViscosityLaw = Constant_viscosity_law,
                 bool nondimensional_ = true>
        class SST_ideal_gas_thermo : public Ideal_gas_thermo<ViscosityLaw, nondimensional_>
        {
            //
            // Thermodynamics of an ideal & perfect gas that takes into account the
            // turbulent kinetic energy. The differences with the classic Ideal_gas_thermo
            // are:
            //
            //    * Energy: E = E_NS + rho * k,
            //    * Pressure: p = p_static + 2 * rho * k / 3,
            //    * Enthalpy: H = E + p (same form as in NS, but using the variables above)
            //
            // where p_static = p_NS = (gamma - 1) * (E_NS - 0.5 * rho * (u^2 + v^2 + w^2)),
            // p_NS and E_NS are the classic Navier-Stokes variables.
            //

        public:

            using base_type = Ideal_gas_thermo<ViscosityLaw, nondimensional_>;

            using typename base_type::viscosity_law_type;

            static constexpr bool nondimensional = base_type::nondimensional;
            static constexpr bool viscosity_is_constant = base_type::viscosity_is_constant;
            static constexpr bool second_viscosity_is_constant = base_type::second_viscosity_is_constant;
            static constexpr bool thermal_conductivity_is_constant = base_type::thermal_conductivity_is_constant;


            // use this type when we want to create a dimensional thermo from a non-dimensional one, and viceversa
            template<bool ND>
            using thermo_nature = SST_ideal_gas_thermo<viscosity_law_type, ND>;


            // ctor
            using base_type::base_type;


            template<typename StateType,
                     typename std::enable_if_t<std::is_same<StateType, SST_state>::value>* = nullptr>
            static constexpr scalar turbulent_kinetic_energy(const StateType &state)
            {
                // dimensional turbulent kinetic energy:     rhok,
                // non-dimensional turbulent kinetic energy: rhok_hat,
                // relationship:                             rhok = rhok_hat * p_ref.
                return state.rhok();
            }


            template<typename StateType>
            static constexpr scalar internal_energy(const StateType &state)
            {
                return base_type::total_energy(state) - base_type::kinetic_energy(state) - turbulent_kinetic_energy(state);
            }

            using base_type::internal_energy; // this one will not account for the turbulent kinetic energy, but it is only
                                              // used by BC's and things like that, where we can probably neglect it


            template<typename StateType>
            constexpr scalar entropy(const StateType &state) const
            {
                // entropy DOESN'T take turbulent kinetic energy into account
                //return base_type::entropy(base_type::density(state), static_pressure(state));
                


                return base_type::entropy(base_type::density(state), pressure(state));
            }


            template<typename StateType>
            constexpr scalar temperature(const StateType &state) const
            {
                // temperature DOESN'T take turbulent kinetic energy into account
                return base_type::temperature(base_type::density(state), static_pressure(state));
            }

            template<typename StateType>
            constexpr scalar viscosity(const StateType &state) const
            {
                // we need to calculate temperature with the static pressure, so
                // we'll use the member function of this class
                return this->_mu_law(temperature(state));
            }


            template<typename StateType>
            constexpr scalar pressure(const StateType &state) const
            {
                // "pressure" is in reality the total pressure, which DOES take the
                // turbulent kinetic energy into account
                return static_pressure(state) + (2. / 3.) * turbulent_kinetic_energy(state);
            }

            template<typename StateType>
            constexpr scalar static_pressure(const StateType &state) const
            {
                return internal_energy(state) / this->_cv_hat;
            }


            template<typename StateType>
            constexpr scalar soundspeed(const StateType &state) const
            {
                return soundspeed(base_type::density(state), static_pressure(state), turbulent_kinetic_energy(state));
            }

            constexpr scalar soundspeed(scalar rho, scalar press_static, scalar rhok) const
            {
                //
                // Returns the soundspeed obtained from the linearized flux eigenvalues:
                //
                //    a = sqrt((gamma * p_static + 5 * (gamma - 1) / 3 + rho * k) / rho).
                //
                // another way of obtaining it is by similarity with the classic Roe formula,
                //
                //    a^2 = (gamma - 1) * (H - 0.5 * rho * (u^2 + v^2 + w^2)) / rho,
                //
                // using our problem's H = E_total + p_total. This is why the member function
                // in base_type "soundpeed(h, u, v, w)" still works for the SST problem, and
                // we don't need to override (in reality, hide) it.
                //

                return std::sqrt((this->_cp_hat * press_static + (5. / 3.) * rhok) / (rho * this->_cv_hat));

            }

            static scalar soundspeed(scalar rho, scalar press)
            {
                (void)rho;
                (void)press;

                // soundspeed for our problem must be the one from the linearized flux, it should not be obtained
                // this way... the only valid calls are "soundpeed(state)" and "soundspeed(h, u, v, w)"
                std::cerr << "naiveDG::SST_ideal_gase_thermo::soundspeed: soundspeed cannot be calculated this "
                             "way in the RANS-SST problem." << std::endl;
                std::abort();
            }


            static constexpr scalar total_energy(scalar rho, scalar p_static, scalar u, scalar v, scalar w, scalar k)
            {
                return base_type::total_energy(rho, p_static, u, v, w) + rho * k;
            }

            static scalar total_energy(scalar rho, scalar p_static, scalar u, scalar v, scalar w)
            {
                (void)rho;
                (void)p_static;
                (void)u;
                (void)v;
                (void)w;

                // total energy for our problem must be the one with the rho * k contribution
                std::cerr << "naiveDG::SST_ideal_gase_thermo::total_energy: total energy cannot be calculated this "
                    "way in the RANS-SST problem." << std::endl;
                std::abort();
            }


        };


        //
        // A type-trait to distinguish an SST thermo
        //

        template<typename ThermoType>
        struct is_SST_thermo : std::false_type {};

        template<class ViscosityLaw, bool nondimensional>
        struct is_SST_thermo<SST_ideal_gas_thermo<ViscosityLaw, nondimensional>> : std::true_type {};


    }


}


#endif

