#ifndef _NAIVEDG_THERMO_H_
#define _NAIVEDG_THERMO_H_


#include "references.h"
#include "threed/algebra.h"
#include "threed/states.h"


//
// Contains classes to apply thermodynamic and viscosity formulas:
//
//  * Sutherland_viscosity_law: implements Sutherland's viscosity law.
//  * Constant_viscosity_law: implements a prescribed constant viscosity law.
//  * Ideal_gas_thermo: implements the thermodynamics of an ideal gas.Describes what would be the basic
//                      interface to implement the thermodynamics of other types of gases.
//


namespace naiveDG
{
    class Sutherland_viscosity_law
    {
        //
        // Sutherland's law for dynamic viscosity:
        //
        //    mu_Sutherland = mu0 * (T / T0)^(3 / 2) * (T0 + S) / (T + S) = C1 * T^(3 / 2) / (T + S).
        //
        // We'll add a constant bias term, to get mu_final = mu_Sutherland + mu_bias.
        //
        // Default values (air):
        //    mu0 = 1.716e-5 Pa * s
        //    T0  = 273.15 K
        //    S   = 110.4 K
        //    C1  = mu0 * (T0 + S) / T0^(3 / 2) = 1.458e-6 kg / m / s / sqrt(K)
        //    mu_bias = 0.
        //

    public:

        static constexpr scalar mu0_air = 1.716e-5;
        static constexpr scalar T0_air = 273.15;
        static constexpr scalar S_air = 110.4;
        static constexpr scalar C1_air = 1.458e-6;


        // public ctors
        Sutherland_viscosity_law() = default;

        Sutherland_viscosity_law(scalar mu0, scalar T0, scalar mu_bias, scalar S) : _S{ S }, _C1{ C1_formula(mu0, T0, _S) }, _mu_bias{ mu_bias } {}


        // public getters
        constexpr const scalar& S() const { return _S; }
        constexpr const scalar& C1() const { return _C1; }
        constexpr const scalar& mu_bias() const { return _mu_bias; }


        // evaluate law
        constexpr_ scalar operator()(scalar T) const
        {
            return _C1 * T * std::sqrt(T) / (T + _S) + _mu_bias;
        }


        // nondimensionalization
        friend Sutherland_viscosity_law operator/(const Sutherland_viscosity_law &lhs, const References &refs)
        {
            // non-dimensionalize to get a new law for which the input is (T / T_ref) and the output is (mu / mu_ref).
            return Sutherland_viscosity_law(lhs._C1 / refs.mu * std::sqrt(refs.T), lhs._S / refs.T, lhs._mu_bias / refs.mu);

        }


    private:

        // a private ctor to be used by the nondimensionalizzation formula
        Sutherland_viscosity_law(scalar C1, scalar S, scalar mu_bias) :  _S{ S }, _C1{ C1 }, _mu_bias{ mu_bias } {}


        static constexpr_ scalar C1_formula(scalar mu0, scalar T0, scalar S) { return mu0 * (T0 + S) / std::sqrt(T0 * T0 * T0); }


        // data members
        const scalar _S{ S_air };
        const scalar _C1{ C1_formula(mu0_air, T0_air, _S) };
        const scalar _mu_bias{ 0. };

    };


    class Constant_viscosity_law
    {
        //
        // Constant dynamic viscosity
        //

    public:

        // ctors
        Constant_viscosity_law() = default;

        explicit Constant_viscosity_law(scalar mu) : _mu{ mu } {}


        // public getter
        constexpr const scalar& mu() const { return _mu; }


        // evaluate law
        template<typename... Args>
        constexpr scalar operator()(Args&&...) const
        {
            return _mu;
        }


        // nondimensionalization
        friend Constant_viscosity_law operator/(const Constant_viscosity_law &lhs, const References &refs)
        {
            return Constant_viscosity_law(lhs._mu / refs.mu);
        }


    private:

        // data members
        const scalar _mu{ 0. };

    };


    template<class ViscosityLaw = Constant_viscosity_law,
             bool nondimensional_ = true>
    class Ideal_gas_thermo
    {
        //
        // Thermodynamics of an ideal & perfect gas, whose viscosity follows a given law (established by
        // the template parameter "ViscosityLaw", which must be a callable type).
        //
        // Can work with both dimensional and non-dimensional variables, depending on template parameter
        // "nondimensional", which serves as a guide to see how we should change the formulas to work with
        // non-dimensional quantities.
        //
        // All member functions have a template parameter "StateType", a class that must provide
        // access to the density (.rho()), total energy (.E()) and momentum (.rhou(), .rhov(), .rhow()),
        // of the gas we are working with.
        //
        // The ideal gas can be totally constructed just from references, the first + second dynamic
        // viscosities (mu, zeta) and a thermal conductivity (kappa). Stokes' hypothesis establishes
        // zeta = 0. "Bulk viscosity" (the one that normally appears in the Navier-Stokes viscous flux
        // formulas) is defined as lambda = zeta - 2. / 3. * mu.
        //

    public:

        using viscosity_law_type = ViscosityLaw;

        static constexpr bool nondimensional = nondimensional_;
        static constexpr bool viscosity_is_constant = std::is_same<viscosity_law_type, Constant_viscosity_law>::value;
        static constexpr bool second_viscosity_is_constant = true;
        static constexpr bool thermal_conductivity_is_constant = true;

        // use this type when we want to create a dimensional thermo from a non-dimensional one, and viceversa
        template<bool ND>
        using thermo_nature = Ideal_gas_thermo<viscosity_law_type, ND>;


        // general ctor, we specify everything
        constexpr Ideal_gas_thermo(const References &refs, const viscosity_law_type &mu_law, scalar kappa, scalar zeta = 0.) :
            _mu_law{ ternary_constexpr<nondimensional>(mu_law / refs, mu_law) },
            _Rg{ refs.Rg },
            _gamma{ refs.gamma },
            _kappa{ ternary_constexpr<nondimensional>(kappa / refs.kappa, kappa) },
            _zeta{ ternary_constexpr<nondimensional>(zeta / refs.mu, zeta) },
            _cv_hat{ 1. / (refs.gamma - 1) },
            _cp_hat{ _cv_hat + 1. }    {}


        // cfd-style ctor: when we want to have a constant viscosity law given by Reynolds, and kappa given by Prandtl.
        // These non-dimensional numbers come from a Freestream object
        template<typename VL = ViscosityLaw,
                 typename std::enable_if_t<std::is_same<VL, Constant_viscosity_law>::value>* = nullptr>
        Ideal_gas_thermo(const References &refs, const Freestream &fs, scalar zeta = 0.) :
            Ideal_gas_thermo(refs, Constant_viscosity_law(fs.viscosity), fs.thermal_conductivity, zeta)
        {
            check_input_freestream(fs);
        }

        // cfd-style ctor: when we want to have a (rescaled) Sutherland viscosity law given by Reynolds, and kappa given by Prandtl.
        // These non-dimensional numbers come from a Freestream object
        template<typename VL = ViscosityLaw,
                 typename std::enable_if_t<std::is_same<VL, Sutherland_viscosity_law>::value>* = nullptr>
        Ideal_gas_thermo(const References &refs, const Freestream &fs, scalar zeta = 0.) :
            Ideal_gas_thermo(refs, Sutherland_viscosity_law(fs.viscosity, fs.temperature, 0., Sutherland_viscosity_law::S_air), fs.thermal_conductivity, zeta)
        {
            check_input_freestream(fs);
        }


        // query state directly
        template<typename StateType>
        static constexpr scalar density(const StateType &state)
        {
            // dimensional density:     rho,
            // non-dimensional density: rho_hat,
            // relationship:            rho = rho_hat * rho_ref.
            return state.rho();
        }

        template<typename StateType>
        static constexpr scalar momentum_x(const StateType &state)
        {
            // dimensional momentum_x:     rho * u,
            // non-dimensional momentum_x: rho_hat * u_hat,
            // relationship:               rho * u = rho_hat * u_hat * vel_ref * rho_ref.
            return state.rhou();
        }

        template<typename StateType>
        static constexpr scalar momentum_y(const StateType &state)
        {
            // dimensional momentum_y:     rho * v,
            // non-dimensional momentum_y: rho_hat * v_hat,
            // relationship:               rho * v = rho_hat * v_hat * vel_ref * rho_ref.
            return state.rhov();
        }

        template<typename StateType>
        static constexpr scalar momentum_z(const StateType &state)
        {
            // dimensional momentum_z:     rho * w,
            // non-dimensional momentum_z: rho_hat * w_hat,
            // relationship:               rho * w = rho_hat * w_hat * vel_ref * rho_ref.
            return state.rhow();
        }

        template<typename StateType>
        static constexpr scalar total_energy(const StateType &state)
        {
            // dimensional total energy:     E,
            // non-dimensional total energy: E_hat,
            // relationship:                 E = E_hat * p_ref.
            return state.E();
        }


        // query state properties
        template<typename StateType>
        static constexpr scalar kinetic_energy(const StateType &state)
        {
            // dimensional kinetic energy:     K     = 0.5 * rho * (u^2 + v^2 + w^2),
            // non-dimensional kinetic energy: K_hat = 0.5 * rho_hat * (u_hat^2 + v_hat^2 + w_hat^2),
            // relationship:                   K     = K_hat * p_ref.
            return 0.5 * (momentum_x(state) * momentum_x(state) +
                momentum_y(state) * momentum_y(state) +
                momentum_z(state) * momentum_z(state)) / density(state);
        }

        template<typename StateType>
        static constexpr scalar internal_energy(const StateType &state)
        {
            // dimensional internal energy:  U     = E - K,
            // non-dimensional total energy: U_hat = E_hat - K_hat,
            // relationship:                 U     = U_hat * p_ref.
            return total_energy(state) - kinetic_energy(state);
        }

        template<typename StateType>
        constexpr scalar enthalpy(const StateType &state) const
        {
            // dimensional enthalpy:     H     = E + p,
            // non-dimensional enthalpy: H_hat = E_hat + p_hat,
            // relationship:             H     = H_hat * p_ref.
            return enthalpy(total_energy(state), pressure(state));
        }

        template<typename StateType>
        constexpr scalar entropy(const StateType &state) const
        {
            // dimensional entropy:     s     = Rg * cv_hat * log(p / rho^gamma),
            // non-dimensional entropy: s_hat = log(p_hat / rho_hat^gamma),
            // reference entropy:       s_ref = Rg * cv_hat * log(p_ref / rho_ref^gamma),
            // relationship:            s     = s_hat * Rg * cv_hat + s_ref.
            return entropy(density(state), pressure(state));
        }

        template<typename StateType>
        static constexpr scalar velocity_x(const StateType &state)
        {
            // dimensional velocity_x:     u,
            // non-dimensional velocity_x: u_hat,
            // relationship:               u = u_hat * vel_ref.
            return momentum_x(state) / density(state);
        }

        template<typename StateType>
        static constexpr scalar velocity_y(const StateType &state)
        {
            // dimensional velocity_y:     v,
            // non-dimensional velocity_y: v_hat,
            // relationship:               v = v_hat * vel_ref.
            return momentum_y(state) / density(state);
        }

        template<typename StateType>
        static constexpr scalar velocity_z(const StateType &state)
        {
            // dimensional velocity_z:     w,
            // non-dimensional velocity_x: w_hat,
            // relationship:               w = w_hat * vel_ref.
            return momentum_z(state) / density(state);
        }

        template<typename StateType>
        constexpr scalar temperature(const StateType &state) const
        {
            // dimensional temperature:     T     = p / rho / Rg,
            // non-dimensional temperature: T_hat = p_hat / rho_hat,
            // relationship:                T     = T_hat * T_ref.
            return temperature(density(state), pressure(state));
        }

        template<typename StateType>
        constexpr scalar pressure(const StateType &state) const
        {
            // dimensional pressure:        p     = U / cv_hat,
            // non-dimensional temperature: p_hat = U_hat / cv_hat,
            // relationship:                p     = p_hat * p_ref.
            return internal_energy(state) / _cv_hat;
        }

        template<typename StateType>
        constexpr scalar static_pressure(const StateType &state) const
        {
            // here's just an alias, but may be different for
            // other thermos
            return pressure(state);
        }

        template<typename StateType>
        constexpr scalar soundspeed(const StateType &state) const
        {
            // dimensional soundspeed:      a     = sqrt(gamma * p / rho),
            // non-dimensional temperature: a_hat = sqrt(gamma * p_hat / rho_hat),
            // relationship:                a     = a_hat * vel_ref.
            return soundspeed(density(state), pressure(state));
        }


        // query properties, but with scalar inputs
        static constexpr scalar enthalpy(scalar E, scalar p)
        {
            // enthalpy calculated from total energy and pressure
            return E + p;
        }

        constexpr scalar soundspeed(scalar rho, scalar p) const
        {
            // soundspeed calculated from pressure and density
            return std::sqrt(_gamma * p / rho);
        }

        constexpr scalar soundspeed(scalar h, scalar u, scalar v, scalar w) const
        {
            // soundspeed calculated from specific enthalpy and velocity
            return std::sqrt((h - 0.5 * (u * u + v * v + w * w)) / _cv_hat);
        }

        constexpr scalar internal_energy(scalar rho, scalar T) const
        {
            // internal energy calculated from input density and temperature
            return _cv_hat * rho * T * ternary_constexpr<nondimensional>(1., _Rg);
        }

        template<typename... Args>
        constexpr scalar total_energy(scalar rho, scalar p, scalar u, scalar v, scalar w, Args...) const
        {
            // total energy calculated from input density and pressure
            return _cv_hat * p + 0.5 * rho * (u * u + v * v + w * w);
        }

        constexpr scalar temperature(scalar rho, scalar p) const
        {
            // temperature as a function of density and pressure
            return p / rho / ternary_constexpr<nondimensional>(1., _Rg);
        }

        constexpr scalar entropy(scalar rho, scalar p) const
        {
            // entropy as a function of density and pressure
            return (std::log(p) - _gamma * std::log(rho)) * ternary_constexpr<nondimensional>(1., _cv_hat * _Rg);
        }


        // query derivatives of properties
        template<typename StateType>
        static constexpr scalar dtotal_energy_ddensity(const StateType &state)
        {
            // E = E(rho, T, u, v, w) --> returns derivative of the total energy with respect to density, dE / drho
            // (for the case E(rho, T), dE / drho = E / rho)
            return total_energy(state) / density(state);
        }

        template<typename StateType>
        constexpr scalar dtotal_energy_dtemperature(const StateType &state) const
        {
            // E = E(rho, T, u, v, w) --> returns derivative of the total energy with respect to temperature, dE / dT
            return _cv_hat * density(state) * ternary_constexpr<nondimensional>(1., _Rg);
        }

        template<typename StateType>
        static constexpr Vector3d dtotal_energy_dvelocity(const StateType &state)
        {
            // E = E(rho, T, u, v, w) --> returns derivative of the total energy with respect to velocity, [dE / du; dE / dv; dE / dw]
            return Vector3d{ momentum_x(state), momentum_y(state), momentum_z(state) };
        }

        template<typename StateType>
        static constexpr scalar d2total_energy_d2density(const StateType &state)
        {
            // E = E(rho, T, u, v, w) --> returns second derivative of the total energy with respect to density, d2E / d2rho
            (void)state;
            return 0.;
        }

        template<typename StateType>
        static constexpr scalar d2total_energy_d2temperature(const StateType &state)
        {
            // E = E(rho, T, u, v, w) --> returns second derivative of the total energy with respect to temperature, d2E / d2T
            (void)state;
            return 0.;
        }

        template<typename StateType>
        constexpr scalar d2total_energy_ddensity_dtemperature(const StateType &state) const
        {
            // E = E(rho, T, u, v, w) --> returns second derivative of the total energy with respect to density and temperature, d2E / drho / dT
            (void)state;
            return _cv_hat * ternary_constexpr<nondimensional>(1., _Rg);
        }

        template<typename StateType>
        static constexpr Matrix3x3 d2total_energy_d2velocity(const StateType &state)
        {
            // E = E(rho, T, u, v, w) --> returns second derivatives of the total energy with respect to velocity,
            // [d2E / d2u; d2E / dudv, d2E / dudw; ...
            //  d2E / dudv;  d2E / d2v; d2E / dvdw; ...
            //  d2E / dudw; d2E / dvdw;  d2E / d2w]
            return Matrix3x3{ density(state), 0., 0.,
                              0., density(state), 0.,
                              0., 0., density(state) };
        }

        template<typename StateType>
        static constexpr Vector3d d2total_energy_ddensity_dvelocity(const StateType &state)
        {
            // E = E(rho, T, u, v, w) --> returns second derivative of the total energy with respect to density and velocity,
            // [d2E / drho / du,  d2E / drho / dv; d2E / drho / dw]
            return Vector3d{ velocity_x(state), velocity_y(state), velocity_z(state) };
        }

        template<typename StateType>
        static constexpr Vector3d d2total_energy_dtemperature_dvelocity(const StateType &state)
        {
            // E = E(rho, T, u, v, w) --> returns second derivative of the total energy with respect to temperature and velocity,
            // [d2E / dT / du; d2E / dT / dv; d2E / dT / dw]
            (void)state;
            return Vector3d{ 0. };
        }

        template<typename StateType>
        constexpr scalar dpressure_dtotal_energy(const StateType &state) const
        {
            // p = p(rho, E, u, v, w) --> returns derivative of the pressure with respect to total energy, dp / dE
            (void)state;
            return (1. / _cv_hat);
        }

        template<typename StateType>
        constexpr Vector3d dpressure_dvelocity(const StateType &state) const
        {
            // p = p(rho, E, u, v, w) --> returns derivative of the pressure with respect to velocity, [dp / du; dp / dv; dp / dw]
            return Vector3d{ -momentum_x(state) / _cv_hat, -momentum_y(state) / _cv_hat, -momentum_z(state) / _cv_hat };
        }

        template<typename StateType>
        constexpr scalar dpressure_ddensity(const StateType &state) const
        {
            // p = p(rho, E, u, v, w) --> returns derivative of the pressure with respect to density, dp / drho
            return -kinetic_energy(state) / density(state) / _cv_hat;
        }


        // query thermo properties
        template<typename StateType>
        constexpr scalar viscosity(const StateType &state) const { return _mu_law(temperature(state)); }

        constexpr const viscosity_law_type& viscosity_law() const { return _mu_law; }

        template<typename StateType>
        constexpr const scalar& second_viscosity(const StateType &state) const { (void)state; return _zeta; }

        template<typename StateType>
        constexpr const scalar& thermal_conductivity(const StateType &state) const { (void)state; return _kappa; }

        template<typename StateType>
        constexpr const scalar& gamma(const StateType &state) const { (void)state; return _gamma; }

        template<typename StateType>
        constexpr const scalar& Rg(const StateType &state) const { (void)state; return _Rg; }

        template<typename StateType>
        constexpr const scalar& cp_hat(const StateType &state) const { (void)state; return _cp_hat; }

        template<typename StateType>
        constexpr const scalar& cv_hat(const StateType &state) const { (void)state; return _cv_hat; }

        template<typename StateType>
        constexpr scalar cp(const StateType &state) const { (void)state; return _cp_hat * _Rg; }

        template<typename StateType>
        constexpr scalar cv(const StateType &state) const { (void)state; return _cv_hat * _Rg; }


    protected:

        // independent (specified)
        const viscosity_law_type _mu_law;  // first viscosity (non-dimensional or not)
        const scalar _Rg;                   // gas constant (dimensional)
        const scalar _gamma;               // gas ratio
        const scalar _kappa;               // thermal conductivity (non-dimensional or not)
        const scalar _zeta;                // second viscosity (non-dimensional or not, normally = 0. by Stokes' hypothesis)

        // handy derived values
        const scalar _cv_hat;              // cv_hat = cv / Rg = 1. / (gamma - 1)
        const scalar _cp_hat;              // cp_hat = cv_hat + 1 = cp / Rg = gamma / (gamma - 1)


        // we always have to construct our thermo from a dimensional Freestream
        static void check_input_freestream(const Freestream &fs) noexcept(false)
        {
            if (fs.nondimensional) {
                std::runtime_error excp("naiveDG::Ideal_gas_thermo::Ideal_gas_thermo: input Freestream object MUST be dimensional.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
        }


    };


}


#endif
