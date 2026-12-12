#ifndef _NAIVEDG_REFERENCES_H_
#define _NAIVEDG_REFERENCES_H_
#pragma once


#include "env.h"


//
// Defines the References class, which gathers the quantities that
// we'll use to perform non-dimensionalization of variables and equations.
// It also defines the Freestream class, which provides the values we need to
// initialize a specified freestream.
//


namespace naiveDG
{
    struct References
    {
        //
        // Non-dimensionalization magnitudes:
        //
        // The non-dimensional version of a fluid dynamics problem can be obtained by taking L_ref, p_ref, T_ref,
        // as independent magnitudes (we additionally have to set reference gas properties Rg_ref and gamma_ref,
        // since the non-dimensionalization process makes use of the ideal & perfect gas formulas), from which
        // we can obtain reference variables
        //
        //      a_ref                  = sqrt(Rg_ref * T_ref),          (soundspeed)
        //      vel_ref                = a_ref,                         (velocity)
        //      t_ref                  = L_ref / vel_ref,               (time)
        //      rho_ref                = p_ref / vel_ref^2,             (density == (ideal gas state equation))
        //      mu_ref                 = rho_ref * vel_ref * L_ref,     (dynamic viscosity)
        //      kappa_ref              = mu_ref * Rg_ref,               (thermal conductivity)
        //      g_ref                  = vel_ref / t_ref,               (volumetric force)
        //      volumetric_heating_ref = vel_ref^2 / t_ref.             (volumetric heating)
        //
        // Which yields the following non-dimensional variables:
        //
        //      t_hat                  = t / t_ref,
        //      [x,y,z]_hat            = [x,y,z] / L_ref,
        //      [u,v,w]_hat            = [u,v,w] / vel_ref,
        //      rho_hat                = rho / rho_ref,
        //      p_hat                  = p / p_ref,
        //      T_hat                  = T / T_ref,
        //      a_hat                  = a / a_ref,
        //      E_hat                  = E / p_ref,
        //      cp_hat_ref             = cp_ref / Rg_ref = gamma_ref / (gamma_ref - 1),
        //      H_hat                  = H / p_ref = E_hat + p_hat,                        (enthalpy, H = E + p)
        //      g_hat_[x/y/z]          = g_[x/y/z] / g_ref,                                (volumetric force, [x,y,z]-component)
        //      volumetric_heating_hat = volumetric_heating / volumetric_heating_ref,      (volumetric heating)
        //      mu_hat                 = mu / mu_ref,                                      (dynamic viscosity)
        //      lambda_hat             = lambda / mu_ref,                                  (dynamic bulk viscosity)
        //      zeta_hat               = zeta / mu_ref,                                    (dynamic second viscosity, zeta = lambda + 2 * mu / 3)
        //      kappa_hat              = kappa / kappa_ref.                                (thermal conductivity)
        //
        // The motivation behind this non-dimensionalization is so that when we want to simulate a freestream
        // with specified Mach, Reynolds, Reynolds length (L_Reynolds), Prandtl, Froude, Froude length (L_Froude),
        // T = T_ref, and p = p_ref (and of course Rg = Rg_ref, gamma = gamma_ref) our initial conditions for the
        // non-dimensional variables will be
        //
        //      u_hat_INIT   = Mach * sqrt(gamma),
        //      rho_hat_INIT = 1.,
        //      p_hat_INIT   = 1.,
        //
        // the dimensional gravity value will be given by
        //
        //        g = Mach^2 * gamma * Rg * T_ref / Froude^2 / L_Froude,
        //
        // which with our non-dimensionalization is
        //
        //        g_hat = Mach^2 * gamma / Froude^2 * (L_ref / L_Froude),
        //
        // The flow's dimensional viscosity and thermal conductivity will be given by
        //
        //      mu_INIT    = Mach * sqrt(gamma * Rg * T_ref) * rho_ref * L_Reynolds / Reynolds,
        //      kappa_INIT = mu_INIT * gamma * Rg / (gamma - 1) / Prandtl,
        //
        // which with our non-dimensionalization become:
        //
        //        mu_hat_INIT    = mu_INIT / mu_ref = Mach * sqrt(gamma) / Reynolds * (L_Reynolds / L_ref),
        //        kappa_hat_INIT = kappa_INIT / kappa_ref = mu_hat_INIT / Prandtl * gamma / (gamma - 1).
        //
        // While thermal conductivity is normally taken as constant (kappa_hat = kappa_hat_INIT), viscosity can be
        // set to follow Sutherland's law:
        //
        //        mu = mu0 * (T / T0)^(3 / 2) * (T0 + S) / (T + S)       (standard dimensional formula)
        //
        // Where typically T0, mu0 and S are known values for atmospheric air. Nevertheless, to simulate the desired
        // freestream, we have to rescale the law so that at T = T_ref we have mu = mu_INIT (instead of the value that
        // true atmospheric air would have), so the values of Sutherland's law's constants that we'll have to use are:
        //
        //      mu0 = mu_INIT,
        //      T0  = T_ref,
        //      S   = indifferent, take the atmospheric air's value, for example (110.4 K)
        //
        // Which yield the following non-dimensional Sutherland law, the one we'll apply to the fluid being simulated:
        //
        //        mu_hat = mu_hat_INIT * (T_hat)^(3 / 2) * (1 + S_hat) / (T_hat + S_hat), with S_hat = S / T_ref.
        //
        // NOTE: other codes rescale Sutherland's law so that mu = mu_INIT at T = T0. We will not do that.
        //


        static constexpr scalar Rg_air = 287.058; // J / kg / K
        static constexpr scalar gamma_air = 1.4;


        References(scalar L_ref, scalar p_ref, scalar T_ref, scalar gamma_ref = gamma_air, scalar Rg_ref = Rg_air) :
            L{ L_ref },
            p{ p_ref },
            T{ T_ref },
            Rg{ Rg_ref },
            gamma{ gamma_ref },
            vel{ std::sqrt(Rg * T_ref) },
            t{ L / vel },
            rho{ p / vel / vel },
            mu{ vel * L * rho },
            nu{ mu / rho },
            kappa{ mu * Rg },
            g{ vel / t },
            volumetric_heating{ vel * vel / t },
            mu_artificial{ vel * L } {}


        // independent values
        const scalar L;
        const scalar p;
        const scalar T;
        const scalar Rg;
        const scalar gamma;

        // handy derived values
        const scalar vel;  // divides the velocity
        const scalar t;    // divides the time
        const scalar rho;  // divides the density

        // non-dimensionalization of input variables
        const scalar mu;                  // divides the (dynamic) viscosity
        const scalar nu;                  // divides the kinematic viscosity (mu / rho)
        const scalar kappa;               // divides the thermal conductivity
        const scalar g;                   // divides the volume force
        const scalar volumetric_heating;  // divides the volume heating
        const scalar mu_artificial;       // divides the mu_artificial parameter


    };


    class Freestream
    {
        //
        // Provides the values that characterize a specified freestream. A freestream is specified by a pressure, a temperature,
        // a Mach number, a Reynolds number, a Reynolds length, a Prandtl number, a Froude number and a Froude length
        // (and also by Rg and gamma). When we build a freestream by calling its ctor, we'll ALWAYS get dimensional values. To
        // obtain the non-dimensional ones, one should divide the object by a References object.
        //

    public:

        // the normal ctor, always gives a dimensional Freestream
        Freestream(const References &refs, scalar Mach_, scalar Reynolds_, scalar Reynolds_length_, scalar Prandtl_, scalar Froude_, scalar Froude_length_) :
            nondimensional{ false },
            Mach{ Mach_ },
            Reynolds{ Reynolds_ },
            Reynolds_length{ Reynolds_length_ },
            Prandtl{ Prandtl_ },
            Froude{ Froude_ },
            Froude_length{ Froude_length_ },
            pressure{ refs.p },
            temperature{ refs.T },
            density{ refs.rho },
            velocity{ Mach * std::sqrt(refs.gamma * temperature * refs.Rg) },
            gravity{ velocity * velocity / Froude / Froude / Froude_length },
            viscosity{ velocity * density * Reynolds_length / Reynolds },
            thermal_conductivity{ viscosity * refs.Rg * refs.gamma / (refs.gamma - 1.) / Prandtl } {}


        // extra ctor, when Reynolds and Froude lengths are equal to refs.L
        Freestream(const References &refs, scalar Mach, scalar Reynolds, scalar Prandtl, scalar Froude) :
            Freestream(refs, Mach, Reynolds, refs.L, Prandtl, Froude, refs.L) {}


        friend Freestream operator/(const Freestream &lhs, const References &refs)
        {
            // input is a dimensional freestream, output is a non-dimensional one
            return Freestream(true,
                lhs.Mach, lhs.Reynolds, lhs.Reynolds_length, lhs.Prandtl, lhs.Froude, lhs.Froude_length,
                lhs.pressure / refs.p,
                lhs.temperature / refs.T,
                1.,
                lhs.velocity / refs.vel,
                lhs.gravity / refs.g,
                lhs.viscosity / refs.mu,
                lhs.thermal_conductivity / refs.kappa);

        }

        friend Freestream operator*(const Freestream &lhs, const References &refs)
        {
            // input is a non-dimensional freestream, output is a dimensional one
            return Freestream(false,
                lhs.Mach, lhs.Reynolds, lhs.Reynolds_length, lhs.Prandtl, lhs.Froude, lhs.Froude_length,
                lhs.pressure * refs.p,
                lhs.temperature * refs.T,
                refs.Rg,
                lhs.velocity * refs.vel,
                lhs.gravity * refs.g,
                lhs.viscosity * refs.mu,
                lhs.thermal_conductivity * refs.kappa);

        }


        // calculation of gravity force magnitude from nondimensional numbers
        scalar gravity_magnitude(const References &refs) const
        {
            return (Mach * Mach * refs.gamma * refs.Rg * temperature / Froude / Froude / Froude_length) / (nondimensional ? refs.g : 1.0);
        }


        // independent values
        const bool nondimensional;
        const scalar Mach;
        const scalar Reynolds;
        const scalar Reynolds_length;
        const scalar Prandtl;
        const scalar Froude;
        const scalar Froude_length;

        // handy derived values
        const scalar pressure;
        const scalar temperature;
        const scalar density;
        const scalar velocity;
        const scalar gravity;
        const scalar viscosity;
        const scalar thermal_conductivity;


    private:

        // a private ctor to be called just by the friend dimensionalization operators (see above)
        Freestream(bool nondimensional,
                   scalar Mach_, scalar Reynolds_, scalar Reynolds_length_, scalar Prandtl_, scalar Froude_, scalar Froude_length_,
                   scalar pressure_, scalar temperature_, scalar Rg_,
                   scalar velocity_, scalar gravity_, scalar viscosity_, scalar thermal_conductivity_) :
            nondimensional{ nondimensional },
            Mach{ Mach_ },
            Reynolds{ Reynolds_ },
            Reynolds_length{ Reynolds_length_ },
            Prandtl{ Prandtl_ },
            Froude{ Froude_ },
            Froude_length{ Froude_length_ },
            pressure{ pressure_ },
            temperature{ temperature_ },
            density{ pressure_ / temperature_ / Rg_ },
            velocity{ velocity_ },
            gravity{ gravity_ },
            viscosity{ viscosity_ },
            thermal_conductivity{ thermal_conductivity_ } {}


    };


}


#endif
