#ifndef _TR7_FLIGHT_MECHANICS_ANEMOMETRY_H_
#define _TR7_FLIGHT_MECHANICS_ANEMOMETRY_H_
#pragma once


#include <iostream>


#include "tr7/tr7numeric.h"
#include "tr7/flight_mechanics/isa_atmosphere.h"


//
// Defines useful functions to calculate and convert between the typical flight velocities.
// They will never throw, nor return errors, they'll just print warnings to std::cerr in
// case of failure.
//


namespace tr7
{
    inline double cas(double Mach, double pressure,
                      double density_SL = ISA_atmosphere::density_SL0,
                      double pressure_SL = ISA_atmosphere::pressure_SL0,
                      double gamma = ISA_atmosphere::gamma)
    {
        //
        // Returns the calibrates airspeed (CAS) given the true Mach number (formed with 
        // the true airspeed TAS) and the atmospheric pressure. User can optionally input 
        // the sea level air density, pressure and heat capacity ratio. All in SI units.
        //
        // Algorithm:
        //
        //  * The CAS is the speed that the Pitot tube measures. A Pitot tube obtains a 
        //    speed from the dynamic_pressure == impact_pressure = (stagnation_pressure - static_pressure).
        //
        //  * Isentropic flow (with Rankine-Hugoniot for normal shockwaves in supersonic regime) 
        //    formulas yield
        //
        //         impact_pressure = F(Mach, pressure),
        //
        //    and the CAS, by definition, can be obtained solving
        //
        //         impact_pressure = F(CAS / soundspeed_SL, pressure_SL).
        //

        const auto gm1 = gamma - 1.;
        const auto gp1 = gamma + 1.;
        const auto soundspeed2_SL = gamma * pressure_SL / density_SL;
        const auto Mach2 = Mach * Mach;
        
        // subsonic impact pressure evaluated at SL and Mach = 1.
        const auto qlimit_SL = pressure_SL * (std::pow(1. + 0.5 * gm1, gamma / gm1) - 1.);

        // evaluate impact pressure
        double impact_pressure;
        if (Mach <= 1.0) {
            impact_pressure = pressure * (std::pow(1. + 0.5 * gm1 * Mach2, gamma / gm1) - 1.);
        }
        else {
            const auto p_quot_rankine = 1. + 2. * gamma / gp1 * (Mach2 - 1.); // p_postshockwave / p_flight
            const auto p_quot_isentropic = std::pow(gp1 * gp1 * Mach2 / (4. * gamma * Mach2 - 2. * gm1), gamma / gm1); // p_stagnation / p_postshockwave

            impact_pressure = pressure * (p_quot_isentropic * p_quot_rankine - 1.);

        }

        // evaluate CAS
        if (impact_pressure <= qlimit_SL) {
            return std::sqrt(2. * soundspeed2_SL / gm1 * (std::pow(impact_pressure / pressure_SL + 1., gm1 / gamma) - 1.));
        }
        else {
            // the following equation must be solved:
            // k * d = y / (1 - b / y)^n
            // y = calibrated_Mach^2 = (cas / soundspeed_SL)^2
            // d = impact_pressure / pressure_SL + 1
            // k, b, n = f(gamma)

            const auto k = 1. / std::pow(0.5 * gp1, gamma / gm1) / std::pow(0.5 * gp1 / gamma, 1 / gm1); // 1. / (1.2^3.5 * (6 / 7)^2.5)
            const auto b = 0.5 * gm1 / gamma;
            const auto n = 1. / gm1;
            
            const auto kd = k * (impact_pressure / pressure_SL + 1.);
            const auto kdnb = kd * n * b;

            constexpr auto max_evals = 30;
            constexpr auto tol = 1e-8;
            constexpr auto calibrated_Mach_seed = 1.0;
            constexpr auto seed = calibrated_Mach_seed * calibrated_Mach_seed;

            const auto F = [=](double y)
            {
                return kd * std::pow(1 - b / y, n) - y;
            };

            // Newton method
            const auto dF_dy = [=](double y)
            {
                return kdnb * std::pow(1. - b / y, n - 1.) / y / y - 1.;
            };
#ifdef _MSC_VER
            double y;
            int exitflag;
            std::tie(y, std::ignore, exitflag)
#else
            const auto [y, __ignore, exitflag]
#endif
                = Newton_method(F, dF_dy, seed, 1.,
                                max_evals,
                                tol,
                                tol);


//            // fixed-point iteration
//#ifdef _MSC_VER
//            double y;
//            int exitflag;
//            std::tie(y, exitflag)
//#else
//            const auto [y, exitflag]
//#endif
//                = fixed_point_iteration(F, seed,
//                                        max_evals,
//                                        tol);


            if (exitflag != numeric_success) {
                std::cerr << "tr7::cas: warning, the root finding algorithm failed." << std::endl;

                // regression (I found it in the EFA code...)
                y = 0.41726 + 0.7767 * (d - 1.) - 0.0989 / (d - 1.);
            }

            return std::sqrt(soundspeed2_SL * y);

        }

    }


    inline double density_sigma(double geopotential_altitude, double temperature_offset = 0.)
    {
        //
        // Returns the quotient (density / density_SL), given the geopotential altitude and an optional
        // temperature offset. All in SI units.
        //

        const auto no_offset = eq_fp(temperature_offset, 0.);
        if (eq_fp(geopotential_altitude, 0.) && no_offset) {
            return 1.;
        }
        else if (no_offset) {
            const auto isa = ISA_atmosphere(geopotential_altitude);
            return isa.density() / ISA_atmosphere::density_SL0;
        }
        else {
            const auto isa = ISA_atmosphere(geopotential_altitude, temperature_offset);
            const auto isa_SL = ISA_atmosphere(0., temperature_offset);
            return isa.density() / isa_SL.density();
        }

    }


    inline double eas2tas(double eas, double geopotential_altitude, double temperature_offset = 0.)
    {
        //
        // TAS (true airspeed) from EAS (equivalent airspeed) and geopotential altitude, 
        // with optional temperature offset. All in SI units.
        //

        return eas / std::sqrt(density_sigma(geopotential_altitude, temperature_offset));
    }


    inline double tas2eas(double tas, double geopotential_altitude, double temperature_offset = 0.)
    {
        //
        // EAS (equivalent airspeed) from TAS (true airspeed) and geopotential altitude, 
        // with optional temperature offset. All in SI units.
        //

        return tas * std::sqrt(density_sigma(geopotential_altitude, temperature_offset));
    }


    inline double tas2cas(double tas, double geopotential_altitude, double temperature_offset = 0.)
    {
        //
        // CAS (calibrated airspeed) from TAS (true airspeed) and geopotential altitude, 
        // with optional temperature offset. All in SI units.
        //

        const auto no_offset = eq_fp(temperature_offset, 0.);
        
        if (no_offset) {
            const auto isa = ISA_atmosphere(geopotential_altitude);
            return cas(tas / isa.soundspeed(), isa.pressure());

        }
        else {
            const auto isa = ISA_atmosphere(geopotential_altitude, temperature_offset);
            const auto isa_SL = ISA_atmosphere(0., temperature_offset);
            return cas(tas / isa.soundspeed(), isa.pressure(), isa_SL.density(), isa_SL.pressure());

        }

    }


    inline double eas2cas(double eas, double geopotential_altitude, double temperature_offset = 0.)
    {
        //
        // CAS (calibrated airspeed) from EAS (equivalent airspeed) and geopotential altitude, 
        // with optional temperature offset. All in SI units.
        //

        const auto no_offset = eq_fp(temperature_offset, 0.);

        if (no_offset) {
            const auto isa = ISA_atmosphere(geopotential_altitude);
            return cas(eas / std::sqrt(isa.density() / ISA_atmosphere::density_SL0) / isa.soundspeed(), isa.pressure());

        }
        else {
            const auto isa = ISA_atmosphere(geopotential_altitude, temperature_offset);
            const auto isa_SL = ISA_atmosphere(0., temperature_offset);
            return cas(eas / std::sqrt(isa.density() / isa_SL.density()) / isa.soundspeed(), isa.pressure(), 
                       isa_SL.density(), isa_SL.pressure());

        }
    }


    inline double cas2tas(double cas, double geopotential_altitude, double temperature_offset = 0.)
    {
        //
        // TAS (true airspeed) from CAS (calibrated airspeed) and geopotential altitude, 
        // with optional temperature offset. All in SI units.
        //

        constexpr auto max_evals = 30;
        constexpr auto tol = 1e-8;
        const auto seed = eas2tas(cas, geopotential_altitude, temperature_offset);

        const auto F = [=](double tas) { return tas2cas(tas, geopotential_altitude, temperature_offset) - cas; };

#ifdef _MSC_VER
        double tas;
        int exitflag;
        std::tie(tas, std::ignore, exitflag)
#else
        const auto [tas, __ignore, exitflag]
#endif
            = fzero(F, seed,
                    max_evals,
                    tol,
                    tol);

        if (exitflag != numeric_success) {
            std::cerr << "tr7::cas2tas: warning, the root finding algorithm failed." << std::endl;
            return seed;
        }

        return tas;

    }


    inline double cas2eas(double cas, double geopotential_altitude, double temperature_offset = 0.)
    {
        //
        // EAS (equivalent airspeed) from CAS (calibrated airspeed) and geopotential altitude,
        // with optional temperature offset. All in SI units.
        //

        constexpr auto max_evals = 30;
        constexpr auto tol = 1e-8;
        const auto seed = cas;

        const auto F = [=](double eas) { return eas2cas(eas, geopotential_altitude, temperature_offset) - cas; };

#ifdef _MSC_VER
        double eas;
        int exitflag;
        std::tie(eas, std::ignore, exitflag)
#else
        const auto [eas, __ignore, exitflag]
#endif
            = fzero(F, seed,
                    max_evals,
                    tol,
                    tol);

        if (exitflag != numeric_success) {
            std::cerr << "tr7::cas2eas: warning, the root finding algorithm failed." << std::endl;
            return seed;
        }

        return eas;

    }


}


#endif