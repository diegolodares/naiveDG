#ifndef _TR7_FLIGHT_MECHANICS_ISA_ATMOSPHERE_H_
#define _TR7_FLIGHT_MECHANICS_ISA_ATMOSPHERE_H_
#pragma once


#include <array>


#include "tr7math.h"


//
// Defines the ISA_atmosphere class, that implements the ISA atmosphere model.
//


#ifdef _MSC_VER
// Visual Studio 2015 does not have a complete support of constexpr (for example, when using <cmath> functions)
#define constexpr_ inline
#else
#define constexpr_ constexpr
#endif

#define future_constexpr_ inline


namespace tr7
{
    class ISA_atmosphere
    {
        //
        // ISA atmosphere model. Calculates atmospheric
        // values for input altitude & temperature_offset,
        // and stores the result.
        //
        // NOTE: all magnitudes are in SI units.
        //

    public:

        future_constexpr_ ISA_atmosphere(double geopotential_altitude = 0.,
                                         double temperature_offset = 0.)
        {
            evaluate(geopotential_altitude, temperature_offset);
        }


        // cannot be constexpr until c++20... (because of std::lower_bound)
        future_constexpr_ ISA_atmosphere& evaluate(double geopotential_altitude,
                                                   double temperature_offset = 0.);


        constexpr const auto& geopotential_altitude() const { return _geopotential_altitude; }
        constexpr const auto& temperature_offset() const { return _temperature_offset; }
        constexpr const auto& density() const { return _density; }
        constexpr const auto& pressure() const { return _pressure; }
        constexpr const auto& temperature() const { return _temperature; }
        constexpr const auto& soundspeed() const { return _soundspeed; }

        constexpr_ double kinematic_viscosity() const { return viscosity() / density(); }
        constexpr_ double viscosity() const { return Sutherland_law(temperature()); }


        // Earth constants
        static constexpr double Earth_equatorial_radius = 6378137.0; // m
        static constexpr double Earth_polar_radius = 63567523.0; // m
        static constexpr double Earth_mean_radius = (2. * Earth_equatorial_radius + Earth_polar_radius) / 3.; // m
        static constexpr double g0 = 9.80665; // m / s^2


        // air gas constants (perfect gas + Sutherland's viscosity law)
        static constexpr double Rg = 287.058; // J / kg / K
        static constexpr double gamma = 1.4;
        static constexpr double S_S = 110.4; // K
        static constexpr double mu0_S = 1.716e-5; // kg / m / s
        static constexpr double T_S = 273.15; // K
#ifndef _MSC_VER
        static constexpr double C1_S = mu0_S * (T_S + S_S) / T_S / std::sqrt(T_S); // kg / m / s / K^(1 / 2)
#else
        static constexpr double C1_S = 1.457932654517625e-06; // kg / m / s / K^(1 / 2)
#endif


        // air properties at sea level (SL) and 0 temperature offset
        static constexpr double density_SL0 = 1.225; // kg / m^3
        static constexpr double temperature_SL0 = 288.15; // K
        static constexpr double pressure_SL0 = 101325.0; // Pa
#ifndef _MSC_VER
        static constexpr double soundspeed_SL0 = soundspeed(temperature_SL0); // m / s
        static constexpr double kinematic_viscosity_SL0 = Sutherland_law(temperature_SL0) / density_SL0; // m^2 / s
#else
        static constexpr double soundspeed_SL0 = 3.409436779000308e+02; // m / s
        static constexpr double kinematic_viscosity_SL0 = 1.460651123293937e-05; // m^2 / s
#endif


        // geometric altitude to geopotential (gravity-adjusted) altitude
        static constexpr double geopotential_altitude(double geometric_altitude)
        {
            return geometric_altitude * Earth_mean_radius / (geometric_altitude + Earth_mean_radius);
        }


        // air-perfect-gas law
        static constexpr double density(double pressure, double temperature)
        {
            return pressure / temperature / Rg;
        }


        // soundspeed formula for the air-perfect-gas
        static constexpr_ double soundspeed(double temperature)
        {
            constexpr auto Rg_gamma = Rg * gamma;
            return std::sqrt(Rg_gamma * temperature);
        }


        // Sutherland's viscosity law for air
        static constexpr_ double Sutherland_law(double temperature)
        {
            return C1_S * temperature * std::sqrt(temperature) / (temperature + S_S);
        }


    private:

        double _geopotential_altitude;
        double _temperature_offset;
        double _density;
        double _pressure;
        double _temperature;
        double _soundspeed;


    };


    //
    // ISA_atmosphere impl
    //

    future_constexpr_ ISA_atmosphere& ISA_atmosphere::evaluate(double geopotential_altitude,
                                                               double temperature_offset)
    {
        //
        // Evaluates the ISA atmosphere model.
        //

        _geopotential_altitude = geopotential_altitude;
        _temperature_offset = temperature_offset;


        // atmosphere constants
        constexpr auto num_atmospheric_layers = 8u;
        using array_type = std::array<double, num_atmospheric_layers>;

        // Lapse rates [K / m]
        static constexpr auto K = array_type{ -0.0065, // Troposphere
                                              0.,      // Tropopause
                                              0.001,   // Stratosphere1
                                              0.0028,  // Stratosphere2
                                              0.,      // Stratopause
                                              -0.0028, // Mesosphere1
                                              -0.002,  // Mesosphere2
                                              0. };    // Mesopause

        // Base temperatures [K]
        static constexpr auto T = array_type{ temperature_SL0,   // Troposphere
                                              216.65,            // Tropopause
                                              216.65,            // Stratosphere1
                                              228.65,            // Stratosphere2
                                              270.65,            // Stratopause
                                              270.65,            // Mesosphere1
                                              214.65,            // Mesosphere2
                                              186.94590831019 }; // Mesopause

        // Base geopotential altitudes [m]
        static constexpr auto H = array_type{ 0.,                 // Troposphere
                                              11000.,             // Tropopause
                                              20000.,             // Stratosphere1
                                              32000.,             // Stratosphere2
                                              47000.,             // Stratopause
                                              51000.,             // Mesosphere1
                                              71000.,             // Mesosphere2
                                              84852.0458449057 }; // Mesopause

        // Base pressures [Pa]
        static constexpr auto  P = array_type{ pressure_SL0,        // Troposphere
                                               22632.0400950078,    // Tropopause
                                               5474.87742428105,    // Stratosphere1
                                               868.015776620216,    // Stratosphere2
                                               110.90577336731,     // Stratopause
                                               66.9385281211797,    // Mesosphere1
                                               3.9563921603966,     // Mesosphere2
                                               0.373377173762337 }; // Mesopause


        // find the layer we're in
        const auto layer = std::distance(H.cbegin(), std::lower_bound(std::next(H.cbegin()), H.cend(), _geopotential_altitude)) - 1u;

        constexpr auto g0_div_Rg = g0 / Rg;

        if (!eq_fp(K[layer], 0., 1e3)) {
            // linear temperature layer
            const auto theta = 1. + K[layer] * (_geopotential_altitude - H[layer]) / T[layer];
            _temperature = theta * T[layer] + _temperature_offset;
            _pressure = P[layer] * std::pow(theta, -g0_div_Rg / K[layer]);
        }
        else {
            // constant temperature layer
            _temperature = T[layer] + _temperature_offset;
            _pressure = P[layer] * std::exp(-g0_div_Rg * (_geopotential_altitude - H[layer]) / T[layer]);
        }

        _density = density(_pressure, _temperature);
        _soundspeed = soundspeed(_temperature);


        return *this;

    }


}


// macro cleanup
#undef constexpr_


#endif