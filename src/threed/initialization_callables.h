#ifndef _NAIVEDG_INITIALIZATION_CALLABLES_H_
#define _NAIVEDG_INITIALIZATION_CALLABLES_H_
#pragma once


#include "env.h"
#include "threed/states.h"


//
// Defines functors to evaluate initial conditions & constant source terms
// (specific_density_source, specific_force_source & specific_heat_source)
// for our equations, such that the RHS of the continuity equation will be
// equal to (rho * specific_density_source), the RHS of the momentum
// equations will be equal to (rho * specific_force_source), and the RHS of
// the energy equation will be equal to (rho * specific_heat_source).
//
// REMEMBER that initial conditions & source terms are ALWAYS specified as DIMENSIONAL.
// The code will non-dimensionalize them afterwards.
//


namespace naiveDG
{
    template<typename ReturnType>
    struct Initialization_callable
    {
        //
        // A class that represents something that we evaluate
        // across the space (x, y, z) when building meshes.
        // We'll use it to represent our initial conditions and
        // constant source terms.
        //

        virtual ReturnType operator()(scalar x, scalar y, scalar z) const = 0;

    };


    template<typename StateType>
    class Constant_initial_state : public Initialization_callable<StateType>
    {
        //
        // Initialization with a constant, prescribed state
        //

    public:

        Constant_initial_state(const StateType &q) : _q{ q } {}

        StateType operator()(scalar x, scalar y, scalar z) const override { (void)x; (void)y; (void)z; return _q; }


    private:

        const StateType _q;

    };


    template<typename SourceType>
    struct Zero_source : Initialization_callable<SourceType>
    {
        SourceType operator()(scalar x, scalar y, scalar z) const override { (void)x; (void)y; (void)z; return SourceType{ 0. }; }
    };


    namespace compressible_Navier_Stokes
    {
        class Vortex2d_initial_state : public Initialization_callable<State>
        {
            //
            // The 2-D Euler vortex with a given velocity,
            // pressure & temperature.
            //

        public:


            Vortex2d_initial_state(scalar p, scalar T, scalar vel,
                                   scalar gamma, scalar Rg,
                                   std::string plane = "xy",
                                   scalar dim1_0 = 0., scalar dim2_0 = 0., scalar theta_deg = 0.,
                                   scalar e = 10., scalar R = 2.5, scalar Dt = 0.,
                                   scalar velinf_factor = 0.5, scalar Tinf_factor = 1., scalar k = 1.) :
                _plane{ get_plane(plane) },
                _dim1_0{ dim1_0 }, _dim2_0{ dim2_0 },
                _inv_R2{ 1. / R / R }, _Dt{ Dt },
                _cp_hat{ gamma / (gamma - 1.) },
                _cv_hat{ _cp_hat - 1. },
                _velinf{ vel * velinf_factor },
                _pinf{ p * Tinf_factor },
                _rhoinf{ p / T / Rg },
                _k{ k },
                _Machinf{ _velinf / std::sqrt(gamma * T * Tinf_factor * Rg) },
                _velbar_dim1{ _velinf * std::cos(deg2rad(theta_deg)) },
                _velbar_dim2{ _velinf * std::sin(deg2rad(theta_deg)) },
                _vel_fac{ _velinf * e / (2. * pi) / R },
                _f_fac{ e * e * _Machinf * _Machinf / (8. * pi * pi) / _cv_hat } {}

            State operator()(scalar x, scalar y, scalar z) const override
            {
                scalar dim1{ 0. }, dim2{ 0. };
                switch (_plane) {
                case 0:
                    dim1 = x; dim2 = y; break;
                case 1:
                    dim1 = x; dim2 = z; break;
                case 2:
                    dim1 = y; dim2 = z; break;
                }

                const auto Ddim1 = dim1 - _dim1_0 - _velbar_dim1 * _Dt;
                const auto Ddim2 = dim2 - _dim2_0 - _velbar_dim2 * _Dt;

                const auto f = (_k - Ddim1 * Ddim1 - Ddim2 * Ddim2) * _inv_R2;
                const auto arg = (1. - _f_fac * std::exp(f));

                const auto vDdim2 = _vel_fac * Ddim2;
                const auto vDdim1 = _vel_fac * Ddim1;

                const auto fac = std::exp(0.5 * f);
                const auto vel_dim1 = _velbar_dim1 - vDdim2 * fac;
                const auto vel_dim2 = _velbar_dim2 + vDdim1 * fac;

                const auto p = _pinf * std::pow(arg, _cp_hat);
                const auto rho = _rhoinf * std::pow(arg, _cv_hat);
                const auto E = _cv_hat * p + 0.5 * rho * (vel_dim1 * vel_dim1 + vel_dim2 * vel_dim2);

                if (!std::isfinite(p)) {
                    std::runtime_error excp("naiveDG::compressible_Navier_Stokes::Vortex2d_initial_state::operator(): invalid initial condition.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

                scalar u{ 0. }, v{ 0. }, w{ 0. };
                switch (_plane) {
                case 0:
                    u = vel_dim1; v = vel_dim2; w = 0.; break;
                case 1:
                    u = vel_dim1; v = 0.; w = vel_dim2; break;
                case 2:
                    u = 0.; v = vel_dim1; w = vel_dim2; break;
                }

                return State{ rho, rho * u, rho * v, rho * w,  E };

            }


        private:

            const unsigned short _plane;
            const scalar _dim1_0;
            const scalar _dim2_0;
            const scalar _inv_R2;
            const scalar _Dt;
            const scalar _cp_hat;
            const scalar _cv_hat;
            const scalar _velinf;
            const scalar _pinf;
            const scalar _rhoinf;
            const scalar _k;
            const scalar _Machinf;
            const scalar _velbar_dim1;
            const scalar _velbar_dim2;
            const scalar _vel_fac;
            const scalar _f_fac;

            static unsigned short get_plane(const std::string &plane)
            {
                if (plane == "xy") {
                    return 0u;
                }
                else if (plane == "xz") {
                    return 1u;
                }
                else if (plane == "yz") {
                    return 2u;
                }
                else {
                    std::runtime_error excp("naiveDG::compressible_Navier_Stokes::Vortex2d_initial_state::get_plane: invalid input.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

            }


        };


        class Blowoff_initial_state : public Initialization_callable<State>
        {
            //
            // A gaussian pressure accumulation around a given point (isothermal, zero velocity).
            // The pressure at the center and the temperature (constant) are given by a References
            // object.
            //

        public:

            Blowoff_initial_state(scalar p0, scalar pressfactor, scalar T, scalar gamma, scalar Rg,
                                  scalar x0 = 0., scalar y0 = 0., scalar z0 = 0.,
                                  scalar sigma_x = 1., scalar sigma_y = 1., scalar sigma_z = 1.) :
                _p0{ p0 }, _pfac{ pressfactor },
                _T{ T }, _Rg{ Rg }, _cv_hat{ 1. / (gamma - 1.) },
                _x0{ x0 }, _y0{ y0 }, _z0{ z0 },
                _sigma_x{ sigma_x }, _sigma_y{ sigma_y }, _sigma_z{ sigma_z } {}

            State operator()(scalar x, scalar y, scalar z) const override
            {
                const auto cp = gaussian_distribution(x, y, z, _x0, _y0, _z0, _sigma_x, _sigma_y, _sigma_z);
                const auto p = (_pfac * cp + 1.) * _p0;
                const auto rho = p / _T / _Rg;

                const auto u = 0.;
                const auto v = 0.;
                const auto w = 0.;

                const auto E = _cv_hat * p + 0.5 * rho * (u * u + v * v + w * w);

                return State{ rho, rho * u, rho * v, rho * w, E };

            }


        private:

            const scalar _p0;
            const scalar _pfac;
            const scalar _T;
            const scalar _Rg;
            const scalar _cv_hat;
            const scalar _x0;
            const scalar _y0;
            const scalar _z0;
            const scalar _sigma_x;
            const scalar _sigma_y;
            const scalar _sigma_z;

            static scalar gaussian_distribution(scalar x, scalar y, scalar z,
                                                scalar mu_x, scalar mu_y, scalar mu_z,
                                                scalar sigma_x, scalar sigma_y, scalar sigma_z)
            {
                const auto dx = (x - mu_x) / sigma_x;
                const auto dy = (y - mu_y) / sigma_y;
                const auto dz = (z - mu_z) / sigma_z;
                return std::exp(-0.5 * (dx * dx + dy * dy + dz * dz));
            }


        };


    }


}


#endif
