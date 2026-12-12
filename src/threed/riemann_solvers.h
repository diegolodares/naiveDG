#ifndef _NAIVEDG_RIEMANN_SOLVERS_H_
#define _NAIVEDG_RIEMANN_SOLVERS_H_
#pragma once


#include "threed/thermo.h"
#include "threed/fluxes.h"


//
// Defines our Riemann solvers, whose mission is to calculate the numerical fluxes at the faces
// between elements.
//


namespace naiveDG
{
    //
    // Riemann solvers for the compressible NS equations. They employ advection flux
    // averaging functions, which are similar to the splitform advection fluxes.
    //

    enum_class Riemann_formula
    {
        // labels our choice of Riemman solver
        exact = 0u,
        standard_Roe,
        low_dissipation_Roe,
        matrix_dissipation,
        viscous_Navier_Stokes,
        central,
        Lax_Friedrichs,
        Roe_Pike,
        Roe,
        Rusanov,

    };


    namespace compressible_Navier_Stokes
    {
        template<Riemann_formula chosen_Riemann_formula_ = Riemann_formula::standard_Roe,
                 gradient_method chosen_gradient_method_ = gradient_method::BR1,
                 splitform_method chosen_averaging_formula_ = splitform_method::Pirozzoli,
                 bool nondimensional = true,
                 typename ThermoType = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>>
        class Riemann_solver
        {
            //
            // Implements the Riemann solvers that calculate the numerical Euler advection flux.
            // Assumes an ideal gas. The "splitform_method" parameter is used to choose an averaging function,
            // (we use this same enum because state averaging functions use the same formulas as the split-form
            // volumetric advection_flux_sharp).
            //

        public:

            using thermo_type = ThermoType;
            using contraflux_star_type = Vector5d; // flux * n --> Matrix5x3 * Vector3d = Vector5d (this is always the same, since this is a Riemann solver class
                                                   // for the 5 basic compressible Navier Stokes equations, which will return a Vector5d flux, which may or may not
                                                   // be augmented afterwards by other Riemann solvers).

            static constexpr Riemann_formula chosen_Riemann_formula = chosen_Riemann_formula_;
            static constexpr gradient_method chosen_gradient_method = chosen_gradient_method_;
            static constexpr splitform_method chosen_averaging_formula = chosen_averaging_formula_;


            // the implemented Riemann solvers are only valid for ideal gases; and if the Riemann solver is nondimensional, the thermo should also be it.
            static_assert(std::is_same<thermo_type, Ideal_gas_thermo<typename thermo_type::viscosity_law_type, nondimensional>>::value ||
                          std::is_base_of<Ideal_gas_thermo<typename thermo_type::viscosity_law_type, nondimensional>, thermo_type>::value,
                "naiveDG::Riemann_solver (compressible Navier-Stokes): the implemented Riemann solvers are only valid for ideal gases. Additionally, thermo_type::nondimensional "
                "must be coherent with the one chosen for the Riemann solver");


#ifndef VIB
        protected:
#else
        public:
#endif

            Riemann_solver(const thermo_type &thermo, scalar lambda_stab_factor = 1.) :
                _thermo{ thermo }, _lambda_stab_factor{ lambda_stab_factor } {}

            // data members
            const thermo_type &_thermo;
            const scalar _lambda_stab_factor; // lambda stabilization factor (1. .by default --> full upwind stabilization)


            //
            // helper functions
            //

            template<typename F>
            static constexpr F mean_flux(const F &f_m, const F &f_p)
            {
                return 0.5 * (f_m + f_p);
            }

            template<typename StateType,
                     gradient_method GM = chosen_gradient_method,
                     typename std::enable_if_t<GM == gradient_method::BR1>* = nullptr>
            static constexpr StateType state_star(const StateType &q_m, const StateType &q_p)
            {
                // state_star (q*) formula for the BR1 gradient method: just the mean flux
                return mean_flux(q_m, q_p);
            }

            template<typename StateType,
                     gradient_method GM = chosen_gradient_method,
                     typename std::enable_if_t<GM == gradient_method::IP ||
                                               GM == gradient_method::BR2>* = nullptr>
            static constexpr StateType state_star(const StateType &q_m, const StateType &q_p)
            {
                // ~state_star~ formula for the IP & BR2 gradient methods = -0.5 * state_jump, where
                // state_jump = (q_m - q_p). Strictly speaking, this is not the true "state_star", it
                // is in reality equal to (q* - q_minus), where q* is the classic mean state (what we
                // would normally call "state_star"). Nevertheless, we'll call this quantity "state_star"
                // to emphasize the similarity between the BR1/IP/BR2 gradient formulations (both involve
                // a state face integral + a state volume integral, the first method uses the pure weak
                //formula as is, and the two others use the strong formula, integrating by parts twice).
                return 0.5 * (q_p - q_m);
            }


            template<typename StateType>
            static
#ifndef __INTEL_COMPILER
                constexpr
#endif
            StateType state2localframe(StateType q, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2)
            {
                //
                // Returns a state in the face's local frame (normal, tan1, tan2).
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::state2localframe: input state type is not a valid state representation, in a fluid dynamics context.");


                const auto rhou = q.rhou();
                const auto rhov = q.rhov();
                const auto rhow = q.rhow();

                q.rhou() = rhou * n.x() + rhov * n.y() + rhow * n.z();
                q.rhov() = rhou * tan1.x() + rhov * tan1.y() + rhow * tan1.z();
                q.rhow() = rhou * tan2.x() + rhov * tan2.y() + rhow * tan2.z();

                return q;

            }


            static
#ifndef __INTEL_COMPILER
                constexpr
#endif
            contraflux_star_type cflux2globalframe(const contraflux_star_type &Fstar, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2)
            {
                //
                // Returns a contravariant flux rotated from the face's local frame (normal, tan1, tan2) to the global cartesian frame.
                //

                return contraflux_star_type{ Fstar[0],
                                             Fstar[1] * n.x() + Fstar[2] * tan1.x() + Fstar[3] * tan2.x(),
                                             Fstar[1] * n.y() + Fstar[2] * tan1.y() + Fstar[3] * tan2.y(),
                                             Fstar[1] * n.z() + Fstar[2] * tan1.z() + Fstar[3] * tan2.z(),
                                             Fstar[4] };
            }


            //
            // Helper structs to gather handy variables
            //

            struct Primitive_variables
            {
                // [inv_rho, u, v, w, p, a^2]
                template<typename StateType>
                constexpr Primitive_variables(const StateType &q, const thermo_type &thermo) :
                    invrho{ 1. / q.rho() },
                    u{ q.rhou() * invrho },
                    v{ q.rhov() * invrho },
                    w{ q.rhow() * invrho },
                    p{ thermo.pressure(q) },
                    a2{ square(thermo.soundspeed(q)) }
                {
                    static_assert(is_valid_state_representation<StateType>::value,
                        "naiveDG::Riemann_solver (compressible Navier-Stokes)::Primitive_variables: input state type is not a valid state representation, in a fluid dynamics context.");

                 }

                const scalar invrho;
                const scalar u;
                const scalar v;
                const scalar w;
                const scalar p;
                const scalar a2;


            private:

                static constexpr scalar square(scalar a) { return a * a; }

            };


            struct Roe_variables
            {
                // [rho_tilde, u_tilde, v_tilde, w,_tilde, h_tilde, a_tilde]
                template<typename StateType>
                constexpr_ Roe_variables(const StateType &q_m, const Primitive_variables &w_m,
                                         const StateType &q_p, const Primitive_variables &w_p,
                                         const thermo_type &thermo)
                {
                    static_assert(is_valid_state_representation<StateType>::value,
                        "naiveDG::Riemann_solver (compressible Navier-Stokes)::Roe_variables: input state type is not a valid state representation, in a fluid dynamics context.");


                    const auto sqrtrho_m = std::sqrt(q_m.rho());
                    const auto sqrtrho_p = std::sqrt(q_p.rho());

                    const auto h_m = thermo.enthalpy(q_m.E(), w_m.p) * w_m.invrho;
                    const auto h_p = thermo.enthalpy(q_p.E(), w_p.p) * w_p.invrho;

                    const auto invrho = 1. / (sqrtrho_m + sqrtrho_p);
                    rho_tilde = sqrtrho_m * sqrtrho_p;
                    u_tilde = (sqrtrho_m * w_m.u + sqrtrho_p * w_p.u) * invrho;
                    v_tilde = (sqrtrho_m * w_m.v + sqrtrho_p * w_p.v) * invrho;
                    w_tilde = (sqrtrho_m * w_m.w + sqrtrho_p * w_p.w) * invrho;
                    h_tilde = (sqrtrho_m * h_m + sqrtrho_p * h_p) * invrho;
                    a_tilde = thermo.soundspeed(h_tilde, u_tilde, v_tilde, w_tilde);

                }

                scalar rho_tilde;
                scalar u_tilde;
                scalar v_tilde;
                scalar w_tilde;
                scalar h_tilde;
                scalar a_tilde;

            };


            //
            // Riemann solvers impl
            //

            template<typename StateType,
                     Riemann_formula RS = chosen_Riemann_formula,
                     typename std::enable_if_t<RS == Riemann_formula::exact>* = nullptr>
            contraflux_star_type advection_flux_star(const StateType &q_m, const StateType &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {

                //
                // Exact Riemann solver for the advection flux (+ ideal gas), "_m" means "minus", "_p" means "plus"
                // Returns the "minus" contravariant flux (the normal "n" points from minus to plus), unscaled (we still have to multiply it by abs(Ja)).
                //
                // n is the face normal vector; tan1 and tan2, its tangent vectors.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::advection_flux_star: input state type is not a valid state representation, in a fluid dynamics context.");


                // rotate states to the local face frame
                const auto qn_m = state2localframe(q_m, n, tan1, tan2);
                const auto qn_p = state2localframe(q_p, n, tan1, tan2);

                // gather variables
                const auto invrho_m = 1. / qn_m.rho();
                const auto un_m = qn_m.rhou() * invrho_m;
                const auto vn_m = qn_m.rhov() * invrho_m;
                const auto wn_m = qn_m.rhow() * invrho_m;

                const auto invrho_p = 1. / qn_p.rho();
                const auto un_p = qn_p.rhou() * invrho_p;
                const auto vn_p = qn_p.rhov() * invrho_p;
                const auto wn_p = qn_p.rhow() * invrho_p;

                const auto p_m = _thermo.pressure(qn_m);
                const auto a_m = _thermo.soundspeed(qn_m);

                const auto p_p = _thermo.pressure(qn_p);
                const auto a_p = _thermo.soundspeed(qn_p);


                //
                // From now on, ideal gas
                //

                const auto gamma = _thermo.gamma(qn_m);
                const auto cp_hat = _thermo.cp_hat(qn_m);
                const auto cv_hat = _thermo.cv_hat(qn_m);

                // compute p-star region
                scalar pstar = 0.;
                scalar ustar = 0.;
                {
                    constexpr auto tol = 1e-6;
                    constexpr auto max_iters = 50;

                    // pstar seed, "two-rarefaction approximation"
                    const auto du = un_p - un_m;

                    pstar = std::pow((a_m + a_p - 0.5 / cv_hat * du) /
                        (a_m / std::pow(p_m, 0.5 / cp_hat) + a_p / std::pow(p_p, 0.5 / cp_hat)),
                        2. * cp_hat);

                    // Newton method
                    static const auto exact_Riemann_cost = [](scalar pstar, scalar p, scalar rho, scalar a, scalar gamma, scalar cv_hat, scalar cp_hat) -> std::tuple<scalar, scalar>
                    {
                        const auto dp = pstar - p;
                        const auto gp1 = gamma + 1.;
                        scalar F, dF;
                        if (dp > 0.) {
                            const auto A = 2. / (rho * gp1);
                            const auto B = p / cv_hat / gp1 + pstar;
                            const auto s = std::sqrt(A / B);
                            F = dp * s;
                            dF = (1. - 0.5 * dp / B) * s;
                        }
                        else if (std::abs(dp) < eps) {
                            F = 0.;
                            dF = 1. / (rho * a);
                        }
                        else {
                            const auto pfrac = pstar / p;
                            F = 2. * cv_hat * a * (std::pow(pfrac, 0.5 / cp_hat) - 1.);
                            dF = 1. / (rho * a) * std::pow(pfrac, -0.5 * gp1 / gamma);
                        }
                        return std::make_tuple(F, dF);
                    };

                    auto iter = 0;
                    while (iter < max_iters) {
#ifdef _MSC_VER
                        scalar F_m, dF_m;
                        std::tie(F_m, dF_m)
#else
                        auto [F_m, dF_m]
#endif
                            = exact_Riemann_cost(pstar, p_m, qn_m.rho(), a_m, gamma, cv_hat, cp_hat);

#ifdef _MSC_VER
                        scalar F_p, dF_p;
                        std::tie(F_p, dF_p)
#else
                        auto [F_p, dF_p]
#endif
                            = exact_Riemann_cost(pstar, p_p, qn_p.rho(), a_p, gamma, cv_hat, cp_hat);

                        const auto F = F_m + F_p + du;
                        const auto dF = dF_m + dF_p;

                        // Newton step
                        const auto pold = pstar;
                        const auto dpstar = -F / (dF + std::copysign(eps, dF));
                        pstar += dpstar;

                        // convergence test
                        const auto res = 0.5 * std::abs(dpstar) / (eps + std::abs(pstar + pold));
                        if (res <= tol) {
                            // converged, compute ustar with pstar
                            std::tie(F_m, std::ignore) = exact_Riemann_cost(pstar, p_m, qn_m.rho(), a_m, gamma, cv_hat, cp_hat);;
                            std::tie(F_p, std::ignore) = exact_Riemann_cost(pstar, p_p, qn_p.rho(), a_p, gamma, cv_hat, cp_hat);
                            ustar = 0.5 * (F_p - F_m + un_p + un_m);
                            break;
                        }

                        ++iter;

                    }

                }

                // with ustar, pstar, check which region the solution belongs to,
                // and compute the numerical flux
                const auto pstar_div_p = pstar / p_p;
                const auto pstar_div_m = pstar / p_m;

                contraflux_star_type Fstar;
                if (ustar > 0.) {
                    if (pstar <= p_m) {
                        if (un_m >= a_m) {
                            Fstar[0] = qn_m.rhou();
                            Fstar[1] = qn_m.rhou() * un_m + p_m;
                            Fstar[2] = qn_m.rhov() * un_m;
                            Fstar[3] = qn_m.rhow() * un_m;
                            Fstar[4] = un_m * (cp_hat * p_m + 0.5 * (qn_m.rhou() * un_m + qn_m.rhov() * vn_m + qn_m.rhow() * wn_m));

                        }
                        else if (ustar < a_m * std::pow(pstar_div_m, 0.5 / cp_hat)) {
                            const auto rhostar = qn_m.rho() * std::pow(pstar_div_m, 1. / gamma);

                            Fstar[0] = rhostar * ustar;
                            Fstar[1] = Fstar[0] * ustar + pstar;
                            Fstar[2] = Fstar[0] * vn_m;
                            Fstar[3] = Fstar[0] * wn_m;
                            Fstar[4] = ustar * (cp_hat * pstar + 0.5 * rhostar * (ustar * ustar + vn_m * vn_m + wn_m * wn_m));

                        }
                        else {
                            const auto uFan = 2. * a_m / (gamma + 1.) + (gamma - 1.) / (gamma + 1.) * un_m;
                            const auto rhostar = qn_m.rho() * std::pow(uFan / a_m, 2. * cv_hat);
                            const auto pFan = p_m * std::pow(rhostar / qn_m.rho(), gamma);

                            Fstar[0] = rhostar * uFan;
                            Fstar[1] = Fstar[0] * uFan + pFan;
                            Fstar[2] = Fstar[0] * vn_m;
                            Fstar[3] = Fstar[0] * wn_m;
                            Fstar[4] = uFan * (cp_hat * pFan + 0.5 * rhostar * (uFan * uFan + vn_m * vn_m + wn_m * wn_m));

                        }

                    }
                    else if (un_m >= a_m * std::sqrt((gamma + 1.) / (2. * gamma) * pstar_div_m + 0.5 / cp_hat)) {
                        Fstar[0] = qn_m.rhou();
                        Fstar[1] = qn_m.rhou() * un_m + p_m;
                        Fstar[2] = qn_m.rhov() * un_m;
                        Fstar[3] = qn_m.rhow() * un_m;
                        Fstar[4] = un_m * (cp_hat * p_m + 0.5 * (qn_m.rhou() * un_m + qn_m.rhov() * vn_m + qn_m.rhow() * wn_m));

                    }
                    else {
                        const auto rhostar =
                            qn_m.rho() * (pstar_div_m
                                + (gamma - 1.) / (gamma + 1.)) / (pstar_div_m * (gamma - 1.) / (gamma + 1.) + 1.);

                        Fstar[0] = rhostar * ustar;
                        Fstar[1] = Fstar[0] * ustar + pstar;
                        Fstar[2] = Fstar[0] * vn_m;
                        Fstar[3] = Fstar[0] * wn_m;
                        Fstar[4] = ustar * (cp_hat * pstar + 0.5 * rhostar * (ustar * ustar + vn_m * vn_m + wn_m * wn_m));

                    }

                }
                else if (pstar <= p_p) {
                    if (un_p + a_p <= 0.) {
                        Fstar[0] = qn_p.rhou();
                        Fstar[1] = qn_p.rhou() * un_p + p_p;
                        Fstar[2] = qn_p.rhov() * un_p;
                        Fstar[3] = qn_p.rhow() * un_p;
                        Fstar[4] = un_p * (cp_hat * p_p + 0.5 * (qn_p.rhou() * un_p + qn_p.rhov() * vn_p + qn_p.rhow() * wn_p));

                    }
                    else if (ustar + a_p * std::pow(pstar_div_p, 0.5 / cp_hat) >= 0.) {
                        const auto rhostar = qn_p.rho() * std::pow(pstar_div_p, 1. / gamma);

                        Fstar[0] = rhostar * ustar;
                        Fstar[1] = Fstar[0] * ustar + pstar;
                        Fstar[2] = Fstar[0] * vn_p;
                        Fstar[3] = Fstar[0] * wn_p;
                        Fstar[4] = ustar * (cp_hat * pstar + 0.5 * rhostar * (ustar * ustar + vn_p * vn_p + wn_p * wn_p));

                    }
                    else {
                        const auto uFan = -2. * a_p / (gamma + 1.) + (gamma - 1.) / (gamma + 1.) * un_p;
                        const auto rhostar = qn_p.rho() * std::pow(-uFan / a_p, 2. * cv_hat);
                        const auto pFan = p_p * std::pow(rhostar / qn_p.rho(), gamma);

                        Fstar[0] = rhostar * uFan;
                        Fstar[1] = Fstar[0] * uFan + pFan;
                        Fstar[2] = Fstar[0] * vn_p;
                        Fstar[3] = Fstar[0] * wn_p;
                        Fstar[4] = uFan * (cp_hat * pFan + 0.5 * rhostar * (uFan * uFan + vn_p * vn_p + wn_p * wn_p));

                    }

                }
                else if (un_p + a_p * ((gamma + 1.) / (2. * gamma) * pstar_div_p + 0.5 / cp_hat) <= 0.) {
                    Fstar[0] = qn_p.rhou();
                    Fstar[1] = qn_p.rhou() * un_p + p_p;
                    Fstar[2] = qn_p.rhov() * un_p;
                    Fstar[3] = qn_p.rhow() * un_p;
                    Fstar[4] = un_p * (cp_hat * p_p + 0.5 * (qn_p.rhou() * un_p + qn_p.rhov() * vn_p + qn_p.rhow() * wn_p));

                }
                else {
                    const auto rhostar = qn_p.rho() * (pstar_div_p + (gamma - 1.) / (gamma + 1.)) / (pstar_div_p * (gamma - 1.) / (gamma + 1.) + 1.);

                    Fstar[0] = rhostar * ustar;
                    Fstar[1] = Fstar[0] * ustar + pstar;
                    Fstar[2] = Fstar[0] * vn_p;
                    Fstar[3] = Fstar[0] * wn_p;
                    Fstar[4] = ustar * (cp_hat * pstar + 0.5 * rhostar * (ustar * ustar + vn_p * vn_p + wn_p * wn_p));

                }

                // return to the global cartesian frame
                return cflux2globalframe(Fstar, n, tan1, tan2);

            }

            template<typename StateType,
                     Riemann_formula RS = chosen_Riemann_formula,
                     typename std::enable_if_t<RS == Riemann_formula::central>* = nullptr>
            contraflux_star_type advection_flux_star(const StateType &q_m, const StateType &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {
                //
                // Central solver for the advection flux, "_m" means "minus", "_p" means "plus"
                // Returns the "minus" contravariant flux (the normal "n" points from minus to plus), unscaled (we still have to multiply it by abs(Ja)).
                //
                // n is the face normal vector; tan1 and tan2, its tangent vectors.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::advection_flux_star: input state type is not a valid state representation, in a fluid dynamics context.");


                // rotate states to the local face frame
                const auto qn_m = state2localframe(q_m, n, tan1, tan2);
                const auto qn_p = state2localframe(q_p, n, tan1, tan2);

                // gather variables
                const auto p_m = _thermo.pressure(qn_m);
                const auto p_p = _thermo.pressure(qn_p);

                // perform the average using the averaging function
                const auto Fstar = averaging_function<chosen_averaging_formula>(qn_m, qn_p, p_m, p_p);

                // return to the global cartesian frame
                return cflux2globalframe(Fstar, n, tan1, tan2);

            }

            template<typename StateType,
                     Riemann_formula RS = chosen_Riemann_formula,
                     typename std::enable_if_t<RS == Riemann_formula::standard_Roe>* = nullptr>
            contraflux_star_type advection_flux_star(const StateType &q_m, const StateType &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {
                //
                // Standard Roe solver for the advection flux (+ ideal gas), "_m" means "minus", "_p" means "plus"
                // Returns the "minus" contravariant flux (the normal "n" points from minus to plus), unscaled (we still have to multiply it by abs(Ja)).
                //
                // n is the face normal vector; tan1 and tan2, its tangent vectors.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::advection_flux_star: input state type is not a valid state representation, in a fluid dynamics context.");


                // rotate states to the local face frame
                const auto qn_m = state2localframe(q_m, n, tan1, tan2);
                const auto qn_p = state2localframe(q_p, n, tan1, tan2);

                // gather variables
                const auto wn_m = Primitive_variables(qn_m, _thermo);
                const auto an_m = std::sqrt(wn_m.a2);

                const auto wn_p = Primitive_variables(qn_p, _thermo);
                const auto an_p = std::sqrt(wn_p.a2);

                //
                // From now on, ideal gas
                //
                const auto gm1 = 1. / _thermo.cv_hat(qn_m);

                // calculate Roe variables
                const auto Roe_vars = Roe_variables(qn_m, wn_m, qn_p, wn_p, _thermo);
                const auto &u = Roe_vars.u_tilde;
                const auto &v = Roe_vars.v_tilde;
                const auto &w = Roe_vars.w_tilde;
                const auto &a = Roe_vars.a_tilde;
                const auto &h = Roe_vars.h_tilde;
                const auto inva = 1. / a;

                // eigenvalues
                Vector5d lambda{ u - a, u, u, u, u + a };

                // eigenvectors
                const auto K = std::array<Vector5d, 5> {
                    Vector5d{ 1., lambda[0], v, w, h - u * a },
                    Vector5d{ 1., u, v, w, 0.5 * (u * u + v * v + w * w) },
                    Vector5d{ 0., 0., 1., 0., v },
                    Vector5d{ 0., 0., 0., 1., w },
                    Vector5d{ 1., lambda[4], v, w, h + u * a }
                };

                // projections
                Vector5d dq{ qn_p[0] - qn_m[0],
                             qn_p[1] - qn_m[1],
                             qn_p[2] - qn_m[2],
                             qn_p[3] - qn_m[3],
                             qn_p[4] - qn_m[4] };
                std::array<scalar, 5> alpha;
                alpha[2] = dq[2] - v * dq[0];
                alpha[3] = dq[3] - w * dq[0];
                dq[4] -= alpha[2] * v - alpha[3] * w;
                alpha[1] = gm1 * (dq[0] * (h - u * u) + u * dq[1] - dq[4]) * inva * inva;
                alpha[0] = 0.5 * (dq[0] * lambda[4] - dq[1] - a * alpha[1]) * inva;
                alpha[4] = dq[0] - alpha[0] - alpha[1];


                // perform an entropy fix. Here we use Van Leer's modification of Harten's entropy fix,
                // derived in "High resolution schemes for hyperbolic conservation laws". To recover the
                // Harten entropy fix, set dlambda to 0.5

                // wave #0
                const auto dlambda_0 = std::max(wn_p.u - an_p - (wn_m.u - an_m), 0.);
                if (std::abs(lambda[0]) >= 2. * dlambda_0) {
                    lambda[0] = std::abs(lambda[0]);
                }
                else {
                    lambda[0] = lambda[0] * lambda[0] / (4. * dlambda_0) + dlambda_0;
                }

                // wave #4
                const auto dlambda_4 = std::max(wn_p.u + an_p - (wn_m.u + an_m), 0.);
                if (std::abs(lambda[4]) >= 2. * dlambda_4) {
                    lambda[4] = std::abs(lambda[4]);
                }
                else {
                    lambda[4] = lambda[4] * lambda[4] / (4. * dlambda_4) + dlambda_4;
                }


                // perform the average using the averaging function
                auto Fstar = averaging_function<chosen_averaging_formula>(qn_m, qn_p, wn_m.p, wn_p.p);


                // compute Roe stabilization and apply it
                if_constexpr ((static_cast<std::size_t>(chosen_averaging_formula) == static_cast<std::size_t>(splitform_method::Pirozzoli)) ||
                              (static_cast<std::size_t>(chosen_averaging_formula) == static_cast<std::size_t>(splitform_method::Kennedy_Gruber))) {
                    // Eigenvalue matrix is corrected for PI and KG variants, see Winters et.al.
                    // "A comparative study on polynomial dealiasing and split form discontinuous
                    // Galerkin schemes for under - resolved turbulence computations"
                    lambda[0] = lambda[4];
                }

                Vector5d stab{ 0. };
                for (auto i = 0u; i < Vector5d::size; ++i) {
                    stab += 0.5 * alpha[i] * std::abs(lambda[i]) * K[i];
                }
                Fstar -= _lambda_stab_factor * stab;

                // return to the global cartesian frame
                return cflux2globalframe(Fstar, n, tan1, tan2);

            }

            template<typename StateType,
                     Riemann_formula RS = chosen_Riemann_formula,
                     typename std::enable_if_t<RS == Riemann_formula::Roe_Pike>* = nullptr>
            contraflux_star_type advection_flux_star(const StateType &q_m, const StateType &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {
                //
                // Roe-Pike solver for the advection flux (+ ideal gas), "_m" means "minus", "_p" means "plus"
                // Returns the "minus" contravariant flux (the normal "n" points from minus to plus), unscaled (we still have to multiply it by abs(Ja)).
                //
                // n is the face normal vector; tan1 and tan2, its tangent vectors.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::advection_flux_star: input state type is not a valid state representation, in a fluid dynamics context.");


                // rotate states to the local face frame
                const auto qn_m = state2localframe(q_m, n, tan1, tan2);
                const auto qn_p = state2localframe(q_p, n, tan1, tan2);

                // gather variables
                const auto wn_m = Primitive_variables(qn_m, _thermo);
                const auto an_m = std::sqrt(wn_m.a2);

                const auto wn_p = Primitive_variables(qn_p, _thermo);
                const auto an_p = std::sqrt(wn_p.a2);

                //
                // From now on, ideal gas
                //

                // calculate Roe variables
                const auto Roe_vars = Roe_variables(qn_m, wn_m, qn_p, wn_p, _thermo);
                const auto &rho = Roe_vars.rho_tilde;
                const auto &u = Roe_vars.u_tilde;
                const auto &v = Roe_vars.v_tilde;
                const auto &w = Roe_vars.w_tilde;
                const auto &a = Roe_vars.a_tilde;
                const auto &h = Roe_vars.h_tilde;

                // eigenvalues
                Vector5d lambda{ u - a, u, u, u, u + a };

                // eigenvectors
                const auto K = std::array<Vector5d, 5> {
                    Vector5d{ 1., lambda[0], v, w, h - u * a },
                    Vector5d{ 1., u, v, w, 0.5 * (u * u + v * v + w * w) },
                    Vector5d{ 0., 0., 1., 0., v },
                    Vector5d{ 0., 0., 0., 1., w },
                    Vector5d{ 1., lambda[4], v, w, h + u * a }
                };

                // projections
                const auto dp = wn_p.p - wn_m.p;
                const auto rhoadu = rho * a * (wn_p.u - wn_m.u);
                const auto inva2 = 1. / (a * a);
                const Vector5d alpha{ (dp - rhoadu) * 0.5 * inva2,
                                       qn_p.rho() - qn_m.rho() - dp * inva2,
                                       rho * (wn_p.v - wn_m.v),
                                       rho * (wn_p.w - wn_m.w),
                                       (dp + rhoadu)  * 0.5 * inva2 };


                // perform an entropy fix. Here we use Van Leer's modification of Harten's entropy fix,
                // derived in "High resolution schemes for hyperbolic conservation laws". To recover the
                // Harten entropy fix, set dlambda to 0.5

                // wave #0
                const auto dlambda_0 = std::max(wn_p.u - an_p - (wn_m.u - an_m), 0.);
                if (std::abs(lambda[0]) >= 2. * dlambda_0) {
                    lambda[0] = std::abs(lambda[0]);
                }
                else {
                    lambda[0] = lambda[0] * lambda[0] / (4. * dlambda_0) + dlambda_0;
                }

                // wave #4
                const auto dlambda_4 = std::max(wn_p.u + an_p - (wn_m.u + an_m), 0.);
                if (std::abs(lambda[4]) >= 2. * dlambda_4) {
                    lambda[4] = std::abs(lambda[4]);
                }
                else {
                    lambda[4] = lambda[4] * lambda[4] / (4. * dlambda_4) + dlambda_4;
                }


                // perform the average using the averaging function
                auto Fstar = averaging_function<chosen_averaging_formula>(qn_m, qn_p, wn_m.p, wn_p.p);

                // compute Roe stabilization and apply it
                if_constexpr ((static_cast<std::size_t>(chosen_averaging_formula) == static_cast<std::size_t>(splitform_method::Pirozzoli)) ||
                              (static_cast<std::size_t>(chosen_averaging_formula) == static_cast<std::size_t>(splitform_method::Kennedy_Gruber))) {
                    // Eigenvalue matrix is corrected for PI and KG variants, see Winters et.al.
                    // "A comparative study on polynomial dealiasing and split form discontinuous
                    // Galerkin schemes for under - resolved turbulence computations"
                    lambda[0] = lambda[4];
                }

                Vector5d stab{ 0. };
                for (auto i = 0u; i < Vector5d::size; ++i) {
                    stab += 0.5 * alpha[i] * std::abs(lambda[i]) * K[i];
                }
                Fstar -= _lambda_stab_factor * stab;

                // return to the global cartesian frame
                return cflux2globalframe(Fstar, n, tan1, tan2);

            }

            template<typename StateType,
                     Riemann_formula RS = chosen_Riemann_formula,
                     typename std::enable_if_t<RS == Riemann_formula::low_dissipation_Roe>* = nullptr>
            contraflux_star_type advection_flux_star(const StateType &q_m, const StateType &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {
                //
                // Low dissipation Roe solver for the advection flux (+ ideal gas), "_m" means "minus", "_p" means "plus"
                // Returns the "minus" contravariant flux (the normal "n" points from minus to plus), unscaled (we still have to multiply it by abs(Ja)).
                //
                // n is the face normal vector; tan1 and tan2, its tangent vectors
                //
                // This version, presented by Oßwald et.al.[*], is a modification of
                // Roe - Pike solver, decreasing the velocity jumps intensity for low
                // Mach numbers.Normal velocities are scaled such that
                //
                //                du < -z * du,
                //
                // where z tends to zero as the Mach number tends to zero. Precisely:
                //
                //                z = min(1, max(ML, MR))
                //
                // These normal velocities are just scaled to compute Roe dissipation's
                // intensities(alpha coefficients), not the fluxes(as in the original
                // Low dissipation method by Thornber et.al.).
                //
                // * Oßwald et.al.L2Roe: a low dissipation version of Roe’s approximate
                // Riemann solver for low Mach numbers.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::advection_flux_star: input state type is not a valid state representation, in a fluid dynamics context.");


                // rotate states to the local face frame
                const auto qn_m = state2localframe(q_m, n, tan1, tan2);
                const auto qn_p = state2localframe(q_p, n, tan1, tan2);

                // gather variables
                const auto wn_m = Primitive_variables(qn_m, _thermo);
                const auto an_m = std::sqrt(wn_m.a2);

                const auto wn_p = Primitive_variables(qn_p, _thermo);
                const auto an_p = std::sqrt(wn_p.a2);

                //
                // From now on, ideal gas
                //

                // calculate Roe variables
                const auto Roe_vars = Roe_variables(qn_m, wn_m, qn_p, wn_p, _thermo);
                const auto &u = Roe_vars.u_tilde;
                const auto &v = Roe_vars.v_tilde;
                const auto &w = Roe_vars.w_tilde;
                const auto &a = Roe_vars.a_tilde;
                const auto &h = Roe_vars.h_tilde;
                const auto &rho = Roe_vars.rho_tilde;

                // eigenvalues
                Vector5d lambda{ u - a, u, u, u, u + a };

                // eigenvectors
                const auto K = std::array<Vector5d, 5> {
                    Vector5d{ 1., lambda[0], v, w, h - u * a },
                    Vector5d{ 1., u, v, w, 0.5 * (u * u + v * v + w * w) },
                    Vector5d{ 0., 0., 1., 0., v },
                    Vector5d{ 0., 0., 0., 1., w },
                    Vector5d{ 1., lambda[4], v, w, h + u * a }
                };


                // projections:
                // low dissipation Roe - Pike Riemann solver : Reduce the dissipation associated
                // to the jump in normal velocity.See Obwald et.al. L2Roe : a low dissipation
                // version of Roe’s approximate Riemann solver for low Mach numbers
                const auto Mach_m = std::abs(wn_m.u) / an_m;
                const auto Mach_p = std::abs(wn_p.u) / an_p;
                const auto z = std::min(1., std::max(Mach_m, Mach_p));

                const auto du = z * (wn_p.u - wn_m.u);
                const auto dv = z * (wn_p.v - wn_m.v);
                const auto dw = z * (wn_p.w - wn_m.w);
                const auto dp = wn_p.p - wn_p.p;

                const auto rhoadu = rho * a * du;
                const auto inva2 = 1. / (a * a);
                const Vector5d alpha{ (dp - rhoadu) * 0.5 * inva2,
                                      qn_p.rho() - qn_m.rho() - dp * inva2,
                                      rho * dv,
                                      rho * dw,
                                      (dp + rhoadu) * 0.5 * inva2 };


                // perform an entropy fix. Here we use Van Leer's modification of Harten's entropy fix,
                // derived in "High resolution schemes for hyperbolic conservation laws". To recover the
                // Harten entropy fix, set dlambda to 0.5

                // wave #0
                const auto dlambda_0 = std::max(wn_p.u - an_p - (wn_m.u - an_m), 0.);
                if (std::abs(lambda[0]) >= 2. * dlambda_0) {
                    lambda[0] = std::abs(lambda[0]);
                }
                else {
                    lambda[0] = lambda[0] * lambda[0] / (4. * dlambda_0) + dlambda_0;
                }

                // wave #4
                const auto dlambda_4 = std::max(wn_p.u + an_p - (wn_m.u + an_m), 0.);
                if (std::abs(lambda[4]) >= 2. * dlambda_4) {
                    lambda[4] = std::abs(lambda[4]);
                }
                else {
                    lambda[4] = lambda[4] * lambda[4] / (4. * dlambda_4) + dlambda_4;
                }


                // perform the average using the averaging function
                auto Fstar = averaging_function<chosen_averaging_formula>(qn_m, qn_p, wn_m.p, wn_p.p);

                // compute Roe stabilization
                if_constexpr ((static_cast<std::size_t>(chosen_averaging_formula) == static_cast<std::size_t>(splitform_method::Pirozzoli)) ||
                              (static_cast<std::size_t>(chosen_averaging_formula) == static_cast<std::size_t>(splitform_method::Kennedy_Gruber))) {
                    // Eigenvalue matrix is corrected for PI and KG variants, see Winters et.al.
                    // "A comparative study on polynomial dealiasing and split form discontinuous
                    // Galerkin schemes for under - resolved turbulence computations"
                    lambda[0] = lambda[4];
                }

                Vector5d stab{ 0. };
                for (auto i = 0u; i < Vector5d::size; ++i) {
                    stab += 0.5 * alpha[i] * std::abs(lambda[i]) * K[i];
                }
                Fstar -= _lambda_stab_factor * stab;

                // return to the global cartesian frame
                return cflux2globalframe(Fstar, n, tan1, tan2);

            }

            template<typename StateType,
                     Riemann_formula RS = chosen_Riemann_formula,
                     typename std::enable_if_t<RS == Riemann_formula::Roe>* = nullptr>
            contraflux_star_type advection_flux_star(const StateType &q_m, const StateType &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {
                //
                // Roe solver for the advection flux (+ ideal gas), "_m" means "minus", "_p" means "plus"
                // Returns the "minus" contravariant flux (the normal "n" points from minus to plus), unscaled (we still have to multiply it by abs(Ja)).
                //
                // n is the face normal vector; tan1 and tan2, its tangent vectors.
                //
                // This Roe Riemann solver implementation does not use the averaging function, nor the lambda stabilization.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::advection_flux_star: input state type is not a valid state representation, in a fluid dynamics context.");


                (void)tan1;
                (void)tan2;

                const auto &rho = q_m.rho();
                const auto &rhou = q_m.rhou();
                const auto &rhov = q_m.rhov();
                const auto &rhow = q_m.rhow();
                const auto &rhoe = q_m.E();

                const auto &rhon = q_p.rho();
                const auto &rhoun = q_p.rhou();
                const auto &rhovn = q_p.rhov();
                const auto &rhown = q_p.rhow();
                const auto &rhoen = q_p.E();

                const auto ul = rhou / rho;
                const auto vl = rhov / rho;
                const auto wl = rhow / rho;

                const auto ur = rhoun / rhon;
                const auto vr = rhovn / rhon;
                const auto wr = rhown / rhon;

                const auto pleft = _thermo.pressure(q_m);
                const auto pright = _thermo.pressure(q_p);
                const auto hl = _thermo.enthalpy(rhoe, pleft) / rho;
                const auto hr = _thermo.enthalpy(rhoen, pright) / rhon;

                const auto ql = n.x() * ul + n.y() * vl + n.z() * wl;
                const auto qr = n.x() * ur + n.y() * vr + n.z() * wr;

                //
                // From now on,, ideal gas
                //

                const auto gp1_div4 = 0.25 * (1. + _thermo.gamma(q_m));

                // square root averaging
                const auto rtd = std::sqrt(rho * rhon);
                const auto betal = rho / (rho + rtd);
                const auto betar = 1. - betal;
                const auto utd = betal * ul + betar * ur;
                const auto vtd = betal * vl + betar * vr;
                const auto wtd = betal * wl + betar * wr;
                const auto htd = betal * hl + betar * hr;
                const auto atd = _thermo.soundspeed(htd, utd, vtd, wtd);
                const auto atd2 = atd * atd;

                const auto qtd = utd * n.x() + vtd * n.y() + wtd * n.z();

                constexpr const scalar ds = 1.;

                if (qtd >= 0.0) {

                    const auto dw1 = 0.5 * ((pright - pleft) / atd2 - (qr - ql) * rtd / atd);
                    const auto sp1 = qtd - atd;
                    const auto sp1m = std::min(sp1, 0.0);
                    const auto hd1m = (gp1_div4  * atd / rtd) * dw1;
                    const auto eta1 = std::max(-std::abs(sp1) - hd1m, 0.0);
                    const auto udw1 = dw1 * (sp1m - 0.5 * eta1);
                    const auto rql = rho * ql;
                    return contraflux_star_type{ ds * (rql + udw1),
                                                 ds * (rql * ul + pleft * n.x() + udw1 * (utd - atd * n.x())),
                                                 ds * (rql * vl + pleft * n.y() + udw1 * (vtd - atd * n.y())),
                                                 ds * (rql * wl + pleft * n.z() + udw1 * (wtd - atd * n.z())),
                                                 ds * (rql * hl + udw1  * (htd - qtd * atd)) };

                    }
                    else {

                        const auto dw4 = 0.5 * ((pright - pleft) / atd2 + (qr - ql) * rtd / atd);
                        const auto sp4 = qtd + atd;
                        const auto sp4p = std::max(sp4, 0.0);
                        const auto hd4 = (gp1_div4 * atd / rtd) * dw4;
                        const auto eta4 = std::max(-std::abs(sp4) + hd4, 0.0);
                        const auto udw4 = dw4 * (sp4p + 0.5 * eta4);
                        const auto rqr = rhon * qr;
                        return contraflux_star_type{ ds * (rqr - udw4),
                                                     ds * (rqr * ur + pright * n.x() - udw4 * (utd + atd * n.x())),
                                                     ds * (rqr * vr + pright * n.y() - udw4 * (vtd + atd * n.y())),
                                                     ds * (rqr * wr + pright * n.z() - udw4 * (wtd + atd * n.z())),
                                                     ds * (rqr * hr - udw4 * (htd + qtd * atd)) };
                    }


            }

            template<typename StateType,
                     Riemann_formula RS = chosen_Riemann_formula,
                     typename std::enable_if_t<RS == Riemann_formula::Rusanov>* = nullptr>
            contraflux_star_type advection_flux_star(const StateType &q_m, const StateType &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {
                //
                // Rusanov solver for the advection flux (+ ideal gas), "_m" means "minus", "_p" means "plus"
                // Returns the "minus" contravariant flux (the normal "n" points from minus to plus), unscaled (we still have to multiply it by abs(Ja)).
                //
                // n is the face normal vector; tan1 and tan2, its tangent vectors.
                //
                // The Rusanov solver implementation does not use the averaging function, nor the lambda stabilization.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::advection_flux_star: input state type is not a valid state representation, in a fluid dynamics context.");


                (void)tan1;
                (void)tan2;

                const auto &rho = q_m.rho();
                const auto &rhou = q_m.rhou();
                const auto &rhov = q_m.rhov();
                const auto &rhow = q_m.rhow();
                const auto &rhoe = q_m.E();

                const auto &rhon = q_p.rho();
                const auto &rhoun = q_p.rhou();
                const auto &rhovn = q_p.rhov();
                const auto &rhown = q_p.rhow();
                const auto &rhoen = q_p.E();

                const auto ul = rhou / rho;
                const auto vl = rhov / rho;
                const auto wl = rhow / rho;

                const auto ur = rhoun / rhon;
                const auto vr = rhovn / rhon;
                const auto wr = rhown / rhon;

                const auto pleft = _thermo.pressure(q_m);
                const auto pright = _thermo.pressure(q_p);
                const auto hl = _thermo.enthalpy(rhoe, pleft) / rho;
                const auto hr = _thermo.enthalpy(rhoen, pright) / rhon;

                const auto ql = n.x() * ul + n.y() * vl + n.z() * wl;
                const auto qr = n.x() * ur + n.y() * vr + n.z() * wr;

                //
                // From now on,, ideal gas
                //

                // Rusanov
                const auto ar = _thermo.soundspeed(hr, ur, vr, wr);
                const auto al = _thermo.soundspeed(hl, ul, vl, wl);

                const auto rql = rho * ql;
                const auto rqr = rhon * qr;

                static constexpr const scalar ds = 1.;

                contraflux_star_type Fstar{ ds * (rql + rqr),
                                            ds * (rql * ul + pleft * n.x() + rqr * ur + pright * n.x()),
                                            ds * (rql * vl + pleft * n.y() + rqr * vr + pright * n.y()),
                                            ds * (rql * wl + pleft * n.z() + rqr * wr + pright * n.z()),
                                            ds * (rql * hl + rqr * hr) };

                const auto smax = std::max(ar + std::abs(qr), al + std::abs(ql));

                return (Fstar - ds * smax * (q_p - q_m)) * 0.5;

            }

            template<typename StateType,
                     Riemann_formula RS = chosen_Riemann_formula,
                     typename std::enable_if_t<RS == Riemann_formula::Lax_Friedrichs>* = nullptr>
            contraflux_star_type advection_flux_star(const StateType &q_m, const StateType &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {

                //
                // Lax-Friedrichs solver for the advection flux (+ ideal gas), "_m" means "minus", "_p" means "plus"
                // Returns the "minus" contravariant flux (the normal "n" points from minus to plus), unscaled (we still have to multiply it by abs(Ja)).
                //
                // n is the face normal vector; tan1 and tan2, its tangent vectors.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::advection_flux_star: input state type is not a valid state representation, in a fluid dynamics context.");


                // rotate states to the local face frame
                const auto qn_m = state2localframe(q_m, n, tan1, tan2);
                const auto qn_p = state2localframe(q_p, n, tan1, tan2);

                // gather variables
                const auto p_m = _thermo.pressure(qn_m);
                const auto a_m = _thermo.soundspeed(qn_m);

                const auto p_p = _thermo.pressure(qn_p);
                const auto a_p = _thermo.soundspeed(qn_p);

                // eigenvalue approx: lambda = max(| un_m | + a_m, | un_p | + a_p)
                const auto un_m = qn_m.rhou() / qn_m.rho();
                const auto un_p = qn_p.rhou() / qn_p.rho();
                const auto lambda = std::max(std::abs(un_m) + a_m,
                                             std::abs(un_p) + a_p);


                // perform the average using the averaging function
                auto Fstar = averaging_function<chosen_averaging_formula>(qn_m, qn_p, p_m, p_p);


                // apply the Lax-Friedrichs lambda stabilization
                for (auto i = 0u; i < contraflux_star_type::size; ++i) {
                    Fstar[i] -= _lambda_stab_factor * 0.5 * lambda * (qn_p[i] - qn_m[i]);
                }


                // return to the global cartesian frame
                return cflux2globalframe(Fstar, n, tan1, tan2);

            }

            template<typename StateType,
                     Riemann_formula RS = chosen_Riemann_formula,
                     typename std::enable_if_t<RS == Riemann_formula::viscous_Navier_Stokes>* = nullptr>
            contraflux_star_type advection_flux_star(const StateType &q_m, const StateType &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {
                //
                // Viscous-NS solver for the advection flux (+ ideal gas), "_m" means "minus", "_p" means "plus"
                // Returns the "minus" contravariant flux (the normal "n" points from minus to plus), unscaled (we still have to multiply it by abs(Ja)).
                //
                // n is the face normal vector; tan1 and tan2, its tangent vectors.
                //
                // This solver is designed such that it mimics the dissipation introduced by compressible Navier - Stokes terms.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::advection_flux_star: input state type is not a valid state representation, in a fluid dynamics context.");


                // rotate states to the local face frame
                const auto qn_m = state2localframe(q_m, n, tan1, tan2);
                const auto qn_p = state2localframe(q_p, n, tan1, tan2);

                // gather variables
                const auto wn_m = Primitive_variables(qn_m, _thermo);
                const auto an_m = std::sqrt(wn_m.a2);

                const auto wn_p = Primitive_variables(qn_p, _thermo);
                const auto an_p = std::sqrt(wn_p.a2);

                //
                // From now on, ideal gas
                //
                const auto kappa = _thermo.thermal_conductivity(qn_m);

                // calculate Roe variables
                const auto Roe_vars = Roe_variables(qn_m, wn_m, qn_p, wn_p, _thermo);
                const auto &u = Roe_vars.u_tilde;
                const auto &a = Roe_vars.a_tilde;

                // eigenvalues
                Vector5d lambda{ u - a, u, u, u, u + a };


                // perform an entropy fix. Here we use Van Leer's modification of Harten's entropy fix,
                // derived in "High resolution schemes for hyperbolic conservation laws". To recover the
                // Harten entropy fix, set dlambda to 0.5

                // wave #0
                const auto dlambda_0 = std::max(wn_p.u - an_p - (wn_m.u - an_m), 0.);
                if (std::abs(lambda[0]) >= 2. * dlambda_0) {
                    lambda[0] = std::abs(lambda[0]);
                }
                else {
                    lambda[0] = lambda[0] * lambda[0] / (4. * dlambda_0) + dlambda_0;
                }

                // wave #4
                const auto dlambda_4 = std::max(wn_p.u + an_p - (wn_m.u + an_m), 0.);
                if (std::abs(lambda[4]) >= 2. * dlambda_4) {
                    lambda[4] = std::abs(lambda[4]);
                }
                else {
                    lambda[4] = lambda[4] * lambda[4] / (4. * dlambda_4) + dlambda_4;
                }


                // perform the average using the averaging function
                auto Fstar = averaging_function<chosen_averaging_formula>(qn_m, qn_p, wn_m.p, wn_p.p);


                // compute Roe stabilization
                if_constexpr ((static_cast<std::size_t>(chosen_averaging_formula) == static_cast<std::size_t>(splitform_method::Pirozzoli)) ||
                              (static_cast<std::size_t>(chosen_averaging_formula) == static_cast<std::size_t>(splitform_method::Kennedy_Gruber))) {
                    // Eigenvalue matrix is corrected for PI and KG variants, see Winters et.al.
                    // "A comparative study on polynomial dealiasing and split form discontinuous
                    // Galerkin schemes for under - resolved turbulence computations"
                    lambda[0] = lambda[4];
                }

                // Use the non-rotated velocities
                const auto &invrho_m = wn_m.invrho;
                const auto u_m = q_m.rhou() * invrho_m;
                const auto v_m = q_m.rhov() * invrho_m;
                const auto w_m = q_m.rhow() * invrho_m;

                const auto &invrho_p = wn_p.invrho;
                const auto u_p = q_p.rhou() * invrho_p;
                const auto v_p = q_p.rhov() * invrho_p;
                const auto w_p = q_p.rhow() * invrho_p;

                const auto u_avg = 0.5 * (u_m + u_p);
                const auto v_avg = 0.5 * (v_m + v_p);
                const auto w_avg = 0.5 * (w_m + w_p);

                const auto du = u_p - u_m;
                const auto dv = v_p - v_m;
                const auto dw = w_p - w_m;

                const auto du_nx = du * n.x();
                const auto dv_ny = dv * n.y();
                const auto dw_nz = dw * n.z();

                const auto divV_div3 = (du_nx + dv_ny + dw_nz) / 3.;

                const auto tau_xx = 2.0 * du_nx - divV_div3;
                const auto tau_yy = 2.0 * dv_ny - divV_div3;
                const auto tau_zz = 2.0 * dw_nz - divV_div3;

                const auto tau_xy = du * n.y() + dv * n.x();
                const auto tau_xz = du * n.z() + dw * n.x();
                const auto tau_yz = dv * n.z() + dw * n.y();


                // calculate thermal diffusivity
                const auto T_m = _thermo.temperature(q_m);
                const auto T_p = _thermo.temperature(q_p);

                const auto max_abs_lambda = std::max(std::abs(lambda[0]),
                                            std::max(std::abs(lambda[1]),
                                            std::max(std::abs(lambda[2]),
                                            std::max(std::abs(lambda[3]), std::abs(lambda[4])))));

                Vector5d stab{ 0.,
                               max_abs_lambda * (tau_xx * n.x() + tau_xy * n.y() + tau_xz * n.z()),
                               max_abs_lambda * (tau_xy * n.x() + tau_yy * n.y() + tau_yz * n.z()),
                               max_abs_lambda * (tau_xz * n.x() + tau_yz * n.y() + tau_zz * n.z()),
                               max_abs_lambda * ((u_avg * tau_xx + v_avg * tau_xy + w_avg * tau_xz) * n.x() +
                                                 (u_avg * tau_xy + v_avg * tau_yy + w_avg * tau_yz) * n.y() +
                                                 (u_avg * tau_xz + v_avg * tau_yz + w_avg * tau_zz) * n.z() + kappa * (T_p - T_m)) };

                // return to the global cartesian frame and apply lambda stabilization after rotating (?)
                return cflux2globalframe(Fstar, n, tan1, tan2) - _lambda_stab_factor * stab;

            }

            template<typename StateType,
                     Riemann_formula RS = chosen_Riemann_formula,
                     typename std::enable_if_t<RS == Riemann_formula::matrix_dissipation>* = nullptr>
            contraflux_star_type advection_flux_star(const StateType &q_m, const StateType &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {
                //
                // Matrix dissipation solver for the advection flux (+ ideal gas), "_m" means "minus", "_p" means "plus"
                // Returns the "minus" contravariant flux (the normal "n" points from minus to plus), unscaled (we still have to multiply it by abs(Ja)).
                //
                // n is the face normal vector; tan1 and tan2, its tangent vectors.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::advection_flux_star: input state type is not a valid state representation, in a fluid dynamics context.");


                // rotate states to the local face frame
                const auto qn_m = state2localframe(q_m, n, tan1, tan2);
                const auto qn_p = state2localframe(q_p, n, tan1, tan2);

                // gather variables
                const auto wn_m = Primitive_variables(qn_m, _thermo);
                const auto wn_p = Primitive_variables(qn_p, _thermo);


                //
                // From now on, ideal gas
                //

                const auto gamma = _thermo.gamma(qn_m);
                const auto cv_hat = _thermo.cv_hat(qn_m);
                const auto cp_hat = _thermo.cp_hat(qn_m);
                const auto Rg = _thermo.Rg(qn_m);

                // entropy variables
                static const auto Chandrasekar_entropy_vars = [](const StateType &qn, const Primitive_variables &wn, scalar entropy, scalar gamma, scalar cv_hat) -> Vector5d
                {
                    const auto invp = 1. / wn.p;
                    return Vector5d{ (gamma - entropy) * cv_hat - 0.5 * (qn.rhou() * qn.rhou() + qn.rhov() * qn.rhov() + qn.rhow() * qn.rhow()) * wn.invrho * invp,
                                      qn.rhou() * invp,
                                      qn.rhov() * invp,
                                      qn.rhow() * invp,
                                      -qn.rho() * invp };

                };

                const auto entropy_m = _thermo.entropy(qn_m.rho(), wn_m.p) / ternary_constexpr<nondimensional>(1., cv_hat * Rg);
                const auto S_m = Chandrasekar_entropy_vars(qn_m, wn_m, entropy_m, gamma, cv_hat);

                const auto entropy_p = _thermo.entropy(qn_p.rho(), wn_p.p) / ternary_constexpr<nondimensional>(1., cv_hat * Rg);
                const auto S_p = Chandrasekar_entropy_vars(qn_p, wn_p, entropy_p, gamma, cv_hat);

                const auto beta_m = 0.5 * qn_m.rho() / wn_m.p;
                const auto beta_p = 0.5 * qn_p.rho() / wn_p.p;

                const auto p_avg = 0.5 * (qn_m.rho() + qn_p.rho()) / (beta_m + beta_p);
                //const auto p_avg = 0.5 * (wn_m.p + wn_p.p);

                const auto beta_log_mean = logmean<scalar>(beta_m, beta_p);
                const auto rho_log_mean = logmean<scalar>(qn_m.rho(), qn_p.rho());

                const auto u_avg = 0.5 * (wn_m.u + wn_p.u);
                const auto v_avg = 0.5 * (wn_m.v + wn_p.v);
                const auto w_avg = 0.5 * (wn_m.w + wn_p.w);

                const auto v2abs = (u_avg * u_avg + v_avg * v_avg + w_avg * w_avg) -
                    0.25 * (wn_m.u * wn_m.u + wn_m.v * wn_m.v + wn_m.w * wn_m.w +
                    wn_p.u * wn_p.u + wn_p.v * wn_p.v + wn_p.w * wn_p.w);

                const auto h = 0.5 * (cp_hat / beta_log_mean) + v2abs;

                const auto a = std::sqrt(gamma * p_avg / rho_log_mean);

                // eigenvalues
                const auto u_m_a = u_avg - a;
                const auto u_p_a = u_avg + a;
                const auto abs_u_avg = std::abs(u_avg);
                Vector5d lambda{ std::abs(u_m_a), abs_u_avg, abs_u_avg, abs_u_avg, std::abs(u_p_a) };

                // eigenvectors
                const auto R = std::array<Vector5d, 5> { Vector5d{ 1., u_m_a, v_avg, w_avg, h - u_avg * a },
                                                         Vector5d{ 1., u_avg, v_avg, w_avg, v2abs },
                                                         Vector5d{ 0., 0., 1., 0., v_avg },
                                                         Vector5d{ 0., 0., 0., 1., w_avg },
                                                         Vector5d{ 1., u_p_a, v_avg, w_avg, h + u_avg * a } };

                // perform the average using the averaging function
                auto Fstar = averaging_function<chosen_averaging_formula>(qn_m, qn_p, wn_m.p, wn_p.p);

                // compute Roe stabilization
                if_constexpr ((static_cast<std::size_t>(chosen_averaging_formula) == static_cast<std::size_t>(splitform_method::Pirozzoli)) ||
                              (static_cast<std::size_t>(chosen_averaging_formula) == static_cast<std::size_t>(splitform_method::Kennedy_Gruber))) {
                    // Eigenvalue matrix is corrected for PI and KG variants, see Winters et.al.
                    // "A comparative study on polynomial dealiasing and split form discontinuous
                    // Galerkin schemes for under - resolved turbulence computations"
                    lambda[0] = lambda[4];
                }

                // intensities
                const auto S0 = 0.5 * rho_log_mean / gamma;
                lambda[0] *= S0;
                lambda[1] *= rho_log_mean / cp_hat;
                lambda[2] *= p_avg;
                lambda[3] *= p_avg;
                lambda[4] *= S0;

                Vector5d stab{ 0. };
                const auto jump = S_p - S_m;
                for (auto i = 0u; i < Vector5d::size; ++i) {
                    for (auto j = 0u; j < Vector5d::size; ++j) {
                        for (auto k = 0u; k < Vector5d::size; ++k) {
                            stab[i] += R[j][i] * lambda[j] * R[j][k] * jump[k];
                        }
                    }
                }

                Fstar -= (0.5 * _lambda_stab_factor) * stab;


                // return to the global cartesian frame
                return cflux2globalframe(Fstar, n, tan1, tan2);

            }


        private:

            //
            // Averaging functions impl: they create a contraflux from a normal state, and are employed by the Riemann solvers. They
            // follow the same formulas as the split-form Euler advection flux (see "fluxes.h").
            //

            template<splitform_method AF,
                     typename StateType,
                     typename std::enable_if_t<AF == splitform_method::Pirozzoli>* = nullptr>
            constexpr_ contraflux_star_type averaging_function(const StateType &qn_m, const StateType &qn_p,
                                                               scalar p_m, scalar p_p) const
            {
                //
                // Pirozzoli averaging function (inputs are the rotated fluxes).
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::averaging_function: input state type is not a valid state representation, in a fluid dynamics context.");


                const auto invrho_m = 1. / qn_m.rho();
                const auto invrho_p = 1. / qn_p.rho();

                const auto h_m = _thermo.enthalpy(qn_m.E(), p_m) * invrho_m;
                const auto h_p = _thermo.enthalpy(qn_p.E(), p_p) * invrho_p;

                const auto u_m = qn_m.rhou() * invrho_m;
                const auto u_p = qn_p.rhou() * invrho_p;

                const auto v_m = qn_m.rhov() * invrho_m;
                const auto v_p = qn_p.rhov() * invrho_p;

                const auto w_m = qn_m.rhow() * invrho_m;
                const auto w_p = qn_p.rhow() * invrho_p;

                const auto rho = 0.5 * (qn_m.rho() + qn_p.rho());
                const auto u = 0.5 * (u_m + u_p);
                const auto v = 0.5 * (v_m + v_p);
                const auto w = 0.5 * (w_m + w_p);
                const auto p = 0.5 * (p_m + p_p);
                const auto h = 0.5 * (h_m + h_p);

                return contraflux_star_type{ rho * u,
                                             rho * u * u + p,
                                             rho * u * v,
                                             rho * u * w,
                                             rho * h * u };

            }

            template<splitform_method AF,
                     typename StateType,
                     typename std::enable_if_t<AF == splitform_method::Chandrasekar>* = nullptr>
            constexpr_ contraflux_star_type averaging_function(const StateType &qn_m, const StateType &qn_p,
                                                               scalar p_m, scalar p_p) const
            {
                //
                // Energy & entropy conserving averaging function (inputs are the rotated fluxes), by Chandrashekar. Assumes ideal gas.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::averaging_function: input state type is not a valid state representation, in a fluid dynamics context.");


                const auto beta_m = 0.5 * qn_m.rho() / p_m;
                const auto beta_p = 0.5 * qn_p.rho() / p_p;
                const auto betalog = logmean<scalar>(beta_m, beta_p);

                const auto invrho_m = 1. / qn_m.rho();
                const auto invrho_p = 1. / qn_p.rho();

                const auto u_m = qn_m.rhou() * invrho_m;
                const auto u_p = qn_p.rhou() * invrho_p;

                const auto v_m = qn_m.rhov() * invrho_m;
                const auto v_p = qn_p.rhov() * invrho_p;

                const auto w_m = qn_m.rhow() * invrho_m;
                const auto w_p = qn_p.rhow() * invrho_p;

                const auto rho = logmean<scalar>(qn_m.rho(), qn_p.rho());
                const auto u = 0.5 * (u_m + u_p);
                const auto v = 0.5 * (v_m + v_p);
                const auto w = 0.5 * (w_m + w_p);
                const auto kin = 0.5 * (u_m * u_m + v_m * v_m + w_m * w_m +
                    u_p * u_p + v_p * v_p + w_p * w_p);

                const auto uu = u * u;
                const auto vv = v * v;
                const auto ww = w * w;

                const auto gamma = _thermo.gamma(qn_m);

                const auto p = 0.5 * (qn_m.rho() + qn_p.rho()) / (beta_m + beta_p);
                const auto h = 0.5 / (betalog * (gamma - 1.)) - 0.5 * kin + p / rho + uu + vv + ww;

                const auto rhou = rho * u;
                const auto rhouu = rho * uu;

                const auto rhouv = rho * u * v;
                const auto rhouw = rho * u * w;
                const auto Hu = rho * u * h;

                return contraflux_star_type{ rhou,
                                             rhouu + p,
                                             rhouv,
                                             rhouw,
                                             Hu };

            }

            template<splitform_method AF,
                     typename StateType,
                     typename std::enable_if_t<AF == splitform_method::Ducros>* = nullptr>
            constexpr_ contraflux_star_type averaging_function(const StateType &qn_m, const StateType &qn_p,
                                                               scalar p_m, scalar p_p) const
            {
                //
                // Ducros averaging function (inputs are the rotated fluxes).
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::averaging_function: input state type is not a valid state representation, in a fluid dynamics context.");


                const auto invrho_m = 1. / qn_m.rho();
                const auto invrho_p = 1. / qn_p.rho();

                const auto H_m = _thermo.enthalpy(qn_m.E(), p_m);
                const auto H_p = _thermo.enthalpy(qn_p.E(), p_p);

                const auto u_m = qn_m.rhou() * invrho_m;
                const auto u_p = qn_p.rhou() * invrho_p;

                const auto rho = 0.5 * (qn_m.rho() + qn_p.rho());
                const auto u = 0.5 * (u_m + u_p);
                const auto p = 0.5 * (p_m + p_p);
                const auto H = 0.5 * (H_m + H_p);

                const auto rhou = 0.5 * (qn_m.rhou() + qn_p.rhou());
                const auto rhov = 0.5 * (qn_m.rhov() + qn_p.rhov());
                const auto rhow = 0.5 * (qn_m.rhow() + qn_p.rhow());

                return contraflux_star_type{ rho * u,
                                             rhou * u + p,
                                             rhov * u,
                                             rhow * u,
                                             H * u };

            }

            template<splitform_method AF,
                     typename StateType,
                     typename std::enable_if_t<AF == splitform_method::Morinishi>* = nullptr>
            constexpr_ contraflux_star_type averaging_function(const StateType &qn_m, const StateType &qn_p,
                                                               scalar p_m, scalar p_p) const
            {
                //
                // Morinishi averaging function (inputs are the rotated fluxes).
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::averaging_function: input state type is not a valid state representation, in a fluid dynamics context.");


                const auto invrho_m = 1. / qn_m.rho();
                const auto invrho_p = 1. / qn_p.rho();

                const auto u_m = qn_m.rhou() * invrho_m;
                const auto u_p = qn_p.rhou() * invrho_p;

                const auto v_m = qn_m.rhov() * invrho_m;
                const auto v_p = qn_p.rhov() * invrho_p;

                const auto w_m = qn_m.rhow() * invrho_m;
                const auto w_p = qn_p.rhow() * invrho_p;

                const auto rhou2_m = qn_m.rhou() * u_m;
                const auto rhou3_m = rhou2_m * u_m;
                const auto rhouv_m = qn_m.rhou() * v_m;
                const auto rhouw_m = qn_m.rhou() * w_m;

                const auto rhou2_p = qn_p.rhou() * u_p;
                const auto rhou3_p = rhou2_p * u_p;
                const auto rhouv_p = qn_p.rhou() * v_p;
                const auto rhouw_p = qn_p.rhou() * w_p;

                const auto rhoe_p_m = _thermo.enthalpy(qn_m.E(), p_m) - 0.5 * (u_m * u_m + v_m * v_m + w_m * w_m);
                const auto rhoe_p_p = _thermo.enthalpy(qn_p.E(), p_p) - 0.5 * (u_p * u_p + v_p * v_p + w_p * w_p);

                const auto rho = 0.5 * (qn_m.rho() + qn_p.rho());
                const auto u = 0.5 * (u_m + u_p);
                const auto v = 0.5 * (v_m + v_p);
                const auto w = 0.5 * (w_m + w_p);
                const auto p = 0.5 * (p_m + p_p);
                const auto rhoe_p_u = 0.5 * (rhoe_p_m * u_m + rhoe_p_p * u_p);

                const auto rhou = 0.5 * (qn_m.rhou() + qn_p.rhou());
                const auto rhou2 = 0.5 * (rhou2_m + rhou2_p);
                const auto rhou3 = 0.5 * (rhou3_m + rhou3_p);
                const auto rhouv = 0.5 * (rhouv_m + rhouv_p);
                const auto rhouw = 0.5 * (rhouw_m + rhouw_p);
                const auto rhouv2 = 0.5 * (rhouv_m * v_m + rhouv_p * v_p);
                const auto rhouw2 = 0.5 * (rhouw_m * w_m + rhouw_p * w_p);

                return contraflux_star_type{ rhou,
                                             rhou * u + p,
                                             rhou * v,
                                             rhou * w,
                                             rhoe_p_u + rhou2 * u + rhouv * v + rhouw * w - 0.5 * (rhou3 + rhouv2 + rhouw2) };

            }

            template<splitform_method AF,
                     typename StateType,
                     typename std::enable_if_t<AF == splitform_method::Kennedy_Gruber>* = nullptr>
            constexpr_ contraflux_star_type averaging_function(const StateType &qn_m, const StateType &qn_p,
                                                               scalar p_m, scalar p_p) const
            {
                //
                // Kennedy-Gruber averaging function (inputs are the rotated fluxes).
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::averaging_function: input state type is not a valid state representation, in a fluid dynamics context.");


                const auto invrho_m = 1. / qn_m.rho();
                const auto invrho_p = 1. / qn_p.rho();

                const auto u_m = qn_m.rhou() * invrho_m;
                const auto u_p = qn_p.rhou() * invrho_p;

                const auto v_m = qn_m.rhov() * invrho_m;
                const auto v_p = qn_p.rhov() * invrho_p;

                const auto w_m = qn_m.rhow() * invrho_m;
                const auto w_p = qn_p.rhow() * invrho_p;

                const auto E_div_rho_m = qn_m.E() * invrho_m;
                const auto E_div_rho_p = qn_p.E() * invrho_p;

                const auto rho = 0.5 * (qn_m.rho() + qn_p.rho());
                const auto u = 0.5 * (u_m + u_p);
                const auto v = 0.5 * (v_m + v_p);
                const auto w = 0.5 * (w_m + w_p);
                const auto p = 0.5 * (p_m + p_p);
                const auto E_div_rho = 0.5 * (E_div_rho_p + E_div_rho_m);

                const auto E = rho * E_div_rho;
                const auto H = _thermo.enthalpy(E, p);

                return contraflux_star_type{ rho * u,
                                             rho * u * u + p,
                                             rho * u * v,
                                             rho * u * w,
                                             H * u };

            }

            template<splitform_method AF,
                     typename StateType,
                     typename std::enable_if_t<AF == splitform_method::entropy_conserving>* = nullptr>
            constexpr_ contraflux_star_type averaging_function(const StateType &qn_m, const StateType &qn_p,
                                                               scalar p_m, scalar p_p) const
            {
                //
                // Entropy conserving averaging function (inputs are the rotated fluxes), by Ismail and Roe. Assumes ideal gas.
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::averaging_function: input state type is not a valid state representation, in a fluid dynamics context.");


                const auto invrho_m = 1. / qn_m.rho();
                const auto invrho_p = 1. / qn_p.rho();

                const auto u_m = qn_m.rhou() * invrho_m;
                const auto u_p = qn_p.rhou() * invrho_p;

                const auto v_m = qn_m.rhov() * invrho_m;
                const auto v_p = qn_p.rhov() * invrho_p;

                const auto w_m = qn_m.rhow() * invrho_m;
                const auto w_p = qn_p.rhow() * invrho_p;


                const auto Roe_parameter_vector = [](scalar rho, scalar u, scalar v, scalar w, scalar p) -> Vector5d
                {
                    Vector5d z;

                    z[4] = std::sqrt(rho * p);
                    z[0] = rho / z[4];
                    z[1] = z[0] * u;
                    z[2] = z[0] * v;
                    z[3] = z[0] * w;

                    return z;

                };

                const auto z_m = Roe_parameter_vector(qn_m.rho(), u_m, v_m, w_m, p_m);
                const auto z_p = Roe_parameter_vector(qn_p.rho(), u_p, v_p, w_p, p_p);

                const decltype(z_m) z_avg = { 0.5 * (z_m[0] + z_p[0]),
                    0.5 * (z_m[1] + z_p[1]),
                    0.5 * (z_m[2] + z_p[2]),
                    0.5 * (z_m[3] + z_p[3]),
                    0.5 * (z_m[4] + z_p[4]) };
                const auto inv_z_avg0 = 1. / z_avg[0];

                const auto z0log = logmean<scalar>(z_m[0], z_p[0]);
                const auto z4log = logmean<scalar>(z_m[4], z_p[4]);

                const auto rho = z_avg[0] * z4log;
                const auto u = z_avg[1] * inv_z_avg0;
                const auto v = z_avg[2] * inv_z_avg0;
                const auto w = z_avg[3] * inv_z_avg0;
                const auto p = z_avg[4] * inv_z_avg0;

                const auto gamma = _thermo.gamma(qn_m);
                const auto gammam1 = gamma - 1.;
                const auto pz = ((gamma + 1.) * z4log / z0log + gammam1 * p) / (2. * gamma);
                const auto uu = u * u;
                const auto vv = v * v;
                const auto ww = w * w;
                const auto h = gamma / gammam1 * pz / rho + 0.5 * (uu + vv + ww);

                return contraflux_star_type{ rho * u,
                                             rho * uu + p,
                                             rho * u * v,
                                             rho * u * w,
                                             rho * u * h };

            }

            template<splitform_method AF,
                     typename StateType,
                     typename std::enable_if_t<AF == splitform_method::stdDG>* = nullptr>
            constexpr_ contraflux_star_type averaging_function(const StateType &qn_m, const StateType &qn_p,
                                                               scalar p_m, scalar p_p) const
            {
                //
                // Standard DG averaging function (inputs are the rotated fluxes).
                //

                static_assert(is_valid_state_representation<StateType>::value,
                    "naiveDG::Riemann_solver (compressible Navier-Stokes)::averaging_function: input state type is not a valid state representation, in a fluid dynamics context.");


                const auto invrho_m = 1. / qn_m.rho();
                const auto invrho_p = 1. / qn_p.rho();

                const auto u_m = qn_m.rhou() * invrho_m;
                const auto u_p = qn_p.rhou() * invrho_p;

                const auto v_m = qn_m.rhov() * invrho_m;
                const auto v_p = qn_p.rhov() * invrho_p;

                const auto w_m = qn_m.rhow() * invrho_m;
                const auto w_p = qn_p.rhow() * invrho_p;

                return contraflux_star_type{ 0.5 * (qn_m.rhou() + qn_p.rhou()),
                                             0.5 * (qn_m.rhou() * u_m + qn_p.rhou() * u_p + p_m + p_p),
                                             0.5 * (qn_m.rhou() * v_m + qn_p.rhou() * v_p),
                                             0.5 * (qn_m.rhou() * w_m + qn_p.rhou() * w_p),
                                             0.5 * (_thermo.enthalpy(qn_m.E(), p_m) * u_m + _thermo.enthalpy(qn_p.E(), p_p) * u_p) };

            }


        };


    }


    //
    // String utility
    //

#define _STR2ENUM(_ENUM, _S) if (str == #_S) return _ENUM::_S;

    inline Riemann_formula str2Riemann_formula(const std::string &str) noexcept(false)
    {
        _STR2ENUM(Riemann_formula, exact)
        _STR2ENUM(Riemann_formula, standard_Roe)
        _STR2ENUM(Riemann_formula, low_dissipation_Roe)
        _STR2ENUM(Riemann_formula, matrix_dissipation)
        _STR2ENUM(Riemann_formula, viscous_Navier_Stokes)
        _STR2ENUM(Riemann_formula, central)
        _STR2ENUM(Riemann_formula, Lax_Friedrichs)
        _STR2ENUM(Riemann_formula, Roe_Pike)
        _STR2ENUM(Riemann_formula, Roe)
        _STR2ENUM(Riemann_formula, Rusanov)

        std::runtime_error excp("naiveDG::str2Riemann_formula: undefined Riemann_formula.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    // macro cleanup
#undef _STR2ENUM


}


#endif