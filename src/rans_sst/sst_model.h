#ifndef _NAIVEDG_SST_MODEL_H_
#define _NAIVEDG_SST_MODEL_H_
#pragma once


#include "threed/riemann_solvers.h"
#include "rans_sst/sst_states.h"


//
// Defines the SST_model class, which implements the SST constants, fluxes & source term. It also defines
// the SST_Riemann_solver, which implements the appropriate Riemann solver formula for the RANS-SST system.
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        struct SST_model
        {
            //
            // SST-2003 model constants, fluxes & source term
            // (can be checked at https://turbmodels.larc.nasa.gov/sst.html or
            // https://en.wikipedia.org/wiki/Menter%27s_Shear_Stress_Transport).
            //
            // NOTE: if use_log_omega = true, then omega_tilde = ln(omega); else,
            // omega_tilde == omega
            //

            static constexpr bool use_log_omega = SST_state::use_log_omega;
            static constexpr bool limit_k_production = true;
            static constexpr bool limit_omega_tilde_production = false;


            SST_model() = default;

            SST_model(scalar beta_1,
                      scalar beta_2,
                      scalar beta_star,
                      scalar sigma_k1,
                      scalar sigma_k2,
                      scalar sigma_w1,
                      scalar sigma_w2,
                      scalar gamma_1,
                      scalar gamma_2,
                      scalar k_production_limit_factor,
                      scalar a1,
                      scalar min_CD_kw,
                      scalar kw_wall_distance,
                      scalar freestream_k,
                      scalar min_k_factor,
                      scalar nu_arg2_factor,
                      scalar Prandtl_turb) :
                beta_1{ beta_1 },
                beta_2{ beta_2 },
                beta_star{ beta_star },
                sigma_k1{ sigma_k1 },
                sigma_k2{ sigma_k2 },
                sigma_w1{ sigma_w1 },
                sigma_w2{ sigma_w2 },
                gamma_1{ gamma_1 },
                gamma_2{ gamma_2 },
                k_production_limit_factor{ k_production_limit_factor },
                a1{ a1 },
                min_CD_kw{ min_CD_kw },
                kw_wall_distance{ std::max(eps, std::abs(kw_wall_distance)) },
                min_k{ std::abs(min_k_factor) * std::abs(freestream_k) },
                nu_arg2_factor{ nu_arg2_factor },
                Prandtl_turb{ std::max(Prandtl_turb, 0.) } {}


            // the default values
            const scalar beta_1{ 0.075 };
            const scalar beta_2{ 0.0828 };
            const scalar beta_star{ 0.09 };
            const scalar sigma_k1{ 0.85 };
            const scalar sigma_k2{ 1.0 };
            const scalar sigma_w1{ 0.5 };
            const scalar sigma_w2{ 0.856 };
            const scalar gamma_1{ 5. / 9. };
            const scalar gamma_2{ 0.44 };
            const scalar k_production_limit_factor{ 10. };
            const scalar a1{ 0.31 };
            const scalar min_CD_kw{ 1e-10 };      // minimum cross-diffusion
            const scalar kw_wall_distance{ eps }; // if wall_distance < kw_wall_distance, we'll enforce the classic k-omega model's constants (_1) instead of applying the SST blending,
                                                  // and also specify zero turbulent viscosity & conductivity
            const scalar min_k{ 0. };
            const scalar nu_arg2_factor{ 500. };
            const scalar Prandtl_turb{ 0.9 };


            constexpr_ scalar k_clipped(scalar k) const
            {
                return std::max(k, min_k);
            }

            static constexpr_ scalar omega(scalar omega_tilde)
            {
                if_constexpr (use_log_omega) {
                    return std::max(std::exp(omega_tilde), eps);
                }
                else {
                    return std::max(omega_tilde, eps);
                }
            }

            constexpr_ scalar turbulent_viscosity(scalar rho, scalar k_clipped, scalar omega,
                                                  scalar mu_molecular,
                                                  scalar d, scalar S) const
            {
                return (d > kw_wall_distance && k_clipped > 0.) ? turbulent_viscosity_impl(rho, k_clipped, omega, mu_molecular, d, S) : 0.;
            }

            constexpr_ std::pair<scalar, scalar> turbulence_coefficients(scalar rho, scalar k, scalar omega_tilde,
                                                                         scalar mu_molecular,
                                                                         scalar d, scalar S,
                                                                         scalar cp_nd) const
            {
                //
                // Returns mu_turb and kappa_turb. Safeguards for k < 0 (always enforced).
                //
                // For the dimensional formula, input cp_nd should be cp_nd = Rg * gamma / (gamma - 1). For the
                // non-dimensional formula, input cp_nd should be cp_nd = gamma / (gamma - 1)
                //

                const auto k_clipped_ = k_clipped(k);

                scalar mu_turb{ 0. }, kappa_turb{ 0. };
                if (d > kw_wall_distance && k_clipped_ > 0.) {
                    mu_turb = turbulent_viscosity_impl(rho, k_clipped_, omega(omega_tilde), mu_molecular, d, S);
                    kappa_turb = mu_turb * cp_nd / Prandtl_turb;
                }

                return std::make_pair(mu_turb, kappa_turb);

            }


            constexpr_ std::pair<Vector3d, Vector3d> diffusion_flux(scalar rho, scalar k_clipped, scalar omega_tilde,
                                                                    scalar mu_molecular, scalar mu_turb,
                                                                    scalar d,
                                                                    const Vector3d &grad_k, const Vector3d &grad_omega_tilde) const
            {
                //
                // SST diffusion flux.
                //
                // NOTE: this is the diffusion flux that one must apply to the
                // k and omega_tilde equations, but the momentum and energy
                // equation diffusion fluxes must also be corrected to account
                // for k in the stress tensor (see member function
                // stress_tensor_bulk_correction()).
                //

                // blending of the k-omega (_1) and k-epsilon (_2) constants
                const auto F1_ = F1(rho, k_clipped, omega(omega_tilde), mu_molecular, d, k_clipped > min_k ? dot(grad_k, grad_omega_tilde) : 0.);
                const auto sigma_k = F1_ * sigma_k1 + (1. - F1_) * sigma_k2;
                const auto sigma_w = F1_ * sigma_w1 + (1. - F1_) * sigma_w2;

                // diffusion parameters
                const auto c_SST_k = -(mu_molecular + sigma_k * mu_turb);
                const auto c_SST_omega_tilde = -(mu_molecular + sigma_w * mu_turb);

                return std::make_pair(c_SST_k * grad_k,
                                      c_SST_omega_tilde * grad_omega_tilde);

            }

            static constexpr scalar stress_tensor_bulk_correction(scalar rhok)
            {
                //
                // The correction that one must apply to the stress tensor's diagonal
                // after calculating it with the usual formula with mu_total
                // (= mu + mu_turb) and kappa_total (= kappa + kappa_turb). This correction
                // must be added to the momentum diffusion flux (diagonal part) and to the energy
                // diffusion flux (multiplied by each velocity component).
                //

                return (-2. / 3.) * rhok;
            }

            static constexpr std::pair<Vector3d, Vector3d> advection_flux(scalar rhok, scalar rhoomega_tilde, scalar u, scalar v, scalar w)
            {
                //
                // SST advection flux.
                //

                return std::make_pair(Vector3d{ rhok * u, rhok * v,  rhok * w },
                                      Vector3d{ rhoomega_tilde * u, rhoomega_tilde * v, rhoomega_tilde * w });

            }

            static constexpr_ std::pair<Vector3d, Vector3d> advection_flux_sharp(scalar k_a, scalar k_b,
                                                                                 scalar omega_tilde_a, scalar omega_tilde_b,
                                                                                 scalar rhou_avg, scalar rhov_avg, scalar rhow_avg)
            {
                //
                // SSTs advection flux in split form. Tadmor's condition establishes that, as long
                // as we use the averages from the continuity equation in the SST rows, the split
                // form will be valid.
                //

                // SST averages
                const auto k = 0.5 * (k_a + k_b);
                const auto omega_tilde = 0.5 * (omega_tilde_a + omega_tilde_b);

                // final split form
                return std::make_pair(Vector3d{ rhou_avg * k, rhov_avg * k,  rhow_avg * k },
                                      Vector3d{ rhou_avg * omega_tilde, rhov_avg * omega_tilde,  rhow_avg * omega_tilde });

            }

            constexpr_ std::pair<scalar, scalar> source_term(scalar rho, scalar k_clipped, scalar omega,
                                                             scalar mu_molecular, scalar mu_turb,
                                                             scalar d,
                                                             scalar grad_omega_tilde_normsqr, scalar dot_grad_k_grad_omega_tilde,
                                                             const Matrix3x3 &velocity_gradient) const
            {
                //
                // RHS of the SST k and omega_tilde equations.
                //
                // NOTE: since we're not employing a formulation with artificial pressure, one must
                // also add (-k_source_term) to the RHS of the energy equation!
                //
                // NOTE: when we take omega_tilde = ln(omega), the source term of the omega equation
                // changes a little with respect to the one in  https://turbmodels.larc.nasa.gov/sst.html.
                //

                // blending of the k-omega (_1) and k-epsilon (_2) constants
                if (k_clipped <= min_k) {
                    dot_grad_k_grad_omega_tilde = 0.;
                }
                const auto F1_ = F1(rho, k_clipped, omega, mu_molecular, d, dot_grad_k_grad_omega_tilde);
                const auto beta = F1_ * beta_1 + (1. - F1_) * beta_2;
                const auto gamma = F1_ * gamma_1 + (1. - F1_) * gamma_2;
                const auto sigma_w = F1_ * sigma_w1 + (1. - F1_) * sigma_w2;

                const auto taut_sym = compressible_Navier_Stokes::stress_tensor(mu_turb, 0., velocity_gradient);
                const auto P = dot(Matrix3x3{ taut_sym[0], taut_sym[1], taut_sym[2],
                                              taut_sym[1], taut_sym[3], taut_sym[4],
                                              taut_sym[2], taut_sym[4], taut_sym[5] }, velocity_gradient) + stress_tensor_bulk_correction(rho, k_clipped) * velocity_gradient.trace();

                const auto k_destruction = beta_star * omega * rho * k_clipped;
                const auto k_production = ternary_constexpr<limit_k_production>(std::min(P, k_production_limit_factor * k_destruction), P);

                const auto omega_tilde_production = gamma * rho / std::max(omega * mu_turb, eps) *
                                                    ternary_constexpr<limit_omega_tilde_production>(ternary_constexpr<limit_k_production>(k_production,
                                                                                                                                          std::min(P, k_production_limit_factor * k_destruction)),
                                                                                                    P);

                const auto omega_tilde_destruction = beta * rho * omega;
                const auto cross_diffusion_term = 2. * (1. - F1_) * rho * sigma_w2 / omega * dot_grad_k_grad_omega_tilde;

                const auto omega_gradient_sqr_term = ternary_constexpr<use_log_omega>((mu_molecular + sigma_w * mu_turb) * grad_omega_tilde_normsqr, 0.);

                return std::make_pair(k_production - k_destruction,
                                      (omega_tilde_production - omega_tilde_destruction) * ternary_constexpr<use_log_omega>(1., omega) + cross_diffusion_term + omega_gradient_sqr_term);

            }


            constexpr_ scalar F1(scalar rho, scalar k_clipped, scalar omega,
                                 scalar mu_molecular, scalar d,
                                 scalar dot_grad_k_clipped_grad_omega_tilde) const
            {
                //
                // Returns the blending factor that mixes the k-omega and
                // k-epsilon models, yielding Menter's SST k-omega model.
                //

                // for regions too close to walls, we directly enforce the k-omega model
                if (d <= kw_wall_distance) {
                    return 1.;
                }

                const auto arg1_ = arg1(rho, k_clipped, omega,
                                        mu_molecular,
                                        1. / d,
                                        dot_grad_k_clipped_grad_omega_tilde);

                return std::tanh(arg1_ * arg1_ * arg1_ * arg1_);

            }

            constexpr_ scalar arg1(scalar rho, scalar k_clipped, scalar omega,
                                   scalar mu_molecular, scalar inv_d,
                                   scalar dot_grad_k_clipped_grad_omega_tilde) const
            {
                const auto cross_diffusion_factor = 2. * rho * sigma_w2;
                const auto CD_kw = std::max(cross_diffusion_factor * dot_grad_k_clipped_grad_omega_tilde / ternary_constexpr<use_log_omega>(1., omega), min_CD_kw);

                return std::min(arg2<false>(rho, k_clipped, omega, mu_molecular, inv_d), 2. * cross_diffusion_factor * k_clipped / CD_kw * inv_d * inv_d);

            }

            constexpr_ scalar F2(scalar rho, scalar k_clipped, scalar omega,
                                 scalar mu_molecular, scalar d) const
            {
                const auto arg2_ = arg2<true>(rho, k_clipped, omega, mu_molecular, 1. / d);
                return std::tanh(arg2_ * arg2_);
            }

            template<bool times_two = false>
            constexpr_ scalar arg2(scalar rho, scalar k_clipped, scalar omega,
                                   scalar mu_molecular, scalar inv_d) const
            {
                constexpr scalar fac = times_two ? 2. : 1.;
                const auto inv_omega_d = inv_d / omega;
                return std::max(fac * std::sqrt(k_clipped) / beta_star * inv_omega_d, nu_arg2_factor * (mu_molecular / rho) * inv_omega_d * inv_d);
            }


        private:

            constexpr_ scalar turbulent_viscosity_impl(scalar rho, scalar k_clipped, scalar omega,
                                                       scalar mu_molecular,
                                                       scalar d, scalar S) const
            {
				if (std::abs(a1 * omega - F2(rho, k_clipped, omega, mu_molecular, d) * S) < 0.5) {
				    return rho *  k_clipped / (0.5 * (a1 * omega + F2(rho, k_clipped, omega, mu_molecular, d) * S));
				}

                return rho * a1 * k_clipped / std::max(a1 * omega, F2(rho, k_clipped, omega, mu_molecular, d) * S);
            }


            static constexpr scalar stress_tensor_bulk_correction(scalar rho, scalar k_clipped)
            {
                //
                // The clipped version is used to calculate the k-production term
                //

                return stress_tensor_bulk_correction(rho * k_clipped);
            }


        };


        template<Riemann_formula chosen_Riemann_formula,
                 gradient_method chosen_gradient_method,
                 splitform_method chosen_averaging_formula,
                 bool nondimensional,
                 typename ThermoType>
        class SST_Riemann_solver : public compressible_Navier_Stokes::Riemann_solver<chosen_Riemann_formula, chosen_gradient_method, chosen_averaging_formula, nondimensional, ThermoType>
        {
            //
            // Riemann solver for the compressible RANS-SST system.
            //
            // The numerical flux for the k and omega_tilde equations will have the typical 1D
            // advection form, Fstar = flux_average - 0.5 * lambda * abs(flux_jacob) * state_jump ,
            // where lambda = 0. for central fluxes and lambda = 1. for upwind fluxes.
            //

        public:

            using base_type = compressible_Navier_Stokes::Riemann_solver<chosen_Riemann_formula, chosen_gradient_method, chosen_averaging_formula, nondimensional, ThermoType>;
            using contraflux_star_type = SST_state::contraflux_type;


            using base_type::base_type;


        protected:

            contraflux_star_type advection_flux_star(const SST_state &q_m, const SST_state &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {
                // Euler term
                const auto Fstar_Euler = base_type::advection_flux_star(q_m, q_p, n, tan1, tan2);

                // SST terms, classic 1D advection formula
                const auto &rhou_n = Fstar_Euler[0];
                const auto inv_rho_m = 1. / q_m.rho();
                const auto inv_rho_p = 1. / q_p.rho();
                const auto k_m = q_m.rhok() * inv_rho_m;
                const auto k_p = q_p.rhok() * inv_rho_p;
                const auto omega_tilde_m = q_m.rhoomega_tilde() * inv_rho_m;
                const auto omega_tilde_p = q_p.rhoomega_tilde() * inv_rho_p;

                const auto k_avg = 0.5 * (k_m + k_p);
                const auto omega_tilde_avg = 0.5 * (omega_tilde_m + omega_tilde_p);

                auto Fstar_SST_k = rhou_n * k_avg;
                auto Fstar_SST_omega_tilde = rhou_n * omega_tilde_avg;

                if_constexpr (base_type::chosen_Riemann_formula != Riemann_formula::central) {
                    // we'll use upwind except when we've also selected central fluxes
                    // for the Euler part.
                    const auto k_jump = k_p - k_m;
                    const auto omega_tilde_jump = omega_tilde_p - omega_tilde_m;
                    const auto mid_abs_rhou_n = 0.5 * std::abs(rhou_n);
                    Fstar_SST_k -= mid_abs_rhou_n * k_jump;
                    Fstar_SST_omega_tilde -= mid_abs_rhou_n * omega_tilde_jump;

                }

                return contraflux_star_type{ Fstar_Euler, Fstar_SST_k, Fstar_SST_omega_tilde };

            }


        };


    }


}


#endif
