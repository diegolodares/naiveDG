#ifndef _NAIVEDG_SST_MANUFACTURED_SOLUTION_HELPERS_H_
#define _NAIVEDG_SST_MANUFACTURED_SOLUTION_HELPERS_H_
#pragma once


#include "threed/manufactured_solution_helpers.h"
#include "rans_sst/sst_thermo.h"
#include "rans_sst/sst_model.h"


//
// Manusol helper to solve the RANS-SST system with an ideal gas:
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        template<typename WallDistanceField,
                 typename Child,
                 typename ThermoType>
        class SST_manufactured_solution_helper : compressible_Navier_Stokes::Manufactured_solution_helper<Child, ThermoType>
        {
            //
            // The helper for the RANS-SST system. Since manusols are only practical for 100% periodic boundary conditions,
            // wall distances are supplied through an artificial "wall distance field", whose only purpose is to excite that part of the
            // equations...
            //
            // NOTE: ThermoType MUST be a classic thermo that DOES NOT take turbulent kinetic energy into account, NOT and SST thermo.
            //

        public:

            using base_type = compressible_Navier_Stokes::Manufactured_solution_helper<Child, ThermoType>;
            using typename base_type::thermo_type;

            static constexpr bool neglect_other_source_terms = false;
            static constexpr bool use_log_omega = SST_state::use_log_omega;

            using SST_model_type = SST_model;


            static_assert(!is_SST_thermo<thermo_type>::value, "naiveDG::SST_manufactured_solution_helper: the thermo_type used for this manusol helper MUST be a Navier-Stokes classic one.");


            struct state_inputs : base_type::state_inputs
            {
                scalar k{ 0. };
                scalar omega_tilde{ 0. };
            };

            struct k_omega_tilde_crossderivs2
            {
                // helper struct to gather the k and omega_tilde cross-second
                // derivatives that appear in the equations
                scalar d2k_dxdy{ 0. };
                scalar d2k_dxdz{ 0. };
                scalar d2k_dydz{ 0. };

                scalar d2omega_tilde_dxdy{ 0. };
                scalar d2omega_tilde_dxdz{ 0. };
                scalar d2omega_tilde_dydz{ 0. };

            };

            struct source_inputs : base_type::source_inputs
            {
                scalar k{ 0. };
                scalar dk_dt{ 0. };
                Vector3d grad_k{ 0. };
                Vector3d lapla_k{ 0. };

                scalar omega_tilde{ 0. };
                scalar domega_tilde_dt{ 0. };
                Vector3d grad_omega_tilde{ 0. };
                Vector3d lapla_omega_tilde{ 0. };

                k_omega_tilde_crossderivs2 crossderivs2_k_omega_tilde;

            };


        protected:

            SST_manufactured_solution_helper(WallDistanceField wdf, const SST_model_type &model_, const thermo_type &thermo) :
                base_type(thermo), _wall_distance_field{ wdf }, _model{ model_ } {}


        public:

            SST_state state(const Vector3d &coords, scalar t) const
            {
                // the child manusol provides the data
                const auto s = static_cast<const Child *>(this)->get_state_inputs(coords, t);

                return state_SST(s);

            }

            SST_state source(const Vector3d &coords, scalar t) const
            {
                // the child manusol provides the data
                const auto s = static_cast<const Child *>(this)->get_source_inputs(coords, t);

                // fetch the wall distance at the point where we're going to calculate the manusol's
                // source term, from the _wall_distance_field
                const auto d = _wall_distance_field(coords.x(), coords.y(), coords.z());

                return source_SST(s, d);

            }


        private:

            template<typename StateOrSourceInputs>
            SST_state state_SST(const StateOrSourceInputs &s) const
            {
                //
                // Remember that the specified "s" always provides E_total. From "s" we construct a state
                // that can have either E_total or the classic E_NS.
                //

                const auto rhok = s.rho * s.k;
                if_constexpr (SST_state::state_is_E_total) {
                    return SST_state{ s.rho, s.rho * s.vel.x(), s.rho * s.vel.y(), s.rho * s.vel.z(), s.E, rhok, s.rho * s.omega_tilde };
                }
                else {
                    return SST_state{ s.rho, s.rho * s.vel.x(), s.rho * s.vel.y(), s.rho * s.vel.z(), s.E - rhok, rhok, s.rho * s.omega_tilde };
                }

            }

            SST_state source_SST(const source_inputs &s, scalar d) const
            {
                //
                // NOTE: input "d" is the wall distance of the current element's common grid node
                //

                // edit the input energy to get the pure-NS part, without turbulent kinetic energy
                const auto rhok = s.rho * s.k;
                const auto drhok_dt = s.drho_dt * s.k + s.dk_dt * s.rho;
                const auto grad_rhok = s.grad_rho * s.k + s.grad_k * s.rho;
                const auto lapla_rhok = s.lapla_rho * s.k + s.lapla_k * s.rho + 2. * (s.grad_rho * s.grad_k);

                auto s_nok = typename base_type::source_inputs(); // Visual Studio 2105 does not let us do aggregate initialization here...
                s_nok.rho = s.rho;
                s_nok.E = s.E - rhok; // the specified "s" always has E_total (see state_SST())
                s_nok.vel = s.vel;
                s_nok.drho_dt = s.drho_dt;
                s_nok.dE_dt = s.dE_dt - drhok_dt;
                s_nok.dvel_dt = s.dvel_dt;
                s_nok.grad_rho = s.grad_rho;
                s_nok.grad_E = s.grad_E - grad_rhok;
                s_nok.grad_vel = s.grad_vel;
                s_nok.lapla_rho = s.lapla_rho;
                s_nok.lapla_E = s.lapla_E - lapla_rhok;
                s_nok.lapla_vel = s.lapla_vel;
                s_nok.crossderivs2_vel = s.crossderivs2_vel;

                auto S_NS = this->source_NS(s_nok);


                // add the turbulent kinetic part of the energy advection flux and time derivative
                // to finally retrieve the correct total energy form (an E that includes rho * k)
                const auto div_vel = s.grad_vel.trace();
                const auto div_velrhok = div_vel * rhok + dot(grad_rhok, s.vel);
                S_NS.E() += drhok_dt + div_velrhok;


                // add the turbulent kinetic part to the momentum and energy diffusion flux to get the
                // (2. / 3.) * rho * k term of the stress tensor
                S_NS.rhou() += (2. / 3.) * grad_rhok.x();
                S_NS.rhov() += (2. / 3.) * grad_rhok.y();
                S_NS.rhow() += (2. / 3.) * grad_rhok.z();
                S_NS.E() += (2. / 3.) * div_velrhok;


                // to calculate temperature we must again remove the turbulent kinetic components from the energy
                const auto q_nok = compressible_Navier_Stokes::State{ s_nok.rho, s_nok.rho * s_nok.vel.x(), s_nok.rho * s_nok.vel.y(), s_nok.rho * s_nok.vel.z(), s_nok.E };
                const auto grad_T = this->temperature_gradient(q_nok, s_nok.grad_rho, s_nok.grad_E, s_nok.grad_vel);
                const auto laplacian_T = sum(this->temperature_lapla(q_nok, grad_T,
                                                                     s_nok.grad_rho, s_nok.grad_vel,
                                                                     s_nok.lapla_rho, s_nok.lapla_E, s_nok.lapla_vel));


                // turbulent mu and kappa (viscous mu and kappa are constant, remember), and their gradients:
                // they are terms from SST that also influence the NS part
                const auto mu_molecular = this->_thermo.viscosity(q_nok); // remember to use q_nok here!!
                const auto grad_mu_molecular = this->viscosity_gradient(this->_thermo.temperature(q_nok), grad_T);
                const auto k_clipped = _model.k_clipped(s.k);
                const auto grad_k_clipped = (s.k > _model.min_k) ? s.grad_k : Vector3d{ 0. };
                const auto omega = _model.omega(s.omega_tilde);
                const auto cp_nd = ternary_constexpr<thermo_type::nondimensional>(this->_thermo.cp_hat(q_nok), this->_thermo.cp(q_nok));
#ifdef _MSC_VER
                scalar mu_turb, kappa_turb;
                Vector3d grad_mu_turb, grad_kappa_turb;
                std::tie(mu_turb, kappa_turb, grad_mu_turb, grad_kappa_turb)
#else
                const auto[mu_turb, kappa_turb, grad_mu_turb, grad_kappa_turb]
#endif
                    = SST_turbulent_mu_and_kappa(s,
                                                 k_clipped, grad_k_clipped,
                                                 omega, d,
                                                 mu_molecular, grad_mu_molecular,
                                                 cp_nd);


                // Add the turbulent mu and kappa to the NS source (energy and momentum):
                //
                //                tau = tau_NS + tau_turb,
                //
                // with
                //
                //        tau_turb = -2 / 3 * mu_turb * div(vel) + mu_turb * (grad(vel) + grad(vel)^t),
                //
                // so it is like tau_NS but with mu = mu_turb and lambda = -2 / 3 * mu_turb. Also,
                // remember that div(scalar * Matrix) = scalar * div(Matrix) + Matrix * grad(scalar).
                //
                // NOTE: we have already added the 2 / 3 * rho * k term (see code above), so the "taus" we're talking about
                // here don't have it.

                const auto lambda_turb = (-2. / 3.) * mu_turb;
                Matrix3x3 tau_bulk, tau_strain;
                std::tie(tau_bulk, tau_strain) = this->viscous_stress_tensor_parts(div_vel, s.grad_vel);
                const auto grad_lambda_turb = (-2. / 3) * grad_mu_turb;
                const auto div_tau_turb = this->viscous_stress_tensor_divergence(lambda_turb, tau_bulk, mu_turb, tau_strain,
                                                                                 s.lapla_vel, s.crossderivs2_vel,
                                                                                 grad_lambda_turb, grad_mu_turb);

                S_NS.rhou() -= div_tau_turb.x();
                S_NS.rhov() -= div_tau_turb.y();
                S_NS.rhow() -= div_tau_turb.z();


                const auto tau_turb = this->viscous_stress_tensor(lambda_turb, tau_bulk, mu_turb, tau_strain);
                const auto turbulent_viscous_work_term = dot(s.vel, div_tau_turb) + dot(s.grad_vel, tau_turb);
                const auto turbulent_heat_term = kappa_turb * laplacian_T + dot(grad_T, grad_kappa_turb);

                S_NS.E() -= (turbulent_viscous_work_term + turbulent_heat_term);


                // we finally add the k-diffusion flux to the energy source term to finish with the first 5 RANS equations
                const auto div_diffusion = SST_equations_diffusion_divergence(s,
                                                                              k_clipped, grad_k_clipped,
                                                                              omega, d,
                                                                              mu_turb, grad_mu_turb,
                                                                              mu_molecular, grad_mu_molecular);
                S_NS.E() -= div_diffusion.first;


                // right-hand-side of SST
                const auto rhs_SST = _model.source_term(s.rho, k_clipped, omega,
                                                        mu_molecular, mu_turb,
                                                        d,
                                                        dot(s.grad_omega_tilde, s.grad_omega_tilde), dot(s.grad_k, s.grad_omega_tilde),
                                                        s.grad_vel);


                // final source terms for the k and omega_tilde equations
                const auto S_rhok = drhok_dt + div_velrhok - (div_diffusion.first + rhs_SST.first);
                const auto S_rhoomega_tilde = (s.drho_dt * s.omega_tilde + s.domega_tilde_dt * s.rho) + (s.rho * s.omega_tilde * div_vel + dot(s.grad_rho, s.vel) * s.omega_tilde +
                                              dot(s.grad_omega_tilde, s.vel) * s.rho) - (div_diffusion.second + rhs_SST.second);

                return SST_state{ S_NS, S_rhok, S_rhoomega_tilde };

            }


            constexpr_ std::tuple<scalar, scalar, Vector3d, Vector3d> SST_turbulent_mu_and_kappa(const source_inputs &src_inputs,
                                                                                                 scalar k_clipped, const Vector3d &grad_k_clipped,
                                                                                                 scalar omega, scalar d,
                                                                                                 scalar mu_molecular, const Vector3d &grad_mu_molecular,
                                                                                                 scalar cp_nd) const
            {
                //
                // Calculates mu_turb, kappa_turb and their gradients. Returns [mu_turb; kappa_turb; grad_mu_turb; grad_kappa_turb]
                //


                // values
                const auto S = std::sqrt(2. * base_type::strain_tensor_sumsqr(src_inputs));
#ifdef _MSC_VER
                scalar mu_turb, kappa_turb;
                std::tie(mu_turb, kappa_turb)
#else
                const auto [mu_turb, kappa_turb]
#endif
                    = _model.turbulence_coefficients(src_inputs.rho, src_inputs.k, src_inputs.omega_tilde, mu_molecular, d, S, cp_nd);


                // gradients
                Vector3d grad_mu_turb{ 0. };
                Vector3d grad_kappa_turb{ 0. };
                if (d > _model.kw_wall_distance && k_clipped > 0.) {
                    const auto F2 = _model.F2(src_inputs.rho, k_clipped, omega,
                                              mu_molecular, d);
                    const auto SF2 = S * F2;

                    const auto rhok_clipped = src_inputs.rho * k_clipped;
                    const auto grad_rhok_clipped = src_inputs.grad_rho * k_clipped + grad_k_clipped * src_inputs.rho;

                    if (std::abs(_model.a1 * omega - SF2) < 0.5) {
                             const auto arg2 = _model.template arg2<true>(src_inputs.rho, k_clipped, omega, mu_molecular, 1. / d);
                             const auto ch = std::cosh(arg2 * arg2);
                             const auto grad_F2 = 2. * arg2 / (ch * ch) * grad_arg2(src_inputs,
                                                                                    k_clipped, grad_k_clipped,
                                                                                    omega, d,
                                                                                    mu_molecular, grad_mu_molecular);

                             const auto grad_S = grad_strain_magnitude(S, src_inputs);
                             const auto SF3 = 0.5 * (_model.a1 * omega + SF2);
                             const auto grad_SF3 = 0.5 * (_model.a1 * src_inputs.grad_omega_tilde * ternary_constexpr<use_log_omega>(omega, 1.) + grad_S * F2 + grad_F2 * S);

                             grad_mu_turb = _model.a1 * (grad_rhok_clipped - rhok_clipped * grad_SF3 / SF3) / SF3;

					}
                    else {
                         if (_model.a1 * omega >= SF2) {
                             grad_mu_turb = grad_rhok_clipped / omega - rhok_clipped / omega * src_inputs.grad_omega_tilde / ternary_constexpr<use_log_omega>(1., omega);

                         }
                         else {
                             const auto arg2 = _model.template arg2<true>(src_inputs.rho, k_clipped, omega, mu_molecular, 1. / d);
                             const auto ch = std::cosh(arg2 * arg2);
                             const auto grad_F2 = 2. * arg2 / (ch * ch) * grad_arg2(src_inputs,
                                                                                    k_clipped, grad_k_clipped,
                                                                                    omega, d,
                                                                                    mu_molecular, grad_mu_molecular);

                             const auto grad_S = grad_strain_magnitude(S, src_inputs);

                             const auto grad_SF2 = grad_S * F2 + grad_F2 * S;

                             grad_mu_turb = _model.a1 * (grad_rhok_clipped - rhok_clipped * grad_SF2 / SF2) / SF2;

                         }
                    }

                    grad_kappa_turb = grad_mu_turb / _model.Prandtl_turb * cp_nd;

                }

                return std::make_tuple(mu_turb, kappa_turb, grad_mu_turb, grad_kappa_turb);

            }


            constexpr_ std::pair<scalar, scalar> SST_equations_diffusion_divergence(const source_inputs &src_inputs,
                                                                                    scalar k_clipped, const Vector3d &grad_k_clipped,
                                                                                    scalar omega, scalar d,
                                                                                    scalar mu_turb, const Vector3d &grad_mu_turb,
                                                                                    scalar mu_molecular, const Vector3d &grad_mu_molecular) const
            {
                const auto dot_grad_k_clipped_grad_omega_tilde = dot(grad_k_clipped, src_inputs.grad_omega_tilde);
                const auto F1 = _model.F1(src_inputs.rho, k_clipped, omega, mu_molecular, d, dot_grad_k_clipped_grad_omega_tilde);

                const auto sigma_k = F1 * _model.sigma_k1 + (1. - F1) * _model.sigma_k2;
                const auto sigma_w = F1 * _model.sigma_w1 + (1. - F1) * _model.sigma_w2;

                Vector3d grad_F1{ 0. };
                if (d > _model.kw_wall_distance) {
                    const auto arg1 = _model.arg1(src_inputs.rho, k_clipped, omega,
                                                  mu_molecular, 1. / d,
                                                  dot_grad_k_clipped_grad_omega_tilde);

                    const auto arg1_cube = arg1 * arg1 * arg1;
                    const auto ch = std::cosh(arg1_cube * arg1);
                    grad_F1 = 4. *  arg1_cube / (ch * ch) * grad_arg1(src_inputs,
                                                                      k_clipped, grad_k_clipped,
                                                                      omega, d,
                                                                      dot_grad_k_clipped_grad_omega_tilde,
                                                                      mu_molecular, grad_mu_molecular);

                }

                const auto grad_sigma_k = (_model.sigma_k1 - _model.sigma_k2) * grad_F1;
                const auto grad_sigma_w = (_model.sigma_w1 - _model.sigma_w2) * grad_F1;

                // k-equation (k-clipped goes only in sigma)
                const auto laplacian_k = sum(src_inputs.lapla_k);
                const auto div_diff_k = dot(grad_mu_molecular, src_inputs.grad_k) + sigma_k * dot(grad_mu_turb, src_inputs.grad_k) +
                                        mu_turb * dot(grad_sigma_k, src_inputs.grad_k) + (mu_molecular + sigma_k * mu_turb) * laplacian_k;

                // omega_tilde equation
                const auto laplacian_omega_tilde = sum(src_inputs.lapla_omega_tilde);
                const auto div_diff_omega_tilde = dot(grad_mu_molecular, src_inputs.grad_omega_tilde) + sigma_w * dot(grad_mu_turb, src_inputs.grad_omega_tilde) +
                    mu_turb * dot(grad_sigma_w, src_inputs.grad_omega_tilde) + (mu_molecular + sigma_w * mu_turb) * laplacian_omega_tilde;


                return std::make_pair(div_diff_k, div_diff_omega_tilde);

            }


            constexpr_ Vector3d grad_arg1(const source_inputs &src_inputs,
                                          scalar k_clipped, const Vector3d &grad_k_clipped,
                                          scalar omega, scalar d,
                                          scalar dot_grad_k_clipped_grad_omega_tilde,
                                          scalar mu_molecular, const Vector3d &grad_mu_molecular) const
            {
                const auto CD_factor = 2. * src_inputs.rho * _model.sigma_w2;
                const auto CD_kw_a = CD_factor * dot_grad_k_clipped_grad_omega_tilde / ternary_constexpr<use_log_omega>(1., omega);
                const auto CD_kw = std::max(CD_kw_a, _model.min_CD_kw);

                const auto f = 4. * _model.sigma_w2 / (d * d * CD_kw);
                const auto rhok_clipped = src_inputs.rho * k_clipped;
                const auto arg1_a = _model.template arg2<false>(src_inputs.rho, k_clipped, omega, mu_molecular, 1. / d);
                const auto arg1_b = f * rhok_clipped;

                if (arg1_a < arg1_b) {
                    return grad_arg2<false>(src_inputs,
                                            k_clipped, grad_k_clipped,
                                            omega, d,
                                            mu_molecular, grad_mu_molecular);
                }
                else {
                    Vector3d grad_CD_kw{ 0. };
                    if (CD_kw_a > _model.min_CD_kw) {
                        const auto &c = src_inputs.crossderivs2_k_omega_tilde;

                        const auto grad_grad_k_clipped = (src_inputs.k > _model.min_k) ? Matrix3x3{ src_inputs.lapla_k.x(), c.d2k_dxdy, c.d2k_dxdz,
                                                                                                    c.d2k_dxdy, src_inputs.lapla_k.y(), c.d2k_dydz,
                                                                                                    c.d2k_dxdz, c.d2k_dydz, src_inputs.lapla_k.z() } :
                                                                                          Matrix3x3::zeros();

                        const auto grad_grad_omega_tilde = Matrix3x3{ src_inputs.lapla_omega_tilde.x(), c.d2omega_tilde_dxdy, c.d2omega_tilde_dxdz,
                                                                      c.d2omega_tilde_dxdy, src_inputs.lapla_omega_tilde.y(), c.d2omega_tilde_dydz,
                                                                      c.d2omega_tilde_dxdz, c.d2omega_tilde_dydz, src_inputs.lapla_omega_tilde.z() };

                        if_constexpr (use_log_omega) {
                            grad_CD_kw = CD_kw_a / src_inputs.rho * src_inputs.grad_rho +
                                         CD_factor * (grad_grad_k_clipped * src_inputs.grad_omega_tilde + grad_grad_omega_tilde * grad_k_clipped);
                        }
                        else {
                            grad_CD_kw = (CD_kw_a / src_inputs.rho) * src_inputs.grad_rho - (CD_kw_a / omega) * src_inputs.grad_omega_tilde +
                                         CD_factor * (grad_grad_k_clipped * src_inputs.grad_omega_tilde + grad_grad_omega_tilde * grad_k_clipped);
                        }

                    }

                    return f * (src_inputs.grad_rho * k_clipped + grad_k_clipped * src_inputs.rho - rhok_clipped / CD_kw * grad_CD_kw);

                }

            }


            template<bool times_two = false>
            constexpr_ Vector3d grad_arg2(const source_inputs &src_inputs,
                                          scalar k_clipped, const  Vector3d &grad_k_clipped,
                                          scalar omega, scalar d,
                                          scalar mu_molecular, const Vector3d &grad_mu_molecular) const
            {
                constexpr scalar fac = times_two ? 2. : 1.;

                const auto arg2_a = fac * std::sqrt(k_clipped) / (_model.beta_star * omega * d);
                const auto arg2_b = _model.nu_arg2_factor * mu_molecular / (src_inputs.rho * omega * d * d);

                if (arg2_a >= arg2_b) {
                    return fac * std::sqrt(k_clipped) / (2. * omega * _model.beta_star * d) * (grad_k_clipped / k_clipped - 2. * src_inputs.grad_omega_tilde / ternary_constexpr<use_log_omega>(1., omega));
                }
                else {
                    return _model.nu_arg2_factor / (d * d * src_inputs.rho * omega) * (grad_mu_molecular - mu_molecular * src_inputs.grad_omega_tilde / ternary_constexpr<use_log_omega>(1., omega) - mu_molecular / src_inputs.rho * src_inputs.grad_rho);
                }

            }


            static constexpr_ Vector3d grad_strain_magnitude(scalar S, const source_inputs &src_inputs)
            {
                //
                // grad(S) = grad(sqrt(2 * s_ij * s_ij)); s = strain tensor = 0.5 * (grad(vel) + grad(vel)^T)
                //

                if (S < eps) {
                    return Vector3d{ 0. };
                }


                const auto s11 = src_inputs.grad_vel.xx(); // du_dx
                const auto s22 = src_inputs.grad_vel.yy(); // dv_dy
                const auto s33 = src_inputs.grad_vel.zz(); // dw_dz

                const auto s12 = 0.5 * (src_inputs.grad_vel.xy() + src_inputs.grad_vel.yx()); // 0.5 * (du_dy + dv_dx)
                const auto s13 = 0.5 * (src_inputs.grad_vel.xz() + src_inputs.grad_vel.zx()); // 0.5 * (du_dz + dw_dx)
                const auto s23 = 0.5 * (src_inputs.grad_vel.yz() + src_inputs.grad_vel.zy()); // 0.5 * (dv_dz + dw_dy)

                const auto grad_s11 = Vector3d{ src_inputs.lapla_vel.xx(),               // d2u_d2x
                                                src_inputs.crossderivs2_vel.d2u_dxdy,    // d2u_dxdy
                                                src_inputs.crossderivs2_vel.d2u_dxdz };  // d2u_dxdz

                const auto grad_s22 = Vector3d{ src_inputs.crossderivs2_vel.d2v_dxdy,   // d2v_dxdy
                                                src_inputs.lapla_vel.yy(),              // d2v_d2y
                                                src_inputs.crossderivs2_vel.d2v_dydz }; // d2v_dydz

                const auto grad_s33 = Vector3d{ src_inputs.crossderivs2_vel.d2w_dxdz,   // d2w_dxdz
                                                src_inputs.crossderivs2_vel.d2w_dydz,   // d2w_dydz
                                                src_inputs.lapla_vel.zz() };            // d2w_d2z

                const auto grad_s12 = 0.5 * Vector3d{ src_inputs.crossderivs2_vel.d2u_dxdy + src_inputs.lapla_vel.yx(),              // 0.5 * (d2u_dxdy + d2v_d2x)
                                                      src_inputs.lapla_vel.xy() + src_inputs.crossderivs2_vel.d2v_dxdy,              // 0.5 * (d2u_d2y + d2v_dxdy)
                                                      src_inputs.crossderivs2_vel.d2u_dydz + src_inputs.crossderivs2_vel.d2v_dxdz }; // 0.5 * (d2u_dydz + dv_dxdz)

                const auto grad_s13 = 0.5 * Vector3d{ src_inputs.crossderivs2_vel.d2u_dxdz + src_inputs.lapla_vel.zx(),              // 0.5 * (d2u_dxdz * d2w_d2x)
                                                      src_inputs.crossderivs2_vel.d2u_dydz + src_inputs.crossderivs2_vel.d2w_dxdy,   // 0.5 * (d2u_dydz + d2w_dxdy)
                                                      src_inputs.lapla_vel.xz() + src_inputs.crossderivs2_vel.d2w_dxdz };            // 0.5 * (d2u_d2z + d2w_dxdz)

                const auto grad_s23 = 0.5 * Vector3d{ src_inputs.crossderivs2_vel.d2v_dxdz + src_inputs.crossderivs2_vel.d2w_dxdy,   // 0.5 * (d2v_dxdz + d2w_dxdy)
                                                      src_inputs.crossderivs2_vel.d2v_dydz + src_inputs.lapla_vel.zy(),              // 0.5 * (d2v_dydz + d2w_d2y)
                                                      src_inputs.lapla_vel.yz() + src_inputs.crossderivs2_vel.d2w_dydz };            // 0.5 * (d2v_d2z + d2w_dydz)

                return 2.* (s11 * grad_s11 + s22 * grad_s22 + s33 * grad_s33 + 2. * (s12 * grad_s12 + s13 * grad_s13 + s23 * grad_s23)) / S;

            }


            // data members
            const WallDistanceField _wall_distance_field;
            const SST_model_type _model;


        };


        template<typename WallDistanceField,
                 typename ThermoType = Ideal_gas_thermo<Constant_viscosity_law, true>>
        class Manusol_test_SST : public SST_manufactured_solution_helper<WallDistanceField,
                                                                         Manusol_test_SST<WallDistanceField, ThermoType>, ThermoType>
        {
            //
            // A manufactured solution to test the RANS-SST system
            //
            //   rho         = 2. + 0.1 * sin(pi * (x + y + z - 2 * t)),
            //   E_total     = rho^2,
            //   u           = rho - 1.,
            //   v           = 2. * rho - 4.,
            //   w           = -3 * rho + 5.,
            //   k           = kfac * (2 + 0.1 * cos(pi * (x + y + z - 2 * t))),
            //
            //   if (use_log_omega) omega_tilde = omegafac * ln(3 + 0.1 * sin(2 * pi * (x + y + z - 2 * t))),
            //   else omega_tilde == omega = omegafac * (3 + 0.1 * sin(2 * pi * (x + y + z - 2 * t)).
            //
            // thus keeping div(vel) = 0, like everyone recommends. kfac and
            // omegafac are factors that should be adjusted so that the necessary
            // sample time to run the simulation is reasonable.
            //

        public:

            friend class SST_manufactured_solution_helper<WallDistanceField, Manusol_test_SST, ThermoType>;
            using base_type = SST_manufactured_solution_helper<WallDistanceField, Manusol_test_SST, ThermoType>;
            using typename base_type::thermo_type;
            using typename base_type::state_inputs;
            using typename base_type::source_inputs;
            using typename base_type::SST_model_type;

            static constexpr auto use_log_omega = base_type::use_log_omega;


            Manusol_test_SST(WallDistanceField wdf, const SST_model_type &model_, const thermo_type &thermo) :
                base_type(wdf, model_, thermo) {}


        private:

            static constexpr scalar kfac = 1.0;
            static constexpr scalar omegafac = 1.0;

            state_inputs get_state_inputs(const Vector3d &coords, scalar t) const
            {
                const auto phase_ = phase(coords, t);
                const auto cos_phase = std::cos(phase_);
                const auto sin_phase = std::sin(phase_);

                state_inputs s;

                s.rho = rho(sin_phase);
                s.E = s.rho * s.rho;
                s.vel = velocity(s.rho);
                s.k = k(cos_phase);
                s.omega_tilde = omega_tilde(sin_phase, cos_phase);

                return s;

            }

            source_inputs get_source_inputs(const Vector3d &coords, scalar t) const
            {
                const auto phase_ = phase(coords, t);
                const auto sin_phase = std::sin(phase_);
                const auto cos_phase = std::cos(phase_);
                const auto cos_2phase = cos_phase * cos_phase - sin_phase * sin_phase;
                const auto sin_2phase = 2. * cos_phase * sin_phase;


                source_inputs s;

                s.rho = rho(sin_phase);
                s.E = s.rho * s.rho;
                s.vel = velocity(s.rho);
                s.k = k(cos_phase);
                s.omega_tilde = omega_tilde(sin_phase, cos_phase);

                s.drho_dt = -0.2 * pi * cos_phase;
                s.dE_dt = 2. * s.rho * s.drho_dt;
                s.dvel_dt = Vector3d{ s.drho_dt, 2 * s.drho_dt, -3 * s.drho_dt };
                s.dk_dt = 0.2 * pi * sin_phase * kfac;
                s.domega_tilde_dt = ternary_constexpr<use_log_omega>(-0.4 * pi / omega(sin_phase, cos_phase) * cos_2phase * omegafac,
                                                                     -0.4 * pi * cos_2phase * omegafac);


                s.grad_rho = 0.1 * pi * cos_phase;
                s.grad_E = 2. * s.rho * s.grad_rho;
                s.grad_vel = Matrix3x3(s.grad_rho,
                                   2 * s.grad_rho,
                                   -3 * s.grad_rho);
                s.grad_k = -0.1 * pi * sin_phase * kfac;
                s.grad_omega_tilde = ternary_constexpr<use_log_omega>(0.2 * pi / omega(sin_phase, cos_phase) * cos_2phase * omegafac,
                                                                      0.2 * pi * cos_2phase * omegafac);


                s.lapla_rho = -pi * pi * 0.1 * sin_phase;
                s.lapla_E = 2. * (s.rho * s.lapla_rho + s.grad_rho * s.grad_rho);
                s.lapla_vel = Matrix3x3(s.lapla_rho,
                                        2. * s.lapla_rho,
                                        -3. * s.lapla_rho);
                s.lapla_k = -0.1 * pi * pi * cos_phase * kfac;
                s.lapla_omega_tilde = ternary_constexpr<use_log_omega>(-0.4 * pi * pi / omega(sin_phase, cos_phase) * (sin_2phase + 0.1 * cos_2phase * cos_2phase / omega(sin_phase, cos_phase)) * omegafac,
                                                                       -0.4 * pi * pi * sin_2phase * omegafac);


                // velocity cross-second-derivatives (for RANS-SST we need all of them)
                const auto d2rho_d2any = s.lapla_rho[0];

                s.crossderivs2_vel.d2u_dxdy = d2rho_d2any;
                s.crossderivs2_vel.d2u_dxdz = d2rho_d2any;
                s.crossderivs2_vel.d2u_dydz = d2rho_d2any;

                s.crossderivs2_vel.d2v_dxdy = 2. * d2rho_d2any;
                s.crossderivs2_vel.d2v_dxdz = 2. * d2rho_d2any;
                s.crossderivs2_vel.d2v_dydz = 2. * d2rho_d2any;

                s.crossderivs2_vel.d2w_dxdy = -3. * d2rho_d2any;
                s.crossderivs2_vel.d2w_dxdz = -3. * d2rho_d2any;
                s.crossderivs2_vel.d2w_dydz = -3. * d2rho_d2any;


                // k and omega_tilde cross-second-derivatives
                const auto d2k_d2any = s.lapla_k[0];
                s.crossderivs2_k_omega_tilde.d2k_dxdy = d2k_d2any;
                s.crossderivs2_k_omega_tilde.d2k_dxdz = d2k_d2any;
                s.crossderivs2_k_omega_tilde.d2k_dydz = d2k_d2any;

                const auto d2omega_tilde_d2any = s.lapla_omega_tilde[0];
                s.crossderivs2_k_omega_tilde.d2omega_tilde_dxdy = d2omega_tilde_d2any;
                s.crossderivs2_k_omega_tilde.d2omega_tilde_dxdz = d2omega_tilde_d2any;
                s.crossderivs2_k_omega_tilde.d2omega_tilde_dydz = d2omega_tilde_d2any;


                return s;

            }


            static scalar phase(const Vector3d &coords, scalar t)
            {
                return pi * (coords.x() + coords.y() + coords.z() - 2. * t);
            }

            static scalar rho(scalar sin_phase)
            {
                return 2. + 0.1 * sin_phase;
            }

            static Vector3d velocity(scalar rho)
            {
                return Vector3d{ rho - 1., 2. * rho - 4., -3. * rho + 5. };
            }

            static scalar k(scalar cos_phase)
            {
                return kfac * (2. + 0.1 * cos_phase);
            }

            static scalar omega_tilde(scalar sin_phase, scalar cos_phase)
            {
                return ternary_constexpr<use_log_omega>(omegafac * std::log(omega(sin_phase, cos_phase)), omegafac * omega(sin_phase, cos_phase));
            }

            static scalar omega(scalar sin_phase, scalar cos_phase)
            {
                return 3. + 0.2 * sin_phase * cos_phase;
            }


        };


    }


}


#endif
