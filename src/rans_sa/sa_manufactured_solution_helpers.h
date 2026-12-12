#ifndef _NAIVEDG_SA_MANUFACTURED_SOLUTION_HELPERS_H_
#define _NAIVEDG_SA_MANUFACTURED_SOLUTION_HELPERS_H_
#pragma once


#include "threed/manufactured_solution_helpers.h"
#include "rans_sa/sa_model.h"


//
// Defines a Manufactured_solution_helper to father manusols for the RANS-Spalart-Allmaras system.
// It also defines children that actually implement the manusols.
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        template<typename WallDistanceField,
                 bool uses_SA_negative_extension,
                 typename Child,
                 typename ThermoType>
        class SA_manufactured_solution_helper : compressible_Navier_Stokes::Manufactured_solution_helper<Child, ThermoType>
        {
            //
            // The helper for the RANS-Spalart-Allmaras system. Since manusols are only practical for 100% periodic boundary conditions,
            // wall distances are supplied through an artificial "wall distance field", whose only purpose is to excite that part of the
            // equations...
            //
            // NOTE: if SAneg_extension = true, we'll employ the negative extension of the model.
            //

        public:

            using base_type = compressible_Navier_Stokes::Manufactured_solution_helper<Child, ThermoType>;
            using typename base_type::thermo_type;

            static constexpr bool neglect_other_source_terms = false;
            using SA_model_type = SA_model<uses_SA_negative_extension>;


            struct state_inputs : base_type::state_inputs
            {
                scalar nu_tilde{ 0. };
            };

            struct source_inputs : base_type::source_inputs
            {
                scalar nu_tilde{ 0. };
                scalar dnu_tilde_dt{ 0. };
                Vector3d grad_nu_tilde{ 0. };
                Vector3d lapla_nu_tilde{ 0. };

            };


        protected:

            SA_manufactured_solution_helper(WallDistanceField wdf, const SA_model_type &model_, const thermo_type &thermo) :
                base_type(thermo), _wall_distance_field{ wdf }, _model{ model_ } {}


        public:

            SA_state state(const Vector3d &coords, scalar t) const
            {
                // the child manusol provides the data
                const auto s = static_cast<const Child *>(this)->get_state_inputs(coords, t);

                return state_SA(s);

            }

            SA_state source(const Vector3d &coords, scalar t) const
            {
                // the child manusol provides the data
                const auto s = static_cast<const Child *>(this)->get_source_inputs(coords, t);

                // fetch the wall distance at the point where we're going to calculate the manusol's
                // source term, from the _wall_distance_field
                const auto d = _wall_distance_field(coords.x(), coords.y(), coords.z());

                return source_SA(s, d);

            }


        private:

            template<typename StateOrSourceInputs>
            SA_state state_SA(const StateOrSourceInputs &s) const
            {
                // state for the Navier-Stokes part
                const auto q_NS = this->state_NS(s);

                return SA_state{ q_NS, s.rho * s.nu_tilde };

            }

            SA_state source_SA(const source_inputs &s, scalar d) const
            {
                //
                // NOTE: input "d" is the wall distance of the current element's common grid node
                //

                // complete NS+SA state
                const auto q = state_SA(s);


                // manufactured source term for the Navier-Stokes part (with non-turbulent mu and kappa)
                auto S_NS = this->source_NS(s);


                // temperature
                const auto grad_T = this->temperature_gradient(q, s.grad_rho, s.grad_E, s.grad_vel);
                const auto laplacian_T = sum(this->temperature_lapla(q, grad_T,
                                                                     s.grad_rho, s.grad_vel,
                                                                     s.lapla_rho, s.lapla_E, s.lapla_vel));


                // turbulent mu and kappa (viscous mu and kappa are constant, remember), and their gradients:
                // they are the terms from SA that influence the NS part
                const auto mu_molecular = this->_thermo.viscosity(q);
                const auto grad_mu_molecular = this->viscosity_gradient(this->_thermo.temperature(q), grad_T);
#ifdef _MSC_VER
                scalar mu_turb, kappa_turb;
                Vector3d grad_mu_turb, grad_kappa_turb;
                std::tie(mu_turb, kappa_turb, grad_mu_turb, grad_kappa_turb)
#else
                const auto [mu_turb, kappa_turb, grad_mu_turb, grad_kappa_turb]
#endif
                    = SA_turbulent_mu_and_kappa(q, s, mu_molecular, grad_mu_molecular);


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

                const auto lambda_turb = (-2. / 3.) * mu_turb;
                const auto div_vel = s.grad_vel.trace();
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


                // right-hand-side of SA (include the creation term)
                constexpr bool calculate_creation_term = true;
                const auto grad_nu_tilde_normsqr = dot(s.grad_nu_tilde, s.grad_nu_tilde);
                const auto Omega = 2. * this->vorticity_vector_norm(s);
                const auto rhs_SA = _model.template source_term<calculate_creation_term>(q.rho(), q.rhonu_tilde(), grad_nu_tilde_normsqr,
                                                                                         dot(s.grad_rho, s.grad_nu_tilde), mu_molecular, d, Omega);


                // final source term of the SA equation
                const auto div_diffusion = SA_equation_diffusion_divergence(q, s, grad_nu_tilde_normsqr, mu_molecular, grad_mu_molecular);
                const auto S_rhonu_tilde = (s.drho_dt * s.nu_tilde + s.dnu_tilde_dt * s.rho) + q.rhonu_tilde() * div_vel + dot(s.grad_rho, s.vel) * s.nu_tilde +
                                           dot(s.grad_nu_tilde, s.vel) * s.rho - (div_diffusion + rhs_SA);


                return SA_state{ S_NS, S_rhonu_tilde };

            }


            constexpr_ std::tuple<scalar, scalar, Vector3d, Vector3d> SA_turbulent_mu_and_kappa(const SA_state &q, const source_inputs &s,
                                                                                                scalar mu_molecular, const Vector3d &grad_mu_molecular) const
            {
                //
                // Calculates mu_turb, kappa_turb and their gradients. Returns [mu_turb; kappa_turb; grad_mu_turb; grad_kappa_turb]
                //

                // values:
                const auto cp_nd = ternary_constexpr<thermo_type::nondimensional>(this->_thermo.cp_hat(q), this->_thermo.cp(q));
#ifdef _MSC_VER
                scalar mu_turb, kappa_turb;
                std::tie(mu_turb, kappa_turb)
#else
                const auto [mu_turb, kappa_turb]
#endif
                    = _model.turbulence_coefficients(q.rhonu_tilde(), mu_molecular, cp_nd);


                // gradients:
                Vector3d grad_mu_turb{ 0. };
                Vector3d grad_kappa_turb{ 0. };
                if (q.rhonu_tilde() > 0.) {
                    scalar X;
                    Vector3d grad_X;
                    std::tie(X, grad_X) = X_and_grad_X(q, s, mu_molecular, grad_mu_molecular);

                    const auto fv1 = _model.fv1(X);

                    const auto X2 = X * X;
                    const auto inv_denom = 1. / (X2 * X + _model.cv1_cube);
                    const auto dfv1_dX = 3. * X2 * _model.cv1_cube * inv_denom * inv_denom;
                    const auto grad_fv1 = dfv1_dX * grad_X;

                    grad_mu_turb = s.grad_rho * s.nu_tilde * fv1 + q.rho() * (s.grad_nu_tilde * fv1 + s.nu_tilde * grad_fv1);

                    grad_kappa_turb = grad_mu_turb / _model.Prandtl_turb * cp_nd;

                }

                return std::make_tuple(mu_turb, kappa_turb, grad_mu_turb, grad_kappa_turb);

            }


            template<bool UseSAneg = uses_SA_negative_extension,
                     typename std::enable_if_t<!UseSAneg>* = nullptr>
            constexpr_ scalar SA_equation_diffusion_divergence(const SA_state &q, const source_inputs &s, scalar grad_nu_tilde_normsqr,
                                                               scalar mu_molecular, const Vector3d &grad_mu_molecular) const
            {
                // the divergence of the diffusion flux when we do not use the negative extension of the model
                const auto laplacian_nu_tilde = sum(s.lapla_nu_tilde);

                return ((mu_molecular + q.rhonu_tilde()) * laplacian_nu_tilde +
                    dot(s.grad_rho, s.grad_nu_tilde) * s.nu_tilde + dot(grad_mu_molecular, s.grad_nu_tilde) +
                    s.rho * grad_nu_tilde_normsqr) / _model.sigma;

            }

            template<bool UseSAneg = uses_SA_negative_extension,
                     typename std::enable_if_t<UseSAneg>* = nullptr>
            constexpr_ scalar SA_equation_diffusion_divergence(const SA_state &q, const source_inputs &s, scalar grad_nu_tilde_normsqr,
                                                               scalar mu_molecular, const Vector3d &grad_mu_molecular) const
            {
                 // the divergence of the diffusion flux when we use the negative extension of the model
                if (q.rhonu_tilde() >= 0.) {
                    return SA_equation_diffusion_divergence<false>(q, s, grad_nu_tilde_normsqr, mu_molecular, grad_mu_molecular);
                }
                else {

                    // we have the fn term
                    scalar X;
                    Vector3d grad_X;
                    std::tie(X, grad_X) = X_and_grad_X(q, s, mu_molecular, grad_mu_molecular);

                    const auto fn = _model.fn(q.rhonu_tilde() / mu_molecular);

                    const auto X2 = X * X;
                    const auto inv_denom = 1. / (_model.cn1 - X2 * X);
                    const auto dfn_dX = 6. * X2 * _model.cn1 * inv_denom * inv_denom;
                    const auto grad_fn = dfn_dX * grad_X;

                    const auto laplacian_nu_tilde = sum(s.lapla_nu_tilde);

                    return ((mu_molecular + fn * q.rhonu_tilde()) * laplacian_nu_tilde +
                        dot(s.grad_rho, s.grad_nu_tilde) * s.nu_tilde * fn +
                        s.rho * grad_nu_tilde_normsqr * fn + dot(grad_mu_molecular, s.grad_nu_tilde) +
                        dot(grad_fn, s.grad_nu_tilde) * q.rhonu_tilde()) / _model.sigma;

                }

            }


            static constexpr_ std::tuple<scalar, Vector3d> X_and_grad_X(const SA_state &q, const source_inputs &s,
                                                                        scalar mu_molecular, const Vector3d &grad_mu_molecular)
            {
                const auto inv_mu_molecular = 1. / mu_molecular;

                const auto dX_dnu_tilde = q.rho() * inv_mu_molecular;
                const auto dX_drho = s.nu_tilde * inv_mu_molecular;
                const auto dX_dmu_molecular = -q.rhonu_tilde()  * inv_mu_molecular * inv_mu_molecular;

                const auto X = q.rhonu_tilde() * inv_mu_molecular;
                const auto grad_X = dX_drho * s.grad_rho + dX_dnu_tilde * s.grad_nu_tilde + dX_dmu_molecular * grad_mu_molecular;

                return std::make_tuple(X, grad_X);

            }


            // data members
            const WallDistanceField _wall_distance_field;
            const SA_model_type _model;


        };


        template<typename WallDistanceField,
                 bool uses_SA_negative_extension = false,
                 typename ThermoType = Ideal_gas_thermo<Constant_viscosity_law, true>>
        class Manusol_test_SA : public SA_manufactured_solution_helper<WallDistanceField, uses_SA_negative_extension,
                                                                       Manusol_test_SA<WallDistanceField, uses_SA_negative_extension, ThermoType>, ThermoType>
        {
            //
            // A manufactured solution to test the RANS-Spalart-Allmaras system
            //
            //   rho      = 2. + 0.1 * sin(pi * (x + y + z - 2 * t)),
            //   E        = rho^2,
            //   u        = rho - 1.,
            //   v        = 2. * rho - 4.,
            //   w        = -3 * rho + 5.,
            //   nu_tilde = nufac * (2 * n + 0.1 * cos(pi * (x + y + z - 2 * t)))
            //
            // thus keeping div(vel) = 0, like everyone recommends. If
            // SAneg_extension = true, n = 0 and nu_tilde can be negative. Else,
            // n = 1, and we'll have nu_tilde > 0 always. nufac is a factor that
            // should be adjusted so that the necessary sample time to run the
            // simulation is reasonable.
            //

        public:

            friend class SA_manufactured_solution_helper<WallDistanceField, uses_SA_negative_extension, Manusol_test_SA, ThermoType>;
            using base_type = SA_manufactured_solution_helper<WallDistanceField, uses_SA_negative_extension, Manusol_test_SA, ThermoType>;
            using typename base_type::thermo_type;
            using typename base_type::state_inputs;
            using typename base_type::source_inputs;
            using typename base_type::SA_model_type;


            Manusol_test_SA(WallDistanceField wdf, const SA_model_type &model_, const thermo_type &thermo) :
                base_type(wdf, model_, thermo) {}


        private:

            static constexpr scalar nufac = 1.;

            state_inputs get_state_inputs(const Vector3d &coords, scalar t) const
            {
                const auto phase_ = phase(coords, t);

                state_inputs s;

                s.rho = rho(std::sin(phase_));
                s.E = s.rho * s.rho;
                s.vel = velocity(s.rho);
                s.nu_tilde = nu_tilde(std::cos(phase_));

                return s;

            }

            source_inputs get_source_inputs(const Vector3d &coords, scalar t) const
            {
                const auto phase_ = phase(coords, t);
                const auto sphase = std::sin(phase_);
                const auto cphase = std::cos(phase_);

                source_inputs s;

                s.rho = rho(sphase);
                s.E = s.rho * s.rho;
                s.vel = velocity(s.rho);
                s.nu_tilde = nu_tilde(cphase);


                s.drho_dt = -0.2 * pi * cphase;
                s.dE_dt = 2. * s.rho * s.drho_dt;
                s.dvel_dt = Vector3d{ s.drho_dt, 2 * s.drho_dt, -3 * s.drho_dt };
                s.dnu_tilde_dt = 0.2 * pi * sphase * nufac;


                s.grad_rho = 0.1 * pi * cphase;
                s.grad_E = 2. * s.rho * s.grad_rho;
                s.grad_vel = Matrix3x3(s.grad_rho,
                    2 * s.grad_rho,
                    -3 * s.grad_rho);
                s.grad_nu_tilde = -0.1 * pi * sphase * nufac;


                s.lapla_rho = -pi * pi * 0.1 * sphase;
                s.lapla_E = 2. * (s.rho * s.lapla_rho + s.grad_rho * s.grad_rho);
                s.lapla_vel = Matrix3x3(s.lapla_rho,
                                        2. * s.lapla_rho,
                                        -3. * s.lapla_rho);
                s.lapla_nu_tilde = -0.1 * pi * pi * cphase * nufac;


                // velocity cross-second-derivatives (we only need some of them for RANS-SA)
                const auto d2rho_d2any = s.lapla_rho[0];

                s.crossderivs2_vel.d2u_dxdy = d2rho_d2any;
                s.crossderivs2_vel.d2u_dxdz = d2rho_d2any;

                s.crossderivs2_vel.d2v_dxdy = 2. * d2rho_d2any;
                s.crossderivs2_vel.d2v_dydz = 2. * d2rho_d2any;

                s.crossderivs2_vel.d2w_dxdz = -3. * d2rho_d2any;
                s.crossderivs2_vel.d2w_dydz = -3. * d2rho_d2any;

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

            static scalar nu_tilde(scalar cos_phase)
            {
                return nufac * (0.1 * cos_phase + static_cast<scalar>(!uses_SA_negative_extension) * 2.);
            }

        };


    }


}


#endif

