#ifndef _NAIVEDG_MANUFACTURED_SOLUTION_HELPERS_H_
#define _NAIVEDG_MANUFACTURED_SOLUTION_HELPERS_H_
#pragma once


#include "references.h"
#include "threed/thermo.h"
#include "threed/states.h"


//
// Defines the Manufactured_solution_helper class, which eases the implementation
// of manufactured solutions. Should be used in conjunction with the
// Manufactured_element class (see "elements.h"). The file also defines classes that
// inherit from Manufactured_solution_helper and implement the actual manusols.
//


namespace naiveDG
{
    namespace compressible_Navier_Stokes
    {
        template<typename Child,
            typename ThermoType>
        class Manufactured_solution_helper
        {
            //
            // Calculates a manufactured solution that is specified by Child. At each timestep,
            // Child should provide the input data (state variables and their derivatives). After this,
            // the class will calculate the final source term that we need to add to our equations
            // (see class Manufactured_element).
            //

        protected:

            using thermo_type = ThermoType;


            // enforce constant zeta & kappa
            static_assert(thermo_type::second_viscosity_is_constant &&
                          thermo_type::thermal_conductivity_is_constant,
                          "naiveDG::Manufactured_solution_helper: second viscosity and thermal conductivity MUST be constant "
                          "for this manusol to work!");


            struct state_inputs
            {
                // inputs that Child must fill to calculate the manufactured state
                scalar rho{ 0. };
                scalar E{ 0. };
                Vector3d vel{ 0. };

            };

            struct velocity_crossderivs2
            {
                // helper struct to gather the velocity cross-second
                // derivatives that appear in the NS equations
                scalar d2u_dxdy{ 0. };
                scalar d2u_dxdz{ 0. };

                scalar d2v_dxdy{ 0. };
                scalar d2v_dydz{ 0. };

                scalar d2w_dxdz{ 0. };
                scalar d2w_dydz{ 0. };

                // we also put these ones, that don't appear in NS but may
                // be important for RANS
                scalar d2u_dydz{ 0. };
                scalar d2v_dxdz{ 0. };
                scalar d2w_dxdy{ 0. };

            };

            struct source_inputs
            {
                // inputs that Child must fill to calculate the manufactured source term
                scalar rho{ 0. };
                scalar E{ 0. };
                Vector3d vel{ 0. };

                scalar drho_dt{ 0. };
                scalar dE_dt{ 0. };
                Vector3d dvel_dt{ 0. };

                Vector3d grad_rho{ 0. };
                Vector3d grad_E{ 0. };
                Matrix3x3 grad_vel{ 0. };

                // density lapla, defined as [d2rho / d2x; d2rho / d2y; d2rho / d2z], the
                // laplacian is given by its sum
                Vector3d lapla_rho{ 0. };

                // total energy lapla, defined as [d2E / d2x; d2E / d2y; d2E / d2z], the
                // laplacian is given by its sum
                Vector3d lapla_E{ 0. };

                // velocity lapla, defined as [d2u / d2x, d2u / d2y, d2u / d2z; ...
                //                             d2v / d2x, d2v / d2y, d2v / d2z; ...
                //                             d2w / d2x, d2w / d2y, d2w / d2z],
                // the laplacian is given by the sum of its columns
                Matrix3x3 lapla_vel{ 0. };

                velocity_crossderivs2 crossderivs2_vel;

            };


            Manufactured_solution_helper(const thermo_type &thermo) :
                _thermo{ thermo } {}


        public:

            State state(const Vector3d &coords, scalar t) const
            {
                // the child manusol provides the data
                const auto s = static_cast<const Child *>(this)->get_state_inputs(coords, t);

                return state_NS(s);

            }

            State source(const Vector3d &coords, scalar t) const
            {
                // the child manusol provides the data
                const auto s = static_cast<const Child *>(this)->get_source_inputs(coords, t);

                return source_NS(s);

            }


        protected:

            template<typename Inputs>
            State state_NS(const Inputs &s) const
            {
                // state from manusol variables
                return State{ s.rho, s.rho * s.vel.x(), s.rho * s.vel.y(), s.rho * s.vel.z(), s.E };
            }

            template<typename Inputs>
            State source_NS(const Inputs &s) const
            {
                // continuity source. Remember that
                // div(rho * vel) = rho * div(vel) + vel^T * grad(rho)
                const auto div_vel = s.grad_vel.trace();

                const auto S_rho = s.drho_dt + s.rho * div_vel + dot(s.vel, s.grad_rho);


                // momentum source (constant mu and lambda). Remember that
                // div(rho * vel * vel^t) = rho * grad(vel) * vel + div(rho * vel) * vel
                const auto q = state_NS(s);
                const auto grad_p = pressure_gradient(q, s.grad_rho, s.grad_E, s.grad_vel);

                const auto mu = _thermo.viscosity(q);
                const auto zeta = _thermo.second_viscosity(q);
                const auto lambda = zeta - (2. / 3.) * mu;
                Matrix3x3 tau_bulk, tau_strain;
                std::tie(tau_bulk, tau_strain) = viscous_stress_tensor_parts(div_vel, s.grad_vel);

                const auto grad_T = temperature_gradient(q, s.grad_rho, s.grad_E, s.grad_vel);
                const auto grad_mu = viscosity_gradient(_thermo.temperature(q), grad_T);
                constexpr auto grad_zeta = Vector3d{ 0. };
                const auto grad_lambda = grad_zeta - (2. / 3.) * grad_mu;
                const auto div_tau = viscous_stress_tensor_divergence(lambda, tau_bulk, mu, tau_strain,
                                                                      s.lapla_vel, s.crossderivs2_vel,
                                                                      grad_lambda, grad_mu);

                const auto S_rhovel = s.rho * (s.dvel_dt + s.grad_vel * s.vel) + s.vel * S_rho + grad_p - div_tau;


                // energy source. Remember that div(tau * vel) = vel^T * div(tau^T) + grad(vel) : tau^T, but we know
                // that tau^T == tau.
                const auto tau = viscous_stress_tensor(lambda, tau_bulk, mu, tau_strain);
                const auto viscous_work_term = dot(s.vel, div_tau) + dot(s.grad_vel, tau);

                const auto laplacian_T = sum(temperature_lapla(q, grad_T, s.grad_rho, s.grad_vel, s.lapla_rho, s.lapla_E, s.lapla_vel));
                constexpr auto grad_kappa = Vector3d{ 0. };
                const auto heat_term = _thermo.thermal_conductivity(q) * laplacian_T + dot(grad_T, grad_kappa);

                const auto p = _thermo.pressure(q);

                const auto S_E = s.dE_dt + dot(s.grad_E + grad_p, s.vel) + (s.E + p) * div_vel - viscous_work_term - heat_term;


                return State{ S_rho, S_rhovel.x(), S_rhovel.y(), S_rhovel.z(), S_E };

            }

            template<typename StateType>
            Vector3d pressure_gradient(const StateType &q, const Vector3d &grad_rho, const Vector3d &grad_E, const Matrix3x3 &grad_vel) const
            {
                // pressure gradient, obtained from the energy relationship
                const auto dp_dvel = _thermo.dpressure_dvelocity(q);
                const auto dp_dE = _thermo.dpressure_dtotal_energy(q);
                const auto dp_drho = _thermo.dpressure_ddensity(q);

                return dp_dE * grad_E + dp_drho * grad_rho + dp_dvel * grad_vel;

            }


            template<typename StateType>
            Vector3d temperature_gradient(const StateType &q,
                                          const Vector3d &grad_rho, const Vector3d &grad_E, const Matrix3x3 &grad_vel) const
            {
                const auto dE_drho = _thermo.dtotal_energy_ddensity(q);
                const auto inv_dE_dT = 1. / _thermo.dtotal_energy_dtemperature(q);
                const auto dE_dvel = _thermo.dtotal_energy_dvelocity(q);

                return temperature_gradient(grad_rho, grad_E, grad_vel, dE_drho, inv_dE_dT, dE_dvel);

            }

            static Vector3d temperature_gradient(const Vector3d &grad_rho, const Vector3d &grad_E, const Matrix3x3 &grad_vel,
                                                 scalar dE_drho, scalar inv_dE_dT, const Vector3d &dE_dvel)
            {
                return (grad_E - dE_drho * grad_rho - dE_dvel * grad_vel) * inv_dE_dT;
            }

            template<typename StateType>
            Vector3d temperature_lapla(const StateType &q,
                                       const Vector3d &grad_T, const Vector3d &grad_rho, const Matrix3x3 &grad_vel,
                                       const Vector3d &lapla_rho, const Vector3d &lapla_E, const Matrix3x3 &lapla_vel) const
            {
                //
                // Temperature lapla, defined as [d2T / d2x; d2T / d2y; d2T / d2z], the Laplacian is the sum of this vector.
                //

                const auto dE_drho = _thermo.dtotal_energy_ddensity(q);
                const auto inv_dE_dT = 1. / _thermo.dtotal_energy_dtemperature(q);
                const auto dE_dvel = _thermo.dtotal_energy_dvelocity(q);

                const auto d2E_d2rho = _thermo.d2total_energy_d2density(q);
                const auto d2E_d2T = _thermo.d2total_energy_d2temperature(q);
                const auto d2E_d2vel = _thermo.d2total_energy_d2velocity(q);
                const auto d2E_drhodT = _thermo.d2total_energy_ddensity_dtemperature(q);
                const auto d2E_drhodvel = _thermo.d2total_energy_ddensity_dvelocity(q);
                const auto d2E_dTdvel = _thermo.d2total_energy_dtemperature_dvelocity(q);

                const auto dvel_dx = Vector3d{ grad_vel.xx(), grad_vel.yx(), grad_vel.zx() };
                const auto dvel_dy = Vector3d{ grad_vel.xy(), grad_vel.yy(), grad_vel.zy() };
                const auto dvel_dz = Vector3d{ grad_vel.xz(), grad_vel.yz(), grad_vel.zz() };
                const auto vel_term = Vector3d{ dot(dvel_dx, d2E_d2vel * dvel_dx), dot(dvel_dy, d2E_d2vel * dvel_dy), dot(dvel_dz, d2E_d2vel * dvel_dz) };

                return (lapla_E - (dE_drho * lapla_rho + dE_dvel * lapla_vel +
                    d2E_d2T * grad_T * grad_T + d2E_d2rho * grad_rho * grad_rho + vel_term +
                    2. * (d2E_drhodT * grad_rho * grad_T + (d2E_dTdvel * grad_vel) * grad_T + (d2E_drhodvel * grad_vel) * grad_rho))) * inv_dE_dT;

            }


            template<typename... Args,
                     typename TT = thermo_type,
                     typename std::enable_if_t<std::is_same<typename TT::viscosity_law_type, Constant_viscosity_law>::value>* = nullptr>
            static Vector3d viscosity_gradient(const Args&...)
            {
                return Vector3d{ 0. };
            }

            template<typename TT = thermo_type,
                     typename std::enable_if_t<std::is_same<typename TT::viscosity_law_type, Sutherland_viscosity_law>::value>* = nullptr>
            Vector3d viscosity_gradient(scalar T, const Vector3d &grad_T) const
            {
                const auto T_plus_S = T + _thermo.viscosity_law().S();
                return _thermo.viscosity_law().C1() * std::sqrt(T) / T_plus_S * ((3. / 2.) - T / T_plus_S) * grad_T;
            }


            static Matrix3x3 viscous_stress_tensor(scalar lambda, const Matrix3x3 &tau_bulk, scalar mu, const Matrix3x3 &tau_strain)
            {
                // viscous stress tensor:
                // tau = lambda * tau_bulk + mu * tau_strain
                // tau_bulk = div(vel) * eye(3)
                // tau_strain = grad(vel) + grad(vel)^T

                return lambda * tau_bulk + mu * tau_strain;

            }

            static std::pair<Matrix3x3, Matrix3x3> viscous_stress_tensor_parts(scalar div_vel, const Matrix3x3 &grad_vel)
            {
                // viscous stress tensor:
                // tau = lambda * tau_bulk + mu * tau_strain
                // tau_bulk = div(vel) * eye(3)
                // tau_strain = grad(vel) + grad(vel)^T

                return std::make_pair(tau_bulk(div_vel), tau_strain(grad_vel));
            }

            static Vector3d viscous_stress_tensor_divergence(scalar lambda, const Matrix3x3 &tau_bulk, scalar mu, const Matrix3x3 &tau_strain,
                                                             const Matrix3x3 &lapla_vel, const velocity_crossderivs2 &c,
                                                             const Vector3d &grad_lambda, const Vector3d &grad_mu)
            {
                // viscous stress tensor divergence:
                // tau = lambda * tau_bulk + mu * tau_strain
                // tau_bulk = div(vel) * eye(3)
                // tau_strain = grad(vel) + grad(vel)^T
                // div_tau = div(tau_bulk) * lambda + tau_bulk * grad(lambda) + div(tau_strain) * mu + tau_strain * grad(mu)

                return div_tau_bulk(lapla_vel, c) * lambda + tau_bulk * grad_lambda + div_tau_strain(lapla_vel, c) * mu + tau_strain * grad_mu;

            }

            static Matrix3x3 tau_bulk(scalar div_vel)
            {
                // viscous stress tensor:
                // tau = lambda * tau_bulk + mu * tau_strain
                // tau_bulk = div(vel) * eye(3)
                // tau_strain = grad(vel) + grad(vel)^T

                return div_vel * Matrix3x3::eye();

            }

            static Matrix3x3 tau_strain(const Matrix3x3 &grad_vel)
            {
                // viscous stress tensor:
                // tau = lambda * tau_bulk + mu * tau_strain
                // tau_bulk = div(vel) * eye(3)
                // tau_strain = grad(vel) + grad(vel)^T

                return grad_vel + grad_vel.t();

            }

            static Vector3d div_tau_bulk(const Matrix3x3 &lapla_vel, const velocity_crossderivs2 &c)
            {
                // viscous stress tensor divergence:
                // tau = lambda * tau_bulk + mu * tau_strain
                // tau_bulk = div(vel) * eye(3)
                // tau_strain = grad(vel) + grad(vel)^T
                // div_tau = div(tau_bulk) * lambda + tau_bulk * grad(lambda) + div(tau_strain) * mu + tau_strain * grad(mu)

                return Vector3d{ lapla_vel.xx() + c.d2v_dxdy + c.d2w_dxdz,
                                 lapla_vel.yy() + c.d2u_dxdy + c.d2w_dydz,
                                 lapla_vel.zz() + c.d2u_dxdz + c.d2v_dydz };
            }

            static Vector3d div_tau_strain(const Matrix3x3 &lapla_vel, const velocity_crossderivs2 &c)
            {
                // viscous stress tensor divergence:
                // tau = lambda * tau_bulk + mu * tau_strain
                // tau_bulk = div(vel) * eye(3)
                // tau_strain = grad(vel) + grad(vel)^T
                // div_tau = div(tau_bulk) * lambda + tau_bulk * grad(lambda) + div(tau_strain) * mu + tau_strain * grad(mu)

                return Vector3d{ 2. * lapla_vel.xx() + lapla_vel.xy() + lapla_vel.xz() + c.d2v_dxdy + c.d2w_dxdz,
                                 2. * lapla_vel.yy() + lapla_vel.yx() + lapla_vel.yz() + c.d2u_dxdy + c.d2w_dydz,
                                 2. * lapla_vel.zz() + lapla_vel.zx() + lapla_vel.zy() + c.d2u_dxdz + c.d2v_dydz };
            }


            static scalar vorticity_vector_norm(const source_inputs &s)
            {
                //
                // Returns the norm of the vorticity vector, defined as
                //
                //               vorticity_vector = [dw_dy - dv_dz; ...
                //                                   du_dz - dw_dx; ...
                //                                   dv_dx - du_dy] * 0.5,
                //
                // such that crossmat(vorticity_vector) = Omega, which is the vorticity_matrix, whose formula is
                //
                //                Omega_ij = 0.5 * (dvel_i / dx_j - dvel_j / dx_i)
                //
                // NOTE: not used in NS, but useful for RANS, so I'll put it here as a protected member.
                //

                const auto &dw_dy = s.grad_vel.zy();
                const auto &dv_dz = s.grad_vel.yz();
                const auto &du_dz = s.grad_vel.xz();
                const auto &dw_dx = s.grad_vel.zx();
                const auto &dv_dx = s.grad_vel.yx();
                const auto &du_dy = s.grad_vel.xy();

                const auto omega_x = 0.5 * (dw_dy - dv_dz);
                const auto omega_y = 0.5 * (du_dz - dw_dx);
                const auto omega_z = 0.5 * (dv_dx - du_dy);
                return std::sqrt(omega_x * omega_x + omega_y * omega_y + omega_z * omega_z);

            }

            static scalar strain_tensor_sumsqr(const source_inputs &s)
            {
                //
                // Returns the sum of the squares of the elements of the symmetric strain tensor
                //
                //    S = 0.5 * (grad(vel) + grad(vel)^T)
                //
                // NOTE: not used in NS, but useful for RANS, so I'll put it here as a protected member.
                //

                const auto &du_dx = s.grad_vel.xx();
                const auto &du_dy = s.grad_vel.xy();
                const auto &du_dz = s.grad_vel.xz();

                const auto &dv_dx = s.grad_vel.yx();
                const auto &dv_dy = s.grad_vel.yy();
                const auto &dv_dz = s.grad_vel.yz();

                const auto &dw_dx = s.grad_vel.zx();
                const auto &dw_dy = s.grad_vel.zy();
                const auto &dw_dz = s.grad_vel.zz();

                const auto &S_xx = du_dx;
                const auto &S_yy = dv_dy;
                const auto &S_zz = dw_dz;
                const auto S_xy = 0.5 * (du_dy + dv_dx);
                const auto S_xz = 0.5 * (du_dz + dw_dx);
                const auto S_yz = 0.5 * (dv_dz + dw_dy);

                return S_xx * S_xx + S_yy * S_yy + S_zz * S_zz + 2. * (S_xy * S_xy + S_xz * S_xz + S_yz * S_yz);

            }


            // data members
            const thermo_type _thermo;


        };


        template<typename ThermoType = Ideal_gas_thermo<Constant_viscosity_law, true>>
        class Manusol_Kopriva_Gassner_paper : public Manufactured_solution_helper<Manusol_Kopriva_Gassner_paper<ThermoType>, ThermoType>
        {
            //
            // The manufactured solution from Gassner & Kopriva's splitforms paper:
            //
            //   rho = 2. + 0.1 * sin(pi * (x + y + z - 2 * t)),
            //   E = rho^2,
            //   u = v = w = 1.
            //

        public:

            friend class Manufactured_solution_helper<Manusol_Kopriva_Gassner_paper, ThermoType>;
            using base_type = Manufactured_solution_helper<Manusol_Kopriva_Gassner_paper, ThermoType>;
            using typename base_type::thermo_type;
            using typename base_type::state_inputs;
            using typename base_type::source_inputs;

            static constexpr bool neglect_other_source_terms = true; // to enforce that the manufactured source term will be the
                                                                     // only one applied to the system we'll solve


            Manusol_Kopriva_Gassner_paper(const thermo_type &thermo) : base_type(thermo) {}


        private:

            state_inputs get_state_inputs(const Vector3d &coords, scalar t) const
            {
                const auto phase_ = phase(coords, t);

                state_inputs s;

                s.rho = rho(std::sin(phase_));
                s.E = s.rho * s.rho;
                s.vel = 1.;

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
                s.vel = 1.;

                s.drho_dt = -0.2 * pi * cphase;
                s.dE_dt = 2. * s.rho * s.drho_dt;

                s.grad_rho = 0.1 * pi * cphase;
                s.grad_E = 2. * s.rho * s.grad_rho;

                s.lapla_rho = -pi * pi * 0.1 * sphase;
                s.lapla_E = 2. * (s.rho * s.lapla_rho + s.grad_rho * s.grad_rho);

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


        };


        template<typename ThermoType = Ideal_gas_thermo<Constant_viscosity_law, true>>
        class Manusol_test_NS : public Manufactured_solution_helper<Manusol_test_NS<ThermoType>, ThermoType>
        {
            //
            // A manufactured solution to test the compressible Navier-Stokes system
            //
            //   rho = 2. + 0.1 * sin(pi * (x + y + z - 2 * t)),
            //   E = rho^2,
            //   u = rho - 1.,
            //   v = 2. * rho - 4.,
            //   w = -3 * rho + 5.,
            //
            // thus keeping div(vel) = 0, like everyone recommends. When using
            // this solution with a "physical" Riemann solver (Roe, etc),
            // one should check that the initial condition does not represent
            // unnatural states (negative pressures, etc). Alternatively,
            // one can always use the central Riemann solver, who does not
            // care about this. mu and kappa can be for example = 0.1.
            //

        public:

            friend class Manufactured_solution_helper<Manusol_test_NS, ThermoType>;
            using base_type = Manufactured_solution_helper<Manusol_test_NS, ThermoType>;
            using typename base_type::thermo_type;
            using typename base_type::state_inputs;
            using typename base_type::source_inputs;


            static constexpr bool neglect_other_source_terms = true; // to enforce that the manufactured source term will be the
                                                                     // only one applied to the system we'll solve


            Manusol_test_NS(const thermo_type &thermo) : base_type(thermo) {}


        private:

            state_inputs get_state_inputs(const Vector3d &coords, scalar t) const
            {
                const auto phase_ = phase(coords, t);

                state_inputs s;

                s.rho = rho(std::sin(phase_));
                s.E = s.rho * s.rho;
                s.vel = velocity(s.rho);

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

                s.drho_dt = -0.2 * pi * cphase;
                s.dE_dt = 2. * s.rho * s.drho_dt;
                s.dvel_dt = Vector3d{ s.drho_dt, 2 * s.drho_dt, -3 * s.drho_dt };

                s.grad_rho = 0.1 * pi * cphase;
                s.grad_E = 2. * s.rho * s.grad_rho;
                s.grad_vel = Matrix3x3(s.grad_rho,
                    2 * s.grad_rho,
                    -3 * s.grad_rho);

                s.lapla_rho = -pi * pi * 0.1 * sphase;
                s.lapla_E = 2. * (s.rho * s.lapla_rho + s.grad_rho * s.grad_rho);
                s.lapla_vel = Matrix3x3(s.lapla_rho,
                    2. * s.lapla_rho,
                    -3. * s.lapla_rho);

                // velocity cross-second-derivatives (we only need some of them for NS)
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

        };


        template<typename ThermoType = Ideal_gas_thermo<Constant_viscosity_law, true>>
        class Manusol_test_bug : public Manufactured_solution_helper<Manusol_test_bug<ThermoType>, ThermoType>
        {

            // Test if I have a bug along the third dimension, only visible for a case in which w == 0 and an mesh in which num_elements_along_z > 0
            //
            //   rho = 2. + 0.1 * sin(pi * (x + y + z - 2 * t)),
            //   E = rho^2,
            //   u = rho,
            //   v = -rho,
            //   w = 0,
            //

        public:

            friend class Manufactured_solution_helper<Manusol_test_bug, ThermoType>;
            using base_type = Manufactured_solution_helper<Manusol_test_bug, ThermoType>;
            using typename base_type::thermo_type;
            using typename base_type::state_inputs;
            using typename base_type::source_inputs;


            static constexpr bool neglect_other_source_terms = true; // to enforce that the manufactured source term will be the
                                                                     // only one applied to the system we'll solve


            Manusol_test_bug(const thermo_type &thermo) : base_type(thermo) {}


        private:

            state_inputs get_state_inputs(const Vector3d &coords, scalar t) const
            {
                const auto phase_ = phase(coords, t);

                state_inputs s;

                s.rho = rho(std::sin(phase_));
                s.E = s.rho * s.rho;
                s.vel = velocity(s.rho);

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

                s.drho_dt = -0.2 * pi * cphase;
                s.dE_dt = 2. * s.rho * s.drho_dt;
                s.dvel_dt = Vector3d{ 0.1 * s.drho_dt, -0.1 * s.drho_dt, 0. };

                s.grad_rho = 0.1 * pi * cphase;
                s.grad_E = 2. * s.rho * s.grad_rho;
                s.grad_vel = Matrix3x3(0.1 * s.grad_rho,
                    -0.1 * s.grad_rho,
                    Vector3d::zeros());

                s.lapla_rho = -pi * pi * 0.1 * sphase;
                s.lapla_E = 2. * (s.rho * s.lapla_rho + s.grad_rho * s.grad_rho);
                s.lapla_vel = Matrix3x3(0.1 * s.lapla_rho,
                    -0.1 * s.lapla_rho,
                    Vector3d::zeros());

                // velocity cross-second-derivatives (we only need some of them for NS)
                const auto d2rho_d2any = s.lapla_rho[0];

                s.crossderivs2_vel.d2u_dxdy = 0.1 * d2rho_d2any;
                s.crossderivs2_vel.d2u_dxdz = 0.1 * d2rho_d2any;

                s.crossderivs2_vel.d2v_dxdy = -0.1 * d2rho_d2any;
                s.crossderivs2_vel.d2v_dydz = -0.1 * d2rho_d2any;

                s.crossderivs2_vel.d2w_dxdz = 0.;
                s.crossderivs2_vel.d2w_dydz = 0.;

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
                return Vector3d{ 0.1 * rho, -0.1 * rho, 0. };
            }

        };


    }


}


#endif
