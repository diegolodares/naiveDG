#ifndef _NAIVEDG_SST_STATES_H_
#define _NAIVEDG_SST_STATES_H_
#pragma once


#include "threed/states.h"


//
// Defines the state and gradient representations that will be employed in the RANS-SST-2003 system, (see
// "states.h", they go like those).
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        // fwd declare state and gradient types
        class SST_state;                           // state for the RANS-SST system
        class SST_standard_gradient;               // == grad(SST_state)
        class SST_Pirozzoli_entropy_vector;        // mathematical entropy variables (Pirozzoli form)
        class SST_Pirozzoli_gradient;              // == grad(SST_Pirozzoli_entropy_vector)
        class SST_Chandrasekar_entropy_vector;     // mathematical entropy variables (Chandrasekar form)
        class SST_Chandrasekar_gradient;           // == grad(SST_Chandrasekar_entropy_vector)


        //
        // State for the RANS-SST-2003 system
        //

        class SST_state : public Vector7d
        {
            //
            // Represents the (non-dimensional or not) state vector of the compressible RANS
            // equations with the SST turbulence model,
            // [rho, rho * u, rho * v, rho * w, E, rho * k, rho * omega_tilde]
            //

        public:

            static constexpr bool use_log_omega = true;     // if true, omega_tilde == std::log(omega); else, omega_tilde == omega
            static constexpr bool state_is_E_total = true;  // the energy state variable could be either E_total or E_NS

            using base_type = Vector7d;
            using flux_type = Matrix7x3;                                                      // the type of the associated flux matrices
            using contraflux_type = Vector7d;                                                 // the type of (flux_type * Vector3d)
            using spatial_group_maker_type = compressible_Navier_Stokes::spatial_group_maker;

            using gradient_type = SST_standard_gradient;                                      // the type of grad(state)
            using associated_state_type = SST_state;                                          // himself


            constexpr SST_state() = default;

            constexpr SST_state(const base_type& v) : base_type(v) {}

            template<typename... Args>
            constexpr_ SST_state(const SST_state &other, Args&&...) : SST_state(other) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SST_state& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& rho() const { return p(); }
            constexpr const scalar& rhou() const { return q(); }
            constexpr const scalar& rhov() const { return r(); }
            constexpr const scalar& rhow() const { return m(); }
            constexpr const scalar& E() const { return x(); }
            constexpr const scalar& rhok() const { return y(); }
            constexpr const scalar& rhoomega_tilde() const { return z(); }

            constexpr_ scalar& rho() { return p(); }
            constexpr_ scalar& rhou() { return q(); }
            constexpr_ scalar& rhov() { return r(); }
            constexpr_ scalar& rhow() { return m(); }
            constexpr_ scalar& E() { return x(); }
            constexpr_ scalar& rhok() { return y(); }
            constexpr_ scalar& rhoomega_tilde() { return z(); }


            template<typename ThermoType>
            static constexpr SST_state from_primitives(scalar rho, scalar u, scalar v, scalar w, scalar p_static, scalar k, scalar omega, const ThermoType &thermo)
            {
                // returns a state object from the input primitive variables
                const auto q = compressible_Navier_Stokes::State{ rho, rho * u, rho * v, rho * w, thermo.total_energy(rho, p_static, u, v, w, k) };

                if_constexpr (use_log_omega) {
                    return SST_state{ q, rho * k, rho * std::log(omega) };
                }
                else {
                    return SST_state{ q, rho * k, rho * omega };
                }

            }


        };

        constexpr_ SST_state operator*(const SST_state &q, const References &refs)
        {
            // input is the non-dimensional state, returns it with dimensional variables
            const auto rho = q.rho() * refs.rho;
            const auto rhoomega_tilde = ternary_constexpr<SST_state::use_log_omega>(rho * (q.rhoomega_tilde() / q.rho() - std::log(refs.t)),
                                                                                    rho * (q.rhoomega_tilde() / q.rho() / refs.t));

            return SST_state{ rho,
                              q.rhou() * refs.rho * refs.vel,
                              q.rhov() * refs.rho * refs.vel,
                              q.rhow() * refs.rho * refs.vel,
                              q.E() * refs.p,
                              q.rhok() * refs.p,
                              rhoomega_tilde };

        }

        constexpr_ SST_state operator/(const SST_state &q, const References &refs)
        {
            // input is the dimensional state, returns it with non-dimensional variables
            const auto rho = q.rho() / refs.rho;
            const auto rhoomega_tilde = ternary_constexpr<SST_state::use_log_omega>(rho * (q.rhoomega_tilde() / q.rho() + std::log(refs.t)),
                                                                                    rho * (q.rhoomega_tilde() / q.rho() * refs.t));

            return SST_state{ rho,
                              q.rhou() / refs.rho / refs.vel,
                              q.rhov() / refs.rho / refs.vel,
                              q.rhow() / refs.rho / refs.vel,
                              q.E() / refs.p,
                              q.rhok() / refs.p,
                              rhoomega_tilde };

        }


        template<typename GradientType, typename StateType, typename ThermoType>
        constexpr_ pure_function Vector3d standard_temperature_gradient(const GradientType &g,
                                                                        const StateType &q,
                                                                        const ThermoType &thermo,
                                                                        const Matrix3x3 &grad_vel)
        {
            //
            // Like compressible_Navier_Stokes::standard_temperature_gradient, but taking into account
            // the turbulent kinetic energy when the energy state variable (q.E()) is equal to
            // E_total (E_total = E_NS + rho * k).
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::standard_temperature_gradient (RANS-SST): StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::standard_temperature_gradient (RANS-SST): GradientType is not a valid gradient representation, in a fluid dynamics context.");

            static_assert(StateType::state_is_E_total,
                "naiveDG::standard_temperature_gradient (RANS-SST): this function should only be called when the energy state variable is E_total.");


            // a cheaper formula that avoids calculating the k gradient, taking E = E(rho, T, u, v, w, rhok) = E_NS(rho, T, u, v, w) + rho * k
            const auto dE_NS_drho = thermo.dtotal_energy_ddensity(q) - q.rhok() / q.rho(); // this is the trick we have to make, since function dtotal_energy_ddensity will always
                                                                                           // consider that E = E(rho, T, u, v, w, k)
            const auto dE_dvel = thermo.dtotal_energy_dvelocity(q);
            const auto inv_dE_dT = 1. / thermo.dtotal_energy_dtemperature(q);

            const auto &dE_du = dE_dvel.x();
            const auto &dE_dv = dE_dvel.y();
            const auto &dE_dw = dE_dvel.z();

            // note that if E = E(rho, T, u, v, w, rhok), then dE/drhok = 1.
            const auto dT_dx = (g.dE_dx() - dE_NS_drho * g.drho_dx() - dE_du * grad_vel.xx() - dE_dv * grad_vel.yx() - dE_dw * grad_vel.zx() - g.drhok_dx()) * inv_dE_dT;
            const auto dT_dy = (g.dE_dy() - dE_NS_drho * g.drho_dy() - dE_du * grad_vel.xy() - dE_dv * grad_vel.yy() - dE_dw * grad_vel.zy() - g.drhok_dy()) * inv_dE_dT;
            const auto dT_dz = (g.dE_dz() - dE_NS_drho * g.drho_dz() - dE_du * grad_vel.xz() - dE_dv * grad_vel.yz() - dE_dw * grad_vel.zz() - g.drhok_dz()) * inv_dE_dT;

            return Vector3d{ dT_dx, dT_dy, dT_dz };

        }


        template<typename GradientType, typename StateType>
        constexpr_ pure_function Vector3d standard_k_gradient(const GradientType &g,
                                                              const StateType &q)
        {
            //
            // Returns the gradient of k from an input state q that has the standard
            // RANS-SST variables and an input gradient g which has their spatial
            // derivatives, applying the chain rule.
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::standard_k_gradient: StateType is not a valid state representation, in a fluid dynamics context.");
            
            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::standard_k_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto inv_rho = 1. / q.rho();
            const auto k = q.rhok() * inv_rho;

            const auto dk_dx = (g.drhok_dx() - k * g.drho_dx()) * inv_rho;
            const auto dk_dy = (g.drhok_dy() - k * g.drho_dy()) * inv_rho;
            const auto dk_dz = (g.drhok_dz() - k * g.drho_dz()) * inv_rho;

            return Vector3d{ dk_dx, dk_dy, dk_dz };

        }

        template<typename GradientType, typename StateType>
        constexpr_ pure_function Vector3d standard_omega_tilde_gradient(const GradientType &g,
                                                                        const StateType &q)
        {
            //
            // Returns the gradient of omega_tilde from an input state q that has the standard
            // RANS-SST variables and an input gradient g which has their spatial
            // derivatives, applying the chain rule.
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::standard_omega_tilde_gradient: StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::standard_omega_tilde_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto inv_rho = 1. / q.rho();
            const auto omega_tilde = q.rhoomega_tilde() * inv_rho;

            const auto domega_tilde_dx = (g.drhoomega_tilde_dx() - omega_tilde * g.drho_dx()) * inv_rho;
            const auto domega_tilde_dy = (g.drhoomega_tilde_dy() - omega_tilde * g.drho_dy()) * inv_rho;
            const auto domega_tilde_dz = (g.drhoomega_tilde_dz() - omega_tilde * g.drho_dz()) * inv_rho;

            return Vector3d{ domega_tilde_dx, domega_tilde_dy, domega_tilde_dz };

        }


        class SST_standard_gradient : public Matrix7x3
        {
            //
            // Represents the (non-dimensional or not) gradient of the SST_state. Using it
            // won't yield an entropy-stable DG scheme for the RANS-SST system,
            // but it seems interesting to have the option of using it, maybe just for
            // comparing results.
            //

        public:

            using base_type = Matrix7x3;


            constexpr SST_standard_gradient() = default;

            constexpr SST_standard_gradient(const base_type& m) : base_type(m) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SST_standard_gradient& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& drho_dx() const { return p1(); }            constexpr const scalar& drho_dy() const { return p2(); }            constexpr const scalar& drho_dz() const { return p3(); }
            constexpr const scalar& drhou_dx() const { return q1(); }           constexpr const scalar& drhou_dy() const { return q2(); }           constexpr const scalar& drhou_dz() const { return q3(); }
            constexpr const scalar& drhov_dx() const { return r1(); }           constexpr const scalar& drhov_dy() const { return r2(); }           constexpr const scalar& drhov_dz() const { return r3(); }
            constexpr const scalar& drhow_dx() const { return m1(); }           constexpr const scalar& drhow_dy() const { return m2(); }           constexpr const scalar& drhow_dz() const { return m3(); }
            constexpr const scalar& dE_dx() const { return x1(); }              constexpr const scalar& dE_dy() const { return x2(); }              constexpr const scalar& dE_dz() const { return x3(); }
            constexpr const scalar& drhok_dx() const { return y1(); }           constexpr const scalar& drhok_dy() const { return y2(); }           constexpr const scalar& drhok_dz() const { return y3(); }
            constexpr const scalar& drhoomega_tilde_dx() const { return z1(); } constexpr const scalar& drhoomega_tilde_dy() const { return z2(); } constexpr const scalar& drhoomega_tilde_dz() const { return z3(); }

            constexpr_ scalar& drho_dx() { return p1(); }            constexpr_ scalar& drho_dy() { return p2(); }            constexpr_ scalar& drho_dz() { return p3(); }
            constexpr_ scalar& drhou_dx() { return q1(); }           constexpr_ scalar& drhou_dy() { return q2(); }           constexpr_ scalar& drhou_dz() { return q3(); }
            constexpr_ scalar& drhov_dx() { return r1(); }           constexpr_ scalar& drhov_dy() { return r2(); }           constexpr_ scalar& drhov_dz() { return r3(); }
            constexpr_ scalar& drhow_dx() { return m1(); }           constexpr_ scalar& drhow_dy() { return m2(); }           constexpr_ scalar& drhow_dz() { return m3(); }
            constexpr_ scalar& dE_dx() { return x1(); }              constexpr_ scalar& dE_dy() { return x2(); }              constexpr_ scalar& dE_dz() { return x3(); }
            constexpr_ scalar& drhok_dx() { return y1(); }           constexpr_ scalar& drhok_dy() { return y2(); }           constexpr_ scalar& drhok_dz() { return y3(); }
            constexpr_ scalar& drhoomega_tilde_dx() { return z1(); } constexpr_ scalar& drhoomega_tilde_dy() { return z2(); } constexpr_ scalar& drhoomega_tilde_dz() { return z3(); }


            template<typename StateType, typename... Args>
            constexpr_ Matrix3x3 velocity_gradient(const StateType &q, const Args&...) const
            {
                return compressible_Navier_Stokes::standard_velocity_gradient(*this, q);
            }

            template<typename StateType, typename... Args>
            constexpr_ Vector3d temperature_gradient(const StateType &q, const Args&... args) const
            {
                if_constexpr (StateType::state_is_E_total) {
                    return compressible_RANS::standard_temperature_gradient(*this, q, args...);
                }
                else {
                    return compressible_Navier_Stokes::standard_temperature_gradient(*this, q, args...);
                }

            }

            template<typename StateType, typename... Args>
            constexpr_ scalar vorticity_vector_norm(const StateType &q, const Args&...) const
            {
                return compressible_Navier_Stokes::standard_vorticity_vector_norm(*this, q);
            }

            template<typename StateType, typename... Args>
            constexpr_ scalar strain_tensor_sumsqr(const StateType &q, const Args&...) const
            {
                return compressible_Navier_Stokes::standard_strain_tensor_sumsqr(*this, q);
            }

            template<typename StateType>
            constexpr_ Vector3d k_gradient(const StateType &q) const
            {
                return standard_k_gradient(*this, q);
            }

            template<typename StateType>
            constexpr_ Vector3d omega_tilde_gradient(const StateType &q) const
            {
                return standard_omega_tilde_gradient(*this, q);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion in the RANS-SST problem
                return Matrix5x3{ 0. };
            }


        };


        //
        // Entropy vector in Pirozzoli form, we are interested in obtaining its gradient.
        //

        class SST_Pirozzoli_entropy_vector : public Vector6d
        {
            //
            // Represents the (non-dimensional or not) variables whose gradient we are going to calculate,
            // it also is what the edges see from an element.
            //
            // The "true" Pirozzoli entropy variables (for compressible Navier Stokes) are
            //
            //        w_NS_Pirozzoli = [-0.5 * (u^2 + v^2 + w^2); u; v; w; T],
            //
            // where T has been added artificially since the Pirozzoli form does not ensure the stability
            // of the total energy equation (Pirozzoli only deals with kinetic energy).
            //
            // To solve the compressible RANS-SST system, we need to add the contribution of
            // variables k and omega_tilde (which appear in continuity + the two SST equations):
            //
            //        w_Pirozzoli = [-0.5 * (u^2 + v^2 + w^2) - 0.5 * k^2 - 0.5 * omega_tilde^2; u; v; w; T; k; omega_tilde].
            //
            // For our numerical purposes the gradient of w_Pirozzoli[0] does not appear
            // in the diffusion flux, so we can neglect it. In conclusion, our variables will be:
            //
            //        SST_Pirozzoli_entropy_vector = [u; v; w; T; k; omega_tilde].
            //


        public:

            using base_type = Vector6d;
            using gradient_type = SST_Pirozzoli_gradient; // the type of grad(state)
            using associated_state_type = SST_state;      // the state where it comes from


            constexpr SST_Pirozzoli_entropy_vector() = default;

            constexpr SST_Pirozzoli_entropy_vector(const base_type& v) : base_type(v) {}

            template<typename ThermoType>
            constexpr_ SST_Pirozzoli_entropy_vector(const SST_state &state, const ThermoType &thermo) :
                SST_Pirozzoli_entropy_vector(from_state(state, thermo)) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SST_Pirozzoli_entropy_vector& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& u() const { return q(); }
            constexpr const scalar& v() const { return r(); }
            constexpr const scalar& w() const { return m(); }
            constexpr const scalar& T() const { return x(); }
            constexpr const scalar& k() const { return y(); }
            constexpr const scalar& omega_tilde() const { return z(); }

            constexpr_ scalar& u() { return q(); }
            constexpr_ scalar& v() { return r(); }
            constexpr_ scalar& w() { return m(); }
            constexpr_ scalar& T() { return x(); }
            constexpr_ scalar& k() { return y(); }
            constexpr_ scalar& omega_tilde() { return z(); }


        private:

            // ctor helper
            template<typename ThermoType>
            static constexpr_ SST_Pirozzoli_entropy_vector from_state(const SST_state &q, const ThermoType &thermo)
            {
                const auto inv_rho = 1. / q.rho();
                return SST_Pirozzoli_entropy_vector{ q.rhou() * inv_rho,
                                                     q.rhov() * inv_rho,
                                                     q.rhow() * inv_rho,
                                                     thermo.temperature(q),
                                                     q.rhok() * inv_rho,
                                                     q.rhoomega_tilde() * inv_rho };

            }


        };


        template<typename GradientType>
        constexpr pure_function Vector3d Pirozzoli_Chandrasekar_k_gradient(const GradientType &g)
        {
            //
            // Returns the gradient of k from an input gradient that has the spatial
            // derivatives of Pirozzoli's or Chandrasekar's entropy variables.
            //

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Pirozzoli_Chandrasekar_k_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            return Vector3d{ g.dk_dx() , g.dk_dy() , g.dk_dz() };
        }

        template<typename GradientType>
        constexpr pure_function Vector3d Pirozzoli_Chandrasekar_omega_tilde_gradient(const GradientType &g)
        {
            //
            // Returns the gradient of omega_tilde from an input gradient that has the spatial
            // derivatives of Pirozzoli's or Chandrasekar's entropy variables.
            //

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Pirozzoli_Chandrasekar_omega_tilde_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            return Vector3d{ g.domega_tilde_dx() , g.domega_tilde_dy() , g.domega_tilde_dz() };
        }


        class SST_Pirozzoli_gradient : public Matrix6x3
        {
            //
            // Represents the (non-dimensional or not) gradient of the SST_Pirozzoli_entropy_vector
            //

        public:

            using base_type = Matrix6x3;


            constexpr SST_Pirozzoli_gradient() = default;

            constexpr SST_Pirozzoli_gradient(const base_type& m) : base_type(m) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SST_Pirozzoli_gradient& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& du_dx() const { return q1(); }           constexpr const scalar& du_dy() const { return q2(); }           constexpr const scalar& du_dz() const { return q3(); }
            constexpr const scalar& dv_dx() const { return r1(); }           constexpr const scalar& dv_dy() const { return r2(); }           constexpr const scalar& dv_dz() const { return r3(); }
            constexpr const scalar& dw_dx() const { return m1(); }           constexpr const scalar& dw_dy() const { return m2(); }           constexpr const scalar& dw_dz() const { return m3(); }
            constexpr const scalar& dT_dx() const { return x1(); }           constexpr const scalar& dT_dy() const { return x2(); }           constexpr const scalar& dT_dz() const { return x3(); }
            constexpr const scalar& dk_dx() const { return y1(); }           constexpr const scalar& dk_dy() const { return y2(); }           constexpr const scalar& dk_dz() const { return y3(); }
            constexpr const scalar& domega_tilde_dx() const { return z1(); } constexpr const scalar& domega_tilde_dy() const { return z2(); } constexpr const scalar& domega_tilde_dz() const { return z3(); }

            constexpr_ scalar& du_dx() { return q1(); }           constexpr_ scalar& du_dy() { return q2(); }           constexpr_ scalar& du_dz() { return q3(); }
            constexpr_ scalar& dv_dx() { return r1(); }           constexpr_ scalar& dv_dy() { return r2(); }           constexpr_ scalar& dv_dz() { return r3(); }
            constexpr_ scalar& dw_dx() { return m1(); }           constexpr_ scalar& dw_dy() { return m2(); }           constexpr_ scalar& dw_dz() { return m3(); }
            constexpr_ scalar& dT_dx() { return x1(); }           constexpr_ scalar& dT_dy() { return x2(); }           constexpr_ scalar& dT_dz() { return x3(); }
            constexpr_ scalar& dk_dx() { return y1(); }           constexpr_ scalar& dk_dy() { return y2(); }           constexpr_ scalar& dk_dz() { return y3(); }
            constexpr_ scalar& domega_tilde_dx() { return z1(); } constexpr_ scalar& domega_tilde_dy() { return z2(); } constexpr_ scalar& domega_tilde_dz() { return z3(); }


            template<typename... Args>
            constexpr Matrix3x3 velocity_gradient(const Args&...) const
            {
                return compressible_Navier_Stokes::Pirozzoli_velocity_gradient(*this);
            }


            template<typename... Args>
            constexpr Vector3d temperature_gradient(const Args&...) const
            {
                return compressible_Navier_Stokes::Pirozzoli_temperature_gradient(*this);
            }

            template<typename... Args>
            constexpr_ scalar vorticity_vector_norm(const Args&...) const
            {
                return compressible_Navier_Stokes::Pirozzoli_vorticity_vector_norm(*this);
            }

            template<typename... Args>
            constexpr_ scalar strain_tensor_sumsqr(const Args&...) const
            {
                return compressible_Navier_Stokes::Pirozzoli_strain_tensor_sumsqr(*this);
            }


            template<typename... Args>
            constexpr Vector3d k_gradient(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_k_gradient(*this);
            }

            template<typename... Args>
            constexpr Vector3d omega_tilde_gradient(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_omega_tilde_gradient(*this);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion in the RANS-SST problem
                return Matrix5x3{ 0. };
            }


        };


        //
        // Entropy vector in Chandrasekar form, we are interested in obtaining its gradient.
        //

        class SST_Chandrasekar_entropy_vector : public Vector6d
        {
            //
            // Represents the (non-dimensional or not) variables whose gradient we are going to calculate,
            // it also is what the edges see from an element.
            //
            // The "true" Chandrasekar entropy variables (for compressible Navier Stokes) are
            //
            //        w_NS_Chandrasekar = [(gamma - s) / (gamma - 1) - 0.5 * (u^2 + v^2 + w^2) / RT; u / RT; v / RT; w / RT; -1 / RT],
            //
            //  with s = ln(p) - gamma * ln(rho).
            //
            // To solve the compressible RANS-SST system, we need to add the contribution of variables
            // k and omega_tilde (which appears in continuity + the two SST equations):
            //
            //        w_Chandrasekar = [(gamma - s) / (gamma - 1) - 0.5 * (u^2 + v^2 + w^2) / RT - 0.5 * k^2 - 0.5 * omega_tilde^2;
            //                        u / RT; v / RT; w / RT; -1 / RT; k; omega_tilde].
            //
            // For our numerical purposes the gradient of w_Chandrasekar[0] does not appear
            // in the diffusion flux, so we can neglect it. In conclusion, our variables will be:
            //
            //        SST_Chandrasekar_entropy_vector = [u / RT; v / RT; w / RT; -1 / RT; k; omega_tilde].
            //


        public:

            using base_type = Vector6d;
            using gradient_type = SST_Chandrasekar_gradient;  // the type of grad(state)
            using associated_state_type = SST_state;          // the state where it comes from


            constexpr SST_Chandrasekar_entropy_vector() = default;

            constexpr SST_Chandrasekar_entropy_vector(const base_type& v) : base_type(v) {}

            template<typename ThermoType>
            constexpr_ SST_Chandrasekar_entropy_vector(const SST_state &state, const ThermoType &thermo) :
                SST_Chandrasekar_entropy_vector(from_state(state, thermo)) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SST_Chandrasekar_entropy_vector& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& u_div_RT() const { return q(); }
            constexpr const scalar& v_div_RT() const { return r(); }
            constexpr const scalar& w_div_RT() const { return m(); }
            constexpr const scalar& minus_invRT() const { return x(); }
            constexpr const scalar& k() const { return y(); }
            constexpr const scalar& omega_tilde() const { return z(); }

            constexpr_ scalar& u_div_RT() { return q(); }
            constexpr_ scalar& v_div_RT() { return r(); }
            constexpr_ scalar& w_div_RT() { return m(); }
            constexpr_ scalar& minus_invRT() { return x(); }
            constexpr_ scalar& k() { return y(); }
            constexpr_ scalar& omega_tilde() { return z(); }


        private:

            // ctor helper
            template<typename ThermoType>
            static constexpr_ SST_Chandrasekar_entropy_vector from_state(const SST_state &q, const ThermoType &thermo)
            {
                //const auto inv_rho = 1. / q.rho();
                //const auto inv_rhoRT = inv_rho / (thermo.temperature(q) * ternary_constexpr<ThermoType::nondimensional>(1., thermo.Rg(q)));
                //return SST_Chandrasekar_entropy_vector{ q.rhou() * inv_rhoRT,
                //                                        q.rhov() * inv_rhoRT,
                //                                        q.rhow() * inv_rhoRT,
                //                                        -q.rho() * inv_rhoRT,
                //                                        q.rhok() * inv_rho,
                //                                        q.rhoomega_tilde() * inv_rho };

                const auto inv_rho = 1. / q.rho();
                const auto inv_p = 1. / thermo.pressure(q);

                return SST_Chandrasekar_entropy_vector{ q.rhou() * inv_p,
                                                        q.rhov() * inv_p,
                                                        q.rhow() * inv_p,
                                                        -q.rho() * inv_p,
                                                        q.rhok() * inv_rho,
                                                        q.rhoomega_tilde() * inv_rho };

            }


        };


        template<typename GradientType, typename StateType, typename ThermoType>
        constexpr_ pure_function Vector3d Chandrasekar_temperature_gradient(const GradientType &g, const StateType &q, const ThermoType &thermo)
        {
            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::Chandrasekar_temperature_gradient (RANS-SST): StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Chandrasekar_temperature_gradient (RANS-SST): GradientType is not a valid gradient representation, in a fluid dynamics context.");

            static_assert(StateType::state_is_E_total,
                "naiveDG::Chandrasekar_temperature_gradient (RANS-SST): this function should only be called when the energy state variable is E_total.");


            const auto grad_p_divrhoR = compressible_Navier_Stokes::Chandrasekar_temperature_gradient(g, q, thermo);

            const auto twothirds_div_R = (2. / (3 * ternary_constexpr<ThermoType::nondimensional>(1., thermo.Rg(q))));

            return grad_p_divrhoR - Vector3d{ g.dk_dx() * twothirds_div_R, g.dk_dy() * twothirds_div_R, g.dk_dz() * twothirds_div_R };

        }


        class SST_Chandrasekar_gradient : public Matrix6x3
        {
            //
            // Represents the (non-dimensional or not) gradient of the SST_Chandrasekar_entropy_vector
            //

        public:

            using base_type = Matrix6x3;


            constexpr SST_Chandrasekar_gradient() = default;
            constexpr SST_Chandrasekar_gradient(const base_type& m) : base_type(m) {}

            using base_type::base_type;
            using base_type::operator=;

            future_constexpr_ SST_Chandrasekar_gradient& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& du_div_RT_dx() const { return q1(); }    constexpr const scalar& du_div_RT_dy() const { return q2(); }    constexpr const scalar& du_div_RT_dz() const { return q3(); }
            constexpr const scalar& dv_div_RT_dx() const { return r1(); }    constexpr const scalar& dv_div_RT_dy() const { return r2(); }    constexpr const scalar& dv_div_RT_dz() const { return r3(); }
            constexpr const scalar& dw_div_RT_dx() const { return m1(); }    constexpr const scalar& dw_div_RT_dy() const { return m2(); }    constexpr const scalar& dw_div_RT_dz() const { return m3(); }
            constexpr const scalar& dminus_invRT_dx() const { return x1(); } constexpr const scalar& dminus_invRT_dy() const { return x2(); } constexpr const scalar& dminus_invRT_dz() const { return x3(); }
            constexpr const scalar& dk_dx() const { return y1(); }           constexpr const scalar& dk_dy() const { return y2(); }           constexpr const scalar& dk_dz() const { return y3(); }
            constexpr const scalar& domega_tilde_dx() const { return z1(); } constexpr const scalar& domega_tilde_dy() const { return z2(); } constexpr const scalar& domega_tilde_dz() const { return z3(); }

            constexpr_ scalar& du_div_RT_dx() { return q1(); }    constexpr_ scalar& du_div_RT_dy() { return q2(); }    constexpr_ scalar& du_div_RT_dz() { return q3(); }
            constexpr_ scalar& dv_div_RT_dx() { return r1(); }    constexpr_ scalar& dv_div_RT_dy() { return r2(); }    constexpr_ scalar& dv_div_RT_dz() { return r3(); }
            constexpr_ scalar& dw_div_RT_dx() { return m1(); }    constexpr_ scalar& dw_div_RT_dy() { return m2(); }    constexpr_ scalar& dw_div_RT_dz() { return m3(); }
            constexpr_ scalar& dminus_invRT_dx() { return x1(); } constexpr_ scalar& dminus_invRT_dy() { return x2(); } constexpr_ scalar& dminus_invRT_dz() { return x3(); }
            constexpr_ scalar& dk_dx() { return y1(); }           constexpr_ scalar& dk_dy() { return y2(); }           constexpr_ scalar& dk_dz() { return y3(); }
            constexpr_ scalar& domega_tilde_dx() { return z1(); } constexpr_ scalar& domega_tilde_dy() { return z2(); } constexpr_ scalar& domega_tilde_dz() { return z3(); }


            template<typename... Args>
            constexpr_ Matrix3x3 velocity_gradient(const Args&... args) const
            {
                return compressible_Navier_Stokes::Chandrasekar_velocity_gradient(*this, args...);
            }

            template<typename StateType, typename ThermoType, typename... Args>
            constexpr_ Vector3d temperature_gradient(const StateType &q, const ThermoType &thermo, const Args&...) const
            {
                if_constexpr (StateType::state_is_E_total) {
                    return compressible_RANS::Chandrasekar_temperature_gradient(*this, q, thermo);
                }
                else {
                    return compressible_Navier_Stokes::Chandrasekar_temperature_gradient(*this, q, thermo);
                }

            }

            template<typename... Args>
            constexpr_ scalar vorticity_vector_norm(const Args&... args) const
            {
                return compressible_Navier_Stokes::Chandrasekar_vorticity_vector_norm(*this, args...);
            }

            template<typename... Args>
            constexpr_ scalar strain_tensor_sumsqr(const Args&... args) const
            {
                return compressible_Navier_Stokes::Chandrasekar_strain_tensor_sumsqr(*this, args...);
            }

            template<typename... Args>
            constexpr Vector3d k_gradient(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_k_gradient(*this);
            }

            template<typename... Args>
            constexpr Vector3d omega_tilde_gradient(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_omega_tilde_gradient(*this);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion in the RANS-SST problem
                return Matrix5x3{ 0. };
            }


        };


        //
        // Complete Chandrasekar form, just for testing
        //

        class SST_Chandrasekar_entropy_vector_complete;
        class SST_Chandrasekar_gradient_complete;


        class SST_Chandrasekar_entropy_vector_complete : public Vector7d
        {
            //
            // We define this class just to perform the Chandratest, nothing more (zero entropy balance with a central Riemann Solver,
            // and splitform_method::Chandrasekar with this class being the output_state_type).
            //
            // SST_Chandrasekar_entropy_vector_complete = [(gamma - s) / (gamma - 1) - 0.5 * (u^2 + v^2 + w^2) / RT - 0.5 * k^2 - 0.5 * omega_tilde^2;
            //                                            u / RT; v / RT; w / RT; -1 / RT; k; omega_tilde].
            //

        public:

            using base_type = Vector7d;
            using gradient_type = SST_Chandrasekar_gradient_complete;  // the type of grad(state)
            using associated_state_type = SST_state;                   // the state where it comes from


            constexpr SST_Chandrasekar_entropy_vector_complete() = default;

            constexpr SST_Chandrasekar_entropy_vector_complete(const base_type& v) : base_type(v) {}

            template<typename ThermoType>
            constexpr_ SST_Chandrasekar_entropy_vector_complete(const SST_state &state, const ThermoType &thermo) :
                SST_Chandrasekar_entropy_vector_complete(from_state(state, thermo)) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SST_Chandrasekar_entropy_vector_complete& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& firstvar() const { return p(); }
            constexpr const scalar& u_div_RT() const { return q(); }
            constexpr const scalar& v_div_RT() const { return r(); }
            constexpr const scalar& w_div_RT() const { return m(); }
            constexpr const scalar& minus_invRT() const { return x(); }
            constexpr const scalar& k() const { return y(); }
            constexpr const scalar& omega_tilde() const { return z(); }

            constexpr_ scalar& firstvar() { return p(); }
            constexpr_ scalar& u_div_RT() { return q(); }
            constexpr_ scalar& v_div_RT() { return r(); }
            constexpr_ scalar& w_div_RT() { return m(); }
            constexpr_ scalar& minus_invRT() { return x(); }
            constexpr_ scalar& k() { return y(); }
            constexpr_ scalar& omega_tilde() { return z(); }


        private:

            // ctor helper
            template<typename ThermoType>
            static constexpr_ SST_Chandrasekar_entropy_vector_complete from_state(const SST_state &q, const ThermoType &thermo)
            {
                const auto inv_rho = 1. / q.rho();
                const auto inv_rhoRT = inv_rho / (thermo.temperature(q) * ternary_constexpr<ThermoType::nondimensional>(1., thermo.Rg(q)));
                const auto gamma = thermo.gamma(q);
                const auto s = thermo.entropy(q);
                const auto k = q.rhok() * inv_rho;
                const auto omega_tilde = q.rhoomega_tilde() * inv_rho;

                const auto firstvar = (gamma - s) / (gamma - 1.) -
                    0.5 * (q.rhou() * q.rhou() + q.rhov() * q.rhov() + q.rhow() * q.rhow()) * inv_rhoRT -
                    0.5 * (k * k + omega_tilde * omega_tilde);

                return SST_Chandrasekar_entropy_vector_complete{ firstvar,
                                                                 q.rhou() * inv_rhoRT,
                                                                 q.rhov() * inv_rhoRT,
                                                                 q.rhow() * inv_rhoRT,
                                                                 -q.rho() * inv_rhoRT,
                                                                 k,
                                                                 omega_tilde };
            }


        };


        class SST_Chandrasekar_gradient_complete : public Matrix7x3
        {
            //
            // Represents the (non-dimensional or not) gradient of the SST_Chandrasekar_entropy_vector_complete
            //

        public:

            using base_type = Matrix7x3;


            constexpr SST_Chandrasekar_gradient_complete() = default;
            constexpr SST_Chandrasekar_gradient_complete(const base_type& m) : base_type(m) {}

            using base_type::base_type;
            using base_type::operator=;

            future_constexpr_ SST_Chandrasekar_gradient_complete& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& dfirstvar_dx() const { return p1(); }    constexpr const scalar& dfirstvar_dy() const { return p2(); }    constexpr const scalar& dfirstvar_dz() const { return p3(); }
            constexpr const scalar& du_div_RT_dx() const { return q1(); }    constexpr const scalar& du_div_RT_dy() const { return q2(); }    constexpr const scalar& du_div_RT_dz() const { return q3(); }
            constexpr const scalar& dv_div_RT_dx() const { return r1(); }    constexpr const scalar& dv_div_RT_dy() const { return r2(); }    constexpr const scalar& dv_div_RT_dz() const { return r3(); }
            constexpr const scalar& dw_div_RT_dx() const { return m1(); }    constexpr const scalar& dw_div_RT_dy() const { return m2(); }    constexpr const scalar& dw_div_RT_dz() const { return m3(); }
            constexpr const scalar& dminus_invRT_dx() const { return x1(); } constexpr const scalar& dminus_invRT_dy() const { return x2(); } constexpr const scalar& dminus_invRT_dz() const { return x3(); }
            constexpr const scalar& dk_dx() const { return y1(); }           constexpr const scalar& dk_dy() const { return y2(); }           constexpr const scalar& dk_dz() const { return y3(); }
            constexpr const scalar& domega_tilde_dx() const { return z1(); } constexpr const scalar& domega_tilde_dy() const { return z2(); } constexpr const scalar& domega_tilde_dz() const { return z3(); }

            constexpr_ scalar& dfirstvar_dx() { return p1(); }    constexpr_ scalar& dfirtsvar_dy() { return p2(); }    constexpr_ scalar& dfirstvar_dz() { return p3(); }
            constexpr_ scalar& du_div_RT_dx() { return q1(); }    constexpr_ scalar& du_div_RT_dy() { return q2(); }    constexpr_ scalar& du_div_RT_dz() { return q3(); }
            constexpr_ scalar& dv_div_RT_dx() { return r1(); }    constexpr_ scalar& dv_div_RT_dy() { return r2(); }    constexpr_ scalar& dv_div_RT_dz() { return r3(); }
            constexpr_ scalar& dw_div_RT_dx() { return m1(); }    constexpr_ scalar& dw_div_RT_dy() { return m2(); }    constexpr_ scalar& dw_div_RT_dz() { return m3(); }
            constexpr_ scalar& dminus_invRT_dx() { return x1(); } constexpr_ scalar& dminus_invRT_dy() { return x2(); } constexpr_ scalar& dminus_invRT_dz() { return x3(); }
            constexpr_ scalar& dk_dx() { return y1(); }           constexpr_ scalar& dk_dy() { return y2(); }           constexpr_ scalar& dk_dz() { return y3(); }
            constexpr_ scalar& domega_tilde_dx() { return z1(); } constexpr_ scalar& domega_tilde_dy() { return z2(); } constexpr_ scalar& domega_tilde_dz() { return z3(); }


            template<typename... Args>
            constexpr_ Matrix3x3 velocity_gradient(const Args&... args) const
            {
                return compressible_Navier_Stokes::Chandrasekar_velocity_gradient(*this, args...);
            }

            template<typename StateType, typename ThermoType, typename... Args>
            constexpr_ Vector3d temperature_gradient(const StateType &q, const ThermoType &thermo, const Args&...) const
            {
                return compressible_Navier_Stokes::Chandrasekar_temperature_gradient(*this, q, thermo);
            }

            template<typename... Args>
            constexpr_ scalar vorticity_vector_norm(const Args&... args) const
            {
                return compressible_Navier_Stokes::Chandrasekar_vorticity_vector_norm(*this, args...);
            }

            template<typename... Args>
            constexpr_ scalar strain_tensor_sumsqr(const Args&... args) const
            {
                return compressible_Navier_Stokes::Chandrasekar_strain_tensor_sumsqr(*this, args...);
            }

            template<typename... Args>
            constexpr Vector3d k_gradient(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_k_gradient(*this);
            }

            template<typename... Args>
            constexpr Vector3d omega_tilde_gradient(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_omega_tilde_gradient(*this);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion in the RANS-SST problem
                return Matrix5x3{ 0. };
            }


        };


    }


    //
    // Some string utilities
    //

    template<>
    inline auto statetype2str<compressible_RANS::SST_state>() -> std::array<std::string, compressible_RANS::SST_state::size>
    {
        return std::array<std::string, compressible_RANS::SST_state::size>
               { "density", "momentum_x", "momentum_y", "momentum_z", "total_energy", "k", "omega_tilde" };
    }

    template<>
    inline auto gradtype2str<compressible_RANS::SST_standard_gradient>() -> std::array<std::string, compressible_RANS::SST_standard_gradient::size>
    {
        // col-major
        return std::array<std::string, compressible_RANS::SST_standard_gradient::size>
               { "ddensity_dx", "dmomentum_x_dx", "dmomentum_y_dx", "dmomentum_z_dx", "dtotal_energy_dx", "drhok_dx", "drhoomega_tilde_dx",
                 "ddensity_dy", "dmomentum_x_dy", "dmomentum_y_dy", "dmomentum_z_dy", "dtotal_energy_dy", "drhok_dy", "drhoomega_tilde_dy",
                 "ddensity_dz", "dmomentum_x_dz", "dmomentum_y_dz", "dmomentum_z_dz", "dtotal_energy_dz", "drhok_dz", "drhoomega_tilde_dz" };
    }

    template<>
    inline auto gradtype2str<compressible_RANS::SST_Pirozzoli_gradient>() -> std::array<std::string, compressible_RANS::SST_Pirozzoli_gradient::size>
    {
        // col-major
        return std::array<std::string, compressible_RANS::SST_Pirozzoli_gradient::size>
               { "dvelocity_x_dx", "dvelocity_y_dx", "dvelocity_z_dx", "dtemperature_dx", "dk_dx", "domega_tilde_dx",
                 "dvelocity_x_dy", "dvelocity_y_dy", "dvelocity_z_dy", "dtemperature_dy", "dk_dy", "domega_tilde_dy",
                 "dvelocity_x_dz", "dvelocity_y_dz", "dvelocity_z_dz", "dtemperature_dz", "dk_dz", "domega_tilde_dz" };
    }

    template<>
    inline auto gradtype2str<compressible_RANS::SST_Chandrasekar_gradient>() -> std::array<std::string, compressible_RANS::SST_Chandrasekar_gradient::size>
    {
        // col-major
        return std::array<std::string, compressible_RANS::SST_Chandrasekar_gradient::size>
               { "dvelocity_x_div_RT_dx", "dvelocity_y_div_RT_dx", "dvelocity_z_div_RT_dx", "dminus1_div_RT_dx", "dk_dx", "domega_tilde_dx",
                 "dvelocity_x_div_RT_dy", "dvelocity_y_div_RT_dy", "dvelocity_z_div_RT_dy", "dminus1_div_RT_dy", "dk_dy", "domega_tilde_dy",
                 "dvelocity_x_div_RT_dz", "dvelocity_y_div_RT_dz", "dvelocity_z_div_RT_dz", "dminus1_div_RT_dz", "dk_dz", "domega_tilde_dz" };
    }


}


#endif
