#ifndef _NAIVEDG_SA_STATES_H_
#define _NAIVEDG_SA_STATES_H_
#pragma once


#include "threed/states.h"


//
// Defines the state and gradient representations that will be employed in the RANS-Spalart-Allmaras system,
// (see "states.h", they go like those).
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        // fwd declare state and gradient types
        class SA_state;                           // state for the NS + Spalart-Allmaras system
        class SA_standard_gradient;               // == grad(SA_state)
        class SA_Pirozzoli_entropy_vector;        // mathematical entropy variables (Pirozzoli form)
        class SA_Pirozzoli_gradient;              // == grad(SA_Pirozzoli_entropy_vector)
        class SA_Chandrasekar_entropy_vector;     // mathematical entropy variables (Chandrasekar form)
        class SA_Chandrasekar_gradient;           // == grad(SA_Chandrasekar_entropy_vector)


        //
        // State for the RANS-Spalart-Allmaras system
        //

        class SA_state : public Vector6d
        {
            //
            // Represents the (non-dimensional or not) state vector of the compressible RANS
            // equations with the Spalart-Allmaras turbulence model,
            // [rho, rho * u, rho * v, rho * w, E, rho * nu_tilde]
            //

        public:

            using base_type = Vector6d;
            using flux_type = Matrix6x3;                                                      // the type of the associated flux matrices
            using contraflux_type = Vector6d;                                                 // the type of (flux_type * Vector3d)
            using spatial_group_maker_type = compressible_Navier_Stokes::spatial_group_maker;

            using gradient_type = SA_standard_gradient;                                       // the type of grad(state)
            using associated_state_type = SA_state;                                           // himself


            constexpr SA_state() = default;

            constexpr SA_state(const base_type& v) : base_type(v) {}

            template<typename... Args>
            constexpr_ SA_state(const SA_state &other, Args&&...) : SA_state(other) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SA_state& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& rho() const { return q(); }
            constexpr const scalar& rhou() const { return r(); }
            constexpr const scalar& rhov() const { return m(); }
            constexpr const scalar& rhow() const { return x(); }
            constexpr const scalar& E() const { return y(); }
            constexpr const scalar& rhonu_tilde() const { return z(); }

            constexpr_ scalar& rho() { return q(); }
            constexpr_ scalar& rhou() { return r(); }
            constexpr_ scalar& rhov() { return m(); }
            constexpr_ scalar& rhow() { return x(); }
            constexpr_ scalar& E() { return y(); }
            constexpr_ scalar& rhonu_tilde() { return z(); }


            template<typename ThermoType>
            static constexpr SA_state from_primitives(scalar rho, scalar u, scalar v, scalar w, scalar p, scalar nu_tilde, const ThermoType &thermo)
            {
                // returns a State object from the input primitive variables
                const auto q = compressible_Navier_Stokes::State::from_primitives(rho, u, v, w, p, thermo);
                return SA_state{ q, rho * nu_tilde };
            }

        };

        constexpr SA_state operator*(const SA_state &q, const References &refs)
        {
            // input is the non-dimensional state, returns it with dimensional variables
            return SA_state{ q.rho() * refs.rho,
                             q.rhou() * refs.rho * refs.vel,
                             q.rhov() * refs.rho * refs.vel,
                             q.rhow() * refs.rho * refs.vel,
                             q.E() * refs.p,
                             q.rhonu_tilde() * refs.rho * refs.nu };

        }

        constexpr SA_state operator/(const SA_state &q, const References &refs)
        {
            // input is the dimensional state, returns it with non-dimensional variables
            return SA_state{ q.rho() / refs.rho,
                             q.rhou() / refs.rho / refs.vel,
                             q.rhov() / refs.rho / refs.vel,
                             q.rhow() / refs.rho / refs.vel,
                             q.E() / refs.p,
                             q.rhonu_tilde() / refs.rho / refs.nu };

        }


        template<typename GradientType, typename StateType>
        constexpr_ pure_function Vector3d standard_nu_tilde_gradient(const GradientType &g,
                                                                     const StateType &q)
        {
            //
            // Returns the gradient of nu_tilde from an input state q that has the standard
            // RANS-SA variables and an input gradient g which has their spatial
            // derivatives, applying the chain rule.
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::standard_nu_tilde_gradient: StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::standard_nu_tilde_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto inv_rho = 1. / q.rho();

            const auto nu_tilde = q.rhonu_tilde() * inv_rho;
            const auto dnu_tilde_dx = (g.drhonu_tilde_dx() - nu_tilde * g.drho_dx()) * inv_rho;
            const auto dnu_tilde_dy = (g.drhonu_tilde_dy() - nu_tilde * g.drho_dy()) * inv_rho;
            const auto dnu_tilde_dz = (g.drhonu_tilde_dz() - nu_tilde * g.drho_dz()) * inv_rho;

            return Vector3d{ dnu_tilde_dx, dnu_tilde_dy, dnu_tilde_dz };

        }

        template<typename GradientType, typename StateType>
        constexpr_ pure_function scalar standard_nu_tilde_gradient_normsqr(const GradientType &g,
                                                                           const StateType &q)
        {
            //
            // Returns the norm(gradient)^2 of nu_tilde from an input state q that has the standard
            // RANS-SA variables and an input gradient g which has their spatial
            // derivatives, applying the chain rule.
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::standard_nu_tilde_gradient_normqsr: StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::standard_nu_tilde_gradient_normqsr: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto inv_rho = 1. / q.rho();

            const auto nu_tilde = q.rhonu_tilde() * inv_rho;
            const auto dnu_tilde_dx_times_rho = g.drhonu_tilde_dx() - nu_tilde * g.drho_dx();
            const auto dnu_tilde_dy_times_rho = g.drhonu_tilde_dy() - nu_tilde * g.drho_dy();
            const auto dnu_tilde_dz_times_rho = g.drhonu_tilde_dz() - nu_tilde * g.drho_dz();

            return (dnu_tilde_dx_times_rho * dnu_tilde_dx_times_rho +
                    dnu_tilde_dy_times_rho * dnu_tilde_dy_times_rho +
                    dnu_tilde_dz_times_rho * dnu_tilde_dz_times_rho) * inv_rho * inv_rho;

        }


        class SA_standard_gradient : public Matrix6x3
        {
            //
            // Represents the (non-dimensional or not) gradient of the SA_state. Using it
            // won't yield an entropy-stable DG scheme for the RANS-Spalart-Allmaras system,
            // but it seems interesting to have the option of using it, maybe just for
            // comparing results.
            //

        public:

            using base_type = Matrix6x3;


            constexpr SA_standard_gradient() = default;

            constexpr SA_standard_gradient(const base_type& m) : base_type(m) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SA_standard_gradient& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& drho_dx() const { return q1(); }         constexpr const scalar& drho_dy() const { return q2(); }         constexpr const scalar& drho_dz() const { return q3(); }
            constexpr const scalar& drhou_dx() const { return r1(); }        constexpr const scalar& drhou_dy() const { return r2(); }        constexpr const scalar& drhou_dz() const { return r3(); }
            constexpr const scalar& drhov_dx() const { return m1(); }        constexpr const scalar& drhov_dy() const { return m2(); }        constexpr const scalar& drhov_dz() const { return m3(); }
            constexpr const scalar& drhow_dx() const { return x1(); }        constexpr const scalar& drhow_dy() const { return x2(); }        constexpr const scalar& drhow_dz() const { return x3(); }
            constexpr const scalar& dE_dx() const { return y1(); }           constexpr const scalar& dE_dy() const { return y2(); }           constexpr const scalar& dE_dz() const { return y3(); }
            constexpr const scalar& drhonu_tilde_dx() const { return z1(); } constexpr const scalar& drhonu_tilde_dy() const { return z2(); } constexpr const scalar& drhonu_tilde_dz() const { return z3(); }

            constexpr_ scalar& drho_dx() { return q1(); }         constexpr_ scalar& drho_dy() { return q2(); }         constexpr_ scalar& drho_dz() { return q3(); }
            constexpr_ scalar& drhou_dx() { return r1(); }        constexpr_ scalar& drhou_dy() { return r2(); }        constexpr_ scalar& drhou_dz() { return r3(); }
            constexpr_ scalar& drhov_dx() { return m1(); }        constexpr_ scalar& drhov_dy() { return m2(); }        constexpr_ scalar& drhov_dz() { return m3(); }
            constexpr_ scalar& drhow_dx() { return x1(); }        constexpr_ scalar& drhow_dy() { return x2(); }        constexpr_ scalar& drhow_dz() { return x3(); }
            constexpr_ scalar& dE_dx() { return y1(); }           constexpr_ scalar& dE_dy() { return y2(); }           constexpr_ scalar& dE_dz() { return y3(); }
            constexpr_ scalar& drhonu_tilde_dx() { return z1(); } constexpr_ scalar& drhonu_tilde_dy() { return z2(); } constexpr_ scalar& drhonu_tilde_dz() { return z3(); }


            template<typename StateType, typename... Args>
            constexpr_ Matrix3x3 velocity_gradient(const StateType &q, const Args&...) const
            {
                return compressible_Navier_Stokes::standard_velocity_gradient(*this, q);
            }

            template<typename... Args>
            constexpr_ Vector3d temperature_gradient(const Args&... args) const
            {
                return compressible_Navier_Stokes::standard_temperature_gradient(*this, args...);
            }

            template<typename StateType, typename... Args>
            constexpr_ scalar vorticity_vector_norm(const StateType &q, const Args&...) const
            {
                return compressible_Navier_Stokes::standard_vorticity_vector_norm(*this, q);
            }

            template<typename StateType>
            constexpr_ Vector3d nu_tilde_gradient(const StateType &q) const
            {
                return standard_nu_tilde_gradient(*this, q);
            }

            template<typename StateType>
            constexpr_ scalar nu_tilde_gradient_normsqr(const StateType &q) const
            {
                return standard_nu_tilde_gradient_normsqr(*this, q);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion in the RANS-SA problem
                return Matrix5x3{ 0. };
            }

        };


        //
        // Entropy vector in Pirozzoli form, we are interested in obtaining its gradient.
        //

        class SA_Pirozzoli_entropy_vector : public Vector5d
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
            // To solve the compressible RANS-Spalart-Allmaras system, we need to add the contribution of
            // viscosity variable nu_tilde (which appears in continuity + the SA equation):
            //
            //        w_Pirozzoli = [-0.5 * (u^2 + v^2 + w^2) - 0.5 * nu_tilde^2; u; v; w; T; nu_tilde].
            //
            // For our numerical purposes the gradient of w_Pirozzoli[0] does not appear
            // in the diffusion flux, so we can neglect it. In conclusion, our variables will be:
            //
            //        SA_Pirozzoli_entropy_vector = [u; v; w; T; nu_tilde].
            //

        public:

            using Pirozzoli_tag = void;
            using base_type = Vector5d;
            using gradient_type = SA_Pirozzoli_gradient; // the type of grad(state)
            using associated_state_type = SA_state;      // the state where it comes from


            constexpr SA_Pirozzoli_entropy_vector() = default;

            constexpr SA_Pirozzoli_entropy_vector(const base_type& v) : base_type(v) {}

            template<typename ThermoType>
            constexpr_ SA_Pirozzoli_entropy_vector(const associated_state_type &state, const ThermoType &thermo) :
                SA_Pirozzoli_entropy_vector(from_state(state, thermo)) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SA_Pirozzoli_entropy_vector& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& u() const { return r(); }
            constexpr const scalar& v() const { return m(); }
            constexpr const scalar& w() const { return x(); }
            constexpr const scalar& T() const { return y(); }
            constexpr const scalar& nu_tilde() const { return z(); }

            constexpr_ scalar& u() { return r(); }
            constexpr_ scalar& v() { return m(); }
            constexpr_ scalar& w() { return x(); }
            constexpr_ scalar& T() { return y(); }
            constexpr_ scalar& nu_tilde() { return z(); }


        private:

            template<typename ThermoType>
            static constexpr_ SA_Pirozzoli_entropy_vector from_state(const associated_state_type &q, const ThermoType &thermo)
            {
                const auto inv_rho = 1. / q.rho();
                return SA_Pirozzoli_entropy_vector{ q.rhou() * inv_rho,
                                                    q.rhov() * inv_rho,
                                                    q.rhow() * inv_rho,
                                                    thermo.temperature(q),
                                                    q.rhonu_tilde() * inv_rho };

            }

        };


        template<typename GradientType>
        constexpr pure_function Vector3d Pirozzoli_Chandrasekar_nu_tilde_gradient(const GradientType &g)
        {
            //
            // Returns the gradient of nu_tilde from an input gradient that has the spatial
            // derivatives of Pirozzoli's or Chandrasekar's entropy variables.
            //

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Pirozzoli_Chandrasekar_nu_tilde_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            return Vector3d{ g.dnu_tilde_dx() , g.dnu_tilde_dy() , g.dnu_tilde_dz() };
        }

        template<typename GradientType>
        constexpr pure_function scalar Pirozzoli_Chandrasekar_nu_tilde_gradient_normsqr(const GradientType &g)
        {
            //
            // Returns the norm(gradient)^2 of nu_tilde from an input gradient that has the spatial
            // derivatives of Pirozzoli's or Chandrasekar's entropy variables.
            //

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Pirozzoli_Chandrasekar_nu_tilde_gradient_normqsr: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            return  g.dnu_tilde_dx() * g.dnu_tilde_dx() + g.dnu_tilde_dy() * g.dnu_tilde_dy() + g.dnu_tilde_dz() * g.dnu_tilde_dz();
        }


        class SA_Pirozzoli_gradient : public Matrix5x3
        {
            //
            // Represents the (non-dimensional or not) gradient
            // of the SA_Pirozzoli_entropy_vector.
            //

        public:

            using Pirozzoli_tag = void;
            using base_type = Matrix5x3;


            constexpr SA_Pirozzoli_gradient() = default;

            constexpr SA_Pirozzoli_gradient(const base_type& m) : base_type(m) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SA_Pirozzoli_gradient& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& du_dx() const { return r1(); }        constexpr const scalar& du_dy() const { return r2(); }        constexpr const scalar& du_dz() const { return r3(); }
            constexpr const scalar& dv_dx() const { return m1(); }        constexpr const scalar& dv_dy() const { return m2(); }        constexpr const scalar& dv_dz() const { return m3(); }
            constexpr const scalar& dw_dx() const { return x1(); }        constexpr const scalar& dw_dy() const { return x2(); }        constexpr const scalar& dw_dz() const { return x3(); }
            constexpr const scalar& dT_dx() const { return y1(); }        constexpr const scalar& dT_dy() const { return y2(); }        constexpr const scalar& dT_dz() const { return y3(); }
            constexpr const scalar& dnu_tilde_dx() const { return z1(); } constexpr const scalar& dnu_tilde_dy() const { return z2(); } constexpr const scalar& dnu_tilde_dz() const { return z3(); }

            constexpr_ scalar& du_dx() { return r1(); }        constexpr_ scalar& du_dy() { return r2(); }        constexpr_ scalar& du_dz() { return r3(); }
            constexpr_ scalar& dv_dx() { return m1(); }        constexpr_ scalar& dv_dy() { return m2(); }        constexpr_ scalar& dv_dz() { return m3(); }
            constexpr_ scalar& dw_dx() { return x1(); }        constexpr_ scalar& dw_dy() { return x2(); }        constexpr_ scalar& dw_dz() { return x3(); }
            constexpr_ scalar& dT_dx() { return y1(); }        constexpr_ scalar& dT_dy() { return y2(); }        constexpr_ scalar& dT_dz() { return y3(); }
            constexpr_ scalar& dnu_tilde_dx() { return z1(); } constexpr_ scalar& dnu_tilde_dy() { return z2(); } constexpr_ scalar& dnu_tilde_dz() { return z3(); }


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
            constexpr Vector3d nu_tilde_gradient(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_nu_tilde_gradient(*this);
            }

            template<typename... Args>
            constexpr scalar nu_tilde_gradient_normsqr(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_nu_tilde_gradient_normsqr(*this);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion in the RANS-SA problem
                return Matrix5x3{ 0. };
            }

        };


        //
        // Entropy vector in Chandrasekar form, we are interested in obtaining its gradient.
        //

        class SA_Chandrasekar_entropy_vector : public Vector5d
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
            // To solve the compressible RANS-Spalart-Allmaras system, we need to add the contribution of
            // viscosity variable nu_tilde (which appears in continuity + the SA equation):
            //
            //        w_Chandrasekar = [(gamma - s) / (gamma - 1) - 0.5 * (u^2 + v^2 + w^2) / RT - 0.5 * nu_tilde * nu_tilde;
            //                        u / RT; v / RT; w / RT; -1 / RT; nu_tilde].
            //
            // For our numerical purposes the gradient of w_Chandrasekar[0] does not appear
            // in the diffusion flux, so we can neglect it. In conclusion, our variables will be:
            //
            //        SA_Chandrasekar_entropy_vector = [u / RT; v / RT; w / RT; -1 / RT; nu_tilde].
            //

        public:

            using base_type = Vector5d;
            using gradient_type = SA_Chandrasekar_gradient;  // the type of grad(state)
            using associated_state_type = SA_state;          // the state where it comes from


            constexpr SA_Chandrasekar_entropy_vector() = default;

            constexpr SA_Chandrasekar_entropy_vector(const base_type& v) : base_type(v) {}

            template<typename ThermoType>
            constexpr_ SA_Chandrasekar_entropy_vector(const associated_state_type &state, const ThermoType &thermo) :
                SA_Chandrasekar_entropy_vector(from_state(state, thermo)) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SA_Chandrasekar_entropy_vector& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& u_div_RT() const { return r(); }
            constexpr const scalar& v_div_RT() const { return m(); }
            constexpr const scalar& w_div_RT() const { return x(); }
            constexpr const scalar& minus_invRT() const { return y(); }
            constexpr const scalar& nu_tilde() const { return z(); }

            constexpr_ scalar& u_div_RT() { return r(); }
            constexpr_ scalar& v_div_RT() { return m(); }
            constexpr_ scalar& w_div_RT() { return x(); }
            constexpr_ scalar& minus_invRT() { return y(); }
            constexpr_ scalar& nu_tilde() { return z(); }


        private:

            template<typename ThermoType>
            static constexpr_ SA_Chandrasekar_entropy_vector from_state(const associated_state_type &q, const ThermoType &thermo)
            {
                const auto inv_p = 1. / thermo.pressure(q);

                return SA_Chandrasekar_entropy_vector{ q.rhou() * inv_p,
                                                       q.rhov() * inv_p,
                                                       q.rhow() * inv_p,
                                                       -q.rho() * inv_p,
                                                       q.rhonu_tilde() / q.rho() };
            }

        };


        class SA_Chandrasekar_gradient : public Matrix5x3
        {
            //
            // Represents the (non-dimensional or not) gradient
            // of the SA_Chandrasekar_entropy_vector.
            //

        public:

            using base_type = Matrix5x3;


            constexpr SA_Chandrasekar_gradient() = default;
            constexpr SA_Chandrasekar_gradient(const base_type& m) : base_type(m) {}

            using base_type::base_type;
            using base_type::operator=;

            future_constexpr_ SA_Chandrasekar_gradient& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& du_div_RT_dx() const { return r1(); }    constexpr const scalar& du_div_RT_dy() const { return r2(); }    constexpr const scalar& du_div_RT_dz() const { return r3(); }
            constexpr const scalar& dv_div_RT_dx() const { return m1(); }    constexpr const scalar& dv_div_RT_dy() const { return m2(); }    constexpr const scalar& dv_div_RT_dz() const { return m3(); }
            constexpr const scalar& dw_div_RT_dx() const { return x1(); }    constexpr const scalar& dw_div_RT_dy() const { return x2(); }    constexpr const scalar& dw_div_RT_dz() const { return x3(); }
            constexpr const scalar& dminus_invRT_dx() const { return y1(); } constexpr const scalar& dminus_invRT_dy() const { return y2(); } constexpr const scalar& dminus_invRT_dz() const { return y3(); }
            constexpr const scalar& dnu_tilde_dx() const { return z1(); }    constexpr const scalar& dnu_tilde_dy() const { return z2(); }    constexpr const scalar& dnu_tilde_dz() const { return z3(); }

            constexpr_ scalar& du_div_RT_dx() { return r1(); }    constexpr_ scalar& du_div_RT_dy() { return r2(); }    constexpr_ scalar& du_div_RT_dz() { return r3(); }
            constexpr_ scalar& dv_div_RT_dx() { return m1(); }    constexpr_ scalar& dv_div_RT_dy() { return m2(); }    constexpr_ scalar& dv_div_RT_dz() { return m3(); }
            constexpr_ scalar& dw_div_RT_dx() { return x1(); }    constexpr_ scalar& dw_div_RT_dy() { return x2(); }    constexpr_ scalar& dw_div_RT_dz() { return x3(); }
            constexpr_ scalar& dminus_invRT_dx() { return y1(); } constexpr_ scalar& dminus_invRT_dy() { return y2(); } constexpr_ scalar& dminus_invRT_dz() { return y3(); }
            constexpr_ scalar& dnu_tilde_dx() { return z1(); }    constexpr_ scalar& dnu_tilde_dy() { return z2(); }    constexpr_ scalar& dnu_tilde_dz() { return z3(); }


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
            constexpr Vector3d nu_tilde_gradient(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_nu_tilde_gradient(*this);
            }

            template<typename... Args>
            constexpr scalar nu_tilde_gradient_normsqr(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_nu_tilde_gradient_normsqr(*this);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion in the RANS-SA problem
                return Matrix5x3{ 0. };
            }

        };


#ifdef ENTROPY_STABILITY_ANALYSIS
        // fwd. decl. of state and gradient types for the
        // entropy stability analysis
        class SA_Pirozzoli_entropy_vector_complete;
        class SA_Pirozzoli_gradient_complete;
        class SA_Chandrasekar_entropy_vector_complete;
        class SA_Chandrasekar_gradient_complete;


        //
        // Complete Chandrasekar form, to analyze thermodynamic entropy stability
        // of the EC splitform scheme.
        //

        class SA_Chandrasekar_entropy_vector_complete : public Vector6d
        {
            //
            // We define this class just to perform the thermodynamic entropy stability test, nothing more (zero
            // entropy balance with a central Riemann Solver, and splitform_method::Chandrasekar with
            // this class being the output_state_type).
            //
            // SA_Chandrasekar_entropy_vector_complete = [(gamma - s) / (gamma - 1) - 0.5 * (u^2 + v^2 + w^2) / RT - 0.5 * nu_tilde^2;
            //                                            u / RT; v / RT; w / RT; -1 / RT; nu_tilde].
            //

        public:

            using base_type = Vector6d;
            using gradient_type = SA_Chandrasekar_gradient_complete;  // the type of grad(state)
            using associated_state_type = SA_state;                   // the state where it comes from


            constexpr SA_Chandrasekar_entropy_vector_complete() = default;

            constexpr SA_Chandrasekar_entropy_vector_complete(const base_type& v) : base_type(v) {}

            template<typename ThermoType>
            constexpr_ SA_Chandrasekar_entropy_vector_complete(const associated_state_type &state, const ThermoType &thermo) :
                SA_Chandrasekar_entropy_vector_complete(from_state(state, thermo)) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SA_Chandrasekar_entropy_vector_complete& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& firstvar() const { return q(); }
            constexpr const scalar& u_div_RT() const { return r(); }
            constexpr const scalar& v_div_RT() const { return m(); }
            constexpr const scalar& w_div_RT() const { return x(); }
            constexpr const scalar& minus_invRT() const { return y(); }
            constexpr const scalar& nu_tilde() const { return z(); }

            constexpr_ scalar& firstvar() { return q(); }
            constexpr_ scalar& u_div_RT() { return r(); }
            constexpr_ scalar& v_div_RT() { return m(); }
            constexpr_ scalar& w_div_RT() { return x(); }
            constexpr_ scalar& minus_invRT() { return y(); }
            constexpr_ scalar& nu_tilde() { return z(); }


        private:

            // ctor helper
            template<typename ThermoType>
            static constexpr_ SA_Chandrasekar_entropy_vector_complete from_state(const associated_state_type &q, const ThermoType &thermo)
            {
                const auto inv_p = 1. / thermo.pressure(q);
                const auto inv_rho = 1. / q.rho();
                const auto gamma = thermo.gamma(q);
                const auto s = thermo.entropy(q);
                const auto nu_tilde = q.rhonu_tilde() * inv_rho;

                const auto firstvar = (gamma - s) / (gamma - 1.) -
                    0.5 * (q.rhou() * q.rhou() + q.rhov() * q.rhov() + q.rhow() * q.rhow()) * inv_p * inv_rho -
                    0.5 * nu_tilde * nu_tilde;

                return SA_Chandrasekar_entropy_vector_complete{ firstvar,
                                                                q.rhou() * inv_p,
                                                                q.rhov() * inv_p,
                                                                q.rhow() * inv_p,
                                                                -q.rho() * inv_p,
                                                                nu_tilde };
            }

        };


        class SA_Chandrasekar_gradient_complete : public Matrix6x3
        {
            //
            // Represents the (non-dimensional or not) gradient of the SA_Chandrasekar_entropy_vector_complete
            //

        public:

            using base_type = Matrix6x3;


            constexpr SA_Chandrasekar_gradient_complete() = default;
            constexpr SA_Chandrasekar_gradient_complete(const base_type& m) : base_type(m) {}

            using base_type::base_type;
            using base_type::operator=;

            future_constexpr_ SA_Chandrasekar_gradient_complete& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& dfirstvar_dx() const { return q1(); }    constexpr const scalar& dfirstvar_dy() const { return q2(); }    constexpr const scalar& dfirstvar_dz() const { return q3(); }
            constexpr const scalar& du_div_RT_dx() const { return r1(); }    constexpr const scalar& du_div_RT_dy() const { return r2(); }    constexpr const scalar& du_div_RT_dz() const { return r3(); }
            constexpr const scalar& dv_div_RT_dx() const { return m1(); }    constexpr const scalar& dv_div_RT_dy() const { return m2(); }    constexpr const scalar& dv_div_RT_dz() const { return m3(); }
            constexpr const scalar& dw_div_RT_dx() const { return x1(); }    constexpr const scalar& dw_div_RT_dy() const { return x2(); }    constexpr const scalar& dw_div_RT_dz() const { return x3(); }
            constexpr const scalar& dminus_invRT_dx() const { return y1(); } constexpr const scalar& dminus_invRT_dy() const { return y2(); } constexpr const scalar& dminus_invRT_dz() const { return y3(); }
            constexpr const scalar& dnu_tilde_dx() const { return z1(); }    constexpr const scalar& dnu_tilde_dy() const { return z2(); }    constexpr const scalar& dnu_tilde_dz() const { return z3(); }

            constexpr_ scalar& dfirstvar_dx() { return q1(); }    constexpr_ scalar& dfirtsvar_dy() { return q2(); }    constexpr_ scalar& dfirstvar_dz() { return q3(); }
            constexpr_ scalar& du_div_RT_dx() { return r1(); }    constexpr_ scalar& du_div_RT_dy() { return r2(); }    constexpr_ scalar& du_div_RT_dz() { return r3(); }
            constexpr_ scalar& dv_div_RT_dx() { return m1(); }    constexpr_ scalar& dv_div_RT_dy() { return m2(); }    constexpr_ scalar& dv_div_RT_dz() { return m3(); }
            constexpr_ scalar& dw_div_RT_dx() { return x1(); }    constexpr_ scalar& dw_div_RT_dy() { return x2(); }    constexpr_ scalar& dw_div_RT_dz() { return x3(); }
            constexpr_ scalar& dminus_invRT_dx() { return y1(); } constexpr_ scalar& dminus_invRT_dy() { return y2(); } constexpr_ scalar& dminus_invRT_dz() { return y3(); }
            constexpr_ scalar& dnu_tilde_dx() { return z1(); }    constexpr_ scalar& dnu_tilde_dy() { return z2(); }    constexpr_ scalar& dnu_tilde_dz() { return z3(); }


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
            constexpr Vector3d nu_tilde_gradient(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_nu_tilde_gradient(*this);
            }

            template<typename... Args>
            constexpr scalar nu_tilde_gradient_normsqr(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_nu_tilde_gradient_normsqr(*this);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion in the RANS-SA problem
                return Matrix5x3{ 0. };
            }


        };


        //
        // Complete Pirozzoli form, to analyze kinetic energy stability of
        // the KEP splitform scheme.
        //

        class SA_Pirozzoli_entropy_vector_complete : public Vector6d
        {
            //
            // w_SA_Pirozzoli = [-0.5 * (u^2 + v^2 + w^2) - 0.5 * nu_tilde^2; u; v; w; T; nu_tilde],
            // where we've added T artificially since the strict definition of
            // Pirozzoli's entropy variables has a 0 there.
            //

        public:

            using Pirozzoli_tag = void;
            using base_type = Vector6d;
            using gradient_type = SA_Pirozzoli_gradient_complete; // the type of grad(state)
            using associated_state_type = SA_state;               // the state where it comes from


            constexpr SA_Pirozzoli_entropy_vector_complete() = default;

            constexpr SA_Pirozzoli_entropy_vector_complete(const base_type& v) : base_type(v) {}

            template<typename ThermoType>
            constexpr_ SA_Pirozzoli_entropy_vector_complete(const associated_state_type &state, const ThermoType &thermo) :
                SA_Pirozzoli_entropy_vector_complete(from_state(state, thermo)) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SA_Pirozzoli_entropy_vector_complete& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& firstvar() const { return q(); }
            constexpr const scalar& u() const { return r(); }
            constexpr const scalar& v() const { return m(); }
            constexpr const scalar& w() const { return x(); }
            constexpr const scalar& T() const { return y(); }
            constexpr const scalar& nu_tilde() const { return z(); }

            constexpr_ scalar& firstvar() { return q(); }
            constexpr_ scalar& u() { return r(); }
            constexpr_ scalar& v() { return m(); }
            constexpr_ scalar& w() { return x(); }
            constexpr_ scalar& T() { return y(); }
            constexpr_ scalar& nu_tilde() { return z(); }


        private:

            template<typename ThermoType>
            static constexpr_ SA_Pirozzoli_entropy_vector_complete from_state(const associated_state_type &q, const ThermoType &thermo)
            {
                const auto invrho = 1. / q.rho();
                const auto u = q.rhou() * invrho;
                const auto v = q.rhov() * invrho;
                const auto w = q.rhow() * invrho;
                const auto nu_tilde = q.rhonu_tilde() * invrho;

                const auto firstvar = -0.5 * (u * u + v * v + w * w + nu_tilde * nu_tilde);

                return SA_Pirozzoli_entropy_vector_complete{ firstvar,
                                                             u,
                                                             v,
                                                             w,
                                                             thermo.temperature(q),
                                                             nu_tilde };

            }

        };


        class SA_Pirozzoli_gradient_complete : public Matrix6x3
        {
            //
            // Represents the (non-dimensional or not) gradient
            // of the SA_Pirozzoli_entropy_vector_complete.
            //

        public:

            using Pirozzoli_tag = void;
            using base_type = Matrix6x3;


            constexpr SA_Pirozzoli_gradient_complete() = default;

            constexpr SA_Pirozzoli_gradient_complete(const base_type& m) : base_type(m) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ SA_Pirozzoli_gradient_complete& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& dfirstvar_dx() const { return q1(); } constexpr const scalar& dfirstvar_dy() const { return q2(); } constexpr const scalar& dfirstvar_dz() const { return q3(); }
            constexpr const scalar& du_dx() const { return r1(); }        constexpr const scalar& du_dy() const { return r2(); }        constexpr const scalar& du_dz() const { return r3(); }
            constexpr const scalar& dv_dx() const { return m1(); }        constexpr const scalar& dv_dy() const { return m2(); }        constexpr const scalar& dv_dz() const { return m3(); }
            constexpr const scalar& dw_dx() const { return x1(); }        constexpr const scalar& dw_dy() const { return x2(); }        constexpr const scalar& dw_dz() const { return x3(); }
            constexpr const scalar& dT_dx() const { return y1(); }        constexpr const scalar& dT_dy() const { return y2(); }        constexpr const scalar& dT_dz() const { return y3(); }
            constexpr const scalar& dnu_tilde_dx() const { return z1(); } constexpr const scalar& dnu_tilde_dy() const { return z2(); } constexpr const scalar& dnu_tilde_dz() const { return z3(); }

            constexpr_ scalar& dfirstvar_dx() { return q1(); } constexpr_ scalar& dfirtsvar_dy() { return q2(); } constexpr_ scalar& dfirstvar_dz() { return q3(); }
            constexpr_ scalar& du_dx() { return r1(); }        constexpr_ scalar& du_dy() { return r2(); }        constexpr_ scalar& du_dz() { return r3(); }
            constexpr_ scalar& dv_dx() { return m1(); }        constexpr_ scalar& dv_dy() { return m2(); }        constexpr_ scalar& dv_dz() { return m3(); }
            constexpr_ scalar& dw_dx() { return x1(); }        constexpr_ scalar& dw_dy() { return x2(); }        constexpr_ scalar& dw_dz() { return x3(); }
            constexpr_ scalar& dT_dx() { return y1(); }        constexpr_ scalar& dT_dy() { return y2(); }        constexpr_ scalar& dT_dz() { return y3(); }
            constexpr_ scalar& dnu_tilde_dx() { return z1(); } constexpr_ scalar& dnu_tilde_dy() { return z2(); } constexpr_ scalar& dnu_tilde_dz() { return z3(); }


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
            constexpr Vector3d nu_tilde_gradient(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_nu_tilde_gradient(*this);
            }

            template<typename... Args>
            constexpr scalar nu_tilde_gradient_normsqr(const Args&...) const
            {
                return Pirozzoli_Chandrasekar_nu_tilde_gradient_normsqr(*this);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion in the RANS-SA problem
                return Matrix5x3{ 0. };
            }

        };

#endif

    }


    //
    // Some string utilities
    //

    template<>
    inline auto statetype2str<compressible_RANS::SA_state>() -> std::array<std::string, compressible_RANS::SA_state::size>
    {
        return std::array<std::string, compressible_RANS::SA_state::size>
               { "density", "momentum_x", "momentum_y", "momentum_z", "total_energy", "rhonu_tilde" };
    }

    template<>
    inline auto gradtype2str<compressible_RANS::SA_standard_gradient>() -> std::array<std::string, compressible_RANS::SA_standard_gradient::size>
    {
        // col-major
        return std::array<std::string, compressible_RANS::SA_standard_gradient::size>
               { "ddensity_dx", "dmomentum_x_dx", "dmomentum_y_dx", "dmomentum_z_dx", "dtotal_energy_dx", "drhonu_tilde_dx",
                 "ddensity_dy", "dmomentum_x_dy", "dmomentum_y_dy", "dmomentum_z_dy", "dtotal_energy_dy", "drhonu_tilde_dy",
                 "ddensity_dz", "dmomentum_x_dz", "dmomentum_y_dz", "dmomentum_z_dz", "dtotal_energy_dz", "drhonu_tilde_dz" };
    }

    template<>
    inline auto gradtype2str<compressible_RANS::SA_Pirozzoli_gradient>() -> std::array<std::string, compressible_RANS::SA_Pirozzoli_gradient::size>
    {
        // col-major
        return std::array<std::string, compressible_RANS::SA_Pirozzoli_gradient::size>
               { "dvelocity_x_dx", "dvelocity_y_dx", "dvelocity_z_dx", "dtemperature_dx", "dnu_tilde_dx",
                 "dvelocity_x_dy", "dvelocity_y_dy", "dvelocity_z_dy", "dtemperature_dy", "dnu_tilde_dy",
                 "dvelocity_x_dz", "dvelocity_y_dz", "dvelocity_z_dz", "dtemperature_dz", "dnu_tilde_dz" };
    }

    template<>
    inline auto gradtype2str<compressible_RANS::SA_Chandrasekar_gradient>() -> std::array<std::string, compressible_RANS::SA_Chandrasekar_gradient::size>
    {
        // col-major
        return std::array<std::string, compressible_RANS::SA_Chandrasekar_gradient::size>
               { "dvelocity_x_div_RT_dx", "dvelocity_y_div_RT_dx", "dvelocity_z_div_RT_dx", "dminus1_div_RT_dx", "dnu_tilde_dx",
                 "dvelocity_x_div_RT_dy", "dvelocity_y_div_RT_dy", "dvelocity_z_div_RT_dy", "dminus1_div_RT_dy", "dnu_tilde_dy",
                 "dvelocity_x_div_RT_dz", "dvelocity_y_div_RT_dz", "dvelocity_z_div_RT_dz", "dminus1_div_RT_dz", "dnu_tilde_dz" };
    }


#ifdef ENTROPY_STABILITY_ANALYSIS
    template<>
    inline auto gradtype2str<compressible_RANS::SA_Chandrasekar_gradient_complete>() -> std::array<std::string, compressible_RANS::SA_Chandrasekar_gradient_complete::size>
    {
        // col-major
        return std::array<std::string, compressible_RANS::SA_Chandrasekar_gradient_complete::size>
            { "dfirstvar_dx", "dvelocity_x_div_RT_dx", "dvelocity_y_div_RT_dx", "dvelocity_z_div_RT_dx", "dminus1_div_RT_dx", "dnu_tilde_dx",
              "dfirstvar_dy", "dvelocity_x_div_RT_dy", "dvelocity_y_div_RT_dy", "dvelocity_z_div_RT_dy", "dminus1_div_RT_dy", "dnu_tilde_dy",
              "dfirstvar_dz", "dvelocity_x_div_RT_dz", "dvelocity_y_div_RT_dz", "dvelocity_z_div_RT_dz", "dminus1_div_RT_dz", "dnu_tilde_dz" };
    }

    template<>
    inline auto gradtype2str<compressible_RANS::SA_Pirozzoli_gradient_complete>() -> std::array<std::string, compressible_RANS::SA_Pirozzoli_gradient_complete::size>
    {
        // col-major
        return std::array<std::string, compressible_RANS::SA_Pirozzoli_gradient_complete::size>
            { "dfirstvar_dx", "dvelocity_x_dx", "dvelocity_y_dx", "dvelocity_z_dx", "dtemperature_dx", "dnu_tilde_dx",
              "dfirstvar_dy", "dvelocity_x_dy", "dvelocity_y_dy", "dvelocity_z_dy", "dtemperature_dy", "dnu_tilde_dy",
              "dfirstvar_dz", "dvelocity_x_dz", "dvelocity_y_dz", "dvelocity_z_dz", "dtemperature_dz", "dnu_tilde_dz" };
    }

#endif


}


#endif
