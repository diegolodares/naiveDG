#ifndef _NAIVEDG_STATES_H_
#define _NAIVEDG_STATES_H_
#pragma once


#include "references.h"
#include "spatial.h"
#include "polynomials.h"
#include "threed/algebra.h"


//
// Defines the state and gradient representations that will be employed in the problems we'll solve.
//


namespace naiveDG
{
    //
    // Some static checkers that we can use to validate the state classes we define
    // for our equations (in a fluid dynamics context):
    //

    // Validate state representations. They MUST:
    //  * have a public typedef "flux_type"
    //  * have a public typedef "contraflux_type"
    //  * have a public typedef "spatial_group_maker_type"
    //  * be constructible from a scalar: state_type{ 0. }.
    //  * provide access to density: .rho()
    //  * provide access to momentum: .rhou(), .rhov(), .rhow()
    //  * provide access to total energy: .E()
    //  * be divisible by a References object (non-dimensionalization)
    //  * be multipliable by a References object (dimensionalization)
    template<typename S, typename = void>
    struct is_valid_state_representation : std::false_type {};

    template<typename S>
    struct is_valid_state_representation<S,
                                         std::void_t<typename S::flux_type,
                                                     typename S::contraflux_type,
                                                     typename S::spatial_group_maker_type,
                                                     decltype(S(static_cast<scalar>(0.))),
                                                     decltype(std::declval<S>().rho()),
                                                     decltype(std::declval<S>().rhou()),
                                                     decltype(std::declval<S>().rhov()),
                                                     decltype(std::declval<S>().rhow()),
                                                     decltype(std::declval<S>().E()),
                                                     decltype(operator*(std::declval<S>(), std::declval<References>())),
                                                     decltype(operator/(std::declval<S>(), std::declval<References>()))>> : std::true_type{};


    // Validate primitive state representations. They should be plain-old-structs that:
    //  * provide access to pressure: .p
    //  * provide access to velocity: .u, .v, .w
    //  * provide access to total enthalpy: .H
    template<typename PS, typename = void>
    struct is_valid_primitive_state_representation : std::false_type {};

    template<typename PS>
    struct is_valid_primitive_state_representation<PS,
                                                   std::void_t<decltype(std::declval<PS>().p),
                                                               decltype(std::declval<PS>().H),
                                                               decltype(std::declval<PS>().u),
                                                               decltype(std::declval<PS>().v),
                                                               decltype(std::declval<PS>().w)>> : std::true_type{};


    // Validate output state representations (the ones we calculate the gradient of). An output state must:
    //  * have a public typedef "gradient_type"
    //  * have a public typedef "associated_state_type"
    //  * be constructible from an associated_state + a thermo
    template<typename S, typename = void>
    struct is_valid_output_state_representation : std::false_type {};

    template<typename S>
    struct is_valid_output_state_representation<S,
                                                std::void_t<typename S::gradient_type,
                                                            typename S::associated_state_type,
                                                            decltype(S(std::declval<typename S::associated_state_type>(), 0))>> : std::true_type{};


    // Validate gradient representations. They MUST:
    //  * be constructible from a scalar: gradient_type{ 0. }.
    //  * provide a velocity_gradient from a state and a thermo: .velocity_gradient(state, thermo)
    //  * provide a temperature_gradient from a state, a thermo and a velocity_gradient: .temperature_gradient(state, thermo, grad_vel)
    //  * provide a numerical gradient for the diffusion flux of the 5 NS equations (Laplace-style artificial diffusion): .artificial_Laplace_gradient()
    template<typename G, typename = void>
    struct is_valid_gradient_representation : std::false_type {};

    template<typename G>
    struct is_valid_gradient_representation<G,
                                            std::void_t<decltype(G(static_cast<scalar>(0.))),
                                                        decltype(std::declval<G>().velocity_gradient(0, 0)),
                                                        decltype(std::declval<G>().temperature_gradient(0, 0, std::declval<Matrix3x3>())),
                                                        decltype(std::declval<G>().artificial_Laplace_gradient())>> : std::true_type{};


    // Validate representations of Pirozzoli entropy variables (or their gradient),
    // they'll need to have a member typedef called "Pirozzoli_tag", e.g.,
    // "using Pirozzoli_tag = void;"
    template<typename w_or_g, typename = void>
    struct is_Pirozzoli_entropy_vector_or_gradient : std::false_type {};

    template<typename w_or_g>
    struct is_Pirozzoli_entropy_vector_or_gradient<w_or_g,
                                                   typename w_or_g::Pirozzoli_tag> : std::true_type {};


    //
    // State & gradient representations for the compressible NS equations
    //

    namespace compressible_Navier_Stokes
    {

        // fwd declare state and gradient types
        class State;                           // the state variables we solve our PDE for.
        class Gradient;                        // == grad(State).
        class Pirozzoli_entropy_vector;        // mathematical entropy variables (Pirozzoli form)
        class Pirozzoli_gradient;              // == grad(Pirozzoli_entropy_vector)
        class Chandrasekar_entropy_vector;     // mathematical entropy variables (Chandrasekar form)
        class Chandrasekar_gradient;           // == grad(Chandrasekar_entropy_vector)


        //
        // The spatial_group_maker for the NS equations:
        //

        struct spatial_group_maker : naiveDG::spatial_group_maker<spatial_group_maker>
        {
            // number of quadrature points needed to integrate the advection flux exactly: (rho * u * v * (Ja) * d(testfcn)) is
            // the term of highest degree, and each of its factors has a maximum degree of (N - 1) along a dimension, where N is
            // the number of points of the common grid along the dimension.
            static std::size_t max_integrand_degree(std::size_t N_common_grid) { return 5 * (N_common_grid - 1); }

            static std::size_t Gauss_ov_target(std::size_t N_common_grid) { return Polynomial_basis::nodes_for_exact_Gauss(max_integrand_degree(N_common_grid)); }
            static std::size_t GLobatto_ov_target(std::size_t N_common_grid) { return Polynomial_basis::nodes_for_exact_GLobatto(max_integrand_degree(N_common_grid)); }

        };


        //
        // State and gradient for the compressible Navier-Stokes equations: q = [rho, rhou, rhov, rhow, E]
        //

        class State : public Vector5d
        {
            //
            // Represents the (non-dimensional or not) state vector of the compressible Navier-Stokes equations,
            // [rho, rhou, rhov, rhow, E]
            //

        public:

            using base_type = Vector5d;
            using flux_type = Matrix5x3;                           // the type of the associated flux matrices
            using contraflux_type = Vector5d;                      // the type of (flux_type * Vector3d)
            using spatial_group_maker_type = spatial_group_maker;  // the type of spatial_group_maker whose make() function returns
                                                                   // an adequate spatial_group

            using gradient_type = Gradient;        // the type of grad(state)
            using associated_state_type = State;   // since we also want to use it as an output state in some cases


            constexpr State() = default;

            constexpr State(const base_type& v) : base_type(v) {}

            template<typename... Args>
            constexpr_ State(const State &other, Args&&...) : State(other) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ State& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& rho() const { return r(); }
            constexpr const scalar& rhou() const { return m(); }
            constexpr const scalar& rhov() const { return x(); }
            constexpr const scalar& rhow() const { return y(); }
            constexpr const scalar& E() const { return z(); }

            constexpr_ scalar& rho() { return r(); }
            constexpr_ scalar& rhou() { return m(); }
            constexpr_ scalar& rhov() { return x(); }
            constexpr_ scalar& rhow() { return y(); }
            constexpr_ scalar& E() { return z(); }


            template<typename ThermoType>
            static constexpr State from_primitives(scalar rho, scalar u, scalar v, scalar w, scalar p, const ThermoType &thermo)
            {
                // returns a State object from the input primitive variables
                return State{ rho, rho * u, rho * v,  rho * w, thermo.total_energy(rho, p, u, v, w) };
            }

        };

        constexpr State operator*(const State &q, const References &refs)
        {
            // input is the non-dimensional state, returns it with dimensional variables
            return State{ q.rho() * refs.rho,
                          q.rhou() * refs.rho * refs.vel,
                          q.rhov() * refs.rho * refs.vel,
                          q.rhow() * refs.rho * refs.vel,
                          q.E() * refs.p };

        }

        constexpr State operator/(const State &q, const References &refs)
        {
            // input is the dimensional state, returns it with non-dimensional variables
            return State{ q.rho() / refs.rho,
                          q.rhou() / refs.rho / refs.vel,
                          q.rhov() / refs.rho / refs.vel,
                          q.rhow() / refs.rho / refs.vel,
                          q.E() / refs.p };

        }


        template<typename StateType, typename ThermoType>
        constexpr_ Vector3d velocity_eigenvalues(const StateType &q, const ThermoType &thermo)
        {
            //
            // Velocity eigenvalues, used to calculate the local max_sample_time, from
            // a state that has the standard NS variables and a thermo object that
            // calculates thermodynamic quantities from the state.
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::velocity_eigenvalues: StateType is not a valid state representation. in a fluid, dynamics context.");

            const auto a = thermo.soundspeed(q);
            const auto inv_rho = 1. / q.rho();

            return Vector3d{ q.rhou() * inv_rho + a, q.rhov() * inv_rho + a, q.rhow() * inv_rho + a };

        }
 
        template<typename GradientType, typename StateType>
        constexpr_ pure_function Matrix3x3 standard_velocity_gradient(const GradientType &g,
                                                                      const StateType &q)
        {
            //
            // Returns the velocity gradient from an input state that has the standard
            // NS variables and an input gradient which has their spatial derivatives,
            // applying the chain rule.
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::standard_velocity_gradient: StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::standard_velocity_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto inv_rho = 1. / q.rho();

            const auto u = q.rhou() * inv_rho;
            const auto du_dx = (g.drhou_dx() - u * g.drho_dx()) * inv_rho;
            const auto du_dy = (g.drhou_dy() - u * g.drho_dy()) * inv_rho;
            const auto du_dz = (g.drhou_dz() - u * g.drho_dz()) * inv_rho;

            const auto v = q.rhov() * inv_rho;
            const auto dv_dx = (g.drhov_dx() - v * g.drho_dx()) * inv_rho;
            const auto dv_dy = (g.drhov_dy() - v * g.drho_dy()) * inv_rho;
            const auto dv_dz = (g.drhov_dz() - v * g.drho_dz()) * inv_rho;

            const auto w = q.rhow() * inv_rho;
            const auto dw_dx = (g.drhow_dx() - w * g.drho_dx()) * inv_rho;
            const auto dw_dy = (g.drhow_dy() - w * g.drho_dy()) * inv_rho;
            const auto dw_dz = (g.drhow_dz() - w * g.drho_dz()) * inv_rho;

            return Matrix3x3{ du_dx, du_dy, du_dz,
                              dv_dx, dv_dy, dv_dz,
                              dw_dx, dw_dy, dw_dz };

        }

        template<typename GradientType, typename StateType, typename ThermoType>
        constexpr_ pure_function Vector3d standard_temperature_gradient(const GradientType &g,
                                                                        const StateType &q,
                                                                        const ThermoType &thermo,
                                                                        const Matrix3x3 &grad_vel)
        {
            //
            // Returns the temperature gradient from an input state that has the standard
            // NS variables, an input gradient which has their spatial derivatives, an
            // input velocity gradient that has the velocity's spatial derivatives, and a
            // thermo object that calculates thermodynamic quantities from the state, by
            // applying the chain rule.
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::standard_temperature_gradient: StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::standard_temperature_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto dE_drho = thermo.dtotal_energy_ddensity(q);
            const auto dE_dvel = thermo.dtotal_energy_dvelocity(q);
            const auto inv_dE_dT = 1. / thermo.dtotal_energy_dtemperature(q);

            const auto &dE_du = dE_dvel.x();
            const auto &dE_dv = dE_dvel.y();
            const auto &dE_dw = dE_dvel.z();

            const auto dT_dx = (g.dE_dx() - dE_drho * g.drho_dx() - dE_du * grad_vel.xx() - dE_dv * grad_vel.yx() - dE_dw * grad_vel.zx()) * inv_dE_dT;
            const auto dT_dy = (g.dE_dy() - dE_drho * g.drho_dy() - dE_du * grad_vel.xy() - dE_dv * grad_vel.yy() - dE_dw * grad_vel.zy()) * inv_dE_dT;
            const auto dT_dz = (g.dE_dz() - dE_drho * g.drho_dz() - dE_du * grad_vel.xz() - dE_dv * grad_vel.yz() - dE_dw * grad_vel.zz()) * inv_dE_dT;

            return Vector3d{ dT_dx, dT_dy, dT_dz };

        }

        template<typename GradientType, typename StateType>
        constexpr_ pure_function scalar standard_vorticity_vector_norm(const GradientType &g,
                                                                       const StateType &q)
        {
            //
            // Returns the norm of the vorticity vector from an input state that has the standard
            // NS variables and an input gradient which has their spatial derivatives,
            // applying the chain rule.
            //
            // The vorticity vector is defined as
            //
            //               vorticity_vector = [dw_dy - dv_dz; ...
            //                                   du_dz - dw_dx; ...
            //                                   dv_dx - du_dy] * 0.5,
            //
            // such that crossmat(vorticity_vector) = Omega, which is the vorticity_matrix, whose formula is
            //
            //                Omega_ij = 0.5 * (dvel_i / dx_j - dvel_j / dx_i)
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::standard_vorticity_vector_norm: StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::standard_vorticity_vector_norm: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto inv_rho = 1. / q.rho();
 
            const auto u = q.rhou() * inv_rho;
            const auto du_dy_times_rho = g.drhou_dy() - u * g.drho_dy();
            const auto du_dz_times_rho = g.drhou_dz() - u * g.drho_dz();

            const auto v = q.rhov() * inv_rho;
            const auto dv_dx_times_rho = g.drhov_dx() - v * g.drho_dx();
            const auto dv_dz_times_rho = g.drhov_dz() - v * g.drho_dz();

            const auto w = q.rhow() * inv_rho;
            const auto dw_dx_times_rho = g.drhow_dx() - w * g.drho_dx();
            const auto dw_dy_times_rho = g.drhow_dy() - w * g.drho_dy();

            const auto omega_x_times_2rho = dw_dy_times_rho - dv_dz_times_rho;
            const auto omega_y_times_2rho = du_dz_times_rho - dw_dx_times_rho;
            const auto omega_z_times_2rho = dv_dx_times_rho - du_dy_times_rho;

            return std::sqrt((omega_x_times_2rho * omega_x_times_2rho +
                              omega_y_times_2rho * omega_y_times_2rho +
                              omega_z_times_2rho * omega_z_times_2rho) * 0.25 * inv_rho * inv_rho);

        }

        template<typename GradientType, typename StateType>
        constexpr_ pure_function scalar standard_strain_tensor_sumsqr(const GradientType &g,
                                                                      const StateType &q)
        {
            //
            // Returns the sum of the squares of the elements of the symmetric strain tensor
            //
            //    S = 0.5 * (grad(vel) + grad(vel)^T)
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::standard_vorticity_vector_norm: StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::standard_vorticity_vector_norm: GradientType is not a valid gradient representation, in a fluid dynamics context.");


            const auto inv_rho = 1. / q.rho();

            const auto u = q.rhou() * inv_rho;
            const auto du_dx_times_rho = g.drhou_dx() - u * g.drho_dx();
            const auto du_dy_times_rho = g.drhou_dy() - u * g.drho_dy();
            const auto du_dz_times_rho = g.drhou_dz() - u * g.drho_dz();

            const auto v = q.rhov() * inv_rho;
            const auto dv_dx_times_rho = g.drhov_dx() - v * g.drho_dx();
            const auto dv_dy_times_rho = g.drhov_dy() - v * g.drho_dy();
            const auto dv_dz_times_rho = g.drhov_dz() - v * g.drho_dz();

            const auto w = q.rhow() * inv_rho;
            const auto dw_dx_times_rho = g.drhow_dx() - w * g.drho_dx();
            const auto dw_dy_times_rho = g.drhow_dy() - w * g.drho_dy();
            const auto dw_dz_times_rho = g.drhow_dz() - w * g.drho_dz();

            const auto S_xy_times_2rho = du_dy_times_rho + dv_dx_times_rho;
            const auto S_xz_times_2rho = du_dz_times_rho + dw_dx_times_rho;
            const auto S_yz_times_2rho = dv_dz_times_rho + dw_dy_times_rho;

            return (du_dx_times_rho * du_dx_times_rho +
                    dv_dy_times_rho * dv_dy_times_rho +
                    dw_dz_times_rho * dw_dz_times_rho + 
                    0.5 * (S_xy_times_2rho * S_xy_times_2rho +
                           S_xz_times_2rho * S_xz_times_2rho +
                           S_yz_times_2rho * S_yz_times_2rho)) * inv_rho * inv_rho;

        }


        class Gradient : public Matrix5x3
        {
            //
            // Represents the (non-dimensional or not) gradient of the
            // state vector of the compressible Navier-Stokes equations.
            //

        public:

            using base_type = Matrix5x3;


            constexpr Gradient() = default;

            constexpr Gradient(const base_type& m) : base_type(m) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ Gradient& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& drho_dx() const { return r1(); }  constexpr const scalar& drho_dy() const { return r2(); }  constexpr const scalar& drho_dz() const { return r3(); }
            constexpr const scalar& drhou_dx() const { return m1(); } constexpr const scalar& drhou_dy() const { return m2(); } constexpr const scalar& drhou_dz() const { return m3(); }
            constexpr const scalar& drhov_dx() const { return x1(); } constexpr const scalar& drhov_dy() const { return x2(); } constexpr const scalar& drhov_dz() const { return x3(); }
            constexpr const scalar& drhow_dx() const { return y1(); } constexpr const scalar& drhow_dy() const { return y2(); } constexpr const scalar& drhow_dz() const { return y3(); }
            constexpr const scalar& dE_dx() const { return z1(); }    constexpr const scalar& dE_dy() const { return z2(); }    constexpr const scalar& dE_dz() const { return z3(); }

            constexpr_ scalar& drho_dx() { return r1(); }  constexpr_ scalar& drho_dy() { return r2(); }  constexpr_ scalar& drho_dz() { return r3(); }
            constexpr_ scalar& drhou_dx() { return m1(); } constexpr_ scalar& drhou_dy() { return m2(); } constexpr_ scalar& drhou_dz() { return m3(); }
            constexpr_ scalar& drhov_dx() { return x1(); } constexpr_ scalar& drhov_dy() { return x2(); } constexpr_ scalar& drhov_dz() { return x3(); }
            constexpr_ scalar& drhow_dx() { return y1(); } constexpr_ scalar& drhow_dy() { return y2(); } constexpr_ scalar& drhow_dz() { return y3(); }
            constexpr_ scalar& dE_dx() { return z1(); }    constexpr_ scalar& dE_dy() { return z2(); }    constexpr_ scalar& dE_dz() { return z3(); }


            template<typename StateType, typename... Args>
            constexpr_ Matrix3x3 velocity_gradient(const StateType &q, const Args&...) const
            {
                return standard_velocity_gradient(*this, q);
            }

            template<typename... Args>
            constexpr_ Vector3d temperature_gradient(const Args&... args) const
            {
                return standard_temperature_gradient(*this, args...);
            }

            template<typename StateType, typename... Args>
            constexpr_ scalar vorticity_vector_norm(const StateType &q, const Args&...) const
            {
                return standard_vorticity_vector_norm(*this, q);
            }

            template<typename StateType, typename... Args>
            constexpr_ scalar strain_tensor_sumsqr(const StateType &q, const Args&...) const
            {
                return standard_strain_tensor_sumsqr(*this, q);
            }

            constexpr const Matrix5x3& artificial_Laplace_gradient() const
            {
                return *this;
            }

        };


        //
        // Entropy vector in Pirozzoli form, we are interested in obtaining its gradient.
        //

        class Pirozzoli_entropy_vector : public Vector4d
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
            // For our numerical purposes the gradient of w_Pirozzoli[0] does not appear
            // in the diffusion flux, so we can neglect it. In conclusion, our variables will be:
            //
            //        Pirozzoli_entropy_vector = [u; v; w; T].
            //

        public:

            using Pirozzoli_tag = void;
            using base_type = Vector4d;
            using gradient_type = Pirozzoli_gradient; // the type of grad(state)
            using associated_state_type = State;      // the state where it comes from


            constexpr Pirozzoli_entropy_vector() = default;

            constexpr Pirozzoli_entropy_vector(const base_type& v) : base_type(v) {}

            template<typename ThermoType>
            constexpr_ Pirozzoli_entropy_vector(const associated_state_type &state, const ThermoType &thermo) :
                Pirozzoli_entropy_vector(from_state(state, thermo)) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ Pirozzoli_entropy_vector& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& u() const { return m(); }
            constexpr const scalar& v() const { return x(); }
            constexpr const scalar& w() const { return y(); }
            constexpr const scalar& T() const { return z(); }

            constexpr_ scalar& u() { return m(); }
            constexpr_ scalar& v() { return x(); }
            constexpr_ scalar& w() { return y(); }
            constexpr_ scalar& T() { return z(); }


        private:

            template<typename ThermoType>
            static constexpr_ Pirozzoli_entropy_vector from_state(const associated_state_type &q, const ThermoType &thermo)
            {
                const auto invrho = 1. / q.rho();
                return Pirozzoli_entropy_vector{ q.rhou() * invrho,
                                                 q.rhov() * invrho,
                                                 q.rhow() * invrho,
                                                 thermo.temperature(q) };

            }

        };


        template<typename GradientType>
        constexpr pure_function Matrix3x3 Pirozzoli_velocity_gradient(const GradientType &g)
        {
            //
            // Returns the velocity gradient from an input gradient that has the spatial
            // derivatives of Pirozzoli's entrypy variables.
            //

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Pirozzoli_velocity_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            return Matrix3x3{ g.du_dx(), g.du_dy(), g.du_dz(),
                              g.dv_dx(), g.dv_dy(), g.dv_dz(),
                              g.dw_dx(), g.dw_dy(), g.dw_dz() };
        }

        template<typename GradientType>
        constexpr pure_function Vector3d Pirozzoli_temperature_gradient(const GradientType &g)
        {
            //
            // Returns the temperature gradient from an input gradient that has the spatial
            // derivatives of Pirozzoli's entropy variables.
            //

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Pirozzoli_temperature_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            return Vector3d{ g.dT_dx(), g.dT_dy(), g.dT_dz() };
        }

        template<typename GradientType>
        constexpr_ pure_function scalar Pirozzoli_vorticity_vector_norm(const GradientType &g)
        {
            //
            // Returns the norm of the vorticity vector from an input gradient that has the
            // spatial derivatives of Pirozzoli's, entropy variables, applying the chain rule.
            //
            // The vorticity vector is defined as
            //
            //               vorticity_vector = [dw_dy - dv_dz; ...
            //                                   du_dz - dw_dx; ...
            //                                   dv_dx - du_dy] * 0.5,
            //
            // such that crossmat(vorticity_vector) = Omega, which is the vorticity_matrix, whose formula is
            //
            //                Omega_ij = 0.5 * (dvel_i / dx_j - dvel_j / dx_i)
            //

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Pirozzoli_vorticity_vector_norm: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto omega_x_times_2 = g.dw_dy() - g.dv_dz();
            const auto omega_y_times_2 = g.du_dz() - g.dw_dx();
            const auto omega_z_times_2 = g.dv_dx() - g.du_dy();

            return std::sqrt((omega_x_times_2 * omega_x_times_2 +
                              omega_y_times_2 * omega_y_times_2 +
                              omega_z_times_2 * omega_z_times_2) * 0.25);
        }

        template<typename GradientType>
        constexpr_ pure_function scalar Pirozzoli_strain_tensor_sumsqr(const GradientType &g)
        {
            //
            // Returns the sum of the squares of the elements of the symmetric strain tensor
            //
            //    S = 0.5 * (grad(vel) + grad(vel)^T)
            //

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Pirozzoli_vorticity_vector_norm: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto S_xy_times_2 = g.du_dy() + g.dv_dx();
            const auto S_xz_times_2 = g.du_dz() + g.dw_dx();
            const auto S_yz_times_2 = g.dv_dz() + g.dw_dy();

            return g.du_dx() * g.du_dx() +
                   g.dv_dy() * g.dv_dy() +
                   g.dw_dz() * g.dw_dz() +
                   0.5 * (S_xy_times_2 * S_xy_times_2 +
                          S_xz_times_2 * S_xz_times_2 +
                          S_yz_times_2 * S_yz_times_2);
        }


        class Pirozzoli_gradient : public Matrix4x3
        {
            //
            // Represents the (non-dimensional or not) gradient
            // of the Pirozzoli_entropy_vector.
            //

        public:

            using Pirozzoli_tag = void;
            using base_type = Matrix4x3;


            constexpr Pirozzoli_gradient() = default;

            constexpr Pirozzoli_gradient(const base_type& m) : base_type(m) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ Pirozzoli_gradient& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& du_dx() const { return m1(); }  constexpr const scalar& du_dy() const { return m2(); }  constexpr const scalar& du_dz() const { return m3(); }
            constexpr const scalar& dv_dx() const { return x1(); }  constexpr const scalar& dv_dy() const { return x2(); }  constexpr const scalar& dv_dz() const { return x3(); }
            constexpr const scalar& dw_dx() const { return y1(); }  constexpr const scalar& dw_dy() const { return y2(); }  constexpr const scalar& dw_dz() const { return y3(); }
            constexpr const scalar& dT_dx() const { return z1(); }  constexpr const scalar& dT_dy() const { return z2(); }  constexpr const scalar& dT_dz() const { return z3(); }

            constexpr_ scalar& du_dx() { return m1(); }  constexpr_ scalar& du_dy() { return m2(); }  constexpr_ scalar& du_dz() { return m3(); }
            constexpr_ scalar& dv_dx() { return x1(); }  constexpr_ scalar& dv_dy() { return x2(); }  constexpr_ scalar& dv_dz() { return x3(); }
            constexpr_ scalar& dw_dx() { return y1(); }  constexpr_ scalar& dw_dy() { return y2(); }  constexpr_ scalar& dw_dz() { return y3(); }
            constexpr_ scalar& dT_dx() { return z1(); }  constexpr_ scalar& dT_dy() { return z2(); }  constexpr_ scalar& dT_dz() { return z3(); }


            template<typename... Args>
            constexpr Matrix3x3 velocity_gradient(const Args&...) const
            {
                return Pirozzoli_velocity_gradient(*this);
            }

            template<typename... Args>
            constexpr Vector3d temperature_gradient(const Args&...) const
            {
                return Pirozzoli_temperature_gradient(*this);
            }

            template<typename... Args>
            constexpr_ scalar vorticity_vector_norm(const Args&...) const
            {
                return Pirozzoli_vorticity_vector_norm(*this);
            }

            template<typename... Args>
            constexpr_ scalar strain_tensor_sumsqr(const Args&...) const
            {
                return Pirozzoli_strain_tensor_sumsqr(*this);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion
                return Matrix5x3{ 0. };
            }

        };


        //
        // Entropy vector in Chandrasekar form, we are interested in obtaining its gradient.
        //

        class Chandrasekar_entropy_vector : public Vector4d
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
            // For our numerical purposes the gradient of w_Chandrasekar[0] does not appear
            // in the diffusion flux, so we can neglect it. In conclusion, our variables will be:
            //
            //        Chandrasekar_entropy_vector = [u / RT; v / RT; w / RT; -1 / RT].
            //

        public:

            using base_type = Vector4d;
            using gradient_type = Chandrasekar_gradient;  // the type of grad(state)
            using associated_state_type = State;          // the state where it comes from


            constexpr Chandrasekar_entropy_vector() = default;

            constexpr Chandrasekar_entropy_vector(const base_type& v) : base_type(v) {}

            template<typename ThermoType>
            constexpr_ Chandrasekar_entropy_vector(const associated_state_type &state, const ThermoType &thermo) :
                Chandrasekar_entropy_vector(from_state(state, thermo)) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ Chandrasekar_entropy_vector& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& u_div_RT() const { return m(); }
            constexpr const scalar& v_div_RT() const { return x(); }
            constexpr const scalar& w_div_RT() const { return y(); }
            constexpr const scalar& minus_invRT() const { return z(); }

            constexpr_ scalar& u_div_RT() { return m(); }
            constexpr_ scalar& v_div_RT() { return x(); }
            constexpr_ scalar& w_div_RT() { return y(); }
            constexpr_ scalar& minus_invRT() { return z(); }


        private:

            template<typename ThermoType>
            static constexpr_ Chandrasekar_entropy_vector from_state(const associated_state_type &q, const ThermoType &thermo)
            {
                const auto inv_p = 1. / thermo.pressure(q);

                return Chandrasekar_entropy_vector{ q.rhou() * inv_p,
                                                    q.rhov() * inv_p,
                                                    q.rhow() * inv_p,
                                                    -q.rho() * inv_p };

            }

        };


        template<typename GradientType, typename StateType, typename ThermoType>
        constexpr_ pure_function Matrix3x3 Chandrasekar_velocity_gradient(const GradientType &g, const StateType &q, const ThermoType &thermo)
        {
            //
            // Returns the velocity gradient from an input state that has the standard
            // NS variables, an input gradient which has the spatial derivatives of
            // Chandrasekar's entropy variables, and a thermo object that calculates
            // thermodynamic quantities from the state, by applying the chain rule.
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::Chandrasekar_velocity_gradient: StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Chandrasekar_velocity_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto inv_rho = 1. / q.rho();
            const auto RT = thermo.pressure(q) * inv_rho;

            const auto u = q.rhou() * inv_rho;
            const auto du_dx = RT * (g.du_div_RT_dx() + u * g.dminus_invRT_dx());
            const auto du_dy = RT * (g.du_div_RT_dy() + u * g.dminus_invRT_dy());
            const auto du_dz = RT * (g.du_div_RT_dz() + u * g.dminus_invRT_dz());

            const auto v = q.rhov() * inv_rho;
            const auto dv_dx = RT * (g.dv_div_RT_dx() + v * g.dminus_invRT_dx());
            const auto dv_dy = RT * (g.dv_div_RT_dy() + v * g.dminus_invRT_dy());
            const auto dv_dz = RT * (g.dv_div_RT_dz() + v * g.dminus_invRT_dz());

            const auto w = q.rhow() * inv_rho;
            const auto dw_dx = RT * (g.dw_div_RT_dx() + w * g.dminus_invRT_dx());
            const auto dw_dy = RT * (g.dw_div_RT_dy() + w * g.dminus_invRT_dy());
            const auto dw_dz = RT * (g.dw_div_RT_dz() + w * g.dminus_invRT_dz());

            return Matrix3x3{ du_dx, du_dy, du_dz,
                              dv_dx, dv_dy, dv_dz,
                              dw_dx, dw_dy, dw_dz };

        }

        template<typename GradientType, typename StateType, typename ThermoType>
        constexpr_ pure_function Vector3d Chandrasekar_temperature_gradient(const GradientType &g, const StateType &q, const ThermoType &thermo)
        {
            //
            // Returns the temperature gradient from an input state that has the standard
            // NS variables, an input gradient which has the spatial derivatives of
            // Chandrasekar's entropy variables, and a thermo object that calculates
            // thermodynamic quantities from the state, by applying the chain rule.
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::Chandrasekar_temperature_gradient: StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Chandrasekar_temperature_gradient: GradientType is not a valid gradient representation, in a fluid dynamics context.");


            const auto RT = thermo.pressure(q) / q.rho();
            const auto RT2 = RT * RT / ternary_constexpr<ThermoType::nondimensional>(1., thermo.Rg(q));
            const auto dT_dx = RT2 * g.dminus_invRT_dx();
            const auto dT_dy = RT2 * g.dminus_invRT_dy();
            const auto dT_dz = RT2 * g.dminus_invRT_dz();

            return Vector3d{ dT_dx, dT_dy, dT_dz };

        }

        template<typename GradientType, typename StateType, typename ThermoType>
        constexpr_ pure_function scalar Chandrasekar_vorticity_vector_norm(const GradientType &g, const StateType &q, const ThermoType &thermo)
        {
            //
            // Returns the norm of the vorticity vector from an from an input state that has the standard
            // NS variables, an input gradient which has the spatial derivatives of Chandrasekar's
            // entropy variables, and a thermo object that calculates thermodynamic quantities from the
            // state.
            //
            // The vorticity vector is defined as
            //
            //               vorticity_vector = [dw_dy - dv_dz; ...
            //                                   du_dz - dw_dx; ...
            //                                   dv_dx - du_dy] * 0.5,
            //
            // such that crossmat(vorticity_vector) = Omega, which is the vorticity_matrix, whose formula is
            //
            //                Omega_ij = 0.5 * (dvel_i / dx_j - dvel_j / dx_i)
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::Chandrasekar_vorticity_vector_norm: StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Chandrasekar_vorticity_vector_norm: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto inv_rho = 1. / q.rho();

            const auto u = q.rhou() * inv_rho;
            const auto du_dy_div_RT = g.du_div_RT_dy() + u * g.dminus_invRT_dy();
            const auto du_dz_div_RT = g.du_div_RT_dz() + u * g.dminus_invRT_dz();

            const auto v = q.rhov() * inv_rho;
            const auto dv_dx_div_RT = g.dv_div_RT_dx() + v * g.dminus_invRT_dx();
            const auto dv_dz_div_RT = g.dv_div_RT_dz() + v * g.dminus_invRT_dz();

            const auto w = q.rhow() * inv_rho;
            const auto dw_dx_div_RT = g.dw_div_RT_dx() + w * g.dminus_invRT_dx();
            const auto dw_dy_div_RT = g.dw_div_RT_dy() + w * g.dminus_invRT_dy();

            const auto omega_x_div_RT_times_2 = dw_dy_div_RT - dv_dz_div_RT;
            const auto omega_y_div_RT_times_2 = du_dz_div_RT - dw_dx_div_RT;
            const auto omega_z_div_RT_times_2 = dv_dx_div_RT - du_dy_div_RT;

            const auto RT = thermo.pressure(q) * inv_rho;
            return std::sqrt((omega_x_div_RT_times_2 * omega_x_div_RT_times_2 +
                              omega_y_div_RT_times_2 * omega_y_div_RT_times_2 +
                              omega_z_div_RT_times_2 * omega_z_div_RT_times_2) * 0.25 * RT * RT);

        }

        template<typename GradientType, typename StateType, typename ThermoType>
        constexpr_ pure_function scalar Chandrasekar_strain_tensor_sumsqr(const GradientType &g, const StateType &q, const ThermoType &thermo)
        {
            //
            // Returns the sum of the squares of the elements of the symmetric strain tensor
            //
            //    S = 0.5 * (grad(vel) + grad(vel)^T)
            //

            static_assert(is_valid_state_representation<StateType>::value,
                "naiveDG::Chandrasekar_vorticity_vector_norm: StateType is not a valid state representation, in a fluid dynamics context.");

            static_assert(is_valid_gradient_representation<GradientType>::value,
                "naiveDG::Chandrasekar_vorticity_vector_norm: GradientType is not a valid gradient representation, in a fluid dynamics context.");

            const auto inv_rho = 1. / q.rho();

            const auto u = q.rhou() * inv_rho;
            const auto du_dx_div_RT = g.du_div_RT_dx() + u * g.dminus_invRT_dx();
            const auto du_dy_div_RT = g.du_div_RT_dy() + u * g.dminus_invRT_dy();
            const auto du_dz_div_RT = g.du_div_RT_dz() + u * g.dminus_invRT_dz();

            const auto v = q.rhov() * inv_rho;
            const auto dv_dx_div_RT = g.dv_div_RT_dx() + v * g.dminus_invRT_dx();
            const auto dv_dy_div_RT = g.dv_div_RT_dy() + v * g.dminus_invRT_dy();
            const auto dv_dz_div_RT = g.dv_div_RT_dz() + v * g.dminus_invRT_dz();

            const auto w = q.rhow() * inv_rho;
            const auto dw_dx_div_RT = g.dw_div_RT_dx() + w * g.dminus_invRT_dx();
            const auto dw_dy_div_RT = g.dw_div_RT_dy() + w * g.dminus_invRT_dy();
            const auto dw_dz_div_RT = g.dw_div_RT_dz() + w * g.dminus_invRT_dz();

            const auto RT = thermo.pressure(q) * inv_rho;

            const auto S_xy_div_RT_times_2 = du_dy_div_RT + dv_dx_div_RT;
            const auto S_xz_div_RT_times_2 = du_dz_div_RT + dw_dx_div_RT;
            const auto S_yz_div_RT_times_2 = dv_dz_div_RT + dw_dy_div_RT;

            return (du_dx_div_RT * du_dx_div_RT +
                    dv_dy_div_RT * dv_dy_div_RT +
                    dw_dz_div_RT * dw_dz_div_RT +
                    0.5 * (S_xy_div_RT_times_2 * S_xy_div_RT_times_2 +
                    S_xz_div_RT_times_2 * S_xz_div_RT_times_2 +
                    S_yz_div_RT_times_2 * S_yz_div_RT_times_2)) * RT * RT;

        }


        class Chandrasekar_gradient : public Matrix4x3
        {
            //
            // Represents the (non-dimensional or not) gradient
            // of the Chandrasekar_entropy_vector.
            //

        public:

            using base_type = Matrix4x3;


            constexpr Chandrasekar_gradient() = default;
            constexpr Chandrasekar_gradient(const base_type& m) : base_type(m) {}

            using base_type::base_type;
            using base_type::operator=;

            future_constexpr_ Chandrasekar_gradient& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& du_div_RT_dx() const { return m1(); }    constexpr const scalar& du_div_RT_dy() const { return m2(); }    constexpr const scalar& du_div_RT_dz() const { return m3(); }
            constexpr const scalar& dv_div_RT_dx() const { return x1(); }    constexpr const scalar& dv_div_RT_dy() const { return x2(); }    constexpr const scalar& dv_div_RT_dz() const { return x3(); }
            constexpr const scalar& dw_div_RT_dx() const { return y1(); }    constexpr const scalar& dw_div_RT_dy() const { return y2(); }    constexpr const scalar& dw_div_RT_dz() const { return y3(); }
            constexpr const scalar& dminus_invRT_dx() const { return z1(); } constexpr const scalar& dminus_invRT_dy() const { return z2(); } constexpr const scalar& dminus_invRT_dz() const { return z3(); }

            constexpr_ scalar& du_div_RT_dx() { return m1(); }    constexpr_ scalar& du_div_RT_dy() { return m2(); }    constexpr_ scalar& du_div_RT_dz() { return m3(); }
            constexpr_ scalar& dv_div_RT_dx() { return x1(); }    constexpr_ scalar& dv_div_RT_dy() { return x2(); }    constexpr_ scalar& dv_div_RT_dz() { return x3(); }
            constexpr_ scalar& dw_div_RT_dx() { return y1(); }    constexpr_ scalar& dw_div_RT_dy() { return y2(); }    constexpr_ scalar& dw_div_RT_dz() { return y3(); }
            constexpr_ scalar& dminus_invRT_dx() { return z1(); } constexpr_ scalar& dminus_invRT_dy() { return z2(); } constexpr_ scalar& dminus_invRT_dz() { return z3(); }


            template<typename... Args>
            constexpr_ Matrix3x3 velocity_gradient(const Args&... args) const
            {
                return Chandrasekar_velocity_gradient(*this, args...);
            }

            template<typename StateType, typename ThermoType, typename... Args>
            constexpr_ Vector3d temperature_gradient(const StateType &q, const ThermoType &thermo, const Args&...) const
            {
                return Chandrasekar_temperature_gradient(*this, q, thermo);
            }

            template<typename... Args>
            constexpr_ scalar vorticity_vector_norm(const Args&... args) const
            {
                return Chandrasekar_vorticity_vector_norm(*this, args...);
            }

            template<typename... Args>
            constexpr_ scalar strain_tensor_sumsqr(const Args&... args) const
            {
                return Chandrasekar_strain_tensor_sumsqr(*this, args...);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion with Chandrasekar
                return Matrix5x3{ 0. };
            }

        };


#ifdef ENTROPY_STABILITY_ANALYSIS
        // fwd. decl. of state and gradient types for the
        // entropy stability analysis
        class Pirozzoli_entropy_vector_complete;
        class Pirozzoli_gradient_complete;
        class Chandrasekar_entropy_vector_complete;
        class Chandrasekar_gradient_complete;


        //
        // Complete Chandrasekar form, to analyze thermodynamic entropy stability
        // of the EC splitform scheme.
        //

        class Chandrasekar_entropy_vector_complete : public Vector5d
        {
            //
            //  w_NS_Chandrasekar = [(gamma - s) / (gamma - 1) - 0.5 * (u^2 + v^2 + w^2) / RT;
            //                       u / RT; v / RT; w / RT; -1 / RT],
            //
            // with s = ln(p) - gamma * ln(rho).
            //

        public:

            using base_type = Vector5d;
            using gradient_type = Chandrasekar_gradient_complete;  // the type of grad(state)
            using associated_state_type = State;                   // the state where it comes from


            constexpr Chandrasekar_entropy_vector_complete() = default;

            constexpr Chandrasekar_entropy_vector_complete(const base_type& v) : base_type(v) {}

            template<typename ThermoType>
            constexpr_ Chandrasekar_entropy_vector_complete(const associated_state_type &state, const ThermoType &thermo) :
                Chandrasekar_entropy_vector_complete(from_state(state, thermo)) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ Chandrasekar_entropy_vector_complete& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& firstvar() const { return r(); }
            constexpr const scalar& u_div_RT() const { return m(); }
            constexpr const scalar& v_div_RT() const { return x(); }
            constexpr const scalar& w_div_RT() const { return y(); }
            constexpr const scalar& minus_invRT() const { return z(); }

            constexpr_ scalar& firstvar() { return r(); }
            constexpr_ scalar& u_div_RT() { return m(); }
            constexpr_ scalar& v_div_RT() { return x(); }
            constexpr_ scalar& w_div_RT() { return y(); }
            constexpr_ scalar& minus_invRT() { return z(); }


        private:

            // ctor helper
            template<typename ThermoType>
            static constexpr_ Chandrasekar_entropy_vector_complete from_state(const associated_state_type &q, const ThermoType &thermo)
            {
                const auto inv_p = 1. / thermo.pressure(q);
                const auto gamma = thermo.gamma(q);
                const auto s = thermo.entropy(q);

                const auto firstvar = (gamma - s) / (gamma - 1.) -
                    0.5 * (q.rhou() * q.rhou() + q.rhov() * q.rhov() + q.rhow() * q.rhow()) * inv_p / q.rho();

                return Chandrasekar_entropy_vector_complete{ firstvar,
                                                             q.rhou() * inv_p,
                                                             q.rhov() * inv_p,
                                                             q.rhow() * inv_p,
                                                             -q.rho() * inv_p };
            }

        };


        class Chandrasekar_gradient_complete : public Matrix5x3
        {
            //
            // Represents the (non-dimensional or not) gradient of the Chandrasekar_entropy_vector_complete
            //

        public:

            using base_type = Matrix5x3;


            constexpr Chandrasekar_gradient_complete() = default;
            constexpr Chandrasekar_gradient_complete(const base_type& m) : base_type(m) {}

            using base_type::base_type;
            using base_type::operator=;

            future_constexpr_ Chandrasekar_gradient_complete& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& dfirstvar_dx() const { return r1(); }    constexpr const scalar& dfirstvar_dy() const { return r2(); }    constexpr const scalar& dfirstvar_dz() const { return r3(); }
            constexpr const scalar& du_div_RT_dx() const { return m1(); }    constexpr const scalar& du_div_RT_dy() const { return m2(); }    constexpr const scalar& du_div_RT_dz() const { return m3(); }
            constexpr const scalar& dv_div_RT_dx() const { return x1(); }    constexpr const scalar& dv_div_RT_dy() const { return x2(); }    constexpr const scalar& dv_div_RT_dz() const { return x3(); }
            constexpr const scalar& dw_div_RT_dx() const { return y1(); }    constexpr const scalar& dw_div_RT_dy() const { return y2(); }    constexpr const scalar& dw_div_RT_dz() const { return y3(); }
            constexpr const scalar& dminus_invRT_dx() const { return z1(); } constexpr const scalar& dminus_invRT_dy() const { return z2(); } constexpr const scalar& dminus_invRT_dz() const { return z3(); }

            constexpr_ scalar& dfirstvar_dx() { return r1(); }    constexpr_ scalar& dfirtsvar_dy() { return r2(); }    constexpr_ scalar& dfirstvar_dz() { return r3(); }
            constexpr_ scalar& du_div_RT_dx() { return m1(); }    constexpr_ scalar& du_div_RT_dy() { return m2(); }    constexpr_ scalar& du_div_RT_dz() { return m3(); }
            constexpr_ scalar& dv_div_RT_dx() { return x1(); }    constexpr_ scalar& dv_div_RT_dy() { return x2(); }    constexpr_ scalar& dv_div_RT_dz() { return x3(); }
            constexpr_ scalar& dw_div_RT_dx() { return y1(); }    constexpr_ scalar& dw_div_RT_dy() { return y2(); }    constexpr_ scalar& dw_div_RT_dz() { return y3(); }
            constexpr_ scalar& dminus_invRT_dx() { return z1(); } constexpr_ scalar& dminus_invRT_dy() { return z2(); } constexpr_ scalar& dminus_invRT_dz() { return z3(); }


            template<typename... Args>
            constexpr_ Matrix3x3 velocity_gradient(const Args&... args) const
            {
                return Chandrasekar_velocity_gradient(*this, args...);
            }

            template<typename StateType, typename ThermoType, typename... Args>
            constexpr_ Vector3d temperature_gradient(const StateType &q, const ThermoType &thermo, const Args&...) const
            {
                return Chandrasekar_temperature_gradient(*this, q, thermo);
            }

            template<typename... Args>
            constexpr_ scalar vorticity_vector_norm(const Args&... args) const
            {
                return Chandrasekar_vorticity_vector_norm(*this, args...);
            }

            template<typename... Args>
            constexpr_ scalar strain_tensor_sumsqr(const Args&... args) const
            {
                return Chandrasekar_strain_tensor_sumsqr(*this, args...);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion with Chandrasekar
                return Matrix5x3{ 0. };
            }

        };


        //
        // Complete Pirozzoli form, to analyze kinetic energy stability
        // of the KEP splitform scheme.
        //

        class Pirozzoli_entropy_vector_complete : public Vector5d
        {
            //
            // w_NS_Pirozzoli = [-0.5 * (u^2 + v^2 + w^2); u; v; w; T], where
            // we've added T artificially since the strict definition of
            // Pirozzoli's entropy variables has a 0 there.
            //

        public:

            using Pirozzoli_tag = void;
            using base_type = Vector5d;
            using gradient_type = Pirozzoli_gradient_complete; // the type of grad(state)
            using associated_state_type = State;               // the state where it comes from


            constexpr Pirozzoli_entropy_vector_complete() = default;

            constexpr Pirozzoli_entropy_vector_complete(const base_type& v) : base_type(v) {}

            template<typename ThermoType>
            constexpr_ Pirozzoli_entropy_vector_complete(const associated_state_type &state, const ThermoType &thermo) :
                Pirozzoli_entropy_vector_complete(from_state(state, thermo)) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ Pirozzoli_entropy_vector_complete& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& firstvar() const { return r(); }
            constexpr const scalar& u() const { return m(); }
            constexpr const scalar& v() const { return x(); }
            constexpr const scalar& w() const { return y(); }
            constexpr const scalar& T() const { return z(); }

            constexpr_ scalar& firstvar() { return r(); }
            constexpr_ scalar& u() { return m(); }
            constexpr_ scalar& v() { return x(); }
            constexpr_ scalar& w() { return y(); }
            constexpr_ scalar& T() { return z(); }


        private:

            template<typename ThermoType>
            static constexpr_ Pirozzoli_entropy_vector_complete from_state(const associated_state_type &q, const ThermoType &thermo)
            {
                const auto invrho = 1. / q.rho();
                const auto u = q.rhou() * invrho;
                const auto v = q.rhov() * invrho;
                const auto w = q.rhow() * invrho;

                const auto firstvar = -0.5 * (u * u + v * v + w * w);

                return Pirozzoli_entropy_vector_complete{ firstvar,
                                                          u,
                                                          v,
                                                          w,
                                                          thermo.temperature(q) };

            }

        };


        class Pirozzoli_gradient_complete : public Matrix5x3
        {
            //
            // Represents the (non-dimensional or not) gradient of
            // the Pirozzoli_entropy_vector_complete.
            //

        public:

            using Pirozzoli_tag = void;
            using base_type = Matrix5x3;


            constexpr Pirozzoli_gradient_complete() = default;

            constexpr Pirozzoli_gradient_complete(const base_type& m) : base_type(m) {}

            using base_type::base_type;


            using base_type::operator=;

            future_constexpr_ Pirozzoli_gradient_complete& operator=(scalar val)
            {
                base_type::operator=(val);
                return *this;
            }


            constexpr const scalar& dfirstvar_dx() const { return r1(); } constexpr const scalar& dfirstvar_dy() const { return r2(); } constexpr const scalar& dfirstvar_dz() const { return r3(); }
            constexpr const scalar& du_dx() const { return m1(); }        constexpr const scalar& du_dy() const { return m2(); }        constexpr const scalar& du_dz() const { return m3(); }
            constexpr const scalar& dv_dx() const { return x1(); }        constexpr const scalar& dv_dy() const { return x2(); }        constexpr const scalar& dv_dz() const { return x3(); }
            constexpr const scalar& dw_dx() const { return y1(); }        constexpr const scalar& dw_dy() const { return y2(); }        constexpr const scalar& dw_dz() const { return y3(); }
            constexpr const scalar& dT_dx() const { return z1(); }        constexpr const scalar& dT_dy() const { return z2(); }        constexpr const scalar& dT_dz() const { return z3(); }

            constexpr_ scalar& dfirstvar_dx() { return r1(); } constexpr_ scalar& dfirstvar_dy() { return r2(); } constexpr_ scalar& dfirstvar_dz() { return r3(); }
            constexpr_ scalar& du_dx() { return m1(); }        constexpr_ scalar& du_dy() { return m2(); }        constexpr_ scalar& du_dz() { return m3(); }
            constexpr_ scalar& dv_dx() { return x1(); }        constexpr_ scalar& dv_dy() { return x2(); }        constexpr_ scalar& dv_dz() { return x3(); }
            constexpr_ scalar& dw_dx() { return y1(); }        constexpr_ scalar& dw_dy() { return y2(); }        constexpr_ scalar& dw_dz() { return y3(); }
            constexpr_ scalar& dT_dx() { return z1(); }        constexpr_ scalar& dT_dy() { return z2(); }        constexpr_ scalar& dT_dz() { return z3(); }


            template<typename... Args>
            constexpr Matrix3x3 velocity_gradient(const Args&...) const
            {
                return Pirozzoli_velocity_gradient(*this);
            }

            template<typename... Args>
            constexpr Vector3d temperature_gradient(const Args&...) const
            {
                return Pirozzoli_temperature_gradient(*this);
            }

            template<typename... Args>
            constexpr_ scalar vorticity_vector_norm(const Args&...) const
            {
                return Pirozzoli_vorticity_vector_norm(*this);
            }

            template<typename... Args>
            constexpr_ scalar strain_tensor_sumsqr(const Args&...) const
            {
                return Pirozzoli_strain_tensor_sumsqr(*this);
            }

            static constexpr Matrix5x3 artificial_Laplace_gradient()
            {
                // we do not use artificial diffusion
                return Matrix5x3{ 0. };
            }

        };

#endif

    }


    //
    // Some string utilities
    //

    template<typename StateType>
    inline std::array<std::string, StateType::size> statetype2str();

    template<typename GradType>
    inline std::array<std::string, GradType::size> gradtype2str();


    template<>
    inline auto statetype2str<compressible_Navier_Stokes::State>() -> std::array<std::string, compressible_Navier_Stokes::State::size>
    {
        return std::array<std::string, compressible_Navier_Stokes::State::size>
               { "density", "momentum_x", "momentum_y", "momentum_z", "total_energy" };
    }

    template<>
    inline auto gradtype2str<compressible_Navier_Stokes::Gradient>() -> std::array<std::string, compressible_Navier_Stokes::Gradient::size>
    {
        // col-major
        return std::array<std::string, compressible_Navier_Stokes::Gradient::size>
               { "ddensity_dx", "dmomentum_x_dx", "dmomentum_y_dx", "dmomentum_z_dx", "dtotal_energy_dx",
                 "ddensity_dy", "dmomentum_x_dy", "dmomentum_y_dy", "dmomentum_z_dy", "dtotal_energy_dy",
                 "ddensity_dz", "dmomentum_x_dz", "dmomentum_y_dz", "dmomentum_z_dz", "dtotal_energy_dz" };
    }

    template<>
    inline auto gradtype2str<compressible_Navier_Stokes::Pirozzoli_gradient>() -> std::array<std::string, compressible_Navier_Stokes::Pirozzoli_gradient::size>
    {
        // col-major
        return std::array<std::string, compressible_Navier_Stokes::Pirozzoli_gradient::size>
              { "dvelocity_x_dx", "dvelocity_y_dx", "dvelocity_z_dx", "dtemperature_dx",
                "dvelocity_x_dy", "dvelocity_y_dy", "dvelocity_z_dy", "dtemperature_dy",
                "dvelocity_x_dz", "dvelocity_y_dz", "dvelocity_z_dz", "dtemperature_dz" };
    }

    template<>
    inline auto gradtype2str<compressible_Navier_Stokes::Chandrasekar_gradient>() -> std::array<std::string, compressible_Navier_Stokes::Chandrasekar_gradient::size>
    {
        // col-major
        return std::array<std::string, compressible_Navier_Stokes::Chandrasekar_gradient::size>
              { "dvelocity_x_div_RT_dx", "dvelocity_y_div_RT_dx", "dvelocity_z_div_RT_dx", "dminus1_div_RT_dx",
                "dvelocity_x_div_RT_dy", "dvelocity_y_div_RT_dy", "dvelocity_z_div_RT_dy", "dminus1_div_RT_dy",
                "dvelocity_x_div_RT_dz", "dvelocity_y_div_RT_dz", "dvelocity_z_div_RT_dz", "dminus1_div_RT_dz" };
    }


#ifdef ENTROPY_STABILITY_ANALYSIS
    template<>
    inline auto gradtype2str<compressible_Navier_Stokes::Chandrasekar_gradient_complete>() -> std::array<std::string, compressible_Navier_Stokes::Chandrasekar_gradient_complete::size>
    {
        // col-major
        return std::array<std::string, compressible_Navier_Stokes::Chandrasekar_gradient_complete::size>
            { "dfirstvar_dx", "dvelocity_x_div_RT_dx", "dvelocity_y_div_RT_dx", "dvelocity_z_div_RT_dx", "dminus1_div_RT_dx",
              "dfirstvar_dy", "dvelocity_x_div_RT_dy", "dvelocity_y_div_RT_dy", "dvelocity_z_div_RT_dy", "dminus1_div_RT_dy",
              "dfirstvar_dz", "dvelocity_x_div_RT_dz", "dvelocity_y_div_RT_dz", "dvelocity_z_div_RT_dz", "dminus1_div_RT_dz" };
    }

    template<>
    inline auto gradtype2str<compressible_Navier_Stokes::Pirozzoli_gradient_complete>() -> std::array<std::string, compressible_Navier_Stokes::Pirozzoli_gradient_complete::size>
    {
        // col-major
        return std::array<std::string, compressible_Navier_Stokes::Chandrasekar_gradient_complete::size>
            { "dfirstvar_dx", "dvelocity_x_dx", "dvelocity_y_dx", "dvelocity_z_dx", "dtemperature_dx",
              "dfirstvar_dy", "dvelocity_x_dy", "dvelocity_y_dy", "dvelocity_z_dy", "dtemperature_dy",
              "dfirstvar_dz", "dvelocity_x_dz", "dvelocity_y_dz", "dvelocity_z_dz", "dtemperature_dz" };
    }

#endif


}


#endif