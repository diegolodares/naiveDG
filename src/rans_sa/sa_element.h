#ifndef _NAIVEDG_SA_ELEMENT_H_
#define _NAIVEDG_SA_ELEMENT_H_
#pragma once


#include "threed/elements.h"
#include "rans_sa/sa_model.h"


//
// Defines the element type we have to use to solve the RANS-Spalart-Allmaras system.
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        template<class GrandParentElementType,
                 bool uses_SA_negative_extension_ = false,
                 bool uses_IMEX_method_ = false,
                 bool homogeneous_test = false>
        class SA_element : public RANS_element<GrandParentElementType>
        {
            //
            // An element to solve the RANS-Spalart-Allmaras system. It calls
            // the appropriate SA flux & source functions from "sa_model.h"
            // and uses the SA states & gradients defined in "sa_states.h". Should be
            // used with the SA_mesh class (see "sa_mesh.h").
            //
            // NOTE: if uses_SA_negative_extension = true, we'll employ the negative extension of the
            //       model (and nu_tilde should not be limited between [0, inf), it should
            //       be let free). If uses_SA_negative_extension = false, nu_tilde should be limited
            //       between [0, inf).
            //

        public:

            using base_type = RANS_element<GrandParentElementType>;
            using interface_type = typename base_type::interface_type;
            using typename base_type::face_interface_type;
            using typename base_type::state_type;
            using typename base_type::flux_type;
            using typename base_type::gradient_type;
            using typename base_type::Primitive_state_variables;

            static constexpr DG_method chosen_DG_method = base_type::chosen_DG_method;
            static constexpr gradient_method chosen_gradient_method = base_type::chosen_gradient_method;
            static constexpr splitform_method chosen_splitform_method = base_type::chosen_splitform_method;
            static constexpr bool nondimensional = base_type::nondimensional;

            static constexpr bool uses_SA_negative_extension = uses_SA_negative_extension_;
            static constexpr bool uses_IMEX_method = uses_IMEX_method_;

            using SA_model_type = SA_model<uses_SA_negative_extension>;


            // a tolerance for the wall distance, if wall_distance < tol, we will not apply the "production - destruction" source term
            // of the SA equation
            template<typename... BaseTypeArgs>
            SA_element(scalar tol_wall_distance, const SA_model_type &model, BaseTypeArgs&&... args) :
                base_type(std::forward<BaseTypeArgs>(args)...),
                _tol_wall_distance{ tol_wall_distance },
                _model{ model } {}


            std::pair<scalar, scalar> total_viscosity_and_conductivity(std::size_t ijk, const state_type &q, const gradient_type &) const override
            {
                (void)ijk;

                // molecular contributions
                const auto mu_molecular = this->_thermo.viscosity(q);
                const auto kappa_molecular = this->_thermo.thermal_conductivity(q);
       
                
                // eddy contributions
#ifdef _MSC_VER
                scalar mu_turb, kappa_turb;
                std::tie(mu_turb, kappa_turb)
#else
                const auto [mu_turb, kappa_turb]
#endif
                    = _model.turbulence_coefficients(q.rhonu_tilde(), mu_molecular,
                                                     ternary_constexpr<nondimensional>(this->_thermo.cp_hat(q), this->_thermo.cp(q)));

                return std::make_pair(mu_molecular + mu_turb, kappa_molecular + kappa_turb);

            }


            flux_type diffusion_flux(std::size_t ijk, const state_type &q, const gradient_type &g, std::pair<scalar, scalar> mu_and_kappa_total, scalar mu_artificial) const override
            {
                // get the NS part from the base_type
                auto diff_flux = base_type::diffusion_flux(ijk, q, g, mu_and_kappa_total, mu_artificial);

                // call the SA model to get the rhonu_tilde row
                const auto diff_SA = _model.diffusion_flux(q.rhonu_tilde(), this->_thermo.viscosity(q), g.nu_tilde_gradient(q));

                diff_flux(5, 0) = diff_SA.x();
                diff_flux(5, 1) = diff_SA.y();
                diff_flux(5, 2) = diff_SA.z();

                return diff_flux;

            }

            flux_type advection_flux(std::size_t ijk, const state_type &q, const Primitive_state_variables &w) const override
            {
                // get the NS part from the base_type
                auto adv_flux = base_type::advection_flux(ijk, q, w);

                // call the SA model to get the rhonu_tilde row
                const auto adv_SA = _model.advection_flux(q.rhonu_tilde(), w.u, w.v, w.w);

                adv_flux(5, 0) = adv_SA.x();
                adv_flux(5, 1) = adv_SA.y();
                adv_flux(5, 2) = adv_SA.z();

                return adv_flux;

            }

            flux_type advection_flux_sharp(std::size_t ijk_a, std::size_t ijk_b,
                                           const state_type &q_a, const Primitive_state_variables &w_a,
                                           const state_type &q_b, const Primitive_state_variables &w_b) const override
            {
                // get the NS part from the base_type
                auto adv_flux_sharp = base_type::advection_flux_sharp(ijk_a, ijk_b, q_a, w_a, q_b, w_b);

                // call the SA model to get the rhonu_tilde row
                const auto adv_sharp_SA = _model.advection_flux_sharp(q_a.rhonu_tilde() / q_a.rho(), q_b.rhonu_tilde() / q_b.rho(),
                                                                      adv_flux_sharp(0, 0), adv_flux_sharp(0, 1), adv_flux_sharp(0, 2));

                adv_flux_sharp(5, 0) = adv_sharp_SA.x();
                adv_flux_sharp(5, 1) = adv_sharp_SA.y();
                adv_flux_sharp(5, 2) = adv_sharp_SA.z();

                return adv_flux_sharp;

            }


            state_type source_term(std::size_t ijk, state_type source_ext,
                                   const state_type &q, const gradient_type &g,
                                   const Vector3d &node_coordinates, scalar t) const override
            {

                //
                // Calls the RANS-SA source term. Uses the negative extension or not depending
                // on template parameter uses_SA_negative_extension.
                //

                if_constexpr (homogeneous_test) {
                    return state_type{ 0. };
                }


                // call the base type source_term function to get the compressible Navier-Stokes RHS
                source_ext = base_type::source_term(ijk, source_ext, q, g, node_coordinates, t);


                // call the SA_model to get the Spallart-Allmaras rhs, and put it in the last row.
                // In case we are using the IMEX method, DO NOT CALCULATE THE CREATION TERM, we'll
                // deal with it in the "implicit_step" function. Also, if the wall distance is too
                // low, we'll never calculate it.
                const auto &d = this->_wall_distances[ijk];
                const auto calculate_creation_term = (!uses_IMEX_method) && (d > _tol_wall_distance);

                if (calculate_creation_term) {
                    const auto Omega = 2. * g.vorticity_vector_norm(q, this->_thermo);
                    const auto mu_molecular = this->_thermo.viscosity(q);
                    source_ext.rhonu_tilde() += _model.template source_term<true>(q.rho(), q.rhonu_tilde(), g.nu_tilde_gradient_normsqr(q), dot_grad_rho_grad_nu_tilde(q, g), mu_molecular, d, Omega);

                }
                else {
                    source_ext.rhonu_tilde() += _model.template source_term<false>(q.rho(), q.rhonu_tilde(), g.nu_tilde_gradient_normsqr(q), dot_grad_rho_grad_nu_tilde(q, g), 0., 0., 0.);

                }

                return source_ext;

            }


            template<bool IM = uses_IMEX_method,
                typename std::enable_if_t<IM>* = nullptr>
            void implicit_step(view<std::vector<scalar>> G, scalar jac_factor, view<const std::vector<scalar>> Dstates_explicit)
            {
                //
                // Implicit method to calculate the influence of the creation term
                // of the SA equation's right-hand-side, via a linear multistep IMEX
                // scheme. Input "Dstates_explicit" contains the info about the previous steps and
                // evaluations, and jac_factor is the scalar that multiplies the jacobian.
                // For example, if we use an implicit Euler IMEX (where "n" is the value at
                // the new timestep, and "dt" the sample time), we need to solve
                //
                //    (rhonu_tilde)_n = (rhonu_tilde)_{n - 1} + dt * F_{n - 1} + dt * G_n,
                //
                //    where F is the explicit part of the equation (fluxes & gradient^2 term of the
                //  SA rhs, that we've just evaluated), and G is the implicit part (creation term
                //  of the SA rhs, what we want to solve); then we would have:
                //
                //        * Dstates_explicit = (rhonu_tilde)_{n - 1} + dt * F_{n - 1},
                //        * jac_factor = dt,
                //
                //  and the goal would be to solve the equation via the Newton method.
                //
                //  Finally, argument G will contain the value of G_n on output.
                //

                if_constexpr(homogeneous_test) {
                    return;
                }


                static constexpr auto tol_Newton = 1e-12;
                static constexpr auto max_iters_Newton = 50u;

                // grab the inner gradient (g, not nabla)
                const auto &gradients = this->_gradients.for_the_volume();

                // solve the equation at each point of the common grid
                for (auto ijk = 0u; ijk < this->_total_points.volume; ++ijk) {
                    auto &q = this->_states[ijk];
                    const auto &g = gradients[ijk];
                    const auto &d = this->_wall_distances[ijk];

                    // skip if the wall distance is too low (at these points we do not apply the creation source term)
                    if (d > _tol_wall_distance) {
                        const auto Omega = 2. * g.vorticity_vector_norm(q, this->_thermo);
                        const auto mu_molecular = this->_thermo.viscosity(q);
                        const auto &rho = q.rho();

                        auto rhonu_tilde = q.rhonu_tilde();
                        auto G_n = rho * _model.production_minus_destruction(rhonu_tilde / rho, d, rhonu_tilde / mu_molecular, Omega);
                        auto cost = rhonu_tilde - jac_factor * G_n - Dstates_explicit[ijk];

                        // Newton method
                        auto iters = 0u;
                        while ((std::abs(cost) > tol_Newton) && (iters++ <= max_iters_Newton)) {

                            const auto jac = 1. - jac_factor * _model.creation_jacobian(rho, rhonu_tilde, mu_molecular, d, Omega);
                            rhonu_tilde -= cost / jac;

                            if (rhonu_tilde < 0.) {
                                G_n = 0.;
                                rhonu_tilde = 0.;
                                break;
                            }

                            G_n = rho * _model.production_minus_destruction(rhonu_tilde / rho, d, rhonu_tilde / mu_molecular, Omega);
                            cost = rhonu_tilde - jac_factor * G_n - Dstates_explicit[ijk];

                        }

                        q.rhonu_tilde() = rhonu_tilde;
                        G[ijk] = G_n;

                    }
                    else {
                        G[ijk] = 0.;
                    }

                }


            }


        private:

            const scalar _tol_wall_distance; // 1e--15, 1e-5, etc

            // data members: Spalart-Allmaras model parameters (const ref to an
            // object owned by the mesh)
            const SA_model_type &_model;

            template<class GradType = gradient_type,
                     typename std::enable_if_t<std::is_same<GradType, SA_standard_gradient>::value>* = nullptr>
            static constexpr_ scalar dot_grad_rho_grad_nu_tilde(const state_type &q, const GradType &g)
            {
                //
                // Returns dot(grad(rho), grad(nu_tilde)), when the gradient is in standard form.
                //

                const auto inv_rho = 1. / q.rho();

                const auto nu_tilde = q.rhonu_tilde() * inv_rho;
                const auto dnu_tilde_dx_times_rho = g.drhonu_tilde_dx() - nu_tilde * g.drho_dx();
                const auto dnu_tilde_dy_times_rho = g.drhonu_tilde_dy() - nu_tilde * g.drho_dy();
                const auto dnu_tilde_dz_times_rho = g.drhonu_tilde_dz() - nu_tilde * g.drho_dz();

                return (dnu_tilde_dx_times_rho * g.drho_dx() +
                        dnu_tilde_dy_times_rho * g.drho_dy() +
                        dnu_tilde_dz_times_rho * g.drho_dz()) * inv_rho;

            }

            template<class GradType = gradient_type,
                     typename std::enable_if_t<!std::is_same<GradType, SA_standard_gradient>::value>* = nullptr>
            static constexpr scalar dot_grad_rho_grad_nu_tilde(const state_type &, const GradType &)
            {
                //
                // Returns dot(grad(rho), grad(nu_tilde)), when the gradient is in Pirozzoli/Chandarsekar form.
                //
                // NOTE: since we don't have grad(rho), we'll return 0... in reality, it does not matter because
                // we don't implement the cross-diffusion term in the SA equation (see class SA_model).
                //

                return 0.;

            }


        };


    }


}


#endif

