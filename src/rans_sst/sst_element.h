#ifndef _NAIVEDG_SST_ELEMENT_H_
#define _NAIVEDG_SST_ELEMENT_H_
#pragma once


#include "threed/elements.h"
#include "rans_sst/sst_model.h"
#include "rans_sst/sst_thermo.h"


//
// Defines the element type we have to use to solve the RANS-SST system:
//
//    -> Continuity: d(rho) / dt + div(rho * vel) = 0,
//
//    -> Momentum: d(rho * vel) / dt + div(rho * vel * vel^T + p_static * eye(3)) = div(tau_total),
//
//    -> Total energy: d(E_total) / dt + div(vel * (E_total + p_static)) = div(tau_total * vel + kappa * grad(T) + (mu + sigma_k * mu_turb) * grad(k)),
//
//    -> Turbulent kinetic energy: d(rho * k) / dt + div(rho * k * vel) = P_k - D_k + div((mu + sigma_k * mu_turb) * grad(k)),
//
//    -> Eddy dissipation rate: d(rho * omega_tilde) / dt + div(rho * omega_tilde * vel) = P_omega_tilde - D_omega_tilde + div((mu + sigma_omega * mu_turb) * grad(omega_tilde)) +
//                                  (mu + sigma_omega * mu_turb) * norm(grad(omega_tilde))^2 + 2 * (1 - F1) * rho * sigma_omega2 / omega_tilde * grad(k) * grad(omega_tilde),
//
//    -> Thermodynamic energy relationship (ideal gas): E_total = E_NS + rho * k = p_static / (gamma - 1) + 0.5 * rho * norm(vel)^2 + rho * k,
//
//    -> State equation (ideal gas) : p_static = rho * T * (nondimensional ? 1. : Rg),
//
//    -> Boussinesq's linear stress tensor: tau_total = (mu + mu_turb) * (grad(vel) + grad(vel)^T) + (zeta - 2 * (mu + mu_turb) / 3) * div(vel) * eye(3) - 2 * rho * k / 3 * eye(3),
//
//    -> mu_turb, P_k, D_k, P_omega_tilde, D_omega_tilde, sigma_k, sigma_omega, sigma_omega2 and F1 come from Menter's SST2003 model.
//
//    -> The (mu + sigma_omega * mu_turb) * norm(grad(omega_tilde))^2 term in the omega-equation appears if we use omega_tilde == ln(Menter's omega). If you don't want to use this
//       logarithmic variable, set omega_tilde == Menter's omega in the equation above, and eliminate that term (P_omega_tilde, D_omega_tilde and F1 will also have to change a little
//       bit, see "rans_sst/sst_model.h" for more info).
//
// Our main references are[https://turbmodels.larc.nasa.gov/sst.html] and ["Discontinuous Galerkin Solution of the Reynolds-Averaged Navier-Stokes and k-\omega turbulence
// model equations", Bassi F., Crivellini A., et al., 2005]. Additional references are ["Ten Years of Industrial Experience with the SST Turbulence Model", Menter F.R, Kuntz M.
// and Langtry R.], and ["Two-Equation Eddy-Viscosity Turbulence Models for Engineering Applications", Menter F. R.]. An important thing to note is that Bassi uses a
// "realizable omega_tilde" instead of the normal omega_tilde to calculate algebraic relationships. We will not use it since it is a classic k-omega model peculiarity, which
// takes into account wheter the low-Reynolds k-omega or the high-Reynolds k-omega model is being used.
//
// NOTE: the k-omega SST model was introduced as as a robust blend of the classic k-omega model (used in the inner regions of boundary layers) and the k-epsilon model (used in
// the free shear flow zones).
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        template<class GrandParentElementType>
        class SST_element : public RANS_element<GrandParentElementType>
        {
            //
            // An element to solve the RANS-SST system. It calls the appropriate SST
            // flux & source functions from "sst_model.h" and uses the SST states &
            // gradients defined in "sst_states.h". Should be used with the SST_mesh
            // class (see "sst_mesh.h").
            //
            // There are 2 popular ways of formulating the RANS-SST problem, we control
            // this with the value of SST_state::state_is_E_total (true if the .E() variable
            // of the state array represents E_total = E_NS + rho * k).
            //
            //  * state_is_E_total = true: the classic formulation using a modified pressure
            //    p = p_static + (2 * rho * k / 3) in the advection flux, and the total energy
            //    E = E_NS + (rho * k) as a state variable (with p_static and E_NS being
            //    the classic Navier-Stokes non-turbulent magnitudes, this is,
            //    E_NS = p_static / (gamma - 1) + 0.5 * rho * (u^2 + v^2 + w^2). The enthalpy
            //    in this problem will stay as (p + E), but taking these new redefined variables.
            //    The (2 / 3 * rho * k) term in the pressure accounts for the bulk term that
            //    appears in the definition of Boussinesq's stress tensor with nonzero turbulent
            //    kinetic energy. The (rho * k) term of the total energy is due to the form that
            //    the Reynolds-averaged total energy equation has when turbulent kinetic energy
            //    is considered. To use this form, one must employ class SST_ideal_gas_thermo as
            //    the thermo_type, in order to apply the new thermodynamic identities. A pro of
            //    this formulation is that the (2 * rho * k / 3) term will be part of the advection
            //    flux, so its numerical treatment will be more adjusted to the real nature of this
            //    term. The same happens for the k-model contribution to the total energy equation,
            //    which will have the form of a diffusion flux.
            //
            // * state_is_E_total = false: a formulation for which both pressure and energy stay equal
            //   to the classic Navier-Stokes variables, so in this case one must use the typical
            //   class Ideal_gas_thermo as thermo_type. With this formulation, the (2 / 3 * rho * k) term
            //   will be included in the diffusion flux as if it were part of the stress tensor. The
            //   k-model contribution to the total energy equation can be rewritten as minus the source
            //   term of the k-equation. See ["Implicit Computation of the Three-Dimensional Compressible
            //   Navier-Stokes Equations Using k-\epsilon Closure", Gerolymos G.A. and Vallet I., 1996] for
            //   an explanation. This is what we'll call "Gerolymos form".
            //


        public:

            using base_type = RANS_element<GrandParentElementType>;
            using interface_type = typename base_type::interface_type;
            using typename base_type::face_interface_type;
            using typename base_type::state_type;
            using typename base_type::flux_type;
            using typename base_type::gradient_type;
            using typename base_type::thermo_type;
            using typename base_type::Primitive_state_variables;

            static constexpr DG_method chosen_DG_method = base_type::chosen_DG_method;
            static constexpr gradient_method chosen_gradient_method = base_type::chosen_gradient_method;
            static constexpr splitform_method chosen_splitform_method = base_type::chosen_splitform_method;
            static constexpr bool nondimensional = base_type::nondimensional;

            static constexpr bool use_log_omega = state_type::use_log_omega;
            static constexpr bool Gerolymos_form = !state_type::state_is_E_total;

            using SST_model_type = SST_model;


            // static coherence checks
            static_assert((!Gerolymos_form && is_SST_thermo<thermo_type>::value) ||
                          (Gerolymos_form && !is_SST_thermo<thermo_type>::value), "naiveDG::SST_element: when Gerolymos_form = false, the thermo_type MUST consider the turbulent kinetic energy, "
                                                                                  "since the \"E\" variable in the state represents the total energy E_total = E_NS + rho * k. When Gerolymos_form = true, "
                                                                                  "the thermo_type should be a classic Navier-Stokes one.");


            template<typename... BaseTypeArgs>
            SST_element(const SST_model_type &model, BaseTypeArgs&&... args) :
                base_type(std::forward<BaseTypeArgs>(args)...),
                _model{ model } {}


            std::pair<scalar, scalar> total_viscosity_and_conductivity(std::size_t ijk, const state_type &q, const gradient_type &g) const override
            {
                (void)ijk;

                // molecular contributions
                const auto mu_molecular = this->_thermo.viscosity(q);
                const auto kappa_molecular = this->_thermo.thermal_conductivity(q);

                // eddy contributions
                const auto inv_rho = 1. / q.rho();
                const auto S = std::sqrt(2. * g.strain_tensor_sumsqr(q, this->_thermo));

                // TODO: add support for overintegration here... taking [ijk] will cause a runtime error,
                // since with overintegration ijk = not_at_common_grid_node == inf
                const auto &d = this->_wall_distances[ijk];
                static_assert(chosen_DG_method != DG_method::overintegration, "naiveDG::SST_element::total_viscosity_and_conductivity: overintegration is not "
                                                                              "supported yet for the RANS-SST system! We would also need to obtain the wall distances of the over-integration nodes...");

#ifdef _MSC_VER
                scalar mu_turb, kappa_turb;
                std::tie(mu_turb, kappa_turb)
#else
                const auto[mu_turb, kappa_turb]
#endif
                    = _model.turbulence_coefficients(q.rho(), q.rhok() * inv_rho, q.rhoomega_tilde() * inv_rho,
                                                     mu_molecular, d, S,
                                                     ternary_constexpr<nondimensional>(this->_thermo.cp_hat(q), this->_thermo.cp(q)));

                return std::make_pair(mu_molecular + mu_turb, kappa_molecular + kappa_turb);

            }


            flux_type diffusion_flux(std::size_t ijk, const state_type &q, const gradient_type &g, std::pair<scalar, scalar> mu_and_kappa_total, scalar mu_artificial) const override
            {
                // get the NS part from the base_type
                auto diff_flux = base_type::diffusion_flux(ijk, q, g, mu_and_kappa_total, mu_artificial);


                const auto inv_rho = 1. / q.rho();
                if_constexpr (Gerolymos_form) {
                    // correct the stress tensor and its work with the bulk term introduced
                    // by the turbulent kinetic energy k
                    const auto tau_k = _model.stress_tensor_bulk_correction(q.rhok());

                    diff_flux(1, 0) -= tau_k;
                    diff_flux(2, 1) -= tau_k;
                    diff_flux(3, 2) -= tau_k;

                    diff_flux(4, 0) -= tau_k * q.rhou() * inv_rho;
                    diff_flux(4, 1) -= tau_k * q.rhov() * inv_rho;
                    diff_flux(4, 2) -= tau_k * q.rhow() * inv_rho;

                }


                // call the SST model to get the rhok and rhoomega_tilde rows
                const auto mu_molecular = this->_thermo.viscosity(q);
                const auto mu_turb = mu_and_kappa_total.first - mu_molecular;


                // TODO: add support for overintegration here... taking [ijk] will cause a runtime error,
                // since with overintegration ijk == not_at_common_grid_node == inf
                const auto &d = this->_wall_distances[ijk];
                static_assert(chosen_DG_method != DG_method::overintegration, "naiveDG::SST_element::total_viscosity_and_conductivity: overintegration is not "
                                                                              "supported yet for the RANS-SST system! We would also need to obtain the wall distances of the over-integration nodes...");

                const auto k_clipped = _model.k_clipped(q.rhok() * inv_rho);
                const auto diff_SST = _model.diffusion_flux(q.rho(), k_clipped, q.rhoomega_tilde() * inv_rho,
                                                            mu_molecular, mu_turb,
                                                            d,
                                                            g.k_gradient(q), g.omega_tilde_gradient(q));


                if_constexpr (!Gerolymos_form) {
                    // include the k diffusion flux in the total energy equation
                    diff_flux(4, 0) += diff_SST.first.x();
                    diff_flux(4, 1) += diff_SST.first.y();
                    diff_flux(4, 2) += diff_SST.first.z();
                }

                diff_flux(5, 0) = diff_SST.first.x();
                diff_flux(5, 1) = diff_SST.first.y();
                diff_flux(5, 2) = diff_SST.first.z();

                diff_flux(6, 0) = diff_SST.second.x();
                diff_flux(6, 1) = diff_SST.second.y();
                diff_flux(6, 2) = diff_SST.second.z();

                return diff_flux;

            }

            flux_type advection_flux(std::size_t ijk, const state_type &q, const Primitive_state_variables &w) const override
            {
                // get the NS part from the base_type
                auto adv_flux = base_type::advection_flux(ijk, q, w);

                // call the SST model to get the rhok and rhoomega_tilde rows
                const auto adv_SST = _model.advection_flux(q.rhok(), q.rhoomega_tilde(), w.u, w.v, w.w);

                adv_flux(5, 0) = adv_SST.first.x();
                adv_flux(5, 1) = adv_SST.first.y();
                adv_flux(5, 2) = adv_SST.first.z();

                adv_flux(6, 0) = adv_SST.second.x();
                adv_flux(6, 1) = adv_SST.second.y();
                adv_flux(6, 2) = adv_SST.second.z();

                return adv_flux;

            }

            flux_type advection_flux_sharp(std::size_t ijk_a, std::size_t ijk_b,
                                           const state_type &q_a, const Primitive_state_variables &w_a,
                                           const state_type &q_b, const Primitive_state_variables &w_b) const override
            {
                // get the NS part from the base_type
                auto adv_flux_sharp = base_type::advection_flux_sharp(ijk_a, ijk_b, q_a, w_a, q_b, w_b);

                // call the SA model to get the rhok and rhoomega_tilde rows
                const auto inv_rho_a = 1. / q_a.rho();
                const auto inv_rho_b = 1. / q_b.rho();
                const auto adv_sharp_SST = _model.advection_flux_sharp(q_a.rhok() * inv_rho_a, q_b.rhok() * inv_rho_b,
                                                                       q_a.rhoomega_tilde() * inv_rho_a, q_b.rhoomega_tilde() * inv_rho_b,
                                                                       adv_flux_sharp(0, 0), adv_flux_sharp(0, 1), adv_flux_sharp(0, 2));

                adv_flux_sharp(5, 0) = adv_sharp_SST.first.x();
                adv_flux_sharp(5, 1) = adv_sharp_SST.first.y();
                adv_flux_sharp(5, 2) = adv_sharp_SST.first.z();

                adv_flux_sharp(6, 0) = adv_sharp_SST.second.x();
                adv_flux_sharp(6, 1) = adv_sharp_SST.second.y();
                adv_flux_sharp(6, 2) = adv_sharp_SST.second.z();

                return adv_flux_sharp;

            }


            state_type source_term(std::size_t ijk, state_type source_ext,
                                   const state_type &q, const gradient_type &g,
                                   const Vector3d &node_coordinates, scalar t) const override
            {
                // call the base type source_term function to get the compressible Navier-Stokes RHS
                source_ext = base_type::source_term(ijk, source_ext, q, g, node_coordinates, t);


                // call the SST_model to get the k and omega rhs, and also add the k term to the energy rhs
                const auto &d = this->_wall_distances[ijk];
                const auto S = std::sqrt(2. * g.strain_tensor_sumsqr(q, this->_thermo));
                const auto inv_rho = 1. / q.rho();
                const auto k_clipped = _model.k_clipped(q.rhok() * inv_rho);
                const auto omega = _model.omega(q.rhoomega_tilde() * inv_rho);
                const auto grad_omega_tilde = g.omega_tilde_gradient(q);
                const auto grad_k = g.k_gradient(q);

                const auto mu_molecular = this->_thermo.viscosity(q);

                const auto mu_turb = _model.turbulent_viscosity(q.rho(), k_clipped, omega,
                                                                mu_molecular,
                                                                d, S);

                const auto source_SST = _model.source_term(q.rho(), k_clipped, omega,
                                                           mu_molecular, mu_turb,
                                                           d,
                                                           dot(grad_omega_tilde, grad_omega_tilde), dot(grad_k, grad_omega_tilde),
                                                           g.velocity_gradient(q, this->_thermo));


                source_ext.rhok() += source_SST.first;
                source_ext.rhoomega_tilde() += source_SST.second;

                if_constexpr (Gerolymos_form) {
                    // add (-k_source_term) to the energy equation.
                    ESTO PUEDE ESTAR MAL SI EL USER METE source_ext.rhok() != 0... cuidado, revisar
                    source_ext.E() -= source_ext.rhok();
                }


                return source_ext;

            }


        private:

            // SST model (const ref to an object owned by the mesh)
            const SST_model_type &_model;


        };


    }


}


#endif