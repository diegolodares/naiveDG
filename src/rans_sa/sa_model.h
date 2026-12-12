#ifndef _NAIVEDG_SA_MODEL_H_
#define _NAIVEDG_SA_MODEL_H_
#pragma once


#include "threed/riemann_solvers.h"
#include "rans_sa/sa_states.h"


//
// Defines the SA_model class, which implements the Spalart-Allmaras constants, fluxes & source term. It also defines
// the SA_Riemann_solver, which implements the appropriate Riemann solver formula for the RANS-Spalart-Allmaras system.
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        template<bool uses_SA_negative_extension = false,
                 bool implements_ft2_term = false>
        struct SA_model
        {
            //
            // Spalart-Allmaras model constants, fluxes & source term
            // (can be checked at https://turbmodels.larc.nasa.gov/spalart.html).
            //
            // NOTE: if use_SA_negative_extension = true, we'll employ the
            //       negative extension of the model.
            //
            // NOTE: if implements_ft2_term = true, we'll apply the ft2 term
            //       of the model.
            //
            // NOTE: I'll leave it with const members for now because I don't
            //       intend to specify the SA model from an input paramfile...
            //

            SA_model() = default;

            SA_model(scalar sigma,
                scalar k,
                scalar cb1,
                scalar cb2,
                scalar cw2,
                scalar cw3,
                scalar ct3,
                scalar ct4,
                scalar cv1,
                scalar Prandtl_turb,
                scalar r_max,
                scalar cvort2,
                scalar cvort3,
                scalar cn1) :
                sigma{ sigma },
                k{ k },
                cb1{ cb1 },
                cb2{ cb2 },
                cw2{ cw2 },
                cw3{ cw3 },
                ct3{ ct3 },
                ct4{ ct4 },
                cv1{ cv1 },
                Prandtl_turb{ std::max(Prandtl_turb, 0.) },
                r_max{ r_max },
                cvort2{ cvort2 },
                cvort3{ cvort3 },
                cn1{ cn1 } {}

            // the default values
            const scalar sigma{ 2. / 3. };
            const scalar k{ 0.41 };
            const scalar cb1{ 0.1355 };
            const scalar cb2{ 0.622 };
            const scalar cw2{ 0.3 };
            const scalar cw3{ 2. };
            const scalar ct3{ 1.2 };
            const scalar ct4{ 0.5 };
            const scalar cv1{ 7.1 };
            const scalar Prandtl_turb{ 0.9 };
            const scalar r_max{ 10. };
            const scalar cvort2{ 0.7 }; // vorticity limiting method
            const scalar cvort3{ 0.9 }; // vorticity limiting method
            const scalar cn1{ 16. };    // SA model negative extension

            // some handy derived values
            const scalar cw1{ cw1_formula(sigma, k, cb1, cb2) };
            const scalar cv1_cube{ cv1 * cv1 * cv1 };
            const scalar cb2_div_sigma{ cb2 / sigma };
            const scalar inv_k2{ 1. / k / k };
            const scalar cb1_div_k2{ cb1 * inv_k2 };
            const scalar cw3_6{ cw3 * cw3 * cw3 * cw3 * cw3 * cw3 };
            const scalar one_plus_cw3_6{ 1. + cw3_6 };
            const scalar cvort2_sqr{ cvort2 * cvort2 };
            const scalar cvort3_minus_2cvort2{ cvort3 - 2. * cvort2 };
            const scalar cvort3_minus_cvort2_sqr{ (cvort3 - cvort2) * (cvort3 - cvort2) };
            const scalar one_minus_ct3_times_cb1{ (1. - ct3) * cb1 };


            constexpr_ std::pair<scalar, scalar> turbulence_coefficients(scalar rhonu_tilde, scalar mu_molecular, scalar cp_nd) const
            {
                //
                // Returns mu_turb and kappa_turb. Safeguards for nu_tilde < 0 (always enforced, regardless of
                // the SA model we're employing)
                //
                // For the dimensional formula, input cp_nd should be cp_nd = Rg * gamma / (gamma - 1). For the
                // non-dimensional formula, input cp_nd should be cp_nd = gamma / (gamma - 1)
                //

                scalar mu_turb{ 0. }, kappa_turb{ 0. };
                if (rhonu_tilde > 0.) {
                    mu_turb = rhonu_tilde * fv1(rhonu_tilde / mu_molecular);
                    kappa_turb = mu_turb * cp_nd / Prandtl_turb;

                }

                return std::make_pair(mu_turb, kappa_turb);

            }


            constexpr_ Vector3d diffusion_flux(scalar rhonu_tilde, scalar mu_molecular, const Vector3d &grad_nu_tilde) const
            {
                //
                // Spalart-Allmaras diffusion flux.
                //
                // NOTE: the fn parameter should be = 1.0 if the SA negative extension isn't used,
                // or if it is used and nu_tilde > 0. Else, it should be calculated as shown at
                // https://turbmodels.larc.nasa.gov/spalart.html
                //

                // the diffusion parameter in the SA equation
                const auto X = rhonu_tilde / mu_molecular;
                const auto c_SA = -std::max(0., (mu_molecular + fn(X) * rhonu_tilde) / sigma);

                return c_SA * grad_nu_tilde;

            }

            static constexpr Vector3d advection_flux(scalar rhonu_tilde, scalar u, scalar v, scalar w)
            {
                //
                // Spalart-Allmaras advection flux.
                //

                return Vector3d{ rhonu_tilde * u, rhonu_tilde * v,  rhonu_tilde * w };

            }

            static constexpr_ Vector3d advection_flux_sharp(scalar nu_tilde_a, scalar nu_tilde_b, scalar rhou_avg, scalar rhov_avg, scalar rhow_avg)
            {
                //
                // Spalart-Allmaras advection flux in split form. Tadmor's condition establishes that, as long
                // as we use the averages from the continuity equation in the SA row, the split form will be valid.
                //

                // SA average
                const auto nu_tilde = 0.5 * (nu_tilde_a + nu_tilde_b);

                // final split form
                return Vector3d{ rhou_avg * nu_tilde, rhov_avg * nu_tilde, rhow_avg * nu_tilde };

            }


            template<bool calculate_creation_term = true>
            constexpr_ scalar source_term(scalar rho,
                                          scalar rhonu_tilde,
                                          scalar grad_nu_tilde_normsqr,
                                          scalar dot_grad_rho_grad_nu_tilde,
                                          scalar mu_molecular, scalar d, scalar Omega) const
            {
                //
                // RHS of the Spalart-Allmaras equation. If calculate_creation_term = false,
                // we will not calculate the creation_term = rho * (production - destruction)
                // of the equation
                //

                // NOTE: we don't implement this term since it is not entropy-stable, and some implementations (e.g., FLUENT,
                // don't even consider it)
                //const auto cross_diffusion_term = (mu_molecular + rhonu_tilde) / sigma / rho * dot_grad_rho_grad_nu_tilde;
                (void)dot_grad_rho_grad_nu_tilde;
                constexpr scalar cross_diffusion_term = 0.;

                const auto gradientsqr_term = cb2_div_sigma * grad_nu_tilde_normsqr;

                if_constexpr (calculate_creation_term) {
                    const auto X = rhonu_tilde / mu_molecular;
                    const auto nu_tilde = rhonu_tilde / rho;

                    return rho * (gradientsqr_term + production_minus_destruction(nu_tilde, d, X, Omega)) - cross_diffusion_term;

                }
                else {
                    (void)d;
                    (void)Omega;
                    return rho * gradientsqr_term - cross_diffusion_term;
                }

            }


            template<bool UseSAneg = uses_SA_negative_extension,
                     typename std::enable_if_t<!UseSAneg>* = nullptr>
            constexpr_ scalar production_minus_destruction(scalar nu_tilde, scalar d, scalar X, scalar Omega) const
            {
                // (production - destruction) when we do not use the negative extension
                const auto nu_tilde_div_d2 = nu_tilde / d / d;

                const auto S_bar = nu_tilde_div_d2 * inv_k2 * fv2(X);

                const auto S_hat = (S_bar >= -cvort2 * Omega) ? S_bar + Omega :
                    Omega * (1. + (cvort2_sqr * Omega + cvort3 * S_bar) / (cvort3_minus_2cvort2 * Omega - S_bar)); // (vorticity limiting method)
                const auto ft2_ = ft2(X);
                const auto production_term = cb1 * (1. - ft2_) * nu_tilde * S_hat;

                const auto inv_S_hat = 1. / std::max(eps, std::abs(S_hat)) * std::copysign(1., S_hat);

                const auto rstar = nu_tilde_div_d2 * inv_k2 * inv_S_hat;
                const auto r = (rstar < r_max && rstar > 0.) ? rstar : r_max;  // account for negative rstar ["A Spalart–Allmaras turbulence model implementation in
                                                                               // a discontinuous Galerkin solver for incompressible flows", Crivellini, 2013]

                const auto destruction_term = nu_tilde * nu_tilde_div_d2 * (cw1 * fw(r) - cb1_div_k2 * ft2_);

                return production_term - destruction_term;

            }

            template<bool UseSAneg = uses_SA_negative_extension,
                     typename std::enable_if_t<UseSAneg>* = nullptr>
            constexpr_ scalar production_minus_destruction(scalar nu_tilde, scalar d, scalar X, scalar Omega) const
            {
                // (production - destruction) when we use the negative extension
                if (nu_tilde > 0.) {
                    return production_minus_destruction<false>(nu_tilde, d, X, Omega); // call the standard model

                }
                else {
                    const auto production_term = one_minus_ct3_times_cb1 * nu_tilde * Omega;
                    const auto destruction_term = -cw1 * nu_tilde * nu_tilde / d / d; // changes sign

                    return production_term - destruction_term;
                }

            }


            template<bool UseSAneg = uses_SA_negative_extension,
                     typename std::enable_if_t<!UseSAneg>* = nullptr>
            constexpr_ scalar creation_jacobian(scalar rho, scalar rhonu_tilde, scalar mu_molecular, scalar d, scalar Omega) const
            {
                //
                // Returns d(creation) / d(rho * nu_tilde) = d(rho * (production - destruction)) / d(rho * nu_tilde),
                // when we are NOT using the negative extension of the model
                //

                // derivative of production term
                const auto X = rhonu_tilde / mu_molecular;
                const auto inv_d2 = 1. / d / d;
                const auto inv_d2k2 = inv_d2 * inv_k2;
                const auto nu_tilde = rhonu_tilde / rho;
                const auto nu_tilde_div_d2 = nu_tilde * inv_d2;
                const auto nu_tilde_div_d2k2 = nu_tilde * inv_d2k2;

                const auto fv2_ = fv2(X);
                const auto fv1_ = fv1(X);
                const auto inv_denom = 1. / (1. + X * fv1_);
                const auto dfv2_drhonu_tilde = (X * fv1_ * (4. - 3. * fv1_) * inv_denom - 1.) * inv_denom / mu_molecular;

                const auto S_bar = nu_tilde_div_d2k2 * fv2_;
                const auto dS_bar_drhonu_tilde = nu_tilde_div_d2k2 * dfv2_drhonu_tilde + fv2_ * inv_d2k2 / rho;

                scalar S_hat, dS_hat_drhonu_tilde;
                if (S_bar >= -cvort2 * Omega) {
                    S_hat = S_bar + Omega;
                    dS_hat_drhonu_tilde = dS_bar_drhonu_tilde;

                }
                else {
                    const auto den = cvort3_minus_2cvort2 * Omega - S_bar;
                    const auto inv_den = 1. / std::max(eps, std::abs(den)) * std::copysign(1., den);

                    S_hat = Omega * (1. + (cvort2_sqr * Omega + cvort3 * S_bar) * inv_den);
                    const auto dS_hat_dS_bar = cvort3_minus_cvort2_sqr * Omega * Omega * inv_den * inv_den;

                    dS_hat_drhonu_tilde = dS_hat_dS_bar * dS_bar_drhonu_tilde;
                }

                const auto ft2_ = ft2(X);
                const auto dft2_drhonu_tilde = -2. * X * ct4 * ft2_ / mu_molecular;

                const auto production_factor = cb1 * (1. - ft2_);
                const auto dprod_drhonu_tilde = production_factor * S_hat + rhonu_tilde * (-cb1 * S_hat * dft2_drhonu_tilde + production_factor * dS_hat_drhonu_tilde);


                // derivative of destruction term
                const auto inv_S_hat = 1. / std::max(eps, std::abs(S_hat)) * std::copysign(1., S_hat);
                const auto rstar = nu_tilde_div_d2k2 * inv_S_hat;


                scalar dfw_drhonu_tilde;
                scalar r;
                if (rstar < r_max && rstar > 0.) { // account for negative rstar ["A Spalart–Allmaras turbulence model implementation in
                                                   // a discontinuous Galerkin solver for incompressible flows", Crivellini, 2013]
                    r = rstar;

                    const auto dr_drhonu_tilde = inv_S_hat * (inv_d2k2 / rho - rstar * dS_hat_drhonu_tilde);

                    const auto r5 = r * r * r * r * r;
                    const auto g = r * (1. + cw2 * (r5 - 1.));
                    const auto g6 = g * g * g * g * g * g;
                    const auto inv_den = 1. / (g6 + cw3_6);

                    const auto dg_dr = 1. + cw2 * (6 * r5 - 1.);
                    const auto dfw_dg = std::pow(one_plus_cw3_6 * inv_den, 1. / 6.) * (1. - g6 * inv_den);

                    dfw_drhonu_tilde = dfw_dg * dg_dr * dr_drhonu_tilde;

                }
                else {
                    r = r_max;

                    dfw_drhonu_tilde = 0.; // since dr_drhonu_tilde = 0.
                 
                }

                const auto ddest_drhonu_tilde = nu_tilde_div_d2 * (rhonu_tilde * (cw1 * dfw_drhonu_tilde - cb1_div_k2 * dft2_drhonu_tilde) +
                    2 * (cw1 * fw(r) - cb1_div_k2 * ft2_));


                return  dprod_drhonu_tilde - ddest_drhonu_tilde;

            }

            template<bool UseSAneg = uses_SA_negative_extension,
                     typename std::enable_if_t<UseSAneg>* = nullptr>
            constexpr_ scalar creation_jacobian(scalar rho, scalar rhonu_tilde, scalar mu_molecular, scalar d, scalar Omega) const
            {
                //
                // Returns d(creation) / d(rho * nu_tilde) = d(rho * (production - destruction)) / d(rho * nu_tilde),
                // when we are using the negative extension of the model
                //

                if (rhonu_tilde > 0.) {
                    return creation_jacobian<false>(rho, rhonu_tilde, mu_molecular, d, Omega); // call the normal model

                }
                else {
                    const auto dprod_drhonu_tilde = one_minus_ct3_times_cb1 * Omega / rho;
                    const auto ddest_drhonu_tilde = -2. * cw1 * rhonu_tilde / rho / d / d;

                    return dprod_drhonu_tilde - ddest_drhonu_tilde;
                }

            }


            template<bool UseSAneg = uses_SA_negative_extension,
                     typename std::enable_if_t<!UseSAneg>* = nullptr>
            constexpr scalar fn(scalar nu_tilde_div_nu) const
            {
                // fn when we do not use the negative extension
                (void)nu_tilde_div_nu;
                return 1.;
            }

            template<bool UseSAneg = uses_SA_negative_extension,
                     typename std::enable_if_t<UseSAneg>* = nullptr>
            constexpr_ scalar fn(scalar nu_tilde_div_nu) const
            {
                // fn when we use the negative extension
                if (nu_tilde_div_nu < 0.) {
                    const auto X3 = nu_tilde_div_nu * nu_tilde_div_nu * nu_tilde_div_nu;
                    return (cn1 + X3) / (cn1 - X3);
                }
                else {
                    return 1.;
                }

            }


            constexpr_ scalar fv1(scalar nu_tilde_div_nu) const
            {
                const auto X3 = nu_tilde_div_nu * nu_tilde_div_nu * nu_tilde_div_nu;
                return X3 / (X3 + cv1_cube);
            }


        private:

            static constexpr scalar cw1_formula(scalar sigma, scalar k, scalar cb1, scalar cb2)
            {
                return cb1 / k / k + (1. + cb2) / sigma;
            }

            constexpr scalar fv2(scalar nu_tilde_div_nu) const
            {
                return 1. - nu_tilde_div_nu / (1. + nu_tilde_div_nu * fv1(nu_tilde_div_nu));
            }

            constexpr_ scalar ft2(scalar nu_tilde_div_nu) const
            {
                if_constexpr (implements_ft2_term) {
                    return ct3 * std::exp(-ct4 * nu_tilde_div_nu * nu_tilde_div_nu);
                }
                else {
                    return 0;
                }
            }

            constexpr_ scalar fw(scalar r) const
            {
                const auto r5 = r * r * r * r * r;
                const auto g = r * (1. + cw2 * (r5 - 1.));

                const auto g6 = g * g * g * g * g * g;
                return g * std::pow(one_plus_cw3_6 / (g6 + cw3_6), 1. / 6.);
            }


        };


        template<Riemann_formula chosen_Riemann_formula = Riemann_formula::Lax_Friedrichs,
                 gradient_method chosen_gradient_method = gradient_method::BR1,
                 splitform_method chosen_averaging_formula = splitform_method::Pirozzoli,
                 bool nondimensional = true,
                 typename ThermoType = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>>
        class SA_Riemann_solver : public compressible_Navier_Stokes::Riemann_solver<chosen_Riemann_formula, chosen_gradient_method, chosen_averaging_formula, nondimensional, ThermoType>
        {
            //
            // Riemann solver for the compressible RANS-Spalart-Allmaras system.
            //
            // The numerical flux for the nu_tilde equation will have the typical 1D
            // advection form, Fstar = flux_average - 0.5 * lambda * abs(flux_jacob) * state_jump ,
            // where lambda = 0. for central fluxes and lambda = 1. for upwind fluxes.
            //

        public:

            using base_type = compressible_Navier_Stokes::Riemann_solver<chosen_Riemann_formula, chosen_gradient_method, chosen_averaging_formula, nondimensional, ThermoType>;
            using contraflux_star_type = SA_state::contraflux_type;


            using base_type::base_type;


#ifndef VIB
        protected:
#else
        public:
#endif

            contraflux_star_type advection_flux_star(const SA_state &q_m, const SA_state &q_p, const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2) const
            {
                // Euler term
                const auto Fstar_Euler = base_type::advection_flux_star(q_m, q_p, n, tan1, tan2);

                // SA term, classic 1D advection formula
                const auto &rhou_n = Fstar_Euler[0];
                const auto nu_tilde_m = q_m.rhonu_tilde() / q_m.rho();
                const auto nu_tilde_p = q_p.rhonu_tilde() / q_p.rho();

                const auto nu_tilde_avg = 0.5 * (nu_tilde_m + nu_tilde_p);

                auto Fstar_SA = rhou_n * nu_tilde_avg;

                if_constexpr (base_type::chosen_Riemann_formula != Riemann_formula::central) {
                    // we'll use upwind except when we've also selected central fluxes
                    // for the Euler part.
                    const auto nu_tilde_jump = nu_tilde_p - nu_tilde_m;
                    Fstar_SA -= 0.5 * std::abs(rhou_n) * nu_tilde_jump;

                }

                return contraflux_star_type{ Fstar_Euler, Fstar_SA };

            }


        };

    }

}


#endif
