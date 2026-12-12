#ifndef _NAIVEDG_FLUXES_H_
#define _NAIVEDG_FLUXES_H_


#include "threed/states.h"


//
// Defines fluxes (diffusion, advection and advection-sharp) for our equations. It also defines the enum "splitform_method",
// to choose how to calculate the volumetric sharp advection flux (only active when we select DG_method::splitform for our elements).
//


namespace naiveDG
{
    enum_class splitform_method
    {
        // when the DG_method::splitform is selected (see "elements.h"), determines how the volumetric advection flux is calculated

        Pirozzoli = 0u,                     // Pirozzoli split form (our favourite one)
        Chandrasekar,                       // energy and entropy conserving flux, by Chandrasekar
        Ducros,                             // Ducros split form
        Morinishi,                          // Morinishi split form
        Kennedy_Gruber,                     // Kennedy-Gruber split form
        entropy_conserving,                 // entropy conserving flux, by Ismail and Roe
        stdDG                               // mimics the standard DG method

    };


    //
    // Fluxes for the compressible NS equations
    //

    namespace compressible_Navier_Stokes
    {

        //
        // Diffusion flux impl
        //

        constexpr_ pure_function Vector6d stress_tensor(scalar mu, scalar zeta, const Matrix3x3 &velocity_gradient)
        {
            //
            // Returns the 6 independent entries of the (symmetric) Navier-Stokes stress tensor tau, this is,
            // [tau_xx; tau_xy; tau_xz; tau_yy; tau_yz; tau_zz]. Input zeta is the "second viscosity" (typically
            // zero), and lambda = zeta - 2 / 3 * mu, where lambda is the "bulk viscosity", so that
            //
            //    tau = lambda * div(velocity) * eye(3) + mu * (grad(velocity) + grad(velocity)^T).
            //

            // grad(velocity) = [
            const auto &du_dx = velocity_gradient.xx(); const auto &du_dy = velocity_gradient.xy(); const auto &du_dz = velocity_gradient.xz();
            const auto &dv_dx = velocity_gradient.yx(); const auto &dv_dy = velocity_gradient.yy(); const auto &dv_dz = velocity_gradient.yz();
            const auto &dw_dx = velocity_gradient.zx(); const auto &dw_dy = velocity_gradient.zy(); const auto &dw_dz = velocity_gradient.zz();
            // ]

            const auto twomu = 2. * mu;
            const auto lambda = zeta - (twomu / 3.);
            const auto bulk = lambda * (du_dx + dv_dy + dw_dz);

            const auto tau_xx = bulk + twomu * du_dx;
            const auto tau_yy = bulk + twomu * dv_dy;
            const auto tau_zz = bulk + twomu * dw_dz;

            const auto tau_xy = mu * (dv_dx + du_dy); // == tau_yx, by symmetry
            const auto tau_xz = mu * (du_dz + dw_dx); // == tau_zx, by symmetry
            const auto tau_yz = mu * (dw_dy + dv_dz); // == tau_zy, by symmetry

            return Vector6d{ tau_xx, tau_xy, tau_xz, tau_yy, tau_yz, tau_zz };

        }


        constexpr_ pure_function State::flux_type diffusion_flux(scalar u, scalar v, scalar w,
                                                                 scalar mu, scalar zeta, scalar kappa,
                                                                 const Matrix3x3 &velocity_gradient,
                                                                 const Vector3d &temperature_gradient)
        {
            //
            // Navier-Stokes diffusion (viscous + heat) flux.
            //

            const auto tau = stress_tensor(mu, zeta, velocity_gradient);
            const auto &tau_xx = tau[0];
            const auto &tau_xy = tau[1];
            const auto &tau_xz = tau[2];
            const auto &tau_yy = tau[3];
            const auto &tau_yz = tau[4];
            const auto &tau_zz = tau[5];

            const auto viscous_work_x = tau_xx * u + tau_xy * v + tau_xz * w;
            const auto viscous_work_y = tau_xy * u + tau_yy * v + tau_yz * w;
            const auto viscous_work_z = tau_xz * u + tau_yz * v + tau_zz * w;

            const auto &dT_dx = temperature_gradient.x();
            const auto &dT_dy = temperature_gradient.y();
            const auto &dT_dz = temperature_gradient.z();

            const auto heat_x = kappa * dT_dx;
            const auto heat_y = kappa * dT_dy;
            const auto heat_z = kappa * dT_dz;

            return State::flux_type{ 0.,                      0.,                       0.,
                                    -tau_xx,                  -tau_xy,                  -tau_xz,
                                    -tau_xy,                  -tau_yy,                  -tau_yz,
                                    -tau_xz,                  -tau_yz,                  -tau_zz,
                                    -viscous_work_x - heat_x, -viscous_work_y - heat_y, -viscous_work_z - heat_z };

        }


        //
        // Advection flux impl
        //

        constexpr_ pure_function State::flux_type advection_flux(scalar rhou, scalar rhov, scalar rhow,
                                                                 scalar u, scalar v, scalar w,
                                                                 scalar p, scalar H)
        {
            //
            // Euler advection flux.
            //

            const auto rhouv = rhou * v;
            const auto rhouw = rhou * w;
            const auto rhovw = rhov * w;

            return State::flux_type{ rhou,         rhov,         rhow,
                                     rhou * u + p, rhouv,        rhouw,
                                     rhouv,        rhov * v + p, rhovw,
                                     rhouw,        rhovw,        rhow * w + p,
                                     H * u,        H * v,        H * w };

        }


        //
        // Advection flux in split form impl: we'll need a "primitive state" representation to store handy values:
        // this primitive state representation must provide us pressure (.p), enthalpy (.H) and velocity components (.u, .v, .w)
        // obtained from the state vector values.
        //

        template<splitform_method SM,
                typename InputStateType, typename PrimitiveStateType, typename ThermoType,
                typename std::enable_if_t<SM == splitform_method::Pirozzoli>* = nullptr>
        constexpr_  pure_function State::flux_type advection_flux_sharp(const InputStateType &q_a, const PrimitiveStateType &w_a,
                                                                        const InputStateType &q_b, const PrimitiveStateType &w_b,
                                                                        const ThermoType &thermo_)
        {
            //
            // Euler advection flux in Pirozzoli split form.
            //

            static_assert(is_valid_primitive_state_representation<PrimitiveStateType>::value, "naiveDG::compressible_Navier_Stokes::advection_flux_sharp: the "
                "PrimitiveStateType template parameter is not a valid primitive state representation, in a fluid-dynamics context.");


            (void)thermo_;

            const auto ha = w_a.H / q_a.rho();
            const auto hb = w_b.H / q_b.rho();

            const auto rho = 0.5 * (q_a.rho() + q_b.rho());
            const auto u = 0.5 * (w_a.u + w_b.u);
            const auto v = 0.5 * (w_a.v + w_b.v);
            const auto w = 0.5 * (w_a.w + w_b.w);
            const auto p = 0.5 * (w_a.p + w_b.p);
            const auto h = 0.5 * (ha + hb);

            const auto rhou = rho * u;
            const auto rhov = rho * v;
            const auto rhow = rho * w;

            const auto rhouu = rho * u * u;
            const auto rhovv = rho * v * v;
            const auto rhoww = rho * w * w;

            const auto rhouv = rho * u * v;
            const auto rhouw = rho * u * w;
            const auto rhovw = rho * v * w;

            const auto Hu = rho * u * h;
            const auto Hv = rho * v * h;
            const auto Hw = rho * w * h;

            return State::flux_type{ rhou,      rhov,      rhow,
                                     rhouu + p, rhouv,     rhouw,
                                     rhouv,     rhovv + p, rhovw,
                                     rhouw,     rhovw,     rhoww + p,
                                     Hu,        Hv,        Hw };
        }

        template<splitform_method SM,
                 typename InputStateType, typename PrimitiveStateType, typename ThermoType,
                 typename std::enable_if_t<SM == splitform_method::Chandrasekar>* = nullptr>
        constexpr_ pure_function State::flux_type advection_flux_sharp(const InputStateType &q_a, const PrimitiveStateType &w_a,
                                                                       const InputStateType &q_b, const PrimitiveStateType &w_b,
                                                                       const ThermoType &thermo_)
        {
            //
            // Euler advection flux in energy and entropy conserving split form, by Chandrasekar. Assumes ideal gas.
            //

            static_assert(is_valid_primitive_state_representation<PrimitiveStateType>::value, "naiveDG::compressible_Navier_Stokes::advection_flux_sharp: the "
                "PrimitiveStateType template parameter is not a valid primitive state representation, in a fluid-dynamics context.");


            const auto beta1 = 0.5 * q_a.rho() / w_a.p;
            const auto beta2 = 0.5 * q_b.rho() / w_b.p;
            const auto betalog = logmean<scalar>(beta1, beta2);

            const auto rho = logmean<scalar>(q_a.rho(), q_b.rho());
            const auto u = 0.5 * (w_a.u + w_b.u);
            const auto v = 0.5 * (w_a.v + w_b.v);
            const auto w = 0.5 * (w_a.w + w_b.w);
            const auto kin = 0.5 * (w_a.u * w_a.u + w_a.v * w_a.v + w_a.w * w_a.w +
                w_b.u * w_b.u + w_b.v * w_b.v + w_b.w * w_b.w);

            const auto uu = u * u;
            const auto vv = v * v;
            const auto ww = w * w;

            const auto gamma = thermo_.gamma(q_a);

            const auto p = 0.5 * (q_a.rho() + q_b.rho()) / (beta1 + beta2);
            const auto h = 0.5 / (betalog * (gamma - 1.)) - 0.5 * kin + p / rho + uu + vv + ww;

            const auto rhou = rho * u;
            const auto rhov = rho * v;
            const auto rhow = rho * w;

            const auto rhouu = rho * uu;
            const auto rhovv = rho * vv;
            const auto rhoww = rho * ww;

            const auto rhouv = rho * u * v;
            const auto rhouw = rho * u * w;
            const auto rhovw = rho * v * w;

            const auto Hu = rho * u * h;
            const auto Hv = rho * v * h;
            const auto Hw = rho * w * h;

            return State::flux_type{ rhou,      rhov,      rhow,
                                     rhouu + p, rhouv,     rhouw,
                                     rhouv,     rhovv + p, rhovw,
                                     rhouw,     rhovw,     rhoww + p,
                                     Hu,        Hv,        Hw };

        }

        template<splitform_method SM,
                 typename InputStateType, typename PrimitiveStateType, typename ThermoType,
                 typename std::enable_if_t<SM == splitform_method::Ducros>* = nullptr>
        constexpr_ pure_function State::flux_type advection_flux_sharp(const InputStateType &q_a, const PrimitiveStateType &w_a,
                                                                       const InputStateType &q_b, const PrimitiveStateType &w_b,
                                                                       const ThermoType &thermo_)
        {
            //
            // Euler advection flux in Ducros split form.
            //

            static_assert(is_valid_primitive_state_representation<PrimitiveStateType>::value, "naiveDG::compressible_Navier_Stokes::advection_flux_sharp: the "
                "PrimitiveStateType template parameter is not a valid primitive state representation, in a fluid-dynamics context.");


            (void)thermo_;

            const auto rho = 0.5 * (q_a.rho() + q_b.rho());
            const auto u = 0.5 * (w_a.u + w_b.u);
            const auto v = 0.5 * (w_a.v + w_b.v);
            const auto w = 0.5 * (w_a.w + w_b.w);
            const auto p = 0.5 * (w_a.p + w_b.p);
            const auto H = 0.5 * (w_a.H + w_b.H);
            const auto rhou_avg = 0.5 * (q_a.rhou() + q_b.rhou());
            const auto rhov_avg = 0.5 * (q_a.rhov() + q_b.rhov());
            const auto rhow_avg = 0.5 * (q_a.rhow() + q_b.rhow());

            const auto rhou = rho * u;
            const auto rhov = rho * v;
            const auto rhow = rho * w;

            const auto rhouu = rhou_avg * u;
            const auto rhovv = rhov_avg * v;
            const auto rhoww = rhow_avg * w;

            const auto rhouv_F = rhov_avg * u;
            const auto rhouw_F = rhow_avg * u;

            const auto rhouv_G = rhou_avg * v;
            const auto rhovw_G = rhow_avg * v;

            const auto rhouw_H = rhou_avg * w;
            const auto rhovw_H = rhov_avg * w;

            const auto Hu = H * u;
            const auto Hv = H * v;
            const auto Hw = H * w;

            return State::flux_type{ rhou,      rhov,      rhow,
                                     rhouu + p, rhouv_G,   rhouw_H,
                                     rhouv_F,   rhovv + p, rhovw_H,
                                     rhouw_F,   rhovw_G,   rhoww + p,
                                     Hu,        Hv,        Hw };
        }

        template<splitform_method SM,
                 typename InputStateType, typename PrimitiveStateType, typename ThermoType,
                 typename std::enable_if_t<SM == splitform_method::Morinishi>* = nullptr>
        constexpr_ pure_function State::flux_type advection_flux_sharp(const InputStateType &q_a, const PrimitiveStateType &w_a,
                                                                       const InputStateType &q_b, const PrimitiveStateType &w_b,
                                                                       const ThermoType &thermo_)
        {
            //
            // Euler advection flux in Morinishi split form.
            //

            static_assert(is_valid_primitive_state_representation<PrimitiveStateType>::value, "naiveDG::compressible_Navier_Stokes::advection_flux_sharp: the "
                "PrimitiveStateType template parameter is not a valid primitive state representation, in a fluid-dynamics context.");


            (void)thermo_;

            const auto rhoe_p_a = w_a.H - 0.5 * (w_a.u * w_a.u + w_a.v * w_a.v + w_a.w * w_a.w);
            const auto rhoe_p_b = w_b.H - 0.5 * (w_b.u * w_b.u + w_b.v * w_b.v + w_b.w * w_b.w);

            const auto u = 0.5 * (w_a.u + w_b.u);
            const auto v = 0.5 * (w_a.v + w_b.v);
            const auto w = 0.5 * (w_a.w + w_b.w);
            const auto p = 0.5 * (w_a.p + w_b.p);
            const auto rhoe_p_u = 0.5 * (rhoe_p_a * w_a.u + rhoe_p_b * w_b.u);
            const auto rhoe_p_v = 0.5 * (rhoe_p_a * w_a.v + rhoe_p_b * w_b.v);
            const auto rhoe_p_w = 0.5 * (rhoe_p_a * w_a.w + rhoe_p_b * w_b.w);

            const auto rhou = 0.5 * (q_a.rhou() + q_b.rhou());
            const auto rhov = 0.5 * (q_a.rhov() + q_b.rhov());
            const auto rhow = 0.5 * (q_a.rhow() + q_b.rhow());

            const auto rhou2_a = q_a.rhou() * w_a.u;
            const auto rhou2_b = q_b.rhou() * w_b.u;

            const auto rhouv_a = q_a.rhou() * w_a.v;
            const auto rhouv_b = q_b.rhou() * w_b.v;

            const auto rhouw_a = q_a.rhou() * w_a.w;
            const auto rhouw_b = q_b.rhou() * w_b.w;

            const auto rhou2_avg = 0.5 * (rhou2_a + rhou2_b);
            const auto rhou3_avg = 0.5 * (rhou2_a * w_a.u + rhou2_b * w_b.u);

            const auto rhouv_avg = 0.5 * (rhouv_a + rhouv_b);
            const auto rhouv2_avg = 0.5 * (rhouv_a * w_a.v + rhouv_b * w_b.v);

            const auto rhouw_avg = 0.5 * (rhouw_a + rhouw_b);
            const auto rhouw2_avg = 0.5 * (rhouw_a * w_a.w + rhouw_b * w_b.w);

            const auto rhov2_a = q_a.rhov() * w_a.v;
            const auto rhov2_b = q_b.rhov() * w_b.v;

            const auto rhovw_a = q_a.rhov() * w_a.w;
            const auto rhovw_b = q_b.rhov() * w_b.w;

            const auto rhov2_avg = 0.5 * (rhov2_a + rhov2_b);
            const auto rhov3_avg = 0.5 * (rhov2_a * w_a.v + rhov2_b * w_b.v);

            const auto rhovw_avg = 0.5 * (rhovw_a + rhovw_b);
            const auto rhou2v_avg = 0.5 * (rhouv_a * w_a.u + rhouv_b * w_b.u);
            const auto rhovw2_avg = 0.5 * (rhovw_a * w_a.w + rhovw_b * w_b.w);

            const auto rhow2_a = q_a.rhow() * w_a.w;
            const auto rhow2_b = q_b.rhow() * w_b.w;

            const auto rhow2_avg = 0.5 * (rhow2_a + rhow2_b);
            const auto rhow3_avg = 0.5 * (rhow2_a * w_a.w + rhow2_b * w_b.w);

            const auto rhou2w_avg = 0.5 * (rhouw_a * w_a.u + rhouw_b * w_b.u);
            const auto rhov2w_avg = 0.5 * (rhovw_a * w_a.v + rhovw_b * w_b.v);


            const auto rhouu = rhou * u;
            const auto rhovv = rhov * v;
            const auto rhoww = rhow * w;

            const auto rhouv_F = rhou * v;
            const auto rhouw_F = rhou * w;

            const auto rhouv_G = rhov * u;
            const auto rhovw_G = rhov * w;

            const auto rhouw_H = rhow * u;
            const auto rhovw_H = rhow * v;

            const auto Hu = rhoe_p_u + rhou2_avg * u + rhouv_avg * v + rhouw_avg * w - 0.5 * (rhou3_avg + rhouv2_avg + rhouw2_avg);
            const auto Hv = rhoe_p_v + rhouv_avg * u + rhov2_avg * v + rhovw_avg * w - 0.5 * (rhou2v_avg + rhov3_avg + rhovw2_avg);
            const auto Hw = rhoe_p_w + rhouw_avg * u + rhovw_avg * v + rhow2_avg * w - 0.5 * (rhou2w_avg + rhov2w_avg + rhow3_avg);

            return State::flux_type{ rhou,      rhov,      rhow,
                                     rhouu + p, rhouv_G,   rhouw_H,
                                     rhouv_F,   rhovv + p, rhovw_H,
                                     rhouw_F,   rhovw_G,   rhoww + p,
                                     Hu,        Hv,        Hw };

        }

        template<splitform_method SM,
                 typename InputStateType, typename PrimitiveStateType, typename ThermoType,
                 typename std::enable_if_t<SM == splitform_method::Kennedy_Gruber>* = nullptr>
        constexpr_ pure_function State::flux_type advection_flux_sharp(const InputStateType &q_a, const PrimitiveStateType &w_a,
                                                                       const InputStateType &q_b, const PrimitiveStateType &w_b,
                                                                       const ThermoType &thermo_)
        {

            //
            // Euler advection flux in Kennedy-Gruber split form.
            //

            static_assert(is_valid_primitive_state_representation<PrimitiveStateType>::value, "naiveDG::compressible_Navier_Stokes::advection_flux_sharp: the "
                "PrimitiveStateType template parameter is not a valid primitive state representation, in a fluid-dynamics context.");

            const auto E_div_rho_a = q_a.E() / q_a.rho();
            const auto E_div_rho_b = q_b.E() / q_b.rho();

            const auto rho = 0.5 * (q_a.rho() + q_b.rho());
            const auto u = 0.5 * (w_a.u + w_b.u);
            const auto v = 0.5 * (w_a.v + w_b.v);
            const auto w = 0.5 * (w_a.w + w_b.w);
            const auto p = 0.5 * (w_a.p + w_b.p);
            const auto E_div_rho = 0.5 * (E_div_rho_a + E_div_rho_b);

            const auto E = rho * E_div_rho;
            const auto H = thermo_.enthalpy(E, p);

            const auto rhou = rho * u;
            const auto rhov = rho * v;
            const auto rhow = rho * w;

            const auto rhouu = rho * u * u;
            const auto rhovv = rho * v * v;
            const auto rhoww = rho * w * w;

            const auto rhouv = rho * u * v;
            const auto rhouw = rho * u * w;
            const auto rhovw = rho * v * w;

            const auto Hu = H * u;
            const auto Hv = H * v;
            const auto Hw = H * w;

            return State::flux_type{ rhou,      rhov,      rhow,
                                     rhouu + p, rhouv,     rhouw,
                                     rhouv,     rhovv + p, rhovw,
                                     rhouw,     rhovw,     rhoww + p,
                                     Hu,        Hv,        Hw };

        }


        template<splitform_method SM,
                 typename InputStateType, typename PrimitiveStateType, typename ThermoType,
                 typename std::enable_if_t<SM == splitform_method::entropy_conserving>* = nullptr>
        constexpr_ pure_function State::flux_type advection_flux_sharp(const InputStateType &q_a, const PrimitiveStateType &w_a,
                                                                       const InputStateType &q_b, const PrimitiveStateType &w_b,
                                                                       const ThermoType &thermo_)
        {

            //
            // Euler advection flux in entropy conserving split form, by Ismail and Roe. Assumes ideal gas.
            //

            static_assert(is_valid_primitive_state_representation<PrimitiveStateType>::value, "naiveDG::compressible_Navier_Stokes::advection_flux_sharp: the "
                "PrimitiveStateType template parameter is not a valid primitive state representation, in a fluid-dynamics context.");


            const auto Roe_parameter_vector = [](scalar rho, scalar u, scalar v, scalar w, scalar p) -> Vector5d
            {
                Vector5d z;

                z[4] = std::sqrt(rho * p);
                z[0] = rho / z[4];
                z[1] = z[0] * u;
                z[2] = z[0] * v;
                z[3] = z[0] * w;

                return z;

            };

            const auto z1 = Roe_parameter_vector(q_a.rho(), w_a.u, w_a.v, w_a.w, w_a.p);
            const auto z2 = Roe_parameter_vector(q_b.rho(), w_b.u, w_b.v, w_b.w, w_b.p);

            const decltype(z1) z_avg = { 0.5 * (z1[0] + z2[0]),
                0.5 * (z1[1] + z2[1]),
                0.5 * (z1[2] + z2[2]),
                0.5 * (z1[3] + z2[3]),
                0.5 * (z1[4] + z2[4]) };
            const auto inv_z_avg0 = 1. / z_avg[0];

            const auto z0log = logmean<scalar>(z1[0], z2[0]);
            const auto z4log = logmean<scalar>(z1[4], z2[4]);

            const auto rho = z_avg[0] * z4log;
            const auto u = z_avg[1] * inv_z_avg0;
            const auto v = z_avg[2] * inv_z_avg0;
            const auto w = z_avg[3] * inv_z_avg0;
            const auto p = z_avg[4] * inv_z_avg0;

            const auto uu = u * u;
            const auto vv = v * v;
            const auto ww = w * w;

            const auto gamma = thermo_.gamma(q_a);

            const auto pz = ((gamma + 1.) * z4log / z0log + (gamma - 1) * p) / (2. * gamma);
            const auto h = gamma / (gamma - 1.) * pz / rho + 0.5 * (uu + vv + ww);

            const auto rhou = rho * u;
            const auto rhov = rho * v;
            const auto rhow = rho * w;

            const auto rhouu = rho * uu;
            const auto rhovv = rho * vv;
            const auto rhoww = rho * ww;

            const auto rhouv = rho * u * v;
            const auto rhouw = rho * u * w;
            const auto rhovw = rho * v * w;

            const auto Hu = rho * u * h;
            const auto Hv = rho * v * h;
            const auto Hw = rho * w * h;


            return State::flux_type{ rhou,      rhov,      rhow,
                                     rhouu + p, rhouv,     rhouw,
                                     rhouv,     rhovv + p, rhovw,
                                     rhouw,     rhovw,     rhoww + p,
                                     Hu,        Hv,        Hw };


        }

        template<splitform_method SM,
                 typename InputStateType, typename PrimitiveStateType, typename ThermoType,
                 typename std::enable_if_t<SM == splitform_method::stdDG>* = nullptr>
        constexpr_ pure_function State::flux_type advection_flux_sharp(const InputStateType &q_a, const PrimitiveStateType &w_a,
                                                                       const InputStateType &q_b, const PrimitiveStateType &w_b,
                                                                       const ThermoType &thermo_)
        {

            //
            // Euler advection flux in standard DG split form. Only for validation purposes,
            // since it mimics the standard DG method, but involving more operations.
            //

            static_assert(is_valid_primitive_state_representation<PrimitiveStateType>::value, "naiveDG::compressible_Navier_Stokes::advection_flux_sharp: the "
                "PrimitiveStateType template parameter is not a valid primitive state representation, in a fluid-dynamics context.");


            (void)thermo_;

            const auto rhou = q_a.rhou() + q_b.rhou();
            const auto rhov = q_a.rhov() + q_b.rhov();
            const auto rhow = q_a.rhow() + q_b.rhow();

            const auto rhouu = q_a.rhou() * w_a.u + q_b.rhou() * w_b.u;
            const auto rhovv = q_a.rhov() * w_a.v + q_b.rhov() * w_b.v;
            const auto rhoww = q_a.rhow() * w_a.w + q_b.rhow() * w_b.w;

            const auto rhouv = q_a.rhou() * w_a.v + q_b.rhou() * w_b.v;
            const auto rhouw = q_a.rhou() * w_a.w + q_b.rhou() * w_b.w;
            const auto rhovw = q_a.rhov() * w_a.w + q_b.rhov() * w_b.w;

            const auto p = w_a.p + w_b.p;
            const auto Hu = w_a.H * w_a.u + w_b.H * w_b.u;
            const auto Hv = w_a.H * w_a.v + w_b.H * w_b.v;
            const auto Hw = w_a.H * w_a.w + w_b.H * w_b.w;


            return State::flux_type{ rhou,      rhov,      rhow,
                                     rhouu + p, rhouv,     rhouw,
                                     rhouv,     rhovv + p, rhovw,
                                     rhouw,     rhovw,     rhoww + p,
                                     Hu,        Hv,        Hw } * 0.5;

        }


    }


    //
    // String utility
    //

#define _STR2ENUM(_ENUM, _S) if (str == #_S) return _ENUM::_S;

    inline splitform_method str2splitform_method(const std::string &str) noexcept(false)
    {
        _STR2ENUM(splitform_method, Pirozzoli)
        _STR2ENUM(splitform_method, Chandrasekar)
        _STR2ENUM(splitform_method, Ducros)
        _STR2ENUM(splitform_method, Morinishi)
        _STR2ENUM(splitform_method, Kennedy_Gruber)
        _STR2ENUM(splitform_method, entropy_conserving)
        _STR2ENUM(splitform_method, stdDG)
        
        std::runtime_error excp("naiveDG::str2splitform_method: undefined splitform_method.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    // macro cleanup
#undef _STR2ENUM


}


#endif