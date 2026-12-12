#ifndef _NAIVEDG_IB_EXTERNAL_H_
#define _NAIVEDG_IB_EXTERNAL_H_
#pragma once


#include "threed/externals.h"
#include "rans_sa/sa_states.h"


namespace naiveDG
{
    enum_class IB_wall_model_formula
    {
        //
        // Enumerates the ways we have of representing an immersed wall
        //

        linear,
        logarithmic,
        Musker,
        SA
    };

    template<IB_wall_model_formula WallModelFormula>
    struct Wall_model {};

    template<>
    struct Wall_model<IB_wall_model_formula::logarithmic>
    {
        //
        // Contains the expressions uplus = f(yplus) and duplus / dyplus for von Karman's
        // law of the wall.
        //

        static constexpr scalar inv_von_Karman_kappa = 1. / 0.41;
        static constexpr scalar Cplus = 5.2;


        static double calculate_yplus_intersect() noexcept(false)
        {
            const std::size_t max_iters = 1000u;
            const scalar tol = 1e-10;
            const scalar seed = 11.0;

//#define _FPITER
#ifdef _FPITER
            // fixed-point iteration
#ifdef _MSC_VER
            scalar yplus_intersect;
            int exitflag;
            std::tie(yplus_intersect, exitflag)
#else
            const auto [yplus_intersect, exitflag]
#endif
                = fixed_point_iteration<scalar>([](scalar yplus) { return Wall_model::log_law(yplus); },
                                                seed, max_iters, tol);


#else
            // Newton
#ifdef _MSC_VER
            scalar yplus_intersect;
            int exitflag;
            std::tie(yplus_intersect, std::ignore, exitflag)
#else
            const auto [yplus_intersect, __ignore, exitflag]
#endif
                = Newton_method([](scalar yplus) { return yplus - Wall_model::log_law(yplus); },
                                        [](scalar yplus) { return 1. - Wall_model::dlog_law_dyplus(yplus); },
                                        seed, 1., max_iters, tol, tol);


#endif
#ifdef _FPITER
#undef _FPITER
#endif

            if (exitflag != tr7::numeric_success) {
                std::runtime_error excp("naiveDG::Wall_model<IB_wall_model_formula::logarithmic>: unable to find yplus_intersect "
                    "for the log law of the wall.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            return yplus_intersect;

        }

        static scalar log_law(scalar yplus)
        {
            // uplus = f(yplus) in the log region
            return std::log(yplus) * inv_von_Karman_kappa + Cplus;
        }

        static scalar dlog_law_dyplus(scalar yplus)
        {
            // uplus = f(yplus) in the log region
            return inv_von_Karman_kappa / yplus;
        }

        static scalar uplus(scalar yplus)
        {
            // uplus = f(yplus) in the whole range
            return yplus > _yplus_intersect ? log_law(yplus) : // log region
                                              yplus;           // viscous sublayer
        }

        static scalar duplus_dyplus(scalar yplus)
        {
            // duplus / dyplus = f(yplus) in the whole range
            return yplus > _yplus_intersect ? dlog_law_dyplus(yplus) : // log region
                                              1.;                      // viscous sublayer
        }


    private:

#ifdef _MSC_VER
        static const scalar _yplus_intersect; // yplus at which the range changes form viscous to log
#else
        static inline const scalar _yplus_intersect{ calculate_yplus_intersect() }; // yplus at which the range changes form viscous to log
#endif

    };

    template<>
    struct Wall_model<IB_wall_model_formula::Musker>
    {
        //
        // Contains the expressions uplus = f(yplus) and duplus / dyplus for
        // A. Musker's wall model ["Explicit expression for the smooth wall
        // velocity distribution in a turbulent boundary layer", AIAA Journal,
        // Vol. 94, 1979].
        //

        static scalar uplus(scalar yplus)
        {
            // uplus = f(yplus)
            const auto arg1 = yplus * yplus - 8.15 * yplus + 86.0;
            const auto darg1_dyplus = 2.0 * yplus - 8.15;
            
            // "the precise value of arg2 results from the last term of the wall
            // model so that we get u+ = 0.0 (vanishing velocities on the wall)
            // if y+ == 0.0."
            const auto arg2 = 3.511329766307227143; // before, arg2 = 3.52

            return 5.424 * std::atan(darg1_dyplus / 16.7) +
                   std::log10(std::pow(yplus + 10.6, 9.6) / (arg1 * arg1)) - arg2;
        }

        static scalar duplus_dyplus(scalar yplus)
        {
            // duplus / dyplus = f(yplus) for Musker's law
            const auto arg1 = yplus * yplus - 8.15 * yplus + 86.0;
            const auto darg1_dyplus = 2.0 * yplus - 8.15;

            return 5.424 * 2. / (16.7 + darg1_dyplus * darg1_dyplus / 16.7) +
                (9.6 / (yplus + 10.6) - 2. * darg1_dyplus / arg1) / std::log(10.0);
        }


    };

    template<>
    struct Wall_model<IB_wall_model_formula::SA>
    {
        //
        // Contains the expressions uplus = f(yplus) and duplus / dyplus for
        // Splllart and Allmaras's wall model, [Berger, M. J. and Aftosmis,
        // M. J., “Progress Towards a Cartesian Cut-Cell Method for Viscous
        // Compressible Flow, with an Appendix by Steve Allmaras,”
        // AIAA-2012-1301, Jan. 2012].
        //

        static constexpr scalar Bbar = 5.0333908790505579;
        static constexpr scalar a1 = 8.148221580024245;
        static constexpr scalar a2 = -6.9287093849022945;
        static constexpr scalar b1 = 7.4600876082527945;
        static constexpr scalar b2 = 7.468145790401841;
        static constexpr scalar c1 = 2.5496773539754747;
        static constexpr scalar c2 = 1.3301651588535228;
        static constexpr scalar c3 = 3.599459109332379;
        static constexpr scalar c4 = 3.6397531868684494;
        static constexpr scalar trimterm = 11.37132808376071;
        static constexpr scalar kappa = 0.41;
        static constexpr scalar cv1 = 7.1;

        static scalar uplus(scalar yplus)
        {
            const auto y1 = yplus + a1;
            const auto y2 = yplus + a2;

            return Bbar + c1 * std::log(y1 * y1 + b1 * b1) -
                   c2 * std::log(y2 * y2 + b2 * b2) +
                   c3 * std::atan2(y1, b1) +
                   c4 * std::atan2(y2, b2) - trimterm;

        }

        static scalar duplus_dyplus(scalar yplus)
        {
            const auto cv1_cube = cv1 * cv1 * cv1;
            const auto Ky = kappa * yplus;
            const auto Ky_cube = Ky * Ky * Ky;

            return (cv1_cube + Ky_cube) / (cv1_cube + Ky_cube * (1.0 + Ky));

        }


    };


    template<class DonorPointsCloudType,
             class NeighbouringElementInterface>
    class IB_external_interface : public External_interface<NeighbouringElementInterface>
    {
        //
        // Interface that every external representing an
        // immersed boundary condition must have.
        //

    public:

        using base_type = External_interface<NeighbouringElementInterface>;

        using donor_points_cloud_type = DonorPointsCloudType;


        IB_external_interface(const donor_points_cloud_type &donor_points_cloud) :
            _donor_points_cloud{ &donor_points_cloud }
        {}


        std::vector<Vector3d> side_coordinates() const
        {
            return this->_neighbouring_element->side_coordinates(this->_side_of_the_neighbouring_element);
        }

        const std::size_t& total_points() const
        {
            return this->_neighbouring_element->total_points(this->_side_of_the_neighbouring_element);
        }

        void cloud_key(std::size_t cloud_key)
        {
            // sets the key to access the donor point cloud's containers.
            _cloud_key = cloud_key;
        }

        void ib_geometric_info(std::vector<Vector3d> &&wall_normals,
                               std::vector<scalar> &&boundary_wall_distances,
                               std::vector<scalar> &&donor_wall_distances)
        {
            _wall_normals = std::forward<std::vector<Vector3d>>(wall_normals);
            _boundary_wall_distances = std::forward<std::vector<scalar>>(boundary_wall_distances);
            _donor_wall_distances = std::forward<std::vector<scalar>>(donor_wall_distances);
        }


       protected:

           const donor_points_cloud_type *const _donor_points_cloud;
           std::size_t _cloud_key;

           // ib geometric info
           std::vector<Vector3d> _wall_normals;
           std::vector<scalar> _boundary_wall_distances;
           std::vector<scalar> _donor_wall_distances;

    };


    template<class DonorPointsCloudType,
             class NeighbouringElementInterface,
             IB_wall_model_formula WallModelFormula,
             bool nondimensional = true,
             class ThermoType = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>>
    class IB_external : public IB_external_interface<DonorPointsCloudType, NeighbouringElementInterface>
    {
        //
        // Immersed boundary condition, applies a wall model between a "donor point" and
        // a "wall point" to create an exterior state. These points are generated by
        // querying an Immersed_solid.
        //

    public:

        using base_type = IB_external_interface<DonorPointsCloudType, NeighbouringElementInterface>;
        using interface_type = typename base_type::base_type;
        using typename base_type::element_interface_type;
        using typename base_type::donor_points_cloud_type;

        using state_type = typename element_interface_type::state_type;
        using flux_type = typename element_interface_type::flux_type;
        using thermo_type = ThermoType;

        static constexpr auto wall_model_formula = WallModelFormula;


        static_assert(nondimensional == thermo_type::nondimensional,
            "naiveDG::IB_external: thermo_type::nondimensional is not coherent with the one chosen for the boundary condition.");

        static constexpr bool prescribes_flux = false;
        static constexpr bool active_for_numerical_state = true;
        static_assert(!(prescribes_flux && active_for_numerical_state), "naiveDG::IB_external: a boundary condition cannot prescribe a flux "
            "and at the same time intervene in the numerical state formula at the boundary edge.");


        IB_external(const donor_points_cloud_type &donor_points_cloud, const thermo_type &thermo) :
            base_type(donor_points_cloud), _thermo{ &thermo }
        {}


    private:

        // setup & update info
        const thermo_type *const _thermo;

        // state info
        std::vector<state_type> _boundary_states;
        std::vector<Vector3d> _taus_wall;

        // wall model helper
#ifdef _MSC_VER
        static const Wall_model<wall_model_formula> _wall_model;
#else
        static inline const Wall_model<wall_model_formula> _wall_model{};
#endif


        void resize() override
        {
            // resize my father
            base_type::resize();

            // resize state info containers
            const auto total_points = (*this->_num_points_along_x) * (*this->_num_points_along_y);
            _boundary_states.resize(total_points);
            _taus_wall.resize(total_points);

        }

        void state(scalar t) override
        {
            (void)t;

            const auto total_points = (*this->_num_points_along_x) * (*this->_num_points_along_y);

            for (auto count = 0u; count < total_points; ++count) {
                const auto &inner_state = this->_element_side->states[count];
                auto &outer_state = this->my_side.states[count];


                // geometric info & state at the donor point
                const auto donor_point_index = this->_cloud_key + count;
                const auto &donor_state = this->_donor_points_cloud->state_at(donor_point_index);


                // state at the boundary, and tauw_wall, from a wall model
                std::tie(_boundary_states[count], _taus_wall[count]) = boundary_state(donor_state, this->_wall_normals[count],
                                                                                      this->_donor_wall_distances[count],
                                                                                      this->_boundary_wall_distances[count]);

                // in general (no-slip wall)
                outer_state = 2. *  _boundary_states[count] - inner_state;

                // we want the wall model density here
                outer_state.rho() = _boundary_states[count].rho();

                // we want the wall model energy here
                outer_state.E() = _boundary_states[count].E();

            }


        }

        void outputs(scalar t) override
        {
            (void)t;

            const auto total_points = (*this->_num_points_along_x) * (*this->_num_points_along_y);
            const auto &face_normal_tan1_tan2 = this->_neighbouring_face->normal_tan1_tan2(this->_neighbouring_element);

            // we start by copying the inner diffusion flux, and change the adequate terms later if necessary
            this->my_side.diffusion_fluxes = this->_element_side->diffusion_fluxes;

            for (auto count = 0u; count < total_points; ++count) {
                const auto &face_normal = std::get<0>(face_normal_tan1_tan2[count]);
                const auto &inner_state = this->_element_side->states[count];
                const auto &inner_diffusion_flux = this->_element_side->diffusion_fluxes[count];
                auto &outer_diffusion_flux = this->my_side.diffusion_fluxes[count];

                if_constexpr (wall_model_formula != IB_wall_model_formula::linear) {
                    // linear interpolation for the stress tensor with the tau_wall that comes from the wall model

                    // stress tensor at the donor point
                    const auto donor_point_index = this->_cloud_key + count;
                    const auto &donor_stress_tensor = this->_donor_points_cloud->outputs_at(donor_point_index).stress_tensor();

                    nearwall_diffusion_flux(outer_diffusion_flux, inner_diffusion_flux, donor_stress_tensor, this->_wall_normals[count], _boundary_states[count], _taus_wall[count],
                                            this->_boundary_wall_distances[count] / this->_donor_wall_distances[count], inner_state, face_normal);
                }
                else {
                    // tau_wall is a bad approximation, I'm using the code for an adiabatic wall BC, as is
                    face_diffusion_flux(outer_diffusion_flux, inner_diffusion_flux, face_normal, _boundary_states[count], inner_state);
                }

            }

        }


        //
        // State & diffusion flux calculators for the linear wall model
        //

        template<IB_wall_model_formula WMF = wall_model_formula,
            typename std::enable_if_t<WMF == IB_wall_model_formula::linear>* = nullptr>
        std::tuple<state_type, Vector3d> boundary_state(const state_type &donor_state, const Vector3d &wall_normal,
                                                        scalar donor_wall_distance, scalar boundary_wall_distance) const
        {
            //
            // Boundary state for the linear no-slip wall model.
            //

            // the formula is state * linear_weight except for density and energy
            const auto linear_weight = boundary_wall_distance / donor_wall_distance;

            state_type modelled_state = donor_state * linear_weight;

            modelled_state.rho() = donor_state.rho();
            modelled_state.E() = donor_state.E();

            // donor velocity
            const auto &rho_donor = donor_state.rho();
            const auto vel_donor = Vector3d{ donor_state.rhou() / rho_donor, donor_state.rhov() / rho_donor, donor_state.rhow() / rho_donor };
            const auto mu_donor = this->_thermo->viscosity(donor_state);

            // normal and tangential velocity vector at the donor point
            const auto vel_n_donor = dot(vel_donor, wall_normal) * wall_normal;
            const auto vel_t_donor = vel_donor - vel_n_donor;
            const auto v_t_donor = vel_t_donor.norm();

            // tangent vector
            const auto t = vel_t_donor / v_t_donor;

            // tau_wall (linear formula)
            const auto tau_wall = (v_t_donor * mu_donor / donor_wall_distance) * t;

            return std::make_tuple(modelled_state, tau_wall);


        }


        static void face_diffusion_flux(flux_type &outer_diffusion_flux, const flux_type &inner_diffusion_flux,
                                        const Vector3d &face_normal, const state_type &boundary_state, const state_type &inner_state)
        {
            //
            // Calculates an outer diffusion flux just like a standard adiabatic wall bc would do,
            // and edits outer_diffusion_flux accordingly.
            //
            // NOTE: on entry, outer_diffusion_flux MUST BE == inner_diffusion_flux
            //

            // get the inner energy flux
            const auto &inner_energy_flux_x = inner_diffusion_flux(4, 0);
            const auto &inner_energy_flux_y = inner_diffusion_flux(4, 1);
            const auto &inner_energy_flux_z = inner_diffusion_flux(4, 2);

            const auto &minus_tau_xx = inner_diffusion_flux(1, 0);
            const auto &minus_tau_xy = inner_diffusion_flux(1, 1);
            const auto &minus_tau_xz = inner_diffusion_flux(1, 2);
            const auto &minus_tau_yy = inner_diffusion_flux(2, 1);
            const auto &minus_tau_yz = inner_diffusion_flux(2, 2);
            const auto &minus_tau_zz = inner_diffusion_flux(3, 2);

            const auto inv_innerrho = 1. / inner_state.rho();
            const auto inner_minus_viscous_work_x = (minus_tau_xx * inner_state.rhou() + minus_tau_xy * inner_state.rhov() + minus_tau_xz * inner_state.rhow()) * inv_innerrho;
            const auto inner_minus_viscous_work_y = (minus_tau_xy * inner_state.rhou() + minus_tau_yy * inner_state.rhov() + minus_tau_yz * inner_state.rhow()) * inv_innerrho;
            const auto inner_minus_viscous_work_z = (minus_tau_xz * inner_state.rhou() + minus_tau_yz * inner_state.rhov() + minus_tau_zz * inner_state.rhow()) * inv_innerrho;

            const auto inner_minus_heat_flux_x = inner_energy_flux_x - inner_minus_viscous_work_x;
            const auto inner_minus_heat_flux_y = inner_energy_flux_y - inner_minus_viscous_work_y;
            const auto inner_minus_heat_flux_z = inner_energy_flux_z - inner_minus_viscous_work_z;
            const auto inner_minus_heat_flux_n = inner_minus_heat_flux_x * face_normal.x() + inner_minus_heat_flux_y * face_normal.y() + inner_minus_heat_flux_z * face_normal.z();


            // the stress tensor is the inner one, this is already set since, on entry,
            // outer_diffusion_flux == inner_diffusion_flux on. We have to set the outer
            // energy flux

            // we want a viscous work given by the inner stress tensor and the desired velocity
            const auto inv_boundaryrho = 1. / boundary_state.rho();
            const auto desired_minus_viscous_work_x = (minus_tau_xx * boundary_state.rhou() + minus_tau_xy * boundary_state.rhov() + minus_tau_xz * boundary_state.rhow()) * inv_boundaryrho;
            const auto desired_minus_viscous_work_y = (minus_tau_xy * boundary_state.rhou() + minus_tau_yy * boundary_state.rhov() + minus_tau_yz * boundary_state.rhow()) * inv_boundaryrho;
            const auto desired_minus_viscous_work_z = (minus_tau_xz * boundary_state.rhou() + minus_tau_yz * boundary_state.rhov() + minus_tau_zz * boundary_state.rhow()) * inv_boundaryrho;

            // we want a heat flux calculated from the inner one,
            // we'll only retain the tangent heat flux (adiabatic wall)
            const auto desired_minus_heat_flux_x = inner_minus_heat_flux_x - inner_minus_heat_flux_n * face_normal.x();
            const auto desired_minus_heat_flux_y = inner_minus_heat_flux_y - inner_minus_heat_flux_n * face_normal.y();
            const auto desired_minus_heat_flux_z = inner_minus_heat_flux_z - inner_minus_heat_flux_n * face_normal.z();

            outer_diffusion_flux(4, 0) = 2. * (desired_minus_heat_flux_x + desired_minus_viscous_work_x) - inner_energy_flux_x;
            outer_diffusion_flux(4, 1) = 2. * (desired_minus_heat_flux_y + desired_minus_viscous_work_y) - inner_energy_flux_y;
            outer_diffusion_flux(4, 2) = 2. * (desired_minus_heat_flux_z + desired_minus_viscous_work_z) - inner_energy_flux_z;

        }


        //
        // State & diffusion flux calculators for the "law of the wall" models
        //

        template<IB_wall_model_formula WMF = wall_model_formula,
            typename std::enable_if_t<WMF == IB_wall_model_formula::logarithmic ||
                                      WMF == IB_wall_model_formula::Musker ||
                                      WMF == IB_wall_model_formula::SA>* = nullptr>
        std::tuple<state_type, Vector3d> boundary_state(const state_type &donor_state, const Vector3d &wall_normal,
                                                        scalar donor_wall_distance, scalar boundary_wall_distance) const
        {
            //
            // Boundary state for a no-slip wall using a "law of the wall" (Musker, log, SA)
            //

            const auto &rho_donor = donor_state.rho();
            const auto vel_donor = Vector3d{ donor_state.rhou() / rho_donor, donor_state.rhov() / rho_donor, donor_state.rhow() / rho_donor };
            const auto mu_donor = this->_thermo->viscosity(donor_state);

            // normal and tangential velocity vector at the donor point
            const auto vel_n_donor = dot(vel_donor, wall_normal) * wall_normal;
            const auto vel_t_donor = vel_donor - vel_n_donor;
            const auto v_t_donor = vel_t_donor.norm();


            // if the momentum vector and the wall_normal velocity vector are parallel, we get zero tangential velocity and our wall
            // models would break.
            if (v_t_donor > eps) {
                // kinematic viscosity on the wall assuming that it is constant in the near region
                const auto nu_wall = mu_donor / rho_donor;

                // friction velocity (again constant in the near region) using the donor's velocity and wall distance
                const auto u_tau = friction_velocity(v_t_donor, nu_wall, donor_wall_distance);

                // yplus of the boundary
                const auto yplus = boundary_wall_distance * u_tau / nu_wall;

                // magnitude of the tangential velocity at the boundary point using the wall function
                const auto v_t = _wall_model.uplus(yplus) * u_tau;

                // tangential velocity vector at the boundary by using the normalized
                // tangential velocity at the donor point.
                const auto t = vel_t_donor / v_t_donor;
                const auto vel_t = v_t * t;

                // linear interpolation for the normal velocity at the boundary point
                const auto linear_weight = boundary_wall_distance / donor_wall_distance;
                const auto vel_n = linear_weight * vel_n_donor;

                // momentum at the boundary, assuming that density is constant in the near region
                const auto rhovel = rho_donor * (vel_n + vel_t);

                // modelled_state (as always, density and energy are taken constant in the near region)
                state_type modelled_state;
                modelled_state.rho() = rho_donor;
                modelled_state.E() = donor_state.E();

                modelled_state.rhou() = rhovel.x();
                modelled_state.rhov() = rhovel.y();
                modelled_state.rhow() = rhovel.z();

                if_constexpr (std::is_same<state_type, compressible_RANS::SA_state>::value) {
                    // calculate rhonu_tilde for RANSSA
                    finalize_boundary_state(modelled_state, u_tau, yplus, boundary_wall_distance, nu_wall, rho_donor, linear_weight, donor_state);
                }

                // viscous force vector (tau_w * tangent vector)
                const auto tau_wall = (rho_donor * u_tau * u_tau) * t;

                return std::make_tuple(modelled_state, tau_wall);

            }
            else {
                // revert to the linear model for zero tangential velocities
                return boundary_state<IB_wall_model_formula::linear>(donor_state, wall_normal, donor_wall_distance, boundary_wall_distance);

            }

        }

        scalar friction_velocity(scalar v_t, scalar nu_wall, scalar wall_distance) const noexcept(false)
        {
            //
            // Calculates u_tau given a tangential speed, a kinematic viscosity and a wall distance
            //

            // yplus = c / uplus
            const auto c = v_t * wall_distance / nu_wall;

            // we want to solve uplus = F(yplus) = F(c / uplus), where F is the law of the wall,
            // use a seed from the viscous sublayer
            static constexpr std::size_t max_iters = 1000u;
            static constexpr scalar tol = 1e-10;
            const auto seed = std::sqrt(c);


//#define _FPITER
#ifdef _FPITER
            // fixed point iteration
            const auto F = [c, this](scalar uplus)
            {
                const auto yplus = c / uplus;
                return this->_wall_model.uplus(yplus);
            };

#ifdef _MSC_VER
            scalar uplus;
            int exitflag;
            std::tie(uplus, exitflag)
#else
            const auto [uplus, exitflag]
#endif
                = fixed_point_iteration<scalar>(F, seed, max_iters, tol);


#else
            // Newton
            const auto FN = [c, this](scalar uplus)
            {
                const auto yplus = c / uplus;
                return uplus - this->_wall_model.uplus(yplus);
            };
            const auto dFN_duplus = [c, this](scalar uplus)
            {
                const auto yplus = c / uplus;
                const auto dyplus_duplus = -yplus / uplus;
                return 1. - this->_wall_model.duplus_dyplus(yplus) * dyplus_duplus;
            };

#ifdef _MSC_VER
            scalar uplus;
            int exitflag;
            std::tie(uplus, std::ignore, exitflag)
#else
            const auto [uplus, __ignore, exitflag]
#endif
                = Newton_method(FN, dFN_duplus, seed, 1., max_iters, tol, tol);


#endif
#ifdef _FPITER
#undef _FPITER
#endif

            if (exitflag != tr7::numeric_success) {
                std::runtime_error excp("naiveDG::IB_external::Wall_model: unable to find uplus with the law of the wall.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            if (uplus > eps) {
                // return friction velocity u_tau = u / uplus
                return v_t / uplus;
            }
            else {
                return std::numeric_limits<scalar>::max();

            }

        }

        template<typename ST = state_type,
            IB_wall_model_formula WMF = wall_model_formula,
            typename std::enable_if_t<(WMF == IB_wall_model_formula::logarithmic ||
                                       WMF == IB_wall_model_formula::Musker ||
                                       WMF == IB_wall_model_formula::SA) &&
                                      std::is_same<ST, typename compressible_RANS::SA_state>::value>* = nullptr>
        static void finalize_boundary_state(state_type &boundary_state, scalar u_tau, scalar yplus, scalar wall_dist,
                                            scalar nu_wall, scalar rho_wall, scalar linear_weight, const state_type &donor_state)
        {
            //
            // Calculates rhonu_tilde at the boundary and assigns it to boundary_state.rhonu_tilde()
            // Uses the mixing length assumption, nu_turb = k * u_tau * wall_dist * D, where k is
            // von Karman's constant and D is van Dryest's damping term, equal to (1 - exp(-yplus / Aplus))^2,
            // with Aplus being a constant equal to 19. Also, by Spalart-Allmaras' model,
            // nu_turb = fv1(nu_tilde / nu) * nu_tilde, so we get an equation to solve nu_tilde.
            //

            static constexpr scalar von_Karman_kappa = 0.41;
            static constexpr scalar inv_Aplus_van_Dryest = 1. / 19.;
            static constexpr scalar cv1_cube = 7.1 * 7.1 * 7.1;

            auto D_van_Dryest = 1. - std::exp(-yplus * inv_Aplus_van_Dryest);
            D_van_Dryest *= D_van_Dryest;


            // nu_tilde / nu = c * fv1(nu_tilde / nu) --> X = c * fv1(X)
            const auto c = von_Karman_kappa * u_tau * wall_dist * D_van_Dryest / nu_wall;


            if (std::abs(c) > eps) {
#define _ROOTS
#ifdef _ROOTS
                // roots of the quartic equation, we solve for X = nu_tilde / nu_wall
#ifdef _MSC_VER
                std::array<scalar, 4> roots;
                int num_real_roots;
                std::tie(roots, num_real_roots)
#else
                auto [roots, num_real_roots]
#endif
                    = quartic_roots<scalar>(1., -c, 0., 0., -c * cv1_cube);

                // take the smallest positive real root
                auto real_roots_end = std::next(roots.begin(), num_real_roots);
                std::sort(roots.begin(), real_roots_end);
                const auto rit = std::lower_bound(roots.begin(), real_roots_end, 0.);
                const bool failure = (rit == real_roots_end);
                const auto X = failure ? 0. : *rit;

                // no positive real roots, solution failed
                if (failure) {
                    std::runtime_error excp("naiveDG::finalize_boundary_state: unable to find nu_tilde with the mixing length assumption.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

#else
                // iterative method, we solve for X = nu_tilde / nu_wall
                static constexpr std::size_t max_iters = 1000u;
                static constexpr scalar tol = 1e-10;
                const auto seed = c;

//#define _FPITER
#ifdef _FPITER
                // fixed-point iteration
                const auto F = [c](scalar X)
                {
                    const auto X3 = X * X * X;
                    return c * (X3 + cv1_cube) / X3;

                };
#ifdef _MSC_VER
                scalar X;
                int exitflag;
                std::tie(X, exitflag)
#else
                const auto [X, exitflag]
#endif
                    = fixed_point_iteration<scalar>(F, seed, max_iters, tol);


#else
                // Newton
                const auto FN = [c](scalar X)
                {
                    const auto X3 = X * X * X;
                    return X - c * (X3 + cv1_cube) / X3;

                };
                const auto dFN_dnu_tilde = [c](scalar X)
                {
                    const auto X4 = X * X * X * X;
                    return 1. + 3. * c * cv1_cube / X4;
                };
#ifdef _MSC_VER
                scalar X;
                int exitflag;
                std::tie(X, std::ignore, exitflag)
#else
                const auto[X, __ignore, exitflag]
#endif
                    = Newton_method(FN, dFN_dnu_tilde, seed, 1., max_iters, tol, tol);


#endif
#ifdef _FPITER
#undef _FPITER
#endif
                if (exitflag != tr7::numeric_success) {
                    std::runtime_error excp("naiveDG::finalize_boundary_state: unable to find nu_tilde with the mixing length assumption.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

                X = std::max(X, 0.);

#endif
#ifdef _ROOTS
#undef _ROOTS
#endif
                boundary_state.rhonu_tilde() = X * nu_wall * rho_wall;

            }
            else {
                // linear interpolation when we have no equation to solve...
                boundary_state.rhonu_tilde() = linear_weight * donor_state.rhonu_tilde();

            }


        }

        template<typename... Args,
            typename ST = state_type,
            IB_wall_model_formula WMF = wall_model_formula,
            typename std::enable_if_t<(WMF == IB_wall_model_formula::logarithmic ||
                                       WMF == IB_wall_model_formula::Musker ||
                                       WMF == IB_wall_model_formula::SA) &&
                                      !std::is_same<ST, typename compressible_RANS::SA_state>::value>* = nullptr>
        static void finalize_boundary_state(Args&&...)
        {
            // nothing to do for NS
        }


        static void nearwall_diffusion_flux(flux_type &outer_diffusion_flux, const flux_type &inner_diffusion_flux,
                                            const Matrix3x3 &donor_stress_tensor, const Vector3d &wall_normal,
                                            const state_type &boundary_state, const Vector3d &tau_wall, scalar linear_weight,
                                            const state_type &inner_state, const Vector3d &face_normal)
        {
            //
            // Interpolates to the boundary the tau_wall that arises from the wall model,
            // and edits outer_diffusion_flux accordingly.
            //
            // NOTE: on entry, outer_diffusion_flux MUST BE == inner_diffusion_flux
            //

            if (tau_wall.norm() > eps) {

                // wall stress tensor from the stress force
                const auto wall_stress_tensor = outer(tau_wall, wall_normal);

                // linear interpolation to obtain the desired stress tensor
                const auto desired_stress_tensor = linear_weight * (donor_stress_tensor - wall_stress_tensor) + wall_stress_tensor;

                // set the outer stress tensor
                const auto &inner_minus_tau_xx = inner_diffusion_flux(1, 0);
                const auto &inner_minus_tau_xy = inner_diffusion_flux(1, 1);
                const auto &inner_minus_tau_xz = inner_diffusion_flux(1, 2);
                const auto &inner_minus_tau_yy = inner_diffusion_flux(2, 1);
                const auto &inner_minus_tau_yz = inner_diffusion_flux(2, 2);
                const auto &inner_minus_tau_zz = inner_diffusion_flux(3, 2);

                const auto inner_minus_stress_tensor = Matrix3x3{ inner_minus_tau_xx, inner_minus_tau_xy, inner_minus_tau_xz,
                                                                  inner_minus_tau_xy, inner_minus_tau_yy, inner_minus_tau_yz,
                                                                  inner_minus_tau_xz, inner_minus_tau_yz, inner_minus_tau_zz };

                const auto outer_minus_stress_tensor = (-2.) * desired_stress_tensor - inner_minus_stress_tensor;

                outer_diffusion_flux(1, 0) = outer_minus_stress_tensor.xx();
                outer_diffusion_flux(1, 1) = outer_minus_stress_tensor.xy();
                outer_diffusion_flux(1, 2) = outer_minus_stress_tensor.xz();

                outer_diffusion_flux(2, 0) = outer_minus_stress_tensor.xy();
                outer_diffusion_flux(2, 1) = outer_minus_stress_tensor.yy();
                outer_diffusion_flux(2, 2) = outer_minus_stress_tensor.yz();

                outer_diffusion_flux(3, 0) = outer_minus_stress_tensor.xz();
                outer_diffusion_flux(3, 1) = outer_minus_stress_tensor.yz();
                outer_diffusion_flux(3, 2) = outer_minus_stress_tensor.zz();


                // get the inner energy flux
                const auto &inner_energy_flux_x = inner_diffusion_flux(4, 0);
                const auto &inner_energy_flux_y = inner_diffusion_flux(4, 1);
                const auto &inner_energy_flux_z = inner_diffusion_flux(4, 2);

                const auto inv_innerrho = 1. / inner_state.rho();
                const auto inner_minus_viscous_work_x = (inner_minus_tau_xx * inner_state.rhou() + inner_minus_tau_xy * inner_state.rhov() + inner_minus_tau_xz * inner_state.rhow()) * inv_innerrho;
                const auto inner_minus_viscous_work_y = (inner_minus_tau_xy * inner_state.rhou() + inner_minus_tau_yy * inner_state.rhov() + inner_minus_tau_yz * inner_state.rhow()) * inv_innerrho;
                const auto inner_minus_viscous_work_z = (inner_minus_tau_xz * inner_state.rhou() + inner_minus_tau_yz * inner_state.rhov() + inner_minus_tau_zz * inner_state.rhow()) * inv_innerrho;

                const auto inner_minus_heat_flux_x = inner_energy_flux_x - inner_minus_viscous_work_x;
                const auto inner_minus_heat_flux_y = inner_energy_flux_y - inner_minus_viscous_work_y;
                const auto inner_minus_heat_flux_z = inner_energy_flux_z - inner_minus_viscous_work_z;
                const auto inner_minus_heat_flux_n = inner_minus_heat_flux_x * wall_normal.x() + inner_minus_heat_flux_y * wall_normal.y() + inner_minus_heat_flux_z * wall_normal.z();

                // set the outer energy flux

                // we want a viscous work given by the desired stress tensor and the desired velocity
                const auto inv_boundaryrho = 1. / boundary_state.rho();
                const auto desired_minus_viscous_work_x = -(desired_stress_tensor.xx() * boundary_state.rhou() + desired_stress_tensor.xy() * boundary_state.rhov() + desired_stress_tensor.xz() * boundary_state.rhow()) * inv_boundaryrho;
                const auto desired_minus_viscous_work_y = -(desired_stress_tensor.xy() * boundary_state.rhou() + desired_stress_tensor.yy() * boundary_state.rhov() + desired_stress_tensor.yz() * boundary_state.rhow()) * inv_boundaryrho;
                const auto desired_minus_viscous_work_z = -(desired_stress_tensor.xz() * boundary_state.rhou() + desired_stress_tensor.yz() * boundary_state.rhov() + desired_stress_tensor.zz() * boundary_state.rhow()) * inv_boundaryrho;

                // we want a heat flux calculated from the inner one,
                // we'll only retain the tangent heat flux (adiabatic wall)
                const auto desired_minus_heat_flux_x = inner_minus_heat_flux_x - inner_minus_heat_flux_n * wall_normal.x();
                const auto desired_minus_heat_flux_y = inner_minus_heat_flux_y - inner_minus_heat_flux_n * wall_normal.y();
                const auto desired_minus_heat_flux_z = inner_minus_heat_flux_z - inner_minus_heat_flux_n * wall_normal.z();

                outer_diffusion_flux(4, 0) = 2. * (desired_minus_heat_flux_x + desired_minus_viscous_work_x) - inner_energy_flux_x;
                outer_diffusion_flux(4, 1) = 2. * (desired_minus_heat_flux_y + desired_minus_viscous_work_y) - inner_energy_flux_y;
                outer_diffusion_flux(4, 2) = 2. * (desired_minus_heat_flux_z + desired_minus_viscous_work_z) - inner_energy_flux_z;

            }
            else {
                // revert to what we do for the linear wall model
                face_diffusion_flux(outer_diffusion_flux, inner_diffusion_flux, face_normal, boundary_state, inner_state);
            }

        }


    };


#ifdef _MSC_VER
    template<class DonorPointsCloudType,
             class NeighbouringElementInterface,
             IB_wall_model_formula WallModelFormula,
             bool nondimensional,
             class ThermoType>
             Wall_model<WallModelFormula>
    IB_external<DonorPointsCloudType, NeighbouringElementInterface, WallModelFormula, nondimensional, ThermoType>::_wall_model;
#endif



    //
    // String utility
    //

#define _STR2ENUM(_ENUM, _S) if (str == #_S) return _ENUM::_S;

    inline IB_wall_model_formula str2IB_wall_model_formula(const std::string &str) noexcept(false)
    {
        _STR2ENUM(IB_wall_model_formula, linear)
        _STR2ENUM(IB_wall_model_formula, logarithmic)
        _STR2ENUM(IB_wall_model_formula, Musker)
        _STR2ENUM(IB_wall_model_formula, SA)

        std::runtime_error excp("naiveDG::IB_wall_model_formula: undefined IB_wall_model_formula.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    // macro cleanup
#undef _STR2ENUM


}


#endif