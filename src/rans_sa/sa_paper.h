#ifndef _NAIVEDG_SA_PAPER_H_
#define _NAIVEDG_SA_PAPER_H_
#pragma once


#include <iomanip>
#include <fstream>
#ifdef ENTROPY_STABILITY_ANALYSIS
#include <random>
#endif


#include "console_logger.h"
#include "threed/simulator.h"
#include "rans_sa/sa_element.h"
#include "rans_sa/sa_mesh.h"
#include "rans_sa/sa_manufactured_solution_helpers.h"


//
// Has some things we want to run for the SA paper.
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        // element types need an intermediate face interface for their definition, which
        // establishes the type of their contraflux_star
        template<typename ElementInterface>
        using Face_interface_T = Face_interface<ElementInterface, naiveDG::compressible_RANS::SA_state::contraflux_type>;


        template<DG_method DG, splitform_method SM, typename = void>
        struct adequate_output_state_for_SA_manusol
        {
            // as a general rule, we use the standard state as output_state_type
            using type = compressible_RANS::SA_state;
        };

        template<DG_method DG, splitform_method SM>
        struct adequate_output_state_for_SA_manusol<DG, SM,
                                                    std::void_t<std::enable_if_t<DG == DG_method::splitform &&
                                                                                 SM == splitform_method::Pirozzoli>>>
        {
            // for the splitform Pirozzoli method, we use the SA_Pirozzoli_entropy_vector state as output_state_type
            using type = compressible_RANS::SA_Pirozzoli_entropy_vector;
        };

        template<DG_method DG, splitform_method SM>
        struct adequate_output_state_for_SA_manusol<DG, SM,
                                                    std::void_t<std::enable_if_t<DG == DG_method::splitform &&
                                                                                 SM == splitform_method::Chandrasekar>>>
        {
            // for the splitform Chandrasekar method, we use the SA_Chandrasekar_entropy_vector state as output_state_type
            using type = compressible_RANS::SA_Chandrasekar_entropy_vector;
        };


        template<class ManusolHelper>
        struct Manusol_initial_condition : Initialization_callable<SA_state>
        {
            Manusol_initial_condition(const ManusolHelper &manusol_helper, const References &refs, scalar start_time = 0.) :
                _manusol_helper{ manusol_helper }, _refs{ refs }, _start_time{ start_time } {}


            SA_state operator()(scalar x, scalar y, scalar z) const override
            {
                return _manusol_helper.state(Vector3d{ x, y, z }, _start_time) * _refs;
            };


        private:

            const ManusolHelper &_manusol_helper;
            const References &_refs;
            const scalar _start_time;

        };


        template<DG_method DG,
                 splitform_method SM,
                 gradient_method GM,
                 Riemann_formula RS,
                 typename output_state_type,
                 bool use_SA_negative_extension,
                 bool homogeneous_test>
        inline auto SA_manusolmesh(scalar start_time, solveropts solveropt,
                                   std::size_t num_elements_along_dim, node_mode nodemode, std::size_t polydeg)
        {
            //
            // Returns a mesh for the manusol, which is run in a fully periodic cube of size
            // (num_elements_along_dim x num_elements_along_dim x num_elements_along_dim)
            //

            // manusols always work with the nondimensional problem
            static constexpr bool nondimensional = true;


            // boundary conditions (fully periodic cube)
            const bc_specification bc_spec{ { "front", std::make_shared<periodic_bc_description>("back") },
                                            { "back", std::make_shared<periodic_bc_description>("front") },
                                            { "right", std::make_shared<periodic_bc_description>("left") },
                                            { "left", std::make_shared<periodic_bc_description>("right") },
                                            { "bottom", std::make_shared<periodic_bc_description>("top") },
                                            { "top", std::make_shared<periodic_bc_description>("bottom") } };


            // set gas properties and non-dimensionalization values: we put them so that we have
            // nondimensionals mu = 1, kappa = 1, rho = 1, p = 1, vel = 1
            const auto L_ref = 1.;
            const auto p_ref = 1.;
            const auto T_ref = 1. / References::Rg_air;
            const auto Mach = 1. / std::sqrt(References::gamma_air);
            const auto Reynolds = 1.;
            const auto Prandtl = References::gamma_air / (References::gamma_air - 1.);
            const auto Froude = inf;

            const auto refs = References(L_ref, p_ref, T_ref);
            const auto freestream = Freestream(refs, Mach, Reynolds, Prandtl, Froude);

            using thermo_type = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>;
            const auto thermo = thermo_type(refs, freestream);


            // Spalart-Allmaras model
            const auto SA_model_ = SA_model<use_SA_negative_extension>();


            // wall distance (an artificial field)
            const auto wall_distance_field = [](scalar x, scalar y, scalar z) -> scalar
            {
                const auto Rwall = 2.;
                return std::max(0., Rwall - std::sqrt(x * x + y * y + z * z));
            };


            // manusol helper (has to be static, since the elements work with const references to it)
            using manusol_helper_type = Manusol_test_SA<decltype(wall_distance_field), use_SA_negative_extension, thermo_type>;
            static const auto manusol_helper = manusol_helper_type(wall_distance_field, SA_model_, thermo);


            // source term
            const auto source_fcn = Zero_source<SA_state>();


            // initial condition
            const auto q0_manusol = Manusol_initial_condition<manusol_helper_type>(manusol_helper, refs, start_time);


            // use imex method or not
            static constexpr bool use_IMEX_method = false;


            // Riemann solver type
            using Riemann_solver_type = SA_Riemann_solver<RS,
                                                          GM,
                                                          SM,
                                                          nondimensional,
                                                          thermo_type>;


            // element type
            using element_type = Manufactured_element<manusol_helper_type,
                                                     SA_element<Element<Face_interface_T,
                                                                        SA_state,
                                                                        output_state_type,
                                                                        DG,
                                                                        GM,
                                                                        SM,
                                                                        nondimensional,
                                                                        thermo_type>,
                                                                use_SA_negative_extension,
                                                                use_IMEX_method,
                                                                homogeneous_test>>;

            // mesh type
            using mesh_type = SA_mesh<Hexamesh<element_type,
                                               Riemann_solver_type>>;

            // mesh limits
            const std::array<scalar, 2> xlimits{ -1., 1. };
            const std::array<scalar, 2> ylimits{ -1., 1. };
            const std::array<scalar, 2> zlimits{ -1., 1. };

            // spatial specification
            const auto spatial_spec = uniform_spatial_specification(polydeg, nodemode,
                                                                    polydeg, nodemode,
                                                                    polydeg, nodemode);

            // create mesh
            return mesh_type(wall_distance_field,
                             SA_model_,
                             refs,
                             thermo,
                             num_elements_along_dim,
                             num_elements_along_dim,
                             num_elements_along_dim,
                             xlimits,
                             ylimits,
                             zlimits,
                             solveropt,
                             bc_spec,
                             &spatial_spec,
                             dimensions_specification("xyz"),
                             q0_manusol,
                             source_fcn,
                             Frame_kinematics<nondimensional>(),
                             numerical_options{},
                             jacobian_options{},
                             manusol_helper);

        }


        template<DG_method DG, splitform_method SM, Riemann_formula RS, gradient_method GM>
        inline std::pair<SA_state, SA_state> SA_manusoltest(std::size_t num_elements_along_dim,
                                                            std::size_t polydeg, node_mode nodemode,
                                                            Simulator::time_options topts, std::size_t cout_ticks = 100)
        {

            Simulator::solution_options sopts;
            sopts.cout = true;
            sopts.cout_ticks = cout_ticks;


            constexpr auto solveropt = solveropts::LSERK3;
            constexpr bool use_SA_negative_extension = true;
            constexpr bool homogeneous_test = false;

            auto mesh = SA_manusolmesh<DG,
                                       SM,
                                       GM,
                                       RS,
                                       typename adequate_output_state_for_SA_manusol<DG, SM>::type,
                                       use_SA_negative_extension,
                                       homogeneous_test>(topts.start_time, solveropt,
                                                         num_elements_along_dim, nodemode, polydeg);
            monitor_team<decltype(mesh)> mteam;

            Simulator::propagate(mesh, mteam, topts, sopts);

            return std::make_pair(mesh.L2_error(topts.stop_time), mesh.residual());

        }


        inline void sweep_SA_manusoltest(std::size_t cbrmeshsize_min, std::size_t cbrmeshsize_max,
                                         std::size_t polydeg_min, std::size_t polydeg_max,
                                         Simulator::time_options topts,
                                         std::vector<std::string> forms = std::vector<std::string>{ "std", "Piro", "Chandra" },
                                         std::string output_filename = {},
                                         std::size_t cout_ticks = 100)
        {
            //
            // Sweeps the SA_manusoltest function
            //

            if (polydeg_min > polydeg_max || cbrmeshsize_min > cbrmeshsize_max) {
                std::runtime_error excp("naiveDG::sweep_SA_manusoltest: the sweep is ill-defined.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            // a file to write the L2 errors
            const auto to_file = !output_filename.empty();
            std::ofstream L2_file;
            if (to_file) {
#ifdef _MPI
                if (MPI_process::get().master()) {
#endif
                    L2_file.open(output_filename);
#ifdef _MPI
                }
#endif
            }


            for (auto f : forms) {
                std::vector<std::tuple<std::size_t, std::size_t, SA_state>> L2_summary;

                for (auto cbrmeshsize = cbrmeshsize_min; cbrmeshsize <= cbrmeshsize_max; ++cbrmeshsize) {
                    for (auto polydeg = polydeg_min; polydeg <= polydeg_max; ++polydeg) {

                        Console_logger::get() << "form is " << f << '\n';
                        Console_logger::get() << "cbroot(meshsize) is " << cbrmeshsize << '\n';
                        Console_logger::get() << "degree is " << polydeg << '\n';
                        Console_logger::get() << "simulating..." << '\n';
                        Console_logger::get() << std::flush;


                        SA_state L2, resid;
                        if (f == "std") {
                            constexpr auto chosen_Riemann_solver = Riemann_formula::central;
                            constexpr auto chosen_gradient_method = gradient_method::BR1;
                            constexpr auto nodemode = node_mode::Gauss;
                            std::tie(L2, resid) = SA_manusoltest<DG_method::standard, splitform_method::stdDG, chosen_Riemann_solver, chosen_gradient_method>(cbrmeshsize, polydeg, nodemode, topts, cout_ticks);
                        }
                        else if (f == "Piro") {
                            constexpr auto chosen_Riemann_solver = Riemann_formula::central;
                            constexpr auto chosen_gradient_method = gradient_method::BR1;
                            constexpr auto nodemode = node_mode::GLobatto;
                            std::tie(L2, resid) = SA_manusoltest<DG_method::splitform, splitform_method::Pirozzoli, chosen_Riemann_solver, chosen_gradient_method>(cbrmeshsize, polydeg, nodemode, topts, cout_ticks);
                        }
                        else if (f == "Chandra") {
                            constexpr auto chosen_Riemann_solver = Riemann_formula::central;
                            constexpr auto chosen_gradient_method = gradient_method::BR1;
                            constexpr auto nodemode = node_mode::GLobatto;
                            std::tie(L2, resid) = SA_manusoltest<DG_method::splitform, splitform_method::Chandrasekar, chosen_Riemann_solver, chosen_gradient_method>(cbrmeshsize, polydeg, nodemode, topts, cout_ticks);
                        }
                        else {
                            throw;
                        }

                        Console_logger::get() << "L2 error was " << L2 << '\n';
                        Console_logger::get() << "final residual was " << resid << '\n';
                        Console_logger::get() << '\n';
                        Console_logger::get() << std::flush;

                        L2_summary.push_back(std::make_tuple(cbrmeshsize, polydeg, L2));
                    }
                }


                if (to_file) {
#ifdef _MPI
                    if (MPI_process::get().master()) {
#endif
                        L2_file << "Form is " << f << '\n';
                        L2_file << "cbroot(meshsize)      degree            L2" << f << '\n';
                        for (const auto &meshsize_and_polydeg_and_L2 : L2_summary) {
                            L2_file << std::get<0>(meshsize_and_polydeg_and_L2) << ' ' << std::get<1>(meshsize_and_polydeg_and_L2) << ' ' << std::get<2>(meshsize_and_polydeg_and_L2) << '\n';
                        }
                        L2_file << '\n';
                        L2_file << std::flush;
#ifdef _MPI
                    }
#endif
                }


            }


        }


#ifdef ENTROPY_STABILITY_ANALYSIS
        template<typename ThermoType,
                 bool use_SA_negative_extension>
        struct Random_initial_condition : Initialization_callable<SA_state>
        {
            Random_initial_condition(long int seed,
                                     const std::array<scalar, 2> &density_IC_limits,
                                     const std::array<scalar, 2> &velocity_IC_limits,
                                     const std::array<scalar, 2> &temperature_IC_limits,
                                     const std::array<scalar, 2> &nu_tilde_IC_limits,
                                     const ThermoType &thermo, const References &refs) :
                _rng{ rng_setup(seed) },
                _rho{ density_IC_limits[0], density_IC_limits[1] },
                _u{ velocity_IC_limits[0], velocity_IC_limits[1] },
                _v{ velocity_IC_limits[0], velocity_IC_limits[1] },
                _w{ velocity_IC_limits[0], velocity_IC_limits[1] },
                _T{ temperature_IC_limits[0], temperature_IC_limits[1] },
                _nu_tilde{ use_SA_negative_extension ? nu_tilde_IC_limits[0] : std::max(0., nu_tilde_IC_limits[0]) ,  nu_tilde_IC_limits[1] },
                _thermo{ thermo }, _refs{ refs } {}

            SA_state operator()(scalar x, scalar y, scalar z) const override
            {
                (void)x;
                (void)y;
                (void)z;

                const auto rho = _rho(_rng);
                const auto rhou = rho * _u(_rng);
                const auto rhov = rho * _v(_rng);
                const auto rhow = rho * _w(_rng);
                const auto T = _T(_rng);
                const auto rhonu_tilde = rho * _nu_tilde(_rng);
                const auto E = _thermo.internal_energy(rho, T) + 0.5 * (rhou * rhou + rhov * rhov + rhow * rhow) / rho;

                return SA_state{ rho,
                                 rhou, rhov, rhow,
                                 E,
                                 rhonu_tilde } * _refs;

            };


        private:

            using rng_type = std::mt19937;
            using random_distribution_type = std::uniform_real_distribution<scalar>;


            static rng_type rng_setup(long int seed)
            {
                std::size_t actual_seed = seed < 0 ? std::random_device{}() : static_cast<std::size_t>(seed);

                Console_logger::get() << "naiveDG::Random_initial_condition: initialized the"
                                         " internal RNG with seed = " << actual_seed << "." << std::endl;

                return rng_type{ actual_seed };
            }

            mutable rng_type _rng;
            mutable random_distribution_type _rho;
            mutable random_distribution_type _u;
            mutable random_distribution_type _v;
            mutable random_distribution_type _w;
            mutable random_distribution_type _T;
            mutable random_distribution_type _nu_tilde;

            const ThermoType &_thermo;
            const References &_refs;

        };


        template<DG_method DG,
                 splitform_method SM,
                 gradient_method GM,
                 Riemann_formula RS,
                 typename OutputStateType,
                 bool use_SA_negative_extension,
                 bool homogeneous_test>
        inline auto SA_random_IC_mesh(solveropts solveropt,
                                      std::size_t num_elements_along_dim,
                                      node_mode nodemode,
                                      std::size_t polydeg,
                                      long int random_IC_seed,
                                      std::array<scalar, 2> density_IC_limits,
                                      std::array<scalar, 2> velocity_IC_limits,
                                      std::array<scalar, 2> temperature_IC_limits,
                                      std::array<scalar, 2> nu_tilde_IC_limits,
                                      double Reynolds = 1.,
                                      double Prandtl = References::gamma_air / (References::gamma_air - 1.))
        {
            //
            // Returns a mesh for the stability test, which is run in a fully periodic cube of size
            // (num_elements_along_dim x num_elements_along_dim x num_elements_along_dim)
            //

            // console message
            Console_logger::get() << "naiveDG::SA_random_IC_mesh: Reynolds = " << Reynolds << ", Prandtl = " << Prandtl << std::endl;


            // we always work with the nondimensional problem
            static constexpr bool nondimensional = true;


            // boundary conditions (fully periodic cube)
            const bc_specification bc_spec{ { "front", std::make_shared<periodic_bc_description>("back") },
                                            { "back", std::make_shared<periodic_bc_description>("front") },
                                            { "right", std::make_shared<periodic_bc_description>("left") },
                                            { "left", std::make_shared<periodic_bc_description>("right") },
                                            { "bottom", std::make_shared<periodic_bc_description>("top") },
                                            { "top", std::make_shared<periodic_bc_description>("bottom") } };


            // set gas properties and non-dimensionalization values: we put them so that we have
            // nondimensional laminar values mu = 1. / Reynolds, kappa = gamma / (Reynolds * Prandtl * (gamma - 1))
            const auto Mach = 1. / std::sqrt(References::gamma_air);
            const auto L_ref = 1.;
            const auto p_ref = 1.;
            const auto T_ref = 1. / References::Rg_air;
            const auto Froude = inf;

            const auto refs = References(L_ref, p_ref, T_ref);
            const auto freestream = Freestream(refs, Mach, Reynolds, Prandtl, Froude);

            using thermo_type = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>;
            const auto thermo = thermo_type(refs, freestream);


            // Spalart-Allmaras model
            const auto SA_model_ = SA_model<use_SA_negative_extension>();


            // wall distance (an artificial field)
            const auto wall_distance_field = [](scalar x, scalar y, scalar z) -> scalar
            {
                constexpr auto Rwall = 2.;
                return std::max(0., (Rwall - std::sqrt(x * x + y * y + z * z)));
                //return 1e100;
            };


            // source term
            const auto source_fcn = Zero_source<SA_state>();


            // initial condition
            std::sort(density_IC_limits.begin(), density_IC_limits.end());
            std::sort(velocity_IC_limits.begin(), velocity_IC_limits.end());
            std::sort(temperature_IC_limits.begin(), temperature_IC_limits.end());
            std::sort(nu_tilde_IC_limits.begin(), nu_tilde_IC_limits.end());
            const auto q0_entropy_stability = Random_initial_condition<thermo_type,
                                                                       use_SA_negative_extension>(random_IC_seed, 
                                                                                                  density_IC_limits,
                                                                                                  velocity_IC_limits,
                                                                                                  temperature_IC_limits,
                                                                                                  nu_tilde_IC_limits,
                                                                                                  thermo, refs);


            // use imex method or not
            static constexpr bool use_IMEX_method = false;


            // Riemann solver type
            using Riemann_solver_type = SA_Riemann_solver<RS,
                                                          GM,
                                                          SM,
                                                          nondimensional,
                                                          thermo_type>;


            // element type
            using element_type = SA_element<Element<Face_interface_T,
                                                    SA_state,
                                                    OutputStateType,
                                                    DG,
                                                    GM,
                                                    SM,
                                                    nondimensional,
                                                    thermo_type>,
                                            use_SA_negative_extension,
                                            use_IMEX_method,
                                            homogeneous_test>;

            // mesh type
            using mesh_type = SA_mesh<Hexamesh<element_type,
                                               Riemann_solver_type>>;

            // mesh limits
            const std::array<scalar, 2> xlimits{ -1., 1. };
            const std::array<scalar, 2> ylimits{ -1., 1. };
            const std::array<scalar, 2> zlimits{ -1., 1. };

            // spatial specification
            const auto spatial_spec = uniform_spatial_specification(polydeg, nodemode,
                                                                    polydeg, nodemode,
                                                                    polydeg, nodemode);

            // create mesh
            return mesh_type(wall_distance_field,
                             SA_model_,
                             refs,
                             thermo,
                             num_elements_along_dim,
                             num_elements_along_dim,
                             num_elements_along_dim,
                             xlimits,
                             ylimits,
                             zlimits,
                             solveropt,
                             bc_spec,
                             &spatial_spec,
                             dimensions_specification("xyz"),
                             q0_entropy_stability,
                             source_fcn,
                             Frame_kinematics<nondimensional>(),
                             numerical_options{},
                             jacobian_options{});

        }


        template<typename OutputStateType,
                 splitform_method SM,
                 typename CreateMonitorsFun,
                 typename... Args>
        inline SA_state SA_mathematical_entropy_stability_analysis(CreateMonitorsFun create_monitors_fun,
                                                                   bool random_IC_test,
                                                                   bool use_std_DG,
                                                                   Simulator::time_options topts,
                                                                   std::size_t cout_ticks,
                                                                   std::size_t monitor_write_ticks,
                                                                   std::size_t num_elements_along_dim,
                                                                   std::size_t polydeg,
                                                                   Args&&... args)
        {
            //
            // Analyzes the entropy balance in a periodic cube.
            //

            Simulator::solution_options sopts;
            sopts.cout = true;
            sopts.title = "RANS-SA mathematical entropy stability analysis";
            sopts.cout_ticks = cout_ticks;
            sopts.monitors_write_ticks = monitor_write_ticks;

            constexpr auto solveropt = solveropts::LSERK4;
            constexpr auto GM = gradient_method::BR1;
            constexpr auto RS = Riemann_formula::central;
            constexpr bool use_SA_negative_extension = true;
            constexpr bool homogeneous_test = false;


            const auto simulate = [&](auto &&mesh)
            {
                // create mathematical entropy monitors
                using mesh_type = typename std::remove_reference<decltype(mesh)>::type;
                register_all_monitors<mesh_type>();

                // simulate (fixed sample time)
                auto mteam = create_monitors_fun(mesh);
                Simulator::propagate(mesh, mteam, topts, sopts);

                return mesh.residual();
            };


            Console_logger::get() << "naiveDG::SA_mathematical_entropy_stability_analysis: MATHEMATICAL ENTROPY STABILITY ANALYSIS (SA)";
            if (random_IC_test) {
                // random IC test
                Console_logger::get() << ", RANDOM IC TEST";
                if (use_std_DG) {
                    Console_logger::get() << ", WITH STD DG." << std::endl;
                    return simulate(SA_random_IC_mesh<DG_method::standard,
                                                      splitform_method::stdDG,
                                                      GM,
                                                      RS,
                                                      OutputStateType,
                                                      use_SA_negative_extension,
                                                      homogeneous_test>(solveropt, num_elements_along_dim, node_mode::GLobatto, polydeg, std::forward<Args>(args)...));

                }
                else {
                    Console_logger::get() << ", WITH SPLIT-FORM DG." << std::endl;
                    return simulate(SA_random_IC_mesh<DG_method::splitform,
                                                      SM,
                                                      GM,
                                                      RS,
                                                      OutputStateType,
                                                      use_SA_negative_extension,
                                                      homogeneous_test>(solveropt, num_elements_along_dim, node_mode::GLobatto, polydeg, std::forward<Args>(args)...));

                }

            }
            else {
                // manusol test
                Console_logger::get() << ", MANUSOL TEST";
                if (use_std_DG) {
                    Console_logger::get() << ", WITH STD DG." << std::endl;
                    return simulate(SA_manusolmesh<DG_method::standard,
                                                   splitform_method::stdDG,
                                                   GM,
                                                   RS,
                                                   OutputStateType,
                                                   use_SA_negative_extension,
                                                   homogeneous_test>(topts.start_time, solveropt, num_elements_along_dim, node_mode::GLobatto, polydeg));

                }
                else {
                    Console_logger::get() << ", WITH SPLIT-FORM DG." << std::endl;
                    return simulate(SA_manusolmesh<DG_method::splitform,
                                                   SM,
                                                   GM,
                                                   RS,
                                                   OutputStateType,
                                                   use_SA_negative_extension,
                                                   homogeneous_test>(topts.start_time, solveropt, num_elements_along_dim, node_mode::GLobatto, polydeg));

                }

            }

        }


         template<typename... Args>
         inline auto perform_SA_mathematical_entropy_stability_analysis(std::string analysis, Args&&... args)
         {
             Console_logger::get() << "naiveDG::perform_SA_mathematical_entropy_stability_analysis: \"" << analysis << "\" analysis." << std::endl;

             const auto create_stabanalysis_monitors_fun = [](const auto &mesh)
             {
                 using mesh_type = typename std::remove_const<typename std::remove_reference<decltype(mesh)>::type>::type;
                 monitor_team<mesh_type> mteam;
                 mteam.emplace_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::mathematical_entropy_balance, std::string{ "entropybalance" }));
                 mteam.emplace_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::mathematical_entropy_growth, std::string{ "entropygrowth" }));
                 mteam.emplace_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::mathematical_entropy_destruction, std::string{ "entropydestruction" }));
                 return mteam;
             };

             if (analysis == "EC") {
                 return SA_mathematical_entropy_stability_analysis<compressible_RANS::SA_Chandrasekar_entropy_vector_complete,
                                                                   splitform_method::Chandrasekar>(create_stabanalysis_monitors_fun, std::forward<Args>(args)...);

             }
             else if (analysis == "KEP") {
                 const auto create_KEPanalysis_monitors_fun = [&](const auto &mesh)
                 {
                     using mesh_type = typename std::remove_const<typename std::remove_reference<decltype(mesh)>::type>::type;
                     auto mteam = create_stabanalysis_monitors_fun(mesh);
                     mteam.emplace_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::mathematical_extra_pressure_work, std::string{ "pressurework" }));
                     mteam.emplace_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::mathematical_entropy_balance_plus_extra_pressure_work, std::string{ "entropybalance_plus_pressurework" }));
                     return mteam;
                 };

                 return SA_mathematical_entropy_stability_analysis<compressible_RANS::SA_Pirozzoli_entropy_vector_complete,
                                                                   splitform_method::Pirozzoli>(create_KEPanalysis_monitors_fun, std::forward<Args>(args)...);

             }
             else {
                 std::runtime_error excp("naiveDG::perform_SA_mathematical_entropy_stability_analysis: unknown analysis.");
                 std::cerr << excp.what() << std::endl;
                 throw excp;
             }

         }

#endif

    }

}


/*
//
// CHANDRATEST
//

inline void SA_chandratest()
{
    using namespace naiveDG;
    using namespace naiveDG::compressible_RANS;


    // we'll solve the nondimensional problem
    static constexpr const bool nondimensional = true;

    // use imex method or not
    static constexpr bool use_IMEX_method = false;

    // this test MUST be for an homogeneous system (no source terms)
    static constexpr bool homogeneous_test = true;


    // set time options (non-dimensional time)
    const auto solver = solveropts::LSERK4;
    const auto start_time = 0.;
    const auto stop_time = 1.0;
    const auto sample_time = 0.001;


    // set spatial options
#ifndef _MSC_VER
    const auto mesh_filename = "/home/c83833/projects/CODA/depmat/naiveDG/visualize/cubemesh_3D_4x4x4.mesh";
#else
    const auto mesh_filename = "C:/Users/user/Documents/Airbus/depmat/naiveDG/visualize/cubemesh_3D_4x4x4.mesh";
    //const auto mesh_filename = "\\\\mln2\\c83833\\projects\\CODA\\depmat\\naiveDG\\visualize\\cubemesh_3D_4x4x4.mesh";
#endif

    const auto nodemode = node_mode::GLobatto;
    const auto polydeg_x = 6;
    const auto polydeg_y = 6;
    const auto polydeg_z = 6;

    const auto spatial_spec = uniform_spatial_specification(polydeg_x, nodemode,
                                                            polydeg_y, nodemode,
                                                            polydeg_z, nodemode);



    // set gas properties and non-dimensionalization values
    using thermo_type = Ideal_gas_thermo<Sutherland_viscosity_law, nondimensional>;

    const auto L_ref = 1.0;
    const auto p_ref = 101325;
    const auto T_ref = 300.;
    const auto Mach = 0.2;
    const auto Reynolds = 1000.;
    const auto Prandtl = 1.0;
    const auto Froude = 1.;

    const auto refs = References(L_ref, p_ref, T_ref);
    const auto freestream = Freestream(refs, Mach, Reynolds, Prandtl, Froude);
    const auto thermo = thermo_type(refs, freestream);


    // Spalart-Allmaras parameters
    static constexpr auto use_negative_extension = false;
    const auto SA_model_ = SA_model<use_negative_extension>();


    // boundary conditions (fully periodic)
    const bc_specification bc_spec{ { "front", std::make_shared<periodic_bc_description>("back") },
    { "back", std::make_shared<periodic_bc_description>("front") },
    { "right", std::make_shared<periodic_bc_description>("left") },
    { "left", std::make_shared<periodic_bc_description>("right") },
    { "bottom", std::make_shared<periodic_bc_description>("top") },
    { "top", std::make_shared<periodic_bc_description>("bottom") } };


    // source terms
    const auto source_fcn = Zero_source<SA_state>();;


    // initial condition
    const auto q0_vortex = [&](scalar x, scalar y, scalar z) -> SA_state
    {
        const auto &gamma = refs.gamma;
        const auto &Rg = refs.Rg;

        const auto x0 = 0.;
        const auto y0 = 0.;
        const auto theta_deg = 0.; // 45.;
        const auto e = 10.;
        const auto R = 2.5;
        const auto Dt = 0.;
        const auto vinf_factor = 0.5;
        const auto Tinf_factor = 1.;

        const auto vinf = vinf_factor * refs.vel;
        const auto Tinf = Tinf_factor * refs.T;
        const auto Minf = vinf / std::sqrt(gamma * Tinf * Rg);
        const auto ubar = vinf * std::cos(deg2rad(theta_deg));
        const auto vbar = vinf * std::sin(deg2rad(theta_deg));
        const auto dx = x - x0 - ubar * Dt;
        const auto dy = y - y0 - vbar * Dt;

        const auto k = 1.; // 1. or 0., depends on the paper
        const auto f = (k - dx * dx - dy * dy) / R / R;
        const auto arg = (1. - e * e * (gamma - 1.) * Minf * Minf / (8. * pi * pi) * std::exp(f));

        const auto vfac = vinf * e / (2. * pi) / R;
        const auto vdy = vfac * dy;
        const auto vdx = vfac * dx;

        const auto u_hat = (ubar - vdy * std::exp(0.5 * f)) / refs.vel;
        const auto v_hat = (vbar + vdx * std::exp(0.5 * f)) / refs.vel;
        const auto w_hat = (0.) / refs.vel;

        const auto T_hat = Tinf * arg / refs.T;
        const auto rho_hat = std::pow(arg, 1. / (gamma - 1.));
        const auto p_hat = rho_hat * T_hat;

        if (!std::isfinite(p_hat)) {
            throw std::runtime_error("q0_vortex: invalid initial condition.");
        }

        // nu_tilde = nu_inf, for example
        const auto nu_tilde_hat = thermo.viscosity_law()(T_hat) / rho_hat;

        return SA_state::from_primitives(rho_hat, u_hat, v_hat, w_hat, p_hat, nu_tilde_hat, thermo) * refs;

    };

    // chosen DG_method & gradient_method & splitform method & Riemann solver formula
    static constexpr auto chosen_DG_method_ = DG_method::splitform;
    static constexpr auto chosen_gradient_method_ = gradient_method::BR1;
    static constexpr auto chosen_splitform_method_ = splitform_method::Chandrasekar;
    static constexpr auto chosen_Riemann_solver_formula_ = Riemann_formula::central;


    // output state (we'll work with its gradient)
    using output_state_type = SA_Chandrasekar_entropy_vector_complete; // SA_state, SA_Pirozzoli_entropy_vector, SA_Chandrasekar_entropy_vector

    using element_type = SA_element<Element<Face_interface_T,
                                            SA_state,
                                            output_state_type,
                                            chosen_DG_method_,
                                            chosen_gradient_method_,
                                            chosen_splitform_method_,
                                            nondimensional,
                                            thermo_type>,
                                    use_negative_extension,
                                    use_IMEX_method,
                                    homogeneous_test>;


    // Riemann solver type
    using Riemann_solver_type = SA_Riemann_solver<chosen_Riemann_solver_formula_,
                                                  chosen_gradient_method_,
                                                  chosen_splitform_method_,
                                                  nondimensional,
                                                  thermo_type>;


    // mesh type
    using mesh_type = SA_mesh<Hexamesh<element_type,
                                       Riemann_solver_type>>;


    // create mesh
    mesh_type mesh(SA_model_,
                   refs,
                   thermo,
                   mesh_filename,
                   solver,
                   bc_spec,
                   &spatial_spec,
                   dimensions_specification("xyz"),
                   q0_vortex,
                   source_fcn,
                   Frame_kinematics<nondimensional>(),
                   numerical_options{},
                   jacobian_options{});


    // sim loop
    monitor_team<decltype(mesh)> mteam;
    Simulator::solution_options sopts;
    sopts.cout = true;
    sopts.cout_ticks = 1;

    Simulator::time_options topts;
    const auto telapsed = Simulator::propagate(mesh, mteam, topts, sopts);

    Console_logger::get() << "Elapsed secs = " << telapsed;


}
*/


#endif
