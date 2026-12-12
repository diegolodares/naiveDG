#include "tr7/base/rotation_primitives.h"
//#include "console_logger.h"
//#include "threed/bc_specification.h"
//#include "threed/initialization_callables.h"
//#include "threed/simulator.h"
//#include "rans_sa/sa_element.h"
//#include "rans_sa/sa_mesh.h"
#include "immersed_boundaries/ib_mesh.h"
#include "threed/case_launcher.h"


//
// mini test
//


namespace naiveDG
{
    template<typename ElementInterface>
    using Face_interface_T_IB_RANSSA = Face_interface<ElementInterface, compressible_RANS::SA_state::contraflux_type>;

    template<typename ElementInterface>
    using Face_interface_T_IB_NS = Face_interface<ElementInterface, compressible_Navier_Stokes::State::contraflux_type>;


    inline int testIB(const std::string &params_filename)
    {
        using namespace compressible_Navier_Stokes;
        using namespace compressible_RANS;

        static constexpr bool nondimensional = true;


        Paramfile pf(params_filename);


        // read general parameters
        const auto sopts = Case_launcher::read_solution_options(pf, "");

        const auto topts = Case_launcher::read_time_options(pf, "");

        const auto solveropt = Case_launcher::read_solver(pf, "solver");

        const auto spatial_spec = Case_launcher::read_spatial_specification(pf, "");

        const auto refs = Case_launcher::read_references(pf, "");

        const auto freestream = Case_launcher::read_freestream(pf, refs, "");

        using thermo_type = Ideal_gas_thermo<Sutherland_viscosity_law, nondimensional>;
        using dimensional_thermo_type = Ideal_gas_thermo<Sutherland_viscosity_law, false>;
        std::shared_ptr<thermo_type> thermo;
        std::shared_ptr<dimensional_thermo_type> thermo_dimensional;
        std::tie(thermo, thermo_dimensional) = Case_launcher::read_thermo<thermo_type>(pf, refs, &freestream, "");

        const auto num_opts = Case_launcher::read_numerical_options(pf, "");

        const auto jac_opts = Case_launcher::read_jacobian_options(pf, "jacobian");

        auto pmg_active = false;
        pf.try_get("pmultigrid.active", pmg_active);
        const auto pmg_opts = Case_launcher::read_pmultigrid_options(pf, "pmultigrid");


        // read the immersed body
        std::unique_ptr<Immersed_solid> body;
        std::string body_name = pf.get<std::string>("body");

        if (body_name == "cylinder") {
            const auto origin = Vector3d(pf.get<std::array<scalar, 3>>("origin")); // Vector3d{ 2., 0., 2. }
            const auto radius = pf.get<scalar>("radius"); // 0.45;

            const auto axis = Vector3d{ 0., 1., 0. };
            body = std::make_unique<Immersed_cylinder>(body_name, origin, axis, radius);

        }
        else if (body_name == "cuboid") {
            const auto origin = Vector3d(pf.get<std::array<scalar, 3>>("origin"));
            const auto length_x = pf.get<scalar>("length_x");
            const auto length_z = pf.get<scalar>("length_z");
            const auto pitch_deg = pf.get<scalar>("pitch_deg");

            const auto length_y = 2.;
            const auto yaw_deg = 0.;
            const auto roll_deg = 0.;

            // Earth2aero axes (Earth axes are the classic flight mechanics ones, aero are the mesh axes)
            const auto T_e2a = Matrix3x3{ -1., 0., 0.,
                0., 1., 0.,
                0., 0., -1. };
            // body2earth
            const auto T_b2e = Matrix3x3{ tr7::to_rotmat(tr7::Euler_angles{ deg2rad(yaw_deg), deg2rad(pitch_deg), deg2rad(roll_deg) }) };

            // body2areo
            const auto T_b2a = T_e2a * T_b2e;

            body = std::make_unique<Immersed_cuboid>(body_name, origin, T_b2a, length_x, length_y, length_z);


        }
        else if (body_name == "naca0012") {
            const auto pos_leading_edge = Vector3d(pf.get<std::array<scalar, 3>>("pos_leading_edge"));
            const auto chord = pf.get<scalar>("chord");
            const auto pitch_deg = pf.get<scalar>("pitch_deg");

            auto zmax_div_chord = Immersed_naca0012::zmax_div_chord_standard;
            pf.try_get("zmax_div_chord", zmax_div_chord);

            const auto span = 2.;
            const auto yaw_deg = 0.;
            const auto roll_deg = 0.;

            // Earth2aero axes (Earth axes are the classic flight mechanics ones, aero are the mesh axes)
            const auto T_e2a = Matrix3x3{ -1., 0., 0.,
                0., 1., 0.,
                0., 0., -1. };
            // body2earth
            const auto T_b2e = Matrix3x3{ tr7::to_rotmat(tr7::Euler_angles{ deg2rad(yaw_deg), deg2rad(pitch_deg), deg2rad(roll_deg) }) };

            // body2areo
            const auto T_b2a = T_e2a * T_b2e;

            body = std::make_unique<Immersed_naca0012>(body_name, pos_leading_edge, chord, T_b2a, span, zmax_div_chord);

        }
        else if (body_name == "bump") {
            body = std::make_unique<Immersed_bump>(body_name);
        }
        else if (body_name == "bump_symmetric") {
            body = std::make_unique<Immersed_bump_symmetric>(body_name, pf.get<scalar>("bump_zplate"));
        }
        else {
            std::runtime_error excp("naiveDG::testIB: unknown body type.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


        // read the way in which we test disconnections
        bool test_disconnections_using_the_common_grid{ true };
        pf.try_get("test_disconnections_using_the_common_grid", test_disconnections_using_the_common_grid);

        std::size_t num_breaks_per_dim_to_test_disconnections{ 5 }; // only active if test_disconnections_using_the_common_grid = false
        pf.try_get("num_breaks_per_dim_to_test_disconnections", num_breaks_per_dim_to_test_disconnections);


        // read donor distance limits
        std::array<scalar, 2> donordist_limits;
        if (pf.contains("donordist")) {
            donordist_limits[0] = pf.get<scalar>("donordist");
            donordist_limits[1] = donordist_limits[0];
        }
        else {
            donordist_limits[0] = pf.get<scalar>("donordist_min");
            donordist_limits[1] = pf.get<scalar>("donordist_max");
        }


        // read wall model formula
        const auto wall_model_formula = str2IB_wall_model_formula(pf.get<std::string>("wall_model_formula"));


        // NS or RANSSAneg simulation
        if (pf.get<std::string>("equations") == "NS") {

throw std::runtime_error("NO, NS NO!");

//            // boundary conditions
//            const auto bc_spec = Case_launcher::read_boundary_conditions<compressible_Navier_Stokes::State>(pf, refs, &freestream);
//
//            // source term & frame kinematics
//            const auto source = Zero_source<compressible_Navier_Stokes::State>{};
//            const auto frame_kinematics = Frame_kinematics<nondimensional>();
//
//            // initial condition
//            scalar aoa_deg = 0.;
//            pf.try_get("aoa_deg", aoa_deg);
//            const auto dir = Vector3d{ std::cos(deg2rad(aoa_deg)), 0., std::sin(deg2rad(aoa_deg)) };
//            const auto u = freestream.velocity * dir.x();
//            const auto v = freestream.velocity * dir.y();
//            const auto w = freestream.velocity * dir.z();
//            const auto q0 = Constant_initial_state<compressible_Navier_Stokes::State>(compressible_Navier_Stokes::State::from_primitives(freestream.density, u, v, w, freestream.pressure, *thermo_dimensional));
//
//
//            // Riemann solver type
//            using Riemann_solver_type = Riemann_solver<Riemann_formula::standard_Roe,
//                gradient_method::BR1,
//                splitform_method::Pirozzoli,
//                nondimensional,
//                thermo_type>;
//
//            // element type
//            using element_type = Element<Face_interface_T_IB_NS,
//                compressible_Navier_Stokes::State,
//                compressible_Navier_Stokes::Pirozzoli_entropy_vector,
//                DG_method::splitform,
//                gradient_method::BR1,
//                splitform_method::Pirozzoli,
//                nondimensional,
//                thermo_type>;
//
//            // mesh type
//            using mesh_type = IB_mesh<Hexamesh<element_type, Riemann_solver_type>>;
//
//
//            // create a force monitor for the body surface
//            register_all_monitors<mesh_type>();
//            monitor_team<mesh_type> mteam;
//            mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::ib_steady_force, std::string("total_force_over_body"), std::string(body->name())));
//
//
//            // create mesh and converge it
//            if (!pmg_active) {
//                auto mesh = mesh_type(*body,
//                                      test_disconnections_using_the_common_grid,
//                                      num_breaks_per_dim_to_test_disconnections,
//                                      wall_model_formula,
//                                      donordist_limits,
//                                      refs,
//                                      *thermo,
//                                      pf.get<std::string>("mesh_filename"),
//                                      solveropt,
//                                      bc_spec,
//                                      spatial_spec.get(),
//                                      dimensions_specification("xz"),
//                                      q0,
//                                      source,
//                                      frame_kinematics,
//                                      num_opts,
//                                      jac_opts);
//
//                Simulator::converge(mesh, mteam, topts, sopts);
//
//                //Console_logger::get() << "Writing summary..." << std::endl;
//#ifndef _MPI
//                //std::ofstream file(sopts.prefix / "ib_summary.txt");
//#else
//                //std::ofstream file(sopts.prefix / std::string{ "ib_summary_RANK" + std::to_string(MPI_process::get().rank()) + ".txt" });
//#endif
//                //file << mesh.ib_summary(body->name());
//
//            }
//            else {
//                auto mesh = Pmultigrid_mesh<mesh_type>(pmg_opts,
//                                                       *body,
//                                                       test_disconnections_using_the_common_grid,
//                                                       num_breaks_per_dim_to_test_disconnections,
//                                                       wall_model_formula,
//                                                       donordist_limits,
//                                                       refs,
//                                                       *thermo,
//                                                       pf.get<std::string>("mesh_filename"),
//                                                       solveropt,
//                                                       bc_spec,
//                                                       spatial_spec.get(),
//                                                       dimensions_specification("xz"),
//                                                       q0,
//                                                       source,
//                                                       frame_kinematics,
//                                                       num_opts,
//                                                       jac_opts);
//
//                Simulator::converge(mesh, mteam, topts, sopts);
//
//                //Console_logger::get() << "Writing summary..." << std::endl;
//#ifndef _MPI
//                //std::ofstream file(sopts.prefix / "ib_summary.txt");
//#else
//                //std::ofstream file(sopts.prefix / std::string{ "ib_summary_RANK" + std::to_string(MPI_process::get().rank()) + ".txt" });
//#endif
//                //file << mesh.ib_summary(body->name());
//
//            }
//

        }
        else if (pf.get<std::string>("equations") == "RANSSAneg") {
            // Spalart-Allmaras
            static constexpr bool use_SA_negative_extension = true;
            static constexpr bool use_IMEX_method = false;
            const auto sa_model = Case_launcher::read_SA_model<use_SA_negative_extension>(pf);

            // boundary conditions
            auto nu_tilde_factor_default = sa_inflow_bc_description::nu_tilde_factor_NASA;
            pf.try_get("nu_tilde_factor", nu_tilde_factor_default);
            const auto bc_spec = Case_launcher::read_boundary_conditions<compressible_RANS::SA_state>(pf, refs, &freestream, nu_tilde_factor_default);

            // source term & frame kinematics
            const auto source = Zero_source<compressible_RANS::SA_state>{};
            const auto frame_kinematics = Frame_kinematics<nondimensional>();

            // initial condition
            scalar aoa_deg = 0.;
            pf.try_get("aoa_deg", aoa_deg);
            const auto nu_tilde = nu_tilde_factor_default * thermo_dimensional->viscosity_law()(freestream.temperature) / freestream.density;
            const auto dir = Vector3d{ std::cos(deg2rad(aoa_deg)), 0., std::sin(deg2rad(aoa_deg)) };
            const auto u = freestream.velocity * dir.x();
            const auto v = freestream.velocity * dir.y();
            const auto w = freestream.velocity * dir.z();
            const auto q0 = Constant_initial_state<compressible_RANS::SA_state>(compressible_RANS::SA_state::from_primitives(freestream.density, u, v, w, freestream.pressure, nu_tilde, *thermo_dimensional));


            // Riemann solver type
            using Riemann_solver_type = SA_Riemann_solver<Riemann_formula::standard_Roe,
                gradient_method::BR1,
                splitform_method::Pirozzoli,
                nondimensional,
                thermo_type>;

            // element type
            using element_type = SA_element<Element<Face_interface_T_IB_RANSSA,
                compressible_RANS::SA_state,
                compressible_RANS::SA_Pirozzoli_entropy_vector,
                DG_method::splitform,
                gradient_method::BR1,
                splitform_method::Pirozzoli,
                nondimensional,
                thermo_type>,
                use_SA_negative_extension,
                use_IMEX_method>;

            // mesh type
            using mesh_type = IB_mesh<SA_mesh<Hexamesh<element_type, Riemann_solver_type>>>;


            // create monitors for the body surface
            register_all_monitors<mesh_type>();
            monitor_team<mesh_type> mteam;
            mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::ib_steady_force, std::string("total_force_over_body"), std::string(body->name())));
            mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::surface, std::string("surface_of_body"), std::string(body->name())));
            mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::mass_flow, std::string("mass_flow_over_body"), std::string(body->name())));
            mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::velocity_flow, std::string("velocity_flow_over_body"), std::string(body->name())));
            mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::force, std::string("NONIB_total_force_over_body"), std::string(body->name())));
            mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::pressure_force, std::string("NONIB_pressure_force_over_body"), std::string(body->name())));
            mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::viscous_force, std::string("NONIB_viscous_force_force_over_body"), std::string(body->name())));


            // create mesh and converge it
            if (!pmg_active) {

                const auto create_mesh = [&](const auto &IC)
                {
                    return mesh_type(*body,
                                     test_disconnections_using_the_common_grid,
                                     num_breaks_per_dim_to_test_disconnections,
                                     wall_model_formula,
                                     donordist_limits,
                                     pf.get<scalar>("min_boundary_wall_distance"),
                                     static_cast<bool>(pf.get<scalar>("meshfile_already_ib")),
                                     sa_model,
                                     refs,
                                     *thermo,
                                     pf.get<std::string>("mesh_filename"),
                                     solveropt,
                                     bc_spec,
                                     spatial_spec.get(),
                                     dimensions_specification("xz"),
                                     IC,
                                     source,
                                     frame_kinematics,
                                     num_opts,
                                     jac_opts,
                                     pf.get<scalar>("tol_wall_distance"));
                };

                auto mesh = pf.contains("initial_condition") ? create_mesh(Case_launcher::read_mesh_restarter(pf)) : create_mesh(q0);
                Simulator::converge(mesh, mteam, topts, sopts);

                //Console_logger::get() << "Writing summary..." << std::endl;
#ifndef _MPI
                //std::ofstream file(sopts.prefix / "ib_summary.txt");
#else
                //std::ofstream file(sopts.prefix / std::string{ "ib_summary_RANK" + std::to_string(MPI_process::get().rank()) + ".txt" });
#endif
                //file << mesh.ib_summary(body->name());

            }
            else {
                auto mesh = Pmultigrid_mesh<mesh_type>(pmg_opts,
                                                       *body,
                                                       test_disconnections_using_the_common_grid,
                                                       num_breaks_per_dim_to_test_disconnections,
                                                       wall_model_formula,
                                                       donordist_limits,
                                                       pf.get<scalar>("min_boundary_wall_distance"),
                                                       static_cast<bool>(pf.get<scalar>("meshfile_already_ib")),
                                                       sa_model,
                                                       refs,
                                                       *thermo,
                                                       pf.get<std::string>("mesh_filename"),
                                                       solveropt,
                                                       bc_spec,
                                                       spatial_spec.get(),
                                                       dimensions_specification("xz"),
                                                       q0,
                                                       source,
                                                       frame_kinematics,
                                                       num_opts,
                                                       jac_opts,
                                                       pf.get<scalar>("tol_wall_distance"));

                Simulator::converge(mesh, mteam, topts, sopts);
                //Console_logger::get() << "Writing summary..." << std::endl;
#ifndef _MPI
                //std::ofstream file(sopts.prefix / "ib_summary.txt");
#else
                //std::ofstream file(sopts.prefix / std::string{ "ib_summary_RANK" + std::to_string(MPI_process::get().rank()) + ".txt" });
#endif
                //file << mesh.ib_summary(body->name());

            }


        }
        else {
            std::runtime_error excp("naiveDG::testIB: unknown equations.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        return 0;

    }


}
