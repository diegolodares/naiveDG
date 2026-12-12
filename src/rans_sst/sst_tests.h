#ifndef _NAIVEDG_SST_TESTS_H_
#define _NAIVEDG_SST_TESTS_H_
#pragma once


#include <iomanip>
#include <fstream>


#include "console_logger.h"
#include "threed/simulator.h"
#include "rans_sst/sst_element.h"
#include "rans_sst/sst_thermo.h"
#include "rans_sst/sst_mesh.h"
#include "rans_sst/sst_manufactured_solution_helpers.h"


//
// Has some things we want to run to try the SST model.
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        //
        // MANUSOL
        //

        // element types need an intermediate face interface for their definition, which
        // establishes the type of their contraflux_star
        template<typename ElementInterface>
        using Face_interface_T = Face_interface<ElementInterface, naiveDG::compressible_RANS::SST_state::contraflux_type>;


        template<DG_method DG, splitform_method SM, typename = void>
        struct adequate_output_state_for_SST
        {
            // as a general rule, we use the standard state as output_state_type
            using type = compressible_RANS::SST_state;
        };

        template<DG_method DG, splitform_method SM>
        struct adequate_output_state_for_SST<DG, SM,
                                            std::void_t<std::enable_if_t<DG == DG_method::splitform &&
                                                                         SM == splitform_method::Pirozzoli>>>
        {
            // for the splitform Pirozzoli method, we use the SST_Pirozzoli_entropy_vector state as output_state_type
            using type = compressible_RANS::SST_Pirozzoli_entropy_vector;
        };

        template<DG_method DG, splitform_method SM>
        struct adequate_output_state_for_SST<DG, SM,
                                             std::void_t<std::enable_if_t<DG == DG_method::splitform &&
                                                                          SM == splitform_method::Chandrasekar>>>
        {
            // for the splitform Chandrasekar method, we use the SST_Chandrasekar_entropy_vector state as output_state_type
            using type = compressible_RANS::SST_Chandrasekar_entropy_vector;
        };


        template<bool state_is_E_total, typename ViscosityLaw, bool nondimensional>
        struct adequate_ideal_gas_thermo_for_SST {};

        template<typename ViscosityLaw, bool nondimensional>
        struct adequate_ideal_gas_thermo_for_SST<true, ViscosityLaw, nondimensional>
        {
            using type = SST_ideal_gas_thermo<ViscosityLaw, nondimensional>;
        };

        template<typename ViscosityLaw, bool nondimensional>
        struct adequate_ideal_gas_thermo_for_SST<false, ViscosityLaw, nondimensional>
        {
            using type = Ideal_gas_thermo<ViscosityLaw, nondimensional>;
        };


        template<class ManusolHelper>
        struct Manusol_initial_condition : Initialization_callable<SST_state>
        {
            Manusol_initial_condition(const ManusolHelper &manusol_helper, const References &refs, scalar start_time = 0.) :
                _manusol_helper{ manusol_helper }, _refs{ refs }, _start_time{ start_time } {}


            SST_state operator()(scalar x, scalar y, scalar z) const override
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
                 Riemann_formula RS>
        inline auto SST_manusolmesh(scalar start_time, solveropts solveropt,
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
            const auto Reynolds = 1.0;
            const auto Prandtl = References::gamma_air / (References::gamma_air - 1.);
            const auto Froude = inf;

            const auto refs = References(L_ref, p_ref, T_ref);
            const auto freestream = Freestream(refs, Mach, Reynolds, Prandtl, Froude);


            // SST model
            const auto SST_model_ = SST_model{};


            // wall distance (an artificial field)
            const auto wall_distance_field = [](scalar x, scalar y, scalar z) -> scalar
            {
                const auto Rwall = 2.;
                return std::max(0., Rwall - std::sqrt(x * x + y * y + z * z));
            };


            using viscosity_law_type = Constant_viscosity_law;

            using thermo_type_element = typename adequate_ideal_gas_thermo_for_SST<SST_state::state_is_E_total, viscosity_law_type, nondimensional>::type;

            using manusol_helper_type = Manusol_test_SST<decltype(wall_distance_field), Ideal_gas_thermo<viscosity_law_type, nondimensional>>;

            using element_type = Manufactured_element<manusol_helper_type,
                                                     SST_element<Element<Face_interface_T,
                                                                         SST_state,
                                                                         typename adequate_output_state_for_SST<DG, SM>::type,
                                                                         DG,
                                                                         GM,
                                                                         SM,
                                                                         nondimensional,
                                                                         thermo_type_element>>>;


            // manusol helper (has to be static, since the elements work with const references to it; and its thermo type MUST be a classic one,
            // not an SST thermo) and element type
            const auto thermo_manusol = typename manusol_helper_type::thermo_type(refs, freestream);
            static const auto manusol_helper = manusol_helper_type(wall_distance_field, SST_model_, thermo_manusol);


            // source terms
            const auto source_fcn = Zero_source<SST_state>();


            // initial condition
            const auto q0_manusol = Manusol_initial_condition<manusol_helper_type>(manusol_helper, refs, start_time);


            // Riemann solver type
            using Riemann_solver_type = SST_Riemann_solver<RS,
                                                           GM,
                                                           SM,
                                                           nondimensional,
                                                           thermo_type_element>;

            // mesh type
            using mesh_type = SST_mesh<Hexamesh<element_type,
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
            const auto thermo_ = thermo_type_element(refs, freestream);
            return mesh_type(wall_distance_field,
                             SST_model_,
                             refs,
                             thermo_,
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
        inline std::pair<SST_state, SST_state> SST_manusoltest(std::size_t num_elements_along_dim,
                                                               std::size_t polydeg, node_mode nodemode,
                                                               Simulator::time_options topts, std::size_t cout_ticks = 100)
        {
            Simulator::solution_options sopts;
            sopts.cout = true;
            sopts.cout_ticks = cout_ticks;

            const auto solveropt = solveropts::LSERK4;

            auto mesh = SST_manusolmesh<DG,
                                        SM,
                                        GM,
                                        RS>(topts.start_time, solveropt,
                                            num_elements_along_dim, nodemode, polydeg);
            monitor_team<decltype(mesh)> mteam;

            Simulator::propagate(mesh, mteam, topts, sopts);

            return std::make_pair(mesh.L2_error(topts.stop_time), mesh.residual());

        }


        inline void sweep_SST_manusoltest(std::size_t cbrmeshsize_min, std::size_t cbrmeshsize_max,
                                          std::size_t polydeg_min, std::size_t polydeg_max,
                                          Simulator::time_options topts,
                                          std::vector<std::string> forms = std::vector<std::string>{ "std", "Piro", "Chandra" },
                                          std::string output_filename = {},
                                          std::size_t cout_ticks = 100)
        {
            //
            // Sweeps the SST_manusoltest function
            //

            if (polydeg_min > polydeg_max || cbrmeshsize_min > cbrmeshsize_max) {
                std::runtime_error excp("naiveDG::sweep_SST_manusoltest: the sweep is ill-defined.");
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
                std::vector<std::tuple<std::size_t, std::size_t, SST_state>> L2_summary;

                for (auto cbrmeshsize = cbrmeshsize_min; cbrmeshsize <= cbrmeshsize_max; ++cbrmeshsize) {
                    for (auto polydeg = polydeg_min; polydeg <= polydeg_max; ++polydeg) {

                        Console_logger::get() << "form is " << f << '\n';
                        Console_logger::get() << "cbroot(meshsize) is " << cbrmeshsize << '\n';
                        Console_logger::get() << "degree is " << polydeg << '\n';
                        Console_logger::get() << "simulating..." << '\n';
                        Console_logger::get() << std::flush;


                        SST_state L2, resid;
                        if (f == "std") {
                            constexpr auto chosen_Riemann_solver = Riemann_formula::central;
                            constexpr auto chosen_gradient_method = gradient_method::BR1;
                            constexpr auto nodemode = node_mode::Gauss;
                            std::tie(L2, resid) = SST_manusoltest<DG_method::standard, splitform_method::stdDG, chosen_Riemann_solver, chosen_gradient_method>(cbrmeshsize, polydeg, nodemode, topts, cout_ticks);
                        }
                        else if (f == "Pirozzoli") {
                            constexpr auto chosen_Riemann_solver = Riemann_formula::central;
                            constexpr auto chosen_gradient_method = gradient_method::BR1;
                            constexpr auto nodemode = node_mode::GLobatto;
                            std::tie(L2, resid) = SST_manusoltest<DG_method::splitform, splitform_method::Pirozzoli, chosen_Riemann_solver, chosen_gradient_method>(cbrmeshsize, polydeg, nodemode, topts, cout_ticks);
                        }
                        else if (f == "Chandrasekar") {
                            constexpr auto chosen_Riemann_solver = Riemann_formula::central;
                            constexpr auto chosen_gradient_method = gradient_method::BR1;
                            constexpr auto nodemode = node_mode::GLobatto;
                            std::tie(L2, resid) = SST_manusoltest<DG_method::splitform, splitform_method::Chandrasekar, chosen_Riemann_solver, chosen_gradient_method>(cbrmeshsize, polydeg, nodemode, topts, cout_ticks);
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


    }


}


#endif

