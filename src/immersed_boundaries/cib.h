#ifndef NAIVEDG_CIB_H
#define NAIVEDG_CIB_H
#pragma once


#include "threed/case_launcher.h"


namespace naiveDG
{
    template<class GrandParentElementType>
    class CIB_element : public compressible_RANS::RANS_element<GrandParentElementType>
    {
    public:

        using base_type = compressible_RANS::RANS_element<GrandParentElementType>;
        using interface_type = typename base_type::interface_type;
        using typename base_type::thermo_type;
        using typename base_type::face_interface_type;
        using typename base_type::state_type;
        using typename base_type::output_state_type;
        using typename base_type::flux_type;
        using typename base_type::gradient_type;
        using typename base_type::Primitive_state_variables;
        using typename base_type::contraflux_star_type;
        using typename base_type::contrastate_star_type;

        static constexpr DG_method chosen_DG_method = base_type::chosen_DG_method;
        static constexpr gradient_method chosen_gradient_method = base_type::chosen_gradient_method;
        static constexpr splitform_method chosen_splitform_method = base_type::chosen_splitform_method;
        static constexpr bool nondimensional = base_type::nondimensional;


        static constexpr auto wall_nature = compressible_Navier_Stokes::wall_nature::adiabatic;
        static constexpr auto desired_wall_quantities = compressible_Navier_Stokes::desired_wall_quantities<wall_nature>(Vector3d::zeros());

        using marking_type = int;


        template<typename... BaseTypeArgs>
        CIB_element(scalar eta,
                    bool static_initialization_for_marked_nodes,
                    scalar radius,
                    BaseTypeArgs&&... args) : base_type(std::forward<BaseTypeArgs>(args)...),
            _eta{ eta },
            _static_initialization_for_marked_nodes{ static_initialization_for_marked_nodes },
            _marked(this->N * this->M * this->R, 0)
        {
            const auto in_or_on = [radius](const auto &xyz)
            {
                return xyz.x() * xyz.x() + xyz.z() * xyz.z() <= radius * radius;
            };

            // cylinder mesh
            traverse_nodes([this, in_or_on](auto ijk, auto...)
            {
                if (in_or_on(this->_coordinates[ijk])) {
                    _marked[ijk] = 1;
                }
            });

        }


        void initialize(scalar t) override
        {
            base_type::initialize(t);

            if (_static_initialization_for_marked_nodes) {
                traverse_marked_nodes([this](auto ijk, auto...)
                {
                    auto &q = this->_states[ijk];
                    q.rhou() = 0.;
                    q.rhov() = 0.;
                    q.rhow() = 0.;
                    q.E() = this->_thermo.internal_energy(q);

                });
            }

        }

        state_type source_term(std::size_t ijk, state_type source_ext,
                               const state_type &q, const gradient_type &g,
                               const Vector3d &node_coordinates, scalar t) const override
        {

            //
            // Calls the CIB source term.
            //


            // call the base type source_term function to get the compressible Navier-Stokes RHS
            source_ext = base_type::source_term(ijk, source_ext, q, g, node_coordinates, t);

            if (_marked[ijk] != 0) {
                source_ext.rhou() -= q.rhou() / _eta;
                source_ext.rhov() -= q.rhov() / _eta;
                source_ext.rhow() -= q.rhow() / _eta;
                source_ext.E() -= this->_thermo.kinetic_energy(q) / _eta;

            }

            return source_ext;

        }


    private:

        scalar _eta;
        bool _static_initialization_for_marked_nodes;
        std::vector<marking_type> _marked;

        template<typename Fun>
        void traverse_nodes(Fun fun)
        {
            for (auto k = 0u; k < this->R; ++k) {
                const auto kNM = k * this->N * this->M;
                for (auto j = 0u; j < this->M; ++j) {
                    const auto jN = j * this->N;
                    for (auto i = 0u; i < this->N; ++i) {
                        fun(i + jN + kNM, i, j, k);
                    }
                }
            }
        }


        template<typename Funm>
        void traverse_marked_nodes(Funm funm)
        {
            traverse_nodes([this, funm](auto ijk, auto&&... args)
            {
                if (_marked[ijk] != 0) {
                    funm(ijk, std::forward<decltype(args)>(args)...);
                }
            });
        }


    };


    template<typename ElementInterface>
    using Face_interface_T_CIB_RANSSA = Face_interface<ElementInterface, compressible_RANS::SA_state::contraflux_type>;

    template<typename ElementInterface>
    using Face_interface_T_CIB_NS = Face_interface<ElementInterface, compressible_Navier_Stokes::State::contraflux_type>;


    inline int testCIB(const std::string &params_filename)
    {
        constexpr auto nondimensional = true;

        const auto pf = Paramfile(params_filename);

        const auto testing_CIB = pf.get<scalar>("radius") > 0.; // this function can run CIB or bodyfitted cases

        const auto sopts = Case_launcher::read_solution_options(pf, "");
        const auto topts = Case_launcher::read_time_options(pf, "");
        const auto solveropt = Case_launcher::read_solver(pf, "solver");


        // the mesh can be cubic or come from a file
        const auto mesh_from_file = pf.contains("mesh_filename");
        std::string mesh_filename{};
        std::size_t num_elements_along_x{}, num_elements_along_y{}, num_elements_along_z{};
        std::array<scalar, 2> xlimits{}, ylimits{}, zlimits{};
        dimensions_specification dims_spec{};
        if (!mesh_from_file) {
            // cubic mesh
            std::tie(num_elements_along_x, num_elements_along_y, num_elements_along_z,
                xlimits, ylimits, zlimits, dims_spec) = Case_launcher::read_cubic_mesh_specification(pf, "");

        }
        else {
            // 2D mesh from file
            std::tie(mesh_filename, dims_spec) = Case_launcher::read_meshfile_specification(pf, "");

        }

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


        // DG method, gradient method, Riemann solver
        //constexpr auto chosen_DG_method = DG_method::splitform;
        //constexpr auto chosen_splitform_method = splitform_method::Pirozzoli;
        //using output_state_type_NS = compressible_Navier_Stokes::Pirozzoli_entropy_vector;

        constexpr auto chosen_DG_method = DG_method::standard;
        constexpr auto chosen_splitform_method = splitform_method::stdDG;
        using output_state_type_NS = compressible_Navier_Stokes::State;

        constexpr auto chosen_gradient_method = gradient_method::BR1;
        constexpr auto chosen_Riemann_formula = Riemann_formula::standard_Roe;


        // aoa (for the initial condition and the bc's)
        scalar aoa_deg = 0.;
        pf.try_get("aoa_deg", aoa_deg);


        // NS (also Euler if mu = 0, kappa = 0) or RANSSAneg simulation
        if (pf.get<std::string>("equations") == "NS") {
            // source term & frame kinematics
            const auto source = Zero_source<compressible_Navier_Stokes::State>{};
            const auto frame_kinematics = Frame_kinematics<nondimensional>();

            // initial condition
            const auto dir = Vector3d{ std::cos(deg2rad(aoa_deg)), 0., std::sin(deg2rad(aoa_deg)) };
            const auto u = freestream.velocity * dir.x();
            const auto v = freestream.velocity * dir.y();
            const auto w = freestream.velocity * dir.z();
            const auto q0 = Constant_initial_state<compressible_Navier_Stokes::State>(compressible_Navier_Stokes::State::from_primitives(freestream.density, u, v, w, freestream.pressure, *thermo_dimensional));


            // Riemann solver type
            using Riemann_solver_type = compressible_Navier_Stokes::Riemann_solver<chosen_Riemann_formula,
                chosen_gradient_method,
                chosen_splitform_method,
                nondimensional,
                thermo_type>;

            // IB wall type
            const auto slip_wall = std::isinf(freestream.Reynolds); // Euler


            // BC's
            bc_specification bc_spec;
            if (!mesh_from_file) {
                // cubic mesh
                bc_spec = bc_specification{ { "front", std::make_shared<periodic_bc_description>("back") },
                { "back", std::make_shared<periodic_bc_description>("front") },
                { "bottom", std::make_shared<outflow_bc_description>(refs) },
                { "right", std::make_shared<outflow_bc_description>(refs) },
                { "top", std::make_shared<outflow_bc_description>(refs) },
                { "left", std::make_shared<inflow_bc_description>(refs, freestream.Mach, aoa_deg) } };

            }
            else {
                // from file

                //// CIRCULAR
                //bc_spec = bc_specification{ { "front", std::make_shared<periodic_bc_description>("back") },
                //                            { "back", std::make_shared<periodic_bc_description>("front") },
                //                            { "farfield_inflow", std::make_shared<inflow_bc_description>(refs, freestream.Mach, aoa_deg) },
                //                            { "farfield_outflow", std::make_shared<outflow_bc_description>(refs) } };

                // RECTANGULAR
                bc_spec = bc_specification{ { "front", std::make_shared<periodic_bc_description>("back") },
                { "back", std::make_shared<periodic_bc_description>("front") },
                { "bottom", std::make_shared<outflow_bc_description>(refs) },
                { "right", std::make_shared<outflow_bc_description>(refs) },
                { "top", std::make_shared<outflow_bc_description>(refs) },
                { "left", std::make_shared<inflow_bc_description>(refs, freestream.Mach, aoa_deg) } };

                if (testing_CIB) {
                    bc_spec["wall"] = std::make_shared<dead_bc_description>(); // the holes in our mesh are ALWAYS inside the immersed solids
                }
                else if (slip_wall) {
                    bc_spec["wall"] = std::make_shared<Euler_wall_bc_description>();
                }
                else {
                    bc_spec["wall"] = std::make_shared<adiabatic_wall_bc_description>();
                }

            }


            if (testing_CIB) {
                // eta for CIB
                scalar eta = 1e-10;
                pf.try_get("eta", eta);


                // CIB: element type, mesh type, monitors, propagate
                using element_type = CIB_element<Element<Face_interface_T_CIB_NS,
                    compressible_Navier_Stokes::State,
                    output_state_type_NS,
                    chosen_DG_method,
                    chosen_gradient_method,
                    chosen_splitform_method,
                    nondimensional,
                    thermo_type>>;

                using mesh_type = Hexamesh<element_type, Riemann_solver_type>;
                register_all_monitors<mesh_type>();

                const auto create_cib_mesh = [&](const auto &IC, auto... args)
                {
                    Console_logger::get() << "naiveDG::testCIB: testing CIB mesh..." << std::endl;
                    return mesh_type(refs,
                        *thermo,
                        std::forward<decltype(args)>(args)...,
                        solveropt,
                        bc_spec,
                        spatial_spec.get(),
                        dims_spec,
                        IC,
                        source,
                        frame_kinematics,
                        num_opts,
                        jac_opts,
                        eta,
                        pf.get<bool>("static_initialization_for_marked_nodes"),
                        pf.get<scalar>("radius"));

                };

                if (mesh_from_file) {
                    auto mesh = pf.contains("initial_condition") ? create_cib_mesh(Case_launcher::read_mesh_restarter(pf), mesh_filename) : create_cib_mesh(q0, mesh_filename);
                    monitor_team<mesh_type> mteam;
                    Simulator::converge(mesh, mteam, topts, sopts);

                }
                else {
                    auto mesh = pf.contains("initial_condition") ? create_cib_mesh(Case_launcher::read_mesh_restarter(pf), num_elements_along_x, num_elements_along_y, num_elements_along_z,
                        xlimits, ylimits, zlimits) :
                        create_cib_mesh(q0, num_elements_along_x, num_elements_along_y, num_elements_along_z,
                            xlimits, ylimits, zlimits);
                    monitor_team<mesh_type> mteam;
                    Simulator::converge(mesh, mteam, topts, sopts);

                }

            }
            else {
                // bodyfitted
                using element_type = Element<Face_interface_T_CIB_NS,
                    compressible_Navier_Stokes::State,
                    output_state_type_NS,
                    chosen_DG_method,
                    chosen_gradient_method,
                    chosen_splitform_method,
                    nondimensional,
                    thermo_type>;

                using mesh_type = Hexamesh<element_type, Riemann_solver_type>;
                register_all_monitors<mesh_type>();

                const auto create_bf_mesh = [&](const auto &IC, auto... args)
                {
                    Console_logger::get() << "naiveDG::testCIB: testing BF mesh..." << std::endl;
                    return mesh_type(refs,
                        *thermo,
                        std::forward<decltype(args)>(args)...,
                        solveropt,
                        bc_spec,
                        spatial_spec.get(),
                        dims_spec,
                        IC,
                        source,
                        frame_kinematics,
                        num_opts,
                        jac_opts);

                };

                if (mesh_from_file) {
                    auto mesh = pf.contains("initial_condition") ? create_bf_mesh(Case_launcher::read_mesh_restarter(pf), mesh_filename) : create_bf_mesh(q0, mesh_filename);
                    const auto mteam = Case_launcher::read_monitor_team(mesh, pf);
                    Simulator::converge(mesh, mteam, topts, sopts);

                }
                else {
                    auto mesh = pf.contains("initial_condition") ? create_bf_mesh(Case_launcher::read_mesh_restarter(pf), num_elements_along_x, num_elements_along_y, num_elements_along_z,
                        xlimits, ylimits, zlimits) :
                        create_bf_mesh(q0, num_elements_along_x, num_elements_along_y, num_elements_along_z,
                            xlimits, ylimits, zlimits);
                    const auto mteam = Case_launcher::read_monitor_team(mesh, pf);
                    Simulator::converge(mesh, mteam, topts, sopts);

                }

            }

        }
        //else if (pf.get<std::string>("equations") == "RANSSAneg") {
        //
        //
        //}
        else {
            std::runtime_error excp("naiveDG::testCIB: unknown equations.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        return 0;

    }


}


#endif
