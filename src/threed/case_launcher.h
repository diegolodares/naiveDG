#ifndef _NAIVEDG_CASE_LAUNCHER_H_
#define _NAIVEDG_CASE_LAUNCHER_H_
#pragma once


#include "console_logger.h"
#include "threed/simulator.h"
#include "threed/meshes.h"
#include "threed/pmultigrid_mesh.h"
#include "rans_sa/sa_mesh.h"


//
// Defines the Case_launcher class, a helper to
// run a case described by an input paramfile.
//


namespace naiveDG
{
    class Case_launcher
    {
        //
        // Defines static member functions to read data and
        // run cases from an input paramfile.
        //

    public:

        using time_options = Simulator::time_options;
        using solution_options = Simulator::solution_options;


        // launches a case completely described by an input paramfile.
        // Returns the elapsed time measured by the Simulator
        static scalar launch(const Paramfile &pf) noexcept(false);


        // launches a case described by an input mesh and the time, solution
        // & monitor options from an input paramfile. Returns the elapsed time
        // measured by the Simulator
        template<class Mesh>
        static scalar launch(Mesh &m, const Paramfile &pf) noexcept(false);


        // reads solution options from the input paramfile
        static solution_options read_solution_options(const Paramfile &pf, const std::string &structname = "solution");

        // reads time options from the input paramfile
        static time_options read_time_options(const Paramfile &pf, const std::string &structname = "time") noexcept(false);

        // reads the solver from an input paramfile
        static solveropts read_solver(const Paramfile &pf, const std::string &solverfieldname = "time.solver");

        // reads meshfile options from an input paramfile. Returns [mesh_filename, mesh_dimensions_specification]
        static std::tuple<std::string, dimensions_specification> read_meshfile_specification(const Paramfile &pf,
                                                                                             const std::string &structname = "mesh") noexcept(false);

        // reads the description of a cubic mesh from an input paramfile. Returns
        // [num_points_along_x, num_points_along_y, num_points_along_z, xlimits, ylimits, zlimits, mesh_dimensions_specification]
        static std::tuple<std::size_t, std::size_t, std::size_t,
                          std::array<scalar, 2>, std::array<scalar, 2>, std::array<scalar, 2>,
                          dimensions_specification> read_cubic_mesh_specification(const Paramfile &pf,
                                                                                  const std::string &structname = "mesh") noexcept(false);

        // reads a spatial specification from an input paramfile
        static std::unique_ptr<const spatial_specification> read_spatial_specification(const Paramfile &pf, const std::string &structname = "spatial");

        // reads references (non-dimensionalization variables) from an input paramfile
        static References read_references(const Paramfile &pf, const std::string &structname = "references");

        // reads a Freestream object from an input paramfile
        static Freestream read_freestream(const Paramfile &pf, const References &refs, const std::string &structname = "freestream");

        // reads thermo from an input paramfile. Also returns a dimensional thermo (useful for initialization).
        // Returns std::shared_ptrs [thermo, thermo_dimensional].
        template<typename ThermoType>
        using ThermoTypeDimensional = typename ThermoType::template thermo_nature<false>;

        template<typename ThermoType>
        static std::tuple<std::shared_ptr<ThermoType>, std::shared_ptr<ThermoTypeDimensional<ThermoType>>>
            read_thermo(const Paramfile &pf,
                        const References &refs,
                        const Freestream *fs = nullptr,
                        const std::string &structname = "thermo");

        // reads a bc_specification from an input paramfile
        template<typename StateType>
        static bc_specification read_boundary_conditions(const Paramfile &pf,
                                                         const References &refs,
                                                         const Freestream *fs = nullptr,
                                                         scalar nu_tilde_factor_default = sa_inflow_bc_description::nu_tilde_factor_NASA,
                                                         const std::string &structname = "boundary_conditions");

        // reads an initial condition funtion from an input paramfile
        template<typename StateType, typename ThermoType_dimensional>
        static std::unique_ptr<Initialization_callable<StateType>>
            read_initial_condition(const Paramfile &pf, const References &refs,
                                   const ThermoType_dimensional &thermo_dimensional,
                                   const Freestream *fs = nullptr,
                                   scalar nu_tilde_factor_default = sa_inflow_bc_description::nu_tilde_factor_NASA,
                                   const std::string &structname = "initial_condition");

        // reads a mesh restarter from an input paramfile
        static Mesh_restarter read_mesh_restarter(const Paramfile &pf,
                                                  const std::string &structname = "initial_condition");

        // reads constant source term and a Frame_kinematics object from an input paramfile.
        // Returns [source_fcn, frame_kinematics].
        template<typename StateType, bool nondimensional>
        static std::tuple<std::unique_ptr<Initialization_callable<StateType>>, Frame_kinematics<nondimensional>>
            read_constant_source_term_and_frame_kinematics(const Paramfile &pf,
                                                           const References &refs,
                                                           const Freestream *fs = nullptr,
                                                           const std::string &structname = "source") noexcept(false);

        // reads numerical options from the input paramfile
        static numerical_options read_numerical_options(const Paramfile &pf, const std::string &structname = "numerical");

        // reads a monitor team (a container of Mesh_monitors) from the input paramfile
        template<typename Mesh>
        static monitor_team<Mesh> read_monitor_team(const Mesh &mesh, const Paramfile &pf, const std::string &structname = "monitors") noexcept(false);

        // reads jacobian options from an input paramfile
        static jacobian_options read_jacobian_options(const Paramfile &pf, const std::string &structname = "numerical.jacobian");

        // reads p-multigrid options from an input paramfile
        static pmultigrid_options read_pmultigrid_options(const Paramfile &pf, const std::string &structname = "spatial.pmultigrid");

        // reads Spallart-Allmaras' model constants from an input paramfile (only used in RANS-SA)
        template<bool uses_SA_negative_extension, bool implements_ft2_term = false>
        static auto read_SA_model(const Paramfile &pf, const std::string &structname = "SA_model")
            -> compressible_RANS::SA_model<uses_SA_negative_extension, implements_ft2_term>;


    private:

        template<typename StateType = compressible_Navier_Stokes::State,
                 bool nondimensional = true,
                 DG_method chosen_DG_method = DG_method::standard,
                 gradient_method chosen_gradient_method = gradient_method::BR1,
                 splitform_method chosen_splitform_method = splitform_method::Pirozzoli,
                 Riemann_formula chosen_Riemann_formula = Riemann_formula::standard_Roe,
                 typename ThermoType = Ideal_gas_thermo<Constant_viscosity_law, nondimensional>,
                 bool uses_SA_IMEX_method = false,
                 bool uses_SA_negative_extension = false,
                 bool uses_p_multigrid = false>
        static auto read_mesh(const Paramfile &pf) noexcept(false);


        //
        // Finalize the compressible Navier-Stokes mesh creation
        //

        template<typename Whatever>
        using Face_interface_NS = Face_interface<Whatever, typename compressible_Navier_Stokes::State::contraflux_type>;

        template<DG_method DG, splitform_method SM, typename = void>
        struct adequate_output_state_for_NS
        {
            // as a general rule, we use the standard state as output_state_type
            using type = compressible_Navier_Stokes::State;
        };

        template<DG_method DG, splitform_method SM>
        struct adequate_output_state_for_NS<DG, SM,
                                            std::void_t<std::enable_if_t<DG == DG_method::splitform &&
                                            SM == splitform_method::Pirozzoli>>>
        {
            // for the splitform Pirozzoli method, we use the Pirozzoli_entropy_vector state as output_state_type
            using type = compressible_Navier_Stokes::Pirozzoli_entropy_vector;
        };

        template<DG_method DG, splitform_method SM>
        struct adequate_output_state_for_NS<DG, SM,
                                            std::void_t<std::enable_if_t<DG == DG_method::splitform &&
                                            SM == splitform_method::Chandrasekar>>>
        {
            // for the splitform Chandrasekar method, we use the Chandrasekar_entropy_vector state as output_state_type
            using type = compressible_Navier_Stokes::Chandrasekar_entropy_vector;
        };

        template<typename StateType,
                 bool nondimensional,
                 DG_method chosen_DG_method,
                 gradient_method chosen_gradient_method,
                 splitform_method chosen_splitform_method,
                 Riemann_formula chosen_Riemann_formula,
                 typename ThermoType,
                 bool,
                 bool,
                 bool uses_p_multigrid,
                 typename... Args,
                 typename std::enable_if_t<std::is_same<StateType, typename compressible_Navier_Stokes::State>::value>* = nullptr>
        static auto finalize_mesh(const Paramfile &pf, Args&&... args);


        //
        // Finalize the compressible RANS-Spalart-Allmaras mesh creation
        //

        template<typename Whatever>
        using Face_interface_RANSSA = Face_interface<Whatever, typename compressible_RANS::SA_state::contraflux_type>;

        template<DG_method DG, splitform_method SM, typename = void>
        struct adequate_output_state_for_SA
        {
            // as a general rule, we use the standard state as output_state_type
            using type = compressible_RANS::SA_state;
        };

        template<DG_method DG, splitform_method SM>
        struct adequate_output_state_for_SA<DG, SM,
                                            std::void_t<std::enable_if_t<DG == DG_method::splitform &&
                                                                         SM == splitform_method::Pirozzoli>>>
        {
            // for the splitform Pirozzoli method, we use the SA_Pirozzoli_entropy_vector state as output_state_type
            using type = compressible_RANS::SA_Pirozzoli_entropy_vector;
        };

        template<DG_method DG, splitform_method SM>
        struct adequate_output_state_for_SA<DG, SM,
                                            std::void_t<std::enable_if_t<DG == DG_method::splitform &&
                                                                         SM == splitform_method::Chandrasekar>>>
        {
            // for the splitform Chandrasekar method, we use the SA_Chandrasekar_entropy_vector state as output_state_type
            using type = compressible_RANS::SA_Chandrasekar_entropy_vector;
        };

        template<typename StateType,
                 bool nondimensional,
                 DG_method chosen_DG_method,
                 gradient_method chosen_gradient_method,
                 splitform_method chosen_splitform_method,
                 Riemann_formula chosen_Riemann_formula,
                 typename ThermoType,
                 bool uses_SA_IMEX_method,
                 bool uses_SA_negative_extension,
                 bool uses_p_multigrid,
                 typename... Args,
                 typename std::enable_if_t<std::is_same<StateType, typename compressible_RANS::SA_state>::value>* = nullptr>
        static auto finalize_mesh(const Paramfile &pf, Args&&... args);


        //
        // At last, return the mesh, after maybe reading some final parameter...
        //

        template<typename Mesh,
                 bool uses_p_multigrid,
                 typename... Args,
                 typename std::enable_if_t<!uses_p_multigrid>* = nullptr>
        static auto final_mesh(const Paramfile &pf, Args&&... args);

        template<typename Mesh,
                 bool uses_p_multigrid,
                 typename... Args,
                 typename std::enable_if_t<uses_p_multigrid>* = nullptr>
        static auto final_mesh(const Paramfile &pf, Args&&... args);


        //
        // Reading helpers
        //

        template<typename VL,
                 typename std::enable_if_t<std::is_same<VL, Constant_viscosity_law>::value>* = nullptr>
        static Constant_viscosity_law read_viscosity_law(const Paramfile &pf,
                                                         const std::string &structname = "thermo.viscosity_law");

        template<typename VL,
                 typename std::enable_if_t<std::is_same<VL, Sutherland_viscosity_law>::value>* = nullptr>
        static Sutherland_viscosity_law read_viscosity_law(const Paramfile &pf,
                                                           const std::string &structname = "thermo.viscosity_law");

        template<typename StateType,
                 typename std::enable_if_t<std::is_same<StateType, compressible_Navier_Stokes::State>::value>* = nullptr>
        static std::shared_ptr<bc_description> read_bc_description(const std::string &bc_type, const std::string &bc_name_in_file,
                                                                   const Paramfile &pf, const References &refs,
                                                                   const Freestream *fs,
                                                                   scalar) noexcept(false);

        template<typename StateType,
                 typename std::enable_if_t<std::is_same<StateType, compressible_RANS::SA_state>::value>* = nullptr>
        static std::shared_ptr<bc_description> read_bc_description(const std::string &bc_type, const std::string &bc_name_in_file,
                                                                   const Paramfile &pf, const References &refs,
                                                                   const Freestream *fs,
                                                                   scalar nu_tilde_factor_default) noexcept(false);

        template<typename StateType, typename ThermoType_dimensional,
                 typename std::enable_if_t<std::is_same<StateType, compressible_Navier_Stokes::State>::value>* = nullptr>
        static std::unique_ptr<Initialization_callable<compressible_Navier_Stokes::State>>
            read_initial_condition_impl(const std::string &initial_condition_type_name,
                                        const Paramfile &pf, const References &refs,
                                        const ThermoType_dimensional &thermo_dimensional,
                                        const Freestream *fs,
                                        scalar nu_tilde_factor_default,
                                        const std::string &structname = "initial_condition") noexcept(false);

        template<typename StateType, typename ThermoType_dimensional,
                 typename std::enable_if_t<std::is_same<StateType, compressible_RANS::SA_state>::value>* = nullptr>
        static std::unique_ptr<Initialization_callable<typename compressible_RANS::SA_state>>
            read_initial_condition_impl(const std::string &initial_condition_type_name,
                                        const Paramfile &pf, const References &refs,
                                        const ThermoType_dimensional &thermo_dimensional,
                                        const Freestream *fs,
                                        scalar nu_tilde_factor_default,
                                        const std::string &structname = "initial_condition") noexcept(false);


        static std::tuple<Mesh_preprocessor, dimensions_specification> create_mesh_preprocessor(const Paramfile &pf,
                                                                                                solveropts solver_opt,
                                                                                                const bc_specification &bc_spec,
                                                                                                const spatial_specification &spatial_spec,
                                                                                                gradient_method chosen_gradient_method,
                                                                                                scalar scale,
                                                                                                const std::string &structname = "mesh") noexcept(false);


    };


    //
    // Case_launcher impl
    //

    template<class Mesh>
    inline scalar Case_launcher::launch(Mesh &mesh, const Paramfile &pf) noexcept(false)
    {
        //
        // Launches the input mesh, with the time, solution & monitor options
        // described in the paramfile. Returns the elapsed time measured by the
        // simulator.
        //

        if (pf.empty()) {
            std::runtime_error excp("naiveDG::Case_launcher::launch: the input paramfile is empty. Check the file name.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        const auto topts = read_time_options(pf);
        const bool propagate = std::isfinite(topts.sample_time);
        const bool converge = std::isfinite(topts.residual_threshold) || std::isfinite(topts.stop_time) || (topts.stop_tick != std::numeric_limits<std::size_t>::max());

        auto monitor_team = read_monitor_team(mesh, pf);

        if (converge && !propagate) {
            return Simulator::converge(mesh, monitor_team, topts, read_solution_options(pf));

        }
        else if (propagate && !converge) {
            return Simulator::propagate(mesh, monitor_team, topts, read_solution_options(pf));

        }
        else {
            std::runtime_error excp("naiveDG::Case_launcher::launch: time options are ambiguous, check the input file.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

    }


    template<typename StateType,
             bool nondimensional,
             DG_method chosen_DG_method,
             gradient_method chosen_gradient_method,
             splitform_method chosen_splitform_method,
             Riemann_formula chosen_Riemann_formula,
             typename ThermoType,
             bool uses_SA_IMEX_method,
             bool uses_SA_negative_extension,
             bool uses_p_multigrid>
    inline auto Case_launcher::read_mesh(const Paramfile &pf) noexcept(false)
    {
        //
        // Reads a mesh from an input paramfile, and returns it. Note that all paramfile
        // fields that represent template parameters will be ignored!
        // Use Case_launcher::launch(pf) if you want the paramfile to describe the case 100%.
        //


        // a list of all variables defined in the paramfile
        const auto &filevars = pf.fieldnames();


        // time solver
        const auto solver_opt = read_solver(pf);


        // spatial options (can be specified for the 3 coordinates at the same type, or separately)
        const auto spatial_spec = read_spatial_specification(pf);


        // reference (non-dimensionalization) values
        const auto refs = read_references(pf);


        // freestream values (if defined, they will determine the thermo's viscosity & thermal conductivity)
        const auto freestream_is_defined = std::find(filevars.cbegin(), filevars.cend(), "freestream") != filevars.cend();
        const auto fs = freestream_is_defined ? std::make_unique<const Freestream>(read_freestream(pf, refs)) : std::unique_ptr<const Freestream>{ nullptr };


        // thermo, and we also need a DIMENSIONAL thermo for initialization
#ifdef _MSC_VER
        std::shared_ptr<ThermoType> thermo;
        std::shared_ptr<ThermoTypeDimensional<ThermoType>> thermo_dimensional;
        std::tie(thermo, thermo_dimensional)
#else
        const auto [thermo, thermo_dimensional]
#endif
            = read_thermo<ThermoType>(pf, refs, fs.get());


        // numerical options
        const auto num_opts = read_numerical_options(pf);


        // boundary conditions
        const auto bcs_are_defined = std::find(filevars.cbegin(), filevars.cend(), "boundary_conditions") != filevars.cend();
        if (!bcs_are_defined) {
            std::runtime_error excp("naiveDG::Case_launcher::read_mesh: the input file does not define boundary conditions.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        auto nu_tilde_factor_default = sa_inflow_bc_description::nu_tilde_factor_NASA;  // we'll define a default nu_tilde_factor in the "freestream"
        pf.try_get("freestream.nu_tilde_factor", nu_tilde_factor_default);              // struct of the paramfile, in case the boundary conditions
                                                                                        // don't define a particular value. We'll also use it for the
                                                                                        // initial condition (also in case it does not define a specific
                                                                                        // one)

        const auto bc_spec = read_boundary_conditions<StateType>(pf, refs, fs.get(), nu_tilde_factor_default);


        // constant source terms
#ifdef _MSC_VER
        std::unique_ptr<Initialization_callable<StateType>> source_fcn;
        Frame_kinematics<nondimensional> frame_kinematics;
        std::tie(source_fcn, frame_kinematics)
#else
        const auto [source_fcn, frame_kinematics]
#endif
            = read_constant_source_term_and_frame_kinematics<StateType, nondimensional>(pf, refs, fs.get());


        // jacobian options (we always try to read them, but they'll only act if we choose an implicit solver)
        const auto jac_opts = read_jacobian_options(pf);


        // I now prefer to do the mesh preprocessing here (better for p-multigrid, so that we only have to do it once)
        auto cout = false;
        pf.try_get("solution.cout", cout);
        Console_logger::get().turn_off(!cout);

#ifdef _MSC_VER
        Mesh_preprocessor mpp;
        dimensions_specification dims_spec;
        std::tie(mpp, dims_spec)
#else
        const auto[mpp, dims_spec]
#endif
            = create_mesh_preprocessor(pf,
                                       solver_opt,
                                       bc_spec,
                                       *spatial_spec,
                                       chosen_gradient_method,
                                       ternary_constexpr<nondimensional>(refs.L, 1.)); // the scale of the mesh is the reference length (in the non-dimensional case)


        // our final call, we'll make it once we've read the initial condition
#define _finalize_mesh_(INITIAL_CONDITION) return finalize_mesh<StateType, \
                                                                nondimensional, \
                                                                chosen_DG_method, \
                                                                chosen_gradient_method, \
                                                                chosen_splitform_method, \
                                                                chosen_Riemann_formula, \
                                                                ThermoType, \
                                                                uses_SA_IMEX_method, \
                                                                uses_SA_negative_extension, \
                                                                uses_p_multigrid>(pf, \
                                                                                  refs, \
                                                                                  *thermo, \
                                                                                  mpp, \
                                                                                  solver_opt, \
                                                                                  bc_spec, \
                                                                                  spatial_spec.get(), \
                                                                                  dims_spec, \
                                                                                  INITIAL_CONDITION, \
                                                                                  *source_fcn, \
                                                                                  frame_kinematics, \
                                                                                  num_opts, \
                                                                                  jac_opts);


        // initial condition: can come from a restart (a previous solution saved to a mesh binary file and a states binary file)
        // or an Initialization_callable (a field(x, y, z), like the constant source terms). We can also combine them.
        const auto ic_is_defined = std::find(filevars.cbegin(), filevars.cend(), "initial_condition") != filevars.cend();
        if (!ic_is_defined) {
            std::runtime_error excp("naiveDG::Case_launcher::read_mesh: the input file does not define an initial condition.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        const std::string initial_condition_type_name = pf.get<std::string>("initial_condition.type");

        const std::regex reg("restart (\\w+)|(\\w+)"); // e.g, our initial condition could be "freestream", "restart" or "restart freestream".
                                                       // In the first case, we'll have a pure freestream condition. In the second case, we'll restart from a
                                                       // previous solution. In the third case, we'll restart from a previous solution and then apply a freestream
                                                       // condition to the states that the previous solution did not have (this could be used to initialize a
                                                       // RANS case from a NS solution, for example).

        std::smatch m;
        const auto match = std::regex_search(initial_condition_type_name, m, reg);

        const auto only_restart = match && m[2].matched && initial_condition_type_name == "restart";
        const auto only_ic = match && m[2].matched && initial_condition_type_name != "restart";
        const auto both = match && m[1].matched;

        if (only_restart) {
            const auto mr = read_mesh_restarter(pf);

            _finalize_mesh_(mr);

        }
        else if (only_ic) {
            const auto q0 = read_initial_condition_impl<StateType>(initial_condition_type_name, pf, refs, *thermo_dimensional, fs.get(), nu_tilde_factor_default);

            _finalize_mesh_(*q0);

        }
        else if (both) {
            const auto mr = read_mesh_restarter(pf);

            const auto ic_name = m[1].str();
            const auto q0 = read_initial_condition_impl<StateType>(ic_name, pf, refs, *thermo_dimensional, fs.get(), nu_tilde_factor_default);

            const auto ic_spec = std::tuple<const Mesh_restarter &, const Initialization_callable<StateType> &>(mr, *q0);

            _finalize_mesh_(ic_spec);

        }
        else {
            std::runtime_error excp("naiveDG::Case_launcher::read_mesh: invalid initial condition specification.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


        // macro cleanup
#undef _finalize_mesh_

    }

    template<typename StateType,
             bool nondimensional,
             DG_method chosen_DG_method,
             gradient_method chosen_gradient_method,
             splitform_method chosen_splitform_method,
             Riemann_formula chosen_Riemann_formula,
             typename ThermoType,
             bool,
             bool,
             bool uses_p_multigrid,
             typename... Args,
             typename std::enable_if_t<std::is_same<StateType, typename compressible_Navier_Stokes::State>::value>*>
    inline auto Case_launcher::finalize_mesh(const Paramfile &pf, Args&&... args)
    {
        //
        // finalize_mesh for the compressible Navier-Stokes system
        //

        using namespace compressible_Navier_Stokes;


        // define Riemann solver type
        using Riemann_solver_type = Riemann_solver<chosen_Riemann_formula,
                                                   chosen_gradient_method,
                                                   chosen_splitform_method,
                                                   nondimensional,
                                                   ThermoType>;

        // define our element type
        using element_type = Element<Face_interface_NS,
                                     State,
                                     typename adequate_output_state_for_NS<chosen_DG_method, chosen_splitform_method>::type,
                                     chosen_DG_method,
                                     chosen_gradient_method,
                                     chosen_splitform_method,
                                     nondimensional,
                                     ThermoType>;

        // define our mesh type
        using mesh_type = Hexamesh<element_type,
                                   Riemann_solver_type>;

        return final_mesh<mesh_type, uses_p_multigrid>(pf, std::forward<Args>(args)...);

    }

    template<typename StateType,
             bool nondimensional,
             DG_method chosen_DG_method,
             gradient_method chosen_gradient_method,
             splitform_method chosen_splitform_method,
             Riemann_formula chosen_Riemann_formula,
             typename ThermoType,
             bool uses_SA_IMEX_method,
             bool uses_SA_negative_extension,
             bool uses_p_multigrid,
             typename... Args,
             typename std::enable_if_t<std::is_same<StateType, typename compressible_RANS::SA_state>::value>*>
    inline auto Case_launcher::finalize_mesh(const Paramfile &pf, Args&&... args)
    {
        //
        // finalize_mesh for the compressible RANS-SA system
        //

        using namespace compressible_RANS;


        // create the SA model, reading it from the input paramfile (if existent)
        const auto sa_model = read_SA_model<uses_SA_negative_extension>(pf);

        // define our Riemann solver type
        using Riemann_solver_type = SA_Riemann_solver<chosen_Riemann_formula,
                                                      chosen_gradient_method,
                                                      chosen_splitform_method,
                                                      nondimensional, ThermoType>;

        // define our element type
        using element_type = SA_element<Element<Face_interface_RANSSA,
                                                SA_state,
                                                typename adequate_output_state_for_SA<chosen_DG_method, chosen_splitform_method>::type,
                                                chosen_DG_method,
                                                chosen_gradient_method,
                                                chosen_splitform_method,
                                                nondimensional,
                                                ThermoType>,
                                        uses_SA_negative_extension,
                                        uses_SA_IMEX_method>;

        // define our mesh type
        using mesh_type = SA_mesh<Hexamesh<element_type,
                                           Riemann_solver_type>>;

        return final_mesh<mesh_type, uses_p_multigrid>(pf, sa_model, std::forward<Args>(args)...);

    }

    template<typename Mesh,
             bool uses_p_multigrid,
             typename... Args,
             typename std::enable_if_t<!uses_p_multigrid>*>
    inline auto Case_launcher::final_mesh(const Paramfile &pf, Args&&... args)
    {
        //
        // Returns the final non-p-multigrid mesh.
        //

        (void)pf;
        return Mesh(std::forward<Args>(args)...);
    }

    template<typename Mesh,
             bool uses_p_multigrid,
             typename... Args,
             typename std::enable_if_t<uses_p_multigrid>*>
    inline auto Case_launcher::final_mesh(const Paramfile &pf, Args&&... args)
    {
        //
        // Returns the final p-multigrid mesh.
        //

        // the Pmultigrid_mesh has an additional input parameter, a struct with parameters
        // that define the p-multigrid scheme
        const auto pmg_opts = read_pmultigrid_options(pf);

        return Pmultigrid_mesh<Mesh>(pmg_opts,
                                     std::forward<Args>(args)...);
    }


    inline auto Case_launcher::read_time_options(const Paramfile &pf, const std::string &structname) noexcept(false) -> time_options
    {
        //
        // Reads the time options from the input paramfile.
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        auto topts = Simulator::time_options{};

        pf.try_get(structname_dot + "start_time", topts.start_time);

        pf.try_get(structname_dot + "stop_time", topts.stop_time);
        pf.try_get(structname_dot + "stop_tick", topts.stop_tick);

        // we have 2 options: either the file defines a sample time or at least one cfl
        const auto fieldnames = !structname.empty() ? pf.fieldnames(structname) : pf.fieldnames();

        const auto defines_sample_time = std::find(fieldnames.cbegin(), fieldnames.cend(), "sample_time") != fieldnames.cend();

        const auto unique_cfl = std::find(fieldnames.cbegin(), fieldnames.cend(), "cfl") != fieldnames.cend();
        const auto defines_cfl = unique_cfl ||
                                 (std::find(fieldnames.cbegin(), fieldnames.cend(), "cfl_advection") != fieldnames.cend() ||
                                  std::find(fieldnames.cbegin(), fieldnames.cend(), "cfl_diffusion") != fieldnames.cend());

        if (defines_sample_time && !defines_cfl) {
            topts.residual_threshold = nan;
            topts.cfl_advection = nan;
            topts.cfl_diffusion = nan;

            pf.try_get(structname_dot + "sample_time", topts.sample_time);

        }
        else if (defines_cfl && !defines_sample_time) {
            topts.sample_time = nan;

            pf.try_get(structname_dot + "residual_threshold", topts.residual_threshold);

            const auto read_cfl = [&](const std::string &cfl_name) -> CFL_number
            {
                std::vector<scalar> cfl_props;
                pf.try_get(cfl_name, cfl_props);

                switch (cfl_props.size()) {
                case 1u:
                    // constant cfl
                    return CFL_number(cfl_props[0]);

                case 2u:
                    // [cfl_init, cfl_max], with SER exponent = default, max_multiplication_rate = inf, cfl_min = 0
                    return CFL_number(cfl_props[0], cfl_props[1]);

                case 3u:
                    // [cfl_init, cfl_max, SER_exponent], with max_multiplication_rate = inf, cfl_min = 0
                    return CFL_number(cfl_props[0], cfl_props[1], cfl_props[2]);

                case 4u:
                    // [cfl_init, cfl_max, SER_exponent, max_multiplication_rate], with cfl_min = 0
                    return CFL_number(cfl_props[0], cfl_props[1], cfl_props[2], cfl_props[3]);

                case 5u:
                    // [cfl_init, cfl_max, SER_exponent, max_multiplication_rate, cfl_min]
                    return CFL_number(cfl_props[0], cfl_props[1], cfl_props[2], cfl_props[3], cfl_props[4]);

                default:
                    std::runtime_error excp("naiveDG::Case_launcher::read_time_options: incorrect CFL definition, check input file.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

            };

            if (unique_cfl) {
                topts.cfl_advection = read_cfl(structname_dot + "cfl");
                topts.cfl_diffusion = topts.cfl_advection;
            }
            else {
                topts.cfl_advection = read_cfl(structname_dot + "cfl_diffusion");
                topts.cfl_diffusion = read_cfl(structname_dot + "cfl_diffusion");
            }

        }
        else {
            std::runtime_error excp("naiveDG::Case_launcher::read_time_options: the input file cannot define a sample time and a CFL number at the same time.");
            std::cerr << excp.what() << std::endl;
            throw excp;

        }


        return topts;

    }


    inline solveropts Case_launcher::read_solver(const Paramfile &pf, const std::string &solverfieldname)
    {
        //
        // Reads the time solver from the input paramfile
        //

        std::string solver = "LSERK4";
        pf.try_get(solverfieldname, solver);

        return str2solveropts(solver);

    }


    inline auto Case_launcher::read_solution_options(const Paramfile &pf, const std::string &structname) -> solution_options
    {
        //
        // Reads the solution options from the input paramfile.
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        auto sopts = Simulator::solution_options{};

        sopts.input_filename = pf.filename();

        auto prefix_str = sopts.prefix_str();
        pf.try_get(structname_dot + "prefix", prefix_str);
        sopts.prefix = std_filesystem::path(prefix_str);

        pf.try_get(structname_dot + "title", sopts.title);

        pf.try_get(structname_dot + "cout", sopts.cout);
        pf.try_get(structname_dot + "cout_ticks", sopts.cout_ticks);

        pf.try_get(structname_dot + "save_mesh", sopts.save_mesh);
        pf.try_get(structname_dot + "save_states", sopts.save_states);
        pf.try_get(structname_dot + "save_initial_states", sopts.save_initial_states);
        pf.try_get(structname_dot + "save_gradients", sopts.save_gradients);
        pf.try_get(structname_dot + "save_initial_gradients", sopts.save_initial_gradients);
        pf.try_get(structname_dot + "save_statedots", sopts.save_statedots);
        pf.try_get(structname_dot + "save_initial_statedots", sopts.save_initial_statedots);
        pf.try_get(structname_dot + "exact_statedots", sopts.exact_statedots);

        pf.try_get(structname_dot + "create_tec", sopts.create_tec);
        if (sopts.create_tec) {
            sopts.save_mesh = true;
        }

        std::string tec_fmt_str;
        pf.try_get(structname_dot + "tec_format", tec_fmt_str);
        if (!tec_fmt_str.empty()) {
            sopts.tec_fmt = str2Tec_format(tec_fmt_str);
        }


        // the write_ticks can be the same for both monitors and solution (defining a "write_ticks"
        // variable) or different (specifying "solution_write_ticks" and "monitors_write_ticks")
        const auto fieldnames = !structname.empty() ? pf.fieldnames(structname) : pf.fieldnames();
        if (std::find(fieldnames.cbegin(), fieldnames.cend(), "write_ticks") != fieldnames.cend()) {
            pf.try_get(structname_dot + "write_ticks", sopts.solution_write_ticks);
            sopts.monitors_write_ticks = sopts.solution_write_ticks;

        }
        else {
            pf.try_get(structname_dot + "solution_write_ticks", sopts.solution_write_ticks);
            pf.try_get(structname_dot + "monitors_write_ticks", sopts.monitors_write_ticks);

        }


        return sopts;

    }


    inline std::tuple<std::string, dimensions_specification> Case_launcher::read_meshfile_specification(const Paramfile &pf,
                                                                                                        const std::string &structname) noexcept(false)
    {
        //
        // Reads meshfile options from an input paramfile. Returns [mesh_filename, mesh_dimensions_specification]
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};
        const auto fieldnames = !structname.empty() ? pf.fieldnames(structname) : pf.fieldnames();


        // mesh file specification
        std::string mesh_filename = "";
        const auto mesh_filename_stdspec = std::find(fieldnames.cbegin(), fieldnames.cend(), "filename") != fieldnames.cend();
        const auto mesh_filename_altspec = std::find(fieldnames.cbegin(), fieldnames.cend(), "mesh_filename") != fieldnames.cend();

        if (mesh_filename_stdspec && !mesh_filename_altspec) {
            pf.try_get(structname_dot + "filename", mesh_filename);

        }
        else if (!mesh_filename_stdspec && mesh_filename_altspec) {
            pf.try_get(structname_dot + "mesh_filename", mesh_filename);

        }
        else {
            std::runtime_error excp("naiveDG::Case_launcher::read_meshfile_specification: invalid mesh filename specification."
                                    " It should be uniquely specified as a string with either the \"filename\" or \"mesh_filename\" keywords.");
            std::cerr << excp.what() << std::endl;
            throw excp;

        }


        // dimensions specification. Options to specify the dimensions of the mesh:
        //  * (nothing) -> specifies a 3d mesh.
        //  * mesh2d = true and dir2d = "x", "y", or "z" -> specifies a 2d mesh, "dir2d" is the dimension that is NOT ACTIVE.
        //  * mesh1d = true and dir = "x", "y", or "z" -> specifies a 1d mesh, "dir" is the ACTIVE dimension.
        //  * dirs = "xyz" ("zyx", "yxz", etc), "xy" ("yx"), "xz" ("zx"), "yz" ("zy"), "x", "y", or "z" -> specifies the ACTIVE dimensions.
        const auto mesh2d_specified = std::find(fieldnames.cbegin(), fieldnames.cend(), "mesh2d") != fieldnames.cend();
        const auto mesh1d_specified = std::find(fieldnames.cbegin(), fieldnames.cend(), "mesh1d") != fieldnames.cend();
        const auto dirs_specified = std::find(fieldnames.cbegin(), fieldnames.cend(), "dirs") != fieldnames.cend();

        if (mesh2d_specified && !mesh1d_specified && !dirs_specified) {
            // the user specifies a 2d mesh
            bool mesh2d = pf.get<bool>(structname_dot + "mesh2d");

            char dir2d = '-';
            pf.try_get(structname_dot + "dir2d", dir2d);

            if (mesh2d && dir2d == '-') {
                std::runtime_error excp("naiveDG::Case_launcher::read_meshfile_specification: invalid 2d mesh specification. "
                                        "If \"mesh2d\" is true, \"dir2d\" (the inactive dimension) must be specified.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            std::string dims_str = "xyz";
            if (mesh2d) {
                if (dir2d == 'x') { dims_str = "yz"; }
                else if (dir2d == 'y') { dims_str = "xz"; }
                else if (dir2d == 'z') { dims_str = "xy"; }
                else {
                    std::runtime_error excp("naiveDG::Case_launcher::read_meshfile_specification: invalid 2d mesh specification. "
                                            "\"mesh2d\" is true and \"dir2d\" (the inactive dimension) is not equal to \"x\", \"y\" or \"z\".");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

            }

            return std::make_tuple(mesh_filename, dimensions_specification{ dims_str });

        }
        else if (mesh1d_specified && !mesh2d_specified && !dirs_specified) {
            // the user specifies a 1d mesh
            bool mesh1d = pf.get<bool>(structname_dot + "mesh1d");

            std::string dir = "-";
            pf.try_get(structname_dot + "dir", dir);

            if (mesh1d && dir == "-") {
                std::runtime_error excp("naiveDG::Case_launcher::read_meshfile_specification: invalid 1d mesh specification. "
                                        "If \"mesh1d\" is true, \"dir\" (the active dimension) must be specified.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            if (mesh1d && dir != "x" && dir != "y" && dir != "z") {
                std::runtime_error excp("naiveDG::Case_launcher::read_meshfile_specification: invalid 1d mesh specification. "
                                        "\"mesh1d\" is true and \"dir\" (the active dimension) is not equal to \"x\", \"y\" or \"z\".");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            return std::make_tuple(mesh_filename, dimensions_specification{ mesh1d ? dir : "xyz" });

        }
        else if (!mesh1d_specified && !mesh2d_specified) {
            // user specifies dirs or nothing
            std::string dirs = "xyz";
            pf.try_get(structname_dot + "dirs", dirs);

            return std::make_tuple(mesh_filename, dimensions_specification{ dirs });

        }
        else {
            std::runtime_error excp("naiveDG::Case_launcher::read_meshfile_specification: invalid mesh specification. ");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


    }

    inline std::tuple<std::size_t, std::size_t, std::size_t,
                      std::array<scalar, 2>, std::array<scalar, 2>, std::array<scalar, 2>,
                      dimensions_specification> Case_launcher::read_cubic_mesh_specification(const Paramfile &pf,
                                                                                             const std::string &structname) noexcept(false)
    {
        //
        // Reads the description of a cubic mesh from an input paramfile. Returns
        // [num_points_along_x, num_points_along_y, num_points_along_z, xlimits, ylimits, zlimits, mesh_dimensions_specification]
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};


        std::size_t num_elements_along_x = 1u;
        pf.try_get(structname_dot + "num_elements_along_x", num_elements_along_x);

        std::size_t num_elements_along_y = 1u;
        pf.try_get(structname_dot + "num_elements_along_y", num_elements_along_y);
 
        std::size_t num_elements_along_z = 1u;
        pf.try_get(structname_dot + "num_elements_along_z", num_elements_along_z);

        std::array<scalar, 2> xlimits{ -1., 1. };
        pf.try_get(structname_dot + "xlimits", xlimits);

        std::array<scalar, 2> ylimits{ -1., 1. };
        pf.try_get(structname_dot + "ylimits", ylimits);

        std::array<scalar, 2> zlimits{ -1., 1. };
        pf.try_get(structname_dot + "zlimits", zlimits);


        // dimensions specification. Use the special value 0 for num_elements_along_x/y/z to specify an
        // inactive dimension. After parsing the dimensions, we will change it to 1 so that the
        // mesh makes sense (since having less than one element along any dimension is impossible).
        dimensions_specification dims_spec = std::string{ num_elements_along_x != 0u ? "x" : "" } +
                                             std::string{ num_elements_along_y != 0u ? "y" : "" } +
                                             std::string{ num_elements_along_z != 0u ? "z" : "" };

        num_elements_along_x = std::max(num_elements_along_x, std::size_t{ 1u });
        num_elements_along_y = std::max(num_elements_along_y, std::size_t{ 1u });
        num_elements_along_z = std::max(num_elements_along_z, std::size_t{ 1u });


        return std::make_tuple(num_elements_along_x, num_elements_along_y, num_elements_along_z,
                               xlimits, ylimits, zlimits,
                               dims_spec);

    }


    inline std::tuple<Mesh_preprocessor, dimensions_specification> Case_launcher::create_mesh_preprocessor(const Paramfile &pf,
                                                                                                           solveropts solver_opt,
                                                                                                           const bc_specification &bc_spec,
                                                                                                           const spatial_specification &spatial_spec,
                                                                                                           gradient_method chosen_gradient_method,
                                                                                                           scalar scale,
                                                                                                           const std::string &structname) noexcept(false)
    {
        //
        // Returns [mesh_preprocessor, mesh_dimensions_specification], read from the input paramfile.
        //

        const auto fieldnames = !structname.empty() ? pf.fieldnames(structname) : pf.fieldnames();
        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        if (std::find(fieldnames.cbegin(), fieldnames.cend(), "filename") != fieldnames.cend()) {
            // read a mesh filename
#ifdef _MSC_VER
            std::string mesh_filename;
            dimensions_specification dims_spec;
            std::tie(mesh_filename, dims_spec)
#else
            const auto [mesh_filename, dims_spec]
#endif
                = read_meshfile_specification(pf, structname);

            const auto mpp = Mesh_preprocessor(mesh_filename,
                                               scale, // the reference length is the scale of the mesh (in the nondimensional case)
                                               bc_spec,
                                               is_implicit(solver_opt), // do we need to color the mesh?
                                               chosen_gradient_method,
                                               is_GLobatto_mesh(spatial_spec, dims_spec));

            return std::make_tuple(mpp, dims_spec);

        }
        else if (std::find(fieldnames.cbegin(), fieldnames.cend(), "num_elements_along_x") != fieldnames.cend() &&
                 std::find(fieldnames.cbegin(), fieldnames.cend(), "num_elements_along_y") != fieldnames.cend() &&
                 std::find(fieldnames.cbegin(), fieldnames.cend(), "num_elements_along_z") != fieldnames.cend() &&
                 std::find(fieldnames.cbegin(), fieldnames.cend(), "xlimits") != fieldnames.cend() &&
                 std::find(fieldnames.cbegin(), fieldnames.cend(), "ylimits") != fieldnames.cend() &&
                 std::find(fieldnames.cbegin(), fieldnames.cend(), "zlimits") != fieldnames.cend()) {
            // read a cubemesh
#ifdef _MSC_VER
            std::size_t num_elements_along_x, num_elements_along_y, num_elements_along_z;
            std::array<scalar, 2> xlimits, ylimits, zlimits;
            dimensions_specification dims_spec;
            std::tie(num_elements_along_x, num_elements_along_y, num_elements_along_z,
                     xlimits, ylimits, zlimits,
                     dims_spec)
#else
            const auto [num_elements_along_x, num_elements_along_y, num_elements_along_z,
                        xlimits, ylimits, zlimits,
                        dims_spec]
#endif
                = read_cubic_mesh_specification(pf, structname);

            const auto mpp = Mesh_preprocessor(num_elements_along_x,
                                               num_elements_along_y,
                                               num_elements_along_z,
                                               xlimits,
                                               ylimits,
                                               zlimits,
                                               scale,
                                               bc_spec,
                                               is_implicit(solver_opt), // do we need to color the mesh?
                                               chosen_gradient_method,
                                               is_GLobatto_mesh(spatial_spec, dims_spec));

            return std::make_tuple(mpp, dims_spec);

        }
        else {
            std::runtime_error excp("naiveDG::Case_launcher::create_mesh_preprocessor: invalide mesh specification. "
                                    "You must specify a filename or the complete description of a cubic mesh.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


    }


    inline std::unique_ptr<const spatial_specification> Case_launcher::read_spatial_specification(const Paramfile &pf, const std::string &structname)
    {
        //
        // Reads the spatial specification from the paramfile. For now, we only support uniform-p meshes, so...
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        const auto spatial_fieldnames = !structname.empty() ? pf.fieldnames(structname) : pf.fieldnames();

        std::string node_mode_x_name{ "Gauss" };
        std::string node_mode_y_name{ "Gauss" };
        std::string node_mode_z_name{ "Gauss" };
        if (std::find(spatial_fieldnames.cbegin(), spatial_fieldnames.cend(), "node_mode") != spatial_fieldnames.cend()) {
            node_mode_x_name = pf.get<std::string>(structname_dot + "node_mode");
            node_mode_y_name = node_mode_x_name;
            node_mode_z_name = node_mode_x_name;
        }
        pf.try_get(structname_dot + "node_mode_x", node_mode_x_name);
        pf.try_get(structname_dot + "node_mode_y", node_mode_y_name);
        pf.try_get(structname_dot + "node_mode_z", node_mode_z_name);

        const auto node_mode_x = str2node_mode(node_mode_x_name);
        const auto node_mode_y = str2node_mode(node_mode_y_name);
        const auto node_mode_z = str2node_mode(node_mode_z_name);


        std::size_t polydeg_x{ 0u };
        std::size_t polydeg_y{ 0u };
        std::size_t polydeg_z{ 0u };
        if (std::find(spatial_fieldnames.cbegin(), spatial_fieldnames.cend(), "polydeg") != spatial_fieldnames.cend()) {
            polydeg_x = pf.get<std::size_t>(structname_dot + "polydeg");
            polydeg_y = polydeg_x;
            polydeg_z = polydeg_x;

        }
        pf.try_get(structname_dot + "polydeg_x", polydeg_x);
        pf.try_get(structname_dot + "polydeg_y", polydeg_y);
        pf.try_get(structname_dot + "polydeg_z", polydeg_z);


        return std::make_unique<const uniform_spatial_specification>(polydeg_x, node_mode_x,
                                                                     polydeg_y, node_mode_y,
                                                                     polydeg_z, node_mode_z);

    }


    inline References Case_launcher::read_references(const Paramfile &pf, const std::string &structname)
    {
        //
        // Reads references (non-dimensionalization variables) from
        // the input paramfile.
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        scalar L_ref = 1.;
        pf.try_get(structname_dot + "length", L_ref);

        scalar p_ref = 101325;
        pf.try_get(structname_dot + "pressure", p_ref);

        scalar T_ref = 288.15;
        pf.try_get(structname_dot + "temperature", T_ref);


        return References(L_ref, p_ref, T_ref);
    }


    inline Freestream Case_launcher::read_freestream(const Paramfile &pf, const References &refs, const std::string &structname)
    {
        //
        // Reads a freestream object from the input paramfile.
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        scalar Mach = 0.;
        pf.try_get(structname_dot + "Mach", Mach);

        scalar Reynolds = inf;
        pf.try_get(structname_dot + "Reynolds", Reynolds);

        scalar Prandtl = inf;
        pf.try_get(structname_dot + "Prandtl", Prandtl);

        scalar Froude = inf;
        pf.try_get(structname_dot + "Froude", Froude);

        scalar Reynolds_length = refs.L;
        pf.try_get(structname_dot + "Reynolds_length", Reynolds_length);

        scalar Froude_length = refs.L;
        pf.try_get(structname_dot + "Froude_length", Froude_length);

        return Freestream(refs, Mach, Reynolds, Reynolds_length, Prandtl, Froude, Froude_length);

    }


    template<typename ThermoType>
    inline std::tuple<std::shared_ptr<ThermoType>, std::shared_ptr<Case_launcher::ThermoTypeDimensional<ThermoType>>>
        Case_launcher::read_thermo(const Paramfile &pf,
                                   const References &refs,
                                   const Freestream *fs,
                                   const std::string &structname)
    {
        //
        // Reads thermo from an input paramfile. Also returns a dimensional thermo
        // (useful for initialization). Returns std::shared_ptrs [thermo, thermo_dimensional].
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        std::shared_ptr<ThermoType> thermo;
        std::shared_ptr<ThermoTypeDimensional<ThermoType>> thermo_dimensional;
        if (fs) {
            // the only remaining parameter is the second viscosity,
            // freestream and reference define everything else
            scalar zeta = 0.;
            pf.try_get(structname_dot + "zeta", zeta);

            thermo = std::make_shared<ThermoType>(refs, *fs, zeta);

            // dimensional thermo, can either point to the thermo we've created or be a completely new object,
            // depending on wheter the created thermo is dimensional or not
#ifndef _MSC_VER
            if_constexpr (std::is_same<ThermoTypeDimensional<ThermoType>, ThermoType>::value) {
                thermo_dimensional = thermo;
            }
            else {
                thermo_dimensional = std::make_shared<ThermoTypeDimensional<ThermoType>>(refs, *fs, zeta);
            }
#else
            thermo_dimensional = std::make_shared<ThermoTypeDimensional<ThermoType>>(refs, *fs, zeta);
#endif

        }
        else {
            // if no freestream is defined, the input paramfile should specify the second viscosity,
            // the thermal conductivity, and the viscosity law parameters. We'll read the viscosity
            // law with a helper function
            scalar zeta = 0.;
            pf.try_get(structname_dot + "zeta", zeta);

            scalar kappa = 0.;
            pf.try_get(structname_dot + "kappa", kappa);

            const auto vlaw = read_viscosity_law<typename ThermoType::viscosity_law_type>(pf, structname_dot + "viscosity_law");

            thermo = std::make_shared<ThermoType>(refs,
                                                  vlaw,
                                                  kappa, zeta);

            // dimensional thermo, can either point to the thermo we've created or be a completely new object,
            // depending on wheter the created thermo is dimensional or not
#ifndef _MSC_VER
            if_constexpr (std::is_same<ThermoTypeDimensional<ThermoType>, ThermoType>::value) {
                thermo_dimensional = thermo;
            }
            else {
                thermo_dimensional = std::make_shared<ThermoTypeDimensional<ThermoType>>(refs, vlaw, kappa, zeta);
            }
#else
            thermo_dimensional = std::make_shared<ThermoTypeDimensional<ThermoType>>(refs, vlaw, kappa, zeta);
#endif

        }

        return std::make_tuple(thermo, thermo_dimensional);

    }


    template<typename StateType>
    inline bc_specification Case_launcher::read_boundary_conditions(const Paramfile &pf, const References &refs,
                                                                    const Freestream *fs,
                                                                    scalar nu_tilde_factor_default,
                                                                    const std::string &structname)
    {
        //
        // Read boundary conditions from the input paramfile.
        //

        if (structname.empty()) {
            std::runtime_error excp("naiveDG::Case_launcher::read_boundary_conditions: for the input paramfile to be well-formed, boundary conditions MUST "
                                    "always be defined as nested structures inside a parent struct (typically called \"boundary_conditions\", for example).");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


        bc_specification ret;

        const auto bc_names = pf.fieldnames(structname);
        for (const auto &bc_name : bc_names) {

            const auto bc_dot_bc_name = structname + "." + bc_name;
            const auto bc_type = pf.get<std::string>(bc_dot_bc_name + ".type");

            ret.emplace(bc_name, read_bc_description<StateType>(bc_type, bc_dot_bc_name, pf, refs, fs, nu_tilde_factor_default));

        }

        return ret;


    }


    template<typename StateType, typename ThermoType_dimensional>
    inline std::unique_ptr<Initialization_callable<StateType>>
        Case_launcher::read_initial_condition(const Paramfile &pf, const References &refs,
                                              const ThermoType_dimensional &thermo_dimensional,
                                              const Freestream *fs,
                                              scalar nu_tilde_factor_default,
                                              const std::string &structname)
    {
        //
        // Reads an initial condition function from the input paramfile.
        //

        if (structname.empty()) {
            std::runtime_error excp("naiveDG::Case_launcher::read_initial_condition: for the input paramfile to be well-formed, the initial condition MUST "
                                    "always be defined inside a parent struct (typically called \"initial_condition\", for example).");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        const auto initial_condition_type_name = pf.get<std::string>(structname + ".type");

        return read_initial_condition_impl<StateType>(initial_condition_type_name, pf, refs, thermo_dimensional, fs, nu_tilde_factor_default, structname);

    }


    inline Mesh_restarter Case_launcher::read_mesh_restarter(const Paramfile &pf,
                                                             const std::string &structname)
    {
        //
        // Reads a Mesh_restarter object from the input paramfile.
        //

        if (structname.empty()) {
            std::runtime_error excp("naiveDG::Case_launcher::read_mesh_restarter: for the input paramfile to be well-formed, the mesh restarted MUST "
                                    "always be defined inside a parent struct (typically called \"initial_condition\", for example).");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        const auto structname_dot = structname + ".";

        auto states_wtick = std::numeric_limits<std::ptrdiff_t>::max();
        pf.try_get(structname_dot + "states_wtick", states_wtick);

        return Mesh_restarter(pf.get<std::string>(structname_dot + "mesh_filename"),
                              pf.get<std::string>(structname_dot + "states_filename"),
                              states_wtick);

    }


    template<typename StateType, bool nondimensional>
    inline std::tuple<std::unique_ptr<Initialization_callable<StateType>>, Frame_kinematics<nondimensional>>
        Case_launcher::read_constant_source_term_and_frame_kinematics(const Paramfile &pf,
                                                                      const References &refs,
                                                                      const Freestream *fs,
                                                                      const std::string &structname) noexcept(false)
    {
        //
        // Returns [source_fcn, frame_kinematics], i.e., the constant source term & frame kinematics
        // that the input paramfile should define.
        //

        if (structname.empty()) {
            std::runtime_error excp("naiveDG::Case_launcher::read_constant_source_term_and_frame_kinematics: for the input paramfile to be well-formed, "
                                    "constant source terms & frame kinematics MUST be defined inside a parent struct (typically called \"source\", for example).");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        const auto structname_dot = structname + ".";

        std::string source_name = "zero";
        pf.try_get(structname_dot + "type", source_name);

        if (source_name == "zero") {
            // zero source
            return std::make_tuple(std::make_unique<Zero_source<StateType>>(), Frame_kinematics<nondimensional>{});

        }
        else if (source_name == "gravity") {
            // see if g0 and direction are defined
            const auto gravity_fieldnames = pf.fieldnames(structname);
            const auto magnitude_defined = std::find(gravity_fieldnames.cbegin(), gravity_fieldnames.cend(), "magnitude") != gravity_fieldnames.cend();
            const auto direction_defined = std::find(gravity_fieldnames.cbegin(), gravity_fieldnames.cend(), "direction") != gravity_fieldnames.cend();

            Vector3d g;
            if (direction_defined) {
                const auto g_dir = normalize(Vector3d{ pf.get<std::array<scalar, 3>>(structname_dot + "direction") });

                if (magnitude_defined) {
                    g = pf.get<scalar>(structname_dot + "magnitude") * g_dir;

                }
                else if (fs) {
                    // freestream defines gravity magnitude (Froude number). We always want the dimensional value (as
                    // an input to the Frame_kinematics object, he will non-dimensionalize if necessary)
                    const auto g_val = fs->gravity_magnitude(refs) * (fs->nondimensional ? refs.g : 1.0);

                    g = g_val * g_dir;

                }
                else {
                    std::runtime_error excp("naiveDG::Case_launcher::read_constant_source_term_and_frame_kinematics: invalid definition for a gravity force constant source term, "
                                            "remember to define a magnitude (either directly or through a freestream).");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

            }
            else {
                std::runtime_error excp("naiveDG::Case_launcher::read_constant_source_term_and_frame_kinematics: invalid definition for a gravity force constant source term, "
                                        "remember to define a direction.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            return std::make_tuple(std::make_unique<Zero_source<StateType>>(), Frame_kinematics<nondimensional>(refs, -g, Vector3d{ 0. }, Vector3d{ 0. }));

        }
        else {
            std::runtime_error excp("naiveDG::Case_launcher::read_constant_source_term_and_frame_kinematics: unsupported constant source.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


    }


    template<typename Mesh>
    inline monitor_team<Mesh> Case_launcher::read_monitor_team(const Mesh &mesh, const Paramfile &pf, const std::string &structname) noexcept(false)
    {
        //
        // Reads a monitor team (a container of Mesh_monitors) from the input paramfile. 
        //

        if (structname.empty()) {
            std::runtime_error excp("naiveDG::Case_launcher::read_monitor_team: for the input paramfile to be well-formed, monitors MUST "
                                    "always be defined as nested structures inside a parent struct (typically called \"monitors\", for example).");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        const auto structname_dot = structname + ".";

        monitor_team<Mesh> mons;

        const auto monitor_names = pf.fieldnames(structname);
        if (monitor_names.size() > 0) {

            // always do this before creating monitors
            register_all_monitors<Mesh>();

            // get names of all the mesh boundaries
            const auto mesh_boundaries_names = mesh.domain_boundaries_names();

            // create the monitors specified by the input Paramfile
            for (const auto &mname : monitor_names) {

                const auto mtype = pf.get<std::string>(structname_dot + mname + ".type");
                const auto mproperty = str2monitored_property(pf.get<std::string>(structname_dot + mname + ".property"));

                if (mtype == "volume") {
                    mons.push_back(Monitor_interface<Mesh>::factory::make_child(mproperty, mname));

                }
                else if (mtype == "surface") {
                    const auto surface_name = pf.get<std::string>(structname_dot + mname + ".surface_name");

                    // find the surface in the mesh
                    const auto bit = std::find(mesh_boundaries_names.begin(), mesh_boundaries_names.end(), surface_name);
                    auto found = bit != mesh_boundaries_names.cend();

#ifdef _MPI
                    // surface should exist in at least one partition
                    auto found_ = static_cast<unsigned short>(found);
                    decltype(found_) found_at_least_once_{ 0 };
                    MPI_Allreduce(&found_, &found_at_least_once_, MPI_LOR, MPI_process::get().comm());
                    found = !!found_at_least_once_;
#endif

                    if (found) {
                        mons.push_back(Monitor_interface<Mesh>::factory::make_child(mproperty, mname, surface_name));
                    }
                    else {
                        std::runtime_error excp("naiveDG::Case_launcher::read_monitor_team: unrecognized boundary name \"" + surface_name + "\".");
                        std::cerr << excp.what() << std::endl;
                        throw excp;
                    }

                }
                else if (mtype == "point") {
                    const auto coords = pf.get<std::array<scalar, 3>>(structname_dot + mname + ".coordinates");
                    mons.push_back(Monitor_interface<Mesh>::factory::make_child(mproperty, mname, Vector3d(coords), mesh));

                }
                else {
                    std::runtime_error excp("naiveDG::Case_launcher::read_monitor_team: unrecognized monitor type. The only valid types are \"volume\", \"surface\" and \"point\".");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }


            }

        }

        return mons;

    }


    inline numerical_options Case_launcher::read_numerical_options(const Paramfile &pf, const std::string &structname)
    {
        //
        // Reads numerical parameters from the input paramfile.
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        auto num_opts = numerical_options{};

        // penalized diffusion at faces
        pf.try_get(structname_dot + "penalty_sigma0", num_opts.penalty_sigma0);

        // artificial viscosity
        pf.try_get(structname_dot + "artificial_viscosity_slope", num_opts.artificial_viscosity_slope);
        pf.try_get(structname_dot + "artificial_viscosity_bias", num_opts.artificial_viscosity_bias);

        // local timestepping method (steady-state implicit solutions)
        pf.try_get(structname_dot + "use_local_timestepping", num_opts.use_local_timestepping);
        std::string local_timestep_mode_name{};
        pf.try_get(structname_dot + "local_timestepping_mode", local_timestep_mode_name);
        if (!local_timestep_mode_name.empty()) {
            num_opts.local_timestepping_mode = str2local_timestep_mode(local_timestep_mode_name);
        }
        pf.try_get(structname_dot + "max_local_timestep_factor", num_opts.max_local_timestep_factor);

        // residual smoothing method (steady-state implicit solutions)
        pf.try_get(structname_dot + "use_residual_smoothing", num_opts.use_residual_smoothing);
        pf.try_get(structname_dot + "residual_smoothing_factor", num_opts.residual_smoothing_factor);

        return num_opts;

    }


    inline jacobian_options Case_launcher::read_jacobian_options(const Paramfile &pf, const std::string &structname)
    {
        //
        // Reads the jacobian options from the input paramfile. We'll always try
        // to read them, but they'll only be used with implicit solvers.
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        auto jac_opts = jacobian_options{};

        // numerical jacobian calculation
        pf.try_get(structname_dot + "numjac_dx0", jac_opts.numjac_dx0);

        std::string fd_formula_name{};
        pf.try_get(structname_dot + "numjac_finite_difference_formula", fd_formula_name);
        if (!fd_formula_name.empty()) {
            jac_opts.numjac_finite_difference_formula = str2finite_difference_formula(fd_formula_name);
        }

        // jacobian inversion problem
        pf.try_get(structname_dot + "linear_solver", jac_opts.linear_solver);
        pf.try_get(structname_dot + "preconditioner", jac_opts.preconditioner);
        pf.try_get(structname_dot + "num_Krylov_directions", jac_opts.num_Krylov_directions);
        pf.try_get(structname_dot + "apply_linsolve_Knoll_trick", jac_opts.apply_linsolve_Knoll_trick);
        pf.try_get(structname_dot + "min_linsolve_relative_tolerance", jac_opts.min_linsolve_relative_tolerance);
        pf.try_get(structname_dot + "max_linsolve_relative_tolerance", jac_opts.max_linsolve_relative_tolerance);
        pf.try_get(structname_dot + "update_linsolve_relative_tolerance", jac_opts.update_linsolve_relative_tolerance);
        pf.try_get(structname_dot + "linsolve_absolute_tolerance", jac_opts.linsolve_absolute_tolerance);
        pf.try_get(structname_dot + "max_linsolve_iters", jac_opts.max_linsolve_iters);
        pf.try_get(structname_dot + "linsolve_damping_factor", jac_opts.linsolve_damping_factor);

        // jacobian recycling
        pf.try_get(structname_dot + "recycle", jac_opts.recycle);
        pf.try_get(structname_dot + "recycle_preconditioner", jac_opts.recycle_preconditioner);
        pf.try_get(structname_dot + "reject_failed_recycled_steps", jac_opts.reject_failed_recycled_steps);
        pf.try_get(structname_dot + "min_convergence_factor_to_recycle", jac_opts.min_convergence_factor_to_recycle);

        return jac_opts;

    }


    inline pmultigrid_options Case_launcher::read_pmultigrid_options(const Paramfile &pf, const std::string &structname)
    {
        //
        // Reads the p-multigrid options from the input paramfile.
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        auto pmg_opts = pmultigrid_options{};

        std::string pmultigrid_cycle_mode_name;
        pf.try_get(structname_dot + "cycle_mode", pmultigrid_cycle_mode_name);
        if (!pmultigrid_cycle_mode_name.empty()) {
            pmg_opts.cycle_mode = str2multigrid_cycle_mode(pmultigrid_cycle_mode_name);
        }

        pf.try_get(structname_dot + "min_polydeg", pmg_opts.min_polydeg);
        pf.try_get(structname_dot + "polydeg_step", pmg_opts.polydeg_step);

        pf.try_get(structname_dot + "presmoothing_fraction", pmg_opts.presmoothing_fraction);
        pf.try_get(structname_dot + "num_presmoothing_steps", pmg_opts.num_presmoothing_steps);
        pf.try_get(structname_dot + "max_presmoothing_sweeps", pmg_opts.max_presmoothing_sweeps);

        pf.try_get(structname_dot + "postsmoothing_fraction", pmg_opts.postsmoothing_fraction);
        pf.try_get(structname_dot + "num_postsmoothing_steps", pmg_opts.num_postsmoothing_steps);
        pf.try_get(structname_dot + "max_postsmoothing_sweeps", pmg_opts.max_postsmoothing_sweeps);

        return pmg_opts;

    }


    template<bool uses_SA_negative_extension, bool implements_ft2_term>
    inline auto Case_launcher::read_SA_model(const Paramfile &pf, const std::string &structname) -> compressible_RANS::SA_model<uses_SA_negative_extension, implements_ft2_term>
    {
        //
        // Reads Spallart-Allmaras' model constants from an input paramfile (only used in RANS-SA).
        //

        using namespace compressible_RANS;

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        const auto default_sa_model = SA_model<uses_SA_negative_extension, implements_ft2_term>();


#define _INITIALIZE_DEFAULT_AND_TRY_GET(_VAR) auto _VAR = default_sa_model._VAR; \
                                              pf.try_get(structname_dot + #_VAR, _VAR);

        _INITIALIZE_DEFAULT_AND_TRY_GET(sigma);
        _INITIALIZE_DEFAULT_AND_TRY_GET(k);
        _INITIALIZE_DEFAULT_AND_TRY_GET(cb1);
        _INITIALIZE_DEFAULT_AND_TRY_GET(cb2);
        _INITIALIZE_DEFAULT_AND_TRY_GET(cw2);
        _INITIALIZE_DEFAULT_AND_TRY_GET(cw3);
        _INITIALIZE_DEFAULT_AND_TRY_GET(ct3);
        _INITIALIZE_DEFAULT_AND_TRY_GET(ct4);
        _INITIALIZE_DEFAULT_AND_TRY_GET(cv1);
        _INITIALIZE_DEFAULT_AND_TRY_GET(Prandtl_turb);
        _INITIALIZE_DEFAULT_AND_TRY_GET(r_max);
        _INITIALIZE_DEFAULT_AND_TRY_GET(cvort2);
        _INITIALIZE_DEFAULT_AND_TRY_GET(cvort3);
        _INITIALIZE_DEFAULT_AND_TRY_GET(cn1);


        return SA_model<uses_SA_negative_extension, implements_ft2_term>(sigma,
                                                                         k,
                                                                         cb1,
                                                                         cb2,
                                                                         cw2,
                                                                         cw3,
                                                                         ct3,
                                                                         ct4,
                                                                         cv1,
                                                                         Prandtl_turb,
                                                                         r_max,
                                                                         cvort2,
                                                                         cvort3,
                                                                         cn1);

    // macro cleanup
#undef  _INITIALIZE_DEFAULT_AND_TRY_GET

    }


    template<typename VL,
             typename std::enable_if_t<std::is_same<VL, Constant_viscosity_law>::value>*>
    inline Constant_viscosity_law Case_launcher::read_viscosity_law(const Paramfile &pf,
                                                                    const std::string &structname)
    {
        //
        // Read constant viscosity law parameters from the input paramfile.
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        scalar mu = 0.;
        pf.try_get(structname_dot + "mu", mu);
        return Constant_viscosity_law(mu);
    }

    template<typename VL,
             typename std::enable_if_t<std::is_same<VL, Sutherland_viscosity_law>::value>*>
    inline Sutherland_viscosity_law Case_launcher::read_viscosity_law(const Paramfile &pf,
                                                                      const std::string &structname)
    {
        //
        // Read Sutherland's viscosity law parameters from the input paramfile.
        //

        const auto structname_dot = !structname.empty() ? structname + "." : std::string{};

        scalar mu0 = Sutherland_viscosity_law::mu0_air;
        pf.try_get(structname_dot + "mu0", mu0);

        scalar T0 = Sutherland_viscosity_law::T0_air;
        pf.try_get(structname_dot + "T0", T0);

        scalar S = Sutherland_viscosity_law::S_air;
        pf.try_get(structname_dot + "S", S);

        scalar mu_bias = 0.;
        pf.try_get(structname_dot + "mu_bias", mu_bias);

        return Sutherland_viscosity_law(mu0, T0, mu_bias, S);
    }


    template<typename StateType,
             typename std::enable_if_t<std::is_same<StateType, compressible_Navier_Stokes::State>::value>*>
    inline std::shared_ptr<bc_description> Case_launcher::read_bc_description(const std::string &bc_type, const std::string &bc_name_in_file,
                                                                              const Paramfile &pf, const References &refs,
                                                                              const Freestream *fs,
                                                                              scalar) noexcept(false)
    {
        //
        // Read the description of a boundary condition for the compressible Navier Stokes system (other systems may
        // call this function if they also can use the NS boundary conditions that we have defined)
        //

        if (bc_type == "periodic") {
            const auto periodic_neighbour = pf.get<std::string>(bc_name_in_file + ".periodic_neighbour");

            return std::make_shared<periodic_bc_description>(periodic_neighbour);

        }
        else if (bc_type == "Dirichlet") {
            return std::make_shared<Dirichlet_bc_description>();

        }
        else if (bc_type == "inner_state") {
            return std::make_shared<inner_state_bc_description>();

        }
        else if (bc_type == "symmetry") {
            return std::make_shared<symmetry_bc_description>();

        }
        else if (bc_type == "Euler_wall" || bc_type == "slip_wall") {
            Vector3d wall_velocity{ 0. };
            pf.try_get(bc_name_in_file + ".wall_velocity", static_cast<std::array<scalar, Vector3d::size> &>(wall_velocity));

            return std::make_shared<Euler_wall_bc_description>(wall_velocity);

        }
        else if (bc_type == "adiabatic_wall" || bc_type == "no_slip_wall" || bc_type == "adiabatic_no_slip_wall") {
            Vector3d wall_velocity{ 0. };
            pf.try_get(bc_name_in_file + ".wall_velocity", static_cast<std::array<scalar, Vector3d::size> &>(wall_velocity));

            return std::make_shared<adiabatic_wall_bc_description>(wall_velocity);

        }
        else if (bc_type == "isothermal_wall" || bc_type == "isothermal_no_slip_wall") {
            Vector3d wall_velocity{ 0. };
            pf.try_get(bc_name_in_file + ".wall_velocity", static_cast<std::array<scalar, Vector3d::size> &>(wall_velocity));

            scalar wall_temperature = refs.T;
            pf.try_get(bc_name_in_file + ".wall_temperature", wall_temperature);

            return std::make_shared<isothermal_wall_bc_description>(wall_temperature, wall_velocity);

        }
        else if (bc_type == "outflow") {
            scalar pressure = refs.p;
            pf.try_get(bc_name_in_file + ".pressure", pressure);

            return std::make_shared<outflow_bc_description>(pressure);

        }
        else if (bc_type == "inflow" || bc_type == "farfield_Riemann") {
            scalar pressure = refs.p;
            pf.try_get(bc_name_in_file + ".pressure", pressure);

            scalar density = refs.rho;
            pf.try_get(bc_name_in_file + ".density", density);

            scalar aoa_deg = 0.;
            pf.try_get(bc_name_in_file + ".aoa_deg", aoa_deg);

            scalar aos_deg = 0.;
            pf.try_get(bc_name_in_file + ".aos_deg", aos_deg);

            const auto bc_fieldnames = pf.fieldnames(bc_name_in_file);
            const auto Mach_is_defined = std::find(bc_fieldnames.cbegin(), bc_fieldnames.cend(), "Mach") != bc_fieldnames.cend();
            scalar Mach;
            if (Mach_is_defined) {
                Mach = pf.get<scalar>(bc_name_in_file + ".Mach");

            }
            else if (fs) {
                // freestream defines the Mach
                Mach = fs->Mach;

            }
            else {
                std::runtime_error excp("naiveDG::Case_launcher::read_bc_description (compressible NS): Mach number must always be specified for inflow/farfield boundary conditions.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            if (bc_type == "inflow") {
                return std::make_shared<inflow_bc_description>(pressure, density, Mach, aoa_deg, aos_deg);
            }
            else {
                return std::make_shared<farfield_Riemann_bc_description>(pressure, density, Mach, aoa_deg, aos_deg);
            }

        }
        else if (bc_type == "nearwall_immersed") {
            return std::make_shared<nearwall_immersed_bc_description>();
        }
        else {
            std::runtime_error excp("naiveDG::Case_launcher::read_bc_description: boundary condition " + bc_type + " is not supported.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


    }

    template<typename StateType,
             typename std::enable_if_t<std::is_same<StateType, compressible_RANS::SA_state>::value>*>
    inline std::shared_ptr<bc_description> Case_launcher::read_bc_description(const std::string &bc_type, const std::string &bc_name_in_file,
                                                                              const Paramfile &pf, const References &refs,
                                                                              const Freestream *fs,
                                                                              scalar nu_tilde_factor_default) noexcept(false)
    {
        //
        // Read the description of a boundary condition for the compressible RANS-Spalart-Allmaras system
        //

        if (bc_type == "sa_inflow" || bc_type == "sa_farfield_Riemann") {
            scalar pressure = refs.p;
            pf.try_get(bc_name_in_file + ".pressure", pressure);

            scalar density = refs.rho;
            pf.try_get(bc_name_in_file + ".density", density);

            scalar aoa_deg = 0.;
            pf.try_get(bc_name_in_file + ".aoa_deg", aoa_deg);

            scalar aos_deg = 0.;
            pf.try_get(bc_name_in_file + ".aos_deg", aos_deg);

            const auto bc_fieldnames = pf.fieldnames(bc_name_in_file);
            const auto Mach_is_defined = std::find(bc_fieldnames.cbegin(), bc_fieldnames.cend(), "Mach") != bc_fieldnames.cend();
            scalar Mach;
            if (Mach_is_defined) {
                Mach = pf.get<scalar>(bc_name_in_file + ".Mach");

            }
            else if (fs) {
                // freestream defines the Mach
                Mach = fs->Mach;

            }
            else {
                std::runtime_error excp("naiveDG::Case_launcher::read_bc_description (compressible RANS-SA): Mach number must always be specified for inflow/farfield boundary conditions.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            // the sa_inflow and sa_farfield_Riemann have an extra value, the nu_tilde factor, which can be defined explicitly for this bc or
            // globally in the paramfile
            auto nu_tilde_factor = nu_tilde_factor_default;
            pf.try_get(bc_name_in_file + ".nu_tilde_factor", nu_tilde_factor);

            if (bc_type == "sa_inflow") {
                return std::make_shared<sa_inflow_bc_description>(pressure, density, Mach, nu_tilde_factor, aoa_deg, aos_deg);
            }
            else {
                return std::make_shared<sa_farfield_Riemann_bc_description>(pressure, density, Mach, nu_tilde_factor, aoa_deg, aos_deg);
            }

        }
        else if (bc_type == "inflow" || bc_type == "farfield_Riemann") {
            std::runtime_error excp("naiveDG::Case_launcher::read_bc_description: in compressible RANS-SA, the inflow and farfield Riemann boundary conditions"
                                    "are called \"sa_inflow\" and \"sa_farfield_Riemann\".");
            std::cerr << excp.what() << std::endl;
            throw excp;

        }
        else {
            // use a NS boundary condition
            return read_bc_description<compressible_Navier_Stokes::State>(bc_type, bc_name_in_file, pf, refs, fs, 0.);
        }


    }


    template<typename StateType, typename ThermoType_dimensional,
             typename std::enable_if_t<std::is_same<StateType, compressible_Navier_Stokes::State>::value>*>
    inline std::unique_ptr<Initialization_callable<compressible_Navier_Stokes::State>>
        Case_launcher::read_initial_condition_impl(const std::string &initial_condition_type_name,
                                                   const Paramfile &pf, const References &refs,
                                                   const ThermoType_dimensional &thermo_dimensional,
                                                   const Freestream *fs,
                                                   scalar,
                                                   const std::string &structname) noexcept(false)
    {
        //
        // Reads the initial condition for the compressible Navier-Stokes system.
        //

        (void)fs;
        using namespace compressible_Navier_Stokes;

        const auto structname_dot = structname + ".";

        std::unique_ptr<Initialization_callable<State>> initial_state;

        if (initial_condition_type_name == "static") {
            // a constant state (with zeto velocity) given by the References object, or specified by the file
            auto q0 = State::from_primitives(refs.rho, 0., 0., 0., refs.p, thermo_dimensional);
            pf.try_get(structname_dot + "state", static_cast<std::array<scalar, State::size> &>(q0));

            return std::make_unique<Constant_initial_state<State>>(q0);

        }
        else if (initial_condition_type_name == "freestream" && fs) {
            // a constant state given by the Freestream object (and a direction)
            auto dir = Vector3d{ 1., 0., 0. };
            pf.try_get(structname_dot + "direction", static_cast<std::array<scalar, 3> &>(dir));
            dir.normalize();

            const auto u = fs->velocity * dir.x();
            const auto v = fs->velocity * dir.y();
            const auto w = fs->velocity * dir.z();

            const auto q0 = State::from_primitives(fs->density, u, v, w, fs->pressure, thermo_dimensional);
            return std::make_unique<Constant_initial_state<State>>(q0);

        }
        else if (initial_condition_type_name == "vortex2d") {
            // vortex2d given by the References object

            // TODO add options here...

            return std::make_unique<compressible_Navier_Stokes::Vortex2d_initial_state>(refs.p, refs.T, refs.vel, refs.gamma, refs.Rg);

        }
        else if (initial_condition_type_name == "blowoff") {
            // blowoff given by the References object (and a center and pressure factor)
            auto center = Vector3d{ 0., 0., 0. };
            pf.try_get(structname_dot + "center", static_cast<std::array<scalar, 3> &>(center));

            auto pressfactor = 1.;
            pf.try_get(structname_dot + "pressure_factor", pressfactor);

            return std::make_unique<compressible_Navier_Stokes::Blowoff_initial_state>(refs.p, pressfactor, refs.T, refs.gamma, refs.Rg);

        }
        else {
            std::runtime_error excp("naiveDG::Case_launcher::read_initial_condition_impl (compressible NS): unsupported initial condition.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


    }

    template<typename StateType, typename ThermoType_dimensional,
             typename std::enable_if_t<std::is_same<StateType, compressible_RANS::SA_state>::value>*>
    inline std::unique_ptr<Initialization_callable<typename compressible_RANS::SA_state>>
        Case_launcher::read_initial_condition_impl(const std::string &initial_condition_type_name,
                                                   const Paramfile &pf, const References &refs,
                                                   const ThermoType_dimensional &thermo_dimensional,
                                                   const Freestream *fs,
                                                   scalar nu_tilde_factor_default,
                                                   const std::string &structname) noexcept(false)
    {
        //
        // Reads the initial condition for the compressible RANS-Spalart-Allmaras system.
        //

        using namespace compressible_RANS;

        const auto structname_dot = structname + ".";

        std::unique_ptr<Initialization_callable<SA_state>> initial_state;

        // the RANS-SA initial condition has an extra value, the nu_tilde factor, which can be defined explicitly for it or
        // globally in the paramfile
        auto nu_tilde_factor = nu_tilde_factor_default;
        pf.try_get(structname_dot + "nu_tilde_factor", nu_tilde_factor);

        if (initial_condition_type_name == "static") {
            // a constant state (with zero velocity) given by the References object, or specified by the file

            const auto nu_tilde = nu_tilde_factor * thermo_dimensional.viscosity_law()(refs.T) / refs.rho;
            auto q0 = SA_state::from_primitives(refs.rho, 0., 0., 0., refs.p, nu_tilde, thermo_dimensional);
            pf.try_get(structname_dot + "state", static_cast<std::array<scalar, SA_state::size> &>(q0));

            return std::make_unique<Constant_initial_state<SA_state>>(q0);

        }
        else if (initial_condition_type_name == "freestream" && fs) {
            // a constant state given by the Freestream object (and a direction)
            auto dir = Vector3d{ 1., 0., 0. };
            pf.try_get(structname_dot + "direction", static_cast<std::array<scalar, 3> &>(dir));
            dir.normalize();

            const auto u = fs->velocity * dir.x();
            const auto v = fs->velocity * dir.y();
            const auto w = fs->velocity * dir.z();

            const auto nu_tilde = nu_tilde_factor * thermo_dimensional.viscosity_law()(fs->temperature) / refs.rho;
            const auto q0 = SA_state::from_primitives(fs->density, u, v, w, fs->pressure, nu_tilde, thermo_dimensional);
            return std::make_unique<Constant_initial_state<SA_state>>(q0);

        }
        else {
            std::runtime_error excp("naiveDG::Case_launcher::read_initial_condition_impl (compressible RANSSA): unsupported initial condition.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

    }


}


#endif
