#include "threed/case_launcher.h"


namespace naiveDG
{
    scalar Case_launcher::launch(const Paramfile &pf) noexcept(false)
    {
        //
        // Launches a case completely described by an input paramfile.
        // Returns the elapsed time measured by the Simulator.
        //

        if (pf.empty()) {
            std::runtime_error excp("naiveDG::Case_launcher::launch: the input paramfile is empty. Check the file name.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


        //
        // We start by obtaining the TEMPLATE PARAMETERS for the mesh:
        //

        // what system of equations do we want to solve?
        std::string system_name = "NS";
        pf.try_get("system", system_name);

        // do we want it to be nondimensional?
        bool nondimensional = true;
        pf.try_get("nondimensional", nondimensional);

        // which DG method do we want to use?
        std::string DG_method_name = "standard";
        pf.try_get("spatial.DG_method", DG_method_name);
        const auto chosen_DG_method = str2DG_method(DG_method_name);

        // which gradient method do we use?
        std::string gradient_method_name = "BR1";
        pf.try_get("spatial.gradient_method", gradient_method_name);
        const auto chosen_gradient_method = str2gradient_method(gradient_method_name);

        // which splitform method do we want to use (applicable if the DG_method::splitform has been chosen)?
        std::string splitform_method_name = "stdDG";
        if (chosen_DG_method != DG_method::standard) {
            pf.try_get("spatial.splitform_method", splitform_method_name);
        }
        const auto chosen_splitform_method = str2splitform_method(splitform_method_name);

        // which Riemann solver formula do we want to use?
        std::string Riemann_formula_name = "standard_Roe";
        pf.try_get("spatial.Riemann_solver", Riemann_formula_name);
        const auto chosen_Riemann_formula = str2Riemann_formula(Riemann_formula_name);

        // what thermodynamics (and associated viscosity law) are we going to employ?
        std::string thermo_type_name = "ideal_gas";
        std::string viscosity_law_type_name = "Sutherland";
        pf.try_get("thermo.type", thermo_type_name);
        pf.try_get("thermo.viscosity_law.type", viscosity_law_type_name);

        // use the IMEX method when solving the RANS-SA system? (only active when system_name == "RANSSA" || "RANSSAneg")
        auto uses_SA_IMEX_method = false;
        if (system_name == "RANSSA" || system_name == "RANSSAneg") {
            pf.try_get("time.use_SA_imex_method", uses_SA_IMEX_method);
        }


        // apply p-multigrid?
        const auto sp_fnames = pf.fieldnames("spatial");
        bool uses_p_multigrid{ std::find(sp_fnames.cbegin(), sp_fnames.cend(), "pmultigrid") != sp_fnames.cend() };
        pf.try_get("spatial.pmultigrid.active", uses_p_multigrid);


        //
        // Now comes the worst part, a naive-factory-style super if-else that
        // does "auto mesh = read_mesh<template parameters...>(paramfile);
        //       return launch(mesh, paramfile)".
        // I've generated it with Matlab (see "threed/generate_read_mesh_dynamic/generate_read_mesh_dynamic.m").
        // someday I'll have to change this way of doing things...
        //
#ifdef _RANSSAneg
#include "threed/generate_read_mesh_dynamic/read_mesh_dynamic.RANSSAneg.inc"
#endif
#ifdef _RANSSA
#include "threed/generate_read_mesh_dynamic/read_mesh_dynamic.RANSSA.inc"
#endif
#ifdef _NS
#include "threed/generate_read_mesh_dynamic/read_mesh_dynamic.NS.inc"
#endif

        // if we get here, tha launch failed
        std::runtime_error excp("naiveDG::Case_launcher::launch: invalid template parameter combination.");
        std::cerr << excp.what() << std::endl;
        throw excp;


    }


}