#ifndef _NAIVEDG_JACOBIAN_OPTIONS_H_
#define _NAIVEDG_JACOBIAN_OPTIONS_H_
#pragma once


#include "env.h"


//
// Defines the jacobian_options class, which summarizes the
// user options that concern the mesh jacobian, its calculation
// and inversion. It will be an input to our meshes (but only
// relevant if an implicit solver is selected).
//


namespace naiveDG
{
    enum class finite_difference_formula
    {
        //
        // Enumerates the formulas we have to calculate
        // a numerical jacobian.
        //

        forward,
        central  // (expensive, but MUCH better & precise!)
    };


    struct jacobian_options
    {
        //
        // Defines how we want to calculate & invert the jacobian
        //

        // numerical jacobian calculation
        scalar numjac_dx0{ 1e-10 }; // basic numerical perturbation: first try 1e-10 (normally gives faster convergence), if it does not go well try 1e-11, as a last resort go for 1e-12 
        finite_difference_formula numjac_finite_difference_formula{ finite_difference_formula::forward };


        // jacobian inversion problem
        std::string linear_solver{ "gmres" };             // linear solver we want to use. "gmres" is the BEST option, "fgmres" is another possibility. See PETSc's KSPType for all alternatives.
        std::string preconditioner{ "asm" };              // preconditioner we want to employ. "asm" is the BEST one, "pbjacobi" and "jacobi" are also typical (though MUCH worse). See PETSc's PCType for all alternatives.
        std::size_t num_Krylov_directions{ 120 };         // restart parameter of the solver. Only applicable to "gmres", "fgmres" and "lgmres".
        bool apply_linsolve_Knoll_trick{ true };          // apply Knoll's trick as a nonzero initial guess. I haven't seen any improvement with it, a zero initial guess works perfectly and everyone does it.

        scalar min_linsolve_relative_tolerance{ 1e-5 };   // minimum relative tolerance of the linear solver. The input to our linsolve routine.
        scalar max_linsolve_relative_tolerance{ 1e-2 };   // maximum relative tolerance of the linear solver. If the linear solver doesn't converge, but the residual is lower than this tolerance (relative to the rhs), we'll admit the solution with a warning.
        bool update_linsolve_relative_tolerance{ false }; // update the relative tolerance to try to control the number of linear iterations. Not very useful.

        scalar linsolve_absolute_tolerance{ 1e-15 };      // absolute tolerance of the linear solver
        std::size_t max_linsolve_iters{ 500 };            // maximum linear solver iterations
        std::vector<scalar> linsolve_damping_factor{ 1 }; // a factor (normally <= 1) that multiplies the state-step calculated by the jacobian inversion problem. Use a vector of size > 1
                                                          // to specify a different one per state variable


        // recycling jacobian trick. We can reuse the jacobian (and optionally
        // the preconditioner) from the previous time step if the convergence
        // is going well. If the convergence (measured by residual / residual_prev)
        // is less than 10^min_conv_factor, we'll force a jacobian (and preconditioner
        // if necessary) update, and optionally undo the previous step (recommended)
        bool recycle{ false };
        bool recycle_preconditioner{ false };
        bool reject_failed_recycled_steps{ true };
        scalar min_convergence_factor_to_recycle{ inf };


    };


    //
    // String utility
    //

#define _STR2ENUM(_ENUM, _S) if (str == #_S) return _ENUM::_S;

    inline finite_difference_formula str2finite_difference_formula(const std::string &str) noexcept(false)
    {
        _STR2ENUM(finite_difference_formula, forward)
        _STR2ENUM(finite_difference_formula, central)

        std::runtime_error excp("naiveDG::str2finite_difference_formula: undefined finite_difference_formula.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    // macro cleanup
#undef _STR2ENUM


}


#endif