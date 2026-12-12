#ifndef _NAIVEDG_NUMERICAL_OPTIONS_H_
#define _NAIVEDG_NUMERICAL_OPTIONS_H_
#pragma once


#include "env.h"


//
// Defines the numerical_options class, which summarizes miscellaneous
// user options that concern the way we solve the eqautions. It will be
// an input to our meshes.
//


namespace naiveDG
{
    enum_class local_timestep_mode
    {
        //
        // Defines what we consider a local timestep
        //

        per_node,    // each node has its own timestep
        per_element  // each element has its own timestep (the minimum one calculated for its nodes)
    };


    struct numerical_options
    {
        //
        // Defines miscellaneous numerical parameters to employ.
        //

        // diffusion flux penalty factor at the faces. Mandatory for the IP method
        // (gradient_method::IP), optional (and normally beneficial) in the BR1
        // method (gradient_method::BR1). See "faces.h"
        scalar penalty_sigma0{ 0. };


        // parameters of the artificial volumetric viscosity formula: slope and bias
        // (see "elements.h", class Element_interface)
        scalar artificial_viscosity_slope{ 0. };
        scalar artificial_viscosity_bias{ 0. };


        // parameters of the local timestepping method. Only valid for steady-state
        // solutions obtained with implicit time integration methods (see "solvers.h",
        // class Steady_state_implicit_Euler). The maximum allowable local timestep
        // needs to be limited to avoid crashes, we do it by limiting their size to
        // a max value of factor * min(all_local_timesteps).
        bool use_local_timestepping{ false };
        local_timestep_mode local_timestepping_mode{ local_timestep_mode::per_node };
        scalar max_local_timestep_factor{ 10. };


        // parameters of the residual smoothing technique (see "implicit_laplacian_smoother.h")
        // Only valid for steady-state solutions obtained with implicit time integration methods
        // (see "solvers.h", class Steady_state_implicit_Euler). At first, I also let the possibility
        // to apply smoothing to the perturbed residuals that are used to calculate the numerical
        // jacobian, but verified that this never works well, so I've eliminated it.
        bool use_residual_smoothing{ false };
        scalar residual_smoothing_factor{ 0.6 };


    };


    //
    // Sting utility
    //

#define _STR2ENUM(_ENUM, _S) if (str == #_S) return _ENUM::_S;

    inline local_timestep_mode str2local_timestep_mode(const std::string &str) noexcept(false)
    {
        _STR2ENUM(local_timestep_mode, per_node)
        _STR2ENUM(local_timestep_mode, per_element)

        std::runtime_error excp("naiveDG::str2local_timestep_mode: undefined local_timestep_mode.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    // macro cleanup
#undef _STR2ENUM


}


#endif