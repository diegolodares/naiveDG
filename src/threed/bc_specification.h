#ifndef _NAIVEDG_BC_SPECIFICATION_H_
#define _NAIVEDG_BC_SPECIFICATION_H_
#pragma once


#include <unordered_map>


#include "references.h"
#include "threed/algebra.h"


//
// Defines the bc_description and bc_specification classes, which
// determine the way in which we'll specify the boundary conditions
// of our meshes. A bc_description contains all of the input parameters
// that we need to construct an External object (see "externals.h"). A
// bc_specification is just a container (an unordered_map) of bc_description
// objects, each one having a corresponding name (the map's key). There should
// be one per boundary of our domain.
//


namespace naiveDG
{
    //
    // fwd decl
    //

    struct bc_description;

    struct periodic_bc_description;
    struct Dirichlet_bc_description;
    struct inner_state_bc_description;
    struct inflow_bc_description;
    struct outflow_bc_description;
    struct farfield_Riemann_bc_description;
    struct symmetry_bc_description;
    struct Euler_wall_bc_description;
    struct adiabatic_wall_bc_description;
    struct isothermal_wall_bc_description;

    struct nearwall_immersed_bc_description;


    //
    // impl
    //

    struct bc_description
    {
        bool is_periodic() const;
        bool is_wall() const;

        virtual ~bc_description() = default;

    protected:

        bc_description() = default;

    };

    struct periodic_bc_description : bc_description
    {
        periodic_bc_description(std::string periodic_partner_) : periodic_partner{ std::move(periodic_partner_) } {}

        std::string periodic_partner;
    };

    struct Dirichlet_bc_description : bc_description
    {};

    struct inner_state_bc_description : bc_description
    {};

    struct inflow_bc_description : bc_description
    {
        inflow_bc_description(scalar pressure, scalar density, scalar Mach, scalar aoa_deg = 0., scalar aos_deg = 0.) :
            pressure{ pressure }, density{ density }, Mach{ Mach }, aoa_deg{ aoa_deg }, aos_deg{ aos_deg } {}

        inflow_bc_description(const References &refs, scalar Mach, scalar aoa_deg = 0., scalar aos_deg = 0.) :
            inflow_bc_description(refs.p, refs.rho, Mach, aoa_deg, aos_deg) {}

        scalar pressure;
        scalar density;
        scalar Mach;
        scalar aoa_deg;
        scalar aos_deg;

    };

    struct outflow_bc_description : bc_description
    {
        outflow_bc_description(scalar pressure) :
            pressure{ pressure } {}

        outflow_bc_description(const References &refs) :
            outflow_bc_description(refs.p) {}

        scalar pressure;
    };

    struct farfield_Riemann_bc_description : inflow_bc_description
    {
        using inflow_bc_description::inflow_bc_description;
    };

    struct symmetry_bc_description : bc_description
    {
        // It is just an Euler wall for which wall_velocity can only be zero.
    };

    struct Euler_wall_bc_description : bc_description
    {
        Euler_wall_bc_description(Vector3d wall_velocity = Vector3d{ 0. }) :
            wall_velocity{ wall_velocity } {}

        Vector3d wall_velocity;
    };

    struct adiabatic_wall_bc_description : bc_description
    {
        adiabatic_wall_bc_description(Vector3d wall_velocity = Vector3d{ 0. }) :
            wall_velocity{ wall_velocity } {}

        Vector3d wall_velocity;
    };

    struct isothermal_wall_bc_description : bc_description
    {
        isothermal_wall_bc_description(scalar wall_temperature, Vector3d wall_velocity = Vector3d{ 0. }) :
            wall_temperature{ wall_temperature }, wall_velocity{ wall_velocity } {}

        scalar wall_temperature;
        Vector3d wall_velocity;
    };

    struct dead_bc_description : bc_description
    {
        //
        // Just an indicator to connect a "Dead_face" to boundary elements.
        //
    };


    struct nearwall_immersed_bc_description : bc_description
    {};



    inline bool bc_description::is_periodic() const
    {
        return dynamic_cast<const periodic_bc_description *>(this) != nullptr;
    }

    inline bool bc_description::is_wall() const
    {
        return (dynamic_cast<const Euler_wall_bc_description *>(this) != nullptr) ||
               (dynamic_cast<const isothermal_wall_bc_description *>(this) != nullptr) ||
               (dynamic_cast<const adiabatic_wall_bc_description *>(this) != nullptr);
    }


    //
    // We specify the bc's with the name of the mesh zone + a bc_description
    //

    using bc_specification = std::unordered_map<std::string, std::shared_ptr<bc_description>>;


}


#endif

