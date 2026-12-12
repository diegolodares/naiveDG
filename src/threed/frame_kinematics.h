#ifndef _NAIVEDG_FRAME_KINEMATICS_H_
#define _NAIVEDG_FRAME_KINEMATICS_H_
#pragma once


#include "references.h"
#include "threed/algebra.h"


//
// Defines the "Frame_kinematics" class, which gathers the variables that intervene
// in the calculation of the inertia force terms that act in the momentum and
// energy equations in a non-inertial frame
//


namespace naiveDG
{
    template<bool nondimensional_ = true>
    class Frame_kinematics
    {
        //
        // Owned by a mesh, implements its non-inertial global frame's movement.
        //

    public:

        static constexpr bool nondimensional = nondimensional_;


        Frame_kinematics() = default;

        // NOTE: ctor inputs are always dimensional
        Frame_kinematics(const References &refs, Vector3d acceleration, Vector3d angular_velocity, Vector3d angular_acceleration) :
            _accel{ acceleration / ternary_constexpr<nondimensional>(refs.g, 1.) },
            _omega{ angular_velocity * ternary_constexpr<nondimensional>(refs.t, 1.) },
            _omegadot{ angular_acceleration * ternary_constexpr<nondimensional>(refs.t * refs.t, 1.) }
        {}


        // query & set magnitudes
        const Vector3d& acceleration() const { return _accel; }
        const Vector3d& angular_velocity() const { return _omega; }
        const Vector3d& angular_acceleration() const { return _omegadot; }

        void acceleration(const Vector3d &accel) { _accel = accel; }
        void angular_velocity(const Vector3d &omega) { _omega = omega; }
        void angular_acceleration(const Vector3d &omegadot) { _omegadot = omegadot; }


        Vector3d specific_force(const Vector3d &r, const Vector3d &v) const
        {
            //
            // Inputs are the coordinates of a point with respect to the frame's origin (r), and the
            // relative velocity at that point with respect to the frame's origin (v).
            //
            // The function calculates the non-inertial specific force term (to add to the momentum
            // equation's rhs and to the energy equation's rhs multiplied by the point's
            // velocity).
            //
            // It is a specific force, before adding it to the equations, one has to multiply it
            // by either mass (body case) or density (fluid case).
            //

            return -(_accel +                               // displacement force
                cross(_omega, cross(_omega, r) + 2. * v) +  // centrifugal + Coriolis forces
                cross(_omegadot, r));                       // Euler force

        }


    private:

        Vector3d _accel;        // the frame's acceleration with respect to an inertial frame, projected on the frame's axes
        Vector3d _omega;        // the frame's angular velocity with respect to an inertial frame, projected on the frame's axes
        Vector3d _omegadot;     // time derivative of the frame's _omega, projected on the frame's axes


    };


}


#endif
