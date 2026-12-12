#ifndef _TR7_BASE_ROTATION_PRIMITIVES_H_
#define _TR7_BASE_ROTATION_PRIMITIVES_H_
//#pragma once --> NEVER!


#include "tr7/base/matrix3x3.h"


//
// Defines useful classes to represent rotations in space: Quaternion, Euler_angles, Angle_axis, Wind_angles.
// This header also contains non-member routines to perform transformations between them.
//


#ifdef _MSC_VER
// Visual Studio 2015 does not have a complete support of constexpr (for example, when using <cmath> functions)
#define constexpr_
#define pure_function __forceinline
#else
#define constexpr_ constexpr
#if defined(__GNUC__) || defined(__GNUG__)
#define pure_function __attribute__((always_inline))
#else
#define pure_function
#endif
#endif


namespace tr7
{
    // forward declarations
    struct Quaternion;
    struct Euler_angles;
    struct Angle_axis;
    struct Wind_angles;


    struct Quaternion : std::array<double, 4>
    {
        //
        // Quaternion, [w; x; y; z].
        //

        using base_type = std::array<double, 4>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Quaternion() : base_type{ 1., 0., 0., 0. } {}
        constexpr Quaternion(double w, double x, double y, double z);
        constexpr Quaternion(double real, const Vector3d &imag);
        constexpr_ explicit Quaternion(const Euler_angles &ea);
        constexpr_ explicit Quaternion(const Matrix3x3 &T);
        constexpr_ explicit Quaternion(const Angle_axis &aa);
        
        constexpr const double& w() const { return (*this)[0]; }
        constexpr const double& x() const { return (*this)[1]; }
        constexpr const double& y() const { return (*this)[2]; }
        constexpr const double& z() const { return (*this)[3]; }

        constexpr_ double& w() { return (*this)[0]; }
        constexpr_ double& x() { return (*this)[1]; }
        constexpr_ double& y() { return (*this)[2]; }
        constexpr_ double& z() { return (*this)[3]; }

        constexpr_ Quaternion& normalize();

        constexpr_ double norm() const;
        constexpr_ double safe_norm(double tol = tr7::eps) const;
        constexpr Quaternion c() const;
        constexpr Vector3d imag() const;
        constexpr_ double lig_error() const;

        constexpr_ Vector3d rotate(const Vector3d &v) const;

        constexpr_ Euler_angles to_ea() const;
        constexpr_ Matrix3x3 to_rotmat() const;
        constexpr_ Angle_axis to_angax() const;

        constexpr static Quaternion zeros();
        constexpr static Quaternion eye();

        constexpr_ pure_function Quaternion& operator+=(const Quaternion &other);
        constexpr_ pure_function Quaternion& operator-=(const Quaternion &other);
        constexpr_ pure_function Quaternion& operator*=(const Quaternion &other);
        constexpr_ pure_function Quaternion& operator/=(const Quaternion &other);

        constexpr_ pure_function Quaternion& operator=(double val);
        constexpr_ pure_function Quaternion& operator+=(double val);
        constexpr_ pure_function Quaternion& operator-=(double val);
        constexpr_ pure_function Quaternion& operator*=(double val);
        constexpr_ pure_function Quaternion& operator/=(double val);


    };

    constexpr_ Quaternion normalize(Quaternion q);
    constexpr_ double norm(const Quaternion &q);
    constexpr_ double safe_norm(const Quaternion &q, double tol = tr7::eps);
    constexpr Quaternion conjugate(const Quaternion &q);
    constexpr Vector3d imag(const Quaternion &q);
    constexpr_ double lig_error(const Quaternion &q);

    constexpr_ Quaternion inv(const Quaternion &q);
    constexpr_ Quaternion time_derivative(Quaternion q, const Vector3d &omega);
    constexpr_ Quaternion slerp(Quaternion q0, Quaternion q1, double t);
    constexpr_ Quaternion lerp(Quaternion q0, Quaternion q1, double t);

    constexpr pure_function Quaternion operator+(const Quaternion &lhs, const Quaternion &rhs);
    constexpr pure_function Quaternion operator-(const Quaternion &rhs);
    constexpr pure_function Quaternion operator-(const Quaternion &lhs, const Quaternion &rhs);
    constexpr pure_function Quaternion operator*(const Quaternion &lhs, const Quaternion &rhs);
    constexpr_ pure_function Quaternion operator/(Quaternion lhs, const Quaternion &rhs);

    constexpr pure_function Quaternion operator+(const Quaternion &lhs, double val);
    constexpr pure_function Quaternion operator+(double val, const Quaternion &rhs);
    constexpr pure_function Quaternion operator-(const Quaternion &lhs, double val);
    constexpr pure_function Quaternion operator-(double val, const Quaternion &rhs);
    constexpr pure_function Quaternion operator*(const Quaternion &lhs, double val);
    constexpr pure_function Quaternion operator*(double val, const Quaternion &rhs);
    constexpr pure_function Quaternion operator/(const Quaternion &lhs, double val);
    constexpr_ pure_function Quaternion operator/(double val, const Quaternion &rhs);


    struct Euler_angles : std::array<double, 3>
    {
        //
        // Euler angles [rad], z-y-x sequence (yaw-pitch-roll).
        //

        using base_type = std::array<double, 3>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Euler_angles() : base_type{ 0., 0., 0. } {}
        constexpr Euler_angles(double yaw, double pitch, double roll);
        constexpr Euler_angles(double val);
        constexpr_ explicit Euler_angles(const Quaternion &q);
        constexpr_ explicit Euler_angles(const Matrix3x3 &T);
        constexpr_ explicit Euler_angles(const Angle_axis &aa);

        constexpr const double& yaw() const { return (*this)[0]; }
        constexpr const double& pitch() const { return (*this)[1]; }
        constexpr const double& roll() const { return (*this)[2]; }

        constexpr_ double& yaw() { return (*this)[0]; }
        constexpr_ double& pitch() { return (*this)[1]; }
        constexpr_ double& roll() { return (*this)[2]; }

        constexpr_ Euler_angles& wrap_to_pi();
        constexpr_ Euler_angles& wrap_to_2pi();

        constexpr_ Vector3d rotate(const Vector3d &v) const;
        
        constexpr_ Quaternion to_quat() const;
        constexpr_ Matrix3x3 to_rotmat() const;
        constexpr_ Angle_axis to_angax() const;

        constexpr static Euler_angles zeros();
        
        constexpr_ pure_function Euler_angles& operator=(double val);
        constexpr_ pure_function Euler_angles& operator*=(double val);
        constexpr_ pure_function Euler_angles& operator/=(double val);


    };

    constexpr_ Euler_angles wrap_to_pi(Euler_angles ea);
    constexpr_ Euler_angles wrap_to_2pi(Euler_angles ea);

    constexpr_ Euler_angles time_derivative(const Euler_angles &ea, const Vector3d &omega);

    constexpr pure_function Euler_angles operator*(const Euler_angles &lhs, double val);
    constexpr pure_function Euler_angles operator*(double val, const Euler_angles &rhs);
    constexpr pure_function Euler_angles operator/(const Euler_angles &lhs, double val);


    struct Angle_axis : std::array<double, 4>
    {
        //
        // Angle [rad] + axis pair, stored as
        // [angle, axis_x, axis_y, axis_z].
        //

        using base_type = std::array<double, 4>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Angle_axis() : base_type{ 0., 1., 0., 0. } {}
        constexpr Angle_axis(double angle, double x, double y, double z);
        constexpr Angle_axis(double angle, const Vector3d &axis);
        constexpr_ explicit Angle_axis(const Quaternion &q);
        constexpr_ explicit Angle_axis(const Euler_angles &ea);
        constexpr_ explicit Angle_axis(const Matrix3x3 &T);

        constexpr const double& angle() const { return (*this)[0]; }
        constexpr Vector3d axis() const { return Vector3d{ (*this)[1], (*this)[2], (*this)[3] }; }
       
        constexpr_ double& angle() { return (*this)[0]; }
        constexpr_ void axis(const Vector3d &ax) { (*this)[1] = ax.x(); (*this)[2] = ax.y(); (*this)[3] = ax.z(); }

        constexpr_ Angle_axis& normalize();
        constexpr_ Angle_axis& wrap_to_pi();
        constexpr_ Angle_axis& wrap_to_2pi();
        
        constexpr_ Vector3d rotate(const Vector3d &v) const;

        constexpr_ Quaternion to_quat() const;
        constexpr_ Euler_angles to_ea() const;
        constexpr_ Matrix3x3 to_rotmat() const;

        constexpr static Angle_axis eye();


    };

    constexpr_ Angle_axis normalize(Angle_axis aa);
    constexpr_ Angle_axis wrap_to_pi(Angle_axis aa);
    constexpr_ Angle_axis wrap_to_2pi(Angle_axis aa);

    constexpr_ Angle_axis time_derivative(Angle_axis aa, const Vector3d &omega);


    struct Wind_angles : std::array<double, 2>
    {
        //
        // Wind angles (angle of attack, angle of sideslip) [rad], 
        // defining the rotation of a body around the wind axes
        // generated by its true airspeed vector (vtas).
        //

        using base_type = std::array<double, 2>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Wind_angles() : base_type{ 0., 0. } {}
        constexpr Wind_angles(double aoa, double aos);
        constexpr_ explicit Wind_angles(const Vector3d &vtas);

        constexpr const double& aoa() const { return (*this)[0]; }
        constexpr const double& aos() const { return (*this)[1]; }

        constexpr_ double& aoa() { return (*this)[0]; }
        constexpr_ double& aos() { return (*this)[1]; }

        constexpr_ Wind_angles& wrap_to_pi();
        constexpr_ Wind_angles& wrap_to_2pi();

        constexpr_ Vector3d rotate(const Vector3d &v) const;
        
        constexpr_ Matrix3x3 to_rotmat() const;
        constexpr_ Vector3d to_vtas(double tas = 1.) const;
        
        constexpr static Wind_angles zeros();

        constexpr_ pure_function Wind_angles& operator=(double val);
        constexpr_ pure_function Wind_angles& operator*=(double val);
        constexpr_ pure_function Wind_angles& operator/=(double val);


    };

    constexpr_ Wind_angles wrap_to_pi(Wind_angles wa);
    constexpr_ Wind_angles wrap_to_2pi(Wind_angles wa);

    constexpr_ Wind_angles time_derivative(const Wind_angles &wa, const Vector3d &vtasdot, double tas);

    constexpr pure_function Wind_angles operator*(const Wind_angles &lhs, double val);
    constexpr pure_function Wind_angles operator*(double val, const Wind_angles &lhs);
    constexpr pure_function Wind_angles operator/(const Wind_angles &lhs, double val);


    //
    // non-member conversion algorithms
    //

    constexpr_ Quaternion ea2quat(const Euler_angles &ea);
    constexpr_ Quaternion rotmat2quat(const Matrix3x3 &T);
    constexpr_ Quaternion angax2quat(Angle_axis aa);
    
    constexpr_ Euler_angles quat2ea(const Quaternion &q);
    constexpr_ Euler_angles rotmat2ea(const Matrix3x3 &T);
    constexpr_ Euler_angles angax2ea(Angle_axis aa);

    constexpr_ Matrix3x3 quat2rotmat(const Quaternion &q);
    constexpr_ Matrix3x3 ea2rotmat(const Euler_angles &ea);
    constexpr_ Matrix3x3 angax2rotmat(Angle_axis aa);
    constexpr_ Matrix3x3 pair2rotmat(Vector3d v1, Vector3d v0);
    
    constexpr_ Angle_axis quat2angax(Quaternion q);
    constexpr_ Angle_axis ea2angax(const Euler_angles &ea);
    constexpr_ Angle_axis rotmat2angax(const Matrix3x3 &T);

    constexpr_ Wind_angles vtas2wa(const Vector3d &vtas);
    constexpr_ Vector3d wa2vtas(const Wind_angles &wa, double tas);
    constexpr_ Matrix3x3 wa2rotmat(const Wind_angles &wa);


    //
    // handy conversion wrappers (Quaternion-Euler_angles-Matrix3x3-Angle_axis)
    //

    template<typename RotPrimitive>
    constexpr_ Quaternion to_quat(const RotPrimitive &rp)
    {
        return rp.to_quat();
    }

    constexpr const Quaternion& to_quat(const Quaternion &q)
    {
        return q;
    }

    template<typename RotPrimitive>
    constexpr_ Euler_angles to_ea(const RotPrimitive &rp)
    {
        return rp.to_ea();
    }

    constexpr const Euler_angles& to_ea(const Euler_angles &ea)
    {
        return ea;
    }

    template<typename RotPrimitive>
    constexpr_ Matrix3x3 to_rotmat(const RotPrimitive &rp)
    {
        return rp.to_rotmat();
    }

    constexpr const Matrix3x3& to_rotmat(const Matrix3x3 &rm)
    {
        return rm;
    }

    template<typename RotPrimitive>
    constexpr_ Angle_axis to_angax(const RotPrimitive &rp)
    {
        return rp.to_angax();
    }

    constexpr const Angle_axis& to_angax(const Angle_axis &aa)
    {
        return aa;
    }


    //
    // handy rotation wrapper
    //

    template<typename RotPrimitive>
    constexpr Vector3d rotate(const RotPrimitive &rp, const Vector3d &v)
    {
        return rp.rotate(v);
    }

    constexpr Vector3d rotate(const Matrix3x3 &T, const Vector3d &v)
    {
        return T * v;
    }


    //
    // io
    //

    std::ostream& operator<<(std::ostream &os, const Quaternion &q);
    std::istream& operator<<(std::istream &is, Quaternion &q);

    std::ostream& operator<<(std::ostream &os, const Euler_angles &ea);
    std::istream& operator<<(std::istream &is, Euler_angles &ea);

    std::ostream& operator<<(std::ostream &os, const Angle_axis &aa);
    std::istream& operator<<(std::istream &is, Angle_axis &aa);

    std::ostream& operator<<(std::ostream &os, const Wind_angles &wa);
    std::istream& operator<<(std::istream &is, Wind_angles &wa);


}


// macro cleanup
#undef constexpr_
#undef pure_function


#endif


// implementation header
#ifndef _TR7_HEADER_ONLY
#include "tr7/base/details/rotation_primitives_impl.h"
#endif
