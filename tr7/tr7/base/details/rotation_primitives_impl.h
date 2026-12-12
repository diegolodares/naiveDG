#pragma once


#include "tr7/tr7units.h"


//
// tr7::Quaternion, tr7::Euler_angles, tr7::Angle_axis and tr7::Wind_angles 
// implementation header, #included by "tr7/base/rotation_primitives.h"
//


#ifdef _MSC_VER
// Visual Studio 2015 does not have a complete support of constexpr (for example, when using <cmath> functions)
#define constexpr_variable const
#define constexpr_ inline
#else
#define constexpr_variable constexpr
#define constexpr_ constexpr
#endif


namespace tr7
{

    //
    // some numerical constants that govern the algorithms
    //

    namespace tr7details
    {
        constexpr double SLERP_DOT_THRESHOLD{ 0.9995 };
        constexpr double GYLOCK_PITCH_TOL_DEG{ 0.001 };
        constexpr_variable double GYLOCK_PITCH_ZONE{ std::cos(tr7::deg2rad(GYLOCK_PITCH_TOL_DEG)) };
    }


    //
    // Quaternion impl
    //

    constexpr Quaternion::Quaternion(double w, double x, double y, double z) : base_type{ w, x, y, z } {}

    constexpr Quaternion::Quaternion(double real, const Vector3d &imag) : Quaternion{ real, imag.x(), imag.y(), imag.z() } {}

    constexpr_ Quaternion::Quaternion(const Euler_angles &ea) : Quaternion(ea2quat(ea)) {}

    constexpr_ Quaternion::Quaternion(const Matrix3x3 &T) : Quaternion(rotmat2quat(T)) {}

    constexpr_ Quaternion::Quaternion(const Angle_axis &aa) : Quaternion(angax2quat(aa)) {}
  
    constexpr_ Quaternion& Quaternion::normalize()
    {
        return *this /= safe_norm();
    }

    constexpr_ double Quaternion::norm() const
    {
        return std::sqrt(w() * w() + x() * x() + y() * y() + z() * z());
    }

    constexpr_ double Quaternion::safe_norm(double tol) const
    {
        return std::max(norm(), tol);
    }

    constexpr Quaternion Quaternion::c() const
    {
        return Quaternion{ w(), -x(), -y(), -z() };
    }

    constexpr Vector3d Quaternion::imag() const
    {
        return Vector3d{ x(), y(), z() };
    }

    constexpr_ double Quaternion::lig_error() const
    {
        const auto n{ norm() };
        return 1.0 - n * n;
    }

    constexpr_ Vector3d Quaternion::rotate(const Vector3d &v) const
    {
        const auto im{ imag() };
        return v + 2. * cross(im, w() * v + cross(im, v));
    }

    constexpr_ Euler_angles Quaternion::to_ea() const
    {
        return quat2ea(*this);
    }

    constexpr_ Matrix3x3 Quaternion::to_rotmat() const
    {
        return quat2rotmat(*this);
    }

    constexpr_ Angle_axis Quaternion::to_angax() const
    {
        return quat2angax(*this);
    }

    constexpr Quaternion Quaternion::zeros()
    {
        return Quaternion{};
    }

    constexpr Quaternion Quaternion::eye()
    {
        return Quaternion{ 1., 0., 0., 0. };
    }

    constexpr_ Quaternion& Quaternion::operator+=(const Quaternion &other)
    {
        w() += other.w();
        x() += other.x();
        y() += other.y();
        z() += other.z();
        return *this;
    }
    
    constexpr_ Quaternion& Quaternion::operator-=(const Quaternion &other)
    {
        w() -= other.w();
        x() -= other.x();
        y() -= other.y();
        z() -= other.z();
        return *this;
    }
    
    constexpr_ Quaternion& Quaternion::operator*=(const Quaternion &other)
    {
        Quaternion self{ *this };

        w() = self.w() * other.w() - (self.x() * other.x() + self.y() * other.y() + self.z() * other.z());
        x() = self.w() * other.x() + other.w() * self.x() + self.y() * other.z() - other.y() * self.z();
        y() = self.w() * other.y() + other.w() * self.y() + self.z() * other.x() - other.z() * self.x();
        z() = self.w() * other.z() + other.w() * self.z() + self.x() * other.y() - other.x() * self.y();
        return *this;
    }

    constexpr_ Quaternion& Quaternion::operator/=(const Quaternion &other)
    {
        // quaternion division: p / q = q^{-1} * p
        return *this = inv(other) * (*this);
    }

    constexpr_ Quaternion& Quaternion::operator=(double val)
    {
        w() = val;
        return *this;
    }

    constexpr_ Quaternion& Quaternion::operator+=(double val)
    {
        w() += val;
        return *this;
    }

    constexpr_ Quaternion& Quaternion::operator-=(double val)
    {
        w() -= val;
        return *this;
    }

    constexpr_ Quaternion& Quaternion::operator*=(double val)
    {
        w() *= val;
        x() *= val;
        y() *= val;
        z() *= val;
        return *this;
    }

    constexpr_ Quaternion& Quaternion::operator/=(double val)
    {
        const auto inv_val{ 1. / val };
        w() *= inv_val;
        x() *= inv_val;
        y() *= inv_val;
        z() *= inv_val;
        return *this;
    }


    constexpr_ Quaternion normalize(Quaternion q)
    {
        return q.normalize();
    }

    constexpr_ double norm(const Quaternion &q)
    {
        return q.norm();
    }

    constexpr_ double safe_norm(const Quaternion &q, double tol)
    {
        return q.safe_norm(tol);
    }

    constexpr Quaternion conjugate(const Quaternion &q)
    {
        return q.c();
    }

    constexpr Vector3d imag(const Quaternion &q)
    {
        return q.imag();
    }

    constexpr_ double lig_error(const Quaternion &q)
    {
        return q.lig_error();
    }

    constexpr_ Quaternion inv(const Quaternion &q)
    {
        const auto sn{ q.safe_norm() };
        return q.c() / sn / sn;
    }

    constexpr_ Quaternion time_derivative(Quaternion q, const Vector3d &omega)
    {
        // input omega has to be projected on body-axes
        return 0.5 * q.normalize() * Quaternion{ 0., omega };
    }

    constexpr_ Quaternion slerp(Quaternion q0, Quaternion q1, double t)
    {
        // Quaternion SLERP (spherical linear interpolation), algorithm from 
        // https://en.wikipedia.org/wiki/Slerp#Quaternion_Slerp
        //
        // SLERP(q0, q1, t) = q0 * (q0^{-1} * q1)^t = 
        //                  = (q0 * sin((1 - t) * theta_0) + q1 * sin(t * theta_0)) / sin(theta_0),  with theta_0 = acos(dot_product(q0, q1))
        //

        q0.normalize();
        q1.normalize();

        auto dot = q0.w() * q1.w() + q0.x() * q1.x() + q0.y() * q1.y() + q0.z() * q1.z();

        // If the dot product is negative, SLERP won't take
        // the shorter path. Note that q1 and -q1 are equivalent when
        // the negation is applied to all four components. Fix by 
        // reversing one quaternion.
        if (dot < 0.0) {
            q1 = -q1;
            dot = -dot;
        }


        if (dot >= tr7details::SLERP_DOT_THRESHOLD) {
            // If the inputs are too close for comfort, apply LERP (linear interpolation)
            return normalize(q0 + t * (q1 - q0));
        }

        const auto theta_0 = std::acos(dot);
        const auto sin_theta_0 = std::sin(theta_0);

        const auto theta = theta_0 * t;
        const auto sin_theta = std::sin(theta);

        const auto s0 = std::cos(theta) - dot * sin_theta / sin_theta_0;
        const auto s1 = sin_theta / sin_theta_0;

        return (s0 * q0) + (s1 * q1);

    }

    constexpr_ Quaternion lerp(Quaternion q0, Quaternion q1, double t)
    {
        q0.normalize();
        q1.normalize();
        return normalize(q0 + t * (q1 - q0));
    }

    constexpr Quaternion operator+(const Quaternion &lhs, const Quaternion &rhs)
    {
        return Quaternion{ lhs.w() + rhs.w(),
            lhs.x() + rhs.x(),
            lhs.y() + rhs.y(),
            lhs.z() + rhs.z() };
    }

    constexpr Quaternion operator-(const Quaternion &rhs)
    {
        return Quaternion{ -rhs.w(), -rhs.x(), -rhs.y(), -rhs.z() };
    }

    constexpr Quaternion operator-(const Quaternion &lhs, const Quaternion &rhs)
    {
        return Quaternion{ lhs.w() - rhs.w(),
            lhs.x() - rhs.x(),
            lhs.y() - rhs.y(),
            lhs.z() - rhs.z() };
    }

    constexpr Quaternion operator*(const Quaternion &lhs, const Quaternion &rhs)
    {
#ifdef _MSC_VER
        return Quaternion{ lhs.w() * rhs.w() - (lhs.x() * rhs.x() + lhs.y() * rhs.y() + lhs.z() * rhs.z()),
                           lhs.w() * rhs.x() + rhs.w() * lhs.x() + lhs.y() * rhs.z() - rhs.y() * lhs.z(),
                           lhs.w() * rhs.y() + rhs.w() * lhs.y() + lhs.z() * rhs.x() - rhs.z() * lhs.x(),
                           lhs.w() * rhs.z() + rhs.w() * lhs.z() + lhs.x() * rhs.y() - rhs.x() * lhs.y() };
#else
        return Quaternion{ lhs } *= rhs;
#endif

    }

    constexpr_ Quaternion operator/(Quaternion lhs, const Quaternion &rhs)
    {
        // quaternion division: p / q = q^{-1} * p
        return inv(rhs) * lhs;
    }

    constexpr Quaternion operator+(const Quaternion &lhs, double val)
    {
        return Quaternion{ lhs.w() + val, lhs.x(), lhs.y(), lhs.z() };
    }

    constexpr Quaternion operator+(double val, const Quaternion &rhs)
    {
        return Quaternion{ val + rhs.w(), rhs.x(), rhs.y(), rhs.z() };
    }

    constexpr Quaternion operator-(const Quaternion &lhs, double val)
    {
        return Quaternion{ lhs.w() - val, lhs.x(), lhs.y(), lhs.z() };
    }

    constexpr Quaternion operator-(double val, const Quaternion &rhs)
    {
        return Quaternion{ val - rhs.w(), -rhs.x(), -rhs.y(), -rhs.z() };
    }

    constexpr Quaternion operator*(const Quaternion &lhs, double val)
    {
        return Quaternion{ lhs.w() * val, lhs.x() * val, lhs.y() * val, lhs.z() * val };
    }

    constexpr Quaternion operator*(double val, const Quaternion &rhs)
    {
        return Quaternion{ val * rhs.w(), val * rhs.x(), val * rhs.y(), val * rhs.z() };
    }

    constexpr Quaternion operator/(const Quaternion &lhs, double val)
    {
#ifndef _MSC_VER
        const auto inv_val{ 1. / val };
        return Quaternion{ lhs.w() * inv_val, lhs.x() * inv_val, lhs.y() * inv_val, lhs.z() * inv_val };
#else
        return Quaternion{ lhs.w() / val, lhs.x() / val, lhs.y() / val, lhs.z() / val };
#endif
    }

    constexpr_ Quaternion operator/(double val, const Quaternion &rhs)
    {
        return val * inv(rhs);
    }


    //
    // Euler_angles impl
    //

    constexpr Euler_angles::Euler_angles(double yaw, double pitch, double roll) : base_type{ yaw, pitch, roll } {}

    constexpr Euler_angles::Euler_angles(double val) : base_type{ val, val, val } {}

    constexpr_ Euler_angles::Euler_angles(const Quaternion &q) : Euler_angles(quat2ea(q)) {}

    constexpr_ Euler_angles::Euler_angles(const Matrix3x3 &T) : Euler_angles(rotmat2ea(T)) {}

    constexpr_ Euler_angles::Euler_angles(const Angle_axis &aa) : Euler_angles(angax2ea(aa)) {}

    constexpr_ Euler_angles& Euler_angles::wrap_to_pi()
    {
        yaw()   = tr7::wrap_to_pi(yaw());
        pitch() = tr7::wrap_to_pi(pitch());
        roll()  = tr7::wrap_to_pi(roll());
        return *this;
    }

    constexpr_ Euler_angles& Euler_angles::wrap_to_2pi()
    {
        yaw()   = tr7::wrap_to_2pi(yaw());
        pitch() = tr7::wrap_to_2pi(pitch());
        roll()  = tr7::wrap_to_2pi(roll());
        return *this;
    }

    constexpr_ Vector3d Euler_angles::rotate(const Vector3d &v) const
    {
        return ea2quat(*this).rotate(v);
    }

    constexpr_ Quaternion Euler_angles::to_quat() const
    {
        return ea2quat(*this);
    }

    constexpr_ Matrix3x3 Euler_angles::to_rotmat() const
    {
        return ea2rotmat(*this);
    }

    constexpr_ Angle_axis Euler_angles::to_angax() const
    {
        return ea2angax(*this);
    }

    constexpr Euler_angles Euler_angles::zeros()
    {
        return Euler_angles{};
    }

    constexpr_ Euler_angles& Euler_angles::operator=(double val)
    {
        yaw() = val;
        pitch() = val;
        roll() = val;
        return *this;
    }

    constexpr_ Euler_angles& Euler_angles::operator*=(double val)
    {
        yaw() *= val;
        pitch() *= val;
        roll() *= val;
        return *this;
    }

    constexpr_ Euler_angles& Euler_angles::operator/=(double val)
    {
        const auto inv_val{ 1. / val };
        yaw() *= inv_val;
        pitch() *= inv_val;
        roll() *= inv_val;
        return *this;
    }


    constexpr_ Euler_angles wrap_to_pi(Euler_angles ea)
    {
        return ea.wrap_to_pi();
    }

    constexpr_ Euler_angles wrap_to_2pi(Euler_angles ea)
    {
        return ea.wrap_to_2pi();
    }

    constexpr_ Euler_angles time_derivative(const Euler_angles &ea, const Vector3d &omega)
    {
        // input omega has to be projected on body-axes
        const auto sphi{ std::sin(ea.roll()) };
        const auto cphi{ std::cos(ea.roll()) };
        const auto omlat{ omega.y() * sphi + omega.z() * cphi };

        return Euler_angles{ omlat / std::cos(ea.pitch()),
                             omega.y() * cphi - omega.z() * sphi,
                             omega.x() + omlat * std::tan(ea.pitch()) };
    }
    
    constexpr Euler_angles operator*(const Euler_angles &lhs, double val)
    {
        return Euler_angles{ lhs.yaw() * val, lhs.pitch() * val, lhs.roll() * val };
    }

    constexpr Euler_angles operator*(double val, const Euler_angles &rhs)
    {
        return Euler_angles{ val * rhs.yaw(), val * rhs.pitch(), val * rhs.roll() };
    }

    constexpr Euler_angles operator/(const Euler_angles &lhs, double val)
    {
#ifndef _MSC_VER
        const auto inv_val{ 1. / val };
        return Euler_angles{ lhs.yaw() * inv_val, lhs.pitch() * inv_val, lhs.roll() * inv_val };
#else
        return Euler_angles{ lhs.yaw() / val, lhs.pitch() / val, lhs.roll() / val };
#endif
    }


    //
    // Angle_axis impl
    //

    constexpr Angle_axis::Angle_axis(double angle, double x, double y, double z) : base_type{ angle, x, y, z } {}

    constexpr Angle_axis::Angle_axis(double angle, const Vector3d &axis) : Angle_axis{ angle, axis.x(), axis.y(), axis.z() } {}

    constexpr_ Angle_axis::Angle_axis(const Quaternion &q) : Angle_axis(quat2angax(q)) {}

    constexpr_ Angle_axis::Angle_axis(const Euler_angles &ea) : Angle_axis(ea2angax(ea)) {}

    constexpr_ Angle_axis::Angle_axis(const Matrix3x3 &T) : Angle_axis(rotmat2angax(T)) {}

    constexpr_ Angle_axis& Angle_axis::wrap_to_pi()
    {
        angle() = tr7::wrap_to_pi(angle());
        return *this;
    }

    constexpr_ Angle_axis& Angle_axis::wrap_to_2pi()
    {
        angle() = tr7::wrap_to_2pi(angle());
        return *this;
    }

    constexpr_ Angle_axis& Angle_axis::normalize()
    {
        axis(axis().normalize());
        return *this;
    }

    constexpr_ Vector3d Angle_axis::rotate(const Vector3d &v) const
    {
        const auto ax{ axis().normalize() };
        return v + cross(ax, std::sin(angle()) * v + (1. - std::cos(angle())) * cross(ax, v));
    }

    constexpr_ Quaternion Angle_axis::to_quat() const
    {
        return angax2quat(*this);
    }

    constexpr_ Euler_angles Angle_axis::to_ea() const
    {
        return angax2ea(*this);
    }

    constexpr_ Matrix3x3 Angle_axis::to_rotmat() const
    {
        return angax2rotmat(*this);
    }

    constexpr Angle_axis Angle_axis::eye()
    {
        return Angle_axis{ 0., 1., 0., 0. };
    }


    constexpr_ Angle_axis normalize(Angle_axis aa)
    {
        return aa.normalize();
    }

    constexpr_ Angle_axis wrap_to_pi(Angle_axis aa)
    {
        return aa.wrap_to_pi();
    }

    constexpr_ Angle_axis wrap_to_2pi(Angle_axis aa)
    {
        return aa.wrap_to_2pi();
    }

    constexpr_ Angle_axis time_derivative(Angle_axis aa, const Vector3d &omega)
    {
        // input omega has to be projected on body-axes
        const auto ax{ aa.axis().normalize() };
        return Angle_axis{ dot(omega, ax), cross(omega, ax) };
    }


    //
    // Wind_angles impl
    //

    constexpr Wind_angles::Wind_angles(double aoa, double aos) : base_type{ aoa, aos } {}

    constexpr_ Wind_angles::Wind_angles(const Vector3d &vtas) : Wind_angles(vtas2wa(vtas)) {}

    constexpr_ Wind_angles& Wind_angles::wrap_to_pi()
    {
        aoa() = tr7::wrap_to_pi(aoa());
        aos() = tr7::wrap_to_pi(aos());
        return *this;
    }

    constexpr_ Wind_angles& Wind_angles::wrap_to_2pi()
    {
        aoa() = tr7::wrap_to_2pi(aoa());
        aos() = tr7::wrap_to_2pi(aos());
        return *this;
    }

    constexpr_ Vector3d Wind_angles::rotate(const Vector3d &v) const
    {
        return wa2rotmat(*this) * v;
    }

    constexpr_ Matrix3x3 Wind_angles::to_rotmat() const
    {
        return wa2rotmat(*this);
    }

    constexpr_ Vector3d Wind_angles::to_vtas(double tas) const
    {
        return wa2vtas(*this, tas);
    }

    constexpr Wind_angles Wind_angles::zeros()
    {
        return Wind_angles{ 0., 0. };
    }

    constexpr_ Wind_angles& Wind_angles::operator=(double val)
    {
        aoa() = val;
        aos() = val;
        return *this;
    }

    constexpr_ Wind_angles& Wind_angles::operator*=(double val)
    {
        aoa() *= val;
        aos() *= val;
        return *this;
    }

    constexpr_ Wind_angles& Wind_angles::operator/=(double val)
    {
        aoa() /= val;
        aos() /= val;
        return *this;
    }


    constexpr_ Wind_angles wrap_to_pi(Wind_angles wa)
    {
        return wa.wrap_to_pi();
    }

    constexpr_ Wind_angles wrap_to_2pi(Wind_angles wa)
    {
        return wa.wrap_to_2pi();
    }

    constexpr_ Wind_angles time_derivative(const Wind_angles &wa, const Vector3d &vtasdot, double tas)
    {
        const auto vtas{ wa2vtas(wa, tas) };

        const auto &u{ vtas.x() };
        const auto &v{ vtas.y() };
        const auto &w{ vtas.z() };

        const auto &udot{ vtasdot.x() };
        const auto &vdot{ vtasdot.y() };
        const auto &wdot{ vtasdot.z() };

        const auto sgn_u{ std::copysign(1., u) };
        const auto vl2{ u * u + w * w };

        const auto alphadot{ (wdot * u - udot * w) /
            std::max(vl2, tr7::eps) };

        const auto betadot{ sgn_u * (vdot * vl2 - v * (udot * u + wdot * w)) /
            std::max(tas * tas * std::sqrt(vl2), tr7::eps) };

        return Wind_angles{ alphadot, betadot };

    }

    constexpr Wind_angles operator*(const Wind_angles &lhs, double val)
    {
        return Wind_angles{ lhs.aoa() * val, lhs.aos() * val };
    }

    constexpr Wind_angles operator*(double val, const Wind_angles &rhs)
    {
        return Wind_angles{ val * rhs.aoa(), val * rhs.aos() };
    }

    constexpr Wind_angles operator/(const Wind_angles &lhs, double val)
    {
        return Wind_angles{ lhs.aoa() / val, lhs.aos() / val };
    }


    //
    // non-member conversion algorithms
    //

    constexpr_ Quaternion ea2quat(const Euler_angles &ea)
    {
        // Unit quaternion from z-y-x (yaw-pitch-roll) 
        // Euler angle sequence [rad]
        const auto midy{ 0.5 * ea.yaw() };
        const auto midp{ 0.5 * ea.pitch() };
        const auto midr{ 0.5 * ea.roll() };

        const auto cy{ std::cos(midy) };
        const auto cp{ std::cos(midp) };
        const auto cr{ std::cos(midr) };

        const auto sy{ std::sin(midy) };
        const auto sp{ std::sin(midp) };
        const auto sr{ std::sin(midr) };

        return Quaternion{ cy * cp * cr + sy * sp * sr,
                           cy * cp * sr - sy * sp * cr,
                           cy * sp * cr + sy * cp * sr,
                           sy * cp * cr - cy * sp * sr };

    }
    
    constexpr_ Quaternion rotmat2quat(const Matrix3x3 &T)
    {
        // Unit quaternion from rotation matrix. Both 
        // input and result perform the same rotation:
        // x_o = T * x_r is the same as 
        // [0; x_o] = q * [0; x_r] * conjugate(q).
        // User can compile one of two common conversion 
        // algorithms.


// algorithm selection
#define SHEPPERD
//#define MOD_SHEPPERD

        // find max between trace and diagonal elements
        const double m[4] = { T.trace(), T.xx(), T.yy(), T.zz() };
        const auto b{ std::distance(m, std::max_element(m, m + 4)) };

        Quaternion q{ Quaternion::eye() };

#if defined SHEPPERD

        switch (b) {
        case 0:
            q.w() = 0.5 * std::sqrt(1. + m[0]);
            {
                auto d{ 0.25 / q.w() };
                q.x() = d * (T.zy() - T.yz());
                q.y() = d * (T.xz() - T.zx());
                q.z() = d * (T.yx() - T.xy());
            }
            break;

        case 1:
            q.x() = 0.5 * std::sqrt(1. + T.xx() - T.yy() - T.zz());
            {
                auto d{ 0.25 / q.x() };
                q.w() = d * (T.zy() - T.yz());
                q.y() = d * (T.xy() + T.yx());
                q.z() = d * (T.xz() + T.zx());
            }
            break;

        case 2:
            q.y() = 0.5 * std::sqrt(1. - T.xx() + T.yy() - T.zz());
            {
                auto d{ 0.25 / q.y() };
                q.w() = d * (T.xz() - T.zx());
                q.x() = d * (T.xy() + T.yx());
                q.z() = d * (T.yz() + T.zy());
            }
            break;

        default: // case 3
            q.z() = 0.5 * std::sqrt(1. - T.xx() - T.yy() + T.zz());
            {
                auto d{ 0.25 / q.z() };
                q.w() = d * (T.yx() - T.xy());
                q.x() = d * (T.xz() + T.zx());
                q.y() = d * (T.yz() + T.zy());
            }
            break;

        }

#undef SHEPPERD
#elif defined MOD_SHEPPERD

        switch (b) {
        case 0:
            q.w() = 1. + m[0];
            q.x() = T.zy() - T.yz();
            q.y() = T.xz() - T.zx();
            q.z() = T.yx() - T.xy();
            break;

        case 1:
            q.w() = T.zy() - T.yz();
            q.x() = 1. + T.xx() - T.yy() - T.zz();
            q.y() = T.xy() + T.yx();
            q.z() = T.xz() + T.zx();
            break;

        case 2:
            q.w() = T.xz() - T.zx();
            q.x() = T.xy() + T.yx();
            q.y() = 1. - T.xx() + T.yy() - T.zz();
            q.z() = T.yz() + T.zy();
            break;

        default: // case 3
            q.w() = T.yx() - T.xy();
            q.x() = T.xz() + T.zx();
            q.y() = T.yz() + T.zy();
            q.z() = 1. - T.xx() - T.yy() + T.zz();
            break;

        }

        q.normalize();

#undef MOD_SHEPPERD
#endif

        return q;

    }

    constexpr_ Quaternion angax2quat(Angle_axis aa)
    {
        // Unit quaternion from angles-axis pair [rad]
        const auto midTheta{ aa.angle() * 0.5 };

        return Quaternion{ std::cos(midTheta), aa.axis().norm(std::sin(midTheta)) };
    }

    constexpr_ Euler_angles quat2ea(const Quaternion &q)
    {
        // Euler angles in z-y-x sequence [rad] from 
        // unit quaternion (input quaternion does not 
        // need to be normalized).
        // User can compile one of the 3 most common
        // ways of handling gymbal lock.
        Euler_angles ea{ 0., 0., 0. };

        const auto n{ q.norm() };
        const auto two{ 2. / n / n };
        const auto sinp{ two * (q.w() * q.y() - q.z() * q.x()) };

        const auto gylock{ std::abs(sinp) > tr7details::GYLOCK_PITCH_ZONE };

        if (!gylock) {
            ea.pitch() = std::asin(sinp);
        }
        else {
            ea.pitch() = std::copysign(tr7::pi * 0.5, sinp);
        }

        const auto ww{ q.w() * q.w() };
        const auto xx{ q.x() * q.x() };
        const auto yy{ q.y() * q.y() };
        const auto zz{ q.z() * q.z() };


#define __YAW_ROLL ea.yaw()  = std::atan2(2. * (q.w() * q.z() + q.x() * q.y()), ww + xx - yy - zz); \
                   ea.roll() = std::atan2(2. * (q.w() * q.x() + q.y() * q.z()), ww - xx - yy + zz);


// algorithm selection
#define GYLOCK_STANDARD
//#define GYLOCK_ZERO_ROLL
//#define GYLOCK_ZERO_YAW


#ifdef GYLOCK_STANDARD
        
        __YAW_ROLL

#undef GYLOCK_STANDARD
#elif defined GYLOCK_ZERO_ROLL

        if (!gylock) {
            __YAW_ROLL
        }
        else {
            ea.roll() = 0.;
            ea.yaw() = std::atan2(std::copysign(2. * (q.y() * q.z() - q.w() * q.x()), sinp), ww - xx + yy - zz);
        }

#undef GYLOCK_ZERO_ROLL
#elif defined GYLOCK_ZERO_YAW

        if (!gylock) {
            __YAW_ROLL
        }
        else {
            ea.yaw()  = 0.;
            ea.roll() = std::atan2(std::copysign(2. * (q.x() * q.y() - q.w() * q.z()), sinp), ww - xx + yy - zz);
        }

#undef GYLOCK_ZERO_YAW
#endif
#undef __YAW_ROLL

        return ea.wrap_to_pi();

    }

    constexpr_ Euler_angles rotmat2ea(const Matrix3x3 &T)
    {
        // Euler angles in z-y-x sequence [rad] from 
        // rotation matrix.
        // User can compile one of the 3 most common
        // ways of handling gymbal lock.
        Euler_angles ea{ 0., 0., 0. };

        const auto sinp{ -T.zx() };

        const auto gylock{ std::abs(sinp) > tr7details::GYLOCK_PITCH_ZONE };

        if (!gylock) {
            ea.pitch() = std::asin(sinp);
        }
        else {
            ea.pitch() = std::copysign(tr7::pi * 0.5, sinp);
        }


#define __YAW_ROLL ea.yaw()  = std::atan2(T.yx(), T.xx()); \
                   ea.roll() = std::atan2(T.zy(), T.zz());


// algorithm selection
#define GYLOCK_STANDARD
//#define GYLOCK_ZERO_ROLL
//#define GYLOCK_ZERO_YAW


#ifdef GYLOCK_STANDARD

        __YAW_ROLL

#undef GYLOCK_STANDARD
#elif defined GYLOCK_ZERO_ROLL

        if (!gylock) {
            __YAW_ROLL
        }
        else {
            ea.roll() = 0.;
            ea.yaw() = std::atan2(std::copysign(T.yz(), sinp), T.yy());
        }

#undef GYLOCK_ZERO_ROLL
#elif defined GYLOCK_ZERO_YAW

        if (!gylock) {
            __YAW_ROLL
        }
        else {
            ea.yaw() = 0.;
            ea.roll() = std::atan2(std::copysign(T.xy(), sinp), T.yy());
        }

#undef GYLOCK_ZERO_YAW
#endif
#undef __YAW_ROLL

        return ea.wrap_to_pi();

    }

    constexpr_ Euler_angles angax2ea(Angle_axis aa)
    {
        // Euler angles in z-y-x sequence [rad] from 
        // angle-axis pair [rad].
        // User can compile one of the 3 most common
        // ways of handling gymbal lock.
        Euler_angles ea{ 0., 0., 0. };

        const auto ax{ aa.axis().normalize() };

        const auto c{ std::cos(aa.angle()) };
        const auto s{ std::sin(aa.angle()) };
        const auto C{ 1. - c };

        const auto xyC{ ax.x() * ax.y() * C };
        const auto xzC{ ax.x() * ax.z() * C };
        const auto yzC{ ax.y() * ax.z() * C };

        const auto xs{ ax.x() * s };
        const auto ys{ ax.y() * s };
        const auto zs{ ax.z() * s };

        const auto sinp{ -(xzC - ys) };

        const auto gylock{ std::abs(sinp) > tr7details::GYLOCK_PITCH_ZONE };

        if (!gylock) {
            ea.pitch() = std::asin(sinp);
        }
        else {
            ea.pitch() = std::copysign(tr7::pi * 0.5, sinp);
        }


#define __YAW_ROLL ea.yaw()  = std::atan2(xyC + zs, ax.x() * ax.x() * C + c); \
                   ea.roll() = std::atan2(yzC + xs, ax.z() * ax.z() * C + c);


        // algorithm selection
#define GYLOCK_STANDARD
        //#define GYLOCK_ZERO_ROLL
        //#define GYLOCK_ZERO_YAW


#ifdef GYLOCK_STANDARD

        __YAW_ROLL

#undef GYLOCK_STANDARD
#elif defined GYLOCK_ZERO_ROLL

        if (!gylock) {
            __YAW_ROLL
        }
        else {
            ea.roll() = 0.;
            ea.yaw() = std::atan2(std::copysign(yzC - xs, sinp), ax.y() * ax.y() * C + c);
        }

#undef GYLOCK_ZERO_ROLL
#elif defined GYLOCK_ZERO_YAW

        if (!gylock) {
            __YAW_ROLL
        }
        else {
            ea.yaw() = 0.;
            ea.roll() = std::atan2(std::copysign(xyC - zs, sinp), ax.y() * ax.y() * C + c);
        }

#undef GYLOCK_ZERO_YAW
#endif
#undef __YAW_ROLL

        return ea.wrap_to_pi();

    }

    constexpr_ Matrix3x3 quat2rotmat(const Quaternion &q)
    {
        // Rotation matrix from unit quaternion. Both 
        // input and result perform the same rotation:
        // x_o = T * x_r is the same as 
        // [0; x_o] = q * [0; x_r] * conjugate(q)
        const auto xx{ q.x() * q.x() };
        const auto yy{ q.y() * q.y() };
        const auto zz{ q.z() * q.z() };

        const auto two{ 2. / (q.w() * q.w() + xx + yy + zz) };

        const auto xx2{ two * xx };
        const auto yy2{ two * yy };
        const auto zz2{ two * zz };

        const auto wx2{ two * q.w() * q.x() };
        const auto wy2{ two * q.w() * q.y() };
        const auto wz2{ two * q.w() * q.z() };

        const auto xy2{ two * q.x() * q.y() };
        const auto xz2{ two * q.x() * q.z() };
        const auto yz2{ two * q.y() * q.z() };

        return Matrix3x3{ 1. - yy2 - zz2, xy2 - wz2, xz2 + wy2,
                          xy2 + wz2, 1. - xx2 - zz2, yz2 - wx2,
                          xz2 - wy2, yz2 + wx2, 1. - xx2 - yy2 };
    }

    constexpr_ Matrix3x3 ea2rotmat(const Euler_angles &ea)
    {
        // Rotation matrix from Euler angles 
        // in z-y-x sequence [rad]
        const auto cy{ std::cos(ea.yaw()) };
        const auto cp{ std::cos(ea.pitch()) };
        const auto cr{ std::cos(ea.roll()) };

        const auto sy{ std::sin(ea.yaw()) };
        const auto sp{ std::sin(ea.pitch()) };
        const auto sr{ std::sin(ea.roll()) };

        return Matrix3x3{ cp * cy, sr * sp * cy - cr * sy, cr * sp * cy + sr * sy,
                          cp * sy, sr * sp * sy + cr * cy, cr * sp * sy - sr * cy,
                          -sp, sr * cp, cr * cp };
    }

    constexpr_ Matrix3x3 angax2rotmat(Angle_axis aa)
    {
        // Rotation matrix from angle-axis pair [rad]
        const auto ax{ aa.axis().normalize() };

        const auto c{ std::cos(aa.angle()) };
        const auto s{ std::sin(aa.angle()) };
        const auto C{ 1. - c };

        const auto xyC{ ax.x() * ax.y() * C };
        const auto xzC{ ax.x() * ax.z() * C };
        const auto yzC{ ax.y() * ax.z() * C };

        const auto xs{ ax.x() * s };
        const auto ys{ ax.y() * s };
        const auto zs{ ax.z() * s };

        return Matrix3x3{ ax.x() * ax.x() * C + c, xyC - zs, xzC + ys,
                          xyC + zs, ax.y() * ax.y() * C + c, yzC - xs,
                          xzC - ys, yzC + xs, ax.z() * ax.z() * C + c };
    }

    constexpr_ Matrix3x3 pair2rotmat(Vector3d v1, Vector3d v0)
    {
        // Rotation matrix T such that v1 = T * v0

        v0.normalize();
        v1.normalize();

        const auto c_p1 = dot(v0, v1) + 1.0;

        if (!eq_fp(c_p1, 0.)) {
            v1 = cross(v0, v1);
            const auto E{ crossmat(v1) };

            return Matrix3x3::eye() + E + E * E / c_p1;
        }
        else {
             //v1 and v0 point in EXACTLY opposite directions, so:
             // * v1 comes from an arbitrary rotation of pi around any axis perpendicular to v0
             // * We get the perpendicular axis from the plane generated by v0(director versor)
            v1 = 0.;
            if (!eq_fp(v0.x(), 0.)) {
                v1.z() = 1. / std::sqrt(1. + v0.z() * v0.z() / std::max(v0.y() * v0.y(), tr7::eps * tr7::eps));
                v1.y() = -v0.z() / std::max(v0.y(), tr7::eps) * v1.z();
            }
            else {
                v1.x() = 1.;
            }

            const auto E{ crossmat(v1) };
            return Matrix3x3::eye() + 2 * E * E;

        }

    }

    constexpr_ Angle_axis quat2angax(Quaternion q)
    {
        // Angle-axis pair [rad] from unit quaternion
        q.normalize();

        return Angle_axis{ wrap_to_pi(2. * std::acos(q.w())), q.imag().normalize() };
    }

    constexpr_ Angle_axis ea2angax(const Euler_angles &ea)
    {
        // Angle-axis pair [rad] from Euler angles in
        // z-y-x sequence [rad]
        const auto midy{ 0.5 * ea.yaw() };
        const auto midp{ 0.5 * ea.pitch() };
        const auto midr{ 0.5 * ea.roll() };

        const auto cy{ std::cos(midy) };
        const auto cp{ std::cos(midp) };
        const auto cr{ std::cos(midr) };

        const auto sy{ std::sin(midy) };
        const auto sp{ std::sin(midp) };
        const auto sr{ std::sin(midr) };

        return Angle_axis{ wrap_to_pi(2. * std::acos(cy * cp * cr + sy * sp * sr)),
            normalize(Vector3d{ cy * cp * sr - sy * sp * cr,
                                cy * sp * cr + sy * cp * sr,
                                sy * cp * cr - cy * sp * sr }) };
    }

    constexpr_ Angle_axis rotmat2angax(const Matrix3x3 &T)
    {
        // Angle-axis pair [rad] from rotation matrix
        const auto zy_yz{ T.zy() - T.yz() };
        const auto xz_zx{ T.xz() - T.zx() };
        const auto yx_xy{ T.yx() - T.xy() };

        const auto den{ std::sqrt(zy_yz * zy_yz +
            xz_zx * xz_zx +
            yx_xy * yx_xy) };


        if (!eq_fp(den, 0.)) {

            return Angle_axis{ std::acos((T.trace() - 1.) / 2.),
                zy_yz / den,
                xz_zx / den,
                yx_xy / den };

        }
        else {
            // singularity found (angle = 0 or -180)
            if (T.is_eye()) {
                return Angle_axis::eye(); // T is the identity matrix, so angle = 0, arbitrary axis
            }

            // angle = -180, calculate axis
            const auto xx = (T.xx() + 1.) / 2.;
            const auto yy = (T.yy() + 1.) / 2.;
            const auto zz = (T.zz() + 1.) / 2.;
            const auto xy = (T.xy() + T.yx()) / 4.;
            const auto xz = (T.xz() + T.zx()) / 4.;
            const auto yz = (T.yz() + T.zy()) / 4.;
            std::remove_const_t<decltype(xx)> x{ 0. }, y{ 0. }, z{ 0. };

            if ((xx > yy) && (xx > zz)) {

                // T.xx() is the largest diagonal term
                if (xx > tr7::eps) {
                    x = std::sqrt(xx);
                    y = xy / x;
                    z = xz / x;
                }
                else {
                    x = 0.;
                    y = std::sqrt(0.5);
                    z = y;
                }

            }
            else if (yy > zz) {

                // T.yy() is the largest diagonal term
                if (yy > tr7::eps) {
                    y = std::sqrt(yy);
                    x = xy / y;
                    z = yz / y;
                }
                else {
                    x = std::sqrt(0.5);
                    y = 0.;
                    z = x;
                }

            }
            else {

                // T.zz() is the largest diagonal term so base result on this
                if (zz > tr7::eps) {
                    z = std::sqrt(zz);
                    x = xz / z;
                    y = yz / z;
                }
                else {
                    x = std::sqrt(0.5);
                    y = x;
                    z = 0.;

                }

            }
            return Angle_axis{ -tr7::pi, x, y, z }; // return 180 deg rotation

        }

    }

    constexpr_ Wind_angles vtas2wa(const Vector3d &vtas)
    {
        // Returns aos and aoa [rad] given the body-axes-projected 
        // true airspeed vector vtas
        if (norm(vtas) > eps) {
            const auto &u{ vtas.x() };
            const auto &v{ vtas.y() };
            const auto &w{ vtas.z() };

            const auto sgn_u{ std::copysign(1., u) };

            const auto salpha{ sgn_u * w };
            const auto calpha{ std::abs(u) };

            const auto sbeta{ v };
            const auto cbeta{ sgn_u * std::sqrt(u * u + w * w) };

            return Wind_angles{ std::atan2(salpha, calpha),
                tr7::wrap_to_pi(std::atan2(sbeta, cbeta)) };

        }
        else {
            return Wind_angles{ 0., 0. };
        }

    }

    constexpr_ Vector3d wa2vtas(const Wind_angles &wa, double tas = 1.)
    {
        // Returns the body-axes-projected true airspeed 
        // vector vtas given aoa, aos and tas (== norm(vtas))
        const auto cbeta{ std::cos(wa.aos()) };

        return Vector3d{ tas * cbeta * std::cos(wa.aoa()),
            tas * std::sin(wa.aos()),
            tas * cbeta * std::sin(wa.aoa()) };

    }

    constexpr_ Matrix3x3 wa2rotmat(const Wind_angles &wa)
    {
        // Provides the T_body2wind rotation 
        // matrix: x_windAxes = T_body2wind * x_bodyAxes

        const auto calpha{ std::cos(wa.aoa()) };
        const auto salpha{ std::sin(wa.aoa()) };

        const auto cbeta{ std::cos(wa.aos()) };
        const auto sbeta{ std::sin(wa.aos()) };

        return Matrix3x3{ calpha * cbeta, sbeta, salpha * cbeta,
                         -calpha * sbeta, cbeta, -salpha * sbeta,
                         -salpha, 0., calpha };
    }


    //
    // io
    //

    inline std::ostream &operator<<(std::ostream &os, const Quaternion &q)
    {
        os << q.w() << ' ' << q.x() << ' ' << q.y() << ' ' << q.z();
        return os;
    }

    inline std::istream& operator>>(std::istream &is, Quaternion &q)
    {
        is >> q.w() >> q.x() >> q.y() >> q.z();
        return is;
    }

    inline std::ostream &operator<<(std::ostream &os, const Euler_angles &ea)
    {
        os << ea.yaw() << ' ' << ea.pitch() << ' ' << ea.roll();
        return os;
    }

    inline std::istream& operator>>(std::istream &is, Euler_angles &ea)
    {
        is >> ea.yaw() >> ea.pitch() >> ea.roll();
        return is;
    }

    inline std::ostream &operator<<(std::ostream &os, const Angle_axis &aa)
    {
        os << aa.angle() << ' ' << aa.axis();
        return os;
    }

    inline std::istream& operator>>(std::istream &is, Angle_axis &aa)
    {
        is >> aa.angle() >> aa[1] >> aa[2] >> aa[3];
        return is;
    }

    inline std::ostream &operator<<(std::ostream &os, const Wind_angles &wa)
    {
        os << wa.aoa() << ' ' << wa.aos();
        return os;
    }

    inline std::istream& operator>>(std::istream &is, Wind_angles &wa)
    {
        is >> wa.aoa() >> wa.aos();
        return is;
    }


}


// macro cleanup
#undef constexpr_variable
#undef constexpr_

