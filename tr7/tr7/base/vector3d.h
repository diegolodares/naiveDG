#ifndef _TR7_BASE_VECTOR3D_H_
#define _TR7_BASE_VECTOR3D_H_
//#pragma once --> NEVER!!


#include <iostream>
#include <stdexcept>
#include <vector>


#include "tr7/tr7math.h"


//
// Defines the typical 3 x 1 array of doubles.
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

    template<typename T, std::size_t Rank>
    class Marray;


    struct Vector3d : std::array<double, 3>
    {
        //
        // 3D Vector [x; y; z], and its algebra
        //

        using base_type = std::array<double, 3>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Vector3d() : base_type{} {}
        constexpr Vector3d(double x, double y, double z);
        constexpr explicit Vector3d(double val);
        constexpr_ explicit Vector3d(const base_type &arr);
        explicit Vector3d(const std::vector<double> &v) noexcept(false);

        constexpr const double& x() const { return (*this)[0]; }
        constexpr const double& y() const { return (*this)[1]; }
        constexpr const double& z() const { return (*this)[2]; }

        constexpr_ double& x() { return (*this)[0]; }
        constexpr_ double& y() { return (*this)[1]; }
        constexpr_ double& z() { return (*this)[2]; }

        constexpr_ Vector3d& normalize();
        constexpr_ Vector3d& norm(double val);
        constexpr_ Vector3d& longitude(double val);
        constexpr_ Vector3d& latitude(double val);
        constexpr_ Vector3d& polar_radius(double val);
        constexpr_ Vector3d& azimuth(double val);
        constexpr_ Vector3d& height(double val);

        constexpr_ double norm() const;
        constexpr_ double safe_norm(double tol = tr7::eps) const;
        constexpr_ double longitude() const;
        constexpr_ double latitude() const;
        constexpr_ double polar_radius() const;
        constexpr_ double azimuth() const;
        constexpr double height() const;

        constexpr static Vector3d zeros();
        constexpr static Vector3d ones();
        constexpr_ static Vector3d spherical(double norm, double longitude, double latitude);
        constexpr_ static Vector3d polar(double polar_radius, double azimuth, double height);

        constexpr_ pure_function Vector3d& operator+=(const Vector3d &other);
        constexpr_ pure_function Vector3d& operator-=(const Vector3d &other);
        constexpr_ pure_function Vector3d& operator*=(const Vector3d &other);
        constexpr_ pure_function Vector3d& operator/=(const Vector3d &other);

        constexpr_ pure_function Vector3d& operator=(double val);
        constexpr_ pure_function Vector3d& operator+=(double val);
        constexpr_ pure_function Vector3d& operator-=(double val);
        constexpr_ pure_function Vector3d& operator*=(double val);
        constexpr_ pure_function Vector3d& operator/=(double val);

        constexpr_ pure_function Vector3d& operator=(const base_type &arr);


    };

    constexpr_ Vector3d normalize(Vector3d arg);
    constexpr_ double norm(const Vector3d &arg);
    constexpr_ double safe_norm(const Vector3d &arg, double tol = tr7::eps);
    constexpr_ double longitude(const Vector3d &arg);
    constexpr_ double latitude(const Vector3d &arg);
    constexpr_ double polar_radius(const Vector3d &arg);
    constexpr_ double azimuth(const Vector3d &arg);
    constexpr double height(const Vector3d &arg);

    constexpr_ double angle(const Vector3d &lhs, const Vector3d &rhs);
    constexpr double dot(const Vector3d &lhs, const Vector3d &rhs);
    constexpr Vector3d cross(const Vector3d &lhs, const Vector3d &rhs);
    constexpr_ double distance(const Vector3d &lhs, const Vector3d &rhs);
    constexpr_ Vector3d sqrt(const Vector3d &arg);
    constexpr_ Vector3d abs(const Vector3d &arg);
    constexpr double sum(const Vector3d &arg);

    constexpr pure_function Vector3d operator+(const Vector3d &lhs, const Vector3d &rhs);
    constexpr pure_function Vector3d operator-(const Vector3d &rhs);
    constexpr pure_function Vector3d operator-(const Vector3d &lhs, const Vector3d &rhs);
    constexpr pure_function Vector3d operator*(const Vector3d &lhs, const Vector3d &rhs);
    constexpr pure_function Vector3d operator/(const Vector3d &lhs, const Vector3d &rhs);

    constexpr pure_function Vector3d operator+(const Vector3d &lhs, double val);
    constexpr pure_function Vector3d operator+(double val, const Vector3d &rhs);
    constexpr pure_function Vector3d operator-(const Vector3d &lhs, double val);
    constexpr pure_function Vector3d operator-(double val, const Vector3d &rhs);
    constexpr pure_function Vector3d operator*(const Vector3d &lhs, double val);
    constexpr pure_function Vector3d operator*(double val, const Vector3d &rhs);
    constexpr pure_function Vector3d operator/(const Vector3d &lhs, double val);
    constexpr pure_function Vector3d operator/(double val, const Vector3d &rhs);

    std::ostream& operator<<(std::ostream &os, const Vector3d &v);
    std::istream& operator>>(std::istream &is, Vector3d &v);


}


// macro cleanup
#undef constexpr_
#undef pure_function


#endif


// implementation header
#ifndef _TR7_HEADER_ONLY
#include "tr7/base/details/vector3d_impl.h"
#endif