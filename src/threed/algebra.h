#ifndef _NAIVEDG_ALGEBRA_H_
#define _NAIVEDG_ALGEBRA_H_
//#pragma once --> NEVER!!


#include "env.h"


//
// Classes to set up PDEs in three space dimensions:
//
//  * Vector3d: struct that represents a 3D vector and its algebra.
//  * Matrix3x3: struct that represents a 3 x 3 matrix and its algebra.
//
//  * Vector4d: struct that represents a 4D vector and its algebra.
//  * Matrix4x3: struct that represents a 4 x 3 matrix and its algebra.
//
//  * Vector5d: struct that represents a 5D vector and its algebra.
//  * Matrix5x3: struct that represents a 5 x 3 matrix and its algebra.
//
//  * Vector6d: struct that represents a 6D vector and its algebra.
//  * Matrix6x3: struct that represents a 6 x 3 matrix and its algebra.
//
//  * Vector7d: struct that represents a 7D vector and its algebra.
//  * Matrix7x3: struct that represents a 7 x 3 matrix and its algebra.
//
// NOTE: all these classes (except Vector3d and Matrix3x3, due to their
//       geometric significance), have the same structure, and have been
//       automatically generated with the Matlab script
//       "threed/generate_algebra/generate_algebra.m"
//


namespace naiveDG
{
    struct Vector3d : std::array<scalar, 3>
    {
        //
        // 3D Vector [x; y; z], and its algebra
        //

        using base_type = std::array<scalar, 3>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;

        using basis = std::tuple<Vector3d, Vector3d, Vector3d>;


        constexpr Vector3d();
        constexpr Vector3d(scalar x, scalar y, scalar z);
        constexpr explicit Vector3d(scalar val);
        constexpr_ explicit Vector3d(const base_type &arr);

        constexpr const scalar& x() const { return (*this)[0]; }
        constexpr const scalar& y() const { return (*this)[1]; }
        constexpr const scalar& z() const { return (*this)[2]; }

        constexpr_ scalar& x() { return (*this)[0]; }
        constexpr_ scalar& y() { return (*this)[1]; }
        constexpr_ scalar& z() { return (*this)[2]; }

        constexpr_ Vector3d& normalize();
        constexpr_ Vector3d& norm(scalar val);
        constexpr_ Vector3d& longitude(scalar val);
        constexpr_ Vector3d& latitude(scalar val);

        constexpr_ scalar norm() const;
        constexpr_ scalar safe_norm(scalar tol = eps) const;
        constexpr_ scalar longitude() const;
        constexpr_ scalar latitude() const;

        static constexpr Vector3d zeros();
        static constexpr Vector3d ones();
        static constexpr_ Vector3d spherical(scalar radius, scalar lon, scalar lat);
        static constexpr_ Vector3d polar(scalar polar_radius, scalar azimuth, scalar height);

        constexpr_ pure_function Vector3d& operator+=(const Vector3d &other);
        constexpr_ pure_function Vector3d& operator-=(const Vector3d &other);
        constexpr_ pure_function Vector3d& operator*=(const Vector3d &other);
        constexpr_ pure_function Vector3d& operator/=(const Vector3d &other);

        constexpr_ pure_function Vector3d& operator=(scalar val);
        constexpr_ pure_function Vector3d& operator+=(scalar val);
        constexpr_ pure_function Vector3d& operator-=(scalar val);
        constexpr_ pure_function Vector3d& operator*=(scalar val);
        constexpr_ pure_function Vector3d& operator/=(scalar val);

        constexpr_ pure_function Vector3d& operator=(const base_type &arr);


    };

    constexpr_ Vector3d normalize(Vector3d arg);
    constexpr_ scalar norm(const Vector3d &arg);
    constexpr_ scalar longitude(const Vector3d &arg);
    constexpr_ scalar latitude(const Vector3d &arg);

    constexpr_ scalar angle(const Vector3d &lhs, const Vector3d &rhs);
    constexpr scalar dot(const Vector3d &lhs, const Vector3d &rhs);
    constexpr Vector3d cross(const Vector3d &lhs, const Vector3d &rhs);
    constexpr_ scalar distance(const Vector3d &lhs, const Vector3d &rhs);
    constexpr_ Vector3d sqrt(const Vector3d &arg);
    constexpr_ Vector3d abs(const Vector3d &arg);
    constexpr scalar sum(const Vector3d &arg);

    constexpr pure_function Vector3d operator+(const Vector3d &lhs, const Vector3d &rhs);
    constexpr pure_function Vector3d operator-(const Vector3d &rhs);
    constexpr pure_function Vector3d operator-(const Vector3d &lhs, const Vector3d &rhs);
    constexpr pure_function Vector3d operator*(const Vector3d &lhs, const Vector3d &rhs);
    constexpr pure_function Vector3d operator/(const Vector3d &lhs, const Vector3d &rhs);

    constexpr pure_function Vector3d operator+(const Vector3d &lhs, scalar val);
    constexpr pure_function Vector3d operator+(scalar val, const Vector3d &rhs);
    constexpr pure_function Vector3d operator-(const Vector3d &lhs, scalar val);
    constexpr pure_function Vector3d operator-(scalar val, const Vector3d &rhs);
    constexpr pure_function Vector3d operator*(const Vector3d &lhs, scalar val);
    constexpr pure_function Vector3d operator*(scalar val, const Vector3d &rhs);
    constexpr_ pure_function Vector3d operator/(const Vector3d &lhs, scalar val);
    constexpr pure_function Vector3d operator/(scalar val, const Vector3d &rhs);

    std::ostream& operator<<(std::ostream &os, const Vector3d &rhs);
    std::istream& operator>>(std::istream &is, Vector3d &rhs);


    struct Matrix3x3 : std::array<scalar, 9>
    {
        //
        // 3 x 3 Matrix and its algebra, [xx, xy, xz; ...
        //                                yx, yy, yz; ...
        //                                zx, zy, zz]
        //

        using base_type = std::array<scalar, 9>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Matrix3x3();
        constexpr Matrix3x3(scalar xx, scalar xy, scalar xz,
                            scalar yx, scalar yy, scalar yz,
                            scalar zx, scalar zy, scalar zz);
        constexpr explicit Matrix3x3(scalar val);
        constexpr Matrix3x3(const Vector3d &row_x, const Vector3d &row_y, const Vector3d &row_z);
        constexpr_ explicit Matrix3x3(const base_type &arr);

        constexpr const scalar& xx() const { return (*this)[0]; }
        constexpr const scalar& yx() const { return (*this)[1]; }
        constexpr const scalar& zx() const { return (*this)[2]; }

        constexpr const scalar& xy() const { return (*this)[3]; }
        constexpr const scalar& yy() const { return (*this)[4]; }
        constexpr const scalar& zy() const { return (*this)[5]; }

        constexpr const scalar& xz() const { return (*this)[6]; }
        constexpr const scalar& yz() const { return (*this)[7]; }
        constexpr const scalar& zz() const { return (*this)[8]; }

        constexpr_ scalar& xx() { return (*this)[0]; }
        constexpr_ scalar& yx() { return (*this)[1]; }
        constexpr_ scalar& zx() { return (*this)[2]; }

        constexpr_ scalar& xy() { return (*this)[3]; }
        constexpr_ scalar& yy() { return (*this)[4]; }
        constexpr_ scalar& zy() { return (*this)[5]; }

        constexpr_ scalar& xz() { return (*this)[6]; }
        constexpr_ scalar& yz() { return (*this)[7]; }
        constexpr_ scalar& zz() { return (*this)[8]; }

        constexpr Matrix3x3 t() const;
        constexpr scalar trace() const;
        constexpr scalar determinant() const;

        constexpr_ bool is_orthogonal() const;
        constexpr_ bool is_rotmat() const;
        constexpr_ bool is_eye() const;

        static constexpr Matrix3x3 eye();
        static constexpr Matrix3x3 zeros();
        static constexpr Matrix3x3 ones();
        static constexpr Matrix3x3 columns(const Vector3d &col_x,
                                           const Vector3d &col_y,
                                           const Vector3d &col_z);

        constexpr pure_function const scalar& operator()(std::size_t i, std::size_t j) const;
        constexpr_ pure_function scalar& operator()(std::size_t i, std::size_t j);

        future_constexpr_ pure_function Matrix3x3& operator+=(const Matrix3x3 &other);
        future_constexpr_ pure_function Matrix3x3& operator-=(const Matrix3x3 &other);
        constexpr_ pure_function Matrix3x3& operator*=(const Matrix3x3 &other);

        future_constexpr_ pure_function Matrix3x3& operator=(scalar val);
        constexpr_ pure_function Matrix3x3& operator+=(scalar val);
        constexpr_ pure_function Matrix3x3& operator-=(scalar val);
        constexpr_ pure_function Matrix3x3& operator*=(scalar val);
        constexpr_ pure_function Matrix3x3& operator/=(scalar val);

        constexpr_ pure_function Matrix3x3& operator=(const base_type &arr);

    };

    constexpr Matrix3x3 transpose(const Matrix3x3 &rhs);

    constexpr_ Matrix3x3 inv(const Matrix3x3 &rhs);
    constexpr scalar dot(const Matrix3x3 &lhs, const Matrix3x3 &rhs);
    constexpr scalar sumsqr(const Matrix3x3 &arg);
    constexpr_ scalar sumabs(const Matrix3x3 &arg);
    constexpr_ Matrix3x3 sqrt(const Matrix3x3 &arg);
    constexpr_ Matrix3x3 abs(const Matrix3x3 &arg);

    constexpr pure_function Matrix3x3 operator+(const Matrix3x3 &lhs, const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 operator-(const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 operator-(const Matrix3x3 &lhs, const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 operator*(const Matrix3x3 &lhs, const Matrix3x3 &rhs);

    constexpr pure_function Matrix3x3 operator+(const Matrix3x3 &lhs, scalar val);
    constexpr pure_function Matrix3x3 operator+(scalar lhs, const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 operator-(const Matrix3x3 &lhs, scalar val);
    constexpr pure_function Matrix3x3 operator-(scalar lhs, const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 operator*(const Matrix3x3 &lhs, scalar val);
    constexpr pure_function Matrix3x3 operator*(scalar lhs, const Matrix3x3 &rhs);
    constexpr_ pure_function Matrix3x3 operator/(const Matrix3x3 &lhs, scalar val);

    std::ostream& operator<<(std::ostream &os, const Matrix3x3 &rhs);

    constexpr pure_function Vector3d operator*(const Matrix3x3 &lhs, const Vector3d &rhs);
    constexpr pure_function Vector3d operator*(const Vector3d &lhs, const Matrix3x3 &rhs);
    Vector3d linsolve(const Matrix3x3 &lhs, const Vector3d &rhs);
    Vector3d linsolve(const Vector3d &lhs, const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 outer(const Vector3d &lhs, const Vector3d &rhs);
    constexpr pure_function Matrix3x3 diag(const Vector3d &arg);
    constexpr pure_function Matrix3x3 crossmat(const Vector3d &v);


    struct Vector4d : std::array<scalar, 4>
    {
        //
        // 4-D vector and its algebra: [m; x; y; z].
        //

        using base_type = std::array<scalar, 4>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Vector4d();
        constexpr Vector4d(scalar m, scalar x, scalar y, scalar z);
        constexpr explicit Vector4d(scalar val);
        constexpr_ explicit Vector4d(const base_type &arr);

        constexpr const scalar& m() const { return (*this)[0]; }
        constexpr const scalar& x() const { return (*this)[1]; }
        constexpr const scalar& y() const { return (*this)[2]; }
        constexpr const scalar& z() const { return (*this)[3]; }

        constexpr_ scalar& m() { return (*this)[0]; }
        constexpr_ scalar& x() { return (*this)[1]; }
        constexpr_ scalar& y() { return (*this)[2]; }
        constexpr_ scalar& z() { return (*this)[3]; }

        constexpr_ Vector4d& normalize();
        constexpr_ Vector4d& norm(scalar val);

        constexpr_ scalar norm() const;
        constexpr_ scalar safe_norm(scalar tol = eps) const;

        static constexpr Vector4d zeros();
        static constexpr Vector4d ones();

        future_constexpr_ pure_function Vector4d& operator+=(const Vector4d &other);
        future_constexpr_ pure_function Vector4d& operator-=(const Vector4d &other);
        future_constexpr_ pure_function Vector4d& operator*=(const Vector4d &other);
        future_constexpr_ pure_function Vector4d& operator/=(const Vector4d &other);

        future_constexpr_ pure_function Vector4d& operator=(scalar val);
        constexpr_ pure_function Vector4d& operator+=(scalar val);
        constexpr_ pure_function Vector4d& operator-=(scalar val);
        constexpr_ pure_function Vector4d& operator*=(scalar val);
        constexpr_ pure_function Vector4d& operator/=(scalar val);

        constexpr_ pure_function Vector4d& operator=(const base_type &arr);


    };

    constexpr_ Vector4d normalize(Vector4d arg);
    constexpr_ scalar norm(const Vector4d &arg);
    constexpr scalar dot(const Vector4d &lhs, const Vector4d &rhs);
    constexpr_ Vector4d sqrt(const Vector4d &arg);
    constexpr_ Vector4d abs(const Vector4d &arg);

    constexpr pure_function Vector4d operator+(const Vector4d &lhs, const Vector4d &rhs);
    constexpr pure_function Vector4d operator-(const Vector4d &rhs);
    constexpr pure_function Vector4d operator-(const Vector4d &lhs, const Vector4d &rhs);
    constexpr pure_function Vector4d operator*(const Vector4d &lhs, const Vector4d &rhs);
    constexpr pure_function Vector4d operator/(const Vector4d &lhs, const Vector4d &rhs);

    constexpr pure_function Vector4d operator+(const Vector4d &lhs, scalar val);
    constexpr pure_function Vector4d operator+(scalar val, const Vector4d &rhs);
    constexpr pure_function Vector4d operator-(const Vector4d &lhs, scalar val);
    constexpr pure_function Vector4d operator-(scalar val, const Vector4d &rhs);
    constexpr pure_function Vector4d operator*(const Vector4d &lhs, scalar val);
    constexpr pure_function Vector4d operator*(scalar val, const Vector4d &rhs);
    constexpr_ pure_function Vector4d operator/(const Vector4d &lhs, scalar val);
    constexpr pure_function Vector4d operator/(scalar val, const Vector4d &rhs);

    std::ostream& operator<<(std::ostream &os, const Vector4d &rhs);


    struct Matrix4x3 : std::array<scalar, 12>
    {
        //
        // 4 x 3 matrix and its algebra: [m1, m2, m3; ...
        //                                x1, x2, x3; ...
        //                                y1, y2, y3; ...
        //                                z1, z2, z3]
        //

        using base_type = std::array<scalar, 12>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Matrix4x3();
        constexpr Matrix4x3(scalar m1, scalar m2, scalar m3,
                  scalar x1, scalar x2, scalar x3,
                  scalar y1, scalar y2, scalar y3,
                  scalar z1, scalar z2, scalar z3);
        constexpr explicit Matrix4x3(scalar val);
        constexpr_ explicit Matrix4x3(const base_type &arr);

        constexpr const scalar& m1() const { return (*this)[0]; }
        constexpr const scalar& x1() const { return (*this)[1]; }
        constexpr const scalar& y1() const { return (*this)[2]; }
        constexpr const scalar& z1() const { return (*this)[3]; }

        constexpr const scalar& m2() const { return (*this)[4]; }
        constexpr const scalar& x2() const { return (*this)[5]; }
        constexpr const scalar& y2() const { return (*this)[6]; }
        constexpr const scalar& z2() const { return (*this)[7]; }

        constexpr const scalar& m3() const { return (*this)[8]; }
        constexpr const scalar& x3() const { return (*this)[9]; }
        constexpr const scalar& y3() const { return (*this)[10]; }
        constexpr const scalar& z3() const { return (*this)[11]; }

        constexpr_ scalar& m1() { return (*this)[0]; }
        constexpr_ scalar& x1() { return (*this)[1]; }
        constexpr_ scalar& y1() { return (*this)[2]; }
        constexpr_ scalar& z1() { return (*this)[3]; }

        constexpr_ scalar& m2() { return (*this)[4]; }
        constexpr_ scalar& x2() { return (*this)[5]; }
        constexpr_ scalar& y2() { return (*this)[6]; }
        constexpr_ scalar& z2() { return (*this)[7]; }

        constexpr_ scalar& m3() { return (*this)[8]; }
        constexpr_ scalar& x3() { return (*this)[9]; }
        constexpr_ scalar& y3() { return (*this)[10]; }
        constexpr_ scalar& z3() { return (*this)[11]; }

        static constexpr Matrix4x3 zeros();
        static constexpr Matrix4x3 ones();

        constexpr pure_function const scalar& operator()(std::size_t i, std::size_t j) const;
        constexpr_ pure_function scalar& operator()(std::size_t i, std::size_t j);

        future_constexpr_ pure_function Matrix4x3& operator+=(const Matrix4x3 &other);
        future_constexpr_ pure_function Matrix4x3& operator-=(const Matrix4x3 &other);

        future_constexpr_ pure_function Matrix4x3& operator=(scalar val);
        constexpr_ pure_function Matrix4x3& operator+=(scalar val);
        constexpr_ pure_function Matrix4x3& operator-=(scalar val);
        constexpr_ pure_function Matrix4x3& operator*=(scalar val);
        constexpr_ pure_function Matrix4x3& operator/=(scalar val);

        constexpr_ pure_function Matrix4x3& operator=(const base_type &arr);


    };

    future_constexpr_ scalar sumsqr(const Matrix4x3 &arg);
    future_constexpr_ scalar sumabs(const Matrix4x3 &arg);
    constexpr scalar dot(const Matrix4x3 &lhs, const Matrix4x3 &rhs);
    constexpr_ Matrix4x3 sqrt(const Matrix4x3 &arg);
    constexpr_ Matrix4x3 abs(const Matrix4x3 &arg);

    constexpr pure_function Matrix4x3 operator+(const Matrix4x3 &lhs, const Matrix4x3 &rhs);
    constexpr pure_function Matrix4x3 operator-(const Matrix4x3 &rhs);
    constexpr pure_function Matrix4x3 operator-(const Matrix4x3 &lhs, const Matrix4x3 &rhs);

    constexpr pure_function Matrix4x3 operator+(const Matrix4x3 &lhs, scalar val);
    constexpr pure_function Matrix4x3 operator+(scalar val, const Matrix4x3 &rhs);
    constexpr pure_function Matrix4x3 operator-(const Matrix4x3 &lhs, scalar val);
    constexpr pure_function Matrix4x3 operator-(scalar val, const Matrix4x3 &rhs);
    constexpr pure_function Matrix4x3 operator*(const Matrix4x3 &lhs, scalar val);
    constexpr pure_function Matrix4x3 operator*(scalar val, const Matrix4x3 &rhs);
    constexpr_ pure_function Matrix4x3 operator/(const Matrix4x3 &lhs, scalar val);

    std::ostream& operator<<(std::ostream &os, const Matrix4x3 &rhs);

    constexpr pure_function Vector4d operator*(const Matrix4x3 &lhs, const Vector3d &rhs);
    constexpr pure_function Matrix4x3 outer(const Vector4d &lhs, const Vector3d &rhs);


    struct Vector5d : std::array<scalar, 5>
    {
        //
        // 5-D vector and its algebra: [r; m; x; y; z].
        //

        using base_type = std::array<scalar, 5>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Vector5d();
        constexpr Vector5d(scalar r, scalar m, scalar x, scalar y, scalar z);
        constexpr explicit Vector5d(scalar val);
        constexpr_ explicit Vector5d(const base_type &arr);

        constexpr const scalar& r() const { return (*this)[0]; }
        constexpr const scalar& m() const { return (*this)[1]; }
        constexpr const scalar& x() const { return (*this)[2]; }
        constexpr const scalar& y() const { return (*this)[3]; }
        constexpr const scalar& z() const { return (*this)[4]; }

        constexpr_ scalar& r() { return (*this)[0]; }
        constexpr_ scalar& m() { return (*this)[1]; }
        constexpr_ scalar& x() { return (*this)[2]; }
        constexpr_ scalar& y() { return (*this)[3]; }
        constexpr_ scalar& z() { return (*this)[4]; }

        constexpr_ Vector5d& normalize();
        constexpr_ Vector5d& norm(scalar val);

        constexpr_ scalar norm() const;
        constexpr_ scalar safe_norm(scalar tol = eps) const;

        static constexpr Vector5d zeros();
        static constexpr Vector5d ones();

        future_constexpr_ pure_function Vector5d& operator+=(const Vector5d &other);
        future_constexpr_ pure_function Vector5d& operator-=(const Vector5d &other);
        future_constexpr_ pure_function Vector5d& operator*=(const Vector5d &other);
        future_constexpr_ pure_function Vector5d& operator/=(const Vector5d &other);

        future_constexpr_ pure_function Vector5d& operator=(scalar val);
        constexpr_ pure_function Vector5d& operator+=(scalar val);
        constexpr_ pure_function Vector5d& operator-=(scalar val);
        constexpr_ pure_function Vector5d& operator*=(scalar val);
        constexpr_ pure_function Vector5d& operator/=(scalar val);

        constexpr_ pure_function Vector5d& operator=(const base_type &arr);


    };

    constexpr_ Vector5d normalize(Vector5d arg);
    constexpr_ scalar norm(const Vector5d &arg);
    constexpr scalar dot(const Vector5d &lhs, const Vector5d &rhs);
    constexpr_ Vector5d sqrt(const Vector5d &arg);
    constexpr_ Vector5d abs(const Vector5d &arg);

    constexpr pure_function Vector5d operator+(const Vector5d &lhs, const Vector5d &rhs);
    constexpr pure_function Vector5d operator-(const Vector5d &rhs);
    constexpr pure_function Vector5d operator-(const Vector5d &lhs, const Vector5d &rhs);
    constexpr pure_function Vector5d operator*(const Vector5d &lhs, const Vector5d &rhs);
    constexpr pure_function Vector5d operator/(const Vector5d &lhs, const Vector5d &rhs);

    constexpr pure_function Vector5d operator+(const Vector5d &lhs, scalar val);
    constexpr pure_function Vector5d operator+(scalar val, const Vector5d &rhs);
    constexpr pure_function Vector5d operator-(const Vector5d &lhs, scalar val);
    constexpr pure_function Vector5d operator-(scalar val, const Vector5d &rhs);
    constexpr pure_function Vector5d operator*(const Vector5d &lhs, scalar val);
    constexpr pure_function Vector5d operator*(scalar val, const Vector5d &rhs);
    constexpr_ pure_function Vector5d operator/(const Vector5d &lhs, scalar val);
    constexpr pure_function Vector5d operator/(scalar val, const Vector5d &rhs);

    std::ostream& operator<<(std::ostream &os, const Vector5d &rhs);


    struct Matrix5x3 : std::array<scalar, 15>
    {
        //
        // 5 x 3 matrix and its algebra: [r1, r2, r3; ...
        //                                m1, m2, m3; ...
        //                                x1, x2, x3; ...
        //                                y1, y2, y3; ...
        //                                z1, z2, z3]
        //

        using base_type = std::array<scalar, 15>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Matrix5x3();
        constexpr Matrix5x3(scalar r1, scalar r2, scalar r3,
                  scalar m1, scalar m2, scalar m3,
                  scalar x1, scalar x2, scalar x3,
                  scalar y1, scalar y2, scalar y3,
                  scalar z1, scalar z2, scalar z3);
        constexpr explicit Matrix5x3(scalar val);
        constexpr_ explicit Matrix5x3(const base_type &arr);

        constexpr const scalar& r1() const { return (*this)[0]; }
        constexpr const scalar& m1() const { return (*this)[1]; }
        constexpr const scalar& x1() const { return (*this)[2]; }
        constexpr const scalar& y1() const { return (*this)[3]; }
        constexpr const scalar& z1() const { return (*this)[4]; }

        constexpr const scalar& r2() const { return (*this)[5]; }
        constexpr const scalar& m2() const { return (*this)[6]; }
        constexpr const scalar& x2() const { return (*this)[7]; }
        constexpr const scalar& y2() const { return (*this)[8]; }
        constexpr const scalar& z2() const { return (*this)[9]; }

        constexpr const scalar& r3() const { return (*this)[10]; }
        constexpr const scalar& m3() const { return (*this)[11]; }
        constexpr const scalar& x3() const { return (*this)[12]; }
        constexpr const scalar& y3() const { return (*this)[13]; }
        constexpr const scalar& z3() const { return (*this)[14]; }

        constexpr_ scalar& r1() { return (*this)[0]; }
        constexpr_ scalar& m1() { return (*this)[1]; }
        constexpr_ scalar& x1() { return (*this)[2]; }
        constexpr_ scalar& y1() { return (*this)[3]; }
        constexpr_ scalar& z1() { return (*this)[4]; }

        constexpr_ scalar& r2() { return (*this)[5]; }
        constexpr_ scalar& m2() { return (*this)[6]; }
        constexpr_ scalar& x2() { return (*this)[7]; }
        constexpr_ scalar& y2() { return (*this)[8]; }
        constexpr_ scalar& z2() { return (*this)[9]; }

        constexpr_ scalar& r3() { return (*this)[10]; }
        constexpr_ scalar& m3() { return (*this)[11]; }
        constexpr_ scalar& x3() { return (*this)[12]; }
        constexpr_ scalar& y3() { return (*this)[13]; }
        constexpr_ scalar& z3() { return (*this)[14]; }

        static constexpr Matrix5x3 zeros();
        static constexpr Matrix5x3 ones();

        constexpr pure_function const scalar& operator()(std::size_t i, std::size_t j) const;
        constexpr_ pure_function scalar& operator()(std::size_t i, std::size_t j);

        future_constexpr_ pure_function Matrix5x3& operator+=(const Matrix5x3 &other);
        future_constexpr_ pure_function Matrix5x3& operator-=(const Matrix5x3 &other);

        future_constexpr_ pure_function Matrix5x3& operator=(scalar val);
        constexpr_ pure_function Matrix5x3& operator+=(scalar val);
        constexpr_ pure_function Matrix5x3& operator-=(scalar val);
        constexpr_ pure_function Matrix5x3& operator*=(scalar val);
        constexpr_ pure_function Matrix5x3& operator/=(scalar val);

        constexpr_ pure_function Matrix5x3& operator=(const base_type &arr);


    };

    future_constexpr_ scalar sumsqr(const Matrix5x3 &arg);
    future_constexpr_ scalar sumabs(const Matrix5x3 &arg);
    constexpr scalar dot(const Matrix5x3 &lhs, const Matrix5x3 &rhs);
    constexpr_ Matrix5x3 sqrt(const Matrix5x3 &arg);
    constexpr_ Matrix5x3 abs(const Matrix5x3 &arg);

    constexpr pure_function Matrix5x3 operator+(const Matrix5x3 &lhs, const Matrix5x3 &rhs);
    constexpr pure_function Matrix5x3 operator-(const Matrix5x3 &rhs);
    constexpr pure_function Matrix5x3 operator-(const Matrix5x3 &lhs, const Matrix5x3 &rhs);

    constexpr pure_function Matrix5x3 operator+(const Matrix5x3 &lhs, scalar val);
    constexpr pure_function Matrix5x3 operator+(scalar val, const Matrix5x3 &rhs);
    constexpr pure_function Matrix5x3 operator-(const Matrix5x3 &lhs, scalar val);
    constexpr pure_function Matrix5x3 operator-(scalar val, const Matrix5x3 &rhs);
    constexpr pure_function Matrix5x3 operator*(const Matrix5x3 &lhs, scalar val);
    constexpr pure_function Matrix5x3 operator*(scalar val, const Matrix5x3 &rhs);
    constexpr_ pure_function Matrix5x3 operator/(const Matrix5x3 &lhs, scalar val);

    std::ostream& operator<<(std::ostream &os, const Matrix5x3 &rhs);

    constexpr pure_function Vector5d operator*(const Matrix5x3 &lhs, const Vector3d &rhs);
    constexpr pure_function Matrix5x3 outer(const Vector5d &lhs, const Vector3d &rhs);


    struct Vector6d : std::array<scalar, 6>
    {
        //
        // 6-D vector and its algebra: [q; r; m; x; y; z].
        //

        using base_type = std::array<scalar, 6>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Vector6d();
        constexpr Vector6d(scalar q, scalar r, scalar m, scalar x, scalar y, scalar z);
        constexpr explicit Vector6d(scalar val);
        constexpr_ explicit Vector6d(const base_type &arr);
        constexpr Vector6d(const Vector5d &v, scalar z);
        constexpr Vector6d(const Vector5d &v);

        constexpr const scalar& q() const { return (*this)[0]; }
        constexpr const scalar& r() const { return (*this)[1]; }
        constexpr const scalar& m() const { return (*this)[2]; }
        constexpr const scalar& x() const { return (*this)[3]; }
        constexpr const scalar& y() const { return (*this)[4]; }
        constexpr const scalar& z() const { return (*this)[5]; }

        constexpr_ scalar& q() { return (*this)[0]; }
        constexpr_ scalar& r() { return (*this)[1]; }
        constexpr_ scalar& m() { return (*this)[2]; }
        constexpr_ scalar& x() { return (*this)[3]; }
        constexpr_ scalar& y() { return (*this)[4]; }
        constexpr_ scalar& z() { return (*this)[5]; }

        constexpr_ Vector6d& normalize();
        constexpr_ Vector6d& norm(scalar val);

        constexpr_ scalar norm() const;
        constexpr_ scalar safe_norm(scalar tol = eps) const;

        static constexpr Vector6d zeros();
        static constexpr Vector6d ones();

        future_constexpr_ pure_function Vector6d& operator+=(const Vector6d &other);
        future_constexpr_ pure_function Vector6d& operator-=(const Vector6d &other);
        future_constexpr_ pure_function Vector6d& operator*=(const Vector6d &other);
        future_constexpr_ pure_function Vector6d& operator/=(const Vector6d &other);

        future_constexpr_ pure_function Vector6d& operator=(scalar val);
        constexpr_ pure_function Vector6d& operator+=(scalar val);
        constexpr_ pure_function Vector6d& operator-=(scalar val);
        constexpr_ pure_function Vector6d& operator*=(scalar val);
        constexpr_ pure_function Vector6d& operator/=(scalar val);

        constexpr_ pure_function Vector6d& operator=(const base_type &arr);


    };

    constexpr_ Vector6d normalize(Vector6d arg);
    constexpr_ scalar norm(const Vector6d &arg);
    constexpr scalar dot(const Vector6d &lhs, const Vector6d &rhs);
    constexpr_ Vector6d sqrt(const Vector6d &arg);
    constexpr_ Vector6d abs(const Vector6d &arg);

    constexpr pure_function Vector6d operator+(const Vector6d &lhs, const Vector6d &rhs);
    constexpr pure_function Vector6d operator-(const Vector6d &rhs);
    constexpr pure_function Vector6d operator-(const Vector6d &lhs, const Vector6d &rhs);
    constexpr pure_function Vector6d operator*(const Vector6d &lhs, const Vector6d &rhs);
    constexpr pure_function Vector6d operator/(const Vector6d &lhs, const Vector6d &rhs);

    constexpr pure_function Vector6d operator+(const Vector6d &lhs, scalar val);
    constexpr pure_function Vector6d operator+(scalar val, const Vector6d &rhs);
    constexpr pure_function Vector6d operator-(const Vector6d &lhs, scalar val);
    constexpr pure_function Vector6d operator-(scalar val, const Vector6d &rhs);
    constexpr pure_function Vector6d operator*(const Vector6d &lhs, scalar val);
    constexpr pure_function Vector6d operator*(scalar val, const Vector6d &rhs);
    constexpr_ pure_function Vector6d operator/(const Vector6d &lhs, scalar val);
    constexpr pure_function Vector6d operator/(scalar val, const Vector6d &rhs);

    std::ostream& operator<<(std::ostream &os, const Vector6d &rhs);


    struct Matrix6x3 : std::array<scalar, 18>
    {
        //
        // 6 x 3 matrix and its algebra: [q1, q2, q3; ...
        //                                r1, r2, r3; ...
        //                                m1, m2, m3; ...
        //                                x1, x2, x3; ...
        //                                y1, y2, y3; ...
        //                                z1, z2, z3]
        //

        using base_type = std::array<scalar, 18>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Matrix6x3();
        constexpr Matrix6x3(scalar q1, scalar q2, scalar q3,
                  scalar r1, scalar r2, scalar r3,
                  scalar m1, scalar m2, scalar m3,
                  scalar x1, scalar x2, scalar x3,
                  scalar y1, scalar y2, scalar y3,
                  scalar z1, scalar z2, scalar z3);
        constexpr explicit Matrix6x3(scalar val);
        constexpr_ explicit Matrix6x3(const base_type &arr);
        constexpr Matrix6x3(const Matrix5x3 &m,
                  scalar z1, scalar z2, scalar z3);
        constexpr Matrix6x3(const Matrix5x3 &m);

        constexpr const scalar& q1() const { return (*this)[0]; }
        constexpr const scalar& r1() const { return (*this)[1]; }
        constexpr const scalar& m1() const { return (*this)[2]; }
        constexpr const scalar& x1() const { return (*this)[3]; }
        constexpr const scalar& y1() const { return (*this)[4]; }
        constexpr const scalar& z1() const { return (*this)[5]; }

        constexpr const scalar& q2() const { return (*this)[6]; }
        constexpr const scalar& r2() const { return (*this)[7]; }
        constexpr const scalar& m2() const { return (*this)[8]; }
        constexpr const scalar& x2() const { return (*this)[9]; }
        constexpr const scalar& y2() const { return (*this)[10]; }
        constexpr const scalar& z2() const { return (*this)[11]; }

        constexpr const scalar& q3() const { return (*this)[12]; }
        constexpr const scalar& r3() const { return (*this)[13]; }
        constexpr const scalar& m3() const { return (*this)[14]; }
        constexpr const scalar& x3() const { return (*this)[15]; }
        constexpr const scalar& y3() const { return (*this)[16]; }
        constexpr const scalar& z3() const { return (*this)[17]; }

        constexpr_ scalar& q1() { return (*this)[0]; }
        constexpr_ scalar& r1() { return (*this)[1]; }
        constexpr_ scalar& m1() { return (*this)[2]; }
        constexpr_ scalar& x1() { return (*this)[3]; }
        constexpr_ scalar& y1() { return (*this)[4]; }
        constexpr_ scalar& z1() { return (*this)[5]; }

        constexpr_ scalar& q2() { return (*this)[6]; }
        constexpr_ scalar& r2() { return (*this)[7]; }
        constexpr_ scalar& m2() { return (*this)[8]; }
        constexpr_ scalar& x2() { return (*this)[9]; }
        constexpr_ scalar& y2() { return (*this)[10]; }
        constexpr_ scalar& z2() { return (*this)[11]; }

        constexpr_ scalar& q3() { return (*this)[12]; }
        constexpr_ scalar& r3() { return (*this)[13]; }
        constexpr_ scalar& m3() { return (*this)[14]; }
        constexpr_ scalar& x3() { return (*this)[15]; }
        constexpr_ scalar& y3() { return (*this)[16]; }
        constexpr_ scalar& z3() { return (*this)[17]; }

        static constexpr Matrix6x3 zeros();
        static constexpr Matrix6x3 ones();

        constexpr pure_function const scalar& operator()(std::size_t i, std::size_t j) const;
        constexpr_ pure_function scalar& operator()(std::size_t i, std::size_t j);

        future_constexpr_ pure_function Matrix6x3& operator+=(const Matrix6x3 &other);
        future_constexpr_ pure_function Matrix6x3& operator-=(const Matrix6x3 &other);

        future_constexpr_ pure_function Matrix6x3& operator=(scalar val);
        constexpr_ pure_function Matrix6x3& operator+=(scalar val);
        constexpr_ pure_function Matrix6x3& operator-=(scalar val);
        constexpr_ pure_function Matrix6x3& operator*=(scalar val);
        constexpr_ pure_function Matrix6x3& operator/=(scalar val);

        constexpr_ pure_function Matrix6x3& operator=(const base_type &arr);


    };

    future_constexpr_ scalar sumsqr(const Matrix6x3 &arg);
    future_constexpr_ scalar sumabs(const Matrix6x3 &arg);
    constexpr scalar dot(const Matrix6x3 &lhs, const Matrix6x3 &rhs);
    constexpr_ Matrix6x3 sqrt(const Matrix6x3 &arg);
    constexpr_ Matrix6x3 abs(const Matrix6x3 &arg);

    constexpr pure_function Matrix6x3 operator+(const Matrix6x3 &lhs, const Matrix6x3 &rhs);
    constexpr pure_function Matrix6x3 operator-(const Matrix6x3 &rhs);
    constexpr pure_function Matrix6x3 operator-(const Matrix6x3 &lhs, const Matrix6x3 &rhs);

    constexpr pure_function Matrix6x3 operator+(const Matrix6x3 &lhs, scalar val);
    constexpr pure_function Matrix6x3 operator+(scalar val, const Matrix6x3 &rhs);
    constexpr pure_function Matrix6x3 operator-(const Matrix6x3 &lhs, scalar val);
    constexpr pure_function Matrix6x3 operator-(scalar val, const Matrix6x3 &rhs);
    constexpr pure_function Matrix6x3 operator*(const Matrix6x3 &lhs, scalar val);
    constexpr pure_function Matrix6x3 operator*(scalar val, const Matrix6x3 &rhs);
    constexpr_ pure_function Matrix6x3 operator/(const Matrix6x3 &lhs, scalar val);

    std::ostream& operator<<(std::ostream &os, const Matrix6x3 &rhs);

    constexpr pure_function Vector6d operator*(const Matrix6x3 &lhs, const Vector3d &rhs);
    constexpr pure_function Matrix6x3 outer(const Vector6d &lhs, const Vector3d &rhs);


    struct Vector7d : std::array<scalar, 7>
    {
        //
        // 7-D vector and its algebra: [p; q; r; m; x; y; z].
        //

        using base_type = std::array<scalar, 7>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Vector7d();
        constexpr Vector7d(scalar p, scalar q, scalar r, scalar m, scalar x, scalar y, scalar z);
        constexpr explicit Vector7d(scalar val);
        constexpr_ explicit Vector7d(const base_type &arr);
        constexpr Vector7d(const Vector5d &v, scalar y, scalar z);
        constexpr Vector7d(const Vector5d &v);

        constexpr const scalar& p() const { return (*this)[0]; }
        constexpr const scalar& q() const { return (*this)[1]; }
        constexpr const scalar& r() const { return (*this)[2]; }
        constexpr const scalar& m() const { return (*this)[3]; }
        constexpr const scalar& x() const { return (*this)[4]; }
        constexpr const scalar& y() const { return (*this)[5]; }
        constexpr const scalar& z() const { return (*this)[6]; }

        constexpr_ scalar& p() { return (*this)[0]; }
        constexpr_ scalar& q() { return (*this)[1]; }
        constexpr_ scalar& r() { return (*this)[2]; }
        constexpr_ scalar& m() { return (*this)[3]; }
        constexpr_ scalar& x() { return (*this)[4]; }
        constexpr_ scalar& y() { return (*this)[5]; }
        constexpr_ scalar& z() { return (*this)[6]; }

        constexpr_ Vector7d& normalize();
        constexpr_ Vector7d& norm(scalar val);

        constexpr_ scalar norm() const;
        constexpr_ scalar safe_norm(scalar tol = eps) const;

        static constexpr Vector7d zeros();
        static constexpr Vector7d ones();

        future_constexpr_ pure_function Vector7d& operator+=(const Vector7d &other);
        future_constexpr_ pure_function Vector7d& operator-=(const Vector7d &other);
        future_constexpr_ pure_function Vector7d& operator*=(const Vector7d &other);
        future_constexpr_ pure_function Vector7d& operator/=(const Vector7d &other);

        future_constexpr_ pure_function Vector7d& operator=(scalar val);
        constexpr_ pure_function Vector7d& operator+=(scalar val);
        constexpr_ pure_function Vector7d& operator-=(scalar val);
        constexpr_ pure_function Vector7d& operator*=(scalar val);
        constexpr_ pure_function Vector7d& operator/=(scalar val);

        constexpr_ pure_function Vector7d& operator=(const base_type &arr);


    };

    constexpr_ Vector7d normalize(Vector7d arg);
    constexpr_ scalar norm(const Vector7d &arg);
    constexpr scalar dot(const Vector7d &lhs, const Vector7d &rhs);
    constexpr_ Vector7d sqrt(const Vector7d &arg);
    constexpr_ Vector7d abs(const Vector7d &arg);

    constexpr pure_function Vector7d operator+(const Vector7d &lhs, const Vector7d &rhs);
    constexpr pure_function Vector7d operator-(const Vector7d &rhs);
    constexpr pure_function Vector7d operator-(const Vector7d &lhs, const Vector7d &rhs);
    constexpr pure_function Vector7d operator*(const Vector7d &lhs, const Vector7d &rhs);
    constexpr pure_function Vector7d operator/(const Vector7d &lhs, const Vector7d &rhs);

    constexpr pure_function Vector7d operator+(const Vector7d &lhs, scalar val);
    constexpr pure_function Vector7d operator+(scalar val, const Vector7d &rhs);
    constexpr pure_function Vector7d operator-(const Vector7d &lhs, scalar val);
    constexpr pure_function Vector7d operator-(scalar val, const Vector7d &rhs);
    constexpr pure_function Vector7d operator*(const Vector7d &lhs, scalar val);
    constexpr pure_function Vector7d operator*(scalar val, const Vector7d &rhs);
    constexpr_ pure_function Vector7d operator/(const Vector7d &lhs, scalar val);
    constexpr pure_function Vector7d operator/(scalar val, const Vector7d &rhs);

    std::ostream& operator<<(std::ostream &os, const Vector7d &rhs);


    struct Matrix7x3 : std::array<scalar, 21>
    {
        //
        // 7 x 3 matrix and its algebra: [p1, p2, p3; ...
        //                                q1, q2, q3; ...
        //                                r1, r2, r3; ...
        //                                m1, m2, m3; ...
        //                                x1, x2, x3; ...
        //                                y1, y2, y3; ...
        //                                z1, z2, z3]
        //

        using base_type = std::array<scalar, 21>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Matrix7x3();
        constexpr Matrix7x3(scalar p1, scalar p2, scalar p3,
                  scalar q1, scalar q2, scalar q3,
                  scalar r1, scalar r2, scalar r3,
                  scalar m1, scalar m2, scalar m3,
                  scalar x1, scalar x2, scalar x3,
                  scalar y1, scalar y2, scalar y3,
                  scalar z1, scalar z2, scalar z3);
        constexpr explicit Matrix7x3(scalar val);
        constexpr_ explicit Matrix7x3(const base_type &arr);
        constexpr Matrix7x3(const Matrix5x3 &m,
                  scalar y1, scalar y2, scalar y3,
                  scalar z1, scalar z2, scalar z3);
        constexpr Matrix7x3(const Matrix5x3 &m);

        constexpr const scalar& p1() const { return (*this)[0]; }
        constexpr const scalar& q1() const { return (*this)[1]; }
        constexpr const scalar& r1() const { return (*this)[2]; }
        constexpr const scalar& m1() const { return (*this)[3]; }
        constexpr const scalar& x1() const { return (*this)[4]; }
        constexpr const scalar& y1() const { return (*this)[5]; }
        constexpr const scalar& z1() const { return (*this)[6]; }

        constexpr const scalar& p2() const { return (*this)[7]; }
        constexpr const scalar& q2() const { return (*this)[8]; }
        constexpr const scalar& r2() const { return (*this)[9]; }
        constexpr const scalar& m2() const { return (*this)[10]; }
        constexpr const scalar& x2() const { return (*this)[11]; }
        constexpr const scalar& y2() const { return (*this)[12]; }
        constexpr const scalar& z2() const { return (*this)[13]; }

        constexpr const scalar& p3() const { return (*this)[14]; }
        constexpr const scalar& q3() const { return (*this)[15]; }
        constexpr const scalar& r3() const { return (*this)[16]; }
        constexpr const scalar& m3() const { return (*this)[17]; }
        constexpr const scalar& x3() const { return (*this)[18]; }
        constexpr const scalar& y3() const { return (*this)[19]; }
        constexpr const scalar& z3() const { return (*this)[20]; }

        constexpr_ scalar& p1() { return (*this)[0]; }
        constexpr_ scalar& q1() { return (*this)[1]; }
        constexpr_ scalar& r1() { return (*this)[2]; }
        constexpr_ scalar& m1() { return (*this)[3]; }
        constexpr_ scalar& x1() { return (*this)[4]; }
        constexpr_ scalar& y1() { return (*this)[5]; }
        constexpr_ scalar& z1() { return (*this)[6]; }

        constexpr_ scalar& p2() { return (*this)[7]; }
        constexpr_ scalar& q2() { return (*this)[8]; }
        constexpr_ scalar& r2() { return (*this)[9]; }
        constexpr_ scalar& m2() { return (*this)[10]; }
        constexpr_ scalar& x2() { return (*this)[11]; }
        constexpr_ scalar& y2() { return (*this)[12]; }
        constexpr_ scalar& z2() { return (*this)[13]; }

        constexpr_ scalar& p3() { return (*this)[14]; }
        constexpr_ scalar& q3() { return (*this)[15]; }
        constexpr_ scalar& r3() { return (*this)[16]; }
        constexpr_ scalar& m3() { return (*this)[17]; }
        constexpr_ scalar& x3() { return (*this)[18]; }
        constexpr_ scalar& y3() { return (*this)[19]; }
        constexpr_ scalar& z3() { return (*this)[20]; }

        static constexpr Matrix7x3 zeros();
        static constexpr Matrix7x3 ones();

        constexpr pure_function const scalar& operator()(std::size_t i, std::size_t j) const;
        constexpr_ pure_function scalar& operator()(std::size_t i, std::size_t j);

        future_constexpr_ pure_function Matrix7x3& operator+=(const Matrix7x3 &other);
        future_constexpr_ pure_function Matrix7x3& operator-=(const Matrix7x3 &other);

        future_constexpr_ pure_function Matrix7x3& operator=(scalar val);
        constexpr_ pure_function Matrix7x3& operator+=(scalar val);
        constexpr_ pure_function Matrix7x3& operator-=(scalar val);
        constexpr_ pure_function Matrix7x3& operator*=(scalar val);
        constexpr_ pure_function Matrix7x3& operator/=(scalar val);

        constexpr_ pure_function Matrix7x3& operator=(const base_type &arr);


    };

    future_constexpr_ scalar sumsqr(const Matrix7x3 &arg);
    future_constexpr_ scalar sumabs(const Matrix7x3 &arg);
    constexpr scalar dot(const Matrix7x3 &lhs, const Matrix7x3 &rhs);
    constexpr_ Matrix7x3 sqrt(const Matrix7x3 &arg);
    constexpr_ Matrix7x3 abs(const Matrix7x3 &arg);

    constexpr pure_function Matrix7x3 operator+(const Matrix7x3 &lhs, const Matrix7x3 &rhs);
    constexpr pure_function Matrix7x3 operator-(const Matrix7x3 &rhs);
    constexpr pure_function Matrix7x3 operator-(const Matrix7x3 &lhs, const Matrix7x3 &rhs);

    constexpr pure_function Matrix7x3 operator+(const Matrix7x3 &lhs, scalar val);
    constexpr pure_function Matrix7x3 operator+(scalar val, const Matrix7x3 &rhs);
    constexpr pure_function Matrix7x3 operator-(const Matrix7x3 &lhs, scalar val);
    constexpr pure_function Matrix7x3 operator-(scalar val, const Matrix7x3 &rhs);
    constexpr pure_function Matrix7x3 operator*(const Matrix7x3 &lhs, scalar val);
    constexpr pure_function Matrix7x3 operator*(scalar val, const Matrix7x3 &rhs);
    constexpr_ pure_function Matrix7x3 operator/(const Matrix7x3 &lhs, scalar val);

    std::ostream& operator<<(std::ostream &os, const Matrix7x3 &rhs);

    constexpr pure_function Vector7d operator*(const Matrix7x3 &lhs, const Vector3d &rhs);
    constexpr pure_function Matrix7x3 outer(const Vector7d &lhs, const Vector3d &rhs);


}


#endif


// implementation header
#include "threed/algebra_impl.h"