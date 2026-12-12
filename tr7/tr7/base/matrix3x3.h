#ifndef _TR7_BASE_MATRIX3X3_H_
#define _TR7_BASE_MATRIX3X3_H_
//#pragma once --> NEVER!!


#include <initializer_list>


#include "tr7/base/vector3d.h"


//
// Defines the typical 3 x 3 matrix of doubles, stored in column-major format.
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

   
    struct Matrix3x3 : std::array<double, 9>
    {
        //
        // 3 x 3 Matrix and its algebra, [xx, xy, xz; ...
        //                                yx, yy, yz; ...
        //                                zx, zy, zz], 
        // stored in column-major format.
        //

        using base_type = std::array<double, 9>;

        static constexpr std::size_t size = std::tuple_size<base_type>::value;


        constexpr Matrix3x3() : base_type{} {}
        constexpr Matrix3x3(double xx, double xy, double xz,
                            double yx, double yy, double yz,
                            double zx, double zy, double zz);
        constexpr explicit Matrix3x3(double val);
        constexpr Matrix3x3(const Vector3d &row_x, const Vector3d &row_y, const Vector3d &row_z);
        constexpr_ explicit Matrix3x3(const base_type &arr);
        explicit Matrix3x3(const std::vector<double> &m_colmaj) noexcept(false);
        explicit Matrix3x3(const Marray<double, 2> &m) noexcept(false);
        explicit Matrix3x3(std::initializer_list<std::initializer_list<double>> ilist_rows) noexcept(false);

        constexpr const double& xx() const { return (*this)[0]; }
        constexpr const double& yx() const { return (*this)[1]; }
        constexpr const double& zx() const { return (*this)[2]; }

        constexpr const double& xy() const { return (*this)[3]; }
        constexpr const double& yy() const { return (*this)[4]; }
        constexpr const double& zy() const { return (*this)[5]; }

        constexpr const double& xz() const { return (*this)[6]; }
        constexpr const double& yz() const { return (*this)[7]; }
        constexpr const double& zz() const { return (*this)[8]; }

        constexpr_ double& xx() { return (*this)[0]; }
        constexpr_ double& yx() { return (*this)[1]; }
        constexpr_ double& zx() { return (*this)[2]; }

        constexpr_ double& xy() { return (*this)[3]; }
        constexpr_ double& yy() { return (*this)[4]; }
        constexpr_ double& zy() { return (*this)[5]; }

        constexpr_ double& xz() { return (*this)[6]; }
        constexpr_ double& yz() { return (*this)[7]; }
        constexpr_ double& zz() { return (*this)[8]; }

        constexpr Matrix3x3 t() const;
        constexpr double trace() const;
        constexpr double det() const;

        constexpr_ bool is_orthogonal() const;
        constexpr_ bool is_rotmat() const;
        constexpr_ bool is_eye() const;

        constexpr static Matrix3x3 eye();
        constexpr static Matrix3x3 zeros();
        constexpr static Matrix3x3 ones();
        constexpr static Matrix3x3 columns(const Vector3d &col_x,
                                           const Vector3d &col_y,
                                           const Vector3d &col_z);

        constexpr pure_function const double& operator()(std::size_t i, std::size_t j) const;
        constexpr_ pure_function double& operator()(std::size_t i, std::size_t j);

        constexpr_ pure_function Matrix3x3& operator+=(const Matrix3x3 &other);
        constexpr_ pure_function Matrix3x3& operator-=(const Matrix3x3 &other);
        constexpr_ pure_function Matrix3x3& operator*=(const Matrix3x3 &other);

        constexpr_ pure_function Matrix3x3& operator=(double val);
        constexpr_ pure_function Matrix3x3& operator+=(double val);
        constexpr_ pure_function Matrix3x3& operator-=(double val);
        constexpr_ pure_function Matrix3x3& operator*=(double val);
        constexpr_ pure_function Matrix3x3& operator/=(double val);

        constexpr_ pure_function Matrix3x3& operator=(const base_type &arr);


    };

    constexpr Matrix3x3 transpose(const Matrix3x3 &arg);
    constexpr double trace(const Matrix3x3 &arg);
    constexpr double det(const Matrix3x3 &arg);
    constexpr_ bool is_orthogonal(const Matrix3x3 &arg);
    constexpr_ bool is_rotmat(const Matrix3x3 &arg);
    constexpr_ bool is_eye(const Matrix3x3 &arg);

    constexpr_ Matrix3x3 inv(const Matrix3x3 &arg);
    constexpr double dot(const Matrix3x3 &lhs, const Matrix3x3 &rhs);
    constexpr double sumsqr(const Matrix3x3 &arg);
    constexpr_ double sumabs(const Matrix3x3 &arg);
    constexpr_ Matrix3x3 sqrt(const Matrix3x3 &arg);
    constexpr_ Matrix3x3 abs(const Matrix3x3 &arg);

    constexpr pure_function Matrix3x3 operator+(const Matrix3x3 &lhs, const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 operator-(const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 operator-(const Matrix3x3 &lhs, const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 operator*(const Matrix3x3 &lhs, const Matrix3x3 &rhs);

    constexpr pure_function Matrix3x3 operator+(const Matrix3x3 &lhs, double val);
    constexpr pure_function Matrix3x3 operator+(double lhs, const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 operator-(const Matrix3x3 &lhs, double val);
    constexpr pure_function Matrix3x3 operator-(double lhs, const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 operator*(const Matrix3x3 &lhs, double val);
    constexpr pure_function Matrix3x3 operator*(double lhs, const Matrix3x3 &rhs);
    constexpr pure_function Matrix3x3 operator/(const Matrix3x3 &lhs, double val);

    std::ostream& operator<<(std::ostream &os, const Matrix3x3 &m);
    std::istream& operator>>(std::istream &is, Matrix3x3 &m);


    // outer operations
    constexpr pure_function Vector3d operator*(const Matrix3x3 &m, const Vector3d &v);
    constexpr pure_function Vector3d operator*(const Vector3d &v, const Matrix3x3 &m);
    Vector3d linsolve(const Matrix3x3 &m_lhs, const Vector3d &v);
    Vector3d linsolve(const Vector3d &v, const Matrix3x3 &m_rhs);
    constexpr pure_function Matrix3x3 outer(const Vector3d &v_lhs, const Vector3d &v_rhs);
    constexpr pure_function Matrix3x3 diag(const Vector3d &v);
    constexpr pure_function Matrix3x3 crossmat(const Vector3d &v);


}


// macro cleanup
#undef constexpr_
#undef pure_function


#endif


// implementation header
#ifndef _TR7_HEADER_ONLY
#include "tr7/base/details/matrix3x3_impl.h"
#endif