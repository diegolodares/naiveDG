#pragma once


#include "tr7/marray.h"


//
// tr7::Matrix3x3 implementation header, #included by "tr7/base/matrix3x3.h"
//


#ifdef _MSC_VER
// Visual Studio 2015 does not have a complete support of constexpr (for example, when using <cmath> functions)
#define constexpr_ inline
#else
#define constexpr_ constexpr
#endif


namespace tr7
{

    constexpr Matrix3x3::Matrix3x3(double xx, double xy, double xz,
        double yx, double yy, double yz,
        double zx, double zy, double zz) :
        base_type{ xx, yx, zx,
                   xy, yy, zy,
                   xz, yz, zz } {}

    constexpr Matrix3x3::Matrix3x3(double val) :
        base_type{ val, val, val,
                   val, val, val,
                   val, val, val } {}

    constexpr Matrix3x3::Matrix3x3(const Vector3d &row_x, const Vector3d &row_y, const Vector3d &row_z) :
        Matrix3x3{ row_x.x(), row_x.y(), row_x.z(),
                   row_y.x(), row_y.y(), row_y.z(),
                   row_z.x(), row_z.y(), row_z.z() } {}

    constexpr_ Matrix3x3::Matrix3x3(const base_type &arr) : base_type(arr) {}

    inline Matrix3x3::Matrix3x3(const std::vector<double> &m_colmaj) noexcept(false)
    {
        const bool dims_ok{ m_colmaj.size() == Matrix3x3::size };
        if (dims_ok) {
            *this =
                Matrix3x3{ m_colmaj[0], m_colmaj[3], m_colmaj[6],
                m_colmaj[1], m_colmaj[4], m_colmaj[7],
                m_colmaj[2], m_colmaj[5], m_colmaj[8] };
        }
        else {
            std::runtime_error excp("tr7::Matrix3x3::Matrix3x3: invalid argument, the input std::vector is not of size 9.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    }

    inline Matrix3x3::Matrix3x3(const Marray<double, 2> &m) noexcept(false)
    {
        const bool dims_ok{ (m.rows() == 3) && (m.cols() == 3) };
        if (dims_ok) {
            *this =
                Matrix3x3{ m(0, 0), m(0, 1), m(0, 2),
                           m(1, 0), m(1, 1), m(1, 2),
                           m(2, 0), m(2, 1), m(2, 2) };
        }
        else {
            std::runtime_error excp("tr7::Matrix3x3::Matrix3x3: invalid argument, the input Marray is not of size 9.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    }

    inline Matrix3x3::Matrix3x3(std::initializer_list<std::initializer_list<double>> ilist_rows) noexcept(false)
    {
        bool cols_ok{ ilist_rows.size() == 3 };
        if (cols_ok) {
            auto count{ 0 };
            for (const auto &row : ilist_rows) {
                auto rows_ok{ row.size() == 3 };
                if (rows_ok) {
                    for (auto col : row) {
                        this->operator[](count) = col;
                        ++count;
                    }
                }
                else {
                    std::runtime_error excp("tr7::Matrix3x3::Matrix3x3: row dimensions of the input std::initializer_list must agree.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
            }

            *this = this->t();

        }
        else {
            std::runtime_error excp("tr7::Matrix3x3::Matrix3x3: column dimensions of the input std::initializer_list must agree.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

    }

    constexpr Matrix3x3 Matrix3x3::t() const
    {
        return Matrix3x3{ xx(), yx(), zx(),
            xy(), yy(), zy(),
            xz(), yz(), zz() };
    }

    constexpr double Matrix3x3::trace() const
    {
        return xx() + yy() + zz();
    }

    constexpr double Matrix3x3::det() const
    {
        return xx() * yy() * zz() +
            yx() * zy() * xz() +
            xy() * yz() * zx() -
            zx() * xz() * yy() -
            zy() * yz() * xx() -
            yx() * xy() * zz();
    }

    constexpr_ bool Matrix3x3::is_orthogonal() const
    {
        // A * transpose(A) = eye(3)
        constexpr auto tol{ 1e3 };

        const auto temp = *this * this->t();
        return eq_fp<double>(temp.xx(), 1., tol) && eq_fp<double>(temp.xy(), 0., tol) && eq_fp<double>(temp.xz(), 0., tol) &&
            eq_fp<double>(temp.yx(), 0., tol) && eq_fp<double>(temp.yy(), 1., tol) && eq_fp<double>(temp.yz(), 0., tol) &&
            eq_fp<double>(temp.zx(), 0., tol) && eq_fp<double>(temp.zy(), 0., tol) && eq_fp<double>(temp.zz(), 1., tol);

    }

    constexpr_ bool Matrix3x3::is_rotmat() const
    {
        // rotation Matrix3x3 == "special orthogonal Matrix3x3" == [orthogonal Matrix3x3 with det == +1.0]
        return is_orthogonal() && (det() > eps);
    }

    constexpr_ bool Matrix3x3::is_eye() const
    {
        constexpr auto tol{ 1e3 };
        return eq_fp<double>(xy(), 0., tol) &&
            eq_fp<double>(yx(), 0., tol) &&
            eq_fp<double>(xz(), 0., tol) &&
            eq_fp<double>(zx(), 0., tol) &&
            eq_fp<double>(yz(), 0., tol) &&
            eq_fp<double>(zy(), 0., tol) &&
            eq_fp<double>(xx(), 1., tol) &&
            eq_fp<double>(yy(), 1., tol) &&
            eq_fp<double>(zz(), 1., tol);
    }

    constexpr Matrix3x3 Matrix3x3::eye()
    {
        return Matrix3x3{ 1., 0., 0.,
                          0., 1., 0.,
                          0., 0., 1. };
    }

    constexpr Matrix3x3 Matrix3x3::zeros()
    {
        return Matrix3x3{};
    }

    constexpr Matrix3x3 Matrix3x3::ones()
    {
        return Matrix3x3{ 1. };
    }

    constexpr Matrix3x3 Matrix3x3::columns(const Vector3d &col_x,
                                                  const Vector3d &col_y,
                                                  const Vector3d &col_z)
    {
        return Matrix3x3{ col_x.x(), col_y.x(), col_z.x(),
            col_x.y(), col_y.y(), col_z.y(),
            col_x.z(), col_y.z(), col_z.z(), };
    }

    constexpr const double& Matrix3x3::operator()(std::size_t i, std::size_t j) const //noexcept(false)
    {
        //if ((i < 3u) && (j < 3u)) {
        return (*this)[i + 3u * j];
        //}
        //else {
        //    std::runtime_error excp("naiveDG::Matrix3x3::operator(): out of bounds.");
        //    std::cerr << excp.what() << std::endl;
        //    throw excp;
        //}
    }

    constexpr_ double& Matrix3x3::operator()(std::size_t i, std::size_t j) //noexcept(false)
    {
        return (*this)[i + 3u * j];
    }

    constexpr_ Matrix3x3& Matrix3x3::operator+=(const Matrix3x3 &other)
    {
        auto o_ij = other.cbegin();
        for (auto &&m_ij : *this) {
            m_ij += *o_ij++;
        }
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator-=(const Matrix3x3 &other)
    {
        auto o_ij = other.cbegin();
        for (auto &&m_ij : *this) {
            m_ij -= *o_ij++;
        }
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator*=(const Matrix3x3 &other)
    {
        return *this = (*this) * other;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator=(double val)
    {
        for (auto &&m_ij : *this) {
            m_ij = val;
        }
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator+=(double val)
    {
        for (auto &&m_ij : *this) {
            m_ij += val;
        }
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator-=(double val)
    {
        for (auto &&m_ij : *this) {
            m_ij -= val;
        }
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator*=(double val)
    {
        for (auto &&m_ij : *this) {
            m_ij *= val;
        }
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator/=(double val)
    {
        const auto inv_val{ 1. / val };
        for (auto &&m_ij : *this) {
            m_ij *= inv_val;
        }
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator=(const base_type &arr)
    {
        base_type::operator=(arr);
        return *this;
    }

    constexpr Matrix3x3 transpose(const Matrix3x3 &arg)
    {
        return arg.t();
    }

    constexpr double trace(const Matrix3x3 &arg)
    {
        return arg.trace();
    }

    constexpr double det(const Matrix3x3 &arg)
    {
        return arg.det();
    }

    constexpr_ bool is_orthogonal(const Matrix3x3 &arg)
    {
        return arg.is_orthogonal();
    }

    constexpr_ bool is_rotmat(const Matrix3x3 &arg)
    {
        return arg.is_rotmat();
    }

    constexpr_ bool is_eye(const Matrix3x3 &arg)
    {
        return arg.is_eye();
    }

    constexpr_ Matrix3x3 inv(const Matrix3x3 &arg)
    {
        const auto d = arg.det();

        if (std::abs(d) <= eps) {
            std::cerr << "tr7::inv: warning, input Matrix3x3 is singular to working precision" << std::endl;
            return Matrix3x3{ inf };
        }
        else {
            return Matrix3x3{ arg.yy() * arg.zz() - arg.zy() * arg.yz(),
                arg.xz() * arg.zy() - arg.xy() * arg.zz(),
                arg.xy() * arg.yz() - arg.xz() * arg.yy(),

                arg.yz() * arg.zx() - arg.yx() * arg.zz(),
                arg.xx() * arg.zz() - arg.xz() * arg.zx(),
                arg.xz() * arg.yx() - arg.xx() * arg.yz(),

                arg.yx() * arg.zy() - arg.yy() * arg.zx(),
                arg.xy() * arg.zx() - arg.xx() * arg.zy(),
                arg.xx() * arg.yy() - arg.xy() * arg.yx() } / d;
        }

    }

    constexpr double dot(const Matrix3x3 &lhs, const Matrix3x3 &rhs)
    {
        return lhs.xx() * rhs.xx() + lhs.xy() * rhs.xy() + lhs.xz() * rhs.xz() +
            lhs.yx() * rhs.yx() + lhs.yy() * rhs.yy() + lhs.yz() * rhs.yz() +
            lhs.zx() * rhs.zx() + lhs.zy() * rhs.zy() + lhs.zz() * rhs.zz();
    }

    constexpr double sumsqr(const Matrix3x3 &arg)
    {
        return arg.xx() * arg.xx() + arg.xy() * arg.xy() + arg.xz() * arg.xz() +
            arg.yx() * arg.yx() + arg.yy() * arg.yy() + arg.yz() * arg.yz() +
            arg.zx() * arg.zx() + arg.zy() * arg.zy() + arg.zz() * arg.zz();
    }

    constexpr_ double sumabs(const Matrix3x3 &arg)
    {
        return std::abs(arg.xx()) + std::abs(arg.xy()) + std::abs(arg.xz()) +
            std::abs(arg.yx()) + std::abs(arg.yy()) + std::abs(arg.yz()) +
            std::abs(arg.zx()) + std::abs(arg.zy()) + std::abs(arg.zz());
    }

    constexpr_ Matrix3x3 sqrt(const Matrix3x3 &arg)
    {
        return Matrix3x3{ std::sqrt(arg.xx()), std::sqrt(arg.xy()), std::sqrt(arg.xz()),
            std::sqrt(arg.yx()), std::sqrt(arg.yy()), std::sqrt(arg.yz()),
            std::sqrt(arg.zx()), std::sqrt(arg.zy()), std::sqrt(arg.zz()) };
    }

    constexpr_ Matrix3x3 abs(const Matrix3x3 &arg)
    {
        return Matrix3x3{ std::abs(arg.xx()), std::abs(arg.xy()), std::abs(arg.xz()),
            std::abs(arg.yx()), std::abs(arg.yy()), std::abs(arg.yz()),
            std::abs(arg.zx()), std::abs(arg.zy()), std::abs(arg.zz()) };
    }

    constexpr Matrix3x3 operator+(const Matrix3x3 &lhs, const Matrix3x3 &rhs)
    {
        return Matrix3x3{ lhs.xx() + rhs.xx(), lhs.xy() + rhs.xy(), lhs.xz() + rhs.xz(),
            lhs.yx() + rhs.yx(), lhs.yy() + rhs.yy(), lhs.yz() + rhs.yz(),
            lhs.zx() + rhs.zx(), lhs.zy() + rhs.zy(), lhs.zz() + rhs.zz() };
    }

    constexpr Matrix3x3 operator-(const Matrix3x3 &rhs)
    {
        return Matrix3x3{ -rhs.xx(), -rhs.xy(), -rhs.xz(),
            -rhs.yx(), -rhs.yy(), -rhs.yz(),
            -rhs.zx(), -rhs.zy(), -rhs.zz() };
    }

    constexpr Matrix3x3 operator-(const Matrix3x3 &lhs, const Matrix3x3 &rhs)
    {
        return Matrix3x3{ lhs.xx() - rhs.xx(), lhs.xy() - rhs.xy(), lhs.xz() - rhs.xz(),
            lhs.yx() - rhs.yx(), lhs.yy() - rhs.yy(), lhs.yz() - rhs.yz(),
            lhs.zx() - rhs.zx(), lhs.zy() - rhs.zy(), lhs.zz() - rhs.zz() };
    }

    constexpr Matrix3x3 operator*(const Matrix3x3 &lhs, const Matrix3x3 &rhs)
    {
        return Matrix3x3{ lhs.xx() * rhs.xx() + lhs.xy() * rhs.yx() + lhs.xz() * rhs.zx(),
            lhs.xx() * rhs.xy() + lhs.xy() * rhs.yy() + lhs.xz() * rhs.zy(),
            lhs.xx() * rhs.xz() + lhs.xy() * rhs.yz() + lhs.xz() * rhs.zz(),

            lhs.yx() * rhs.xx() + lhs.yy() * rhs.yx() + lhs.yz() * rhs.zx(),
            lhs.yx() * rhs.xy() + lhs.yy() * rhs.yy() + lhs.yz() * rhs.zy(),
            lhs.yx() * rhs.xz() + lhs.yy() * rhs.yz() + lhs.yz() * rhs.zz(),

            lhs.zx() * rhs.xx() + lhs.zy() * rhs.yx() + lhs.zz() * rhs.zx(),
            lhs.zx() * rhs.xy() + lhs.zy() * rhs.yy() + lhs.zz() * rhs.zy(),
            lhs.zx() * rhs.xz() + lhs.zy() * rhs.yz() + lhs.zz() * rhs.zz() };
    }

    constexpr Matrix3x3 operator+(const Matrix3x3 &lhs, double val)
    {
        return Matrix3x3{ lhs.xx() + val, lhs.xy() + val, lhs.xz() + val,
            lhs.yx() + val, lhs.yy() + val, lhs.yz() + val,
            lhs.zx() + val, lhs.zy() + val, lhs.zz() + val };
    }

    constexpr Matrix3x3 operator+(double val, const Matrix3x3 &rhs)
    {
        return Matrix3x3{ val + rhs.xx(), val + rhs.xy(), val + rhs.xz(),
            val + rhs.yx(), val + rhs.yy(), val + rhs.yz(),
            val + rhs.zx(), val + rhs.zy(), val + rhs.zz() };
    }

    constexpr Matrix3x3 operator-(const Matrix3x3 &lhs, double val)
    {
        return Matrix3x3{ lhs.xx() - val, lhs.xy() - val, lhs.xz() - val,
            lhs.yx() - val, lhs.yy() - val, lhs.yz() - val,
            lhs.zx() - val, lhs.zy() - val, lhs.zz() - val };
    }

    constexpr Matrix3x3 operator-(double val, const Matrix3x3 &rhs)
    {
        return Matrix3x3{ val - rhs.xx(), val - rhs.xy(), val - rhs.xz(),
            val - rhs.yx(), val - rhs.yy(), val - rhs.yz(),
            val - rhs.zx(), val - rhs.zy(), val - rhs.zz() };
    }

    constexpr Matrix3x3 operator*(const Matrix3x3 &lhs, double val)
    {
        return Matrix3x3{ lhs.xx() * val, lhs.xy() * val, lhs.xz() * val,
            lhs.yx() * val, lhs.yy() * val, lhs.yz() * val,
            lhs.zx() * val, lhs.zy() * val, lhs.zz() * val };
    }

    constexpr Matrix3x3 operator*(double val, const Matrix3x3 &rhs)
    {
        return Matrix3x3{ val * rhs.xx(), val * rhs.xy(), val * rhs.xz(),
            val * rhs.yx(), val * rhs.yy(), val * rhs.yz(),
            val * rhs.zx(), val * rhs.zy(), val * rhs.zz() };
    }

    constexpr Matrix3x3 operator/(const Matrix3x3 &lhs, double val)
    {
#ifndef _MSC_VER
        const auto inv_val{ 1. / val };
        return Matrix3x3{ lhs.xx() * inv_val, lhs.xy() * inv_val, lhs.xz() * inv_val,
            lhs.yx() * inv_val, lhs.yy() * inv_val, lhs.yz() * inv_val,
            lhs.zx() * inv_val, lhs.zy() * inv_val, lhs.zz() * inv_val };
#else
        return Matrix3x3{ lhs.xx() / val, lhs.xy() / val, lhs.xz() / val,
            lhs.yx() / val, lhs.yy() / val, lhs.yz() / val,
            lhs.zx() / val, lhs.zy() / val, lhs.zz() / val };
#endif
    }

    inline std::ostream& operator<<(std::ostream &os, const Matrix3x3 &m)
    {
        os << m.xx() << ' ' << m.xy() << ' ' << m.xz() << '\n'
           << m.yx() << ' ' << m.yy() << ' ' << m.yz() << '\n'
           << m.zx() << ' ' << m.zy() << ' ' << m.zz();
        return os;
    }

    inline std::istream &operator>>(std::istream &is, Matrix3x3 &m) 
    {
        // (reads in col-major format)
        double xx{ 0. }, yx{ 0. }, zx{ 0. }, 
               xy{ 0. }, yy{ 0. }, zy{ 0. }, 
               xz{ 0. }, yz{ 0. }, zz{ 0. };
        is >> xx >> yx >> zx >> xy >> yy >> zy >> xz >> yz >> zz;

        m = Matrix3x3{ xx, xy, xz,
                       yx, yy, yz,
                       zx, zy, zz };
        return is;
    }


    constexpr Vector3d operator*(const Matrix3x3 &m, const Vector3d &v)
    {
        return Vector3d{ m.xx() * v.x() + m.xy() * v.y() + m.xz() * v.z(),
            m.yx() * v.x() + m.yy() * v.y() + m.yz() * v.z(),
            m.zx() * v.x() + m.zy() * v.y() + m.zz() * v.z() };
    }

    constexpr Vector3d operator*(const Vector3d &v, const Matrix3x3 &m)
    {
        return m.t() * v;
    }

    inline Vector3d linsolve(const Matrix3x3 &m_lhs, const Vector3d &v)
    {
        const auto d = m_lhs.det();
        if (std::abs(d) <= eps) {
            std::cerr << "tr7::linsolve:: warning, input Matrix3x3 may "
                "be singular or badly scaled" << std::endl;
            return Vector3d{ inf, inf, inf };
        }

        return Vector3d{ v.x() * m_lhs.yy() * m_lhs.zz() +
            v.y() * m_lhs.zy() * m_lhs.xz() +
            m_lhs.xy() * m_lhs.yz() * v.z() -
            v.z() * m_lhs.xz() * m_lhs.yy() -
            m_lhs.zy() * m_lhs.yz() * v.x() -
            v.y() * m_lhs.xy() * m_lhs.zz(),

            m_lhs.xx() * v.y() * m_lhs.zz() +
            m_lhs.yx() * v.z() * m_lhs.xz() +
            v.x() * m_lhs.yz() * m_lhs.zx() -
            m_lhs.zx() * m_lhs.xz() * v.y() -
            v.z() * m_lhs.yz() * m_lhs.xx() -
            m_lhs.yx() * v.x() * m_lhs.zz(),

            m_lhs.xx() * m_lhs.yy() * v.z() +
            m_lhs.yx() * m_lhs.zy() * v.x() +
            m_lhs.xy() * v.y() * m_lhs.zx() -
            m_lhs.zx() * v.x() * m_lhs.yy() -
            m_lhs.zy() * v.y() * m_lhs.xx() -
            m_lhs.yx() * m_lhs.xy() * v.z() } / d;

    }

    inline Vector3d linsolve(const Vector3d &v, const Matrix3x3 &m_rhs)
    {
        return linsolve(m_rhs.t(), v);
    }

    constexpr Matrix3x3 outer(const Vector3d &v_lhs, const Vector3d &v_rhs)
    {
        return Matrix3x3{ v_lhs.x() * v_rhs.x(), v_lhs.x() * v_rhs.y(), v_lhs.x() * v_rhs.z(),
            v_lhs.y() * v_rhs.x(), v_lhs.y() * v_rhs.y(), v_lhs.y() * v_rhs.z(),
            v_lhs.z() * v_rhs.x(), v_lhs.z() * v_rhs.y(), v_lhs.z() * v_rhs.z() };
    }

    constexpr Matrix3x3 diag(const Vector3d &v)
    {
        return Matrix3x3{ v.x(), 0., 0.,
                          0., v.y(), 0.,
                          0., 0., v.z() };
    }

    constexpr Matrix3x3 crossmat(const Vector3d &v)
    {
        return Matrix3x3{ 0., -v.z(), v.y(),
                          v.z(), 0., -v.x(),
                          -v.y(), v.x(), 0. };
    }


}


// macro cleanup
#undef constexpr_
