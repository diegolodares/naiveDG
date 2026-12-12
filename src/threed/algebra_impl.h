#pragma once


//
// NOTE: all these classes (except Vector3d and Matrix3x3, due to their
//       geometric significance), have the same structure, and have been
//       automatically generated with the Matlab script
//       "threed/generate_algebra/generate_algebra.m"
//


namespace naiveDG
{
    //
    // Vector3d impl
    //

    constexpr Vector3d::Vector3d() : base_type{} {}

    constexpr Vector3d::Vector3d(scalar x, scalar y, scalar z) :
             base_type{ x, y, z } {}

    constexpr Vector3d::Vector3d(scalar val) :
             base_type{ val, val, val } {}

    constexpr_ Vector3d::Vector3d(const base_type &arr) :
             base_type(arr) {}

    constexpr_ Vector3d& Vector3d::normalize()
    {
        return *this /= safe_norm();
    }

    constexpr_ Vector3d& Vector3d::norm(scalar val)
    {
        if (norm() > eps) {
            return normalize() *= val;
        }
        else {
            x() = val;
            return *this;
        }
    }

    constexpr_ Vector3d& Vector3d::longitude(scalar val)
    {
        return *this = spherical(norm(), val, latitude());
    }

    constexpr_ Vector3d& Vector3d::latitude(scalar val)
    {
        return *this = spherical(norm(), longitude(), val);
    }

    constexpr_ scalar Vector3d::norm() const
    {
        return std::sqrt(x() * x() + y() * y() + z() * z());
    }

    constexpr_ scalar Vector3d::safe_norm(scalar tol) const
    {
        return std::max(norm(), std::abs(tol));
    }

    constexpr_ scalar Vector3d::longitude() const
    {
        return wrap_to_pi<scalar>(std::atan2(y(), x()));
    }

    constexpr_ scalar Vector3d::latitude() const
    {
        return std::asin(z() / safe_norm());
    }

    constexpr Vector3d Vector3d::zeros()
    {
        return Vector3d{};
    }

    constexpr Vector3d Vector3d::ones()
    {
        return Vector3d{ static_cast<scalar>(1.)  };
    }

    constexpr_ Vector3d Vector3d::spherical(scalar radius, scalar lon, scalar lat)
    {
        const auto cl{ std::cos(lat) };

        return Vector3d{ radius * cl * std::cos(lon),
            radius * cl * std::sin(lon),
            radius * std::sin(lat) };
    }

    constexpr_ Vector3d Vector3d::polar(scalar polar_radius, scalar azimuth, scalar height)
    {
        return Vector3d{ polar_radius * std::cos(azimuth),
                         polar_radius * std::sin(azimuth),
                         height };
    }
 
    constexpr_ Vector3d& Vector3d::operator+=(const Vector3d &other)
    {
        x() += other.x();
        y() += other.y();
        z() += other.z();
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator-=(const Vector3d &other)
    {
        x() -= other.x();
        y() -= other.y();
        z() -= other.z();
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator*=(const Vector3d &other)
    {
        x() *= other.x();
        y() *= other.y();
        z() *= other.z();
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator/=(const Vector3d &other)
    {
        x() /= other.x();
        y() /= other.y();
        z() /= other.z();
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator=(scalar val)
    {
        x() = val;
        y() = val;
        z() = val;
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator+=(scalar val)
    {
        x() += val;
        y() += val;
        z() += val;
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator-=(scalar val)
    {
        x() -= val;
        y() -= val;
        z() -= val;
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator*=(scalar val)
    {
        x() *= val;
        y() *= val;
        z() *= val;
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator/=(scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        x() *= invval;
        y() *= invval;
        z() *= invval;
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator=(const base_type &arr)
    {
        x() = std::get<0>(arr);
        y() = std::get<1>(arr);
        z() = std::get<2>(arr);
        return *this;
    }

    constexpr_ Vector3d normalize(Vector3d arg)
    {
        return arg.normalize();
    }

    constexpr_ scalar norm(const Vector3d &arg)
    {
        return arg.norm();
    }

    constexpr_ scalar longitude(const Vector3d &arg)
    {
        return arg.longitude();
    }

    constexpr_ scalar latitude(const Vector3d &arg)
    {
        return arg.latitude();
    }

    constexpr_ scalar angle(const Vector3d &lhs, const Vector3d &rhs)
    {
        return wrap_to_pi<scalar>(static_cast<scalar>(2.0) *
            std::atan2(cross(lhs, rhs).norm(), dot(lhs, rhs) + lhs.safe_norm() * rhs.safe_norm()));
    }

    constexpr scalar dot(const Vector3d &lhs, const Vector3d &rhs)
    {
        return lhs.x() * rhs.x() + lhs.y() * rhs.y() + lhs.z() * rhs.z();
    }

    constexpr Vector3d cross(const Vector3d &lhs, const Vector3d &rhs)
    {
        return Vector3d{ lhs.y() * rhs.z() - lhs.z() * rhs.y(),
                         lhs.z() * rhs.x() - lhs.x() * rhs.z(),
                         lhs.x() * rhs.y() - lhs.y() * rhs.x() };
    }

    constexpr_ scalar distance(const Vector3d &lhs, const Vector3d &rhs)
    {
        return norm(lhs - rhs);
    }

    constexpr_ Vector3d sqrt(const Vector3d &arg)
    {
        return Vector3d{ std::sqrt(arg.x()),
                         std::sqrt(arg.y()),
                         std::sqrt(arg.z()) };
    }

    constexpr_ Vector3d abs(const Vector3d &arg)
    {
        return Vector3d{ std::abs(arg.x()),
                         std::abs(arg.y()),
                         std::abs(arg.z()) };
    }

    constexpr scalar sum(const Vector3d &arg)
    {
        return arg.x() + arg.y() + arg.z();
    }

    constexpr Vector3d operator+(const Vector3d &lhs, const Vector3d &rhs)
    {
        return Vector3d{ lhs.x() + rhs.x(),
                         lhs.y() + rhs.y(),
                         lhs.z() + rhs.z() };
    }

    constexpr Vector3d operator-(const Vector3d &rhs)
    {
        return Vector3d{ -rhs.x(),
                         -rhs.y(),
                         -rhs.z() };
    }

    constexpr Vector3d operator-(const Vector3d &lhs, const Vector3d &rhs)
    {
        return Vector3d{ lhs.x() - rhs.x(),
                         lhs.y() - rhs.y(),
                         lhs.z() - rhs.z() };
    }

    constexpr Vector3d operator*(const Vector3d &lhs, const Vector3d &rhs)
    {
        return Vector3d{ lhs.x() * rhs.x(),
                         lhs.y() * rhs.y(),
                         lhs.z() * rhs.z() };
    }

    constexpr Vector3d operator/(const Vector3d &lhs, const Vector3d &rhs)
    {
        return Vector3d{ lhs.x() / rhs.x(),
                         lhs.y() / rhs.y(),
                         lhs.z() / rhs.z() };
    }

    constexpr Vector3d operator+(const Vector3d &lhs, scalar val)
    {
        return Vector3d{ lhs.x() + val,
                         lhs.y() + val,
                         lhs.z() + val };
    }

    constexpr Vector3d operator+(scalar val, const Vector3d &rhs)
    {
        return Vector3d{ val + rhs.x(),
                         val + rhs.y(),
                         val + rhs.z() };
    }

    constexpr Vector3d operator-(const Vector3d &lhs, scalar val)
    {
        return Vector3d{ lhs.x() - val,
                         lhs.y() - val,
                         lhs.z() - val };
    }

    constexpr Vector3d operator-(scalar val, const Vector3d &rhs)
    {
        return Vector3d{ val - rhs.x(),
                         val - rhs.y(),
                         val - rhs.z() };
    }

    constexpr Vector3d operator*(const Vector3d &lhs, scalar val)
    {
        return Vector3d{ lhs.x() * val,
                         lhs.y() * val,
                         lhs.z() * val };
    }

    constexpr Vector3d operator*(scalar val, const Vector3d &rhs)
    {
        return Vector3d{ val * rhs.x(),
                         val * rhs.y(),
                         val * rhs.z() };
    }

    constexpr_ Vector3d operator/(const Vector3d &lhs, scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        return Vector3d{ lhs.x() * invval,
                         lhs.y() * invval,
                         lhs.z() * invval };
    }

    constexpr Vector3d operator/(scalar val, const Vector3d &rhs)
    {
        return Vector3d{ val / rhs.x(),
                         val / rhs.y(),
                         val / rhs.z() };
    }

    inline std::ostream& operator<<(std::ostream &os, const Vector3d &rhs)
    {
        os << rhs.x() << ' ' << rhs.y() << ' ' << rhs.z();
        return os;
    }

    inline std::istream& operator>>(std::istream &is, Vector3d &rhs)
    {
        is >> rhs.x() >> rhs.y() >> rhs.z();
        return is;
    }


    //
    // Matrix3x3 impl
    //

    constexpr Matrix3x3::Matrix3x3() : base_type{} {}

    constexpr Matrix3x3::Matrix3x3(scalar xx, scalar xy, scalar xz,
                                   scalar yx, scalar yy, scalar yz,
                                   scalar zx, scalar zy, scalar zz) :
             base_type{ xx, yx, zx,
                        xy, yy, zy,
                        xz, yz, zz } {}

    constexpr Matrix3x3::Matrix3x3(scalar val) :
             base_type{ val, val, val,
                        val, val, val,
                        val, val, val } {}

    constexpr Matrix3x3::Matrix3x3(const Vector3d &row_x, const Vector3d &row_y, const Vector3d &row_z) :
             Matrix3x3{ row_x.x(), row_x.y(), row_x.z(),
                        row_y.x(), row_y.y(), row_y.z(),
                        row_z.x(), row_z.y(), row_z.z() } {}

    constexpr_ Matrix3x3::Matrix3x3(const base_type &arr) :
             base_type(arr) {}

    constexpr Matrix3x3 Matrix3x3::t() const
    {
        return Matrix3x3{ xx(), yx(), zx(),
                          xy(), yy(), zy(),
                          xz(), yz(), zz() };
    }

    constexpr scalar Matrix3x3::trace() const
    {
        return xx() + yy() + zz();
    }

    constexpr scalar Matrix3x3::determinant() const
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
        return eq_fp<scalar>(temp.xx(), 1., tol) && eq_fp<scalar>(temp.xy(), 0., tol) && eq_fp<scalar>(temp.xz(), 0., tol) &&
               eq_fp<scalar>(temp.yx(), 0., tol) && eq_fp<scalar>(temp.yy(), 1., tol) && eq_fp<scalar>(temp.yz(), 0., tol) &&
               eq_fp<scalar>(temp.zx(), 0., tol) && eq_fp<scalar>(temp.zy(), 0., tol) && eq_fp<scalar>(temp.zz(), 1., tol);

    }

    constexpr_ bool Matrix3x3::is_rotmat() const
    {
        // rotation Matrix3x3 == "special orthogonal Matrix3x3" == [orthogonal Matrix3x3 with determinant == +1.0]
        return is_orthogonal() && (determinant() > eps);
    }

    constexpr_ bool Matrix3x3::is_eye() const
    {
        constexpr auto tol{ 1e3 };
        return eq_fp<scalar>(xy(), 0., tol) &&
               eq_fp<scalar>(yx(), 0., tol) &&
               eq_fp<scalar>(xz(), 0., tol) &&
               eq_fp<scalar>(zx(), 0., tol) &&
               eq_fp<scalar>(yz(), 0., tol) &&
               eq_fp<scalar>(zy(), 0., tol) &&
               eq_fp<scalar>(xx(), 1., tol) &&
               eq_fp<scalar>(yy(), 1., tol) &&
               eq_fp<scalar>(zz(), 1., tol);
    }

    constexpr Matrix3x3 Matrix3x3::eye()
    {
        return Matrix3x3{ static_cast<scalar>(1.), static_cast<scalar>(0.), static_cast<scalar>(0.),
                          static_cast<scalar>(0.), static_cast<scalar>(1.), static_cast<scalar>(0.),
                          static_cast<scalar>(0.), static_cast<scalar>(0.), static_cast<scalar>(1.) };
    }

    constexpr Matrix3x3 Matrix3x3::zeros()
    {
        return Matrix3x3{};
    }

    constexpr Matrix3x3 Matrix3x3::ones()
    {
        return Matrix3x3{ static_cast<scalar>(1.) };
    }

    constexpr Matrix3x3 columns(const Vector3d &col_x,
                                const Vector3d &col_y,
                                const Vector3d &col_z)
    {
        return Matrix3x3{ col_x.x(), col_y.x(), col_z.x(),
                          col_x.y(), col_y.y(), col_z.y(),
                          col_x.z(), col_y.z(), col_z.z(), };
    }

    constexpr const scalar& Matrix3x3::operator()(std::size_t i, std::size_t j) const //noexcept(false)
    {
        //if ((i < 3u) && (j < 3u)) {
            return operator[](i + 3u * j);
        //}
        //else {
        //    std::runtime_error excp("naiveDG::Matrix3x3::operator(): out of bounds.");
        //    std::cerr << excp.what() << std::endl;
        //    throw excp;
        //}
    }

    constexpr_ scalar& Matrix3x3::operator()(std::size_t i, std::size_t j) //noexcept(false)
    {
        //return const_cast<scalar &>(static_cast<const Matrix3x3 *>(this)->operator()(i, j));
        return operator[](i + 3u * j);
    }

    future_constexpr_ Matrix3x3& Matrix3x3::operator+=(const Matrix3x3 &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::plus<scalar>());
        return *this;
    }

    future_constexpr_ Matrix3x3& Matrix3x3::operator-=(const Matrix3x3 &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::minus<scalar>());
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator*=(const Matrix3x3 &other)
    {
        return *this = (*this) * other;
    }

    future_constexpr_ Matrix3x3& Matrix3x3::operator=(scalar val)
    {
        std::fill(this->begin(), this->end(), val);
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator+=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij += val;
        }
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator-=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij -= val;
        }
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator*=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij *= val;
        }
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator/=(scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        for (auto &&m_ij : *this) {
            m_ij *= invval;
        }
        return *this;
    }

    constexpr_ Matrix3x3& Matrix3x3::operator=(const base_type &arr)
    {
        base_type::operator=(arr);
        return *this;
    }

    constexpr Matrix3x3 transpose(const Matrix3x3 &rhs)
    {
        return rhs.t();
    }

    constexpr_ Matrix3x3 inv(const Matrix3x3 &rhs)
    {
        const auto d = rhs.determinant();

        if (std::abs(d) <= eps) {
            std::cerr << "naiveDG::inv: warning, input Matrix3x3 is singular to working precision" << std::endl;
            return Matrix3x3{ inf };
        }
        else {
            return Matrix3x3{ rhs.yy() * rhs.zz() - rhs.zy() * rhs.yz(),
                              rhs.xz() * rhs.zy() - rhs.xy() * rhs.zz(),
                              rhs.xy() * rhs.yz() - rhs.xz() * rhs.yy(),

                              rhs.yz() * rhs.zx() - rhs.yx() * rhs.zz(),
                              rhs.xx() * rhs.zz() - rhs.xz() * rhs.zx(),
                              rhs.xz() * rhs.yx() - rhs.xx() * rhs.yz(),

                              rhs.yx() * rhs.zy() - rhs.yy() * rhs.zx(),
                              rhs.xy() * rhs.zx() - rhs.xx() * rhs.zy(),
                              rhs.xx() * rhs.yy() - rhs.xy() * rhs.yx() } / d;
        }

    }

    constexpr scalar dot(const Matrix3x3 &lhs, const Matrix3x3 &rhs)
    {
        return lhs.xx() * rhs.xx() + lhs.xy() * rhs.xy() + lhs.xz() * rhs.xz() +
            lhs.yx() * rhs.yx() + lhs.yy() * rhs.yy() + lhs.yz() * rhs.yz() +
            lhs.zx() * rhs.zx() + lhs.zy() * rhs.zy() + lhs.zz() * rhs.zz();
    }

    constexpr scalar sumsqr(const Matrix3x3 &arg)
    {
        return arg.xx() * arg.xx() + arg.xy() * arg.xy() + arg.xz() * arg.xz() +
            arg.yx() * arg.yx() + arg.yy() * arg.yy() + arg.yz() * arg.yz() +
            arg.zx() * arg.zx() + arg.zy() * arg.zy() + arg.zz() * arg.zz();
    }

    constexpr_ scalar sumabs(const Matrix3x3 &arg)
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

    constexpr Matrix3x3 operator+(const Matrix3x3 &lhs, scalar val)
    {
        return Matrix3x3{ lhs.xx() + val, lhs.xy() + val, lhs.xz() + val,
                          lhs.yx() + val, lhs.yy() + val, lhs.yz() + val,
                          lhs.zx() + val, lhs.zy() + val, lhs.zz() + val };
    }

    constexpr Matrix3x3 operator+(scalar val, const Matrix3x3 &rhs)
    {
        return Matrix3x3{ val + rhs.xx(), val + rhs.xy(), val + rhs.xz(),
                          val + rhs.yx(), val + rhs.yy(), val + rhs.yz(),
                          val + rhs.zx(), val + rhs.zy(), val + rhs.zz() };
    }

    constexpr Matrix3x3 operator-(const Matrix3x3 &lhs, scalar val)
    {
        return Matrix3x3{ lhs.xx() - val, lhs.xy() - val, lhs.xz() - val,
                          lhs.yx() - val, lhs.yy() - val, lhs.yz() - val,
                          lhs.zx() - val, lhs.zy() - val, lhs.zz() - val };
    }

    constexpr Matrix3x3 operator-(scalar val, const Matrix3x3 &rhs)
    {
        return Matrix3x3{ val - rhs.xx(), val - rhs.xy(), val - rhs.xz(),
                          val - rhs.yx(), val - rhs.yy(), val - rhs.yz(),
                          val - rhs.zx(), val - rhs.zy(), val - rhs.zz() };
    }

    constexpr Matrix3x3 operator*(const Matrix3x3 &lhs, scalar val)
    {
        return Matrix3x3{ lhs.xx() * val, lhs.xy() * val, lhs.xz() * val,
                          lhs.yx() * val, lhs.yy() * val, lhs.yz() * val,
                          lhs.zx() * val, lhs.zy() * val, lhs.zz() * val };
    }

    constexpr Matrix3x3 operator*(scalar val, const Matrix3x3 &rhs)
    {
        return Matrix3x3{ val * rhs.xx(), val * rhs.xy(), val * rhs.xz(),
                          val * rhs.yx(), val * rhs.yy(), val * rhs.yz(),
                          val * rhs.zx(), val * rhs.zy(), val * rhs.zz() };
    }

    constexpr_ Matrix3x3 operator/(const Matrix3x3 &lhs, scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        return Matrix3x3{ lhs.xx() * invval, lhs.xy() * invval, lhs.xz() * invval,
                          lhs.yx() * invval, lhs.yy() * invval, lhs.yz() * invval,
                          lhs.zx() * invval, lhs.zy() * invval, lhs.zz() * invval };
    }

    inline std::ostream& operator<<(std::ostream &os, const Matrix3x3 &rhs)
    {
        os << rhs.xx() << ' ' << rhs.xy() << ' ' << rhs.xz() << '\n'
           << rhs.yx() << ' ' << rhs.yy() << ' ' << rhs.yz() << '\n'
           << rhs.zx() << ' ' << rhs.zy() << ' ' << rhs.zz();
        return os;
    }

    constexpr Vector3d operator*(const Matrix3x3 &lhs, const Vector3d &rhs)
    {
        return Vector3d{ lhs.xx() * rhs.x() + lhs.xy() * rhs.y() + lhs.xz() * rhs.z(),
                         lhs.yx() * rhs.x() + lhs.yy() * rhs.y() + lhs.yz() * rhs.z(),
                         lhs.zx() * rhs.x() + lhs.zy() * rhs.y() + lhs.zz() * rhs.z() };
    }

    constexpr Vector3d operator*(const Vector3d &lhs, const Matrix3x3 &rhs)
    {
        return rhs.t() * lhs;
    }

    inline Vector3d linsolve(const Matrix3x3 &lhs, const Vector3d &rhs)
    {
        const auto d = lhs.determinant();
        if (std::abs(d) <= eps) {
            std::cerr << "naiveDG::linsolve:: warning, input Matrix3x3 may "
                "be singular or badly scaled" << std::endl;
            return Vector3d{ inf, inf, inf };
        }

        return Vector3d{ rhs.x() * lhs.yy() * lhs.zz() +
            rhs.y() * lhs.zy() * lhs.xz() +
            lhs.xy() * lhs.yz() * rhs.z() -
            rhs.z() * lhs.xz() * lhs.yy() -
            lhs.zy() * lhs.yz() * rhs.x() -
            rhs.y() * lhs.xy() * lhs.zz(),

            lhs.xx() * rhs.y() * lhs.zz() +
            lhs.yx() * rhs.z() * lhs.xz() +
            rhs.x() * lhs.yz() * lhs.zx() -
            lhs.zx() * lhs.xz() * rhs.y() -
            rhs.z() * lhs.yz() * lhs.xx() -
            lhs.yx() * rhs.x() * lhs.zz(),

            lhs.xx() * lhs.yy() * rhs.z() +
            lhs.yx() * lhs.zy() * rhs.x() +
            lhs.xy() * rhs.y() * lhs.zx() -
            lhs.zx() * rhs.x() * lhs.yy() -
            lhs.zy() * rhs.y() * lhs.xx() -
            lhs.yx() * lhs.xy() * rhs.z() } / d;

    }

    inline Vector3d linsolve(const Vector3d &lhs, const Matrix3x3 &rhs)
    {
        return linsolve(rhs.t(), lhs);
    }

    constexpr Matrix3x3 outer(const Vector3d &lhs, const Vector3d &rhs)
    {
        return Matrix3x3{ lhs.x() * rhs.x(), lhs.x() * rhs.y(), lhs.x() * rhs.z(),
                          lhs.y() * rhs.x(), lhs.y() * rhs.y(), lhs.y() * rhs.z(),
                          lhs.z() * rhs.x(), lhs.z() * rhs.y(), lhs.z() * rhs.z() };
    }

    constexpr Matrix3x3 diag(const Vector3d &arg)
    {
        return Matrix3x3{ arg.x(),      0., 0.,
                               0., arg.y(), 0.,
                               0.,      0., arg.z()};
    }

    constexpr Matrix3x3 crossmat(const Vector3d &v)
    {
        return Matrix3x3{ static_cast<scalar>(0.), -v.z(), v.y(),
                          v.z(), static_cast<scalar>(0.), -v.x(),
                          -v.y(), v.x(), static_cast<scalar>(0.) };
    }


    //
    // Vector4d impl
    //

    constexpr Vector4d::Vector4d() : base_type{} {}

    constexpr Vector4d::Vector4d(scalar m, scalar x, scalar y, scalar z) :
        base_type{ m, x, y, z } {}

    constexpr Vector4d::Vector4d(scalar val) :
        base_type{ val, val, val, val } {}

    constexpr_ Vector4d::Vector4d(const base_type &arr) :
        base_type(arr) {}

    constexpr_ Vector4d& Vector4d::normalize()
    {
        return *this /= safe_norm();
    }

    constexpr_ Vector4d& Vector4d::norm(scalar val)
    {
        if (norm() > eps) {
            return normalize() *= val;
        }
        else {
            (*this)[0] = val;
            return *this;
        }
    }

    constexpr_ scalar Vector4d::norm() const
    {
        return std::sqrt((*this)[0] * (*this)[0] +
            (*this)[1] * (*this)[1] +
            (*this)[2] * (*this)[2] +
            (*this)[3] * (*this)[3]);
    }

    constexpr_ scalar Vector4d::safe_norm(scalar tol) const
    {
        return std::max(norm(), std::abs(tol));
    }

    constexpr Vector4d Vector4d::zeros()
    {
        return Vector4d{};
    }

    constexpr Vector4d Vector4d::ones()
    {
        return Vector4d{ static_cast<scalar>(1.) };
    }

    future_constexpr_ Vector4d& Vector4d::operator+=(const Vector4d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::plus<scalar>());
        return *this;
    }

    future_constexpr_ Vector4d& Vector4d::operator-=(const Vector4d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::minus<scalar>());
        return *this;
    }

    future_constexpr_ Vector4d& Vector4d::operator*=(const Vector4d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::multiplies<scalar>());
        return *this;
    }

    future_constexpr_ Vector4d& Vector4d::operator/=(const Vector4d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::divides<scalar>());
        return *this;
    }

    future_constexpr_ Vector4d& Vector4d::operator=(scalar val)
    {
        std::fill(this->begin(), this->end(), val);
        return *this;
    }

    constexpr_ Vector4d& Vector4d::operator+=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i += val;
        }
        return *this;
    }

    constexpr_ Vector4d& Vector4d::operator-=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i -= val;
        }
        return *this;
    }

    constexpr_ Vector4d& Vector4d::operator*=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i *= val;
        }
        return *this;
    }

    constexpr_ Vector4d& Vector4d::operator/=(scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        for (auto &&v_i : *this) {
            v_i *= invval;
        }
        return *this;
    }

    constexpr_ Vector4d& Vector4d::operator=(const base_type &arr)
    {
        base_type::operator=(arr);
        return *this;
    }

    constexpr_ Vector4d normalize(Vector4d arg)
    {
        return arg.normalize();
    }

    constexpr_ scalar norm(const Vector4d &arg)
    {
        return arg.norm();
    }

    constexpr scalar dot(const Vector4d &lhs, const Vector4d &rhs)
    {
        return lhs[0] * rhs[0] +
            lhs[1] * rhs[1] +
            lhs[2] * rhs[2] +
            lhs[3] * rhs[3];
    }

    constexpr_ Vector4d sqrt(const Vector4d &arg)
    {
        return Vector4d{ std::sqrt(arg[0]),
            std::sqrt(arg[1]),
            std::sqrt(arg[2]),
            std::sqrt(arg[3]) };
    }

    constexpr_ Vector4d abs(const Vector4d &arg)
    {
        return Vector4d{ std::abs(arg[0]),
            std::abs(arg[1]),
            std::abs(arg[2]),
            std::abs(arg[3]) };
    }

    constexpr Vector4d operator+(const Vector4d &lhs, const Vector4d &rhs)
    {
        return Vector4d{ lhs[0] + rhs[0],
            lhs[1] + rhs[1],
            lhs[2] + rhs[2],
            lhs[3] + rhs[3] };
    }

    constexpr Vector4d operator-(const Vector4d &rhs)
    {
        return Vector4d{ -rhs[0],
            -rhs[1],
            -rhs[2],
            -rhs[3] };
    }

    constexpr Vector4d operator-(const Vector4d &lhs, const Vector4d &rhs)
    {
        return Vector4d{ lhs[0] - rhs[0],
            lhs[1] - rhs[1],
            lhs[2] - rhs[2],
            lhs[3] - rhs[3] };
    }

    constexpr Vector4d operator*(const Vector4d &lhs, const Vector4d &rhs)
    {
        return Vector4d{ lhs[0] * rhs[0],
            lhs[1] * rhs[1],
            lhs[2] * rhs[2],
            lhs[3] * rhs[3] };
    }

    constexpr Vector4d operator/(const Vector4d &lhs, const Vector4d &rhs)
    {
        return Vector4d{ lhs[0] / rhs[0],
            lhs[1] / rhs[1],
            lhs[2] / rhs[2],
            lhs[3] / rhs[3] };
    }

    constexpr Vector4d operator+(const Vector4d &lhs, scalar val)
    {
        return Vector4d{ lhs[0] + val,
            lhs[1] + val,
            lhs[2] + val,
            lhs[3] + val };
    }

    constexpr Vector4d operator+(scalar val, const Vector4d &rhs)
    {
        return Vector4d{ val + rhs[0],
            val + rhs[1],
            val + rhs[2],
            val + rhs[3] };
    }

    constexpr Vector4d operator-(const Vector4d &lhs, scalar val)
    {
        return Vector4d{ lhs[0] - val,
            lhs[1] - val,
            lhs[2] - val,
            lhs[3] - val };
    }

    constexpr Vector4d operator-(scalar val, const Vector4d &rhs)
    {
        return Vector4d{ val - rhs[0],
            val - rhs[1],
            val - rhs[2],
            val - rhs[3] };
    }

    constexpr Vector4d operator*(const Vector4d &lhs, scalar val)
    {
        return Vector4d{ lhs[0] * val,
            lhs[1] * val,
            lhs[2] * val,
            lhs[3] * val };
    }

    constexpr Vector4d operator*(scalar val, const Vector4d &rhs)
    {
        return Vector4d{ val * rhs[0],
            val * rhs[1],
            val * rhs[2],
            val * rhs[3] };
    }

    constexpr_ Vector4d operator/(const Vector4d &lhs, scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        return Vector4d{ lhs[0] * invval,
            lhs[1] * invval,
            lhs[2] * invval,
            lhs[3] * invval };
    }

    constexpr Vector4d operator/(scalar val, const Vector4d &rhs)
    {
        return Vector4d{ val / rhs[0],
            val / rhs[1],
            val / rhs[2],
            val / rhs[3] };
    }

    inline std::ostream& operator<<(std::ostream &os, const Vector4d &rhs)
    {
        os << rhs.m() << ' ' << rhs.x() << ' ' << rhs.y() << ' ' << rhs.z();
        return os;
    }


    //
    // Matrix4x3 impl
    //

    constexpr Matrix4x3::Matrix4x3() : base_type{} {}

    constexpr Matrix4x3::Matrix4x3(scalar m1, scalar m2, scalar m3,
        scalar x1, scalar x2, scalar x3,
        scalar y1, scalar y2, scalar y3,
        scalar z1, scalar z2, scalar z3) :
        base_type{ m1, x1, y1, z1,
        m2, x2, y2, z2,
        m3, x3, y3, z3 } {}

    constexpr Matrix4x3::Matrix4x3(scalar val) :
        base_type{ val, val, val, val,
        val, val, val, val,
        val, val, val, val } {}

    constexpr_ Matrix4x3::Matrix4x3(const base_type &arr) :
        base_type(arr) {}

    constexpr Matrix4x3 Matrix4x3::zeros()
    {
        return Matrix4x3{};
    }

    constexpr Matrix4x3 Matrix4x3::ones()
    {
        return Matrix4x3{ static_cast<scalar>(1.) };
    }

    constexpr const scalar& Matrix4x3::operator()(std::size_t i, std::size_t j) const
    {
        return operator[](i + 4u * j);
    }

    constexpr_ scalar& Matrix4x3::operator()(std::size_t i, std::size_t j)
    {
        return operator[](i + 4u * j);
    }

    future_constexpr_ Matrix4x3& Matrix4x3::operator+=(const Matrix4x3 &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::plus<scalar>());
        return *this;
    }

    future_constexpr_ Matrix4x3& Matrix4x3::operator-=(const Matrix4x3 &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::minus<scalar>());
        return *this;
    }

    future_constexpr_ Matrix4x3& Matrix4x3::operator=(scalar val)
    {
        std::fill(this->begin(), this->end(), val);
        return *this;
    }

    constexpr_ Matrix4x3& Matrix4x3::operator+=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij += val;
        }
        return *this;
    }

    constexpr_ Matrix4x3& Matrix4x3::operator-=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij -= val;
        }
        return *this;
    }

    constexpr_ Matrix4x3& Matrix4x3::operator*=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij *= val;
        }
        return *this;
    }

    constexpr_ Matrix4x3& Matrix4x3::operator/=(scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        for (auto &&m_ij : *this) {
            m_ij *= invval;
        }
        return *this;
    }

    constexpr_ Matrix4x3& Matrix4x3::operator=(const base_type &arr)
    {
        base_type::operator=(arr);
        return *this;
    }

    future_constexpr_ scalar sumsqr(const Matrix4x3 &arg)
    {
        return std::accumulate(arg.cbegin(), arg.cend(),
            static_cast<scalar>(0.),
            [](scalar accum, scalar arg_ij) { return accum + arg_ij * arg_ij; });
    }

    future_constexpr_ scalar sumabs(const Matrix4x3 &arg)
    {
        return std::accumulate(arg.cbegin(), arg.cend(),
            static_cast<scalar>(0.),
            [](scalar accum, scalar arg_ij) { return accum + std::abs(arg_ij); });
    }

    constexpr scalar dot(const Matrix4x3 &lhs, const Matrix4x3 &rhs)
    {
        return lhs[0] * rhs[0] +
            lhs[1] * rhs[1] +
            lhs[2] * rhs[2] +
            lhs[3] * rhs[3] +
            lhs[4] * rhs[4] +
            lhs[5] * rhs[5] +
            lhs[6] * rhs[6] +
            lhs[7] * rhs[7] +
            lhs[8] * rhs[8] +
            lhs[9] * rhs[9] +
            lhs[10] * rhs[10] +
            lhs[11] * rhs[11];
    }

    constexpr_ Matrix4x3 sqrt(const Matrix4x3 &arg)
    {
        return Matrix4x3{ std::sqrt(arg[0]), std::sqrt(arg[4]), std::sqrt(arg[8]),
            std::sqrt(arg[1]), std::sqrt(arg[5]), std::sqrt(arg[9]),
            std::sqrt(arg[2]), std::sqrt(arg[6]), std::sqrt(arg[10]),
            std::sqrt(arg[3]), std::sqrt(arg[7]), std::sqrt(arg[11]) };
    }

    constexpr_ Matrix4x3 abs(const Matrix4x3 &arg)
    {
        return Matrix4x3{ std::abs(arg[0]), std::abs(arg[4]), std::abs(arg[8]),
            std::abs(arg[1]), std::abs(arg[5]), std::abs(arg[9]),
            std::abs(arg[2]), std::abs(arg[6]), std::abs(arg[10]),
            std::abs(arg[3]), std::abs(arg[7]), std::abs(arg[11]) };
    }

    constexpr Matrix4x3 operator+(const Matrix4x3 &lhs, const Matrix4x3 &rhs)
    {
        return Matrix4x3{ lhs[0] + rhs[0], lhs[4] + rhs[4], lhs[8] + rhs[8],
            lhs[1] + rhs[1], lhs[5] + rhs[5], lhs[9] + rhs[9],
            lhs[2] + rhs[2], lhs[6] + rhs[6], lhs[10] + rhs[10],
            lhs[3] + rhs[3], lhs[7] + rhs[7], lhs[11] + rhs[11] };
    }

    constexpr Matrix4x3 operator-(const Matrix4x3 &rhs)
    {
        return Matrix4x3{ -rhs[0], -rhs[4], -rhs[8],
            -rhs[1], -rhs[5], -rhs[9],
            -rhs[2], -rhs[6], -rhs[10],
            -rhs[3], -rhs[7], -rhs[11] };
    }

    constexpr Matrix4x3 operator-(const Matrix4x3 &lhs, const Matrix4x3 &rhs)
    {
        return Matrix4x3{ lhs[0] - rhs[0], lhs[4] - rhs[4], lhs[8] - rhs[8],
            lhs[1] - rhs[1], lhs[5] - rhs[5], lhs[9] - rhs[9],
            lhs[2] - rhs[2], lhs[6] - rhs[6], lhs[10] - rhs[10],
            lhs[3] - rhs[3], lhs[7] - rhs[7], lhs[11] - rhs[11] };
    }

    constexpr Matrix4x3 operator+(const Matrix4x3 &lhs, scalar val)
    {
        return Matrix4x3{ lhs[0] + val, lhs[4] + val, lhs[8] + val,
            lhs[1] + val, lhs[5] + val, lhs[9] + val,
            lhs[2] + val, lhs[6] + val, lhs[10] + val,
            lhs[3] + val, lhs[7] + val, lhs[11] + val };
    }

    constexpr Matrix4x3 operator+(scalar val, const Matrix4x3 &rhs)
    {
        return Matrix4x3{ val + rhs[0], val + rhs[4], val + rhs[8],
            val + rhs[1], val + rhs[5], val + rhs[9],
            val + rhs[2], val + rhs[6], val + rhs[10],
            val + rhs[3], val + rhs[7], val + rhs[11] };
    }

    constexpr Matrix4x3 operator-(const Matrix4x3 &lhs, scalar val)
    {
        return Matrix4x3{ lhs[0] - val, lhs[4] - val, lhs[8] - val,
            lhs[1] - val, lhs[5] - val, lhs[9] - val,
            lhs[2] - val, lhs[6] - val, lhs[10] - val,
            lhs[3] - val, lhs[7] - val, lhs[11] - val };
    }

    constexpr Matrix4x3 operator-(scalar val, const Matrix4x3 &rhs)
    {
        return Matrix4x3{ val - rhs[0], val - rhs[4], val - rhs[8],
            val - rhs[1], val - rhs[5], val - rhs[9],
            val - rhs[2], val - rhs[6], val - rhs[10],
            val - rhs[3], val - rhs[7], val - rhs[11] };
    }

    constexpr Matrix4x3 operator*(const Matrix4x3 &lhs, scalar val)
    {
        return Matrix4x3{ lhs[0] * val, lhs[4] * val, lhs[8] * val,
            lhs[1] * val, lhs[5] * val, lhs[9] * val,
            lhs[2] * val, lhs[6] * val, lhs[10] * val,
            lhs[3] * val, lhs[7] * val, lhs[11] * val };
    }

    constexpr Matrix4x3 operator*(scalar val, const Matrix4x3 &rhs)
    {
        return Matrix4x3{ val * rhs[0], val * rhs[4], val * rhs[8],
            val * rhs[1], val * rhs[5], val * rhs[9],
            val * rhs[2], val * rhs[6], val * rhs[10],
            val * rhs[3], val * rhs[7], val * rhs[11] };
    }

    constexpr_ Matrix4x3 operator/(const Matrix4x3 &lhs, scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        return Matrix4x3{ lhs[0] * invval, lhs[4] * invval, lhs[8] * invval,
            lhs[1] * invval, lhs[5] * invval, lhs[9] * invval,
            lhs[2] * invval, lhs[6] * invval, lhs[10] * invval,
            lhs[3] * invval, lhs[7] * invval, lhs[11] * invval };
    }

    inline std::ostream& operator<<(std::ostream &os, const Matrix4x3 &rhs)
    {
        os << rhs.m1() << ' ' << rhs.m2() << ' ' << rhs.m3() << '\n'
            << rhs.x1() << ' ' << rhs.x2() << ' ' << rhs.x3() << '\n'
            << rhs.y1() << ' ' << rhs.y2() << ' ' << rhs.y3() << '\n'
            << rhs.z1() << ' ' << rhs.z2() << ' ' << rhs.z3();
        return os;
    }

    constexpr Vector4d operator*(const Matrix4x3 &lhs, const Vector3d &rhs)
    {
        return Vector4d{ lhs[0] * rhs[0] + lhs[4] * rhs[1] + lhs[8] * rhs[2],
            lhs[1] * rhs[0] + lhs[5] * rhs[1] + lhs[9] * rhs[2],
            lhs[2] * rhs[0] + lhs[6] * rhs[1] + lhs[10] * rhs[2],
            lhs[3] * rhs[0] + lhs[7] * rhs[1] + lhs[11] * rhs[2] };
    }

    constexpr Matrix4x3 outer(const Vector4d &lhs, const Vector3d &rhs)
    {
        return Matrix4x3{ lhs[0] * rhs[0], lhs[0] * rhs[1], lhs[0] * rhs[2],
            lhs[1] * rhs[0], lhs[1] * rhs[1], lhs[1] * rhs[2],
            lhs[2] * rhs[0], lhs[2] * rhs[1], lhs[2] * rhs[2],
            lhs[3] * rhs[0], lhs[3] * rhs[1], lhs[3] * rhs[2] };
    }


    //
    // Vector5d impl
    //

    constexpr Vector5d::Vector5d() : base_type{} {}

    constexpr Vector5d::Vector5d(scalar r, scalar m, scalar x, scalar y, scalar z) :
        base_type{ r, m, x, y, z } {}

    constexpr Vector5d::Vector5d(scalar val) :
        base_type{ val, val, val, val, val } {}

    constexpr_ Vector5d::Vector5d(const base_type &arr) :
        base_type(arr) {}

    constexpr_ Vector5d& Vector5d::normalize()
    {
        return *this /= safe_norm();
    }

    constexpr_ Vector5d& Vector5d::norm(scalar val)
    {
        if (norm() > eps) {
            return normalize() *= val;
        }
        else {
            (*this)[0] = val;
            return *this;
        }
    }

    constexpr_ scalar Vector5d::norm() const
    {
        return std::sqrt((*this)[0] * (*this)[0] +
            (*this)[1] * (*this)[1] +
            (*this)[2] * (*this)[2] +
            (*this)[3] * (*this)[3] +
            (*this)[4] * (*this)[4]);
    }

    constexpr_ scalar Vector5d::safe_norm(scalar tol) const
    {
        return std::max(norm(), std::abs(tol));
    }

    constexpr Vector5d Vector5d::zeros()
    {
        return Vector5d{};
    }

    constexpr Vector5d Vector5d::ones()
    {
        return Vector5d{ static_cast<scalar>(1.) };
    }

    future_constexpr_ Vector5d& Vector5d::operator+=(const Vector5d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::plus<scalar>());
        return *this;
    }

    future_constexpr_ Vector5d& Vector5d::operator-=(const Vector5d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::minus<scalar>());
        return *this;
    }

    future_constexpr_ Vector5d& Vector5d::operator*=(const Vector5d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::multiplies<scalar>());
        return *this;
    }

    future_constexpr_ Vector5d& Vector5d::operator/=(const Vector5d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::divides<scalar>());
        return *this;
    }

    future_constexpr_ Vector5d& Vector5d::operator=(scalar val)
    {
        std::fill(this->begin(), this->end(), val);
        return *this;
    }

    constexpr_ Vector5d& Vector5d::operator+=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i += val;
        }
        return *this;
    }

    constexpr_ Vector5d& Vector5d::operator-=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i -= val;
        }
        return *this;
    }

    constexpr_ Vector5d& Vector5d::operator*=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i *= val;
        }
        return *this;
    }

    constexpr_ Vector5d& Vector5d::operator/=(scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        for (auto &&v_i : *this) {
            v_i *= invval;
        }
        return *this;
    }

    constexpr_ Vector5d& Vector5d::operator=(const base_type &arr)
    {
        base_type::operator=(arr);
        return *this;
    }

    constexpr_ Vector5d normalize(Vector5d arg)
    {
        return arg.normalize();
    }

    constexpr_ scalar norm(const Vector5d &arg)
    {
        return arg.norm();
    }

    constexpr scalar dot(const Vector5d &lhs, const Vector5d &rhs)
    {
        return lhs[0] * rhs[0] +
            lhs[1] * rhs[1] +
            lhs[2] * rhs[2] +
            lhs[3] * rhs[3] +
            lhs[4] * rhs[4];
    }

    constexpr_ Vector5d sqrt(const Vector5d &arg)
    {
        return Vector5d{ std::sqrt(arg[0]),
            std::sqrt(arg[1]),
            std::sqrt(arg[2]),
            std::sqrt(arg[3]),
            std::sqrt(arg[4]) };
    }

    constexpr_ Vector5d abs(const Vector5d &arg)
    {
        return Vector5d{ std::abs(arg[0]),
            std::abs(arg[1]),
            std::abs(arg[2]),
            std::abs(arg[3]),
            std::abs(arg[4]) };
    }

    constexpr Vector5d operator+(const Vector5d &lhs, const Vector5d &rhs)
    {
        return Vector5d{ lhs[0] + rhs[0],
            lhs[1] + rhs[1],
            lhs[2] + rhs[2],
            lhs[3] + rhs[3],
            lhs[4] + rhs[4] };
    }

    constexpr Vector5d operator-(const Vector5d &rhs)
    {
        return Vector5d{ -rhs[0],
            -rhs[1],
            -rhs[2],
            -rhs[3],
            -rhs[4] };
    }

    constexpr Vector5d operator-(const Vector5d &lhs, const Vector5d &rhs)
    {
        return Vector5d{ lhs[0] - rhs[0],
            lhs[1] - rhs[1],
            lhs[2] - rhs[2],
            lhs[3] - rhs[3],
            lhs[4] - rhs[4] };
    }

    constexpr Vector5d operator*(const Vector5d &lhs, const Vector5d &rhs)
    {
        return Vector5d{ lhs[0] * rhs[0],
            lhs[1] * rhs[1],
            lhs[2] * rhs[2],
            lhs[3] * rhs[3],
            lhs[4] * rhs[4] };
    }

    constexpr Vector5d operator/(const Vector5d &lhs, const Vector5d &rhs)
    {
        return Vector5d{ lhs[0] / rhs[0],
            lhs[1] / rhs[1],
            lhs[2] / rhs[2],
            lhs[3] / rhs[3],
            lhs[4] / rhs[4] };
    }

    constexpr Vector5d operator+(const Vector5d &lhs, scalar val)
    {
        return Vector5d{ lhs[0] + val,
            lhs[1] + val,
            lhs[2] + val,
            lhs[3] + val,
            lhs[4] + val };
    }

    constexpr Vector5d operator+(scalar val, const Vector5d &rhs)
    {
        return Vector5d{ val + rhs[0],
            val + rhs[1],
            val + rhs[2],
            val + rhs[3],
            val + rhs[4] };
    }

    constexpr Vector5d operator-(const Vector5d &lhs, scalar val)
    {
        return Vector5d{ lhs[0] - val,
            lhs[1] - val,
            lhs[2] - val,
            lhs[3] - val,
            lhs[4] - val };
    }

    constexpr Vector5d operator-(scalar val, const Vector5d &rhs)
    {
        return Vector5d{ val - rhs[0],
            val - rhs[1],
            val - rhs[2],
            val - rhs[3],
            val - rhs[4] };
    }

    constexpr Vector5d operator*(const Vector5d &lhs, scalar val)
    {
        return Vector5d{ lhs[0] * val,
            lhs[1] * val,
            lhs[2] * val,
            lhs[3] * val,
            lhs[4] * val };
    }

    constexpr Vector5d operator*(scalar val, const Vector5d &rhs)
    {
        return Vector5d{ val * rhs[0],
            val * rhs[1],
            val * rhs[2],
            val * rhs[3],
            val * rhs[4] };
    }

    constexpr_ Vector5d operator/(const Vector5d &lhs, scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        return Vector5d{ lhs[0] * invval,
            lhs[1] * invval,
            lhs[2] * invval,
            lhs[3] * invval,
            lhs[4] * invval };
    }

    constexpr Vector5d operator/(scalar val, const Vector5d &rhs)
    {
        return Vector5d{ val / rhs[0],
            val / rhs[1],
            val / rhs[2],
            val / rhs[3],
            val / rhs[4] };
    }

    inline std::ostream& operator<<(std::ostream &os, const Vector5d &rhs)
    {
        os << rhs.r() << ' ' << rhs.m() << ' ' << rhs.x() << ' ' << rhs.y() << ' ' << rhs.z();
        return os;
    }


    //
    // Matrix5x3 impl
    //

    constexpr Matrix5x3::Matrix5x3() : base_type{} {}

    constexpr Matrix5x3::Matrix5x3(scalar r1, scalar r2, scalar r3,
        scalar m1, scalar m2, scalar m3,
        scalar x1, scalar x2, scalar x3,
        scalar y1, scalar y2, scalar y3,
        scalar z1, scalar z2, scalar z3) :
        base_type{ r1, m1, x1, y1, z1,
        r2, m2, x2, y2, z2,
        r3, m3, x3, y3, z3 } {}

    constexpr Matrix5x3::Matrix5x3(scalar val) :
        base_type{ val, val, val, val, val,
        val, val, val, val, val,
        val, val, val, val, val } {}

    constexpr_ Matrix5x3::Matrix5x3(const base_type &arr) :
        base_type(arr) {}

    constexpr Matrix5x3 Matrix5x3::zeros()
    {
        return Matrix5x3{};
    }

    constexpr Matrix5x3 Matrix5x3::ones()
    {
        return Matrix5x3{ static_cast<scalar>(1.) };
    }

    constexpr const scalar& Matrix5x3::operator()(std::size_t i, std::size_t j) const
    {
        return operator[](i + 5u * j);
    }

    constexpr_ scalar& Matrix5x3::operator()(std::size_t i, std::size_t j)
    {
        return operator[](i + 5u * j);
    }

    future_constexpr_ Matrix5x3& Matrix5x3::operator+=(const Matrix5x3 &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::plus<scalar>());
        return *this;
    }

    future_constexpr_ Matrix5x3& Matrix5x3::operator-=(const Matrix5x3 &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::minus<scalar>());
        return *this;
    }

    future_constexpr_ Matrix5x3& Matrix5x3::operator=(scalar val)
    {
        std::fill(this->begin(), this->end(), val);
        return *this;
    }

    constexpr_ Matrix5x3& Matrix5x3::operator+=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij += val;
        }
        return *this;
    }

    constexpr_ Matrix5x3& Matrix5x3::operator-=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij -= val;
        }
        return *this;
    }

    constexpr_ Matrix5x3& Matrix5x3::operator*=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij *= val;
        }
        return *this;
    }

    constexpr_ Matrix5x3& Matrix5x3::operator/=(scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        for (auto &&m_ij : *this) {
            m_ij *= invval;
        }
        return *this;
    }

    constexpr_ Matrix5x3& Matrix5x3::operator=(const base_type &arr)
    {
        base_type::operator=(arr);
        return *this;
    }

    future_constexpr_ scalar sumsqr(const Matrix5x3 &arg)
    {
        return std::accumulate(arg.cbegin(), arg.cend(),
            static_cast<scalar>(0.),
            [](scalar accum, scalar arg_ij) { return accum + arg_ij * arg_ij; });
    }

    future_constexpr_ scalar sumabs(const Matrix5x3 &arg)
    {
        return std::accumulate(arg.cbegin(), arg.cend(),
            static_cast<scalar>(0.),
            [](scalar accum, scalar arg_ij) { return accum + std::abs(arg_ij); });
    }

    constexpr scalar dot(const Matrix5x3 &lhs, const Matrix5x3 &rhs)
    {
        return lhs[0] * rhs[0] +
            lhs[1] * rhs[1] +
            lhs[2] * rhs[2] +
            lhs[3] * rhs[3] +
            lhs[4] * rhs[4] +
            lhs[5] * rhs[5] +
            lhs[6] * rhs[6] +
            lhs[7] * rhs[7] +
            lhs[8] * rhs[8] +
            lhs[9] * rhs[9] +
            lhs[10] * rhs[10] +
            lhs[11] * rhs[11] +
            lhs[12] * rhs[12] +
            lhs[13] * rhs[13] +
            lhs[14] * rhs[14];
    }

    constexpr_ Matrix5x3 sqrt(const Matrix5x3 &arg)
    {
        return Matrix5x3{ std::sqrt(arg[0]), std::sqrt(arg[5]), std::sqrt(arg[10]),
            std::sqrt(arg[1]), std::sqrt(arg[6]), std::sqrt(arg[11]),
            std::sqrt(arg[2]), std::sqrt(arg[7]), std::sqrt(arg[12]),
            std::sqrt(arg[3]), std::sqrt(arg[8]), std::sqrt(arg[13]),
            std::sqrt(arg[4]), std::sqrt(arg[9]), std::sqrt(arg[14]) };
    }

    constexpr_ Matrix5x3 abs(const Matrix5x3 &arg)
    {
        return Matrix5x3{ std::abs(arg[0]), std::abs(arg[5]), std::abs(arg[10]),
            std::abs(arg[1]), std::abs(arg[6]), std::abs(arg[11]),
            std::abs(arg[2]), std::abs(arg[7]), std::abs(arg[12]),
            std::abs(arg[3]), std::abs(arg[8]), std::abs(arg[13]),
            std::abs(arg[4]), std::abs(arg[9]), std::abs(arg[14]) };
    }

    constexpr Matrix5x3 operator+(const Matrix5x3 &lhs, const Matrix5x3 &rhs)
    {
        return Matrix5x3{ lhs[0] + rhs[0], lhs[5] + rhs[5], lhs[10] + rhs[10],
            lhs[1] + rhs[1], lhs[6] + rhs[6], lhs[11] + rhs[11],
            lhs[2] + rhs[2], lhs[7] + rhs[7], lhs[12] + rhs[12],
            lhs[3] + rhs[3], lhs[8] + rhs[8], lhs[13] + rhs[13],
            lhs[4] + rhs[4], lhs[9] + rhs[9], lhs[14] + rhs[14] };
    }

    constexpr Matrix5x3 operator-(const Matrix5x3 &rhs)
    {
        return Matrix5x3{ -rhs[0], -rhs[5], -rhs[10],
            -rhs[1], -rhs[6], -rhs[11],
            -rhs[2], -rhs[7], -rhs[12],
            -rhs[3], -rhs[8], -rhs[13],
            -rhs[4], -rhs[9], -rhs[14] };
    }

    constexpr Matrix5x3 operator-(const Matrix5x3 &lhs, const Matrix5x3 &rhs)
    {
        return Matrix5x3{ lhs[0] - rhs[0], lhs[5] - rhs[5], lhs[10] - rhs[10],
            lhs[1] - rhs[1], lhs[6] - rhs[6], lhs[11] - rhs[11],
            lhs[2] - rhs[2], lhs[7] - rhs[7], lhs[12] - rhs[12],
            lhs[3] - rhs[3], lhs[8] - rhs[8], lhs[13] - rhs[13],
            lhs[4] - rhs[4], lhs[9] - rhs[9], lhs[14] - rhs[14] };
    }

    constexpr Matrix5x3 operator+(const Matrix5x3 &lhs, scalar val)
    {
        return Matrix5x3{ lhs[0] + val, lhs[5] + val, lhs[10] + val,
            lhs[1] + val, lhs[6] + val, lhs[11] + val,
            lhs[2] + val, lhs[7] + val, lhs[12] + val,
            lhs[3] + val, lhs[8] + val, lhs[13] + val,
            lhs[4] + val, lhs[9] + val, lhs[14] + val };
    }

    constexpr Matrix5x3 operator+(scalar val, const Matrix5x3 &rhs)
    {
        return Matrix5x3{ val + rhs[0], val + rhs[5], val + rhs[10],
            val + rhs[1], val + rhs[6], val + rhs[11],
            val + rhs[2], val + rhs[7], val + rhs[12],
            val + rhs[3], val + rhs[8], val + rhs[13],
            val + rhs[4], val + rhs[9], val + rhs[14] };
    }

    constexpr Matrix5x3 operator-(const Matrix5x3 &lhs, scalar val)
    {
        return Matrix5x3{ lhs[0] - val, lhs[5] - val, lhs[10] - val,
            lhs[1] - val, lhs[6] - val, lhs[11] - val,
            lhs[2] - val, lhs[7] - val, lhs[12] - val,
            lhs[3] - val, lhs[8] - val, lhs[13] - val,
            lhs[4] - val, lhs[9] - val, lhs[14] - val };
    }

    constexpr Matrix5x3 operator-(scalar val, const Matrix5x3 &rhs)
    {
        return Matrix5x3{ val - rhs[0], val - rhs[5], val - rhs[10],
            val - rhs[1], val - rhs[6], val - rhs[11],
            val - rhs[2], val - rhs[7], val - rhs[12],
            val - rhs[3], val - rhs[8], val - rhs[13],
            val - rhs[4], val - rhs[9], val - rhs[14] };
    }

    constexpr Matrix5x3 operator*(const Matrix5x3 &lhs, scalar val)
    {
        return Matrix5x3{ lhs[0] * val, lhs[5] * val, lhs[10] * val,
            lhs[1] * val, lhs[6] * val, lhs[11] * val,
            lhs[2] * val, lhs[7] * val, lhs[12] * val,
            lhs[3] * val, lhs[8] * val, lhs[13] * val,
            lhs[4] * val, lhs[9] * val, lhs[14] * val };
    }

    constexpr Matrix5x3 operator*(scalar val, const Matrix5x3 &rhs)
    {
        return Matrix5x3{ val * rhs[0], val * rhs[5], val * rhs[10],
            val * rhs[1], val * rhs[6], val * rhs[11],
            val * rhs[2], val * rhs[7], val * rhs[12],
            val * rhs[3], val * rhs[8], val * rhs[13],
            val * rhs[4], val * rhs[9], val * rhs[14] };
    }

    constexpr_ Matrix5x3 operator/(const Matrix5x3 &lhs, scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        return Matrix5x3{ lhs[0] * invval, lhs[5] * invval, lhs[10] * invval,
            lhs[1] * invval, lhs[6] * invval, lhs[11] * invval,
            lhs[2] * invval, lhs[7] * invval, lhs[12] * invval,
            lhs[3] * invval, lhs[8] * invval, lhs[13] * invval,
            lhs[4] * invval, lhs[9] * invval, lhs[14] * invval };
    }

    inline std::ostream& operator<<(std::ostream &os, const Matrix5x3 &rhs)
    {
        os << rhs.r1() << ' ' << rhs.r2() << ' ' << rhs.r3() << '\n'
            << rhs.m1() << ' ' << rhs.m2() << ' ' << rhs.m3() << '\n'
            << rhs.x1() << ' ' << rhs.x2() << ' ' << rhs.x3() << '\n'
            << rhs.y1() << ' ' << rhs.y2() << ' ' << rhs.y3() << '\n'
            << rhs.z1() << ' ' << rhs.z2() << ' ' << rhs.z3();
        return os;
    }

    constexpr Vector5d operator*(const Matrix5x3 &lhs, const Vector3d &rhs)
    {
        return Vector5d{ lhs[0] * rhs[0] + lhs[5] * rhs[1] + lhs[10] * rhs[2],
            lhs[1] * rhs[0] + lhs[6] * rhs[1] + lhs[11] * rhs[2],
            lhs[2] * rhs[0] + lhs[7] * rhs[1] + lhs[12] * rhs[2],
            lhs[3] * rhs[0] + lhs[8] * rhs[1] + lhs[13] * rhs[2],
            lhs[4] * rhs[0] + lhs[9] * rhs[1] + lhs[14] * rhs[2] };
    }

    constexpr Matrix5x3 outer(const Vector5d &lhs, const Vector3d &rhs)
    {
        return Matrix5x3{ lhs[0] * rhs[0], lhs[0] * rhs[1], lhs[0] * rhs[2],
            lhs[1] * rhs[0], lhs[1] * rhs[1], lhs[1] * rhs[2],
            lhs[2] * rhs[0], lhs[2] * rhs[1], lhs[2] * rhs[2],
            lhs[3] * rhs[0], lhs[3] * rhs[1], lhs[3] * rhs[2],
            lhs[4] * rhs[0], lhs[4] * rhs[1], lhs[4] * rhs[2] };
    }


    //
    // Vector6d impl
    //

    constexpr Vector6d::Vector6d() : base_type{} {}

    constexpr Vector6d::Vector6d(scalar q, scalar r, scalar m, scalar x, scalar y, scalar z) :
        base_type{ q, r, m, x, y, z } {}

    constexpr Vector6d::Vector6d(scalar val) :
        base_type{ val, val, val, val, val, val } {}

    constexpr_ Vector6d::Vector6d(const base_type &arr) :
        base_type(arr) {}

    constexpr Vector6d::Vector6d(const Vector5d &v,
        scalar z) :
        base_type{ v[0], v[1], v[2], v[3], v[4], z } {}

    constexpr Vector6d::Vector6d(const Vector5d &v) :
        base_type{ v[0], v[1], v[2], v[3], v[4], 0. } {}

    constexpr_ Vector6d& Vector6d::normalize()
    {
        return *this /= safe_norm();
    }

    constexpr_ Vector6d& Vector6d::norm(scalar val)
    {
        if (norm() > eps) {
            return normalize() *= val;
        }
        else {
            (*this)[0] = val;
            return *this;
        }
    }

    constexpr_ scalar Vector6d::norm() const
    {
        return std::sqrt((*this)[0] * (*this)[0] +
            (*this)[1] * (*this)[1] +
            (*this)[2] * (*this)[2] +
            (*this)[3] * (*this)[3] +
            (*this)[4] * (*this)[4] +
            (*this)[5] * (*this)[5]);
    }

    constexpr_ scalar Vector6d::safe_norm(scalar tol) const
    {
        return std::max(norm(), std::abs(tol));
    }

    constexpr Vector6d Vector6d::zeros()
    {
        return Vector6d{};
    }

    constexpr Vector6d Vector6d::ones()
    {
        return Vector6d{ static_cast<scalar>(1.) };
    }

    future_constexpr_ Vector6d& Vector6d::operator+=(const Vector6d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::plus<scalar>());
        return *this;
    }

    future_constexpr_ Vector6d& Vector6d::operator-=(const Vector6d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::minus<scalar>());
        return *this;
    }

    future_constexpr_ Vector6d& Vector6d::operator*=(const Vector6d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::multiplies<scalar>());
        return *this;
    }

    future_constexpr_ Vector6d& Vector6d::operator/=(const Vector6d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::divides<scalar>());
        return *this;
    }

    future_constexpr_ Vector6d& Vector6d::operator=(scalar val)
    {
        std::fill(this->begin(), this->end(), val);
        return *this;
    }

    constexpr_ Vector6d& Vector6d::operator+=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i += val;
        }
        return *this;
    }

    constexpr_ Vector6d& Vector6d::operator-=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i -= val;
        }
        return *this;
    }

    constexpr_ Vector6d& Vector6d::operator*=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i *= val;
        }
        return *this;
    }

    constexpr_ Vector6d& Vector6d::operator/=(scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        for (auto &&v_i : *this) {
            v_i *= invval;
        }
        return *this;
    }

    constexpr_ Vector6d& Vector6d::operator=(const base_type &arr)
    {
        base_type::operator=(arr);
        return *this;
    }

    constexpr_ Vector6d normalize(Vector6d arg)
    {
        return arg.normalize();
    }

    constexpr_ scalar norm(const Vector6d &arg)
    {
        return arg.norm();
    }

    constexpr scalar dot(const Vector6d &lhs, const Vector6d &rhs)
    {
        return lhs[0] * rhs[0] +
            lhs[1] * rhs[1] +
            lhs[2] * rhs[2] +
            lhs[3] * rhs[3] +
            lhs[4] * rhs[4] +
            lhs[5] * rhs[5];
    }

    constexpr_ Vector6d sqrt(const Vector6d &arg)
    {
        return Vector6d{ std::sqrt(arg[0]),
            std::sqrt(arg[1]),
            std::sqrt(arg[2]),
            std::sqrt(arg[3]),
            std::sqrt(arg[4]),
            std::sqrt(arg[5]) };
    }

    constexpr_ Vector6d abs(const Vector6d &arg)
    {
        return Vector6d{ std::abs(arg[0]),
            std::abs(arg[1]),
            std::abs(arg[2]),
            std::abs(arg[3]),
            std::abs(arg[4]),
            std::abs(arg[5]) };
    }

    constexpr Vector6d operator+(const Vector6d &lhs, const Vector6d &rhs)
    {
        return Vector6d{ lhs[0] + rhs[0],
            lhs[1] + rhs[1],
            lhs[2] + rhs[2],
            lhs[3] + rhs[3],
            lhs[4] + rhs[4],
            lhs[5] + rhs[5] };
    }

    constexpr Vector6d operator-(const Vector6d &rhs)
    {
        return Vector6d{ -rhs[0],
            -rhs[1],
            -rhs[2],
            -rhs[3],
            -rhs[4],
            -rhs[5] };
    }

    constexpr Vector6d operator-(const Vector6d &lhs, const Vector6d &rhs)
    {
        return Vector6d{ lhs[0] - rhs[0],
            lhs[1] - rhs[1],
            lhs[2] - rhs[2],
            lhs[3] - rhs[3],
            lhs[4] - rhs[4],
            lhs[5] - rhs[5] };
    }

    constexpr Vector6d operator*(const Vector6d &lhs, const Vector6d &rhs)
    {
        return Vector6d{ lhs[0] * rhs[0],
            lhs[1] * rhs[1],
            lhs[2] * rhs[2],
            lhs[3] * rhs[3],
            lhs[4] * rhs[4],
            lhs[5] * rhs[5] };
    }

    constexpr Vector6d operator/(const Vector6d &lhs, const Vector6d &rhs)
    {
        return Vector6d{ lhs[0] / rhs[0],
            lhs[1] / rhs[1],
            lhs[2] / rhs[2],
            lhs[3] / rhs[3],
            lhs[4] / rhs[4],
            lhs[5] / rhs[5] };
    }

    constexpr Vector6d operator+(const Vector6d &lhs, scalar val)
    {
        return Vector6d{ lhs[0] + val,
            lhs[1] + val,
            lhs[2] + val,
            lhs[3] + val,
            lhs[4] + val,
            lhs[5] + val };
    }

    constexpr Vector6d operator+(scalar val, const Vector6d &rhs)
    {
        return Vector6d{ val + rhs[0],
            val + rhs[1],
            val + rhs[2],
            val + rhs[3],
            val + rhs[4],
            val + rhs[5] };
    }

    constexpr Vector6d operator-(const Vector6d &lhs, scalar val)
    {
        return Vector6d{ lhs[0] - val,
            lhs[1] - val,
            lhs[2] - val,
            lhs[3] - val,
            lhs[4] - val,
            lhs[5] - val };
    }

    constexpr Vector6d operator-(scalar val, const Vector6d &rhs)
    {
        return Vector6d{ val - rhs[0],
            val - rhs[1],
            val - rhs[2],
            val - rhs[3],
            val - rhs[4],
            val - rhs[5] };
    }

    constexpr Vector6d operator*(const Vector6d &lhs, scalar val)
    {
        return Vector6d{ lhs[0] * val,
            lhs[1] * val,
            lhs[2] * val,
            lhs[3] * val,
            lhs[4] * val,
            lhs[5] * val };
    }

    constexpr Vector6d operator*(scalar val, const Vector6d &rhs)
    {
        return Vector6d{ val * rhs[0],
            val * rhs[1],
            val * rhs[2],
            val * rhs[3],
            val * rhs[4],
            val * rhs[5] };
    }

    constexpr_ Vector6d operator/(const Vector6d &lhs, scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        return Vector6d{ lhs[0] * invval,
            lhs[1] * invval,
            lhs[2] * invval,
            lhs[3] * invval,
            lhs[4] * invval,
            lhs[5] * invval };
    }

    constexpr Vector6d operator/(scalar val, const Vector6d &rhs)
    {
        return Vector6d{ val / rhs[0],
            val / rhs[1],
            val / rhs[2],
            val / rhs[3],
            val / rhs[4],
            val / rhs[5] };
    }

    inline std::ostream& operator<<(std::ostream &os, const Vector6d &rhs)
    {
        os << rhs.q() << ' ' << rhs.r() << ' ' << rhs.m() << ' ' << rhs.x() << ' ' << rhs.y() << ' ' << rhs.z();
        return os;
    }


    //
    // Matrix6x3 impl
    //

    constexpr Matrix6x3::Matrix6x3() : base_type{} {}

    constexpr Matrix6x3::Matrix6x3(scalar q1, scalar q2, scalar q3,
        scalar r1, scalar r2, scalar r3,
        scalar m1, scalar m2, scalar m3,
        scalar x1, scalar x2, scalar x3,
        scalar y1, scalar y2, scalar y3,
        scalar z1, scalar z2, scalar z3) :
        base_type{ q1, r1, m1, x1, y1, z1,
        q2, r2, m2, x2, y2, z2,
        q3, r3, m3, x3, y3, z3 } {}

    constexpr Matrix6x3::Matrix6x3(scalar val) :
        base_type{ val, val, val, val, val, val,
        val, val, val, val, val, val,
        val, val, val, val, val, val } {}

    constexpr_ Matrix6x3::Matrix6x3(const base_type &arr) :
        base_type(arr) {}

    constexpr Matrix6x3::Matrix6x3(const Matrix5x3 &m,
        scalar z1, scalar z2, scalar z3) :
        base_type{ m[0], m[1], m[2], m[3], m[4], z1,
        m[5], m[6], m[7], m[8], m[9], z2,
        m[10], m[11], m[12], m[13], m[14], z3 } {}

    constexpr Matrix6x3::Matrix6x3(const Matrix5x3 &m) :
        base_type{ m[0], m[1], m[2], m[3], m[4], 0.,
        m[5], m[6], m[7], m[8], m[9], 0.,
        m[10], m[11], m[12], m[13], m[14], 0. } {}

    constexpr Matrix6x3 Matrix6x3::zeros()
    {
        return Matrix6x3{};
    }

    constexpr Matrix6x3 Matrix6x3::ones()
    {
        return Matrix6x3{ static_cast<scalar>(1.) };
    }

    constexpr const scalar& Matrix6x3::operator()(std::size_t i, std::size_t j) const
    {
        return operator[](i + 6u * j);
    }

    constexpr_ scalar& Matrix6x3::operator()(std::size_t i, std::size_t j)
    {
        return operator[](i + 6u * j);
    }

    future_constexpr_ Matrix6x3& Matrix6x3::operator+=(const Matrix6x3 &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::plus<scalar>());
        return *this;
    }

    future_constexpr_ Matrix6x3& Matrix6x3::operator-=(const Matrix6x3 &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::minus<scalar>());
        return *this;
    }

    future_constexpr_ Matrix6x3& Matrix6x3::operator=(scalar val)
    {
        std::fill(this->begin(), this->end(), val);
        return *this;
    }

    constexpr_ Matrix6x3& Matrix6x3::operator+=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij += val;
        }
        return *this;
    }

    constexpr_ Matrix6x3& Matrix6x3::operator-=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij -= val;
        }
        return *this;
    }

    constexpr_ Matrix6x3& Matrix6x3::operator*=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij *= val;
        }
        return *this;
    }

    constexpr_ Matrix6x3& Matrix6x3::operator/=(scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        for (auto &&m_ij : *this) {
            m_ij *= invval;
        }
        return *this;
    }

    constexpr_ Matrix6x3& Matrix6x3::operator=(const base_type &arr)
    {
        base_type::operator=(arr);
        return *this;
    }

    future_constexpr_ scalar sumsqr(const Matrix6x3 &arg)
    {
        return std::accumulate(arg.cbegin(), arg.cend(),
            static_cast<scalar>(0.),
            [](scalar accum, scalar arg_ij) { return accum + arg_ij * arg_ij; });
    }

    future_constexpr_ scalar sumabs(const Matrix6x3 &arg)
    {
        return std::accumulate(arg.cbegin(), arg.cend(),
            static_cast<scalar>(0.),
            [](scalar accum, scalar arg_ij) { return accum + std::abs(arg_ij); });
    }

    constexpr scalar dot(const Matrix6x3 &lhs, const Matrix6x3 &rhs)
    {
        return lhs[0] * rhs[0] +
            lhs[1] * rhs[1] +
            lhs[2] * rhs[2] +
            lhs[3] * rhs[3] +
            lhs[4] * rhs[4] +
            lhs[5] * rhs[5] +
            lhs[6] * rhs[6] +
            lhs[7] * rhs[7] +
            lhs[8] * rhs[8] +
            lhs[9] * rhs[9] +
            lhs[10] * rhs[10] +
            lhs[11] * rhs[11] +
            lhs[12] * rhs[12] +
            lhs[13] * rhs[13] +
            lhs[14] * rhs[14] +
            lhs[15] * rhs[15] +
            lhs[16] * rhs[16] +
            lhs[17] * rhs[17];
    }

    constexpr_ Matrix6x3 sqrt(const Matrix6x3 &arg)
    {
        return Matrix6x3{ std::sqrt(arg[0]), std::sqrt(arg[6]), std::sqrt(arg[12]),
            std::sqrt(arg[1]), std::sqrt(arg[7]), std::sqrt(arg[13]),
            std::sqrt(arg[2]), std::sqrt(arg[8]), std::sqrt(arg[14]),
            std::sqrt(arg[3]), std::sqrt(arg[9]), std::sqrt(arg[15]),
            std::sqrt(arg[4]), std::sqrt(arg[10]), std::sqrt(arg[16]),
            std::sqrt(arg[5]), std::sqrt(arg[11]), std::sqrt(arg[17]) };
    }

    constexpr_ Matrix6x3 abs(const Matrix6x3 &arg)
    {
        return Matrix6x3{ std::abs(arg[0]), std::abs(arg[6]), std::abs(arg[12]),
            std::abs(arg[1]), std::abs(arg[7]), std::abs(arg[13]),
            std::abs(arg[2]), std::abs(arg[8]), std::abs(arg[14]),
            std::abs(arg[3]), std::abs(arg[9]), std::abs(arg[15]),
            std::abs(arg[4]), std::abs(arg[10]), std::abs(arg[16]),
            std::abs(arg[5]), std::abs(arg[11]), std::abs(arg[17]) };
    }

    constexpr Matrix6x3 operator+(const Matrix6x3 &lhs, const Matrix6x3 &rhs)
    {
        return Matrix6x3{ lhs[0] + rhs[0], lhs[6] + rhs[6], lhs[12] + rhs[12],
            lhs[1] + rhs[1], lhs[7] + rhs[7], lhs[13] + rhs[13],
            lhs[2] + rhs[2], lhs[8] + rhs[8], lhs[14] + rhs[14],
            lhs[3] + rhs[3], lhs[9] + rhs[9], lhs[15] + rhs[15],
            lhs[4] + rhs[4], lhs[10] + rhs[10], lhs[16] + rhs[16],
            lhs[5] + rhs[5], lhs[11] + rhs[11], lhs[17] + rhs[17] };
    }

    constexpr Matrix6x3 operator-(const Matrix6x3 &rhs)
    {
        return Matrix6x3{ -rhs[0], -rhs[6], -rhs[12],
            -rhs[1], -rhs[7], -rhs[13],
            -rhs[2], -rhs[8], -rhs[14],
            -rhs[3], -rhs[9], -rhs[15],
            -rhs[4], -rhs[10], -rhs[16],
            -rhs[5], -rhs[11], -rhs[17] };
    }

    constexpr Matrix6x3 operator-(const Matrix6x3 &lhs, const Matrix6x3 &rhs)
    {
        return Matrix6x3{ lhs[0] - rhs[0], lhs[6] - rhs[6], lhs[12] - rhs[12],
            lhs[1] - rhs[1], lhs[7] - rhs[7], lhs[13] - rhs[13],
            lhs[2] - rhs[2], lhs[8] - rhs[8], lhs[14] - rhs[14],
            lhs[3] - rhs[3], lhs[9] - rhs[9], lhs[15] - rhs[15],
            lhs[4] - rhs[4], lhs[10] - rhs[10], lhs[16] - rhs[16],
            lhs[5] - rhs[5], lhs[11] - rhs[11], lhs[17] - rhs[17] };
    }

    constexpr Matrix6x3 operator+(const Matrix6x3 &lhs, scalar val)
    {
        return Matrix6x3{ lhs[0] + val, lhs[6] + val, lhs[12] + val,
            lhs[1] + val, lhs[7] + val, lhs[13] + val,
            lhs[2] + val, lhs[8] + val, lhs[14] + val,
            lhs[3] + val, lhs[9] + val, lhs[15] + val,
            lhs[4] + val, lhs[10] + val, lhs[16] + val,
            lhs[5] + val, lhs[11] + val, lhs[17] + val };
    }

    constexpr Matrix6x3 operator+(scalar val, const Matrix6x3 &rhs)
    {
        return Matrix6x3{ val + rhs[0], val + rhs[6], val + rhs[12],
            val + rhs[1], val + rhs[7], val + rhs[13],
            val + rhs[2], val + rhs[8], val + rhs[14],
            val + rhs[3], val + rhs[9], val + rhs[15],
            val + rhs[4], val + rhs[10], val + rhs[16],
            val + rhs[5], val + rhs[11], val + rhs[17] };
    }

    constexpr Matrix6x3 operator-(const Matrix6x3 &lhs, scalar val)
    {
        return Matrix6x3{ lhs[0] - val, lhs[6] - val, lhs[12] - val,
            lhs[1] - val, lhs[7] - val, lhs[13] - val,
            lhs[2] - val, lhs[8] - val, lhs[14] - val,
            lhs[3] - val, lhs[9] - val, lhs[15] - val,
            lhs[4] - val, lhs[10] - val, lhs[16] - val,
            lhs[5] - val, lhs[11] - val, lhs[17] - val };
    }

    constexpr Matrix6x3 operator-(scalar val, const Matrix6x3 &rhs)
    {
        return Matrix6x3{ val - rhs[0], val - rhs[6], val - rhs[12],
            val - rhs[1], val - rhs[7], val - rhs[13],
            val - rhs[2], val - rhs[8], val - rhs[14],
            val - rhs[3], val - rhs[9], val - rhs[15],
            val - rhs[4], val - rhs[10], val - rhs[16],
            val - rhs[5], val - rhs[11], val - rhs[17] };
    }

    constexpr Matrix6x3 operator*(const Matrix6x3 &lhs, scalar val)
    {
        return Matrix6x3{ lhs[0] * val, lhs[6] * val, lhs[12] * val,
            lhs[1] * val, lhs[7] * val, lhs[13] * val,
            lhs[2] * val, lhs[8] * val, lhs[14] * val,
            lhs[3] * val, lhs[9] * val, lhs[15] * val,
            lhs[4] * val, lhs[10] * val, lhs[16] * val,
            lhs[5] * val, lhs[11] * val, lhs[17] * val };
    }

    constexpr Matrix6x3 operator*(scalar val, const Matrix6x3 &rhs)
    {
        return Matrix6x3{ val * rhs[0], val * rhs[6], val * rhs[12],
            val * rhs[1], val * rhs[7], val * rhs[13],
            val * rhs[2], val * rhs[8], val * rhs[14],
            val * rhs[3], val * rhs[9], val * rhs[15],
            val * rhs[4], val * rhs[10], val * rhs[16],
            val * rhs[5], val * rhs[11], val * rhs[17] };
    }

    constexpr_ Matrix6x3 operator/(const Matrix6x3 &lhs, scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        return Matrix6x3{ lhs[0] * invval, lhs[6] * invval, lhs[12] * invval,
            lhs[1] * invval, lhs[7] * invval, lhs[13] * invval,
            lhs[2] * invval, lhs[8] * invval, lhs[14] * invval,
            lhs[3] * invval, lhs[9] * invval, lhs[15] * invval,
            lhs[4] * invval, lhs[10] * invval, lhs[16] * invval,
            lhs[5] * invval, lhs[11] * invval, lhs[17] * invval };
    }

    inline std::ostream& operator<<(std::ostream &os, const Matrix6x3 &rhs)
    {
        os << rhs.q1() << ' ' << rhs.q2() << ' ' << rhs.q3() << '\n'
            << rhs.r1() << ' ' << rhs.r2() << ' ' << rhs.r3() << '\n'
            << rhs.m1() << ' ' << rhs.m2() << ' ' << rhs.m3() << '\n'
            << rhs.x1() << ' ' << rhs.x2() << ' ' << rhs.x3() << '\n'
            << rhs.y1() << ' ' << rhs.y2() << ' ' << rhs.y3() << '\n'
            << rhs.z1() << ' ' << rhs.z2() << ' ' << rhs.z3();
        return os;
    }

    constexpr Vector6d operator*(const Matrix6x3 &lhs, const Vector3d &rhs)
    {
        return Vector6d{ lhs[0] * rhs[0] + lhs[6] * rhs[1] + lhs[12] * rhs[2],
            lhs[1] * rhs[0] + lhs[7] * rhs[1] + lhs[13] * rhs[2],
            lhs[2] * rhs[0] + lhs[8] * rhs[1] + lhs[14] * rhs[2],
            lhs[3] * rhs[0] + lhs[9] * rhs[1] + lhs[15] * rhs[2],
            lhs[4] * rhs[0] + lhs[10] * rhs[1] + lhs[16] * rhs[2],
            lhs[5] * rhs[0] + lhs[11] * rhs[1] + lhs[17] * rhs[2] };
    }

    constexpr Matrix6x3 outer(const Vector6d &lhs, const Vector3d &rhs)
    {
        return Matrix6x3{ lhs[0] * rhs[0], lhs[0] * rhs[1], lhs[0] * rhs[2],
            lhs[1] * rhs[0], lhs[1] * rhs[1], lhs[1] * rhs[2],
            lhs[2] * rhs[0], lhs[2] * rhs[1], lhs[2] * rhs[2],
            lhs[3] * rhs[0], lhs[3] * rhs[1], lhs[3] * rhs[2],
            lhs[4] * rhs[0], lhs[4] * rhs[1], lhs[4] * rhs[2],
            lhs[5] * rhs[0], lhs[5] * rhs[1], lhs[5] * rhs[2] };
    }


    //
    // Vector7d impl
    //

    constexpr Vector7d::Vector7d() : base_type{} {}

    constexpr Vector7d::Vector7d(scalar p, scalar q, scalar r, scalar m, scalar x, scalar y, scalar z) :
             base_type{ p, q, r, m, x, y, z } {}

    constexpr Vector7d::Vector7d(scalar val) :
             base_type{ val, val, val, val, val, val, val } {}

    constexpr_ Vector7d::Vector7d(const base_type &arr) :
             base_type(arr) {}

    constexpr Vector7d::Vector7d(const Vector5d &v,
                                scalar y, scalar z):
             base_type{ v[0], v[1], v[2], v[3], v[4], y, z } {}

    constexpr Vector7d::Vector7d(const Vector5d &v) : 
             base_type{ v[0], v[1], v[2], v[3], v[4], 0., 0. } {}

    constexpr_ Vector7d& Vector7d::normalize()
    {
        return *this /= safe_norm();
    }

    constexpr_ Vector7d& Vector7d::norm(scalar val)
    {
        if (norm() > eps) {
            return normalize() *= val; 
        }
        else {
            (*this)[0] = val;
            return *this;
        }
    }

    constexpr_ scalar Vector7d::norm() const
    {
        return std::sqrt((*this)[0] * (*this)[0] + 
                         (*this)[1] * (*this)[1] + 
                         (*this)[2] * (*this)[2] + 
                         (*this)[3] * (*this)[3] + 
                         (*this)[4] * (*this)[4] + 
                         (*this)[5] * (*this)[5] + 
                         (*this)[6] * (*this)[6]);
    }

    constexpr_ scalar Vector7d::safe_norm(scalar tol) const
    {
        return std::max(norm(), std::abs(tol));
    }

    constexpr Vector7d Vector7d::zeros()
    {
        return Vector7d{};
    }

    constexpr Vector7d Vector7d::ones()
    {
        return Vector7d{ static_cast<scalar>(1.) };
    }

    future_constexpr_ Vector7d& Vector7d::operator+=(const Vector7d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::plus<scalar>());
        return *this;
    }

    future_constexpr_ Vector7d& Vector7d::operator-=(const Vector7d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::minus<scalar>());
        return *this;
    }

    future_constexpr_ Vector7d& Vector7d::operator*=(const Vector7d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::multiplies<scalar>());
        return *this;
    }

    future_constexpr_ Vector7d& Vector7d::operator/=(const Vector7d &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::divides<scalar>());
        return *this;
    }

    future_constexpr_ Vector7d& Vector7d::operator=(scalar val)
    {
        std::fill(this->begin(), this->end(), val);
        return *this;
    }

    constexpr_ Vector7d& Vector7d::operator+=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i += val;
        }
        return *this;
    }

    constexpr_ Vector7d& Vector7d::operator-=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i -= val;
        }
        return *this;
    }

    constexpr_ Vector7d& Vector7d::operator*=(scalar val)
    {
        for (auto &&v_i : *this) {
            v_i *= val;
        }
        return *this;
    }

    constexpr_ Vector7d& Vector7d::operator/=(scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        for (auto &&v_i : *this) {
            v_i *= invval;
        }
        return *this;
    }

    constexpr_ Vector7d& Vector7d::operator=(const base_type &arr)
    {
        base_type::operator=(arr);
        return *this;
    }

    constexpr_ Vector7d normalize(Vector7d arg)
    {
        return arg.normalize();
    }

    constexpr_ scalar norm(const Vector7d &arg)
    {
        return arg.norm();
    }

    constexpr scalar dot(const Vector7d &lhs, const Vector7d &rhs)
    {
        return lhs[0] * rhs[0] + 
               lhs[1] * rhs[1] + 
               lhs[2] * rhs[2] + 
               lhs[3] * rhs[3] + 
               lhs[4] * rhs[4] + 
               lhs[5] * rhs[5] + 
               lhs[6] * rhs[6];
    }

    constexpr_ Vector7d sqrt(const Vector7d &arg)
    {
        return Vector7d{ std::sqrt(arg[0]), 
                         std::sqrt(arg[1]), 
                         std::sqrt(arg[2]), 
                         std::sqrt(arg[3]), 
                         std::sqrt(arg[4]), 
                         std::sqrt(arg[5]), 
                         std::sqrt(arg[6]) };
    }

    constexpr_ Vector7d abs(const Vector7d &arg)
    {
        return Vector7d{ std::abs(arg[0]), 
                         std::abs(arg[1]), 
                         std::abs(arg[2]), 
                         std::abs(arg[3]), 
                         std::abs(arg[4]), 
                         std::abs(arg[5]), 
                         std::abs(arg[6]) };
    }

    constexpr Vector7d operator+(const Vector7d &lhs, const Vector7d &rhs)
    {
        return Vector7d{ lhs[0] + rhs[0], 
                         lhs[1] + rhs[1], 
                         lhs[2] + rhs[2], 
                         lhs[3] + rhs[3], 
                         lhs[4] + rhs[4], 
                         lhs[5] + rhs[5], 
                         lhs[6] + rhs[6] };
    }

    constexpr Vector7d operator-(const Vector7d &rhs)
    {
        return Vector7d{ -rhs[0], 
                         -rhs[1], 
                         -rhs[2], 
                         -rhs[3], 
                         -rhs[4], 
                         -rhs[5], 
                         -rhs[6] };
    }

    constexpr Vector7d operator-(const Vector7d &lhs, const Vector7d &rhs)
    {
        return Vector7d{ lhs[0] - rhs[0], 
                         lhs[1] - rhs[1], 
                         lhs[2] - rhs[2], 
                         lhs[3] - rhs[3], 
                         lhs[4] - rhs[4], 
                         lhs[5] - rhs[5], 
                         lhs[6] - rhs[6] };
    }

    constexpr Vector7d operator*(const Vector7d &lhs, const Vector7d &rhs)
    {
        return Vector7d{ lhs[0] * rhs[0], 
                         lhs[1] * rhs[1], 
                         lhs[2] * rhs[2], 
                         lhs[3] * rhs[3], 
                         lhs[4] * rhs[4], 
                         lhs[5] * rhs[5], 
                         lhs[6] * rhs[6] };
    }

    constexpr Vector7d operator/(const Vector7d &lhs, const Vector7d &rhs)
    {
        return Vector7d{ lhs[0] / rhs[0], 
                         lhs[1] / rhs[1], 
                         lhs[2] / rhs[2], 
                         lhs[3] / rhs[3], 
                         lhs[4] / rhs[4], 
                         lhs[5] / rhs[5], 
                         lhs[6] / rhs[6] };
    }

    constexpr Vector7d operator+(const Vector7d &lhs, scalar val)
    {
        return Vector7d{ lhs[0] + val, 
                         lhs[1] + val, 
                         lhs[2] + val, 
                         lhs[3] + val, 
                         lhs[4] + val, 
                         lhs[5] + val, 
                         lhs[6] + val };
    }

    constexpr Vector7d operator+(scalar val, const Vector7d &rhs)
    {
        return Vector7d{ val + rhs[0], 
                         val + rhs[1], 
                         val + rhs[2], 
                         val + rhs[3], 
                         val + rhs[4], 
                         val + rhs[5], 
                         val + rhs[6] };
    }

    constexpr Vector7d operator-(const Vector7d &lhs, scalar val)
    {
        return Vector7d{ lhs[0] - val, 
                         lhs[1] - val, 
                         lhs[2] - val, 
                         lhs[3] - val, 
                         lhs[4] - val, 
                         lhs[5] - val, 
                         lhs[6] - val };
    }

    constexpr Vector7d operator-(scalar val, const Vector7d &rhs)
    {
        return Vector7d{ val - rhs[0], 
                         val - rhs[1], 
                         val - rhs[2], 
                         val - rhs[3], 
                         val - rhs[4], 
                         val - rhs[5], 
                         val - rhs[6] };
    }

    constexpr Vector7d operator*(const Vector7d &lhs, scalar val)
    {
        return Vector7d{ lhs[0] * val, 
                         lhs[1] * val, 
                         lhs[2] * val, 
                         lhs[3] * val, 
                         lhs[4] * val, 
                         lhs[5] * val, 
                         lhs[6] * val };
    }

    constexpr Vector7d operator*(scalar val, const Vector7d &rhs)
    {
        return Vector7d{ val * rhs[0], 
                         val * rhs[1], 
                         val * rhs[2], 
                         val * rhs[3], 
                         val * rhs[4], 
                         val * rhs[5], 
                         val * rhs[6] };
    }

    constexpr_ Vector7d operator/(const Vector7d &lhs, scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        return Vector7d{ lhs[0] * invval, 
                         lhs[1] * invval, 
                         lhs[2] * invval, 
                         lhs[3] * invval, 
                         lhs[4] * invval, 
                         lhs[5] * invval, 
                         lhs[6] * invval };
    }

    constexpr Vector7d operator/(scalar val, const Vector7d &rhs)
    {
        return Vector7d{ val / rhs[0], 
                         val / rhs[1], 
                         val / rhs[2], 
                         val / rhs[3], 
                         val / rhs[4], 
                         val / rhs[5], 
                         val / rhs[6] };
    }

    inline std::ostream& operator<<(std::ostream &os, const Vector7d &rhs)
    {
        os << rhs.p() << ' ' << rhs.q() << ' ' << rhs.r() << ' ' << rhs.m() << ' ' << rhs.x() << ' ' << rhs.y() << ' ' << rhs.z();
        return os;
    }


    //
    // Matrix7x3 impl
    //

    constexpr Matrix7x3::Matrix7x3() : base_type{} {}

    constexpr Matrix7x3::Matrix7x3(scalar p1, scalar p2, scalar p3,
                                      scalar q1, scalar q2, scalar q3,
                                      scalar r1, scalar r2, scalar r3,
                                      scalar m1, scalar m2, scalar m3,
                                      scalar x1, scalar x2, scalar x3,
                                      scalar y1, scalar y2, scalar y3,
                                      scalar z1, scalar z2, scalar z3) :
             base_type{ p1, q1, r1, m1, x1, y1, z1,
                        p2, q2, r2, m2, x2, y2, z2,
                        p3, q3, r3, m3, x3, y3, z3 } {}

    constexpr Matrix7x3::Matrix7x3(scalar val) :
             base_type{ val, val, val, val, val, val, val,
                        val, val, val, val, val, val, val,
                        val, val, val, val, val, val, val } {}

    constexpr_ Matrix7x3::Matrix7x3(const base_type &arr) :
             base_type(arr) {}

    constexpr Matrix7x3::Matrix7x3(const Matrix5x3 &m,
                                  scalar y1, scalar y2, scalar y3,
                                      scalar z1, scalar z2, scalar z3):
             base_type{ m[0], m[1], m[2], m[3], m[4], y1, z1,
                        m[5], m[6], m[7], m[8], m[9], y2, z2,
                        m[10], m[11], m[12], m[13], m[14], y3, z3 } {}

    constexpr Matrix7x3::Matrix7x3(const Matrix5x3 &m) : 
             base_type{ m[0], m[1], m[2], m[3], m[4], 0., 0.,
                        m[5], m[6], m[7], m[8], m[9], 0., 0.,
                        m[10], m[11], m[12], m[13], m[14], 0., 0. } {}

    constexpr Matrix7x3 Matrix7x3::zeros()
    {
        return Matrix7x3{};
    }

    constexpr Matrix7x3 Matrix7x3::ones()
    {
        return Matrix7x3{ static_cast<scalar>(1.) };
    }

    constexpr const scalar& Matrix7x3::operator()(std::size_t i, std::size_t j) const
    {
        return operator[](i + 7u * j);
    }

    constexpr_ scalar& Matrix7x3::operator()(std::size_t i, std::size_t j)
    {
        return operator[](i + 7u * j);
    }

    future_constexpr_ Matrix7x3& Matrix7x3::operator+=(const Matrix7x3 &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::plus<scalar>());
        return *this;
    }

    future_constexpr_ Matrix7x3& Matrix7x3::operator-=(const Matrix7x3 &other)
    {
        std::transform(cbegin(), cend(), other.cbegin(), begin(), std::minus<scalar>());
        return *this;
    }

    future_constexpr_ Matrix7x3& Matrix7x3::operator=(scalar val)
    {
        std::fill(this->begin(), this->end(), val);
        return *this;
    }

    constexpr_ Matrix7x3& Matrix7x3::operator+=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij += val;
        }
        return *this;
    }

    constexpr_ Matrix7x3& Matrix7x3::operator-=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij -= val;
        }
        return *this;
    }

    constexpr_ Matrix7x3& Matrix7x3::operator*=(scalar val)
    {
        for (auto &&m_ij : *this) {
            m_ij *= val;
        }
        return *this;
    }

    constexpr_ Matrix7x3& Matrix7x3::operator/=(scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        for (auto &&m_ij : *this) {
            m_ij *= invval;
        }
        return *this;
    }

    constexpr_ Matrix7x3& Matrix7x3::operator=(const base_type &arr)
    {
        base_type::operator=(arr);
        return *this;
    }

    future_constexpr_ scalar sumsqr(const Matrix7x3 &arg)
    {
        return std::accumulate(arg.cbegin(), arg.cend(), 
                               static_cast<scalar>(0.), 
                               [](scalar accum, scalar arg_ij) { return accum + arg_ij * arg_ij; });
    }

    future_constexpr_ scalar sumabs(const Matrix7x3 &arg)
    {
        return std::accumulate(arg.cbegin(), arg.cend(), 
                               static_cast<scalar>(0.), 
                               [](scalar accum, scalar arg_ij) { return accum + std::abs(arg_ij); });
    }

    constexpr scalar dot(const Matrix7x3 &lhs, const Matrix7x3 &rhs)
    {
        return lhs[0] * rhs[0] + 
               lhs[1] * rhs[1] + 
               lhs[2] * rhs[2] + 
               lhs[3] * rhs[3] + 
               lhs[4] * rhs[4] + 
               lhs[5] * rhs[5] + 
               lhs[6] * rhs[6] + 
               lhs[7] * rhs[7] + 
               lhs[8] * rhs[8] + 
               lhs[9] * rhs[9] + 
               lhs[10] * rhs[10] + 
               lhs[11] * rhs[11] + 
               lhs[12] * rhs[12] + 
               lhs[13] * rhs[13] + 
               lhs[14] * rhs[14] + 
               lhs[15] * rhs[15] + 
               lhs[16] * rhs[16] + 
               lhs[17] * rhs[17] + 
               lhs[18] * rhs[18] + 
               lhs[19] * rhs[19] + 
               lhs[20] * rhs[20];
    }

    constexpr_ Matrix7x3 sqrt(const Matrix7x3 &arg)
    {
        return Matrix7x3{ std::sqrt(arg[0]), std::sqrt(arg[7]), std::sqrt(arg[14]), 
                          std::sqrt(arg[1]), std::sqrt(arg[8]), std::sqrt(arg[15]), 
                          std::sqrt(arg[2]), std::sqrt(arg[9]), std::sqrt(arg[16]), 
                          std::sqrt(arg[3]), std::sqrt(arg[10]), std::sqrt(arg[17]), 
                          std::sqrt(arg[4]), std::sqrt(arg[11]), std::sqrt(arg[18]), 
                          std::sqrt(arg[5]), std::sqrt(arg[12]), std::sqrt(arg[19]), 
                          std::sqrt(arg[6]), std::sqrt(arg[13]), std::sqrt(arg[20]) };
    }

    constexpr_ Matrix7x3 abs(const Matrix7x3 &arg)
    {
        return Matrix7x3{ std::abs(arg[0]), std::abs(arg[7]), std::abs(arg[14]), 
                          std::abs(arg[1]), std::abs(arg[8]), std::abs(arg[15]), 
                          std::abs(arg[2]), std::abs(arg[9]), std::abs(arg[16]), 
                          std::abs(arg[3]), std::abs(arg[10]), std::abs(arg[17]), 
                          std::abs(arg[4]), std::abs(arg[11]), std::abs(arg[18]), 
                          std::abs(arg[5]), std::abs(arg[12]), std::abs(arg[19]), 
                          std::abs(arg[6]), std::abs(arg[13]), std::abs(arg[20]) };
    }

    constexpr Matrix7x3 operator+(const Matrix7x3 &lhs, const Matrix7x3 &rhs)
    {
        return Matrix7x3{ lhs[0] + rhs[0], lhs[7] + rhs[7], lhs[14] + rhs[14], 
                          lhs[1] + rhs[1], lhs[8] + rhs[8], lhs[15] + rhs[15], 
                          lhs[2] + rhs[2], lhs[9] + rhs[9], lhs[16] + rhs[16], 
                          lhs[3] + rhs[3], lhs[10] + rhs[10], lhs[17] + rhs[17], 
                          lhs[4] + rhs[4], lhs[11] + rhs[11], lhs[18] + rhs[18], 
                          lhs[5] + rhs[5], lhs[12] + rhs[12], lhs[19] + rhs[19], 
                          lhs[6] + rhs[6], lhs[13] + rhs[13], lhs[20] + rhs[20] };
    }

    constexpr Matrix7x3 operator-(const Matrix7x3 &rhs)
    {
        return Matrix7x3{ -rhs[0], -rhs[7], -rhs[14], 
                          -rhs[1], -rhs[8], -rhs[15], 
                          -rhs[2], -rhs[9], -rhs[16], 
                          -rhs[3], -rhs[10], -rhs[17], 
                          -rhs[4], -rhs[11], -rhs[18], 
                          -rhs[5], -rhs[12], -rhs[19], 
                          -rhs[6], -rhs[13], -rhs[20] };
    }

    constexpr Matrix7x3 operator-(const Matrix7x3 &lhs, const Matrix7x3 &rhs)
    {
        return Matrix7x3{ lhs[0] - rhs[0], lhs[7] - rhs[7], lhs[14] - rhs[14], 
                          lhs[1] - rhs[1], lhs[8] - rhs[8], lhs[15] - rhs[15], 
                          lhs[2] - rhs[2], lhs[9] - rhs[9], lhs[16] - rhs[16], 
                          lhs[3] - rhs[3], lhs[10] - rhs[10], lhs[17] - rhs[17], 
                          lhs[4] - rhs[4], lhs[11] - rhs[11], lhs[18] - rhs[18], 
                          lhs[5] - rhs[5], lhs[12] - rhs[12], lhs[19] - rhs[19], 
                          lhs[6] - rhs[6], lhs[13] - rhs[13], lhs[20] - rhs[20] };
    }

    constexpr Matrix7x3 operator+(const Matrix7x3 &lhs, scalar val)
    {
        return Matrix7x3{ lhs[0] + val, lhs[7] + val, lhs[14] + val, 
                          lhs[1] + val, lhs[8] + val, lhs[15] + val, 
                          lhs[2] + val, lhs[9] + val, lhs[16] + val, 
                          lhs[3] + val, lhs[10] + val, lhs[17] + val, 
                          lhs[4] + val, lhs[11] + val, lhs[18] + val, 
                          lhs[5] + val, lhs[12] + val, lhs[19] + val, 
                          lhs[6] + val, lhs[13] + val, lhs[20] + val };
    }

    constexpr Matrix7x3 operator+(scalar val, const Matrix7x3 &rhs)
    {
        return Matrix7x3{ val + rhs[0], val + rhs[7], val + rhs[14], 
                          val + rhs[1], val + rhs[8], val + rhs[15], 
                          val + rhs[2], val + rhs[9], val + rhs[16], 
                          val + rhs[3], val + rhs[10], val + rhs[17], 
                          val + rhs[4], val + rhs[11], val + rhs[18], 
                          val + rhs[5], val + rhs[12], val + rhs[19], 
                          val + rhs[6], val + rhs[13], val + rhs[20] };
    }

    constexpr Matrix7x3 operator-(const Matrix7x3 &lhs, scalar val)
    {
        return Matrix7x3{ lhs[0] - val, lhs[7] - val, lhs[14] - val, 
                          lhs[1] - val, lhs[8] - val, lhs[15] - val, 
                          lhs[2] - val, lhs[9] - val, lhs[16] - val, 
                          lhs[3] - val, lhs[10] - val, lhs[17] - val, 
                          lhs[4] - val, lhs[11] - val, lhs[18] - val, 
                          lhs[5] - val, lhs[12] - val, lhs[19] - val, 
                          lhs[6] - val, lhs[13] - val, lhs[20] - val };
    }

    constexpr Matrix7x3 operator-(scalar val, const Matrix7x3 &rhs)
    {
        return Matrix7x3{ val - rhs[0], val - rhs[7], val - rhs[14], 
                          val - rhs[1], val - rhs[8], val - rhs[15], 
                          val - rhs[2], val - rhs[9], val - rhs[16], 
                          val - rhs[3], val - rhs[10], val - rhs[17], 
                          val - rhs[4], val - rhs[11], val - rhs[18], 
                          val - rhs[5], val - rhs[12], val - rhs[19], 
                          val - rhs[6], val - rhs[13], val - rhs[20] };
    }

    constexpr Matrix7x3 operator*(const Matrix7x3 &lhs, scalar val)
    {
        return Matrix7x3{ lhs[0] * val, lhs[7] * val, lhs[14] * val, 
                          lhs[1] * val, lhs[8] * val, lhs[15] * val, 
                          lhs[2] * val, lhs[9] * val, lhs[16] * val, 
                          lhs[3] * val, lhs[10] * val, lhs[17] * val, 
                          lhs[4] * val, lhs[11] * val, lhs[18] * val, 
                          lhs[5] * val, lhs[12] * val, lhs[19] * val, 
                          lhs[6] * val, lhs[13] * val, lhs[20] * val };
    }

    constexpr Matrix7x3 operator*(scalar val, const Matrix7x3 &rhs)
    {
        return Matrix7x3{ val * rhs[0], val * rhs[7], val * rhs[14], 
                          val * rhs[1], val * rhs[8], val * rhs[15], 
                          val * rhs[2], val * rhs[9], val * rhs[16], 
                          val * rhs[3], val * rhs[10], val * rhs[17], 
                          val * rhs[4], val * rhs[11], val * rhs[18], 
                          val * rhs[5], val * rhs[12], val * rhs[19], 
                          val * rhs[6], val * rhs[13], val * rhs[20] };
    }

    constexpr_ Matrix7x3 operator/(const Matrix7x3 &lhs, scalar val)
    {
        const auto invval{ static_cast<scalar>(1.) / val };
        return Matrix7x3{ lhs[0] * invval, lhs[7] * invval, lhs[14] * invval, 
                          lhs[1] * invval, lhs[8] * invval, lhs[15] * invval, 
                          lhs[2] * invval, lhs[9] * invval, lhs[16] * invval, 
                          lhs[3] * invval, lhs[10] * invval, lhs[17] * invval, 
                          lhs[4] * invval, lhs[11] * invval, lhs[18] * invval, 
                          lhs[5] * invval, lhs[12] * invval, lhs[19] * invval, 
                          lhs[6] * invval, lhs[13] * invval, lhs[20] * invval };
    }

    inline std::ostream& operator<<(std::ostream &os, const Matrix7x3 &rhs)
    {
        os << rhs.p1() << ' ' << rhs.p2() << ' ' << rhs.p3() << '\n' 
           << rhs.q1() << ' ' << rhs.q2() << ' ' << rhs.q3() << '\n' 
           << rhs.r1() << ' ' << rhs.r2() << ' ' << rhs.r3() << '\n' 
           << rhs.m1() << ' ' << rhs.m2() << ' ' << rhs.m3() << '\n' 
           << rhs.x1() << ' ' << rhs.x2() << ' ' << rhs.x3() << '\n' 
           << rhs.y1() << ' ' << rhs.y2() << ' ' << rhs.y3() << '\n' 
           << rhs.z1() << ' ' << rhs.z2() << ' ' << rhs.z3();
        return os;
    }

    constexpr Vector7d operator*(const Matrix7x3 &lhs, const Vector3d &rhs)
    {
        return Vector7d{ lhs[0] * rhs[0] + lhs[7] * rhs[1] + lhs[14] * rhs[2], 
                         lhs[1] * rhs[0] + lhs[8] * rhs[1] + lhs[15] * rhs[2], 
                         lhs[2] * rhs[0] + lhs[9] * rhs[1] + lhs[16] * rhs[2], 
                         lhs[3] * rhs[0] + lhs[10] * rhs[1] + lhs[17] * rhs[2], 
                         lhs[4] * rhs[0] + lhs[11] * rhs[1] + lhs[18] * rhs[2], 
                         lhs[5] * rhs[0] + lhs[12] * rhs[1] + lhs[19] * rhs[2], 
                         lhs[6] * rhs[0] + lhs[13] * rhs[1] + lhs[20] * rhs[2] };
    }

    constexpr Matrix7x3 outer(const Vector7d &lhs, const Vector3d &rhs)
    {
        return Matrix7x3{ lhs[0] * rhs[0], lhs[0] * rhs[1], lhs[0] * rhs[2], 
                          lhs[1] * rhs[0], lhs[1] * rhs[1], lhs[1] * rhs[2], 
                          lhs[2] * rhs[0], lhs[2] * rhs[1], lhs[2] * rhs[2], 
                          lhs[3] * rhs[0], lhs[3] * rhs[1], lhs[3] * rhs[2], 
                          lhs[4] * rhs[0], lhs[4] * rhs[1], lhs[4] * rhs[2], 
                          lhs[5] * rhs[0], lhs[5] * rhs[1], lhs[5] * rhs[2], 
                          lhs[6] * rhs[0], lhs[6] * rhs[1], lhs[6] * rhs[2] };
    }


}