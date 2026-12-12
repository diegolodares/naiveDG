#pragma once


//
// tr7::Vector3d implementation header, #included by "tr7/base/vector3d.h"
//


#ifdef _MSC_VER
// Visual Studio 2015 does not have a complete support of constexpr (for example, when using <cmath> functions)
#define constexpr_ inline
#else
#define constexpr_ constexpr
#endif


namespace tr7
{   
    constexpr Vector3d::Vector3d(double x, double y, double z) :
        base_type{ x, y, z } {}

    constexpr Vector3d::Vector3d(double val) :
        base_type{ val, val, val } {}
    
    constexpr_ Vector3d::Vector3d(const base_type &arr) :
        base_type(arr) {}
    
    inline Vector3d::Vector3d(const std::vector<double> &v) noexcept(false)
    {
        const bool size_ok{ v.size() == Vector3d::size };
        if (size_ok) {
            *this = Vector3d{ v[0], v[1], v[2] };
        }
        else {
            std::runtime_error excp("tr7::Vector3d::Vector3d: invalid argument, the input std::vector is not of size 3.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    }

    constexpr_ Vector3d& Vector3d::normalize()
    {
        return *this /= safe_norm();
    }

    constexpr_ Vector3d& Vector3d::norm(double val)
    {
        if (norm() > eps) {
            return normalize() *= val;
        }
        else {
            x() = val;
            return *this;
        }
    }

    constexpr_ Vector3d& Vector3d::longitude(double val)
    {
        return *this = spherical(norm(), val, latitude());
    }

    constexpr_ Vector3d& Vector3d::latitude(double val)
    {
        return *this = spherical(norm(), longitude(), val);
    }

    constexpr_ Vector3d& Vector3d::polar_radius(double val)
    {
        return *this = polar(val, azimuth(), height());
    }

    constexpr_ Vector3d& Vector3d::azimuth(double val)
    {
        return *this = polar(polar_radius(), val, height());
    }

    constexpr_ Vector3d& Vector3d::height(double val)
    {
        z() = val;
        return *this;
    }

    constexpr_ double Vector3d::norm() const
    {
        return std::sqrt(x() * x() + y() * y() + z() * z());
    }

    constexpr_ double Vector3d::safe_norm(double tol) const
    {
        return std::max(norm(), std::abs(tol));
    }

    constexpr_ double Vector3d::longitude() const
    {
        return wrap_to_pi<double>(std::atan2(y(), x()));
    }

    constexpr_ double Vector3d::latitude() const
    {
        return std::asin(z() / safe_norm());
    }

    constexpr_ double Vector3d::polar_radius() const
    {
        return std::sqrt(x() * x() + y() * y());
    }

    constexpr_ double Vector3d::azimuth() const
    {
        return longitude();
    }

    constexpr double Vector3d::height() const
    {
        return z();
    }

    constexpr Vector3d Vector3d::zeros()
    {
        return Vector3d{};
    }

    constexpr Vector3d Vector3d::ones()
    {
        return Vector3d{ 1. };
    }

    constexpr_ Vector3d Vector3d::spherical(double norm, double longitude, double latitude)
    {
        const auto cl{ std::cos(latitude) };

        return Vector3d{ norm * cl * std::cos(longitude),
                         norm * cl * std::sin(longitude),
                         norm * std::sin(latitude) };
    }

    constexpr_ Vector3d Vector3d::polar(double polar_radius, double azimuth, double height)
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

    constexpr_ Vector3d& Vector3d::operator=(double val)
    {
        x() = val;
        y() = val;
        z() = val;
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator+=(double val)
    {
        x() += val;
        y() += val;
        z() += val;
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator-=(double val)
    {
        x() -= val;
        y() -= val;
        z() -= val;
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator*=(double val)
    {
        x() *= val;
        y() *= val;
        z() *= val;
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator/=(double val)
    {
        const auto inv_val{ 1. / val };
        x() *= inv_val;
        y() *= inv_val;
        z() *= inv_val;
        return *this;
    }

    constexpr_ Vector3d& Vector3d::operator=(const base_type &arr)
    {
        x() = arr[0];
        y() = arr[1];
        z() = arr[2];
        return *this;
    }


    constexpr_ Vector3d normalize(Vector3d arg)
    {
        return arg.normalize();
    }

    constexpr_ double norm(const Vector3d &arg)
    {
        return arg.norm();
    }

    constexpr_ double safe_norm(const Vector3d &arg, double tol)
    {
        return arg.safe_norm(tol);
    }

    constexpr_ double longitude(const Vector3d &arg)
    {
        return arg.longitude();
    }

    constexpr_ double latitude(const Vector3d &arg)
    {
        return arg.latitude();
    }

    constexpr_ double polar_radius(const Vector3d &arg)
    {
        return arg.polar_radius();
    }

    constexpr_ double azimuth(const Vector3d &arg)
    {
        return arg.azimuth();
    }

    constexpr double height(const Vector3d &arg)
    {
        return arg.height();
    }

    constexpr_ double angle(const Vector3d &lhs, const Vector3d &rhs)
    {
        return wrap_to_pi<double>(2.0 *
            std::atan2(cross(lhs, rhs).norm(), dot(lhs, rhs) + lhs.safe_norm() * rhs.safe_norm()));
    }

    constexpr double dot(const Vector3d &lhs, const Vector3d &rhs)
    {
        return lhs.x() * rhs.x() + lhs.y() * rhs.y() + lhs.z() * rhs.z();
    }

    constexpr Vector3d cross(const Vector3d &lhs, const Vector3d &rhs)
    {
        return Vector3d{ lhs.y() * rhs.z() - lhs.z() * rhs.y(),
            lhs.z() * rhs.x() - lhs.x() * rhs.z(),
            lhs.x() * rhs.y() - lhs.y() * rhs.x() };
    }

    constexpr_ double distance(const Vector3d &lhs, const Vector3d &rhs)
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

    constexpr double sum(const Vector3d &arg)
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

    constexpr Vector3d operator+(const Vector3d &lhs, double val)
    {
        return Vector3d{ lhs.x() + val,
            lhs.y() + val,
            lhs.z() + val };
    }

    constexpr Vector3d operator+(double val, const Vector3d &rhs)
    {
        return Vector3d{ val + rhs.x(),
            val + rhs.y(),
            val + rhs.z() };
    }

    constexpr Vector3d operator-(const Vector3d &lhs, double val)
    {
        return Vector3d{ lhs.x() - val,
            lhs.y() - val,
            lhs.z() - val };
    }

    constexpr Vector3d operator-(double val, const Vector3d &rhs)
    {
        return Vector3d{ val - rhs.x(),
            val - rhs.y(),
            val - rhs.z() };
    }

    constexpr Vector3d operator*(const Vector3d &lhs, double val)
    {
        return Vector3d{ lhs.x() * val,
            lhs.y() * val,
            lhs.z() * val };
    }

    constexpr Vector3d operator*(double val, const Vector3d &rhs)
    {
        return Vector3d{ val * rhs.x(),
            val * rhs.y(),
            val * rhs.z() };
    }

    constexpr Vector3d operator/(const Vector3d &lhs, double val)
    {
#ifndef _MSC_VER
        const auto inv_val{ 1. / val };
        return Vector3d{ lhs.x() * inv_val,
            lhs.y() * inv_val,
            lhs.z() * inv_val };
#else
        return Vector3d{ lhs.x() / val,
            lhs.y() / val,
            lhs.z() / val };
#endif
    }

    constexpr Vector3d operator/(double val, const Vector3d &rhs)
    {
        return Vector3d{ val / rhs.x(),
            val / rhs.y(),
            val / rhs.z() };
    }

    inline std::ostream& operator<<(std::ostream &os, const Vector3d &v)
    {
        os << v.x() << ' ' << v.y() << ' ' << v.z();
        return os;
    }

    inline std::istream& operator>>(std::istream &is, Vector3d &v)
    {
        is >> v.x() >> v.y() >> v.z();
        return is;
    }


}


// macro cleanup
#undef constexpr_
