#ifndef _TR7_TR7MATH_H_
#define _TR7_TR7MATH_H_
#pragma once


#include <cmath>
#include <limits>
#include <algorithm>
#include <numeric>
#include <array>


#include "tr7/tr7types.h"


//
// Defines some short & useful math functions and constants. All of them
// are either templates or explicitly declared const names (internal linkage).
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
    template<typename T = double>
    constexpr T pi_T = static_cast<T>(3.1415926535897932385L); // const T pi = static_cast<T>(std::acos(static_cast<T>(-1.)));

    template<typename T = double>
    constexpr T eps_T = std::numeric_limits<T>::epsilon();

    template<typename T, typename = void>
    constexpr T inf_T = std::numeric_limits<std::enable_if_t<std::is_floating_point<T>::value, T>>::infinity();
    template<typename T>
    constexpr T inf_T<T, std::void_t<std::enable_if_t<std::is_integral<T>::value>>> = std::numeric_limits<T>::max();

    template<typename T, typename = void>
    constexpr T nan_T = std::numeric_limits<std::enable_if_t<std::is_floating_point<T>::value, T>>::quiet_NaN();
    template<typename T>
    constexpr T nan_T<T, std::void_t<std::enable_if_t<std::is_integral<T>::value>>> = std::numeric_limits<T>::max();


#ifdef _MSC_VER
    // Visual Studio 2015 has a bug involving variable templates!! It sometimes
    // sets them to zero... A workaround is to perform an explicit instantiation
    template const float pi_T<float>;
    template const double pi_T<double>;
    template const long double pi_T<long double>;

    template const float eps_T<float>;
    template const double eps_T<double>;
    template const long double eps_T<long double>;

    template const float inf_T<float>;
    template const double inf_T<double>;
    template const long double inf_T<long double>;

    template const float nan_T<float>;
    template const double nan_T<double>;
    template const long double nan_T<long double>;
#endif

    // handy names when using double, our usual case
    constexpr double pi{ pi_T<double> };
    constexpr double eps{ eps_T<double> };
    constexpr double inf{ inf_T<double> };
    constexpr double Inf{ inf };
    constexpr double nan{ nan_T<double> };
    constexpr double NaN{ nan };


    template<typename T = double>
    constexpr_ bool eq_fp(T x, T y, T tol = static_cast<T>(1.))
    {
        // Kopriva's AlmostEqual routine
        const T teps = tol * eps_T<T>;
        const T diff = std::abs(x - y);

        const T ax = std::abs(x);
        const T ay = std::abs(y);

        if (ax <= teps || ay <= teps) {
            return diff <= static_cast<T>(2.) * teps;
        }
        else {
            return diff <= teps * ax && diff <= teps * ay;
        }

    }

    template<typename T = double>
    constexpr_ bool eq_fp(std::complex<T> x, std::complex<T> y, T tol = static_cast<T>(1))
    {
        const T teps = tol * eps_T<T>;
        const T x_re = std::real(x);
        const T y_re = std::real(y);
        const T x_im = std::imag(x);
        const T y_im = std::imag(y);

        const T diff_re = std::abs(x_re - y_re);
        const T diff_im = std::abs(x_im - y_im);

        if (std::sqrt(x_re * x_re + x_im * x_im) <= teps || std::sqrt(y_re * y_re + y_im * y_im) <= teps) {
            return diff_re <= static_cast<T>(2.) * teps && diff_im  <= static_cast<T>(2) * teps;
        }
        else {
            return diff_re <= teps * std::abs(x_re) && diff_re <= teps * std::abs(y_re) &&
                   diff_im <= teps * std::abs(x_im) && diff_im <= teps * std::abs(y_im);
        }

    }

    template<typename T = double>
    constexpr T sign(T x)
    {
        // strict sign function: sign(0) = 0; if a > 0, sign(a) = 1; elseif a < 0 , sign(a) = -1;
        return static_cast<T>((x > static_cast<T>(0)) - (x < static_cast<T>(0)));

        //
        // Fortran-style sign: sign(0) = 1; a > 0 --> sign(a) = 1; a < 0 --> sign(a) = -1;
        // ---> This behaviour is obtained in c++ by using std::copysign(1, a) 
        //
        //template<typename T = double>
        //T sign_fortran(T x,
        //    std::enable_if_t<tr7::is_floating_point_or_complex<T>::value, T>* = nullptr)
        //{
        //    return static_cast<T>(
        //        ((x > static_cast<T>(0)) + eq_fp(x, static_cast<T>(0))) - (x <  static_cast<T>(0))
        //        );
        //}
        //template<typename T = double>
        //T sign_fortran(T x,
        //    std::enable_if_t<!tr7::is_floating_point_or_complex<T>::value &&
        //    !std::is_class<T>::value, T>* = nullptr)
        //{
        //    return static_cast<T>(
        //        ((x > static_cast<T>(0)) + (x == static_cast<T>(0))) - (x <  static_cast<T>(0))
        //        );
        //}

    }

    template<typename T = double>
    constexpr bool samesign(T x, T y)
    {
        // returns true if x and y have the same sign (0 considered positive)
        return (x >= static_cast<T>(0)) == (y >= static_cast<T>(0));
    }

    template<typename T = double>
    constexpr_ T mod_mat(T x, T y)
    {
        // Matlab's "mod" function, should only be called for floating-point variables. Cannot be
        // constexpr since it uses std::fmod

        // NEW VERSION FROM MATLAB CODE GENERATION
        auto ret{ x };
        if (std::isfinite(x) && std::isfinite(y)) {
            if (eq_fp(x, static_cast<T>(0.))) {
                ret = static_cast<T>(0.);
            }
            else {
                if (!eq_fp(y, static_cast<T>(0.))) {
                    ret = std::fmod(x, y);
                    bool rEQ0{ eq_fp(ret, static_cast<T>(0.)) }; 
                    if ((!rEQ0) && (y > std::floor(y))) {
                        auto q{ std::abs(x / y) }; 
                        rEQ0 = (std::abs(q - std::floor(q + static_cast<T>(0.5))) <= static_cast<T>(2.2204460492503131E-16) * q); // 2.220446049250313E-16 == eps, but we'll leave it like this since Matlab hardcodes it
                    }

                    if (rEQ0) {
                        ret = static_cast<T>(0.);
                    }
                    else {
                        if ((x < static_cast<T>(0.)) != (y < static_cast<T>(0.))) {
                            ret += y;
                        }
                    }
                }
            }
        }
        else {
            if (!eq_fp(y, static_cast<T>(0.))) {
                ret = nan_T<T>;
            }
        }

        return ret;

        // OLD VERSION
        //static_assert(!std::numeric_limits<T>::is_exact, "tr7::mod_mat: floating-point type expected");
        
        //if (eq_fp(y, 0.))
        //    return x;

        //T m = x - y * std::floor(x / y);

        //// handle boundary cases resulted from floating-point cut off:
        //if (y >  0.)              // modulo range: [0..y)
        //{
        //    if (m >= y)           // Mod(-1e-16             , 360.    ): m= 360.
        //        return 0.;

        //    if (m < 0.)
        //    {
        //        if (eq_fp(y, y + m))
        //            return 0.; // just in case...
        //        else
        //            return y + m; // Mod(106.81415022205296 , _TWO_pi_T ): m= -1.421e-14 
        //    }
        //}
        //else                    // modulo range: (y..0]
        //{
        //    if (m <= y)           // Mod(1e-16              , -360.   ): m= -360.
        //        return 0.;

        //    if (m > 0.)
        //    {
        //        if (eq_fp(y, y + m))
        //            return 0.; // just in case...
        //        else
        //            return y + m; // Mod(-106.81415022205296, -_TWO_pi_T): m= 1.421e-14 
        //    }
        //}

        //return m;

    }

    template<typename T = double>
    constexpr_ T wrap_to_pi(T ang)
    {
        // wrap to [-pi, pi)
        return mod_mat(ang + pi_T<T>, static_cast<T>(2.0) * pi_T<T>) - pi_T<T>;
    }

    template<typename T = double>
    constexpr_ T wrap_to_2pi(T ang)
    {
        // wrap to [0, 2 * pi)
        return mod_mat(ang, static_cast<T>(2.0) * pi_T<T>);
    }

    template<typename T = double>
    constexpr_ T wrap_to_180(T ang)
    {
        // wrap to [-180, 180)
        return mod_mat(ang + static_cast<T>(180.0), static_cast<T>(360.0)) - static_cast<T>(180.);
    }

    template<typename T = double>
    constexpr_ T wrap_to_360(T ang)
    {
        // wrap to [0, 360)
        return mod_mat(ang, static_cast<T>(360.0));
    }

    template<typename T = std::size_t>
    constexpr T sub2ind(T nrows, T i, T j)
    {
        // like Matlab's sub2ind (column-major ordering, found in plain Fortran and Matlab arrays) but for zero-based indices and subscripts
        return i + j * nrows;
    }
    
    template<typename T = std::size_t>
    constexpr T sub2ind_rowmaj(T ncols, T i, T j)
    {
        // like Matlab's sub2ind but for zero-based indices and subscripts AND ROW-MAJOR ORDERING (found in plain C-arrays)
        return j + i * ncols;
    }

    template<typename Arr = std::array<std::size_t, 3>>
    constexpr_ auto sub2ind(const Arr &dims, const Arr &subs) -> typename Arr::value_type
    {
        // like Matlab's sub2ind (column-major ordering, found in plain Fortran and Matlab arrays) but for zero-based indices and subscripts
        // in column-major ordering, we should start array-traversing loops from the rightmost dimension: do k = 1, P; do j = 1, M; do i = 1, N ... end do; end do; end do
        // in row-major ordering, we should start array-traversing loops from the leftmost dimension: for i = 1, N; { for j = 1, M; { for k = 1, P { ... }}}
        typename Arr::value_type ind{ 0 };
        typename Arr::value_type prod{ 1 };
        auto d{ dims.cbegin() };

        ind = *subs.cbegin();
        for (auto s = subs.cbegin() + 1; s != subs.cend(); ++s) {
            prod *= *d;
            ind += *s * prod;
            ++d;
        }
        return ind;
    }

    template<typename Arr = std::array<std::size_t, 3>>
    constexpr_ auto sub2ind_rowmaj(const Arr &dims, const Arr &subs) -> typename Arr::value_type
    {
        // like Matlab's sub2ind but for zero-based indices and subscripts AND ROW-MAJOR ORDERING (found in plain C-arrays)
        // in column-major ordering, we should start array-traversing loops from the rightmost dimension: do k = 1, P; do j = 1, M; do i = 1, N ... end do; end do; end do
        // in row-major ordering, we should start array-traversing loops from the leftmost dimension: for i = 1, N; { for j = 1, M; { for k = 1, P { ... }}}
        typename Arr::value_type ind{ 0 };
        typename Arr::value_type prod{ 1 };
        auto d{ dims.crbegin()};

        ind = *subs.crbegin();
        for (auto s = subs.crbegin() + 1; s != subs.crend(); ++s) {
            prod *= *d;
            ind += *s * prod;    
            ++d;
        }
        return ind;
    }

    template<typename T = std::size_t, 
             typename Arr = std::array<T, 2>>
    constexpr_ Arr ind2sub(T nrows, T ind)
    {
        // like Matlab's sub2ind (column-major ordering, found in plain Fortran and Matlab arrays) but for zero-based indices and subscripts
        const auto i = ind % nrows;
        return Arr{ i, (ind - i) / nrows };
    }

    template<typename Arr = std::array<std::size_t, 3>>
    constexpr_ Arr ind2sub(const Arr &dims, typename Arr::value_type ind)
    {
        // like Matlab's ind2sub (column-major ordering, found in plain Fortran and Matlab arrays) but for zero-based indices and subscripts
        Arr subs{};
        auto accum{ ind };
        auto d = dims.cbegin();
        for (auto &&s : subs) {
            s = accum % *d;
            accum = (accum - s) / *d++;
        }
        return subs;

    }


    template<typename T = double,
             typename Arr = std::array<T, 2>>
    constexpr_ std::pair<Arr, bool> sin_cos_solve(T lhs_s, T lhs_c, T rhs)
    {
        //
        // Solves "lhs_s * sin(x) + lhs_c * cos(x) = rhs" for x (2 solutions),
        // only if the equation has real solutions. Returns both solutions in
        // an array and an extra flag that is true if they're valid (AND real),
        // false otherwise (in that case, the array will contain [nan, nan]).
        //

        if (std::abs(lhs_s) > eps_T<T> && std::abs(lhs_c) > eps_T<T>) {
            // lhs_s * sin(x) + lhs_c * cos(x) = d * sin(x + p) = rhs
            // d = sqrt(lhs_s^2 + lhs_c^2)
            // p = atan2(lhs_c, lhs_s)
            const auto arg{ rhs / std::sqrt(lhs_s * lhs_s + lhs_c * lhs_c) };
            if (std::abs(arg) <= 1.) {
                const auto p{ std::atan2(lhs_c, lhs_s) };
                const auto x1 = std::asin(arg);

                return std::make_pair(Arr{ wrap_to_pi(x1 - p), wrap_to_pi(pi_T<T> - x1 - p) },
                                      true);

            }

        }
        else if (std::abs(lhs_s) < eps_T<T> && std::abs(lhs_c) > eps_T<T>) {
            // lhs_c * cos(x) = rhs
            const auto arg = rhs / lhs_c;
            if (std::abs(arg) <= 1.) {
                const auto x1 = std::acos(arg);

                return std::make_pair(Arr{ wrap_to_pi(x1), wrap_to_pi(-x1) },
                                      true);

            }

        }
        else if (std::abs(lhs_s) > eps_T<T> && std::abs(lhs_c) < eps_T<T>) {
            // lhs_s * sin(x) = rhs
            const auto arg = rhs / lhs_s;
            if (std::abs(arg) <= 1.) {
                const auto x1 = std::asin(arg);

                return std::make_pair(Arr{ wrap_to_pi(x1), wrap_to_pi(pi_T<T> - x1) },
                                      true);

            }

        }


        // if we've arrived here, the equation was either "0 = rhs"
        // or had complex roots... invalid solutions
        return std::make_pair(Arr{ nan_T<T>, nan_T<T> }, false);

    }


    template<typename T = double>
    constexpr_ T logmean(T lhs, T rhs, T tol = 1e-6)
    {
        //
        // Logarithmic mean algorithm by Ismail and Roe: logmean(a, b) = (a - b) / (log(a) - log(b)).
        //
        
        const auto xi = lhs / rhs;
        const auto f = (xi - static_cast<T>(1.)) / (xi + static_cast<T>(1.));
        const auto u = f * f;

        const T den = (u < tol) ? 
                      static_cast<T>(1.) + (static_cast<T>(1. / 3.) + (static_cast<T>(1. / 5.) + static_cast<T>(1. / 7.) * u) * u) * u :
                      static_cast<T>(std::log(xi)) / (static_cast<T>(2.) * f);
        
        return static_cast<T>(0.5) * (lhs + rhs) / den;


    }


    template<typename T = double>
    constexpr_ T smoothmax(T a, T b, T alpha = 5.)
    {
        //
        // Smooth-max function S(a, b). As alpha -> +inf, it converges
        // to max(a, b). As alpha -> -inf, it converges to min(a, b).
        // If alpha = 0., it is equal to the arithmetic mean of a and b.
        //

        const auto ea = std::exp(alpha * a);
        const auto eb = std::exp(alpha * b);
        return (a * ea + b * eb) / (ea + eb);

    }


    template<typename T = double,
             typename Arr = std::array<T, 2>>
    constexpr_ Arr grad_smoothmax(T a, T b, T alpha = 5.)
    {
        //
        // Returns the derivatives of the smooth-max S(a, b)
        // with respect to its inputs a and b, in order
        // [dS(a, b) / da; dS(a, b) / db].
        //

        const auto ea = std::exp(alpha * a);
        const auto eb = std::exp(alpha * b);
        const auto inv_den = 1. / (ea + eb);
        const auto S = (a * ea + b * eb) * inv_den;

        return Arr{ ea * (1. + alpha * (a - S)) * inv_den, eb * (1. + alpha * (b - S)) * inv_den };

    }


}


// macro cleanup
#undef constexpr_variable
#undef constexpr_


#endif
