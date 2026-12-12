#ifndef _TR7_TR7NUMERIC_H_
#define _TR7_TR7NUMERIC_H_
#pragma once


#include <tuple>


#include "tr7/tr7math.h"


//
// Contains useful numerical algorithms (calculus in 1 variable, mainly).
//


namespace tr7
{
    //
    // A value that we can use to check the exit flag of the algorithms.
    // NOTE: WE ENSURE THAT, BY DEFINITION, AN ERROR EXIT FLAG WILL BE < 0.
    //

    constexpr int numeric_success = 1;


    template<typename Fun,
             typename T,
             typename std::enable_if_t<is_floating_point_or_complex<T>::value>* = nullptr>
    inline std::tuple<T, T, int> fzero(Fun fun, T x0,
                                       std::size_t max_fun_evals = static_cast<std::size_t>(10000),
                                       T tolx = static_cast<T>(1e-12),
                                       T tolf = static_cast<T>(1e-12))
    {
        //
        // Finds zeros of a scalar function fun, given a seed x0, tolerances
        // tolx and tolf, and a maximum number of function evaluations.
        // Returns a tuple containing [x, fval, exitflag], 
        // where fval = fun(x) which should be \approx 0 when successful.
        //
        // exitflag can take the following values
        //     * 1 (numeric_success) -> Function converged to a solution x.
        //     * -3                  -> NaN or Inf function value was encountered.
        //     * -5                  -> Algorithm might have converged to a singular point.
        //     * -6                  -> fzero did not detect a sign change.
        //     * -100                -> limit of max. numer of function evaluations was reached
        //
        // NOTE: this function comes from code generation of Matlab's fzero.
        //

#define CHECK_FUN_EVALS ++fun_evals; if (fun_evals > max_fun_evals) { exitflag = -100;  goto ret; };

        // convert tolf and tolx to multiples of eps
        const auto tolf_e{ tolf / eps_T<T> };
        const auto tolx_e{ tolx / eps_T<T> };

        std::size_t fun_evals{ 0u };
        int exitflag{ numeric_success };

        T x{ x0 };
        T fval{ fun(x) }; CHECK_FUN_EVALS;
        
        if (!std::isfinite(fval)) {
            exitflag = -3;
            x = nan_T<T>;
            fval = nan_T<T>;
            goto ret;

        }
        else if (!std::isfinite(x)) {
            exitflag = -6;
            x = nan_T<T>;
            fval = nan_T<T>;
            goto ret;

        }


        if (eq_fp<T>(fval, static_cast<T>(0.0), tolf_e)) {
            goto ret;
        }
        else {
            auto dx{ !eq_fp<T>(x, static_cast<T>(0.0), tolx_e) ? x / static_cast<T>(50.0) : static_cast<T>(0.02) };
            auto fx{ fval };
            auto a{ x };
            auto guard{ false };
            while (true) {
                if ((fx > static_cast<T>(0.0)) == (fval > static_cast<T>(0.0))) { // look for sign change
                    dx *= static_cast<T>(1.4142135623730951); // standard search, dx is expanded by sqrt(2)
                    a = x0 - dx;
                    fx = fun(a); CHECK_FUN_EVALS
                        if (!std::isfinite(fx)) {
                            exitflag = -3;
                            x = nan_T<T>;
                            fval = nan_T<T>;
                            goto ret;
                        }
                        else if (!std::isfinite(a)) {
                            exitflag = -6;
                            x = nan_T<T>;
                            fval = nan_T<T>;
                            goto ret;
                        }
                        else if ((fx > static_cast<T>(0.0)) != (fval > static_cast<T>(0.0))) { // we found a sign change in the last evaluation
                            guard = true;
                            break;
                        }
                        else {
                            x = x0 + dx;
                            fval = fun(x); CHECK_FUN_EVALS
                                if (!std::isfinite(fval)) {
                                    exitflag = -3;
                                    x = nan_T<T>;
                                    fval = nan_T<T>;
                                    goto ret;

                                }
                                else if (!std::isfinite(x)) {
                                    exitflag = -6;
                                    x = nan_T<T>;
                                    fval = nan_T<T>;
                                    goto ret;

                                }
                                else {
                                    guard = false;
                                }
                        }
                }
                else {
                    guard = true;
                    break;
                }

            }

            if (guard) {
                const auto savefa{ fx };
                const auto savefb{ fval };
                auto fc{ fval };
                auto c{ x };
                auto e{ decltype(x){ 0.0 } };
                auto d{ decltype(x){ 0.0 } };
                auto exit{ false };
                while ((!exit) && ((!eq_fp<T>(fval, static_cast<T>(0.0), tolf_e)) && (!eq_fp<T>(a, x, tolx_e)))) {
                    if ((fval > static_cast<T>(0.0)) == (fc > static_cast<T>(0.0))) {
                        c = a;
                        fc = fx;
                        d = x - a;
                        e = d;
                    }

                    if (std::abs(fc) < std::abs(fval)) {
                        a = x;
                        x = c;
                        c = a;
                        fx = fval;
                        fval = fc;
                        fc = fx;
                    }


                    const auto m{ static_cast<T>(0.5) * (c - x) };
                    auto q{ std::max(static_cast<T>(1.0), std::abs(x)) };
                    const auto toler{ static_cast<T>(2.0) * tolx * q };
                    if ((std::abs(m) <= toler) || (eq_fp<T>(fval, static_cast<T>(0.0), tolf_e))) {
                        exit = true;
                    }
                    else {
                        if ((std::abs(e) < toler) || (std::abs(fx) <= std::abs(fval))) {
                            d = m;
                            e = m;
                        }
                        else {
                            const auto s{ fval / fx };
                            if (eq_fp<T>(a, c, tolx_e)) {
                                dx = 2.0 * m * s;
                                q = 1.0 - s;
                            }
                            else {
                                q = fx / fc;
                                fx = fval / fc;
                                dx = s * (static_cast<T>(2.0) * m * q * (q - fx) - (x - a) * (fx - static_cast<T>(1.0)));
                                q = (q - static_cast<T>(1.0)) * (fx - static_cast<T>(1.0)) * (s - static_cast<T>(1.0));
                            }

                            if (dx > static_cast<T>(0.0)) {
                                q = -q;
                            }
                            else {
                                dx = -dx;
                            }

                            if ((static_cast<T>(2.0) * dx < static_cast<T>(3.0) * m * q - std::abs(toler * q)) &&
                                (dx < std::abs(static_cast<T>(0.5) * e * q))) {
                                e = d;
                                d = dx / q;
                            }
                            else {
                                d = m;
                                e = m;
                            }

                        }

                        a = x;
                        fx = fval;
                        if (std::abs(d) > toler) {
                            x += d;
                        }
                        else if (x > c) {
                            x -= toler;
                        }
                        else {
                            x += toler;
                        }

                        fval = fun(x); CHECK_FUN_EVALS
                       if (!std::isfinite(fval)) {
                           exitflag = -3;
                           x = nan_T<T>;
                           fval = nan_T<T>;
                           goto ret;

                       }
                       else if (!std::isfinite(x)) {
                           exitflag = -6;
                           x = nan_T<T>;
                           fval = nan_T<T>;
                           goto ret;

                       }

                    }

                }

                const auto q = std::abs(savefa);
                dx = std::abs(savefb);
                const auto b_q{ ((q > dx) || std::isnan(dx)) ? q : dx };
                if (std::abs(fval) > b_q) {
                    exitflag = -5;
                }

            }

        }


    ret:
        return std::make_tuple(x, fval, exitflag);

    // macro cleanup
#undef CHECK_FUN_EVALS

    }


    template<typename Fun,
             typename T,
             typename std::enable_if_t<is_floating_point_or_complex<T>::value>* = nullptr>
    inline std::tuple<T, T, int> fzero(Fun fun, T a, T b,
                                       std::size_t max_fun_evals = static_cast<std::size_t>(10000),
                                       T tolx = static_cast<T>(1e-12),
                                       T tolf = static_cast<T>(1e-12))
    {
        //
        // Finds zeros of a scalar function fun within the interval [a, b], given
        // tolerances tolx and tolf, and a maximum number of function evaluations.
        // WARNING: fun(a) and fun(b) SHOULD DIFFER IN SIGN.
        // Returns a tuple containing [x, fval, exitflag], where fval = fun(x),
        // which should be \approx 0 when successful.
        //
        // exitflag can take the following values
        //     * 1 (numeric_success) -> Function converged to a solution x.
        //     * -3                  -> NaN or Inf function value was encountered.
        //     * -5                  -> Algorithm might have converged to a singular point.
        //     * -6                  -> fzero did not detect a sign change.
        //     * -100                -> limit of max. numer of function evaluations was reached
        //     * -200                -> sign(fun(a)) == sign(fun(b)), but the routine may find a zero if lucky!
        //
        // NOTE: this function comes from code generation of Matlab's fzero.
        //

#define CHECK_FUN_EVALS ++fun_evals; if (fun_evals > max_fun_evals) { exitflag = -100;  goto ret; };

        // convert tolf and tolx to multiples of eps
        const auto tolf_e{ tolf / eps_T<T> };
        const auto tolx_e{ tolx / eps_T<T> };

        std::size_t fun_evals{ 0u };
        int exitflag{ numeric_success };

        T x{ b };
        T fval{ fun(x) };        
        T b_a{ a };
        T fa{ fun(b_a) };

        if (eq_fp<T>(fval, static_cast<T>(0.0), tolf_e)) {
            goto ret;
        }
        else {
            CHECK_FUN_EVALS;
            if (!std::isfinite(fval)) {
                exitflag = -3;
                x = nan_T<T>;
                fval = nan_T<T>;
                goto ret;

            }
            else if (!std::isfinite(x)) {
                exitflag = -6;
                x = nan_T<T>;
                fval = nan_T<T>;
                goto ret;

            }

        }
        
        if (eq_fp<T>(fa, static_cast<T>(0.0), tolf_e)) {
            x = a;
            fval = fa;
            goto ret;

        }
        else {
            CHECK_FUN_EVALS;
            if (!std::isfinite(fa)) {
                exitflag = -3;
                x = nan_T<T>;
                fval = nan_T<T>;
                goto ret;

            }
            else if (!std::isfinite(b_a)) {
                exitflag = -6;
                x = nan_T<T>;
                fval = nan_T<T>;
                goto ret;

            }

        }


        // f(a) and f(b) should formally differ in sign, but we'll let the routine continue
        // (there are cases in which it can find a zero nevertheless)
        if (samesign(fval, fa)) {
            exitflag = -200;
        }


        // zero-finding routine
        {
            const auto savefa{ fa };
            const auto savefb{ fval };
            auto fc{ fval };
            auto c{ b };
            auto e{ static_cast<T>(0.0) };
            auto d{ static_cast<T>(0.0) };

            auto exit{ false };
            while ((!exit) && ((!eq_fp<T>(fval, static_cast<T>(0.0), tolf_e)) && (!eq_fp<T>(b_a, x, tolx_e)))) {
                if ((fval > static_cast<T>(0.0)) == (fc > static_cast<T>(0.0))) {
                    c = b_a;
                    fc = fa;
                    d = x - b_a;
                    e = d;
                }

                if (std::abs(fc) < std::abs(fval)) {
                    b_a = x;
                    x = c;
                    c = b_a;
                    fa = fval;
                    fval = fc;
                    fc = fa;
                }

                const auto m{ static_cast<T>(0.5) * (c - x) };
                auto p{ std::max(static_cast<T>(1.0), std::abs(x)) };
                const auto toler{ static_cast<T>(2.0) * tolx * p };
                if ((std::abs(m) <= toler) || (eq_fp<T>(fval, static_cast<T>(0.0), tolf_e))) {
                    exit = true;
                }
                else {
                    if ((std::abs(e) < toler) || (std::abs(fa) <= std::abs(fval))) {
                        d = m;
                        e = m;
                    }
                    else {
                        const auto s{ fval / fa };
                        if (eq_fp<T>(b_a, c, tolx_e)) {
                            p = static_cast<T>(2.0) * m * s;
                            fa = static_cast<T>(1.0) - s;
                        }
                        else {
                            fa /= fc;
                            const auto r{ fval / fc };
                            p = s * (static_cast<T>(2.0) * m * fa * (fa - r) - (x - b_a) * (r - static_cast<T>(1.0)));
                            fa = (fa - static_cast<T>(1.0)) * (r - static_cast<T>(1.0)) * (s - static_cast<T>(1.0));
                        }

                        if (p > static_cast<T>(0.0)) {
                            fa = -fa;
                        }
                        else {
                            p = -p;
                        }

                        if ((static_cast<T>(2.0) * p < static_cast<T>(3.0) * m * fa - std::abs(toler * fa)) &&
                            (p < std::abs(static_cast<T>(0.5) * e * fa))) {
                            e = d;
                            d = p / fa;
                        }
                        else {
                            d = m;
                            e = m;
                        }

                    }

                    b_a = x;
                    fa = fval;
                    if (std::abs(d) > toler) {
                        x += d;
                    }
                    else if (x > c) {
                        x -= toler;
                    }
                    else {
                        x += toler;
                    }

                    fval = fun(x);
                    if (!std::isfinite(fval)) {
                        exitflag = -3;
                        x = nan_T<T>;
                        fval = nan_T<T>;
                        goto ret;

                    }
                    else if (!std::isfinite(x)) {
                        exitflag = -6;
                        x = nan_T<T>;
                        fval = nan_T<T>;
                        goto ret;

                    }
                }
            }

            const auto p{ std::abs(savefa) };
            fa = std::abs(savefb);
            const auto b_p{ ((p > fa) || std::isnan(fa)) ? p : fa };
            if (std::abs(fval) > b_p) {
                exitflag = -5;
            }

        }


    ret:
        return std::make_tuple(x, fval, exitflag);

    // macro cleanup
#undef CHECK_FUN_EVALS

    }


    template<typename Fun,
             typename T,
             typename std::enable_if_t<is_floating_point_or_complex<T>::value>* = nullptr>
    inline auto zeroin(Fun fun, T a, T b,
                       std::size_t max_fun_evals = static_cast<std::size_t>(10000),
                       T tolx = static_cast<T>(1e-12),
                       T tolf = static_cast<T>(1e-12))
    {
        //
        // A common alias that people use for fzero within interval.
        //

        return fzero(fun, a, b, max_fun_evals, tolx, tolf);
    }


    template<typename Fun, typename dFun_dx,
             typename T,
             typename std::enable_if_t<is_floating_point_or_complex<T>::value>* = nullptr>
    inline std::tuple<T, T, int> Newton_method(Fun fun, dFun_dx dfun_dx, T x0,
                                               T alpha = static_cast<T>(1.),
                                               std::size_t max_fun_evals = static_cast<std::size_t>(10000),
                                               T tolx = static_cast<T>(1e-12),
                                               T tolf = static_cast<T>(1e-12))
    {
        //
        // Damped Newton method to solve fun(x) = 0, with damping factor alpha (multiplies the step)
        // and seed x0. Returns a tuple containing [x, fval, exitflag].
        //
        // exitflag can take the following values
        //     * 1 (numeric_success) -> Function converged to a solution x with abs(fun(x)) <= tolf
        //     * +2                  -> Function converged to a solution x with abs(fun(x)) > tolf (Newton step has become < tolx)
        //     * -3                  -> NaN or Inf function value was encountered
        //     * -100                -> limit of max. numer of function evaluations was reached
        //

        const auto tolf_e = tolf / eps_T<T>;

        int exitflag{ numeric_success };

        auto fval = fun(x0);
        if (eq_fp<T>(fval, static_cast<T>(0.0), tolf_e)) {
            goto ret;
        }
        else if (!std::isfinite(x0) || !std::isfinite(fval)) {
            exitflag = -3;
            x0 = nan_T<T>;
            fval = nan_T<T>;
            goto ret;
        }
       
        for (std::size_t fun_evals = 2u; fun_evals <= max_fun_evals; ++fun_evals) {
            const auto dx = fval / dfun_dx(x0);
            x0 -= alpha * dx;
            fval = fun(x0);

            if (eq_fp<T>(fval, static_cast<T>(0.0), tolf_e)) {
                goto ret;
            }
            else if (std::abs(static_cast<T>(0.5) * dx) <= static_cast<T>(2.0) * tolx * std::max(static_cast<T>(1.0), std::abs(x0))) {
                exitflag = 2;
                goto ret;
            }
            else if (!std::isfinite(x0) || !std::isfinite(fval)) {
                exitflag = -3;
                x0 = nan_T<T>;
                fval = nan_T<T>;
                goto ret;
            }

        }
        
        exitflag = -100;

        ret:
        return std::make_tuple(x0, fval, exitflag);

    }


    template<typename Fun,
             typename T,
             typename std::enable_if_t<is_floating_point_or_complex<T>::value>* = nullptr>
    std::tuple<T, int> fixed_point_iteration(Fun fun, T x0,
                                             std::size_t max_fun_evals = static_cast<std::size_t>(10000),
                                             T tolx = static_cast<T>(1e-12))
    {
        //
        // Fixed-point iteration to solve the problem x = fun(x). Returns a tuple
        // containing [x, exitflag].
        //
        // exitflag can take the following values
        //     * 1 (numeric_success) -> Function converged to a solution x.
        //     * -3                  -> NaN or Inf function value was encountered.
        //     * -100                -> limit of max. numer of function evaluations was reached
        //

        const auto tolx_e{ tolx / eps_T<T> };
        int exitflag{ numeric_success };
        
        if (!std::isfinite(x0)) {
            exitflag = -3;
            x0 = nan_T<T>;
            goto ret;
        }

        for (std::size_t fun_evals = 1u; fun_evals <= max_fun_evals; ++fun_evals) {
            const auto prev = x0;
            x0 = fun(prev);
            
            if (eq_fp<T>(x0 - prev, static_cast<T>(0.0), tolx_e)) {
                goto ret;
            }
            else if (!std::isfinite(x0)) {
                exitflag = -3;
                x0 = nan_T<T>;
                goto ret;
            }
        }
        
        exitflag = -100;

        ret:
        return std::make_tuple(x0, exitflag);

    }


    template<typename T,
             typename std::enable_if_t<std::is_floating_point<T>::value>* = nullptr>
    inline T real_root_of_cubic(T a, T b, T c, T d)
    {
        //
        // Extracts one real root from the cubic equation of real coefficients
        // a * x ^ 3 + b * x ^ 2 + c * x + d = 0.
        // See E.A. Pritchard, 1995.
        //
        // WARNING: all algorithms based on classic formulas, although fast, have
        // modest stability & precision properties. The most precise way of
        // calculating roots is using the companion matrix method, 
        // implemented by the "roots" function defined in "tr7/marray.h".
        //

        b = b / a;
        c = c / a;
        d = d / a;

        auto K3sq = b * b;
        auto r1 = K3sq * (1. / 3.) - c;
        
        K3sq = K3sq * b * (1. / 27.) - d;

        auto r2 = -b * (1. / 3.);
        
        auto K3 = K3sq + r1 * r2;
        
        K3sq = K3 * K3;

        auto K4 = r1 * r1 * r1 / 27.;
        K4 = K3sq - 4. * K4;

        if (K4 >= 0.) {
            K4 = std::sqrt(K4);
            K3sq = (K3 + K4) * 0.5;
            r1 = std::copysign(std::cbrt(std::abs(K3sq)), K3sq);
            K3sq = (K3 - K4) * 0.5;
            K3 = std::copysign(std::cbrt(std::abs(K3sq)), K3sq);
            
            return r1 + K3 + r2;

        }
        else if(K3 > eps_T<T>) {
            K4 = std::sqrt(-K4);

            return 2. * std::sqrt(r1 * (1. / 3.)) * std::cos((std::atan(K4 / K3)) * (1. / 3.)) + r2;
        
        }
        else if(K3 < -eps_T<T>) {
            K4 = std::sqrt(-K4);
            
            return 2. * std::sqrt(r1 * (1. / 3.)) * std::cos((pi_T<T> + (std::atan(K4 / K3))) * (1. / 3.)) + r2;
        
        }
        else {
            return std::sqrt(r1) + r2;

        }

    }


    template<typename T,
             typename TReal,
             typename std::enable_if_t<is_floating_point_or_complex<T>::value &&
                                       std::is_floating_point<TReal>::value>* = nullptr>
    inline std::tuple<std::array<T, 3>, int> cubic_roots(TReal a, TReal b, TReal c, TReal d)
    {
        //
        // Roots of the cubic polynomial of real coefficients
        // a * x^3 + b * x^2 + c * x + d = 0.
        // Returns [roots, num_real_roots]. If there is only one real root
        // (num_real_roots = 1), it will be placed at roots[0], and roots[1, 2]
        // will only hold valid (complex) values when T is a specialization of
        // std::complex.
        //
        // WARNING: all algorithms based on classic formulas, although fast, have
        // modest stability & precision properties. The most precise way of
        // calculating roots is using the companion matrix method,
        // implemented by the "roots" function defined in "tr7/marray.h".
        //

        b /= a;
        c /= a;
        d /= a;

        // we start by applying Halley's method to eliminate the real root
        // As seed we take the value of the cubic at the inflection point
        auto Z = -b / 3.;
        if (((Z + b) * Z + c) * Z + d < 0.) {
            Z = b + 2;
        }
        else {
            Z = 1 + b;
        }

        static constexpr unsigned max_iters_Halley = 50u;
        static constexpr auto tolx_Halley = eps;
        static constexpr auto tolf_Halley = eps;

        for (auto i = 0u; i < max_iters_Halley; ++i) {
            const auto r2 = 3 * Z + b;
            const auto r1 = 1. / (Z * (r2 + b) + c);
            const auto K3 = ((Z + b) * Z + c) * Z + d;

            auto dZ = K3 * r1;
            dZ /= (1. - dZ * r2 * r1);

            Z -= dZ;

            if (std::abs(dZ) < tolx_Halley) {
                if (std::abs(((Z + b) * Z + c) * Z + d) < tolf_Halley) {
                    goto finalize;
                }
            }

        }

        // if Halley fails, we extract the real root directly
        Z = real_root_of_cubic<TReal>(1., b, c, d);
        

        finalize:

        // divide cubic by the real root and look at the discriminant:
        // if it is positive, we'l have 3 real roots in total
        const auto B = Z + b;
        const auto C = Z * B + c;
        const auto D = B * B - 4. * C;
        const auto sqrtD = std::sqrt(T{ D });

        int num_real_roots = (D >= 0.) ? 3 : 1;
                
        // we always place the real root at roots[0], the other two will only hold valid values
        // if T is a specialization of std::complex.
        return std::make_tuple(std::array<T, 3>{ Z, 0.5 * (-B + sqrtD), 0.5 * (-B - sqrtD) }, num_real_roots);

    }


    template<typename T,
             typename TReal,
             typename std::enable_if_t<is_floating_point_or_complex<T>::value &&
             std::is_floating_point<TReal>::value>* = nullptr>
    inline std::tuple<std::array<T, 4>, int> quartic_roots(TReal a, TReal b, TReal c, TReal d, TReal e)
    {
        //
        // Roots of the quartic polynomial of real coefficients
        // a * x^4 + b * x^3 + c * x^2 + d * x + e = 0. Uses Ferrari's method.
        // Returns [roots, num_real_roots]. If there are only 2 real roots
        // (num_real_roots = 2), they will be placed at roots[0],[1] and
        // roots[2],[3] will only hold valid (complex) values when T is a
        // specialization of std::complex.
        //
        // WARNING: all algorithms based on classic formulas, although fast, have
        //          modest stability & precision properties. The most precise way of
        //          calculating roots is using the companion matrix method,
        //          implemented by the "roots" function defined in "tr7/marray.h".
        //

        b /= a;
        c /= a;
        d /= a;
        e /= a;

        // depressed cubic
        const auto y1 = real_root_of_cubic<TReal>(1., -c, b * d - 4. * e, 4. * c * e - b * b * e - d * d);


        // p
        const auto disc = b * b - 4. * c + 4. * y1;
        const auto Dp = std::sqrt(std::max(0., disc));
        auto p_a = b + Dp;
        auto p_b = b - Dp;

        TReal q_a, q_b;
        if (std::abs(Dp) > 1e-3) {
            // linear system, well conditioned
            const auto k = (c - 0.25 * p_a * p_b);
            q_a = (k * p_a - 2 * d) / Dp;
            q_b = 2 * c - 0.5 * p_a * p_b - q_a;

        }
        else {
            // corner case, use the Ferrari's formula
            const auto Dq = std::sqrt(std::max(0., y1 * y1 - 4. * e));
            q_a = y1 + Dq;
            q_b = y1 - Dq;
            p_a = TReal{ 0. };
            p_b = TReal{ 0. };

        }

        const auto Da = p_a * p_a - 8. * q_a;
        const auto Db = p_b * p_b - 8. * q_b;
        
        const auto sqrtDa = std::sqrt(T{ Da });
        const auto sqrtDb = std::sqrt(T{ Db });

        if (Da >= 0. && Db >= 0.) {
            return std::make_tuple(std::array<T, 4>{ (-p_a + sqrtDa) * 0.25,
                                                     (-p_a - sqrtDa) * 0.25,
                                                     (-p_b + sqrtDb) * 0.25,
                                                     (-p_b - sqrtDb) * 0.25 }, 4);

        }
        else if (Da >= 0.) {
            return std::make_tuple(std::array<T, 4>{ (-p_a + sqrtDa) * 0.25,
                                                     (-p_a - sqrtDa) * 0.25,
                                                     (-p_b + sqrtDb) * 0.25,
                                                     (-p_b - sqrtDb) * 0.25 }, 2);

        }
        else if (Db >= 0.) {
            return std::make_tuple(std::array<T, 4>{ (-p_b + sqrtDb) * 0.25,
                                                     (-p_b - sqrtDb) * 0.25,
                                                     (-p_a + sqrtDa) * 0.25,
                                                     (-p_a - sqrtDa) * 0.25 }, 2);
        }
        else {
            return std::make_tuple(std::array<T, 4>{ (-p_a + sqrtDa) * 0.25,
                                                     (-p_a - sqrtDa) * 0.25,
                                                     (-p_b + sqrtDb) * 0.25,
                                                     (-p_b - sqrtDb) * 0.25 }, 0);
        }


    }


}


#endif