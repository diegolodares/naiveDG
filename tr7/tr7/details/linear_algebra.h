#ifndef _TR7_LINEAR_ALGEBRA_H_
#define _TR7_LINEAR_ALGEBRA_H_
#pragma once


#include <iostream>
#include <stdexcept>


#include "tr7/tr7math.h"


//
// Linear algebra: the algorithms are written in plain C-style.
// ALL matrices have column-major ordering
// inputs and outputs must be pre-allocated with their correct sizes
//


namespace tr7
{

    namespace tr7details
    {

#if defined(__GNUC__) || defined(__GNUG__)
        // The following algorithms are filled with floating-point equality comparisons. Of course, they are
        // completely intentional, so we are going to disable the compiler warning.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfloat-equal"
#endif
        
        template<typename T = double>
        class Linear_algebra_helpers
        {

            static_assert(is_floating_point_or_complex<T>::value, 
                "tr7::tr7details::Linear_algebra_helpers: linear algebra functions should only be called on floating-point variables.");


        public:

            // matmul
            static void matmul(T *X, const T *A, const T *B,
                int rows_A, int cols_A_rows_B, int cols_B)
            {
                // X = A * B

                if (cols_A_rows_B != 1) {

                    auto k{ cols_A_rows_B };
                    auto m{ rows_A };
                    auto c{ rows_A * (cols_B - 1) };
                    auto br{ 0 };
                    auto cr{ 0 };

                    while (cr <= c) {
                        auto i0{ cr + m };
                        for (auto ic = cr; ic + 1 <= i0; ic++) {
                            X[ic] = static_cast<T>(0.0);
                        }
                        cr += m;
                    }

                    cr = 0;
                    while (cr <= c) {
                        auto ar{ -1 };
                        auto i0{ br + k };
                        for (auto ib = br; ib + 1 <= i0; ++ib) {
                            if (B[ib] != static_cast<T>(0.0)) {
                                auto ia{ ar };
                                auto i1{ cr + m };
                                for (auto ic = cr; ic + 1 <= i1; ++ic) {
                                    ++ia;
                                    X[ic] += B[ib] * A[ia];
                                }
                            }
                            ar += m;
                        }
                        br += k;
                        cr += m;
                    }
                }
                else {
                    auto br{ rows_A };
                    auto ar{ cols_B };
                    auto c{ cols_A_rows_B };
                    for (auto i0 = 0; i0 < br; ++i0) {
                        for (auto i1 = 0; i1 < ar; ++i1) {
                            X[i0 + rows_A * i1] = static_cast<T>(0.0);
                            for (auto cr = 0; cr < c; ++cr) {
                                X[i0 + rows_A * i1] +=
                                    A[i0 + rows_A * cr] * B[cr + cols_A_rows_B * i1];
                            }
                        }
                    }
                }
                return;
            }

            // lusolve
            static int lusolve(T *B, T *A,
                int rows_A, int cols_B)
            {
                // A * X = B (square problem), solved through LU with partial pivoting (A = P * L * U)
                // ---> in this function, T *B must enter as a copy of B, and exits as X.
                //                        T *A enters as a copy of A, and exits as the LU factors (A = P * L * U, where P 
                //                        is a permutation matrix that could be reconstructed using the ipiv local variable, 
                //                        since the i-th row of matrix A has been interchanged with row ipiv[i]).
                // ---> function returns 0 upon successful exit

                auto info{ 0 }; // ret value

                auto n{ rows_A };
                auto *ipiv{ new int[n] };
                for (auto i = 0; i < n; ++i) {
                    ipiv[i] = i + 1;
                }

                auto u1{ n - 1 };
                auto jA{ 0 };
                for (auto j = 0; j + 1 <= u1; j++) {
                    auto mmj{ n - j };
                    auto c{ j * (n + 1) };

                    if (mmj < 1) {
                        jA = -1;
                    }
                    else {
                        jA = 0;
                        if (mmj > 1) {
                            auto iX{ c };
                            auto smax{ std::abs(A[c]) };
                            for (auto k = 1; k + 1 <= mmj; ++k) {
                                ++iX;
                                auto s{ std::abs(A[iX]) };
                                if (s > smax) {
                                    jA = k;
                                    smax = s;
                                }
                            }
                        }
                    }

                    if (A[c + jA] != static_cast<T>(0.0)) {
                        if (jA != 0) {
                            ipiv[j] = j + jA + 1;
                            auto iX{ j };
                            auto iy{ j + jA };
                            for (auto k = 1; k <= n; ++k) {
                                auto smax{ A[iX] };
                                A[iX] = A[iy];
                                A[iy] = smax;
                                iX += n;
                                iy += n;
                            }
                        }
                        auto i0{ c + mmj };
                        for (jA = c + 1; jA + 1 <= i0; ++jA) {
                            A[jA] /= A[c];
                        }
                    }
                    else {
                        info = j + 1;
                    }

                    auto kAcol{ n - j - 1 };
                    jA = c + n;
                    auto iy{ c + n };
                    for (auto nb = 1; nb <= kAcol; ++nb) {
                        auto smax{ A[iy] };
                        if (A[iy] != static_cast<T>(0.0)) {
                            auto iX{ c + 1 };
                            auto i0{ mmj + jA };
                            for (auto k = 1 + jA; k + 1 <= i0; ++k) {
                                A[k] += A[iX] * -smax;
                                ++iX;
                            }
                        }

                        iy += n;
                        jA += n;
                    }

                }

                auto nb{ cols_B };
                for (auto iy = 0; iy + 1 < n; ++iy) {
                    if (ipiv[iy] != iy + 1) {
                        auto kAcol{ ipiv[iy] - 1 };
                        for (jA = 0; jA + 1 <= nb; ++jA) {
                            auto smax{ B[iy + n * jA] };
                            B[iy + n * jA] = B[kAcol + n * jA];
                            B[kAcol + n * jA] = smax;
                        }
                    }
                }

                for (auto j = 1; j <= nb; ++j) {
                    auto iy{ n * (j - 1) };
                    for (auto k = 0; k + 1 <= n; ++k) {
                        auto kAcol{ n * k };
                        if (B[k + iy] != static_cast<T>(0.0)) {
                            for (jA = k + 1; jA + 1 <= n; ++jA) {
                                B[jA + iy] -= B[k + iy] * A[jA + kAcol];
                            }
                        }
                    }
                }

                for (auto j = 1; j <= nb; ++j) {
                    auto iy{ n * (j - 1) };
                    for (auto k = n - 1; k + 1 > 0; --k) {
                        auto kAcol{ n * k };
                        if (B[k + iy] != static_cast<T>(0.0)) {
                            B[k + iy] /= A[k + kAcol];
                            for (jA = 0; jA + 1 <= k; ++jA) {
                                B[jA + iy] -= B[k + iy] * A[jA + kAcol];
                            }
                        }
                    }
                }

                if ((info == 0) && (!(A[n * n - 1] != static_cast<T>(0.0)))) {
                    info = n;
                }

                delete[] ipiv; ipiv = nullptr;

                return info;
            }

            // real_inverse
            static int real_inverse(T *A, int n)
            {
                // returns 0 on success, returns != 0 on failure
                // input matrix must have been previously checked for squareness, and for n > 0

                const int n2 = n * n;
                T *b_A = new T[n2];
                T *x = new T[n2];
                for (int i = 0; i < n2; ++i) {
                    b_A[i] = static_cast<T>(0.);
                    x[i] = A[i];
                }


                int *ipiv;
                const int m = n;
                const int info = real_inverse_helpers::xgetrf(m, n, x, n, &ipiv); // ipiv output size is = min(m, n)
                
                
                int b_n = n;
                int *p = new int[b_n];
                if (b_n > 0) {
                    p[0] = 1;
                    int yk = 1;
                    for (int k = 2; k <= b_n; ++k) {
                        ++yk;
                        p[k - 1] = yk;
                    }
                }

                for (int k = 0; k < n; ++k) {
                    if (ipiv[k] > 1 + k) {
                        const int yk = p[ipiv[k] - 1];
                        p[ipiv[k] - 1] = p[k];
                        p[k] = yk;
                    }
                }
                delete[] ipiv; ipiv = nullptr;

                for (int k = 0; k + 1 <= n; ++k) {
                    const int yk = p[k] - 1;
                    b_A[k + n * (p[k] - 1)] = static_cast<T>(1.0);
                    for (b_n = k; b_n + 1 <= n; ++b_n) {
                        if (b_A[b_n + n * yk] != static_cast<T>(0.0)) {
                            for (int i = b_n + 1; i + 1 <= n; ++i) {
                                b_A[i + n * yk] -= b_A[b_n + n *
                                    yk] * x[i + n * b_n];
                            }
                        }
                    }
                }
                delete[] p; p = nullptr;

                for (b_n = 1; b_n <= n; ++b_n) {
                    const int yk = n * (b_n - 1) - 1;
                    for (int k = n; k > 0; --k) {
                        const int kAcol = n * (k - 1) - 1;
                        if (b_A[k + yk] != static_cast<T>(0.0)) {
                            b_A[k + yk] /= x[k + kAcol];
                            for (int i = 1; i < k; ++i) {
                                b_A[i + yk] -= b_A[k + yk] * x[i + kAcol];
                            }
                        }
                    }
                }
                delete[] x; x = nullptr;

                for (int i = 0; i < n; ++i) {
                    for (b_n = 0; b_n < n; ++b_n) {
                        A[b_n + n * i] = b_A[b_n + n * i];
                    }
                }
                delete[] b_A; b_A = nullptr;

                return info;

            }

            // qrsolve
            static void qrsolve(T *X, T *A, T *B,
                int rows_A, int cols_A, int cols_B)
            {
                // A * X = B (nonsquare problem, either under- or overdetermined)
                // QR algorithm with column pivoting
                // A and B get overwritten by this function


                // perform the column-pivoting QR factorization of A
                auto m{ rows_A };
                auto n{ cols_A };
                auto mn{ std::min(m, n) };
                auto *jpvt{ new int[n] };
                auto *tau{ new T[mn] };
                qrsolve_helpers::xgeqp3(A, m, n, tau, jpvt);

                // rank from QR
                auto rankR{ 0 };
                T tol{ static_cast<T>(std::max(m, n)) * std::abs(A[0]) * qrsolve_helpers::TOL3Z };
                while ((rankR < mn) && (!(std::abs(A[rankR + m * rankR]) <= tol))) {
                    ++rankR;
                }

                for (auto i = 0; i < n * cols_B; ++i) {
                    X[i] = static_cast<T>(0.0);
                }

                for (auto k = 0; k + 1 <= mn; ++k) {
                    if (tau[k] != static_cast<T>(0.0)) {
                        for (auto j = 0; j + 1 <= cols_B; ++j) {
                            tol = B[k + m * j];
                            for (auto i = k + 1; i + 1 <= m; ++i) {
                                tol += A[i + m * k] * B[i + m * j];
                            }

                            tol *= tau[k];
                            if (tol != static_cast<T>(0.0)) {
                                B[k + m * j] -= tol;
                                for (auto i = k + 1; i + 1 <= m; ++i) {
                                    B[i + m * j] -= A[i + m * k] * tol;
                                }
                            }
                        }
                    }
                }

                for (auto k = 0; k + 1 <= cols_B; ++k) {
                    for (auto i = 0; i + 1 <= rankR; ++i) {
                        X[jpvt[i] + n * k - 1] = B[i + m * k];
                    }

                    for (auto j = rankR - 1; j + 1 > 0; --j) {
                        X[jpvt[j] + n * k - 1] /= A[j + m * j];
                        for (auto i = 0; i + 1 <= j; ++i) {
                            X[jpvt[i] + n * k - 1] -= X[jpvt[j] + n * k - 1] *
                                A[i + m * j];
                        }
                    }
                }

                delete[] tau; tau = nullptr;
                delete[] jpvt; jpvt = nullptr;

                return;
            }

            // roots
            static void roots(std::complex<T>* r, int* size_r, const T *p, int size_p) noexcept(false)
            {
                //
                // Roots of a real polynomial p, expressed as an array of coefficients
                // of size n_p: [p_n, p_n-1, ..., p0].
                // The result, r, an array of size (size_p - 1), should be allocated
                // before calling this function. size_r is the number of roots found by 
                // the function, its value on output can be used to reallocate r
                //
                ///////////////////////////////////////////////
                // auto *pc = new std::complex<T>[size_p];
                // for (auto i = 0; i < size_p; ++i) {
                //     pc[i].real(p[i]);
                //     pc[i].imag(0.);
                // }
                // 
                // roots(r, size_r, pc, size_p);
                // 
                // delete[] pc; pc = nullptr;
                // return;
                //////////////////////////////////////////////
                if (*size_r != size_p - 1) {
                    std::runtime_error excp("tr7::tr7details::Linear_algebra_helpers::roots: invalid input sizes.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;

                }
                for (auto i = 0; i < *size_r; ++i) {
                    r[i] = std::complex<T>(0., 0.);
                }

                int k1 = 1;
                while ((k1 <= size_p) && (!(p[k1 - 1] != 0.0))) {
                    ++k1;
                }

                int k2 = size_p;
                while ((k2 >= k1) && (!(p[k2 - 1] != 0.0))) {
                    --k2;
                }

                int nTrailingZeros = size_p - k2;
                if (k1 < k2) {
                    T *ctmp = new T[size_p];
                    int companDim = k2 - k1;
                    bool exitg1 = false;
                    while ((!exitg1) && (companDim > 0)) {
                        k2 = 0;
                        bool exitg2 = false;
                        while ((!exitg2) && (k2 + 1 <= companDim)) {
                            ctmp[k2] = p[k1 + k2] / p[k1 - 1];
                            if (!std::isfinite(std::abs(ctmp[k2])) || !std::isfinite(p[k1 - 1]) || !std::isfinite(p[k1 + k2])) {
                                exitg2 = true;
                            }
                            else {
                                ++k2;
                            }
                        }

                        if (k2 + 1 > companDim) {
                            exitg1 = true;
                        }
                        else {
                            ++k1;
                            --companDim;
                        }
                    }

                    if (companDim < 1) {
                        if (1 > nTrailingZeros) {
                            *size_r = 0;
                        }
                        else {
                            *size_r = nTrailingZeros;
                        }
                    }
                    else {
                        int rows_a = companDim;
                        int cols_a = rows_a;
                        k2 = rows_a * cols_a;
                        std::complex<T> *a = new std::complex<T>[k2];
                        for (int i0 = 0; i0 < k2; ++i0) {
                            a[i0].real(0.0);
                            a[i0].imag(0.0);
                        }

                        for (k2 = 0; k2 + 1 < companDim; ++k2) {
                            a[rows_a * k2].real(static_cast<T>(-ctmp[k2]));
                            a[rows_a * k2].imag(0.0);
                            a[(k2 + rows_a * k2) + 1].real(1.0);
                            a[(k2 + rows_a * k2) + 1].imag(0.0);
                        }

                        a[rows_a * (companDim - 1)].real(static_cast<T>(-ctmp[companDim - 1]));
                        a[rows_a * (companDim - 1)].imag(0.0);
                        for (k2 = 1; k2 <= nTrailingZeros; ++k2) {
                            r[k2 - 1].real(0.0);
                            r[k2 - 1].imag(0.0);
                        }

                        int n_eiga{ companDim };
                        std::complex<T> *eiga = new std::complex<T>[n_eiga];
                        roots_helpers::eig(&eiga, a, rows_a, cols_a, &n_eiga);
                        k2 = 0;
                        delete[] a; a = nullptr;
                        while (k2 + 1 <= companDim) {
                            r[k2 + nTrailingZeros] = eiga[k2];
                            ++k2;
                        }

                        delete[] eiga; eiga = nullptr;
                        k2 = nTrailingZeros + companDim;
                        if (1 > k2) {
                            *size_r = 0;
                        }
                        else {
                            *size_r = k2;
                        }

                    }

                    delete[] ctmp; ctmp = nullptr;

                }
                else {
                    if (1 > nTrailingZeros) {
                        *size_r = 0;
                    }
                    else {
                        *size_r = nTrailingZeros;
                    }

                }

            }
            static void roots(std::complex<T>* r, int* size_r, const std::complex<T> *p, int size_p) noexcept(false)
            {
                //
                // Roots of a polynomial p, expressed as an array of coefficients
                // of size size_p: [p_n, p_n-1, ..., p0].
                // The result, r, an array of size (size_p - 1), should be allocated
                // before calling this function. size_r is the number of roots found by 
                // the function, its value on output can be used to reallocate r
                //
                if (*size_r != size_p - 1) {
                    std::runtime_error excp("tr7::tr7details::Linear_algebra_helpers::roots: invalid input sizes.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;

                }
                for (auto i = 0; i < *size_r; ++i) {
                    r[i] = std::complex<T>(0., 0.);
                }


                auto k1 = 1;
                auto exitg1 = false;
                while ((!exitg1) && (k1 <= size_p)) {
                    const auto b_p = ((p[k1 - 1].real() != 0.0) || (p[k1 - 1].imag() != 0.0));
                    if (b_p) {
                        exitg1 = true;
                    }
                    else {
                        ++k1;
                    }
                }
                auto k2 = size_p;
                exitg1 = false;
                while ((!exitg1) && (k2 >= k1)) {
                    int b_p = ((p[k2 - 1].real() != 0.0) || (p[k2 - 1].imag() != 0.0));
                    if (b_p) {
                        exitg1 = true;
                    }
                    else {
                        --k2;
                    }
                }

                const auto  nTrailingZeros = size_p - k2;
                if (k1 < k2) {
                    auto companDim = k2 - k1;
                    auto *ctmp = new std::complex<T>[size_p];

                    exitg1 = false;
                    while ((!exitg1) && (companDim > 0)) {
                        k2 = 0;
                        bool exitg2 = false;
                        while ((!exitg2) && (k2 + 1 <= companDim)) {
                            const auto p_re = p[k1 + k2].real();
                            const auto p_im = p[k1 + k2].imag();
                            const auto b_p_re = p[k1 - 1].real();
                            const auto b_p_im = p[k1 - 1].imag();
                            T num_re, num_im;
                            T den_re, den_im;
                            if (b_p_im == 0.0) {
                                if (p_im == 0.0) {
                                    ctmp[k2].real(p_re / b_p_re);
                                    ctmp[k2].imag(static_cast<T>(0.0));
                                    num_re = p_re;
                                    num_im = 0.;
                                    den_re = b_p_re;
                                    den_im = 0.;
                                }
                                else if (p_re == 0.0) {
                                    ctmp[k2].real(static_cast<T>(0.0));
                                    ctmp[k2].imag(p_im / b_p_re);
                                    num_re = 0.;
                                    num_im = p_im;
                                    den_re = 0.;
                                    den_im = b_p_re;
                                }
                                else {
                                    ctmp[k2].real(p_re / b_p_re);
                                    ctmp[k2].imag(p_im / b_p_re);
                                    num_re = p_re;
                                    num_im = p_im;
                                    den_re = b_p_re;
                                    den_im = b_p_im;
                                }
                            }
                            else if (b_p_re == 0.0) {
                                if (p_re == 0.0) {
                                    ctmp[k2].real(p_im / b_p_im);
                                    ctmp[k2].imag(0.0);
                                    num_re = p_im;
                                    num_im = 0.;
                                    den_re = b_p_im;
                                    den_im = 0.;
                                }
                                else if (p_im == 0.0) {
                                    ctmp[k2].real(0.0);
                                    ctmp[k2].imag(-(p_re / b_p_im));
                                    num_re = 0.;
                                    num_im = -p_re;
                                    den_re = 0.;
                                    den_im = b_p_im;
                                }
                                else {
                                    ctmp[k2].real(p_im / b_p_im);
                                    ctmp[k2].imag(-(p_re / b_p_im));
                                    num_re = p_im;
                                    num_im = -p_re;
                                    den_re = b_p_im;
                                    den_im = b_p_im;
                                }
                            }
                            else {
                                const auto brm = std::abs(b_p_re);
                                auto bim = std::abs(b_p_im);
                                if (brm > bim) {
                                    const auto s = b_p_im / b_p_re;
                                    bim = b_p_re + s * b_p_im;
                                    ctmp[k2].real((p_re + s * p_im) / bim);
                                    ctmp[k2].imag((p_im - s * p_re) / bim);
                                    num_re = p_re + s * p_im;
                                    num_im = p_im - s * p_re;
                                    den_re = bim;
                                    den_im = bim;
                                }
                                else if (bim == brm) {
                                    auto s{ static_cast<T>(0.) };
                                    if (b_p_re > 0.0) {
                                        s = 0.5;
                                    }
                                    else {
                                        s = -0.5;
                                    }

                                    if (b_p_im > 0.0) {
                                        bim = 0.5;
                                    }
                                    else {
                                        bim = -0.5;
                                    }
                                    ctmp[k2].real((p_re * s + p_im * bim) / brm);
                                    ctmp[k2].imag((p_im * s - p_re * bim) / brm);
                                    num_re = p_re * s + p_im * bim;
                                    num_im = p_im * s - p_re * bim;
                                    den_re = brm;
                                    den_im = brm;
                                }
                                else {
                                    const auto s = b_p_re / b_p_im;
                                    bim = b_p_im + s * b_p_re;
                                    ctmp[k2].real((s * p_re + p_im) / bim);
                                    ctmp[k2].imag((s * p_im - p_re) / bim);
                                    num_re = s * p_re + p_im;
                                    num_im = s * p_im - p_re;
                                    den_re = bim;
                                    den_im = bim;
                                }

                            }

                            if (!std::isfinite(common_helpers::rt_hypotd_snf(ctmp[k2].real(), ctmp[k2].imag())) ||
                                !std::isfinite(num_re) || !std::isfinite(den_re) ||
                                !std::isfinite(num_im) || !std::isfinite(den_im)) {
                                exitg2 = true;
                            }
                            else {
                                k2++;
                            }

                        }

                        if (k2 + 1 > companDim) {
                            exitg1 = true;
                        }
                        else {
                            ++k1;
                            --companDim;
                        }
                    }

                    if (companDim < 1) {
                        if (1 > nTrailingZeros) {
                            *size_r = 0;
                        }
                        else {
                            *size_r = nTrailingZeros;
                        }
                    }
                    else {
                        k2 = companDim * companDim;
                        auto *a = new std::complex<T>[k2];
                        for (int j = 0; j < k2; ++j) {
                            a[j].real(0.);
                            a[j].imag(0.);
                        }

                        for (k2 = 0; k2 + 1 < companDim; ++k2) {
                            a[companDim * k2].real(-ctmp[k2].real());
                            a[companDim * k2].imag(-ctmp[k2].imag());
                            a[(k2 + companDim * k2) + 1].real(1.0);
                            a[(k2 + companDim * k2) + 1].imag(0.0);
                        }
                        a[companDim * (companDim - 1)].real(-ctmp[companDim - 1].real());
                        a[companDim * (companDim - 1)].imag(-ctmp[companDim - 1].imag());
                        for (k2 = 1; k2 <= nTrailingZeros; ++k2) {
                            r[k2 - 1].real(0.0);
                            r[k2 - 1].imag(0.0);
                        }

                        // call eig
                        int n_ctmp{ companDim };
                        delete[] ctmp; ctmp = nullptr;
                        ctmp = new std::complex<T>[n_ctmp];
                        roots_helpers::eig(&ctmp, a, companDim, companDim, &n_ctmp);
                        delete[] a; a = nullptr;

                        k2 = 0;
                        while (k2 + 1 <= companDim) {
                            r[k2 + nTrailingZeros].real(ctmp[k2].real());
                            r[k2 + nTrailingZeros].imag(ctmp[k2].imag());
                            ++k2;
                        }

                        k2 = nTrailingZeros + companDim;
                        if (1 > k2) {
                            *size_r = 0;
                        }
                        else {
                            *size_r = k2;
                        }


                    }

                    delete[] ctmp; ctmp = nullptr;
                }
                else {
                    if (1 > nTrailingZeros) {
                        *size_r = 0;
                    }
                    else {
                        *size_r = nTrailingZeros;
                    }
                }

            }


        private:

            // common helpers
            struct common_helpers
            {
                static T rt_hypotd_snf(T u0, T u1)
                {
                    auto a{ std::abs(u0) };
                    auto b{ std::abs(u1) };
                    if (a < b) {
                        a /= b;
                        return b * std::sqrt(a * a + static_cast<T>(1.0));
                    }
                    else if (a > b) {
                        b /= a;
                        return a * std::sqrt(b * b + static_cast<T>(1.0));
                    }
                    else if (std::isnan(b)) {
                        return b;
                    }
                    else {
                        return a * std::sqrt(static_cast<T>(2.0));
                    }
                }


            };

            // real_inverse helpers
            struct real_inverse_helpers
            {
                static int xgetrf(int m, int n, T *A, int lda, int **ipiv)
                {

                    int info = 0;

                    int yk, b_n;
                    if (m < n) {
                        yk = m;
                    }
                    else {
                        yk = n;
                    }
                    if (yk < 1) {
                        b_n = 0;
                    }
                    else {
                        b_n = yk;
                    }
                    
                    
                    *ipiv = new int[b_n];


                    if (b_n > 0) {
                        (*ipiv)[0] = 1;
                        yk = 1;
                        for (int jy = 2; jy <= b_n; ++jy) {
                            ++yk;
                            (*ipiv)[jy - 1] = yk;
                        }
                    }

                    if ((m < 1) || (n < 1)) {
                    }
                    else {
                        int u0 = m - 1;
                        if (!(u0 < n)) {
                            u0 = n;
                        }

                        for (int j = 0; j + 1 <= u0; ++j) {
                            int mmj = m - j;
                            int c = j * (lda + 1);
                            if (mmj < 1) {
                                yk = -1;
                            }
                            else {
                                yk = 0;
                                if (mmj > 1) {
                                    int ix = c;
                                    T smax = std::abs(A[c]);
                                    for (int jy = 1; jy + 1 <= mmj; ++jy) {
                                        ++ix;
                                        T s = std::abs(A[ix]);
                                        if (s > smax) {
                                            yk = jy;
                                            smax = s;
                                        }
                                    }
                                }
                            }

                            if (A[c + yk] != static_cast<T>(0.0)) {
                                if (yk != 0) {
                                    (*ipiv)[j] = (j + yk) + 1;
                                    int ix = j;
                                    int iyinc;
                                    yk += j;
                                    if (lda < 0) {
                                        b_n = -lda;
                                        iyinc = -lda;
                                    }
                                    else {
                                        b_n = lda;
                                        iyinc = lda;
                                    }

                                    for (int jy = 1; jy <= n; ++jy) {
                                        T smax = A[ix];
                                        A[ix] = A[yk];
                                        A[yk] = smax;
                                        if (lda < 0) {
                                            ix -= b_n;
                                            yk -= iyinc;
                                        }
                                        else {
                                            ix += b_n;
                                            yk += iyinc;
                                        }
                                    }
                                }

                                int i0 = c + mmj;
                                const T val = A[c];
                                for (yk = c + 1; yk + 1 <= i0; ++yk) {
                                    if (std::abs(val) > 2.2204460492503131E-16) {
                                        A[yk] /= val;
                                    }
                                    else {
                                        info = -1;
                                    }
                                }

                            }
                            else {
                                info = -2;
                            }
                    

                            yk = (n - j) - 1;
                            if (lda < 0) {
                                b_n = -lda;
                            }
                            else {
                                b_n = lda;
                            }

                            int iyinc = c + lda;
                            int jy = c + lda;
                            for (int b_j = 1; b_j <= yk; ++b_j) {
                                T smax = A[jy];
                                if (A[jy] != static_cast<T>(0.0)) {
                                    int ix = c + 1;
                                    int i0 = mmj + iyinc;
                                    for (int ijA = 1 + iyinc; ijA + 1 <= i0; ++ijA) {
                                        A[ijA] += A[ix] * (-smax);
                                        ++ix;
                                    }
                                }
                            
                                if (lda < 0) {
                                    jy -= b_n;
                                }
                                else {
                                    jy += b_n;
                                }

                                iyinc += lda;
                            }
                        
                        }
                    }


                    if (std::abs(A[m * n - 1]) < 2.2204460492503131E-16) {
                        info = -3;
                    }

                    return info;

                }


            };

            // qrsolve helpers
            struct qrsolve_helpers
            {
                static void xgeqp3(T *A, int m, int n, T *tau, int *jpvt)
                {
                    // performs the column-pivoting QR factorization of the m x n matrix A, 
                    // such that A * P = Q * R, where P is a column permutation matrix.
                    // info about pivoting is stored in the jpvt array: on exit, if jpvt[j] = k, 
                    // then the j-th column of A * P was the k-th column of A.

                    auto *work{ new T[n] };
                    auto *vn1{ new T[n] };
                    auto *vn2{ new T[n] };
                    auto k{ 1 };
                    for (auto i = 0; i < n; ++i) {
                        jpvt[i] = i + 1;
                        work[i] = static_cast<T>(0.0);

                        vn1[i] = xnrm2(m, A, k);
                        vn2[i] = vn1[i];
                        k += m;
                    }

                    auto mn{ std::min(m, n) };
                    for (auto i = 0; i + 1 <= mn; ++i) {

                        auto i_i{ i + i * m };
                        auto nmi{ n - i };
                        auto mmi{ m - i - 1 };
                        auto itemp{ 1 };

                        if (nmi < 1) {
                            itemp = 0;
                        }
                        else {
                            itemp = 1;
                            if (nmi > 1) {
                                auto ix{ i };
                                auto smax{ std::abs(vn1[ix]) };
                                for (k = 2; k <= nmi; ++k) {
                                    ++ix;
                                    auto s{ std::abs(vn1[ix]) };
                                    if (s > smax) {
                                        itemp = k;
                                        smax = s;
                                    }
                                }

                            }
                        }

                        auto pvt{ i + itemp - 1 };
                        if (pvt != i) {
                            auto ix{ m * pvt };
                            auto iy{ m * i };
                            for (k = 1; k <= m; ++k) {
                                auto smax{ A[ix] };
                                A[ix] = A[iy];
                                A[iy] = smax;
                                ++ix;
                                ++iy;
                            }

                            itemp = jpvt[pvt];
                            jpvt[pvt] = jpvt[i];
                            jpvt[i] = itemp;
                            vn1[pvt] = vn1[i];
                            vn2[pvt] = vn2[i];
                        }

                        if (i + 1 < m) {
                            auto atmp{ A[i_i] };
                            T d0{ 0.0 };
                            if (!(1 + mmi <= 0)) {
                                auto smax{ xnrm2(mmi, A, i_i + 2) };
                                if (smax != static_cast<T>(0.0)) {
                                    auto s{ common_helpers::rt_hypotd_snf(A[i_i], smax) };
                                    if (A[i_i] >= static_cast<T>(0.0)) {
                                        s = -s;
                                    }

                                    if (std::abs(s) < SMALLNUM) {
                                        itemp = 0;
                                        do {
                                            itemp++;
                                            xscal(mmi, BIGNUM, A, i_i + 2);
                                            s *= BIGNUM;
                                            atmp *= BIGNUM;
                                        } while (!(std::abs(s) >= SMALLNUM));

                                        s = common_helpers::rt_hypotd_snf(atmp, xnrm2(mmi, A, i_i + 2));
                                        if (atmp >= static_cast<T>(0.0)) {
                                            s = -s;
                                        }

                                        d0 = (s - atmp) / s;
                                        xscal(mmi, static_cast<T>(1.0) / (atmp - s), A, i_i + 2);
                                        for (k = 1; k <= itemp; ++k) {
                                            s *= SMALLNUM;
                                        }

                                        atmp = s;

                                    }
                                    else {
                                        d0 = (s - A[i_i]) / s;
                                        smax = static_cast<T>(1.0) / (A[i_i] - s);
                                        xscal(mmi, smax, A, i_i + 2);
                                        atmp = s;
                                    }
                                }
                            }

                            tau[i] = d0;
                            A[i_i] = atmp;
                        }
                        else {
                            tau[i] = static_cast<T>(0.0);
                        }

                        if (i + 1 < n) {
                            auto atmp{ A[i_i] };
                            auto lastc{ 0 };
                            auto lastv{ 0 };
                            auto i_ip1{ i + (i + 1) * m + 1 };

                            A[i_i] = static_cast<T>(1.0);

                            if (tau[i] != static_cast<T>(0.0)) {
                                lastc = nmi - 1;
                                lastv = mmi;
                                itemp = i_i + mmi;
                                while ((lastv + 1 > 0) && (A[itemp] == static_cast<T>(0.0))) {
                                    --lastv;
                                    --itemp;
                                }

                                auto exitg2{ false };
                                while ((!exitg2) && (lastc > 0)) {
                                    itemp = i_ip1 + (lastc - 1) * m;
                                    k = itemp;
                                    auto exitg1{ 0 };
                                    do {
                                        if (k <= itemp + lastv) {
                                            if (A[k - 1] != static_cast<T>(0.0)) {
                                                exitg1 = 1;
                                            }
                                            else {
                                                ++k;
                                            }
                                        }
                                        else {
                                            --lastc;
                                            exitg1 = 2;
                                        }
                                    } while (exitg1 == 0);

                                    if (exitg1 == 1) {
                                        exitg2 = true;
                                    }
                                }
                            }
                            else {
                                lastc = 0;
                                lastv = -1;
                            }

                            if (lastv + 1 > 0) {
                                if (lastc != 0) {
                                    for (auto iy = 1; iy <= lastc; ++iy) {
                                        work[iy - 1] = static_cast<T>(0.0);
                                    }

                                    auto iy{ 0 };
                                    auto i1{ i_ip1 + m * (lastc - 1) };
                                    itemp = i_ip1;
                                    while (((m > 0) && (itemp <= i1)) || ((m < 0) && (itemp >= i1))) {
                                        auto ix{ i_i };
                                        auto smax{ static_cast<T>(0.0) };
                                        pvt = itemp + lastv;
                                        for (k = itemp; k <= pvt; ++k) {
                                            smax += A[k - 1] * A[ix];
                                            ++ix;
                                        }

                                        work[iy] += smax;
                                        ++iy;
                                        itemp += m;
                                    }
                                }

                                if (!(-tau[i] == static_cast<T>(0.0))) {
                                    itemp = 0;
                                    for (nmi = 1; nmi <= lastc; nmi++) {
                                        if (work[itemp] != static_cast<T>(0.0)) {
                                            auto smax{ work[itemp] * -tau[i] };
                                            auto ix{ i_i };
                                            auto i1{ lastv + i_ip1 };
                                            for (pvt = i_ip1; pvt <= i1; pvt++) {
                                                A[pvt - 1] += A[ix] * smax;
                                                ++ix;
                                            }
                                        }

                                        ++itemp;
                                        i_ip1 += m;
                                    }
                                }
                            }

                            A[i_i] = atmp;
                        }

                        for (nmi = i + 1; nmi + 1 <= n; ++nmi) {
                            if (vn1[nmi] != static_cast<T>(0.0)) {
                                auto smax{ std::abs(A[i + m * nmi]) / vn1[nmi] };
                                smax = static_cast<T>(1.) - smax * smax;
                                if (smax < static_cast<T>(0.0)) {
                                    smax = 0.0;
                                }

                                auto s{ vn1[nmi] / vn2[nmi] };
                                s = smax * s * s;
                                if (s <= std::sqrt(TOL3Z)) {
                                    if (i + 1 < m) {
                                        vn1[nmi] = xnrm2(mmi, A, i + m * nmi + 2);
                                        vn2[nmi] = vn1[nmi];
                                    }
                                    else {
                                        vn1[nmi] = static_cast<T>(0.0);
                                        vn2[nmi] = static_cast<T>(0.0);
                                    }
                                }
                                else {
                                    vn1[nmi] *= std::sqrt(smax);
                                }
                            }
                        }
                    }

                    delete[] work; work = nullptr;
                    delete[] vn1; vn1 = nullptr;
                    delete[] vn2; vn2 = nullptr;
                }
                static T xnrm2(int n, const T *x, int ix0)
                {
                    T y{ static_cast<T>(0.0) };
                    if (!(n < 1)) {
                        if (n == 1) {
                            y = std::abs(x[ix0 - 1]);
                        }
                        else {
                            auto scale{ SMALLSCALE };
                            auto kend{ ix0 + n - 1 };
                            for (auto k = ix0; k <= kend; ++k) {
                                auto absxk{ std::abs(x[k - 1]) };
                                if (absxk > scale) {
                                    auto t{ scale / absxk };
                                    y = static_cast<T>(1.) + y * t * t;
                                    scale = absxk;
                                }
                                else {
                                    auto t{ absxk / scale };
                                    y += t * t;
                                }
                            }
                            y = scale * std::sqrt(y);
                        }
                    }

                    return y;
                }
                static void xscal(int n, T a, T *x, int ix0)
                {
                    auto i2{ ix0 + n - 1 };
                    for (auto k = ix0; k <= i2; ++k) {
                        x[k - 1] *= a;
                    }
                }

                static const T TOL3Z;
                static const T SMALLNUM;
                static const T BIGNUM;
                static const T SMALLSCALE;
                static const T SQRT2;


            };

            // roots helpers
            struct roots_helpers
            {
                static void eig(std::complex<T> **V, const std::complex<T> *A, int rows_A, int cols_A, int *size_v)
                {
                    //
                    // A and V are preallocated arrays (A represents a matrix, V a vector). 
                    // A is rows_A x cols_A
                    // V is of size *size_v = rows_A (on entrance)
                    // V may be realllocated inside this function, size_v on exit contains the new size
                    //

                    const auto A_anyNonFinite = anyNonFinite(A, rows_A * cols_A);

                    if ((rows_A == 0) || (cols_A == 0)) {
                        for (int j = 0; j < *size_v; ++j) {
                            (*V)[j].real(0.);
                            (*V)[j].imag(0.);
                        }

                    }
                    else if (A_anyNonFinite) {
                        if ((rows_A == 1) && (cols_A == 1)) {
                            *size_v = 1;
                            delete[](*V); (*V) = nullptr;
                            *V = new std::complex<T>[*size_v];
                            (*V)[0].real(tr7::nan_T<T>);
                            (*V)[0].imag(0.0);

                        }
                        else {
                            for (int j = 0; j < *size_v; ++j) {
                                (*V)[j].real(tr7::nan_T<T>);
                                (*V)[j].imag(0.);
                            }

                        }
                    }
                    else if ((rows_A == 1) && (cols_A == 1)) {
                        *size_v = 1;
                        delete[](*V); (*V) = nullptr;
                        *V = new std::complex<T>[*size_v];
                        (*V)[0] = A[0];
                    }
                    else {
                        auto p = (rows_A == cols_A);

                        if (p) {
                            auto info = 0;
                            auto exitg2 = false;
                            while ((!exitg2) && (info <= cols_A - 1)) {
                                auto i = 0;
                                int exitg1;
                                do {
                                    exitg1 = 0;
                                    if (i <= info) {
                                        const auto A_re = A[info + rows_A * i].real();
                                        const auto A_im = -A[info + rows_A * i].imag();
                                        const auto b_A = ((A[i + rows_A * info].real() == A_re) && (A[i + rows_A * info].imag() == A_im));
                                        if (!b_A) {
                                            p = false;
                                            exitg1 = 1;
                                        }
                                        else {
                                            ++i;
                                        }
                                    }
                                    else {
                                        ++info;
                                        exitg1 = 2;
                                    }
                                } while (exitg1 == 0);

                                if (exitg1 == 1) {
                                    exitg2 = true;
                                }
                            }
                        }

                        if (p) {
                            auto rows_TT = rows_A;
                            auto cols_TT = cols_A;
                            auto n_T = rows_TT * cols_TT;
                            std::complex<T> *TT = new std::complex<T>[n_T];
                            if (A_anyNonFinite) {
                                for (auto info = 0; info < n_T; ++info) {
                                    TT[info].real(tr7::nan_T<T>);
                                    TT[info].imag(0.);
                                }
                                const auto m = rows_TT;
                                if (!(1 >= rows_TT)) {
                                    auto istart = 2;
                                    int jend;
                                    if (rows_TT - 2 < cols_TT - 1) {
                                        jend = rows_TT - 1;
                                    }
                                    else {
                                        jend = cols_TT;
                                    }

                                    for (auto info = 1; info <= jend; ++info) {
                                        for (auto i = istart; i <= m; ++i) {
                                            TT[(i + rows_TT * (info - 1)) - 1].real(0.0);
                                            TT[(i + rows_TT * (info - 1)) - 1].imag(0.0);
                                        }

                                        if (info >= 1) {
                                            ++istart;
                                        }
                                    }
                                }
                            }
                            else {
                                for (auto info = 0; info < n_T; ++info) {
                                    TT[info].real(A[info].real());
                                    TT[info].imag(A[info].imag());
                                }

                                xgehrd(TT, rows_TT);
                                eml_zlahqr(TT, rows_TT);
                                if ((rows_TT == 0) || (cols_TT == 0) || (3 >= rows_TT)) {
                                }
                                else {
                                    auto istart = 4;
                                    int jend;
                                    if (rows_TT - 4 < cols_TT - 1) {
                                        jend = rows_TT - 3;
                                    }
                                    else {
                                        jend = cols_TT;
                                    }

                                    for (auto info = 1; info <= jend; ++info) {
                                        for (auto i = istart; i <= rows_TT; ++i) {
                                            TT[(i + rows_TT * (info - 1)) - 1].real(0.0);
                                            TT[(i + rows_TT * (info - 1)) - 1].imag(0.0);
                                        }

                                        if (info >= 1) {
                                            ++istart;
                                        }
                                    }
                                }
                            }

                            for (auto info = 0; info + 1 <= rows_TT; ++info) {
                                (*V)[info] = TT[info + rows_TT * info];
                            }
                            delete[] TT; TT = nullptr;
                        }
                        else {
                            std::complex<T> *TT = new std::complex<T>[rows_A];
                            int n_T{ rows_A };
                            int info;
                            xzgeev(&info, A, rows_A, cols_A,
                                V, size_v,
                                &TT, &n_T);
                            const auto i = *size_v;
                            for (info = 0; info < i; ++info) {
                                const auto V_re = (*V)[info].real();
                                const auto V_im = (*V)[info].imag();
                                const auto beta1_re = TT[info].real();
                                const auto beta1_im = TT[info].imag();
                                if (beta1_im == 0.0) {
                                    if (V_im == 0.0) {
                                        (*V)[info].real(V_re / beta1_re);
                                        (*V)[info].imag(0.0);
                                    }
                                    else if (V_re == 0.0) {
                                        (*V)[info].real(0.0);
                                        (*V)[info].imag(V_im / beta1_re);
                                    }
                                    else {
                                        (*V)[info].real(V_re / beta1_re);
                                        (*V)[info].imag(V_im / beta1_re);
                                    }
                                }
                                else if (beta1_re == 0.0) {
                                    if (V_re == 0.0) {
                                        (*V)[info].real(V_im / beta1_im);
                                        (*V)[info].imag(0.0);
                                    }
                                    else if (V_im == 0.0) {
                                        (*V)[info].real(0.0);
                                        (*V)[info].imag(-(V_re / beta1_im));
                                    }
                                    else {
                                        (*V)[info].real(V_im / beta1_im);
                                        (*V)[info].imag(-(V_re / beta1_im));
                                    }
                                }
                                else {
                                    const auto brm = std::abs(beta1_re);
                                    auto A_re = std::abs(beta1_im);
                                    if (brm > A_re) {
                                        const auto A_im = beta1_im / beta1_re;
                                        A_re = beta1_re + A_im * beta1_im;
                                        (*V)[info].real((V_re + A_im * V_im) / A_re);
                                        (*V)[info].imag((V_im - A_im * V_re) / A_re);
                                    }
                                    else if (A_re == brm) {
                                        decltype(A_re) A_im;
                                        if (beta1_re > 0.0) {
                                            A_im = 0.5;
                                        }
                                        else {
                                            A_im = -0.5;
                                        }

                                        if (beta1_im > 0.0) {
                                            A_re = 0.5;
                                        }
                                        else {
                                            A_re = -0.5;
                                        }

                                        (*V)[info].real((V_re * A_im + V_im * A_re) / brm);
                                        (*V)[info].imag((V_im * A_im - V_re * A_re) / brm);
                                    }
                                    else {
                                        const auto A_im = beta1_re / beta1_im;
                                        A_re = beta1_im + A_im * beta1_re;
                                        (*V)[info].real((A_im * V_re + V_im) / A_re);
                                        (*V)[info].imag((A_im * V_im - V_re) / A_re);
                                    }
                                }
                            }
                            delete[] TT; TT = nullptr;
                        }
                    }

                }
                static bool anyNonFinite(const std::complex<T> *x, int size_x)
                {
                    bool ret = false;
                    for (auto k = 0; k < size_x; k++) {
                        if (!std::isfinite(x[k].real()) || !std::isfinite(x[k].imag())) {
                            ret = true;
                            break;
                        }
                    }
                    return ret;
                }

                static void xgehrd(std::complex<T> *a, int rows_a)
                {
                    int n = rows_a;
                    int ntau;
                    if (rows_a < 1) {
                        ntau = 0;
                    }
                    else {
                        ntau = rows_a - 1;
                    }
                    std::complex<T> *tau = new std::complex<T>[ntau];
                    std::complex<T> *work = new std::complex<T>[ntau];
                    for (auto i2 = 0; i2 < ntau; ++i2) {
                        work[i2].real(0.0);
                        work[i2].imag(0.0);
                    }

                    for (auto i = 0; i + 1 < n; ++i) {
                        auto im1n = i * n;
                        auto in = (i + 1) * n;
                        std::complex<T> alpha1 = a[(i + rows_a * i) + 1];
                        ntau = i + 3;
                        if (!(ntau < n)) {
                            ntau = n;
                        }
                        ntau += i * n;
                        auto c = (n - i) - 2;
                        auto alpha1_re = static_cast<T>(0.0);
                        auto alpha1_im = static_cast<T>(0.0);

                        if (!(c + 1 <= 0)) {
                            auto xnorm = xnrm2(c, a, ntau);
                            if ((xnorm != 0.0) || (a[(i + rows_a * i) + 1].imag() != 0.0)) {
                                auto beta1 = xdlapy3(a[(i + rows_a * i) + 1].real(), a[(i + rows_a * i) + 1].imag(), xnorm);
                                if (a[(i + rows_a * i) + 1].real() >= 0.0) {
                                    beta1 = -beta1;
                                }
                                if (std::abs(beta1) < static_cast<T>(1.0020841800044864E-292)) {
                                    auto knt = 0;
                                    auto i2 = (ntau + c) - 1;
                                    do {
                                        knt++;
                                        for (auto k = ntau; k <= i2; ++k) {
                                            xnorm = a[k - 1].real();
                                            auto ai = a[k - 1].imag();
                                            a[k - 1].real(static_cast<T>(9.9792015476736E+291) * xnorm - 0.0 * ai);
                                            a[k - 1].imag(static_cast<T>(9.9792015476736E+291) * ai + 0.0 * xnorm);
                                        }

                                        beta1 *= static_cast<T>(9.9792015476736E+291);
                                        alpha1.real(alpha1.real() * static_cast<T>(9.9792015476736E+291));
                                        alpha1.imag(alpha1.imag() * static_cast<T>(9.9792015476736E+291));
                                    } while (!(std::abs(beta1) >= static_cast<T>(1.0020841800044864E-292)));

                                    beta1 = xdlapy3(alpha1.real(), alpha1.imag(), xnrm2(c, a, ntau));
                                    if (alpha1.real() >= 0.0) {
                                        beta1 = -beta1;
                                    }
                                    xnorm = beta1 - alpha1.real();
                                    if (0.0 - alpha1.imag() == 0.0) {
                                        alpha1_re = xnorm / beta1;
                                        alpha1_im = static_cast<T>(0.0);
                                    }
                                    else if (xnorm == 0.0) {
                                        alpha1_re = static_cast<T>(0.0);
                                        alpha1_im = (static_cast<T>(0.0) - alpha1.imag()) / beta1;
                                    }
                                    else {
                                        alpha1_re = xnorm / beta1;
                                        alpha1_im = (0.0 - alpha1.imag()) / beta1;
                                    }

                                    std::complex<T> b_c;
                                    b_c.real(alpha1.real() - beta1);
                                    b_c.imag(alpha1.imag());
                                    xscal(c, recip(b_c), a, ntau);
                                    for (auto k = 1; k <= knt; k++) {
                                        beta1 *= static_cast<T>(1.0020841800044864E-292);
                                    }

                                    alpha1.real(beta1);
                                    alpha1.imag(0.0);

                                }
                                else {
                                    xnorm = beta1 - a[(i + rows_a * i) + 1].real();
                                    T ai = 0.0 - a[(i + rows_a * i) + 1].imag();
                                    if (ai == 0.0) {
                                        alpha1_re = xnorm / beta1;
                                        alpha1_im = 0.0;
                                    }
                                    else if (xnorm == 0.0) {
                                        alpha1_re = 0.0;
                                        alpha1_im = ai / beta1;
                                    }
                                    else {
                                        alpha1_re = xnorm / beta1;
                                        alpha1_im = ai / beta1;
                                    }
                                    std::complex<T> b_c;
                                    b_c.real(a[(i + rows_a * i) + 1].real() - beta1);
                                    b_c.imag(a[(i + rows_a * i) + 1].imag());
                                    xscal(c, recip(b_c), a, ntau);
                                    alpha1.real(beta1);
                                    alpha1.imag(0.0);
                                }
                            }
                        }

                        tau[i].real(alpha1_re);
                        tau[i].imag(alpha1_im);
                        a[(i + rows_a * i) + 1].real(1.0);
                        a[(i + rows_a * i) + 1].imag(0.0);
                        auto lastv = (n - i) - 1;
                        decltype(lastv) lastc;
                        auto jy = (i + im1n) + 1;
                        bool b_tau = ((tau[i].real() != 0.0) || (tau[i].imag() != 0.0));
                        if (b_tau) {
                            ntau = (jy + lastv) - 1;
                            bool exitg1 = false;
                            while ((!exitg1) && (lastv > 0)) {
                                b_tau = ((a[ntau].real() == 0.0) && (a[ntau].imag() == 0.0));
                                if (b_tau) {
                                    --lastv;
                                    --ntau;
                                }
                                else {
                                    exitg1 = true;
                                }
                            }
                            lastc = n;
                            exitg1 = false;
                            while ((!exitg1) && (lastc > 0)) {
                                ntau = in + lastc;
                                auto knt = ntau + (lastv - 1) * n;
                                int exitg2;
                                do {
                                    exitg2 = 0;
                                    if (((n > 0) && (ntau <= knt)) || ((n < 0) && (ntau >= knt))) {
                                        b_tau = ((a[ntau - 1].real() != 0.0) || (a[ntau - 1].imag() !=
                                            0.0));
                                        if (b_tau) {
                                            exitg2 = 1;
                                        }
                                        else {
                                            ntau += n;
                                        }
                                    }
                                    else {
                                        --lastc;
                                        exitg2 = 2;
                                    }
                                } while (exitg2 == 0);

                                if (exitg2 == 1) {
                                    exitg1 = true;
                                }
                            }
                        }
                        else {
                            lastv = 0;
                            lastc = 0;
                        }

                        if (lastv > 0) {
                            if (lastc != 0) {
                                for (ntau = 1; ntau <= lastc; ++ntau) {
                                    work[ntau - 1].real(0.0);
                                    work[ntau - 1].imag(0.0);
                                }

                                auto ix = jy;
                                auto i2 = (in + n * (lastv - 1)) + 1;
                                auto k = in + 1;
                                while (((n > 0) && (k <= i2)) || ((n < 0) && (k >= i2))) {
                                    std::complex<T> b_c;
                                    b_c.real(a[ix].real() - 0.0 * a[ix].imag());
                                    b_c.imag(a[ix].imag() + 0.0 * a[ix].real());
                                    ntau = 0;
                                    auto i3 = (k + lastc) - 1;
                                    for (auto ia = k; ia <= i3; ++ia) {
                                        T xnorm = a[ia - 1].real() * b_c.real() - a[ia - 1].imag() * b_c.imag();
                                        T ai = a[ia - 1].real() * b_c.imag() + a[ia - 1].imag() * b_c.real();
                                        work[ntau].real(work[ntau].real() + xnorm);
                                        work[ntau].imag(work[ntau].imag() + ai);
                                        ++ntau;
                                    }

                                    ++ix;
                                    k += n;
                                }
                            }

                            alpha1_re = -tau[i].real();
                            alpha1_im = -tau[i].imag();
                            if (!((alpha1_re == 0.0) && (alpha1_im == 0.0))) {
                                ntau = in;
                                for (auto knt = 1; knt <= lastv; ++knt) {
                                    b_tau = ((a[jy].real() != 0.0) || (a[jy].imag() != 0.0));
                                    if (b_tau) {
                                        std::complex<T> b_c;
                                        b_c.real(a[jy].real() * alpha1_re + a[jy].imag() * alpha1_im);
                                        b_c.imag(a[jy].real() * alpha1_im - a[jy].imag() * alpha1_re);
                                        auto ix = 0;
                                        const auto i2 = lastc + ntau;
                                        for (auto k = ntau; k + 1 <= i2; ++k) {
                                            const auto xnorm = work[ix].real() * b_c.real() - work[ix].imag() * b_c.imag();
                                            const auto ai = work[ix].real() * b_c.imag() + work[ix].imag() * b_c.real();
                                            a[k].real(a[k].real() + xnorm);
                                            a[k].imag(a[k].imag() + ai);
                                            ++ix;
                                        }
                                    }

                                    ++jy;
                                    ntau += n;
                                }
                            }
                        }

                        lastv = (n - i) - 1;
                        c = i + im1n;
                        auto knt = (i + in) + 2;
                        alpha1_re = tau[i].real();
                        alpha1_im = -tau[i].imag();
                        if ((alpha1_re != 0.0) || (alpha1_im != 0.0)) {
                            ntau = c + lastv;
                            bool exitg1 = false;
                            while ((!exitg1) && (lastv > 0)) {
                                b_tau = ((a[ntau].real() == 0.0) && (a[ntau].imag() == 0.0));
                                if (b_tau) {
                                    --lastv;
                                    --ntau;
                                }
                                else {
                                    exitg1 = true;
                                }
                            }

                            lastc = (n - i) - 1;
                            exitg1 = false;
                            while ((!exitg1) && (lastc > 0)) {
                                ntau = knt + (lastc - 1) * n;
                                auto ia = ntau;
                                int exitg2;
                                do {
                                    exitg2 = 0;
                                    if (ia <= (ntau + lastv) - 1) {
                                        b_tau = ((a[ia - 1].real() != 0.0) || (a[ia - 1].imag() != 0.0));
                                        if (b_tau) {
                                            exitg2 = 1;
                                        }
                                        else {
                                            ++ia;
                                        }
                                    }
                                    else {
                                        --lastc;
                                        exitg2 = 2;
                                    }
                                } while (exitg2 == 0);

                                if (exitg2 == 1) {
                                    exitg1 = true;
                                }
                            }
                        }
                        else {
                            lastv = 0;
                            lastc = 0;
                        }

                        if (lastv > 0) {
                            if (lastc != 0) {
                                for (ntau = 1; ntau <= lastc; ntau++) {
                                    work[ntau - 1].real(0.0);
                                    work[ntau - 1].imag(0.0);
                                }

                                ntau = 0;
                                auto i2 = knt + n * (lastc - 1);
                                auto k = knt;
                                while (((n > 0) && (k <= i2)) || ((n < 0) && (k >= i2))) {
                                    auto ix = c + 1;
                                    std::complex<T> b_c;
                                    b_c.real(0.0);
                                    b_c.imag(0.0);
                                    auto i3 = (k + lastv) - 1;
                                    for (auto ia = k - 1; ia + 1 <= i3; ia++) {
                                        b_c.real(b_c.real() + a[ia].real() * a[ix].real() + a[ia].imag() * a[ix].imag());
                                        b_c.imag(b_c.imag() + a[ia].real() * a[ix].imag() - a[ia].imag() * a[ix].real());
                                        ++ix;
                                    }

                                    work[ntau].real(work[ntau].real() + b_c.real() - 0.0 * b_c.imag());
                                    work[ntau].imag(work[ntau].imag() + b_c.imag() + 0.0 * b_c.real());
                                    ++ntau;
                                    k += n;
                                }
                            }

                            alpha1_re = -alpha1_re;
                            alpha1_im = -alpha1_im;
                            if (!((alpha1_re == 0.0) && (alpha1_im == 0.0))) {
                                ntau = knt - 1;
                                jy = 0;
                                for (knt = 1; knt <= lastc; ++knt) {
                                    b_tau = ((work[jy].real() != 0.0) || (work[jy].imag() != 0.0));
                                    if (b_tau) {
                                        std::complex<T> b_c;
                                        b_c.real(work[jy].real() * alpha1_re + work[jy].imag() * alpha1_im);
                                        b_c.imag(work[jy].real() * alpha1_im - work[jy].imag() * alpha1_re);
                                        auto ix = c;
                                        const auto i2 = lastv + ntau;
                                        for (auto k = ntau; k + 1 <= i2; k++) {
                                            T xnorm = a[ix + 1].real() * b_c.real() - a[ix + 1].imag() * b_c.imag();
                                            T ai = a[ix + 1].real() * b_c.imag() + a[ix + 1].imag() * b_c.real();
                                            a[k].real(a[k].real() + xnorm);
                                            a[k].imag(a[k].imag() + ai);
                                            ++ix;
                                        }
                                    }
                                    ++jy;
                                    ntau += n;
                                }
                            }
                        }
                        a[(i + rows_a * i) + 1] = alpha1;
                    }
                    delete[] work; work = nullptr;
                    delete[] tau; tau = nullptr;

                }
                static T xdlapy3(T x1, T x2, T x3)
                {
                    T y;
                    auto a = static_cast<T>(std::abs(x1));
                    auto b = static_cast<T>(std::abs(x2));
                    auto c = static_cast<T>(std::abs(x3));
                    if ((a > b) || std::isnan(b)) {
                        y = a;
                    }
                    else {
                        y = b;
                    }

                    if (c > y) {
                        y = c;
                    }

                    if ((y > 0.0) && (!std::isinf(y))) {
                        a /= y;
                        b /= y;
                        c /= y;
                        y *= std::sqrt((a * a + c * c) + b * b);
                    }
                    else {
                        y = (a + b) + c;
                    }

                    return y;
                }
                static T xnrm2(int n, const std::complex<T> *x, int ix0)
                {
                    auto y = static_cast<T>(0);
                    if (!(n < 1)) {
                        if (n == 1) {
                            y = common_helpers::rt_hypotd_snf(x[ix0 - 1].real(), x[ix0 - 1].imag());
                        }
                        else {
                            auto scale = static_cast<T>(3.3121686421112381E-170);
                            auto kend = (ix0 + n) - 1;
                            for (auto k = ix0; k <= kend; ++k) {
                                auto absxk = static_cast<T>(std::abs(x[k - 1].real()));
                                T t;
                                if (absxk > scale) {
                                    t = scale / absxk;
                                    y = 1.0 + y * t * t;
                                    scale = absxk;
                                }
                                else {
                                    t = absxk / scale;
                                    y += t * t;
                                }

                                absxk = std::abs(x[k - 1].imag());
                                if (absxk > scale) {
                                    t = scale / absxk;
                                    y = 1.0 + y * t * t;
                                    scale = absxk;
                                }
                                else {
                                    t = absxk / scale;
                                    y += t * t;
                                }
                            }

                            y = scale * std::sqrt(y);
                        }
                    }
                    return y;
                }

                static int eml_zlahqr(std::complex<T> *h, int rows_h)
                {
                    const auto n = rows_h;
                    int maxval;
                    if (rows_h < 10) {
                        maxval = 10;
                    }
                    else {
                        maxval = rows_h;
                    }

                    const auto itmax = 30 * maxval;
                    const auto ldh = rows_h;
                    auto info = 0;
                    if ((rows_h != 0) && (1 != rows_h)) {
                        for (maxval = 0; maxval + 1 <= n - 3; ++maxval) {
                            h[(maxval + rows_h * maxval) + 2].real(0.0);
                            h[(maxval + rows_h * maxval) + 2].imag(0.0);
                            h[(maxval + rows_h * maxval) + 3].real(0.0);
                            h[(maxval + rows_h * maxval) + 3].imag(0.0);
                        }

                        if (1 <= n - 2) {
                            h[(n + rows_h * (n - 3)) - 1].real(0.0);
                            h[(n + rows_h * (n - 3)) - 1].imag(0.0);
                        }

                        for (auto i = 1; i + 1 <= n; ++i) {
                            if (h[i + rows_h * (i - 1)].imag() != 0.0) {
                                auto tst = h[i + rows_h * (i - 1)].real();
                                const auto aa = h[i + rows_h * (i - 1)].imag();
                                auto ba = std::abs(h[i + rows_h * (i - 1)].real()) + std::abs(h[i +
                                    rows_h * (i - 1)].imag());
                                std::complex<T> u2;
                                if (aa == 0.0) {
                                    u2.real(tst / ba);
                                    u2.imag(0.0);
                                }
                                else if (tst == 0.0) {
                                    u2.real(0.0);
                                    u2.imag(aa / ba);
                                }
                                else {
                                    u2.real(tst / ba);
                                    u2.imag(aa / ba);
                                }

                                ba = common_helpers::rt_hypotd_snf(u2.real(), u2.imag());
                                if (-u2.imag() == 0.0) {
                                    u2.real(u2.real() / ba);
                                    u2.imag(0.0);
                                }
                                else if (u2.real() == 0.0) {
                                    u2.real(0.0);
                                    u2.imag(-u2.imag() / ba);
                                }
                                else {
                                    u2.real(u2.real() / ba);
                                    u2.imag(-u2.imag() / ba);
                                }

                                tst = h[i + rows_h * (i - 1)].real();
                                const auto htmp1 = h[i + rows_h * (i - 1)].imag();
                                h[i + rows_h * (i - 1)].real(common_helpers::rt_hypotd_snf(tst, htmp1));
                                h[i + rows_h * (i - 1)].imag(0.0);
                                b_xscal(n - i, u2, h, (i + i * ldh) + 1, ldh);

                                std::complex<T> y;
                                y.real(u2.real());
                                y.imag(-u2.imag());
                                maxval = i + 2;
                                if (n < maxval) {
                                    maxval = n;
                                }

                                xscal(maxval, y, h, 1 + i * ldh);
                            }
                        }

                        const T SMLNUM = static_cast<T>(2.2250738585072014E-308) * (static_cast<T>(n) / static_cast<T>(2.2204460492503131E-16));
                        auto i = n - 1;
                        bool exitg1 = false;
                        while ((!exitg1) && (i + 1 >= 1)) {
                            int L = -1;
                            bool goto140 = false;
                            auto its = 0;
                            bool exitg2 = false;
                            while ((!exitg2) && (its <= itmax)) {
                                auto k = i;
                                bool exitg3 = false;
                                while ((!exitg3) && ((k + 1 > L + 2) && (!(std::abs(h[k + rows_h *
                                    (k - 1)].real()) + std::abs(h[k + rows_h * (k - 1)].imag()) <=
                                    SMLNUM)))) {
                                    auto tst = (std::abs(h[(k + rows_h * (k - 1)) - 1].real()) + std::abs(h[(k + rows_h * (k - 1)) - 1].imag())) + (std::abs(h[k +
                                        rows_h * k].real()) + std::abs(h[k + rows_h * k].imag()));
                                    if (tst == 0.0) {
                                        if (k - 1 >= 1) {
                                            tst = std::abs(h[(k + rows_h * (k - 2)) - 1].real());
                                        }

                                        if (k + 2 <= n) {
                                            tst += std::abs(h[(k + rows_h * k) + 1].real());
                                        }
                                    }

                                    if (std::abs(h[k + rows_h * (k - 1)].real()) <=
                                        static_cast<T>(2.2204460492503131E-16) * tst) {
                                        auto htmp1 = std::abs(h[k + rows_h * (k - 1)].real()) + std::abs(h[k
                                            + rows_h * (k - 1)].imag());
                                        tst = std::abs(h[(k + rows_h * k) - 1].real()) + std::abs(h[(k +
                                            rows_h * k) - 1].imag());
                                        decltype(htmp1) ab;
                                        decltype(htmp1) ba;
                                        if (htmp1 > tst) {
                                            ab = htmp1;
                                            ba = tst;
                                        }
                                        else {
                                            ab = tst;
                                            ba = htmp1;
                                        }

                                        htmp1 = std::abs(h[k + rows_h * k].real()) + std::abs(h[k +
                                            rows_h * k].imag());
                                        T x_re = h[(k + rows_h * (k - 1)) - 1].real() - h[k +
                                            rows_h * k].real();
                                        T x_im = h[(k + rows_h * (k - 1)) - 1].imag() - h[k +
                                            rows_h * k].imag();
                                        tst = std::abs(x_re) + std::abs(x_im);
                                        decltype(htmp1) aa;
                                        if (htmp1 > tst) {
                                            aa = htmp1;
                                            htmp1 = tst;
                                        }
                                        else {
                                            aa = tst;
                                        }

                                        auto s = aa + ab;
                                        tst = static_cast<T>(2.2204460492503131E-16) * (htmp1 * (aa / s));
                                        T b_SMLNUM;
                                        if ((SMLNUM > tst) || std::isnan(tst)) {
                                            b_SMLNUM = SMLNUM;
                                        }
                                        else {
                                            b_SMLNUM = tst;
                                        }

                                        if (ba * (ab / s) <= b_SMLNUM) {
                                            exitg3 = true;
                                        }
                                        else {
                                            --k;
                                        }
                                    }
                                    else {
                                        --k;
                                    }
                                }

                                L = k - 1;
                                if (k + 1 > 1) {
                                    h[k + rows_h * (k - 1)].real(0.0);
                                    h[k + rows_h * (k - 1)].imag(0.0);
                                }

                                if (k + 1 >= i + 1) {
                                    goto140 = true;
                                    exitg2 = true;
                                }
                                else {
                                    T ab, ba;
                                    if (its == 10) {
                                        ba = 0.75 * std::abs(h[(k + rows_h * k) + 1].real()) + h[k +
                                            rows_h * k].real();
                                        ab = h[k + rows_h * k].imag();
                                    }
                                    else if (its == 20) {
                                        ba = 0.75 * std::abs(h[i + rows_h * (i - 1)].real()) + h[i +
                                            rows_h * i].real();
                                        ab = h[i + rows_h * i].imag();
                                    }
                                    else {
                                        ba = h[i + rows_h * i].real();
                                        ab = h[i + rows_h * i].imag();
                                        std::complex<T> y = h[(i + rows_h * i) - 1];
                                        b_sqrt(&y);
                                        std::complex<T> u2 = h[i + rows_h * (i - 1)];
                                        b_sqrt(&u2);
                                        const auto u_re = y.real() * u2.real() - y.imag() * u2.imag();
                                        const auto u_im = y.real() * u2.imag() + y.imag() * u2.real();
                                        auto s = std::abs(u_re) + std::abs(u_im);
                                        if (s != 0.0) {
                                            auto tst = h[(i + rows_h * (i - 1)) - 1].real() - h[i +
                                                rows_h * i].real();
                                            auto htmp1 = h[(i + rows_h * (i - 1)) - 1].imag() - h[i +
                                                rows_h * i].imag();
                                            auto x_re = 0.5 * tst;
                                            auto x_im = 0.5 * htmp1;
                                            auto aa = std::abs(x_re) + std::abs(x_im);
                                            tst = std::abs(x_re) + std::abs(x_im);
                                            if (!((s > tst) || std::isnan(tst))) {
                                                s = tst;
                                            }

                                            if (x_im == 0.0) {
                                                ba = x_re / s;
                                                ab = 0.0;
                                            }
                                            else if (x_re == 0.0) {
                                                ba = 0.0;
                                                ab = x_im / s;
                                            }
                                            else {
                                                ba = x_re / s;
                                                ab = x_im / s;
                                            }

                                            tst = ba;
                                            ba = ba * ba - ab * ab;
                                            ab = tst * ab + ab * tst;
                                            if (u_im == 0.0) {
                                                u2.real(u_re / s);
                                                u2.imag(0.0);
                                            }
                                            else if (u_re == 0.0) {
                                                u2.real(0.0);
                                                u2.imag(u_im / s);
                                            }
                                            else {
                                                u2.real(u_re / s);
                                                u2.imag(u_im / s);
                                            }

                                            y.real(ba + (u2.real() * u2.real() - u2.imag() * u2.imag()));
                                            y.imag(ab + (u2.real() * u2.imag() + u2.imag() * u2.real()));
                                            b_sqrt(&y);
                                            y.real(y.real() * s);
                                            y.imag(y.imag() * s);
                                            if (aa > 0.0) {
                                                if (x_im == 0.0) {
                                                    ba = x_re / aa;
                                                    ab = 0.0;
                                                }
                                                else if (x_re == 0.0) {
                                                    ba = 0.0;
                                                    ab = x_im / aa;
                                                }
                                                else {
                                                    ba = x_re / aa;
                                                    ab = x_im / aa;
                                                }

                                                if (ba * y.real() + ab * y.imag() < 0.0) {
                                                    y.real(-y.real());
                                                    y.imag(-y.imag());
                                                }
                                            }

                                            ba = x_re + y.real();
                                            htmp1 = x_im + y.imag();
                                            if (htmp1 == 0.0) {
                                                if (u_im == 0.0) {
                                                    x_re = u_re / ba;
                                                    tst = 0.0;
                                                }
                                                else if (u_re == 0.0) {
                                                    x_re = 0.0;
                                                    tst = u_im / ba;
                                                }
                                                else {
                                                    x_re = u_re / ba;
                                                    tst = u_im / ba;
                                                }
                                            }
                                            else if (ba == 0.0) {
                                                if (u_re == 0.0) {
                                                    x_re = u_im / htmp1;
                                                    tst = 0.0;
                                                }
                                                else if (u_im == 0.0) {
                                                    x_re = 0.0;
                                                    tst = -(u_re / htmp1);
                                                }
                                                else {
                                                    x_re = u_im / htmp1;
                                                    tst = -(u_re / htmp1);
                                                }
                                            }
                                            else {
                                                ab = std::abs(ba);
                                                tst = std::abs(htmp1);
                                                if (ab > tst) {
                                                    s = htmp1 / ba;
                                                    tst = ba + s * htmp1;
                                                    x_re = (u_re + s * u_im) / tst;
                                                    tst = (u_im - s * u_re) / tst;
                                                }
                                                else if (tst == ab) {
                                                    if (ba > 0.0) {
                                                        aa = 0.5;
                                                    }
                                                    else {
                                                        aa = -0.5;
                                                    }

                                                    if (htmp1 > 0.0) {
                                                        tst = 0.5;
                                                    }
                                                    else {
                                                        tst = -0.5;
                                                    }

                                                    x_re = (u_re * aa + u_im * tst) / ab;
                                                    tst = (u_im * aa - u_re * tst) / ab;
                                                }
                                                else {
                                                    s = ba / htmp1;
                                                    tst = htmp1 + s * ba;
                                                    x_re = (s * u_re + u_im) / tst;
                                                    tst = (s * u_im - u_re) / tst;
                                                }
                                            }

                                            ba = h[i + rows_h * i].real() - (u_re * x_re - u_im * tst);
                                            ab = h[i + rows_h * i].imag() - (u_re * tst + u_im * x_re);
                                        }
                                    }

                                    bool goto70 = false;
                                    auto m = i;
                                    exitg3 = false;
                                    std::complex<T> v[2];
                                    while ((!exitg3) && (m > k + 1)) {
                                        std::complex<T> u2;
                                        u2.real(h[(m + rows_h * (m - 1)) - 1].real() - ba);
                                        u2.imag(h[(m + rows_h * (m - 1)) - 1].imag() - ab);
                                        auto tst = h[m + rows_h * (m - 1)].real();
                                        auto s = (std::abs(u2.real()) + std::abs(u2.imag())) + std::abs(tst);
                                        if (u2.imag() == 0.0) {
                                            u2.real(u2.real() / s);
                                            u2.imag(0.0);
                                        }
                                        else if (u2.real() == 0.0) {
                                            u2.real(0.0);
                                            u2.imag(u2.imag() / s);
                                        }
                                        else {
                                            u2.real(u2.real() / s);
                                            u2.imag(u2.imag() / s);
                                        }

                                        tst /= s;
                                        v[0] = u2;
                                        v[1].real(tst);
                                        v[1].imag(0.0);
                                        if (std::abs(h[(m + rows_h * (m - 2)) - 1].real()) * std::abs(tst) <=
                                            static_cast<T>(2.2204460492503131E-16) * ((std::abs(u2.real()) + std::abs(u2.imag())) * ((std::abs
                                            (h[(m + rows_h * (m - 1)) - 1].real()) + std::abs(h
                                                [(m + rows_h * (m - 1)) - 1].imag())) + (std::abs(h[m +
                                                    rows_h * m].real()) + std::abs(h[m + rows_h * m].imag())))))
                                        {
                                            goto70 = true;
                                            exitg3 = true;
                                        }
                                        else {
                                            --m;
                                        }
                                    }

                                    if (!goto70) {
                                        std::complex<T> u2;
                                        u2.real(h[k + rows_h * k].real() - ba);
                                        u2.imag(h[k + rows_h * k].imag() - ab);
                                        auto tst = h[(k + rows_h * k) + 1].real();
                                        auto s = (std::abs(u2.real()) + std::abs(u2.imag())) + std::abs(tst);
                                        if (u2.imag() == 0.0) {
                                            u2.real(u2.real() / s);
                                            u2.imag(0.0);
                                        }
                                        else if (u2.real() == 0.0) {
                                            u2.real(0.0);
                                            u2.imag(u2.imag() / s);
                                        }
                                        else {
                                            u2.real(u2.real() / s);
                                            u2.imag(u2.imag() / s);
                                        }

                                        tst /= s;
                                        v[0] = u2;
                                        v[1].real(tst);
                                        v[1].imag(0.0);
                                    }

                                    for (auto b_k = m; b_k <= i; ++b_k) {
                                        if (b_k > m) {
                                            v[0] = h[(b_k + rows_h * (b_k - 2)) - 1];
                                            v[1] = h[b_k + rows_h * (b_k - 2)];
                                        }

                                        std::complex<T> u2 = xzlarfg(&v[0], &v[1]);
                                        if (b_k > m) {
                                            h[(b_k + rows_h * (b_k - 2)) - 1] = v[0];
                                            h[b_k + rows_h * (b_k - 2)].real(0.0);
                                            h[b_k + rows_h * (b_k - 2)].imag(0.0);
                                        }

                                        auto htmp1 = u2.real() * v[1].real() - u2.imag() * v[1].imag();
                                        for (maxval = b_k - 1; maxval + 1 <= n; ++maxval) {
                                            const auto tst = u2.real() * h[(b_k + rows_h * maxval) - 1].real() - -u2.imag()
                                                * h[(b_k + rows_h * maxval) - 1].imag();
                                            const auto aa = u2.real() * h[(b_k + rows_h * maxval) - 1].imag() + -u2.imag() *
                                                h[(b_k + rows_h * maxval) - 1].real();
                                            ba = tst + htmp1 * h[b_k + rows_h * maxval].real();
                                            ab = aa + htmp1 * h[b_k + rows_h * maxval].imag();
                                            h[(b_k + rows_h * maxval) - 1].real(h[(b_k + rows_h * maxval) - 1].real() - ba);
                                            h[(b_k + rows_h * maxval) - 1].imag(h[(b_k + rows_h * maxval) - 1].imag() - ab);
                                            h[b_k + rows_h * maxval].real(h[b_k + rows_h * maxval].real() - ba * v[1].real() - ab * v[1].
                                                imag());
                                            h[b_k + rows_h * maxval].imag(h[b_k + rows_h * maxval].imag() - ba * v[1].imag() + ab * v[1].
                                                real());
                                        }

                                        int i5;
                                        if (b_k + 2 < i + 1) {
                                            i5 = b_k;
                                        }
                                        else {
                                            i5 = i - 1;
                                        }

                                        for (maxval = 0; maxval + 1 <= i5 + 2; ++maxval) {
                                            const auto tst = u2.real() * h[maxval + rows_h * (b_k - 1)].real() - u2.imag() *
                                                h[maxval + rows_h * (b_k - 1)].imag();
                                            const auto aa = u2.real() * h[maxval + rows_h * (b_k - 1)].imag() + u2.imag() *
                                                h[maxval + rows_h * (b_k - 1)].real();
                                            ba = tst + htmp1 * h[maxval + rows_h * b_k].real();
                                            ab = aa + htmp1 * h[maxval + rows_h * b_k].imag();
                                            h[maxval + rows_h * (b_k - 1)].real(h[maxval + rows_h * (b_k - 1)].real() - ba);
                                            h[maxval + rows_h * (b_k - 1)].imag(h[maxval + rows_h * (b_k - 1)].imag() - ab);
                                            h[maxval + rows_h * b_k].real(h[maxval + rows_h * b_k].real() - ba * v[1].real() - ab * -v[1]
                                                .imag());
                                            h[maxval + rows_h * b_k].imag(h[maxval + rows_h * b_k].imag() - ba * -v[1].imag() + ab * v[1]
                                                .real());
                                        }

                                        if ((b_k == m) && (m > k + 1)) {
                                            u2.real(1.0 - u2.real());
                                            u2.imag(0.0 - u2.imag());
                                            ba = common_helpers::rt_hypotd_snf(u2.real(), u2.imag());
                                            if (u2.imag() == 0.0) {
                                                u2.real(u2.real() / ba);
                                                u2.imag(0.0);
                                            }
                                            else if (u2.real() == 0.0) {
                                                u2.real(0.0);
                                                u2.imag(u2.imag() / ba);
                                            }
                                            else {
                                                u2.real(u2.real() / ba);
                                                u2.imag(u2.imag() / ba);
                                            }

                                            auto tst = h[m + rows_h * (m - 1)].real();
                                            htmp1 = h[m + rows_h * (m - 1)].imag();
                                            h[m + rows_h * (m - 1)].real(tst * u2.real() - htmp1 *
                                                -u2.imag());
                                            h[m + rows_h * (m - 1)].imag(tst * -u2.imag() + htmp1 *
                                                u2.real());
                                            if (m + 2 <= i + 1) {
                                                tst = h[(m + rows_h * m) + 1].real();
                                                htmp1 = h[(m + rows_h * m) + 1].imag();
                                                h[(m + rows_h * m) + 1].real(tst * u2.real() - htmp1 *
                                                    u2.imag());
                                                h[(m + rows_h * m) + 1].imag(tst * u2.imag() + htmp1 *
                                                    u2.real());
                                            }

                                            for (maxval = m; maxval <= i + 1; ++maxval) {
                                                if (maxval != m + 1) {
                                                    if (n > maxval) {
                                                        b_xscal(n - maxval, u2, h, maxval + maxval * ldh, ldh);
                                                    }
                                                    std::complex<T> y;
                                                    y.real(u2.real());
                                                    y.imag(-u2.imag());
                                                    xscal(maxval - 1, y, h, 1 + (maxval - 1) * ldh);
                                                }
                                            }
                                        }
                                    }

                                    std::complex<T> u2 = h[i + rows_h * (i - 1)];
                                    if (h[i + rows_h * (i - 1)].imag() != 0.0) {
                                        auto tst = common_helpers::rt_hypotd_snf(h[i + rows_h * (i - 1)].real(), h[i
                                            + rows_h * (i - 1)].imag());
                                        h[i + rows_h * (i - 1)].real(tst);
                                        h[i + rows_h * (i - 1)].imag(0.0);
                                        if (u2.imag() == 0.0) {
                                            u2.real(u2.real() / tst);
                                            u2.imag(0.0);
                                        }
                                        else if (u2.real() == 0.0) {
                                            u2.real(0.0);
                                            u2.imag(u2.imag() / tst);
                                        }
                                        else {
                                            u2.real(u2.real() / tst);
                                            u2.imag(u2.imag() / tst);
                                        }

                                        if (n > i + 1) {
                                            std::complex<T> y;
                                            y.real(u2.real());
                                            y.imag(-u2.imag());
                                            b_xscal((n - i) - 1, y, h, (i + (i + 1) * ldh) + 1, ldh);
                                        }

                                        xscal(i, u2, h, 1 + i * ldh);
                                    }

                                    ++its;
                                }
                            }

                            if (!goto140) {
                                info = i + 1;
                                exitg1 = true;
                            }
                            else {
                                i = L;
                            }
                        }
                    }

                    return info;

                }
                static void b_sqrt(std::complex<T> *x)
                {
                    auto xr = x->real();
                    auto xi = x->imag();
                    decltype(xr) absxr;
                    decltype(xi) absxi;
                    if (xi == 0.0) {
                        if (xr < 0.0) {
                            absxi = 0.0;
                            xr = std::sqrt(-xr);
                        }
                        else {
                            absxi = std::sqrt(xr);
                            xr = 0.0;
                        }
                    }
                    else if (xr == 0.0) {
                        if (xi < 0.0) {
                            absxi = std::sqrt(-xi / 2.0);
                            xr = -absxi;
                        }
                        else {
                            absxi = std::sqrt(xi / 2.0);
                            xr = absxi;
                        }
                    }
                    else if (std::isnan(xr)) {
                        absxi = xr;
                    }
                    else if (std::isnan(xi)) {
                        absxi = xi;
                        xr = xi;
                    }
                    else if (std::isinf(xi)) {
                        absxi = std::abs(xi);
                        xr = xi;
                    }
                    else if (std::isinf(xr)) {
                        if (xr < 0.0) {
                            absxi = 0.0;
                            xr = xi * -xr;
                        }
                        else {
                            absxi = xr;
                            xr = 0.0;
                        }
                    }
                    else {
                        absxr = std::abs(xr);
                        absxi = std::abs(xi);
                        if ((absxr > static_cast<T>(4.4942328371557893E+307)) || (absxi > static_cast<T>(4.4942328371557893E+307)))
                        {
                            absxr *= 0.5;
                            absxi *= 0.5;
                            absxi = common_helpers::rt_hypotd_snf(absxr, absxi);
                            if (absxi > absxr) {
                                absxi = std::sqrt(absxi) * std::sqrt(1.0 + absxr / absxi);
                            }
                            else {
                                absxi = std::sqrt(absxi) * static_cast<T>(1.4142135623730951);
                            }
                        }
                        else {
                            absxi = std::sqrt((common_helpers::rt_hypotd_snf(absxr, absxi) + absxr) * 0.5);
                        }

                        if (xr > 0.0) {
                            xr = 0.5 * (xi / absxi);
                        }
                        else {
                            if (xi < 0.0) {
                                xr = -absxi;
                            }
                            else {
                                xr = absxi;
                            }

                            absxi = 0.5 * (xi / xr);
                        }
                    }

                    x->real(absxi);
                    x->imag(xr);

                }
                static void b_xscal(int n, const std::complex<T> &a, std::complex<T> *x, int ix0, int incx)
                {
                    if (!(incx < 1)) {
                        const auto i6 = ix0 + incx * (n - 1);
                        for (auto k = ix0; k <= i6; k += incx) {
                            const auto x_re = x[k - 1].real();
                            const auto x_im = x[k - 1].imag();
                            x[k - 1].real(a.real() * x_re - a.imag() * x_im);
                            x[k - 1].imag(a.real() * x_im + a.imag() * x_re);

                        }
                    }
                }
                static void xscal(int n, const std::complex<T> &a, std::complex<T> *x, int ix0)
                {
                    const auto i4 = (ix0 + n) - 1;
                    for (auto k = ix0; k <= i4; k++) {
                        const auto x_re = x[k - 1].real();
                        const auto x_im = x[k - 1].imag();
                        x[k - 1].real(a.real() * x_re - a.imag() * x_im);
                        x[k - 1].imag(a.real() * x_im + a.imag() * x_re);
                    }
                }
                static std::complex<T> xzlarfg(std::complex<T> *alpha1, std::complex<T> *x)
                {
                    std::complex<T> tau{ 0, 0 };
                    auto xnorm = common_helpers::rt_hypotd_snf(x->real(), x->imag());
                    if ((xnorm != 0.0) || (alpha1->imag() != 0.0)) {
                        auto beta1 = xdlapy3(alpha1->real(), alpha1->imag(), xnorm);
                        if (alpha1->real() >= 0.0) {
                            beta1 = -beta1;
                        }

                        if (static_cast<T>(std::abs(beta1)) < static_cast<T>(1.0020841800044864E-292)) {
                            auto knt = 0;
                            do {
                                ++knt;
                                x->real(x->real() * static_cast<T>(9.9792015476736E+291));
                                x->imag(x->imag() * static_cast<T>(9.9792015476736E+291));
                                beta1 *= static_cast<T>(9.9792015476736E+291);
                                alpha1->real(alpha1->real() * static_cast<T>(9.9792015476736E+291));
                                alpha1->imag(alpha1->imag() * static_cast<T>(9.9792015476736E+291));
                            } while (!(std::abs(beta1) >= static_cast<T>(1.0020841800044864E-292)));

                            beta1 = xdlapy3(alpha1->real(), alpha1->imag(), common_helpers::rt_hypotd_snf(x->real(), x->imag()));
                            if (alpha1->real() >= 0.0) {
                                beta1 = -beta1;
                            }

                            xnorm = beta1 - alpha1->real();
                            auto ai = 0.0 - alpha1->imag();
                            if (ai == 0.0) {
                                tau.real(xnorm / beta1);
                                tau.imag(0.0);
                            }
                            else if (xnorm == 0.0) {
                                tau.real(0.0);
                                tau.imag(ai / beta1);
                            }
                            else {
                                tau.real(xnorm / beta1);
                                tau.imag(ai / beta1);
                            }

                            std::complex<T> b_alpha1;
                            b_alpha1.real(alpha1->real() - beta1);
                            b_alpha1.imag(alpha1->imag());

                            *alpha1 = recip(b_alpha1);
                            xnorm = alpha1->real();
                            ai = alpha1->imag();
                            const auto x_re = x->real();
                            const auto x_im = x->imag();
                            x->real(xnorm * x_re - ai * x_im);
                            x->imag(xnorm * x_im + ai * x_re);
                            for (auto k = 1; k <= knt; k++) {
                                beta1 *= static_cast<T>(1.0020841800044864E-292);
                            }

                            alpha1->real(beta1);
                            alpha1->imag(0.0);
                        }
                        else {
                            xnorm = beta1 - alpha1->real();
                            auto ai = 0.0 - alpha1->imag();
                            if (ai == 0.0) {
                                tau.real(xnorm / beta1);
                                tau.imag(0.0);
                            }
                            else if (xnorm == 0.0) {
                                tau.real(0.0);
                                tau.imag(ai / beta1);
                            }
                            else {
                                tau.real(xnorm / beta1);
                                tau.imag(ai / beta1);
                            }

                            std::complex<T> b_alpha1;
                            b_alpha1.real(alpha1->real() - beta1);
                            b_alpha1.imag(alpha1->imag());

                            *alpha1 = recip(b_alpha1);
                            xnorm = alpha1->real();
                            ai = alpha1->imag();
                            const auto x_re = x->real();
                            const auto x_im = x->imag();
                            x->real(xnorm * x_re - ai * x_im);
                            x->imag(xnorm * x_im + ai * x_re);
                            alpha1->real(beta1);
                            alpha1->imag(0.0);
                        }
                    }
                    return tau;

                }
                static std::complex<T> recip(std::complex<T> y)
                {
                    auto brm = static_cast<T>(std::abs(y.real()));
                    auto bim = static_cast<T>(std::abs(y.imag()));

                    std::complex<T> z;
                    if (y.imag() == 0.0) {
                        z.real(1.0 / y.real());
                        z.imag(0.0);
                    }
                    else if (y.real() == 0.0) {
                        z.real(0.0);
                        z.imag(-1.0 / y.imag());
                    }
                    else if (brm > bim) {
                        bim = y.imag() / y.real();
                        auto d = y.real() + bim * y.imag();
                        z.real(1.0 / d);
                        z.imag(-bim / d);
                    }
                    else if (brm == bim) {
                        bim = static_cast<T>(0.5);
                        if (y.real() < 0.0) {
                            bim = -static_cast<T>(0.5);
                        }

                        auto d = static_cast<T>(0.5);
                        if (y.imag() < 0.0) {
                            d = -static_cast<T>(0.5);
                        }

                        z.real(bim / brm);
                        z.imag(-d / brm);
                    }
                    else {
                        bim = y.real() / y.imag();
                        T d = y.imag() + bim * y.real();
                        z.real(bim / d);
                        z.imag(-static_cast<T>(1.0) / d);
                    }

                    return z;

                }

                static void xzgeev(int *info, const std::complex<T> *A, int rows_A, int cols_A,
                    std::complex<T> **alpha1, int *size_alpha1,
                    std::complex<T> **beta1, int *size_beta1)
                {
                    int nzcount{ 0 };

                    int numel_A = rows_A * cols_A;
                    std::complex<T> *At = new std::complex<T>[numel_A];
                    for (int jcol = 0; jcol < numel_A; ++jcol) {
                        At[jcol] = A[jcol];
                    }

                    if (*size_alpha1 != rows_A) {
                        *size_alpha1 = rows_A;
                        delete[](*alpha1); (*alpha1) = nullptr;
                        *alpha1 = new std::complex<T>[rows_A];
                    }
                    for (int jcol = 0; jcol < rows_A; ++jcol) {
                        (*alpha1)[jcol].real(0.0);
                        (*alpha1)[jcol].imag(0.0);
                    }

                    if (*size_beta1 != rows_A) {
                        *size_beta1 = rows_A;
                        delete[](*beta1); (*beta1) = nullptr;
                        *beta1 = new std::complex<T>[rows_A];
                    }
                    for (int jcol = 0; jcol < rows_A; ++jcol) {
                        (*beta1)[jcol].real(0.0);
                        (*beta1)[jcol].imag(0.0);
                    }


                    if (!((rows_A == 0) || (cols_A == 0))) {
                        T anrm = 0.0;
                        int jcol = 0;
                        bool exitg1 = false;
                        while ((!exitg1) && (jcol <= rows_A * cols_A - 1)) {
                            T absxk = common_helpers::rt_hypotd_snf(At[jcol].real(), At[jcol].imag());
                            if (std::isnan(absxk)) {
                                anrm = tr7::nan_T<T>;
                                exitg1 = true;
                            }
                            else {
                                if (absxk > anrm) {
                                    anrm = absxk;
                                }

                                ++jcol;
                            }
                        }

                        if (!((!std::isinf(anrm)) && (!std::isnan(anrm)))) {

                            for (jcol = 0; jcol < rows_A; ++jcol) {
                                (*alpha1)[jcol].real(tr7::nan_T<T>);
                                (*alpha1)[jcol].imag(0.0);
                                (*beta1)[jcol].real(tr7::nan_T<T>);
                                (*beta1)[jcol].imag(0.0);
                            }

                        }
                        else {
                            bool ilascl = false;
                            T anrmto = anrm;
                            if ((anrm > 0.0) && (anrm < static_cast<T>(6.7178761075670888E-139))) {
                                anrmto = static_cast<T>(6.7178761075670888E-139);
                                ilascl = true;
                            }
                            else {
                                if (anrm > static_cast<T>(1.4885657073574029E+138)) {
                                    anrmto = static_cast<T>(1.4885657073574029E+138);
                                    ilascl = true;
                                }
                            }

                            if (ilascl) {
                                T absxk = anrm;
                                T ctoc = anrmto;
                                bool notdone = true;
                                while (notdone) {
                                    T cfrom1 = absxk * static_cast<T>(2.0041683600089728E-292);
                                    T cto1 = ctoc / static_cast<T>(4.9896007738368E+291);
                                    T mul;
                                    if ((cfrom1 > ctoc) && (ctoc != 0.0)) {
                                        mul = static_cast<T>(2.0041683600089728E-292);
                                        absxk = cfrom1;
                                    }
                                    else if (cto1 > absxk) {
                                        mul = static_cast<T>(4.9896007738368E+291);
                                        ctoc = cto1;
                                    }
                                    else {
                                        mul = ctoc / absxk;
                                        notdone = false;
                                    }

                                    for (jcol = 0; jcol < rows_A * cols_A; ++jcol) {
                                        At[jcol].real(At[jcol].real() * mul);
                                        At[jcol].imag(At[jcol].imag() * mul);
                                    }
                                }
                            }

                            int ilo = 0;
                            int ihi = rows_A;
                            if (rows_A <= 1) {
                                ihi = 1;
                            }
                            else {
                                int exitg3;
                                do {
                                    exitg3 = 0;
                                    int i = 0;
                                    int j = 0;
                                    bool notdone = false;
                                    int ii = ihi;
                                    exitg1 = false;
                                    while ((!exitg1) && (ii > 0)) {
                                        nzcount = 0;
                                        i = ii;
                                        j = ihi;
                                        jcol = 1;
                                        bool exitg4 = false;
                                        while ((!exitg4) && (jcol <= ihi)) {
                                            T d_At = ((At[(ii + rows_A * (jcol - 1)) - 1].real() != 0.0) ||
                                                (At[(ii + rows_A * (jcol - 1)) - 1].imag() != 0.0));
                                            if (d_At || (ii == jcol)) {
                                                if (nzcount == 0) {
                                                    j = jcol;
                                                    nzcount = 1;
                                                    ++jcol;
                                                }
                                                else {
                                                    nzcount = 2;
                                                    exitg4 = true;
                                                }
                                            }
                                            else {
                                                ++jcol;
                                            }
                                        }

                                        if (nzcount < 2) {
                                            notdone = true;
                                            exitg1 = true;
                                        }
                                        else {
                                            ii--;
                                        }
                                    }

                                    if (!notdone) {
                                        exitg3 = 2;
                                    }
                                    else {
                                        nzcount = rows_A;
                                        if (i != ihi) {
                                            for (jcol = 0; jcol + 1 <= nzcount; ++jcol) {
                                                std::complex<T> atmp = At[(i + rows_A * jcol) - 1];
                                                At[(i + rows_A * jcol) - 1] = At[(ihi +
                                                    rows_A * jcol) - 1];
                                                At[(ihi + rows_A * jcol) - 1] = atmp;
                                            }
                                        }

                                        if (j != ihi) {
                                            for (jcol = 0; jcol + 1 <= ihi; ++jcol) {
                                                std::complex<T> atmp = At[jcol + rows_A * (j - 1)];
                                                At[jcol + rows_A * (j - 1)] = At[jcol +
                                                    rows_A * (ihi - 1)];
                                                At[jcol + rows_A * (ihi - 1)] = atmp;
                                            }
                                        }

                                        --ihi;
                                        if (ihi == 1) {
                                            exitg3 = 1;
                                        }
                                    }
                                } while (exitg3 == 0);

                                if (exitg3 == 1) {
                                }
                                else {
                                    int exitg2;
                                    do {
                                        exitg2 = 0;
                                        int i = 0;
                                        int j = 0;
                                        bool notdone = false;
                                        jcol = ilo + 1;
                                        exitg1 = false;
                                        while ((!exitg1) && (jcol <= ihi)) {
                                            nzcount = 0;
                                            i = ihi;
                                            j = jcol;
                                            int ii = ilo + 1;
                                            bool exitg4 = false;
                                            while ((!exitg4) && (ii <= ihi)) {
                                                T d_At = ((At[(ii + rows_A * (jcol - 1)) - 1].real() != 0.0)
                                                    || (At[(ii + rows_A * (jcol - 1)) - 1].imag() !=
                                                        0.0));
                                                if (d_At || (ii == jcol)) {
                                                    if (nzcount == 0) {
                                                        i = ii;
                                                        nzcount = 1;
                                                        ++ii;
                                                    }
                                                    else {
                                                        nzcount = 2;
                                                        exitg4 = true;
                                                    }
                                                }
                                                else {
                                                    ++ii;
                                                }
                                            }

                                            if (nzcount < 2) {
                                                notdone = true;
                                                exitg1 = true;
                                            }
                                            else {
                                                ++jcol;
                                            }
                                        }

                                        if (!notdone) {
                                            exitg2 = 1;
                                        }
                                        else {
                                            nzcount = rows_A;
                                            if (i != ilo + 1) {
                                                for (jcol = ilo; jcol + 1 <= nzcount; ++jcol) {
                                                    std::complex<T> atmp = At[(i + rows_A * jcol) - 1];
                                                    At[(i + rows_A * jcol) - 1] = At[ilo +
                                                        rows_A * jcol];
                                                    At[ilo + rows_A * jcol] = atmp;
                                                }
                                            }

                                            if (j != ilo + 1) {
                                                for (jcol = 0; jcol + 1 <= ihi; jcol++) {
                                                    std::complex<T> atmp = At[jcol + rows_A * (j - 1)];
                                                    At[jcol + rows_A * (j - 1)] = At[jcol +
                                                        rows_A * ilo];
                                                    At[jcol + rows_A * ilo] = atmp;
                                                }
                                            }

                                            ++ilo;
                                            if (ilo + 1 == ihi) {
                                                exitg2 = 1;
                                            }
                                        }
                                    } while (exitg2 == 0);
                                }
                            }

                            nzcount = rows_A;
                            if ((!(rows_A <= 1)) && (!(ihi < ilo + 3))) {
                                for (jcol = ilo; jcol + 1 < ihi - 1; ++jcol) {
                                    for (int ii = ihi - 1; ii + 1 > jcol + 2; --ii) {
                                        std::complex<T> b_At = At[(ii + rows_A * jcol) - 1];
                                        std::complex<T> c_At = At[ii + rows_A * jcol];
                                        T c;
                                        std::complex<T> atmp;
                                        xzlartg(b_At, c_At, &c, &atmp, &At[(ii + rows_A * jcol) -
                                            1]);
                                        At[ii + rows_A * jcol].real(0.0);
                                        At[ii + rows_A * jcol].imag(0.0);
                                        for (int j = jcol + 1; j + 1 <= nzcount; ++j) {
                                            T absxk = atmp.real() * At[ii + rows_A * j].real() - atmp.imag() *
                                                At[ii + rows_A * j].imag();
                                            T ctoc = atmp.real() * At[ii + rows_A * j].imag() + atmp.imag() *
                                                At[ii + rows_A * j].real();
                                            T stemp_re = c * At[(ii + rows_A * j) - 1].real() + absxk;
                                            absxk = c * At[(ii + rows_A * j) - 1].imag() + ctoc;
                                            ctoc = At[(ii + rows_A * j) - 1].real();
                                            T cfrom1 = At[(ii + rows_A * j) - 1].imag();
                                            T cto1 = At[(ii + rows_A * j) - 1].imag();
                                            T mul = At[(ii + rows_A * j) - 1].real();
                                            At[ii + rows_A * j].real(c * At[ii + rows_A *
                                                j].real() - (atmp.real() * ctoc + atmp.imag() * cfrom1));
                                            At[ii + rows_A * j].imag(c * At[ii + rows_A *
                                                j].imag() - (atmp.real() * cto1 - atmp.imag() * mul));
                                            At[(ii + rows_A * j) - 1].real(stemp_re);
                                            At[(ii + rows_A * j) - 1].imag(absxk);
                                        }

                                        atmp.real(-atmp.real());
                                        atmp.imag(-atmp.imag());
                                        for (int i = 0; i + 1 <= ihi; ++i) {
                                            T absxk = atmp.real() * At[i + rows_A * (ii - 1)].real() -
                                                atmp.imag() * At[i + rows_A * (ii - 1)].imag();
                                            T ctoc = atmp.real() * At[i + rows_A * (ii - 1)].imag() + atmp.imag()
                                                * At[i + rows_A * (ii - 1)].real();
                                            T stemp_re = c * At[i + rows_A * ii].real() + absxk;
                                            absxk = c * At[i + rows_A * ii].imag() + ctoc;
                                            ctoc = At[i + rows_A * ii].real();
                                            T cfrom1 = At[i + rows_A * ii].imag();
                                            T cto1 = At[i + rows_A * ii].imag();
                                            T mul = At[i + rows_A * ii].real();
                                            At[i + rows_A * (ii - 1)].real(c * At[i +
                                                rows_A * (ii - 1)].real() - (atmp.real() * ctoc + atmp.imag() * cfrom1));
                                            At[i + rows_A * (ii - 1)].imag(c * At[i +
                                                rows_A * (ii - 1)].imag() - (atmp.real() * cto1 - atmp.imag() * mul));
                                            At[i + rows_A * ii].real(stemp_re);
                                            At[i + rows_A * ii].imag(absxk);
                                        }
                                    }
                                }
                            }

                            xzhgeqz(At, rows_A, cols_A,
                                ilo + 1, ihi, &nzcount,
                                alpha1, size_alpha1,
                                beta1, size_beta1);
                            if ((nzcount == 0) && ilascl) {
                                bool notdone = true;
                                while (notdone) {
                                    T cfrom1 = anrmto * static_cast<T>(2.0041683600089728E-292);
                                    T cto1 = anrm / static_cast<T>(4.9896007738368E+291);
                                    T mul;
                                    if ((cfrom1 > anrm) && (anrm != 0.0)) {
                                        mul = static_cast<T>(2.0041683600089728E-292);
                                        anrmto = cfrom1;
                                    }
                                    else if (cto1 > anrmto) {
                                        mul = static_cast<T>(4.9896007738368E+291);
                                        anrm = cto1;
                                    }
                                    else {
                                        mul = anrm / anrmto;
                                        notdone = false;
                                    }

                                    for (jcol = 0; jcol < *size_alpha1; jcol++) {
                                        (*alpha1)[jcol].real((*alpha1)[jcol].real() * mul);
                                        (*alpha1)[jcol].imag((*alpha1)[jcol].imag() * mul);
                                    }
                                }
                            }
                        }
                    }

                    delete[] At; At = nullptr;
                    *info = nzcount;

                }
                static T xzlanhs(const std::complex<T> *A, int ilo, int ihi, int rows_A)
                {
                    auto f = static_cast<T>(0);
                    if (!(ilo > ihi)) {
                        auto scale = static_cast<T>(0);
                        auto sumsq = static_cast<T>(0);
                        bool firstNonZero = true;
                        for (auto j = ilo; j <= ihi; ++j) {
                            auto i1 = j + 1;
                            if (ihi < j + 1) {
                                i1 = ihi;
                            }

                            for (auto i = ilo; i <= i1; ++i) {
                                auto reAij = A[(i + rows_A * (j - 1)) - 1].real();
                                auto imAij = A[(i + rows_A * (j - 1)) - 1].imag();
                                if (reAij != 0.0) {
                                    reAij = static_cast<T>(std::abs(reAij));
                                    if (firstNonZero) {
                                        sumsq = static_cast<T>(1.0);
                                        scale = reAij;
                                        firstNonZero = false;
                                    }
                                    else if (scale < reAij) {
                                        const auto temp2 = scale / reAij;
                                        sumsq = static_cast<T>(1.0) + sumsq * temp2 * temp2;
                                        scale = reAij;
                                    }
                                    else {
                                        const auto temp2 = reAij / scale;
                                        sumsq += temp2 * temp2;
                                    }
                                }

                                if (imAij != 0.0) {
                                    reAij = static_cast<T>(std::abs(imAij));
                                    if (firstNonZero) {
                                        sumsq = static_cast<T>(1.0);
                                        scale = reAij;
                                        firstNonZero = false;
                                    }
                                    else if (scale < reAij) {
                                        const auto temp2 = scale / reAij;
                                        sumsq = static_cast<T>(1.0) + sumsq * temp2 * temp2;
                                        scale = reAij;
                                    }
                                    else {
                                        const auto temp2 = reAij / scale;
                                        sumsq += temp2 * temp2;
                                    }
                                }
                            }
                        }
                        f = scale * std::sqrt(sumsq);
                    }

                    return f;
                }
                static void xzhgeqz(const std::complex<T> *A, int rows_A, int cols_A,
                    int ilo, int ihi, int *info,
                    std::complex<T> **alpha1, int *size_alpha1,
                    std::complex<T> **beta1, int *size_beta1)
                {
                    int jp1 = rows_A * cols_A;
                    T c;
                    int ilast = 0;
                    std::complex<T> *b_A = new std::complex<T>[jp1];
                    for (int jm1 = 0; jm1 < jp1; ++jm1) {
                        b_A[jm1] = A[jm1];
                    }

                    int b_info = -1;
                    if ((rows_A == 1) && (cols_A == 1)) {
                        ihi = 1;
                    }

                    if (*size_alpha1 != rows_A) {
                        *size_alpha1 = rows_A;
                        delete[](*alpha1); (*alpha1) = nullptr;
                        *alpha1 = new std::complex<T>[rows_A];
                    }
                    for (int jm1 = 0; jm1 < rows_A; ++jm1) {
                        (*alpha1)[jm1].real(0.);
                        (*alpha1)[jm1].imag(0.);
                    }

                    if (*size_beta1 != rows_A) {
                        *size_beta1 = rows_A;
                        delete[](*beta1); (*beta1) = nullptr;
                        *beta1 = new std::complex<T>[rows_A];
                    }
                    for (int jm1 = 0; jm1 < rows_A; ++jm1) {
                        (*beta1)[jm1].real(1.);
                        (*beta1)[jm1].imag(0.);
                    }

                    std::complex<T> shift;
                    T eshift_re = 0.0;
                    T eshift_im = 0.0;
                    std::complex<T> ctemp;
                    ctemp.real(0.0);
                    ctemp.imag(0.0);
                    T anorm = xzlanhs(A, ilo, ihi, rows_A);
                    T temp = static_cast<T>(2.2204460492503131E-16) * anorm;
                    T b_atol = static_cast<T>(2.2250738585072014E-308);
                    if (temp > static_cast<T>(2.2250738585072014E-308)) {
                        b_atol = temp;
                    }
                    temp = static_cast<T>(2.2250738585072014E-308);
                    if (anorm > static_cast<T>(2.2250738585072014E-308)) {
                        temp = anorm;
                    }

                    T ascale = 1.0 / temp;
                    T bscale = 1.0 / std::sqrt(rows_A);
                    bool failed = true;
                    for (int j = ihi; j + 1 <= rows_A; ++j) {
                        (*alpha1)[j] = A[j + rows_A * j];
                    }

                    bool guard1 = false;
                    bool guard2 = false;
                    if (ihi >= ilo) {
                        int ifirst = ilo;
                        int istart = ilo;
                        ilast = ihi - 1;
                        int ilastm1 = ihi - 2;
                        int ifrstm = ilo;
                        int ilastm = ihi;
                        int iiter = 0;
                        bool goto60 = false;
                        bool goto70 = false;
                        bool goto90 = false;
                        int jiter = 1;
                        int exitg1;
                        do {
                            exitg1 = 0;
                            if (jiter <= 30 * ((ihi - ilo) + 1)) {
                                if (ilast + 1 == ilo) {
                                    goto60 = true;
                                }
                                else if (std::abs(b_A[ilast + rows_A * ilastm1].real()) + std::abs
                                (b_A[ilast + rows_A * ilastm1].imag()) <= b_atol) {
                                    b_A[ilast + rows_A * ilastm1].real(0.0);
                                    b_A[ilast + rows_A * ilastm1].imag(0.0);
                                    goto60 = true;
                                }
                                else {
                                    int j = ilastm1;
                                    bool exitg2 = false;
                                    bool ilazro;
                                    while ((!exitg2) && (j + 1 >= ilo)) {
                                        if (j + 1 == ilo) {
                                            ilazro = true;
                                        }
                                        else if (std::abs(b_A[j + rows_A * (j - 1)].real()) + std::abs
                                        (b_A[j + rows_A * (j - 1)].imag()) <= b_atol) {
                                            b_A[j + rows_A * (j - 1)].real(0.0);
                                            b_A[j + rows_A * (j - 1)].imag(0.0);
                                            ilazro = true;
                                        }
                                        else {
                                            ilazro = false;
                                        }

                                        if (ilazro) {
                                            ifirst = j + 1;
                                            goto70 = true;
                                            exitg2 = true;
                                        }
                                        else {
                                            --j;
                                        }
                                    }
                                }

                                bool ilazro;
                                if (goto60 || goto70) {
                                    ilazro = true;
                                }
                                else {
                                    ilazro = false;
                                }

                                if (!ilazro) {
                                    for (int jm1 = 0; jm1 < *size_alpha1; ++jm1) {
                                        (*alpha1)[jm1].real(tr7::nan_T<T>);
                                        (*alpha1)[jm1].imag(0.0);
                                    }
                                    for (int jm1 = 0; jm1 < *size_beta1; jm1++) {
                                        (*beta1)[jm1].real(tr7::nan_T<T>);
                                        (*beta1)[jm1].imag(0.0);
                                    }

                                    b_info = 0;
                                    exitg1 = 1;
                                }
                                else if (goto60) {
                                    goto60 = false;
                                    (*alpha1)[ilast] = b_A[ilast + rows_A * ilast];
                                    ilast = ilastm1;
                                    --ilastm1;
                                    if (ilast + 1 < ilo) {
                                        failed = false;
                                        guard2 = true;
                                        exitg1 = 1;
                                    }
                                    else {
                                        iiter = 0;
                                        eshift_re = 0.0;
                                        eshift_im = 0.0;
                                        ilastm = ilast + 1;
                                        if (ifrstm > ilast + 1) {
                                            ifrstm = ilo;
                                        }

                                        ++jiter;
                                    }
                                }
                                else {
                                    if (goto70) {
                                        goto70 = false;
                                        iiter++;
                                        ifrstm = ifirst;
                                        if (iiter - iiter / 10 * 10 != 0) {
                                            anorm = ascale * b_A[ilastm1 + rows_A * ilastm1].real();
                                            temp = ascale * b_A[ilastm1 + rows_A * ilastm1].imag();
                                            if (temp == 0.0) {
                                                shift.real(anorm / bscale);
                                                shift.imag(0.0);
                                            }
                                            else if (anorm == 0.0) {
                                                shift.real(0.0);
                                                shift.imag(temp / bscale);
                                            }
                                            else {
                                                shift.real(anorm / bscale);
                                                shift.imag(temp / bscale);
                                            }

                                            anorm = ascale * b_A[ilast + rows_A * ilast].real();
                                            temp = ascale * b_A[ilast + rows_A * ilast].imag();
                                            T ad22_re;
                                            T ad22_im;
                                            if (temp == 0.0) {
                                                ad22_re = anorm / bscale;
                                                ad22_im = 0.0;
                                            }
                                            else if (anorm == 0.0) {
                                                ad22_re = 0.0;
                                                ad22_im = temp / bscale;
                                            }
                                            else {
                                                ad22_re = anorm / bscale;
                                                ad22_im = temp / bscale;
                                            }

                                            T t1_re = 0.5 * (shift.real() + ad22_re);
                                            T t1_im = 0.5 * (shift.imag() + ad22_im);
                                            anorm = ascale * b_A[ilastm1 + rows_A * ilast].real();
                                            temp = ascale * b_A[ilastm1 + rows_A * ilast].imag();
                                            T ascale_re;
                                            if (temp == 0.0) {
                                                ascale_re = anorm / bscale;
                                                c = 0.0;
                                            }
                                            else if (anorm == 0.0) {
                                                ascale_re = 0.0;
                                                c = temp / bscale;
                                            }
                                            else {
                                                ascale_re = anorm / bscale;
                                                c = temp / bscale;
                                            }

                                            anorm = ascale * b_A[ilast + rows_A * ilastm1].real();
                                            temp = ascale * b_A[ilast + rows_A * ilastm1].imag();
                                            T tempr;
                                            if (temp == 0.0) {
                                                tempr = anorm / bscale;
                                                anorm = 0.0;
                                            }
                                            else if (anorm == 0.0) {
                                                tempr = 0.0;
                                                anorm = temp / bscale;
                                            }
                                            else {
                                                tempr = anorm / bscale;
                                                anorm = temp / bscale;
                                            }

                                            temp = shift.real() * ad22_im + shift.imag() * ad22_re;
                                            shift.real(((t1_re * t1_re - t1_im * t1_im) + (ascale_re * tempr -
                                                c * anorm)) - (shift.real() * ad22_re - shift.imag() * ad22_im));
                                            shift.imag(((t1_re * t1_im + t1_im * t1_re) + (ascale_re * anorm +
                                                c * tempr)) - temp);
                                            b_sqrt(&shift);
                                            if ((t1_re - ad22_re) * shift.real() + (t1_im - ad22_im) * shift.imag() <=
                                                0.0) {
                                                shift.real(shift.real() + t1_re);
                                                shift.imag(shift.imag() + t1_im);
                                            }
                                            else {
                                                shift.real(t1_re - shift.real());
                                                shift.imag(t1_im - shift.imag());
                                            }
                                        }
                                        else {
                                            anorm = ascale * b_A[ilast + rows_A * ilastm1].real();
                                            temp = ascale * b_A[ilast + rows_A * ilastm1].imag();
                                            T ascale_re;
                                            if (temp == 0.0) {
                                                ascale_re = anorm / bscale;
                                                c = 0.0;
                                            }
                                            else if (anorm == 0.0) {
                                                ascale_re = 0.0;
                                                c = temp / bscale;
                                            }
                                            else {
                                                ascale_re = anorm / bscale;
                                                c = temp / bscale;
                                            }

                                            eshift_re += ascale_re;
                                            eshift_im += c;
                                            shift.real(eshift_re);
                                            shift.imag(eshift_im);
                                        }

                                        int j = ilastm1;
                                        jp1 = ilastm1 + 1;
                                        bool exitg2 = false;
                                        while ((!exitg2) && (j + 1 > ifirst)) {
                                            istart = j + 1;
                                            ctemp.real(ascale * b_A[j + rows_A * j].real() - shift.real() *
                                                bscale);
                                            ctemp.imag(ascale * b_A[j + rows_A * j].imag() - shift.imag() *
                                                bscale);
                                            temp = std::abs(ctemp.real()) + std::abs(ctemp.imag());
                                            anorm = ascale * (std::abs(b_A[jp1 + rows_A * j].real()) +
                                                std::abs(b_A[jp1 + rows_A * j].imag()));
                                            T tempr = temp;
                                            if (anorm > temp) {
                                                tempr = anorm;
                                            }

                                            if ((tempr < 1.0) && (tempr != 0.0)) {
                                                temp /= tempr;
                                                anorm /= tempr;
                                            }

                                            if ((std::abs(b_A[j + rows_A * (j - 1)].real()) + std::abs
                                            (b_A[j + rows_A * (j - 1)].imag())) * anorm <= temp *
                                                b_atol) {
                                                goto90 = true;
                                                exitg2 = true;
                                            }
                                            else {
                                                jp1 = j;
                                                --j;
                                            }
                                        }

                                        if (!goto90) {
                                            istart = ifirst;
                                            ctemp.real(ascale * b_A[(ifirst + rows_A * (ifirst - 1))
                                                - 1].real() - shift.real() * bscale);
                                            ctemp.imag(ascale * b_A[(ifirst + rows_A * (ifirst - 1))
                                                - 1].imag() - shift.imag() * bscale);
                                            goto90 = true;
                                        }
                                    }

                                    if (goto90) {
                                        goto90 = false;
                                        std::complex<T> b_ascale;
                                        b_ascale.real(ascale * b_A[istart + rows_A * (istart - 1)]
                                            .real());
                                        b_ascale.imag(ascale * b_A[istart + rows_A * (istart - 1)]
                                            .imag());
                                        b_xzlartg(ctemp, b_ascale, &c, &shift);
                                        int j = istart;
                                        int jm1 = istart - 2;
                                        while (j < ilast + 1) {
                                            if (j > istart) {
                                                b_ascale = b_A[(j + rows_A * jm1) - 1];
                                                std::complex<T> c_A = b_A[j + rows_A * jm1];
                                                xzlartg(b_ascale, c_A, &c, &shift, &b_A[(j + rows_A *
                                                    jm1) - 1]);
                                                b_A[j + rows_A * jm1].real(0.0);
                                                b_A[j + rows_A * jm1].imag(0.0);
                                            }

                                            for (jp1 = j - 1; jp1 + 1 <= ilastm; ++jp1) {
                                                anorm = shift.real() * b_A[j + rows_A * jp1].real() -
                                                    shift.imag() * b_A[j + rows_A * jp1].imag();
                                                temp = shift.real() * b_A[j + rows_A * jp1].imag() +
                                                    shift.imag() * b_A[j + rows_A * jp1].real();
                                                T ad22_re = c * b_A[(j + rows_A * jp1) - 1].real() + anorm;
                                                T ad22_im = c * b_A[(j + rows_A * jp1) - 1].imag() + temp;
                                                anorm = b_A[(j + rows_A * jp1) - 1].real();
                                                temp = b_A[(j + rows_A * jp1) - 1].imag();
                                                T tempr = b_A[(j + rows_A * jp1) - 1].imag();
                                                T ascale_re = b_A[(j + rows_A * jp1) - 1].real();
                                                b_A[j + rows_A * jp1].real(c * b_A[j +
                                                    rows_A * jp1].real() - (shift.real() * anorm + shift.imag() * temp));
                                                b_A[j + rows_A * jp1].imag(c * b_A[j +
                                                    rows_A * jp1].imag() - (shift.real() * tempr - shift.imag() *
                                                        ascale_re));
                                                b_A[(j + rows_A * jp1) - 1].real(ad22_re);
                                                b_A[(j + rows_A * jp1) - 1].imag(ad22_im);
                                            }

                                            shift.real(-shift.real());
                                            shift.imag(-shift.imag());
                                            jp1 = j;
                                            if (ilast + 1 < j + 2) {
                                                jp1 = ilast - 1;
                                            }

                                            for (jm1 = ifrstm - 1; jm1 + 1 <= jp1 + 2; ++jm1) {
                                                anorm = shift.real() * b_A[jm1 + rows_A * (j - 1)].real() -
                                                    shift.imag() * b_A[jm1 + rows_A * (j - 1)].imag();
                                                temp = shift.real() * b_A[jm1 + rows_A * (j - 1)].imag() +
                                                    shift.imag() * b_A[jm1 + rows_A * (j - 1)].real();
                                                T ad22_re = c * b_A[jm1 + rows_A * j].real() + anorm;
                                                T ad22_im = c * b_A[jm1 + rows_A * j].imag() + temp;
                                                anorm = b_A[jm1 + rows_A * j].real();
                                                temp = b_A[jm1 + rows_A * j].imag();
                                                T tempr = b_A[jm1 + rows_A * j].imag();
                                                T ascale_re = b_A[jm1 + rows_A * j].real();
                                                b_A[jm1 + rows_A * (j - 1)].real(c * b_A[jm1 +
                                                    rows_A * (j - 1)].real() - (shift.real() * anorm + shift.imag() *
                                                        temp));
                                                b_A[jm1 + rows_A * (j - 1)].imag(c * b_A[jm1 +
                                                    rows_A * (j - 1)].imag() - (shift.real() * tempr - shift.imag() *
                                                        ascale_re));
                                                b_A[jm1 + rows_A * j].real(ad22_re);
                                                b_A[jm1 + rows_A * j].imag(ad22_im);
                                            }

                                            jm1 = j - 1;
                                            ++j;
                                        }
                                    }

                                    jiter++;
                                }
                            }
                            else {
                                guard2 = true;
                                exitg1 = 1;
                            }
                        } while (exitg1 == 0);
                    }
                    else {
                        guard1 = true;
                    }

                    if (guard2) {
                        if (failed) {
                            b_info = ilast;
                            for (jp1 = 0; jp1 + 1 <= ilast + 1; ++jp1) {
                                (*alpha1)[jp1].real(tr7::nan_T<T>);
                                (*alpha1)[jp1].imag(0.0);
                                (*beta1)[jp1].real(tr7::nan_T<T>);
                                (*beta1)[jp1].imag(0.0);
                            }
                        }
                        else {
                            guard1 = true;
                        }
                    }

                    if (guard1) {
                        for (int j = 0; j + 1 < ilo; ++j) {
                            (*alpha1)[j] = b_A[j + rows_A * j];
                        }
                    }

                    delete[] b_A; b_A = nullptr;
                    *info = b_info + 1;

                }
                static void b_xzlartg(const std::complex<T> f, const std::complex<T> g, T *cs, std::complex<T> *sn)
                {
                    T scale = std::abs(f.real());
                    T f2s = std::abs(f.imag());
                    if (f2s > scale) {
                        scale = f2s;
                    }

                    T x = std::abs(g.real());
                    f2s = std::abs(g.imag());
                    if (f2s > x) {
                        x = f2s;
                    }

                    if (x > scale) {
                        scale = x;
                    }

                    T fs_re = f.real();
                    T fs_im = f.imag();
                    T gs_re = g.real();
                    T gs_im = g.imag();
                    bool guard1 = false;
                    if (scale >= static_cast<T>(7.4428285367870146E+137)) {
                        do {
                            fs_re *= static_cast<T>(1.3435752215134178E-138);
                            fs_im *= static_cast<T>(1.3435752215134178E-138);
                            gs_re *= static_cast<T>(1.3435752215134178E-138);
                            gs_im *= static_cast<T>(1.3435752215134178E-138);
                            scale *= static_cast<T>(1.3435752215134178E-138);
                        } while (!(scale < static_cast<T>(7.4428285367870146E+137)));

                        guard1 = true;
                    }
                    else if (scale <= static_cast<T>(1.3435752215134178E-138)) {
                        if ((g.real() == 0.0) && (g.imag() == 0.0)) {
                            *cs = 1.0;
                            sn->real(0.0);
                            sn->imag(0.0);
                        }
                        else {
                            do {
                                fs_re *= static_cast<T>(7.4428285367870146E+137);
                                fs_im *= static_cast<T>(7.4428285367870146E+137);
                                gs_re *= static_cast<T>(7.4428285367870146E+137);
                                gs_im *= static_cast<T>(7.4428285367870146E+137);
                                scale *= static_cast<T>(7.4428285367870146E+137);
                            } while (!(scale > static_cast<T>(1.3435752215134178E-138)));

                            guard1 = true;
                        }
                    }
                    else {
                        guard1 = true;
                    }

                    if (guard1) {
                        scale = fs_re * fs_re + fs_im * fs_im;
                        T g2 = gs_re * gs_re + gs_im * gs_im;
                        x = g2;
                        if (1.0 > g2) {
                            x = 1.0;
                        }

                        if (scale <= x * static_cast<T>(2.0041683600089728E-292)) {
                            if ((f.real() == 0.0) && (f.imag() == 0.0)) {
                                *cs = 0.0;
                                g2 = common_helpers::rt_hypotd_snf(gs_re, gs_im);
                                sn->real(gs_re / g2);
                                sn->imag(-gs_im / g2);
                            }
                            else {
                                T g2s = std::sqrt(g2);
                                *cs = common_helpers::rt_hypotd_snf(fs_re, fs_im) / g2s;
                                x = std::abs(f.real());
                                f2s = std::abs(f.imag());
                                if (f2s > x) {
                                    x = f2s;
                                }

                                if (x > 1.0) {
                                    g2 = common_helpers::rt_hypotd_snf(f.real(), f.imag());
                                    fs_re = f.real() / g2;
                                    fs_im = f.imag() / g2;
                                }
                                else {
                                    scale = static_cast<T>(7.4428285367870146E+137) * f.real();
                                    f2s = static_cast<T>(7.4428285367870146E+137) * f.imag();
                                    g2 = common_helpers::rt_hypotd_snf(scale, f2s);
                                    fs_re = scale / g2;
                                    fs_im = f2s / g2;
                                }

                                gs_re /= g2s;
                                gs_im = -gs_im / g2s;
                                sn->real(fs_re * gs_re - fs_im * gs_im);
                                sn->imag(fs_re * gs_im + fs_im * gs_re);
                            }
                        }
                        else {
                            f2s = std::sqrt(1.0 + g2 / scale);
                            fs_re *= f2s;
                            fs_im *= f2s;
                            *cs = 1.0 / f2s;
                            g2 += scale;
                            fs_re /= g2;
                            fs_im /= g2;
                            sn->real(fs_re * gs_re - fs_im * -gs_im);
                            sn->imag(fs_re * -gs_im + fs_im * gs_re);
                        }
                    }

                }
                static void xzlartg(const std::complex<T> f, const std::complex<T> g, T *cs, std::complex<T> *sn, std::complex<T> *r)
                {
                    T scale = std::abs(f.real());
                    T f2s = std::abs(f.imag());
                    if (f2s > scale) {
                        scale = f2s;
                    }

                    T x = std::abs(g.real());
                    f2s = std::abs(g.imag());
                    if (f2s > x) {
                        x = f2s;
                    }

                    if (x > scale) {
                        scale = x;
                    }

                    T fs_re = f.real();
                    T fs_im = f.imag();
                    T gs_re = g.real();
                    T gs_im = g.imag();
                    int count = 0;
                    int rescaledir = 0;
                    bool guard1 = false;
                    if (scale >= static_cast<T>(7.4428285367870146E+137)) {
                        do {
                            ++count;
                            fs_re *= static_cast<T>(1.3435752215134178E-138);
                            fs_im *= static_cast<T>(1.3435752215134178E-138);
                            gs_re *= static_cast<T>(1.3435752215134178E-138);
                            gs_im *= static_cast<T>(1.3435752215134178E-138);
                            scale *= static_cast<T>(1.3435752215134178E-138);
                        } while (!(scale < static_cast<T>(7.4428285367870146E+137)));

                        rescaledir = 1;
                        guard1 = true;
                    }
                    else if (scale <= static_cast<T>(1.3435752215134178E-138)) {
                        if ((g.real() == 0.0) && (g.imag() == 0.0)) {
                            *cs = 1.0;
                            sn->real(0.0);
                            sn->imag(0.0);
                            *r = f;
                        }
                        else {
                            do {
                                ++count;
                                fs_re *= static_cast<T>(7.4428285367870146E+137);
                                fs_im *= static_cast<T>(7.4428285367870146E+137);
                                gs_re *= static_cast<T>(7.4428285367870146E+137);
                                gs_im *= static_cast<T>(7.4428285367870146E+137);
                                scale *= static_cast<T>(7.4428285367870146E+137);
                            } while (!(scale > static_cast<T>(1.3435752215134178E-138)));

                            rescaledir = -1;
                            guard1 = true;
                        }
                    }
                    else {
                        guard1 = true;
                    }

                    if (guard1) {
                        scale = fs_re * fs_re + fs_im * fs_im;
                        T g2 = gs_re * gs_re + gs_im * gs_im;
                        x = g2;
                        if (static_cast<T>(1.0) > g2) {
                            x = static_cast<T>(1.0);
                        }

                        if (scale <= x * static_cast<T>(2.0041683600089728E-292)) {
                            if ((f.real() == 0.0) && (f.imag() == 0.0)) {
                                *cs = 0.0;
                                r->real(common_helpers::rt_hypotd_snf(g.real(), g.imag()));
                                r->imag(0.0);
                                g2 = common_helpers::rt_hypotd_snf(gs_re, gs_im);
                                sn->real(gs_re / g2);
                                sn->imag(-gs_im / g2);
                            }
                            else {
                                T g2s = std::sqrt(g2);
                                *cs = common_helpers::rt_hypotd_snf(fs_re, fs_im) / g2s;
                                x = std::abs(f.real());
                                f2s = std::abs(f.imag());
                                if (f2s > x) {
                                    x = f2s;
                                }

                                if (x > static_cast<T>(1.0)) {
                                    g2 = common_helpers::rt_hypotd_snf(f.real(), f.imag());
                                    fs_re = f.real() / g2;
                                    fs_im = f.imag() / g2;
                                }
                                else {
                                    scale = static_cast<T>(7.4428285367870146E+137) * f.real();
                                    f2s = static_cast<T>(7.4428285367870146E+137) * f.imag();
                                    g2 = common_helpers::rt_hypotd_snf(scale, f2s);
                                    fs_re = scale / g2;
                                    fs_im = f2s / g2;
                                }

                                gs_re /= g2s;
                                gs_im = -gs_im / g2s;
                                sn->real(fs_re * gs_re - fs_im * gs_im);
                                sn->imag(fs_re * gs_im + fs_im * gs_re);
                                r->real(*cs * f.real() + (sn->real() * g.real() - sn->imag() * g.imag()));
                                r->imag(*cs * f.imag() + (sn->real() * g.imag() + sn->imag() * g.real()));
                            }
                        }
                        else {
                            f2s = std::sqrt(1.0 + g2 / scale);
                            r->real(f2s * fs_re);
                            r->imag(f2s * fs_im);
                            *cs = 1.0 / f2s;
                            g2 += scale;
                            scale = r->real() / g2;
                            f2s = r->imag() / g2;
                            sn->real(scale * gs_re - f2s * -gs_im);
                            sn->imag(scale * -gs_im + f2s * gs_re);
                            if (rescaledir > 0) {
                                for (rescaledir = 1; rescaledir <= count; ++rescaledir) {
                                    r->real(r->real() * static_cast<T>(7.4428285367870146E+137));
                                    r->imag(r->imag() * static_cast<T>(7.4428285367870146E+137));
                                }
                            }
                            else {
                                if (rescaledir < 0) {
                                    for (rescaledir = 1; rescaledir <= count; ++rescaledir) {
                                        r->real(r->real() * static_cast<T>(1.3435752215134178E-138));
                                        r->imag(r->imag() * static_cast<T>(1.3435752215134178E-138));
                                    }
                                }
                            }
                        }
                    }
                }


            };


        };

        template<typename T>
        const T Linear_algebra_helpers<T>::qrsolve_helpers::TOL3Z = static_cast<T>(2.2204460492503131E-16);
        template<typename T>
        const T Linear_algebra_helpers<T>::qrsolve_helpers::SMALLNUM = static_cast<T>(1.0020841800044864E-292);
        template<typename T>
        const T Linear_algebra_helpers<T>::qrsolve_helpers::BIGNUM = static_cast<T>(9.9792015476736E+291);
        template<typename T>
        const T Linear_algebra_helpers<T>::qrsolve_helpers::SMALLSCALE = static_cast<T>(3.3121686421112381E-170);
        template<typename T>
        const T Linear_algebra_helpers<T>::qrsolve_helpers::SQRT2 = static_cast<T>(1.4142135623730951);


        //
        // Extra handy subroutines to work with column-major matrices
        //

        template<typename V>
        inline void fliplr(V &m, std::size_t rows, std::size_t cols)
        {
            // flips a col-major matrix along its columns
            const auto colsdiv2_floor = cols >> 1;
            for (auto i = 0u; i < rows; ++i) {
                for (auto k = 0u; k < colsdiv2_floor; ++k) {
                    auto &ma = m[i + k * rows];
                    auto &mb = m[i + (cols - k - 1) * rows];
                    const auto tmp = ma;
                    ma = mb;
                    mb = tmp;
                }
            }
        }

        template<typename V>
        inline void flipud(V &m, std::size_t rows, std::size_t cols)
        {
            // flips a col-major matrix along its rows
            const auto rowsdiv2_floor = rows >> 1;
            for (auto j = 0u; j < cols; ++j) {
                const auto offset = j * rows;
                for (auto k = 0u; k < rowsdiv2_floor; ++k) {
                    auto &ma = m[offset + k];
                    auto &mb = m[offset + (rows - k - 1)];
                    const auto tmp = ma;
                    ma = mb;
                    mb = tmp;
                }
            }
        }

        template<typename V>
        inline void transpose(V &m, std::size_t rows, std::size_t cols)
        {
            // subroutine version of a col-major matrix transpose
            auto work = V(rows * cols);
            for (auto i = 0u; i < rows; ++i) {
                for (auto j = 0u; j < cols; ++j) {
                    work[j + cols * i] = m[i + rows * j];
                }
            }
            m = std::move(work);
        }

        template<typename T, std::size_t N>
        inline void transpose(std::array<T, N> &m, std::size_t rows, std::size_t cols)
        {
            // subroutine version of a col-major matrix transpose
            std::array<T, N> work;
            for (auto i = 0u; i < rows; ++i) {
                for (auto j = 0u; j < cols; ++j) {
                    work[j + cols * i] = m[i + rows * j];
                }
            }
            m = std::move(work);
        }

        template<typename V>
        inline void resizemat(V &mat, std::size_t rows_old, std::size_t cols_old, std::size_t rows_new, std::size_t cols_new, typename V::value_type val = typename V::value_type())
        {
            // either cancels out or adds rows and colums to a col-major matrix. All added rows/colums are 
            // made out of elements equal to "val".
            //
            // example: v = [2, 4; ...     ---> resize(v, 2, 2, 3, 3) ---> v = [2, 4, 0; ...
            //               3, 5]                                              3, 5, 0; ...
            //                                                                  0, 0, 0]

            using value_type = typename V::value_type;

            const auto size_new = rows_new * cols_new;

            static const auto add_rows = [](V &mat, int rows_new, int rows_old, int cols, const value_type &val) -> void
            {
                // last col
                int count_old = rows_old * cols - 1;
                const int offset = rows_new * (cols - 1);
                for (int i = (rows_old - 1) + offset; i >= offset; --i) {
                    mat[i] = std::move(mat[count_old--]);
                }

                // body
                for (int j = cols - 2; j > 0; --j) {
                    for (int i = rows_new - 1; i > (rows_old - 1); --i) {
                        mat[i + rows_new * j] = val;
                    }
                    for (int i = (rows_old - 1); i >= 0; --i) {
                        mat[i + rows_new * j] = std::move(mat[count_old--]);
                    }
                }

                // first col
                for (int i = rows_new - 1; i > (rows_old - 1); --i) {
                    mat[i] = val;
                }

            };

            static const auto cancel_rows = [](V &mat, std::size_t rows_new, std::size_t rows_old, std::size_t cols) -> void
            {
                // second col
                auto count_new = rows_new;
                for (auto i = 0u; i < rows_new; ++i) {
                    mat[count_new++] = std::move(mat[i + rows_old]);
                }

                // rest
                for (auto j = 2u; j < cols; ++j) {
                    for (auto i = 0u; i < rows_new; ++i) {
                        mat[count_new++] = std::move(mat[i + j * rows_old]);
                    }
                }

            };

            if ((rows_old == rows_new) && (cols_new != cols_old)) {
                mat.resize(size_new, val);

            }
            else if ((rows_new > rows_old) && (cols_new >= cols_old)) {
                mat.resize(size_new, val);
                add_rows(mat, static_cast<int>(rows_new), static_cast<int>(rows_old), static_cast<int>(cols_old), val);

            }
            else if ((rows_new > rows_old) && (cols_new < cols_old)) {
                mat.resize(size_new, val);
                add_rows(mat, static_cast<int>(rows_new), static_cast<int>(rows_old), static_cast<int>(cols_new), val);
                for (auto count = rows_old + rows_new * (cols_new - 1); count < std::min(size_new, rows_old * cols_old); ++count) {
                    mat[count] = val;
                }

            }
            else if ((rows_new < rows_old) && (cols_new <= cols_old)) {
                cancel_rows(mat, rows_new, rows_old, cols_new);
                mat.resize(size_new, val);

            }
            else if ((rows_new < rows_old) && (cols_new > cols_old)) {
                cancel_rows(mat, rows_new, rows_old, cols_old);
                mat.resize(size_new, val);
                for (auto count = rows_new * cols_old; count < std::min(size_new, rows_old * cols_old); ++count) {
                    mat[count] = val;
                }

            }

        }


#if defined(__GNUC__) || defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

    }


}


#endif
