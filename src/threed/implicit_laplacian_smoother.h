#ifndef _NAIVEDG_IMPLICIT_LAPLACIAN_SMOOTHER_H_
#define _NAIVEDG_IMPLICIT_LAPLACIAN_SMOOTHER_H_


#include "env.h"


namespace naiveDG
{
    inline std::vector<scalar> implicit_laplacian_smoother(scalar e, std::size_t N, std::size_t M, std::size_t R)
    {
        //
        // Implicit Laplacian smoother matrix for a 3D scalar
        // field defined on a rectangular grid of size (N x M x R).
        // The result is a symmetric matrix S that should be
        // applied as [f_smoothed] = S *[f], where [f] is the field
        // expressed as a column-major vector (x first along the rows,
        // then y, then z). Input "e" is the smoothing factor,
        // typically = 0.5. Matrix S is calculated with the formula:
        //
        //     f_point_smoothed = f_point + e * undivided_laplacian_operator(f_point_smoothed),
        //
        // whose discrete version is:
        //
        //     f_point_smoothed = f_point + e * sum_on_neighbours(f_neighbour_smoothed - f_point_smoothed).
        //
        // This can be treated as the linear problem:
        //
        //     (1 + e * num_neighbours) * f_point_smoothed - e * sum_on_neighbours(f_neighbour_smoothed) = f_point,
        //
        // for all points ijk, resulting in a diagonally-dominant (e is usually < 1,
        // the recommended value is 0.5) sparse symmetric matrix L that has to be
        // inverted,
        //
        //     [f_smoothed] = L^-1 * [f] = S *[f].
        //
        // The function returns the complete dense symmetric matrix S,
        // of size (N x M x R)^2, in column-major format.
        //
        // NOTE: TODO, SEE IF IT COULD BE BETTER TO RETURN THE UNINVERTED SYMMETRIC
        // SPARSE MATRIX L, AND USE JACOBI ITERATION TO SOLVE L * [f_smoothed] = [f].
        // LEGEND HAS IT THAT FOR e = 0.5, ONLY 2 JACOBI ITERATIONS ARE ENOUGH...
        //
        // This smoother can be applied in an element-wise fashion
        // to the RHS of implicit steady-state solvers, following
        // the idea that in the steady state the residual is smooth
        // (fluctuations while solving are only caused by the initial
        // conditions we choose), so it helps if one provides the
        // solver with a pre-smoothed version of it. The technique
        // is known as "residual smoothing" or "residual averaging".
        // In finite volumes, it is a global operation on the whole
        // mesh, in DG we can apply it to each element independently,
        // which is much easier and does not damage computational
        // efficiency too much.
        //
        // NOTE: see "Finite Volume Solution of the Two-Dimensional
        // Euler Equations on a Regular Triangular Mesh", A. Jameson and
        // D. Mavriplis, 1985
        //

        const auto NMR = N * M * R;
        auto S = zeros<scalar>(NMR, NMR);
        e = -e;
        for (auto k = 0u; k < R; ++k) {
            for (auto j = 0u; j < M; ++j) {
                for (auto i = 0u; i < N; ++i) {

                    auto num_neighbours = 6;
                    if (i == 0u) --num_neighbours;
                    if (i == N - 1) --num_neighbours;
                    if (j == 0u) --num_neighbours;
                    if (j == M - 1) --num_neighbours;
                    if (k == 0) --num_neighbours;
                    if (k == R - 1) --num_neighbours;

                    // diagonal
                    const auto row = i + N * (j + k * M);
                    S(row, row) = 1. - num_neighbours * e;

                    // (i - 1, j, k) neighbour & upper symmetric part
                    if (i > 0u) {
                        const auto im1 = row - 1;
                        S(row, im1) = e;
                        S(im1, row) = e;
                    }

                    // (i, j - 1, k) neighbour & upper symmetric part
                    if (j > 0u) {
                        const auto jm1 = row - N;
                        S(row, jm1) = e;
                        S(jm1, row) = e;
                    }

                    // (i, j, k - 1) neighbour & upper symmetric part
                    if (k > 0u) {
                        const auto km1 = row - N * M;
                        S(row, km1) = e;
                        S(km1, row) = e;
                    }

                }
            }
        }

        // invert the complete matrix
        S = inv(S);

        // return it with enforced symmetry, just in case
        return static_cast<scalar>(0.5) * (S + S.t());

    }


}


#endif