#ifndef _NAIVEDG_FDA_H_
#define _NAIVEDG_FDA_H_
#pragma once


#include "env.h"
#include "polynomials.h"
#include "spatial.h"


//
// (unused things)
//


namespace naiveDG
{

    inline matrix modal2nodal(std::size_t N, const Polynomial_basis &pb, node_mode nmode)
    {
        //
        // Generalized Vandermonde matrix to switch from modal to nodal (Lagrange basis) representation of a polynomial of
        // degree N - 1 (hence, taking values at N nodes).
        //
    
        if (N > pb.max_nodes()) {
            std::runtime_error excp("naiveDG::legendre2Lagrange: the input Polynomial_basis object cannot be used to "
                "represent the queried degree, please resize it.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    
        const auto &nodes = (nmode == node_mode::Gauss) ? pb.Gauss_nodes(N) : pb.GLobatto_nodes(N);
    
        auto T = zeros<scalar>(N, N);
        for (auto j = 0u; j < N; ++j) {
            T(range(0, N - 1), j) = pb.at(j)(nodes);
        }
    
        return T;
    
    }

    inline matrix nodal2modal(std::size_t N, const Polynomial_basis &pb, node_mode nmode)
    {
        //
        // Inverse of the generalized Vandermonde matrix to switch from nodal (Lagrange basis) to modal representation
        // of a polynomial of degree N - 1 (hence, taking values at N nodes).
        //
    
        return inv(modal2nodal(N, pb, nmode));
    
    }

    template<typename Vout, typename Vin, typename Mat>
    void switch_nature(Vout &p_out, const Vin &p_in,
                       const Mat &T_x, const Mat &T_y, const Mat &T_z,
                       std::size_t num_points_along_x, std::size_t num_points_along_y, std::size_t num_points_along_z)
    {
        //
        // Can perform nodal2modal & modal2nodal 3D polynomial transformation, depending on whether the input matrices
        // are T_nodal2modal o T_modal2nodal.
        //
        // T_x should represent a (num_points_along_x x num_points_along_x) col-major matrix.
        // T_y should represent a (num_points_along_y x num_points_along_y) col-major matrix.
        // T_z should represent a (num_points_along_z x num_points_along_z) col-major matrix.
        //
        // Both p_out and p_in should be containers of size num_points_along_x * num_points_along_y * num_points_along_z,
        // representing (num_points_along_x x num_points_along_y x num_points_along_z) column-major 3d matrices.
        //
    
        for (auto k_out = 0u; k_out < num_points_along_z; ++k_out) {
            for (auto j_out = 0u; j_out < num_points_along_y; ++j_out) {
                for (auto i_out = 0u; i_out < num_points_along_x; ++i_out) {
    
                    typename Vout::value_type val{ 0. };
                    for (auto k_in = 0u; k_in < num_points_along_z; ++k_in) {
                        for (auto j_in = 0u; j_in < num_points_along_y; ++j_in) {
                            for (auto i_in = 0u; i_in < num_points_along_x; ++i_in) {
                                val += T_x[i_out + num_points_along_x * i_in] * T_y[j_out + num_points_along_y * j_in] * T_z[k_out + num_points_along_z* k_in] *
                                    p_in[i_in + num_points_along_x * (j_in + num_points_along_y * k_in)];
    
                            }
                        }
                    }
                    p_out[i_out + num_points_along_x * (j_out + num_points_along_y * k_out)] = val;
    
                }
            }
        }
    
    }


    class fda_group
    {
    public:

        fda_group(node_mode node_mode_x_, node_mode node_mode_y_, node_mode node_mode_z_,
                  std::size_t polys_num_points_along_x, std::size_t polys_num_points_along_y, std::size_t polys_num_points_along_z) :
            _node_mode_x{ node_mode_x_ }, _node_mode_y{ node_mode_y_ }, _node_mode_z{ node_mode_z_ },
            _num_points_along_x{ 0u }, _num_points_along_y{ 0u }, _num_points_along_z{ 0u }
        {
            resize(polys_num_points_along_x, polys_num_points_along_y, polys_num_points_along_z);
        }

        void resize(std::size_t polys_num_points_along_x, std::size_t polys_num_points_along_y, std::size_t polys_num_points_along_z)
        {
            if ((polys_num_points_along_x != _num_points_along_x) ||
                (polys_num_points_along_y != _num_points_along_y) ||
                (polys_num_points_along_z != _num_points_along_z)) {

                _num_points_along_x = polys_num_points_along_x;
                _num_points_along_y = polys_num_points_along_y;
                _num_points_along_z = polys_num_points_along_z;

                // polynomial basis resizing
                const auto max_degree_x = 4 * (_num_points_along_x - 1); // 4 for quaternary product
                const auto necessary_basis_size_for_x = (_node_mode_x == node_mode::Gauss) ? Polynomial_basis::nodes_for_exact_Gauss(max_degree_x) :
                                                                                             Polynomial_basis::nodes_for_exact_GLobatto(max_degree_x);

                const auto max_degree_y = 4 * (_num_points_along_y - 1); // 4 for quaternary product
                const auto necessary_basis_size_for_y = (_node_mode_y == node_mode::Gauss) ? Polynomial_basis::nodes_for_exact_Gauss(max_degree_y) :
                                                                                             Polynomial_basis::nodes_for_exact_GLobatto(max_degree_y);

                const auto max_degree_z = 4 * (_num_points_along_z - 1); // 4 for quaternary product
                const auto necessary_basis_size_for_z = (_node_mode_y == node_mode::Gauss) ? Polynomial_basis::nodes_for_exact_Gauss(max_degree_z) :
                                                                                             Polynomial_basis::nodes_for_exact_GLobatto(max_degree_z);

                const auto necessary_basis_size = std::max(necessary_basis_size_for_x, std::max(necessary_basis_size_for_y, necessary_basis_size_for_z));
                _pb.resize(necessary_basis_size);

                _binary_nodal_basis = polyproduct_nodal_reduction_basis<2>(_num_points_along_x, _num_points_along_y, _num_points_along_z,
                                                                           _node_mode_x, _node_mode_y, _node_mode_z, _pb);
                _ternary_nodal_basis = polyproduct_nodal_reduction_basis<3>(_num_points_along_x, _num_points_along_y, _num_points_along_z,
                                                                            _node_mode_x, _node_mode_y, _node_mode_z, _pb);
                /*_quaternary_nodal_basis = polyproduct_nodal_reduction_basis<4>(_num_points_along_x, _num_points_along_y, _num_points_along_z,
                                                                               _node_mode_x, _node_mode_y, _node_mode_z, _pb);
            */
            }

        }

        // query members
        constexpr const Legendre_basis& polynomial_basis() const { return _pb; }

        constexpr const dynarray<vector, 3>& binary_nodal_basis() const { return _binary_nodal_basis; }
        constexpr const dynarray<vector, 3>& ternary_nodal_basis() const { return _ternary_nodal_basis; }
        /*constexpr const dynarray<vector, 3>& quaternary_nodal_basis() const { return _quaternary_nodal_basis; }*/

        constexpr const std::size_t& num_points_along_x() const { return _num_points_along_x; }
        constexpr const std::size_t& num_points_along_y() const { return _num_points_along_y; }
        constexpr const std::size_t& num_points_along_z() const { return _num_points_along_z; }

        // sizes
        static std::size_t binary_polyproduct_size(std::size_t N) { return count_combinations_with_repetitions(N, 2); }
        static std::size_t ternary_polyproduct_size(std::size_t N) { return count_combinations_with_repetitions(N, 3); }
        static std::size_t quaternary_polyproduct_size(std::size_t N) { return count_combinations_with_repetitions(N, 4); }

        // products
        template<typename V>
        static void binary_polyproduct(V &ret, const V &a, const V &b, std::size_t N)
        {
            //
            // Calculates the coefficients of the product of polynomials "a" and "b", both of total size N, which
            // should be expressed as coefficients with respect to a polynomial basis (Legendre, Lagrange, etc).
            //
            // For example, for polynomials of total size 3:
            //
            //        a = a0 * P0 + a1 * P1 + pa2 * P2 = [pa0, pa1, pa2],
            //      b = b0 * P0 + b1 * P1 + pb2 * P2 = [pb0, pb1, pb2],
            //
            //        ret = a * b,
            //          = (pa0 * pb0) * P0^2 +
            //            (pa0 * pb1 + pb0 * pa1) * (P0 * P1) + (pa0 * pb2 + pb0 * pa2) * (P0 * P2) +
            //            (pa1 * pb1) * P1^2 +
            //            (pa1 * pb2 + pb1 * pa2) * (P1 * P2) +
            //            (pa2 * pb2) * P2^2,
            //          = [pa0 * pb0, pa1 * pb0 + pa0 * pb1, pa0 * pb2 + pb0 * pa2, pa1 * pb1, pa1 * pb2 + pb1 * pa2, pa2 * pb2].
            //
            // I.e., output "ret" will be expressed as the coefficients of a polyproduct_sequence in CR mode.
            //
            // NOTE: size(ret) = count_combinations_with_repetitions(N, 2), and "ret" MUST be preallocated on entry.
            //       Of course, size(a) == size(b) == N always.
            //
            // NOTE: with "total size" I mean that these can be, for example, polynomials in 3 spatial dimensions,
            //       (where Pn = Pn(x, y, z) = Pi(x) * Pj(x) * Pk(z)), and the total size would be equal to
            //       num_points_along_x * num_points_along_y * num_points_along_z
            //

            // assert(a.size() == N);
            // assert(b.size() == N);
            // assert(ret.size() == count_combinations_with_repetitions(N, 2));

            auto count = 0u;
            for (auto j = 0u; j < N; ++j) {
                // [j, j] sequence; permutations with repetitions, 2! / 2! = 1
                ret[count++] = a[j] * b[j];

                for (auto i = j + 1; i < N; ++i) {
                    // [i, j] sequence; permutations with repetitions, 2! / 1! = 2
                    ret[count++] = a[i] * b[j] + a[j] * b[i];
                }
            }

        }

        template<typename V>
        static void ternary_polyproduct(V &ret, const V &a, const V &b, const V &c, std::size_t N)
        {
            //
            // Calcuates the coefficients of the product of polynomials "a", "b" and "c", all of them of
            // total size N, which should be expressed as coefficients with respect to a polynomial
            // basis (Legendre, Lagrange, etc).
            //
            // This is the ternary version of binary_polyproduct, refer to this function for more info.
            //
            // As with binary_polyproduct, output "ret" will be expressed as the coefficients of a
            // polyproduct_sequence in CR mode.
            //
            // NOTE: size(ret) = count_combinations_with_repetitions(N, 3), and "ret" MUST be preallocated
            //       on entry. Of course, size(a) == size(b) == size(c) == N always.
            //

            // assert(a.size() == N);
            // assert(b.size() == N);
            // assert(c.size() == N);
            // assert(ret.size() == count_combinations_with_repetitions(N, 3));

            auto count = 0u;
            for (auto k = 0u; k < N; ++k) {
                // [k, k, k] sequence; permutations with repetitions, 3! / 3! = 1
                ret[count++] = a[k] * b[k] * c[k];

                for (auto i = k + 1; i < N; ++i) {
                    // [i, k, k] sequence; permutations with repetitions, 3! / 2! = 3
                    ret[count++] = a[i] * b[k] * c[k] +
                        a[k] * b[i] * c[k] +
                        a[k] * b[k] * c[i];
                }

                for (auto j = k + 1; j < N; ++j) {
                    // [j, j, k] sequence; permutations with repetitions, 3! / 2! = 3
                    ret[count++] = a[k] * b[j] * c[j] +
                        a[j] * b[k] * c[j] +
                        a[j] * b[j] * c[k];

                    for (auto i = j + 1; i < N; ++i) {
                        // [i, j, k] sequence; permutations with repetitions, 3! / 1! = 6
                        ret[count++] = a[i] * b[j] * c[k] +
                            a[i] * b[k] * c[j] +
                            a[j] * b[i] * c[k] +
                            a[j] * b[k] * c[i] +
                            a[k] * b[i] * c[j] +
                            a[k] * b[j] * c[i];
                    }
                }

            }

        }

        template<typename V>
        static void quaternary_polyproduct(V &ret, const V &a, const V &b, const V &c, const V &d, std::size_t N)
        {
            //
            // Calcuates the coefficients of the product of polynomials "a", "b", "c" and "d", all of
            // them of size N, which should be expressed as coefficients with respect to a polynomial
            // basis (Legendre, Lagrange, etc).
            //
            // This is the quaternary version of binary_polyproduct, refer to this function for more info.
            //
            // As with binary_polyproduct, output "ret" will be expressed as the coefficients of a
            // polyproduct_sequence in CR mode.
            //
            // NOTE: size(ret) = count_combinations_with_repetitions(N, 4), and "ret" MUST be preallocated
            //       on entry. Of course, size(a) == size(b) == size(c) == size(d) == N always.
            //

            // assert(a.size() == N);
            // assert(b.size() == N);
            // assert(c.size() == N);
            // assert(d.size() == N);
            // assert(ret.size() == count_combinations_with_repetitions(N, 4));

            auto count = 0u;
            for (auto l = 0u; l < N; ++l) {
                // [l, l, l, l] sequence; permutations with repetitions, 4! / 4! = 1
                ret[count++] = a[l] * b[l] * c[l] * d[l];

                for (auto i = l + 1; i < N; ++i) {
                    // [i, l, l, l] sequence; permutations with repetitions 4! / 3! = 4
                    ret[count++] = a[i] * b[l] * c[l] * d[l] +
                        a[l] * b[i] * c[l] * d[l] +
                        a[l] * b[l] * c[i] * d[l] +
                        a[l] * b[l] * c[l] * d[i];
                }

                for (auto j = l + 1; j < N; ++j) {
                    // [j, j, l, l] sequence; permutations with repetitions, 4! / 2! / 2! = 6
                    ret[count++] = a[j] * b[j] * c[l] * d[l] +
                        a[j] * b[l] * c[j] * d[l] +
                        a[j] * b[l] * c[l] * d[j] +
                        a[l] * b[j] * c[l] * d[j] +
                        a[l] * b[l] * c[j] * d[j] +
                        a[l] * b[j] * c[j] * d[l];

                    for (auto i = j + 1; i < N; ++i) {
                        // [i, j, l, l] sequence; permutations with repetitions, 4! / 2! = 12
                        ret[count++] = a[i] * b[j] * c[l] * d[l] +
                            a[i] * b[l] * c[j] * d[l] +
                            a[i] * b[l] * c[l] * d[j] +
                            a[l] * b[i] * c[l] * d[j] +
                            a[l] * b[l] * c[i] * d[j] +
                            a[l] * b[i] * c[j] * d[l] +
                            a[j] * b[i] * c[l] * d[l] +
                            a[j] * b[l] * c[i] * d[l] +
                            a[j] * b[l] * c[l] * d[i] +
                            a[l] * b[j] * c[l] * d[i] +
                            a[l] * b[l] * c[j] * d[i] +
                            a[l] * b[j] * c[i] * d[l];

                    }
                }

                for (auto k = l + 1; k < N; ++k) {
                    // [k, k, k, l] sequence; permutations with repetitions, 4! / 3! = 4
                    ret[count++] = a[k] * b[k] * c[k] * d[l] +
                        a[k] * b[k] * c[l] * d[k] +
                        a[k] * b[l] * c[k] * d[k] +
                        a[l] * b[k] * c[k] * d[k];

                    for (auto i = k + 1; i < N; ++i) {
                        // [i, k, k, l] sequence; permutations with repetitions, 4! / 2! = 12
                        ret[count++] = a[i] * b[l] * c[k] * d[k] +
                            a[i] * b[k] * c[l] * d[k] +
                            a[i] * b[k] * c[k] * d[l] +
                            a[k] * b[i] * c[k] * d[l] +
                            a[k] * b[k] * c[i] * d[l] +
                            a[k] * b[i] * c[l] * d[k] +
                            a[l] * b[i] * c[k] * d[k] +
                            a[l] * b[k] * c[i] * d[k] +
                            a[l] * b[k] * c[k] * d[i] +
                            a[k] * b[l] * c[k] * d[i] +
                            a[k] * b[k] * c[l] * d[i] +
                            a[k] * b[l] * c[i] * d[k];
                    }

                    for (auto j = k + 1; j < N; ++j) {
                        // [j, j, k, l] sequence; permutations with repetitions, 4! / 2! = 12
                        ret[count++] = a[k] * b[l] * c[j] * d[j] +
                            a[k] * b[j] * c[l] * d[j] +
                            a[k] * b[j] * c[j] * d[l] +
                            a[j] * b[k] * c[j] * d[l] +
                            a[j] * b[j] * c[k] * d[l] +
                            a[j] * b[k] * c[l] * d[j] +
                            a[l] * b[k] * c[j] * d[j] +
                            a[l] * b[j] * c[k] * d[j] +
                            a[l] * b[j] * c[j] * d[k] +
                            a[j] * b[l] * c[j] * d[k] +
                            a[j] * b[j] * c[l] * d[k] +
                            a[j] * b[l] * c[k] * d[j];

                        for (auto i = j + 1; i < N; ++i) {
                            // [i, j, k, l] sequence; permutations with repetitions, 4! / 1! = 24
                            ret[count++] = a[i] * b[j] * c[k] * d[l] +
                                a[j] * b[i] * c[k] * d[l] +
                                a[k] * b[i] * c[j] * d[l] +
                                a[i] * b[k] * c[j] * d[l] +
                                a[j] * b[k] * c[i] * d[l] +
                                a[k] * b[j] * c[i] * d[l] +
                                a[k] * b[j] * c[l] * d[i] +
                                a[j] * b[k] * c[l] * d[i] +
                                a[l] * b[k] * c[j] * d[i] +
                                a[k] * b[l] * c[j] * d[i] +
                                a[j] * b[l] * c[k] * d[i] +
                                a[l] * b[j] * c[k] * d[i] +
                                a[l] * b[i] * c[k] * d[j] +
                                a[i] * b[l] * c[k] * d[j] +
                                a[k] * b[l] * c[i] * d[j] +
                                a[l] * b[k] * c[i] * d[j] +
                                a[i] * b[k] * c[l] * d[j] +
                                a[k] * b[i] * c[l] * d[j] +
                                a[j] * b[i] * c[l] * d[k] +
                                a[i] * b[j] * c[l] * d[k] +
                                a[l] * b[j] * c[i] * d[k] +
                                a[j] * b[l] * c[i] * d[k] +
                                a[i] * b[l] * c[j] * d[k] +
                                a[l] * b[i] * c[j] * d[k];
                        }
                    }
                }

            }

        }

        template<typename V>
        static void binary_polyproduct_times_poly(V &ret, const V &bp, const V &c, std::size_t N)
        {
            //
            // Calculates the result of multiplying a polynomial "c" by the result of a binary_polyproduct
            // operation "bp", yielding a ternary_polyproduct. Hence,
            //
            //        ternary_polyproduct(a, b, c) == binary_polyproduct_times_poly(binary_polyproduct(a, b), c)
            //
            // Output "ret" and input "bp" are expressed as the coefficients of polyproduct_sequences in CR mode.
            //
            // NOTE: size(ret) = count_combinations_with_repetitions(N, 3), and "ret" MUST be preallocated on entry.
            //       size(bp)  = count_combinations_with_repetitions(N, 2)
            //       size(c)   = N
            //

            // assert(c.size() == N);
            // assert(bp.size() == count_combinations_with_repetitions(N, 2));
            // assert(ret.size() == count_combinations_with_repetitions(N, 3));


            // the input binary_polyproduct bp can be seen as a (N x N) lower-triangular matrix stored in col-major packed format.
            static const auto idx_lo_colmaj_packed = [](int i, int j, int N)  -> std::size_t
            { return i + j * (2 * N - j - 1) / 2; };

            const int N_ = static_cast<int>(N);

            auto count = 0u;
            for (auto k = 0; k < N_; ++k) {
                // [k, k, k] sequence
                const auto &kk = bp[idx_lo_colmaj_packed(k, k, N_)];

                ret[count++] = kk * c[k];

                for (auto i = k + 1; i < N_; ++i) {
                    // [i, k, k] sequence
                    ret[count++] = bp[idx_lo_colmaj_packed(i, k, N_)] * c[k] +
                        kk * c[i];
                }

                for (auto j = k + 1; j < N_; ++j) {
                    // [j, j, k] sequence
                    const auto &jk = bp[idx_lo_colmaj_packed(j, k, N_)];

                    ret[count++] = bp[idx_lo_colmaj_packed(j, j, N_)] * c[k] +
                        jk * c[j];

                    for (auto i = j + 1; i < N_; ++i) {
                        // [i, j, k] sequence
                        ret[count++] = bp[idx_lo_colmaj_packed(i, j, N_)] * c[k] +
                            jk * c[i] +
                            bp[idx_lo_colmaj_packed(i, k, N_)] * c[j];
                    }
                }

            }


        }

        template<typename V>
        static void ternary_polyproduct_times_poly(V &ret, const V &tp, const V &d, std::size_t N)
        {
            //
            // Calculates the result of multiplying a polynomial "d" by the result of a ternary_polyproduct
            // operation "tp", yielding a quaternary_polyproduct. Hence,
            //
            //        quaternary_polyproduct(a, b, c, d) == ternary_polyproduct_times_poly(ternary_polyproduct(a, b, c), d)
            //
            // Output "ret" and input "tp" are expressed as the coefficients of polyproduct_sequences in CR mode.
            //
            // NOTE: size(ret) = count_combinations_with_repetitions(N, 4), and "ret" MUST be preallocated on entry.
            //       size(tp)  = count_combinations_with_repetitions(N, 3)
            //       size(d)   = N
            //

            // assert(d.size() == N);
            // assert(tp.size() == count_combinations_with_repetitions(N, 3));
            // assert(ret.size() == count_combinations_with_repetitions(N, 4));


            // the input ternary_polyproduct tp can be seen as a (N x N x N) lower-tetrahedral matrix stored in col-major packed format.
            static const auto idx_lo_colmaj_packed = [](int i, int j, int k, int N) -> std::size_t
            { return i + j * (2 * N - j - 1) / 2 + k * (k * (k - 3 * N) + 3 * N * N - 1) / 6; };

            const int N_ = static_cast<int>(N);

            auto count = 0u;
            for (auto l = 0; l < N_; ++l) {
                // [l, l, l, l] sequence
                const auto &lll = tp[idx_lo_colmaj_packed(l, l, l, N_)];

                ret[count++] = lll * d[l];

                for (auto i = l + 1; i < N_; ++i) {
                    // [i, l, l, l] sequence
                    ret[count++] = tp[idx_lo_colmaj_packed(i, l, l, N_)] * d[l] +
                        lll * d[i];

                }

                for (auto j = l + 1; j < N_; ++j) {
                    // [j, j, l, l] sequence
                    const auto &jll = tp[idx_lo_colmaj_packed(j, l, l, N_)];

                    ret[count++] = tp[idx_lo_colmaj_packed(j, j, l, N_)] * d[l] +
                        jll * d[j];

                    for (auto i = j + 1; i < N_; ++i) {
                        // [i, j, l, l] sequence
                        ret[count++] = tp[idx_lo_colmaj_packed(i, j, l, N_)] * d[l] +
                            tp[idx_lo_colmaj_packed(i, l, l, N_)] * d[j] +
                            jll * d[i];

                    }
                }

                for (auto k = l + 1; k < N_; ++k) {
                    // [k, k, k, l] sequence
                    const auto &kkl = tp[idx_lo_colmaj_packed(k, k, l, N_)];

                    ret[count++] = tp[idx_lo_colmaj_packed(k, k, k, N_)] * d[l] +
                        kkl * d[k];

                    for (auto i = k + 1; i < N_; ++i) {
                        // [i, k, k, l] sequence
                        ret[count++] = tp[idx_lo_colmaj_packed(i, k, k, N_)] * d[l] +
                            kkl * d[i] +
                            tp[idx_lo_colmaj_packed(i, k, l, N_)] * d[k];
                    }

                    for (auto j = k + 1; j < N_; ++j) {
                        // [j, j, k, l] sequence
                        const auto &jkl = tp[idx_lo_colmaj_packed(j, k, l, N_)];

                        ret[count++] = tp[idx_lo_colmaj_packed(j, j, k, N_)] * d[l] +
                            jkl * d[j] +
                            tp[idx_lo_colmaj_packed(j, j, l, N_)] * d[k];

                        for (auto i = j + 1; i < N_; ++i) {
                            // [i, j, k, l] sequence
                            ret[count++] = tp[idx_lo_colmaj_packed(i, j, k, N_)] * d[l] +
                                tp[idx_lo_colmaj_packed(i, j, l, N_)] * d[k] +
                                tp[idx_lo_colmaj_packed(i, k, l, N_)] * d[j] +
                                jkl * d[i];
                        }
                    }
                }

            }

        }


    private:

        const node_mode _node_mode_x;
        const node_mode _node_mode_y;
        const node_mode _node_mode_z;
        std::size_t _num_points_along_x;
        std::size_t _num_points_along_y;
        std::size_t _num_points_along_z;
        Legendre_basis _pb;
        dynarray<vector, 3> _binary_nodal_basis;
        dynarray<vector, 3> _ternary_nodal_basis;
        /*dynarray<vector, 3> _quaternary_nodal_basis;*/


        static std::size_t binomal_coefficient(std::size_t n, std::size_t r)
        {
            //
            // Binomial coefficient, n over r (== combinations of n objects taken in groups of r)
            //

            //if ((r < 0) || (n < 0)) {
            //    std::runtime_error excp('naiveDG::binomal_coefficient: n and r must be positive integers');
            //    std::cerr << excp.what() << std::endl;
            //    throw excp;
            //}
            if ((r == 0) || (r == n)) {
                return static_cast<std::size_t>(1);
            }
            else if (n < r) {
                std::runtime_error excp("naiveDG::binomal_coefficient: r must be an integer between 0 and n.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
            else if (r == static_cast<std::size_t>(1)) {
                return n;
            }

            auto ret = n;
            for (auto d = static_cast<std::size_t>(2); d <= r; ++d) {
                ret *= (--n);
                ret /= d; // operations need to be evaluated in this order for the formula to work
            }
            return ret;

        }

        static std::size_t count_combinations_with_repetitions(std::size_t n, std::size_t r)
        {
            //
            // Combinations with repetitions: n elements (which could be repeated, but nevertheless
            // each of them will be considered unique) taken in groups of r, order is taken into account.
            // CR_{n, r} = (n + r - 1)! / r! / (n - 1)!
            //
            return binomal_coefficient(n + r - 1, r);
        }


        enum class polyproduct_sequence_mode
        {
            CR = 0u,  // combinations with repetitions: less memory required
            VR        // variations with repetitions: more memory required, easier to code
        };

        template<std::size_t Npolys>
        static std::vector<std::array<std::size_t, Npolys>>
            polyproduct_sequence(std::size_t polys_num_points, polyproduct_sequence_mode seqmode = polyproduct_sequence_mode::CR)
        {
            switch (seqmode) {
            case polyproduct_sequence_mode::CR: {
                //
                // A generator of combinations with repetitions can be found at:
                // https://rosettacode.org/wiki/Combinations_with_repetitions#C.2B.2B
                //
                // Here, we neer CR_{polys_num_points, Npolys}
                //

                const auto nseqs = count_combinations_with_repetitions(polys_num_points, Npolys);
                std::vector<std::array<std::size_t, Npolys>> seqs(nseqs);

                std::array<std::size_t, Npolys + 1> a;
                std::fill(a.begin(), a.end(), static_cast<std::size_t>(0));

                --polys_num_points;
                auto count = 0u;
                while (true) {
                    for (auto i = 0u; i < Npolys; ++i) {
                        if (a[i] > polys_num_points) {
                            ++a[i + 1];
                            for (auto k = 0u; k <= i; ++k) {
                                a[k] = a[i + 1];
                            }
                        }
                    }

                    if (a[Npolys] > 0u) {
                        break;
                    }

                    std::copy(a.begin(), std::prev(a.end(), 1), seqs[count].begin());
                    ++count;
                    ++a[0];

                }

                return seqs;
            }
            case polyproduct_sequence_mode::VR: {
                //
                // Here, we need VR_{polys_num_points, Npolys}
                //

                const auto nseqs = static_cast<std::size_t>(std::pow(polys_num_points, Npolys));
                std::vector<std::array<std::size_t, Npolys>> seqs(nseqs);

                for (auto c = 0u; c < nseqs; ++c) {
                    std::size_t ker = c;
                    for (auto s = 0u; s < Npolys; ++s) {
                        seqs[c][s] = ker % polys_num_points;
                        ker = (ker - seqs[c][s]) / polys_num_points;
                    }
                }
                return seqs;
            }
            default:
                std::runtime_error excp("naiveDG::polyproduct_sequence: undefined polyproduct_sequence_mode");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }

        template<std::size_t Npolys>
        static dynarray<vector, 3> polyproduct_modal_reduction_basis(std::size_t polys_num_points_along_x,
                                                                     std::size_t polys_num_points_along_y,
                                                                     std::size_t polys_num_points_along_z,
                                                                     node_mode nmode_x,
                                                                     node_mode nmode_y,
                                                                     node_mode nmode_z,
                                                                     const Polynomial_basis &pbasis)
        {
            const auto polys_total_points = polys_num_points_along_x * polys_num_points_along_y * polys_num_points_along_z;


            // we also have the possibility of selecting an arbitrary output degree... for now, we
            // restrict ourselves to an output degree equal to the input one
            const auto &desired_num_points_along_x = polys_num_points_along_x;
            const auto &desired_num_points_along_y = polys_num_points_along_y;
            const auto &desired_num_points_along_z = polys_num_points_along_z;


            const auto seqs = polyproduct_sequence<Npolys>(polys_total_points);
            const auto nseqs = seqs.size();

            static const auto exponents = ones<std::size_t>(Npolys + 1);
            std::vector<std::size_t> poss_x(Npolys + 1), poss_y(Npolys + 1), poss_z(Npolys + 1);


            dynarray<vector, 3> ret({ desired_num_points_along_x, desired_num_points_along_y, desired_num_points_along_z },
                                    zeros<scalar>(nseqs));

            for (auto k = 0u; k < desired_num_points_along_z; ++k) {
                for (auto j = 0u; j < desired_num_points_along_y; ++j) {
                    for (auto i = 0u; i < desired_num_points_along_x; ++i) {

                        for (auto s = 0u; s < nseqs; ++s) {
                            auto n = 0u;
                            for (auto pos : seqs[s]) {
                                poss_x[n] = pos % polys_num_points_along_x;
                                poss_y[n] = ((pos - poss_x[n]) / polys_num_points_along_x) % polys_num_points_along_y;
                                poss_z[n] = (((pos - poss_x[n]) / polys_num_points_along_x) - poss_y[n]) / polys_num_points_along_y;
                                ++n;
                            }
                            poss_x[n] = i;
                            poss_y[n] = j;
                            poss_z[n] = k;

                            // inner products
                            const auto q_x = (nmode_x == node_mode::Gauss) ? pbasis.polyproduct_Gauss_quadrature(poss_x, exponents) :
                                                                             pbasis.polyproduct_GLobatto_quadrature(poss_x, exponents);

                            const auto q_y = (nmode_y == node_mode::Gauss) ? pbasis.polyproduct_Gauss_quadrature(poss_y, exponents) :
                                                                             pbasis.polyproduct_GLobatto_quadrature(poss_y, exponents);

                            const auto q_z = (nmode_z == node_mode::Gauss) ? pbasis.polyproduct_Gauss_quadrature(poss_z, exponents) :
                                                                             pbasis.polyproduct_GLobatto_quadrature(poss_z, exponents);

                            // normalizations
                            const auto n_x = 0.5 * (2 * i + 1);
                            const auto n_y = 0.5 * (2 * j + 1);
                            const auto n_z = 0.5 * (2 * k + 1);

                            ret(i, j, k)[s] = q_x * q_y * q_z * n_x * n_y * n_z;

                        }

                    }
                }
            }

            return ret;

        }

        template<std::size_t Npolys>
        static dynarray<vector, 3> polyproduct_nodal_reduction_basis(std::size_t polys_num_points_along_x,
                                                                     std::size_t polys_num_points_along_y,
                                                                     std::size_t polys_num_points_along_z,
                                                                     node_mode nmode_x,
                                                                     node_mode nmode_y,
                                                                     node_mode nmode_z,
                                                                     const Polynomial_basis &pbasis)
        {
            const auto polys_total_points = polys_num_points_along_x * polys_num_points_along_y * polys_num_points_along_z;

            const auto seqs = polyproduct_sequence<Npolys>(polys_total_points);
            const auto nseqs = seqs.size();

            static const auto exponents = ones<std::size_t>(Npolys + 1);
            std::vector<std::size_t> poss_x(Npolys + 1), poss_y(Npolys + 1), poss_z(Npolys + 1);


            const auto Lagrange_polys_x = (nmode_x == node_mode::Gauss) ? pbasis.Lagrange_Gauss_basis(polys_num_points_along_x) :
                                                                          pbasis.Lagrange_GLobatto_basis(polys_num_points_along_x);

            const auto Lagrange_polys_y = (nmode_y == node_mode::Gauss) ? pbasis.Lagrange_Gauss_basis(polys_num_points_along_y) :
                                                                          pbasis.Lagrange_GLobatto_basis(polys_num_points_along_y);

            const auto Lagrange_polys_z = (nmode_z == node_mode::Gauss) ? pbasis.Lagrange_Gauss_basis(polys_num_points_along_z) :
                                                                          pbasis.Lagrange_GLobatto_basis(polys_num_points_along_z);

            const auto &weights_x = (nmode_x == node_mode::Gauss) ? pbasis.Gauss_weights(polys_num_points_along_x) :
                                                                    pbasis.GLobatto_weights(polys_num_points_along_x);

            const auto &weights_y = (nmode_y == node_mode::Gauss) ? pbasis.Gauss_weights(polys_num_points_along_y) :
                                                                    pbasis.GLobatto_weights(polys_num_points_along_y);

            const auto &weights_z = (nmode_z == node_mode::Gauss) ? pbasis.Gauss_weights(polys_num_points_along_z) :
                                                                    pbasis.GLobatto_weights(polys_num_points_along_z);

            dynarray<vector, 3> ret({ polys_num_points_along_x, polys_num_points_along_y, polys_num_points_along_z },
                                    zeros<scalar>(nseqs));

            for (auto k = 0u; k < polys_num_points_along_z; ++k) {
                for (auto j = 0u; j < polys_num_points_along_y; ++j) {
                    for (auto i = 0u; i < polys_num_points_along_x; ++i) {

                        for (auto s = 0u; s < nseqs; ++s) {
                            auto n = 0u;
                            for (auto pos : seqs[s]) {
                                poss_x[n] = pos % polys_num_points_along_x;
                                poss_y[n] = ((pos - poss_x[n]) / polys_num_points_along_x) % polys_num_points_along_y;
                                poss_z[n] = (((pos - poss_x[n]) / polys_num_points_along_x) - poss_y[n]) / polys_num_points_along_y;
                                ++n;
                            }
                            poss_x[n] = i;
                            poss_y[n] = j;
                            poss_z[n] = k;

                            // inner products
                            const auto q_x = (nmode_x == node_mode::Gauss) ? pbasis.polyproduct_Gauss_quadrature(Lagrange_polys_x, poss_x, exponents) :
                                                                             pbasis.polyproduct_GLobatto_quadrature(Lagrange_polys_x, poss_x, exponents);

                            const auto q_y = (nmode_y == node_mode::Gauss) ? pbasis.polyproduct_Gauss_quadrature(Lagrange_polys_y, poss_y, exponents) :
                                                                             pbasis.polyproduct_GLobatto_quadrature(Lagrange_polys_y, poss_y, exponents);

                            const auto q_z = (nmode_z == node_mode::Gauss) ? pbasis.polyproduct_Gauss_quadrature(Lagrange_polys_z, poss_z, exponents) :
                                                                             pbasis.polyproduct_GLobatto_quadrature(Lagrange_polys_z, poss_z, exponents);

                            // normalizations
                            const auto n_x = 1. / weights_x[i];
                            const auto n_y = 1. / weights_y[j];
                            const auto n_z = 1. / weights_z[k];

                            ret(i, j, k)[s] = q_x * q_y * q_z * n_x * n_y * n_z;

                        }

                    }
                }
            }

            return ret;

        }


    };


}


#endif


void fda_volume_loop()
{
    // fetch gradient
    const auto &grad4vol = _gradient.for_the_volume();
    const auto &grad4surf = _gradient.for_the_surface();

    // fetch useful data
    const auto &Dhat_x = static_cast<const spatial_group_type &>(this->_interp_x).Dhat();
    const auto &Dhat_y = static_cast<const spatial_group_type &>(this->_interp_y).Dhat();
    const auto &Dhat_z = static_cast<const spatial_group_type &>(this->_interp_z).Dhat();


    //
    // fda: calculate adv flux
    //
    const auto fda = fda_group(this->_interp_x.mode(), this->_interp_y.mode(), this->_interp_z.mode(), N, M, R);

    const auto &total_points = this->total_points();
    struct pstate
    {
        vector rho;
        vector u;
        vector v;
        vector w;
        vector p;
        vector H;

        pstate(std::size_t s) : rho(s), u(s), v(s), w(s), p(s), H(s) {}

    };
    pstate pstates(total_points);
    for (auto count = 0u; count < total_points; ++count) {
        const auto &q = this->_state[count];
        const auto w = Primitive_state_variables(q, _thermo);
        pstates.rho[count] = q.rho();
        pstates.u[count] = w.u;
        pstates.v[count] = w.v;
        pstates.w[count] = w.w;
        pstates.p[count] = w.p;
        pstates.H[count] = w.H;
    }

    struct binary_products
    {
        vector rhou;
        vector rhov;
        vector rhow;
        vector Hu;
        vector Hv;
        vector Hw;

        binary_products(std::size_t s) : rhou(s), rhov(s), rhow(s), Hu(s), Hv(s), Hw(s) {}

    };
    auto bp = binary_products(fda_group::binary_polyproduct_size(total_points));
    fda_group::binary_polyproduct(bp.rhou, pstates.rho, pstates.u, total_points);
    fda_group::binary_polyproduct(bp.rhov, pstates.rho, pstates.v, total_points);
    fda_group::binary_polyproduct(bp.rhow, pstates.rho, pstates.w, total_points);
    fda_group::binary_polyproduct(bp.Hu, pstates.H, pstates.u, total_points);
    fda_group::binary_polyproduct(bp.Hv, pstates.H, pstates.v, total_points);
    fda_group::binary_polyproduct(bp.Hw, pstates.H, pstates.w, total_points);

    struct ternary_products
    {
        vector rhou2;
        vector rhouv;
        vector rhouw;
        vector rhov2;
        vector rhovw;
        vector rhow2;

        ternary_products(std::size_t s) : rhou2(s), rhouv(s), rhouw(s), rhov2(s), rhovw(s), rhow2(s) {}

    };
    auto tp = ternary_products(fda_group::ternary_polyproduct_size(total_points));
    fda_group::binary_polyproduct_times_poly(tp.rhou2, bp.rhou, pstates.u, total_points);
    fda_group::binary_polyproduct_times_poly(tp.rhouv, bp.rhou, pstates.v, total_points);
    fda_group::binary_polyproduct_times_poly(tp.rhouw, bp.rhou, pstates.w, total_points);
    fda_group::binary_polyproduct_times_poly(tp.rhov2, bp.rhov, pstates.v, total_points);
    fda_group::binary_polyproduct_times_poly(tp.rhovw, bp.rhov, pstates.w, total_points);
    fda_group::binary_polyproduct_times_poly(tp.rhow2, bp.rhow, pstates.w, total_points);

    //
    // FALTA LO DE LOS Ja...
    //
    std::vector<flux_type> advflux(total_points);
    auto e2 = fda.binary_nodal_basis().begin();
    auto e3 = fda.ternary_nodal_basis().begin();
    for (auto count = 0u; count < total_points; ++count) {
        const auto rhouv = dot(tp.rhouv, *e3);
        const auto rhouw = dot(tp.rhouw, *e3);
        const auto rhovw = dot(tp.rhovw, *e3);
        const auto p = pstates.p[count];

        advflux[count] = flux_type{ dot(bp.rhou, *e2),                      dot(bp.rhov, *e2),       dot(bp.rhow, *e2),
            dot(tp.rhou2, *e3) + pstates.p[count],  rhouv,                   rhouw,
            rhouv,                                  dot(tp.rhov2, *e3) + p, rhovw,
            rhouw,                                  rhovw,                  dot(tp.rhow2, *e3) + p,
            dot(bp.Hu, *e2),                        dot(bp.Hv, *e2),         dot(bp.Hw, *e2) };
        ++e2; ++e3;
    }


    // standard DG method: calculate total flux, perform its volume loop,
    // interpolate fluxes to the sides
    for (auto k = 0u; k < R; ++k) {
        const auto kN = k * N;
        const auto kM = k * M;
        const auto kNM = kN * M;

        // top/bottom interpolant
        const auto &l_z_p = this->_interp_z.l_p()[k];
        const auto &l_z_m = this->_interp_z.l_m()[k];

        for (auto j = 0u; j < M; ++j) {
            const auto jN = j * N;
            const auto jk = j + kM;

            // front/back interpolant
            const auto &l_y_p = this->_interp_y.l_p()[j];
            const auto &l_y_m = this->_interp_y.l_m()[j];


            for (auto i = 0u; i < N; ++i) {
                const auto ij = i + jN;
                const auto ik = i + kN;
                const auto ijk = ij + kNM;

                // right/left interpolant
                const auto &l_x_p = this->_interp_x.l_p()[i];
                const auto &l_x_m = this->_interp_x.l_m()[i];

                // advection flux formula
                const auto &q = _state[ijk];
                const auto &adv = advflux[ijk];

                // diffusion flux formula
                const auto mu = _thermo.viscosity(q);
                const auto diff4vol = diffusion_flux(ijk, q, grad4vol[ijk], mu, this->_artificial_viscosity);

                // to avoid repeating work if grad4vol == grad4surf (this happens when gradient_method::BR1 is chosen),
                // we call a function that returns a const reference to diff4vol
                using diff4surf_type = decltype(std::declval<Element>().template diffusion_flux_for_surface<chosen_gradient_method>(diff4vol, ijk, q, grad4surf[ijk], mu));
                const diff4surf_type diff4surf = diffusion_flux_for_surface<chosen_gradient_method>(diff4vol, ijk, q, grad4surf[ijk], mu);

                // volume contributions, standard DG method
                const auto &Ja_x = std::get<0>(this->_contravariant_basis[ijk]);
                const auto &Ja_y = std::get<1>(this->_contravariant_basis[ijk]);
                const auto &Ja_z = std::get<2>(this->_contravariant_basis[ijk]);

                const auto flux = adv + diff4vol;

                const auto cflux_x = flux * Ja_x;
                const auto cflux_y = flux * Ja_y;
                const auto cflux_z = flux * Ja_z;

                for (auto n = 0u; n < N; ++n) {
                    const auto njk = n + jN + kNM;
                    _statedot[njk] += Dhat_x[n + N * i] * cflux_x;
                }
                for (auto m = 0u; m < M; ++m) {
                    const auto imk = i + N * m + kNM;
                    _statedot[imk] += Dhat_y[m + M * j] * cflux_y;
                }
                for (auto r = 0u; r < R; ++r) {
                    const auto ijr = ij + N * M * r;
                    _statedot[ijr] += Dhat_z[r + R * k] * cflux_z;
                }

                // interpolate advection flux to sides --> NOT NECESSARY
                //this->_sides.front().advection_flux[ik] += l_y_m * adv;
                //this->_sides.back().advection_flux[ik] += l_y_p * adv;
                //this->_sides.bottom().advection_flux[ij] += l_z_m * adv;
                //this->_sides.top().advection_flux[ij] += l_z_p * adv;
                //this->_sides.right().advection_flux[jk] += l_x_p * adv;
                //this->_sides.left().advection_flux[jk] += l_x_m * adv;

                // interpolate diffusion flux to sides
                this->_sides.front().diffusion_flux[ik] += l_y_m * diff4surf;
                this->_sides.back().diffusion_flux[ik] += l_y_p * diff4surf;
                this->_sides.bottom().diffusion_flux[ij] += l_z_m * diff4surf;
                this->_sides.top().diffusion_flux[ij] += l_z_p * diff4surf;
                this->_sides.right().diffusion_flux[jk] += l_x_p * diff4surf;
                this->_sides.left().diffusion_flux[jk] += l_x_m * diff4surf;

                // increment the average viscosity integral
                this->_average_viscosity += this->_interp_x.weights()[i] * this->_interp_y.weights()[j] * this->_interp_z.weights()[k] * mu;

            }
        }
    }

    // finalize the average viscosity integral
    this->_average_viscosity /= this->_volume;

}