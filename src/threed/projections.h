#ifndef _NAIVEDG_PROJECTIONS_H_
#define _NAIVEDG_PROJECTIONS_H_
#pragma once


#include "cuviews.h"
#include "spatial.h"
#include "threed/algebra.h"


//
// Defines the projection_group class, a container of projection matrices to adapt magnitudes
// from one polynomial degree to another (mortar method). This class also provides
// public functions to project things (like normal vectors, states, fluxes, etc) from one polynomial
// degree to another.
//


namespace naiveDG
{
    class projection_group
    {
        //
        // A container of projection matrices (mortar method) to adapt solutions from one polynomial
        // degree to another. We access them using operator()(num_points_source, node_mode_source,
        // num_points_dest, node_mode_dest) (see "spatial.h", node_mode is the enum that we use to
        // distinguish between Gauss and GLobatto nodes). It also provides public functions to project
        // properties and surface mappings.
        //

    public:

        using projection_matrix_type = std::vector<scalar>;


        enum class surface_projection_mode
        {
            // defines how we project surface properties
            none = 0u,
            x_only,
            y_only,
            x_and_y

        };


        // insertion (only if the projection matrix does not exist already)
        void insert(const quadrature_group &quadra_source, const quadrature_group &quadra_dest)
        {
            insert_impl(quadra_source, quadra_dest);
        }

        // unchecked access
        const projection_matrix_type& operator()(std::size_t num_points_source, node_mode mode_source, std::size_t num_points_dest, node_mode mode_dest) const
        {
            return access_impl(num_points_source, mode_source, num_points_dest, mode_dest);
        }

        // checked access
        const projection_matrix_type& at(std::size_t num_points_source, node_mode mode_source, std::size_t num_points_dest, node_mode mode_dest) const
        {
            if (contains(num_points_source, mode_source, num_points_dest, mode_dest)) {
                return access_impl(num_points_source, mode_source, num_points_dest, mode_dest);
            }
            else {
                std::runtime_error excp("naiveDG::projection_group: the queried projection matrix has not been inserted.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
        }

        // checks if projection matrix has already been calculated
        bool contains(std::size_t num_points_source, node_mode mode_source, std::size_t num_points_dest, node_mode mode_dest) const
        {
            return contains_impl(num_points_source, mode_source, num_points_dest, mode_dest);
        }


        //
        // Utilities: creation of projection matrices; adaptation of properties and surface mappings
        // from one polynomial degree to another
        //

        // creates a projection matrix given 2 quadrature_groups
        static matrix projection_matrix(const quadrature_group &source, const quadrature_group &dest, bool force_restriction_formula = false)
        {
            //
            // Returns the L2 projection matrix T_source2dest.
            // When source is an quadrature_group of N points, and dest has M points:
            //
            //      * if N <= M, T_source2dest is exactly the polynomial interpolation matrix from source.points to dest.points.
            //
            //      * if N > M, T_source2dest is the restriction matrix, = inv(dest.weights) * transpose(T_dest2source) * source.weigths,
            //        where T_dest2source is the polynomial interpolation matrix from dest.points to source.points
            //
            // If force_restriction_formula == true, we force the function to calculate the restriction matrix (the latter formula),
            // independently from the values of N and M.
            //

            const auto &N = source.num_points();
            const auto &M = dest.num_points();

            if (N <= M && !force_restriction_formula) {
                // degree-boost: direct polynomial interpolation
                return Lagrange_interpolant<scalar>(source.points()).M(dest.points());
            }
            else {
                // degree-reduction, get the restriction matrix: T_source2dest = inv(dest.w) * T_dest2source' * source.w
                const auto T_dest2source = Lagrange_interpolant<scalar>(dest.points()).M(source.points());

                return linsolve<scalar>(diag<scalar>(dest.weights()), T_dest2source.t() * diag<scalar>(source.weights()));

            }


        }


        // returns the adequate surface_projection_mode from "source" to "dest".
        static surface_projection_mode establish_surface_projection_mode(std::size_t num_points_along_x_source, node_mode node_mode_along_x_source,
                                                                         std::size_t num_points_along_y_source, node_mode node_mode_along_y_source,
                                                                         std::size_t num_points_along_x_dest, node_mode node_mode_along_x_dest,
                                                                         std::size_t num_points_along_y_dest, node_mode node_mode_along_y_dest)
        {
            const bool needs_x = node_mode_along_x_source != node_mode_along_x_dest || num_points_along_x_source != num_points_along_x_dest;
            const bool needs_y = node_mode_along_y_source != node_mode_along_y_dest || num_points_along_y_source != num_points_along_y_dest;

            if (needs_x && needs_y) {
                return surface_projection_mode::x_and_y;
            }
            else if (needs_x) {
                return surface_projection_mode::x_only;
            }
            else if (needs_y) {
                return surface_projection_mode::y_only;
            }
            else {
                return surface_projection_mode::none;
            }

        }


        // projection of a surface mapping (normal and tangent vectors, scales)
        std::tuple<std::vector<Vector3d::basis>, std::vector<scalar>>
            project_surface_mapping(const std::vector<Vector3d::basis>& source_bases, const std::vector<scalar> &source_scales,
                                    std::size_t num_points_along_x_source, node_mode node_mode_along_x_source,
                                    std::size_t num_points_along_y_source, node_mode node_mode_along_y_source,
                                    std::size_t num_points_along_x_dest, node_mode node_mode_along_x_dest,
                                    std::size_t num_points_along_y_dest, node_mode node_mode_along_y_dest) const
        {
            //
            // Adapts a "source" face mapping info (normal, tangent1, tangent2, scales == absJa) to a "dest" polynomial degree.
            // What we call "basis" is a Vector3d::basis containing <normal, tangent1, tangent2>, in that order.
            //
            // Both "source_bases" and "source_scales" should be contiguous containers representing column-major matrices
            // (M(i, j) = M[i + (max(i) + 1) * j]). The same holds for outputs "dest_bases" and "dest_scales".
            //

            const auto total_points_dest = num_points_along_x_dest * num_points_along_y_dest;

            std::vector<Vector3d::basis> dest_bases(total_points_dest,
                Vector3d::basis(Vector3d{ 0. }, Vector3d{ 0. }, Vector3d{ 0. }));

            std::vector<scalar> dest_scales(total_points_dest, 0.);

            // T_source2dest projection matrices, contained in the projection_group. User should
            // have previously checked that the required matrices have been pre-calculated and
            // stored in it.
            const auto &T_x = (*this)(num_points_along_x_source, node_mode_along_x_source, num_points_along_x_dest, node_mode_along_x_dest);
            const auto &T_y = (*this)(num_points_along_y_source, node_mode_along_y_source, num_points_along_y_dest, node_mode_along_y_dest);

            for (auto jd = 0u; jd < num_points_along_y_dest; ++jd) {
                for (auto id = 0u; id < num_points_along_x_dest; ++id) {
                    const auto ij_d = id + num_points_along_x_dest * jd;

                    auto &n = std::get<0>(dest_bases[ij_d]);
                    auto &tan1 = std::get<1>(dest_bases[ij_d]);
                    auto &tan2 = std::get<2>(dest_bases[ij_d]);
                    auto &scale = dest_scales[ij_d];

                    // project
                    for (auto js = 0u; js < num_points_along_y_source; ++js) {
                        const auto jd_js = jd + num_points_along_y_dest * js;

                        for (auto is = 0u; is < num_points_along_x_source; ++is) {
                            const auto id_is = id + num_points_along_x_dest * is;

                            const auto ij_s = is + num_points_along_x_source * js;

                            const auto T = T_x[id_is] * T_y[jd_js];

                            const auto &n_source = std::get<0>(source_bases[ij_s]);
                            const auto &tan1_source = std::get<1>(source_bases[ij_s]);
                            const auto &scale_source = source_scales[ij_s];

                            n += (T * n_source);
                            tan1 += (T * tan1_source);
                            scale += (T * scale_source);

                        }
                    }

                    // ensure frame correctness
                    n.normalize();
                    tan1 = (tan1 - dot(n, tan1) * n).normalize();
                    tan2 = cross(n, tan1).normalize();

                }
            }

            return std::make_tuple(dest_bases, dest_scales);

        }


        // projection of a surface property. We project a "source" onto a "dest" (them representing
        // properties, like a state or a flux, that have different polynomial degrees). The
        // "source" can be either a contiguous container (like std::vector) or a surface_view.
        // The "dest" is always a contiguous container. We need to define access and assignment
        // operations to cover these cases.
    private:

        template<typename S, typename = void>
        struct get_const_accessor {};
        template<typename S>
        struct get_const_accessor<S, std::void_t<std::enable_if_t<tr7::has_bracket_op<S>::value>>>
        {
            // the accessor for a contiguous container
            static constexpr auto value = [](const S& s, std::size_t i, std::size_t j, std::size_t N) -> const typename S::value_type&{ return s[i + N * j]; };
        };
        template<typename S>
        struct get_const_accessor<S, std::void_t<std::enable_if_t<is_surface_cuview<S>::value || tr7::is_tr7_surface_view<S>::value>>>
        {
            // the accessor for a surface_view
            static constexpr auto value = [](const S& s, std::size_t i, std::size_t j, std::size_t N) -> const typename S::value_type&{ (void)N; return s(i, j); };
        };

        template<typename SourceType, typename... Args,
                 typename std::enable_if_t<!tr7::is_tr7_surface_view<SourceType>::value && !is_surface_cuview<SourceType>::value>* = nullptr>
        static void assignment(const SourceType &source, SourceType &dest, Args...)
        {
            // the assignment when "source" and "dest" are both contiguous containers, like std::vectors.
            dest = source;
        }
        template<template<class> class SurfView, typename UnderlyingSourceType, typename DestType,
                 typename std::enable_if_t<tr7::is_tr7_surface_view<SurfView<UnderlyingSourceType>>::value || is_surface_cuview<SurfView<UnderlyingSourceType>>::value>* = nullptr>
        static void assignment(const SurfView<UnderlyingSourceType> &source, DestType &dest, std::size_t num_points_along_x, std::size_t num_points_along_y)
        {
            // the assignment when "source" is a surface_view (only has access through operator()(i, j)), and "dest" a contiguous container
            for (auto j = 0u; j < num_points_along_y; ++j) {
                for (auto i = 0u; i < num_points_along_x; ++i) {
                    dest[i + num_points_along_x * j] = source(i, j);
                }
            }
        }


    public:

        template<typename SourceType, typename DestType, typename SourceAccessor = decltype(get_const_accessor<SourceType>::value)>
        void project_surface_property(surface_projection_mode projtype,
                                      const SourceType &source, DestType &dest,
                                      std::size_t num_points_along_x_source, node_mode node_mode_along_x_source,
                                      std::size_t num_points_along_y_source, node_mode node_mode_along_y_source,
                                      std::size_t num_points_along_x_dest, node_mode node_mode_along_x_dest,
                                      std::size_t num_points_along_y_dest, node_mode node_mode_along_y_dest,
                                      SourceAccessor access = get_const_accessor<SourceType>::value) const
        {
            //
            // Projects "source" onto "dest" using the projection matrices stored in "this".
            // User should have previously checked that the required matrices have been pre-calculated and
            // stored in it.
            //
            // "dest" should be a contiguous container representing column-major matrices
            // (M(i, j) = M[i + (max(i) + 1) * j]). "source" can be either a contiguous container
            // like "dest" or a surface_view.
            //
            // Since this is a simulation function, we need to avoid allocations, so "dest" should already
            // have the adequate size ( = num_points_along_x_dest * num_points_along_y_dest) on entry.
            //
            // Elements of "source" are accessed through a (compilation) proxy SourceAccessor, to cover the
            // case in which "source" is a surface_view (a class for which operator[] doesn't make sense).
            //

            switch (projtype) {
            case surface_projection_mode::none: {
                // just assign
                assignment(source, dest, num_points_along_x_dest, num_points_along_y_dest);
                break;
            }
            case surface_projection_mode::x_only: {

                // fetch adaptation matrix
                const auto &T_x = (*this)(num_points_along_x_source, node_mode_along_x_source, num_points_along_x_dest, node_mode_along_x_dest);

#ifndef _PROJECT_ALT
                // x-project
                for (auto dcount = 0u; dcount < num_points_along_x_dest * num_points_along_y_dest; ++dcount) {
                    dest[dcount] = 0.; // we cannot use std::fill because of the MPI_border sendbuffer implementation...
                }
                for (auto jd = 0u; jd < num_points_along_y_dest; ++jd) {
                    for (auto is = 0u; is < num_points_along_x_source; ++is) {
                        const auto &prop = access(source, is, jd, num_points_along_x_source);

                        for (auto id = 0u; id < num_points_along_x_dest; ++id) {
                            dest[id + num_points_along_x_dest * jd] += T_x[id + num_points_along_x_dest * is] * prop;
                        }
                    }
                }
#else
                // x-project (another version)
                auto dcount = 0u;
                for (auto jd = 0u; jd < num_points_along_y_dest; ++jd) {
                    for (auto id = 0u; id < num_points_along_x_dest; ++id) {
                        dest[dcount] = 0.;

                        for (auto is = 0u; is < num_points_along_x_source; ++is) {
                            dest[dcount] += T_x[id + num_points_along_x_dest * is] * access(source, is, jd, num_points_along_x_source);
                        }
                        ++dcount;
                    }
                }
#endif

                break;
            }
            case surface_projection_mode::y_only: {

                // fetch adaptation matrix
                const auto &T_y = (*this)(num_points_along_y_source, node_mode_along_y_source, num_points_along_y_dest, node_mode_along_y_dest);

#ifndef _PROJECT_ALT
                // y-project
                for (auto dcount = 0u; dcount < num_points_along_x_dest * num_points_along_y_dest; ++dcount) {
                    dest[dcount] = 0.; // we cannot use std::fill because of the MPI_border sendbuffer implementation...
                }
                for (auto js = 0u; js < num_points_along_y_source; ++js) {
                    for (auto jd = 0u; jd < num_points_along_y_dest; ++jd) {
                        const auto &Tj = T_y[jd + num_points_along_y_dest * js];

                        for (auto id = 0u; id < num_points_along_x_dest; ++id) {
                            dest[id + num_points_along_x_dest * jd] += Tj * access(source, id, js, num_points_along_x_source);
                        }
                    }
                }

#else
                // y-project (another version)
                auto dcount = 0u;
                for (auto jd = 0u; jd < num_points_along_y_dest; ++jd) {
                    for (auto id = 0u; id < num_points_along_x_dest; ++id) {
                        dest[dcount] = 0.;

                        for (auto js = 0u; js < num_points_along_y_source; ++js) {
                            dest[dcount] += T_y[jd + num_points_along_y_dest * js] * access(source, id, js, num_points_along_x_source);
                        }
                        ++dcount;
                    }
                }
#endif

                break;
            }
            case surface_projection_mode::x_and_y: {

                // fetch adaptation matrices
                const auto &T_x = (*this)(num_points_along_x_source, node_mode_along_x_source, num_points_along_x_dest, node_mode_along_x_dest);
                const auto &T_y = (*this)(num_points_along_y_source, node_mode_along_y_source, num_points_along_y_dest, node_mode_along_y_dest);

#ifndef _PROJECT_ALT
                // xy-project
                for (auto dcount = 0u; dcount < num_points_along_x_dest * num_points_along_y_dest; ++dcount) {
                    dest[dcount] = 0.; // we cannot use std::fill because of the MPI_border sendbuffer implementation...
                }
                for (auto js = 0u; js < num_points_along_y_source; ++js) {
                    for (auto jd = 0u; jd < num_points_along_y_dest; ++jd) {
                        const auto &Tj = T_y[jd + js * num_points_along_y_dest];

                        for (auto is = 0u; is < num_points_along_x_source; ++is) {
                            const auto &prop = access(source, is, js, num_points_along_x_source);

                            for (auto id = 0u; id < num_points_along_x_dest; ++id) {
                                dest[id + num_points_along_x_dest * jd] += T_x[id + num_points_along_x_dest * is] * Tj * prop;
                            }

                        }
                    }
                }

#else
                // xy-project (another version)
                auto dcount = 0u;
                for (auto jd = 0u; jd < num_points_along_y_dest; ++jd) {
                    for (auto id = 0u; id < num_points_along_x_dest; ++id) {
                        dest[dcount] = 0.;

                        for (auto js = 0u; js < num_points_along_y_source; ++js) {
                            const auto &Tj = T_y[jd + js * num_points_along_y_dest];

                            for (auto is = 0u; is < num_points_along_x_source; ++is) {
                                dest[dcount] += T_neigh2mortar_x[id + num_points_along_x_dest * is] * Tj * access(source, is, js, num_points_along_x_source);
                            }
                        }
                        ++dcount;
                    }
                }
#endif
                break;
            }
            }


        }


    private:

        //
        // Implementation using std::vectors as containers of projection matrices. We'll have 4 containers,
        // to take into account projections beween different node_modes (Gauss->Gauss, GLobatto->Gauss, Gauss->GLobatto,
        // GLobatto->GLobatto).
        //

        // data members
        std::array<std::size_t, 4> _sizes{ 5u, 0, 0, 5u }; // the space we preallocate for each container of matrices

        std::array<std::vector<projection_matrix_type>, 4> _matrices{ std::vector<projection_matrix_type>(_sizes[0] * _sizes[0]),   // Gauss2Gauss
                                                                      std::vector<projection_matrix_type>(_sizes[1] * _sizes[1]),   // GLobatto2Gauss
                                                                      std::vector<projection_matrix_type>(_sizes[2] * _sizes[2]),   // Gauss2GLobatto
                                                                      std::vector<projection_matrix_type>(_sizes[3] * _sizes[3]) }; // GLobatto2GLobatto

        // should access the containers
        const projection_matrix_type& access_impl(std::size_t num_points_source, node_mode mode_source, std::size_t num_points_dest, node_mode mode_dest) const
        {
            const auto t = static_cast<std::size_t>(mode_source) + 2 * static_cast<std::size_t>(mode_dest);
            return _matrices[t][(num_points_source - 1) + _sizes[t] * (num_points_dest - 1)];
        }

        // should check if matrix exists
        bool contains_impl(std::size_t num_points_source, node_mode mode_source, std::size_t num_points_dest, node_mode mode_dest) const
        {
            const auto t = static_cast<std::size_t>(mode_source) + 2 * static_cast<std::size_t>(mode_dest);
            const auto N = _sizes[t];
            if (num_points_source <= N && num_points_dest <= N) {
                return !_matrices[t][(num_points_source - 1) + N * (num_points_dest - 1)].empty();
            }
            else {
                return false;
            }
        }

        // should insert a new matrix & resize containers of matrices
        void insert_impl(const quadrature_group &quadra_source, const quadrature_group &quadra_dest)
        {
            const auto ns = quadra_source.num_points();
            const auto nd = quadra_dest.num_points();

            if (!contains_impl(ns, quadra_source.mode(), nd, quadra_dest.mode())) {

                // allocate space to hold more matrices if necessary
                const auto Nnew = std::max(ns, nd);
                const auto t = static_cast<std::size_t>(quadra_source.mode()) + 2 * static_cast<std::size_t>(quadra_dest.mode());
                auto &N = _sizes[t];
                if (Nnew > N) {
                    resizemat(_matrices[t], N, N, Nnew, Nnew);
                    N = Nnew;
                }

                // calculate the matrix
                const auto idx = (ns - 1) + N * (nd - 1);
                if (ns != nd || quadra_source.mode() != quadra_dest.mode()) {
                    _matrices[t][idx] = projection_group::projection_matrix(quadra_source, quadra_dest);
                }
                else {
                    _matrices[t][idx] = eye<scalar>(ns);
                }

            }

        }


    };


}


#endif