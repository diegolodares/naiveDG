#include "threed/mapping_evaluator.h"


namespace naiveDG
{
#ifdef _MSC_VER
    // disable Visual Studio 2015 buggy warning ("not all control paths return a value") when
    // using the enum class naiveDG::side
#pragma warning(push)
#pragma warning(disable : 4715)
#elif defined(__GNUC__) || defined(__GNUG__)
    // disable g++ buggy warning ("not all control paths return a value") when
    // using the enum class naiveDG::side
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif


    Mapping_evaluator::Mapping_evaluator(const Mapping &m,
                                         const interpolation_group &interp_x_,
                                         const interpolation_group &interp_y_,
                                         const interpolation_group &interp_z_) :
        _m{ m },
        _interp_x{ interp_x_ },
        _interp_y{ interp_y_ },
        _interp_z{ interp_z_ },
        _framesign{ calculate_framesign(_m) }
    {
        evaluate();
    }


    std::tuple<const interpolation_group &, const interpolation_group &> Mapping_evaluator::interp(side s) const
    {
        switch (s) {
        case side::front: case side::back:
            return std::tie(_interp_x, _interp_z);
        case side::bottom: case side::top:
            return std::tie(_interp_x, _interp_y);
        case side::right: case side::left:
            return std::tie(_interp_y, _interp_z);
#ifdef __INTEL_COMPILER
            // I'm unable to make the #pragma warning disable work for the Intel compiler...
            // it is an enum class, for fuck's sake!
        default: throw;
#endif
        }
    }

    std::tuple<const std::size_t &, const std::size_t &> Mapping_evaluator::num_points(side s) const
    {
        switch (s) {
        case side::front: case side::back:
            return std::tie(_interp_x.num_points(), _interp_z.num_points());
        case side::bottom: case side::top:
            return std::tie(_interp_x.num_points(), _interp_y.num_points());
        case side::right: case side::left:
            return std::tie(_interp_y.num_points(), _interp_z.num_points());
#ifdef __INTEL_COMPILER
            // I'm unable to make the #pragma warning disable work for the Intel compiler...
            // it is an enum class, for fuck's sake!
        default: throw;
#endif
        }
    }

    const std::size_t& Mapping_evaluator::total_points(side s) const
    {
        switch (s) {
        case side::front: case side::back:
            return _total_points.frontback;
        case side::bottom: case side::top:
            return _total_points.bottomtop;
        case side::right: case side::left:
            return _total_points.rightleft;
#ifdef __INTEL_COMPILER
            // I'm unable to make the #pragma warning disable work for the Intel compiler...
            // it is an enum class, for fuck's sake!
        default: throw;
#endif
        }
    }


    void Mapping_evaluator::resize()
    {
        if (!eq_fp<float>(_framesign, calculate_framesign(_m))) {
            std::runtime_error excp("naiveDG::Mapping_evaluator::resize: mapping modifications that alter the local axes' orientation are never allowed.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        evaluate();
    }


    void Mapping_evaluator::evaluate()
    {
        //
        // Evaluates volumetric properties. We evaluate the mapping
        // at the Chebyshev-Gauss-Lobatto support grid provided by interp_x, _y, _z, and then
        // take it to the common grid defined also by interp_x, _y, _z.
        //

        // my num_points
        const auto &N = _interp_x.num_points();
        const auto &M = _interp_y.num_points();
        const auto &R = _interp_z.num_points();


        // total points of surfaces and volume
        _total_points = decltype(_total_points){ N * R,       // frontback
                                                 N * M,       // bottomtop
                                                 M * R,       // rightleft
                                                 N * M * R }; // volume


        // evaluate coordinates
        _coordinates = _m(_interp_x.points(), _interp_y.points(), _interp_z.points());


        // evaluate contrabasis & jacobian:
        // the contravariant basis can be calculated in 2 distinct forms,
        // the cross form (classic) and the invariant form (safer, since
        // it ensures the "metric identities" (see Kopriva's book and Kopriva2006))
        _contravariant_basis.resize(_total_points.volume);
        std::fill(_contravariant_basis.begin(), _contravariant_basis.end(), Vector3d::basis{ Vector3d{ 0. }, Vector3d{ 0. }, Vector3d{ 0. } });

        auto &jac = _invJ;
        jac.resize(_total_points.volume);
        std::fill(jac.begin(), jac.end(), 0.);

        const auto &support_grid_x = _interp_x.support_grid();
        const auto &support_grid_y = _interp_y.support_grid();
        const auto &support_grid_z = _interp_z.support_grid();

        const auto &Ns = support_grid_x.num_points();
        const auto &Ms = support_grid_y.num_points();
        const auto &Rs = support_grid_z.num_points();
        const auto total_points_s = Ns * Ms * Rs;


        const auto get_contrabasis_in_invariant_form = (N > 1) && (M > 1) && (R > 1); // the invariant form formula does not work well for 1D or 2D elements

        if (get_contrabasis_in_invariant_form) {
            // prepare to calculate the discrete invariant form of the contrabasis:
            // get the coordinates combinations at the support grid points. We exploit
            // these calculations to also get the Jacobian at the support grid.
            std::vector<Vector3d> coords_product_1(total_points_s);
            std::vector<Vector3d> coords_product_2(total_points_s);
            std::vector<Vector3d> coords_product_3(total_points_s);
            std::vector<scalar> jac_s(total_points_s);
            for (auto ks = 0u; ks < Rs; ++ks) {
                const auto &zeta_s = support_grid_z.points()[ks];

                for (auto js = 0u; js < Ms; ++js) {
                    const auto &eta_s = support_grid_y.points()[js];

                    for (auto is = 0u; is < Ns; ++is) {
                        const auto &chi_s = support_grid_x.points()[is];

                        const auto ijk_s = is + Ns * (js + Ms * ks);

                        // coordinates at the support grid
                        const auto x_s = _m(chi_s, eta_s, zeta_s);

                        // covariant basis at the support point
#ifdef _MSC_VER
                        Vector3d a_chi_s, a_eta_s, a_zeta_s;
                        std::tie(a_chi_s, a_eta_s, a_zeta_s)
#else
                        const auto [a_chi_s, a_eta_s, a_zeta_s]
#endif
                            = _m.covariant_basis(chi_s, eta_s, zeta_s);

                        // coordinates combinations: we'll use them for the invariant form formula
                        coords_product_1[ijk_s] = x_s.z() * Vector3d { a_chi_s.y(), a_eta_s.y(), a_zeta_s.y() } - x_s.y() * Vector3d { a_chi_s.z(), a_eta_s.z(), a_zeta_s.z() };
                        coords_product_2[ijk_s] = x_s.x() * Vector3d { a_chi_s.z(), a_eta_s.z(), a_zeta_s.z() } - x_s.z() * Vector3d { a_chi_s.x(), a_eta_s.x(), a_zeta_s.x() };
                        coords_product_3[ijk_s] = x_s.y() * Vector3d { a_chi_s.x(), a_eta_s.x(), a_zeta_s.x() } - x_s.x() * Vector3d { a_chi_s.y(), a_eta_s.y(), a_zeta_s.y() };

                        // since we've calculated the covariant basis, we can also calculate
                        // the jacobian at the support grid point
                        jac_s[ijk_s] = _m.J(a_chi_s, a_eta_s, a_zeta_s);

                    }
                }
            }

            // compute the discrete curls of the coordinates combinations, from them obtain the
            // contravariant basis in invariant form, and finally interpolate everything to
            // the common grid
            for (auto ks = 0u; ks < Rs; ++ks) {
                for (auto js = 0u; js < Ms; ++js) {
                    for (auto is = 0u; is < Ns; ++is) {
                        const auto ijk_s = is + Ns * (js + Ms * ks);

                        // discrete gradients of each coords_product at the support point:
                        // first element is d/dx, second is d/dy, third is d/dz
                        std::array<Vector3d, 3> grad_coords_product_1{ Vector3d{ 0. }, Vector3d{ 0. }, Vector3d{ 0. } };
                        std::array<Vector3d, 3> grad_coords_product_2{ Vector3d{ 0. }, Vector3d{ 0. }, Vector3d{ 0. } };
                        std::array<Vector3d, 3> grad_coords_product_3{ Vector3d{ 0. }, Vector3d{ 0. }, Vector3d{ 0. } };

                        // d/dx
                        for (auto c = 0u; c < Ns; ++c) {
                            const auto cjk = c + Ns * (js + Ms * ks);
                            grad_coords_product_1[0] += support_grid_x.D()(is, c) * coords_product_1[cjk];
                            grad_coords_product_2[0] += support_grid_x.D()(is, c) * coords_product_2[cjk];
                            grad_coords_product_3[0] += support_grid_x.D()(is, c) * coords_product_3[cjk];
                        }

                        // d/dy
                        for (auto c = 0u; c < Ms; ++c) {
                            const auto ick = is + Ns * (c + Ms * ks);
                            grad_coords_product_1[1] += support_grid_y.D()(js, c) * coords_product_1[ick];
                            grad_coords_product_2[1] += support_grid_y.D()(js, c) * coords_product_2[ick];
                            grad_coords_product_3[1] += support_grid_y.D()(js, c) * coords_product_3[ick];
                        }

                        // d/dz
                        for (auto c = 0u; c < Rs; ++c) {
                            const auto ijc = is + Ns * (js + Ms * c);
                            grad_coords_product_1[2] += support_grid_z.D()(ks, c) * coords_product_1[ijc];
                            grad_coords_product_2[2] += support_grid_z.D()(ks, c) * coords_product_2[ijc];
                            grad_coords_product_3[2] += support_grid_z.D()(ks, c) * coords_product_3[ijc];
                        }

                        // curls of the coords_products, calculated from the gradients
                        const auto curl_1 = Vector3d{ grad_coords_product_1[1].z() - grad_coords_product_1[2].y(),
                                                      grad_coords_product_1[2].x() - grad_coords_product_1[0].z(),
                                                      grad_coords_product_1[0].y() - grad_coords_product_1[1].x() };

                        const auto curl_2 = Vector3d{ grad_coords_product_2[1].z() - grad_coords_product_2[2].y(),
                                                      grad_coords_product_2[2].x() - grad_coords_product_2[0].z(),
                                                      grad_coords_product_2[0].y() - grad_coords_product_2[1].x() };

                        const auto curl_3 = Vector3d{ grad_coords_product_3[1].z() - grad_coords_product_3[2].y(),
                                                      grad_coords_product_3[2].x() - grad_coords_product_3[0].z(),
                                                      grad_coords_product_3[0].y() - grad_coords_product_3[1].x() };


                        // contravariant vectors in invariant form at the support grid point (is, js, ks)
                        const auto Ja_xs = -0.5 * Vector3d{ curl_1.x(), curl_2.x(), curl_3.x() };
                        const auto Ja_ys = -0.5 * Vector3d{ curl_1.y(), curl_2.y(), curl_3.y() };
                        const auto Ja_zs = -0.5 * Vector3d{ curl_1.z(), curl_2.z(), curl_3.z() };


                        // interpolate jacobian & contrabasis to the common grid
                        for (auto k = 0u; k < R; ++k) {
                            for (auto j = 0u; j < M; ++j) {
                                for (auto i = 0u; i < N; ++i) {
                                    const auto ijk = i + N * (j + M * k);

                                    const auto support2common = support_grid_x.T_me2common()(i, is) *
                                                                support_grid_y.T_me2common()(j, js) *
                                                                support_grid_z.T_me2common()(k, ks);

                                    // contrabasis at the commmon grid
                                    auto &Ja_x = std::get<0>(_contravariant_basis[ijk]);
                                    auto &Ja_y = std::get<1>(_contravariant_basis[ijk]);
                                    auto &Ja_z = std::get<2>(_contravariant_basis[ijk]);

                                    Ja_x += support2common * Ja_xs;
                                    Ja_y += support2common * Ja_ys;
                                    Ja_z += support2common * Ja_zs;

                                    // jacobian at the common grid
                                    jac[ijk] += support2common * jac_s[ijk_s];

                                }
                            }
                        }


                    }
                }
            }


        }
        else {
            // compute the Jacobian & the contrabasis (in classic crossform) at the
            // support grid, and interpolate them to the common grid
            for (auto ks = 0u; ks < Rs; ++ks) {
                const auto &zeta_s = support_grid_z.points()[ks];

                for (auto js = 0u; js < Ms; ++js) {
                    const auto &eta_s = support_grid_y.points()[js];

                    for (auto is = 0u; is < Ns; ++is) {
                        const auto &chi_s = support_grid_x.points()[is];

                        // covariant basis at the support point
#ifdef _MSC_VER
                        Vector3d a_chi_s, a_eta_s, a_zeta_s;
                        std::tie(a_chi_s, a_eta_s, a_zeta_s)
#else
                        const auto [a_chi_s, a_eta_s, a_zeta_s]
#endif
                            = _m.covariant_basis(chi_s, eta_s, zeta_s);

                        // jacobian at the support point
                        const auto Js = _m.J(a_chi_s, a_eta_s, a_zeta_s);

                        // contavariant_basis at the support point: the mapping provides us with
                        // the classic crossform
#ifdef _MSC_VER
                        Vector3d Ja_xs, Ja_ys, Ja_zs;
                        std::tie(Ja_xs, Ja_ys, Ja_zs)
#else
                        const auto [Ja_xs, Ja_ys, Ja_zs]
#endif
                            = _m.contravariant_basis(a_chi_s, a_eta_s, a_zeta_s);

                        // interpolate these values to the common grid
                        for (auto k = 0u; k < R; ++k) {
                            for (auto j = 0u; j < M; ++j) {
                                for (auto i = 0u; i < N; ++i) {
                                    const auto ijk = i + N * (j + M * k);

                                    const auto support2common = support_grid_x.T_me2common()(i, is) *
                                                                support_grid_y.T_me2common()(j, js) *
                                                                support_grid_z.T_me2common()(k, ks);

                                    // Ja_x, y, z at the commmon grid
                                    auto &Ja_x = std::get<0>(_contravariant_basis[ijk]);
                                    auto &Ja_y = std::get<1>(_contravariant_basis[ijk]);
                                    auto &Ja_z = std::get<2>(_contravariant_basis[ijk]);

                                    Ja_x += support2common * Ja_xs;
                                    Ja_y += support2common * Ja_ys;
                                    Ja_z += support2common * Ja_zs;

                                    // jacobian at the common grid
                                    jac[ijk] += support2common * Js;

                                }
                            }
                        }

                    }
                }
            }


        }


        // calculate the volume through quadrature in the common grid
        _volume = 0.;
        for (auto k = 0u; k < R; ++k) {
            for (auto j = 0u; j < M; ++j) {
                for (auto i = 0u; i < N; ++i) {
                    const auto ijk = i + N * (j + M * k);
                    _volume += _interp_x.weights()[i] * _interp_y.weights()[j] * _interp_z.weights()[k] * jac[ijk];
                }
            }
        }

        // volume should always be positive (the integral of J could be negative if,
        // for example, the mapping has a left-hand-sided frame), so...
        _volume = std::abs(_volume);


        // invert all jacobian values at the commmon grid points to get invJ. We are not interested in having inf values,
        // or a value that multiplied by any scalar > 1 would yield nan (like std::numeric_limits<scalar>::max() would)
        std::transform(jac.cbegin(), jac.cend(), _invJ.begin(), [](scalar J) -> scalar
            {
                return std::copysign(static_cast<scalar>(1.), J) / std::max(std::abs(J), std::numeric_limits<scalar>::epsilon());
            });


// macro cleanup
#undef IF_

    }


    auto Mapping_evaluator::conforming_side_evaluation(side s,
                                                       bool transpose_results,
                                                       bool reverse_results_along_x,
                                                       bool reverse_results_along_y) const -> surface_data
    {
        //
        // Returns [[normals, tangent1, tangent2], scales, area] for the queried face (scales == abs(Ja)), as std::vectors
        // representing column-major matrices (where x varies along the rows, and y along the columns). Uses the element's
        // own interpolation_group information. With transpose_results, reverse_results_along_x, reverse_results_along_y,
        // applies transformations to the resulting std::vectors in order to return them in an adequate order (remember
        // that transposition takes precedence over axis reversion).
        //

        auto side_evaluation_result = conforming_side_evaluation_impl(s);

        // we'll may have to transform it...
        if (transpose_results || reverse_results_along_x || reverse_results_along_y) {
            const auto np = num_points(s);
            auto Nx = std::get<0>(np);
            auto Ny = std::get<1>(np);

            // get the two matrices from the output surface_data and transform them
            auto &mat1 = std::get<0>(side_evaluation_result);
            auto &mat2 = std::get<1>(side_evaluation_result);

            if (transpose_results) {
                // matrix transpose of the matrices
                transpose(mat1, Nx, Ny);
                transpose(mat2, Nx, Ny);
                std::swap(Nx, Ny);
            }
            if (reverse_results_along_x) {
                // row reversion of the matrices
                flipud(mat1, Nx, Ny);
                flipud(mat2, Nx, Ny);
            }
            if (reverse_results_along_y) {
                // column reversion of the matrices
                fliplr(mat1, Nx, Ny);
                fliplr(mat2, Nx, Ny);
            }

        }

        return side_evaluation_result;

    }

    auto Mapping_evaluator::conforming_side_evaluation_impl(side s) const -> surface_data
    {
        //
        // Returns [[normals, tangent1, tangent2], scales, area] for the queried face (scales == abs(Ja)), as std::vectors representing column-major matrices
        // (where x varies along the rows, and y along the columns).
        //
        // We will obtain the contravariant vector at the face by interpolating the volumetric ones: this is better than evaluating _m.contravariant_basis()
        // at the face points (see Kopriva2006, we want to enforce the metric identities)
        //
        // Note: normals ALWAYS point outwards, and can be obtained using:
        //
        //        normal = contravariant * contra2normal, where
        //        contra2normal = (+-) * sign(J) / norm(contravariant), where (+-) = +  for the back, top and right sides; and (+-) = - for the front, left and bottom sides
        //
        // Note: tangent1 can be obtained with a face covariant vector (by evaluating the mapping at the face), ensuring that it is truly orthogonal to the normal
        //       vector (tangent1 = (covariant - dot(covariant, normal) * normal).normalize()) and tangent2 with cross(normal, tangent1)
        //
        // Note:
        //
        //    * For the right and left sides, we need the first vector of the contravariant basis (contravariant_right/left = Ja_x),
        //    and the second vector of the covariant basis (a_y). The tangent2 vector is obtained with a cross.
        //
        //    * For the front and back sides, we need the second vector of the contravariant basis (contravariant_front/back = Ja_y),
        //    and the first vector of the covariant basis (a_x). The tangent2 vector is obtained with a cross.
        //
        //    * For the bottom and top sides, we need the third vector of the contravariant basis (contravariant_bottom/top = Ja_z),
        //    and the first vector of the covariant basis (a_x). The tangent2 vector is obtained with a cross.
        //


#define _SIDE_CHARACTERIZATION(_MY_X, _MY_Y, _MY_Z, _MY_CONTRASIGN, _MY_TAN1) \
                              for (auto j = 0u; j < Mf; ++j) { \
                                  const auto &y_face = quadra_y_face.points()[j]; \
                                      for (auto i = 0u; i < Nf; ++i) { \
                                          const auto ij = i + Nf * j; \
                                          const auto &x_face = quadra_x_face.points()[i]; \
                                          \
                                          Vector3d a_x, a_y, a_z; \
                                          std::tie(a_x, a_y, a_z) = _m.covariant_basis(_MY_X, _MY_Y, _MY_Z); \
                                          const auto &Ja = Ja_face[ij]; \
                                          const auto &absJa{ scales[ij] = Ja.safe_norm() }; \
                                          const auto contra2normal = _MY_CONTRASIGN / absJa * sign(_m.J(a_x, a_y, a_z)); \
                                          \
                                          auto &normal = std::get<0>(normal_tan1_tan2[ij]); \
                                          auto &tan1 = std::get<1>(normal_tan1_tan2[ij]); \
                                          auto &tan2 = std::get<2>(normal_tan1_tan2[ij]); \
                                          normal = Ja * contra2normal; \
                                          tan1 = (_MY_TAN1 - dot(normal, _MY_TAN1) * normal).normalize(); \
                                          tan2 = cross(normal, tan1).normalize(); \
                                      } \
                              }


        // side area & side contravariant vectors
#ifdef _MSC_VER
        scalar area;
        std::vector<Vector3d> Ja_face;
        std::tie(area, Ja_face)
#else
        const auto [area, Ja_face]
#endif
            = side_area(s);

        // quadrature groups at the face
        const auto quadras_face = interp(s);
        const auto &quadra_x_face = std::get<0>(quadras_face);
        const auto &quadra_y_face = std::get<1>(quadras_face);

        // operate on the face
        const auto &Nf = quadra_x_face.num_points();
        const auto &Mf = quadra_y_face.num_points();
        std::vector<Vector3d::basis> normal_tan1_tan2(Nf * Mf);
        std::vector<scalar> scales(Nf * Mf);

        switch (s) {
        case side::front: {
            _SIDE_CHARACTERIZATION(x_face, -1., y_face,  // the point where we evaluate the mapping (in this case x = x_face, y == -1., z = y_face)
                                   -1.,                  // the sign of the contra2normal formula
                                   a_x)                  // the covariant vector we need to calculate tangent1
            break;
        }
        case side::back: {
            _SIDE_CHARACTERIZATION(x_face, +1., y_face,  // the point where we evaluate the mapping  (in this case x = x_face, y == +1., z = y_face)
                                   +1.,                  // the sign of the contra2normal formula
                                   a_x)                  // the covariant vector we need to calculate tangent1
                break;
        }
        case side::bottom: {
            _SIDE_CHARACTERIZATION(x_face, y_face, -1.,  // the point where we evaluate the mapping (in this case x = x_face, y == y_face, z = -1)
                                   -1.,                  // the sign of the contra2normal formula
                                   a_x)                  // the covariant vector we need to calculate tangent1
                break;
        }
        case side::right: {
            _SIDE_CHARACTERIZATION(+1., x_face, y_face,  // the point where we evaluate the mapping (in this case x = 1., y == x_face, z = y_face)
                                   +1.,                  // the sign of the contra2normal formula
                                   a_y)                  // the covariant vector we need to calculate tangent1
                break;
        }
        case side::top: {
            _SIDE_CHARACTERIZATION(x_face, y_face, +1.,  // the point where we evaluate the mapping (in this case x = x_face, y == y_face, z = +1)
                                   +1.,                  // the sign of the contra2normal formula
                                   a_x)                  // the covariant vector we need to calculate tangent1
                break;
        }
        case side::left: {
            _SIDE_CHARACTERIZATION(-1., x_face, y_face,  // the point where we evaluate the mapping (in this case x = -1., y == x_face, z = y_face)
                                   -1.,                  // the sign of the contra2normal formula
                                   a_y)                  // the covariant vector we need to calculate tangent1
                break;
        }
#ifdef __INTEL_COMPILER
            // I'm unable to make the #pragma warning disable work for the Intel compiler...
            // it is an enum class, for fuck's sake!
        default: throw;
#endif
        }

        return surface_data{ normal_tan1_tan2, scales, area };

        // macro cleanup
#undef _SIDE_CHARACTERIZATION


    }


    std::tuple<scalar, std::vector<Vector3d>> Mapping_evaluator::side_area(side s) const
    {
        //
        // Returns the area of a side and the contravariant vectors along the surface that were used to calculate it
        //

        // area integral
        static const auto area_calculation = [](const quadrature_group &quadra_x_face, const quadrature_group &quadra_y_face,
            const std::vector<Vector3d> &Ja_face) -> scalar
        {
            const auto &Nf = quadra_x_face.num_points();
            const auto &Mf = quadra_y_face.num_points();

            scalar area = 0.;
            for (auto j = 0u; j < Mf; ++j) {
                for (auto i = 0u; i < Nf; ++i) {
                    const auto absJa = Ja_face[i + Nf * j].safe_norm();
                    area += absJa * quadra_x_face.weights()[i] * quadra_y_face.weights()[j];
                }
            }
            return area;
        };

        // quadrature groups at the face
        const auto quadras_face = interp(s);
        const auto &quadra_x_face = std::get<0>(quadras_face);
        const auto &quadra_y_face = std::get<1>(quadras_face);

        // contravariant vectors at the face
        static const auto get_Ja_x = [](const Vector3d::basis &contrabasis_at_point) -> Vector3d { return std::get<0>(contrabasis_at_point); };
        static const auto get_Ja_y = [](const Vector3d::basis &contrabasis_at_point) -> Vector3d { return std::get<1>(contrabasis_at_point); };
        static const auto get_Ja_z = [](const Vector3d::basis &contrabasis_at_point) -> Vector3d { return std::get<2>(contrabasis_at_point); };

        std::vector<Vector3d> Ja_face;
        switch (s) {
        case side::front: case side::back:
            Ja_face = take2side(s, _contravariant_basis, get_Ja_y);
            break;
        case side::bottom: case side::top:
            Ja_face = take2side(s, _contravariant_basis, get_Ja_z);
            break;
        case side::right: case side::left:
            Ja_face = take2side(s, _contravariant_basis, get_Ja_x);
            break;
#ifdef __INTEL_COMPILER
            // I'm unable to make the #pragma warning disable work for the Intel compiler...
            // it is an enum class, for fuck's sake!
        default: throw;
#endif
        }

        // calculate area and return
        const scalar area = area_calculation(quadra_x_face, quadra_y_face, Ja_face);

        return std::make_tuple(area, Ja_face);

    }

    std::vector<Vector3d> Mapping_evaluator::side_coordinates(side s) const
    {
        //
        // Returns the coordinates of a side of the mapping, as a vector that represents
        // a col-major matrix.
        //

        std::vector<Vector3d> ret;
        ret.reserve(total_points(s));

        switch (s) {
        case side::front:
            for (auto z : _interp_z.points()) {
                for (auto x : _interp_x.points()) {
                    ret.emplace_back(_m(x, -1., z));
                }
            }
            break;
        case side::back:
            for (auto z : _interp_z.points()) {
                for (auto x : _interp_x.points()) {
                    ret.emplace_back(_m(x, +1., z));
                }
            }
            break;
        case side::bottom:
            for (auto y : _interp_y.points()) {
                for (auto x : _interp_x.points()) {
                    ret.emplace_back(_m(x, y, -1.));
                }
            }
            break;
        case side::right:
            for (auto z : _interp_z.points()) {
                for (auto y : _interp_y.points()) {
                    ret.emplace_back(_m(+1., y, z));
                }
            }
            break;
        case side::top:
            for (auto y : _interp_y.points()) {
                for (auto x : _interp_x.points()) {
                    ret.emplace_back(_m(x, y, +1.));
                }
            }
            break;
        case side::left:
            for (auto z : _interp_z.points()) {
                for (auto y : _interp_y.points()) {
                    ret.emplace_back(_m(-1., y, z));
                }
            }
            break;
#ifdef __INTEL_COMPILER
            // I'm unable to make the #pragma warning disable work for the Intel compiler...
            // it is an enum class, for fuck's sake!
        default: throw;
#endif
        }

        return ret;
    }


    float Mapping_evaluator::calculate_framesign(const Mapping &m)
    {
        return static_cast<float>(sign(m.J(0., 0., 0.)));
    }


#ifdef _MSC_VER
    // disable Visual Studio 2015 buggy warning ("not all control paths return a value") when
    // using the enum class naiveDG::side
#pragma warning(pop)
#elif defined(__GNUC__) || defined(__GNUG__)
    // disable g++ buggy warning ("not all control paths return a value") when
    // using the enum class naiveDG::side
#pragma GCC diagnostic pop
#endif


}
