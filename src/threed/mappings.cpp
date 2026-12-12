#include "threed/mappings.h"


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


    //
    // Mapping impl
    //

    scalar Mapping::J(const Vector3d &a_chi, const Vector3d &a_eta, const Vector3d &a_zeta) noexcept(false)
    {
        // Jacobian definition from covariant basis
        const auto J_ = dot(a_chi, cross(a_eta, a_zeta));

        //if (eq_fp<scalar>(std::abs(J_), 0., tol)) {
        //    std::runtime_error excp("naiveDG::Mapping::J: jacobian is too small, the mapping "
        //        "is either ill-formed or being evaluated at a singular point.");
        //    std::cerr << excp.what() << std::endl;
        //    throw excp;
        //}
        return J_;
    }


    Vector3d::basis Mapping::contravariant_basis(const Vector3d &a_chi, const Vector3d &a_eta, const Vector3d &a_zeta)
    {
        // classic crossform contravariant basis
        const auto Ja_chi = cross(a_eta, a_zeta);
        const auto Ja_eta = cross(a_zeta, a_chi);
        const auto Ja_zeta = cross(a_chi, a_eta);

        return std::make_tuple(Ja_chi, Ja_eta, Ja_zeta);
    }


    //
    // Hexa impl
    //

    Hexa::Hexa(Surface f_front, Surface f_back, Surface f_bottom, Surface f_right, Surface f_top, Surface f_left) :
        f{ std::move(f_front), std::move(f_back), std::move(f_bottom), std::move(f_right), std::move(f_top), std::move(f_left) },
        e(extract_edges(f)),
        v(extract_vertices(e)),
        _is_polyhedral{ check_if_polyhedral() }
    {
        check_edge_coherence();
    }


    auto Hexa::extract_edges(const sixsides<Surface> &faces) -> edges_storage_type
    {
        const auto edges_front = faces.front().edges();
        const auto edges_back = faces.back().edges();

        return edges_storage_type{ edges_front.bottom(), edges_front.right(), edges_front.top(), edges_front.left(),
                                   edges_back.bottom(), edges_back.right(), edges_back.top(), edges_back.left(),
                                   faces.bottom().left_edge(), faces.bottom().right_edge(), faces.top().right_edge(), faces.top().left_edge() };
    }

    auto Hexa::extract_vertices(const std::array<Curve, 12> &edges) -> vertices_storage_type
    {
        const auto vertices_frontsouth = edges[0].vertices();
        const auto vertices_backsouth = edges[4].vertices();
        const auto vertices_frontnorth = edges[2].vertices();
        const auto vertices_backnorth = edges[6].vertices();

        return vertices_storage_type{ vertices_frontsouth[0], vertices_frontsouth[1],
                                      vertices_backsouth[1], vertices_backsouth[0],
                                      vertices_frontnorth[0], vertices_frontnorth[1],
                                      vertices_backnorth[1], vertices_backnorth[0] };

    }

    bool Hexa::check_if_polyhedral() const
    {
        // our Hexa is a polyhedron if all faces are planar and all edges are straight
        for (const auto &face : f) {
            if (!face.is_planar()) {
                return false;
            }
        }

        for (const auto &edge : e) {
            if (!edge.is_straight()) {
                return false;
            }
        }

        return true;
    }

    void Hexa::check_edge_coherence() const
    {
        // Check that all possibilities to obtain an edge return the same curve.
        // We'll sample the curves for a small number of points, containing the vertices.
        static const auto comp = [](const Curve &curve_a, const Curve &curve_b) -> bool
        {
            static const auto sampling_points = vector{ -1., -0.5, 0., 0.5, 1. };

            const auto points_a = curve_a(sampling_points);
            const auto points_b = curve_b(sampling_points);

            auto p_b = points_b.cbegin();
            for (const auto &p_a : points_a) {

                const auto x_equal = eq_fp<scalar>(p_a.x(), p_b->x(), 10 * tol);
                const auto y_equal = eq_fp<scalar>(p_a.y(), p_b->y(), 10 * tol);
                const auto z_equal = eq_fp<scalar>(p_a.z(), p_b->z(), 10 * tol);
                if (!x_equal || !y_equal || !z_equal) {
                    return false;
                }
                ++p_b;
            }
            return true;
        };

#define _CHECK_THROW(_COND, _EDGE_NUMBER, _FACEA_NUMBER, _FACEB_NUMBER) if (!_COND) { \
                                                                            std::runtime_error excp("naiveDG::Hexa::check_edge_coherence: error, edge " _EDGE_NUMBER " does not " \
                                                                                                    "connect faces " _FACEA_NUMBER " and " _FACEB_NUMBER "."); \
                                                                            std::cerr << excp.what() << std::endl; \
                                                                            throw excp; \
                                                                         }

        // e0: f0.bottom || f2.bottom
        _CHECK_THROW(comp(e[0], f[2].bottom_edge()), "0", "0", "2");

        // e1: f0.right || f3.left
        _CHECK_THROW(comp(e[1], f[3].left_edge()), "1", "0", "3");

        // e2: f0.top || f4.bottom
        _CHECK_THROW(comp(e[2], f[4].bottom_edge()), "2", "0", "4");

        // e3: f0.left || f5.left
        _CHECK_THROW(comp(e[3], f[5].left_edge()), "3", "0", "5");

        // e4: f1.bottom || f2.top
        _CHECK_THROW(comp(e[4], f[2].top_edge()), "4", "1", "2");

        // e5: f1.right || f3.right
        _CHECK_THROW(comp(e[5], f[3].right_edge()), "5", "1", "3");

        // e6: f1.top || f4.top
        _CHECK_THROW(comp(e[6], f[4].top_edge()), "6", "1", "4");

        // e7: f1.left || f5.right
        _CHECK_THROW(comp(e[7], f[5].right_edge()), "7", "1", "5");

        // e8: f2.left || f5.bottom
        _CHECK_THROW(comp(e[8], f[5].bottom_edge()), "8", "2", "5");

        // e9: f2.right || f3.bottom
        _CHECK_THROW(comp(e[9], f[3].bottom_edge()), "9", "2", "3");

        // e10: f4.right || f3.top
        _CHECK_THROW(comp(e[10], f[3].top_edge()), "10", "4", "3");

        // e11: f4.left || f5.top
        _CHECK_THROW(comp(e[11], f[5].top_edge()), "11", "4", "5");

#undef _CHECK_THROW

    }


    Vector3d Hexa::operator()(scalar chi, scalar eta, scalar zeta) const
    {
        const auto chip1 = chi + 1.;
        const auto mchim1 = 1. - chi;
        const auto etap1 = eta + 1.;
        const auto metam1 = 1. - eta;
        const auto zetap1 = zeta + 1.;
        const auto mzetam1 = 1. - zeta;

        if (_is_polyhedral) {
            return polyhedral_mapping(chip1, mchim1, etap1, metam1, zetap1, mzetam1);
        }
        else {
            // Hexahedral mapping formula
            const auto facesval = f.left()(eta, zeta) * mchim1 + f.right()(eta, zeta) * chip1 +  // left & right faces
                                  f.front()(chi, zeta) * metam1 + f.back()(chi, zeta) * etap1 +  // front & back faces
                                  f.bottom()(chi, eta) * mzetam1 + f.top()(chi, eta) * zetap1;   // bottom & top faces

            const auto edgesval = e[0](chi) * (metam1 * mzetam1) + e[9](eta) * (chip1 * mzetam1) + e[4](chi) * (etap1 * mzetam1) + e[8](eta) * (mchim1 * mzetam1) + // bottom face
                                  e[2](chi) * (metam1 * zetap1) + e[10](eta) * (chip1 * zetap1) + e[6](chi) * (etap1 * zetap1) + e[11](eta) * (mchim1 * zetap1) +   // top face
                                  e[3](zeta) * (mchim1 * metam1) + e[7](zeta) * (mchim1 * etap1) + e[1](zeta) * (chip1 * metam1) + e[5](zeta) * (chip1 * etap1);    // vertical edges

            return 0.5 * facesval - 0.25 * edgesval + polyhedral_mapping(chip1, mchim1, etap1, metam1, zetap1, mzetam1);

        }

    }

    dynarray<Vector3d, 3> Hexa::operator()(const vector &chis, const vector &etas, const vector &zetas) const
    {
        // cross-evaluation of the mapping. ret has, as always, column-major format.
        dynarray<Vector3d, 3> ret(chis.size(), etas.size(), zetas.size());
        auto count = 0u;
        for (auto zeta : zetas) {
            for (auto eta : etas) {
                for (auto chi : chis) {
                    ret[count] = this->operator()(chi, eta, zeta);
                    ++count;
                }
            }
        }
        return ret;
    }

    Vector3d Hexa::polyhedral_mapping(scalar chip1, scalar mchim1,
                                      scalar etap1, scalar metam1,
                                      scalar zetap1, scalar mzetam1) const
    {
        // Polyhedron mapping formula
        //const auto chip1 = chi + 1.;
        //const auto mchim1 = 1. - chi;
        //const auto etap1 = eta + 1.;
        //const auto metam1 = 1. - eta;
        //const auto zetap1 = zeta + 1.;
        //const auto mzetam1 = 1. - zeta;

        const auto mchim1_t_metam1 = mchim1 * metam1;
        const auto mchim1_t_etap1 = mchim1 * etap1;
        const auto chip1_t_metam1 = chip1 * metam1;
        const auto chip1_t_etap1 = chip1 * etap1;

        const auto verticesval = v[0] * (mchim1_t_metam1 * mzetam1) + v[1] * (chip1_t_metam1 * mzetam1) + v[2] * (chip1_t_etap1 * mzetam1) + v[3] * (mchim1_t_etap1 * mzetam1) + // bottom face
                                 v[4] * (mchim1_t_metam1 * zetap1) + v[5] * (chip1_t_metam1 * zetap1) + v[6] * (chip1_t_etap1 * zetap1) + v[7] * (mchim1_t_etap1 * zetap1);      // top face

        return 0.125 * verticesval;

    }


    Vector3d::basis Hexa::covariant_basis(scalar chi, scalar eta, scalar zeta) const
    {
        // covariant basis, given by the partial derivatives of the hexahedral mapping (we'll calculate them explicitly):
        //    * a_chi = dmapping_dchi
        //    * a_eta = dmapping_deta
        //    * a_zeta = dmapping_dzeta

        const auto chip1 = chi + 1.;
        const auto mchim1 = 1. - chi;
        const auto etap1 = eta + 1.;
        const auto metam1 = 1. - eta;
        const auto zetap1 = zeta + 1.;
        const auto mzetam1 = 1. - zeta;

        if (_is_polyhedral) {
            return polyhedral_covariant_basis(chip1, mchim1, etap1, metam1, zetap1, mzetam1);
        }
        else {
#ifdef _MSC_VER
            Vector3d poly_a_chi, poly_a_eta, poly_a_zeta;
            std::tie(poly_a_chi, poly_a_eta, poly_a_zeta)
#else
            const auto [poly_a_chi, poly_a_eta, poly_a_zeta]
#endif
                = polyhedral_covariant_basis(chip1, mchim1, etap1, metam1, zetap1, mzetam1);

            // evaluate edges: bottom face
            const auto e0 = e[0](chi);
            const auto e9 = e[9](eta);
            const auto e4 = e[4](chi);
            const auto e8 = e[8](eta);

            // evaluate edges: top face
            const auto e2 = e[2](chi);
            const auto e10 = e[10](eta);
            const auto e6 = e[6](chi);
            const auto e11 = e[11](eta);

            // evaluate edges: vertical ones
            const auto e3 = e[3](zeta);
            const auto e7 = e[7](zeta);
            const auto e1 = e[1](zeta);
            const auto e5 = e[5](zeta);

            // a_chi
            const auto dfacesval_dchi = f.right()(eta, zeta) - f.left()(eta, zeta) +                           // left & right faces
                                        f.front().d_x(chi, zeta) * metam1 + f.back().d_x(chi, zeta) * etap1 +  // front & back faces
                                        f.bottom().d_x(chi, eta) * mzetam1 + f.top().d_x(chi, eta) * zetap1;   // bottom & top faces

            const auto dedgesval_dchi = e[0].d(chi) * (metam1 * mzetam1) + e[4].d(chi) * (etap1 * mzetam1) + (e9 - e8) * mzetam1 + // bottom face
                                        e[2].d(chi) * (metam1 * zetap1) + e[6].d(chi) * (etap1 * zetap1) + (e10 - e11) * zetap1 +  // top face
                                        (e1 - e3) * metam1 + (e5 - e7) * etap1;                                                    // vertical edges

            const auto a_chi = 0.5 * dfacesval_dchi - 0.25 * dedgesval_dchi + poly_a_chi;

            // a_eta
            const auto dfacesval_deta = f.left().d_x(eta, zeta) * mchim1 + f.right().d_x(eta, zeta) * chip1 +  // left & right faces
                                        f.back()(chi, zeta) - f.front()(chi, zeta) +                           // front & back faces
                                        f.bottom().d_y(chi, eta) * mzetam1 + f.top().d_y(chi, eta) * zetap1;   // bottom & top faces

            const auto dedgesval_deta = e[9].d(eta) * (chip1 * mzetam1) + e[8].d(eta) * (mchim1 * mzetam1) + (e4 - e0) * mzetam1 +  // bottom face
                                        e[10].d(eta) * (chip1 * zetap1) + e[11].d(eta) * (mchim1 * zetap1) + (e6 - e2) * zetap1 +   // top face
                                        (e7 - e3) * mchim1 + (e5 - e1) * (chip1);                                                   // vertical edges

            const auto a_eta = 0.5 * dfacesval_deta - 0.25 * dedgesval_deta + poly_a_eta;

            // a_zeta
            const auto dfacesval_dzeta = f.left().d_y(eta, zeta) * mchim1 + f.right().d_y(eta, zeta) * chip1 +  // left & right faces
                                         f.front().d_y(chi, zeta) * metam1 + f.back().d_y(chi, zeta) * etap1 +  // front & back faces
                                         f.top()(chi, eta) - f.bottom()(chi, eta);                              // bottom & top faces

            const auto dedgesval_dzeta = (e2 - e0) * metam1 + (e6 - e4) * etap1 +                                                                                                // front & back faces
                                         (e11 - e8) * mchim1 + (e10 - e9) * chip1 +                                                                                             // left & right faces
                                         e[3].d(zeta) * (mchim1 * metam1) + e[7].d(zeta) * (mchim1 * etap1) + e[1].d(zeta) * (chip1 * metam1) + e[5].d(zeta) * (chip1 * etap1);  // vertical edges

            const auto a_zeta = 0.5 * dfacesval_dzeta - 0.25 * dedgesval_dzeta + poly_a_zeta;


            return std::make_tuple(a_chi, a_eta, a_zeta);

        }

    }

    Vector3d::basis Hexa::polyhedral_covariant_basis(scalar chip1, scalar mchim1,
                                                     scalar etap1, scalar metam1,
                                                     scalar zetap1, scalar mzetam1) const
    {
        // covariant basis, given by the partial derivatives of the polyhedron mapping (we'll calculate them explicitly):
        //    * a_chi = dpolymapping_dchi
        //    * a_eta = dpolymapping_deta
        //    * a_zeta = dpolymapping_dzeta
        //
        //const auto chip1 = chi + 1.;
        //const auto mchim1 = 1. - chi;
        //const auto etap1 = eta + 1.;
        //const auto metam1 = 1. - eta;
        //const auto zetap1 = zeta + 1.;
        //const auto mzetam1 = 1. - zeta;

        const auto a_chi = 0.125 * ((v[1] - v[0]) * (metam1 * mzetam1) + (v[2] - v[3]) * (etap1 * mzetam1) + // bottom face
                           (v[5] - v[4]) * (metam1 * zetap1) + (v[6] - v[7]) * (etap1 * zetap1));            // top face;

        const auto a_eta = 0.125 * ((v[2] - v[1]) * (chip1 * mzetam1) + (v[3] - v[0]) * (mchim1 * mzetam1) + // bottom face
                           (v[6] - v[5]) * (chip1 * zetap1) + (v[7] - v[4]) * (mchim1 * zetap1));            // top face

        const auto a_zeta = 0.125 * ((v[4] - v[0]) * (mchim1 * metam1) + (v[5] - v[1]) * (chip1 * metam1) + // front face
                            (v[6] - v[2]) * (chip1 * etap1) + (v[7] - v[3]) * (mchim1 * etap1));            // back face

        return std::make_tuple(a_chi, a_eta, a_zeta);

    }


    scalar Hexa::J(scalar chi, scalar eta, scalar zeta) const
    {
        //
        // Calculates the mapping jacobian at a given point
        //

#ifdef _MSC_VER
        Vector3d a_chi, a_eta, a_zeta;
        std::tie(a_chi, a_eta, a_zeta)
#else
        const auto [a_chi, a_eta, a_zeta]
#endif
            = covariant_basis(chi, eta, zeta);

        return J(a_chi, a_eta, a_zeta);

    }


    std::tuple<bool, Vector3d> Hexa::is_inside(const Vector3d &x, bool approximate_by_polyhedral) const
    {
        //
        // Determines if a given point (supplied in global coordinates) is inside the mapping,
        // and get its local coordinates. Returns [true/false, [chi; eta; zeta]].
        // Outputs [chi; eta; zeta] are only valid if result is true.
        //
        // We'll employ a Newton method to invert the mapping.
        //

        // seed (local coordinates vector)
        Vector3d xi{ 0. };

        // Newton method parameters
        static constexpr std::size_t max_iters = 100u;
        static const scalar ftol = tol * 1e-6 * eps;
        static constexpr scalar must_be_outside = 2.5;


        if (_is_polyhedral || approximate_by_polyhedral) {
            for (auto iter = 0u; iter < max_iters; ++iter) {
                const auto chip1 = xi.x() + 1.;
                const auto mchim1 = 1. - xi.x();
                const auto etap1 = xi.y() + 1.;
                const auto metam1 = 1. - xi.y();
                const auto zetap1 = xi.z() + 1.;
                const auto mzetam1 = 1. - xi.z();

                // mapping - x
                const auto F = polyhedral_mapping(chip1, mchim1, etap1, metam1, zetap1, mzetam1) - x;
                if (F.norm() <= ftol) {
                    break;
                }

                // gradient matrix
#ifdef _MSC_VER
                Vector3d a_chi, a_eta, a_zeta;
                std::tie(a_chi, a_eta, a_zeta)
#else
                const auto [a_chi, a_eta, a_zeta]
#endif
                    = polyhedral_covariant_basis(chip1, mchim1, etap1, metam1, zetap1, mzetam1);

                Matrix3x3 G{ a_chi.x(), a_eta.x(), a_zeta.x(),
                             a_chi.y(), a_eta.y(), a_zeta.y(),
                             a_chi.z(), a_eta.z(), a_zeta.z() };

                // Newton step
                const auto dxi = linsolve(G, F);
                xi -= dxi;

                if ((dxi.norm() <= ftol) ||
                    (std::abs(xi.x()) >= must_be_outside) ||
                    (std::abs(xi.y()) >= must_be_outside) ||
                    (std::abs(xi.z()) >= must_be_outside)) {
                    break;
                }

            }

        }
        else {
            for (auto iter = 0u; iter < max_iters; ++iter) {

                // mapping - x
                const auto F = (*this)(xi.x(), xi.y(), xi.z()) - x;
                if (F.norm() <= ftol) {
                    break;
                }

                // gradient matrix
#ifdef _MSC_VER
                Vector3d a_chi, a_eta, a_zeta;
                std::tie(a_chi, a_eta, a_zeta)
#else
                const auto [a_chi, a_eta, a_zeta]
#endif
                    = covariant_basis(xi.x(), xi.y(), xi.z());

                Matrix3x3 G{ a_chi.x(), a_eta.x(), a_zeta.x(),
                             a_chi.y(), a_eta.y(), a_zeta.y(),
                             a_chi.z(), a_eta.z(), a_zeta.z() };

                // Newton step
                const auto dxi = linsolve(G, F);
                xi -= dxi;

               if ((dxi.norm() <= ftol) ||
                   (std::abs(xi.x()) >= must_be_outside) ||
                   (std::abs(xi.y()) >= must_be_outside) ||
                   (std::abs(xi.z()) >= must_be_outside)) {
                   break;
               }

            }
        }

        // see if the result is ok
        if ((std::abs(xi.x()) <= (1. + tol * eps)) &&
            (std::abs(xi.y()) <= (1. + tol * eps)) &&
            (std::abs(xi.z()) <= (1. + tol * eps))) {
            return std::tuple<bool, Vector3d>{ true, xi };
        }
        else {
            return std::tuple<bool, Vector3d>{ false, Vector3d{ nan } };
        }

    }


    std::array<std::size_t, 4> Hexa::vertices_of_face(side s)
    {
        switch (s) {
        case side::front:
            return { 0, 1, 5, 4 };
        case side::back:
            return { 3, 2, 6, 7 };
        case side::bottom:
            return { 0, 1, 2, 3 };
        case side::right:
            return { 1, 2, 6, 5 };
        case side::top:
            return { 4, 5, 6, 7 };
        case side::left:
            return { 0, 3, 7, 4 };
#ifdef __INTEL_COMPILER
            // I'm unable to make the #pragma warning disable work for the Intel compiler...
            // it is an enum class, for fuck's sake!
        default: throw;
#endif
        }

    }

    std::array<std::size_t, 4> Hexa::edges_of_face(side s)
    {
        switch (s) {
        case side::front:
            return { 0, 1, 2, 3 };
        case side::back:
            return { 4, 5, 6, 7 };
        case side::bottom:
            return { 0, 9, 4, 8 };
        case side::right:
            return { 9, 5, 10, 1 };
        case side::top:
            return { 2, 10, 6, 11 };
        case side::left:
            return { 8, 7, 11, 3 };
#ifdef __INTEL_COMPILER
            // I'm unable to make the #pragma warning disable work for the Intel compiler...
            // it is an enum class, for fuck's sake!
        default: throw;
#endif
        }

    }


    std::array<Vector3d, 6> Hexa::covariant_derivatives(scalar chi, scalar eta, scalar zeta) const
    {
        // returns [a_chi_chi, a_chi_eta, a_chi_zeta, a_eta_zeta, a_zeta_zeta] for the mapping. They
        // are symmetric, so a_eta_chi == a_chi_eta, etc.
        //
        //    a_chi_chi = d(dmapping / dchi) / dchi = d(a_chi) / dchi
        //    a_chi_eta = d(dmapping / dchi) / deta = d(a_chi) / deta
        //    a_chi_zeta = d(dmapping / dchi) / dzeta = d(a_chi) / dzeta
        //    a_eta_eta = d(dmapping / deta) / deta = d(a_eta) / deta
        //    a_eta_zeta = d(dmapping / deta) / dzeta = d(a_eta) / dzeta
        //    a_zeta_zeta = d(dmapping / dzeta) / dzeta = d(a_zeta) / dzeta
        //

        const auto chip1 = chi + 1.;
        const auto mchim1 = 1. - chi;
        const auto etap1 = eta + 1.;
        const auto metam1 = 1. - eta;
        const auto zetap1 = zeta + 1.;
        const auto mzetam1 = 1. - zeta;

        const auto covders_poly = polyhedral_covariant_derivatives(chip1, mchim1, etap1, metam1, zetap1, mzetam1);

        const auto poly_a_chi_chi = Vector3d{ 0. };
        const auto &poly_a_chi_eta = covders_poly[0];
        const auto &poly_a_chi_zeta = covders_poly[1];
        const auto poly_a_eta_eta = Vector3d{ 0. };
        const auto &poly_a_eta_zeta = covders_poly[2];
        const auto poly_a_zeta_zeta = Vector3d{ 0. };


        if (_is_polyhedral) {
            return std::array<Vector3d, 6>{ poly_a_chi_chi,
                                               poly_a_chi_eta,
                                               poly_a_chi_zeta,
                                               poly_a_eta_eta,
                                               poly_a_eta_zeta,
                                               poly_a_zeta_zeta };
        }
        else {

            // a_chi_chi
            const auto d2facesval_d2chi = f.front().d2_x(chi, zeta) * metam1 + f.back().d2_x(chi, zeta) * etap1 +
                f.bottom().d2_x(chi, eta) * mzetam1 + f.top().d2_x(chi, eta) * zetap1;

            const auto d2edgesval_d2chi = e[0].d2(chi) * (metam1 * mzetam1) + e[4].d2(chi) * (etap1 * mzetam1) +
                e[2].d2(chi) * (metam1 * zetap1) + e[6].d2(chi) * (etap1 * zetap1);

            const auto a_chi_chi = 0.5 * d2facesval_d2chi - 0.25 * d2edgesval_d2chi + poly_a_chi_chi;


            // a_chi_eta
            const auto e3 = e[3](zeta);
            const auto e1 = e[1](zeta);
            const auto e5 = e[5](zeta);
            const auto e7 = e[7](zeta);

            const auto de0 = e[0].d(chi);
            const auto de2 = e[2].d(chi);
            const auto de4 = e[4].d(chi);
            const auto de6 = e[6].d(chi);

            const auto de8 = e[8].d(eta);
            const auto de9 = e[9].d(eta);
            const auto de10 = e[10].d(eta);
            const auto de11 = e[11].d(eta);

            const auto d2facesval_dchideta = f.right().d_x(eta, zeta) - f.left().d_x(eta, zeta) +
                f.back().d_x(chi, zeta) - f.front().d_x(chi, zeta) +
                f.bottom().d_xy(chi, eta) * mzetam1 + f.top().d_xy(chi, eta) * zetap1;

            const auto d2edgesval_dchideta = de0 * (-mzetam1) + de4 * (mzetam1)+(de9 - de8) * mzetam1 +
                de2 * (-zetap1) + de6 * (zetap1)+(de10 - de11) * zetap1 +
                (e3 - e1) * metam1 + (e5 - e7);

            const auto a_chi_eta = 0.5 * d2facesval_dchideta - 0.25 * d2edgesval_dchideta + poly_a_chi_eta;


            // a_chi_zeta
            const auto e8 = e[8](eta);
            const auto e9 = e[9](eta);
            const auto e10 = e[10](eta);
            const auto e11 = e[11](eta);

            const auto de3 = e[3].d(zeta);
            const auto de5 = e[5].d(zeta);
            const auto de1 = e[1].d(zeta);
            const auto de7 = e[7].d(zeta);

            const auto d2facesval_dchidzeta = f.right().d_y(eta, zeta) - f.left().d_y(eta, zeta) +
                f.front().d_xy(chi, zeta) * metam1 + f.back().d_xy(chi, zeta) * etap1 +
                f.top().d_x(chi, eta) - f.bottom().d_x(chi, eta);

            const auto d2edgesval_dchidzeta = de0 * (-metam1) + de4 * (-etap1) + (e8 - e9) +
                de2 * (metam1)+de6 * (etap1)+(e10 - e11) +
                (de1 - de3) * metam1 + (de5 - de7) * etap1;

            const auto a_chi_zeta = 0.5 * d2facesval_dchidzeta - 0.25 * d2edgesval_dchidzeta + poly_a_chi_zeta;


            // a_eta_eta
            const auto d2facesval_detadeta = f.left().d2_x(eta, zeta) * mchim1 + f.right().d2_x(eta, zeta) * chip1 +
                f.bottom().d2_y(chi, eta) * mzetam1 + f.top().d2_y(chi, eta) * zetap1;

            const auto d2edgesval_detadeta = e[9].d2(eta) * (chip1 * mzetam1) + e[8].d2(eta) * (mchim1 * mzetam1) +
                e[10].d2(eta) * (chip1 * zetap1) + e[11].d2(eta) * (mchim1 * zetap1);

            const auto a_eta_eta = 0.5 * d2facesval_detadeta - 0.25 * d2edgesval_detadeta + poly_a_eta_eta;

            // a_eta_zeta
            const auto e0 = e[0](chi);
            const auto e4 = e[4](chi);
            const auto e6 = e[6](chi);
            const auto e2 = e[2](chi);

            const auto d2facesval_detadzeta = f.left().d_xy(eta, zeta) * mchim1 + f.right().d_xy(eta, zeta) * chip1 +
                f.back().d_y(chi, zeta) - f.front().d_y(chi, zeta) +
                f.top().d_y(chi, eta) - f.bottom().d_y(chi, eta);

            const auto d2edgesval_detadzeta = de9 * (-chip1) + de8 * (-mchim1) + (e0 - e4) +
                de10 * (chip1)+de11 * (mchim1)+(e6 - e2) +
                (de7 - de3) * mchim1 + (de5 - de1) * (chip1);

            const auto a_eta_zeta = 0.5 * d2facesval_detadzeta - 0.25 * d2edgesval_detadzeta + poly_a_eta_zeta;


            // a_zeta_zeta
            const auto d2facesval_d2zeta = f.left().d2_y(eta, zeta) * mchim1 + f.right().d2_y(eta, zeta) * chip1 +
                f.front().d2_y(chi, zeta) * metam1 + f.back().d2_y(chi, zeta) * etap1;

            const auto d2edgesval_d2zeta = e[3].d2(zeta) * (mchim1 * metam1) + e[7].d2(zeta) * (mchim1 * etap1) +
                e[1].d2(zeta) * (chip1 * metam1) + e[5].d2(zeta) * (chip1 * etap1);

            const auto a_zeta_zeta = 0.5 * d2facesval_d2zeta - 0.25 * d2edgesval_d2zeta + poly_a_zeta_zeta;


            return std::array<Vector3d, 6>{ a_chi_chi,
                                               a_chi_eta,
                                               a_chi_zeta,
                                               a_eta_eta,
                                               a_eta_zeta,
                                               a_zeta_zeta };

        }

    }

    std::array<Vector3d, 3> Hexa::polyhedral_covariant_derivatives(scalar chip1, scalar mchim1,
                                                                   scalar etap1, scalar metam1,
                                                                   scalar zetap1, scalar mzetam1) const
    {

        // returns [a_chi_eta, a_chi_zeta, a_zeta_zeta] for a polyhedral mapping
        // (since a_chi_chi, a_eta_eta and a_zeta_zeta are always zero, by definition)

        //const auto chip1 = chi + 1.;
        //const auto mchim1 = 1. - chi;
        //const auto etap1 = eta + 1.;
        //const auto metam1 = 1. - eta;
        //const auto zetap1 = zeta + 1.;
        //const auto mzetam1 = 1. - zeta;

        const auto v01 = v[0] - v[1];
        const auto v23 = v[2] - v[3];
        const auto v45 = v[4] - v[5];
        const auto v67 = v[6] - v[7];

        // diagonal ones are zeros
        const auto a_chi_eta = 0.125 * (v01 * mzetam1 + v23 * mzetam1 +
            v45 * zetap1 + v67 * zetap1);
        const auto a_chi_zeta = 0.125 * (v01 * metam1 + v23 * (-etap1) +
            v45 * (-metam1) + v67 * etap1);
        const auto a_eta_zeta = 0.125 * ((v[1] - v[2]) * chip1 + (v[0] - v[3]) * mchim1 +
            (v[6] - v[5]) * (chip1)+(v[7] - v[4]) * (mchim1));

        return std::array<Vector3d, 3>{ a_chi_eta, a_chi_zeta, a_eta_zeta };


    }


    Vector3d::basis Hexa::contravariant_basis_invariantform(scalar chi, scalar zeta, scalar eta,
        const Vector3d &a_chi, const Vector3d &a_eta, const Vector3d &a_zeta) const
    {
        //
        // Invariant form contravariant basis:
        //
        //    dot(Ja_(i), e_(n)) = -0.5 * e_(n) * curl(coord_(l) * grad(coord_(m)) - coord_(m) * grad(coord_(l))), with i = chi, eta, zeta;
        //  (n, m, l) represent the cyclic (chi, eta, zeta); coord_chi = x, coord_eta = y, coord_zeta = z; "grad" is the gradient in
        //  local coordinates; "curl" is the curl in local coordinates; e_(i) is the i-th cartesian versor.
        //
        // NOTE: this is just a function for testing, nobody should call it, since the true invariant form must be calculated with the
        //       polynomial order we'll use to solve our equations, not with the one used to define the map)
        //

        // coordinates
        const auto p = this->operator()(chi, eta, zeta);
        const auto &x = p.x();
        const auto &y = p.y();
        const auto &z = p.z();


        // gradients
        const auto grad_x = Vector3d{ a_chi.x(), a_eta.x(), a_zeta.x() };
        const auto grad_y = Vector3d{ a_chi.y(), a_eta.y(), a_zeta.y() };
        const auto grad_z = Vector3d{ a_chi.z(), a_eta.z(), a_zeta.z() };


        // gradient of the gradients
        const auto covders = covariant_derivatives(chi, eta, zeta);

        static const auto grad_of_grad = [](std::size_t index, const std::array<Vector3d, 6> &covders) -> Matrix3x3
        {
            // input "index" denotes the component (x, y or z) of the covariant derivative vectors
            const auto &a_chi_chi = covders[0];
            const auto &a_chi_eta = covders[1];
            const auto &a_chi_zeta = covders[2];
            const auto &a_eta_eta = covders[3];
            const auto &a_eta_zeta = covders[4];
            const auto &a_zeta_zeta = covders[5];

            return Matrix3x3{ a_chi_chi[index], a_chi_eta[index], a_chi_zeta[index],
                a_chi_eta[index], a_eta_eta[index], a_eta_zeta[index],
                a_chi_zeta[index], a_eta_zeta[index], a_zeta_zeta[index] };

        };

        const auto grad_grad_x = grad_of_grad(0, covders);
        const auto grad_grad_y = grad_of_grad(1, covders);
        const auto grad_grad_z = grad_of_grad(2, covders);

        // grad(a * grad(b) - b * grad(a)) = outer(grad(b), grad(a)) + a * grad(grad(b)) - outer(grad(a), grad(b)) - b * grad(grad(a))
        const auto grad_1 = outer(grad_y, grad_z) + z * grad_grad_y - outer(grad_z, grad_y) - y * grad_grad_z;
        const auto grad_2 = outer(grad_z, grad_x) + x * grad_grad_z - outer(grad_x, grad_z) - z * grad_grad_x;
        const auto grad_3 = outer(grad_x, grad_y) + y * grad_grad_x - outer(grad_y, grad_x) - x * grad_grad_y;


        // curls
        static const auto grad2curl = [](const Matrix3x3 &g) -> Vector3d
        {
            return Vector3d{ g.zy() - g.yz(), g.xz() - g.zx(), g.yx() - g.xy() };
        };

        const auto curl_1 = grad2curl(grad_1);
        const auto curl_2 = grad2curl(grad_2);
        const auto curl_3 = grad2curl(grad_3);

        // the invariant form formula
        const auto Ja_all_1 = -0.5 * curl_1;
        const auto Ja_all_2 = -0.5 * curl_2;
        const auto Ja_all_3 = -0.5 * curl_3;

        // the result
        const auto Ja_chi = Vector3d{ Ja_all_1.x(), Ja_all_2.x(), Ja_all_3.x() };
        const auto Ja_eta = Vector3d{ Ja_all_1.y(), Ja_all_2.y(), Ja_all_3.y() };
        const auto Ja_zeta = Vector3d{ Ja_all_1.z(), Ja_all_2.z(), Ja_all_3.z() };

        return std::make_tuple(Ja_chi, Ja_eta, Ja_zeta);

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

