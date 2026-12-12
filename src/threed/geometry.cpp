#include "threed/geometry.h"


namespace naiveDG
{
    //
    // Curve impl
    //

    Curve::Curve(const vector &arclengths, const dynarray<Vector3d> &points) : base_type(arclengths, points),
        _is_straight{ check_if_straight() }
    {
        if (size() < 2) {
            std::runtime_error excp("naiveDG::Curve::Curve: the curve is ill-formed, at least 2 points should be specified.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    }

    bool Curve::check_if_straight() const
    {
        const bool has_only_2_nodes{ size() == 2 };
        if (has_only_2_nodes) {
            return true;
        }
        else {
            // check if derivatives at the nodes are all equal
            const auto dx_ds = D() * arraytransform<scalar>([](const Vector3d &p) -> scalar { return p.x(); }, points());
            const auto dy_ds = D() * arraytransform<scalar>([](const Vector3d &p) -> scalar { return p.y(); }, points());
            const auto dz_ds = D() * arraytransform<scalar>([](const Vector3d &p) -> scalar { return p.z(); }, points());

            const scalar tol = 1e6;
            const auto comp = [tol](const vector& m, scalar val)
            {
                for (const auto &mi : m) {
                    if (!eq_fp<scalar>(mi, val, tol)) {
                        return false;
                    }
                }
                return true;
            };
            const bool has_constant_derivative = comp(dx_ds, dx_ds.front()) && comp(dy_ds, dy_ds.front()) && comp(dz_ds, dz_ds.front());

            return has_constant_derivative;

        }

    }

    std::array<Vector3d, 2> Curve::vertices() const
    {
        return std::array<Vector3d, 2>{ this->operator()(-1.),    // s = -1.
                                        this->operator()(+1.) };  // s = +1.
    }


    //
    // Surface impl
    //

    Surface::Surface(const vector &chis, const vector &etas, const dynarray<Vector3d, 2> &points) : base_type(chis, etas, points),
        _is_planar{ check_if_planar() }
    {
        if (size_x() < 2 || size_y() < 2) {
            std::runtime_error excp("naiveDG::Surface::Surface: the surface is ill-formed, at least 2 points per dimension should be specified.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

    }

    Surface::Surface(const Vector3d &southwest_corner, const Vector3d &southeast_corner, const Vector3d &northeast_corner, const Vector3d &northwest_corner) :
        base_type({ -1., 1. }, { -1., 1. }, { { southwest_corner, northwest_corner },
                                              { southeast_corner, northeast_corner } }),
        _is_planar{ check_if_planar() }
    {}


    bool Surface::check_if_planar() const
    {
        static constexpr scalar tol = 1e10; // factor of eps

        const bool has_only_4_points{ size_x() == 2 && size_y() == 2 };

        if (has_only_4_points) {
            // coplanar test for 4 points: the determinant
            // of the edges must be zero
            const auto &p0 = points()[0];
            const auto &p1 = points()[1];
            const auto &p2 = points()[2];
            const auto &p3 = points()[3];

            const auto det = Matrix3x3{ p1 - p0,
                                        p2 - p0,
                                        p3 - p0 }.determinant();

            return eq_fp<scalar>(std::abs(det), 0., tol);

        }
        else {

            const auto xvals = arraytransform<scalar>([](const Vector3d &p) -> scalar { return p.x(); }, points());
            const auto yvals = arraytransform<scalar>([](const Vector3d &p) -> scalar { return p.y(); }, points());
            const auto zvals = arraytransform<scalar>([](const Vector3d &p) -> scalar { return p.z(); }, points());

            const auto dx_dchi = D_x() * xvals;
            const auto dy_dchi = D_x() * yvals;
            const auto dz_dchi = D_x() * zvals;

            const auto D_y_t = D_y().t();
            const auto dx_deta = xvals * D_y_t;
            const auto dy_deta = yvals * D_y_t;
            const auto dz_deta = zvals * D_y_t;


            // check if the normal vector has always the same direction, take into account that there could be collapsed edges (normal would be the null vector on their points)
            static const auto is_not_null_vector = [](const Vector3d &v) { return !eq_fp<scalar>(v.x(), 0., tol) || !eq_fp<scalar>(v.y(), 0., tol) || !eq_fp<scalar>(v.z(), 0., tol); };

            Vector3d n0;
            std::size_t count = 0u;
            for (; count < size(); ++count) {
                n0 = cross({ dx_dchi[count], dy_dchi[count], dz_dchi[count] }, { dx_deta[count], dy_deta[count], dz_deta[count] }).normalize();
                if (is_not_null_vector(n0)) {
                    break;
                }
            }
            for (; count < size(); ++count) {
                const auto n = cross({ dx_dchi[count], dy_dchi[count], dz_dchi[count] }, { dx_deta[count], dy_deta[count], dz_deta[count] }).normalize();

                if (is_not_null_vector(n)) {
                    const auto always_same_normal = eq_fp<scalar>(std::abs(dot(n0, n)), 1., tol);
                    if (!always_same_normal) {
                        return false;
                    }
                }

            }
            // the surface is either planar or totally collapsed (a point)
            return true;


            // check if partial derivatives are always the same ---> NOT GOOD
            //const auto comp = [](const matrix& m, scalar val)
            //{
            //    for (const auto &mi : m) {
            //        if (!eq_fp<scalar>(mi, val, tol)) {
            //            return false;
            //        }
            //    }
            //    return true;
            //};
            //const auto has_constant_derivatives = comp(dx_dchi, dx_dchi.front()) && comp(dy_dchi, dy_dchi.front()) && comp(dz_dchi, dz_dchi.front()) &&
            //                                      comp(dx_deta, dx_deta.front()) && comp(dy_deta, dy_deta.front()) && comp(dz_deta, dz_deta.front());
            //return has_constant_derivatives;

        }

    }

    Curve Surface::bottom_edge() const
    {
        return Curve(nodes_x(), this->operator()(nodes_x(), -1.));  // bottom edge (eta = -1., chi free)
    }

    Curve Surface::right_edge() const
    {
        return Curve(nodes_y(), this->operator()(+1., nodes_y()));  // right edge (chi = +1., eta free)
    }

    Curve Surface::top_edge() const
    {
        return Curve(nodes_x(), this->operator()(nodes_x(), +1.));  // top edge (eta = +1., chi free)
    }

    Curve Surface::left_edge() const
    {
        return Curve(nodes_y(), this->operator()(-1., nodes_y()));  // left edge (chi = -1., eta free)
    }

    foursides<Curve> Surface::edges() const
    {
        return foursides<Curve>{ bottom_edge(), right_edge(), top_edge(), left_edge() };
    }


}