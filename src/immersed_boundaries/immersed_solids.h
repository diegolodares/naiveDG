#ifndef _NAIVEDG_IMMERSED_SOLIDS_H_
#define _NAIVEDG_IMMERSED_SOLIDS_H_
#pragma once


#include "threed/algebra.h"


//
// Defines some solids that can be immersed in our meshes, in the context of
// immersed boundary methods. NOTE: surface normals calculated from any
// solid will always point outwards it.
//


namespace naiveDG
{
    class Immersed_solid
    {
        //
        // Interface that all immersed solids must have.
        //

    public:

        Immersed_solid(std::string name) : _name{ std::move(name) } {}


        constexpr const std::string& name() const { return _name; }


        // returns true if the queried point is inside the solid
        // (a point on its surface is also considered inside it)
        virtual bool is_inside(const Vector3d &point) const = 0;

        // returns [surface point, surface_normal] (surface_point is the projection
        // of the input point over the solid's surface, and surface_normal points outwards)
        virtual std::tuple<Vector3d, Vector3d> project_onto_surface(const Vector3d &point) const = 0;


        // only to cover when we have mixed BC-walls + IB...
        virtual scalar wall_distance(const Vector3d &point) const
        {
#ifdef _MSC_VER
            Vector3d p_surface;
            std::tie(p_surface, std::ignore)
#else
            const auto[p_surface, __ignore]
#endif
                = project_onto_surface(point);

            return distance(p_surface, point);
        }


        virtual ~Immersed_solid() = default;


    private:

        std::string _name;


    };


    class Immersed_cylinder : public Immersed_solid
    {
        //
        // A solid cylinder that lives inside our mesh. It has infinite span.
        //

    public:

        Immersed_cylinder(const std::string &name, const Vector3d &origin, const Vector3d &axis, scalar radius) :
            Immersed_solid(name),
            _origin{ origin }, _axis{ normalize(axis) }, _radius{ radius } {}


        bool is_inside(const Vector3d &point) const override
        {
#ifdef _MSC_VER
            Vector3d surface_point;
            Vector3d surface_normal;
            std::tie(surface_point, surface_normal)
#else
            const auto [surface_point, surface_normal]
#endif
                = project_onto_surface(point);

            return dot(surface_point - point, surface_normal) >= 0.;
        }


    private:

        const Vector3d _origin;
        const Vector3d _axis;
        const Vector3d _radius;


        std::tuple<Vector3d, Vector3d> project_onto_surface(const Vector3d &point) const override
        {
#ifdef _MSC_VER
            Vector3d surface_normal, surface_tangent;
            std::tie(surface_normal, surface_tangent)
#else
            const auto [surface_normal, surface_tangent]
#endif
                = surface_normal_and_tangent(point);

            return std::make_tuple(_origin + surface_tangent + surface_normal * _radius, surface_normal);

        }


        std::tuple<Vector3d, Vector3d> surface_normal_and_tangent(const Vector3d &point) const
        {
            const auto r = point - _origin;
            const auto t = dot(r, _axis) * _axis;
            const auto n = normalize(r - t);
            return std::make_tuple(n, t);
        }


    };


    class Immersed_cuboid : public Immersed_solid
    {
        //
        // A solid cuboid that lives inside our mesh
        //
        // NOTE: see "mappings.h", the nomenclature for
        //       the cuboid is the same as for the typical
        //       hexa mapping.
        //
        // NOTE: T_b2a is the "body2aero" rotation matrix. The
        //       "aero axes" are those of the mesh, the "body
        //       axes" are cuboid's body-pinned axes (they are
        //       like the ones of the reference hexa).
        //

    public:

        Immersed_cuboid(const std::string &name, const Vector3d &origin, const Matrix3x3 &T_b2a, scalar length_x, scalar length_y, scalar length_z) :
            Immersed_solid(name),
            _origin{ origin },
            _T_b2a{ T_b2a },
            _midlength_x{ 0.5 * length_x },
            _midlength_y{ 0.5 * length_y },
            _midlength_z{ 0.5 * length_z },
            _vertices_bodyAxes(calculate_vertices_bodyAxes(_midlength_x, _midlength_y, _midlength_z)) {}


    private:

        const Vector3d _origin;
        const Matrix3x3 _T_b2a;
        const scalar _midlength_x;
        const scalar _midlength_y;
        const scalar _midlength_z;
        const std::array<Vector3d, 8> _vertices_bodyAxes;


        bool is_inside(const Vector3d &point) const override
        {
            static constexpr bool on_surface_means_inside = true;

#ifdef _MSC_VER
            bool is_inside;
            std::tie(is_inside, std::ignore, std::ignore)
#else
            const auto [is_inside, __ignore, __ignore2]
#endif
                = locate(point, on_surface_means_inside);

            return is_inside;
        }

        std::tuple<Vector3d, Vector3d> project_onto_surface(const Vector3d &point) const override
        {
#ifdef _MSC_VER
            scalar dist_cuboid2point;
            Vector3d surface_normal;
            std::tie(std::ignore, dist_cuboid2point, surface_normal)
#else
            const auto [__ignore, dist_cuboid2point, surface_normal]
#endif
                = locate(point);

            return std::make_tuple(point - dist_cuboid2point * surface_normal, surface_normal);
        }


        std::tuple<bool, scalar, Vector3d> locate(const Vector3d &point, bool on_surface_means_inside = false) const
        {
            //
            // Returns [is_inside, dist_cuboid2point, surface_normal] (surface_normal pointing outwards).
            // The vector r_cuboid2point can be obtained as dist_cuboid2point * surface_normal
            //

            const auto point_bodyAxes = _T_b2a.t() * (point - _origin);
            const auto in = on_surface_means_inside ? point_bodyAxes.x() <= _midlength_x &&
                                                      point_bodyAxes.x() >= -_midlength_x &&
                                                      point_bodyAxes.y() <= _midlength_y &&
                                                      point_bodyAxes.y() >= -_midlength_y &&
                                                      point_bodyAxes.z() <= _midlength_z &&
                                                      point_bodyAxes.z() >= -_midlength_z :

                                                      point_bodyAxes.x() < _midlength_x &&
                                                      point_bodyAxes.x() > -_midlength_x &&
                                                      point_bodyAxes.y() < _midlength_y &&
                                                      point_bodyAxes.y() > -_midlength_y &&
                                                      point_bodyAxes.z() < _midlength_z &&
                                                      point_bodyAxes.z() > -_midlength_z;

            if (in) {
                // fast return for interior points:
                // the surface_normal doesn't matter, return whatever (for example, as if the cuboid were a sphere)
                return std::make_tuple(true, 0., normalize(point - _origin));

            }
            else {
                Vector3d r_cuboid2point_bodyAxes{ 0., 0., 0. };
                if (point_bodyAxes.x() > _midlength_x) {
                    r_cuboid2point_bodyAxes.x() = point_bodyAxes.x() - _midlength_x;
                }
                else if (point_bodyAxes.x() < -_midlength_x) {
                    r_cuboid2point_bodyAxes.x() = point_bodyAxes.x() + _midlength_x;
                }

                if (point_bodyAxes.y() > _midlength_y) {
                    r_cuboid2point_bodyAxes.y() = point_bodyAxes.y() - _midlength_y;
                }
                else if (point_bodyAxes.y() < -_midlength_y) {
                    r_cuboid2point_bodyAxes.y() = point_bodyAxes.y() + _midlength_y;
                }

                if (point_bodyAxes.z() > _midlength_z) {
                    r_cuboid2point_bodyAxes.z() = point_bodyAxes.z() - _midlength_z;
                }
                else if (point_bodyAxes.z() < -_midlength_z) {
                    r_cuboid2point_bodyAxes.z() = point_bodyAxes.z() + _midlength_z;
                }

                const auto surface_normal_bodyAxes = normalize(r_cuboid2point_bodyAxes);
                const auto dist_cuboid2point = norm(r_cuboid2point_bodyAxes);
                return std::make_tuple(false, dist_cuboid2point, _T_b2a * surface_normal_bodyAxes);

            }

        }

        static std::array<Vector3d, 8> calculate_vertices_bodyAxes(scalar midlength_x, scalar midlength_y, scalar midlength_z)
        {
            return std::array<Vector3d, 8>{
                Vector3d{ -midlength_x, -midlength_y, -midlength_z }, // vertex 0
                Vector3d{ midlength_x, -midlength_y, -midlength_z },  // vertex 1
                Vector3d{ midlength_x, midlength_y, -midlength_z },   // vertex 2
                Vector3d{ -midlength_x, midlength_y, -midlength_z },  // vertex 3
                Vector3d{ -midlength_x, -midlength_y, midlength_z },  // vertex 4
                Vector3d{ midlength_x, -midlength_y, midlength_z },   // vertex 5
                Vector3d{ midlength_x, midlength_y, midlength_z },    // vertex 6
                Vector3d{ -midlength_x, midlength_y, midlength_z }    // vertex 7
            };

        }


    };


    class Immersed_naca0012 : public Immersed_solid
    {
        //
        // A naca0012 that lives inside our mesh
        //
        // NOTE: naca0012 from https://turbmodels.larc.nasa.gov/naca0012_val.html.
        //       Slight modifification of the official airfoil to get a sharp trailing
        //       edge.
        //
        // NOTE: T_b2a is the "body2aero" rotation matrix. The "aero axes" are those
        //       of the mesh, the "body axes" flight mechanics body axes (x towards the
        //       leading edge, z perpendicular to x in the plane of the airfoil, y along
        //       the span forming a rhs frame).
        //
        // NOTE: we define additional "naca axes", like the body axes ones but with x pointing
        //       backwards and z pointing to -z_body, with origin at the leading edge.
        //

    public:

        static constexpr scalar zmax_div_chord_standard = 0.0594689181;

        static scalar z_div_c_plus(scalar x_div_c, scalar zmax_div_chord)
        {
            // (z-positive / c) thickness of the naca0012 (z-negative part is just z_div_c_plus * -1.)
            return 10. * zmax_div_chord * (0.298222773 * std::sqrt(x_div_c) + x_div_c * (-0.127125232 + x_div_c * (-0.357907906 + x_div_c * (0.291984971 + x_div_c * (-0.105174606)))));
        }

        static scalar dz_div_c_plus_dx_div_c(scalar x_div_c, scalar zmax_div_chord)
        {
            // derivative with respect to (x / c) of (z-positive / c)
            return 10. * zmax_div_chord * (0.298222773 * 0.5 / std::sqrt(x_div_c) - 0.127125232 + x_div_c * (-0.357907906 * 2. + x_div_c * (0.291984971 * 3. + x_div_c * (-0.105174606 * 4.))));
        }


        Immersed_naca0012(const std::string &name, const Vector3d &pos_leading_edge, scalar chord, const Matrix3x3 &T_b2a, scalar span, scalar zmax_div_chord = zmax_div_chord_standard) :
            Immersed_solid(name),
            _leading_edge{ pos_leading_edge },
            _chord{ chord },
            _midspan{ 0.5 * span },
            _T_naca2a{ T_b2a * Matrix3x3{ -1., 0., 0.,
                                           0., 1., 0.,
                                           0., 0., -1. } },
            _zmax_div_chord{ zmax_div_chord }
        {}


    private:

        const Vector3d _leading_edge;
        const scalar _chord;
        const scalar _midspan;
        const Matrix3x3 _T_naca2a;
        const scalar _zmax_div_chord;


        bool is_inside(const Vector3d &point) const override
        {
            static constexpr bool on_surface_means_inside = true;

            const auto point_nacaAxes = _T_naca2a.t() * (point - _leading_edge);

#ifdef _MSC_VER
            bool is_inside2d, is_within_span;
            std::tie(is_inside2d, is_within_span)
#else
            const auto [is_inside2d, is_within_span]
#endif
                = is_inside_impl(point_nacaAxes, on_surface_means_inside);


            return is_inside2d && is_within_span;

        }

        std::tuple<Vector3d, Vector3d> project_onto_surface(const Vector3d &point) const override
        {
#ifdef _MSC_VER
            scalar dist_naca2point;
            Vector3d surface_normal;
            std::tie(std::ignore, dist_naca2point, surface_normal)
#else
            const auto [__ignore, dist_naca2point, surface_normal]
#endif
                = locate(point);

            return std::make_tuple(point - dist_naca2point * surface_normal, surface_normal);

        }


        std::tuple<bool, bool> is_inside_impl(const Vector3d &point_nacaAxes, bool on_surface_means_inside = false) const
        {
            //
            // Returns [is_inside2d, is_within_span]. "is_inside2d" will be true if the point is inside the
            // infinite span airfoil, "is_within_span" will check if the point is actually inside our airfoil's
            // span.
            //

            bool is_inside2d = false;
            if (on_surface_means_inside) {
                const bool within_x = point_nacaAxes.x() >= 0. && point_nacaAxes.x() <= _chord;
                if (within_x) {
                    is_inside2d = std::abs(point_nacaAxes.z()) <= z_plus_nacaAxes(point_nacaAxes.x());
                }
            }
            else {
                const bool within_x = point_nacaAxes.x() > 0. && point_nacaAxes.x() < _chord;
                if (within_x) {
                    is_inside2d = std::abs(point_nacaAxes.z()) < z_plus_nacaAxes(point_nacaAxes.x());
                }
            }

            const auto is_within_span = on_surface_means_inside ? std::abs(point_nacaAxes.y()) <= _midspan :
                                                                  std::abs(point_nacaAxes.y()) < _midspan;

            return std::make_tuple(is_inside2d, is_within_span);

        }

        scalar z_plus_nacaAxes(double x_nacaAxes) const
        {
            return _chord * z_div_c_plus(x_nacaAxes / _chord, _zmax_div_chord);
        }

        std::tuple<bool, scalar, Vector3d> locate(const Vector3d &point) const
        {
            //
            // Returns [is_inside, dist_naca2point, surface_normal] (surface_normal pointing outwards).
            // The vector r_naca2point can be obtained as dist_naca2point * surface_normal
            //

            auto point_nacaAxes = _T_naca2a.t() * (point - _leading_edge);

#ifdef _MSC_VER
            bool is_inside2d, is_within_span;
            std::tie(is_inside2d, is_within_span)
#else
            const auto [is_inside2d, is_within_span]
#endif
                = is_inside_impl(point_nacaAxes);


            if (is_inside2d && is_within_span) {
                // fast return for interior points:
                // the surface_normal doesn't matter, return whatever
                return std::make_tuple(true, 0., normalize(point - _leading_edge));
            }


            // take everything to the z-positive part
            const auto z_sign = sign(point_nacaAxes.z());
            point_nacaAxes.z() = std::abs(point_nacaAxes.z());


            Vector3d r_naca2point_nacaAxes;
            if (is_inside2d && !is_within_span) {
                // just a normal to the tip/root plane
                r_naca2point_nacaAxes = Vector3d{ 0., point_nacaAxes.y() - std::copysign(_midspan, point_nacaAxes.y()), 0. };

            }
            else {
                // solve the 2d projection problem in the domain [x, z] / chord, as if the airfoil
                // had infinite span
                static constexpr scalar x_max = 1.;
                static constexpr scalar x_min = 0.;
                const auto p = Vector3d{ point_nacaAxes.x(), 0., point_nacaAxes.z() } / _chord;


                // check if p is within the visible zone (zone of points that can be
                // projected)
                static constexpr scalar tol_visible = 1e-3;
                bool outside_visible_zone = false;
                if (p.x() >= x_max - tol_visible) {
                    r_naca2point_nacaAxes = p - Vector3d{ x_max, 0., 0. };

                    const auto n_trailing_edge = Vector3d{ -dz_div_c_plus_dx_div_c(x_max, _zmax_div_chord), 0, 1 };
                    outside_visible_zone = dot(Vector3d{ 0, 1, 0 }, cross(r_naca2point_nacaAxes, n_trailing_edge)) < 0;

                }
                else if (p.x() <= tol_visible) {
                    r_naca2point_nacaAxes = p - Vector3d{ x_min, 0., 0. };

                    // the x-negative visible zone is everything except z = 0
                    static constexpr auto tol_le = 1e-10;
                    outside_visible_zone = std::abs(r_naca2point_nacaAxes.z()) < tol_le;

                }


                if (!outside_visible_zone) {
                    // solve the projection problem by the damped Newton method,
                    // the leading edge region is stiff...
                    static constexpr scalar tol = 1e-10;
                    static constexpr scalar dz_max = 1e3;

                    const auto alpha = (p.x() < x_min) ? 0.001 : 0.01;
                    const std::size_t max_iters = (p.x() < x_min) ? 50000 : 5000;
                    bool found = false;

                    // seed point
                    auto c = Vector3d{ 0.5, 0., z_div_c_plus(0.5, _zmax_div_chord) };

                    for (auto iter = 0u; iter < max_iters; ++iter) {
                        const auto dz = std::min(dz_max, dz_div_c_plus_dx_div_c(c.x(), _zmax_div_chord));
                        const auto t = Vector3d{ 1., 0., dz };

                        const auto d = project_point_onto_line(p, c, t) - c;
                        const auto dx = alpha * dot(t, d) / dot(t, t);

                        if (norm(d) < tol || std::abs(dx) < tol) {
                            found = true;
                            break;
                        }

                        c.x() = std::max(x_min, std::min(x_max, c.x() + dx));
                        c.z() = z_div_c_plus(c.x(), _zmax_div_chord);

                    }

                    if (found) {
                        r_naca2point_nacaAxes = p - c;

                    }
                    else {
                        std::runtime_error excp("naiveDG::Immersed_naca0012::locate: the projection algorithm failed.");
                        std::cerr << excp.what() << ", point = " << point << std::endl;
                        throw excp;
                    }

                }

                // return to the original domain multiplying by the chord
                r_naca2point_nacaAxes *= _chord;

                // return to the 3d world by taking the span into account
                if (!is_within_span) {
                    r_naca2point_nacaAxes.y() = point_nacaAxes.y() - std::copysign(_midspan, point_nacaAxes.y());
                }

            }


            // return to the z-negative part if necessary
            r_naca2point_nacaAxes.z() = z_sign *  r_naca2point_nacaAxes.z();

            const auto surface_normal_nacaAxes = normalize(r_naca2point_nacaAxes);
            const auto dist_naca2point = norm(r_naca2point_nacaAxes);

            return std::make_tuple(false, dist_naca2point, _T_naca2a * surface_normal_nacaAxes);
        }

        static Vector3d project_point_onto_line(const Vector3d &p, const Vector3d &c, Vector3d t)
        {
            //
            // Projects point p onto the line given by point c and vector t
            //

            const auto r = p - c;
            t = normalize(t);

            return c + dot(r, t) * t;

        }


    };


    class Immersed_bump : public Immersed_solid
    {
        //
        // Combines a flat plate BC + the bump from "https://turbmodels.larc.nasa.gov/bump_sa.html" over it, in the x-z plane.
        //

    public:

        using base_type = Immersed_solid;

        Immersed_bump(std::string name) : base_type(name)
        {
            _num_seeds = 10000u;
            _xbump_seeds = linspace(0.3, 1.2, _num_seeds);
            _zbump_seeds.resize(_num_seeds);
            std::transform(_xbump_seeds.cbegin(), _xbump_seeds.cend(),
                           _zbump_seeds.begin(),
                           [](auto x) { return zbump(x); });
        }

        bool is_inside(const Vector3d &point) const override
        {
            return point.x() >= 0.3 && point.x() <= 1.2 && point.z() <= zbump(point.x());
        }

        std::tuple<Vector3d, Vector3d> project_onto_surface(const Vector3d &point) const
        {
            if (is_inside(point)) {
                return { point, normalize(point) };
            }

            // find the best seed from the ones we've precalculated
            auto d2_seed = std::numeric_limits<scalar>::max();
            std::size_t i_seed = 0u;
            for (auto i = 0u; i < _num_seeds; ++i) {
                const auto dx = point.x() - _xbump_seeds[i];
                const auto dz = point.z() - _zbump_seeds[i];
                const auto d2 = dx * dx + dz * dz;
                if (d2 < d2_seed) {
                    i_seed = i;
                    d2_seed = d2;
                }
            }

            if ((i_seed == 0u && point.x() < 0.3) || (i_seed == _num_seeds - 1u && point.x() > 1.2)) {
                // return the plate... this works better for the ib method
                if (point.x() < 0. || point.x() > 1.5) {
                    // the closest must be the flat plate under the bump
                    if (point.x() < 0.) {
                        return { Vector3d{ 0., point.y(), 0. }, normalize(point - Vector3d{ 0., point.y(), 0. }) };
                    }
                    else {
                        return { Vector3d{ 1.5, point.y(), 0. }, normalize(point - Vector3d{ 1.5, point.y(), 0. }) };
                    }
                }
                else {
                    return { Vector3d{ point.x(), point.y(), 0. }, Vector3d{ 0., 0., 1. } };
                }

                //return { Vector3d{ _xbump_seeds[i_seed], point.y(), _zbump_seeds[i_seed] },
                //         normalize(Vector3d{ point.x(), 0., point.z() } - Vector3d{ _xbump_seeds[i_seed], 0., _zbump_seeds[i_seed] }) };
            }

            // d(d2)/dx = 0 with the best seed
            const auto [x, fval, exitflag] = tr7::fzero([&](auto x) { return (point.x() - x) - (point.z() - zbump(x)) * dzbump_dx(x); }, _xbump_seeds[i_seed]);
            auto pbump = Vector3d{ x, point.y(), zbump(x) };
            if (exitflag != tr7::numeric_success || distance(pbump, point) > std::sqrt(d2_seed)) {
                // fzero went to a maximum instead of a minimum... who cares!!
                pbump = Vector3d{ _xbump_seeds[i_seed], point.y(), _zbump_seeds[i_seed] };
            }

            return { pbump,
                     normalize(point - pbump) };
        }

        scalar wall_distance(const Vector3d &point) const
        {
            if (point.x() < 0. || point.x() > 1.5) {
                // the closest must be the flat plate under the bump
                if (point.x() < 0.) {
                    return distance(point, Vector3d{ 0., point.y(), 0. });
                }
                else {
                    return distance(point, Vector3d{ 1.5, point.y(), 0. });
                }
            }
            else {
                if (is_inside(point)) {
                    return WALL_DISTANCE_INSIDE;
                }

                // distance to the plate
                const auto dplate = std::max(0., point.z());

                // distance to the bump
                const auto dbump = base_type::wall_distance(point);

                // return the minimum
                return std::min(dplate, dbump);
            }
        }

    private:

        std::size_t _num_seeds;
        std::vector<scalar> _xbump_seeds;
        std::vector<scalar> _zbump_seeds;

        static scalar zbump(scalar x)
        {
            if (x >= 0.3 && x <= 1.2) {
                const auto B = std::sin(pi*x / 0.9 - (pi / 3.));
                return 0.05 * B * B * B * B;
            }
            else {
                return 0.;
            }
        }

        static scalar dzbump_dx(scalar x)
        {
            if (x >= 0.3 && x <= 1.2) {
                const auto B = std::sin(pi*x / 0.9 - (pi / 3.));
                const auto dB_dx = std::cos(pi*x / 0.9 - (pi / 3.)) * pi / 0.9;
                return 0.05 * 4. * B * B * B * dB_dx;
            }
            else {
                return 0.;
            }
        }
    };


    class Immersed_bump_symmetric : public Immersed_solid
    {
    public:

        using base_type = Immersed_solid;

        Immersed_bump_symmetric(std::string name, scalar zplate) : base_type(name), _zplate{ zplate }
        {
            _num_seeds = 10000u;
            _xbump_seeds = linspace(0.3, 1.2, _num_seeds);
            _zbump_seeds.resize(_num_seeds);
            std::transform(_xbump_seeds.cbegin(), _xbump_seeds.cend(),
                           _zbump_seeds.begin(),
                           [&](auto x) { return zbump(x); });
        }

        bool is_inside(const Vector3d &point) const override
        {
            return (point.x() >= 0.3 && point.x() <= 1.2 && std::abs(point.z()) <= zbump(point.x())) ||
                   (point.x() > 0. && point.x() < 1.5 && std::abs(point.z()) <= _zplate);
        }

        std::tuple<Vector3d, Vector3d> project_onto_surface(const Vector3d &point) const
        {
            if (is_inside(point)) {
                return { point, Vector3d{ 0., 0., 1. * sign(point.z()) } };
            }

            // find the best seed from the ones we've precalculated
            auto d2_seed = std::numeric_limits<scalar>::max();
            std::size_t i_seed = 0u;
            for (auto i = 0u; i < _num_seeds; ++i) {
                const auto dx = point.x() - _xbump_seeds[i];
                const auto dz = std::abs(point.z()) - _zbump_seeds[i];
                const auto d2 = dx * dx + dz * dz;
                if (d2 < d2_seed) {
                    i_seed = i;
                    d2_seed = d2;
                }
            }

            if ((i_seed == 0u && point.x() < 0.3) || (i_seed == _num_seeds - 1u && point.x() > 1.2)) {
                // return the plate
                if (point.x() < 0. || point.x() > 1.5) {
                    // the closest must be the flat plate under the bump
                    if (point.x() < 0.) {
                        return { Vector3d{ 0., point.y(), _zplate * sign(point.z()) }, normalize(point - Vector3d{ 0., point.y(), _zplate * sign(point.z()) }) };
                    }
                    else {
                        return { Vector3d{ 1.5, point.y(), _zplate * sign(point.z()) }, normalize(point - Vector3d{ 1.5, point.y(), _zplate * sign(point.z()) }) };
                    }
                }
                else {
                    return { Vector3d{ point.x(), point.y(), std::min(_zplate, std::abs(point.z())) * sign(point.z()) }, Vector3d{ 0., 0., 1. * sign(point.z()) } };
                }

                //return { Vector3d{ _xbump_seeds[i_seed], point.y(), _zbump_seeds[i_seed] },
                //         normalize(Vector3d{ point.x(), 0., point.z() } - Vector3d{ _xbump_seeds[i_seed], 0., _zbump_seeds[i_seed] }) };
            }

            // d(d2)/dx = 0 with the best seed
            const auto [x, fval, exitflag] = tr7::fzero([&](auto x) { return (point.x() - x) - (std::abs(point.z()) - zbump(x)) * dzbump_dx(x); }, _xbump_seeds[i_seed]);
            auto pbump = Vector3d{ x, point.y(), zbump(x)  * sign(point.z()) };
            if (exitflag != tr7::numeric_success || distance(pbump, point) > std::sqrt(d2_seed)) {
                // fzero went to a maximum instead of a minimum... who cares!!
                pbump = Vector3d{ _xbump_seeds[i_seed], point.y(), _zbump_seeds[i_seed] * sign(point.z()) };
            }

            return { pbump,
                     normalize(point - pbump) };
        }

        scalar wall_distance(const Vector3d &point) const
        {
            if (point.x() < 0. || point.x() > 1.5) {
                // the closest must be the flat plate under the bump
                if (point.x() < 0.) {
                    return distance(point, Vector3d{ 0., point.y(), _zplate * sign(point.z()) });
                }
                else {
                    return distance(point, Vector3d{ 1.5, point.y(), _zplate * sign(point.z()) });
                }
            }
            else {
                if (is_inside(point)) {
                    return WALL_DISTANCE_INSIDE;
                }

                // distance to the plate
                const auto dplate = std::max(0., std::abs(point.z()) - _zplate);

                // distance to the bump
                const auto dbump = base_type::wall_distance(point);

                // return the minimum
                return std::min(dplate, dbump);
            }
        }

    private:

        const scalar _zplate;
        std::size_t _num_seeds;
        std::vector<scalar> _xbump_seeds;
        std::vector<scalar> _zbump_seeds;

        scalar zbump(scalar x) const
        {
            if (x >= 0.3 && x <= 1.2) {
                const auto B = std::sin(pi*x / 0.9 - (pi / 3.));
                return std::max(0.05 * B * B * B * B, _zplate);
            }
            else if (x > 0. && x < 1.5) {
                return _zplate;
            }
            else {
                return 0.;
            }
        }

        scalar dzbump_dx(scalar x) const
        {
            if (x >= 0.3 && x <= 1.2) {
                if (zbump(x) > _zplate) {
                    const auto B = std::sin(pi*x / 0.9 - (pi / 3.));
                    const auto dB_dx = std::cos(pi*x / 0.9 - (pi / 3.)) * pi / 0.9;
                    return 0.05 * 4. * B * B * B * dB_dx;
                }
                else {
                    return 0.;
                }
            }
            else if (x > 0. && x < 1.5) {
                return _zplate;
            }
            else {
                return 0.;
            }
        }
    };
}


#endif
