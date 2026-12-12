#ifndef _NAIVEDG_MAPPINGS_H_
#define _NAIVEDG_MAPPINGS_H_
#pragma once


#include "spatial.h"
#include "threed/geometry.h"


//
// Defines classes that deal with geometric mappings:
//
//     * Mapping: abstract base class from which all classes that represent a mapping should inherit.
//     * Hexa: class that represents a 3D hexahedral mapping with faces formed by naiveDG::Surface
//           objects. As we've settled, it inherits from Mapping.
//


namespace naiveDG
{
    class Mapping
    {
        //
        // Establishes the generic interface that all classes that represent a mapping must define.
        // A mapping is a function that transforms local coordinates into global ones:
        //
        //                Mapping(chi, eta, zeta) = [x; y; z]
        //

    public:

        virtual ~Mapping() = default;

        // query mapping
        virtual Vector3d operator()(scalar chi, scalar eta, scalar zeta) const = 0;
        virtual dynarray<Vector3d, 3> operator()(const vector &chis, const vector &etas, const vector &zetas) const = 0; // cross-evaluation

        // query covariant basis,
        // returns [a_chi, a_eta, a_zeta] ==  [(dx_dchi, dy_dchi, dz_dchi), (dx_deta, dy_deta, dz_deta), (dx_dzeta, dy_dzeta, dz_dzeta)]
        virtual Vector3d::basis covariant_basis(scalar chi, scalar eta, scalar zeta) const = 0;

        // query Jacobian (throws if abs(J) < eps * tol)
        static scalar J(const Vector3d &a_chi, const Vector3d &a_eta, const Vector3d &a_zeta) noexcept(false);
        virtual scalar J(scalar chi, scalar eta, scalar zeta) const noexcept(false) = 0;

        // query contravariant basis (crossform), returns [Ja_chi, Ja_eta, Ja_zeta].
        static Vector3d::basis contravariant_basis(const Vector3d &a_chi, const Vector3d &a_eta, const Vector3d &a_zeta);

        // determine if a given point is inside the mapping, and get its local coordinates. Returns [true/false, [chi; eta; zeta]].
        // [chi, eta, zeta] are only valid if result is true. If "approximate_by_polyhedral" is true, we approximate the mapping
        // with a polyhedral one (flat faces, straight edges)
        virtual std::tuple<bool, Vector3d> is_inside(const Vector3d& x, bool approximate_by_polyhedral = false) const = 0;


    protected:

        // our geometric numerical tolerance, as a factor of machine eps
        static constexpr scalar tol = 1e10;

    };


    class Hexa : public Mapping
    {
        //
        // 3D hexahedral mapping, follows Kopriva's ordering and notation for
        // "transfinite interpolation with linear blending" (wtf).
        //
        // * Hexa(chi, eta, zeta) = [x(chi, eta, zeta); y(chi, eta, zeta); z(chi, eta, zeta)], with local
        //   coordinates chi, eta, zeta \in [-1, 1].
        //
        // * "f" are the faces (6), "e" are the edges (12), "v" are the vertices (8):
        //
        //             v7                            v6
        //              o_____________e6_>___________o          Faces:                       Edges:
        //             /|                           /|         ---------------------------  -----------------
        //            / |                          / |          * front:  f0 (eta  = -1.)    * e0:  v0 -> v1
        //           ^  ^                         ^  ^          * back:   f1 (eta  = +1.)    * e1:  v1 -> v5
        //          /   |       /f4/             /   |          * bottom: f2 (zeta = -1.)    * e2:  v4 -> v5
        //        e11   e7                     e10   e5         * right:  f3 (chi  = +1.)    * e3:  v0 -> v4
        //        /     |          |f1|        /     |          * top:    f4 (zeta = +1.)    * e4:  v3 -> v2
        //    v4 /      |                  v5 /      |          * left:   f5 (chi  = -1.)    * e5:  v2 -> v6
        //      o_____________e2_>___________o       |                                       * e6:  v7 -> v6
        //      |       |                    | |f3|  |                                       * e7:  v3 -> v7
        //      | |f5|  o-------------e4->---|------ o v2        zeta                        * e8:  v0 -> v3
        //      |      / v3                  |      /           ^                            * e9:  v1 -> v2
        //      ^     ^      |f0|            ^     ^            |                            * e10: v5 -> v6
        //      |    /                       |    /             |    ^ eta                   * e11: v4 -> v7
        //      e3  e8           /f2/        e1  e9             |   /
        //      |  /                         |  /               |  /
        //      | /                          | /                | /
        //      |/                           |/                 |/
        //      o_____________e0_>___________o                  ----------> chi
        //     v0                            v1
        //
        //
        // * NOTE: remember that in 3D we always follow the order "front, back, bottom, right, top, left"
        //         (and in 2D, "bottom, right, top, left").
        //

    public:

        using faces_storage_type = sixsides<Surface>;
        using edges_storage_type = std::array<Curve, 12>;
        using vertices_storage_type = std::array<Vector3d, 8>;


        Hexa(Surface f_front, Surface f_back, Surface f_bottom, Surface f_right, Surface f_top, Surface f_left);

        // query boundaries and corners
        constexpr const faces_storage_type& faces() const { return f; };
        constexpr const edges_storage_type& edges() const { return e; };
        constexpr const vertices_storage_type& vertices() const { return v; };

        // query if we have a polyhedron (all faces are planar && all edges are straight)
        constexpr bool is_polyhedral() const { return _is_polyhedral; };

        // query mapping
        Vector3d operator()(scalar chi, scalar eta, scalar zeta) const override;
        dynarray<Vector3d, 3> operator()(const vector &chis, const vector &etas, const vector &zetas) const override; // cross-evaluation

        // query covariant basis,
        // returns [a_chi, a_eta, a_zeta] ==  [(dx_dchi, dy_dchi, dz_dchi), (dx_deta, dy_deta, dz_deta), (dx_dzeta, dy_dzeta, dz_dzeta)]
        Vector3d::basis covariant_basis(scalar chi, scalar eta, scalar zeta) const override;

        // query Jacobian (throws if abs(J) < eps * tol)
        using Mapping::J;
        scalar J(scalar chi, scalar eta, scalar zeta) const noexcept(false) override;

        // determine if a given point is inside the mapping, and get its local coordinates. Returns [true/false, [chi, eta, zeta]].
        // [chi, eta, zeta] are only valid if result is true. If "approximate_by_polyhedral" is true, we approximate the mapping
        // with a polyhedral one (flat faces, straight edges)
        std::tuple<bool, Vector3d> is_inside(const Vector3d& x, bool approximate_by_polyhedral = false) const override;

        // returns the a list of the indices of the vertices that correspond to a face, in order
        // "southwest, southeast, northeast, northwest". For example,
        // vertices_of_face(side::front) = { 0, 1, 5, 4 }
        static std::array<std::size_t, 4> vertices_of_face(side s);

        // returns the a list of the indices of the edges that correspond to a face, in order
        // "bottom, right, top, left". For example,
        // edges_of_face(side::right) = { 9, 5, 10, 1 }
        static std::array<std::size_t, 4> edges_of_face(side s);


    private:

        // faces, edges and vertices
        const faces_storage_type f;
        const edges_storage_type e;
        const vertices_storage_type v;

        // is it a polyhedral?
        const bool _is_polyhedral;

        // mapping (operator()) for the polyhedral (the Hexa with planar faces and straight edges)
        Vector3d polyhedral_mapping(scalar chip1, scalar mchim1,
            scalar etap1, scalar metam1,
            scalar zetap1, scalar mzetam1) const;

        // covariant basis for the polyhedral (the Hexa with planar faces and straight edges)
        Vector3d::basis polyhedral_covariant_basis(scalar chip1, scalar mchim1,
            scalar etap1, scalar metam1,
            scalar zetap1, scalar mzetam1) const;

        // inner checks
        bool check_if_polyhedral() const;
        void check_edge_coherence() const;


        // extract edges and vertices during initialization (ctor helpers)
        static edges_storage_type extract_edges(const sixsides<Surface> &faces);
        static vertices_storage_type extract_vertices(const std::array<Curve, 12> &edges);


        // additional derivatives:
        // returns [a_chi_chi; a_chi_eta; a_chi_zeta; a_eta_eta; a_eta_zeta; a_zeta_zeta]
        std::array<Vector3d, 6> covariant_derivatives(scalar chi, scalar eta, scalar zeta) const;

        // same as above, but diagonal ones are zero by definition, so returns [a_chi_eta; a_chi_zeta; a_eta_zeta]
        std::array<Vector3d, 3> polyhedral_covariant_derivatives(scalar chip1, scalar mchim1,
            scalar etap1, scalar metam1,
            scalar zetap1, scalar mzetam1) const;


        // returns [Ja_chi, Ja_eta, Ja_zeta] (invariant form formula, since the crossform is a
        // static formula implemented by the base class). NOTE: this is just a function for testing,
        // nobody should call it, since the true invariant form must be calculated with the polynomial
        // order we'll use to solve our equations, not with the one used to define the map)
        Vector3d::basis contravariant_basis_invariantform(scalar chi, scalar eta, scalar zeta,
                                                          const Vector3d &a_chi, const Vector3d &a_eta, const Vector3d &a_zeta) const;

    };


}


#endif
