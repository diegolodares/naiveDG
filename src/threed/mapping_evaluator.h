#ifndef _NAIVEDG_MAPPING_EVALUATOR_H_
#define _NAIVEDG_MAPPING_EVALUATOR_H_
#pragma once


#include "threed/mappings.h"


//
// Defines the Mapping_evaluator class, which holds and evaluates a given mapping (for example an Hexa),
// providing a mesh element with the necessary volumetric information at its common grid (defined by 3
// interpolation_groups interp_x, interp_y, interp_z), and also at its faces. All of our mesh element
// classes will inherit from it.
//


namespace naiveDG
{
    class Mapping_evaluator
    {
        //
        // Evaluates a given Mapping (for example an Hexa), providing a mesh element with all
        // the necessary volumetric information at its common grid (the one defined by 3
        // interpolation_groups interp_x, interp_y, interp_z), and at its faces.
        //

    public:

        Mapping_evaluator(const Mapping &m,
                          const interpolation_group &interp_x_,
                          const interpolation_group &interp_y_,
                          const interpolation_group &interp_z_);


        // query mapping
        constexpr const Mapping& mapping() const { return _m; }

        // query interpolation_groups
        constexpr const interpolation_group& interp_x() const { return _interp_x; }
        constexpr const interpolation_group& interp_y() const { return _interp_y; }
        constexpr const interpolation_group& interp_z() const { return _interp_z; }

        // query the interpolation_groups that act along a certain side
        std::tuple<const interpolation_group &, const interpolation_group &> interp(side s) const;

        // query num_points along a certain side
        std::tuple<const std::size_t &, const std::size_t &> num_points(side s) const;

        // query total_points for a certain side
        const std::size_t& total_points(side s) const;

        // query total points inside the element
        constexpr const std::size_t& total_points() const { return _total_points.volume; }

        // query volume
        constexpr const scalar& volume() const { return _volume; }

        // query jacobian inverses
        constexpr const std::vector<scalar>& inv_jacobians() const { return _invJ; }

        // query the common grid's global coordinates
        constexpr const std::vector<Vector3d>& coordinates() const { return _coordinates; }

        // query coordinates on a face
        std::vector<Vector3d> side_coordinates(side s) const;

        // query framesign
        const auto& framesign() const { return _framesign; }

        // query contravariant basis
        constexpr const std::vector<Vector3d::basis>& contravariant_basis() const { return _contravariant_basis; }


        // evaluates a side using the element's own interpolation_group information. Returns
        // [normals_tan1_tan2, scales, area] of the queried side. With inputs transpose_results,
        // reverse_results_along_x and reverse_results_along_y, the function applies transformations
        // to the resulting std::vectors in order to return them in an adequate order (remember that
        // transposition takes precedence over axis reversion)
        using surface_data = std::tuple<std::vector<Vector3d::basis>, std::vector<scalar>, scalar>;

        surface_data conforming_side_evaluation(side s,
                                                bool transpose_results = false,
                                                bool reverse_results_along_x = false,
                                                bool reverse_results_along_y = false) const;


        // interpolates a volumetric property to the desired side. applies f() to each element of val before interpolating
        // (if not specified, f() does nothing)
        template<typename T, typename Fun = identity<T>>
        auto take2side(side s, const std::vector<T> &val, Fun f = identity<T>{}) const;


        // returns the area of a side and the contravariant vectors used to calculate it
        std::tuple<scalar, std::vector<Vector3d>> side_area(side s) const;


    protected:

        // resize (change mapping, p-adaptation, etc): to call after externally modifying
        // the interpolation_groups and/or the Mapping that govern this object
        void resize();


        // mapping & interpolation groups along each dimension
        const Mapping &_m;
        const interpolation_group &_interp_x;
        const interpolation_group &_interp_y;
        const interpolation_group &_interp_z;

        // total points
        struct {
            std::size_t frontback;
            std::size_t bottomtop;
            std::size_t rightleft;
            std::size_t volume;
        } _total_points;

        // the evaluated volumetric data
        const float _framesign;                            // +1 if my local axes form a righ-hand-sided frame, -1. otherwise
        std::vector<Vector3d> _coordinates;                // global (cartesian) coordinates of the common grid points
        std::vector<Vector3d::basis> _contravariant_basis; // contravariant basis at the common grid points
        std::vector<scalar> _invJ;                         // inverse of the Jacobian at the common grid points
        scalar _volume;                                    // total volume of the mapping


    private:

        void evaluate();

        surface_data conforming_side_evaluation_impl(side s) const;

        // ctor helper
        static float calculate_framesign(const Mapping &m);


    };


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


    template<typename T, typename Fun>
    auto Mapping_evaluator::take2side(side s, const std::vector<T> &val, Fun f) const
    {
        //
        // Interpolates to the desired side a volumetric value "val" (size(val) = N * M * R, should represent a cube in column-major format). Applies
        // function f() to each element of "val" before interpolating
        //


#ifndef _MSC_VER
        using value_type = typename std::remove_cv_t<typename std::remove_reference_t<typename std::invoke_result<Fun, const T &>::type>>;
#else
        using value_type = typename std::remove_cv_t<typename std::remove_reference_t<typename std::result_of<Fun(const T &)>::type>>;
#endif

        // our return type
        using V = std::vector<value_type>;

        const auto &N = _interp_x.num_points();
        const auto &M = _interp_y.num_points();
        const auto &R = _interp_z.num_points();

        // interpolation formula for front and back sides
#define _FRONT_AND_BACK_INTERP(_MY_Lagrange) { V ret(N * R, value_type(0.)); \
                                               for (auto k = 0u; k < R; ++k) { \
                                                   const auto kN = k * N; \
                                                   const auto kNM = kN * M; \
                                                   for (auto j = 0u; j < M; ++j) { \
                                                       const auto &l_y = this->_interp_y. _MY_Lagrange ()[j]; \
                                                       const auto jN = j * N; \
                                                       for (auto i = 0u; i < N; ++i) { \
                                                           const auto ijk = i + jN + kNM; \
                                                           const auto ik = i + kN; \
                                                           ret[ik] += l_y * f(val[ijk]); \
                                                       } \
                                                   } \
                                               } \
                                               return ret; }

        // interpolation formula for bottom and top sides
#define _BOTTOM_AND_TOP_INTERP(_MY_Lagrange) { V ret(N * M, value_type(0.)); \
                                               for (auto k = 0u; k < R; ++k) { \
                                                   const auto &l_z = this->_interp_z. _MY_Lagrange ()[k]; \
                                                   const auto kNM = k * N * M; \
                                                   for (auto j = 0u; j < M; ++j) { \
                                                       const auto jN = j * N; \
                                                       for (auto i = 0u; i < N; ++i) { \
                                                           const auto ijk = i + jN + kNM; \
                                                           const auto ij = i + jN; \
                                                           ret[ij] += l_z * f(val[ijk]); \
                                                       } \
                                                   } \
                                               } \
                                               return ret; }

        // interpolation formula for right and left sides
#define _RIGHT_AND_LEFT_INTERP(_MY_Lagrange) { V ret(M * R, value_type(0.)); \
                                               for (auto k = 0u; k < R; ++k) { \
                                                   const auto kM = k * M; \
                                                   const auto kNM = kM * N; \
                                                   for (auto j = 0u; j < M; ++j) { \
                                                       const auto jN = j * N; \
                                                       const auto jk = j + kM; \
                                                       for (auto i = 0u; i < N; ++i) { \
                                                           const auto &l_x = this->_interp_x. _MY_Lagrange ()[i]; \
                                                           const auto ijk = i + jN + kNM; \
                                                           ret[jk] += l_x * f(val[ijk]); \
                                                       } \
                                                   } \
                                               } \
                                               return ret; }


        switch (s) {
        case side::front:
            _FRONT_AND_BACK_INTERP(l_m)
        case side::back:
            _FRONT_AND_BACK_INTERP(l_p)
        case side::bottom:
            _BOTTOM_AND_TOP_INTERP(l_m)
        case side::right:
            _RIGHT_AND_LEFT_INTERP(l_p)
        case side::top:
            _BOTTOM_AND_TOP_INTERP(l_p)
        case side::left:
            _RIGHT_AND_LEFT_INTERP(l_m)
#ifdef __INTEL_COMPILER
                // I'm unable to make the #pragma warning disable work for the Intel compiler...
                // it is an enum class, for fuck's sake!
        default: throw;
#endif
        }


        // macro cleanup
#undef _FRONT_AND_BACK_INTERP
#undef _BOTTOM_AND_TOP_INTERP
#undef _RIGHT_AND_LEFT_INTERP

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


#endif