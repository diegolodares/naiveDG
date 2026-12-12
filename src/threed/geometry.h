#ifndef _NAIVEDG_GEOMETRY_H_
#define _NAIVEDG_GEOMETRY_H_
#pragma once


#include "lagrange.h"
#include "threed/algebra.h"


//
// Classes to set up PDEs in three space dimensions:
//
//    * side: an enum that labels the 6 sides that can exist in the 3D space (front, back, bottom, right, top, left).
//  * plane: an enum that labels the planes of a face (minus, plus).
//  * foursides: an wrapped std::array<T, 4> that stores a magnitude that exists at 4 sides (bottom, right, top, left; used for surfaces).
//  * sixsides: an wrapped std::array<T, 6> that stores a magnitude that exists at 6 sides (front, back, bottom, right, top, left; used for volumes).
//  * twoplanes: an wrapped std::array<T, 2> that stores a magnitude that exists at 2 planes (minus, plus; used for surfaces).
//
//  * Curve: a class that represents an interpolated curve in the 3D space, C(s) = [x(s), y(s), z(s)], formed from a given set of arclenghts and points.
//  * Surface: a class that represents an interpolated surface in the 3D space, S(chi, eta) = [x(chi, eta), y(chi, eta), z(chi, eta)], formed from a
//             rectangular grid of local coordinates (chi, eta) and a matrix of points.
//


namespace naiveDG
{
#ifdef _MSC_VER
    // disable Visual studio stupid warning ("not all control paths return a
    // value"), when using the enum class naiveDG::side
#pragma warning(push)
#pragma warning( disable : 4715 )
#elif defined(__GNUC__) || defined(__GNUG__)
    // disable g++ buggy warning ("not all control paths return a value") when
    // using the enum class naiveDG::side
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif


    enum class side
    {
        //
        // An enum used to label the sides of a Hexa
        //

        front = 0u,
        back,
        bottom,
        right,
        top,
        left

    };


#ifdef _MSC_VER
    // disable Visual Studio 2015 useless
    // warning ("'const' static/global data initialized with compiler generated default constructor fills the object with zeros")
#pragma warning(push)
#pragma warning(disable : 4268)
#endif

    static constexpr std::array<side, 6> side_enumeration{ side::front, side::back, side::bottom, side::right, side::top, side::left }; // we ALWAYS follow this order when traversing sides

#ifdef _MSC_VER
#pragma warning(pop)
#endif

#if !defined(__INTEL_COMPILER) && !defined(_MSC_VER)
    constexpr
#else
    inline
#endif
        side operator!(side rhs)
    {
        switch (rhs) {
        case side::front:  return side::back;
        case side::back:   return side::front;
        case side::bottom: return side::top;
        case side::right:  return side::left;
        case side::top:    return side::bottom;
        case side::left:   return side::right;
#ifdef __INTEL_COMPILER
            // I'm unable to make the #pragma warning disable work for the Intel compiler...
            // it is an enum class, for fuck's sake!
        default: throw;
#endif
        }
    }


    enum class plane
    {
        //
        // An enum used to label the "minus" and "plus" planes of a face
        //

        minus = 0u,
        plus

    };

#if !defined(__INTEL_COMPILER) && !defined(_MSC_VER)
    constexpr
#else
    inline
#endif
        plane operator!(plane rhs)
    {
        switch (rhs) {
        case plane::minus: return plane::plus;
        case plane::plus:  return plane::minus;
#ifdef __INTEL_COMPILER
            // I'm unable to make the #pragma warning disable work for the Intel compiler...
            // it is an enum class, for fuck's sake!
        default: throw;
#endif
        }
    }


    template<typename T>
    class foursides : std::array<T, 4>
    {
        //
        // Stores a magnitude that exists at four sides
        //

        using base_type = std::array<T, 4>;


    public:

        foursides() = default;

        foursides(T bottom_, T right_, T top_, T left_) :
            base_type{ std::move(bottom_), std::move(right_), std::move(top_), std::move(left_) } {}

        template<typename S,
                 typename std::enable_if_t<!std::is_same<S, T>::value>* = nullptr>
        foursides(const S &bottom_, const S &right_, const S &top_, const S &left_) :
            base_type{ T(bottom_), T(right_), T(top_), T(left_) } {}

        foursides(const T &all_) : foursides(all_, all_, all_, all_) {}

        template<typename Fun, typename... Args,
#ifndef _MSC_VER
                 typename std::enable_if_t<std::is_invocable<Fun, side, Args&&...>::value>* = nullptr>
#else
                 typename std::enable_if_t<std::is_convertible<typename std::result_of<Fun(side, Args&&...)>::type, T>::value>* = nullptr>
#endif
        foursides(Fun f, Args&&... args) :
            base_type{ f(side::bottom, std::forward<Args>(args)...),
                       f(side::right, std::forward<Args>(args)...),
                       f(side::top, std::forward<Args>(args)...),
                       f(side::left, std::forward<Args>(args)...) } {}

        using base_type::operator[];
        using base_type::begin;
        using base_type::end;
        using base_type::cbegin;
        using base_type::cend;
        using base_type::rbegin;
        using base_type::rend;
        using base_type::crbegin;
        using base_type::crend;

        constexpr const T& operator[](side s) const { return (*this)[static_cast<std::size_t>(s) - 2]; }

        constexpr const T& bottom() const { return (*this)[0]; }
        constexpr const T& right() const { return (*this)[1]; }
        constexpr const T& top() const { return (*this)[2]; }
        constexpr const T& left() const { return (*this)[3]; }

        constexpr_ T& operator[](side s) { return (*this)[static_cast<std::size_t>(s) - 2]; }

        constexpr_ T& bottom() { return (*this)[0]; }
        constexpr_ T& right() { return (*this)[1]; }
        constexpr_ T& top() { return (*this)[2]; }
        constexpr_ T& left() { return (*this)[3]; }


        template<typename Ty = T,
                 typename std::enable_if_t<tr7::has_resize<Ty>::value>* = nullptr>
        void resize(std::size_t newsize)
        {
            bottom().resize(newsize);
            right().resize(newsize);
            top().resize(newsize);
            left().resize(newsize);
        }


    };


    template<typename T>
    class sixsides : std::array<T, 6>
    {
        //
        // Stores a magnitude that exists at six sides
        //

        using base_type = std::array<T, 6>;


    public:

        sixsides() = default;

        sixsides(T front_, T back_, T bottom_, T right_, T top_, T left_) :
            base_type{ std::move(front_), std::move(back_), std::move(bottom_), std::move(right_), std::move(top_), std::move(left_) } {}

        template<typename S,
                 typename std::enable_if_t<!std::is_same<S, T>::value>* = nullptr>
        sixsides(const S &front_, const S &back_, const S &bottom_, const S &right_, const S &top_, const S &left_) :
            base_type{ T(front_), T(back_), T(bottom_), T(right_), T(top_), T(left_) } {}

        sixsides(const T &all_) : sixsides(all_, all_, all_, all_, all_, all_) {}

        template<typename Fun, typename... Args,
#ifndef _MSC_VER
                 typename std::enable_if_t<std::is_invocable<Fun, side, Args&&...>::value>* = nullptr>
#else
                 typename std::enable_if_t<std::is_convertible<typename std::result_of<Fun(side, Args&&...)>::type, T>::value>* = nullptr>
#endif
        sixsides(Fun f, Args&&... args) :
            base_type{ f(side::front, std::forward<Args>(args)...),
                       f(side::back, std::forward<Args>(args)...),
                       f(side::bottom, std::forward<Args>(args)...),
                       f(side::right, std::forward<Args>(args)...),
                       f(side::top, std::forward<Args>(args)...),
                       f(side::left, std::forward<Args>(args)...) } {}

        using base_type::operator[];
        using base_type::begin;
        using base_type::end;
        using base_type::cbegin;
        using base_type::cend;
        using base_type::rbegin;
        using base_type::rend;
        using base_type::crbegin;
        using base_type::crend;

        constexpr const T& operator[](side s) const { return (*this)[static_cast<std::size_t>(s)]; }

        constexpr const T& front() const { return (*this)[0]; }
        constexpr const T& back() const { return (*this)[1]; }
        constexpr const T& bottom() const { return (*this)[2]; }
        constexpr const T& right() const { return (*this)[3]; }
        constexpr const T& top() const { return (*this)[4]; }
        constexpr const T& left() const { return (*this)[5]; }

        constexpr_ T& operator[](side s) { return (*this)[static_cast<std::size_t>(s)]; }

        constexpr_ T& front() { return (*this)[0]; }
        constexpr_ T& back() { return(*this)[1]; }
        constexpr_ T& bottom() { return (*this)[2]; }
        constexpr_ T& right() { return (*this)[3]; }
        constexpr_ T& top() { return(*this)[4]; }
        constexpr_ T& left() { return(*this)[5]; }


        template<typename Ty = T,
            typename std::enable_if_t<tr7::has_resize<Ty>::value>* = nullptr>
        void resize(std::size_t newsize)
        {
            front().resize(newsize);
            back().resize(newsize);
            bottom().resize(newsize);
            right().resize(newsize);
            top().resize(newsize);
            left().resize(newsize);

        }


    };

    template<typename T>
    class twoplanes : std::array<T, 2>
    {
        //
        // Stores a magnitude that exists at two planes
        //

        using base_type = std::array<T, 2>;


    public:

        twoplanes() = default;

        twoplanes(T minus_, T plus_) :
            base_type{ std::move(minus_), std::move(plus_) } {}

        template<typename S,
                 typename std::enable_if_t<!std::is_same<S, T>::value>* = nullptr>
        twoplanes(const S &minus_, const S &plus_) :
            base_type{ T(minus_), T(plus_) } {}

        twoplanes(const T &both_) : twoplanes(both_, both_) {}

        template<typename Fun, typename... Args, 
#ifndef _MSC_VER
                 typename std::enable_if_t<std::is_invocable<Fun, side, Args&&...>::value>* = nullptr>
#else
                 typename std::enable_if_t<std::is_convertible<typename std::result_of<Fun(side, Args&&...)>::type, T>::value>* = nullptr>
#endif
        twoplanes(Fun f, Args&&... args) :
            base_type{ f(plane::minus, std::forward<Args>(args)...),
                       f(plane::plus, std::forward<Args>(args)...) } {}

        using base_type::operator[];
        using base_type::begin;
        using base_type::end;
        using base_type::cbegin;
        using base_type::cend;
        using base_type::rbegin;
        using base_type::rend;
        using base_type::crbegin;
        using base_type::crend;

        constexpr const T& operator[](plane p) const { return (*this)[static_cast<std::size_t>(p)]; }

        constexpr const T& minus() const { return (*this)[0]; }
        constexpr const T& plus() const { return (*this)[1]; }

        constexpr_ T& operator[](plane p) { return (*this)[static_cast<std::size_t>(p)]; }

        constexpr_ T& minus() { return (*this)[0]; }
        constexpr_ T& plus() { return (*this)[1]; }


        template<typename Ty = T,
            typename std::enable_if_t<tr7::has_resize<Ty>::value>* = nullptr>
        void resize(std::size_t newsize)
        {
            minus().resize(newsize);
            plus().resize(newsize);
        }


    };


    class Curve : public Lagrange_interpolant<Vector3d>
    {
        //
        // 3D curve, C(s) = [x(s), y(s), z(s)], where s is the arclength \in [-1, 1].
        //

    public:

        using base_type = Lagrange_interpolant<Vector3d>;


        Curve(const vector &arclengths, const dynarray<Vector3d> &points);

        // query points
        const dynarray<Vector3d>& points() const { return base_type::values(); }

        // query if it is a line
        constexpr bool is_straight() const { return _is_straight; }

        // returns the curve's vertices:
        //  * first element of the returned array: s = -1.
        //  * second element of the returned array: s = +1.
        std::array<Vector3d, 2> vertices() const;


    private:

        const bool _is_straight;

        bool check_if_straight() const;

        using base_type::values;


    };


    class Surface : public Lagrange_interpolant2d<Vector3d>
    {
        //
        // Surface S(chi, eta) = [x(chi, eta), y(chi, eta), z(chi, eta)], where chi and eta are
        // the local tangent coordinates, both of them \in [-1, 1]. Constructed from a rectangular
        // grid defined by a vector of chis and a vector of etas, and a matrix of corresponding
        // values (x, y, z) at the grid points.
        //

    public:

        using base_type = Lagrange_interpolant2d<Vector3d>;


        // ctor for a general curved surface: remember that rows(points) == size(chis); cols(points) == size(etas)
        Surface(const vector &chis, const vector &etas, const dynarray<Vector3d, 2> &points);

        // ctor for a planar surface: it can be constucted from 4 corners
        Surface(const Vector3d &southwest_corner, const Vector3d &southeast_corner, const Vector3d &northeast_corner, const Vector3d &northwest_corner);

        // query points
        const dynarray<Vector3d, 2>& points() const { return base_type::values(); }

        // query if it can be contained in a plane
        constexpr bool is_planar() const { return _is_planar; }

        // returns the surface's edges
        Curve bottom_edge() const;
        Curve right_edge() const;
        Curve top_edge() const;
        Curve left_edge() const;
        foursides<Curve> edges() const;


    private:

        const bool _is_planar;

        bool check_if_planar() const;

        using base_type::values;


    };


#ifdef _MSC_VER
    // disable Visual studio stupid warning ("not all control paths return a
    // value"), when using the enum class naiveDG::side
#pragma warning(pop)
#elif defined(__GNUC__) || defined(__GNUG__)
    // disable g++ buggy warning ("not all control paths return a value") when
    // using the enum class naiveDG::side
#pragma GCC diagnostic pop
#endif


}


#endif
