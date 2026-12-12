#ifndef _NAIVEDG_CUVIEWS_H_
#define _NAIVEDG_CUVIEWS_H_
#pragma once


#include "env.h"


//
// Defines lightweight versions of tr7::view and tr7::surface_view,
// that are "cu": contiguous (they have unit step) and unsafe
// (since they do not store bounds info). They are intended to save
// memory in situations in which one would store many tr7::views that
// have the same size, and additionaly store that size since it is needed
// somewhere. Thought to be used only in simulation/critical parts of the
// code.
//


namespace naiveDG
{
    namespace details
    {
        // helper type_traits
        template<class Container>
        struct get_cuview_pointer { using type = typename Container::value_type *; };
        template<class Container>
        struct get_cuview_pointer<const Container> { using type = const typename Container::value_type *; };

    }


    template<class Origin>
    class cuview
    {
        //
        // Contiguous-unsafe-view. Only offers a ctor, operator[] and
        // reset member functions. Can only be constructed and reset
        // from a tr7::view (who is in charge of the bounds checking).
        // Only accepts a unit-positive step, and doesn't store bounds
        // info. At the end of the day, it is just an pointer to an
        // entry of a container. We use a pointer instead of an iterator
        // for const-ness reasons (a const_cast cannot convert a
        // const_iterator to an iterator, but it can convert a pointer-to-
        // const to a pointer-to-non-const).
        //

        template<class SomeOrigin>
        friend class cuview;


    public:

        using view_type = tr7::view<Origin>;
        using value_type = typename view_type::value_type;
        using pointer = typename details::get_cuview_pointer<Origin>::type;
        using reference = typename view_type::reference;
        using const_reference = typename view_type::const_reference;
        using index_type = typename view_type::index_type;


        cuview() = default;

        cuview(const view_type &v)
        {
            reset(v);
        }


        // non-const from const
        template<typename Or = Origin,
                 typename std::enable_if_t<!std::is_const<Or>::value &&
                                           std::is_same<Or, Origin>::value>* = nullptr>
        cuview(const cuview<const Or> &other) :
            _first{ const_cast<pointer>(other._first) }
        {}

        // const from non-const
        template<typename Or = Origin,
                 typename std::enable_if_t<std::is_const<Or>::value &&
                                           std::is_same<Or, Origin>::value>* = nullptr>
        cuview(const cuview<typename std::remove_const<Or>::type> &other) :
            _first{ other._first }
        {}


        void reset(const view_type &v) noexcept(false)
        {
            if (v.step() != 1) {
                std::runtime_error excp("naiveDG::cuview::resize: a cuview only accepts a unit positive step.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            _first = &(v.origin()->operator[](v.index()));

        }

        constexpr_ const_reference operator[](index_type pos) const
        {
            return *(_first + pos);
        }

        constexpr_ reference operator[](index_type pos)
        {
            return *(_first + pos);
        }


    private:

        pointer _first;

    };


    template<class Origin>
    class surface_cuview
    {
        //
        // Contiguous-unsafe-surface_view. Only offers a ctor, operator[] and
        // reset member functions. Can only be constructed and reset
        // from a tr7::surface_view (who is in charge of the bounds checking).
        // Only accepts a unit step (positive or negative), and doesn't store
        // bounds info. Here we could store an iterator instead of a pointer,
        // but we'll go with pointer to be consistent with class cuview.
        //

    public:

        using surface_view_type = tr7::surface_view<Origin>;
        using value_type = typename surface_view_type::value_type;
        using pointer = typename details::get_cuview_pointer<Origin>::type;
        using reference = typename surface_view_type::reference;
        using const_reference = typename surface_view_type::const_reference;
        using index_type = typename surface_view_type::index_type;


        surface_cuview() = default;

        surface_cuview(const surface_view_type &sv)
        {
            reset(sv);
        }

        void reset(const surface_view_type &sv) noexcept(false)
        {
            // behaves like a default copy assignment
            if (std::abs(sv.rowstep()) != 1 || std::abs(sv.colstep()) != 1) {
                std::runtime_error excp("naiveDG::surface_cuview::resize: a surface_cuview only accepts a unit step "
                                        "(which can be positive or negative).");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            _first = &(sv.origin()->operator[](sv.index()));
            _row_offset = sv.rowstep() * sv.minor_offset();
            _col_offset = sv.colstep() * sv.major_offset();

        }

        constexpr_ const_reference operator()(index_type pos_row, index_type pos_col) const
        {
            return *(_first + pos_row * _row_offset + pos_col * _col_offset);
        }

        constexpr_ reference operator()(index_type pos_row, index_type pos_col)
        {
            return *(_first + pos_row * _row_offset + pos_col * _col_offset);
        }


    private:

        pointer _first;
        index_type _row_offset;
        index_type _col_offset;

    };


    //
    // type_traits to test specializations
    //

    template<typename A>
    struct is_cuview : std::false_type {};
    template<typename T>
    struct is_cuview<cuview<T>> : std::true_type {};

    template<typename A>
    struct is_surface_cuview : std::false_type {};
    template<typename T>
    struct is_surface_cuview<surface_cuview<T>> : std::true_type {};


}


#endif