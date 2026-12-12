#ifndef _NAIVEDG_REORDER_H_
#define _NAIVEDG_REORDER_H_
#pragma once


#include <iterator>
#include <limits>


//
// Defines utilities to reorder a container attending to a given
// vector of indices.
//


namespace naiveDG
{
    template <typename OrderIt, typename ValueIt>
    inline void reorder(OrderIt order_begin, OrderIt order_end, ValueIt v)
    {
        //
        // Reorders a container of values given an input order container.
        //
        // NOTE: unsafe function, does not check that its inputs are well formed.
        //
        // NOTE: copied from https://stackoverflow.com/questions/838384/reorder-vector-using-a-vector-of-indices,
        // BUT CHANGING TO POINTER SYNTAX INSTEAD OF BRACKET ACCESS TO AVOID POSSIBLE CONFUSIONS/BUGS (for example,
        // passing an std::vector instead of an iterator through ValueIt!! With bracket access, the call would compile
        // perfectly, but the function would only copy the container and reorder the local copy!!).
        //

        using std::swap;
        using index_t = typename std::iterator_traits<OrderIt>::value_type;
        using diff_t = typename std::iterator_traits<OrderIt>::difference_type;

        diff_t remaining = order_end - 1 - order_begin;
        for (index_t s = index_t{ 0 }, d; remaining > 0; ++s) {
            for (d = *(order_begin + s); d > s; d = *(order_begin + d))
                ;
            if (d == s) {
                --remaining;
                auto temp = *(v + s);
                while (d = *(order_begin + d), d != s) {
                    swap(temp, *(v + d));
                    --remaining;
                }
                *(v + s) = temp;
            }
        }

    }

    template <typename OrderIt, typename ValueIt>
    inline void reorder_destructive(OrderIt order_begin, OrderIt order_end, ValueIt v)
    {
        //
        // Reorders a container of values given an input order container.
        // Destroys the order container, filling it with invalid indices (this
        // makes the implementation a bit faster than the "reorder" function).
        //
        // NOTE: unsafe function, does not check that its inputs are well formed.
        //
        // NOTE: copied from https://stackoverflow.com/questions/838384/reorder-vector-using-a-vector-of-indices,
        // BUT CHANGING TO POINTER SYNTAX INSTEAD OF BRACKET ACCESS TO AVOID POSSIBLE CONFUSIONS/BUGS (for example,
        // passing an std::vector instead of an iterator through ValueIt!! With bracket access, the call would compile
        // perfectly, but the function would only copy the container and reorder the local copy!!).
        //

        using std::swap;
        using index_t = typename std::iterator_traits<OrderIt>::value_type;
        using diff_t = typename std::iterator_traits<OrderIt>::difference_type;

        static constexpr auto invalid_index = std::numeric_limits<index_t>::max();

        diff_t remaining = order_end - 1 - order_begin;
        for (auto s = index_t{ 0 }; remaining > 0; ++s) {
            index_t d = *(order_begin + s);
            if (d == invalid_index) continue;
            --remaining;
            auto temp = *(v + s);
            for (index_t d2; d != s; d = d2) {
                swap(temp, *(v + d));
                swap(*(order_begin + d), d2 = invalid_index);
                --remaining;
            }
            *(v + s) = temp;
        }

    }


}


#endif