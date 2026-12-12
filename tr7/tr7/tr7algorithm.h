#ifndef _TR7_TR7ALGORITHM_H_
#define _TR7_TR7ALGORITHM_H_
#pragma once


#include <algorithm>
#include <iterator>
#include <functional>
#include <numeric>
#include <array>
#include <vector>


//
// Defines some useful STL-style algorithms to work with containers.
//


#ifdef _MSC_VER
// Visual Studio 2015 does not have a complete support of constexpr (for example, when using <cmath> functions)
#define constexpr_ inline
#else
#define constexpr_ constexpr
#endif


namespace tr7
{
    template<class InputIt, class T>
    constexpr InputIt find_nth(InputIt first, InputIt last, std::size_t n, const T &val)
    {
        //
        // Finds the n-th element that is equal to "val" in a container.
        //
        using reference = typename std::iterator_traits<InputIt>::reference;
        return std::find_if(first, last, [&n, &val](reference x) -> bool { return (x == val) && !(n--); });
    }

    template<class InputIt, class UnaryPredicate>
    constexpr InputIt find_nth_if(InputIt first, InputIt last, std::size_t n, UnaryPredicate p)
    {
        //
        // Finds the n-th element for whom UnaryPredicate returns true in a container.
        //
        using reference = typename std::iterator_traits<InputIt>::reference;
        return std::find_if(first, last, [&n, &p](reference x) -> bool { return p(x) && !(n--); });
    }


    template<class ForwardIt, class T, class Compare = std::less<>>
    constexpr ForwardIt binary_find(ForwardIt first, ForwardIt last, const T& value, Compare comp = {})
    {
        //
        // Classic binary search for a SORTED container, returning a value only if it is present
        // (see std::lower_bound at cppreference.com).
        //
        // NOTE: BOTH type T and the type after ForwardIt is dereferenced
        // must be implicitly convertible to BOTH Type1 and Type2, used in Compare.
        // This is stricter than lower_bound requirement (see above).
        //
        first = std::lower_bound(first, last, value, comp);
        return first != last && !comp(value, *first) ? first : last;
    }


    template<typename InputIt, typename OutputIt, typename T>
    constexpr_ OutputIt exclusive_scan(InputIt first, InputIt last, OutputIt d_first, T init)
    {
        //
        // Exclusive-scan algorithm, see std::exclusive_scan.
        //
        // TODO: change to std::exclusive_scan (not implemented in gcc-8,
        // this is a copy from github/gcc-mirror).
        //
        while (first != last) {
            auto v = init;
            init += *first;
            ++first;
            *d_first++ = std::move(v);
        }
        return d_first;

    }


    namespace tr7details
    {
        template<class It, class IndicesContainer, class Compare = std::less<>>
        inline void sort_indices(It first, IndicesContainer &idx, Compare comp = {})
        {
            //
            // Provides the index order that would result from
            // sorting the input container (by default, in ascending
            // order). The input container must admit indexed access.
            //
            // NOTE: taken from https://stackoverflow.com/questions/1577475/c-sorting-and-keeping-track-of-indexes
            //

            // initialize original index locations
            std::iota(idx.begin(), idx.end(), 0);

            // sort indices based on comparing values in v
            // using std::stable_sort instead of std::sort
            // to avoid unnecessary index re-orderings
            // when v contains elements of equal values
            std::stable_sort(idx.begin(), idx.end(),
                [first, comp](std::size_t i, std::size_t j) { return comp(*std::next(first, i), *std::next(first, j)); });
        }

    }

    template<class It, class Compare = std::less<>>
    inline std::vector<std::size_t> sort_indices(It first, It last, Compare comp = {})
    {
        //
        // Provides the index order that would result from
        // sorting the input container (by default, in ascending
        // order).
        //
        std::vector<std::size_t> idx(std::distance(first, last));
        tr7details::sort_indices(first, idx, comp);
        return idx;
    }

    template<typename Container, class Compare = std::less<>>
    inline std::vector<std::size_t> sort_indices(const Container &v, Compare comp = {})
    {
        //
        // Provides the index order that would result from
        // sorting the input container (by default, in ascending
        // order).
        //
        return sort_indices(v.cbegin(), v.cend(), comp);
    }

    template<typename T, std::size_t N, class Compare = std::less<>>
    inline std::array<std::size_t, N> sort_indices(const std::array<T, N> &v, Compare comp = {})
    {
        //
        // Provides the index order that would result from
        // sorting the input std::array (by default, in ascending
        // order).
        //
        std::array<std::size_t, N> idx{};
        tr7details::sort_indices(v.cbegin(), idx, comp);
        return idx;
    }


}


// macro cleanup
#undef constexpr_


#endif