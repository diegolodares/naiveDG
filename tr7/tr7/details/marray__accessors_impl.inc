#pragma once


//
// Include file for the marray.h template. Implements the behaviour of marray accessors. 
// It acts as a template implementation file, should be included after the definition of the marray classes
//


namespace tr7
{
    //
    // tr7::mask
    //

    // mask constructor from Marray<logical, Rank>
    template<std::size_t Rank>
    inline mask::mask(const Marray<logical, Rank> &logical_indexes) :
        mask::accessor(static_cast<std::size_t>(std::accumulate(logical_indexes.cbegin(), logical_indexes.cend(), 0))),
        logical_list(logical_indexes.size())
    {
        auto llit{ logical_list.begin() };
        auto count{ 0 };
        for (auto l : logical_indexes) {
            *llit = static_cast<index_t>(l);
            ++llit;
            if (l) {
                _greatest = count;
            }
            ++count;
        }
    }

    // mask constructor from Marray__slice<logical, Rank, SomeContainer>
    template<std::size_t Rank, class SomeContainer>
    inline mask::mask(const tr7details::Marray__slice<logical, Rank, SomeContainer> &logical_indexes) : mask(Marray<logical, Rank>{ logical_indexes }) {}

    // mask constructor from parameter pack of tr7::logical
#ifndef _MSC_VER
    // in MSVC this constructor must be defined in-class, in g++, we need it outside
    template<typename... Args, typename std::enable_if_t<std::is_integral<std::common_type_t<Args...>>::value>*>
    mask::mask(Args... args) : mask(Marray<logical, 1>({ static_cast<logical>(args)... })) {}
#endif


    //
    // tr7::squad
    //

    // squad constructor from Marray<integral, 1>
    template<typename T, 
        typename std::enable_if_t<std::is_integral<T>::value && !std::is_same<T, logical>::value>*>
    inline squad::squad(const Marray<T, 1> &indexes) : squad::accessor(indexes.size()),
        steplist(indexes.size()),
        _greatest{ static_cast<index_t>(*std::max_element(indexes.cbegin(), indexes.cend())) },
        _smallest{ static_cast<index_t>(*std::min_element(indexes.cbegin(), indexes.cend())) }
    {
        std::adjacent_difference(indexes.cbegin(), indexes.cend(), steplist.begin());
    }

    // squad constructor from Marray__slice<T, 1>
    template<typename T, class SomeContainer, 
        typename std::enable_if_t<std::is_integral<T>::value && !std::is_same<T, logical>::value>*>
    inline squad::squad(const tr7details::Marray__slice<T, 1, SomeContainer> &indexes) : squad(Marray<T, 1>{ indexes }) {}

    // squad constructor from parameter pack of integrals
    template<typename First, typename... Args, 
        typename std::enable_if_t<tr7::are_same<First, Args...>::value && std::is_integral<First>::value>*>
    inline squad::squad(First f, Args... args) : squad(Marray<index_t, 1>{ static_cast<index_t>(f), static_cast<index_t>(args)... }) {}


}