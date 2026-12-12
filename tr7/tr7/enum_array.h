#ifndef TR7_ENUM_ARRAY_H
#define TR7_ENUM_ARRAY_H


#include <array>
#include <tuple>


//
// Defines the "enum_array" class, a wrapper around std::array
// whose elements can be accessed via an emntry of an enum class
// as if it were a numerical index.
//


namespace tr7
{
    template<typename EnumClass,
             typename T, std::size_t N>
    struct enum_array : std::array<T, N>
    {
        //
        // An std::array that can be accessed using
        // entries of an enum class as indices.
        //

        using base_type = std::array<T, N>;
        using enum_class_type = EnumClass;


        using base_type::operator[];

        constexpr const T& operator[] (const enum_class_type &e) const
        {
            return base_type::operator[](static_cast<std::size_t>(e));
        }

        constexpr T& operator[] (const enum_class_type &e)
        {
            return base_type::operator[](static_cast<std::size_t>(e));
        }

    };


}


//
// We now provide sècializations for the STL's
// "std::tuple_element" and "std::tuple_size",
// to make structured bindings work with
// "tr7::enum_array".
//

namespace std
{
    template<typename EnumClass,
             typename T, std::size_t N>
    struct tuple_size<tr7::enum_array<EnumClass, T, N> > : tuple_size<typename tr7::enum_array<EnumClass, T, N>::base_type> {};


    template<std::size_t I,
             typename EnumClass,
             typename T, std::size_t N>
    struct tuple_element<I, tr7::enum_array<EnumClass, T, N> >
    {
        using type = typename tuple_element<I, typename tr7::enum_array<EnumClass, T, N>::base_type>::type;
    };


}


#endif