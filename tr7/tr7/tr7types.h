#ifndef _TR7_TR7TYPES_H_
#define _TR7_TR7TYPES_H_
#pragma once


#include <type_traits>
#include <iterator>
#include <complex>


//
// Defines some useful types and type_traits (for SFINAE).
//


namespace tr7
{
    //
    // Useful struct representing the identity operation (TODO: in complete C++20, change to std::identity).
    //
    template<typename T>
    struct identity
    {
        constexpr T& operator()(T &x) const { return x; }
        constexpr const T& operator()(const T &x) const { return x; }
    };
    template<typename T> struct identity<const T> : identity<T> {}; // partial specialization, avoids confusing compilation errors

    //
    // boolean scalar that "tr7::mask" makes use of. CANNOT BE the default type "bool" 
    // since std::vector<bool> (the inner container that Marray hides) 
    // is a template specialization that won't provide pointers to its elements,
    // so " Marray<bool, 1> a(10); a(1) = true; " won't work
    //
    using logical = unsigned short int;

    //
    // std::true_type if T is floating point or complex
    //
    template<typename T>
    struct is_floating_point_or_complex : std::is_floating_point<T> {};
    template<typename T>
    struct is_floating_point_or_complex<std::complex<T>> : std::is_floating_point<T> {};

    //
    // std::true_type if T is an iterator
    //
    template<typename T, typename = void>
    struct is_iterator : std::false_type {};
    template<typename T>
    struct is_iterator<T, std::void_t<typename std::iterator_traits<T>::iterator_category>> : std::true_type {};

    //
    // std::true_type if U == T, or U == iterator<T> (and viceversa), or iterator<U> == iterator<T>
    //
    template<typename T, typename U, typename = void>
    struct is_same_or_iterator : std::false_type {};
    template<typename T, typename U>
    struct is_same_or_iterator<T, U, std::void_t<std::enable_if_t<!tr7::is_iterator<T>::value && std::is_same<T, U>::value>>> : std::true_type { typedef T type; };
    template<typename T, typename U>
    struct is_same_or_iterator<T, U, std::void_t<std::enable_if_t<std::is_same<T, typename std::iterator_traits<U>::value_type>::value>>> : std::true_type { typedef T type; };
    template<typename T, typename U>
    struct is_same_or_iterator<T, U, std::void_t<std::enable_if_t<std::is_same<typename std::iterator_traits<T>::value_type, U>::value>>> : std::true_type { typedef U type; };
    template<typename T, typename U>
    struct is_same_or_iterator<T, U, std::void_t<std::enable_if_t<std::is_same<typename std::iterator_traits<T>::value_type, typename std::iterator_traits<U>::value_type>::value>>> : std::true_type { typedef typename std::iterator_traits<T>::value_type type; };

    //
    // std::true_type if all typename arguments are of the same type
    //
    template <class First, class... Rest>
    struct are_same : std::conjunction<std::is_same<First, Rest>...> {};

    //
    // std::true_type if tested typename has a defined operator[] (with an integral argument)
    //
    template<typename T, typename = void>
    struct has_bracket_op : std::false_type {};
    template<typename T>
    struct has_bracket_op<T, std::void_t<decltype(std::declval<T>()[0])>> : std::true_type {};

    //
    // std::true_type if tested typename has member function .push_back(arg), with arg passed by value or const-ref
    //
    template <typename T, typename = void>
    struct has_push_back : std::false_type {};
    template <typename T>
    struct has_push_back<T, std::void_t<decltype(std::declval<T>().push_back(std::declval<typename T::value_type>()))>> : std::true_type {};

    //
    // std::true_type if tested typename has member function .shrink_to_fit()
    //
    template <typename T, typename = void>
    struct has_shrink_to_fit : std::false_type {};
    template <typename T>
    struct has_shrink_to_fit<T, std::void_t<decltype(std::declval<T>().shrink_to_fit())>> : std::true_type {};

    //
    // std::true_type if tested typename has member function .resize(newsize), with newsize being of type std::size_t
    //
    template<class T, typename = void>
    struct has_resize : std::false_type {};

    template<class T>
    struct has_resize<T, 
                      std::void_t<decltype(std::declval<T>().resize(std::declval<typename T::size_type>()))>> : std::true_type {};

    //
    // std::true_type if tested typename has member function .reserve(newsize), with newsize being of type std::size_t
    //
    template<class T, typename = void>
    struct has_reserve : std::false_type {};

    template<class T>
    struct has_reserve<T,
                       std::void_t<decltype(std::declval<T>().reserve(std::declval<typename T::size_type>()))>> : std::true_type {};


    //
    // std::true_type if tested typename has member function .clone()
    //
    template<typename T, typename = void>
    struct has_clone : std::false_type {};

    template<typename T>
    struct has_clone<T,
                     std::void_t<decltype(std::declval<T>().clone())>> : std::true_type {};


    //
    // std::true_type if tested typename is iterable (has begin, end, its iterators have operator++, operator* (dereference) and operator !=)
    //
    namespace
    {
        // To allow ADL with custom begin/end
        using std::begin;
        using std::end;

#if defined(__GNUC__) || defined(__GNUG__)
        // in g++, std::declval<T&>() gives an unused value warning, but we really need to compute these values!
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-value"
#endif

        template<typename T, typename = void>
        struct is_iterable_anon : std::false_type {};
        template<typename T>
        struct is_iterable_anon<T, std::void_t<decltype(
            begin(std::declval<T&>()) != end(std::declval<T&>()), // begin/end and operator !=
            void(), // handle evil operator ,: need to stuff void() to break overloading operator,
            ++std::declval<decltype(begin(std::declval<T&>()))&>(), // operator ++
            void(*begin(std::declval<T&>()))
            )>> : std::true_type {};

#if defined(__GNUC__) || defined(__GNUG__)
    #pragma GCC diagnostic pop
#endif

    }
    template<typename T, typename U = void>
    using is_iterable = is_iterable_anon<T, U>;

    //
    // std::true_type if tested typename is a template specialization of some template (valid if template only has type-parameters)
    //
    template<typename T, template<typename...> class>
    struct is_specialization : std::false_type {};
    template<template<typename...> class T, typename... Ts>
    struct is_specialization<T<Ts...>, T> : std::true_type {};

    //
    // std::true_type if tested typename is std_array of any type-size
    //
    template<typename A>
    struct is_std_array : std::false_type {};
    template<typename T, std::size_t N>
    struct is_std_array<std::array<T, N>> : std::true_type {};

    //
    // std::true_type if tested typename is a specialization of tr7::Marray<T, 1>
    //
    template<typename T, std::size_t Rank> class Marray;
    template<typename A>
    struct is_tr7_marray_rank1 : std::false_type {};
    template<typename T>
    struct is_tr7_marray_rank1<tr7::Marray<T, 1>> : std::true_type {};

    //
    // std::true_type if tested typename is a specialization of tr7::Marray<T, 2>
    //
    template<typename A>
    struct is_tr7_marray_rank2 : std::false_type {};
    template<typename T>
    struct is_tr7_marray_rank2<tr7::Marray<T, 2>> : std::true_type {};

    //
    // std::true_type if tested typename is a specialization of tr7::Marray<T, Rank>
    //
    template<typename A>
    struct is_tr7_marray : std::false_type {};
    template<typename T, std::size_t Rank>
    struct is_tr7_marray<tr7::Marray<T, Rank>> : std::true_type {};

    //
    // std::true_type if tested typename is a specialization of tr7::view
    //
    template<typename T> class view;
    template<typename A>
    struct is_tr7_view : std::false_type {};
    template<typename T>
    struct is_tr7_view<tr7::view<T>> : std::true_type {};

    //
    // std::true_type if tested typename is a specialization of tr7::surface_view
    //
    template<typename T> class surface_view;
    template<typename A>
    struct is_tr7_surface_view : std::false_type {};
    template<typename T>
    struct is_tr7_surface_view<tr7::surface_view<T>> : std::true_type {};

    //
    // tests if the type is one of cpp's fundamental character types
    // TODO: in c++20, a new type was added: char8_t
    //
    template<typename T>
    struct is_char_t : std::disjunction<
        std::is_same<T, char>,
        std::is_same<T, signed char>,
        std::is_same<T, unsigned char>,
        std::is_same<T, wchar_t>,
        std::is_same<T, char16_t>,
        std::is_same<T, char32_t>> {};

    //
    // gets first type of a template parameter pack
    //
    template<typename First, typename... Args>
    struct get_first_type
    {
        using type = First;
    };
    template<typename... Args>
    using get_first_type_t = typename get_first_type<Args...>::type;

    //
    // gets container::iterator if container is non-const, and container::const_iterator
    // otherwise
    //
    template<class Container>
    struct get_container_iterator { using type = typename Container::iterator; };
    
    template<class Container>
    struct get_container_iterator<const Container> { using type = typename Container::const_iterator; };

    template<class Container>
    struct get_container_reverse_iterator { using type = typename Container::reverse_iterator; };
    
    template<class Container>
    struct get_container_reverse_iterator<const Container> { using type = typename Container::const_reverse_iterator; };

    //
    // gets value_type if class has it, else, gets the class type
    //
    template<typename T, typename = void>
    struct get_value_type { using type = typename std::remove_cv_t<std::remove_reference_t<T>>; };

    template<typename T>
    struct get_value_type<T, std::void_t<typename std::enable_if_t<std::is_pointer<T>::value>>> : get_value_type<typename std::remove_pointer_t<T>> {};

    template<typename T>
    struct get_value_type<T, std::void_t<typename std::enable_if_t<std::is_reference<T>::value>>> : get_value_type<typename std::remove_reference_t<T>> {};

    template<class C>
    struct get_value_type<C, std::void_t<typename std::remove_cv_t<std::remove_reference_t<C>>::value_type>> : get_value_type<typename std::remove_cv_t<std::remove_reference_t<C>>::value_type> {};


    //
    // std::true_type if the tested class is derived from a given template
    //
    namespace tr7details
    {
        template <template <typename...> class Base, typename Derived>
        struct is_derived_from_template
        {
            using U = typename std::remove_cv<typename std::remove_reference<Derived>::type>::type;

            template <typename... Args>
            static auto test(Base<Args...>*) -> typename std::integral_constant<bool, !std::is_same<U, Base<Args...>>::value>;

            static std::false_type test(void*);

            using true_or_false_type = decltype(test(std::declval<U*>()));

        };
    }

    template <template <typename...> class Base, typename Derived>
    using is_derived_from_template = typename tr7details::is_derived_from_template<Base, Derived>::true_or_false_type;


    //
    // a tweak for the Intel compiler, which has the typical SFINAE compiler bug (std::enable_if<false, void> has no member named "type")
    //
#ifdef __INTEL_COMPILER
    template<typename T, typename = void>
    struct intel_sfinae_tweak
    {
        using type = T;
    };

    template<typename T>
    struct intel_sfinae_tweak<T, std::void_t<typename T::type>>
    {
        using type = typename T::type;
    };

#endif


}


#endif
