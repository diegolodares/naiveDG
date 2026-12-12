#ifndef _NAIVEDG_CALLING_HELPERS_H_
#define _NAIVEDG_CALLING_HELPERS_H_
#pragma once


#include <type_traits>
#include <memory>


//
// Defines helpers to call member functions of a class instance. Imagine you have an v1 = std::vector<Object> and an
// v2 = std::vector<Object *>, and Object is a class with a member function dothing(args...) that you want to call on
// each element of v1 and v2. So you would do:
//
//    for (auto &&vi : v1) { vi.dothing(args...); }
//  for (auto &&vi : v2) { vi->dothing(args...); }
//
// namely, 2 loops that have different syntax (one uses ".", the other "->"). With the "call" template helpers defined
// in this header, one can write them as:
//
//  using Handle1 = Object;
//  using Handle2 = Object *;
//  const auto membfun_lambda = [](Object &obj, Args... args) { return obj.dothing(args...); };
//
//  for (auto &&vi : v1) { call<Handle1>(membfun_lambda, vi, args...); }
//  for (auto &&vi : v2) { call<Handle2>(membfun_lambda, vi, args...); }
//
// which have the same syntax, thus providing flexibility for template containers that can contain either pointers
// or instances.
//


namespace naiveDG
{
    // when Handle == Object, to call non-const member functions of an Object instance
    template<typename Handle, class Object, typename Fun, typename... Args,
#ifndef _MSC_VER
             typename std::enable_if_t<std::is_same<Handle, Object>::value>* = nullptr>
    inline auto call(Fun membfun_lambda, Object &a, Args&&... args) -> typename std::invoke_result<Fun, Object&, Args&&...>::type
#else
             typename = std::enable_if_t<std::is_same<Handle, Object>::value >>
    inline auto call(Fun membfun_lambda, Object &a, Args&&... args) -> typename std::result_of<Fun(Object&, Args&&...)>::type
#endif
    {
        return membfun_lambda(a, args...);
    }

    // when Handle == Object, to call const member functions of an Object instance
    template<typename Handle, class Object, typename Fun, typename... Args,
#ifndef _MSC_VER
             typename std::enable_if_t<std::is_same<Handle, Object>::value>* = nullptr>
    inline auto call(Fun membfun_lambda, const Object &a, Args&&... args) -> typename std::invoke_result<Fun, const Object&, Args&&...>::type
#else
             typename = std::enable_if_t<std::is_same<Handle, Object>::value >>
    inline auto call(Fun membfun_lambda, const Object &a, Args&&... args)-> typename std::result_of<Fun(const Object&, Args&&...)>::type
#endif
    {
        return membfun_lambda(a, args...);
    }

    // when Handle == std::unique_ptr<Object>, to call non-const member functions of an Object instance
    template<typename Handle, class Object, typename Fun, typename... Args,
#ifndef _MSC_VER
             typename std::enable_if_t<std::is_same<Handle, std::unique_ptr<Object>>::value>* = nullptr>
    inline auto call(Fun membfun_lambda, std::unique_ptr<Object> &b, Args&&... args) -> typename std::invoke_result<Fun, Object&, Args&&...>::type
#else
             typename = std::enable_if_t<std::is_same<Handle, std::unique_ptr<Object>>::value >>
    inline auto call(Fun membfun_lambda, std::unique_ptr<Object> &b, Args&&... args) -> typename std::result_of<Fun(Object&, Args&&...)>::type
#endif
    {
        return membfun_lambda(*b, args...);
    }

    // when Handle == std::unique_ptr<Object> (or std::unique_ptr<const Object>), to call const member functions of an Object instance
    template<typename Handle, class Object, typename Fun, typename... Args,
#ifndef _MSC_VER
             typename std::enable_if_t<std::is_same<Handle, std::unique_ptr<Object>>::value || std::is_same<Handle, std::unique_ptr<const Object>>::value>* = nullptr>
    inline auto call(Fun membfun_lambda, const Handle &b, Args&&... args) -> typename std::invoke_result<Fun, const Object&, Args&&...>::type
#else
             typename = std::enable_if_t<std::is_same<Handle, std::unique_ptr<Object>>::value || std::is_same<Handle, std::unique_ptr<const Object>>::value>>
    inline auto call(Fun membfun_lambda, const Handle &b, Args&&... args) -> typename std::result_of<Fun(const Object&, Args&&...)>::type
#endif
    {
        return membfun_lambda(*b, args...);
    }

    // when Handle == Object *, to call non-const member functions of an Object instance
    template<typename Handle, class Object, typename Fun, typename... Args,
#ifndef _MSC_VER
             typename std::enable_if_t<std::is_same<std::remove_pointer_t<Handle>, Object>::value>* = nullptr>
    inline auto call(Fun membfun_lambda, Object *p, Args&&... args) -> typename std::invoke_result<Fun, Object&, Args&&...>::type
#else
             typename = std::enable_if_t<std::is_same<std::remove_pointer_t<Handle>, Object>::value >>
    inline auto call(Fun membfun_lambda, Object *p, Args&&... args) -> typename std::result_of<Fun(Object&, Args&&...)>::type
#endif
    {
        return membfun_lambda(*p, args...);
    }

    // when Handle == Object * (const Object *), to call const member functions of an Object instance
    template<typename Handle, class Object, typename Fun, typename... Args,
#ifndef _MSC_VER
             typename std::enable_if_t<std::is_same<std::remove_const_t<std::remove_pointer_t<Handle>>, Object>::value>* = nullptr>
    inline auto call(Fun membfun_lambda, const Object *p, Args&&... args) -> typename std::invoke_result<Fun, const Object&, Args&&...>::type
#else
             typename = std::enable_if_t<std::is_same<std::remove_const_t<std::remove_pointer_t<Handle>>, Object>::value >>
    inline auto call(Fun membfun_lambda, const Object *p, Args&&... args) -> typename std::result_of<Fun(const Object&, Args&&...)>::type
#endif
    {
        return membfun_lambda(*p, args...);
    }

}


#endif
