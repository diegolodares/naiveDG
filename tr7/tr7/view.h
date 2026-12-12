#ifndef _TR7_VIEW_H_
#define _TR7_VIEW_H_
#pragma once


#include "tr7/marray.h"


//
// View of a sequence container [tr7:Marray || std::vector || std::array || std::deque] through a tr7::range(first, last, step), 
// (WHERE last IS INCLUDED!!). Possible defines before including this header:
// 
// _TR7_VIEW_VECTORIAL_INTERFACE: if defined, "view" offers a complete interface that allows vectorial syntax.
//                                Else, "view" only provides access to one element at a time, through operator[].
//
//
// * NOTE: a "view" object ALWAYS MIRRORS the constness of the container it originates from. This is very important
//         to take into account: member functions that modify the contents of the container are defined as non-const 
//         even though they don't modify the "view" object's data members.
//
// * NOTE: by specification, "view" objects DO NOT DEFINE UNARY ARITHMETIC OPERATORS.
//
// * NOTE: "view" DOES NOT PROVIDE ITERATORS.
//


#ifdef _MSC_VER
// Visual Studio 2015 does not have a complete support of constexpr (for example, when using <cmath> functions)
#define constexpr_ inline
#else
#define constexpr_ constexpr
#endif


namespace tr7
{

    //
    // fwd decl
    //

    template<class Origin = Marray<double, 1>>
    class view;

    template<class Origin = Marray<double, 1>>
    using const_view = view<const Origin>;


    //
    // helper make functions
    //

    template<class Origin>
    auto make_view(Origin &v, const range &r)
    {
        return view<Origin>(v, r);
    }

    template<class Origin>
    auto make_const_view(const Origin &v, const range &r)
    {
        return view<const Origin>(v, r);
    }


    template<typename Or>
    auto make_view_unchecked(Or &v, const range &r);

    template<typename Or>
    auto make_const_view_unchecked(const Or &v, const range &r);


    //
    // necessary fwd declarations of some friend functions
    //

#ifdef _TR7_VIEW_VECTORIAL_INTERFACE
    template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
    auto operator+(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename std::remove_cv<SomeOrigin_lhs>::type;

    template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
    auto operator-(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename std::remove_cv<SomeOrigin_lhs>::type;

    template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
    auto operator*(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename std::remove_cv<SomeOrigin_lhs>::type;

    template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
    auto operator/(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false)-> typename std::remove_cv<SomeOrigin_lhs>::type;

    template<class SomeOrigin_lhs, class SomeOrigin_rhs>
    auto dot(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename SomeOrigin_lhs::value_type;


#endif


    template<class Origin>
    class view
    {

        // helper type traits
        template<class Container>
        struct get_view_reference { using type = typename std::add_lvalue_reference<typename Container::value_type>::type; };
        template<class Container>
        struct get_view_const_reference { using type = typename std::add_lvalue_reference<const typename Container::value_type>::type; };
        template<class Container>
        struct get_view_reference<const Container> { using type = typename get_view_const_reference<Container>::type; };


        template<class SomeOrigin>
        friend class view;


    public:

        // types
        using value_type = typename Origin::value_type;
        using reference = typename get_view_reference<Origin>::type;
        using const_reference = typename get_view_const_reference<Origin>::type;
        using container_type = typename std::remove_cv<Origin>::type;
        using index_type = typename tr7::range::index_t;
        using step_type = typename tr7::range::step_t;


    private:

        // data members
        Origin *_origin;
        index_type _obegin;
        index_type _length;
        step_type _step;
        
#ifdef _TR7_VIEW_VECTORIAL_INTERFACE
        index_type _greatest;
        index_type _smallest;
#endif


    public:

        view() = default;

        view(Origin &origin, const tr7::range &r) :
            _origin{ &origin }
        {
            range(r);
        }

        view(const view &other) = default;

        // non-const from const
        template<typename Or = Origin,
                 typename std::enable_if_t<!std::is_const<Or>::value &&
                                           std::is_same<Or, Origin>::value>* = nullptr>
        view(const view<const Or> &other) :
            _origin{ const_cast<Origin *>(other._origin) },
            _obegin{ other._obegin },
            _length{ other._length },
            _step{ other._step } {}

        // const from non-const
        template<typename Or = Origin,
                 typename std::enable_if_t<std::is_const<Or>::value &&
                                           std::is_same<Or, Origin>::value>* = nullptr>
        view(const view<typename std::remove_const<Or>::type> &other) :
            _origin { other._origin },
            _obegin{ other._obegin },
            _length{ other._length },
            _step{ other._step } {}


        void reset(view other)
        {
            // behaves like a default copy assignment
            std::swap(_origin, other._origin);
            std::swap(_obegin, other._obegin);
            std::swap(_length, other._length);
            std::swap(_step, other._step);
        }


        constexpr const index_type& size() const { return _length; }
        constexpr const index_type& length() const { return _length; }
        constexpr const index_type& index() const { return _obegin; }
        constexpr const step_type& step() const { return _step; }
        constexpr Origin* origin() const { return _origin; }
        constexpr tr7::range range() const { return tr7::range(_obegin, _obegin + _length - 1, _step); }


        // element-wise access
        constexpr_ const_reference operator[](index_type pos) const
        {
            return _origin->operator[](pos * _step + _obegin);
        }

        constexpr_ reference operator[](index_type pos)
        { 
            return _origin->operator[](pos * _step + _obegin);
        }

        const_reference at(index_type pos) const noexcept(false)
        {
            const bool access_ok = (pos < _length); // && ((pos * _step + _obegin) < _origin->size());
            if (access_ok) {
                return this->operator[](pos);
            }
            else {
                std::runtime_error excp("tr7::view::at: out of bounds.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }
        reference at(index_type pos)
        { 
            return const_cast<reference>(static_cast<const view *>(this)->at(pos)); 
        }

        const_reference front() const noexcept(false)
        {
            if (_length > 0) {
                return _origin->operator[](_obegin);
            }
            else {
                std::runtime_error excp("tr7::view::front: out of bounds, view size is zero.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
        }
        reference front()
        {
            return const_cast<reference>(static_cast<const view *>(this)->front());
        }

        const_reference back() const noexcept(false)
        {
            if (_length > 0) {
                return this->operator[](_length - 1);
            }
            else {
                std::runtime_error excp("tr7::view::back: out of bounds, view size is zero.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
        }
        reference back()
        {
            return const_cast<reference>(static_cast<const view *>(this)->back());
        }


        template<typename Or>
        friend auto make_view_unchecked(Or &v, const tr7::range &r);

        template<typename Or>
        friend auto make_const_view_unchecked(const Or &v, const tr7::range &r);


        // io
#define _TR7_VIEW_SEPARATOR ' '
        friend std::ostream &operator<<(std::ostream &os, const view &rhs) 
        {
            if (rhs._length > 0) {
                for (auto i = 0u; i < rhs._length; ++i) {
                    os << rhs[i] << _TR7_VIEW_SEPARATOR;
                }
            }
            else {
                os << "(empty tr7::view)";
            }
            return os;
        }


#ifndef _TR7_VIEW_VECTORIAL_INTERFACE
        view& operator=(const view &rhs) = delete;
#endif

#ifdef _TR7_VIEW_VECTORIAL_INTERFACE
        template<class SomeOrigin>
        view& operator=(const view<SomeOrigin> &rhs) noexcept(false)
        {
            const bool dims_ok{ _length == rhs._length };
            if (dims_ok) {

                if (!intersect(rhs, *this)) {
                    auto i = _obegin;
                    auto j = rhs._obegin;
                    for (auto count = 0u; count < _length; ++count, i += _step, j += rhs._step) {
                        (*_origin)[i] = (*rhs._origin)[j];
                    }
                    return *this;
                }
                else {
                    // if ranges intersect, we need to make a temporary
                    static_assert(!std::is_pointer<Origin>::value,
                        "possible memory leak, please check."); // the temporary would not get deleted if origin is something like double a[10], for example...

                    auto temp{ rhs.to_container() };
                    return *this = temp;

                }

            }
            else {
                std::runtime_error excp("tr7::view::operator=: in an assignment A(:) = B, the number of elements in A and B must be the same.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }
        view& operator=(const view &rhs) 
        {
            return this->operator=<Origin>(rhs);
        }

        template<typename SomeOrigin>
        view& operator=(const SomeOrigin &rhs) noexcept(false)
        {
            const bool dims_ok{ _length == rhs.size() };
            if (dims_ok) {
                auto i = _obegin;
                for (auto r : rhs) {
                    (*_origin)[i] = r;
                    i += _step;
                }
                return *this;

            }
            else {
                std::runtime_error excp("tr7::view::operator=: in an assignment A(:) = B, the number of elements in A and B must be the same.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }

        view& operator=(value_type rhs)
        {
            auto i = _obegin;
            for (auto count = 0u; count < _length; ++count, i += _step) {
                (*_origin)[i] = rhs;
            }
            return *this;
        }

        template<typename Orig = Origin, 
            typename std::enable_if_t<!tr7::is_std_array<Orig>::value>* = nullptr>
        container_type to_container() const
        {
            // clearer than "operator Origin() const", in my opinion...
            // cannot be implemented like this if Origin is a std::array
            container_type ret(_length);
            auto i = _obegin;
            for (auto &&r : ret) {
                r = (*_origin)[i];
                i += _step;
            }
            return ret;
        }


        //
        // in-class friends
        //

#define __VIEW_CHECK_HEADER const bool dims_ok{ lhs.size() == rhs.size() }; \
                            if (dims_ok) {

#define __VIEW_CHECK_FOOTER(_FUNNAME) } \
                                      else { \
                                          std::runtime_error excp("tr7::" _FUNNAME ": in an assignment A(:) = B, the number of elements in A and B must be the same."); \
                                          std::cerr << excp.what() << std::endl; \
                                          throw excp; \
                                      } 

        // element-wise arithmetic operators: by specification, view DOES NOT IMPLEMENT UNARY OPERATORS
#define __BIN_OPERATOR_VIEW_VIEW(_OP) typename std::remove_cv<SomeOrigin_lhs>::type ret(lhs._length); \
                                      auto i = lhs._obegin; \
                                      auto j = rhs._obegin; \
                                      for (auto &&r : ret) { \
                                          r = (*lhs._origin)[i] _OP (*rhs._origin)[j]; \
                                          i += lhs._step; j += rhs._step; \
                                      } return ret;

        template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
        friend auto operator+(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename std::remove_cv<SomeOrigin_lhs>::type;

        template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
        friend auto operator-(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename std::remove_cv<SomeOrigin_lhs>::type;

        template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
        friend auto operator*(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename std::remove_cv<SomeOrigin_lhs>::type;

        template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
        friend auto operator/(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename std::remove_cv<SomeOrigin_lhs>::type;

        friend container_type operator-(const view &rhs)
        {
            container_type ret(rhs._length);
            auto i = rhs._obegin;
            for (auto &&r : ret) {
                r = -(*rhs._origin)[i];
                i += rhs._step;
            }
            return ret;
        }
    

        // arithmetic operations with scalars
#define __BIN_OPERATOR_VIEW_SCALAR(_VIEW, _SCALAR, _OP) container_type ret(_VIEW._length); \
                                                        auto i = _VIEW._obegin; \
                                                        for (auto &&r : ret) { \
                                                            r = (*_VIEW._origin)[i] _OP _SCALAR; \
                                                            i += _VIEW._step; \
                                                        } return ret;

#define __BIN_OPERATOR_VIEW_SCALAR_ALT(_VIEW, _SCALAR, _OP) container_type ret(_VIEW._length); \
                                                            auto i = _VIEW._obegin; \
                                                            for (auto &&r : ret) { \
                                                                r = _SCALAR _OP (*_VIEW._origin)[i]; \
                                                                i += _VIEW._step; \
                                                            } return ret;

        friend container_type operator+(const view &lhs, value_type rhs)
        {
            __BIN_OPERATOR_VIEW_SCALAR(lhs, rhs, +)
        }
        friend container_type operator+(value_type lhs, const view &rhs)
        {
            __BIN_OPERATOR_VIEW_SCALAR(rhs, lhs, +)
        }
        friend container_type operator-(const view &lhs, value_type rhs)
        {
            __BIN_OPERATOR_VIEW_SCALAR(lhs, rhs, -)
        }
        friend container_type operator-(value_type lhs, const view &rhs)
        {
            __BIN_OPERATOR_VIEW_SCALAR_ALT(rhs, lhs, -)
        }
        friend container_type operator*(const view &lhs, value_type rhs)
        {
            __BIN_OPERATOR_VIEW_SCALAR(lhs, rhs, *)
        }
        friend container_type operator*(value_type lhs, const view &rhs)
        {
            __BIN_OPERATOR_VIEW_SCALAR(rhs, lhs, *)
        }
        friend container_type operator/(const view &lhs, value_type rhs)
        {
            __BIN_OPERATOR_VIEW_SCALAR(lhs, rhs, /)
        }
        friend container_type operator/(value_type lhs, const view &rhs)
        {
            __BIN_OPERATOR_VIEW_SCALAR_ALT(rhs, lhs, / )
        }

        // arithmetic operations with container
#define __BIN_OPERATOR_VIEW_CONTAINER(_VIEW, _VECTOR, _OP) container_type ret(_VIEW._length); \
                                                           auto i = _VIEW._obegin; \
                                                           auto vit = _VECTOR.begin(); \
                                                           for (auto &&r : ret) { \
                                                              r = (*_VIEW._origin)[i] _OP (*vit); \
                                                              i += _VIEW._step; \
                                                              ++vit; \
                                                           } return ret;

#define __BIN_OPERATOR_VIEW_CONTAINER_ALT(_VIEW, _VECTOR, _OP) container_type ret(_VIEW._length); \
                                                               auto i = _VIEW._obegin; \
                                                               auto vit = _VECTOR.begin(); \
                                                               for (auto &&r : ret) { \
                                                                  r = (*vit) _OP (*_VIEW._origin)[i]; \
                                                                  i += _VIEW._step; \
                                                                  ++vit; \
                                                               } return ret;

        template<typename Container, 
            typename std::enable_if_t<!tr7::is_std_array<Origin>::value>* = nullptr>
        friend container_type operator+(const view &lhs, const Container &rhs) noexcept(false)
        {
            __VIEW_CHECK_HEADER
            __BIN_OPERATOR_VIEW_CONTAINER(lhs, rhs, +)
            __VIEW_CHECK_FOOTER("operator+")
        }

        template<typename Container,
            typename std::enable_if_t<!tr7::is_std_array<Origin>::value>* = nullptr>
        friend container_type operator+(const Container &lhs, const view &rhs) noexcept(false)
        {
            __VIEW_CHECK_HEADER
            __BIN_OPERATOR_VIEW_CONTAINER(rhs, lhs, +)
            __VIEW_CHECK_FOOTER("operator+")
        }

        template<typename Container,
            typename std::enable_if_t<!tr7::is_std_array<Origin>::value>* = nullptr>
        friend container_type operator-(const view &lhs, const Container &rhs) noexcept(false)
        {
            __VIEW_CHECK_HEADER
            __BIN_OPERATOR_VIEW_CONTAINER(lhs, rhs, -)
            __VIEW_CHECK_FOOTER("operator-")
        }

        template<typename Container,
            typename std::enable_if_t<!tr7::is_std_array<Origin>::value>* = nullptr>
        friend container_type operator-(const Container &lhs, const view &rhs) noexcept(false)
        {
            __VIEW_CHECK_HEADER
            __BIN_OPERATOR_VIEW_CONTAINER_ALT(rhs, lhs, -)
            __VIEW_CHECK_FOOTER("operator-")
        }

        template<typename Container,
            typename std::enable_if_t<!tr7::is_std_array<Origin>::value>* = nullptr>
        friend container_type operator*(const view &lhs, const Container &rhs) noexcept(false)
        {
            __VIEW_CHECK_HEADER
            __BIN_OPERATOR_VIEW_CONTAINER(lhs, rhs, *)
            __VIEW_CHECK_FOOTER("operator*")
        }

        template<typename Container,
            typename std::enable_if_t<!tr7::is_std_array<Origin>::value>* = nullptr>
        friend container_type operator*(const Container &lhs, const view &rhs) noexcept(false)
        {
            __VIEW_CHECK_HEADER
            __BIN_OPERATOR_VIEW_CONTAINER(rhs, lhs, *)
            __VIEW_CHECK_FOOTER("operator*")
        }

        template<typename Container,
            typename std::enable_if_t<!tr7::is_std_array<Origin>::value>* = nullptr>
        friend container_type operator/(const view &lhs, const Container &rhs) noexcept(false)
        {
            __VIEW_CHECK_HEADER
            __BIN_OPERATOR_VIEW_CONTAINER(lhs, rhs, /)
            __VIEW_CHECK_FOOTER("operator/")
        }

        template<typename Container,
            typename std::enable_if_t<!tr7::is_std_array<Origin>::value>* = nullptr>
        friend container_type operator/(const Container &lhs, const view &rhs) noexcept(false)
        {
            __VIEW_CHECK_HEADER
            __BIN_OPERATOR_VIEW_CONTAINER_ALT(rhs, lhs, /)
            __VIEW_CHECK_FOOTER("operator/")
        }
        
        // dot
        template<class SomeOrigin_lhs, class SomeOrigin_rhs>
        friend auto dot(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename SomeOrigin_lhs::value_type;

        friend value_type dot(const view &lhs, const container_type &rhs) noexcept(false)
        {
            __VIEW_CHECK_HEADER
            value_type ret{ 0. };
            auto i = lhs._obegin;
            for (auto rj : rhs) {
                ret += ((*lhs._origin)[i] * rj);
                i += lhs._step;
            }
            return ret;
            __VIEW_CHECK_FOOTER("dot")
        }

        friend value_type dot(const container_type &lhs, const view &rhs)
        {
            return dot(rhs, lhs);
        }


    private:

        template<class SomeOrigin_rhs, class SomeOrigin_lhs>
        static bool intersect(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs)
        {
            const bool come_from_different_origins = lhs._origin != rhs._origin;
            const bool range_intersection_impossible = (rhs._smallest > lhs._greatest) || (rhs._greatest < lhs._smallest);
            if (come_from_different_origins || range_intersection_impossible) {
                return false;
            }
            else {
                // full set intersect algorithm (see std::set_intersect)
                auto first1 = lhs._smallest;
                auto first2 = rhs._smallest;
                auto last1 = lhs._greatest;
                auto last2 = rhs._greatest;

                while (first1 != last1 && first2 != last2) {
                    if (first1 < first2) {
                        first1 += lhs._step;
                    }
                    else {
                        if (!(first2 < first1)) {
                            return true; // *intersect++ = first1; first1 += lhs._step; to keep calculating values of the intersect
                        }
                        first2 += rhs._step;
                    }
                }
                return false;

            }

        }

#endif

    private:

        view& range(const tr7::range &r) noexcept(false)
        {
            if (r.out_of_bounds(_origin->size())) {
                std::runtime_error excp("tr7::view::range: specified range is out of bounds.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            return range_unchecked(r);
            
        }

        inline view& range_unchecked(const tr7::range &r)
        {
            _obegin = r.first();
            _length = r.size();
            _step = r.step();

#ifdef _TR7_VIEW_VECTORIAL_INTERFACE
            _greatest = std::max(r.first(), r.last());
            _smallest = std::min(r.first(), r.last());
#endif
            return *this;
        }


    };


    template<typename Or>
    auto make_view_unchecked(Or &v, const range &r)
    {
        // the unchecked raw version, only for very performance-demanding calls
        view<Or> v_;
        v_._origin = &v;
        return v_.range_unchecked(r);

    }

    template<typename Or>
    auto make_const_view_unchecked(const Or &v, const range &r)
    {
        // the unchecked raw version, only for very performance-demanding calls
        view<const Or> v_;
        v_._origin = &v;
        return v_.range_unchecked(r);
    }



#ifdef _TR7_VIEW_VECTORIAL_INTERFACE
    template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
    auto operator+(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename std::remove_cv<SomeOrigin_lhs>::type
    {
        __VIEW_CHECK_HEADER
        __BIN_OPERATOR_VIEW_VIEW(+)
        __VIEW_CHECK_FOOTER("operator+")
    }

    template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
    auto operator-(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename std::remove_cv<SomeOrigin_lhs>::type
    {
        __VIEW_CHECK_HEADER
        __BIN_OPERATOR_VIEW_VIEW(-)
        __VIEW_CHECK_FOOTER("operator-")
    }

    template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
    auto operator*(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false)-> typename  std::remove_cv<SomeOrigin_lhs>::type
    {
        __VIEW_CHECK_HEADER
        __BIN_OPERATOR_VIEW_VIEW(*)
        __VIEW_CHECK_FOOTER("operator*")
    }

    template<typename SomeOrigin_lhs, typename SomeOrigin_rhs>
    auto operator/(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename std::remove_cv<SomeOrigin_lhs>::type
    {
        __VIEW_CHECK_HEADER
        __BIN_OPERATOR_VIEW_VIEW(/ )
        __VIEW_CHECK_FOOTER("operator/")
    }

    template<class SomeOrigin_lhs, class SomeOrigin_rhs>
    auto dot(const view<SomeOrigin_lhs> &lhs, const view<SomeOrigin_rhs> &rhs) noexcept(false) -> typename SomeOrigin_lhs::value_type
    {
        __VIEW_CHECK_HEADER
        typename SomeOrigin_lhs::value_type ret{ 0. };
        auto i = lhs._obegin;
        auto j = rhs._obegin;
        for (auto count = 0u; count < lhs._length; ++count, i += lhs._step, j += rhs._step) {
            ret += ((*lhs._origin)[i] * (*rhs._origin)[j]);
        }
        return ret;
        __VIEW_CHECK_FOOTER("dot")
    }


#endif


}


// macro cleanup
#undef constexpr_
#undef _TR7_VIEW_SEPARATOR
#ifdef _TR7_VIEW_VECTORIAL_INTERFACE
#undef __VIEW_CHECK_HEADER
#undef __VIEW_CHECK_FOOTER
#undef __BIN_OPERATOR_VIEW_VIEW
#undef __BIN_OPERATOR_VIEW_SCALAR
#undef __BIN_OPERATOR_VIEW_SCALAR_ALT
#undef __BIN_OPERATOR_VIEW_CONTAINER
#undef __BIN_OPERATOR_VIEW_CONTAINER_ALT
#endif


#endif
