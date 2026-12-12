#pragma once


//
// Include file for the marray.h template. Implements the behaviour of marray slices. 
// Should be included after the definition of the Marray__base class.
//


namespace tr7
{
    //
    // std::true_type if tested typename is a specialization of tr7::Marray__slice<T, Rank, SomeContainer>
    //
    template<typename A>
    struct is_tr7_marray__slice : std::false_type {};
    template<typename T, std::size_t Rank, class SomeContainer>
    struct is_tr7_marray__slice<tr7details::Marray__slice<T, Rank, SomeContainer>> : std::true_type {};


}


//
// forward declaration of friend functions (in-class friend operators that enable ADL)
//

namespace tr7
{

#define __FRIEND_TR7_ARITHMETIC_MARRAY_MARRAY_OPERATOR_FWD_DECL(_OPNAME) template<typename T, std::size_t Rank> \
                                                                         Marray<T, Rank> _OPNAME(Marray<T, Rank> lhs, const Marray<T, Rank> &rhs);

        __FRIEND_TR7_ARITHMETIC_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator+)
        __FRIEND_TR7_ARITHMETIC_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator-)
        __FRIEND_TR7_ARITHMETIC_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator*)
        __FRIEND_TR7_ARITHMETIC_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator/)
        template<typename T, std::size_t Rank> inline Marray<T, Rank> operator-(Marray<T, Rank> rhs);
        template<typename T> Marray<T, 1> operator*(const Marray<T, 2> &lhs, const Marray<T, 1> &rhs); // matrix-vector product

#define __FRIEND_TR7_ARITHMETIC_MARRAY_SCALAR_OPERATOR_FWD_DECL(_OPNAME) template<typename T, std::size_t Rank> \
                                                                         Marray<T, Rank> _OPNAME(Marray<T, Rank> lhs, T rhs); \
                                                                         template<typename T, std::size_t Rank> \
                                                                         Marray<T, Rank> _OPNAME(T lhs, Marray<T, Rank> rhs);

        __FRIEND_TR7_ARITHMETIC_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator+)
        __FRIEND_TR7_ARITHMETIC_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator-)
        __FRIEND_TR7_ARITHMETIC_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator*)
        __FRIEND_TR7_ARITHMETIC_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator/)

#define __FRIEND_TR7_LOGICAL_MARRAY_MARRAY_OPERATOR_FWD_DECL(_OPNAME) template<class Mlhs, class Mrhs, \
                                                                      typename std::enable_if_t< \
                                                                          ((is_tr7_marray<Mlhs>::value && is_tr7_marray__slice<Mrhs>::value) || \
                                                                          (is_tr7_marray__slice<Mlhs>::value && is_tr7_marray<Mrhs>::value) || \
                                                                          (is_tr7_marray<Mlhs>::value && is_tr7_marray<Mrhs>::value)) && \
                                                                          (Mlhs::rank == Mrhs::rank) && \
                                                                          (std::is_same<typename Mlhs::value_type, typename Mrhs::value_type>::value)>* = nullptr> \
                                                                     Marray<logical, Mlhs::rank> _OPNAME(const Mlhs &lhs, const Mrhs &rhs);

        __FRIEND_TR7_LOGICAL_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator==)
        __FRIEND_TR7_LOGICAL_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator!=)
        __FRIEND_TR7_LOGICAL_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator<=)
        __FRIEND_TR7_LOGICAL_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator>=)
        __FRIEND_TR7_LOGICAL_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator<)
        __FRIEND_TR7_LOGICAL_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator>)
        template<typename T, std::size_t Rank> Marray<logical, Rank> operator!(const Marray<T, Rank> &arg);

#if defined(__GNUC__) || defined(__GNUG__)
    // in g++, these two functions give a warning when compiling with flag "-Weffc++", since we redefine them as non-short-circuit operators.
    // Nevertheless, this redefinition is necessary for our purposes... the solution is to disable the flag locally
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Weffc++"
#endif

        __FRIEND_TR7_LOGICAL_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator&&)
        __FRIEND_TR7_LOGICAL_MARRAY_MARRAY_OPERATOR_FWD_DECL(operator||)

#if defined(__GNUC__) || defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

#define __FRIEND_TR7_LOGICAL_MARRAY_SCALAR_OPERATOR_FWD_DECL(_OPNAME) template<typename T, std::size_t Rank> \
                                                                      Marray<logical, Rank> _OPNAME(const Marray<T, Rank> &lhs, T rhs); \
                                                                      template<typename T, std::size_t Rank> \
                                                                      Marray<logical, Rank> _OPNAME(T lhs, const Marray<T, Rank> &rhs);

        __FRIEND_TR7_LOGICAL_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator==)
        __FRIEND_TR7_LOGICAL_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator!=)
        __FRIEND_TR7_LOGICAL_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator<=)
        __FRIEND_TR7_LOGICAL_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator>=)
        __FRIEND_TR7_LOGICAL_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator<)
        __FRIEND_TR7_LOGICAL_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator>)

#if defined(__GNUC__) || defined(__GNUG__)
        // in g++, these two functions give a warning when compiling with flag "-Weffc++", since we redefine them as non-short-circuit operators.
        // Nevertheless, this redefinition is necessary for our purposes... the solution is to disable the flag locally
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Weffc++"
#endif

        __FRIEND_TR7_LOGICAL_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator&&)
        __FRIEND_TR7_LOGICAL_MARRAY_SCALAR_OPERATOR_FWD_DECL(operator||)

#if defined(__GNUC__) || defined(__GNUG__)
#pragma GCC diagnostic pop
#endif


}


//
// Marray__slice implementation
//

namespace tr7
{

    namespace tr7details 
    {

        template<typename T, std::size_t Rank, class Container>
        class Marray__slice
        {

            static_assert(std::is_same<T, typename Container::value_type>::value, "Marray__slice:: static_assert failed.");


            template<typename U, std::size_t R, class C>
            friend class Marray__base;

            template<typename U, std::size_t R, class C>
            friend class Marray__slice;

            template<typename U, std::size_t R>
            friend class tr7::Marray;

            using iterator = typename tr7::get_container_iterator<Container>::type;
            using dims_type = typename Marray__base<T, Rank, Container>::dims_type;
                                    
            // data members
            const Container *const _origin;
            const iterator _obegin;
            const squad _osquad;
            const dims_type _dims;

            // constructors (private)
            Marray__slice() : _origin{ nullptr }, _obegin{}, _osquad{}, _dims{} {};
            template<class AccChild>
            Marray__slice(Container *origin, const accessor<AccChild> &oacc) : _origin{ origin },
                _obegin{ origin->begin() },
                _osquad(oacc.me()),
                _dims{ oacc._length } {}

            template<class AccChild, std::size_t R = Rank, 
                     typename std::enable_if_t<R == 2>* = nullptr>
            Marray__slice(Container *origin, const accessor<AccChild> &oacc_row, const accessor<AccChild> &oacc_col, std::size_t origin_n_rows, std::size_t origin_n_cols) : _origin{ origin },
                _obegin{ origin->begin() },
                _osquad(squad(oacc_row.me()), squad(oacc_col.me()), origin_n_rows, origin_n_cols),
                _dims{ oacc_row._length, oacc_col._length } {}

            template<class AccChild, std::size_t R = Rank,
                     typename std::enable_if_t<R == 1>* = nullptr>
            Marray__slice(Container *origin, const accessor<AccChild> &oacc_row, std::size_t j, std::size_t origin_n_rows, std::size_t origin_n_cols) : _origin{ origin },
                _obegin{ origin->begin() },
                _osquad(squad(oacc_row.me()), j, origin_n_rows, origin_n_cols),
                _dims{ oacc_row._length } {}

            template<class AccChild, std::size_t R = Rank,
                     typename std::enable_if_t<R == 1>* = nullptr>
            Marray__slice(Container *origin, std::size_t i, const accessor<AccChild> &oacc_col, std::size_t origin_n_rows, std::size_t origin_n_cols) : _origin{ origin },
                _obegin{ origin->begin() },
                _osquad(i, squad(oacc_col.me()), origin_n_rows, origin_n_cols),
                _dims{ oacc_col._length } {}
             
            // increment iterator (unchecked increment, only to be used by Marray__base friends)
            iterator next(iterator it, std::size_t count) const { return it += _osquad.steplist[count]; }

            // to avoid "auto a = v(range(0, 1));"
            Marray__slice(const Marray__slice&) = default;
            Marray__slice(Marray__slice&&) = default;


        public:

            using value_type = T;
            static constexpr const std::size_t rank = Rank;

            template<class SomeContainer>
            const Marray__slice& operator=(const Marray__slice<T, Rank, SomeContainer> &rhs) const noexcept(false)
            {
                const bool dims_ok{ _dims == rhs._dims };
                if (dims_ok) {

                    auto it{ _obegin };
                    auto itr{ rhs._obegin };
                    if ((_origin != rhs._origin) ||
                        !_osquad.intersection(rhs._osquad)) {

                        for (std::size_t count = 0; count != _osquad._length; ++count) {
                            itr = rhs.next(itr, count);
                            it = next(it, count);
                            *it = *itr;
                        }
                        return *this;

                    }
                    else {
                        // if ranges intersect, we need to make a temporary
                        static_assert(!std::is_pointer<Container>::value,
                            "tr7::tr7details::Marray__slice::operator=: possible memory leak, please check.");
                        std::size_t count{ 0 };
                        Container temp(rhs._osquad._length);
                        for (auto &&t : temp) {
                            itr = rhs.next(itr, count);
                            t = *itr;
                            ++count;
                        }
                        count = 0;
                        for (auto t : temp) {
                            it = next(it, count);
                            *it = t;
                            ++count;
                        }
                        return *this;

                    }

                }
                else {
                    std::runtime_error excp("tr7::tr7details::Marray__slice::operator=: in an assignment  A(:) = B, the number of elements in A and B must be the same.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
            }
            const Marray__slice& operator=(const Marray__slice &rhs)  const
            { 
                return this->operator=<Container>(rhs); 
            }
            
            template<class SomeContainer>
            const Marray__slice& operator=(const Marray__base<T, Rank, SomeContainer> &rhs) const noexcept(false)
            {
                const bool dims_ok{ _dims == rhs.dims() };
                if (dims_ok) {
                    auto it{ _obegin };
                    std::size_t count{ 0 };
                    for (auto r : rhs) {
                        it = next(it, count);
                        *it = r;
                        ++count;
                    }
                    return *this;
                }
                else {
                    std::runtime_error excp("tr7::tr7details::Marray__slice::operator=: in an assignment  A(:) = B, the number of elements in A and B must be the same.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
            }

            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 1>* = nullptr>
            const Marray__slice& operator=(std::initializer_list<T> rhs) const noexcept(false)
            {
                const bool dims_ok{ _osquad._length == rhs.size() };
                if (dims_ok) {
                    auto it{ _obegin };
                    std::size_t count{ 0 };
                    for (auto r : rhs) {
                        it = next(it, count);
                        *it = r;
                        ++count;
                    }
                    return *this;
                }
                else {
                    std::runtime_error excp("tr7::tr7details::Marray__slice::operator=: in an assignment  A(:) = B, the number of elements in A and B must be the same.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
            }

            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 2>* = nullptr>
            const Marray__slice& operator=(std::initializer_list<std::initializer_list<T>> rhs_rowlist) const noexcept(false)
            {
                const auto rhs_rows{ rhs_rowlist.size() };
                const bool rows_ok{ _dims[0] == rhs_rows };
                if (rows_ok) {

                    const std::size_t rhs_cols{ rhs_rowlist.begin()->size() };

                    std::size_t row{ 0 };
                    for (auto r : rhs_rowlist) {
                        auto it{ _obegin };
                        std::size_t count{ 0 };
                        for (std::size_t pos = 0; pos <= row; ++pos) {
                            it = next(it, count);
                            ++count;
                        }
                        const bool cols_ok{ r.size() == rhs_cols };
                        if (cols_ok) {
                            std::size_t col{ 0 };
                            for (auto c : r) {
                                *it = c;
                                if (col < static_cast<decltype(col)>(rhs_cols) - 1) {
                                    for (auto pos = 0; pos < static_cast<decltype(pos)>(rhs_rows); ++pos) {
                                        it = next(it, count);
                                        ++count;
                                    }
                                }
                                ++col;
                            }
                        }
                        else {
                            std::runtime_error excp("tr7::tr7details::Marray__slice::operator=: in an assignment  A(:) = B, the number of elements in A and B must be the same.");
                            std::cerr << excp.what() << std::endl;
                            throw excp;
                        }
                        ++row;
                    }
                    return *this;
                }
                else {
                    std::runtime_error excp("tr7::tr7details::Marray__slice::operator=: in an assignment  A(:) = B, the number of elements in A and B must be the same.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
            }

            const Marray__slice& operator=(T rhs) const
            {
                auto it{ _obegin };
                for (std::size_t count = 0; count != _osquad._length; ++count) {
                    it = next(it, count);
                    *it = rhs;
                }
                return *this;
            }

            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 1>* = nullptr>
            const Marray__slice& operator=(const tr7::Vector3d &rhs) const noexcept(false)
            {
                const bool dims_ok{ _dims[0] == 3 };
                if (dims_ok) {
                    auto it{ _obegin };
                    for (auto count = 0; count < 3; ++count) {
                        it = next(it, count);
                        *it = static_cast<T>(rhs[count]);
                    }
                    return *this;
                }
                else {
                    std::runtime_error excp("tr7::tr7details::Marray__slice::operator=: in an assignment  A(:) = B, the number of elements in A and B must be the same.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
            }
            
            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 2>* = nullptr>
            const Marray__slice& operator=(const tr7::Matrix3x3 &rhs) const noexcept(false)
            {
                const bool dims_ok{ (_dims.at(0) == 3) && (_dims[1] == 3) };
                if (dims_ok) {
                    auto it{ _obegin };
                    for (auto count = 0; count < 9; ++count) {
                        it = next(it, count);
                        *it = static_cast<T>(rhs[count]);
                    }
                    return *this;
                }
                else {
                    std::runtime_error excp("tr7::tr7details::Marray__slice::operator=: in an assignment  A(:) = B, the number of elements in A and B must be the same.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
            }

            auto to_vector() const
            {
                typename std::remove_const_t<Container> ret(_osquad._length);
                auto it{ _obegin };
                for (std::size_t count = 0; count != _osquad._length; ++count) {
                    it = next(it, count);
                    ret[count] = *it;
                }
                return ret;

            }
            constexpr dims_type dims() const { return _dims; }
            constexpr std::size_t dims(std::size_t pos) const { return _dims.at(pos); }
            constexpr std::size_t ndims() const { return rank; }
            constexpr std::size_t size() const { return _osquad._length; }
            

            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 2>* = nullptr>
            std::size_t rows() const { return _dims[0]; }

            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 2>* = nullptr>
            std::size_t cols() const { return _dims[1]; }

            template<typename Fun_t = typename std::function<T(T)>>
            const Marray__slice& arrayfun(Fun_t f) const
            {
                auto it{ _obegin };
                for (std::size_t count = 0; count != _osquad._length; ++count) {
                    it = next(it, count);
                    *it = f(*it);
                }
                return *this;
            }

            // transpose
            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 2 || R == 1>* = nullptr>
            Marray<T, 2> t() const { return Marray<T, R>{ *this }.t(); }

            // flips
            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 1>* = nullptr>
            Marray<T, 1> flip() const { return Marray<T, 1>{ *this }.flip(); }

            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 2>* = nullptr>
            Marray<T, 2> fliplr() const { return Marray<T, 2>{ *this }.fliplr(); }

            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 2>* = nullptr>
            Marray<T, 2> flipud() const { return Marray<T, 2>{ *this }.flipud(); }


            // math methods:
#define __SLICE_MATH_METHOD_RETURNS_SCALAR(_FUN) T _FUN() const { return Marray<T, Rank>{ *this }._FUN(); }
#define __SLICE_MATH_METHOD_RETURNS_MARRAY(_FUN) Marray<T, 1> _FUN() const { return Marray<T, Rank>{ *this }._FUN(); }
            
            __SLICE_MATH_METHOD_RETURNS_SCALAR(max)
            __SLICE_MATH_METHOD_RETURNS_SCALAR(min)
            __SLICE_MATH_METHOD_RETURNS_SCALAR(sum)
            __SLICE_MATH_METHOD_RETURNS_SCALAR(sumsqr)
            __SLICE_MATH_METHOD_RETURNS_SCALAR(sumabs)
            __SLICE_MATH_METHOD_RETURNS_SCALAR(prod)
            __SLICE_MATH_METHOD_RETURNS_SCALAR(mean)
            __SLICE_MATH_METHOD_RETURNS_SCALAR(var)
            __SLICE_MATH_METHOD_RETURNS_SCALAR(stdev)
            __SLICE_MATH_METHOD_RETURNS_MARRAY(cumsum)
            __SLICE_MATH_METHOD_RETURNS_MARRAY(cumprod)

                // unary operators
#define __UNARY_OP_FOR_SLICES(_OP) const Marray__slice & operator _OP(const Marray<T, Rank> &rhs)  const { return *this = (Marray<T, Rank>{ *this } _OP rhs); } \
                                   const Marray__slice & operator _OP(T rhs)  const { return *this = (Marray<T, Rank>{ *this } _OP rhs); } \
                                   template<class SomeContainer> \
                                   const Marray__slice & operator _OP(const Marray__slice<T, Rank, SomeContainer> &rhs)  const { return *this = (Marray<T, Rank>{ *this } _OP Marray<T, Rank>{ rhs }); }

            __UNARY_OP_FOR_SLICES(+=)
            __UNARY_OP_FOR_SLICES(-=)
            __UNARY_OP_FOR_SLICES(/=)
            __UNARY_OP_FOR_SLICES(*=)

           // <Marray__slice, Marray__slice> & <Marray, Marray__slice> & <Marray__slice, Marray> & <scalar, Marray__slice> & <Marray__slice, scalar> 
           // operators: defined as in-class friends to enable ADL lookup
#define __FRIEND_BINARY_SLICE_OP(_OP) template<class SomeContainer_rhs> \
                                      friend auto _OP(const Marray__slice &lhs, const Marray__slice<T, Rank, SomeContainer_rhs> &rhs) { return tr7::_OP<T, Rank>(Marray<T, Rank>{ lhs }, Marray<T, Rank>{ rhs }); } \
                                      friend auto _OP(const Marray<T, Rank> &lhs, const Marray__slice &rhs) { return tr7::_OP<T, Rank>(lhs, Marray<T, Rank>{ rhs }); } \
                                      friend auto _OP(const Marray__slice &lhs, const Marray<T, Rank> &rhs) { return tr7::_OP<T, Rank>(Marray<T, Rank>{ lhs }, rhs); } \
                                      friend auto _OP(T lhs, const Marray__slice &rhs) { return tr7::_OP<T, Rank>(lhs, Marray<T, Rank>{ rhs }); } \
                                      friend auto _OP(const Marray__slice &lhs, T rhs) { return tr7::_OP<T, Rank>(Marray<T, Rank>{ lhs }, rhs); }
                                                                                                                   
            __FRIEND_BINARY_SLICE_OP(operator+)
            __FRIEND_BINARY_SLICE_OP(operator-)
            __FRIEND_BINARY_SLICE_OP(operator*)
            __FRIEND_BINARY_SLICE_OP(operator/)

            // unary operator-(), also defined as in-class friend to enable ADL
            friend auto operator-(const Marray__slice &rhs)
            {
                return tr7::operator-<T, Rank>(Marray<T, Rank>{ rhs });
            }

#if (defined(_MSC_VER) && !defined(_DEBUG)) || (defined(__INTEL_COMPILER))
            // VS2015 has a bug in Release, some matrix-vector products have to be defined as members to enable ADL. We do the same
            // for the Intel compiler
            template<class SomeContainer_rhs, std::size_t R = Rank,
                     typename std::enable_if_t<R == 2>* = nullptr>
            friend auto operator*(const Marray__slice &lhs, const Marray__slice<T, 1, SomeContainer_rhs> &rhs)
            {
                return tr7::operator*<T>(Marray<T, 2>{ lhs }, Marray<T, 1>{ rhs });
            }

            template<class SomeContainer_rhs, std::size_t R = Rank,
                     typename std::enable_if_t<R == 2>* = nullptr>
            Marray<T, 1> operator*(const Marray<T, 1> &rhs) const
            {
                return tr7::operator*<T>(Marray<T, 2>{ *this }, rhs);
            }
            // to avoid the bug, we have (matrix * slice_rank_1) redefined as friend of Marray<T, 2>

#else
            template<class SomeContainer_rhs, std::size_t R = Rank, typename std::enable_if_t<R == 2>* = nullptr>
            friend auto operator*(const Marray__slice &lhs, const Marray__slice<T, 1, SomeContainer_rhs> &rhs)
            {
                return tr7::operator*<T>(Marray<T, 2>{ lhs }, Marray<T, 1>{ rhs });
            }

            template<class SomeContainer_rhs, std::size_t R = Rank, typename std::enable_if_t<R == 2>* = nullptr>
            friend auto operator*(const Marray__slice &lhs, const Marray<T, 1> &rhs)
            {
                return tr7::operator*<T>(Marray<T, 2>{ lhs }, rhs);
            }

            template<class SomeContainer_rhs, std::size_t R = Rank, typename std::enable_if_t<R == 1>* = nullptr>
            friend auto operator*(const Marray<T, 2> &lhs, const Marray__slice &rhs)
            {
                return tr7::operator*<T>(lhs, Marray<T, 1>{ rhs });
            }
#endif
            
            // <Marray__slice, Marray__slice> logical operators, also defined as in-class friend to enable ADL
#define __FRIEND_SLICE_SLICE_LOGICALOP(_OPNAME) template<class SomeContainer_rhs> \
                                                friend auto _OPNAME(const Marray__slice &lhs, const Marray__slice<T, Rank, SomeContainer_rhs> &rhs) \
                                                { return tr7::_OPNAME <Marray<T, Rank>, Marray<T, Rank>, nullptr>(Marray<T, Rank>{ lhs }, Marray<T, Rank>{ rhs }); }

            __FRIEND_SLICE_SLICE_LOGICALOP(operator==)
            __FRIEND_SLICE_SLICE_LOGICALOP(operator!=)
            __FRIEND_SLICE_SLICE_LOGICALOP(operator<=)
            __FRIEND_SLICE_SLICE_LOGICALOP(operator>=)
            __FRIEND_SLICE_SLICE_LOGICALOP(operator<)
            __FRIEND_SLICE_SLICE_LOGICALOP(operator>)

#if defined(__GNUC__) || defined(__GNUG__)
                // in g++, these two functions give a warning when compiling with flag "-Weffc++", since we redefine them as non-short-circuit operators.
                // Nevertheless, this redefinition is necessary for our purposes... the solution is to disable the flag locally
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Weffc++"
#endif
            __FRIEND_SLICE_SLICE_LOGICALOP(operator&&)
            __FRIEND_SLICE_SLICE_LOGICALOP(operator||)

#if defined(__GNUC__) || defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

            // unary operator!(), also defined as in-class friend to enable ADL
            friend auto operator!(const Marray__slice &arg) { return tr7::operator!<T, Rank>(Marray<T, Rank>{ arg }); }

            // <Marray__slice, scalar> and <scalar, Marray__slice> logical operators, also defined as in-class friend to enable ADL
#define __FRIEND_SLICE_SCALAR_LOGICALOP(_OPNAME) friend auto _OPNAME(const Marray__slice &lhs, T rhs) { return tr7::_OPNAME <T, Rank>(Marray<T, Rank>{ lhs }, rhs); } \
                                                 friend auto _OPNAME(T lhs, const Marray__slice &rhs) { return tr7::_OPNAME <T, Rank>(lhs, Marray<T, Rank>{ rhs }); }

            __FRIEND_SLICE_SCALAR_LOGICALOP(operator==)
            __FRIEND_SLICE_SCALAR_LOGICALOP(operator!=)
            __FRIEND_SLICE_SCALAR_LOGICALOP(operator<=)
            __FRIEND_SLICE_SCALAR_LOGICALOP(operator>=)
            __FRIEND_SLICE_SCALAR_LOGICALOP(operator<)
            __FRIEND_SLICE_SCALAR_LOGICALOP(operator>)

#if defined(__GNUC__) || defined(__GNUG__)
                // in g++, these two functions give a warning when compiling with flag "-Weffc++", since we redefine them as non-short-circuit operators.
                // Nevertheless, this redefinition is necessary for our purposes... the solution is to disable the flag locally
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Weffc++"
#endif

            __FRIEND_SLICE_SCALAR_LOGICALOP(operator&&)
            __FRIEND_SLICE_SCALAR_LOGICALOP(operator||)

#if defined(__GNUC__) || defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

            // operator<<, also defined as in-class friend to enable ADL
            friend std::ostream& operator<<(std::ostream &os, const Marray__slice &rhs)
            {
                return operator<<(os, Marray<T, Rank>{ rhs } );
            }

    
        };


    }


}


// macro cleanup
#undef __FRIEND_TR7_ARITHMETIC_MARRAY_MARRAY_OPERATOR_FWD_DECL
#undef __FRIEND_TR7_ARITHMETIC_MARRAY_SCALAR_OPERATOR_FWD_DECL
#undef __FRIEND_TR7_LOGICAL_MARRAY_MARRAY_OPERATOR_FWD_DECL
#undef __FRIEND_TR7_LOGICAL_MARRAY_SCALAR_OPERATOR_FWD_DECL
#undef __SLICE_MATH_METHOD_RETURNS_SCALAR
#undef __SLICE_MATH_METHOD_RETURNS_MARRAY
#undef __UNARY_OP_FOR_SLICES
#undef __FRIEND_BINARY_SLICE_OP
#undef __FRIEND_SLICE_SLICE_LOGICALOP
#undef __FRIEND_SLICE_SCALAR_LOGICALOP
