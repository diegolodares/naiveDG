#ifndef _TR7_MARRAY_H_
#define _TR7_MARRAY_H_
#pragma once


#include <functional>
#include <cctype>
#include <cstddef>


#include "tr7/tr7math.h"
#include "tr7/details/linear_algebra.h"
#include "tr7/base/vector3d.h"


// (we cannot define Matrix3x3 here, since its implementation 
// uses Marray, so we'll include only the header part, and 
// defer the complete definition to the end of this file)
#define _TR7_HEADER_ONLY
#include "tr7/base/matrix3x3.h"
#undef _TR7_HEADER_ONLY


//
// Marray: a math-oriented, column-major, resizable container. Wraps an std::vector 
// adding functionalities to it. Being the main array class employed 
// in the tr7 library, it should work, and have the same syntax 
// (within the c++ syntax's limits), as a Matlab array. 
//
// One can access Marray elements by index, or using 3 disctinct 
// accessor classes: range (from index, to index, index increment), 
// mask (list of logicals) and squad (list of indices).
//
//


namespace tr7
{

    // Marray class. Marray<double, 1> behaves like a vector; Marray<double, 2>, like a matrix, etc.
    template<typename T, std::size_t Rank> class Marray;

    // access by range, e.g. "v(range(first, last, step))"
    class range;

    // access with logical indices, e.g., "v(u > 5)", "v(mask{ 1, 0, 0, 1, 0 })"
    class mask;

    // access by a list of indices, e.g. "v(squad{ 0, 8, 2, 3 })"
    class squad;


    namespace tr7details
    {

        template<typename T>
#ifndef _MARRAY_CUSTOM_CONTAINER
        using _marray__basic_container = std::vector<T>;
#else
        using _marray__basic_container = _MARRAY_CUSTOM_CONTAINER;
#endif

        template<std::size_t Rank>
        using _marray__basic_dims_type = std::array<std::size_t, Rank>;

        template<typename T, std::size_t Rank, class Container = _marray__basic_container<T>>
        class Marray__base;

        template<typename T, std::size_t Rank, class Container>
        class Marray__slice;


    }


}


#include "tr7/details/marray__accessors_h.inc"
#include "tr7/details/marray__base.inc"
#include "tr7/details/marray__slice.inc"


//
// Marray classes
//

namespace tr7
{

    template<typename T, std::size_t Rank>
    class Marray : public tr7details::Marray__base<T, Rank>
    {

        //
        // General N-dimensional array
        //
    
        using Marray__base = tr7details::Marray__base<T, Rank>;

        friend class Marray<T, 1>;


    public:

        using dims_type = typename Marray__base::dims_type;
        using container_type = typename Marray__base::container_type;
        using iterator = typename Marray__base::iterator;
        using reverse_iterator = typename Marray__base::reverse_iterator;
        using const_iterator = typename Marray__base::const_iterator;
        using const_reverse_iterator = typename Marray__base::const_reverse_iterator;


        Marray() : Marray__base() {}; // idk why, but Marray() = default is buggy..
        Marray(dims_type dims, const T& val) : Marray__base(dims, val) {}
        Marray(dims_type dims, std::initializer_list<T> ilist) : Marray__base(dims, std::move(ilist)) {}
        Marray(dims_type dims, const container_type &other) : Marray__base(dims, other) {}
        Marray(dims_type dims, container_type &&other) : Marray__base(dims, std::forward<container_type>(other)) {}
        template<class SomeContainer>
        Marray(const tr7details::Marray__slice<T, Rank, SomeContainer> &rhs) : Marray__base(rhs) {}
        template<typename... Args,
                 std::size_t R = Rank,
                 typename std::enable_if_t<sizeof...(Args) == R>* = nullptr>
        Marray(Args... args) : Marray__base(dims_type{ static_cast<typename dims_type::value_type>(args)... }) {}
        

        using Marray__base::operator=;


    };

    template<typename T>
    class Marray<T, 1> : public tr7details::Marray__base<T, 1>
    {

        //
        // 1-D array (vector)
        //

        using Marray__base = tr7details::Marray__base<T, 1>;

        friend class Marray<T, 2>;


    public:

        using dims_type = typename Marray__base::dims_type;
        using container_type = typename Marray__base::container_type;
        using iterator = typename Marray__base::iterator;
        using reverse_iterator = typename Marray__base::reverse_iterator;
        using const_iterator = typename Marray__base::const_iterator;
        using const_reverse_iterator = typename Marray__base::const_reverse_iterator;

        
        Marray() = default;
        explicit Marray(dims_type dims) : Marray__base(dims) {}
        explicit Marray(std::size_t size) : Marray__base(dims_type{ size }) {}
        Marray(dims_type dims, const T &val) : Marray__base(dims, val) {}
        Marray(std::size_t size, const T &val) : Marray__base(size, val) {}
        Marray(std::initializer_list<T> ilist) : Marray__base(std::move(ilist)) {}
        Marray(dims_type dims, const container_type &other) : Marray__base(dims, other) {}
        Marray(dims_type dims, container_type &&other) : Marray__base(dims, std::forward<container_type>(other)) {}
        explicit Marray(const container_type &other) : Marray__base(dims_type{ other.size() }, other) {}
        explicit Marray(container_type &&other) : Marray__base(dims_type{ other.size() }, std::forward<container_type>(other)) {}
        template<class SomeContainer>
        Marray(const tr7details::Marray__slice<T, 1, SomeContainer> &rhs) : Marray__base(rhs) {}
        template<std::size_t Rank_other>
        explicit Marray(const Marray<T, Rank_other> &other) : Marray(static_cast<const container_type &>(other)) {}
        template<std::size_t Rank_other>
        explicit Marray(Marray<T, Rank_other> &&other) : Marray(std::forward<container_type>(static_cast<container_type &&>(other))) {}
        template<std::size_t Length>
        Marray(const std::array<T, Length>& arr) : Marray(dims_type{ Length }) { this->assign(arr.begin(), arr.end()); }
        template<typename First,
                 typename... Args,
                 typename Tme = T,
                 typename std::enable_if_t<(std::is_same<First, Tme>::value || 
                                           std::is_base_of<tr7details::Marray__base<Tme, 1, tr7details::_marray__basic_container<Tme>>, First>::value ||
                                           std::is_same<tr7details::Marray__slice<Tme, 1, tr7details::_marray__basic_container<Tme>>, First>::value ||
                                           std::is_same<tr7details::Marray__slice<Tme, 1, const tr7details::_marray__basic_container<Tme>>, First>::value ||
                                           std::is_base_of<tr7details::Marray__base<Tme, 2, tr7details::_marray__basic_container<Tme>>, First>::value ||
                                           std::is_same<tr7details::Marray__slice<Tme, 2, tr7details::_marray__basic_container<Tme>>, First>::value ||
                                           std::is_same<tr7details::Marray__slice<Tme, 2, const tr7details::_marray__basic_container<Tme>>, First>::value ||
                                           std::is_same<First, tr7::Vector3d>::value ||
                                           tr7::is_iterable<First>::value) && 
                                           sizeof...(Args) != 0u &&
                                           !std::is_same<First, tr7details::_marray__basic_dims_type<1>>::value>* = nullptr>
        explicit Marray(const First &f, const Args&... args) : Marray__base(dims_type{ 0 })
        {

            this->reserve(1 + sizeof...(args)); // at least reserve as if all where scalars...
            this->push_back(f);
        
#if defined(__GNUC__) || defined(__GNUG__)
            // g++ fails when template parameters are specified...
            this->_multiple_push_back(std::forward<const Args &>(args)...);
#elif (defined(_MSC_VER) || defined(__INTEL_COMPILER))
            // all the fucking "this->" in the whole file are necessary to compile with g++
            this->_multiple_push_back<typename get_first_type_t<Args...>>(std::forward<const Args &>(args)...);
#else 
            static_assert(false, "Define a new compiler in file " __FILE__ ", at line " __LINE__);
#endif

            this->_dims = { this->size() };

        }


        // support for other tr7 base classes
        explicit Marray(const tr7::Vector3d &v) : Marray{ static_cast<T>(v.x()), static_cast<T>(v.y()), static_cast<T>(v.z()) } {}

        Marray& operator=(const tr7::Vector3d &v)
        {
            this->_dims[0] = 3;
            this->resize(3);
            this->shrink_to_fit();
            this->operator[](0) = static_cast<T>(v.x());
            this->operator[](1) = static_cast<T>(v.y());
            this->operator[](2) = static_cast<T>(v.z());
            return *this;
        }

        using Marray__base::operator=;

        Marray& operator=(std::initializer_list<T> ilist)
        {
            return *this = std::move(Marray(std::move(ilist)));
        }

        // math methods
        Marray& normalize()
        {
            *this /= safe_norm();
            return *this;
        }
        T norm() const
        {
            return std::sqrt(this->sumsqr());
        }
        T safe_norm(T tol = std::numeric_limits<T>::epsilon()) const
        {
            return std::max(norm(), std::abs(tol));
        }

        // make the push_back methods from Marray__base public. push_back
        // makes sense for 1-D arrays like Marray<T, 1>
        template<typename S>
        void push_back(const S &s) 
        {
            Marray__base::push_back(s);
            this->_dims = { this->size() };
        }

        // we also allow resize for Rank = 1
        void resize(std::size_t newsize, T val = T())
        {
            Marray__base::resize(newsize, val);
            this->_dims[0] = this->size();
        };
        
        // sort
        template<class Compare>
        Marray& sort(Compare comp)
        {
            std::sort(this->begin(), this->end(), comp);
            return *this;
        }
        Marray& sort()
        {
            std::sort(this->begin(), this->end());
            return *this;
        }

        // flip
        Marray& flip()
        {
            std::reverse(this->begin(), this->end());
            return *this;
        }

        // transpose
        Marray<T, 2> t() const
        {
            return Marray<T, 2>({ 1, this->_dims[0] }, *this);
        }


    };

    template<typename T>
    class Marray<T, 2> : public tr7details::Marray__base<T, 2>
    {

        //
        // 2-D array (matrix)
        //

        using Marray__base = tr7details::Marray__base<T, 2>;

        friend class Marray<T, 1>;


    public:

        using dims_type = typename Marray__base::dims_type;
        using container_type = typename Marray__base::container_type;
        using iterator = typename Marray__base::iterator;
        using reverse_iterator = typename Marray__base::reverse_iterator;
        using const_iterator = typename Marray__base::const_iterator;
        using const_reverse_iterator = typename Marray__base::const_reverse_iterator;


        Marray() = default;
        explicit Marray(dims_type dims) : Marray__base(dims) {}
        Marray(std::size_t rows, std::size_t cols) : Marray(dims_type{ rows, cols }) {}
        explicit Marray(std::size_t n) : Marray(n, n) {};
        Marray(dims_type dims, const T& val) : Marray__base(dims, val) {}
        Marray(std::size_t rows, std::size_t cols, const T& val) : Marray(dims_type{ rows, cols }, val) {}
        Marray(dims_type dims, std::initializer_list<T> ilist) : Marray__base(dims, std::move(ilist)) {}
        Marray(std::size_t rows, std::size_t cols, std::initializer_list<T> ilist) : Marray__base(dims_type{ rows, cols }, std::move(ilist)) {}
        Marray(dims_type dims, const container_type &other) : Marray__base(dims, other) {}
        Marray(std::size_t rows, std::size_t cols, const container_type &other) : Marray(dims_type{ rows, cols }, other) {}
        Marray(dims_type dims, container_type &&other) : Marray__base(dims, std::forward<container_type>(other)) {}        
        Marray(std::size_t rows, std::size_t cols, container_type &&other) : Marray(dims_type{ rows, cols }, std::forward<container_type>(other)) {}        
        explicit Marray(const container_type &other__vector) : Marray(dims_type{ other__vector.size(), other__vector.size() > 0 ? static_cast<std::size_t>(1) : static_cast<std::size_t>(0) }, other__vector) {}
        explicit Marray(container_type &&other__vector) : Marray(dims_type{ other__vector.size(), other__vector.size() > 0 ? static_cast<std::size_t>(1) : static_cast<std::size_t>(0) }, std::forward<container_type>(other__vector)) {}
        Marray(std::initializer_list<std::initializer_list<T>> row_ilist) { _create_from_rows(row_ilist); }
        Marray(std::initializer_list<Marray<T, 1>> row_ilist) { _create_from_rows(row_ilist); }
        template<class SomeContainer>
        Marray(const tr7details::Marray__slice<T, 2, SomeContainer> &rhs) : Marray__base(rhs) {}
        
        std::size_t rows() const { return this->_dims[0]; }
        std::size_t cols() const { return this->_dims[1]; }

        // support for other tr7 base classes
        Marray(const tr7::Matrix3x3 &m) : Marray{ { static_cast<T>(m.xx()), static_cast<T>(m.xy()), static_cast<T>(m.xz()) },
                                                  { static_cast<T>(m.yx()), static_cast<T>(m.yy()), static_cast<T>(m.yz()) },
                                                  { static_cast<T>(m.zx()), static_cast<T>(m.zy()), static_cast<T>(m.zz()) } } {}

        Marray& operator=(const tr7::Matrix3x3 &m)
        {
            this->_dims[0] = 3;
            this->_dims[1] = 3;
            this->resize(9);
            this->shrink_to_fit();
            this->operator[](0) = m.xx();
            this->operator[](1) = m.yx();
            this->operator[](2) = m.zx();
            this->operator[](3) = m.xy();
            this->operator[](4) = m.yy();
            this->operator[](5) = m.zy();
            this->operator[](6) = m.xz();
            this->operator[](7) = m.yz();
            this->operator[](8) = m.zz();
            return *this;
        }

        using Marray__base::operator=;

        Marray& operator=(std::initializer_list<std::initializer_list<T>> row_ilist)
        {
            return *this = Marray(row_ilist);
        }

        // scalar and vector access
        using Marray__base::operator();

        // matrix access: has to be defined for each accessor to allow for implicit argument conversion
#define __MATRIX_MATRIX_ACCESS(_SLICE_TPAR) if (acc_row.size() == 0 && acc_col.size() == 0 && this->empty()) { \
                                                return  tr7details::Marray__slice<T, 2, _SLICE_TPAR>{}; \
                                            } \
                                            const bool acc_ok{ (!acc_row.out_of_bounds(this->_dims[0])) && \
                                                                  (!acc_col.out_of_bounds(this->_dims[1])) }; \
                                            if (acc_ok) { \
                                                return  tr7details::Marray__slice<T, 2, _SLICE_TPAR>(this, acc_row, acc_col, this->_dims[0], this->_dims[1]); \
                                            } \
                                            else { \
                                                   std::runtime_error excp("tr7::Marray::operator(): index exceeds array dimensions."); \
                                                std::cerr << excp.what() << std::endl; throw excp; \
                                            }

#define __MATRIX_MATRIX_ACCESS_DEFN(_ACC) tr7details::Marray__slice<T, 2, const container_type> operator()(const _ACC &acc_row, const _ACC &acc_col) const noexcept(false) { __MATRIX_MATRIX_ACCESS(const container_type) } \
                                          tr7details::Marray__slice<T, 2, container_type> operator()(const _ACC &acc_row, const _ACC &acc_col) noexcept(false) { __MATRIX_MATRIX_ACCESS(container_type) }

        __MATRIX_MATRIX_ACCESS_DEFN(range)
        __MATRIX_MATRIX_ACCESS_DEFN(mask)
        __MATRIX_MATRIX_ACCESS_DEFN(squad)

#define __MATRIX_MIXED_ACCESS(_SLICE_TPAR) const bool acc_ok{ (!acc_row.out_of_bounds(this->_dims[0])) && (j < static_cast<decltype(j)>(this->_dims[1])) }; \
                                           if (acc_ok) { \
                                               return tr7details::Marray__slice<T, 1, _SLICE_TPAR>(this, acc_row, j, this->_dims[0], this->_dims[1]); \
                                           } \
                                           else { \
                                               std::runtime_error excp("tr7::Marray::operator():  index exceeds array dimensions."); \
                                               std::cerr << excp.what() << std::endl; throw excp; \
                                           } 

#define __MATRIX_MIXED_ACCESS_DEFN(_ACC) tr7details::Marray__slice<T, 1, const container_type> operator()(const _ACC &acc_row, std::size_t j) const noexcept(false) { __MATRIX_MIXED_ACCESS(const container_type) } \
                                         tr7details::Marray__slice<T, 1, container_type> operator()(const _ACC &acc_row, std::size_t j) noexcept(false) { __MATRIX_MIXED_ACCESS(container_type) }

#define __MATRIX_MIXED2_ACCESS(_SLICE_TPAR) const bool acc_ok{ (!acc_col.out_of_bounds(this->_dims[1])) && (i < static_cast<decltype(i)>(this->_dims[0])) }; \
                                            if (acc_ok) { \
                                                return  tr7details::Marray__slice<T, 1, _SLICE_TPAR>(this, i, acc_col, this->_dims[0], this->_dims[1]); \
                                            } \
                                            else { \
                                                std::runtime_error excp("tr7::Marray::operator():  index exceeds array dimensions."); \
                                                std::cerr << excp.what() << std::endl; throw excp; \
                                            } 

#define __MATRIX_MIXED2_ACCESS_DEFN(_ACC) tr7details::Marray__slice<T, 1, const container_type> operator()(std::size_t i, const _ACC &acc_col) const noexcept(false) { __MATRIX_MIXED2_ACCESS(const container_type) } \
                                          tr7details::Marray__slice<T, 1, container_type> operator()(std::size_t i, const _ACC &acc_col) noexcept(false) { __MATRIX_MIXED2_ACCESS(container_type) }
                                                                                         
        __MATRIX_MIXED_ACCESS_DEFN(range)
        __MATRIX_MIXED_ACCESS_DEFN(mask)
        __MATRIX_MIXED_ACCESS_DEFN(squad)
        __MATRIX_MIXED2_ACCESS_DEFN(range)
        __MATRIX_MIXED2_ACCESS_DEFN(mask)
        __MATRIX_MIXED2_ACCESS_DEFN(squad)

        // operators: redefine product as matrix product
        using Marray__base::operator*=; // to have matrix times scalar

        Marray& operator*=(const Marray<T, 2> &rhs) noexcept(false) // to hide the element-wise product in Marray__base
        {
            const bool dims_ok{ this->_dims[1] == rhs._dims[0] };
            if (dims_ok) {
                if (this->_dims[0] > 0) {

                    Marray<T, 2> b_this(*this);

                    this->_dims[1] = rhs._dims[1];
                    this->resize(this->_dims[0] * this->_dims[1]);

                    tr7details::Linear_algebra_helpers<T>::matmul(this->ptr(), b_this.ptr(),
                        rhs.ptr(),
                        static_cast<int>(this->_dims[0]), static_cast<int>(rhs._dims[0]), static_cast<int>(rhs._dims[1]));

                    this->shrink_to_fit();
                }

                return *this;
            }
            else {
                std::runtime_error excp("tr7::Marray::operator*=: operand dimensions must agree.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
        }
        template<typename SomeContainer>
        Marray& operator*=(const tr7details::Marray__slice<T, 2, SomeContainer> &rhs)
        {
            return operator*=(Marray<T, 2>{ rhs });
        }

        // keep the element-wise product as "scale"
        Marray& scale(const Marray<T, 2> &rhs)
        {
            Marray__base::operator*=(rhs); 
            return *this;
        }

        // transpose
        Marray<T, 2> t() const
        {
            const auto rrows{ this->_dims[0] };
            const auto ccols{ this->_dims[1] };

            Marray<T, 2> ret(ccols, rrows);
            for (auto i = decltype(rrows){ 0 }; i < rrows; ++i) {
                for (auto j = decltype(ccols){ 0 }; j < ccols; ++j) {
                    ret[j + ccols * i] = this->operator[](i + rrows * j);
                }
            }
            return ret;

        }

        // fliplr: flip along columns
        Marray<T, 2> fliplr() const
        {
            Marray<T, 2> ret(*this);
            tr7details::fliplr(ret, ret._dims[0], ret._dims[1]);
            return ret;
        }

        // flipud: flip along rows
        Marray<T, 2> flipud() const
        {
            Marray<T, 2> ret(*this);
            tr7details::flipud(ret, ret._dims[0], ret._dims[1]);
            return ret;
        }

        // matrix version of resize
        void resize(std::size_t rows, std::size_t cols, T val = T())
        {
            tr7details::resizemat(static_cast<container_type &>(*this), this->_dims[0], this->_dims[1], rows, cols, val);
            this->_dims[0] = rows;
            this->_dims[1] = cols;

        };



#if (defined(_MSC_VER) && !defined(_DEBUG)) || defined(__INTEL_COMPILER)
        // VS2015 has a bug in Release, (matrix * slice_rank_1) has to be defined here. We do the same for the Intel compiler
        template<class SomeContainer>
        friend Marray<T, 1> operator*(const Marray &lhs, const tr7details::Marray__slice<T, 1, SomeContainer> &rhs)
        {
            return tr7::operator*<T>(lhs, Marray<T, 1>{ rhs });
        }
#endif

    private:

        // to avoid name hiding, only for private use
        using Marray__base::resize;

        template<typename M>
        void _create_from_rows(const M &rowlist) noexcept(false)
        {
            // creation from an initializer list of matrix rows
            container_type rtemp;

            const std::size_t cols{ rowlist.begin()->size() };
            std::size_t rows{ 0 };

            for (const auto &v : rowlist) {
                const auto cols_ok{ v.size() == cols };
                if (cols_ok) {
                    rtemp.insert(rtemp.end(), v.begin(), v.end());
                }
                else {
                    std::runtime_error excp("tr7::Marray::_create_from_rows: input dimensions are not consistent.");
                    std::cerr << excp.what() << std::endl; throw excp;
                }
                ++rows;
            }


            //    // for row-major Marray
            //    //*this = Marray(rows, cols, std::move(rtemp));

            // for column-major Marray
            *this = Marray(cols, rows, std::move(rtemp)).t();
        }

        template<typename M>
        void _create_from_cols(const M &collist) noexcept(false)
        {
            // creation from an initializer list of matrix columns
            container_type rtemp;

            const std::size_t rows{ collist.begin()->size() };
            std::size_t cols{ 0 };

            for (const auto &v : collist) {
                const auto rows_ok{ v.size() == rows };
                if (rows_ok) {
                    rtemp.insert(rtemp.end(), v.begin(), v.end());
                }
                else {
                    std::runtime_error excp("tr7::Marray::_create_from_cols: input dimensions are not consistent.");
                    std::cerr << excp.what() << std::endl; throw excp;
                }
                ++cols;
            }


            //    // for row-major Marray
            //    //*this = Marray(cols, rows, std::move(rtemp)).t();

            // for column-major Marray
            *this = Marray(rows, cols, std::move(rtemp));
        }


    };


}


//
// accessors' constructors implementations
//

#include "tr7/details/marray__accessors_impl.inc"


//
// artihmetic operators (and other typical algebraic operations)
//

namespace tr7
{

    // <Marray, Marray> operations
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator+(Marray<T, Rank> lhs, const Marray<T, Rank> &rhs) { lhs.operator+=(rhs);  return lhs; }
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator-(Marray<T, Rank> rhs) { for (auto &&r : rhs) { r = -r; } return rhs; }
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator-(Marray<T, Rank> lhs, const Marray<T, Rank> &rhs) { lhs.operator-=(rhs);  return lhs; }
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator*(Marray<T, Rank> lhs, const Marray<T, Rank> &rhs) { lhs.operator*=(rhs);  return lhs; }
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator/(Marray<T, Rank> lhs, const Marray<T, Rank> &rhs) { lhs.operator/=(rhs);  return lhs; }

    // <Marray, scalar> & <scalar, Marray> operators
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator+(Marray<T, Rank> lhs, T rhs) { lhs.operator+=(rhs); return lhs; }
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator+(T lhs, Marray<T, Rank> rhs) { rhs.operator+=(lhs); return rhs; }
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator-(Marray<T, Rank> lhs, T rhs) { lhs.operator-=(rhs); return lhs; }
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator-(T lhs, Marray<T, Rank> rhs) { for (auto &&r : rhs) { r = lhs - r; } return rhs; }
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator*(Marray<T, Rank> lhs, T rhs) { lhs.operator*=(rhs); return lhs; }
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator*(T lhs, Marray<T, Rank> rhs) { rhs.operator*=(lhs); return rhs; }
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator/(Marray<T, Rank> lhs, T rhs) { lhs.operator/=(rhs); return lhs; }
    template<typename T, std::size_t Rank>
    inline Marray<T, Rank> operator/(T lhs, Marray<T, Rank> rhs) { for (auto &&r : rhs) { r = lhs / r; } return rhs; }

    // <Marray__slice, Marray__slice> & <Marray__slice, Marray> & <Marray, Marray__slice> & <Marray__slice, scalar> & <scalar, Marray__slice> operators 
    // are defined as in-class friends of Marray__slice to avoid lookup failing when not "using namespace tr7" (enables ADL))
    
    // scale: the element-wise product of two matrices
    template<typename T = double>
    inline Marray<T, 2> scale(Marray<T, 2> lhs, const Marray<T, 2> &rhs) { return lhs.scale(rhs); }

    // matrix-vector product
    template<typename T = double>
    inline Marray<T, 1> operator*(const Marray<T, 2> &lhs, const Marray<T, 1> &rhs) noexcept(false)
    {
        // matrix times vector, x = A * b
        const bool sizes_ok{ lhs.cols() == rhs.size() };
        if (sizes_ok) {
            if (lhs.rows() > 0) {
                Marray<T, 1> ret(lhs.rows());
                tr7details::Linear_algebra_helpers<T>::matmul(ret.ptr(), lhs.ptr(), rhs.ptr(),
                    static_cast<int>(lhs.rows()), static_cast<int>(lhs.cols()), 1);
                return ret;
            }
            else {
                return Marray<T, 1>{};
            }
        }
        else {
            std::runtime_error excp("tr7::operator*: operand dimensions must agree.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    }
    
    // dot product of two vectors
    template<typename T = double>
    inline T dot(const Marray<T, 1> &lhs, const Marray<T, 1> &rhs) noexcept(false)
    {
        const bool sizes_ok{ lhs.size() == rhs.size() };
        if (sizes_ok) {
            return std::inner_product(lhs.cbegin(), lhs.cend(),
                rhs.cbegin(),
                static_cast<T>(0));
        }
        else {
            std::runtime_error excp("tr7::dot: operand dimensions must agree.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    }

    // cross product of two vectors
    template<typename T = double>
    inline Marray<T, 1> cross(const Marray<T, 1> &lhs, const Marray<T, 1> &rhs) noexcept(false)
    {
        const bool sizes_ok{ (lhs.size() == 3) && (rhs.size() == 3) };
        if (sizes_ok) {
            return Marray<T, 1>{ lhs[1] * rhs[2] - lhs[2] * rhs[1],
                lhs[2] * rhs[0] - lhs[0] * rhs[2],
                lhs[0] * rhs[1] - lhs[1] * rhs[0] };
        }
        else {
            std::runtime_error excp("tr7::cross: openrand dimensions must agree, "
                "the cross operation is only defined rank 1 Marrays of size 3.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    }

    // outer product of two vectors
    template<typename T = double>
    inline Marray<T, 2> outer(const Marray<T, 1> &lhs, const Marray<T, 1> &rhs) noexcept(false)
    {
        const bool sizes_ok{ lhs.size() == rhs.size() };
        if (sizes_ok) {
            if (lhs.size() > 0) {
                Marray<T, 2> ret(lhs.size(), rhs.size());
                tr7details::Linear_algebra_helpers<T>::matmul(ret.ptr(), lhs.ptr(), rhs.ptr(), lhs.size(), 1, rhs.size());
                return ret;
            }
            else {
                return Marray<T, 2>{};
            }
        }
        else {
            std::runtime_error excp("tr7::outer: operand dimensions must agree.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

    }


}



//
// logical operators
//

#include "tr7/details/marray__compare.inc"
namespace tr7
{
    
    // <Marray, Marray>, <Marray, scalar>, <scalar, Marray>, <Marray, Marray__slice> and <Marray__slice, Marray> 
    // (<Marray__slice, Maray__slice>, <Marray__slice, scalar>, <scalar, Marray__slice> defined as in-class friends)
#define __MARRAY_MARRAY_COMP_TEMPLATE template<class Mlhs, class Mrhs, \
                                      typename std::enable_if_t< \
                                        ((is_tr7_marray<Mlhs>::value && is_tr7_marray__slice<Mrhs>::value) || \
                                        (is_tr7_marray__slice<Mlhs>::value && is_tr7_marray<Mrhs>::value) || \
                                        (is_tr7_marray<Mlhs>::value && is_tr7_marray<Mrhs>::value)) && \
                                        (Mlhs::rank == Mrhs::rank) && \
                                        (std::is_same<typename Mlhs::value_type, typename Mrhs::value_type>::value)>*> // NOTE: default template parameter 3 is nullptr, see forward declarations in "marray__slice.inc"

#define __MARRAY_MARRAY_COMP(_OPNAME, _FUNCALL) __MARRAY_MARRAY_COMP_TEMPLATE \
                                                inline Marray<logical, Mlhs::rank> _OPNAME(const Mlhs &lhs, const Mrhs &rhs) \
                                                { \
                                                    return _FUNCALL<typename Mlhs::value_type, Mlhs::rank>(lhs, rhs, static_cast<typename Mlhs::value_type *>(nullptr)); \
                                                }

#define __MARRAY_MARRAY_COMP_ALT(_OPNAME, _FUNCALL) __MARRAY_MARRAY_COMP_TEMPLATE \
                                                    inline Marray<logical, Mlhs::rank> _OPNAME(const Mlhs &lhs, const Mrhs &rhs) \
                                                    { \
                                                        return _FUNCALL<typename Mlhs::value_type, Mlhs::rank>(lhs, rhs); \
                                                    }

    __MARRAY_MARRAY_COMP(operator==, tr7details::__comp_Marray_to_Marray_eq)
    __MARRAY_MARRAY_COMP(operator!=, tr7details::__comp_Marray_to_Marray_ne)
    __MARRAY_MARRAY_COMP(operator<=, tr7details::__comp_Marray_to_Marray_le)
    __MARRAY_MARRAY_COMP(operator>=, tr7details::__comp_Marray_to_Marray_ge)
    __MARRAY_MARRAY_COMP_ALT(operator<, tr7details::__comp_Marray_to_Marray_lt)
    __MARRAY_MARRAY_COMP_ALT(operator>, tr7details::__comp_Marray_to_Marray_gt)
    template<typename T, std::size_t Rank>
    inline Marray<logical, Rank> operator!(const Marray<T, Rank> &arg)
    {
        return tr7details::__negate_Marray<T, Rank>(arg, static_cast<T *>(nullptr));
    }

#if defined(__GNUC__) || defined(__GNUG__)
// in g++, these two functions give a warning when compiling with flag "-Weffc++", since we redefine them as non-short-circuit operators.
// Nevertheless, this redefinition is necessary for our purposes... the solution is to disable the flag locally
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Weffc++"
#endif

    __MARRAY_MARRAY_COMP_ALT(operator&&, tr7details::__logical_Marray_with_Marray_and)
    __MARRAY_MARRAY_COMP_ALT(operator||, tr7details::__logical_Marray_with_Marray_or)
    
#if defined(__GNUC__) || defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

#define __MARRAY_SCALAR_COMP(_OPNAME, _FUNCALL) template<typename T, std::size_t Rank> \
                                                inline Marray<logical, Rank> _OPNAME(const Marray<T, Rank> &lhs, T rhs) \
                                                { \
                                                    return _FUNCALL<T, Rank>(lhs, rhs, static_cast<T *>(nullptr)); \
                                                }

#define __MARRAY_SCALAR_COMP_ALT(_OPNAME, _FUNCALL) template<typename T, std::size_t Rank> \
                                                    inline Marray<logical, Rank> _OPNAME(const Marray<T, Rank> &lhs, T rhs) \
                                                    { \
                                                        return _FUNCALL<T, Rank>(lhs, rhs); \
                                                    }

        __MARRAY_SCALAR_COMP(operator==, tr7details::__comp_Marray_to_scalar_eq)
        __MARRAY_SCALAR_COMP(operator!=, tr7details::__comp_Marray_to_scalar_ne)
        __MARRAY_SCALAR_COMP(operator<=, tr7details::__comp_Marray_to_scalar_le)
        __MARRAY_SCALAR_COMP(operator>=, tr7details::__comp_Marray_to_scalar_ge)
        __MARRAY_SCALAR_COMP_ALT(operator<, tr7details::__comp_Marray_to_scalar_lt)
        __MARRAY_SCALAR_COMP_ALT(operator>, tr7details::__comp_Marray_to_scalar_gt)

#if defined(__GNUC__) || defined(__GNUG__)
        // in g++, these two functions give a warning when compiling with flag "-Weffc++", since we redefine them as non-short-circuit operators.
        // Nevertheless, this redefinition is necessary for our purposes... the solution is to disable the flag locally
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Weffc++"
#endif

        __MARRAY_SCALAR_COMP(operator&&, tr7details::__logical_Marray_with_scalar_and)
        __MARRAY_SCALAR_COMP(operator||, tr7details::__logical_Marray_with_scalar_or)

#if defined(__GNUC__) || defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

#define __SCALAR_MARRAY_COMP(_OPNAME, _FUNCALL) template<typename T, std::size_t Rank> \
                                                inline Marray<logical, Rank> _OPNAME(T lhs, const Marray<T, Rank> &rhs) \
                                                { \
                                                    return _FUNCALL<T, Rank>(rhs, lhs, static_cast<T *>(nullptr)); \
                                                }

#define __SCALAR_MARRAY_COMP_ALT(_OPNAME, _FUNCALL) template<typename T, std::size_t Rank> \
                                                    inline Marray<logical, Rank> _OPNAME(T lhs, const Marray<T, Rank> &rhs) \
                                                    { \
                                                        return _FUNCALL<T, Rank>(rhs, lhs); \
                                                    }

        // these ones must be like this, since we flip the arguments in the macro!!!
        __SCALAR_MARRAY_COMP(operator==, tr7details::__comp_Marray_to_scalar_eq)
        __SCALAR_MARRAY_COMP(operator!=, tr7details::__comp_Marray_to_scalar_ne)
        __SCALAR_MARRAY_COMP(operator<=, tr7details::__comp_Marray_to_scalar_ge)
        __SCALAR_MARRAY_COMP(operator>=, tr7details::__comp_Marray_to_scalar_le)
        __SCALAR_MARRAY_COMP_ALT(operator<, tr7details::__comp_Marray_to_scalar_gt)
        __SCALAR_MARRAY_COMP_ALT(operator>, tr7details::__comp_Marray_to_scalar_lt)

#if defined(__GNUC__) || defined(__GNUG__)
        // in g++, these two functions give a warning when compiling with flag "-Weffc++", since we redefine them as non-short-circuit operators.
        // Nevertheless, this redefinition is necessary for our purposes... the solution is to disable the flag locally
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Weffc++"
#endif

        __SCALAR_MARRAY_COMP(operator&&, tr7details::__logical_Marray_with_scalar_and)
        __SCALAR_MARRAY_COMP(operator||, tr7details::__logical_Marray_with_scalar_or)

#if defined(__GNUC__) || defined(__GNUG__)
#pragma GCC diagnostic pop
#endif

        // comparisons that return bool: lexicographical comparison (using std:: logical operators between containers)
#define __MARRAY_MARRAY_COMP_TEMPLATE_COMPLETE template<class Mlhs, class Mrhs, \
                                               typename std::enable_if_t< \
                                               (is_tr7_marray<Mlhs>::value || is_tr7_marray__slice<Mlhs>::value) && \
                                               (is_tr7_marray<Mrhs>::value || is_tr7_marray__slice<Mrhs>::value) && \
                                               (Mlhs::rank == Mrhs::rank) && \
                                               (std::is_same<typename Mlhs::value_type, typename Mrhs::value_type>::value)>* = nullptr>

#define __BOOLEAN_COMP(_FUNNAME, _FUNCALL)  __MARRAY_MARRAY_COMP_TEMPLATE_COMPLETE \
                                            inline bool _FUNNAME(const Mlhs &lhs, const Mrhs &rhs) \
                                            { \
                                                return _FUNCALL<typename Mlhs::value_type, Mlhs::rank>(lhs, rhs, static_cast<typename Mlhs::value_type *>(nullptr)); \
                                            }

#define __BOOLEAN_COMP_ALT(_FUNNAME, _FUNCALL) __MARRAY_MARRAY_COMP_TEMPLATE_COMPLETE \
                                               inline bool _FUNNAME(const Mlhs &lhs, const Mrhs &rhs) \
                                               { \
                                                   return _FUNCALL<typename Mlhs::value_type, Mlhs::rank>(lhs, rhs); \
                                               }

        __BOOLEAN_COMP(boolean_eq, tr7details::__comp_Marray_to_Marray_boolreturn_eq)
        __BOOLEAN_COMP(boolean_ne, tr7details::__comp_Marray_to_Marray_boolreturn_ne)
        __BOOLEAN_COMP(boolean_le, tr7details::__comp_Marray_to_Marray_boolreturn_le)
        __BOOLEAN_COMP(boolean_ge, tr7details::__comp_Marray_to_Marray_boolreturn_ge)
        __BOOLEAN_COMP_ALT(boolean_lt, tr7details::__comp_Marray_to_Marray_boolreturn_lt)
        __BOOLEAN_COMP_ALT(boolean_gt, tr7details::__comp_Marray_to_Marray_boolreturn_gt)


}


//
// initializers
// 

namespace tr7
{

    template<typename T = double, typename ...Ts,
        typename std::enable_if_t<std::is_integral<std::common_type_t<Ts...>>::value>* = nullptr>
    inline Marray<T, sizeof...(Ts)> zeros(Ts... args)
    {
        using dims_type = typename Marray<T, sizeof...(Ts)>::dims_type;

        return
            Marray<T, sizeof...(Ts)>(dims_type{ static_cast<typename dims_type::value_type>(args)... }, T(0));
    }

    template<typename T = double, typename ...Ts,
        typename std::enable_if_t<std::is_integral<std::common_type_t<Ts...>>::value>* = nullptr>
    inline Marray<T, sizeof...(Ts)> ones(Ts... args)
    {
        using dims_type = typename Marray<T, sizeof...(Ts)>::dims_type;

        return
            Marray<T, sizeof...(Ts)>(dims_type{ static_cast<typename dims_type::value_type>(args)... }, T(1));
    }

    template<typename T = double>
    inline Marray<T, 2> eye(std::size_t N)
    {
        Marray<T, 2> ret(N);
        for (std::size_t col = 0; col < N; ++col) {
            ret[col * (N + 1)] = static_cast<T>(1);
        }
        return ret;
    }

    template<typename T = double>
    inline Marray<T, 1> colon(T first, T last, T step = static_cast<T>(1))
    {
        if (step > static_cast<T>(0) || step < static_cast<T>(0))
        {
            const auto length{
                static_cast<std::size_t>(std::max(1 + std::floor((last - first) / step), static_cast<T>(0)))
            };
            Marray<T, 1> ret(length);
            auto val{ first };
            for (auto &&r : ret) {
                r = val;
                val += step;
            }
            return ret;
        }
        else {
            return Marray<T, 1>{};
        }
    }

    template<typename T = double>
    inline Marray<T, 1> linspace(T first, T last, std::size_t npoints)
    {
        if (npoints > 1) {
            Marray<T, 1> ret(npoints);
            const auto step{ (last - first) / (npoints - 1) };
            auto val{ first };
            for (auto &&r : ret) {
                r = val;
                val += step;
            }
            return ret;
        }
        else if (npoints == 1) {
            return Marray<T, 1>{ first };
        }
        else {
            return Marray<T, 1>{};
        }
    }

    template<typename T = double>
    inline Marray<std::complex<T>, 1> colon(std::complex<T> first, std::complex<T> last, std::complex<T> step = static_cast<T>(1)) noexcept(false)
    {
        (void)first;
        (void)last;
        (void)step;
        std::runtime_error excp("tr7::colon: colon operands must be real scalars.");
        std::cerr << excp.what() << std::endl;
        throw excp;
    }

    template<typename T = double>
    inline Marray<std::complex<T>, 1> linspace(std::complex<T> first, std::complex<T> last, std::size_t npoints) noexcept(false)
    {
        (void)first;
        (void)last;
        (void)npoints;
        std::runtime_error excp("tr7::linspace: linspace operands must be real scalars.");
        std::cerr << excp.what() << std::endl;
        throw excp;
    }


}


//
// math functions
//

namespace tr7
{

    // arrayfun
    template<typename T, std::size_t Rank, typename Fun_t = typename std::function<T(T)>>
    inline Marray<T, Rank> arrayfun(Fun_t f, Marray<T, Rank> arg)
    {
        arg.arrayfun(f);
        return arg;
    }
    template<typename T, std::size_t Rank, typename Fun_t = typename std::function<T(T)>, class SomeContainer>
    inline Marray<T, Rank> arrayfun(Fun_t f, const tr7details::Marray__slice<T, Rank, SomeContainer> &arg)
    {
        return arrayfun<T, Rank, Fun_t>(f, Marray<T, Rank>{ arg });
    }
    
    // arraytransform: like arrayfun but returning a Marray of different type (but same Rank)
    template<typename U, typename T, std::size_t Rank, typename Fun_t = typename std::function<U(T)>>
    inline Marray<U, Rank> arraytransform(Fun_t f, const Marray<T, Rank> &arg)
    {
        Marray<U, Rank> ret(arg.dims());
        std::transform(arg.cbegin(), arg.cend(), ret.begin(), f);
        return ret;
    }
    template<typename U, typename T, std::size_t Rank, typename Fun_t = typename std::function<U(T)>, class SomeContainer>
    inline Marray<U, Rank> arraytransform(Fun_t f, const tr7details::Marray__slice<T, Rank, SomeContainer> &arg)
    {
        return arraytransform<U, T, Rank, Fun_t>(f, Marray<T, Rank>{ arg });
    }

#define __UNARY_SLICE_SUPPPORT(_FUNNAME) template<typename T = double, std::size_t Rank, class SomeContainer> \
                                         inline auto _FUNNAME(const tr7details::Marray__slice<T, Rank, SomeContainer> &arg) { return _FUNNAME(Marray<T, Rank>{ arg }); }

#define __UNARY_MARRAY_FUN(_FUNNAME, _FUN)  template<typename T, std::size_t Rank> \
                                            inline Marray<T, Rank> _FUNNAME(Marray<T, Rank> arg) \
                                            { \
                                                 for (auto &&a : arg) { \
                                                    a = _FUN(a); \
                                                 } \
                                                 return arg; \
                                            } \
                                            __UNARY_SLICE_SUPPPORT(_FUNNAME)

    __UNARY_MARRAY_FUN(sqrt, std::sqrt)

    __UNARY_MARRAY_FUN(exp, std::exp)
    __UNARY_MARRAY_FUN(log, std::log)
    __UNARY_MARRAY_FUN(log10, std::log10)

    __UNARY_MARRAY_FUN(sin, std::sin)
    __UNARY_MARRAY_FUN(cos, std::cos)
    __UNARY_MARRAY_FUN(tan, std::tan)
    __UNARY_MARRAY_FUN(asin, std::asin)
    __UNARY_MARRAY_FUN(acos, std::acos)
    __UNARY_MARRAY_FUN(atan, std::atan)

    __UNARY_MARRAY_FUN(sinh, std::sinh)
    __UNARY_MARRAY_FUN(cosh, std::cosh)
    __UNARY_MARRAY_FUN(tanh, std::tanh)
        
    __UNARY_MARRAY_FUN(abs, std::abs)

    __UNARY_MARRAY_FUN(sign, tr7::sign)

    __UNARY_MARRAY_FUN(round, std::round)
    __UNARY_MARRAY_FUN(floor, std::floor)
    __UNARY_MARRAY_FUN(ceil, std::ceil)
    __UNARY_MARRAY_FUN(trunc, std::trunc)

#define __UNARY_MARRAY_ISFUN(_FUNNAME, _FUN) template<typename T, std::size_t Rank> \
                                             inline Marray<logical, Rank> _FUNNAME(const Marray<T, Rank> &arg) \
                                             { \
                                                 Marray<logical, Rank> ret(arg.dims()); \
                                                 auto ita{ arg.cbegin() }; \
                                                 for (auto &&r : ret) { r = static_cast<logical>(_FUN(*ita)); ++ita; } \
                                                 return ret; \
                                             } \
                                             __UNARY_SLICE_SUPPPORT(_FUNNAME)

    __UNARY_MARRAY_ISFUN(isnan, std::isnan)
    __UNARY_MARRAY_ISFUN(isinf, std::isinf)
    __UNARY_MARRAY_ISFUN(isfinite, std::isfinite)

#define __UNARY_MARRAY_COMPLEX2REAL_FUN(_FUNNAME, _FUN) template<typename T, std::size_t Rank> \
                                                        inline Marray<T, Rank> _FUNNAME(const Marray<std::complex<T>, Rank> &arg) \
                                                        { \
                                                            Marray<T, Rank> ret(arg.dims()); \
                                                            auto ita{ arg.cbegin() }; \
                                                            for (auto &&r : ret) { r = _FUN(*ita); ++ita; } \
                                                            return ret; \
                                                        } \
                                                        template<typename Cmplx, std::size_t Rank, class SomeContainer, \
                                                            typename std::enable_if_t<is_specialization<Cmplx, std::complex>::value>* = nullptr> \
                                                        auto _FUNNAME(const tr7details::Marray__slice<Cmplx, Rank, SomeContainer> &arg) { return _FUNNAME(Marray<Cmplx, Rank>{ arg }); }

    __UNARY_MARRAY_COMPLEX2REAL_FUN(real, std::real)
    __UNARY_MARRAY_COMPLEX2REAL_FUN(imag, std::imag)

#define __BINARY_MARRAY_MARRAY_FUN(_FUNNAME, _FUN)  template<typename T, std::size_t Rank> \
                                                    inline Marray<T, Rank> _FUNNAME(Marray<T, Rank> larg, const Marray<T, Rank> &rarg) noexcept(false) \
                                                    { \
                                                         const bool dims_ok{ larg.dims() == rarg.dims() }; \
                                                         if (dims_ok) { \
                                                             auto itr{ rarg.cbegin() }; \
                                                             for (auto &&e : larg) { e = _FUN(e, *itr); ++itr; } \
                                                             return larg; \
                                                         } \
                                                         else { \
                                                             std::runtime_error excp("tr7::" #_FUNNAME ": operand dimensions must agree."); \
                                                             std::cerr << excp.what() << std::endl; throw excp; } \
                                                    } \
                                                    template<typename T = double, std::size_t Rank, class SomeContainer_lhs, class SomeContainer_rhs> \
                                                    inline auto _FUNNAME(const tr7details::Marray__slice<T, Rank, SomeContainer_lhs> &larg, const tr7details::Marray__slice<T, Rank, SomeContainer_rhs> &rarg) { return _FUNNAME(Marray<T, Rank>{ larg }, Marray<T, Rank>{ rarg }); } \
                                                    template<typename T = double, std::size_t Rank, class SomeContainer> \
                                                    inline auto _FUNNAME(const tr7details::Marray__slice<T, Rank, SomeContainer> &larg, const Marray<T, Rank> &rarg) { return _FUNNAME(Marray<T, Rank>{ larg }, rarg); } \
                                                    template<typename T = double, std::size_t Rank, class SomeContainer> \
                                                    inline auto _FUNNAME(const Marray<T, Rank> &larg, const tr7details::Marray__slice<T, Rank, SomeContainer> &rarg) { return _FUNNAME(larg, Marray<T, Rank>{ rarg }); }

    __BINARY_MARRAY_MARRAY_FUN(atan2, std::atan2)
    __BINARY_MARRAY_MARRAY_FUN(pow, std::pow)

#define __BINARY_MARRAY_SCALAR_FUN(_FUNNAME, _FUN) template<typename T, std::size_t Rank> \
                                                   inline Marray<T, Rank> _FUNNAME(Marray<T, Rank> larg, T rarg) \
                                                   { \
                                                       for (auto &&e : larg) { e = _FUN(e, rarg); } \
                                                       return larg; \
                                                   } \
                                                   template<typename T = double, std::size_t Rank, class SomeContainer> \
                                                   inline auto _FUNNAME(const tr7details::Marray__slice<T, Rank, SomeContainer> &larg, T rarg) { return _FUNNAME(Marray<T, Rank>{ larg }, rarg); }

    __BINARY_MARRAY_SCALAR_FUN(pow, std::pow)

        // fowarded methods
#define __FOWARDED_METHOD(_FUN) template<class M, \
                                         typename std::enable_if_t<is_tr7_marray<M>::value || is_tr7_marray__slice<M>::value>* = nullptr> \
                                inline auto _FUN(const M &arg) { return arg._FUN(); }

    __FOWARDED_METHOD(dims)
    __FOWARDED_METHOD(ndims)
    __FOWARDED_METHOD(numel)
    __FOWARDED_METHOD(size)

    __FOWARDED_METHOD(max)
    __FOWARDED_METHOD(min)
    __FOWARDED_METHOD(maxabs)
    __FOWARDED_METHOD(minabs)
    __FOWARDED_METHOD(sum)
    __FOWARDED_METHOD(sumsqr)
    __FOWARDED_METHOD(sumabs)
    __FOWARDED_METHOD(cumsum)
    __FOWARDED_METHOD(prod)
    __FOWARDED_METHOD(cumprod)
    __FOWARDED_METHOD(mean)
    __FOWARDED_METHOD(var)
    __FOWARDED_METHOD(stdev)
        

    template<class M,
        typename std::enable_if_t<(is_tr7_marray<M>::value || is_tr7_marray__slice<M>::value) &&
        (M::rank == 2 || M::rank == 1)>* = nullptr>
    inline Marray<typename M::value_type, 2> transpose(const M &arg)
    {
        return arg.t();
    }

    template<class M,
        typename std::enable_if_t<(is_tr7_marray<M>::value || is_tr7_marray__slice<M>::value) &&
        (M::rank == 2)>* = nullptr>
    inline Marray<typename M::value_type, 2> fliplr(const M &arg)
    {
        return arg.fliplr();
    }

    template<class M,
        typename std::enable_if_t<(is_tr7_marray<M>::value || is_tr7_marray__slice<M>::value) &&
        (M::rank == 2)>* = nullptr>
    inline Marray<typename M::value_type, 2> flipud(const M &arg)
    {
        return arg.flipud();
    }


    // typical operations
#define __UNARY_SLICE_SUPPORT_FIXEDRANK(_FUN, _INRANK) template<typename T = double, class SomeContainer> \
                                                       inline auto _FUN(const tr7details::Marray__slice<T, _INRANK, SomeContainer> &arg) { return _FUN(Marray<T, _INRANK>{ arg }); }

    template<typename T = double>
    inline T norm(const Marray<T, 1> &arg) { return arg.norm(); }
    __UNARY_SLICE_SUPPORT_FIXEDRANK(norm, 1)

    template<typename T = double>
    inline Marray<T, 1> normalize(Marray<T, 1> arg) { return arg.normalize(); }
    __UNARY_SLICE_SUPPORT_FIXEDRANK(normalize, 1)

    template<typename T = double>
    inline Marray<T, 1> diag(const Marray<T, 2> &arg)
    {
        const auto rows_arg{ arg.dims(0) };
        const auto n{ std::min(rows_arg, arg.dims(1)) };
        Marray<T, 1> ret(n);
        for (auto i = 0; i < static_cast<decltype(i)>(n); ++i) {
            ret[i] = arg[i + rows_arg * i];
        }
        return ret;
    }
    __UNARY_SLICE_SUPPORT_FIXEDRANK(diag, 2)
    template<typename T = double>
    inline Marray<T, 2> diag(const Marray<T, 1> &arg)
    {
        const auto n{ arg.dims(0) };
        Marray<T, 2> ret(n, n);
        for (auto i = 0; i < static_cast<decltype(i)>(n); ++i) {
            ret[i + n * i] = arg[i];
        }
        return ret;
    }
    __UNARY_SLICE_SUPPORT_FIXEDRANK(diag, 1)
    template<typename T = double>
    inline Marray<T, 1> diag(const tr7::Matrix3x3 &arg)
    {
        return Marray<T, 1>{ arg.xx(), arg.yy(), arg.zz() };
    }
    template<typename T = double>
    inline Marray<T, 2> diag(const tr7::Vector3d &arg)
    {
        Marray<T, 2> ret{ { arg.x(), 0., 0. },
                          { 0., arg.y(), 0. },
                          { 0., 0., arg.z() } };
        return ret;
    }

#define __SLICE_BINARY_SUPPORT(_FUN) template<typename T = double, std::size_t Rank_rhs, class SomeContainer_lhs, class SomeContainer_rhs> \
                                     inline auto _FUN(const tr7details::Marray__slice<T, 2, SomeContainer_lhs> &A, const tr7details::Marray__slice<T, Rank_rhs, SomeContainer_rhs> &B) { return _FUN(Marray<T, 2>{ A }, Marray<T, Rank_rhs>{ B }); } \
                                     template<typename T = double, std::size_t Rank_rhs, class SomeContainer> \
                                     inline auto _FUN(const tr7details::Marray__slice<T, 2, SomeContainer> &A, const Marray<T, Rank_rhs> &B) { return _FUN(Marray<T, 2>{ A }, B); } \
                                     template<typename T = double, std::size_t Rank_rhs, class SomeContainer> \
                                     inline auto _FUN(const Marray<T, 2> &A, const tr7details::Marray__slice<T, Rank_rhs, SomeContainer> &B) { return _FUN(A, Marray<T, Rank_rhs>{ B }); }

    // linsolve A * X = B, by LU (square system) or QR (non-square system, returns lsqr solution)
    template<typename T = double>
    inline Marray<T, 1> linsolve(Marray<T, 2> A, Marray<T, 1> b) noexcept(false)
    {
        const bool sizes_ok{ A.rows() == b.size() };
        if (sizes_ok) {
            if (A.cols() > 0) {

                if (A.rows() == A.cols()) {

                    // square problem, LU solver
                    const auto info{ tr7details::Linear_algebra_helpers<T>::lusolve(b.ptr(), A.ptr(),
                        static_cast<int>(A.rows()), 1) };
                    if (info != 0) {
                        std::cerr << "tr7::linsolve:: Warning, input square matrix may be singular or badly scaled" << std::endl;
                        b = tr7::inf_T<T>;
                    }

                    return b;
                }
                else {

                    // non-square problem, QR solver provides a least-squares solution to
                    // the problem "minimize(|| A * X - B ||)"
                    Marray<T, 1> ret(A.cols());
                    tr7details::Linear_algebra_helpers<T>::qrsolve(ret.ptr(), A.ptr(), b.ptr(),
                        static_cast<int>(A.rows()), static_cast<int>(A.cols()), 1);
                    return ret;
                }
            }
            else {
                return Marray<T, 1>{};
            }
        }
        else {
            std::runtime_error excp("tr7::linsolve: operand dimensions must agree.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    }
    template<typename T = double>
    inline Marray<T, 2> linsolve(Marray<T, 2> A, Marray<T, 2> B) noexcept(false)
    {
        const bool sizes_ok{ A.rows() == B.rows() };
        if (sizes_ok) {
            if (A.cols() > 0) {
                if (A.rows() == A.cols()) {

                    // square problem, LU solver
                    const auto info{ tr7details::Linear_algebra_helpers<T>::lusolve(B.ptr(), A.ptr(),
                        static_cast<int>(A.rows()), static_cast<int>(B.cols())) };
                    if (info != 0) {
                        std::cerr << "tr7::linsolve:: Warning, input square matrix may be singular or badly scaled." << std::endl;
                        B = tr7::inf_T<T>;
                    }

                    return B;
                }
                else {

                    // non-square problem, QR solver provides a least-squares solution to
                    // the problem "minimize(|| A * X - B ||)"
                    Marray<T, 2> ret(A.cols(), B.cols());
                    tr7details::Linear_algebra_helpers<T>::qrsolve(ret.ptr(), A.ptr(), B.ptr(),
                        static_cast<int>(A.rows()), static_cast<int>(A.cols()), static_cast<int>(B.cols()));
                    return ret;
                }
            }
            else {
                return Marray<T, 2>{};
            }
        }
        else {
            std::runtime_error excp("tr7::linsolve: operand dimensions must agree.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    }
    __SLICE_BINARY_SUPPORT(linsolve)

    // least-squares || A * X - B ||, by column-pivoting QR
    template<typename T = double, std::size_t Rank_rhs>
    inline Marray<T, Rank_rhs> lsqr(Marray<T, 2> A, Marray<T, Rank_rhs> B) noexcept(false)
    {
        const auto dB{ B.dims() };
        const bool sizes_ok{ A.rows() == dB[0] };
        if (sizes_ok) {
            if (A.cols() > 0) {
                dB[0] = A.cols();
                const auto Bcols{ Rank_rhs == 1 ? 1 : dB[1] };
                Marray<T, Rank_rhs> ret(dB);
                tr7details::Linear_algebra_helpers<T>::qrsolve(ret.ptr(), A.ptr(), B.ptr(),
                    static_cast<int>(A.rows()), static_cast<int>(A.cols()), static_cast<int>(Bcols));
                return ret;

            }
            else {
                return Marray<T, Rank_rhs>(dB);
            }
        }
        else {
            std::runtime_error excp("tr7::lsqr: operand dimensions must agree.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    }
    __SLICE_BINARY_SUPPORT(lsqr)

    // inverse of a real square matrix, by LU
    template<typename T = double>
    inline Marray<T, 2> inv(Marray<T, 2> A) noexcept(false)
    {
        const auto n{ A.rows() };
        const bool square_ok{ n == A.cols() };
        if (square_ok) {
            if (n != 0) {
                const auto info = tr7details::Linear_algebra_helpers<T>::real_inverse(A.ptr(), static_cast<int>(n));
                if (info != 0) {
                    std::cerr << "tr7::inv:: Warning, input matrix is singular to working precision." << std::endl;
                    A = tr7::inf_T<T>;
                }
                return A;
            }
            else {
                return Marray<T, 2>{};
            }
        }
        else {
            std::runtime_error excp("tr7::inv: input matrix must be square.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

    }
    __UNARY_SLICE_SUPPORT_FIXEDRANK(inv, 2)

    // roots of a polynomial of either complex or real coefficients
    template<typename T = double, typename U = double,
        typename std::enable_if_t<
            std::is_same<U, T>::value ||
            std::is_same<U, std::complex<T>>::value>* = nullptr>
    inline Marray<std::complex<T>, 1> roots(const Marray<U, 1> &p)
    {
        const auto n{ static_cast<int>(p.numel()) };
        const auto n_r{ n - 1 };
        if (n_r < 1) {
            return Marray<std::complex<T>, 1>{};
        }

        Marray<std::complex<T>, 1> ret(n_r);
        int roots_found{ n_r };
        tr7details::Linear_algebra_helpers<T>::roots(ret.ptr(), &roots_found, p.ptr(), n);

        if (roots_found != n_r) {
            if (roots_found >= 1) {
                return ret(range(0, roots_found - 1));
            }
            else {
                return Marray<std::complex<T>, 1>{};
            }
        }
        return ret;

    }
    __UNARY_SLICE_SUPPORT_FIXEDRANK(roots, 1)


    // convolution of two vectors: same as Matlab's "conv", can be used for polynomial multiplication
    template<typename T>
    inline Marray<T, 1> conv(const Marray<T, 1> &u, const Marray<T, 1> &v, std::string shape = "full") noexcept(false)
    {
        const auto n_u = u.size();
        const auto n_v = v.size();

        if ((n_u == 0u) || (n_v == 0u)) {
            std::runtime_error excp("tr7::conv: input Marrays cannot be empty.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        // convert to lower case for case-insensitive comparison
        std::transform(shape.cbegin(), shape.cend(), shape.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

        if (shape == "full") {
            auto w = zeros<T>(n_u + n_v - 1);
            if (n_v > n_u) {
                for (auto k = 0u; k < n_u; ++k) {
                    for (auto j = 0u; j < n_v; ++j) {
                        w[k + j] += u[k] * v[j];
                    }
                }
            }
            else {
                for (auto k = 0u; k < n_v; ++k) {
                    for (auto j = 0u; j < n_u; ++j) {
                        w[k + j] += v[k] * u[j];
                    }
                }
            }
            return w;
        }
        else if (shape == "same") {
            const auto n_v_div2 = n_v >> 1;
            auto w = zeros<T>(n_u);
            for (auto k = 0u; k < n_v_div2; ++k) {
                const auto s = n_v_div2 - k + 1;
                const int n = static_cast<int>(n_u) - static_cast<int>(s);
                for (int j = 0; j <= n; ++j) {
                    w[j] += v[k] * u[s + j - 1];
                }
            }
            for (auto k = n_v_div2; k < n_v; ++k) {
                const auto s = k - n_v_div2;
                const int n = static_cast<int>(n_u) - static_cast<int>(s);
                for (int j = 0; j < n; ++j) {
                    w[s + j] += v[k] * u[j];
                }
            }
            return w;
        }
        else if (shape == "valid") {
            if (n_u >= n_v) {
                const auto n = n_u - n_v;
                auto w = zeros<T>(n + 1);
                for (auto k = 1u; k <= n_v; ++k) {
                    const auto s = n_v - k;
                    for (auto j = 0u; j <= n; ++j) {
                        w[j] += v[k - 1] * u[s + j];
                    }
                }
                return w;
            }
            else {
                return tr7::Marray<T, 1>();
            }
        }
        else {
            std::runtime_error excp("tr7::conv: unknown shape specifier.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

    }


    // TODO:
    // Moore-Penrose inverse (pinv)
    // matrix eigenvalues (eig)
    // matrix exponential (expm)
    // matrix pow (mpow)

        
}


//
// horizontal concatenation operation for Marray<T, 2>
//

#include "tr7/details/marray__horzcat.inc"
namespace tr7
{

    template<typename First, typename...Args>
    inline Marray<typename tr7::get_value_type<First>::type, 2> hcat(const First& first, const Args&...args)
    {
        return tr7details::__horzcat(static_cast<First *>(nullptr), first, args...);
    }

}


//
// reshape function
//

namespace tr7
{

    // reshape: column major
#define __RESHAPE_EXCP std::runtime_error excp("tr7::reshape: in a call to RESHAPE, the number of elements must not change."); \
                       std::cerr << excp.what() << std::endl; throw excp;

    template<typename T, std::size_t Rank, std::size_t Rank_old>
    inline Marray<T, Rank> reshape(const Marray<T, Rank_old> &rhs, const std::array<std::size_t, Rank> &newdims) noexcept(false)
    {
        // call for reshape(m, v.dims())
        const auto newsize{ std::accumulate(newdims.cbegin(), newdims.cend(), static_cast<std::size_t>(1), std::multiplies<std::size_t>()) };
        const bool sizes_ok{ newsize == rhs.size() };
        if (sizes_ok) {
            return Marray<T, Rank>(newdims, static_cast<typename Marray<T, Rank>::container_type>(rhs));
        }
        else {
            __RESHAPE_EXCP
        }
    }
    template<typename T, typename S, std::size_t Rank, std::size_t Rank_old>
    inline Marray<T, Rank> reshape(const Marray<T, Rank_old> &rhs, const S (&newdims)[Rank]) noexcept(false)
    {
        // call for reshape(m, {2, 3}) --> initializer list of size M degenerates into (&arr)[M]
        const auto newsize{ std::accumulate(std::cbegin(newdims), std::cend(newdims), static_cast<std::size_t>(1), std::multiplies<std::size_t>()) };
        const bool sizes_ok{ newsize == rhs.size() };
        if (sizes_ok) {
            typename Marray<T, Rank>::dims_type nd;
            std::copy_n(std::cbegin(newdims), Rank, std::begin(nd));
            return Marray<T, Rank>(nd, static_cast<typename Marray<T, Rank>::container_type>(rhs));
        }
        else {
            __RESHAPE_EXCP
        }
    }

    template<typename T, std::size_t Rank, std::size_t Rank_old, class SomeContainer>
    inline auto reshape(const tr7details::Marray__slice<T, Rank_old, SomeContainer> &rhs, const std::array<std::size_t, Rank> &newdims)
    {
        return reshape(Marray<T, Rank_old>{ rhs }, newdims);
    }
    template<typename T, typename S, std::size_t Rank, std::size_t Rank_old, class SomeContainer>
    inline auto reshape(const tr7details::Marray__slice<T, Rank_old, SomeContainer> &rhs, const S (&newdims)[Rank])
    {
        return reshape(Marray<T, Rank_old>{ rhs }, newdims);
    }


}


//
// "any" and "all" functions
//

namespace tr7
{

    // any, all
#define __ANY(_ENABLE, _TRUECOND) template<typename T = double, std::size_t Rank> \
                                  inline bool any(const Marray<T, Rank> &arg, \
                                           typename std::enable_if_t<_ENABLE<T>::value, T>* = nullptr) \
                                  {    \
                                      for (auto a : arg) { \
                                          if (_TRUECOND) { return true; } \
                                      } return false; \
                                  }
                                 
#define __ALL(_ENABLE, _FALSECOND) template<typename T = double, std::size_t Rank> \
                                   inline bool all(const Marray<T, Rank> &arg, \
                                           typename std::enable_if_t<_ENABLE<T>::value, T>* = nullptr) \
                                   { \
                                       if (arg.size() > 0) { \
                                              for (auto a : arg) { \
                                                  if (_FALSECOND) { return false; } \
                                              } return true; \
                                       } else { return false; } \
                                   }
                                  
    __ANY(!tr7::is_floating_point_or_complex, a != static_cast<T>(0))
    __ANY(tr7::is_floating_point_or_complex, !tr7::eq_fp(a, static_cast<T>(0.)))
    __UNARY_SLICE_SUPPPORT(any)

    __ALL(!tr7::is_floating_point_or_complex, a == static_cast<T>(0))
    __ALL(tr7::is_floating_point_or_complex, tr7::eq_fp(a, static_cast<T>(0.)))
    __UNARY_SLICE_SUPPPORT(all)


}


//
// sort and flip for Marray<T, 1>
//

namespace tr7
{

    template<typename T = double>
    inline Marray<T, 1> sort(Marray<T, 1> arg)
    {
        return arg.sort();
    }
    template<typename T = double, class SomeContainer>
    inline auto sort(const tr7details::Marray__slice<T, 1, SomeContainer> &arg)
    {
        return sort(Marray<T, 1>{ arg });
    }
    template<class Compare, typename T = double>
    inline Marray<T, 1> sort(Marray<T, 1> arg, Compare comp)
    {
        return arg.sort(comp);
    }
    template<class Compare, typename T = double, class SomeContainer>
    inline auto sort(const tr7details::Marray__slice<T, 1, SomeContainer> &arg, Compare comp)
    {
        return sort(Marray<T, 1>{ arg }, comp);
    }

    template<typename T = double>
    inline Marray<T, 1> flip(Marray<T, 1> arg)
    {
        return arg.flip();
    }
    template<typename T = double, class SomeContainer>
    inline auto flip(const tr7details::Marray__slice<T, 1, SomeContainer> &arg)
    {
        return arg.flip();
    }

}


//
// io
//

namespace tr7
{

#define _TR7_MARRAY_SEPARATOR ' '
    template<typename T, std::size_t Rank>
    inline std::ostream &operator<<(std::ostream &os, const Marray<T, Rank> &rhs)
    {
        if (rhs.size() > 0u) {
            for (const auto &r : rhs) {
                os << r << _TR7_MARRAY_SEPARATOR;
            }
        }
        else {
            os << "(empty tr7::Marray)";
        }
        return os;
    }

    template<typename T>
    inline std::ostream &operator<<(std::ostream &os, const Marray<T, 2> &rhs)
    {
        if (rhs.size() > 0u) {
            for (auto i = 0u; i < rhs.rows(); ++i) {
                for (auto j = 0u; j < rhs.cols(); ++j) {
                    os << rhs(i, j) << _TR7_MARRAY_SEPARATOR;
                }
                if (i < rhs.rows() - 1) {
                    os << '\n';
                }
            }
        }
        else {
            os << "(empty tr7::Marray)";
        }
        return os;
    }

    // operator<< for Marray__slice defined as in-class friend to enable ADL

    template<typename T, std::size_t Rank>
    inline std::istream& operator>>(std::istream &is, Marray<T, Rank> &rhs)
    {

        T temp;
        auto count{ 0u };

        while (true) {
            is >> temp;
            if (!is.fail()) {

                if (count < rhs.size()) {
                    rhs(count) = temp;
                }
                else {
                    rhs.push_back(temp);
                }
                ++count;
            }
            else {
                break;
            }
        }
        return is;
    }


}


// macro cleanup
#undef __MATRIX_MATRIX_ACCESS
#undef __MATRIX_MATRIX_ACCESS_DEFN
#undef __MATRIX_MIXED_ACCESS
#undef __MATRIX_MIXED_ACCESS_DEFN
#undef __MATRIX_MIXED2_ACCESS
#undef __MATRIX_MIXED2_ACCESS_DEFN
#undef __MARRAY_MARRAY_COMP_TEMPLATE
#undef __MARRAY_MARRAY_COMP
#undef __MARRAY_MARRAY_COMP_ALT
#undef __MARRAY_SCALAR_COMP
#undef __MARRAY_SCALAR_COMP_ALT
#undef __SCALAR_MARRAY_COMP
#undef __SCALAR_MARRAY_COMP_ALT
#undef __MARRAY_MARRAY_COMP_TEMPLATE_COMPLETE
#undef __BOOLEAN_COMP
#undef __BOOLEAN_COMP_ALT
#undef __UNARY_SLICE_SUPPPORT
#undef __UNARY_MARRAY_FUN
#undef __UNARY_MARRAY_ISFUN
#undef __UNARY_MARRAY_COMPLEX2REAL_FUN
#undef __BINARY_MARRAY_MARRAY_FUN
#undef __BINARY_MARRAY_SCALAR_FUN
#undef __FOWARDED_METHOD
#undef __UNARY_SLICE_SUPPORT_FIXEDRANK
#undef __SLICE_BINARY_SUPPORT
#undef __RESHAPE_EXCP
#undef __ANY
#undef __ALL


// tweak: matrix3x3 was left undefined at the top of this header, we define it now
// that Marray is 100% complete
#include "tr7/base/matrix3x3.h"


#endif

