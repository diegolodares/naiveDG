#ifndef _TR7_SURFACE_VIEW_H_
#define _TR7_SURFACE_VIEW_H_
#pragma once


#include "tr7/marray.h"


//
// View of a matrix stored in column-major order in a sequence container [tr7:Marray || std::vector || std::array || std::deque], 
// through a pair (tr7::range(first_row, last_row, rowstep), tr7::range(first_col, last_col, colstep)) (WHERE last_(�) IS INCLUDED!!).
// It also allows to interchange the axes ("transpose" parameter).
//
// * NOTE : a "surface_view" object ALWAYS MIRRORS the constness of the container it originates from. This is very important
//          to take into account: member functions that modify the contents of the container are defined as non-const 
//          even though they don't modify the "surface_view" object's data members.
//
// * NOTE: "surface_view" objects ONLY OFFER ACCESS BY A PAIR OF INDICES (i, j), THEY DO NOT PROVIDE ITERATORS
//          OR OTHER OPERATIONS.
//
// * NOTE: the "transpose" argument TAKES EFFECT BEFORE THE AXES REVERSIONS (which occur if the specified ranges have a negative step),
//         You should think that, for the view you're creating, if transpose = true you would first interchange the axes, and then 
//         you would perform the reversions on the resulting axes:
//
//                   ^ y (columns)   we want to interchange the axes and then reverse the resulting x-axis         
//                   |                                     ==========>                                       ------> y_view (columns)
//                   |                   make_surface_view(range(1, 0, -1), range(0, 1), true)               |
//                   ----> x  (rows)                                                                         |
//                                                                                                           v x_view (rows)
//
//            (original matrix)                                                                         (viewed matrix)
//
//         So, in linear algebra terms, the transformation is viewed = Ry * Rx * T * original,  where if transposed == true, then 
//         T = [0, 1; 1, 0] (else, T = eye(2)); if we reverse the x-axis, then Rx = [-1, 0; 0, 1] (else, Rx = eye(2)); and if
//         we reverse th y-axis then Ry = [1, 0; 0, -1] (else, Ry = eye(2)).
//
//
// * NOTE: we can also create a tr7::surface_view from a tr7::view object. It works the same as if the tr7::view was a std::vector, for example. 
//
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

    template<class Origin = Marray<double, 2>>
    class surface_view;

    template<class Origin = Marray<double, 2>>
    using const_surface_view = surface_view<const Origin>;


    //
    // helper make functions
    //

    template<class Origin, 
        typename std::enable_if_t<tr7::is_tr7_marray_rank2<typename std::remove_cv<Origin>::type>::value>* = nullptr>
    auto make_surface_view(Origin &v, const range &r_rows, const range &r_cols, bool transpose = false)
    {
        return surface_view<Origin>(v, r_rows, r_cols, transpose);
    }

    template<class Origin,
        typename std::enable_if_t<!tr7::is_tr7_marray_rank2<Origin>::value>* = nullptr>
    auto make_surface_view(Origin &v, std::size_t num_rows_origin, const range &r_rows, const range &r_cols, bool transpose = false)
    {
        return surface_view<Origin>(v, num_rows_origin, r_rows, r_cols, transpose);
    }
    
    template<class Origin,
        typename std::enable_if_t<!tr7::is_tr7_marray_rank2<Origin>::value>* = nullptr>
    auto make_surface_view(const view<Origin> &v, std::size_t num_rows_origin, const range &r_rows, const range &r_cols, bool transpose = false)
    {
        return surface_view<Origin>(v, num_rows_origin, r_rows, r_cols, transpose);
    }

    template<class Origin, 
        typename std::enable_if_t<tr7::is_tr7_marray_rank2<Origin>::value>* = nullptr>
    auto make_const_surface_view(const Origin &v, const range &r_rows, const range &r_cols, bool transpose = false)
    {
        return surface_view<const Origin>(v, r_rows, r_cols, transpose);
    }

    template<class Origin,
        typename std::enable_if_t<!tr7::is_tr7_marray_rank2<Origin>::value>* = nullptr>
    auto make_const_surface_view(const Origin &v, std::size_t num_rows_origin, const range &r_rows, const range &r_cols, bool transpose = false)
    {
        return surface_view<const Origin>(v, num_rows_origin, r_rows, r_cols, transpose);
    }

    template<class Origin,
        typename std::enable_if_t<!tr7::is_tr7_marray_rank2<Origin>::value>* = nullptr>
    auto make_const_surface_view(const view<Origin> &v, std::size_t num_rows_origin, const range &r_rows, const range &r_cols, bool transpose = false)
    {
        return surface_view<const Origin>(v, num_rows_origin, r_rows, r_cols, transpose);
    }


    template<class Origin>
    class surface_view
    {

        // helper type traits
        template<class Container>
        struct get_surface_view_reference { using type = typename std::add_lvalue_reference<typename Container::value_type>::type; };
        template<class Container>
        struct get_surface_view_const_reference { using type = typename std::add_lvalue_reference<const typename Container::value_type>::type; };
        template<class Container>
        struct get_surface_view_reference<const Container> { using type = typename get_surface_view_const_reference<Container>::type; };


        template<class SomeOrigin>
        friend class surface_view;


    public:

        // types
        using value_type = typename Origin::value_type;
        using reference = typename get_surface_view_reference<Origin>::type;
        using const_reference = typename get_surface_view_const_reference<Origin>::type;
        using container_type = typename std::remove_cv<Origin>::type;
        using index_type = typename tr7::range::index_t;
        using step_type = typename tr7::range::step_t;


    private:

        // data members
        Origin * _origin;
        index_type _obegin;
        index_type _ominor;
        index_type _omajor;
        index_type _rows;
        index_type _cols;
        step_type _rowstep;
        step_type _colstep;
        
        

    public:

        surface_view() = default;

        // creation from a tr7::Marray<T, 2> (our matrix type)
        template<typename Or = Origin,
            typename std::enable_if_t<tr7::is_tr7_marray_rank2<typename std::remove_cv<Or>::type>::value>* = nullptr>
        surface_view(Origin &origin, const tr7::range &r_rows, const tr7::range &r_cols, bool transpose = false) :
            _origin{ &origin }
        {
            range(r_rows, r_cols, transpose);
        }
        
        // creation from a container
        template<typename Or = Origin,
            typename std::enable_if_t<!tr7::is_tr7_marray_rank2<typename std::remove_cv<Or>::type>::value>* = nullptr>
        surface_view(Origin &origin, index_type num_rows_origin, const tr7::range &r_rows, const tr7::range &r_cols, bool transpose = false) :
            _origin{ &origin }
        {
            range(num_rows_origin, _origin->size(), r_rows, r_cols, transpose);
        }

        // creation from the view of a container: a slight variation
        template<typename Or = Origin,
            typename std::enable_if_t<!tr7::is_tr7_marray_rank2<typename std::remove_cv<Or>::type>::value>* = nullptr>
        surface_view(const view<Or> &view_of_the_origin, index_type num_rows, const tr7::range &r_rows, const tr7::range &r_cols, bool transpose = false) :
            _origin{ view_of_the_origin.origin() }
        {
            range(num_rows, view_of_the_origin.size(), r_rows, r_cols, transpose);

            // we have to apply the original view's offset and step. Think of it as the result of 
            // concatenating surface_view::operator()(i, j) with view::operator[](pos), i.e.
            // view::operator[](surface_view::operator()(i, j)).
            _obegin = _obegin * view_of_the_origin.step() + view_of_the_origin.index();
            _colstep *= view_of_the_origin.step();
            _rowstep *= view_of_the_origin.step();

        }

        surface_view(const surface_view &other) = default;

        void reset(surface_view other)
        {
            // behaves like a default copy assignment
            std::swap(_origin, other._origin);
            std::swap(_obegin, other._obegin);
            std::swap(_ominor, other._ominor);
            std::swap(_omajor, other._omajor);
            std::swap(_rows, other._rows);
            std::swap(_cols, other._cols);
            std::swap(_rowstep, other._rowstep);
            std::swap(_colstep, other._colstep);
        }


        constexpr const index_type& size() const { return _rows * _cols; }
        constexpr const index_type& index() const { return _obegin; }
        constexpr const index_type& minor_offset() const { return _ominor; }
        constexpr const index_type& major_offset() const { return _omajor; }
        constexpr const index_type& rows() const { return _rows; }
        constexpr const index_type& cols() const { return _cols; }
        constexpr const step_type& rowstep() const { return _rowstep; }
        constexpr const step_type& colstep() const { return _colstep; }
        constexpr Origin* origin() const { return _origin; }


        // element-wise access
        constexpr_ const_reference operator()(index_type pos_row, index_type pos_col) const
        {
            return _origin->operator[](_obegin + pos_row * _rowstep * _ominor + pos_col * _colstep * _omajor);
        }

        constexpr_ reference operator()(index_type pos_row, index_type pos_col)
        {
            return _origin->operator[](_obegin + pos_row * _rowstep * _ominor + pos_col * _colstep * _omajor);
        }

        const_reference at(index_type pos_row, index_type pos_col) const noexcept(false)
        {
            const bool access_ok = (pos_row < _rows) && (pos_col < _cols); // && ((_obegin + pos_row * _rowstep * _ominor + pos_col * _colstep * _omajor) < _origin->size());
            if (access_ok) {
                return this->operator()(pos_row, pos_col);
            }
            else {
                std::runtime_error excp("tr7::surface_view::at: out of bounds.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }
        reference at(index_type pos_row, index_type pos_col)
        {
            return const_cast<reference>(static_cast<const surface_view *>(this)->at(pos_row, pos_col));
        }

        const_reference front() const noexcept(false)
        {
            if (size() > 0) {
                return _origin->operator[](_obegin);
            }
            else {
                std::runtime_error excp("tr7::surface_view::front: out of bounds, the surface_view's size is zero.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
        }
        reference front()
        {
            return const_cast<reference>(static_cast<const surface_view *>(this)->front());
        }

        const_reference back() const noexcept(false)
        {
            if (size() > 0) {
                return this->operator()(_rows - 1, _cols - 1);
            }
            else {
                std::runtime_error excp("tr7::surface_view::back: out of bounds, the surface_view's size is zero.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }
        reference back()
        {
            return const_cast<reference>(static_cast<const surface_view *>(this)->back());
        }


        // io
#define _TR7_SURFACE_VIEW_SEPARATOR ' '
        friend std::ostream &operator<<(std::ostream &os, const surface_view &rhs)
        {
            if ((rhs._rows > 0) && (rhs._cols > 0)) {
                for (auto i = 0u; i < rhs._rows; ++i) {
                    for (auto j = 0u; j < rhs._cols; ++j) {
                        os << rhs(i, j) << _TR7_SURFACE_VIEW_SEPARATOR;
                    }
                    if (i < rhs._rows - 1) {
                        os << '\n';
                    }
                }
            }
            else {
                os << "(empty tr7::surface_view)";
            }
            return os;

        }


    private:

        template<typename Or = Origin,
            typename std::enable_if_t<tr7::is_tr7_marray_rank2<typename std::remove_cv<Or>::type>::value>* = nullptr>
        surface_view& range(const tr7::range &r_rows, const tr7::range &r_cols, bool transpose = false)
        {
            range_impl(r_rows, r_cols, _origin->rows(), _origin->cols(), transpose);
            return *this;
        }


        template<typename Or = Origin,
            typename std::enable_if_t<!tr7::is_tr7_marray_rank2<typename std::remove_cv<Or>::type>::value>* = nullptr>
        surface_view& range(index_type num_rows_origin, index_type origin_size, const tr7::range &r_rows, const tr7::range &r_cols, bool transpose = false) noexcept(false)
        {
            if (origin_size % num_rows_origin != 0u) {
                std::runtime_error excp("tr7::surface_view::range: origin size is not consistent with num_rows parameter.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
            range_impl(r_rows, r_cols, num_rows_origin, origin_size / num_rows_origin, transpose);
            return *this;
        }

        void range_impl(tr7::range r_rows, tr7::range r_cols, index_type num_rows_origin, index_type num_cols_origin, bool transpose)
        {

            if (transpose) {
                check_ranges(r_cols, r_rows, num_rows_origin, num_cols_origin);

                _omajor = 1;
                _ominor = num_rows_origin;

            }
            else {
                check_ranges(r_rows, r_cols, num_rows_origin, num_cols_origin);
                
                _omajor = num_rows_origin;
                _ominor = 1;        

            }
            _obegin = r_rows.first() * _ominor + r_cols.first() * _omajor;

            // set properties
            _rows = r_rows.size();
            _cols = r_cols.size();
            _colstep = r_cols.step();
            _rowstep = r_rows.step();
                        
        }

        void check_ranges(const tr7::range &r_rows, const tr7::range &r_cols, index_type num_rows_origin, index_type num_cols_origin) const noexcept(false)
        {
            if (r_rows.out_of_bounds(num_rows_origin)) {
                std::runtime_error excp("tr7::surface_view::check_ranges: the specified range for the rows is out of bounds.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            if (r_cols.out_of_bounds(num_cols_origin)) {
                std::runtime_error excp("tr7::surface_view::check_ranges: the specified range for the columns is out of bounds.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }


    };



}


// macro cleanup
#undef constexpr_
#undef _TR7_SURFACE_VIEW_SEPARATOR


#endif



