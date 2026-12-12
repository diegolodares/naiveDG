#ifndef _NAIVEDG_LAGRANGE_H_
#define _NAIVEDG_LAGRANGE_H_
#pragma once


#include "env.h"


//
// Defines classes to perform one and two dimensional Lagrange interpolation:
//
//  * Lagrange_interpolant: the 1D interpolant.
//  * Lagrange_interpolant2d: the 2D interpolant.
//
// Additionally, it defines 2 helper classes that are not intended to be directly used:
//
//    * detail::Lagrane_nodal: contains algorithms and data that can be calculated from
//                             the knownledge of just the interpolation nodes.
//    * detail::Lagrane_values: both Lagrange_interpolant and Lagrange_interpolant2d inherit
//                              from it, it manages the storage of the values of the function
//                              we are going to interpolate.
//


namespace naiveDG
{
    namespace detail
    {
        class Lagrange_nodal
        {
            //
            // Encapsulates all Lagrange-1D-interpolation-related algorithms
            // and data that can be calculated without actually knowing the values of what
            // is going to be interpolated.
            //

        public:

            explicit Lagrange_nodal(vector &&nodes_) : _nodes{ check_if_nodes_are_unique(std::forward<vector>(nodes_)) },
                _size{ _nodes.size() },
                _barycentric_weights{ create_barycentric_weights() },
                _derivative_matrix{ create_derivative_matrix() } {}

            // query size (number of nodes) and degree (size - 1)
            constexpr const std::size_t& size() const { return _size; }
            constexpr std::size_t degree() const { return _size > 0 ? _size - 1 : 0; }

            // query nodes and barycentric weights
            constexpr const vector& nodes() const { return _nodes; }
            constexpr const vector& barycentric_weights() const { return _barycentric_weights; }

            // polynomial interpolation matrix
            matrix M(scalar xq) const { return M(vector{ xq }); }
            matrix M(const vector &xq) const;

            // first derivative of the interpolation matrix
            matrix dM(scalar xq) const { return dM(vector{ xq }); }
            matrix dM(const vector &xq) const;

            // polynomial derivative matrix at the nodes
            constexpr const matrix& D() const { return _derivative_matrix; }
            matrix D(std::size_t n) const;


        private:

            const vector _nodes;
            const std::size_t _size;
            const vector _barycentric_weights;
            const matrix _derivative_matrix;

            static vector&& check_if_nodes_are_unique(vector &&nodes_);
            vector create_barycentric_weights() const;
            matrix create_derivative_matrix() const;


        };


        template<typename V>
        class Lagrange_values
        {
            //
            // Encapsulates the storage of the values we are
            // interpolating.
            //

        protected:

            using values_type = V;


            Lagrange_values() = default;

            Lagrange_values(const Lagrange_values &other)
            {
                if (other._values_ptr == &other._values) {
                    values(other._values);
                }
                else {
                    values(other._values_ptr);
                }

            }

            // update values (owning)
            void values(values_type newvalues)
            {
                std::swap(_values, newvalues);
                _values_ptr = &_values;
            }

            // update values (non-owning)
            void values(const values_type *new_extern_values)
            {
                _values.clear();
                _values_ptr = new_extern_values;
            }

            // query values
            const values_type& values() const
            {
                if (_values_ptr) {
                    return *_values_ptr;
                }
                else {
                    std::runtime_error excp("naiveDG::Lagrange_values::values: no values were specified for interpolation.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

            }


        private:

            values_type _values;
            const values_type *_values_ptr{ nullptr };


        };


    }


    template<typename T = scalar>
    class Lagrange_interpolant : detail::Lagrange_values<dynarray<T>>, public detail::Lagrange_nodal
    {
        //
        // An interpolant constructed from a vector of nodes and a
        // vector of values. Values can be specified through a naiveDG::vector
        // instance (which will be owned by the object) or by providing
        // a pointer to a naiveDG::vector owned by someone else. When values get
        // updated (by either of the two mentioned ways), any owned
        // previous ones will be cleared.
        //

        using base_nodal_type = detail::Lagrange_nodal;
        using base_values_type = detail::Lagrange_values<dynarray<T, 1>>;
        using typename base_values_type::values_type;


    public:

        using value_type = T;


        explicit Lagrange_interpolant(vector nodes_) : base_nodal_type(std::move(nodes_)) {}

        Lagrange_interpolant(const vector &nodes_, const dynarray<value_type> &values_) : Lagrange_interpolant(nodes_)
        { values(values_); }

        Lagrange_interpolant(const vector &nodes_, const dynarray<value_type> *extern_values) : Lagrange_interpolant(nodes_)
        { set_values(extern_values); }


        // query and set values
        using base_values_type::values;

        void values(values_type newvalues) { base_values_type::values(newvalues); check_values(); }

        void values(const values_type *new_extern_values) { base_values_type::values(new_extern_values); check_values(); }


        // evaluate
        value_type operator()(scalar xq) const;

        template<typename T_ = value_type,
            typename std::enable_if_t<std::is_arithmetic<T_>::value>* = nullptr>
        dynarray<T_> operator()(const vector &xq) const;  // for numeric values (value_type = scalar, etc... use the interpolation matrix)

        template<typename T_ = value_type,
            typename std::enable_if_t<!std::is_arithmetic<T_>::value>* = nullptr>
        dynarray<T_> operator()(const vector &xq) const;  // for non-numeric values (it is easier not to use the interpolation matrix)


        // evaluate derivative
        value_type d(scalar xq) const;
        dynarray<value_type> d(const vector &xq) const;

        // evaluate second derivative
        value_type d2(scalar xq) const;
        dynarray<value_type> d2(const vector &xq) const;


    private:

        void check_values() const;

        vector::const_iterator check_if_at_node(scalar xq) const;

        value_type d_impl(scalar xq) const;
        value_type d2_impl(scalar xq) const;


    };


    template<typename T = scalar>
    class Lagrange_interpolant2d : detail::Lagrange_values<dynarray<T, 2>>
    {
        //
        // An interpolant constructed from two vectors of nodes (which define
        // a rectangular grid) and a matrix of values ("x" values correspond to the
        // rows of the matrix; "y" values, to its columns). Values can be
        // specified through a naiveDG::matrix instance (which will be owned by
        // the object) or by providing a pointer to a naiveDG::matrix owned by
        // someone else. When values get updated (by either of the two mentioned
        // ways), any owned previous ones will be cleared.
        //
        // NOTE: remember that the interpolation formula in 2d can be written as
        //
        //    * interpolated_values = M_x * values_matrix * transpose(M_y),
        //
        // where M_x and M_y are the standard 1D interpolation matrices along
        // dimensions x and y, respectively.
        //

        using base_values_type = detail::Lagrange_values<dynarray<T, 2>>;
        using typename base_values_type::values_type;


    public:

        using value_type = T;

        explicit Lagrange_interpolant2d(vector nodes_x, vector nodes_y) : lagnodal_x(std::move(nodes_x)), lagnodal_y(std::move(nodes_y)) {}

        Lagrange_interpolant2d(const vector &nodes_x, const vector &nodes_y, const dynarray<value_type, 2> &values_) : Lagrange_interpolant2d(nodes_x, nodes_y)
        { values(values_);  }

        Lagrange_interpolant2d(const vector &nodes_x, const vector &nodes_y, const dynarray<value_type, 2> *extern_values) : Lagrange_interpolant2d(nodes_x, nodes_y)
        { values(extern_values); }


        // query size and degree
        constexpr std::size_t size_x() const { return lagnodal_x.size(); }
        constexpr std::size_t degree_x() const { return lagnodal_x.degree(); }

        constexpr std::size_t size_y() const { return lagnodal_y.size(); }
        constexpr std::size_t degree_y() const { return lagnodal_y.degree(); }

        constexpr std::size_t size() const { return size_x() * size_y(); }
        constexpr std::size_t degree() const { return degree_x() * degree_y(); }

        // query nodes and barycentric weights
        constexpr const vector& nodes_x() const { return lagnodal_x.nodes(); }
        constexpr const vector& barycentric_weights_x() const { return lagnodal_x.barycentric_weights(); }

        constexpr const vector& nodes_y() const { return lagnodal_y.nodes(); }
        constexpr const vector& barycentric_weights_y() const { return lagnodal_y.barycentric_weights(); }

        // query and set values
        using base_values_type::values;

        void values(values_type newvalues) { base_values_type::values(newvalues); check_values(); }

        void values(const values_type *new_extern_values) { base_values_type::values(new_extern_values); check_values(); }


        // evaluate
        value_type operator()(scalar xq, scalar yq) const;

        template<typename T_ = value_type,
            typename std::enable_if_t<std::is_arithmetic<T_>::value>* = nullptr>
        dynarray<T_, 2> operator()(const vector &xbreaks_q, const vector &ybreaks_q) const; // cross-evaluation for numeric values (T = scalar, etc... use interpolation matrices)

        template<typename T_ = value_type,
            typename std::enable_if_t<!std::is_arithmetic<T_>::value>* = nullptr>
        dynarray<T_, 2> operator()(const vector &xbreaks_q, const vector &ybreaks_q) const; // cross-evaluation for non-numeric values (easier not to use interpolation matrices)


        // evaluate for a constant coordinate, returning a vector of values
        dynarray<value_type> operator()(scalar xq, const vector &ybreaks_q) const;
        dynarray<value_type> operator()(const vector &xbreaks_q, scalar yq) const;

        // evaluate partial derivatives
        value_type d_x(scalar xq, scalar yq) const;
        dynarray<T, 2> d_x(const vector &xbreaks_q, const vector &ybreaks_q) const; // cross-evaluation

        value_type d_y(scalar xq, scalar yq) const;
        dynarray<value_type, 2> d_y(const vector &xbreaks_q, const vector &ybreaks_q) const; // cross-evaluation

        // evaluate second partial derivatives
        value_type d2_x(scalar xq, scalar yq) const;
        dynarray<value_type, 2> d2_x(const vector &xbreaks_q, const vector &ybreaks_q) const; // cross-evaluation

        value_type d2_y(scalar xq, scalar yq) const;
        dynarray<value_type, 2> d2_y(const vector &xbreaks_q, const vector &ybreaks_q) const; // cross-evaluation

        value_type d_xy(scalar xq, scalar yq) const;
        dynarray<value_type, 2> d_xy(const vector &xbreaks_q, const vector &ybreaks_q) const; // cross-evaluation

        // polynomial interpolation matrices: the 2D interpolation formula is
        //    * interp = M_x * values * M_y.t()
        matrix M_x(scalar xq) const { return lagnodal_x.M(xq); }
        matrix M_x(const vector &xq) const { return lagnodal_x.M(xq); }

        matrix M_y(scalar yq) const { return lagnodal_y.M(yq); }
        matrix M_y(const vector &yq) const { return lagnodal_y.M(yq); }

        // first derivative of the interpolation matrices: the 2D partial derivative formulas are
        //    * dinterp_dx = dM_x * values * M_y.t()
        //    * dinterp_dy = M_x * values * dM_y.t()
        matrix dM_x(scalar xq) const { return lagnodal_x.dM(xq); }
        matrix dM_x(const vector &xq) const { return lagnodal_x.dM(xq); }

        matrix dM_y(scalar yq) const { return lagnodal_y.dM(yq); }
        matrix dM_y(const vector &yq) const { return lagnodal_y.dM(yq); }

        // polynomial derivative matrices at the nodes: the 2D partial derivative formulas (at the nodes) are
        //    * dvalues_dx = D_x * values
        //    * dvalues_dy = values * D_y.t()
        constexpr const matrix& D_x() const { return lagnodal_x.D(); }
        matrix D_x(std::size_t n) const { return lagnodal_x.D(n); } // returns the n-th derivative matrix

        constexpr const matrix& D_y() const { return lagnodal_y.D(); }
        matrix D_y(std::size_t n) const { return lagnodal_y.D(n); } // returns the n-th derivative matrix


    private:

        const detail::Lagrange_nodal lagnodal_x;
        const detail::Lagrange_nodal lagnodal_y;


        void check_values() const;


        std::tuple<vector::const_iterator, vector::const_iterator> check_if_at_node(scalar xq, scalar yq) const;


        value_type d_x_impl(scalar xq, scalar yq) const;
        value_type d_y_impl(scalar xq, scalar yq) const;

        value_type d2_x_impl(scalar xq, scalar yq) const;
        value_type d2_y_impl(scalar xq, scalar yq) const;
        value_type d_xy_impl(scalar xq, scalar yq) const;

    };


    //
    // Lagrange_nodal impl
    //

    namespace detail
    {

        inline matrix Lagrange_nodal::M(const vector &xq) const
        {
            // returns the interpolation matrix at the queried points xq
            const auto rows = xq.size();
            matrix ret{ zeros<scalar>(rows, _size) };

            for (auto i = 0u; i < rows; ++i) {
                auto row_has_match = false;
                for (auto j = 0u; j < _size; ++j) {
                    if (eq_fp(_nodes[j], xq[i])) {
                        row_has_match = true;
                        ret(i, j) = 1.;
                        break;
                    }
                }
                if (!row_has_match) {
                    auto den = static_cast<scalar>(0.);
                    for (auto j = 0u; j < _size; ++j) {
                        const auto t = _barycentric_weights[j] / (xq[i] - _nodes[j]);
                        ret(i, j) = t;
                        den += t;
                    }
                    for (auto j = 0u; j < _size; ++j) {
                        ret(i, j) /= den;
                    }
                }
            }
            return ret;

        }

        inline matrix Lagrange_nodal::dM(const vector &xq) const
        {
            // returns the first derivative of the interpolation matrix at the queried points xq
            const auto rows = xq.size();
            matrix ret{ zeros<scalar>(rows, _size) };

            for (auto j = 0u; j < _size; ++j) {
                for (auto i = 0u; i < rows; ++i) {
                    const auto &x = xq[i];

                    // calculate derivative of each polynomial l_j at point x_i
                    auto &der = ret(i, j);
                    for (auto s = 0u; s < _size; ++s) {
                        if (s == j) {
                            continue;
                        }
                        scalar poly = 1.;
                        for (auto m = 0u; m < _size; ++m) {
                            if ((m == s) || (m == j)) {
                                continue;
                            }
                            poly *= (x - _nodes[m]) / (_nodes[j] - _nodes[m]);
                        }
                        der += poly / (_nodes[j] - _nodes[s]);
                    }
                }
            }

            return ret;

        }

        inline matrix Lagrange_nodal::D(std::size_t n) const
        {
            // returns the n-th derivative matrix (at the nodes)

            if (n >= 2u) {
                // derivative matrix of order >= 2
                auto _dnmat = _derivative_matrix;

                for (auto k = 2u; k <= n; ++k) {

                    // diagonal elements by the negative sum trick
                    for (auto i = 0u; i < _size; ++i) {
                        const auto val = _dnmat(i, i) / _barycentric_weights[i];
                        _dnmat(i, i) = 0.;
                        for (auto j = 0u; j < i; ++j) {
                            _dnmat(i, j) = k / (_nodes[i] - _nodes[j]) * (_barycentric_weights[j] * val - _dnmat(i, j));
                            _dnmat(i, i) -= _dnmat(i, j);
                        }
                        for (auto j = i + 1; j < _size; ++j) {
                            _dnmat(i, j) = k / (_nodes[i] - _nodes[j]) * (_barycentric_weights[j] * val - _dnmat(i, j));
                            _dnmat(i, i) -= _dnmat(i, j);
                        }
                    }

                }

                return _dnmat;
            }
            else if (n == 1u) {
                return _derivative_matrix;
            }
            else {
                std::runtime_error excp("Lagrange_nodal::D: invalid derivative order.");
                std::cerr << excp.what() << '\n';
                throw excp;
            }

        }

        inline vector Lagrange_nodal::create_barycentric_weights() const
        {
            //
            // Returns the barycentric weights for Lagrange interpolation.
            // These can be directly calculated from the nodes.
            //

            auto barycentric_weights_{ ones<scalar>(_size) };
            for (auto j = 0u; j < _size; ++j) {
                for (auto k = j + 1; k < _size; ++k) {
                    const auto Dx = _nodes[j] - _nodes[k];
                    barycentric_weights_[j] *= Dx;
                    barycentric_weights_[k] *= -Dx;
                }
            }
            for (auto &&w : barycentric_weights_) {
                w = 1. / w;
            }
            return barycentric_weights_;
        }

        inline matrix Lagrange_nodal::create_derivative_matrix() const
        {
            //
            // Returns the derivative matrix of the Lagrange interpolant (which
            // can be used to calculate the first derivative at the nodes).
            // It can be directly calculated from the nodes and the barycentric
            // weights. Its diagonal elements are obtained by the negative
            // sum trick.
            //

            auto derivative_matrix_ = zeros<scalar>(_size, _size);
            for (auto i = 0u; i < _size; ++i) {
                for (auto j = 0u; j < i; ++j) {
                    derivative_matrix_(i, j) = _barycentric_weights[j] / _barycentric_weights[i] / (_nodes[i] - _nodes[j]);
                    derivative_matrix_(i, i) -= derivative_matrix_(i, j); // negative sum trick
                }
                for (auto j = i + 1; j < _size; ++j) {
                    derivative_matrix_(i, j) = _barycentric_weights[j] / _barycentric_weights[i] / (_nodes[i] - _nodes[j]);
                    derivative_matrix_(i, i) -= derivative_matrix_(i, j); // negative sum trick
                }
            }
            return derivative_matrix_;
        }

        inline vector&& Lagrange_nodal::check_if_nodes_are_unique(vector &&nodes_)
        {
            // ensures that all nodes are different. throws if not.
            auto i = 1u;
            for (auto n : nodes_) {
                if (std::find_if(std::next(nodes_.cbegin(), i), nodes_.cend(), [n](scalar node) -> bool { return eq_fp(node, n); }) != nodes_.cend()) {
                    std::runtime_error excp("naiveDG::Lagrange_nodal::Lagrange_nodal: all nodes must be different.");
                    std::cerr << excp.what() << '\n';
                    throw excp;
                }
                ++i;
            }
            return std::forward<vector>(nodes_);
        }


    }


    //
    // Lagrange_interpolant impl
    //

    template<typename T>
    auto Lagrange_interpolant<T>::operator()(scalar xq) const -> value_type
    {
        const auto &vals = values();

        const auto node = check_if_at_node(xq);

        if (node == nodes().cend()) {
            auto num = value_type(0.);
            auto den = static_cast<scalar>(0.);
            for (auto i = 0u; i < size(); ++i) {
                const auto Dx = xq - nodes()[i];
                const auto t = barycentric_weights()[i] / Dx;
                num += vals[i] * t;
                den += t;
            }
            return num / den;
        }
        else {
            const std::size_t pos = std::distance(nodes().cbegin(), node);
            return vals[pos];
        }

    }

    template<typename T>
    template<typename T_,
        typename std::enable_if_t<std::is_arithmetic<T_>::value>*>
    dynarray<T_> Lagrange_interpolant<T>::operator()(const vector &xq) const
    {
        // evaluation for numeric values (value_type = scalar, etc)
        return M(xq) * values();
    }

    template<typename T>
    template<typename T_,
        typename std::enable_if_t<!std::is_arithmetic<T_>::value>*>
    dynarray<T_> Lagrange_interpolant<T>::operator()(const vector &xq) const
    {
        // evaluation for non-numeric values
        dynarray<T> ret(xq.size());
        auto x = xq.cbegin();
        for (auto &&r : ret) {
            r = this->operator()(*x);
            ++x;
        }
        return ret;
    }


    template<typename T>
    auto Lagrange_interpolant<T>::d(scalar xq) const -> value_type
    {
        return d_impl(xq);
    }

    template<typename T>
    auto Lagrange_interpolant<T>::d(const vector &xq) const -> dynarray<value_type>
    {
        dynarray<value_type> ret(xq.size());
        auto x = xq.cbegin();
        for (auto &&r : ret) {
            r = d_impl(*x);
            ++x;
        }
        return ret;

    }

    template<typename T>
    auto Lagrange_interpolant<T>::d_impl(scalar xq) const -> value_type
    {
        const auto &vals = values();

        const auto node = check_if_at_node(xq);

        if (node == nodes().cend()) {
            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto fac = static_cast<scalar>(0.);
            auto den = static_cast<scalar>(0.);

            for (auto i = 0u; i < size(); ++i) {
                const auto invDx = 1. / (xq - nodes()[i]);
                const auto t = barycentric_weights()[i] * invDx;
                const auto dt = t * invDx;
                num_a += vals[i] * t;
                num_b += vals[i] * dt;
                den += t;
                fac += dt;
            }
            return (num_a * (fac / den) - num_b) / den;

        }
        else {
            const std::size_t pos = std::distance(nodes().cbegin(), node);

            auto num = value_type(0.);
            auto fac = static_cast<scalar>(0.);

            for (auto i = 0u; i < pos; ++i) {
                const auto Dx = xq - nodes()[i];
                const auto t = barycentric_weights()[i] / Dx;
                num += t * vals[i];
                fac += t;
            }
            for (auto i = pos + 1; i < size(); ++i) {
                const auto Dx = xq - nodes()[i];
                const auto t = barycentric_weights()[i] / Dx;
                num += t * vals[i];
                fac += t;
            }
            return (num - fac * vals[pos]) / barycentric_weights()[pos];

        }

    }

    template<typename T>
    auto Lagrange_interpolant<T>::d2(scalar xq) const -> value_type
    {
        return d2_impl(xq);
    }

    template<typename T>
    auto Lagrange_interpolant<T>::d2(const vector &xq) const -> dynarray<value_type>
    {
        dynarray<value_type> ret(xq.size());
        auto x = xq.cbegin();
        for (auto &&r : ret) {
            r = d2_impl(*x);
            ++x;
        }
        return ret;

    }

    template<typename T>
    auto Lagrange_interpolant<T>::d2_impl(scalar xq) const -> value_type
    {
        const auto &vals = values();

        const auto node = check_if_at_node(xq);

        if (node == nodes().cend()) {
            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto num_c = value_type(0.);
            auto s = static_cast<scalar>(0.);
            auto sigma = static_cast<scalar>(0.);
            auto delta = static_cast<scalar>(0.);

            for (auto i = 0u; i < size(); ++i) {
                const auto invDx = 1. / (xq - nodes()[i]);
                const auto t = barycentric_weights()[i] * invDx;
                const auto dt = t * invDx;
                const auto ddt = dt * invDx;

                num_a += vals[i] * t;
                num_b += vals[i] * dt;
                num_c += vals[i] * ddt;
                s += t;
                sigma += dt;
                delta += ddt;

            }
            const auto invs = 1. / s;
            const auto ss = sigma * invs;
            const auto fac_c = 2. * invs;
            const auto fac_b = fac_c * ss;
            const auto fac_a = fac_c * (sigma * ss - delta) * invs;

            return fac_a * num_a - fac_b * num_b + fac_c * num_c;

        }
        else {
            const std::size_t pos = std::distance(nodes().cbegin(), node);

            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto s = static_cast<scalar>(0.);
            auto sigma = static_cast<scalar>(0.);

            for (auto i = 0u; i < pos; ++i) {
                const auto invDx = 1. / (xq - nodes()[i]);
                const auto t = barycentric_weights()[i] * invDx;
                const auto dt = t * invDx;

                num_a += vals[i] * t;
                num_b += vals[i] * dt;
                s += t;
                sigma += dt;

            }
            for (auto i = pos + 1; i < size(); ++i) {
                const auto invDx = 1. / (xq - nodes()[i]);
                const auto t = barycentric_weights()[i] * invDx;
                const auto dt = t * invDx;

                num_a += vals[i] * t;
                num_b += vals[i] * dt;
                s += t;
                sigma += dt;

            }
            const auto invw = 1. / barycentric_weights()[pos];
            const auto sinvw = s * invw;
            const auto fac_b = 2. * invw;
            const auto fac_a = fac_b * sinvw;
            const auto fac = fac_b * (sigma + s * sinvw);

            return fac * vals[pos] - fac_a * num_a - fac_b * num_b;

        }

    }


    template<typename T>
    vector::const_iterator Lagrange_interpolant<T>::check_if_at_node(scalar xq) const
    {
        return std::find_if(nodes().cbegin(), nodes().cend(), [xq](scalar node) -> bool { return eq_fp<scalar>(node, xq); });
    }

    template<typename T>
    void Lagrange_interpolant<T>::check_values() const
    {
        // ensure sizes
        if (size() != values().size()) {
            std::runtime_error excp("naiveDG::Lagrange_interpolant::safe_values: values and nodes vectors must be the same size.");
            std::cerr << excp.what() << '\n';
            throw excp;
        }
    }


    //
    // Lagrange_interpolant2d impl
    //

    template<typename T>
    auto Lagrange_interpolant2d<T>::operator()(scalar xq, scalar yq) const -> value_type
    {
        const auto &vals = values();

        const auto nodes = check_if_at_node(xq, yq);
        const auto at_x_node{ std::get<0>(nodes) != nodes_x().cend() };
        const auto at_y_node{ std::get<1>(nodes) != nodes_y().cend() };

        if (!at_x_node && !at_y_node) {
            auto num = value_type(0.);
            auto den = static_cast<scalar>(0.);

            for (auto j = 0u; j < size_y(); ++j) {
                const auto Dy = yq - nodes_y()[j];
                const auto t_y = barycentric_weights_y()[j] / Dy;

                for (auto i = 0u; i < size_x(); ++i) {
                    const auto Dx = xq - nodes_x()[i];
                    const auto t_x = barycentric_weights_x()[i] / Dx;

                    const auto t = t_y * t_x;
                    num += t * vals(i, j);
                    den += t;
                }
            }
            return num / den;

        }
        else if (at_x_node && !at_y_node) {
            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));

            auto num = value_type(0.);
            auto den = static_cast<scalar>(0.);
            for (auto j = 0u; j < size_y(); ++j) {
                const auto Dy = yq - nodes_y()[j];
                const auto t = barycentric_weights_y()[j] / Dy;
                num += t * vals(pos_x, j);
                den += t;
            }
            return num / den;

        }
        else  if (at_y_node && !at_x_node) {
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));

            auto num = value_type(0.);
            auto den = static_cast<scalar>(0.);
            for (auto i = 0u; i < size_x(); ++i) {
                const auto Dx = xq - nodes_x()[i];
                const auto t = barycentric_weights_x()[i] / Dx;
                num += t * vals(i, pos_y);
                den += t;
            }
            return num / den;

        }
        else {
            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));

            return vals(pos_x, pos_y);
        }

    }

    template<typename T>
    template<typename T_,
        typename std::enable_if_t<std::is_arithmetic<T_>::value>*>
    dynarray<T_, 2> Lagrange_interpolant2d<T>::operator()(const vector &xbreaks_q, const vector &ybreaks_q) const
    {
        // evaluation for numeric values (value_type = scalar, etc)
        return M_x(xbreaks_q) * values() * M_y(ybreaks_q).t();
    }

    template<typename T>
    template<typename T_,
        typename std::enable_if_t<!std::is_arithmetic<T_>::value>*>
    dynarray<T_, 2> Lagrange_interpolant2d<T>::operator()(const vector &xbreaks_q, const vector &ybreaks_q) const
    {
        // evaluation for non-numeric values
        dynarray<T_, 2> ret(xbreaks_q.size(), ybreaks_q.size());
        auto r = ret.begin();
        for (auto y : ybreaks_q) {
            for (auto x : xbreaks_q) {
                *r = this->operator()(x, y);
                ++r;
            }
        }
        return ret;
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::operator()(scalar xq, const vector &ybreaks_q) const -> dynarray<value_type>
    {
        return dynarray<value_type>{ this->operator()(vector{ xq }, ybreaks_q) };
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::operator()(const vector &xbreaks_q, scalar yq) const -> dynarray<value_type>
    {
        return dynarray<value_type>{ this->operator()(xbreaks_q, vector{ yq }) };
    }


    template<typename T>
    auto Lagrange_interpolant2d<T>::d_x(scalar xq, scalar yq) const -> value_type
    {
        return d_x_impl(xq, yq);
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d_x(const vector &xbreaks_q, const vector &ybreaks_q) const -> dynarray<value_type, 2>
    {
        dynarray<value_type, 2> ret(xbreaks_q.size(), ybreaks_q.size());
        auto r = ret.begin();
        for (auto y : ybreaks_q) {
            for (auto x : xbreaks_q) {
                *r = d_x_impl(x, y);
                ++r;
            }
        }
        return ret;
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d_y(scalar xq, scalar yq) const -> value_type
    {
        return d_y_impl(xq, yq);
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d_y(const vector &xbreaks_q, const vector &ybreaks_q) const -> dynarray<value_type, 2>
    {
        dynarray<value_type, 2> ret(xbreaks_q.size(), ybreaks_q.size());
        auto r = ret.begin();
        for (auto y : ybreaks_q) {
            for (auto x : xbreaks_q) {
                *r = d_y_impl(x, y);
                ++r;
            }
        }
        return ret;
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d_x_impl(scalar xq, scalar yq) const -> value_type
    {
        const auto &vals = values();

        const auto nodes = check_if_at_node(xq, yq);
        const auto at_x_node{ std::get<0>(nodes) != nodes_x().cend() };
        const auto at_y_node{ std::get<1>(nodes) != nodes_y().cend() };

        if (!at_x_node && !at_y_node) {
            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto s_x = static_cast<scalar>(0.);
            auto sigma_x = static_cast<scalar>(0.);
            auto s = static_cast<scalar>(0.);

            for (auto i = 0u; i < size_x(); ++i) {
                const auto invDx = 1. / (xq - nodes_x()[i]);
                const auto t_x = barycentric_weights_x()[i] * invDx;
                const auto dt_x = t_x * invDx;

                s_x += t_x;
                sigma_x += dt_x;

                for (auto j = 0u; j < size_y(); ++j) {
                    const auto Dy = yq - nodes_y()[j];
                    const auto t_y = barycentric_weights_y()[j] / Dy;

                    const auto t = t_y * t_x;

                    num_a += t * vals(i, j);
                    num_b += (t_y * dt_x) * vals(i, j);
                    s += t;
                }
            }

            return (num_a * (sigma_x / s_x) - num_b) / s;

        }
        else if (at_x_node && !at_y_node) {
            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));

            auto num = value_type(0.);
            auto den = static_cast<scalar>(0.);

            for (auto j = 0u; j < size_y(); ++j) {
                const auto Dy = yq - nodes_y()[j];
                const auto t_y = barycentric_weights_y()[j] / Dy;

                den += t_y;

                for (auto i = 0u; i < pos_x; ++i) {
                    const auto Dx = xq - nodes_x()[i];
                    const auto t_x = barycentric_weights_x()[i] / Dx;

                    const auto t = t_x * t_y;
                    num += t * (vals(i, j) - vals(pos_x, j));

                }
                for (auto i = pos_x + 1; i < size_x(); ++i) {
                    const auto Dx = xq - nodes_x()[i];
                    const auto t_x = barycentric_weights_x()[i] / Dx;

                    const auto t = t_x * t_y;
                    num += t * (vals(i, j) - vals(pos_x, j));
                }

            }
            return num * (1. / den / barycentric_weights_x()[pos_x]);

        }
        else if (at_y_node && !at_x_node) {
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));

            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto fac = static_cast<scalar>(0.);
            auto den = static_cast<scalar>(0.);

            for (auto i = 0u; i < size_x(); ++i) {
                const auto invDx = 1. / (xq - nodes_x()[i]);
                const auto t = barycentric_weights_x()[i] * invDx;
                const auto dt = t * invDx;
                num_a += vals(i, pos_y) * t;
                num_b += vals(i, pos_y) * dt;
                den += t;
                fac += dt;
            }
            return (num_a * (fac / den) - num_b) / den;

        }
        else {
            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));

            auto num = value_type(0.);
            auto fac = static_cast<scalar>(0.);

            for (auto i = 0u; i < pos_x; ++i) {
                const auto Dx = xq - nodes_x()[i];
                const auto t = barycentric_weights_x()[i] / Dx;
                num += t * vals(i, pos_y);
                fac += t;
            }
            for (auto i = pos_x + 1; i < size_x(); ++i) {
                const auto Dx = xq - nodes_x()[i];
                const auto t = barycentric_weights_x()[i] / Dx;
                num += t * vals(i, pos_y);
                fac += t;
            }
            return (num - fac * vals(pos_x, pos_y)) / barycentric_weights_x()[pos_x];

        }

    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d_y_impl(scalar xq, scalar yq) const -> value_type
    {
        const auto &vals = values();

        const auto nodes = check_if_at_node(xq, yq);
        const auto at_x_node{ std::get<0>(nodes) != nodes_x().cend() };
        const auto at_y_node{ std::get<1>(nodes) != nodes_y().cend() };

        if (!at_y_node && !at_x_node) {
            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto s_y = static_cast<scalar>(0.);
            auto sigma_y = static_cast<scalar>(0.);
            auto s = static_cast<scalar>(0.);

            for (auto j = 0u; j < size_y(); ++j) {
                const auto invDy = 1. / (yq - nodes_y()[j]);
                const auto t_y = barycentric_weights_y()[j] * invDy;
                const auto dt_y = t_y * invDy;

                s_y += t_y;
                sigma_y += dt_y;

                for (auto i = 0u; i < size_x(); ++i) {
                    const auto Dx = xq - nodes_x()[i];
                    const auto t_x = barycentric_weights_x()[i] / Dx;

                    const auto t = t_x * t_y;

                    num_a += t * vals(i, j);
                    num_b += (t_x * dt_y) * vals(i, j);
                    s += t;
                }
            }

            return (num_a * (sigma_y / s_y) - num_b) / s;

        }
        else if (at_y_node && !at_x_node) {
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));

            auto num = value_type(0.);
            auto den = static_cast<scalar>(0.);

            for (auto i = 0u; i < size_x(); ++i) {
                const auto Dx = xq - nodes_x()[i];
                const auto t_x = barycentric_weights_x()[i] / Dx;

                den += t_x;

                for (auto j = 0u; j < pos_y; ++j) {
                    const auto Dy = yq - nodes_y()[j];
                    const auto t_y = barycentric_weights_y()[j] / Dy;

                    const auto t = t_y * t_x;
                    num += t * (vals(i, j) - vals(i, pos_y));

                }
                for (auto j = pos_y + 1; j < size_y(); ++j) {
                    const auto Dy = yq - nodes_y()[j];
                    const auto t_y = barycentric_weights_y()[j] / Dy;

                    const auto t = t_y * t_x;
                    num += t * (vals(i, j) - vals(i, pos_y));
                }

            }
            return num * (1. / den / barycentric_weights_y()[pos_y]);

        }
        else if (at_x_node && !at_y_node) {
            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));

            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto fac = static_cast<scalar>(0.);
            auto den = static_cast<scalar>(0.);

            for (auto j = 0u; j < size_y(); ++j) {
                const auto invDy = 1. / (yq - nodes_y()[j]);
                const auto t = barycentric_weights_y()[j] * invDy;
                const auto dt = t * invDy;
                num_a += vals(pos_x, j) * t;
                num_b += vals(pos_x, j) * dt;
                den += t;
                fac += dt;
            }
            return (num_a * (fac / den) - num_b) / den;

        }
        else {
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));
            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));

            auto num = value_type(0.);
            auto fac = static_cast<scalar>(0.);

            for (auto j = 0u; j < pos_y; ++j) {
                const auto Dy = yq - nodes_y()[j];
                const auto t = barycentric_weights_y()[j] / Dy;
                num += t * vals(pos_x, j);
                fac += t;
            }
            for (auto j = pos_y + 1; j < size_y(); ++j) {
                const auto Dy = yq - nodes_y()[j];
                const auto t = barycentric_weights_y()[j] / Dy;
                num += t * vals(pos_x, j);
                fac += t;
            }
            return (num - fac * vals(pos_x, pos_y)) / barycentric_weights_y()[pos_y];

        }

    }


    template<typename T>
    auto Lagrange_interpolant2d<T>::d2_x(scalar xq, scalar yq) const -> value_type
    {
        return d2_x_impl(xq, yq);
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d2_x(const vector &xbreaks_q, const vector &ybreaks_q) const -> dynarray<value_type, 2>
    {
        dynarray<value_type, 2> ret(xbreaks_q.size(), ybreaks_q.size());
        auto r = ret.begin();
        for (auto y : ybreaks_q) {
            for (auto x : xbreaks_q) {
                *r = d2_x_impl(x, y);
                ++r;
            }
        }
        return ret;
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d2_y(scalar xq, scalar yq) const -> value_type
    {
        return d2_y_impl(xq, yq);
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d2_y(const vector &xbreaks_q, const vector &ybreaks_q) const -> dynarray<value_type, 2>
    {
        dynarray<value_type, 2> ret(xbreaks_q.size(), ybreaks_q.size());
        auto r = ret.begin();
        for (auto y : ybreaks_q) {
            for (auto x : xbreaks_q) {
                *r = d2_y_impl(x, y);
                ++r;
            }
        }
        return ret;
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d_xy(scalar xq, scalar yq) const -> value_type
    {
        return d_xy_impl(xq, yq);
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d_xy(const vector &xbreaks_q, const vector &ybreaks_q) const -> dynarray<value_type, 2>
    {
        dynarray<value_type, 2> ret(xbreaks_q.size(), ybreaks_q.size());
        auto r = ret.begin();
        for (auto y : ybreaks_q) {
            for (auto x : xbreaks_q) {
                *r = d_xy_impl(x, y);
                ++r;
            }
        }
        return ret;
    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d2_x_impl(scalar xq, scalar yq) const -> value_type
    {
        const auto &vals = values();

        const auto nodes = check_if_at_node(xq, yq);
        const auto at_x_node{ std::get<0>(nodes) != nodes_x().cend() };
        const auto at_y_node{ std::get<1>(nodes) != nodes_y().cend() };

        if (!at_x_node && !at_y_node) {
            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto num_c = value_type(0.);
            auto s_x = static_cast<scalar>(0.);
            auto sigma_x = static_cast<scalar>(0.);
            auto delta_x = static_cast<scalar>(0.);
            auto s = static_cast<scalar>(0.);

            for (auto i = 0u; i < size_x(); ++i) {
                const auto invDx = 1. / (xq - nodes_x()[i]);
                const auto t_x = barycentric_weights_x()[i] * invDx;
                const auto dt_x = t_x * invDx;
                const auto ddt_x = dt_x * invDx;

                s_x += t_x;
                sigma_x += dt_x;
                delta_x += ddt_x;

                for (auto j = 0u; j < size_y(); ++j) {
                    const auto Dy = yq - nodes_y()[j];
                    const auto t_y = barycentric_weights_y()[j] / Dy;

                    const auto t = t_y * t_x;

                    num_a += t * vals(i, j);
                    num_b += (t_y * dt_x) * vals(i, j);
                    num_c += (t_y * ddt_x) * vals(i, j);
                    s += t;
                }
            }
            const auto invs_x = 1. / s_x;
            const auto fac_b = sigma_x * invs_x;
            const auto fac_a = (sigma_x * fac_b - delta_x) * invs_x;

            return 2. * (fac_a * num_a - fac_b * num_b + num_c) / s;

        }
        else if (at_x_node && !at_y_node) {
            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));

            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto den = static_cast<scalar>(0.);
            auto s = static_cast<scalar>(0.);

            for (auto j = 0u; j < size_y(); ++j) {
                const auto Dy = yq - nodes_y()[j];
                const auto t_y = barycentric_weights_y()[j] / Dy;

                den += t_y;

                for (auto i = 0u; i < pos_x; ++i) {
                    const auto invDx = 1. / (xq - nodes_x()[i]);
                    const auto t = barycentric_weights_x()[i] * invDx * t_y;
                    const auto dt = t * invDx;
                    const auto df = vals(pos_x, j) - vals(i, j);

                    num_a += df * dt;
                    num_b += df * t;

                }
                for (auto i = pos_x + 1; i < size_x(); ++i) {
                    const auto invDx = 1. / (xq - nodes_x()[i]);
                    const auto t = barycentric_weights_x()[i] * invDx * t_y;
                    const auto dt = t * invDx;
                    const auto df = vals(pos_x, j) - vals(i, j);

                    num_a += df * dt;
                    num_b += df * t;

                }

            }

            for (auto i = 0u; i < pos_x; ++i) {
                const auto invDx = 1. / (xq - nodes_x()[i]);
                const auto t = barycentric_weights_x()[i] * invDx;
                s += t;
            }
            for (auto i = pos_x + 1; i < size_x(); ++i) {
                const auto invDx = 1. / (xq - nodes_x()[i]);
                const auto t = barycentric_weights_x()[i] * invDx;
                s += t;
            }

            const auto invw = 1 / barycentric_weights_x()[pos_x];
            return 2 * invw * (num_a + (s * invw) * num_b) / den;

        }
        else if (at_y_node && !at_x_node) {
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));

            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto num_c = value_type(0.);
            auto s = static_cast<scalar>(0.);
            auto sigma = static_cast<scalar>(0.);
            auto delta = static_cast<scalar>(0.);

            for (auto i = 0u; i < size_x(); ++i) {
                const auto invDx = 1. / (xq - nodes_x()[i]);
                const auto t = barycentric_weights_x()[i] * invDx;
                const auto dt = t * invDx;
                const auto ddt = dt * invDx;

                num_a += vals(i, pos_y) * t;
                num_b += vals(i, pos_y) * dt;
                num_c += vals(i, pos_y) * ddt;
                s += t;
                sigma += dt;
                delta += ddt;

            }
            const auto invs = 1. / s;
            const auto ss = sigma * invs;
            const auto fac_c = 2. * invs;
            const auto fac_b = fac_c * ss;
            const auto fac_a = fac_c * (sigma * ss - delta) * invs;

            return fac_a * num_a - fac_b * num_b + fac_c * num_c;

        }
        else {
            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));

            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto s = static_cast<scalar>(0.);
            auto sigma = static_cast<scalar>(0.);

            for (auto i = 0u; i < pos_x; ++i) {
                const auto invDx = 1. / (xq - nodes_x()[i]);
                const auto t = barycentric_weights_x()[i] * invDx;
                const auto dt = t * invDx;

                num_a += vals(i, pos_y) * t;
                num_b += vals(i, pos_y) * dt;
                s += t;
                sigma += dt;

            }
            for (auto i = pos_x + 1; i < size_x(); ++i) {
                const auto invDx = 1. / (xq - nodes_x()[i]);
                const auto t = barycentric_weights_x()[i] * invDx;
                const auto dt = t * invDx;

                num_a += vals(i, pos_y) * t;
                num_b += vals(i, pos_y) * dt;
                s += t;
                sigma += dt;

            }
            const auto invw = 1. / barycentric_weights_x()[pos_x];
            const auto sinvw = s * invw;
            const auto fac_b = 2. * invw;
            const auto fac_a = fac_b * sinvw;
            const auto fac = fac_b * (sigma + s * sinvw);

            return fac * vals(pos_x, pos_y) - fac_a * num_a - fac_b * num_b;

        }

    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d2_y_impl(scalar xq, scalar yq) const -> value_type
    {
        const auto &vals = values();

        const auto nodes = check_if_at_node(xq, yq);
        const auto at_x_node{ std::get<0>(nodes) != nodes_x().cend() };
        const auto at_y_node{ std::get<1>(nodes) != nodes_y().cend() };

        if (!at_y_node && !at_x_node) {
            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto num_c = value_type(0.);
            auto s_y = static_cast<scalar>(0.);
            auto sigma_y = static_cast<scalar>(0.);
            auto delta_y = static_cast<scalar>(0.);
            auto s = static_cast<scalar>(0.);

            for (auto j = 0u; j < size_y(); ++j) {
                const auto invDy = 1. / (yq - nodes_y()[j]);
                const auto t_y = barycentric_weights_y()[j] * invDy;
                const auto dt_y = t_y * invDy;
                const auto ddt_y = dt_y * invDy;

                s_y += t_y;
                sigma_y += dt_y;
                delta_y += ddt_y;

                for (auto i = 0u; i < size_x(); ++i) {
                    const auto Dx = xq - nodes_x()[i];
                    const auto t_x = barycentric_weights_x()[i] / Dx;

                    const auto t = t_x * t_y;

                    num_a += t * vals(i, j);
                    num_b += (t_x * dt_y) * vals(i, j);
                    num_c += (t_x * ddt_y) * vals(i, j);
                    s += t;
                }
            }
            const auto invs_y = 1. / s_y;
            const auto fac_b = sigma_y * invs_y;
            const auto fac_a = (sigma_y * fac_b - delta_y) * invs_y;

            return 2. * (fac_a * num_a - fac_b * num_b + num_c) / s;

        }
        else if (at_y_node && !at_x_node) {
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));

            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto den = static_cast<scalar>(0.);
            auto s = static_cast<scalar>(0.);

            for (auto i = 0u; i < size_x(); ++i) {
                const auto Dx = xq - nodes_x()[i];
                const auto t_x = barycentric_weights_x()[i] / Dx;

                den += t_x;

                for (auto j = 0u; j < pos_y; ++j) {
                    const auto invDy = 1. / (yq - nodes_y()[j]);
                    const auto t = barycentric_weights_y()[j] * invDy * t_x;
                    const auto dt = t * invDy;
                    const auto df = vals(i, pos_y) - vals(i, j);

                    num_a += df * dt;
                    num_b += df * t;

                }
                for (auto j = pos_y + 1; j < size_y(); ++j) {
                    const auto invDy = 1. / (yq - nodes_y()[j]);
                    const auto t = barycentric_weights_y()[j] * invDy * t_x;
                    const auto dt = t * invDy;
                    const auto df = vals(i, pos_y) - vals(i, j);

                    num_a += df * dt;
                    num_b += df * t;

                }

            }

            for (auto j = 0u; j < pos_y; ++j) {
                const auto invDy = 1. / (yq - nodes_y()[j]);
                const auto t = barycentric_weights_y()[j] * invDy;
                s += t;
            }
            for (auto j = pos_y + 1; j < size_y(); ++j) {
                const auto invDy = 1. / (yq - nodes_y()[j]);
                const auto t = barycentric_weights_y()[j] * invDy;
                s += t;
            }

            const auto invw = 1 / barycentric_weights_y()[pos_y];
            return 2 * invw * (num_a + (s * invw) * num_b) / den;

        }
        else if (at_x_node && !at_y_node) {
            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));

            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto num_c = value_type(0.);
            auto s = static_cast<scalar>(0.);
            auto sigma = static_cast<scalar>(0.);
            auto delta = static_cast<scalar>(0.);

            for (auto j = 0u; j < size_y(); ++j) {
                const auto invDy = 1. / (yq - nodes_y()[j]);
                const auto t = barycentric_weights_y()[j] * invDy;
                const auto dt = t * invDy;
                const auto ddt = dt * invDy;

                num_a += vals(pos_x, j) * t;
                num_b += vals(pos_x, j) * dt;
                num_c += vals(pos_x, j) * ddt;
                s += t;
                sigma += dt;
                delta += ddt;

            }
            const auto invs = 1. / s;
            const auto ss = sigma * invs;
            const auto fac_c = 2. * invs;
            const auto fac_b = fac_c * ss;
            const auto fac_a = fac_c * (sigma * ss - delta) * invs;

            return fac_a * num_a - fac_b * num_b + fac_c * num_c;

        }
        else {
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));
            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));

            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto s = static_cast<scalar>(0.);
            auto sigma = static_cast<scalar>(0.);

            for (auto j = 0u; j < pos_y; ++j) {
                const auto invDy = 1. / (yq - nodes_y()[j]);
                const auto t = barycentric_weights_y()[j] * invDy;
                const auto dt = t * invDy;

                num_a += vals(pos_x, j) * t;
                num_b += vals(pos_x, j) * dt;
                s += t;
                sigma += dt;

            }
            for (auto j = pos_y + 1; j < size_y(); ++j) {
                const auto invDy = 1. / (yq - nodes_y()[j]);
                const auto t = barycentric_weights_y()[j] * invDy;
                const auto dt = t * invDy;

                num_a += vals(pos_x, j) * t;
                num_b += vals(pos_x, j) * dt;
                s += t;
                sigma += dt;

            }
            const auto invw = 1. / barycentric_weights_y()[pos_y];
            const auto sinvw = s * invw;
            const auto fac_b = 2. * invw;
            const auto fac_a = fac_b * sinvw;
            const auto fac = fac_b * (sigma + s * sinvw);

            return fac * vals(pos_x, pos_y) - fac_a * num_a - fac_b * num_b;

        }

    }

    template<typename T>
    auto Lagrange_interpolant2d<T>::d_xy_impl(scalar xq, scalar yq) const -> value_type
    {
        const auto &vals = values();

        const auto nodes = check_if_at_node(xq, yq);
        const auto at_x_node{ std::get<0>(nodes) != nodes_x().cend() };
        const auto at_y_node{ std::get<1>(nodes) != nodes_y().cend() };

        if (!at_x_node && !at_y_node) {
            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto num_c = value_type(0.);
            auto num_d = value_type(0.);
            auto s_x = static_cast<scalar>(0.);
            auto s_y = static_cast<scalar>(0.);
            auto sigma_x = static_cast<scalar>(0.);
            auto sigma_y = static_cast<scalar>(0.);

            for (auto i = 0u; i < size_x(); ++i) {
                const auto invDx = 1. / (xq - nodes_x()[i]);
                const auto t_x = barycentric_weights_x()[i] * invDx;
                const auto dt_x = t_x * invDx;

                s_x += t_x;
                sigma_x += dt_x;
            }

            for (auto j = 0u; j < size_y(); ++j) {
                const auto invDy = 1. / (yq - nodes_y()[j]);
                const auto t_y = barycentric_weights_y()[j] * invDy;
                const auto dt_y = t_y * invDy;

                s_y += t_y;
                sigma_y += dt_y;

                for (auto i = 0u; i < size_x(); ++i) {
                    const auto invDx = 1. / (xq - nodes_x()[i]);
                    const auto t_x = barycentric_weights_x()[i] * invDx;
                    const auto dt_x = t_x * invDx;

                    num_a += (t_x * t_y) * vals(i, j);
                    num_b += (t_y * dt_x) * vals(i, j);
                    num_c += (t_x * dt_y) * vals(i, j);
                    num_d += (dt_x * dt_y) * vals(i, j);

                }
            }
            const auto invs_x = 1. / s_x;
            const auto invs_y = 1. / s_y;
            const auto invs = invs_x * invs_y;
            return (num_d + (sigma_x * sigma_y * invs) * num_a - (sigma_y * invs_y) * num_b - (sigma_x * invs_x) * num_c) * invs;

        }
        else if (at_x_node && !at_y_node) {
            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));

            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto s = static_cast<scalar>(0.);
            auto sigma = static_cast<scalar>(0.);

            for (auto j = 0u; j < size_y(); ++j) {
                const auto invDy = 1. / (yq - nodes_y()[j]);
                const auto t_y = barycentric_weights_y()[j] * invDy;
                const auto dt_y = t_y * invDy;

                s += t_y;
                sigma += dt_y;

                for (auto i = 0u; i < pos_x; ++i) {
                    const auto invDx = 1. / (xq - nodes_x()[i]);
                    const auto t_x = barycentric_weights_x()[i] * invDx;
                    const auto df = vals(i, j) - vals(pos_x, j);

                    num_a += (t_x * t_y) * df;
                    num_b += (t_x * dt_y) * df;

                }
                for (auto i = pos_x + 1; i < size_x(); ++i) {
                    const auto invDx = 1. / (xq - nodes_x()[i]);
                    const auto t_x = barycentric_weights_x()[i] * invDx;
                    const auto df = vals(i, j) - vals(pos_x, j);

                    num_a += (t_x * t_y) * df;
                    num_b += (t_x * dt_y) * df;

                }

            }
            const auto invs = 1. / s;
            return (num_a * (sigma * invs * invs) - invs * num_b) / barycentric_weights_x()[pos_x];

        }
        else if (at_y_node && !at_x_node) {
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));

            auto num_a = value_type(0.);
            auto num_b = value_type(0.);
            auto s = static_cast<scalar>(0.);
            auto sigma = static_cast<scalar>(0.);

            for (auto i = 0u; i < size_x(); ++i) {
                const auto invDx = 1. / (xq - nodes_x()[i]);
                const auto t_x = barycentric_weights_x()[i] * invDx;
                const auto dt_x = t_x * invDx;

                s += t_x;
                sigma += dt_x;

                for (auto j = 0u; j < pos_y; ++j) {
                    const auto invDy = 1. / (yq - nodes_y()[j]);
                    const auto t_y = barycentric_weights_y()[j] * invDy;
                    const auto df = vals(i, j) - vals(i, pos_y);

                    num_a += (t_x * t_y) * df;
                    num_b += (t_y * dt_x) * df;

                }
                for (auto j = pos_y + 1; j < size_y(); ++j) {
                    const auto invDy = 1. / (yq - nodes_y()[j]);
                    const auto t_y = barycentric_weights_y()[j] * invDy;
                    const auto df = vals(i, j) - vals(i, pos_y);

                    num_a += (t_x * t_y) * df;
                    num_b += (t_y * dt_x) * df;

                }

            }
            const auto invs = 1. / s;
            return (num_a * (sigma * invs * invs) - invs * num_b) / barycentric_weights_y()[pos_y];

        }
        else {

            const std::size_t pos_x = std::distance(nodes_x().cbegin(), std::get<0>(nodes));
            const std::size_t pos_y = std::distance(nodes_y().cbegin(), std::get<1>(nodes));

            auto num = value_type(0.);

            for (auto j = 0u; j < pos_y; ++j) {
                const auto Dy = yq - nodes_y()[j];
                const auto t_y = barycentric_weights_y()[j] / Dy;
                const auto df = vals(pos_x, pos_y) - vals(pos_x, j);

                for (auto i = 0u; i < pos_x; ++i) {
                    const auto Dx = xq - nodes_x()[i];
                    const auto t = t_y * barycentric_weights_x()[i] / Dx;
                    num += t * (vals(i, j) + df - vals(i, pos_y));
                }
                for (auto i = pos_x + 1; i < size_x(); ++i) {
                    const auto Dx = xq - nodes_x()[i];
                    const auto t = t_y * barycentric_weights_x()[i] / Dx;
                    num += t * (vals(i, j) + df - vals(i, pos_y));
                }
            }
            for (auto j = pos_y + 1; j < size_y(); ++j) {
                const auto Dy = yq - nodes_y()[j];
                const auto t_y = barycentric_weights_y()[j] / Dy;
                const auto df = vals(pos_x, pos_y) - vals(pos_x, j);

                for (auto i = 0u; i < pos_x; ++i) {
                    const auto Dx = xq - nodes_x()[i];
                    const auto t = t_y * barycentric_weights_x()[i] / Dx;
                    num += t * (vals(i, j) + df - vals(i, pos_y));
                }
                for (auto i = pos_x + 1; i < size_x(); ++i) {
                    const auto Dx = xq - nodes_x()[i];
                    const auto t = t_y * barycentric_weights_x()[i] / Dx;
                    num += t * (vals(i, j) + df - vals(i, pos_y));
                }
            }
            return num / barycentric_weights_y()[pos_y] / barycentric_weights_x()[pos_x];
        }

    }


    template<typename T>
    std::tuple<vector::const_iterator, vector::const_iterator>
        Lagrange_interpolant2d<T>::check_if_at_node(scalar xq, scalar yq) const
    {
        const auto node_x = std::find_if(nodes_x().cbegin(), nodes_x().cend(), [xq](scalar node) -> bool { return eq_fp<scalar>(node, xq); });
        const auto node_y = std::find_if(nodes_y().cbegin(), nodes_y().cend(), [yq](scalar node) -> bool { return eq_fp<scalar>(node, yq); });

        return std::make_tuple(node_x, node_y);
    }

    template<typename T>
    void Lagrange_interpolant2d<T>::check_values() const
    {
        // ensure sizes
        if ((lagnodal_x.size() != values().rows()) || (lagnodal_y.size() != values().cols())) {
            std::runtime_error excp("naiveDG::Lagrange_interpolant2d::safe_values: the matrix of values has to have the same number of rows as the size of the "
                "vector of nodes along x, and the same number of columns as the size of vector of nodes along y.");
            std::cerr << excp.what() << '\n';
            throw excp;
        }

    }


}


#endif