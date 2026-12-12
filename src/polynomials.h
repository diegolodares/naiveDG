#ifndef _NAIVEDG_POLYNOMIALS_H_
#define _NAIVEDG_POLYNOMIALS_H_
#pragma once


#include "env.h"


//
// Defines classes that deal with polynomials:
//
//  * Poly: struct that represents a polynomial, by storing its coefficients in a vector.
//  * Polynomial_basis: a base class that sets up the interface to and management of a basis of polynomials.
//  * Legendre_basis: derived from Polynomial_basis, contains Legendre polynomials.
//  * Chebyshev_basis: derived from Polynomial_basis, contains Chebyshev polynomials.
//


namespace naiveDG
{
    struct Poly
    {
        //
        // Represents a polynomial. Its coefficients are stored in an
        // array [a_{n}, a_{n - 1}, a_{n - 2}, ..., a_0] where n is the
        // Poly's degree. Supports leading zeros.
        //

        vector coeffs;

        Poly() = default;
        Poly(scalar cf);
        Poly(vector cfs);
        Poly(std::initializer_list<scalar> cfs);

        Poly& operator=(scalar cf);
        Poly& operator=(vector cfs);
        Poly& operator=(std::initializer_list<scalar> cfs);

        // query degree
        std::size_t degree() const;

        // evaluate
        scalar operator()(scalar xq) const;
        vector operator()(const vector &xq) const;

        // evaluate derivative
        Poly d() const;

        // roots
        cmplx_vector roots() const;


    };


    class Polynomial_basis
    {
        //
        // Represents a family of orthogonal MODAL polynomial, stored by their
        // increasing degree. The "size" of the basis object is given by the
        // number of polynomials in the modal approximation of an arbitrary
        // function using the basis, i.e., when
        //
        //        f(x) = f0 * P0 + f1 * P1 + f2 * P2,
        //
        // we have an approximation of degree 2 where P0, P1, P2 come from a
        // Polynomial_basis instance of size 3.
        //
        // Additionally, the basis provides Gauss and Gauss-Lobatto quadrature nodes,
        // which are calculated from the roots of the polynomials in the basis. Given that,
        // for example, to work with an approximation of degree 2 with Gauss nodes one needs
        // a basis of size 3 (P0, P1, P2) and thus 3 quadrature points (which would be
        // calculated as the roots of P3), the class always calculates and stores the next
        // polynomial in the series (which nonetheless remains hidden to the user).
        //

    public:

        virtual ~Polynomial_basis() = default;

        // member types
        using poly_container = std::vector<Poly>;
        using iterator = poly_container::iterator;
        using const_iterator = poly_container::const_iterator;
        using reverse_iterator = poly_container::reverse_iterator;
        using const_reverse_iterator = poly_container::const_reverse_iterator;

        // traverse basis
        const_iterator begin() const;
        const_iterator end() const;
        const_iterator cbegin() const;
        const_iterator cend() const;
        const_reverse_iterator rbegin() const;
        const_reverse_iterator rend() const;
        const_reverse_iterator crbegin() const;
        const_reverse_iterator crend() const;

        // query size
        std::size_t size() const;
        bool empty() const;

        // increase size
        void resize(std::size_t newsize);

        // query polynomials
        const Poly& at(std::size_t pos) const;

        // query degree of the highest polynomial, and
        // number of quadrature nodes (somewhat more
        // explicit than just querying size)
        std::size_t max_degree() const;
        std::size_t max_nodes() const;

        // query Gauss quadrature
        const vector& Gauss_nodes(std::size_t num_points) const;
        const vector& Gauss_weights(std::size_t num_points) const;
        std::size_t max_integrand_degree_with_exact_Gauss() const;

        // query Gauss-Lobatto quadrature
        const vector& GLobatto_nodes(std::size_t num_points) const;
        const vector& GLobatto_weights(std::size_t num_points) const;
        std::size_t max_integrand_degree_with_exact_GLobatto() const;

        // utilities that return the number of nodes necessary
        // to get an exact quadrature
        static std::size_t nodes_for_exact_Gauss(std::size_t integrand_degree);
        static std::size_t nodes_for_exact_GLobatto(std::size_t integrand_degree);

        // obtain the Lagrange basis associated to num_points: since
        // Lagrange polynomials are of nodal nature, there is a different
        // basis per value of num_points (num_points = 0, 1, 2, ..., size()).
        poly_container Lagrange_Gauss_basis(std::size_t num_points) const;
        poly_container Lagrange_GLobatto_basis(std::size_t num_points) const;

        // calculate a quadrature of a product of its polynomials:
        // integral_{-1}^{1}(Pi^a * Pj^b * ... )
        scalar polyproduct_Gauss_quadrature(const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents) const;
        scalar polyproduct_GLobatto_quadrature(const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents) const;

        // calculate a quadrature of a product of whatever polynomials:
        // integral_{-1}^{1}(Li^a * Lj^b * ... ), where the L's are in
        // the supplied poly_collection    (we only take the ones specified
        // by the supplied positions vector)
        scalar polyproduct_Gauss_quadrature(const poly_container &poly_collection,
                                            const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents) const;
        scalar polyproduct_GLobatto_quadrature(const poly_container &poly_collection,
                                               const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents) const;

    protected:

        Polynomial_basis() = default;

        // the stored polynomials
        poly_container _polys;

        // Gauss quadrature: exact for polynomials of degree (2 * n - 1),
        // where n = number of integration points
        std::vector<vector> _Gauss_nodes;
        std::vector<vector> _Gauss_weights;

        // Gauss-Lobatto quadrature: exact for polynomials of degree (2 * n - 3),
        // where n = number of integration points
        std::vector<vector> _GLobatto_nodes;
        std::vector<vector> _GLobatto_weights;


    private:

        // creators: defined for each child basis
        virtual void create_polys(std::size_t degree) = 0;
        virtual void create_Gauss(std::size_t num_points) = 0;
        virtual void create_GLobatto(std::size_t num_points) = 0;

        // calculates the Lagrange basis associated to a number of nodes
        poly_container Lagrange_basis_impl(const vector &nodes) const;

        // calculate the integral of a product of polynomials
        static std::size_t polyproduct_quadrature_degree(const poly_container &poly_collection,
                                                         const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents);
        static scalar polyproduct_quadrature_impl(const poly_container &poly_collection,
                                                  const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents,
                                                  const vector &nodes, const vector &weights);

    };


    class Legendre_basis : public Polynomial_basis
    {
        //
        // Orthogonal modal basis with weight w(x) = 1; used in DG
        //

    public:

        explicit Legendre_basis(std::size_t size_ = 0);


    private:

        void create_polys(std::size_t degree) override;
        void create_Gauss(std::size_t num_points) override;
        void create_GLobatto(std::size_t num_points) override;

    };


    class Chebyshev_basis : public Polynomial_basis
    {
        //
        // Orthogonal modal basis with weight w(x) = 1 / sqrt(1 - x^2);
        // used in collocation methods and geometric mappings.
        //

    public:

        explicit Chebyshev_basis(std::size_t size_ = 0);


    private:

        void create_polys(std::size_t degree) override;
        void create_Gauss(std::size_t num_points) override;
        void create_GLobatto(std::size_t num_points) override;

    };


}


#endif

