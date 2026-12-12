#include "polynomials.h"


namespace naiveDG
{
    //
    // Poly impl
    //

    Poly::Poly(scalar cf) : coeffs{ cf } {}

    Poly::Poly(vector cfs) : coeffs{ std::move(cfs) } {}

    Poly::Poly(std::initializer_list<scalar> cfs) : coeffs{ std::move(cfs) } {}

    Poly& Poly::operator=(scalar cf)
    {
        coeffs = vector{ cf };
        return *this;
    }

    Poly& Poly::operator=(vector cfs)
    {
        std::swap(coeffs, cfs);
        return *this;
    }

    Poly& Poly::operator=(std::initializer_list<scalar> cfs)
    {
        return operator=(vector(std::move(cfs)));
    }

    std::size_t Poly::degree() const
    {
        // find first non-zero coeff
        const auto pos = std::find_if_not(coeffs.cbegin(), coeffs.cend(),
            [](scalar c)->bool { return eq_fp<scalar>(c, static_cast<scalar>(0.)); });
        return std::distance(pos, coeffs.cend()) - 1;
    }

    scalar Poly::operator()(scalar xq) const
    {
        scalar ret = 0.;
        for (auto c = coeffs.cbegin(); c != coeffs.cend() - 1; ++c) {
            ret = xq * (*c + ret);
        }
        ret += coeffs.back();
        return ret;
    }

    vector Poly::operator()(const vector &xq) const
    {
        vector ret(xq.size());
        for (auto c = coeffs.cbegin(); c != coeffs.cend() - 1; ++c) {
            ret = xq * (*c + ret);
        }
        ret += coeffs.back();
        return ret;
    }

    cmplx_vector Poly::roots() const
    {
        return naiveDG::roots<scalar>(coeffs);
    }

    Poly Poly::d() const
    {
        auto n = degree();
        if (n > 0) {
            auto c = std::prev(coeffs.end(), n + 1);

            auto ret = Poly(vector(n));
            for (auto &&r : ret.coeffs) {
                r = *c * n;
                ++c;
                --n;
            }
            return ret;

        }
        else {
            return Poly(0.);

        }

    }


    //
    // Polynomial basis impl
    //

    std::size_t Polynomial_basis::size() const
    {
        const auto s = _polys.size();
        return s > 0 ? s - 1 : 0;
    }

    bool Polynomial_basis::empty() const
    {
        return size() == static_cast<std::size_t>(0);
    }

    std::size_t Polynomial_basis::max_degree() const
    {
        const auto s = size();
        return s > 0 ? s - 1 : 0;
    }

    std::size_t Polynomial_basis::max_nodes() const
    {
        return size();
    }

    const Poly& Polynomial_basis::at(std::size_t pos) const
    {
        if (pos >= size()) {
            // this is not strictly true, because we have calculated an extra
            // polynomial, so pos = size() = _polys.size() - 1 is a valid
            // index for the _polys vector... but this would break the logic
            // we have chosen for this class (hiding the last polynomial)
            std::runtime_error excp("Polynomial_basis::at(): out of bounds.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        return _polys.at(pos);
    }

    Polynomial_basis::const_iterator Polynomial_basis::begin() const
    {
        return cbegin();
    }

    Polynomial_basis::const_iterator Polynomial_basis::end() const
    {
        return cend();
    }

    Polynomial_basis::const_iterator Polynomial_basis::cbegin() const
    {
        return _polys.cbegin();
    }

    Polynomial_basis::const_iterator Polynomial_basis::cend() const
    {
        return std::prev(_polys.cend());
    }

    Polynomial_basis::const_reverse_iterator Polynomial_basis::rbegin() const
    {
        return crbegin();
    }

    Polynomial_basis::const_reverse_iterator Polynomial_basis::rend() const
    {
        return crend();
    }

    Polynomial_basis::const_reverse_iterator Polynomial_basis::crbegin() const
    {
        return std::next(_polys.crbegin());
    }

    Polynomial_basis::const_reverse_iterator Polynomial_basis::crend() const
    {
        return _polys.crend();
    }

    std::size_t Polynomial_basis::max_integrand_degree_with_exact_Gauss() const
    {
        const auto m = max_nodes();
        return m > 0 ? 2 * m - 1 : 0;
    }

    std::size_t Polynomial_basis::max_integrand_degree_with_exact_GLobatto() const
    {
        const auto m = max_nodes();
        return m > 1 ? 2 * m - 3 : 0;
    }

    std::size_t Polynomial_basis::nodes_for_exact_Gauss(std::size_t integrand_degree)
    {
        return static_cast<std::size_t>(std::ceil(0.5 * (static_cast<double>(integrand_degree) + 1.)));
    }

    std::size_t Polynomial_basis::nodes_for_exact_GLobatto(std::size_t integrand_degree)
    {
        return static_cast<std::size_t>(std::ceil(0.5 * (static_cast<double>(integrand_degree) + 3.)));
    }

    void Polynomial_basis::resize(std::size_t newsize)
    {
        if (newsize <= size()) {
            if (_polys.empty()) {
                create_polys(0);
            }
            else {
                // always maintain a last hidden polynomial
                _polys.resize(newsize + 1);
            }
            _Gauss_nodes.resize(newsize);
            _Gauss_weights.resize(newsize);
            _GLobatto_nodes.resize(newsize);
            _GLobatto_weights.resize(newsize);

            return;
        }

        // we use "newsize" as the "degree" input of these functions, since we intend
        // to calculate an extra polynomial which will remain hidden to the user.
        create_polys(newsize);
        create_Gauss(newsize);
        create_GLobatto(newsize);

    }

    const vector& Polynomial_basis::Gauss_nodes(std::size_t num_points) const
    {
        if (num_points < 1) {
            std::runtime_error excp("Polynomial_basis::Gauss_nodes(): the minimum number of Gauss nodes is 1.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        return _Gauss_nodes.at(num_points - 1);
    }

    const vector& Polynomial_basis::Gauss_weights(std::size_t num_points) const
    {
        if (num_points < 1) {
            std::runtime_error excp("Polynomial_basis::Gauss_weights(): the minimum number of Gauss weights is 1.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        return _Gauss_weights.at(num_points - 1);
    }

    const vector& Polynomial_basis::GLobatto_nodes(std::size_t num_points) const
    {
        if (num_points < 2) {
            std::runtime_error excp("Polynomial_basis::GLobatto_nodes(): the minimum number of Gauss-Lobatto nodes is 2.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        return _GLobatto_nodes.at(num_points - 2);
    }

    const vector& Polynomial_basis::GLobatto_weights(std::size_t num_points) const
    {
        if (num_points < 2) {
            std::runtime_error excp("Polynomial_basis::GLobatto_weights(): the minimum number of Gauss-Lobatto weights is 2.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        return _GLobatto_weights.at(num_points - 2);
    }


    auto Polynomial_basis::Lagrange_Gauss_basis(std::size_t num_points) const -> poly_container
    {
        return Lagrange_basis_impl(Gauss_nodes(num_points));
    }

    auto Polynomial_basis::Lagrange_GLobatto_basis(std::size_t num_points) const -> poly_container
    {
        return Lagrange_basis_impl(GLobatto_nodes(num_points));
    }

    auto Polynomial_basis::Lagrange_basis_impl(const vector &nodes) const -> poly_container
    {
        const auto N = nodes.size();
        auto polys = poly_container(N);

        for (auto n = 0u; n < N; ++n) {
            scalar den = 1.;
            vector num = { 0., 1. };
            for (auto k = 0u; k < n; ++k) {
                den *= nodes[n] - nodes[k];
                num = conv(num, vector{ 1, -nodes[k] });
            }
            for (auto k = n + 1; k < N; ++k) {
                den *= nodes[n] - nodes[k];
                num = conv(num, vector{ 1, -nodes[k] });
            }
            polys[n] = num / den;
        }

        return polys;

    }


    scalar Polynomial_basis::polyproduct_Gauss_quadrature(const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents) const
    {
        return polyproduct_Gauss_quadrature(_polys, positions, exponents);
    }

    scalar Polynomial_basis::polyproduct_Gauss_quadrature(const poly_container &poly_collection,
                                                          const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents) const
    {
        //
        // Calculates the integral \in [-1, 1] of a product of polynomials Li^a * Lj^b * Lk^c * ...,
        // where the L's are stored in poly_collection; i, j, k, etc are specified in "positions";
        // and exponents a, b, c are specified in "exponents". The integral is calculated by exact Gauss quadrature.
        //

        const auto necessary_nodes = nodes_for_exact_Gauss(polyproduct_quadrature_degree(poly_collection, positions, exponents));
        return polyproduct_quadrature_impl(poly_collection, positions, exponents, Gauss_nodes(necessary_nodes), Gauss_weights(necessary_nodes));

    }

    scalar Polynomial_basis::polyproduct_GLobatto_quadrature(const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents) const
    {
        return polyproduct_GLobatto_quadrature(_polys, positions, exponents);
    }

    scalar Polynomial_basis::polyproduct_GLobatto_quadrature(const poly_container &poly_collection,
                                                             const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents) const
    {
        //
        // Like polyproduct_Gauss_quadrature, but using exact Gauss-Lobatto quadrature instead.
        //

        const auto necessary_nodes = nodes_for_exact_GLobatto(polyproduct_quadrature_degree(poly_collection, positions, exponents));
        return polyproduct_quadrature_impl(poly_collection, positions, exponents, GLobatto_nodes(necessary_nodes), GLobatto_weights(necessary_nodes));

    }

    std::size_t Polynomial_basis::polyproduct_quadrature_degree(const poly_container &poly_collection,
                                                                const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents)
    {
        if (positions.size() != exponents.size()) {
            std::runtime_error excp("Polynomial_basis::polyproduct_quadrature_degree: positions and exponents must have the same size.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        if (*std::max_element(positions.begin(), positions.end()) >= poly_collection.size()) {
            std::runtime_error excp("Polynomial_basis::polyproduct_quadrature_degree: not all of the required polynomials are present in poly_collection.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        return std::inner_product(positions.cbegin(), positions.cend(), exponents.cbegin(), static_cast<std::size_t>(0),
            std::plus<std::size_t>(),
            [&poly_collection](std::size_t pos, std::size_t ex) -> std::size_t { return poly_collection.at(pos).degree() * ex; });

    }

    scalar Polynomial_basis::polyproduct_quadrature_impl(const poly_container &poly_collection,
                                                         const std::vector<std::size_t> &positions, const std::vector<std::size_t> &exponents,
                                                         const vector &nodes, const vector &weights)
    {
        const auto ni = positions.size();
        poly_container integrands(ni);

        // exponentiation
        auto i = 0u;
        for (auto e : exponents) {
            auto &p = integrands[i];
            if (e == 0u) {
                p = 1.;
            }
            else {
                p = poly_collection[positions[i]];
                if (e > 1u) {
                    const auto p1 = p;
                    for (auto k = 2u; k <= e; ++k) {
                        p = conv(p.coeffs, p1.coeffs);
                    }
                }
            }
            ++i;
        }

        // integration
        scalar ret = 0.;
        auto w = weights.cbegin();
        for (auto x : nodes) {
            auto val = *w++;
            for (const auto &p : integrands) {
                val *= p(x);
            }
            ret += val;
        }
        return ret;

    }


    //
    // Legendre basis impl
    //

    Legendre_basis::Legendre_basis(std::size_t size_)
    {
        resize(size_);
    }

    void Legendre_basis::create_polys(std::size_t degree)
    {
        //
        // L_0(x) = 1
        // L_1(x) = x
        // L_{n + 1}(x) = (2 * n + 1) / (n + 1) * x * L_n(x) - n / (n + 1) * L_{n - 1}(x)
        //

        if (degree == 0) {
            _polys = { { 1. } };
            return;
        }
        else if (degree == 1 || _polys.size() < 2) {
            _polys = { { 1. }, { 1., 0. } };
        }

        if (degree > 1) {

            _polys.reserve(degree + 1);
            for (auto k = _polys.size(); k <= degree; ++k) {

                _polys.emplace_back(Poly(zeros<scalar>(k + 1)));
                auto p = std::prev(_polys.end());

                const auto dk = 1. / static_cast<scalar>(k);
                const auto f_k = 2. - dk;
                const auto f_km1 = dk - 1.;

                p->coeffs[k] = f_km1 * (p - 2)->coeffs[k - 2];
                p->coeffs[0] = f_k * (p - 1)->coeffs[0];
                p->coeffs[1] = f_k * (p - 1)->coeffs[1];

                decltype(k) n = 2;
                for (auto a = std::next(p->coeffs.begin(), 2); a != std::prev(p->coeffs.end()); ++a) {
                    *a = f_k * (p - 1)->coeffs[n] + f_km1 * (p - 2)->coeffs[n - 2];
                    ++n;
                }
            }
        }

    }

    void Legendre_basis::create_Gauss(std::size_t num_points)
    {
        //
        // x_j = zeros of L_n
        // w_j = 2 / (1 - x_j^2) / ((dL_{n}/dx)_j)^2
        // j = 0, 1, ..., n - 1
        // n >= 1
        //

        _Gauss_nodes.reserve(num_points);
        _Gauss_weights.reserve(num_points);
        for (auto n = _Gauss_nodes.size() + 1; n <= num_points; ++n) {

            const auto &Ln = _polys[n];

            _Gauss_nodes.emplace_back(sort(real(Ln.roots())));
            const auto &x = _Gauss_nodes.back();

            _Gauss_weights.emplace_back(zeros<scalar>(n));
            auto &w = _Gauss_weights.back();

            const auto dLn = Ln.d();
            auto j = 0;
            for (auto &&wj : w) {
                const auto dLx = dLn(x[j]);
                wj = 2. / (1. - x[j] * x[j]) / (dLx * dLx);
                ++j;
            }

        }

    }

    void Legendre_basis::create_GLobatto(std::size_t num_points)
    {
        //
        // x_j = +1, -1, zeros of dL_{n - 1}/dx
        // w_j = 2 / n / (n - 1) / (L_{n - 1}(x_j))^2
        // j = 0, 1, ..., n - 1
        // n >= 2
        //

        _GLobatto_weights.reserve(num_points);
        _GLobatto_nodes.reserve(num_points);
        for (auto n = _GLobatto_nodes.size() + 2; n <= num_points; ++n) {

            const auto &L = _polys[n - 1];

            _GLobatto_nodes.emplace_back(sort(vector{ static_cast<scalar>(1.), static_cast<scalar>(-1.), real<scalar>(L.d().roots()) }));
            const auto &x = _GLobatto_nodes.back();

            _GLobatto_weights.emplace_back(zeros<scalar>(n));
            auto &w = _GLobatto_weights.back();

            auto j = 0;
            for (auto &&wj : w) {
                const auto Lx = L(x[j]);
                wj = 2. / static_cast<scalar>(n * (n - 1)) / (Lx * Lx);
                ++j;
            }

        }

    }


    //
    // Chebyshev basis impl
    //

    Chebyshev_basis::Chebyshev_basis(std::size_t size_)
    {
        resize(size_);
    }

    void Chebyshev_basis::create_polys(std::size_t degree)
    {
        //
        // T_0 = 1
        // T_1 = x
        // T_{n + 1}(x) = 2 * x * T_n(x) - T_{n - 1}(x)
        // also, T_n(x) = cos(n * acos(x))
        //

        if (degree == 0) {
            _polys = { { 1. } };
            return;
        }
        else if (degree == 1 || _polys.size() < 2) {
            _polys = { { 1. }, { 1., 0. } };
        }

        if (degree > 1) {
            _polys.reserve(degree + 1);

            const auto f_k = 2.;
            const auto f_km1 = -1.;

            for (auto k = _polys.size(); k <= degree; ++k) {

                _polys.emplace_back(Poly(zeros<scalar>(k + 1)));
                auto p = std::prev(_polys.end());

                p->coeffs[k] = f_km1 * (p - 2)->coeffs[k - 2];
                p->coeffs[0] = f_k * (p - 1)->coeffs[0];
                p->coeffs[1] = f_k * (p - 1)->coeffs[1];

                std::size_t n = 2;
                for (auto a = std::next(p->coeffs.begin(), 2); a != std::prev(p->coeffs.end()); ++a) {
                    *a = f_k * (p - 1)->coeffs[n] + f_km1 * (p - 2)->coeffs[n - 2];
                    ++n;
                }
            }
        }

    }

    void Chebyshev_basis::create_Gauss(std::size_t num_points)
    {
        //
        // x_j = zeros of T_n = cos(pi * (j + 0.5) / n)
        // w_j = pi / n
        // j = 0, 1, ..., n - 1
        // n >= 1
        //

        _Gauss_weights.reserve(num_points);
        _Gauss_nodes.reserve(num_points);
        for (auto n = _Gauss_nodes.size() + 1; n <= num_points; ++n) {
            const auto wj = pi / static_cast<scalar>(n);
            _Gauss_weights.emplace_back(wj * ones<scalar>(n));

            _Gauss_nodes.emplace_back(cos<scalar>(wj * (colon<scalar>(static_cast<scalar>(n - 1), 0., -1.) + static_cast<scalar>(0.5))));
            for (auto &&xi : _Gauss_nodes.back()) {
                xi = eq_fp<scalar>(xi, static_cast<scalar>(0.)) ? static_cast<scalar>(0.) : xi;
            }
        }

    }

    void Chebyshev_basis::create_GLobatto(std::size_t num_points)
    {
        //
        // x_j = +1, -1, zeros of dT_{n - 1}/dx = cos(pi * j / (n - 1))
        // w_j = pi / 2 / (n - 1) if j = 0 || j == n - 1
        // w_j = pi / (n - 1) else
        // j = 0, 1, ..., n - 1
        // n >= 2
        //

        _GLobatto_weights.reserve(num_points);
        _GLobatto_nodes.reserve(num_points);
        for (auto n = _GLobatto_nodes.size() + 2; n <= num_points; ++n) {
            const auto wj = pi / static_cast<scalar>(n - 1);
            _GLobatto_weights.emplace_back(wj * ones<scalar>(n));
            _GLobatto_weights.back().front() *= 0.5;
            _GLobatto_weights.back().back() *= 0.5;

            _GLobatto_nodes.emplace_back(cos<scalar>(wj * colon<scalar>(static_cast<scalar>(n - 1), 0., -1.)));
            for (auto &&xi : _GLobatto_nodes.back()) {
                xi = eq_fp(xi, static_cast<scalar>(0.)) ? static_cast<scalar>(0.) : xi;
            }
        }

    }


}
