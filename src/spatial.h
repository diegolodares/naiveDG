#ifndef _NAIVEDG_SPATIAL_H_
#define _NAIVEDG_SPATIAL_H_
#pragma once


#include <mutex>
#include <bitset>


#include "polynomials.h"
#include "lagrange.h"


//
// Defines classes that set up the spatial quadrature & interpolation & differentiation quantities we'll need:
//
//  * dimensions_specification: a class to specify if the mesh will be 1d, 2d or 3d. The program is fully 3d, but we use it
//                              to see along which dimensions we will use just one Gauss node.
//
//  * Universal_polybasis: a singleton that will calculate all the Legendre/Chebyshev nodes & weights for everyone in the code.
//
//  * quadrature_group: contains everything we need to perform numerical quadrature along one space dimension. Defines what we call a
//                      "common grid" (since it will be shared by many magnitudes, like fluxes, states, etc.) with either Legendre-Gauss
//                      or Legendre-Gauss-Lobatto nodes. Holds a reference to the Universal_polybasis.
//
//  * interpolation_group: contains everything we need to perform interpolation along one space dimension. Inherits from quadrature_group.
//                         It also provides a Chebyshev-Gauss-Lobatto "support grid", and an interpolation matrix to travel from it to the
//                         common grid. The support grid can be used, for example, to evaluate a geometric property, and then take it to the
//                         common grid.
//
//  * spatial_group: contains everything we need to perform differentiation along one space dimension, in the common grid. Inherits from
//                   interpolation_group, it is our final "spectral" class.
//
//  * spatial_group_maker: a factory of spatial_groups.
//
//  * spatial_specification: an interface to specify the node_mode and polynomial degree of a mesh's elements.
//
//  * uniform_spatial_specification: inherits from spatial_specification, specifies a constant node_mode and polydeg (which can differ along each dimension).
//
//
// We also define enums that label choices on how to deal with the spatial discretization:
//
//  * node_mode: to choose between Gauss or Gauss-Lobatto nodes.
//  * DG_method: to choose how to calculate the volume fluxes.
//  * gradient_method: to choose how to calculate the state gradient.
//


namespace naiveDG
{
    enum class node_mode : unsigned short
    {
        //
        // Determines the spatial high-order nodes we'll take for the common grid
        //

        Gauss = 0u,
        GLobatto
    };


    enum_class DG_method
    {
        //
        // Determines how we calculate the volume terms in the elements' Discontinuous Galerkin statedot equation.
        //

        standard = 0u,     // Standard DG method, the state is a O(N, M) polynomial and volume fluxes are calculated using a O(N, M) inexact quadrature.

        overintegration,   // Overintegration method, advection volume fluxes are calculated through a quadrature of more than (N, M) nodes (for example, for the
                           // Euler equations we would ideally take (2N + k, 2M + k) to be exact,
                           // with k = 1 when Gauss nodes are employed, and k = 2 for the Gauss-Lobatto nodes).

        splitform,         // Uses the split-form formulation to approximate the divergence of the advection volume flux. In reality, statedot will be calculated
                           // using the strong formulation (integrating by parts twice), but, by using a modified derivative matrix (Dsharp), the equation can be
                           // rewritten to mimic the weak form.

    };


    enum_class gradient_method
    {
        //
        // Determines how we calculate and use the elements' state gradients (employed in the calculation of the diffusion fluxes). Notation:
        //
        //        * grad(state) --> the gradient calculated from an integral formula (set integral(grad(state) * testfcn * dV) = integral(nabla(state) * testfcn * dV) and integrate by parts 1 or 2 times).
        //
        //        * nabla(state) --> the gradient calculated from direct interpolant differentiation (using the interpolation derivative matrix), also known as the interior gradient.
        //

        BR1 = 0u,  // Bassi-Rebay I method: use grad(state) for everything. Aka "weak" gradient method.

        IP,        // Interior Penalty method (standard): use grad(state) for volume terms, interpolate nabla(state) to faces. A.k.a "strong" gradient method.

        BR2,       // Bassi-Rebay II method: use grad(state) for volume terms, and a "nabla(state) + face_correction_term" for each face.

    };


    class dimensions_specification : public std::bitset<3u>
    {
        //
        // Used to specify the dimensions of a mesh, so that we know along which axes
        // we only need to place one Gauss node.
        //

    public:

        using base_type = std::bitset<3>;


        dimensions_specification(const std::string &str = "xyz")
        {
            *this = str;
        }

        dimensions_specification& operator=(const std::string &str) noexcept(false)
        {
            const auto has_x = str.find('x') != std::string::npos ? 4u : 0u; // 4u == 100
            const auto has_y = str.find('y') != std::string::npos ? 2u : 0u; // 2u == 010
            const auto has_z = str.find('z') != std::string::npos ? 1u : 0u; // 1u == 001

            base_type::operator=(has_x | has_y | has_z);

            if (!count()) {
                std::runtime_error excp("naiveDG::dimensions_specification:operator=: the string specifying the dimensions is invalid or empty. "
                                        "Remember to use characters \"x\", \"y\" and \"z\", in whatever order you want.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            return *this;

        }


        bool x() const { return (*this)[2] != 0u; }
        bool y() const { return (*this)[1] != 0u; }
        bool z() const { return (*this)[0] != 0u; }

        bool threed() const { return count() == 3u; }
        bool twod() const { return count() == 2u; }
        bool oned() const { return count() == 1u; }


        template<class CharT = char,
            class Traits = std::char_traits<CharT>,
            class Alloc = std::allocator<CharT>>
        std::basic_string<CharT, Traits, Alloc> to_string() const
        {
            using return_type = std::basic_string<CharT, Traits, Alloc>;
            return return_type{ x() ? "x" : "" } + return_type{ y() ? "y" : "" } + return_type{ z() ? "z" : "" };
        }


    };


    //
    // Implementation of the spatial classes
    //

    template<class PolybasisImpl = Legendre_basis>
    struct Universal_polybasis : PolybasisImpl
    {
        //
        // The singleton polybasis that will calculate all of the
        // Legendre (if PolybasisImpl == Legendre_basis) and
        // Chebyshev (if PolybasisImpl == Chebyshev_basis) nodes
        // and weights for everyone in the code.
        //

        using base_type = PolybasisImpl;

        // static check
        static_assert(std::is_same<base_type, Legendre_basis>::value || std::is_same<base_type, Chebyshev_basis>::value,
            "naiveDG::Universal_polybasis can only be specialized for either naiveDG::Legendre_basis or naiveDG::Chebyshev_basis.");


        static Universal_polybasis& get()
        {
            static Universal_polybasis upb;
            return upb;
        }

        void resize(std::size_t newsize)
        {
            // take exclusive ownership of the resize() operation for the current thread
            const std::lock_guard<std::mutex> lock(m);

            if (newsize > this->size()) {
                // we'll only resize it if we increase the size; else, we'll
                // keep storing all the info.
                this->base_type::resize(newsize);
            }
        }


        Universal_polybasis(const Universal_polybasis&) = delete;
        void operator=(const Universal_polybasis&) = delete;
        ~Universal_polybasis() = default;


    private:

        Universal_polybasis() = default;

        // protection in a multithreaded environment
#ifndef _MSC_VER
        // Visual Studio 2015 does not support static inline data members
        static inline
#endif
            std::mutex m;

    };


    class quadrature_group
    {
        //
        // Organizes everything we need to perform numerical quadrature along one spatial dimension:
        //
        // * The nature of the points (Legendre-Gauss or Legendre-Gauss-Lobatto) of the common grid.
        //
        // * The value of the common grid points.
        //
        // * The quadrature weights at these points.
        //

    public:

        quadrature_group(node_mode mode_, std::size_t num_points_) :
            _mode{ mode_ }, _num_points{ 0u }
        {
            resize_impl(num_points_);
        }

        quadrature_group(node_mode mode_) : quadrature_group(mode_, 0u) {}


        virtual void resize(std::size_t new_num_points)
        {
            resize_impl(new_num_points);
        }


        constexpr const Legendre_basis& polybasis() const { return _polybasis; }
        constexpr const node_mode& mode() const { return _mode; }
        constexpr const std::size_t& num_points() const { return _num_points; }
        constexpr const vector& points() const { return _points; }
        constexpr const vector& weights() const { return _weights; }


    private:

        // data members
        const node_mode _mode;
        std::size_t _num_points;
        vector _points;
        vector _weights;

        Universal_polybasis<Legendre_basis> &_polybasis{ Universal_polybasis<Legendre_basis>::get() };


        void resize_impl(std::size_t new_num_points)
        {
            if (new_num_points != _num_points) {
                _polybasis.resize(new_num_points);
                _num_points = new_num_points;

                // weights and grid points
                switch (_mode) {
                case node_mode::Gauss:
                    _points = _polybasis.Gauss_nodes(_num_points);
                    _weights = _polybasis.Gauss_weights(_num_points);
                    break;

                case node_mode::GLobatto:
                    _points = _polybasis.GLobatto_nodes(_num_points);
                    _weights = _polybasis.GLobatto_weights(_num_points);
                    break;

                default:
                    std::runtime_error excp("quadrature_group::quadrature_group: unknown node mode.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

            }

        }


    };


    class interpolation_group : public quadrature_group
    {
        //
        // Organizes everything we need to interpolate along one spatial dimension in the common grid:
        //
        // * Lagrange polynomials evaluated at -1.0 (l_m) and +1.0 (l_p).
        //
        // * Their product times the inverse of the quadrature weights diagonal matrix, lhat_p/m = inv(W) * { l_p/m }.
        //
        // It also provides a Chebyshev-Gauss-Lobatto support grid and an interpolation matrix that takes us from
        // it to de common grid.
        //


    public:

        template<typename T>
        using interpolant_type = Lagrange_interpolant<T>;


        interpolation_group(node_mode mode_, std::size_t num_points_) :
            quadrature_group(mode_, num_points_)
        {
            if (num_points() != 0u) {
                resize_me();
            }
        }

        interpolation_group(node_mode mode_) :
            interpolation_group(mode_, 0u) {};


        void resize(std::size_t new_num_points) override
        {
            if (new_num_points != num_points()) {
                quadrature_group::resize(new_num_points);
                resize_me();
            }
        }


        constexpr const auto& l_m() const { return _l_m; }
        constexpr const auto& l_p() const { return _l_p; }
        constexpr const auto& lhat_m() const { return _lhat_m; }
        constexpr const auto& lhat_p() const { return _lhat_p; }


        template<typename T = scalar>
        interpolant_type<T> interpolant() const
        {
            return interpolant_type<T>(points());
        }


        // the support grid
        struct support_grid_type
        {
            //
            // Defines the info that we want from the support grid
            //

            friend class interpolation_group;

            constexpr const std::size_t& num_points() const { return _num_points; }
            constexpr const vector& points() const { return _points; }
            constexpr const matrix& T_me2common() const { return _T_me2common; }
            constexpr const matrix& D() const { return _D; }


        private:

            std::size_t _num_points{ 0u };                                                                    // size of the grid
            vector _points;                                                                                   // points of the grid
            matrix _T_me2common;                                                                              // to travel to the common grid
            matrix _D;                                                                                        // derivative matrix at the support grid
            Universal_polybasis<Chebyshev_basis> &_polybasis{ Universal_polybasis<Chebyshev_basis>::get() };  // generator basis of polynomials


            void resize(const interpolation_group& ig)
            {
                const auto &new_num_points = ig.num_points();

                if (new_num_points != _num_points) {
                    _polybasis.resize(new_num_points);
                    _num_points = new_num_points;

                    auto new_points = _num_points >= 2 ? _polybasis.GLobatto_nodes(_num_points) : _polybasis.Gauss_nodes(_num_points);
                    auto ln = detail::Lagrange_nodal(std::move(new_points));

                    // interp. matrix from the support grid to the common grid defined by the interpolation_group
                    _T_me2common = ln.M(ig.points());

                    // derivative matrix at the support grid
                    _D = ln.D();

                    _points = ln.nodes();

                }

            }


        };

        constexpr const support_grid_type& support_grid() const { return _support_grid; }


    private:

        // data members
        vector _l_m;
        vector _l_p;
        vector _lhat_m;
        vector _lhat_p;
        support_grid_type _support_grid;


        void resize_me()
        {
            // Lagrange interpolant matrix at -1, +1
            const auto M = interpolant().M({ -1., 1. });
            _l_m = M(0, range(0, M.cols() - 1));
            _l_p = M(1, range(0, M.cols() - 1));

            // divide by the weights to get the "hat" interpolants
            _lhat_m.resize(num_points());
            _lhat_p.resize(num_points());
            for (auto count = 0u; count < num_points(); ++count) {
                const auto invw = 1. / weights()[count];
                _lhat_m[count] = _l_m[count] * invw;
                _lhat_p[count] = _l_p[count] * invw;
            }

            // regenerate the support grid
            _support_grid.resize(*this);

        }


    };


    template<DG_method chosen_DG_method_,
             gradient_method chosen_gradient_method_>
    class spatial_group final : public interpolation_group
    {
        //
        // Organizes everything we need to apply high-order numerical methods along one spatial dimension:
        //
        // * For the DG standard method: we need the DGSEM derivative matrix Dhat = -inv(W) * D.t() * W, where D is the interpolation
        //                               derivative matrix and W is the diagonal matrix formed by the quadrature weights.
        //
        // * For the DG overintegration method: we need the interpolation matrix to the overintegration grid L; and its first derivative dL.
        //
        // * For the DG splitform method: we need the DGSEM derivative matrix Dhat, and the strong form modified derivative matrix Dsharp,
        //                                Dsharp(1, 1) = 2 * D(1, 1) + 1 / W(1, 1); Dsharp(end, end) = 2 * D(end, end) - 1 / W(end, end); Dsharp(2:end - 1, 2:end - 1) = 2 * D(2:end - 1, 2:end - 1).
        //
        // * For the BR1 gradient method: we need the DGSEM derivative matrix, Dhat.
        //
        // * For the IP gradient method: we need the interpolation derivative matrix D.
        //

    public:

        static constexpr DG_method chosen_DG_method = chosen_DG_method_;
        static constexpr gradient_method chosen_gradient_method = chosen_gradient_method_;


        // ctor when chosen_DG_method != overintegration
        template<DG_method DgM = chosen_DG_method,
                 typename std::enable_if_t<DgM != DG_method::overintegration>* = nullptr>
        spatial_group(node_mode mode_, std::size_t num_points) :
            interpolation_group(mode_, num_points)
        {
            // splitform method: only for GLobatto (we allow Gauss points for 2D cases along the invariant dimension)
            if ((mode() != node_mode::GLobatto) && (DgM == DG_method::splitform) && (num_points > 1)) {
                std::runtime_error excp("naiveDG::spatial_group::spatial_group: the splitform DG method is "
                    "only valid for Gauss-Lobatto quadrature nodes.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            refresh_diffmatrices(this->interpolant());

        }

        // ctor when chosen_DG_method == overintegration
        template<DG_method DgM = chosen_DG_method,
                 typename std::enable_if_t<DgM == DG_method::overintegration>* = nullptr>
        spatial_group(node_mode mode_, std::size_t num_points, std::size_t num_points_overintegration) :
            interpolation_group(mode_, num_points), _diff(mode_)
        {
            const auto common_grid_interpolant_ = this->interpolant();
            refresh_diffmatrices(common_grid_interpolant_);
            refresh_ov(num_points_overintegration, common_grid_interpolant_);
        }


        void resize(std::size_t new_num_points) override
        {
            if (new_num_points != num_points()) {
                interpolation_group::resize(new_num_points);

                const auto common_grid_interpolant_ = this->interpolant();
                refresh_diffmatrices(common_grid_interpolant_);

                // if we have overintegration, "resize" does not change the number of overintegration points,
                // but adapts the interpolation matrices of the method to the new common grid. To change the
                // overintegration grid, we must call the "resize_overintegration" member function
                // (or call "resize_all" to change both grids at the same time)
#ifndef _MSC_VER
                if constexpr (chosen_DG_method == DG_method::overintegration) {
                    refresh_ov(_diff.quadra_ov.num_points(), common_grid_interpolant_);
                }
#else
                // In Visual Studio 2015 we do not have "if constexpr", so the lines above won't compile...
                // we'll do a tweak here
                refresh_ov(common_grid_interpolant_);
#endif

            }
        }


        template<DG_method DgM = chosen_DG_method,
                 typename std::enable_if_t<DgM == DG_method::overintegration>* = nullptr>
        void resize_overintegration(std::size_t new_num_ov_points)
        {
            // changes the number of overintegration points, leaves the common grid as is
            if (new_num_ov_points != _diff.quadra_ov.num_points()) {
                refresh_ov(new_num_ov_points, this->interpolant());
            }
        }


        template<DG_method DgM = chosen_DG_method,
                 typename std::enable_if_t<DgM == DG_method::overintegration>* = nullptr>
        void resize_all(std::size_t new_num_points, std::size_t new_num_ov_points)
        {
            // changes both the common grid and the overintegration grid
            // more economic than doing "resize" + "resize_overintegration" when
            // chosen_DG_method == overintegration
            if ((new_num_points != num_points()) || (new_num_ov_points != _diff.quadra_ov.num_points())) {
                interpolation_group::resize(new_num_points);

                const auto common_grid_interpolant_ = this->interpolant();
                if (new_num_points != num_points()) {
                    refresh_diffmatrices(common_grid_interpolant_);
                }
                refresh_ov(new_num_ov_points, common_grid_interpolant_);
            }
        }


        constexpr const auto& D() const { return _diff.D; }
        constexpr const auto& Dhat() const { return _diff.Dhat; }
        constexpr const auto& Dsharp() const { return _diff.Dsharp; }

        constexpr const auto& quadra_ov() const { return _diff.quadra_ov; }
        constexpr const auto& L_ov() const { return _diff.L_ov; }
        constexpr const auto& dL_ov() const { return _diff.dL_ov; }


    private:

        void refresh_diffmatrices(const interpolant_type<scalar> &common_grid_interpolant)
        {
            matrix D, Dhat, Dsharp;

            // direct derivative matrix
            D = common_grid_interpolant.D();

            if_constexpr ((chosen_gradient_method == gradient_method::BR1) ||
                          (chosen_DG_method == DG_method::standard) ||
                          (chosen_DG_method == DG_method::splitform)) {

                // DGSEM derivative matrix
                const auto W = diag<scalar>(this->weights());
                Dhat = -linsolve<scalar>(W, D.t() * W);

                if_constexpr (chosen_DG_method == DG_method::splitform) {
                    // DGSEM modified derivative matrix
                    if (common_grid_interpolant.size() > 1) {
                        Dsharp = 2. * D;
                        Dsharp.front() = 2. * D.front() + 1. / weights().front();
                        Dsharp.back() = 2. * D.back() - 1. / weights().back();
                    }
                    else {
                        // (a tweak for 2D cases along the invariant direction)
                        Dsharp = 0.;
                    }
                }

            }

            _diff.push_diffmatrices(std::move(D), std::move(Dhat), std::move(Dsharp));

        }


        template<DG_method DgM = chosen_DG_method,
                 typename std::enable_if_t<DgM == DG_method::overintegration>* = nullptr>
        void refresh_ov(std::size_t new_num_ov_points, const interpolant_type<scalar> &common_grid_interpolant)
        {
            _diff.quadra_ov.resize(new_num_ov_points);

            if (num_points() > _diff.quadra_ov.num_points()) {
                std::runtime_error excp("naiveDG::overintegration_group::overintegration_group: the order of the over-integration grid is less than the solution's order!");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            _diff.L_ov = common_grid_interpolant.M(_diff.quadra_ov.points());
            _diff.dL_ov = common_grid_interpolant.dM(_diff.quadra_ov.points());

        }


#ifdef _MSC_VER
        // Visual Studio tweak to adapt the (untouched) overintegration grid to the new common grid when calling "resize"
        template<DG_method DgM = chosen_DG_method,
                 typename std::enable_if_t<DgM != DG_method::overintegration>* = nullptr>
        void refresh_ov(const interpolant_type<scalar> &)
        {}

        template<DG_method DgM = chosen_DG_method,
            typename std::enable_if_t<DgM == DG_method::overintegration>* = nullptr>
        void refresh_ov(const interpolant_type<scalar> &common_grid_interpolant)
        {
            refresh_ov(_diff.quadra_ov.num_points(), common_grid_interpolant);
        }

#endif


        //
        // storage possibilities
        //

        template<DG_method DgM, gradient_method GM, typename = void>
        struct differentiation_storage
        {};


        // storage for the standard DG method && BR1 chosen_gradient_method
        template<DG_method DgM, gradient_method GM>
        struct differentiation_storage<DgM, GM,
                                       std::void_t<std::enable_if_t<(DgM == DG_method::standard) &&
                                                                    (GM == gradient_method::BR1)>>>
        {
            void push_diffmatrices(matrix &&D_, matrix &&Dhat_, matrix &&Dsharp_) { (void)D_; Dhat = std::forward<matrix>(Dhat_); (void)Dsharp_; }

            matrix Dhat;  // DGSEM derivative matrix
        };

        // storage for the standard DG method && (IP || BR2) chosen_gradient_method
        template<DG_method DgM, gradient_method GM>
        struct differentiation_storage<DgM, GM,
                                       std::void_t<std::enable_if_t<(DgM == DG_method::standard) &&
                                                                    (GM == gradient_method::IP || GM == gradient_method::BR2)>>>
        {
            void push_diffmatrices(matrix &&D_, matrix &&Dhat_, matrix &&Dsharp_) { D = std::forward<matrix>(D_); Dhat = std::forward<matrix>(Dhat_); (void)Dsharp_; }

            matrix D;    // direct derivative matrix
            matrix Dhat; // DGSEM derivative matrix
        };


        // storage for the splitform DG method && BR1 chosen_gradient_method
        template<DG_method DgM, gradient_method GM>
        struct differentiation_storage<DgM, GM,
                                       std::void_t<std::enable_if_t<(DgM == DG_method::splitform) &&
                                                                    (GM == gradient_method::BR1)>>>
        {
            void push_diffmatrices(matrix &&D_, matrix &&Dhat_, matrix &&Dsharp_)
            {
                Dhat = std::forward<matrix>(Dhat_); Dsharp = std::forward<matrix>(Dsharp_);

                // SOLO PARA BROBAR UNA COSA DE IBVP
                D = std::forward<matrix>(D_);
            }

            matrix Dhat;    // DGSEM derivative matrix
            matrix Dsharp;  // DGSEM modified derivative matrix for the splitform of the advection flux

            // SOLO PARA BROBAR UNA COSA DE IBVP
            matrix D;

        };

        // storage for the splitform DG method && (IP || BR2) chosen_gradient_method
        template<DG_method DgM, gradient_method GM>
        struct differentiation_storage<DgM, GM,
                                       std::void_t<std::enable_if_t<(DgM == DG_method::splitform) &&
                                                                    (GM == gradient_method::IP || GM == gradient_method::BR2)>>>
        {
            void push_diffmatrices(matrix &&D_, matrix &&Dhat_, matrix &&Dsharp_) { D = std::forward<matrix>(D_); Dhat = std::forward<matrix>(Dhat_); Dsharp = std::forward<matrix>(Dsharp_); }

            matrix D;        // Interpolation derivative matrix
            matrix Dhat;     // DGSEM derivative matrix
            matrix Dsharp;   // DGSEM modified derivative matrix for the splitform of the advection flux
        };


        // storage for the overintegration DG method && BR1 chosen_gradient_method
        template<DG_method DgM, gradient_method GM>
        struct differentiation_storage<DgM, GM,
                                       std::void_t<std::enable_if_t<(DgM == DG_method::overintegration) &&
                                                                    (GM == gradient_method::BR1)>>>
        {
            differentiation_storage(node_mode mode) : quadra_ov(mode) {}

            void push_diffmatrices(matrix &&D_, matrix &&Dhat_, matrix &&Dsharp_) { (void)D_; Dhat = std::forward<matrix>(Dhat_); (void)Dsharp_; }

            matrix Dhat;                 // DGSEM derivative matrix
            quadrature_group quadra_ov;  // overintegration grid (weights and nodes)
            matrix L_ov;                 // Lagrange interpolation matrix from the common grid to the overintegration grid
            matrix dL_ov;                // first derivative of L_ov
        };

        // storage for the overintegration DG method &&  (IP || BR2) chosen_gradient_method
        template<DG_method DgM, gradient_method GM>
        struct differentiation_storage<DgM, GM,
                                       std::void_t<std::enable_if_t<(DgM == DG_method::overintegration) &&
                                                                    (GM == gradient_method::IP || GM == gradient_method::BR2)>>>
        {
            differentiation_storage(node_mode mode) : quadra_ov(mode) {}

            void push_diffmatrices(matrix &&D_, matrix &&Dhat_, matrix &&Dsharp_) { D = std::forward<matrix>(D_); (void)Dhat_; (void)Dsharp_; }

            matrix D;                    // direct derivative matrix
            quadrature_group quadra_ov;  // overintegration grid (weights and nodes)
            matrix L_ov;                 // Lagrange interpolation matrix from the common grid to the overintegration grid
            matrix dL_ov;                // first derivative of L_ov
        };


        // data member
        differentiation_storage<chosen_DG_method, chosen_gradient_method> _diff;


    };


    template<typename Child>
    struct spatial_group_maker
    {
        //
        // Helper factory of spatial_group objects: for each type of equation, one should create a child type that provides
        // the necessary overintegration order, by defining 2 public static functions:
        //
        //  * static std::size_t Gauss_ov_target(std::size_t N) : the input N is the number of points of the common grid along a dimension, the
        //                                                        output should be the necessary number of points for exact integration
        //                                                        of the volumetric fluxes with Gaussian quadrature.
        //
        //  * static std::size_t GLobatto_ov_target(std::size_t N) : the input N is the number of points of the common grid along a dimension, the
        //                                                           output should be the necessary number of points for exact integration
        //                                                           of the voumetric fluxes with Gauss-Lobatto quadrature.
        //

        static constexpr std::size_t max_ov_points = 35; // absolute max. admitted number of over-integration nodes

        static std::unique_ptr<const interpolation_group>
            make(node_mode mode, std::size_t num_points,
                 DG_method DGm = DG_method::standard, gradient_method gm = gradient_method::BR1)
        {

            if (DGm == DG_method::standard) {
                switch (gm) {
                case gradient_method::BR1:
                    return std::make_unique<const spatial_group<DG_method::standard, gradient_method::BR1>>(mode, num_points);
                case gradient_method::IP:
                    return std::make_unique<const spatial_group<DG_method::standard, gradient_method::IP>>(mode, num_points);
                case gradient_method::BR2:
                    return std::make_unique<const spatial_group<DG_method::standard, gradient_method::BR2>>(mode, num_points);
                default:
                    goto grad_error;
                }

            }
            else if (DGm == DG_method::overintegration) {

                const auto num_points_ov = mode == node_mode::Gauss ? std::min(Child::Gauss_ov_target(num_points), max_ov_points) :
                                                                      std::min(Child::GLobatto_ov_target(num_points), max_ov_points);

                switch (gm) {
                case gradient_method::BR1:
                    return std::make_unique<const spatial_group<DG_method::overintegration, gradient_method::BR1>>(mode, num_points, num_points_ov);
                case gradient_method::IP:
                    return std::make_unique<const spatial_group<DG_method::overintegration, gradient_method::IP>>(mode, num_points, num_points_ov);
                case gradient_method::BR2:
                    return std::make_unique<const spatial_group<DG_method::overintegration, gradient_method::BR2>>(mode, num_points, num_points_ov);
                default:
                    goto grad_error;
                }

            }
            else if (DGm == DG_method::splitform) {
                switch (gm) {
                case gradient_method::BR1:
                    return std::make_unique<const spatial_group<DG_method::splitform, gradient_method::BR1>>(mode, num_points);
                case gradient_method::IP:
                    return std::make_unique<const spatial_group<DG_method::splitform, gradient_method::IP>>(mode, num_points);
                case gradient_method::BR2:
                    return std::make_unique<const spatial_group<DG_method::splitform, gradient_method::BR2>>(mode, num_points);
                default:
                    goto grad_error;
                }

            }
            else {
                std::runtime_error excp("naiveDG::spatial_group_maker::make: undefined DG method.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


        grad_error:
            std::runtime_error excp("naiveDG::spatial_group_maker::make: undefined gradient method.");
            std::cerr << excp.what() << std::endl;
            throw excp;

        }

        template<typename SpatialGroupType>
        static std::unique_ptr<const SpatialGroupType>
            make(node_mode mode, std::size_t num_points)
        {
            auto p = make(mode, num_points,
                          SpatialGroupType::chosen_DG_method, SpatialGroupType::chosen_gradient_method);

            return std::unique_ptr<const SpatialGroupType>(static_cast<const SpatialGroupType *>(p.release()));
        }


    };


    class spatial_specification
    {
        //
        // Represents the way we'll specify the high-order disposition of our meshes.
        // Determines the number of spatial groups a mesh must define, their polydegs
        // and node modes, and, from that list of defined spatial groups, which one of
        // them corresponds to a given mesh element.
        //

    public:

        virtual ~spatial_specification() = default;

        virtual std::size_t num_spatial_groups() const = 0;

        virtual const std::array<node_mode, 3>& node_mode_at(std::size_t spatial_group_index) const = 0;

        virtual const std::array<std::size_t, 3>& polydeg_at(std::size_t spatial_group_index) const = 0;

        virtual std::size_t spatial_group_of_element(std::size_t element_global_index) const = 0;

        // should return true if we're only going to specify node_mode::GLobatto
        virtual bool is_completely_Globatto() const = 0;

    };

    class uniform_spatial_specification : public spatial_specification
    {
        //
        // The spatial_specification for a mesh with constant polydeg and
        // node mode (which can differ along each dimension).
        //

    public:

        uniform_spatial_specification(std::size_t p_x, node_mode nm_x,
                                      std::size_t p_y, node_mode nm_y,
                                      std::size_t p_z, node_mode nm_z)
        : _polydeg_xyz{ p_x, p_y, p_z }, _nodemode_xyz{ nm_x, nm_y, nm_z } {}

        std::size_t num_spatial_groups() const override { return 1; }

        const std::array<node_mode, 3>& node_mode_at(std::size_t) const override { return _nodemode_xyz; }

        const std::array<std::size_t, 3>& polydeg_at(std::size_t) const override { return _polydeg_xyz; }

        std::size_t spatial_group_of_element(std::size_t) const override { return 0; }

        bool is_completely_Globatto() const override
        {
            return _nodemode_xyz[0] == node_mode::GLobatto &&
                   _nodemode_xyz[1] == node_mode::GLobatto &&
                   _nodemode_xyz[2] == node_mode::GLobatto;
        }


    private:

        std::array<std::size_t, 3> _polydeg_xyz;
        std::array<node_mode, 3> _nodemode_xyz;

    };



    //
    // A utility to distinguish pure GLobatto meshes
    //

    inline bool is_GLobatto_mesh(const spatial_specification &spatial_spec,
                                 const dimensions_specification &dims_spec = dimensions_specification{ "xyz" })
    {
        //
        // Checks if the input arguments specify a mesh with only GLobatto nodes.
        //

        if (spatial_spec.is_completely_Globatto()) {
            return true;
        }
        else if (!dims_spec.threed()) {
            // the active dimensions must be GLobatto, we don't care about the other ones
            for (auto s = 0u; s < spatial_spec.num_spatial_groups(); ++s) {
                const auto &nodemode_xyz = spatial_spec.node_mode_at(s);

                if (dims_spec.x() && nodemode_xyz[0] != node_mode::GLobatto) {
                    return false;
                }
                else if (dims_spec.y() && nodemode_xyz[1] != node_mode::GLobatto) {
                    return false;
                }
                else if (dims_spec.z() && nodemode_xyz[2] != node_mode::GLobatto) {
                    return false;
                }

            }
            return true;

        }
        else {
            // the mesh is 3d but the spatial_spec is not completely GLobatto
            return false;
        }

    }


    //
    // Some string utilities
    //

#define _STR2ENUM(_ENUM, _S) if (str == #_S) return _ENUM::_S;

    inline node_mode str2node_mode(const std::string &str) noexcept(false)
    {
        _STR2ENUM(node_mode, Gauss)
        _STR2ENUM(node_mode, GLobatto)

        std::runtime_error excp("naiveDG::str2node_mode: undefined node_mode.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    inline DG_method str2DG_method(const std::string &str) noexcept(false)
    {
        _STR2ENUM(DG_method, standard)
        _STR2ENUM(DG_method, overintegration)
        _STR2ENUM(DG_method, splitform)
        
        std::runtime_error excp("naiveDG::str2DG_method: undefined DG_method.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    inline gradient_method str2gradient_method(const std::string &str) noexcept(false)
    {
        _STR2ENUM(gradient_method, BR1)
        _STR2ENUM(gradient_method, BR2)
        _STR2ENUM(gradient_method, IP)

        // legacy identifiers
        if (str == "strong") return gradient_method::IP;
        if (str == "weak") return gradient_method::BR1;

        std::runtime_error excp("naiveDG::str2gradient_method: undefined gradient_method.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    // macro cleanup
#undef _STR2ENUM


}


#endif
