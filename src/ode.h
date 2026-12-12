#ifndef _NAIVEDG_ODE_H_
#define _NAIVEDG_ODE_H_
#pragma once


#include <cstdlib>

#include "linear_square_nonsymmetric_sparse_system.h"


//
// Defines the ODE base class, which represents an ordinary differential equation.
//


namespace naiveDG
{
    template<typename StateType,
             typename LinearSystemType = Linear_square_nonsymmetric_sparse_system<StateType::size>>
    class ODE
    {
        //
        // General time-dependent ordinary differential equation. A single state is defined by
        // by template parameter StateType, which represents a contiguous array of fixed size.
        // All the states of the ODE will be stored in a container of StateType elements.
        // Template parameter LinearSystemType represents the associated linear problem (A * x = b)
        // that one would need to solve in order to advance in time with an implicit method, it arises
        // from linearizing the ODE.
        //

    public:

        using state_type = StateType;
        using state_vector_type = std::vector<state_type>;
        using linear_system_type = LinearSystemType;
        using linear_system_size_type = typename LinearSystemType::size_type;
        using linear_system_vector_type = typename LinearSystemType::vector_type;


        // static coherence checks
        static_assert(std::is_convertible<state_type, std::array<scalar, state_type::size>>::value,
            "naiveDG::ODE: template parameter StateType must be convertible to std::array<scalar, StateType::size>."
            " See algebra.h for examples of accepted types.");


        ODE();
        virtual ~ODE();

        // query states vector (the variables to be integrated in time)
        virtual const state_vector_type& states() const = 0;

        // evaluate state equation (time-dependent ODE, returns statedots vector)
        virtual const state_vector_type& operator()(scalar t) = 0;

        // pull & push state (move operations, this way is easier to enforce positivity, etc)
        virtual state_vector_type&& pull_states() = 0;
        virtual void push_states(state_vector_type &&x, scalar t) = 0; // e.g., apply tvd limiters, filters, etc before acquiring the input state

        // any necessary initialization operations, does nothing by default
        virtual void initialize(scalar t) { (void)t; }

        // any necessary operations to be taken after a major timestep (e.g., p-adaptation).
        // Should return "true" if the update caused a change of state size, a fundamental
        // change, etc. Does nothing by default.
        virtual bool update(scalar t) { (void)t; return false; }


        // define the linear system associated with the jacobian inversion for implicit time integration
        // (its size, sparsity, etc)
        virtual linear_system_type define_associated_linear_system() const
        {
            std::cerr << "naiveDG::ODE::define_implicit_linear_system: override this function if you intend "
                         "to solve this ODE with an implicit method." << std::endl;
            std::abort();
        }

        // calculate and place the jacobian in the matrix of the associated linear system. If the statedots
        // are not up to date, it will need to evaluate them before calculating .
        virtual void put_jacobian(linear_system_type &linsys, scalar t, bool statedots_are_up_to_date = false)
        {
            (void)linsys;
            (void)t;
            (void)statedots_are_up_to_date;
            std::cerr << "naiveDG::ODE::put_jacobian: override this function if you intend "
                         "to solve this ODE with an implicit method." << std::endl;
            std::abort();
        }


        // fill the input vector with (-1. / local_sample_time) of each dof, for the local timestepping method
        // (only applicable for steady-state implicit time integration)
        virtual void put_local_minus_inv_sample_times(linear_system_vector_type &minus_inv_sample_times_vector) const
        {
            (void)minus_inv_sample_times_vector;
            std::cerr << "naiveDG::ODE::put_local_timesteps: override this function if you intend "
                         "to solve this ODE with with a steady-state implicit method and local timestepping." << std::endl;
            std::abort();
        }

        // smooth residuals, the input vector must hold the un-smoothed statedots values, and will get edited to
        // hold the smoothed ones on output
        virtual void residual_smoothing(linear_system_vector_type &statedots_vector) const
        {
            (void)statedots_vector;
            std::cerr << "naiveDG::ODE::residual_smoothing: override this function if you intend "
                "to solve this ODE with a steady-state implicit method and residual smoothing." << std::endl;
            std::abort();
        }


    protected:

        // utilities to calculate the (states | statedots) vector's maxabsval and norm, through
        // parallel reductions (since the state could be distributed amongst numerous MPI processes)
        static state_type distributed_state_maxabsval(const state_vector_type &x, int x_size);

        static state_type distributed_state_norm(const state_vector_type &x, int x_size);


#ifdef _MPI
    private:

        // we define an MPI reduction operation to calculate the distributed maxabsval
#ifndef _MSC_VER
        static inline MPI_Op distributed_maxabsval_op;
        static inline std::size_t op_users{ 0u };
#else
        static MPI_Op distributed_maxabsval_op;
        static std::size_t op_users;
#endif
#endif


    };


#if defined(_MSC_VER) && defined(_MPI)
    template<typename StateType, typename LinearSystemType>
    std::size_t ODE<StateType, LinearSystemType>::op_users = 0u;

    template<typename StateType, typename LinearSystemType>
    MPI_Op ODE<StateType, LinearSystemType>::distributed_maxabsval_op;
#endif


    //
    // ODE impl: calculation of the residual through parallel reductions
    //

    namespace detail
    {
        //
        // We'll define here our reduction operation (maxabsval and sumarray).
        // NOTE: in Visual Studio 2015 omp user-defined reductions don't work.
        //

#ifndef _MSC_VER
        template<typename ArrayType,
                 typename std::enable_if_t<!std::is_scalar<ArrayType>::value && tr7::has_bracket_op<ArrayType>::value>* = nullptr>
        inline ArrayType maxabsval_omp_reduction_style(ArrayType redu, const ArrayType &next)
        {
            //
            // maxabsval for OpenMP, where redu = maxabsval(redu, next). Array version.
            //
            // NOTE: maxabsval != maxabs, maxabsval(a, b) returns the value (with its sign) with the
            //       higher absolute value. maxabs(a, b) would just return max(abs(a), abs(b)).
            //
            // NOTE: "Array" should be a type of compile-time size, having a static constexpr std::size_t
            //        member "size" equal to its number of elements (see "algebra.h" for examples).
            //

            for (auto count = 0u; count < ArrayType::size; ++count) {
                if (std::abs(next[count]) > std::abs(redu[count]) || !std::isfinite(next[count])) {
                    redu[count] = next[count];
                }
            }
            return redu;
        }

        template<typename ScalarType,
                 typename std::enable_if_t<std::is_scalar<ScalarType>::value>* = nullptr>
        inline ScalarType maxabsval_omp_reduction_style(ScalarType redu, ScalarType next)
        {
            //
            // maxabsval for OpenMP, where redu = maxabsval(redu, next). Scalar version (but with the same interface
            // as the array version, to avoid code duplication in functions that perform reductions)
            //
            // NOTE: maxabsval != maxabs, maxabsval(a, b) returns the value (with its sign) with the
            //       higher absolute value. maxabs(a, b) would just return max(abs(a), abs(b)).
            //

            return  (std::abs(next) > std::abs(redu) || !std::isfinite(next)) ? next : redu;
        }

        template<typename ArrayType,
                 typename std::enable_if_t<!std::is_scalar<ArrayType>::value && tr7::has_bracket_op<ArrayType>::value>* = nullptr>
        inline ArrayType sum_omp_reduction_style(ArrayType redu, const ArrayType &next)
        {
            //
            // "+" for OpenMP, where redu = redu + next. Array version.
            //
            // NOTE: "Array" should be a type of compile-time size, having a static constexpr std::size_t
            //        member "size" equal to its number of elements (see "algebra.h" for examples).
            //

            for (auto count = 0u; count < ArrayType::size; ++count) {
                redu[count] += next[count];
            }
            return redu;
        }

        template<typename ScalarType,
                 typename std::enable_if_t<std::is_scalar<ScalarType>::value>* = nullptr>
        inline ScalarType sum_omp_reduction_style(ScalarType redu, ScalarType next)
        {
            //
            // "+" for OpenMP, where redu = redu + next. Scalar version (but with the same interface
            // as the array version, to avoid code duplication in functions that perform reductions)
            //

            return redu + next;
        }


        template<typename T>
        struct omp_declare_reduction
        {
            //
            // Declares the user-defined omp reduction operation: we have to do it like this to
            // avoid a gcc internal compiler error... the desired way of doing it would be
            // directly placing this #pragma in the calculate_residual_by_...() member functions of
            // ODE, with "StateType" instead of "T".
            //

#pragma omp declare reduction (maxabsval : T : omp_out = detail::maxabsval_omp_reduction_style(omp_out, omp_in)) \
                              initializer(omp_priv = decltype(omp_orig){ 0 })

#pragma omp declare reduction (sum : T : omp_out = detail::sum_omp_reduction_style(omp_out, omp_in)) \
                              initializer(omp_priv = decltype(omp_orig){ 0 })

        };


#endif


#ifdef _MPI
        inline void maxabsval_mpi_reduction_style(void* invec, void* inoutvec, int *len, MPI_Datatype *datatype)
        {
            //
            // maxabsval for MPI, where we call maxabsval(&next, &redu, len, datatype) and redu is intent(inout)
            //
            // NOTE: maxabsval != maxabs, maxabsval(a, b) returns the value (with its sign) with the
            //       higher absolute value. maxabs(a, b) would just return max(abs(a), abs(b)).
            //

            (void)datatype;

            // cast the void pointers before dereferencing: we know that residuals will always be represented by
            // arrays of type scalar. This saves a switch in MPI_datatypes.
            const auto *invec_d = static_cast<const scalar *>(invec);
            auto *inoutvec_d = static_cast<scalar *>(inoutvec);

            for (auto count = 0; count < *len; ++count) {
                if (std::abs(invec_d[count]) > std::abs(inoutvec_d[count]) || !std::isfinite(invec_d[count])) {
                    inoutvec_d[count] = invec_d[count];
                }
            }

        }

#endif

    }


    template<typename StateType, typename LinearSystemType>
    ODE<StateType, LinearSystemType>::ODE()
    {
#ifdef _MPI
        // commits the user-defined MPI_Op we'll use for residual calculation
        if (!op_users) {
            constexpr auto is_commutative = static_cast<int>(true);
            MPI_Op_create_(&naiveDG::detail::maxabsval_mpi_reduction_style, is_commutative, &distributed_maxabsval_op);
        }
        ++op_users;
#endif
    }


    template<typename StateType, typename LinearSystemType>
    ODE<StateType, LinearSystemType>::~ODE()
    {
#ifdef _MPI
        --op_users;
        if (!op_users) {
            // we have to clean up the reduction operation we defined to calculate the residual
            MPI_Op_free_(&distributed_maxabsval_op);
        }
#endif
    }


    template<typename StateType, typename LinearSystemType>
    auto ODE<StateType, LinearSystemType>::distributed_state_maxabsval(const state_vector_type &x, int x_size) -> state_type
    {
        //
        // Calculates residual = maxabsval(states | statedots) using parallel reductions
        //

        // do the omp reduction (see struct detail::omp_declare_reduction, the only reason for its existance is
        // to avoid a gcc internal compiler error).
        state_type r{ 0. };
#ifndef _MSC_VER

#pragma omp parallel for schedule(static) reduction(detail::omp_declare_reduction<state_type>::maxabsval: r)
        for (auto count = 0; count < x_size; ++count) {
            r = detail::maxabsval_omp_reduction_style(r, x[count]);
        }

#else
        // In Visual Studio 2015 omp user-defined reductions don't work,
        // so we'll have to do it by "double-checked locking"
#pragma omp parallel for schedule(static)
        for (auto count = 0; count < x_size; ++count) {

            for (auto i = 0u; i < decltype(r)::size; ++i) {
                const bool cond = std::abs(x[count][i]) > std::abs(r[i]) || !std::isfinite(x[count][i]);
                if (cond) {
#pragma omp critical
                    if (cond) { r[i] = x[count][i]; }
                }
            }

        }

#endif


#if defined(_MPI) && !defined(_MPI_STUBS)
        // do the MPI reduction, using Allreduce so that every MPI process gets the result
        state_type r_global;
        MPI_Allreduce(&r, &r_global, distributed_maxabsval_op, MPI_process::get().comm());

        return r_global;

#else
        return r;
#endif


    }


    template<typename StateType, typename LinearSystemType>
    auto ODE<StateType, LinearSystemType>::distributed_state_norm(const state_vector_type &x, int x_size) -> state_type
    {
        //
        // Calculates residual = norm(states | statedots) using parallel reductions
        //

        // do the omp reduction (see struct detail::omp_declare_reduction, the only reason for its existance is
        // to avoid a gcc internal compiler error).
        state_type r2{ 0. };
#ifndef _MSC_VER

#pragma omp parallel for schedule(static) reduction(detail::omp_declare_reduction<state_type>::sum: r2)
        for (auto count = 0; count < x_size; ++count) {
            r2 += x[count] * x[count];
        }

#else
        // Visual Studio 2015 does not support user-defined reductions, we have to do it manually
        // with a thread-private variable
#pragma omp parallel
        {
            state_type r2_thread{ 0. };
#pragma omp for schedule(static) nowait
            for (auto count = 0; count < x_size; ++count) {
                r2_thread += x[count] * x[count];
            }

            // we have two options... I've tested and the atomic one is better
//#pragma omp critical
//            {
//                r2 += r2_thread;
//            }

            for (auto i = 0u; i < state_type::size; ++i) {
#pragma omp atomic
                r2[i] += r2_thread[i];
            }

        }

#endif


#if defined(_MPI) && !defined(_MPI_STUBS)
        // do the MPI reduction, using Allreduce so that every MPI process gets the result
        state_type r2_global;
        MPI_Allreduce(&r2, &r2_global, MPI_SUM, MPI_process::get().comm());

        return sqrt(r2_global);

#else
        return sqrt(r2);
#endif


    }


}


#endif
