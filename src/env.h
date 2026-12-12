#ifndef _NAIVEDG_ENV_H_
#define _NAIVEDG_ENV_H_
#pragma once


#include <memory>
#include <filesystem>
#include <string>
#include <set>
#include <cctype>


//
// Imports things from tr7, my utilities library.
//
//
// Remember find (?([^\r\n])\s)+?\r?$ and replace by nothing.
//


// STL-style algorithms
#include "tr7/tr7algorithm.h"

// numerical algorithms
#include "tr7/tr7numeric.h"

// general math array
#include "tr7/marray.h"

// unit conversion routines
#include "tr7/tr7units.h"

// parameter file import
#include "tr7/paramfile.h"

// generic factory
#include "tr7/factory.h"

// views of sequence containers
#include "tr7/view.h"
#include "tr7/surface_view.h"

// binary output
#include "tr7/binary_resultfile.h"

#ifdef _MPI
// MPI handling
#include "tr7/mpi/mpi_process.h"
#endif


#ifdef _MSC_VER

#elif defined(__GNUC__) || defined(__GNUG__)
#define pure_function __attribute__((always_inline))
#else
#define pure_function
#endif


// general macros
#ifdef _MSC_VER
    // In Visual Studio 2015 we do not have "if constexpr", so we use a simple "if"
#define if_constexpr if
    // Visual Studio 2015 has a bug with enum classes used in SFINAE
#define enum_class enum
    // In Visual Studio 2015 the filesystem namespace is inside std::experimental
#define std_filesystem std::experimental::filesystem
    // Visual Studio 2015 does not have a complete support of constexpr functions (for example, when using <cmath> functions)
#define constexpr_ inline
    // Visual Studio 2015 does not have this standard attribute
#define unused
    // force_inline functions for Visual Studio 2015
#define pure_function __forceinline

#ifndef _DEBUG
#define NDEBUG
#endif

#else

#define if_constexpr if constexpr

#define enum_class enum class

#define std_filesystem std::filesystem

#define constexpr_ constexpr

#define unused [[maybe_unused]]

#if defined(__GNUC__) || defined(__GNUG__)
    // force_inline functions for gcc
#define pure_function __attribute__((always_inline))
#else
#define pure_function
#endif

#ifndef NDEBUG
#define _DEBUG
#endif

#endif

// in true c++20, functions like std::fill, std::transform and
// std::accumulate will be constexpr
#define future_constexpr_ inline


namespace naiveDG
{
    // types
    using scalar = double; // long double, double (in Visual Studio 2015, long double == double)

    using vector = tr7::Marray<scalar, 1>;
    using cmplx_vector = tr7::Marray<std::complex<scalar>, 1>;
    using matrix = tr7::Marray<scalar, 2>;
    using cmplx_matrix = tr7::Marray<std::complex<scalar>, 2>;

    template<typename T = scalar, std::size_t Rank = 1>
    using dynarray = tr7::Marray<T, Rank>;


    // classes
    using tr7::identity;
    using tr7::range;
    using tr7::view;
    using tr7::surface_view;
    using tr7::Paramfile;
    using tr7::Factory;
    using tr7::Binary_resultfile;
    using tr7::Binary_results;
#ifdef _MPI
    using tr7::MPI_process;
    using tr7::get_mpi_type;
#endif


    // functions
    using tr7::binary_find;
    using tr7::exclusive_scan;
    using tr7::sort_indices;
    using tr7::mod_mat;
    using tr7::roots;
    using tr7::sort;
    using tr7::real;
    using tr7::zeros;
    using tr7::ones;
    using tr7::eye;
    using tr7::colon;
    using tr7::dot;
    using tr7::sin;
    using tr7::cos;
    using tr7::eq_fp;
    using tr7::logmean;
    using tr7::hcat;
    using tr7::diag;
    using tr7::linsolve;
    using tr7::inv;
    using tr7::any;
    using tr7::isfinite;
    using tr7::abs;
    using tr7::maxabs;
    using tr7::exp;
    using tr7::arrayfun;
    using tr7::arraytransform;
    using tr7::linspace;
    using tr7::sign;
    using tr7::samesign;
    using tr7::wrap_to_pi;
    using tr7::deg2rad;
    using tr7::make_view;
    using tr7::make_const_view;
    using tr7::make_surface_view;
    using tr7::make_const_surface_view;
    using tr7::tr7details::fliplr;
    using tr7::tr7details::flipud;
    using tr7::tr7details::transpose;
    using tr7::tr7details::resizemat;
    using tr7::conv;
    using tr7::Newton_method;
    using tr7::fixed_point_iteration;
    using tr7::quartic_roots;
#ifdef _MPI
    // the functions with a trailing "_" are the standard MPI
    // ones, the ones without it are our overloads
    using tr7::MPI_Initialized_;
    using tr7::MPI_Send;
    using tr7::MPI_Send_;
    using tr7::MPI_Isend_;
    using tr7::MPI_Isend;
    using tr7::MPI_Recv_;
    using tr7::MPI_Recv;
    using tr7::MPI_Irecv_;
    using tr7::MPI_Wait_;
    using tr7::MPI_Waitall_;
    using tr7::MPI_Allreduce;
    using tr7::MPI_Allgatherv_;
    using tr7::MPI_Allgatherv;
    using tr7::MPI_Allgather;
    using tr7::MPI_Bcast;
    using tr7::MPI_Scan;
    using tr7::MPI_Probe_;
    using tr7::MPI_Get_count_;
    using tr7::MPI_Op_create_;
    using tr7::MPI_Op_free_;
#endif


    // variable templates
    using tr7::pi_T;
    using tr7::eps_T;
    using tr7::inf_T;
    using tr7::nan_T;


    // static constants
    constexpr scalar pi = pi_T<scalar>;
    constexpr scalar inf = inf_T<scalar>;
    constexpr scalar eps = eps_T<scalar>;
    const scalar nan = nan_T<scalar>;
#ifdef _MPI
    using tr7::MPI_MASTER_RANK;
    using tr7::MPI_DEFAULT_TAG;
#endif


    // useful constexpr
    template<bool condition, typename Tleft, typename Tright>
    constexpr_ pure_function const auto& ternary_constexpr(const Tleft &left, const Tright &right)
    {
        //
        // cpp's ternary operator (condition ? left : right) is not constexpr,
        // so we provide this alternative which is.
        //

        if_constexpr (condition) {
            return left;
        }
        else {
            return right;
        }

    }


}


#endif

