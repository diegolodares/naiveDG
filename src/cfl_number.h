#ifndef _NAIVEDG_CFL_NUMBER_H_
#define _NAIVEDG_CFL_NUMBER_H_
#pragma once


#include "env.h"


//
// Defines the CFL_number class, that defines the magnitude of 
// the timesteps our solvers will take. 
//


namespace naiveDG
{
    class CFL_number
    {
        //
        // Represents a CFL number with an initial value that can get updated via
        // the SER (switched evolution relaxation) law:
        //
        //      CFL = min(CFL_initial / f^{beta}, CFL_max), 
        //      f   = max(maxabs(R_n) / maxabs(R_0), norm2(R_n) / norm2(R_0)), 
        // 
        // where R is the equations' residual, CFL_initial, CFL_max, and beta are user
        // parameters. We add another limiting parameter, max_multiplication_rate,
        // so that CFL <= max_multiplication_rate * CFL_prev, and a minimum value
        // so that CFL >= CFL_min.
        //

    public:

        CFL_number(scalar val = 1.) : _val{ val }, _is_const{ true } {}

        CFL_number(scalar init_val, scalar max_val,
                   scalar SER_exponent = 0.4, scalar max_multiplication_rate = inf,
                   scalar min_val = 0.) noexcept(false) :
            _val{ std::max(min_val, std::min(init_val, max_val)) },
            _init_val{ init_val },
            _max_val{ max_val },
            _SER_exponent{ SER_exponent },
            _max_multiplication_rate{ max_multiplication_rate },
            _min_val{ min_val },
            _is_const{ false }
        {
            if ((_min_val > _max_val) || (_init_val < _min_val) || (_init_val > _max_val) || (_SER_exponent < 0.) || (_max_multiplication_rate < 1.)) {
                std::runtime_error excp("naiveDG::CFL_number::CFL_number: incoherent CFL specification, check inputs.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
        }

        CFL_number& operator=(scalar val) { _val = val; return *this; }

        operator scalar() const { return _val; }

        template<typename Mesh>
        CFL_number& update(const Mesh &mesh)
        {
            if (!_is_const) {
                // SER formula:

                // median
                auto r_per_statevar = mesh.normalized_residual();
                std::for_each(r_per_statevar.begin(), r_per_statevar.end(), [&](auto &r) { r /= TIME_SCALING; });

                constexpr auto ms = decltype(r_per_statevar)::size / 2;
                std::nth_element(r_per_statevar.begin(), r_per_statevar.begin() + ms, r_per_statevar.end());
                const auto f = r_per_statevar[ms];

                //// mean
                //auto r_per_statevar = mesh.normalized_residual();
                //const auto f = std::accumulate(r_per_statevar.cbegin(), r_per_statevar.cend(), 0.) / decltype(r_per_statevar)::size;

                //// max
                //const auto r_per_statevar = mesh.normalized_residual();
                //const auto f = *std::max_element(r_per_statevar.cbegin(), r_per_statevar.cend());

                //// max scalar
                //const auto f = mesh.normalized_scalar_residual();


                const auto f_beta = std::max(eps, std::pow(f, _SER_exponent));

                _val = std::max(_min_val, std::min(_init_val / f_beta, std::min(_max_multiplication_rate * _val, _max_val)));

            }
            return *this;

        }


    private:

        scalar _val;
        scalar _init_val;
        scalar _max_val;
        scalar _SER_exponent;
        scalar _max_multiplication_rate;
        scalar _min_val;
        bool _is_const;

    };


}


#endif