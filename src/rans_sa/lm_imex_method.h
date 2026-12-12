#ifndef _NAIVEDG_LM_IMEX_METHOD_H_
#define _NAIVEDG_LM_IMEX_METHOD_H_
#pragma once


#include <deque>


#include "env.h"


//
// Defines the LM_IMEX_method, a helper struct to implement a Linear-Multistep
// IMEX method. See "IMEX extensions of linear multistep methods with general
// monotonicity and boundedness properties", by Willem Hundsdorfer, Steven J.Ruuth.
// See also http://lma.univ-pau.fr/meet/momas2007_paris/slides/Hundsdorfer.pdf, the
// "Conclusions" slide:
//
// "* IMEX LM methods have some advantages over IMEX RK methods:
//
//              –(slightly) better stability, much better monotonicity properties,
//              –better accuracy behaviour for stiff problems.
//
//    Of course, the IMEX RK methods are self-starting.
//
// * IMEX Adams methods not sufficiently stable/monotone for k >= 4.
//
// * Good results for the IMEX BDF and IMEX TVB schemes:
//
//              –the TVB class is more stable/monotone,
//              –the BDF class somewhat more accurate."
//
//


namespace naiveDG
{
    struct LM_IMEX_method
    {
        template<typename T, std::size_t N>
        struct buffer : private std::deque<T>
        {
            //
            // FIFO buffer of max. size N to store the data for
            // linear multistep methods. New values get
            // inserted at the beginning.
            //

            using base_type = std::deque<T>;

            using base_type::cbegin;
            using base_type::cend;

            using base_type::clear;


            void push(T&& x)
            {
                checksize();
                this->emplace_front(std::forward<T>(x));
            }

            void push(const T& x)
            {
                checksize();
                this->emplace_front(x);
            }

            template<typename It>
            void push(It first, It last)
            {
                checksize();
                this->emplace_front(first, last);
            }

            template<typename It, typename Extractor>
            void push(It first, It last, Extractor extract)
            {
                checksize();

                auto v = T(std::distance(first, last));
                for (auto &&vi : v) {
                    vi = extract(*first++);
                }
                this->emplace_front(std::move(v));

            }


        private:

            void checksize()
            {
                if (this->size() == N) {
                    this->pop_back();
                }
            }


        };

        template<typename B>
        struct is_buffer_specialization : std::false_type {};

        template<typename T, std::size_t N>
        struct is_buffer_specialization<buffer<T, N>> : std::true_type {};


        template<typename IMEXscheme,
                 typename StateIncrementType,
                 typename StatesBufferType, typename ExplicitBufferType, typename ImplicitBufferType,
                 typename CompleteStateType, typename StateExtractor>
        static void explicit_state_increment(StateIncrementType &Dstate,
                                             std::size_t num_states,
                                             scalar dt,
                                             const StatesBufferType &states_buffer,
                                             const ExplicitBufferType &explicit_buffer,
                                             const ImplicitBufferType &implicit_buffer,
                                             const CompleteStateType &current_explicit_evaluation,
                                             StateExtractor extract)
        {
            //
            // Calculates the explicit state increment for the chosen IMEXscheme.
            //

            static_assert(is_buffer_specialization<StatesBufferType>::value,
                "naiveDG::LM_IMEX_method::explicit_state_increment: StatesBufferType must be a specialization of the LM_IMEX_method::buffer class.");

            static_assert(is_buffer_specialization<ExplicitBufferType>::value,
                "naiveDG::LM_IMEX_method::explicit_state_increment: ExplicitBufferType must be a specialization of the LM_IMEX_method::buffer class.");

            static_assert(is_buffer_specialization<ImplicitBufferType>::value,
                "naiveDG::LM_IMEX_method::explicit_state_increment: ImplicitBufferType must be a specialization of the LM_IMEX_method::buffer class.");


#pragma omp parallel for schedule(static)
            for (auto count = 0; count < static_cast<int>(num_states); ++count) {
                auto &Du = Dstate[count] = 0.;

                Du += IMEXscheme::F_coeffs[0] * extract(current_explicit_evaluation[count]);
                auto eb = explicit_buffer.cbegin();
                for (auto iF = 1u; iF < std::tuple_size<decltype(IMEXscheme::F_coeffs)>::value; ++iF) {
                    Du += IMEXscheme::F_coeffs[iF] * (*eb++)[count];
                }

                auto ib = implicit_buffer.cbegin();
                for (auto iG = 0u; iG < std::tuple_size<decltype(IMEXscheme::G_coeffs)>::value; ++iG) {
                    Du += IMEXscheme::G_coeffs[iG] * (*ib++)[count];
                }

                Du *= dt;
                auto sb = states_buffer.cbegin();
                for (auto iu = 0u; iu < std::tuple_size<decltype(IMEXscheme::u_coeffs)>::value; ++iu) {
                    Du += IMEXscheme::u_coeffs[iu] * (*sb++)[count];
                }

            }

        }


#ifdef _MSC_VER
        // disable Visual Studio 2015 useless warning
        // ("'const' static/global data initialized with compiler generated default constructor fills the object with zeros")
#pragma warning(push)
#pragma warning(disable : 4268)
#endif

        struct Implicit_Euler
        {
            //
            // IMEX-Implicit_Euler:
            //
            // Du1_explicit = u0 + dt * F0
            // Du1_implicit = dt * G0
            //
            // u1 = Du1_explicit + Du1_implicit
            //

            static constexpr auto u_coeffs = std::array<scalar, 1>{ 1. };
            static constexpr auto F_coeffs = std::array<scalar, 1>{ 1. };
            static constexpr auto G_coeffs = std::array<scalar, 0>{};

            static constexpr scalar jac_factor = 1.;

        };

        struct BDF2
        {
            //
            // IMEX-BDF2 from "IMEX extensions of linear multistep methods with general monotonicity
            // and boundedness properties", by Willem Hundsdorfer, Steven J.Ruuth
            //
            // Du2_explicit = 4 / 3 * u1 - 1 / 3 * u0 + dt * (4 / 3 * F1 - 2 / 3 * F0)
            // Du2_implicit = 2 / 3 * dt * G2
            //
            // u2 = Du2_explicit + Du2_implicit
            //

            static constexpr auto u_coeffs = std::array<scalar, 2>{ 4. / 3., -1. / 3. };
            static constexpr auto F_coeffs = std::array<scalar, 2>{ 4. / 3., -2. / 3. };
            static constexpr auto G_coeffs = std::array<scalar, 0>{};

            static constexpr scalar jac_factor = 2. / 3.;

        };

        struct Adams2
        {
            //
            // IMEX-Adams2 from "IMEX extensions of linear multistep methods with general monotonicity
            // and boundedness properties", by Willem Hundsdorfer, Steven J.Ruuth
            //
            // Du2_explicit = u1 + dt * (3 / 2 * F1 - 1 / 2 * F0 + 3 / 8  * G1 + 1 / 16 * G0)
            // Du2_implicit = 9 / 16 * dt * G2
            //
            // u2 = Du2_explicit + Du2_implicit
            //

            static constexpr auto u_coeffs = std::array<scalar, 1>{ 1. };
            static constexpr auto F_coeffs = std::array<scalar, 2>{ 3. / 2., -1. / 2. };
            static constexpr auto G_coeffs = std::array<scalar, 2>{ 3. / 8., 1. / 16. };

            static constexpr scalar jac_factor = 9. / 16.;


        };

        struct TVB4
        {
            //
            // IMEX-TVB(4, 4) from "IMEX extensions of linear multistep methods with general monotonicity
            // and boundedness properties", by Willem Hundsdorfer, Steven J.Ruuth
            //
            // Du4_explicit = (21531 * u3 - 22753 * u2 + 12245 * u1 - 2831 * u0) / 8192 +
            //                dt * (13261 * F3 - 75029 / 3 * F2 + 54799 / 3 * F1 - 15245 / 3 * F0) / 8192 +
            //                dt * (-3567 * G3 + 697 / 3 * G2 + 4315 / 3 * G1 - 41 * 64 / 3 * G0) / 8192
            // Du4_implicit = 4207. / 8192. * dt * G4
            //
            // u4 = Du4_explicit + Du4_implicit
            //

            static constexpr auto u_coeffs = std::array<scalar, 4>{ 21531. / 8192., -22753. / 8192., 12245. / 8192., -2831. / 8192. };
            static constexpr auto F_coeffs = std::array<scalar, 4>{ 13261. / 8192., -75029. / 24576., 54799. / 24576., -15245. / 24576. };
            static constexpr auto G_coeffs = std::array<scalar, 4>{ -3567. / 8192., 697. / 24576., 4315. / 24576., -41. / 384. };

            static constexpr scalar jac_factor = 4207. / 8192.;

        };

        struct BDF4
        {
            //
            // IMEX-BDF4 from "IMEX extensions of linear multistep methods with general monotonicity
            // and boundedness properties", by Willem Hundsdorfer, Steven J.Ruuth
            //
            // Du4_explicit = (48 * u3 - 36 * u2 + 16 * u1 - 3 * u0) / 25 +
            //                dt * (48 * F3 - 72 * F2 + 48 * F1 - 12 * F0) / 25
            // Du4_implicit = 12 / 25 * dt * G4
            //
            // u4 = Du4_explicit + Du4_implicit
            //

            static constexpr auto u_coeffs = std::array<scalar, 4>{ 48. / 25., -36. / 25., 16. / 25., -3. / 25. };
            static constexpr auto F_coeffs = std::array<scalar, 4>{ 48. / 25., -72. / 25., 48. / 25., -12. / 25. };
            static constexpr auto G_coeffs = std::array<scalar, 0>{};

            static constexpr scalar jac_factor = 12. / 25.;

        };

        struct TVB5
        {
            //
            // IMEX-TVB(5, 5) from "IMEX extensions of linear multistep methods with general monotonicity
            // and boundedness properties", by Willem Hundsdorfer, Steven J.Ruuth
            //
            // Du5_explicit = (2 * 13553 * u4 - 38121 * u3 + 4 * 7315 * u2 - 2 * 6161 * u1 + 2269 * u0) / 8192 +
            //                dt * (10306951. / 5898240. * F4 - 13656497. / 2949120. * F3 + 1249949. / 245760. * F2 - 7937687. / 2949120 * F1 + 3387361. / 5898240. * F0) +
            //                dt * (-4118249. / 5898240. * G4 + 768703. / 2949120. * G3 + 47849. / 245760. * G2 - 725087. / 2949120. * G1 + 502321. / 5898240. * G0)
            // Du5_implicit = 4007. / 8192. * dt * G5
            //
            // u5 = Du5_explicit + Du5_implicit
            //

            static constexpr auto u_coeffs = std::array<scalar, 5>{ 13553. / 4096., -38121. / 8192., 7315. / 2048., -6161. / 4096., 2269. / 8192. };
            static constexpr auto F_coeffs = std::array<scalar, 5>{ 10306951. / 5898240., -13656497. / 2949120., 1249949. / 245760., -7937687. / 2949120., 3387361. / 5898240. };
            static constexpr auto G_coeffs = std::array<scalar, 5>{ -4118249. / 5898240., 768703. / 2949120., 47849. / 245760., -725087. / 2949120., 502321. / 5898240. };

            static constexpr scalar jac_factor = 4007. / 8192.;

        };

        struct BDF5
        {
            //
            // IMEX-BDF5 from "IMEX extensions of linear multistep methods with general monotonicity
            // and boundedness properties", by Willem Hundsdorfer, Steven J.Ruuth
            //
            // Du5_explicit = (300 * u4 - 300 * u3 + 200 * u2 - 75 * u1 + 12 * u0) / 137 +
            //                dt * (300. * F4 - 600. * F3 + 600. * F2 - 300 * F1 + 60 * F0) / 137
            // Du5_implicit = 60 / 137 * dt * G5
            //
            // u5 = Du5_explicit + Du5_implicit
            //

            static constexpr auto u_coeffs = std::array<scalar, 5>{ 300. / 137., -300. / 137., 200. / 137., -75. / 137., 12. / 137. };
            static constexpr auto F_coeffs = std::array<scalar, 5>{ 300. / 137., -600. / 137., 600. / 137., -300. / 137., 60. / 137. };
            static constexpr auto G_coeffs = std::array<scalar, 0>{};

            static constexpr scalar jac_factor = 60. / 137.;

        };

#ifdef _MSC_VER
#pragma warning(pop)
#endif


    };


}


#endif
