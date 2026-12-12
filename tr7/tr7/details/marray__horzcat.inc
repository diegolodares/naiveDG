#pragma once


//
// Include file for the marray.h template. Implements the horizontal-concatenation operation for matrices (Marray<T, 2>).
// Should be included before the definition of the tr7::hcat function (see marray.h)
//


namespace tr7
{

    namespace tr7details
    {

        // check if two vectors can form contiguous columns (== they have the same size)
        template<class Mlhs, class Mrhs,
            typename std::enable_if_t<
            (is_tr7_marray<Mlhs>::value || is_tr7_marray__slice<Mlhs>::value) &&
            (is_tr7_marray<Mrhs>::value || is_tr7_marray__slice<Mrhs>::value) &&
            (Mlhs::rank == Mrhs::rank) && (Mlhs::rank == 1) && 
            (std::is_same<typename Mlhs::value_type, typename Mrhs::value_type>::value)>* = nullptr>
        inline bool check_if_cols(const Mlhs &first, const Mrhs &second)
        {
            return first.size() == second.size();
        }

        // check if a matrix and a vector can form contiguous columns (== matrix's no. of rows equals the vector's size)
        template<class Mlhs, class Mrhs,
            typename std::enable_if_t<
            (is_tr7_marray<Mlhs>::value || is_tr7_marray__slice<Mlhs>::value) &&
            (is_tr7_marray<Mrhs>::value || is_tr7_marray__slice<Mrhs>::value) &&
            (Mlhs::rank == 2) && (Mrhs::rank == 1) &&
            (std::is_same<typename Mlhs::value_type, typename Mrhs::value_type>::value)>* = nullptr>
        inline bool check_if_cols(const Mlhs &first, const Mrhs &second)
        {
            return first.rows() == second.size();
        }

        // check if a vector and a matrix can form contiguous columns (== matrix's no. of rows equals the vector's size)
        template<class Mlhs, class Mrhs,
            typename std::enable_if_t<
            (is_tr7_marray<Mlhs>::value || is_tr7_marray__slice<Mlhs>::value) &&
            (is_tr7_marray<Mrhs>::value || is_tr7_marray__slice<Mrhs>::value) &&
            (Mlhs::rank == 1) && (Mrhs::rank == 2) &&
            (std::is_same<typename Mlhs::value_type, typename Mrhs::value_type>::value)>* = nullptr>
        inline bool check_if_cols(const Mlhs &first, const Mrhs &second)
        {
            return first.size() == second.rows();
        }

        // check if two matrices can form contiguous columns (== they have the same no. of rows)
        template<class Mlhs, class Mrhs,
            typename std::enable_if_t<
            (is_tr7_marray<Mlhs>::value || is_tr7_marray__slice<Mlhs>::value) &&
            (is_tr7_marray<Mrhs>::value || is_tr7_marray__slice<Mrhs>::value) &&
            (Mlhs::rank == 2) && (Mrhs::rank == 2) &&
            (std::is_same<typename Mlhs::value_type, typename Mrhs::value_type>::value)>* = nullptr>
        inline bool check_if_cols(const Mlhs &first, const Mrhs &second)
        {
            return first.rows() == second.rows();
        }

        // check if a vector and a scalar can form contiguous columns (== vector's size must be 1, since we consider vectors as columns)
        template<class Mlhs, typename T,
            typename std::enable_if_t<
            (is_tr7_marray<Mlhs>::value || is_tr7_marray__slice<Mlhs>::value) &&
            (!is_tr7_marray<T>::value && !is_tr7_marray__slice<T>::value) &&
            (Mlhs::rank == 1) &&
            (std::is_same<typename Mlhs::value_type, T>::value)>* = nullptr>
        inline bool check_if_cols(const Mlhs &first, T second)
        {
            (void)second;
            return first.size() == 1;
        }

        // check if a scalar and a vector can form contiguous columns (== vector's size must be 1, since we consider vectors as columns)
        template<typename T, class Mrhs,
            typename std::enable_if_t<
            (is_tr7_marray<Mrhs>::value || is_tr7_marray__slice<Mrhs>::value) &&
            (!is_tr7_marray<T>::value && !is_tr7_marray__slice<T>::value) &&
            (Mrhs::rank == 1) &&
            (std::is_same<T, typename Mrhs::value_type>::value)>* = nullptr>
        inline bool check_if_cols(T first, const Mrhs &second)
        {
            (void)first;
            return second.size() == 1;
        }

        // check if a matrix and a scalar can form contiguous columns (== matrix has 1 row)
        template<class Mlhs, class T,
            typename std::enable_if_t<
            (is_tr7_marray<Mlhs>::value || is_tr7_marray__slice<Mlhs>::value) &&
            (!is_tr7_marray<T>::value && !is_tr7_marray__slice<T>::value) &&
            (Mlhs::rank == 2) &&
            (std::is_same<typename Mlhs::value_type, T>::value)>* = nullptr>
        inline bool check_if_cols(const Mlhs &first, T second)
        {
            (void)second;
            return first.rows() == 1;
        }

        // check if a scalar and a matrix can form contiguous columns (== matrix has 1 row)
        template<typename T, class Mrhs,
            typename std::enable_if_t<
            (is_tr7_marray<Mrhs>::value || is_tr7_marray__slice<Mrhs>::value) &&
            (!is_tr7_marray<T>::value && !is_tr7_marray__slice<T>::value) &&
            (Mrhs::rank == 2) &&
            (std::is_same<T, typename Mrhs::value_type>::value)>* = nullptr>
        inline bool check_if_cols(T first, const Mrhs &second)
        {
            (void)first;
            return second.rows() == 1;
        }

        // check if a two scalars can form contiguous columns (== true)
        template<typename T, typename U,
            typename std::enable_if_t<
            std::is_scalar<T>::value && std::is_scalar<U>::value &&
            !is_tr7_marray<T>::value && !is_tr7_marray<U>::value &&
            !is_tr7_marray__slice<T>::value && !is_tr7_marray__slice<U>::value>* = nullptr>
        inline bool check_if_cols(T first, U second)
        {
            (void)first;
            (void)second;
            return true;
        }
    
        // check_if_cols caller
        template<typename First, typename Second, typename...Args>
        inline bool check_if_cols(const First& first, const Second& second, const Args&...args)
        {
            return check_if_cols(first, second) && check_if_cols(first, args...);
        }

        // horzcat impl
        template<typename T, typename First, typename...Args>
        inline Marray<T, 2> __horzcat_impl(std::size_t rows, const First& first, const Args&...args) noexcept(false)
        {
            auto contents{ Marray<T, 1>{ first, args... } }; // cannot be const auto so that we can move it

            const auto cols{ contents.size() / rows };
            const bool consistent(!(contents.size() % rows) && check_if_cols(first, args...));
            if (consistent) {
                return Marray<T, 2>({ rows, cols }, std::move(contents));
            }
            else {
                std::runtime_error excp("tr7::tr7details::__horzcat_impl: defined array is inconsistent. Its dimensions do not match with the supplied data size.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
        }

        // leading scalar: the resulting matrix can only have 1 row
        template<typename First, typename...Args>
        inline Marray<First, 2> __horzcat(typename std::enable_if_t<
            std::is_scalar<First>::value,
            First>*, const First& first, const Args&...args)
        {
            const std::size_t rows = 1;
            return __horzcat_impl<First>(rows, first, args...);
        }

        // leading array: the first argument sets the number of rows
        template<typename First, typename...Args>
        inline Marray<typename First::value_type, 2> __horzcat(typename std::enable_if_t<
            (is_tr7_marray<First>::value || is_tr7_marray__slice<First>::value),
            First>*, const First& first, const Args&...args)
        {
            const std::size_t rows = first.dims(0);
            return __horzcat_impl<typename First::value_type>(rows, first, args...);
        }

    }


}
