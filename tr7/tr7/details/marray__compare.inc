#pragma once


//
// Include file for the marray.h template. Implements logical comparison operations
// through helper functions that should be kept from the user.
// Should be included before the definitions of the Marray template classes 
// logical operators.
//


namespace tr7
{

    namespace tr7details
    {

        // logical operators: <Marray, Marray>
#define __BINARY_MARRAY_MARRAY_COMP(_COMP, _OPstr) const bool dims_ok(lhs.dims() == rhs.dims()); \
                                                   if (dims_ok) { \
                                                          Marray<logical, Rank> ret(lhs.dims()); \
                                                           auto itl{ lhs.cbegin() }; \
                                                           auto itr{ rhs.cbegin() }; \
                                                           for (auto &&r : ret) { \
                                                               r = static_cast<logical>(_COMP); ++itl; ++itr; \
                                                             } return ret; \
                                                   } \
                                                   else { std::runtime_error excp("tr7::operator" _OPstr ": operand dimensions must agree."); \
                                                          std::cerr << excp.what() << std::endl; throw excp; }

#define __MARRAY_MARRAY_COMPARE(_FUNNAME, _ENABLE, _COMP, _OPstr) template<typename T, std::size_t Rank> \
                                                                  inline Marray<logical, Rank> _FUNNAME(const Marray<T, Rank> &lhs, const Marray<T, Rank> &rhs, \
                                                                  typename std::enable_if_t<_ENABLE<T>::value, T>* = nullptr) noexcept(false) \
                                                                  { \
                                                                      __BINARY_MARRAY_MARRAY_COMP(_COMP, _OPstr) \
                                                                  }

        __MARRAY_MARRAY_COMPARE(__comp_Marray_to_Marray_eq, tr7::is_floating_point_or_complex, tr7::eq_fp(*itl, *itr), "==")
        __MARRAY_MARRAY_COMPARE(__comp_Marray_to_Marray_eq, !tr7::is_floating_point_or_complex, *itl == *itr, "==")
        __MARRAY_MARRAY_COMPARE(__comp_Marray_to_Marray_ne, tr7::is_floating_point_or_complex, !tr7::eq_fp(*itl, *itr), "!=")
        __MARRAY_MARRAY_COMPARE(__comp_Marray_to_Marray_ne, !tr7::is_floating_point_or_complex, *itl != *itr, "!=")
        __MARRAY_MARRAY_COMPARE(__comp_Marray_to_Marray_le, tr7::is_floating_point_or_complex, (tr7::eq_fp(*itl, *itr) || (*itl < *itr)), "<=")
        __MARRAY_MARRAY_COMPARE(__comp_Marray_to_Marray_le, !tr7::is_floating_point_or_complex, *itl <= *itr, "<=")
        __MARRAY_MARRAY_COMPARE(__comp_Marray_to_Marray_ge, tr7::is_floating_point_or_complex, (tr7::eq_fp(*itl, *itr) || (*itl > *itr)), ">=")
        __MARRAY_MARRAY_COMPARE(__comp_Marray_to_Marray_ge, !tr7::is_floating_point_or_complex, *itl >= *itr, ">=")
        template<typename T, std::size_t Rank>
        inline Marray<logical, Rank> __comp_Marray_to_Marray_lt(const Marray<T, Rank> &lhs, const Marray<T, Rank> &rhs) noexcept(false) { __BINARY_MARRAY_MARRAY_COMP(*itl < *itr, "<") }
        template<typename T, std::size_t Rank>
        inline Marray<logical, Rank> __comp_Marray_to_Marray_gt(const Marray<T, Rank> &lhs, const Marray<T, Rank> &rhs) noexcept(false) { __BINARY_MARRAY_MARRAY_COMP(*itl > *itr, ">") }
        template<typename T, std::size_t Rank>
        inline Marray<logical, Rank> __negate_Marray(const Marray<T, Rank> &arg,
            typename std::enable_if_t<tr7::is_floating_point_or_complex<T>::value, T>* = nullptr)
        {
            Marray<logical, Rank> ret(arg.dims());
            auto ita{ arg.cbegin() };
            for (auto &&r : ret) {
                r = static_cast<logical>(
                    tr7::eq_fp(*ita, static_cast<T>(0.)) ?
                    static_cast<logical>(true) : static_cast<logical>(false)
                    );
                ++ita;
            }
            return ret;
        }
        template<typename T, std::size_t Rank>
        inline Marray<logical, Rank> __negate_Marray(const Marray<T, Rank> &arg,
            typename std::enable_if_t<!tr7::is_floating_point_or_complex<T>::value, T>* = nullptr)
        {
            Marray<logical, Rank> ret(arg.dims());
            auto ita{ arg.cbegin() };
            for (auto &&r : ret) {
                r = static_cast<logical>(!*ita);
                ++ita;
            }
            return ret;
        }
        __MARRAY_MARRAY_COMPARE(__logical_Marray_with_Marray_and, tr7::is_floating_point_or_complex, !(tr7::eq_fp(*itl, static_cast<T>(0)) || tr7::eq_fp(*itr, static_cast<T>(0))), "&&")
        __MARRAY_MARRAY_COMPARE(__logical_Marray_with_Marray_and, !tr7::is_floating_point_or_complex, (*itl && *itr), "&&")
        __MARRAY_MARRAY_COMPARE(__logical_Marray_with_Marray_or, tr7::is_floating_point_or_complex, !(tr7::eq_fp(*itl, static_cast<T>(0)) && tr7::eq_fp(*itr, static_cast<T>(0))), "||")
        __MARRAY_MARRAY_COMPARE(__logical_Marray_with_Marray_or, !tr7::is_floating_point_or_complex, (*itl || *itr), "||")
        

        // logical operators: <Marray, scalar> and <scalar, Marray>
#define __BINARY_MARRAY_SCALAR_COMP(_COMP, _OPstr) Marray<logical, Rank> ret(lhs.dims()); \
                                                   auto itl{ lhs.cbegin() }; \
                                                   for (auto &&r : ret) { \
                                                       r = static_cast<logical>(_COMP); ++itl; \
                                                     } return ret;

#define __MARRAY_SCALAR_COMPARE(_FUNNAME, _ENABLE, _COMP, _OPstr) template<typename T, std::size_t Rank> \
                                                                  inline Marray<logical, Rank> _FUNNAME(const Marray<T, Rank> &lhs, const  T rhs, \
                                                                  typename std::enable_if_t<_ENABLE<T>::value, T>* = nullptr) \
                                                                  { \
                                                                      __BINARY_MARRAY_SCALAR_COMP(_COMP, _OPstr) \
                                                                  }

        __MARRAY_SCALAR_COMPARE(__comp_Marray_to_scalar_eq, tr7::is_floating_point_or_complex, tr7::eq_fp(*itl, rhs), "==")
        __MARRAY_SCALAR_COMPARE(__comp_Marray_to_scalar_eq, !tr7::is_floating_point_or_complex, *itl == rhs, "==")
        __MARRAY_SCALAR_COMPARE(__comp_Marray_to_scalar_ne, tr7::is_floating_point_or_complex, !tr7::eq_fp(*itl, rhs), "!=")
        __MARRAY_SCALAR_COMPARE(__comp_Marray_to_scalar_ne, !tr7::is_floating_point_or_complex, *itl != rhs, "!=")
        __MARRAY_SCALAR_COMPARE(__comp_Marray_to_scalar_le, tr7::is_floating_point_or_complex, (tr7::eq_fp(*itl, rhs) || (*itl < rhs)), "<=")
        __MARRAY_SCALAR_COMPARE(__comp_Marray_to_scalar_le, !tr7::is_floating_point_or_complex, *itl <= rhs, "<=")
        __MARRAY_SCALAR_COMPARE(__comp_Marray_to_scalar_ge, tr7::is_floating_point_or_complex, (tr7::eq_fp(*itl, rhs) || (*itl > rhs)), ">=")
        __MARRAY_SCALAR_COMPARE(__comp_Marray_to_scalar_ge, !tr7::is_floating_point_or_complex, *itl >= rhs, ">=")
        template<typename T, std::size_t Rank>
        inline Marray<logical, Rank> __comp_Marray_to_scalar_lt(const Marray<T, Rank> &lhs, T rhs) { __BINARY_MARRAY_SCALAR_COMP(*itl < rhs, "<") }
        template<typename T, std::size_t Rank>
        inline  Marray<logical, Rank> __comp_Marray_to_scalar_gt(const Marray<T, Rank> &lhs, T rhs) { __BINARY_MARRAY_SCALAR_COMP(*itl > rhs, ">") }
        template<typename T, std::size_t Rank>
        inline Marray<logical, Rank> __logical_Marray_with_scalar_and(const Marray<T, Rank> &lhs, T rhs,
            typename std::enable_if_t<tr7::is_floating_point_or_complex<T>::value, T>* = nullptr)
        {
            if (tr7::eq_fp(rhs, static_cast<T>(0))) {
                return Marray<logical, Rank>(lhs.dims(), static_cast<logical>(0));
            }
            else {
                return __comp_Marray_to_scalar_ne(lhs, static_cast<T>(0), static_cast<T *>(nullptr));
            }
        }
        template<typename T, std::size_t Rank>
        inline Marray<logical, Rank> __logical_Marray_with_scalar_and(const Marray<T, Rank> &lhs, T rhs,
            typename std::enable_if_t<!tr7::is_floating_point_or_complex<T>::value, T>* = nullptr)
        {
            if (!rhs) {
                return Marray<logical, Rank>(lhs.dims(), static_cast<logical>(0));
            }
            else {
                return __comp_Marray_to_scalar_ne(lhs, static_cast<T>(0), static_cast<T *>(nullptr));
            }
        }
        template<typename T, std::size_t Rank>
        inline Marray<logical, Rank> __logical_Marray_with_scalar_or(const Marray<T, Rank> &lhs, T rhs,
            typename std::enable_if_t<tr7::is_floating_point_or_complex<T>::value, T>* = nullptr)
        {
            if (!tr7::eq_fp(rhs, static_cast<T>(0))) {
                return Marray<logical, Rank>(lhs.dims(), static_cast<logical>(1));
            }
            else {
                return __comp_Marray_to_scalar_ne(lhs, static_cast<T>(0), static_cast<T *>(nullptr));
            }
        }
        template<typename T, std::size_t Rank>
        inline Marray<logical, Rank> __logical_Marray_with_scalar_or(const Marray<T, Rank> &lhs, T rhs,
            typename std::enable_if_t<!tr7::is_floating_point_or_complex<T>::value, T>* = nullptr)
        {
            if (rhs) {
                return Marray<logical, Rank>(lhs.dims(), static_cast<logical>(1)); 
            }
            else {
                return __comp_Marray_to_scalar_ne(lhs, static_cast<T>(0), static_cast<T *>(nullptr));
            }
        }


        // logical functions that return bool: they compare <Marray, Marray>, and don't raise an exception if lhs.dims() != rhs.dims() (in this case, they return false)
#define __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER(_FUNNAME_INNER, _OP) template<typename T, std::size_t Rank> \
                                                                      inline bool _FUNNAME_INNER(const Marray<T, Rank> &lhs, const Marray<T, Rank> &rhs, \
                                                                                          typename std::enable_if_t<!tr7::is_floating_point_or_complex<T>::value, T>* = nullptr) noexcept \
                                                                      { \
                                                                          return _OP(static_cast<const typename Marray<T, Rank>::container_type &>(lhs), static_cast<const typename Marray<T, Rank>::container_type &>(rhs)); \
                                                                      }

#define __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER_FP(_FUNNAME_INNER, _FPCOND) template<typename T, std::size_t Rank> \
                                                                             inline bool _FUNNAME_INNER(const Marray<T, Rank> &lhs, const Marray<T, Rank> &rhs, \
                                                                                                 typename std::enable_if_t<tr7::is_floating_point_or_complex<T>::value, T>* = nullptr) noexcept \
                                                                             { \
                                                                                 const bool dims_ok{ lhs.dims() == rhs.dims() }; \
                                                                                 if (dims_ok) { \
                                                                                        auto itr{ rhs.cbegin() }; \
                                                                                        for (auto l : lhs) { \
                                                                                            if (!(_FPCOND)) { \
                                                                                             return false; \
                                                                                         } ++itr;  \
                                                                                          } return true; \
                                                                                 } \
                                                                                 else { return false; } \
                                                                             } 

        __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER(__comp_Marray_to_Marray_boolreturn_eq, operator==)
        __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER_FP(__comp_Marray_to_Marray_boolreturn_eq, tr7::eq_fp(l, *itr))
        __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER(__comp_Marray_to_Marray_boolreturn_ne, operator!=)
        __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER_FP(__comp_Marray_to_Marray_boolreturn_ne, !tr7::eq_fp(l, *itr))
        __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER(__comp_Marray_to_Marray_boolreturn_le, operator<=)
        __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER_FP(__comp_Marray_to_Marray_boolreturn_le, (tr7::eq_fp(l, *itr) || (l < *itr)))
        __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER(__comp_Marray_to_Marray_boolreturn_ge, operator<=)
        __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER_FP(__comp_Marray_to_Marray_boolreturn_ge, (tr7::eq_fp(l, *itr) || (l > *itr)))
        template<typename T, std::size_t Rank> 
        inline bool __comp_Marray_to_Marray_boolreturn_lt(const Marray<T, Rank> &lhs, const Marray<T, Rank> &rhs) noexcept { return operator<(static_cast<const typename Marray<T, Rank>::container_type &>(lhs), static_cast<const typename Marray<T, Rank>::container_type &>(rhs)); }
        template<typename T, std::size_t Rank> 
        inline bool __comp_Marray_to_Marray_boolreturn_gt(const Marray<T, Rank> &lhs, const Marray<T, Rank> &rhs) noexcept { return operator>(static_cast<const typename Marray<T, Rank>::container_type &>(lhs), static_cast<const typename Marray<T, Rank>::container_type &>(rhs)); }


    }


}


// macro cleanup
#undef __BINARY_MARRAY_MARRAY_COMP
#undef __MARRAY_MARRAY_COMPARE
#undef __BINARY_MARRAY_SCALAR_COMP
#undef __MARRAY_SCALAR_COMPARE
#undef __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER
#undef __MARRAY_MARRAY_COMPARE_BOOLRETURN_INNER_FP
