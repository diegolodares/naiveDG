#pragma once


//
// Include file for the marray.h template. Implements the basic behaviour that all Marray specializations
// should share. Should be included after the forward declarations at the start of the marray.h file
//


namespace tr7
{

    namespace tr7details
    {

        template<typename T, std::size_t Rank, class Container>
        class Marray__base : public Container
        {

            static_assert(std::is_same<T, typename Container::value_type>::value, 
                "tr7::tr7details::Marray__base:: the value_type of the underlying container is not the same as the Marray__base's one.");


            // to establish equalities between Marrays of different ranks and types
            template<typename U, std::size_t R, class C>
            friend class Marray__base;

            // accessor friends
            friend class tr7::mask;
            friend class tr7::squad;

            // slice 
            template<typename U, std::size_t R, class C>
            friend class tr7details::Marray__slice;


        public:

            using value_type = T;
            using dims_type = _marray__basic_dims_type<Rank>;
            using container_type = Container;
            using iterator = typename Container::iterator;
            using reverse_iterator = typename Container::reverse_iterator;
            using const_iterator = typename Container::const_iterator;
            using const_reverse_iterator = typename Container::const_reverse_iterator;

            static constexpr const std::size_t rank = Rank;


            // std::vector<bool> does not provide true pointers to its contents, so...
            static_assert(!(std::is_same<Container, std::vector<T>>::value && std::is_same<T, bool>::value),
                "tr7::tr7details::Marray__base: bool is not an adequate type for storing in a Marray, use tr7::logical instead.");


        protected:

            // data members
            dims_type _dims;

            Marray__base() = default;

#define __CHECK_SIZE const auto num_zerodims{ std::count(_dims.cbegin(), _dims.cend(), static_cast<std::size_t>(0)) }; \
                     if ((num_zerodims != 0) && (num_zerodims != rank)) { \
                        std::runtime_error excp("tr7::tr7details::Marray__base::Marray__base: one dimension cannot be equal to zero while the rest are not."); \
                        std::cerr << excp.what() << std::endl; throw excp; \
                     }

            explicit Marray__base(dims_type dims) noexcept(false) : Container(std::accumulate(dims.cbegin(), dims.cend(), static_cast<std::size_t>(1), std::multiplies<std::size_t>())), _dims{ dims } { __CHECK_SIZE }
            Marray__base(dims_type dims, const T& val) noexcept(false) : Container(std::accumulate(dims.cbegin(), dims.cend(), static_cast<std::size_t>(1), std::multiplies<std::size_t>()), val), _dims{ dims } { __CHECK_SIZE }
            Marray__base(std::initializer_list<T> &&ilist) : Container(std::forward<std::initializer_list<T>>(ilist)), _dims{ ilist.size() } {}

#define __CHECK_CONSISTENCY const auto dims_prod{ std::accumulate(_dims.cbegin(), _dims.cend(), static_cast<std::size_t>(1), std::multiplies<std::size_t>()) }; \
                            if (dims_prod != this->size()) { \
                                std::runtime_error excp("tr7::tr7details::Marray__base::Marray__base: the defined array is inconsistent. Its dimensions do not match with the supplied data size."); \
                                std::cerr << excp.what() << std::endl; throw excp; \
                            }

            Marray__base(dims_type dims, std::initializer_list<T> &&ilist) noexcept(false) : Container(std::forward<std::initializer_list<T>>(ilist)), _dims{ dims } { __CHECK_SIZE
                __CHECK_CONSISTENCY }
            Marray__base(dims_type dims, const Container &other) noexcept(false) : Container(other), _dims{ dims } { __CHECK_SIZE
                __CHECK_CONSISTENCY }
            Marray__base(dims_type dims, Container &&other) noexcept(false) : Container(std::forward<Container>(other)), _dims{ dims } { __CHECK_SIZE
                __CHECK_CONSISTENCY }

            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 1>* = nullptr>
            Marray__base(std::size_t size, const T& val) : Container(size, val), _dims{ size } {}


            // writing this has a HUGE effect on performance... allows inlining of std::vector move constructor and move assignment
            Marray__base(const Marray__base &other) = default;
            Marray__base& operator=(const Marray__base &other) = default;
            Marray__base(Marray__base &&other) = default;
            Marray__base& operator=(Marray__base &&other) = default;
            
            // contents-modifier methods that should always remain hidden to the user
            // (since they modify the container without the appropriate modification of _dims)
            using Container::operator=;
            using Container::assign;
            using Container::insert;
            using Container::emplace;
            using Container::erase;
            using Container::emplace_back;
            using Container::pop_back;
            using Container::resize;
            using Container::swap;
            using Container::data; // note: does not exist in VS2015, use the "ptr" method instead

            // push_back
            // writing the default push_back like this has better inlining than just using Container::push_back
            void push_back(const T &val) { Container::push_back(val); }
            void push_back(T&& val) { Container::push_back(val); }
            template<class SomeContainer,
                     typename std::enable_if_t<tr7::is_iterable<SomeContainer>::value>* = nullptr>
            void push_back(const SomeContainer &val)
            {
                for (const auto &v : val) {
                    push_back(v);
                }
            }

            template<std::size_t R = Rank,
                     typename std::enable_if_t<R == 1>* = nullptr>
            void push_back(const tr7::Vector3d &val)
            {
                push_back(val.x());
                push_back(val.y());
                push_back(val.z());
            }
            template<typename It, std::size_t R, class SomeContainer>
            void push_back(const Marray__slice<It, R, SomeContainer> &val)
            {
                auto itr{ val._obegin };
                for (std::size_t count = 0; count != val._osquad._length; ++count) {
                    itr = val.next(itr, count);
                    push_back(*itr);
                }

            }

            template<typename First, typename...Args>
            void _multiple_push_back(const First &f, const Args&...args)
            {
                push_back(f);
                _multiple_push_back<get_first_type_t<Args...>>(args...);
            }
            template<typename Last>
            void _multiple_push_back(const Last &l)
            {
                push_back(l);
            }


        public:

            constexpr dims_type dims() const { return _dims; }
            constexpr std::size_t dims(std::size_t pos) const { return _dims.at(pos); }
            constexpr std::size_t ndims() const { return rank; }
            constexpr std::size_t numel() const { return this->size(); }

            void clear() noexcept { _dims.fill(0); Container::clear(); }

            T* ptr(std::size_t pos = 0) noexcept { return &(Container::operator[](pos)); }
            const T* ptr(std::size_t pos = 0) const noexcept { return &(Container::operator[](pos)); }

            Container to_vector() const noexcept { return *this; }

            // public constructor so that user can write "Marray += Marray__slice" (+=, -=)
            template<typename U, class SomeContainer>
            Marray__base(const tr7details::Marray__slice<U, Rank, SomeContainer> &rhs) : Container(rhs._osquad._length), _dims{ rhs._dims }
            {
                auto rit{ rhs._obegin };
                std::size_t count{ 0 };
                for (auto &&c : *this) {
                    rit = rhs.next(rit, count);
                    c = T(*rit);
                    ++count;
                }
            }

            // DELETED FUNCTION: copy assignment between Marrays of different ranks: use the "fill" method for this
            template<std::size_t Rank_rhs, class SomeContainer, std::size_t R = Rank,
                     typename std::enable_if_t<R != Rank_rhs>* = nullptr>
            Marray__base& operator=(Marray__base<T, Rank_rhs, SomeContainer>) = delete;

            // movement of the contents: conserves _dims, changes contents
            // it is not an assignment since _dims remain the same
            template<std::size_t Rank_rhs, class SomeContainer>
            Marray__base& fill(Marray__base<T, Rank_rhs, SomeContainer> &&other) noexcept(false)
            {
                const bool sizes_ok{ other.size() == this->size() };
                if (sizes_ok) {
                    this->operator=(std::move(other));
                }
                else {
                    std::runtime_error excp("tr7::tr7details::Marray__base::fill: moving contents between arrays of different rank "
                        "requires both arrays to have the same size.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
                return *this;
            }

            // copy assignment with a Marray of different type
            template<typename U, class SomeContainer, 
                     typename Tme = T,
                     typename std::enable_if_t<!std::is_same<U, Tme>::value>* = nullptr>
            Marray__base& operator=(const Marray__base<U, Rank, SomeContainer> &other)
            {
                _dims = other._dims;
                this->assign(other.cbegin(), other.cend());
                this->shrink_to_fit();
                return *this;
            }

            template<typename U, class SomeContainer>
            Marray__base& operator=(const tr7details::Marray__slice<U, Rank, SomeContainer> &rhs)
            {
                const auto newsize{ rhs._osquad._length };

                if (rhs._origin != this) {
                    // simple assignment
                    resize(newsize);
                    auto rit{ rhs._obegin };
                    auto cit{ this->begin() };
                    for (std::size_t count = 0; count < rhs._osquad._length; ++count) {
                        rit = rhs.next(rit, count);
                        *cit = T(*rit);
                        ++cit;
                    }
                    this->shrink_to_fit();
                }
                else {
                    // assigning a range of v to v itself... must make a temporary

                    static_assert(!std::is_pointer<Container>::value,
                        "tr7::tr7details::Marray__base::operator=: possible memory leak, please check.");

                    Container temp(newsize);
                    auto rit{ rhs._obegin };
                    std::size_t count{ 0 };
                    for (auto &&t : temp) {
                        rit = rhs.next(rit, count);
                        t = T(*rit);
                        ++count;
                    }
                    this->operator=(std::move(temp));
                }

                _dims = rhs._dims;

                return *this;
            }

            Marray__base& operator=(T rhs)
            {
                if (!this->empty()) {
                    // _dims left untouched
                    std::fill(this->begin(), this->end(), rhs);
                }
                else {
                    // must change _dims, set all of them to 1
                    push_back(rhs);
                    _dims.fill(1);
                }
                return *this;
            }

            template<typename Fun_t = typename std::function<T(T)>>
            Marray__base& arrayfun(Fun_t f)
            {
                std::transform(this->cbegin(), this->cend(), this->begin(), f);
                return *this;
            }

            // math methods:
            T max() const
            {
                return *std::max_element(this->cbegin(), this->cend());
            }
            T min() const
            {
                return *std::min_element(this->cbegin(), this->cend());
            }
            T maxabs() const
            {
                T ret{ std::abs(this->front()) };
                for (auto it = std::next(this->cbegin()); it != this->cend(); ++it) {
                    const auto absc = std::abs(*it);
                    if (absc > ret) {
                        ret = absc;
                    }
                }
                return ret;
            }
            T minabs() const
            {
                T ret{ std::abs(this->front()) };
                for (auto it = std::next(this->cbegin()); it != this->cend(); ++it) {
                    const auto absc = std::abs(*it);
                    if (absc < ret) {
                        ret = absc;
                    }
                }
                return ret;
            }
            T sum() const
            {
                return std::accumulate(this->cbegin(), this->cend(), static_cast<T>(0));
            }
            T sumsqr() const
            {
                return std::inner_product(this->cbegin(), this->cend(),
                    this->cbegin(), static_cast<T>(0));
            }
            T sumabs() const
            {
                return std::accumulate(this->cbegin(), this->cend(),
                    static_cast<T>(0),
                    [](T a, T b) -> T { return a + std::abs(b); });
            }
            Marray<T, 1> cumsum() const
            {
                Marray<T, 1> ret(this->size());
                std::partial_sum(this->cbegin(), this->cend(), ret.begin());
                return ret;
            }
            T prod() const
            {
                return std::accumulate(this->cbegin(), this->cend(), static_cast<T>(1), std::multiplies<T>());
            }
            Marray<T, 1> cumprod() const
            {
                Marray<T, 1> ret(this->size());
                std::partial_sum(this->cbegin(), this->cend(), ret.begin(),
                    [](T a, T b) -> T { return a * b; });
                return ret;
            }
            T mean() const
            {
                return sum() / static_cast<T>(this->size());
            }
            T var() const
            {
                const auto m{ mean() };
                T dff_sq{ 0. };
                for (auto c : *this) {
                    const auto d{ c - m };
                    dff_sq += d * d;
                }
                return dff_sq / static_cast<T>(this->size() - 1);
            }
            T stdev() const
            {
                return std::sqrt(var());
            }

            // scalar access
#define __SINGLE_SCALAR_ACCESS const bool pos_ok{ pos < this->size() }; \
                               if (pos_ok) { \
                                   return this->operator[](pos); \
                               } \
                               else { \
                                   std::runtime_error excp("tr7::tr7details::Marray__base::operator(): index exceeds array dimensions."); \
                                   std::cerr << excp.what() << std::endl; throw excp; \
                               } 

#define __MULTIPLE_SCALAR_ACCESS const dims_type subs{ first_index, static_cast<std::size_t>(rest)... }; \
                                 bool pos_ok{ true }; \
                                 for (std::size_t count = 0; count < Rank; ++count) { \
                                     if (subs[count] >= _dims[count]) { \
                                         pos_ok = false; \
                                         break; \
                                     } \
                                 } \
                                 if (pos_ok) { \
                                     return this->operator[](tr7::sub2ind(_dims, subs)); \
                                 } \
                                 else { \
                                     std::runtime_error excp("tr7::tr7details::Marray__base::operator(): index exceeds array dimensions."); \
                                     std::cerr << excp.what() << std::endl; throw excp; \
                                 }

            const T& operator()(std::size_t pos) const noexcept(false) { __SINGLE_SCALAR_ACCESS }
            T& operator()(std::size_t pos) { return const_cast<T &>(static_cast<const Marray__base *>(this)->operator()(pos)); }

            template<typename... Ts,
                     std::size_t R = Rank,
                     typename std::enable_if_t<sizeof...(Ts) == (R - 1) && std::is_integral<std::common_type_t<Ts...>>::value>* = nullptr>
            const T& operator()(std::size_t first_index, Ts... rest) const noexcept(false) { __MULTIPLE_SCALAR_ACCESS }
            template<typename... Ts,
                     std::size_t R = Rank,
                     typename std::enable_if_t<sizeof...(Ts) == (R - 1) && std::is_integral<std::common_type_t<Ts...>>::value>* = nullptr>
            T& operator()(std::size_t first_index, Ts... rest) { return const_cast<T &>(static_cast<const Marray__base *>(this)->operator()(first_index, rest...)); }
            
            using Container::at;

            template<typename... Ts,
                     std::size_t R = Rank,
                     typename std::enable_if_t<sizeof...(Ts) == (R - 1) && std::is_integral<std::common_type_t<Ts...>>::value>* = nullptr>
            const T& at(std::size_t first_index, Ts... rest) const
            {
                return at(tr7::sub2ind(_dims,
                    dims_type{ first_index, static_cast<std::size_t>(rest)... }));
            }
            template<typename... Ts,
                     std::size_t R = Rank,
                     typename std::enable_if_t<sizeof...(Ts) == (R - 1) && std::is_integral<std::common_type_t<Ts...>>::value>* = nullptr>
            T& at(std::size_t first_index, Ts... rest) { return const_cast<T &>(static_cast<const Marray__base *>(this)->at(first_index, rest...)); }

            // vectorial access: has to be defined for each accessor to allow for implicit argument conversion
#define __VECTOR_VECTOR_ACCESS(_SLICE_TPAR) if (acc._length == 0 && this->empty()) { \
                                                return tr7details::Marray__slice<T, 1, _SLICE_TPAR>{}; \
                                            } \
                                            const bool acc_ok{ !acc.out_of_bounds(this->size()) }; \
                                            if (acc_ok) { \
                                                return tr7details::Marray__slice<T, 1, _SLICE_TPAR>(this, acc); \
                                            } \
                                            else { \
                                                std::runtime_error excp("tr7::tr7details::Marray__base::operator(): index exceeds array dimensions."); \
                                                std::cerr << excp.what() << std::endl; throw excp; \
                                            }                                

#define __VECTOR_VECTOR_ACCESS_DEFN(_ACC) tr7details::Marray__slice<T, 1, const Container> operator()(const _ACC &acc) const noexcept(false) { __VECTOR_VECTOR_ACCESS(const Container) } \
                                          tr7details::Marray__slice<T, 1, Container> operator()(const _ACC &acc) noexcept(false) { __VECTOR_VECTOR_ACCESS(Container) }

            __VECTOR_VECTOR_ACCESS_DEFN(range)
            __VECTOR_VECTOR_ACCESS_DEFN(mask)
            __VECTOR_VECTOR_ACCESS_DEFN(squad)

            // unary member operators
#define __UNARY_MARRAY_OP(_OP) Marray__base& operator _OP(const Marray__base &rhs) noexcept(false) \
                               { \
                                   const bool dims_ok{ _dims == rhs._dims }; \
                                   if (dims_ok) { \
                                       auto itr{ rhs.cbegin() }; \
                                       for (auto &&c : *this) { \
                                           c _OP *itr; ++itr; \
                                       } return *this; \
                                   } \
                                   else { \
                                       std::runtime_error excp("tr7::tr7details::Marray__base::operator" #_OP ": operand dimensions must agree."); \
                                       std::cerr << excp.what() << std::endl; throw excp; \
                                   } \
                               }

            __UNARY_MARRAY_OP(+=)
            __UNARY_MARRAY_OP(-=)
            __UNARY_MARRAY_OP(*=)
            __UNARY_MARRAY_OP(/=)

#define __UNARY_SLICE_OP(_OP) template<class SomeContainer> \
                              Marray__base& operator _OP(const Marray__slice<T, Rank, SomeContainer> &rhs) noexcept(false) \
                              { \
                                  const bool dims_ok{ _dims == rhs._dims }; \
                                  if (dims_ok) { \
                                      auto itr{ rhs._obegin }; \
                                        std::size_t count = 0; \
                                        for (auto &&c : *this) { \
                                            itr = rhs.next(itr, count); \
                                            c _OP *itr; \
                                            ++count; \
                                        } return *this; \
                                  } \
                                  else { \
                                        std::runtime_error excp("tr7::tr7details::Marray__base::operator" #_OP ": operand dimensions must agree."); \
                                        std::cerr << excp.what() << std::endl; throw excp; \
                                  } \
                              } 

            __UNARY_SLICE_OP(+=)
            __UNARY_SLICE_OP(-=)
            __UNARY_SLICE_OP(*=)
            __UNARY_SLICE_OP(/=)

#define __UNARY_SCALAR_OP(_OP) Marray__base& operator _OP(T rhs) \
                               { \
                                   for (auto &&c : *this) { \
                                        c _OP rhs; \
                                   } return *this; \
                               }

            __UNARY_SCALAR_OP(+=)
            __UNARY_SCALAR_OP(-=)
            __UNARY_SCALAR_OP(*=)
            __UNARY_SCALAR_OP(/=)


        };


    }


}


// macro cleanup
#undef __CHECK_SIZE
#undef __CHECK_CONSISTENCY
#undef __SINGLE_SCALAR_ACCESS
#undef __MULTIPLE_SCALAR_ACCESS
#undef __VECTOR_VECTOR_ACCESS
#undef __VECTOR_VECTOR_ACCESS_DEFN
#undef __UNARY_MARRAY_OP
#undef __UNARY_SLICE_OP
#undef __UNARY_SCALAR_OP
