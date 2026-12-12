#pragma once


//
// Include file for the marray.h template. Implements the behaviour of marray accessors. 
// It acts as a HEADER file, should be included before marray__base.h
//


namespace tr7
{

    // accessors
    namespace tr7details
    {

        template<class AccChild>
        class accessor
        {

            template<typename T, std::size_t Rank, class Container>
            friend class tr7details::Marray__base;

            template<typename T, std::size_t Rank, class Container>
            friend class tr7details::Marray__slice;


        public:
        
            using index_t = std::size_t;

            std::size_t size() const
            {
                return _length;
            }

            virtual ~accessor() = default;

            virtual bool out_of_bounds(std::size_t container_size) const = 0;

            const AccChild& me() const { return static_cast<const AccChild &>(*this); }


        protected:

            accessor() = default;
            accessor(std::size_t length) : _length{ length } {}

            std::size_t _length{ 0 };


        };


    }


    class range : public tr7details::accessor<range>
    {

        template<typename T, std::size_t Rank, class Container>
        friend class tr7details::Marray__base;

        template<typename T, std::size_t Rank, class Container>
        friend class tr7details::Marray__slice;

        friend class squad;

        using accessor = tr7details::accessor<range>;


    public:

        using step_t = std::ptrdiff_t;


        range() = default;    
        range(index_t first, index_t last, step_t step = 1) :
            accessor(static_cast<typename tr7details::accessor<range>::index_t>((step != static_cast<step_t>(0)) ? std::max(static_cast<step_t>(1) + (static_cast<step_t>(last) - static_cast<step_t>(first)) / step, static_cast<step_t>(0)) : static_cast<step_t>(0))),
            _first{ first },
            _last{ static_cast<index_t>(0) },
            _step{ step }
        {
            _last = (last != first) ? _first + static_cast<index_t>((static_cast<step_t>(this->_length) - static_cast<step_t>(1)) * _step) : first;
        }


        index_t first() const { return _first; }
        index_t last() const { return _last; }
        step_t step() const { return _step; }

        bool out_of_bounds(std::size_t container_size) const override
        {
            return ((_last >= static_cast<index_t>(container_size)) || (_first >= static_cast<index_t>(container_size))) && (this->_length != 0);
        }


        range& operator+=(index_t val)
        {
            _first += val;
            _last += val;
            return *this;
        }
        range& operator-=(index_t val)
        {
            _first -= val;
            _last -= val;
            return *this;
        }
        range& operator*=(index_t val)
        {
            _first *= val;
            _last *= val;
            _step *= static_cast<step_t>(val);
            return *this;
        }
        range& operator/=(index_t val)
        {
            _first /= val;
            _last /= val;
            _step /= static_cast<step_t>(val);
            return *this;
        }

        friend range operator+(range lhs, index_t rhs)
        {
            return lhs += rhs;
        }
        friend range operator+(index_t lhs, range rhs)
        {
            return rhs += lhs;
        }
        friend range operator-(range lhs, index_t rhs)
        {
            return lhs -= rhs;
        }
        friend range operator-(index_t lhs, range rhs)
        {
            return rhs -= lhs;
        }
        friend range operator*(range lhs, index_t rhs)
        {
            return lhs *= rhs;
        }
        friend range operator*(index_t lhs, range rhs)
        {
            return rhs *= lhs;
        }
        friend range operator/(range lhs, index_t rhs)
        {
            return lhs /= rhs;
        }


    private:

        index_t _first{ 0 };
        index_t _last{ 0 };
        step_t _step{ 0 };

    };

    class mask : public tr7details::accessor<mask>
    {

        template<typename T, std::size_t Rank, class Container>
        friend class tr7details::Marray__base;

        template<typename T, std::size_t Rank, class Container>
        friend class tr7details::Marray__slice;

        friend class squad;

        using index_t = logical;
        using list_t = std::vector<index_t>;
        using accessor = tr7details::accessor<mask>;

        
    public:

        mask() = default;
        template<std::size_t Rank>
        mask(const Marray<logical, Rank> &logical_indexes); // see marray__accessors_impl.inc
        template<std::size_t Rank, class SomeContainer>
        mask(const tr7details::Marray__slice<logical, Rank, SomeContainer> &logical_indexes); // see marray__accessors_impl.inc
        template<typename... Args,
            typename std::enable_if_t<std::is_integral<std::common_type_t<Args...>>::value>* = nullptr>
            mask(Args... args)  // see marray__accessors_impl.inc
#ifdef _MSC_VER
            // MSVC needs it in-class
            : mask(Marray<logical, 1>({ static_cast<logical>(args)... })) {}
#else
            ;
#endif

        accessor::index_t greatest() const { return _greatest;  }

        bool out_of_bounds(std::size_t container_size) const override
        {
            return static_cast<bool>(_greatest >= static_cast<decltype(_greatest)>(container_size));
        }


    private:

        accessor::index_t _greatest{ 0 };
        list_t logical_list;

    };

    class squad : public tr7details::accessor<squad>
    {

        template<typename T, std::size_t Rank, class Container>
        friend class tr7details::Marray__base;

        template<typename T, std::size_t Rank, class Container>
        friend class tr7details::Marray__slice;

        using list_t = std::vector<index_t>;
        using accessor = tr7details::accessor<squad>;
    

    public:

        squad() = default;
        template<typename T,
            typename std::enable_if_t<std::is_integral<T>::value && !std::is_same<T, logical>::value>* = nullptr>
        squad(const Marray<T, 1> &indexes); // see marray__accessors_impl.inc
        template<typename T, class SomeContainer,
            typename std::enable_if_t<std::is_integral<T>::value && !std::is_same<T, logical>::value>* = nullptr>
        squad(const tr7details::Marray__slice<T, 1, SomeContainer> &indexes); // see marray__accessors_impl.inc
        template<typename First, typename... Args,
            typename std::enable_if_t<tr7::are_same<First, Args...>::value && std::is_integral<First>::value>* = nullptr>
        explicit squad(First f, Args... args); // see marray__accessors_impl.inc
        
        squad(const range &rg) : accessor(rg._length),
            steplist(rg._length, rg._step),
            _greatest{ std::max(rg._last, rg._first) },
            _smallest{ std::min(rg._first, rg._last) }
        {
            if (rg._length > 0) {
                steplist.front() = rg._first;
            }
        }    
        squad(const mask &mk) : accessor(mk._length),
            steplist(mk._length),
            _greatest{ mk._greatest }
        {

            index_t count_prev{ 0 };
            index_t count{ 0 };

            auto s{ steplist.begin() };

            for (auto l : mk.logical_list)
            {
                if (l) {
                    *s = count - count_prev;
                    ++s;
                    count_prev = count;
                }
                ++count;
            }

            const auto it{ std::find(mk.logical_list.cbegin(), mk.logical_list.cend(), static_cast<logical>(1)) };
            if (it != mk.logical_list.cend()) {
                _smallest = static_cast<index_t>(std::distance(mk.logical_list.cbegin(), it));
            }
            else {
                _smallest = static_cast<index_t>(0);
            }

        };    
        squad(const squad &rows, const squad &cols, std::size_t origin_n_rows, std::size_t origin_n_cols) : accessor(rows._length * cols._length),
            steplist(rows._length * cols._length),
            _smallest{ static_cast<index_t>(origin_n_rows * origin_n_cols - 1) } // _smallest must start like this
        {

            // column-major ordering
            index_t j{ 0 };
            index_t pos_prev{ 0 };
            auto s{ steplist.begin() };

            for (auto c : cols.steplist) {

                j += c;

                index_t i{ 0 };
                for (auto r : rows.steplist) {

                    i += r;
                    const auto pos{ tr7::sub2ind(static_cast<index_t>(origin_n_rows), i, j) };

                    _greatest = pos > _greatest ? pos : _greatest;
                    _smallest = pos < _smallest ? pos : _smallest;

                    *s = (pos - pos_prev);
                    ++s;
                    pos_prev = pos;

                }

            }


            // row-major ordering
            /* index_t i{ 0 };
            index_t pos_prev{ 0 };
            auto s{ steplist.begin() };

            for (auto r : rows.steplist) {

            i = r + i;

            index_t j{ 0 };
            for (auto c : cols.steplist) {
            j = c + j;

            auto pos{ tr7::sub2ind_rowmaj(static_cast<index_t>(origin_n_cols), i, j) };

            greatest = pos > greatest ? pos : greatest;
            smallest = pos < smallest ? pos : smallest;

            *s = (pos - pos_prev);
            ++s;
            pos_prev = pos;
            }

            }*/

        }
        squad(const squad &rows, index_t j, std::size_t origin_n_rows, std::size_t origin_n_cols) : accessor(rows._length),
            steplist(rows._length),
            _smallest{ static_cast<index_t>(origin_n_rows * origin_n_cols - 1) } // _smallest must start like this
        {

            // column-major ordering
            index_t i{ 0 };
            index_t pos_prev{ 0 };
            auto s{ steplist.begin() };

            for (auto c : rows.steplist) {

                i += c;

                const auto pos{ tr7::sub2ind(static_cast<index_t>(origin_n_rows), i, j) };

                _greatest = pos > _greatest ? pos : _greatest;
                _smallest = pos < _smallest ? pos : _smallest;

                *s = (pos - pos_prev);
                ++s;
                pos_prev = pos;

            }

        }
        squad(index_t i, const squad &cols, std::size_t origin_n_rows, std::size_t origin_n_cols) : accessor(cols._length),
            steplist(cols._length),
            _smallest{ static_cast<index_t>(origin_n_rows * origin_n_cols - 1) } // smallest must start like this
        {

            // column-major ordering
            index_t j{ 0 };
            index_t pos_prev{ 0 };
            auto s{ steplist.begin() };

            for (auto c : cols.steplist) {

                j += c;

                const auto pos{ tr7::sub2ind(static_cast<index_t>(origin_n_rows), i, j) };

                _greatest = pos > _greatest ? pos : _greatest;
                _smallest = pos < _smallest ? pos : _smallest;

                *s = (pos - pos_prev);
                ++s;
                pos_prev = pos;

            }

        }

        index_t greatest() const { return _greatest; }
        index_t smallest()  const { return _smallest; }

        bool out_of_bounds(std::size_t container_size) const override
        {
            return static_cast<bool>(_greatest >= static_cast<index_t>(container_size));
        }

        bool intersection(const squad &other) const
        {
            list_t temp_this(_length);
            list_t temp_other(other._length);

            std::partial_sum(other.steplist.cbegin(), other.steplist.cend(), temp_other.begin());
            std::partial_sum(steplist.cbegin(), steplist.cend(), temp_this.begin());

            std::sort(temp_other.begin(), temp_other.end());
            std::sort(temp_this.begin(), temp_this.end());

            list_t temp_intersection(0);
            std::set_intersection(temp_other.begin(), temp_other.end(),
                temp_this.begin(), temp_this.end(),
                std::back_inserter(temp_intersection));

            return static_cast<bool>(temp_intersection.size() > 0);
        }
        
        squad& operator+=(index_t val)
        {
            steplist.front() += val;
            return *this;
        }
        squad& operator-=(index_t val)
        {
            steplist.front() -= val;
            return *this;
        }
        squad& operator*=(index_t val)
        {
            for (auto &&s : steplist) {
                s *= val;
            }
            return *this;
        }
        squad& operator/=(index_t val)
        {
            for (auto &&s : steplist) {
                s /= val;
            }
            return *this;
        }

        friend squad operator+(squad lhs, index_t rhs)
        {
            return lhs += rhs;
        }
        friend squad operator+(index_t lhs, squad rhs)
        {
            return rhs += lhs;
        }
        friend squad operator-(squad lhs, index_t rhs)
        {
            return lhs -= rhs;
        }
        friend squad operator-(index_t lhs, squad rhs)
        {
            return rhs -= lhs;
        }
        friend squad operator*(squad lhs, index_t rhs)
        {
            return lhs *= rhs;
        }
        friend squad operator*(index_t lhs, squad rhs)
        {
            return rhs *= lhs;
        }
        friend squad operator/(squad lhs, index_t rhs)
        {
            return lhs /= rhs;
        }


    private:

        list_t steplist;
        index_t _greatest{ 0 };
        index_t _smallest{ 0 };


    };


}

