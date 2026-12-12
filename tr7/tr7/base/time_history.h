#ifndef _TR7_BASE_TIME_HISTORY_H_
#define _TR7_BASE_TIME_HISTORY_H_
#pragma once


#include <fstream>
#include <regex>


#include "tr7/base/lookup_table.h"


//
// Defines the Time_history class, a 1-D lookup table that 
// interpolates values (of type double, typically) in time. 
// It can import a file where the first uncommented row contains 
// the labels, and the columns contain the times (1st column, 
// tipically) and the values (rest of columns); or be constructed 
// by directly specifying the labels, times and values.
//


#ifdef _MSC_VER
// Visual Studio 2015 does not have the "if constexpr" statement 
#define if_constexpr if
#else
#define if_constexpr if constexpr
#endif



namespace tr7
{

    template<lookupopts::interp interp_method = lookupopts::interp::linear,
             lookupopts::extrap extrap_method = lookupopts::extrap::clip,
             lookupopts::search search_method = lookupopts::search::binsearch, 
             typename T = std::unordered_map<std::string, double>>
    class Time_history : private Lookup_table<T, 1, interp_method, extrap_method, search_method>
    {
        //
        // Time_history class. Represents a 1-D Lookup table where the grid consists of time values.
        // One can imagine it as a file where the columns represent different timeseries, all driven
        // by a column representing the time samples. Behaves like tr7::Lookup_table but with extra 
        // functionalities, like importing a file with the previously described format (it can optionally
        // have a top row with the names of each column). The default value_type is a std::unordered_map 
        // whose keys are the names of the columns.
        //

        using base_type = Lookup_table<T, 1, interp_method, extrap_method, search_method>;

        template<typename Ty, typename = void>
        struct get_key_type
        {
            using key_type = typename Ty::size_type; // std::vector, std::array, tr7::Marray...
        };

        template<typename Ty>
        struct get_key_type<Ty, std::void_t<typename Ty::key_type>>
        {
            using key_type = typename Ty::key_type; // std::unordered_map, std::map...
        };

        template<typename Ty, typename = void>
        struct get_mapped_type
        {
            using mapped_type = typename Ty::value_type; // std::vector, std::array, tr7::Marray...
        };

        template<typename Ty>
        struct get_mapped_type<Ty, std::void_t<typename Ty::mapped_type>>
        {
            using mapped_type = typename Ty::mapped_type; // std::unordered_map, std::map...
        };
        

    public:

        using typename base_type::value_type;                         // typically std::unordered_map<std::string, double>
        using typename base_type::grid_type;                          // typically double
        using typename base_type::grid_vector_type;                   // typically std::vector<double>

        static constexpr std::size_t rank = base_type::rank;
        static constexpr lookupopts::interp interp = base_type::interp;
        static constexpr lookupopts::extrap extrap = base_type::extrap;
        static constexpr lookupopts::search search = base_type::search;

        using key_type = typename get_key_type<T>::key_type;          // tipically std::string
        using mapped_type = typename get_mapped_type<T>::mapped_type; // tipically double


        // for importing files
        static constexpr char default_delimiter = ' ';               
        static constexpr char default_comment = '#';
        static constexpr std::size_t import_all_columns = std::numeric_limits<std::size_t>::max();


        Time_history() = default;

        Time_history(const std::string &filename,
                     std::size_t time_column_pos = 0u,
                     std::size_t tick_rate = 1u,
                     std::vector<std::size_t> list_of_columns_to_import = std::vector<std::size_t>{ import_all_columns },
                     char delim = default_delimiter,
                     char comment = default_comment)
        {
            import_impl(filename, time_column_pos, tick_rate, std::move(list_of_columns_to_import), delim, comment);
        }

        // "Columns" could be a tr7::Marray<mapped_type, 2>, or a std::vector<mapped_type> (representing a 2-D matrix 
        // stored in column-major format); and "Times" could be a std::vector<mapped_type> or a tr7::Marray<mapped_type, 1>
        template<typename Columns,
                 typename Times>
        Time_history(const Columns &data_matrix, Times &&times, std::vector<key_type> column_labels = std::vector<key_type>{})
        {
            update_impl(data_matrix, std::forward<Times>(times), std::move(column_labels));
        }


        // query times and values
        constexpr const grid_vector_type& times() const
        {
            return this->grid_vectors()[0];
        }
        
        using base_type::values;
        

        // import a file
        void import(const std::string &filename,
                    std::size_t time_column_pos = 0u,
                    std::size_t tick_rate = 1u,
                    std::vector<std::size_t> list_of_columns_to_import = std::vector<std::size_t>{ import_all_columns },
                    char delim = default_delimiter,
                    char comment = default_comment)
        {
            import_impl(filename, time_column_pos, tick_rate, std::move(list_of_columns_to_import), delim, comment);
        }


        // change all data with specified std::vectors or tr7::Marrays, and columns labels
        template<typename Columns,
                 typename Times>
        void update(const Columns &data_matrix, Times &&times, std::vector<key_type> column_labels = std::vector<key_type>{})
        {  
            update_impl(data_matrix, std::forward<Times>(times), std::move(column_labels));
        }

        
        // change only the values
        template<typename Columns>    
        void values(const Columns &data_matrix, std::vector<key_type> column_labels = std::vector<key_type>{})
        {
            const auto num_rows = this->grid_vectors()[0].size();
            auto values_ = matrix2values(data_matrix, std::move(column_labels), num_rows);
            base_type::values(std::move(values_));
        }


        // query if empty
        using base_type::empty;


        // interpolate the vaalues to a given instant
        using base_type::operator();


        // resample the contents by interpolating to new times
        using base_type::resample;

        void resample(grid_type sample_time)
        {
            resample(times().front(), times().back(), sample_time);
        }

        void resample(grid_type start_time, grid_type stop_time, grid_type sample_time) noexcept(false)
        {
            if (sample_time <= static_cast<grid_type>(0)) {
                std::runtime_error excp("tr7::Time_history::resample: cannot resample with a negative or zero sample time.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            // generate the new times and resample
            base_type::resample(tr7::colon(start_time, stop_time, sample_time));

        }
       

    private:

        //
        // build from new data
        //

        template<typename Columns,
                 typename Times>
        void update_impl(const Columns &data_matrix, Times &&times, std::vector<key_type> &&column_labels)
        {
            const auto num_rows = times.size();
            auto values_ = matrix2values(data_matrix, std::forward<std::vector<key_type>>(column_labels), num_rows);
            base_type::update(std::move(values_), std::forward<Times>(times));
        }


        template<typename Columns>
        static std::vector<value_type> matrix2values(const Columns &data_matrix, std::vector<key_type> &&column_labels, std::size_t num_rows) noexcept(false)
        {
            // establish dimensions: check consistency
            if (num_rows != 0u) {
                if (!rows_ok(data_matrix, num_rows) || data_matrix.empty()) {
                    std::runtime_error excp("tr7::Time_history::matrix2values: inconsistent inputs, the size of the values "
                        "is not consistent with the number of rows.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
            }
            else if (!data_matrix.empty()) {
                std::runtime_error excp("tr7::Time_history::matrix2values: inconsistent inputs, the size of the values is not zero "
                    " while the number of rows is it.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            const auto num_columns = (num_rows != 0u) ? data_matrix.size() / num_rows : 0u;


            if (column_labels.empty() && num_columns != 0u) {
                // if columns labels are empty, assign default labels
                column_labels = default_column_labels(num_columns);

            }
            else if (column_labels.size() != num_columns) {
                // we should have a number of labels equal to num_columns
                std::runtime_error excp("tr7::Time_history::matrix2values: the number of column labels is not equal to the number of data columns.");
                std::cerr << excp.what() << std::endl;
                throw excp;

            }

            // create the array of values, each "value" represents all the columns
            // for a given time
            std::vector<value_type> values_(num_rows);
            for (auto i = 0u; i < num_rows; ++i) {
                auto &v = values_[i];
                
                allocate(v, num_columns); // allocate v, this has to be done differently depending on the value_type
                for (auto j = 0u; j < num_columns; ++j) {
                    const auto ij = i + num_rows * j;
                    v[column_labels[j]] = data_matrix[ij];
                }
            }

            return values_;

        }

        template<typename Ty>
        static bool rows_ok(const tr7::Marray<Ty, 2> &data_matrix, std::size_t num_rows)
        {
            // with an input tr7::Marray we can perform a 100% safe validation
            return data_matrix.rows() == num_rows;
        }
        
        template<typename Columns>
        static bool rows_ok(const Columns &data_matrix, std::size_t num_rows)
        {
            // with an input that stores a matrix as a 1-D array in col-major format (e.g., an std::vector), 
            // we cannot perform a 100% safe validation... one could input a 2 x 3 matrix, and if num_rows 
            // is = 3, the test will pass...
            return data_matrix.size() % num_rows == 0u;
        }


        template<typename K = key_type, 
                 typename std::enable_if_t<std::is_same<K, std::string>::value>* = nullptr>
        static std::vector<K> default_column_labels(std::size_t num_columns)
        {
            // std::map, std::unordered_map... string labels
            std::vector<K> labels(num_columns);
            std::generate(labels.begin(), labels.end(), [count = 0u]() mutable { return "var_" + std::to_string(count++); });
            return labels;
        }

        template<typename K = key_type,
                 typename std::enable_if_t<!std::is_same<K, std::string>::value>* = nullptr>
        static std::vector<K> default_column_labels(std::size_t num_columns)
        {
            // std::array, std::vector, tr7::Marray... numeric labels
            std::vector<K> labels(num_columns);
            std::iota(labels.begin(), labels.end(), static_cast<K>(0));
            return labels;
        }


        //
        // import file
        //
       
        void import_impl(const std::string &filename,
                         std::size_t time_column_pos,
                         std::size_t tick_rate,
                         std::vector<std::size_t> &&list_of_columns_to_import,
                         char delim,
                         char comment) noexcept(false)
        {

            // open the file
            std::ifstream file(filename);
            if (!file.is_open() || file.peek() == std::ifstream::traits_type::eof()) {
                // nonexistent or empty file, we'll reset the object and leave
                *this = Time_history();
                return;
            }


            // our results
            std::vector<value_type> values_;
            std::vector<grid_type> times_;

            bool file_has_labels{ false };
            std::vector<key_type> column_labels; // (will not include the time column)


            // if list_of_columns_to_import has only one element, equal to "import all columns", we'll import everything
            const bool import_everything = (list_of_columns_to_import.size() == 1u) && 
                                           (list_of_columns_to_import.front() == import_all_columns);

            if (!import_everything) {
                // sort the list_of_columns_to_import          
                std::sort(list_of_columns_to_import.begin(), list_of_columns_to_import.end());

                // remove duplicates from it (we can use std::unique since it has previously been sorted
                auto last = std::unique(list_of_columns_to_import.begin(), list_of_columns_to_import.end());
                list_of_columns_to_import.erase(last, list_of_columns_to_import.end());

                // check if the user included the time column as part of the list_of_columns_to_import. Since we always 
                // import it no matter what, we will remove it from the list.
                const auto it = std::find(list_of_columns_to_import.cbegin(), list_of_columns_to_import.cend(), time_column_pos);
                if (it != list_of_columns_to_import.cend()) {
                    list_of_columns_to_import.erase(it);
                }
             
                if (list_of_columns_to_import.size() == 0u) {
                    std::runtime_error excp("tr7::Time_history::import_impl: at least one column must be imported "
                        "(apart from the time column, which will always be).");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

            }
            

            // goto the labels part
            std::string line;
            while (std::getline(file, line)) {
                line = ltrim(line);

                if (line.empty() || line[0] == comment) {
                    continue;
                }
                else {
                    // reached what would be the labels part, check that they are actually 
                    // written (we could have a file without labels, in that case we are 
                    // now at the beginning of the data part, and we will generate default 
                    // ones). If our key_type is not std::string, we won't read them, since 
                    // we cannot store them.
                    file_has_labels = std::regex_search(line, std::regex("[A-Za-z]")); // look for letters 
                    break;
                }

            }


            // read the line, it can contain either data or labels... we want to get the number of columns, 
            // and, if the labels are present, to store them
            std::size_t num_columns{ 0u };
            std::string label;
            std::istringstream ss(line);
            auto list_to_import = list_of_columns_to_import.cbegin();
            while (std::getline(ss, label, delim)) {
                if (import_everything) {
                    if (file_has_labels && num_columns != time_column_pos) {
#ifndef _MSC_VER
                        if_constexpr(std::is_same<key_type, std::string>::value) {
                            column_labels.emplace_back(trim(label));
                        }
#else
                        emplace_label(column_labels, trim(label));
#endif
                    }
                }
                else {
                    if (file_has_labels && num_columns == *list_to_import) {
                        ++list_to_import;
#ifndef _MSC_VER
                        if_constexpr(std::is_same<key_type, std::string>::value) {
                            column_labels.emplace_back(trim(label));
                        }
#else
                        emplace_label(column_labels, trim(label));
#endif
                    }

                }
                ++num_columns;
            }


            // sanity check after we have the number of columns
            if (time_column_pos >= num_columns && (num_columns != 0u)) {
                std::runtime_error excp("tr7::Time_history::import_impl: the number of columns in the file is smaller "
                    "than the specified position of the time column.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            if ((!file_has_labels || !std::is_same<key_type, std::string>::value) && (num_columns != 0u)) {
                // we could not store the lables, so generate default numeric ones
                if (import_everything) {
                    column_labels = default_column_labels(num_columns - 1); // we do not want the time column to count
                }
                else {
                    column_labels = default_column_labels(list_of_columns_to_import.size());
                }

            }


            // skip lines until we reach the data part
            if (file_has_labels) {
                while (std::getline(file, line)) {
                    line = ltrim(line);

                    if (line.empty() || line[0] == comment) {
                        continue;
                    }
                    else {
                        break;
                    }
                
                }

            }


            // prepare to read the data part
            bool feof = file.eof();
            if (!feof) {
                // define buffers to store the row we are going to read, 
                // and the value it represents
                std::vector<long double> rowbuffer(num_columns);

                value_type valbuffer;
                if (import_everything) {
                    allocate(valbuffer, num_columns - 1);
                }
                else {
                    allocate(valbuffer, list_of_columns_to_import.size());
                }


                while (!feof) {
                    // read complete row and place it in rowbuffer
                    std::size_t count = 0u;
                    std::istringstream ssn(line);
                    std::string number;
                    while (std::getline(ssn, number, delim)) {
                        if (count < num_columns) {
                            rowbuffer[count] = str2num<long double>(std::move(number));
                        }
                        else {
                            std::runtime_error excp("tr7::Time_history::import_impl: the input file is ill-formed, "
                                "since the number of columns is inconsistent across it.");
                            std::cerr << excp.what() << std::endl;
                            throw excp;
                        }
                        ++count;
                    }
                    
                    // import time column (always)
                    times_.emplace_back(rowbuffer[time_column_pos]);

                    // import only the data columns that matter
                    auto labl = column_labels.cbegin();
                    if (import_everything) {
                        for (count = 0u; count < num_columns; ++count) {
                            if (count == time_column_pos) {
                                continue;
                            }
                            else {
                                valbuffer[*labl++] = rowbuffer[count];
                            }
                        }
   
                    }
                    else {
                        for (auto col : list_of_columns_to_import) {
                            valbuffer[*labl++] = rowbuffer[col];
                        }

                    }
                    values_.emplace_back(valbuffer);


                    // get the next line at the desired tick_rate (empty or commented lines don't count)
                    for (count = 0u; count < tick_rate;) {
                        if (file.eof()) {
                            feof = true;
                            break;
                        }

                        std::getline(file, line);
                        line = ltrim(line);

                        if (!line.empty() && line[0] != comment) {
                            ++count;
                        }

                    }

                }
                
            }


            // update the contents
            base_type::update(std::move(values_), std::move(times_));


        }

        static inline std::string trim(const std::string &line)
        {
            return ltrim(rtrim(line));
        }

        static inline std::string ltrim(const std::string &line)
        {
            // trim leading whitespaces, tabs, and newlines
#ifdef _MSC_VER
            return std::regex_replace(line, std::regex("^[ \t\n]+"), "");
#elif defined(__GNUC__) || defined(__GNUG__)
            return std::regex_replace(line, std::regex("^[ \t\n\r]+"), "");
#else
            static_assert(false, "Define a new compiler in file " __FILE__ ", at line " __LINE__);
#endif
        }

        static inline std::string rtrim(const std::string &line)
        {
            // trim trailing whitespaces, tabs, and newlines
#ifdef _MSC_VER
            return std::regex_replace(line, std::regex("[ \t\n]+$"), "");
#elif defined(__GNUC__) || defined(__GNUG__)
            return std::regex_replace(line, std::regex("[ \t\n\r]+$"), "");
#else
            static_assert(false, "Define a new compiler in file " __FILE__ ", at line " __LINE__);
#endif
        }

        template<typename Ty>
        static inline Ty str2num(std::string &&number_str)
        {
            //
            // Reads a number_str and assigns it to arg. We have to 
            // cover inf and nan cases (converting to lower case 
            // for this)
            //

            number_str = trim(number_str);
            std::transform(number_str.cbegin(), number_str.cend(), number_str.begin(),
                [](unsigned char c) { return std::tolower(c); });

            if (number_str == "inf") {
                return Ty{ tr7::inf };
            }
            else if (number_str == "-inf") {
                return Ty{ -tr7::inf };
            }
            else if (number_str == "nan") {
                return Ty{ tr7::nan };
            }
            else if (number_str == "-nan") {
                return Ty{ -tr7::nan };
            }
            else if (number_str == "nan(ind)") {
                return Ty{ tr7::nan };
            }
            else if (number_str == "-nan(ind)") {
                return Ty{ -tr7::nan };
            }
            else {
                Ty arg{};
                std::istringstream(number_str) >> arg;
                return arg;
            }

        }
        
#ifdef _MSC_VER
        // I have to define 2 helpers just to compensate the absence of if_constexpr in Visual Studio 2015
        template<typename K = key_type,
                 typename std::enable_if_t<!std::is_same<K, std::string>::value>* = nullptr>
        static void emplace_label(std::vector<K> &, std::string &&)
        {
            // std::array, std::vector, tr7::Marray... numeric labels, so do nothing
        }

        template<typename K = key_type,
                 typename std::enable_if_t<std::is_same<K, std::string>::value>* = nullptr>
        static void emplace_label(std::vector<K> &label_container, std::string &&new_label)
        {
            // std::map, std::unordered_map... string labels
            label_container.emplace_back(new_label);
        }
#endif


        //
        // helpers to allocate space for the values
        //

        template<typename Ty,
                 typename std::enable_if_t<!tr7::has_resize<Ty>::value && !tr7::has_reserve<Ty>::value>* = nullptr>
        static void allocate(Ty &, std::size_t) 
        {
            // std::map...
        }

        template<typename Ty, std::size_t N>
        static void allocate(std::array<Ty, N> &v, std::size_t count) noexcept(false)
        {
            // std::array
            if (count > N) {
                std::runtime_error excp("tr7::Time_history::allocate: size error, number of columns is incompatible with value_type.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
                
        }

        template<typename Ty,
                 typename std::enable_if_t<tr7::has_resize<Ty>::value>* = nullptr>
        static void allocate(Ty &v, std::size_t count)
        {
            // std::vector, tr7::Marray...
            v.resize(count);
        }

        template<typename Ty,
                 typename std::enable_if_t<tr7::has_reserve<Ty>::value && !tr7::has_resize<Ty>::value>* = nullptr>
        static void allocate(Ty &v, std::size_t count)
        {
            // std::unordered_map...
            v.reserve(count);
        }

#ifdef _MSC_VER
        // Visual Studio 2015 has a bug with std::unordered_map and std::declval...
        template<typename Key, typename Val>
        static void allocate(std::unordered_map<Key, Val> &v, std::size_t count)
        {
            // std::unordered_map...
            v.reserve(count);
        }
#endif


    };


}


// macro cleanup
#undef if_constexpr


#endif