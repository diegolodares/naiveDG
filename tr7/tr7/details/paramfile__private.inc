#pragma once


//
// Private template members of the tr7::Paramfile class. Must be included in the 
// private section of paramfile.h. Everything in this file exists inside the 
// class definition of Paramfile.
//


// "get" for scalars (double, int, char, bool, std:complex, etc.)
template<typename T = double>
static T get_impl(container_type::const_iterator c,
    T* = nullptr)
{
    T ret;
    auto ss = std::stringstream(c->second);
    core_reader::read_atom(ss, ret);
    return ret;

}

// "get" for std::array
template<typename T>
static T get_impl(container_type::const_iterator c,
    typename std::enable_if_t<
    is_std_array<T>::value, T>* = nullptr)
{
    return core_reader::read_static_array<T, std::tuple_size<T>::value>(c->second);
}

// "get" for std::vector
template<typename T>
static T get_impl(container_type::const_iterator c,
    typename std::enable_if_t<
    is_specialization<T, std::vector>::value, T>* = nullptr)
{
    return core_reader::read_dynamic_array<T>(c->second);
}

// "get" for types defined in tr7/base/
template<typename T>
static T get_impl(container_type::const_iterator c,
    typename std::enable_if_t<std::disjunction<
    std::is_same<T, tr7::Vector3d>,
    std::is_same<T, tr7::Quaternion>,
    std::is_same<T, tr7::Euler_angles>,
    std::is_same<T, tr7::Wind_angles>, 
    std::is_same<T, tr7::Angle_axis>>::value, T>* = nullptr)
{
    return core_reader::read_static_array<T, T::size>(c->second);
}

template<typename T>
static T get_impl(container_type::const_iterator c,
    typename std::enable_if_t<
    std::is_same<T, tr7::Matrix3x3>::value, T>* = nullptr) noexcept(false)
{

    // check that the syntax is the correct one: match 3 floating points + ;
    bool correct = false;
    const std::string fp_number{ "([+-]?\\s*[0-9]+(?:[.][0-9]*)?|[.][0-9]+)" };

    auto str_cop{ c->second };
    const std::regex matrix_row(fp_number + "\\s*,?\\s*" + fp_number + "\\s*,?\\s*" + fp_number + "\\s*;");
    std::smatch m;
    auto n{ 0 };
    while (std::regex_search(str_cop, m, matrix_row)) {
        str_cop = m.suffix();
        ++n;
    }

    if (n == 2 && str_cop.length() != 0) {
        // only matched 2 rows, look for a last one without ;
        const std::regex last_matrix_row(fp_number + "\\s*,?\\s*" + fp_number + "\\s*,?\\s*" + fp_number + "\\W*$");
        if (std::regex_search(str_cop, m, last_matrix_row)) {
            correct = true;
        }
    }
    else if(n == 3) {
        // we admit 3 semicolons...
        correct = true;
    }
    
    if (correct) {
        return core_reader::read_static_array<T, T::size>(c->second).t();
    }
    else {
        throw std::runtime_error("tr7::Paramfile::get_impl.");
    }


}

// "get" for Marray<T, 1> and Marray<T, 2>: supports the "eval" construct
template<typename T>
static T get_impl(container_type::const_iterator c,
    typename std::enable_if_t<
    is_tr7_marray_rank1<T>::value, T>* = nullptr) noexcept(false)
{
    const auto &str{ c->second };

    // try an eval expression
    if (eval_handler::has_eval(str)) {
        try {
            return eval_handler::parse_marray_expression<typename T::value_type, T::rank>(str);
        }
        catch (...) {
            throw std::runtime_error("tr7::Paramfile::get_impl.");
        }
    }

    // just read the array
    return core_reader::read_dynamic_array<T>(str);

}

template<typename T>
static T get_impl(container_type::const_iterator c,
    typename std::enable_if_t<
    is_tr7_marray_rank2<T>::value, T>* = nullptr) noexcept(false)
{

    const auto &str{ c->second };

    // try an eval expression
    if (eval_handler::has_eval(str)) {
        try {
            return eval_handler::parse_marray_expression<typename T::value_type, T::rank>(c->second);
        }
        catch (...) {
            throw std::runtime_error("tr7::Paramfile::get_impl.");
        }
    }


    // get the data as a 1-D column-major array, we'll reshape it afterwards
    const auto ret = core_reader::read_dynamic_array<Marray<typename T::value_type, 1>>(str);


    // nrows = number of semicolons (+1 if not terminated by semicolon)
    auto nrows = std::count(str.begin(), str.end(), ';');
    if (nrows != 0) {

        // add one if last character was not a semicolon
        const std::string end_of_string = "(?!(.|\n))$"; // matches the true end of an input string (which can contain newline characters), instead of end of line (just "$")
        const std::string semicolon_followed_by_notwords = ";\\W*";
        if (!std::regex_search(c->second, std::regex(semicolon_followed_by_notwords + end_of_string))) {
            ++nrows;
        }

    }
    else {

        //// if no semicolons, just try counting the number of lines
        //nrows = std::count(c->second.begin(), c->second.end(), '\n');

        // if no semicolons, the Marray is just one row
        nrows = 1;

    }

    // ncols: check that it is an integer
    const double ncols = static_cast<double>(ret.numel()) / static_cast<double>(nrows);
    if (!eq_fp(ncols, std::floor(ncols), 0.)) {
        throw std::runtime_error("tr7::Paramfile::get_impl.");
    }

    // reshape + transpose to get the final result
    return tr7::reshape(ret, { static_cast<std::size_t>(ncols), static_cast<std::size_t>(nrows) }).t();

}


// private fundamental utilities
struct core_reader
{
    // reads a dynamic array, which must have push_back() and shrink_to_fit()
    // member functions
    template<typename T,
        typename std::enable_if_t<
        has_push_back<T>::value &&
        has_shrink_to_fit<T>::value>* = nullptr>
    static T read_dynamic_array(const std::string &line)
    {
        std::stringstream ss(line);
        typename T::value_type temp;

        if (ss.peek() == '[') {
            ss.ignore();
        }

        T v;
        for (auto n = decltype(std::declval<decltype(line)>().length()){ 0 }; n <= line.length(); ++n) {

            // element separators
            while (ss.peek() == ',' || ss.peek() == ';' || ss.peek() == ' ' || ss.peek() == '\n') {
                ss.ignore();
            }

            if (ss.peek() == ']') {
                break;
            }

            if (ss.eof()) {
                break;
            }

            read_atom(ss, temp);
            v.push_back(temp);

        }
        
        v.shrink_to_fit();
        return v;

    }

    // reads a static array, which must have an operator[]
    template<typename T, std::size_t N,
        typename std::enable_if_t<
        has_bracket_op<T>::value>* = nullptr>
    static T read_static_array(const std::string &line)
    {
        std::stringstream ss(line);

        using value_type = typename std::decay<decltype(std::declval<T>()[0])>::type;
        auto temp = value_type{ 0 };

        if (ss.peek() == '[') {
            ss.ignore();
        }

        auto ret = T();
        for (auto n = decltype(N){ 0 }; n < N; ++n) {

            // element separators
            while (ss.peek() == ',' || ss.peek() == ';' || ss.peek() == ' ' || ss.peek() == '\n') {
                ss.ignore();
            }

            if (ss.peek() == ']') {
                break;
            }

            if (ss.eof()) {
                break;
            }

            read_atom(ss, temp);
            ret[n] = temp;

        }

        return ret;

    }


    // reads a floating point type or a std::complex
    template<typename T,
        typename std::enable_if_t<
        is_floating_point_or_complex<T>::value>* = nullptr>
    static void read_atom(std::stringstream &ss, T &val)
    {
        // leading spaces
        while (ss.peek() == ' ') {
            ss.ignore();
        }

        // sign followed by any number of spaces
        auto sign{ static_cast<T>(1) };
        if (ss.peek() == '-') {
            sign = static_cast<T>(-1);
            ss.ignore();
        }
        else if (ss.peek() == '+') {
            ss.ignore();
        }
        while (ss.peek() == ' ') {
            ss.ignore();
        }

        // inf and nan
        if ((ss.peek() == 'i') || (ss.peek() == 'I')) {
            ss.ignore();
            if ((ss.peek() == 'n') || (ss.peek() == 'N')) {
                ss.ignore();
                if ((ss.peek() == 'f') || (ss.peek() == 'F')) {
                    ss.ignore();
                    val = sign * inf;
                    return;
                }
            }         
        }
        if ((ss.peek() == 'n') || (ss.peek() == 'N')) {
            ss.ignore();
            if ((ss.peek() == 'a') || (ss.peek() == 'A')) {
                ss.ignore();
                if ((ss.peek() == 'n') || (ss.peek() == 'N')) {
                    ss.ignore();
                    val = sign * nan;
                    return;
                }
            }
        }

        // number
        ss >> val;
        val *= sign;

    }

    // reads a signed integer type, except signed char
    template<typename T,
        typename std::enable_if_t<
        (std::is_integral<T>::value && std::is_signed<T>::value) &&
        !std::is_same<T, signed char>::value>* = nullptr>
    static void read_atom(std::stringstream &ss, T &val)
    {

        // leading spaces
        while (ss.peek() == ' ') {
            ss.ignore();
        }

        // sign followed by any number of spaces
        auto sign{ static_cast<T>(1) };
        if (ss.peek() == '-') {
            sign = static_cast<T>(-1);
            ss.ignore();
        }
        else if (ss.peek() == '+') {
            ss.ignore();
        }
        while (ss.peek() == ' ') {
            ss.ignore();
        }

        // inf and nan (will return numeric_limits max() if positive, or lowest() if negative)
        if ((ss.peek() == 'i') || (ss.peek() == 'I')) {
            ss.ignore();
            if ((ss.peek() == 'n') || (ss.peek() == 'N')) {
                ss.ignore();
                if ((ss.peek() == 'f') || (ss.peek() == 'F')) {
                    ss.ignore();
                    val = (sign > 0) ? std::numeric_limits<T>::max() : std::numeric_limits<T>::lowest();           
                    return;
                }
            }         
        }
        if ((ss.peek() == 'n') || (ss.peek() == 'N')) {
            ss.ignore();
            if ((ss.peek() == 'a') || (ss.peek() == 'A')) {
                ss.ignore();
                if ((ss.peek() == 'n') || (ss.peek() == 'N')) {
                    ss.ignore();
                    val = (sign > 0) ? std::numeric_limits<T>::max() : std::numeric_limits<T>::lowest();           
                    return;
                }
            }
        }

        // integer part
        ss >> val;
        val *= sign;

        // neglect decimal or exponential part, if present
        if (ss.peek() == '.' || ss.peek() == 'e' || ss.peek() == 'E') {
            
            ss.ignore();

            auto ch = static_cast<char>(ss.peek());
            while (std::regex_match(std::string{ ch }, std::regex("[0-9]")) || ch == '+' || ch == '-') {
                ss.ignore();
                ch = static_cast<char>(ss.peek());
            }

        }

    }

    // reads an unsigned integer type
    template<typename T,
        typename std::enable_if_t<
        std::is_integral<T>::value && !std::is_signed<T>::value && !is_char_t<T>::value>* = nullptr>
    static void read_atom(std::stringstream &ss, T &val)
    {
        // remove leading spaces & signs
        while (ss.peek() == ' ' || ss.peek() == '+' || ss.peek() == '-') {
            ss.ignore();
        }

        // inf and nan (will return numeric_limits max())
        if ((ss.peek() == 'i') || (ss.peek() == 'I')) {
            ss.ignore();
            if ((ss.peek() == 'n') || (ss.peek() == 'N')) {
                ss.ignore();
                if ((ss.peek() == 'f') || (ss.peek() == 'F')) {
                    ss.ignore();
                    val = std::numeric_limits<T>::max();           
                    return;
                }
            }         
        }
        if ((ss.peek() == 'n') || (ss.peek() == 'N')) {
            ss.ignore();
            if ((ss.peek() == 'a') || (ss.peek() == 'A')) {
                ss.ignore();
                if ((ss.peek() == 'n') || (ss.peek() == 'N')) {
                    ss.ignore();
                    val = std::numeric_limits<T>::max();           
                    return;
                }
            }
        }

        // input
        ss >> val;

        // neglect decimal part, if present
        if (ss.peek() == '.') {
            ss.ignore();
            while (std::regex_match(std::string{ static_cast<char>(ss.peek()) }, std::regex("[0-9]"))) {
                ss.ignore();
            }
        }

    }

    // reads a character type other than char
    template<typename T,
        typename std::enable_if_t<
        is_char_t<T>::value && !std::is_same<T, char>::value>* = nullptr>
    static void read_atom(std::stringstream &ss, T &val)
    {
        char r;
        read_atom(ss, r);
        val = static_cast<T>(r);
    }

    // reads a bool
    static void read_atom(std::stringstream &ss, bool &val)
    {
        // leading spaces
        while (ss.peek() == ' ') {
            ss.ignore();
        }

        // true, false or a number
        if (ss.peek() == 't') {
            std::string s;
            ss >> s;
            if (std::regex_match(s, std::regex("\\W*true\\W*"))) {
                val = true;
            }
        }
        else if (ss.peek() == 'f') {
            std::string s;
            ss >> s;
            if (std::regex_match(s, std::regex("\\W*false\\W*"))) {
                val = false;
            }
        }
        else {
            double a;
            read_atom(ss, a);
            val = !eq_fp(a, 0., 0.);
        }

    }

    // reads a std::string (written in the text between "")
    static void read_atom(std::stringstream &ss, std::string &val)
    {
        // remove leading spaces
        while (ss.peek() == ' ') {
            ss.ignore();
        }

        // get everything between "..."
        std::string s;
        std::smatch m;
        ss >> s;
        std::regex_search(s, m, std::regex("\"([^\"]*)"));
        if (m.size() >= 2) {
            val = m[1].str();

            if (!std::regex_search(s, std::regex(".+\""))) {

                auto ch = static_cast<char>(ss.peek());
                auto ch_prev{ val.back() };

                // keep reding until the next " (not preceeded by \) is encountered
                while (ch != '\"' || ch_prev == '\\') {

                    if (ch == '\"' && ch_prev == '\\') {
                        val.pop_back();
                    }
                    val += ch;
                        
                    ch_prev = ch;
                    ss.ignore();
                    ch = static_cast<char>(ss.peek());
                }

                if (ch == '\"') {
                    ss.ignore();
                }
            }

        }
        else {
            val = std::string();
        }

    }

    // reads a char (written in the text between '')
    static void read_atom(std::stringstream &ss, char &val)
    {
        // remove leading spaces
        while (ss.peek() == ' ') {
            ss.ignore();
        }

        // get character between ' '
        std::string s;
        std::smatch m;
        ss >> s;
        std::regex_search(s, m, std::regex("\'([^\']+)"));
        if (m.size() >= 2) {
            val = m[1].str()[0];

            if (!std::regex_search(s, std::regex(".+\'"))) {

                auto ch = static_cast<char>(ss.peek());
                auto ch_prev{ '\0' };

                while (ch != '\'' || ch_prev == '\\') {
                    ch_prev = ch;
                    ss.ignore();
                    ch = static_cast<char>(ss.peek());
                }
                if (ss.peek() == '\'') {
                    ss.ignore();
                }
            }

        }
        else {
            val = '\0';
        }

    }


};


struct eval_handler
{

    static bool has_eval(const std::string &str)
    {
        return str.find("eval") != std::string::npos;
    }

    template<typename T, std::size_t Rank>
    static tr7::Marray<T, Rank> parse_marray_expression(std::string expr) noexcept(false)
    {
        // matches expressions of the type "eval(a * f [+-] b)", where a and b 
        // are numbers of type T and f is one of these Marray initializer functions:
        // zeros, ones, eye, colon, linspace


        // get the argument to "eval"
        const std::regex rev("^eval\\s*\\{\\s*(.*)\\s*\\}\\W*");
        std::smatch m;

        std::regex_match(expr, m, rev);
        if (m.size() == 0) {
            throw std::runtime_error("tr7::Paramfile::parse_marray_expression.");
        }
        expr = m[1].str();


        // get "a", written at the start
        double ad = 1.0;
        T a = static_cast<T>(ad);
        if (search_fp_number(ad, expr, "^\\s*", std::string())) {
            a = static_cast<T>(ad);
        }
        else {
            // no "a" in text, at least look for a sign before "f"
            std::regex sreg("^\\s*([+-])\\s*");
            if (std::regex_search(expr, m, sreg)) {
                auto s = m[1].str();
                if (s == "-") {
                    a = static_cast<T>(-1);
                }
            }

        }

        // get "b", written after the closing bracket of the function
        double bd = 0.0;
        search_fp_number(bd, expr, "\\)\\s*", "\\W*$");
        const auto b = static_cast<T>(bd);


        // get "f" and its arguments
        std::regex_search(expr, m, std::regex("([a-z]*)\\s*\\(\\s*(.*)\\s*\\)"));
        if (m.size() != 3) {
            throw std::runtime_error("tr7::Paramfile::parse_marray_expression.");
        }
        const auto function_str = m[1].str();
        std::stringstream sargs(m[2].str());

        std::vector<double> args;
        double temp;
        while (sargs >> temp) {
            args.emplace_back(temp);

            if (sargs.peek() == ',') {
                sargs.ignore();
            }

        }

        try {
            return return_from_eval<T, Rank>(a, function_str, args, b);

        }
        catch (...) {
            throw std::runtime_error("tr7::Paramfile::parse_marray_expression.");

        }

    }

    template<typename T, std::size_t Rank,
        typename std::enable_if_t<
        Rank == 1, T>* = nullptr>
    static tr7::Marray<T, 1> return_from_eval(T a, const std::string &fun_str, const std::vector<double> &fun_args, T b) noexcept(false)
    {
        if (fun_str == "zeros" && fun_args.size() == 1) {
            return a * tr7::zeros<T>(static_cast<std::size_t>(fun_args.front())) + b;
        }
        else if (fun_str == "ones" && fun_args.size() == 1) {
            return a * tr7::ones<T>(static_cast<std::size_t>(fun_args.front())) + b;
        }
        else if (fun_str == "linspace" && fun_args.size() == 3) {
            return a * tr7::linspace(T(fun_args.front()), T(fun_args.at(1)), static_cast<int>(fun_args.back())) + b;
        }
        else if (fun_str == "colon" && fun_args.size() == 3) {
            return a * tr7::colon(T(fun_args.front()), T(fun_args.at(1)), T(fun_args.back())) + b;
        }
        else if (fun_str == "colon" && fun_args.size() == 2) {
            return a * tr7::colon(T(fun_args.front()), T(fun_args.back())) + b;
        }
        else {
            throw std::runtime_error("tr7::Paramfile::return_from_eval.");
        }

    }

    template<typename T, std::size_t Rank,
        typename std::enable_if_t<
        Rank == 2, T>* = nullptr>
    static tr7::Marray<T, 2> return_from_eval(T a, const std::string &fun_str, const std::vector<double> &fun_args, T b) noexcept(false)
    {
        if (fun_str == "zeros" && fun_args.size() == 1) {
            return a * tr7::zeros<T>(static_cast<std::size_t>(fun_args.front()), static_cast<std::size_t>(fun_args.front())) + b;
        }
        else if (fun_str == "zeros" && fun_args.size() == 2) {
            return a * tr7::zeros<T>(static_cast<std::size_t>(fun_args.front()), static_cast<std::size_t>(fun_args.back())) + b;
        }
        else if (fun_str == "ones" && fun_args.size() == 1) {
            return a * tr7::ones<T>(static_cast<std::size_t>(fun_args.front()), static_cast<std::size_t>(fun_args.front())) + b;
        }
        else if (fun_str == "ones" && fun_args.size() == 2) {
            return a * tr7::ones<T>(static_cast<std::size_t>(fun_args.front()), static_cast<std::size_t>(fun_args.back())) + b;
        }
        else if (fun_str == "eye" && fun_args.size() == 1) {
            return a * tr7::eye<T>(static_cast<std::size_t>(fun_args.front())) + b;
        }
        else {
            throw std::runtime_error("tr7::Paramfile::return_from_eval.");
        }

    }

    static bool search_fp_number(double &number,
        const std::string& expr, const std::string &regexp_prefix, const std::string &regexp_suffix)
    {
        //
        // Searches and matches a number in a string expression, returns true on success
        //

        // match
        const std::string fp_number{ "([+-]?\\s*[0-9]+(?:[.][0-9]*)?|[.][0-9]+)" };
        const std::regex regex_number(regexp_prefix + fp_number + regexp_suffix);

        std::smatch m;
        std::regex_search(expr, m, regex_number);

        if (m.size() != 0) {

            auto ss{ std::stringstream(m[1].str()) };
            double sign{ 1. };

            while (!ss.eof()) {
                if (ss.peek() == ' ' || ss.peek() == '+') {
                    ss.ignore();
                }
                else if (ss.peek() == '-') {
                    sign = -1.;
                    ss.ignore();
                }
                else {
                    ss >> number;
                    break;
                }

            }
            number = std::copysign(number, sign);
            return true;

        }
        else {
            return false;

        }

    }


};

