#ifndef _TR7_PARAMFILE_H_
#define _TR7_PARAMFILE_H_
#pragma once


#include <cstring>
#include <string>
#include <fstream>
#include <sstream>
#include <unordered_map>
#include <regex>


#include "tr7/marray.h"
#include "tr7/base/rotation_primitives.h"


//
// Paramfile class: imports a parameter file. See "tr7/base/details/paramfile_example.txt" for an example.
//


namespace tr7
{

    class Paramfile
    {
    public:
        
        using container_type = std::unordered_map<std::string, std::string>;
        

        Paramfile() = default;
        explicit Paramfile(const std::string &filename) { import(filename); }

        constexpr const std::string& filename() const { return _filename; }


        template<typename T = double>
        T get(const std::string &varname) const noexcept(false);
        
        template<typename T = double>
        void try_get(const std::string &varname, T &var) const noexcept;


        void import(std::string filename);

        bool empty() const;
        void clear();

        const std::vector<std::string>& fieldnames() const;
        std::vector<std::string> fieldnames(const std::string &structname) const noexcept;

        bool contains(const std::string &var) const;

  
    private:

        std::string _filename;

        container_type _contents;

        // structs are only parsed once they've been queried for the first time
        mutable std::unordered_map<std::string, container_type> _queried_structs; 

        // fieldnames are filled from the first time they're queried
        mutable std::vector<std::string> _fieldnames;
        

#ifdef _MSC_VER
        // disable Visual Studio 2015 useless warning 
        // ("'const' static/global data initialized with compiler generated default constructor fills the object with zeros")
#pragma warning(push)
#pragma warning(disable : 4268)
#endif

        static constexpr const std::array<const char *, 4> comment{ "#", "!", "//", "%" };
        static constexpr const std::array<char, 2> labelequal{ ':', '=' };

#ifdef _MSC_VER
#pragma warning(pop)
#endif


        container_type import_impl(std::istream &iss) const noexcept(false);

        std::pair<std::string, std::string> get_struct_as_string(std::istream &iss, std::string &opening_line) const noexcept(false);

        container_type::const_iterator query(std::string varname) const noexcept(false);
        container_type::const_iterator return_from_query(const std::string &varname, 
                                                         container_type::const_iterator c, 
                                                         const container_type &container) const noexcept(false);
        container_type::const_iterator emplace_and_query_struct(const std::string &varname,
                                                                std::size_t point_pos,
                                                                std::size_t point_pos_prev,
                                                                const container_type &container) const noexcept(false);

        std::vector<std::string> fieldnames_impl(container_type::const_iterator first, 
                                                 container_type::const_iterator last) const;

        static std::string trim(const std::string &line);
        static std::string ltrim(const std::string &line);
        static std::string rtrim(const std::string &line);

        bool is_comment(const std::string &tline) const;
        static bool is_struct(const std::string &line);
        std::string erase_trailing_comment(std::string line) const;
        std::size_t labelequal_pos(const std::string &line) const;


        // member templates that further implement the "get" operation
#include "tr7/details/paramfile__private.inc"
        

    };


    template<typename T>
    inline T Paramfile::get(const std::string &varname) const noexcept(false)
    {
        const auto c = query(varname);            
        try {
            return get_impl<T>(c, static_cast<T *>(nullptr));
        }
        catch (...) {
            std::runtime_error excp("tr7::Paramfile::get: variable " + varname + " could not be retrieved from file " + _filename);
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        
    }

    template<typename T>
    inline void Paramfile::try_get(const std::string &varname, T &var) const noexcept
    {
        // If varname can be get from the file, edits var 
        // with the value read from varname.
        // Else, leaves var untouched.

        // redirect cerr to avoid the warning messages
        std::stringbuf cerr_dump;
        std::streambuf *cerr_ = std::cerr.rdbuf(&cerr_dump);

        try {
            var = get<T>(varname);    
        }
        catch (...) {}
        
        // restore cerr
        std::cerr.rdbuf(cerr_);

        return;
    }

    inline Paramfile::container_type::const_iterator Paramfile::query(std::string varname) const noexcept(false)
    {
        // trim spaces
        varname = trim(varname);

        auto last_point_pos = varname.find_last_of('.');
        if (last_point_pos == std::string::npos) {
            // variable query
            return return_from_query(varname, _contents.find(varname), _contents);
            
        }
        else if ((last_point_pos == varname.length() - 1) || (last_point_pos == 0)) {
            std::runtime_error excp("tr7::Paramfile::query: invalid struct access, cannot have a leading/trailing dot.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        else {
            
            // try a fast return if the struct was already created
            const auto s = _queried_structs.find(varname.substr(0, last_point_pos));
            if (s != _queried_structs.cend()) {
                return return_from_query(varname, s->second.find(varname.substr(last_point_pos + 1)), s->second);

            }
            else {
                // struct emplacement (level 0) + query
                const auto first_point_pos = varname.find_first_of('.');
                if (first_point_pos != 0u) {
                    return emplace_and_query_struct(varname, first_point_pos, std::string::npos, _contents);
                }
                else {
                    std::runtime_error excp("tr7::Paramfile::query: invalid struct access, cannot have a leading dot.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
            }

        }
        
    }

    inline Paramfile::container_type::const_iterator Paramfile::return_from_query(const std::string &varname, 
                                                                                  container_type::const_iterator c,
                                                                                  const container_type &container) const noexcept(false)
    {
        if (c != container.cend()) {
            return c;
        }
        else {
            std::runtime_error excp("tr7::Paramfile::return_from_query: variable " + varname + " is not present in file " + _filename);
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
    }

    inline Paramfile::container_type::const_iterator Paramfile::emplace_and_query_struct(const std::string &varname,
                                                                                         std::size_t point_pos, 
                                                                                         std::size_t point_pos_prev,
                                                                                         const container_type &container) const noexcept(false)
    {
        const auto struct_name = varname.substr(0, point_pos);
        auto s = _queried_structs.find(struct_name);
        if (s == _queried_structs.cend()) {

            // parse the new struct
            const auto inner_name = (point_pos_prev == std::string::npos) ? struct_name : struct_name.substr(point_pos_prev);
            
            const auto c = container.find(inner_name);
            if (c != container.cend()) {
                auto iss = std::istringstream(c->second);
                std::tie(s, std::ignore) = _queried_structs.emplace(struct_name, import_impl(iss));
            }
            else {
                std::runtime_error excp("tr7::Paramfile::query: struct " + struct_name + " cannot be retrieved from file " + _filename + ". Check the file's syntax.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
        }
        

        point_pos_prev = ++point_pos;
        point_pos = varname.find_first_of('.', point_pos_prev);
        if (point_pos == point_pos_prev) {
            std::runtime_error excp("tr7::Paramfile::query_struct: invalid struct access, cannot have two contiguous dots.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        if (point_pos == std::string::npos) {
            if (point_pos_prev < varname.length()) {
                // return the queried struct field
                return return_from_query(varname, s->second.find(varname.substr(point_pos_prev)), s->second);
            }
            else {
                // return the struct's first field
                return return_from_query(struct_name, s->second.begin(), s->second);
            }
        }
        else {
            return emplace_and_query_struct(varname, point_pos, point_pos_prev, s->second);
        }

    }


    inline void Paramfile::import(std::string filename)
    {
        std::swap(_filename, filename);
        _fieldnames.clear();
        _queried_structs.clear();

        std::ifstream file{ _filename };
        if (file.is_open() && file.peek() != std::ifstream::traits_type::eof()) {
            _contents = import_impl(file);
        }
        else {
            // nonexistent or empty file, clear the object and leave
            _contents.clear();
        }

    }

    inline Paramfile::container_type Paramfile::import_impl(std::istream &iss) const noexcept(false)
    {
        container_type ret;

        std::string line;
        std::string current_key;
        while (std::getline(iss, line)) {

            auto tline{ ltrim(line) };

            if (tline.empty()) {
                continue;

            }
            else if (is_comment(tline)) {
                continue;

            }
            else if (is_struct(tline)) {
                auto struct_name_and_contents = get_struct_as_string(iss, tline);
                ret.insert_or_assign(std::move(struct_name_and_contents.first), std::move(struct_name_and_contents.second));

            }
            else {
                auto pos{ labelequal_pos(tline) };

                if (pos < tline.size() - 1) {
                    // new label
                    current_key = trim(tline.substr(0, pos - 1));

                    auto rest = trim(erase_trailing_comment(tline.substr(pos + 1, tline.size())));

                    ret.insert_or_assign(current_key, rest + '\n');

                }
                else if (pos == std::string::npos && !current_key.empty()) {
                    // new row
                    ret.at(current_key) += trim(erase_trailing_comment(tline)) + '\n';

                }
                else {
                    std::runtime_error excp("tr7::Paramfile::import: file " + _filename + " is ill-formed.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;

                }

            }

        }

        return ret;

    }

    inline std::pair<std::string, std::string> Paramfile::get_struct_as_string(std::istream &iss, std::string &opening_line) const noexcept(false)
    {
        //
        // returns a pair of strings with the struct's name & contents.
        //

        // a correct opening has the form "struct NAME [\n] {", where NAME 
        // only has alphanumeric/underscore characters
        const std::regex regex_struct_name("struct\\s+(\\w*)");
        std::smatch m;
        const auto has_name = std::regex_search(opening_line, m, regex_struct_name);

        if (!has_name) {
            goto bad_struct;

        }
        else {
            const auto struct_name = m[1].str();

            const std::regex regex_complete_opening("(\\{)");
            auto has_complete_opening = std::regex_search(opening_line, m, regex_complete_opening);

            std::string line = has_complete_opening ? opening_line.substr(m.position(1) + m.length(1)) + '\n' : std::string{};

            std::string struct_contents;
            bool has_closing{ false };
            do {

                auto tline{ erase_trailing_comment(trim(line)) };

                if (tline.empty()) {
                    continue;
                }
                else if (is_comment(tline)) {
                    continue;
                }
                else if (!has_complete_opening) {
                    if (tline.front() == '{') {
                        has_complete_opening = true;

                        tline = tline.substr(1);
                        if (tline.length() == 0u) {
                            continue;
                        }

                    }
                    else {
                        goto bad_struct;
                    }

                } 
                else if (is_struct(tline)) {
                    auto nested_struct_name_and_contents = get_struct_as_string(iss, tline);
                    struct_contents.append("struct " + nested_struct_name_and_contents.first + '{' + nested_struct_name_and_contents.second + "}\n");

                }


                const auto closing_pos = tline.find_first_of('}');    
                has_closing = closing_pos != std::string::npos;

                if (has_closing) {
                    if (closing_pos + 1 < tline.length()) {
                        opening_line = tline.substr(closing_pos + 1);
                    }
                    else {
                        opening_line.clear();
                    }
                    tline = trim(tline.substr(0, closing_pos));
                }
                if (tline.length() > 0u) {
                    struct_contents.append(tline + '\n');
                }
                if (has_closing) {
                    break;
                }

            } while (std::getline(iss, line));

            if (!has_closing) {
                goto bad_struct;
            }

            return std::make_pair(struct_name, struct_contents + '\n');

        }

    bad_struct: 
        std::runtime_error excp("tr7::Paramfile::import_struct: bad definition.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }


    inline bool Paramfile::empty() const
    {
        return _contents.empty();
    }

    inline void Paramfile::clear()
    {
        _filename.clear();
        _fieldnames.clear();
        _queried_structs.clear();
        _contents.clear();
    }

    inline bool Paramfile::contains(const std::string &var) const
    {
        return _contents.find(var) != _contents.cend();
    }

    inline const std::vector<std::string>& Paramfile::fieldnames() const
    {
        // return the fieldnames of the file
        if (_fieldnames.empty()) {
            _fieldnames = fieldnames_impl(_contents.cbegin(), _contents.cend());
        }
        return _fieldnames;
    }

    inline std::vector<std::string> Paramfile::fieldnames(const std::string &structname) const noexcept
    {
        // redirect cerr to avoid the possible warning messages
        std::stringbuf cerr_dump;
        std::streambuf *cerr_ = std::cerr.rdbuf(&cerr_dump);

        std::vector<std::string> ret;
        try {
            // if structname is really a struct, return its fieldnames
            const auto varname = trim(structname);
            const auto varname_closed = varname + '.';
            auto sbegin = emplace_and_query_struct(varname_closed, varname_closed.find_first_of('.'), std::string::npos, _contents);

            ret = fieldnames_impl(sbegin, _queried_structs.at(varname).cend());
        }
        catch (...) {}

        // restore cerr
        std::cerr.rdbuf(cerr_);

        // if the user did not query a real structname, he may have queried a variablename...
        // a variable has no fields, so we will return an empty result
        return ret;

    }

    inline std::vector<std::string> Paramfile::fieldnames_impl(container_type::const_iterator first, 
                                                               container_type::const_iterator last) const
    {
        std::vector<std::string> ret(std::distance(first, last));
        std::transform(first, last, ret.begin(),
            [](container_type::const_reference c) { return c.first; });
        return ret;
    }

    inline std::string Paramfile::trim(const std::string &line)
    {
        return ltrim(rtrim(line));
    }

    inline std::string Paramfile::ltrim(const std::string &line)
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

    inline std::string Paramfile::rtrim(const std::string &line)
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

    inline bool Paramfile::is_comment(const std::string &tline) const
    {
        // checks if input line (which MUST be trimmed) is a comment,
        // i.e., starts with a char* form the list of comments

        for (const auto &c : comment) {
            if (tline.compare(0, std::strlen(c), c) == 0) {
                return true;
            }
        }

        return false;

    }

    inline bool Paramfile::is_struct(const std::string &tline)
    {
        return tline.length() >= 6u && tline.compare(0u, 6u, "struct") == 0;
    }

    inline std::string Paramfile::erase_trailing_comment(std::string line) const
    {

        std::string ret;
        std::swap(ret, line);

        const std::regex regex_has_str("(?:[^\\\\]|^)\""); // match a " (but not if it is preceeded by /)
        const std::regex regex_has_ch("(?:[^\\\\]|^)'");   // match a ' (but not if it is preceeded by /)

        const auto has_str = std::regex_search(ret, regex_has_str);
        const auto has_ch = !has_str && std::regex_search(ret, regex_has_ch);
    
        if (has_str || has_ch) {

            std::string s{ ret };
            
            std::regex reg;
            std::regex reg_empty;
            if (has_str) {
                // we are dealing with strings
                ret = ret.substr(0, ret.find_first_of('\"'));

                reg = "((?:[^\\\\]|^)\".*?[^\\\\]\")"; // match text between "..." (but not consider " if preceeded by \)
                reg_empty = "((?:[^\\\\]|^)\"?[^\\\\]\")";
            }
            else if (has_ch) {
                // we are dealing with chars
                ret = ret.substr(0, ret.find_first_of('\''));

                reg = "((?:[^\\\\]|^)'.*?[^\\\\]')"; // match text between '...' (but not consider ' if preceeded by \)
                reg_empty = "((?:[^\\\\]|^)'?[^\\\\]')";
            }

            std::smatch m;
            bool stay{ true };
            while (stay) {
                if (std::regex_search(s, m, reg)) {
                    ret += m[1].str();
                    s = m.suffix();
                    continue;
                }
                if (std::regex_search(s, m, reg_empty)) {
                    ret += ' ';
                    s = m.suffix();
                    continue;
                }
                stay = false;
            }

            for (const auto &c : comment) {
                if (s.find(c) != std::string::npos) {
                    return ret;
                }
            }
            if (trim(s) == "}") {
                ret += s;
            }

        }
        else {

            // easy case: numbers, struct etc
            // find the comment
            for (const auto &c : comment) {
                const auto pos = ret.find(c);
                if (pos == std::string::npos) {
                    continue;
                }

                if (pos != std::string::npos) {
                    return ret.substr(0, pos);
                }

            }

        }

        return ret;

    }

    inline std::size_t Paramfile::labelequal_pos(const std::string &tline) const
    {
        // finds position of a separator from the list of separators. 
        // Returns std::string::npos if not found

        std::array<std::size_t, std::tuple_size<decltype(labelequal)>::value> p;

        auto pit = p.begin();
        for (const auto &le : labelequal) {
            *pit++ = tline.find_first_of(le);
        }
        return *std::min_element(p.cbegin(), p.cend());
    }


}


#endif