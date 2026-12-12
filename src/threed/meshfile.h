#ifndef _NAIVEDG_MESHFILE_H_
#define _NAIVEDG_MESHFILE_H_
#pragma once


#include <sstream>
#include <fstream>
#include <set>


#include "polynomials.h"
#include "threed/geometry.h"


//
// Defines the Meshfile class, which imports a *.mesh file generated
// in Kopriva's format. These meshes are always h-conforming and made out
// of Hexas.
//


namespace naiveDG
{
    class Meshfile
    {
        //
        // Imports a meshfile written in Kopriva's format. These meshes
        // are always h-conforming and made out of Hexas. It also has the
        // capacity of generating a mesh of cuboids given the number of
        // elements along each dimension and the domain along the x, y
        // and z axes.
        //

    public:

        struct element_info
        {
            //
            // Represents how elements will be described
            //

            bool is_polyhedral;
            bool is_at_boundary;

            using corner_list_type = std::array<std::size_t, 8>;
            corner_list_type corner_list;

            sixsides<bool> face_flags;
            sixsides<dynarray<Vector3d, 2>> surface_points;
            sixsides<std::string> boundarynames;

        };


        // some static const helper variables
        static constexpr char comment = '#';

        static constexpr const char *not_a_domain_boundary{ "---" };


        Meshfile() = default;

        template<typename... Args>
        Meshfile(Args&&... args)
        {
            read_mesh(std::forward<Args>(args)...);
        }


        // read a mesh file and translate it into the info we want
        void read_mesh(const std::string &filename, scalar scale = 1.) noexcept(false);

        // generate a cubic mesh (of cubic elements, duh)
        void read_mesh(std::size_t num_elements_along_x, std::size_t num_elements_along_y, std::size_t num_elements_along_z,
                       std::array<scalar, 2> xlimits, std::array<scalar, 2> ylimits, std::array<scalar, 2> zlimits,
                       scalar scale = 1.) noexcept(false);


        // query the filename
        constexpr const std::string& filename() const { return _filename; }

        // query the number of nodes
        constexpr const std::size_t& num_nodes() const { return _num_nodes; }

        // query the number of elements
        constexpr const std::size_t& num_elements() const { return _num_elements; }

        // query the polynomial degree in which the curved faces are specified
        constexpr const std::size_t& faces_polydegree() const { return _faces_polydegree; }

        // query the number of points along a dimension that the curved faces will have
        constexpr std::size_t faces_num_points_along_dim() const { return _faces_polydegree + 1u; }

        // query the number of faces
        constexpr const std::size_t& num_faces() const { return _num_faces; }

        // query the number of boundary faces
        constexpr const std::size_t& num_boundary_faces() const { return _num_boundary_faces; }

        //query the number of internal faces
        constexpr std::size_t num_internal_faces() const { return _num_faces - _num_boundary_faces; }

        // query the container that holds all the nodes
        constexpr const std::vector<Vector3d>& nodes() const { return _nodes; }

        // query the container that holds the element_infos
        constexpr const std::vector<element_info>& element_infos() const { return _element_infos; }

        // query the Chevyshev-Gauss-Lobatto nodes on which the curved faces are defined (along their x dimension)
        constexpr const vector& surfaces_nodes_along_x() const { return _surfaces_CGL_nodes; }

        // query the Chevyshev-Gauss-Lobatto nodes on which the curved faces are defined (along their y dimension)
        constexpr const vector& surfaces_nodes_along_y() const { return _surfaces_CGL_nodes; }

        // query the names of the domain boundaries
        constexpr const auto& domain_boundary_names() const { return _domain_boundary_names; }

    private:

        // data members
        std::string _filename;
        std::size_t _num_nodes;
        std::size_t _num_elements;
        std::size_t _faces_polydegree;
        std::size_t _num_faces;
        std::size_t _num_boundary_faces;

        vector _surfaces_CGL_nodes;
        std::vector<Vector3d> _nodes;
        std::vector<element_info> _element_infos;
#ifndef _MSC_VER
        std::set<std::string> _domain_boundary_names;
#else
        // Visual Studio 2015 appears to have a bug in std::set... it causes a segmentation fault
        std::vector<std::string> _domain_boundary_names;
#endif


        template<class CharT, class Traits, class Allocator>
        static void safe_getline_from_meshfile(std::basic_istream<CharT, Traits>& input, std::basic_string<CharT, Traits, Allocator> &str);

    };


    //
    // Meshfile impl
    //

    inline void Meshfile::read_mesh(const std::string &filename, scalar scale) noexcept(false)
    {
        // copy the file name
        _filename = filename;


        // open file, prepare to read
        std::ifstream file(_filename);
        if (!file.is_open()) {
            std::runtime_error excp("naiveDG::Meshfile::read_meshfile: cannot open file " + _filename + '.');
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        std::string line;


        // 1: general sizes. The first line is num_nodes, num_elements, faces_polydegree
        safe_getline_from_meshfile(file, line);
        std::istringstream(line) >> _num_nodes >> _num_elements >> _faces_polydegree;

        // element faces are always defined at Chebyshev-Gauss-Lobatto nodes
        const auto Nf = _faces_polydegree + 1;
        if (Nf >= 2) {
            // we only need them if we're going to have curved faces in our mesh
            _surfaces_CGL_nodes = Chebyshev_basis(Nf).GLobatto_nodes(Nf);
        }


        // 2: node definition. One line per node coordinates [x, y, z]
        _nodes.resize(_num_nodes);
        for (auto &&n : _nodes) {
            safe_getline_from_meshfile(file, line);
            std::istringstream(line) >> n;
            n *= scale;

        }


        // 3: element definition: list of its corners (related to the already read nodes),
        // faces points, boundarynames.
        _num_boundary_faces = 0u;
        _element_infos.resize(_num_elements);
        _domain_boundary_names.clear();
        for (auto &&e : _element_infos) {

            // corner list, in 2 lines
            safe_getline_from_meshfile(file, line);
            std::istringstream(line) >> e.corner_list[0] >> e.corner_list[1] >> e.corner_list[2] >> e.corner_list[3] >> e.corner_list[4] >> e.corner_list[5];

            safe_getline_from_meshfile(file, line);
            std::istringstream(line) >> e.corner_list[6] >> e.corner_list[7];


            // corners are one-based in the file, so change them to zero-based!
            for (auto &&cl : e.corner_list) {
                --cl;
            }


            // face flags, in one line
            safe_getline_from_meshfile(file, line);
            std::istringstream(line) >> e.face_flags.front() >> e.face_flags.back() >> e.face_flags.bottom() >> e.face_flags.right() >> e.face_flags.top() >> e.face_flags.left();

            e.is_polyhedral = !std::accumulate(e.face_flags.cbegin(), e.face_flags.cend(), false, std::logical_or<bool>());
            for (auto s : side_enumeration) {
                if (e.face_flags[s]) {
                    // curved face, read its points (one per line, [x, y, z]). Flat faces are constructed from the element's corners,
                    // so their points are not written in the file
                    e.surface_points[s] = zeros<Vector3d>(Nf, Nf);
                    for (auto j = 0u; j < Nf; ++j) {
                        for (auto i = 0u; i < Nf; ++i) {
                            safe_getline_from_meshfile(file, line);
                            std::istringstream(line) >> e.surface_points[s](i, j);

                            e.surface_points[s](i, j) *= scale;
                        }
                    }

                }
                else {
                    // empty for a flat face
                    e.surface_points[s] = dynarray<Vector3d, 2>{};
                }

            }

            // now, we have a list of strings that indicate us if the element lies at one or more boundaries of our domain
            safe_getline_from_meshfile(file, line);
            std::istringstream(line) >> e.boundarynames.front() >> e.boundarynames.back() >> e.boundarynames.bottom() >> e.boundarynames.right() >> e.boundarynames.top() >> e.boundarynames.left();

            e.is_at_boundary = false;
            for (auto &&bn : e.boundarynames) {
                if (bn != not_a_domain_boundary) {
                    e.is_at_boundary = true;

                    //  convert to lower case
                    std::transform(bn.cbegin(), bn.cend(), bn.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

                    ++_num_boundary_faces;
#ifndef _MSC_VER
                    _domain_boundary_names.insert(bn);
#else
                    if (std::find(_domain_boundary_names.cbegin(), _domain_boundary_names.cend(), bn) == _domain_boundary_names.cend()) {
                        _domain_boundary_names.emplace_back(bn);
                    }
#endif

                }
            }


        }


        // we've finished reading the file, do the last calculations
        _num_faces = (6 * _num_elements + _num_boundary_faces) / 2;

    }


    inline void Meshfile::read_mesh(std::size_t num_elements_along_x, std::size_t num_elements_along_y, std::size_t num_elements_along_z,
                                    std::array<scalar, 2> xlimits, std::array<scalar, 2> ylimits, std::array<scalar, 2> zlimits,
                                    scalar scale) noexcept(false)
    {
        // there's no file associated to this mesh
        _filename = "";


        // check that inputs are ok
        if (xlimits[1] <= xlimits[0]) {
            std::runtime_error excp("naiveDG::Meshfile::read_mesh: x-limits must be monotonically increasing.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        else if (ylimits[1] <= ylimits[0]) {
            std::runtime_error excp("naiveDG::Meshfile::read_mesh: y-limits must be monotonically increasing.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        else if (zlimits[1] <= zlimits[0]) {
            std::runtime_error excp("naiveDG::Meshfile::read_mesh: z-limits must be monotonically increasing.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        else if (num_elements_along_x == 0u) {
            std::runtime_error excp("naiveDG::Meshfile::read_mesh: the number of elements along x cannot be zero.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        else if (num_elements_along_y == 0u) {
            std::runtime_error excp("naiveDG::Meshfile::read_mesh: the number of elements along y cannot be zero.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }
        else if (num_elements_along_z == 0u) {
            std::runtime_error excp("naiveDG::Meshfile::read_mesh: the number of elements along z cannot be zero.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


        // generate breaks
        const auto num_breaks_along_x = num_elements_along_x + 1;
        const auto num_breaks_along_y = num_elements_along_y + 1;
        const auto num_breaks_along_z = num_elements_along_z + 1;

        const auto xbreaks = linspace<scalar>(xlimits[0], xlimits[1], num_breaks_along_x);
        const auto ybreaks = linspace<scalar>(ylimits[0], ylimits[1], num_breaks_along_y);
        const auto zbreaks = linspace<scalar>(zlimits[0], zlimits[1], num_breaks_along_z);


        // 1: general sizes: num_nodes, num_elements, faces_polydegree
        _num_nodes = num_breaks_along_x * num_breaks_along_y * num_breaks_along_z;
        _num_elements = num_elements_along_x * num_elements_along_y * num_elements_along_z;
        _faces_polydegree = 0u;


        // we don't need Chebyshev-Gauss-Lobatto nodes for the faces, since they're not curved
        _surfaces_CGL_nodes = vector{};


        // 2: node definition. One line per node coordinates [x, y, z]
        _nodes.resize(_num_nodes);
        auto n = _nodes.begin();
        for (const auto &z : zbreaks) {
            for (const auto &y : ybreaks) {
                for (const auto &x : xbreaks) {
                    *n = Vector3d{ x, y, z } * scale;
                    ++n;
                }
            }
        }


        // 3: element definition: list of its corners (related to the already read nodes),
        // faces points, boundarynames.
        const auto corner_index = [num_breaks_along_x, num_breaks_along_y, num_breaks_along_z](std::size_t i, std::size_t j, std::size_t k)
                                  {
                                      return i + num_breaks_along_x * (j + num_breaks_along_y * k);
                                  };

        _num_boundary_faces = 0u;
        _element_infos.resize(_num_elements);
        auto e = _element_infos.begin();
        for (auto k = 0u; k < num_elements_along_z; ++k) {
            for (auto j = 0u; j < num_elements_along_y; ++j) {
                for (auto i = 0u; i < num_elements_along_x; ++i) {
                    // cuboidal element corners
                    e->corner_list[0] = corner_index(i, j, k);
                    e->corner_list[1] = corner_index(i + 1, j, k);
                    e->corner_list[2] = corner_index(i + 1, j + 1, k);
                    e->corner_list[3] = corner_index(i, j + 1, k);
                    e->corner_list[4] = corner_index(i, j, k + 1);
                    e->corner_list[5] = corner_index(i + 1, j, k + 1);
                    e->corner_list[6] = corner_index(i + 1, j + 1, k + 1);
                    e->corner_list[7] = corner_index(i, j + 1, k + 1);


                    // the element is of course a polyhedral
                    e->is_polyhedral = true;


                    // no need for face points or face flags, since all of them are flat.
                    // We also initialize the boundarynames to interior faces
                    e->face_flags = sixsides<bool>(false);
                    e->surface_points = sixsides<dynarray<Vector3d, 2>>{};
                    e->boundarynames = sixsides<std::string>(not_a_domain_boundary);


                    // now we put the correct boundarynames if necessary
                    if (i == 0u || num_elements_along_x == 1u) {
                        e->boundarynames.left() = "left";
                    }
                    if (i == num_elements_along_x - 1 || num_elements_along_x == 1u) {
                        e->boundarynames.right() = "right";
                    }

                    if (j == 0u || num_elements_along_y == 1u) {
                        e->boundarynames.front() = "front";
                    }
                    if (j == num_elements_along_y - 1 || num_elements_along_y == 1u) {
                        e->boundarynames.back() = "back";
                    }

                    if (k == 0u || num_elements_along_z == 1u) {
                        e->boundarynames.bottom() = "bottom";
                    }
                    if (k == num_elements_along_z - 1 || num_elements_along_z == 1u) {
                        e->boundarynames.top() = "top";
                    }

                    e->is_at_boundary = false;
                    for (const auto &bn : e->boundarynames) {
                        if (bn != not_a_domain_boundary) {
                            e->is_at_boundary = true;
                            ++_num_boundary_faces;
                        }
                    }


                    ++e;

                }
            }
        }


        // the cubemesh has fixed boundary names
        _domain_boundary_names = { "front", "back", "bottom", "right", "top", "left" };


        // we've finished generating the cubemesh, do the last calculations
        _num_faces = (6 * _num_elements + _num_boundary_faces) / 2;

    }


    template<class CharT, class Traits, class Allocator>
    inline void Meshfile::safe_getline_from_meshfile(std::basic_istream<CharT, Traits> &input, std::basic_string<CharT, Traits, Allocator> &str)
    {
        static const auto is_empty_or_comment = [](const std::string &str)
        {
            const auto first_nonspace = std::find_if_not(str.cbegin(), str.cend(), [](unsigned char ch)
                                                                                   {
                                                                                       return std::isspace(ch);
                                                                                   });

            if (first_nonspace != str.cend()) {
                // is first non-whitespace character equal to comment?
                return *first_nonspace == Meshfile::comment;
            }
            else {
                // empty or all-whitespaces
                return true;
            }

        };


        do {
            if (!input || input.eof()) {
                std::runtime_error excp("naiveDG::Meshfile::safe_getline_from_meshfile: could not read line. The file could be ill-formed.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            std::getline(input, str);

        } while (is_empty_or_comment(str));

    }


}


#endif