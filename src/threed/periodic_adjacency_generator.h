#ifndef _NAIVEDG_PERIODIC_ADJACENCY_GENERATOR_H_
#define _NAIVEDG_PERIODIC_ADJACENCY_GENERATOR_H_
#pragma once


#include "threed/meshfile.h"
#include "threed/mappings.h"
#include "threed/bc_specification.h"


//
// Defines the Periodic_adjacency_generator class, which creates
// the periodic adjacency of a mesh description (specified via a
// Meshfile object).
//


namespace naiveDG
{
    class Periodic_adjacency_generator
    {
        //
        // Generates periodic adjacency of a mesh description and saves the results.
        //

    public:

        using size_type = std::size_t;
        using list_type = std::vector<size_type>;

        // we'll use this type to compare lists of coordinates of the corners of periodic faces
        using periodic_faces_coordinates_type = std::array<const Vector3d *, 4>;


        Periodic_adjacency_generator() = default;

        Periodic_adjacency_generator(const Meshfile &meshfile, const bc_specification &bc_spec)
        {
            generate(meshfile, bc_spec);
        }


        // generate the periodic adjacency from a mesh and a
        // bc_specification, and save the results
        void generate(const Meshfile &meshfile, const bc_specification &bc_spec);


        // query if there is a periodic situation
        constexpr const bool& empty() const { return _empty; }

        // see if the queried element has periodic neighbours
        bool has_periodic_neighbours(std::size_t element_index) const;

        // returns the list of the periodic neighbours of the queried element
        view<const list_type> list_of_periodic_neighbours(std::size_t element_index) const;

        // returns the list of the periodic sides of the queried element
        view<const list_type> list_of_periodic_sides(std::size_t element_index) const;

        // brodacasts through MPI the data contained in the object
        // that exists in the "root" rank, populating the objects
        // in the rest of ranks
        void broadcast(int root);


        // compare coordinates of candidates to a periodic connection
        static std::tuple<bool, std::array<std::size_t, 4>, Vector3d> compare_periodic_faces_coordinates(const periodic_faces_coordinates_type &minus_list,
                                                                                                         const periodic_faces_coordinates_type &plus_list);

        // compare coordinates of candidates to a periodic connection
        static std::tuple<bool, std::array<std::size_t, 4>> compare_periodic_faces_coordinates(const periodic_faces_coordinates_type &minus_list,
                                                                                               const periodic_faces_coordinates_type &plus_list,
                                                                                               const Vector3d &separation_vector);


    private:

        bool _empty;                      // controls if there is a need to generate a periodic adjacency (there are defined periodic bc's),
                                          // all containers will be empty if it is false.

        list_type _periodic_elements;     // a sorted list of the elements that have periodic neighbours

        list_type _periodic_xadj;         // at position "i" contains the offset of the list of periodic neighbours of the element
                                          // whose index is given by _periodic_elements[i]. This list is contained in _periodic_adjncy

        list_type _periodic_adjncy;       // from position "_periodic_xadj[i]" onwards, contains the list of neighbours of the element
                                          // whose index is given by _periodic_elements[i]. This lists lasts until
                                          // _periodic_xadj[i + 1] - 1.

        list_type _periodic_sides_adjncy; // like the one above but representing a list of the sides of the element that are periodic.
                                          // its contents should be cast to naiveDG::side.


        void generate_impl(const Meshfile &meshfile, const bc_specification &bc_spec);

        bool check_input_bc_specification(const bc_specification &bc_spec) const;

        view<const list_type> make_adjacency_view(std::size_t element_index, const list_type &_adjncy) const;

    };


    //
    // Periodic_adjacency_generator impl
    //

    inline void Periodic_adjacency_generator::generate(const Meshfile &meshfile, const bc_specification &bc_spec)
    {
        //
        // Generates all of the periodic adjacency info for the input mesh and
        // boundary conditions.
        //

        // first of all check if there are periodic bc's, and if they're consistent
        _empty = check_input_bc_specification(bc_spec);

        if (!_empty) {
            generate_impl(meshfile, bc_spec);
        }

    }


    inline void Periodic_adjacency_generator::generate_impl(const Meshfile &meshfile, const bc_specification &bc_spec)
    {
        const auto &num_elements = meshfile.num_elements();

        // get a list of the elements at each periodic boundary
        _periodic_xadj.push_back(0u);
        std::unordered_map<std::string, std::vector<std::pair<std::size_t, side>>> periodic_boundaries_map;
        for (auto ecount = 0u; ecount < num_elements; ++ecount) {

            const auto &element_info = meshfile.element_infos()[ecount];

            if (element_info.is_at_boundary) {

                // loop sides, see if any of them is periodic
                bool element_is_periodic{ false };
                std::size_t num_periodic_neighs{ 0u };
                for (auto s : side_enumeration) {

                    const auto &side_name = element_info.boundarynames[s];

                    if (side_name != Meshfile::not_a_domain_boundary) {
                        // the element's side is a domain boundary, now check if the user
                        // specified it as periodic
                        const auto bc = bc_spec.find(side_name);
                        if (bc == bc_spec.end()) {
                            std::runtime_error excp("naiveDG::Periodic_adjacency_generator::generate: domain boundary \"" + side_name + "\" has not been assigned a boundary condition type."
                                                    " Check the input bc_specification.");
                            std::cerr << excp.what() << std::endl;
                            throw excp;
                        }

                        if (bc->second->is_periodic()) {
                            element_is_periodic = true;

                            ++num_periodic_neighs;

                            // increment the map of periodic faces for later use
                            periodic_boundaries_map[side_name].emplace_back(std::make_pair(ecount, s));
                        }

                    }


                }

                if (element_is_periodic) {
                    _periodic_elements.push_back(ecount);
                    _periodic_xadj.push_back(_periodic_xadj.back() + num_periodic_neighs);
                }

            }

        }

        // shrink to fit since we've been reallocating these containers without control, and they'll
        // won't need to grow any more
        _periodic_elements.shrink_to_fit();
        _periodic_xadj.shrink_to_fit();


        static constexpr const auto invalid_element = std::numeric_limits<std::size_t>::max();
        _periodic_adjncy.resize(_periodic_xadj.back(), invalid_element);
        _periodic_sides_adjncy.resize(_periodic_xadj.back(), invalid_element);


        // now that we have the list, find the correspondence between periodic elements
        for (auto me = periodic_boundaries_map.begin(); me != periodic_boundaries_map.end();) {

            const auto &my_name = me->first;
            const auto &my_list_of_elements_and_sides = me->second;

            // get my partner: we already know it exists since we've already checked that
            // the input bc_specification is correct
            const auto &name_of_my_partner = static_cast<const periodic_bc_description *>(bc_spec.at(my_name).get())->periodic_partner;
            auto &my_partners_list_of_elements_and_sides = periodic_boundaries_map[name_of_my_partner];


            // the separation vector defines the distance between 2 periodic
            // boundaries. Once we find it, it must remain the same for the
            // complete boundary
            Vector3d separation_vector{ 0. };
            bool first_match_occurred{ false };


            // loop my list of elements and sides
            for (const auto &element_and_side : my_list_of_elements_and_sides) {

                const auto &my_element = element_and_side.first;
                const auto &my_side = element_and_side.second;
                const auto &all_my_corners = meshfile.element_infos()[my_element].corner_list;
                const auto vf = Hexa::vertices_of_face(my_side);

                const auto my_face_corners_coordinates = periodic_faces_coordinates_type{ &meshfile.nodes()[all_my_corners[vf[0]]],
                                                                                          &meshfile.nodes()[all_my_corners[vf[1]]],
                                                                                          &meshfile.nodes()[all_my_corners[vf[2]]],
                                                                                          &meshfile.nodes()[all_my_corners[vf[3]]] };

                // loop my partner's list of elements and sides to find a match for this element side
                bool element_match{ false };
                for (auto element_and_side_of_the_partner = my_partners_list_of_elements_and_sides.cbegin();
                     element_and_side_of_the_partner != my_partners_list_of_elements_and_sides.cend();
                     ++element_and_side_of_the_partner) {

                    const auto &his_element = element_and_side_of_the_partner->first;
                    const auto &his_side = element_and_side_of_the_partner->second;

                    const auto &all_his_corners = meshfile.element_infos()[his_element].corner_list;
                    const auto vfp = Hexa::vertices_of_face(his_side);
                    const auto his_face_corners_coordinates = periodic_faces_coordinates_type{ &meshfile.nodes()[all_his_corners[vfp[0]]],
                                                                                               &meshfile.nodes()[all_his_corners[vfp[1]]],
                                                                                               &meshfile.nodes()[all_his_corners[vfp[2]]],
                                                                                               &meshfile.nodes()[all_his_corners[vfp[3]]] };

                    if (!first_match_occurred) {
                        std::tie(element_match, std::ignore, separation_vector) = compare_periodic_faces_coordinates(my_face_corners_coordinates, his_face_corners_coordinates);
                        if (element_match) {
                            first_match_occurred = true;
                        }
                    }
                    else {
                        std::tie(element_match, std::ignore) = compare_periodic_faces_coordinates(my_face_corners_coordinates, his_face_corners_coordinates, separation_vector);
                    }

                    if (element_match) {
                        // we have a match! establish the periodic adjacency
                        const auto my_element_pos_as_periodic = std::distance(_periodic_elements.cbegin(), binary_find(_periodic_elements.cbegin(), _periodic_elements.cend(), my_element));
                        const auto his_element_pos_as_periodic = std::distance(_periodic_elements.cbegin(), binary_find(_periodic_elements.cbegin(), _periodic_elements.cend(), his_element));

                        {
                            auto pos = 0u;
                            const auto &offset = _periodic_xadj[my_element_pos_as_periodic];
                            while (_periodic_adjncy[offset + pos] != invalid_element) {
                                ++pos;
                            }
                            _periodic_adjncy[offset + pos] = his_element;
                            _periodic_sides_adjncy[offset + pos] = static_cast<std::size_t>(my_side);
                        }

                        {
                            auto pos = 0u;
                            const auto &offset = _periodic_xadj[his_element_pos_as_periodic];
                            while (_periodic_adjncy[offset + pos] != invalid_element) {
                                ++pos;
                            }
                            _periodic_adjncy[offset + pos] = my_element;
                            _periodic_sides_adjncy[offset + pos] = static_cast<std::size_t>(his_side);
                        }

                        // erase the match (it is no longer necessary) & exit the partner loop
                        my_partners_list_of_elements_and_sides.erase(element_and_side_of_the_partner);
                        break;

                    }

                }

                if (!element_match) {
                    // I did not find a partner element, error
                    std::runtime_error excp("naiveDG::Periodic_adjacency_generator::generate_impl: failure at connecting faces when creating the periodic "
                        "domain boundary \"" + my_name + "\" which is partnered with domain boundary \"" + name_of_my_partner + "\".");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

            }


            // erase my partner boundary from the map since we don't need it.
            // NOTE: the commented part cannot happen in our context, since we've already
            //       checked that the input bc_specification is correct. Nevertheless,
            //       I'll leave it here since it shows how one has to traverse a container
            //       in C++ while erasing its contents.
            //if (me != my_partner_in_the_map) {
                periodic_boundaries_map.erase(name_of_my_partner);
                ++me;
            //}
            //else {
            //    me = periodic_boundaries_map.erase(name_of_my_partner);
            //}


        }

    }


    inline bool Periodic_adjacency_generator::check_input_bc_specification(const bc_specification &bc_spec) const noexcept(false)
    {
        //
        // Checks the input bc_specification of a mesh, and returns true if it
        // hasn't got any periodic boundary conditions, false otherwise.
        //

        bool mesh_has_periodic_bcs{ false };

        for (auto me = bc_spec.cbegin(); me != bc_spec.cend(); ++me) {

            if (me->second->is_periodic()) {

                // indeed...
                mesh_has_periodic_bcs = true;

                // get my name
                const auto &my_name = me->first;

                // find my partner
                const auto *my_description = dynamic_cast<const periodic_bc_description *>(me->second.get());
                if (!my_description) {
                    std::runtime_error excp("naiveDG::Periodic_adjacency_generator::check_input_bc_specification: the bc_description"
                                            " of domain boundary \"" + my_name + "\", specified as periodic, should be an instance of"
                                            " \"naiveDG::periodic_bc_description\".");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

                const auto &name_of_my_partner = my_description->periodic_partner;
                const auto my_partner = bc_spec.find(name_of_my_partner);
                if (my_partner == bc_spec.cend()) {
                    std::runtime_error excp("naiveDG::Periodic_adjacency_generator::check_input_bc_specification: domain boundary \"" + my_name + "\" specified as periodic "
                                            "does not have a partner.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

                // check that the partner isn't myself!
                if (me == my_partner) {
                    std::runtime_error excp("naiveDG::Periodic_adjacency_generator::check_input_bc_specification: domain boundary \"" + my_name + "\" specified as periodic "
                                            "cannot have itself as a partner.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

                // check that my partner is also periodic and has me as a partner
                const auto *my_partners_description = dynamic_cast<const periodic_bc_description *>(my_partner->second.get());
                if (my_partners_description == nullptr) {
                    std::runtime_error excp("naiveDG::Periodic_adjacency_generator::check_input_bc_specification: domain boundary \"" + my_name + "\" specified as periodic "
                                            "has \"" + name_of_my_partner + "\" as partner, while \"" + name_of_my_partner + "\" has not been specified as periodic.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
                else {
                    const auto &name_of_the_partner_of_my_partner = my_partners_description->periodic_partner;
                    if (name_of_the_partner_of_my_partner != my_name) {
                        std::runtime_error excp("naiveDG::Periodic_adjacency_generator::check_input_bc_specification: domain boundary \"" + my_name + "\" specified as periodic "
                                                " has \"" + name_of_my_partner + "\" as partner, while \"" + name_of_my_partner + "\" has \"" + name_of_the_partner_of_my_partner + "\" as partner.");
                        std::cerr << excp.what() << std::endl;
                        throw excp;
                    }
                }


            }

        }

        return !mesh_has_periodic_bcs;

    }


    inline bool Periodic_adjacency_generator::has_periodic_neighbours(std::size_t element_index) const
    {
        if (!_empty) {
            return binary_find(_periodic_elements.cbegin(), _periodic_elements.cend(), element_index) != _periodic_elements.cend();
        }
        else {
            return false;
        }

    }

    inline auto Periodic_adjacency_generator::list_of_periodic_neighbours(std::size_t element_index) const -> view<const list_type>
    {
        return make_adjacency_view(element_index, _periodic_adjncy);
    }

    inline auto Periodic_adjacency_generator::list_of_periodic_sides(std::size_t element_index) const -> view<const list_type>
    {
        return make_adjacency_view(element_index, _periodic_sides_adjncy);
    }

    inline auto Periodic_adjacency_generator::make_adjacency_view(std::size_t element_index, const list_type &_adjncy) const -> view<const list_type>
    {
        if (!_empty) {
            const auto el = binary_find(_periodic_elements.cbegin(), _periodic_elements.cend(), element_index);
            if (el != _periodic_elements.cend()) {
                const auto idx = std::distance(_periodic_elements.cbegin(), el);
                return make_const_view(_adjncy, range(_periodic_xadj[idx], _periodic_xadj[idx + 1] - 1));
            }
        }

        static const list_type nullc;
        return make_const_view(nullc, range(0, 0, 0));

    }


    inline void Periodic_adjacency_generator::broadcast(int root)
    {
        //
        // Brodacasts through MPI the data contained in the object
        // that exists in the "root" rank, populating the objects
        // in the rest of ranks
        //

#ifndef _MPI
        (void)root;

#else
        const auto &p = MPI_process::get();

        // first of all see if there's no need to communicate
        // (MPI does not recognize the bool type, so we'll
        // cast to int)
        int empty_ = static_cast<int>(this->_empty);

        MPI_Bcast(&empty_, root, p.comm());

        if (p.rank() != root) {
            this->_empty = !!empty_;
        }

        if (!this->_empty) {

            std::size_t periodic_elements_size;
            std::size_t periodic_xadj_size;
            std::size_t periodic_adjncy_size;
            std::size_t periodic_sides_adjncy_size;

            // the root rank should possess a perfectly filled part_mesh_result object,
            // so we can get its sizes
            if (p.rank() == root) {
                periodic_elements_size = this->_periodic_elements.size();
                periodic_xadj_size = this->_periodic_xadj.size();
                periodic_adjncy_size = this->_periodic_adjncy.size();
                periodic_sides_adjncy_size = this->_periodic_sides_adjncy.size();
            }

            // the other ranks have empty objects:
            // here they get the sizes to allocate their data
            MPI_Bcast(&periodic_elements_size, root, p.comm());
            MPI_Bcast(&periodic_xadj_size, root, p.comm());
            MPI_Bcast(&periodic_adjncy_size, root, p.comm());
            MPI_Bcast(&periodic_sides_adjncy_size, root, p.comm());
            if (p.rank() != root) {
                this->_periodic_elements.resize(periodic_elements_size);
                this->_periodic_xadj.resize(periodic_xadj_size);
                this->_periodic_adjncy.resize(periodic_adjncy_size);
                this->_periodic_sides_adjncy.resize(periodic_sides_adjncy_size);
            }

            // here everyone finally gets the partition info from the
            // root rank
            MPI_Bcast(&this->_periodic_elements, root, p.comm());
            MPI_Bcast(&this->_periodic_xadj, root, p.comm());
            MPI_Bcast(&this->_periodic_adjncy, root, p.comm());
            MPI_Bcast(&this->_periodic_sides_adjncy, root, p.comm());

        }
#endif

    }


    inline auto Periodic_adjacency_generator::compare_periodic_faces_coordinates(const periodic_faces_coordinates_type &minus_list,
                                                                                 const periodic_faces_coordinates_type &plus_list) -> std::tuple<bool, std::array<std::size_t, 4>, Vector3d>
    {
        //
        // Compares coordinates of 2 lists. Returs [match, transformation, separation_vector]. The two latter results are only valid if
        // "match" is true. "transformation" is a list of indices that converts the minus_list into the plus_list. For example (in 2D), if
        // minus_list = { { 10., 2. }, { 10., 3. } } and plus_list = { { 15., 3. }, { 15., 2. } }, the separation_vector would be { 5., 0. }, "match"
        // would be true, and transformation would be { 1, 0 }, since the second element of minus_list corresponds to the first element of the
        // plus_list, and the first element of the minus_list corresponds to the second element of the plus_list, i.e.,
        //
        //                            minus_list(transformation) + separation_vector = plus_list.
        //

        // if a separation_vector exists, it must be = 0.25 * (sum(plus_list) - sum(minus_list))
        Vector3d separation_vector = 0.25 * ((*std::get<0>(plus_list) + *std::get<1>(plus_list) + *std::get<2>(plus_list) + *std::get<3>(plus_list)) -
            (*std::get<0>(minus_list) + *std::get<1>(minus_list) + *std::get<2>(minus_list) + *std::get<3>(minus_list)));

#ifdef _MSC_VER
        bool match;
        std::array<std::size_t, 4> transformation;
        std::tie(match, transformation)
#else
        const auto [match, transformation]
#endif
            = compare_periodic_faces_coordinates(minus_list,
                                                 plus_list,
                                                 separation_vector);

        return std::make_tuple(match, transformation, separation_vector);

    }

    inline auto Periodic_adjacency_generator::compare_periodic_faces_coordinates(const periodic_faces_coordinates_type &minus_list,
                                                                                 const periodic_faces_coordinates_type &plus_list,
                                                                                 const Vector3d &separation_vector) -> std::tuple<bool, std::array<std::size_t, 4>>
    {
        //
        // Compares coordinates taking into account the input separation_vector. Returns [match, transformation]. See the
        // overload above for more info.
        //

        static constexpr auto size_ = std::tuple_size<periodic_faces_coordinates_type>::value;

        // now look for matches
        std::array<std::size_t, size_> transformation;
        std::vector<std::size_t> prev_matches;
        prev_matches.reserve(size_);

        bool general_match = true;
        for (auto mcount = 0u; mcount != size_; ++mcount) {
            bool single_match = false;
            for (auto pcount = 0u; pcount != size_; ++pcount) {

                if (std::find(prev_matches.cbegin(), prev_matches.cend(), pcount) != prev_matches.cend()) {
                    continue;
                }

                const auto m_p_s = *minus_list[mcount] + separation_vector;

                single_match = eq_fp<scalar>(m_p_s.x(), plus_list[pcount]->x()) &&
                               eq_fp<scalar>(m_p_s.y(), plus_list[pcount]->y()) &&
                               eq_fp<scalar>(m_p_s.z(), plus_list[pcount]->z());

                if (single_match) {
                    transformation[pcount] = mcount;
                    prev_matches.push_back(pcount);
                    break;
                }
            }

            if (!single_match) {
                general_match = false;
                break;
            }

        }

        return std::make_tuple(general_match, transformation);

    }


}


#endif
