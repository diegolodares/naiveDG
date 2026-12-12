#ifndef _NAIVEDG_MESH_RESTARTER_H_
#define _NAIVEDG_MESH_RESTARTER_H_
#pragma once


#include "env.h"


//
// Defines the Mesh_restarter class, which can be used to set the initial state
// for a mesh from previous results (which were saved to at least 2 binary files,
// a mesh file and a states file).
//


namespace naiveDG
{
    class Mesh_restarter
    {
        //
        // Supplies and initial state obtained from two binary files, a mesh file and a states file.
        //

    public:

        Mesh_restarter(const std::string &meshfilename,
                       const std::string &statesfilename,
                       std::ptrdiff_t states_wtick = std::numeric_limits<std::ptrdiff_t>::max()) :
            _mesh(meshfilename),
            _mesh_global_indices_chapter{ _mesh.wtick2loc(std::numeric_limits<std::size_t>::max()).first - 3 },
            _states(statesfilename),
            _statesloc{ _states.wtick2loc(states_wtick) }
        {

            Console_logger::get() << "naiveDG::Mesh_restarter: fetching restarting info from binary meshfile \"" << meshfilename
                                  << "\" and binary statesfile \"" << statesfilename << "\"..." << std::endl;


            // check coherence between the files: they must have been written by the same number of processes
            if (_mesh.group_size() != _states.group_size()) {
                std::runtime_error excp("naiveDG::Mesh_restarter::Mesh_restarter(): group_size is incoherent in the provided solution files.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            // calculate what must be the state_size (== the size of a single state), and check that it is a natural number
            const auto mesh_polydegs_chapter = _mesh_global_indices_chapter + 2;

            std::size_t total_num_points{ 0u };
            std::size_t solution_count{ 0u };
            for (auto p = 0; p < _mesh.group_size(); ++p) {
                const auto &all_polydegs_xyz = _mesh(mesh_polydegs_chapter, 0u, p);

                for (auto count = 0u; count < all_polydegs_xyz.size(); count += 3u) {
                    const auto num_points_along_x = static_cast<std::size_t>(all_polydegs_xyz[count]) + 1;
                    const auto num_points_along_y = static_cast<std::size_t>(all_polydegs_xyz[count + 1]) + 1;
                    const auto num_points_along_z = static_cast<std::size_t>(all_polydegs_xyz[count + 2]) + 1;
                    total_num_points += num_points_along_x * num_points_along_y * num_points_along_z;
                }

                const auto &all_states = _states(_statesloc.first, _statesloc.second, p);
                solution_count += all_states.size();

            }

            if (solution_count % total_num_points) {
                std::runtime_error excp("naiveDG::Mesh_restarter::Mesh_restarter(): the data written to the input files is not consistent, it does not yield an integer state_size.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
            else {
                _written_state_size = solution_count / total_num_points;
            }

        }


        const std::size_t& written_state_size() const { return _written_state_size; }


        template<typename StateType, typename... Args>
        std::vector<StateType> states_of_element(std::size_t element_global_index, Args&&... args) const
        {
            //
            // Returns a vector of states for the element with the input global index. If
            // sizeof...(Args) == 0, returns them as they were written. If args... consists in 3
            // quadrature_groups (quadra_x, quadra_y, quadra_z), the returned states will get adapted
            // to the polynomial degree defined by them.
            //

#ifdef _MSC_VER
            int element_process;
            std::size_t element_pos_in_process;
            std::tie(element_process, element_pos_in_process)
#else
            const auto [element_process, element_pos_in_process]
#endif
                = find_element(element_global_index);

#ifdef _MSC_VER
            std::size_t element_states_offset;
            std::array<std::size_t, 3> element_num_points;
            std::array<node_mode, 3> element_node_modes;
            std::tie(element_states_offset,
                     element_num_points,
                     element_node_modes)
#else
            const auto [element_states_offset,
                element_num_points,
                element_node_modes]
#endif
                = characterize_element(element_process, element_pos_in_process);


            // get an iterator to the beggining of our element's states
            auto element_states_begin = _states(_statesloc.first, _statesloc.second, element_process).cbegin() + _written_state_size * element_states_offset;

            return adapt_or_copy_states<StateType>(element_states_begin, element_num_points, element_node_modes, std::forward<Args>(args)...);

        }


    private:

        std::pair<int, std::size_t> find_element(std::size_t element_global_index) const noexcept(false)
        {
            //
            // Find element in the written mesh, look at each process. The lists of element indices that
            // were written by each process are always sorted, so we can use binary_find on them.
            // Returns a pair [element_process, element_position_in_process]
            //

            for (auto p = 0; p < _mesh.group_size(); ++p) {
                const auto &all_global_indices = _mesh(_mesh_global_indices_chapter, 0u, p);

                const auto el = binary_find(all_global_indices.cbegin(), all_global_indices.cend(), element_global_index);

                if (el != all_global_indices.cend()) {
                    return std::make_pair(p, std::distance(all_global_indices.begin(), el));
                }

            }

            std::runtime_error excp("naiveDG::Mesh_restarter::find_element(): input element global index not found.");
            std::cerr << excp.what() << std::endl;
            throw excp;

        }

        std::tuple<std::size_t, std::array<std::size_t, 3>, std::array<node_mode, 3>> characterize_element(int element_process, std::size_t element_position_in_process) const
        {
            //
            // Returns [element_states_offset, (element_number_of_points_along_x, element_number_of_points_along_y, element_number_of_points_along_z),
            // (element_node_mode_along_x, element_node_mode_along_y, element_node_mode_along_z)].
            //
            // The inputs are the result of find_element().
            //

            // calculate the element's states offset by counting the polynomial degrees of the elements that come before it
            // (they were written as p_x_element0, p_y_element0, p_z_element0, p_x_element1, p_y_element1, p_z_element1, ...)
            const auto mesh_polydegs_chapter = _mesh_global_indices_chapter + 2;
            const auto &all_polydegs_xyz = _mesh(mesh_polydegs_chapter, 0u, element_process);

            std::size_t element_states_offset{ 0u };
            for (auto count = 0u; count < element_position_in_process; ++count) {
                const auto num_points_along_x = static_cast<std::size_t>(all_polydegs_xyz[3 * count]) + 1;
                const auto num_points_along_y = static_cast<std::size_t>(all_polydegs_xyz[3 * count + 1]) + 1;
                const auto num_points_along_z = static_cast<std::size_t>(all_polydegs_xyz[3 * count + 2]) + 1;

                element_states_offset += num_points_along_x * num_points_along_y * num_points_along_z;
            }

            // get the element's number of points
            const auto element_num_points = std::array<std::size_t, 3>{ static_cast<std::size_t>(all_polydegs_xyz[3 * element_position_in_process]) + 1,
                                                                        static_cast<std::size_t>(all_polydegs_xyz[3 * element_position_in_process + 1]) + 1,
                                                                        static_cast<std::size_t>(all_polydegs_xyz[3 * element_position_in_process + 2]) + 1 };

            // get the element's node modes
            const auto mesh_nodemodes_chapter = _mesh_global_indices_chapter + 1;
            const auto &all_nodemodes_xyz = _mesh(mesh_nodemodes_chapter, 0u, element_process);
            const auto element_node_modes = std::array<node_mode, 3>{ static_cast<node_mode>(static_cast<unsigned short>(all_nodemodes_xyz[3 * element_position_in_process])),
                                                                      static_cast<node_mode>(static_cast<unsigned short>(all_nodemodes_xyz[3 * element_position_in_process + 1])),
                                                                      static_cast<node_mode>(static_cast<unsigned short>(all_nodemodes_xyz[3 * element_position_in_process + 2])) };


            return std::make_tuple(element_states_offset, element_num_points, element_node_modes);

        }


        template<typename StateType, typename InputIt, typename... Args>
        std::vector<StateType> adapt_or_copy_states(InputIt element_states_begin, const std::array<std::size_t, 3> &element_num_points,
                                                    const std::array<node_mode, 3> &) const
        {
            //
            // Copies the written element's states into the output vector. We will exploit the fact that StateTypes MUST
            // always be CONTIGUOUS types.
            //

            const auto element_total_num_points = element_num_points[0] * element_num_points[1] * element_num_points[2];

            std::vector<StateType> ret(element_total_num_points, StateType{ 0. });

            if (_written_state_size == StateType::size) {
                std::copy(element_states_begin, element_states_begin + StateType::size * element_total_num_points, &ret[0][0]);

            }
            else {
                // we want to retrieve a larger/shorter state from the file (e.g., initializing a Navier-Stokes mesh from a RANS solution, and vice versa)
                const auto diffsize = std::max(0, static_cast<int>(_written_state_size) - static_cast<int>(StateType::size));
                const auto minsize = diffsize > 0 ? StateType::size : _written_state_size;

                for (auto &&r : ret) {
                    for (auto s = 0u; s < minsize; ++s) {
                        r[s] = *element_states_begin++;
                    }
                    std::advance(element_states_begin, diffsize);
                }

            }

            return ret;

        }


        template<typename StateType, typename InputIt>
        std::vector<StateType> adapt_or_copy_states(InputIt element_states_begin, const std::array<std::size_t, 3> &element_num_points,
                                                    const std::array<node_mode, 3> &element_node_modes,
                                                    const quadrature_group &quadra_x,
                                                    const quadrature_group &quadra_y,
                                                    const quadrature_group &quadra_z) const

        {
            //
            // Adapts the written element's states into the polynomial order defined by the input quadrature_groups.
            //

            const auto &new_num_points_along_x = quadra_x.num_points();
            const auto &new_node_mode_along_x = quadra_x.mode();

            const auto &new_num_points_along_y = quadra_y.num_points();
            const auto &new_node_mode_along_y = quadra_y.mode();

            const auto &new_num_points_along_z = quadra_z.num_points();
            const auto &new_node_mode_along_z = quadra_z.mode();

            const auto needs_projection = new_num_points_along_x != element_num_points[0] || new_node_mode_along_x != element_node_modes[0] ||
                                          new_num_points_along_y != element_num_points[1] || new_node_mode_along_y != element_node_modes[1] ||
                                          new_num_points_along_z != element_num_points[2] || new_node_mode_along_z != element_node_modes[2];


            if (needs_projection) {
                // ensure that the required projection matrices exist
                if (!_projector.contains(element_num_points[0], element_node_modes[0], new_num_points_along_x, new_node_mode_along_x)) {
                    _projector.insert(quadrature_group(element_node_modes[0], element_num_points[0]), quadra_x);
                }
                if (!_projector.contains(element_num_points[1], element_node_modes[1], new_num_points_along_y, new_node_mode_along_y)) {
                    _projector.insert(quadrature_group(element_node_modes[1], element_num_points[1]), quadra_y);
                }
                if (!_projector.contains(element_num_points[2], element_node_modes[2], new_num_points_along_z, new_node_mode_along_z)) {
                    _projector.insert(quadrature_group(element_node_modes[2], element_num_points[2]), quadra_z);
                }

                // perform the projection
                std::vector<StateType> ret(new_num_points_along_x * new_num_points_along_y * new_num_points_along_z, StateType{ 0. });
                const auto &T_x = _projector(element_num_points[0], element_node_modes[0], new_num_points_along_x, new_node_mode_along_x);
                const auto &T_y = _projector(element_num_points[1], element_node_modes[1], new_num_points_along_y, new_node_mode_along_y);
                const auto &T_z = _projector(element_num_points[2], element_node_modes[2], new_num_points_along_z, new_node_mode_along_z);


                // we may want to retrieve a larger/shorter state from the file (e.g., initializing a Navier-Stokes mesh from a RANS solution, and vice versa)
                const auto diffsize = std::max(0, static_cast<int>(_written_state_size) - static_cast<int>(StateType::size));
                const auto minsize = diffsize > 0 ? StateType::size : _written_state_size;

                for (auto kn = 0u; kn < new_num_points_along_z; ++kn) {
                    for (auto jn = 0u; jn < new_num_points_along_y; ++jn) {
                        for (auto in = 0u; in < new_num_points_along_x; ++in) {
                            const auto ijk_n = in + new_num_points_along_x * (jn + new_num_points_along_y * kn);

                            auto states_original = element_states_begin;

                            for (auto ko = 0u; ko < element_num_points[2]; ++ko) {
                                const auto &Tk = T_z[kn + ko * new_num_points_along_z];

                                for (auto jo = 0u; jo < element_num_points[1]; ++jo) {
                                    const auto Tjk = T_y[jn + jo * new_num_points_along_y] * Tk;

                                    for (auto io = 0u; io < element_num_points[0]; ++io) {
                                        const auto Tijk = T_x[in + io * new_num_points_along_x] * Tjk;

                                        for (auto s = 0u; s < minsize; ++s) {
                                            ret[ijk_n][s] += Tijk * (*states_original++);
                                        }
                                        std::advance(states_original, diffsize);
                                    }
                                }
                            }
                        }
                    }
                }

                return ret;

            }
            else {
                // projection wasn't really necessary
                return adapt_or_copy_states<StateType>(element_states_begin, element_num_points, element_node_modes);

            }


        }


        const Binary_results<scalar> _mesh;
        const std::size_t _mesh_global_indices_chapter;

        const Binary_results<scalar> _states;
        const std::pair<std::size_t, std::size_t> _statesloc;

        std::size_t _written_state_size;
        mutable projection_group _projector;

    };


}


#endif
