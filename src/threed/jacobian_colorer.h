#ifndef _NAIVEDG_JACOBIAN_COLORER_H_
#define _NAIVEDG_JACOBIAN_COLORER_H_


#include "reorder.h"
#include "threed/mesh_colorer.h"


//
// Defines the Jacobian_colorer class, that calculates
// the local (in-process) state-wise jacobian colors from
// the given global element-wise colors of a mesh (generated
// by a Mesh_colorer object).
//


namespace naiveDG
{
    template<typename SizeType = Mesh_colorer::size_type>
    class Jacobian_colorer
    {
        //
        // Generates & holds information about each state-wise jacobian color.
        //
        // The jacobian is a block-matrix in which each block represents a statedot
        // and its derivatives with respect to the state (for example, for the
        // Navier-Stokes equations, a block would be a 5x5 scalar matrix). With MPI,
        // its rows will get distributed amongst the processes. The rows are numbered
        // according to the local mesh element indices in each process, plus an offset
        // due to the processes of lesser rank.
        //

    public:

        using size_type = SizeType;              // adds flexibility depending on the library
                                                 // we use to manipulate (fill, shift, invert,
                                                 // etc) the jacobian matrix
        using list_type = std::vector<SizeType>;

        struct statewise_color
        {
            //
            // Represents a single state-wise color, Jacobian_colorer will
            // hold a vector of them.
            //

            statewise_color(
#ifdef _MPI
                            list_type &&cols_of_jac_affecting_this_rank_global_numbering_,
#endif
                            list_type &&cols_of_jac_local_numbering_,
                            list_type &&rows_of_jac_global_numbering_,
                            list_type &&rows_of_jac_displs_) :
#ifdef _MPI
              cols_of_jac_affecting_this_rank_global_numbering{ std::forward<list_type>(cols_of_jac_affecting_this_rank_global_numbering_) },
#endif
              cols_of_jac_local_numbering{ std::forward<list_type>(cols_of_jac_local_numbering_) },
              rows_of_jac_global_numbering{ std::forward<list_type>(rows_of_jac_global_numbering_) },
              rows_of_jac_displs{ std::forward<list_type>(rows_of_jac_displs_) },
#ifdef _MPI
              num_cols_of_jac_affecting_this_rank{ static_cast<int>(cols_of_jac_affecting_this_rank_global_numbering.size()) },
#endif
              num_cols_of_jac{ static_cast<int>(cols_of_jac_local_numbering.size()) },
              num_rows_of_jac{ static_cast<int>(rows_of_jac_global_numbering.size()) }
              {}

#ifdef _MPI
            list_type cols_of_jac_affecting_this_rank_global_numbering;  // columns of the jacobian in this color that perturb this rank (global Jacobian numbering)
#endif
            list_type cols_of_jac_local_numbering;  // columns of the jacobian in this color and in this process (local Jacobian numbering)

            list_type rows_of_jac_global_numbering;  // rows of the jacobian in this color and in this process (global Jacobian numbering)
            list_type rows_of_jac_displs;            // at position "i", contains the position in the rows_of_jac from which the list of
                                                     // rows that belong to cols_of_jac_affecting_this_rank[i] starts (without MPI, cols_of_jac[i])

#ifdef _MPI
            int num_cols_of_jac_affecting_this_rank;  // some int sizes for omp loops
#endif
            int num_cols_of_jac;
            int num_rows_of_jac;

        };


        Jacobian_colorer() = default;

        template<typename Mesh>
        Jacobian_colorer(const Mesh &mesh, const Mesh_colorer &mc)
        {
            build_impl(mesh, mc);
        }

        template<typename Mesh>
        void build(const Mesh &mesh, const Mesh_colorer &mc)
        {
            _statewise_colors.clear();
            build_impl(mesh, mc);
        }


#ifdef _MPI
        const size_type& rank_state_offset() const
#else
        static const size_type& rank_state_offset()
#endif
        {
            return _my_rank_state_offset;
        }

        const std::vector<statewise_color>& statewise_colors() const
        {
            return _statewise_colors;
        }


    private:

#ifdef _MPI
        size_type _my_rank_state_offset;
#else
        static constexpr size_type _my_rank_state_offset = 0u;
#endif
        std::vector<statewise_color> _statewise_colors;


        template<typename Mesh>
        void build_impl(const Mesh &mesh, const Mesh_colorer &mc)
#ifdef _MPI
            noexcept (false)
#endif
        {
            // first of all, we need to know the global jacobian columns that correspond to each element.
            // We'll generate this info locally and AllGather it. Remember that the jacobian is seen as
            // a block matrix in which each entry is a Mesh::state_type.
            const auto local_num_elements = static_cast<size_type>(mesh.num_elements());

            list_type element_offsets_living_here(local_num_elements);
            list_type element_sizes_living_here(local_num_elements);
#ifdef _MPI
            list_type element_global_indices_living_here(local_num_elements);
#endif
            for (auto ecount = size_type{ 0 }; ecount < local_num_elements; ++ecount) {
                const auto &element = mesh.local_element_interface(ecount);

                element_offsets_living_here[ecount] = static_cast<size_type>(element.offset());
                element_sizes_living_here[ecount] = static_cast<size_type>(element.total_points());
#ifdef _MPI
                element_global_indices_living_here[ecount] = static_cast<size_type>(mesh.element_global_index(ecount));
#endif
            }


#ifndef _MPI
            const auto &all_element_offsets = element_offsets_living_here;
            const auto &all_element_sizes = element_sizes_living_here;

#else
            const auto global_num_elements = static_cast<size_type>(mc.num_elements());
            list_type all_element_offsets, all_element_sizes;
            std::tie(all_element_offsets, all_element_sizes, _my_rank_state_offset) = gather_all_element_infos(std::move(element_global_indices_living_here),
                                                                                                               std::move(element_offsets_living_here),
                                                                                                               std::move(element_sizes_living_here),
                                                                                                               global_num_elements,
                                                                                                               local_num_elements);

#endif

            // translate the colors from elements to states, using the previous info
            const auto num_elementwise_colors = mc.num_colors();
            for (auto ec = 0u; ec < num_elementwise_colors; ++ec) {
                const auto perturbators = mc.perturbators_in_color(ec);

                bool statehit{ false };
                size_type statecount{ 0u };
#ifdef _MPI
                list_type cols_of_jac_affecting_this_rank_global_numbering;
#endif
                list_type cols_of_jac_local_numbering;
                list_type rows_of_jac_global_numbering;
                list_type rows_of_jac_displs{ 0u };
                while(true) {
                    // traverse all perturbators in the element-wise color and get their "statecount" state
                    for (auto p = 0u; p < perturbators.size(); ++p) {
                        const auto perturbator_global_index = perturbators[p];

                        if (statecount < all_element_sizes[perturbator_global_index]) {
                            statehit = true;
                            const auto col = all_element_offsets[perturbator_global_index] + statecount;

#ifdef _MPI
                            bool livehit{ false };
                            if (mesh.element_local_index(perturbators[p]) != Mesh::invalid_element_index) {
                                livehit = true;
#endif
                                // the perturbator lives in this partition, its "statecount" state
                                // will get perturbed, and the perturbator is also its own perturbee...
                                cols_of_jac_local_numbering.emplace_back(col - _my_rank_state_offset);
                                append_perturbee_states(rows_of_jac_global_numbering,
                                                        all_element_offsets[perturbator_global_index],
                                                        all_element_sizes[perturbator_global_index],
                                                        _my_rank_state_offset);
#ifdef _MPI
                            }
#endif

                            const auto &perturbees = mc.perturbees_of_element(perturbator_global_index);

                            for (auto perturbee_global_index : perturbees) {
#ifdef _MPI
                                if (mesh.element_local_index(perturbee_global_index) != Mesh::invalid_element_index) {
                                    livehit = true;
#endif
                                    append_perturbee_states(rows_of_jac_global_numbering,
                                                            all_element_offsets[perturbee_global_index],
                                                            all_element_sizes[perturbee_global_index],
                                                            _my_rank_state_offset);
#ifdef _MPI
                                }
#endif

                            }

#ifdef _MPI
                            if (livehit) {
                                cols_of_jac_affecting_this_rank_global_numbering.emplace_back(col);
#endif

                                rows_of_jac_displs.emplace_back(static_cast<size_type>(rows_of_jac_global_numbering.size()));
#ifdef _MPI
                            }
#endif

                        }

                    }

                    if (!statehit) {
                       // we've finished with the states of this color
                       break;
                    }

                    // create a state-wise color
#ifdef _MPI
                    cols_of_jac_affecting_this_rank_global_numbering.shrink_to_fit();
#endif
                    cols_of_jac_local_numbering.shrink_to_fit();
                    rows_of_jac_global_numbering.shrink_to_fit();
                    rows_of_jac_displs.shrink_to_fit();
                    _statewise_colors.emplace_back(
#ifdef _MPI
                        std::move(cols_of_jac_affecting_this_rank_global_numbering),
#endif
                        std::move(cols_of_jac_local_numbering),
                        std::move(rows_of_jac_global_numbering),
                        std::move(rows_of_jac_displs));

                    rows_of_jac_displs.push_back(0u);
                    statehit = false;
                    ++statecount;

                }

            }
            _statewise_colors.shrink_to_fit();


#ifdef _MPI
            // algorithm check: all ranks MUST have the same number of statewise_colors
            std::size_t num_statewise_colors = _statewise_colors.size();
            std::vector<std::size_t> num_statewise_colors_in_each_rank(MPI_process::get().group_size());
            MPI_Allgather(&num_statewise_colors, &num_statewise_colors_in_each_rank, MPI_process::get().comm());

            if (std::adjacent_find(num_statewise_colors_in_each_rank.cbegin(),
                                   num_statewise_colors_in_each_rank.cend(),
                                   std::not_equal_to<>{}) != num_statewise_colors_in_each_rank.cend()) {
                std::runtime_error excp("naiveDG::Jacobian_colorer::build_impl: state-wise coloring algorithm failed. The number of "
                                        "state-wise colors in each rank is different");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

#endif

        }

        static void append_perturbee_states(list_type &rows_of_jac_global_numbering,
                                            size_type perturbee_offset, size_type perturbee_size, size_type rank_state_offset) noexcept(false)
        {
            // algorithm check
            if (perturbee_offset < rank_state_offset) {
                std::runtime_error excp("naiveDG::Jacobian_colorer::append_perturbee_states: algorithm failed.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            for (auto perturbee_statecount = size_type{ 0 }; perturbee_statecount < perturbee_size; ++perturbee_statecount) {
                rows_of_jac_global_numbering.emplace_back(perturbee_offset + perturbee_statecount);
            }

        }


#ifdef _MPI
        static std::tuple<list_type, list_type, size_type> gather_all_element_infos(list_type &&element_global_indices_living_here,
                                                                                    list_type &&element_offsets_living_here,
                                                                                    list_type &&element_sizes_living_here,
                                                                                    size_type global_num_elements,
                                                                                    size_type local_num_elements)
        {
            //
            // Returns [all_element_offsets, all_element_sizes, rank_state_offset] in a global sense, this is,
            // all_element_offsets[i] will have the block offset of the element with global index i, etc.
            //

            const auto &p = MPI_process::get();


            // get the number we have to add to the offsets to make them global (the "rank offset")
            const auto local_num_states = std::accumulate(element_sizes_living_here.cbegin(),
                element_sizes_living_here.cend(), size_type{ 0u });

            size_type rank_state_offset;
            MPI_Scan(&local_num_states, &rank_state_offset, MPI_SUM, p.comm());
            rank_state_offset -= local_num_states; // to get an exclusive scan

            std::transform(element_offsets_living_here.cbegin(), element_offsets_living_here.cend(), element_offsets_living_here.begin(),
                [rank_state_offset](const auto local_offset) { return local_offset + rank_state_offset; });


            // gather all the offsets and sizes
            list_type num_elements_per_rank(p.group_size());
            MPI_Allgather(&local_num_elements, &num_elements_per_rank, p.comm());

            list_type num_elements_displs(p.group_size());
            tr7::exclusive_scan(num_elements_per_rank.cbegin(), num_elements_per_rank.cend(), num_elements_displs.begin(), 0);

            list_type all_global_indices(global_num_elements);
            MPI_Allgatherv(&element_global_indices_living_here, &all_global_indices, num_elements_per_rank, num_elements_displs);

            list_type all_element_offsets(global_num_elements);
            MPI_Allgatherv(&element_offsets_living_here, &all_element_offsets, num_elements_per_rank, num_elements_displs);

            list_type all_element_sizes(global_num_elements);
            MPI_Allgatherv(&element_sizes_living_here, &all_element_sizes, num_elements_per_rank, num_elements_displs);

            // clear the local info, it's just noise from now on
            element_global_indices_living_here.clear(); element_global_indices_living_here.shrink_to_fit();
            element_offsets_living_here.clear(); element_offsets_living_here.shrink_to_fit();
            element_sizes_living_here.clear(); element_sizes_living_here.shrink_to_fit();

            // reorder the result so that at position [i] we have the values for the element with global index i
            reorder(all_global_indices.cbegin(), all_global_indices.cend(), all_element_offsets.begin());
            reorder_destructive(all_global_indices.begin(), all_global_indices.end(), all_element_sizes.begin());

            return std::make_tuple(all_element_offsets, all_element_sizes, rank_state_offset);

        }

#endif


    };


}


#endif