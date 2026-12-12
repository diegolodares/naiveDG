#ifndef _NAIVEDG_MESH_COLORER_H_
#define _NAIVEDG_MESH_COLORER_H_


#include <deque>

#include "console_logger.h"
#include "threed/mesh_partitioner.h"
#include "threed/periodic_adjacency_generator.h"


//
// Defines the Mesh_colorer class, that calculates the
// global element-wise colors of a mesh, for a specified
// coloring depth (that defines the stencil).
//


namespace naiveDG
{
    class Mesh_colorer
    {
        //
        // Generates element-wise colors (used to calculate a mesh's numerical Jacobian)
        // and saves the results. Sees the mesh from a global perspective, not caring
        // about how it is partitioned (MPI).
        //
        // A color is defined by its "perturbators" (columns, elements whose states we
        // perturbate to calculate the Jacobian by finite differences) and its
        // "perturbees" (rows, elements that feel the influence of the perturbed states).
        // Strictly speaking, a color is a combination of structurally orthogonal columns
        // of the Jacobian, representing all the simultaneous state perturbations we can apply
        // to calculate the finite differences that correspond to the columns in the color.
        // "Structurally orthogonal colums" means that they do not share non-zero entries, so we
        // can squeeze them horizontally to form a "pseudocolumn".
        //
        // NOTE: Mesh_colorer works with elements, which will need to be translated afterwards into
        //       Jacobian rows and colums (applying how many states an element has, how are they
        //       being distributed into different processes, etc).
        //
        // NOTE: we have an input "apply_BR1_GLobatto_stencil", which increments the jacobian's
        //       compactness, yielding much better performance. It is only applicable with:
        //
        //          * BR1 diffusion scheme (gradient_method::BR1, which for standard DG would
        //            need coloring depth = 2).
        //          * GLobatto nodes (node_mode::GLobatto).
        //          * An equation system with fluxes that contain at most first spatial derivatives
        //            (gradients), e.g., this happens in NS, RANS-SA, etc.
        //
        //      With these conditions, instead of having a stencil of depth = 2, we only have to count
        //      the second-level neighbours that are neighbours of at least 2 first-level neighbours.
        //

    public:

        using size_type = std::size_t;
        using list_type = std::vector<size_type>;


        Mesh_colorer() = default;

        Mesh_colorer(const Mesh_partitioner &mp, const Periodic_adjacency_generator &padj,
                     std::size_t depth, bool apply_BR1_GLobatto_stencil = false)
        {
            color_mesh(mp, padj, depth, apply_BR1_GLobatto_stencil);
        }


        // color a mesh (element-wise) for a given depth (stencil), and save the results
        void color_mesh(const Mesh_partitioner &mp, const Periodic_adjacency_generator &padj,
                        std::size_t depth, bool apply_BR1_GLobatto_stencil = false) noexcept(false);


        // query total number of elements in the mesh (globally)
        const size_type& num_elements() const { return _num_elements; }

        // query total number of colors (globally)
        size_type num_colors() const { return _color_displs.size() - 1; }

        // query global indices of the perturbator elements in a color
        view<const list_type> perturbators_in_color(size_type color) const;

        // query the list of global indices of the elements that are perturbed by a given one
        const list_type& perturbees_of_element(size_type global_element_index) const;

        // brodacasts through MPI the data contained in the object
        // that exists in the "root" rank, populating the objects
        // in the rest of ranks
        void broadcast(int root);


    private:

        size_type _num_elements;            // number of elements in the entire (global) mesh
        list_type _perturbators;            // list of all of the perturbator elements, ordered by the color they belong to

        list_type _color_displs;            // at position "i", contains the position in the _perturbators list from which
                                            // the list of perturbators that belong to color "i" starts

        std::vector<list_type> _perturbees; // at position "i", contains the list of global indices of the elements that are
                                            // affected by the element with global index "i"


        static const list_type& nulllist();
        static view<const list_type> nullview();

        static bool is_valid_perturbator(size_type element_index,
                                         const std::vector<bool> &already_perturbee,
                                         const Mesh_partitioner &mp,
                                         const Periodic_adjacency_generator &padj,
                                         std::size_t depth, bool apply_BR1_GLobatto_stencil);

        static bool neighbours_are_already_perturbees(size_type element_index,
                                                      const std::vector<bool> &already_perturbee,
                                                      const Mesh_partitioner &mp,
                                                      const Periodic_adjacency_generator &padj,
                                                      std::size_t depth, bool apply_BR1_GLobatto_stencil);

        template<typename NeighbourListType>
        static bool check_neighbour_list_for_already_perturbees(size_type root, size_type prev, size_type element_index,
                                                                const NeighbourListType &list_of_neighbours,
                                                                const std::vector<bool> &already_perturbee,
                                                                const Mesh_partitioner &mp,
                                                                const Periodic_adjacency_generator &padj,
                                                                std::size_t depth);

        static void add_perturbator(size_type &perturbator,
                                    list_type &perturbees,
                                    std::vector<bool> &already_perturbee,
                                    size_type element_index,
                                    const Mesh_partitioner &mp,
                                    const Periodic_adjacency_generator &padj,
                                    std::size_t depth,
                                    bool apply_BR1_GLobatto_stencil);

        template<typename NeighbourListType>
        static void traverse_neighbour_list_and_append_perturbees(std::vector<size_type> &already_visited,
                                                                  std::vector<bool> &already_perturbee,
                                                                  size_type root, size_type prev, size_type element_index,
                                                                  const NeighbourListType &list_of_neighbours,
                                                                  const Mesh_partitioner &mp,
                                                                  const Periodic_adjacency_generator &padj,
                                                                  std::size_t depth);


        //
        // BR1-GLobatto stencil helpers
        //

        static void prune_second_level_perturbees_for_BR1_GLobatto_stencil(list_type &perturbees, std::vector<bool> &already_perturbee,
                                                                           size_type perturbator,
                                                                           const Mesh_partitioner &mp,
                                                                           const Periodic_adjacency_generator &padj);

        static std::set<size_type> set_of_first_level_neighbours(size_type element_index,
                                                                 const Mesh_partitioner &mp,
                                                                 const Periodic_adjacency_generator &padj);


    };


    //
    // Mesh_colorer impl
    //

    inline void Mesh_colorer::color_mesh(const Mesh_partitioner &mp, const Periodic_adjacency_generator &padj,
                                         std::size_t depth, bool apply_BR1_GLobatto_stencil) noexcept(false)
    {
        //
        // Element-wise coloring of a mesh, from the info held by the input mesh partitioner
        // and periodic adjacency generator, for a given depth.
        //

        unused constexpr bool log_coloring = false;


        // check that the BR1-GLobatto stencil is truly applicable
        if (apply_BR1_GLobatto_stencil && depth != 2u) {
            std::runtime_error excp("naiveDG::Mesh_colorer::color_mesh: for the BR1-Gauss-Lobatto stencil to be applicable, "
                                    "the coloring depth MUST be equal to 2, by definition.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


        _num_elements = mp.num_elements();

        if_constexpr (log_coloring) {
            Console_logger::get() << "naiveGD::Mesh_colorer: coloring a global mesh of " << _num_elements << " elements, with depth = " << depth;
            if (apply_BR1_GLobatto_stencil) {
                Console_logger::get() << " and applying the BR1-Gauss-Lobatto stencil";
            }
            Console_logger::get() << "..." << std::endl;
        }


        // algorithm control variables
        std::vector<bool> already_colored(_num_elements, false);
        std::vector<bool> already_perturbee(_num_elements, false);

        // algorithm results
        _color_displs = list_type{ 0 };
        _perturbees.resize(_num_elements);
        _perturbators.resize(_num_elements);

        size_type perturbator_count = 0u;
        size_type color_count = 0u;
        for (auto ecount = 0u; ecount < _num_elements; ++ecount) {
            if (already_colored[ecount]) {
                continue;
            }

            const auto perturbator_count_before = perturbator_count;
            std::fill(already_perturbee.begin(), already_perturbee.end(), false);

            // the first element HAS to be a valid perturbator, by definition
            add_perturbator(_perturbators[perturbator_count],
                            _perturbees[ecount],
                            already_perturbee,
                            ecount,
                            mp, padj, depth, apply_BR1_GLobatto_stencil);
            already_colored[ecount] = true;
            ++perturbator_count;

            if_constexpr (log_coloring) {
                Console_logger::get() << "    Added perturbator " << ecount << " to color "
                                      << color_count << ", with " << _perturbees[ecount].size() << " perturbees." << std::endl;
            }

            // complete the color by looking forward
            for (auto ecount_fwd = ecount + 1; ecount_fwd < _num_elements; ++ecount_fwd) {
                if (already_colored[ecount_fwd]) {
                    continue;
                }

                if_constexpr (log_coloring) {
                    Console_logger::get() << "        Checking (fwd) element " << ecount_fwd << "..." << std::endl;
                }

                if (is_valid_perturbator(ecount_fwd, already_perturbee, mp, padj, depth, apply_BR1_GLobatto_stencil)) {
                    add_perturbator(_perturbators[perturbator_count],
                                    _perturbees[ecount_fwd],
                                    already_perturbee,
                                    ecount_fwd,
                                    mp, padj, depth, apply_BR1_GLobatto_stencil);
                    already_colored[ecount_fwd] = true;
                    ++perturbator_count;

                    if_constexpr (log_coloring) {
                        Console_logger::get() << "        Added (fwd) perturbator " << ecount_fwd << " to color "
                                              << color_count << ", with " << _perturbees[ecount_fwd].size() << " perturbees." << std::endl;
                    }

                }

            }

            const auto num_new_perturbators = perturbator_count - perturbator_count_before;
            _color_displs.push_back(_color_displs.back() + num_new_perturbators);
            ++color_count;

        }

        _color_displs.shrink_to_fit();


        // write a final summary
        if_constexpr (log_coloring) {
            Console_logger::get() << "naiveGD::Mesh_colorer: final summary:" << std::endl;
            Console_logger::get() << "    * Number of colors: " << num_colors() << std::endl;
            for (auto c = 0u; c < num_colors(); ++c) {
                Console_logger::get() << "    * Color " << c << ":" << std::endl;
                Console_logger::get() << "        - perturbators:";

                const auto perturbators = perturbators_in_color(c);

                for (auto p = 0u; p < perturbators.size(); ++p) {
                    Console_logger::get() << " " << perturbators[p];
                }
                Console_logger::get() << std::endl;

                for (auto p = 0u; p < perturbators.size(); ++p) {
                    Console_logger::get() << "            > perturbees of perturbator " << perturbators[p] << " (" << _perturbees[perturbators[p]].size() << " in total):";
                    for (auto pp : _perturbees[perturbators[p]] ) {
                        Console_logger::get() << " " << pp;
                    }
                    Console_logger::get() << std::endl;
                }
            }
        }


    }


    inline auto Mesh_colorer::perturbators_in_color(size_type color) const -> view<const list_type>
    {
        if (color < num_colors()) {
            return make_const_view(_perturbators, range(_color_displs[color], _color_displs[color + 1] - 1));
        }
        return nullview();

    }

    inline auto Mesh_colorer::perturbees_of_element(size_type global_element_index) const -> const list_type&
    {
        if (global_element_index < _num_elements) {
            return _perturbees[global_element_index];
        }
        return nulllist();

    }

    inline void Mesh_colorer::broadcast(int root)
    {
        //
        // Brodacasts through MPI the data contained in the object
        // that exists in the "root" rank, populating the objects
        // in the rest of ranks.
        //

#ifndef _MPI
        (void)root;

#else
        const auto &p = MPI_process::get();

        size_type color_displs_size;
        size_type perturbators_size;
        size_type perturbees_size;

        // the root rank should possess a perfectly filled object,
        // so we can get its sizes
        if (p.rank() == root) {
            color_displs_size = _color_displs.size();
            perturbators_size = _perturbators.size();
            perturbees_size = _perturbees.size();
        }

        // the other ranks have empty objects:
        // here they get the sizes to allocate their data
        MPI_Bcast(&color_displs_size, root, p.comm());
        MPI_Bcast(&perturbators_size, root, p.comm());
        MPI_Bcast(&perturbees_size, root, p.comm());
        if (p.rank() != root) {
            _color_displs.resize(color_displs_size);
            _perturbators.resize(perturbators_size);
            _perturbees.resize(perturbees_size);
        }

        // here everyone starts getting the partition info from the
        // root rank
        MPI_Bcast(&_num_elements, root, p.comm());
        MPI_Bcast(&_color_displs, root, p.comm());
        MPI_Bcast(&_perturbators, root, p.comm());

        // _perturbees is in reality a list of pointers, so we need to
        // share each one's contents
        for (auto &&pert : _perturbees) {
            size_type pertsize;

            if (p.rank() == root) {
                pertsize = pert.size();
            }

            MPI_Bcast(&pertsize, root, p.comm());

            if (p.rank() != root) {
                pert.resize(pertsize);
            }

            MPI_Bcast(&pert, root, p.comm());

        }

#endif

    }

    inline auto Mesh_colorer::nulllist() -> const list_type&
    {
        static const list_type nl{};
        return nl;

    }

    inline auto Mesh_colorer::nullview() -> view<const list_type>
    {
        return make_const_view(nulllist(), range(0, 0, 0));
    }


    inline bool Mesh_colorer::is_valid_perturbator(size_type element_index,
                                                   const std::vector<bool> &already_perturbee,
                                                   const Mesh_partitioner &mp,
                                                   const Periodic_adjacency_generator &padj,
                                                   std::size_t depth, bool apply_BR1_GLobatto_stencil)
    {
        // an element is a valid perturbator to add to the current color if they and their neighbours
        // are not perturbed by the elements that are already in the color
        return !already_perturbee[element_index] &&
               !neighbours_are_already_perturbees(element_index, already_perturbee, mp, padj, depth, apply_BR1_GLobatto_stencil);

    }

    inline bool Mesh_colorer::neighbours_are_already_perturbees(size_type element_index,
                                                                const std::vector<bool> &already_perturbee,
                                                                const Mesh_partitioner &mp,
                                                                const Periodic_adjacency_generator &padj,
                                                                std::size_t depth, bool apply_BR1_GLobatto_stencil)
    {
        if (!apply_BR1_GLobatto_stencil) {
            // the original pure code, valid for any depth, without BR1-GLobatto stencil or anything
            return check_neighbour_list_for_already_perturbees(element_index, element_index, element_index,
                                                               mp.list_of_neighbours(element_index), already_perturbee,
                                                               mp, padj, depth) ||
                   check_neighbour_list_for_already_perturbees(element_index, element_index, element_index,
                                                               padj.list_of_periodic_neighbours(element_index), already_perturbee,
                                                               mp, padj, depth);

        }
        else {
            // applying the the BR1-GLobatto stencil would be very difficult with the original, depth-generic code...
            // But, since when applying this we can be confident that depth == 2, we'll generate
            // a list with the neighbours of the element's neighbours, and distinguish which are the
            // ones we have to check.

            // depth == 1 list, check for perturbees here for a fast return...
            const auto &root = element_index;
            const auto first_level_neighbours = set_of_first_level_neighbours(root, mp, padj);
            for (auto n : first_level_neighbours) {
                if (already_perturbee[n]) {
                    return true;
                }
            }

            // there was no luck with the first-level neighbours, so we will create a list of the
            // "first-level-neighbours-of-the-first-level-neighbours" (excluding the root and its
            // own first level neighbours). It will contain the second-level neighbours are interested
            // in. We only have to consider the ones that appear AT LEAST TWO TIMES: those are the
            // true second-level-perturbees, according to the BR1-GLobatto stencil. The ones that appear
            // only once will not be perturbed by a change in the root's state.
            std::set<size_type> second_level_neighbours;
            for (auto n : first_level_neighbours) {
                const auto n_of_n = set_of_first_level_neighbours(n, mp, padj); // neighbours of the root's neighbours

                for (auto n2 : n_of_n) {
                    // cycle if it is the root or one of its first-level neighbours
                    if ((n2 == root) || (first_level_neighbours.find(n2) != first_level_neighbours.cend())) {
                        continue;
                    }

                    // try to insert it in the set
                    const auto inserted = second_level_neighbours.insert(n2);
                    if (!inserted.second) {
                        // cannot insert it since it was already there! This means
                        // that it is a true second-level-perturbee, and we need
                        // to check if it is already perturbed by someone else in
                        // the color other than root.
                        if (already_perturbee[n2]) {
                            return true;
                        }
                    }

                }

            }

            return false;


        }

    }

    template<typename NeighbourListType>
    inline bool Mesh_colorer::check_neighbour_list_for_already_perturbees(size_type root, size_type prev, size_type element_index,
                                                                          const NeighbourListType &list_of_neighbours,
                                                                          const std::vector<bool> &already_perturbee,
                                                                          const Mesh_partitioner &mp,
                                                                          const Periodic_adjacency_generator &padj,
                                                                          std::size_t depth)
    {
        for (auto ncount = 0u; ncount < list_of_neighbours.size(); ++ncount) {
            const auto neighbour_index = static_cast<size_type>(list_of_neighbours[ncount]);
            if ((neighbour_index != prev) && (neighbour_index != root)) {
                if (already_perturbee[neighbour_index]) {
                    return true;
                }
                if (depth > 1) {
                    if (check_neighbour_list_for_already_perturbees(root, element_index, neighbour_index,
                                                                    mp.list_of_neighbours(neighbour_index), already_perturbee,
                                                                    mp, padj, depth - 1) ||
                        check_neighbour_list_for_already_perturbees(root, element_index, neighbour_index,
                                                                    padj.list_of_periodic_neighbours(neighbour_index),
                                                                    already_perturbee, mp, padj, depth - 1)) {
                        return true;
                    }
                }
            }
        }

        return false;

    }

    inline void Mesh_colorer::add_perturbator(size_type &perturbator,
                                              list_type &perturbees,
                                              std::vector<bool> &already_perturbee,
                                              size_type element_index,
                                              const Mesh_partitioner &mp,
                                              const Periodic_adjacency_generator &padj,
                                              std::size_t depth, bool apply_BR1_GLobatto_stencil)
    {
        // we have found a new perturbator for the color. Since elements affect themselves, it also is a perturbee.
        already_perturbee[element_index] = true;
        perturbator = element_index;

        // create a list with all of its perturbees (not counting itself, we already know that perturbators are their own
        // perturbees).
        traverse_neighbour_list_and_append_perturbees(perturbees, already_perturbee,
                                                      element_index, element_index, element_index,
                                                      mp.list_of_neighbours(element_index),
                                                      mp, padj, depth);
        traverse_neighbour_list_and_append_perturbees(perturbees, already_perturbee,
                                                      element_index, element_index, element_index,
                                                      padj.list_of_periodic_neighbours(element_index),
                                                      mp, padj, depth);

        if (apply_BR1_GLobatto_stencil) {
            prune_second_level_perturbees_for_BR1_GLobatto_stencil(perturbees, already_perturbee, perturbator, mp, padj);
        }

        perturbees.shrink_to_fit();

    }

    template<typename NeighbourListType>
    inline void Mesh_colorer::traverse_neighbour_list_and_append_perturbees(std::vector<size_type> &already_visited,
                                                                            std::vector<bool> &already_perturbee,
                                                                            size_type root, size_type prev, size_type element_index,
                                                                            const NeighbourListType &list_of_neighbours,
                                                                            const Mesh_partitioner &mp,
                                                                            const Periodic_adjacency_generator &padj,
                                                                            std::size_t depth)
    {
        for (auto ncount = 0u; ncount < list_of_neighbours.size(); ++ncount) {
            const auto neighbour_index =  static_cast<size_type>(list_of_neighbours[ncount]);
            if ((neighbour_index != prev) && (neighbour_index != root)) {
                if (std::find(already_visited.cbegin(), already_visited.cend(), neighbour_index) == already_visited.cend()) {
                    already_visited.push_back(neighbour_index);
                    already_perturbee[neighbour_index] = true;
                }
                if (depth > 1) {
                    traverse_neighbour_list_and_append_perturbees(already_visited, already_perturbee,
                                                                  root, element_index, neighbour_index,
                                                                  mp.list_of_neighbours(neighbour_index),
                                                                  mp, padj, depth - 1);
                    traverse_neighbour_list_and_append_perturbees(already_visited, already_perturbee,
                                                                  root, element_index, neighbour_index,
                                                                  padj.list_of_periodic_neighbours(neighbour_index),
                                                                  mp, padj, depth - 1);
                }
            }
        }

    }


    inline void Mesh_colorer::prune_second_level_perturbees_for_BR1_GLobatto_stencil(list_type &perturbees, std::vector<bool> &already_perturbee,
                                                                                     size_type perturbator,
                                                                                     const Mesh_partitioner &mp,
                                                                                     const Periodic_adjacency_generator &padj)
    {
        //
        // If (BR1 diffusion scheme (depth = 2) + GLobatto nodes + fluxes_contain_at_most_first_spatial_derivatives) we can eliminate
        // from the perturbee list all second-level-neighbours that weren't neighbours of at least two first-level-neighbours...
        //

        const auto perturbator_first_level_neighbours = set_of_first_level_neighbours(perturbator, mp, padj);

        // go through the second-level perturbees and check that they are direct neighbours of at least two of the
        // perturbator_first_level_neighbours, eliminate them if they aren't
        for (auto perturbee = perturbees.cbegin(); perturbee != perturbees.cend(); ) {
            const auto perturbee_index = *perturbee;

            // is it a first-level neighbour of the perturbator? cycle
            if (perturbator_first_level_neighbours.find(perturbee_index) != perturbator_first_level_neighbours.cend()) {
                ++perturbee;
                continue;
            }

            // looking at the perturbee's neighbours, we need to count at least two of the
            // perturbator's first-level neighbours, for it to survive. Intersect the lists of neighbours
            // to see how many they have in common:
            const auto perturbee_first_level_neighbours = set_of_first_level_neighbours(perturbee_index, mp, padj);
            std::deque<size_type> intersection;
            std::set_intersection(perturbee_first_level_neighbours.cbegin(), perturbee_first_level_neighbours.cend(),
                                  perturbator_first_level_neighbours.cbegin(), perturbator_first_level_neighbours.cend(),
                                  std::back_inserter(intersection));

            if (intersection.size() < 2) {
                // prune it, it's not a true perturbee according to the BR1-GLobatto stencil
                already_perturbee[perturbee_index] = false;
                perturbee = perturbees.erase(perturbee);
            }
            else {
                ++perturbee;
            }


        }


    }

    inline auto Mesh_colorer::set_of_first_level_neighbours(size_type element_index,
                                                            const Mesh_partitioner &mp,
                                                            const Periodic_adjacency_generator &padj) -> std::set<size_type>
    {
        //
        // Returns an std::set with all the first-level neighbours of an element.
        // Only used when applying the BR1-GLobatto stencil.
        //

        const auto &neighbours = mp.list_of_neighbours(element_index);
        const auto *const neighbours_cbegin = &neighbours[0];
        const auto *const neighbours_cend = neighbours_cbegin + neighbours.size();

        const auto &periodic_neighbours = padj.list_of_periodic_neighbours(element_index);
        const auto *const periodic_neighbours_cbegin = &periodic_neighbours[0];
        const auto *const periodic_neighbours_cend = periodic_neighbours_cbegin + periodic_neighbours.size();

        auto all_neighbours = std::set<size_type>(neighbours_cbegin, neighbours_cend);
        all_neighbours.insert(periodic_neighbours_cbegin, periodic_neighbours_cend);

        return all_neighbours;

    }


}


#endif
