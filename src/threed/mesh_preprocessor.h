#ifndef _NAIVEDG_MESH_PREPROCESSOR_H_
#define _NAIVEDG_MESH_PREPROCESSOR_H_
#pragma once


#include <omp.h>


#include "console_logger.h"
#include "timer.h"
#include "threed/mesh_partitioner.h"
#include "threed/periodic_adjacency_generator.h"
#include "threed/mesh_colorer.h"


//
// Defines the Mesh_preprocessor class, that obtains relevant information
// to build a mesh from a mesh filename (or from the description of a cubic
// mesh) and the specification of its boundary conditions.
//


namespace naiveDG
{
    class Mesh_preprocessor
    {
        //
        // Obtains important info to build a mesh given a mesh filename
        // and the specification of its boundary conditions. Its jobs are:
        //
        //  * Mesh reading, to import info from a file or to generate a cubic
        //    mesh given the number of elements and the domain along the x, y,
        //    z axes.
        //
        //  * Mesh partitioning, attending to the number of MPI processes.
        //
        //  * Periodic adjacency generation, to relate elements that are at
        //    the mesh's periodic boundaries.
        //
        //  * Mesh (element-wise) coloring, to help generate the numerical
        //    jacobian (if necessary).
        //

    public:

        using size_type = std::size_t;
        using list_type = std::vector<size_type>;

        static constexpr bool log_preprocessing = true;


        Mesh_preprocessor() = default;


        // mesh from file ctor
        Mesh_preprocessor(const std::string &filename, scalar scale,
                          const bc_specification &bc_spec,
                          bool needs_coloring = false,
                          gradient_method chosen_gradient_method = gradient_method::IP,
                          bool GLobatto_mesh = false,
                          std::size_t max_derivative_order_in_fluxes = 1u)
        {
            preprocess_mesh(filename, scale,
                            bc_spec,
                            needs_coloring,
                            chosen_gradient_method,
                            GLobatto_mesh,
                            max_derivative_order_in_fluxes);
        }

        // cubic mesh ctor
        Mesh_preprocessor(std::size_t num_elements_along_x, std::size_t num_elements_along_y, std::size_t num_elements_along_z,
                          std::array<scalar, 2> xlimits, std::array<scalar, 2> ylimits, std::array<scalar, 2> zlimits,
                          scalar scale,
                          const bc_specification &bc_spec,
                          bool needs_coloring = false,
                          gradient_method chosen_gradient_method = gradient_method::IP,
                          bool GLobatto_mesh = false,
                          std::size_t max_derivative_order_in_fluxes = 1u)
        {
            preprocess_mesh(num_elements_along_x, num_elements_along_y, num_elements_along_z,
                            xlimits, ylimits, zlimits,
                            scale,
                            bc_spec,
                            needs_coloring,
                            chosen_gradient_method,
                            GLobatto_mesh,
                            max_derivative_order_in_fluxes);
        }


        // mesh from file: generate all the info, return elapsed cpu wall time in secs
        scalar preprocess_mesh(const std::string &filename, scalar scale,
                               const bc_specification &bc_spec,
                               bool needs_coloring = false,
                               gradient_method chosen_gradient_method = gradient_method::IP,
                               bool GLobatto_mesh = false,
                               std::size_t max_derivative_order_in_fluxes = 1)
        {
            if_constexpr (log_preprocessing) {
                Console_logger::get() << "naiveDG::Mesh_preprocessor: will preprocess the mesh in file \"" << filename << "\"." << std::endl;
            }

            return preprocess_mesh_impl(bc_spec,
                                        needs_coloring,
                                        chosen_gradient_method,
                                        GLobatto_mesh,
                                        max_derivative_order_in_fluxes,
                                        filename, scale);

        }

        // specified cubemesh: generate all the info, return elapsed cpu wall time in secs
        scalar preprocess_mesh(std::size_t num_elements_along_x, std::size_t num_elements_along_y, std::size_t num_elements_along_z,
                               std::array<scalar, 2> xlimits, std::array<scalar, 2> ylimits, std::array<scalar, 2> zlimits,
                               scalar scale,
                               const bc_specification &bc_spec,
                               bool needs_coloring = false,
                               gradient_method chosen_gradient_method = gradient_method::IP,
                               bool GLobatto_mesh = false,
                               std::size_t max_derivative_order_in_fluxes = 1)
        {
            if_constexpr (log_preprocessing) {
                Console_logger::get() << "naiveDG::Mesh_preprocessor: will preprocess a cubic mesh of size "
                                      << num_elements_along_x << " x " << num_elements_along_y << " x " << num_elements_along_z << ", in the domain "
                                      "[" << xlimits[0] << ", " << xlimits[1] << "] x [" << ylimits[0] << ", " << ylimits[1] << "] x [" << zlimits[0] << ", " << zlimits[1] << "]." << std::endl;
            }

            return preprocess_mesh_impl(bc_spec,
                                        needs_coloring,
                                        chosen_gradient_method,
                                        GLobatto_mesh,
                                        max_derivative_order_in_fluxes,
                                        num_elements_along_x, num_elements_along_y, num_elements_along_z,
                                        xlimits, ylimits, zlimits,
                                        scale);

        }


        // query the _mf
        constexpr const Meshfile& meshfile() const { return _mf; }

        // query the mesh partitioner
        constexpr const Mesh_partitioner& mesh_partitioner() const { return _mprt; }

        // query the periodic adjacency generator
        constexpr const Periodic_adjacency_generator& periodic_adjacency_generator() const { return _padj; }

        // query the mesh colorer
        constexpr const Mesh_colorer& mesh_colorer() const { return _mcl; }

        // query the local indices of the periodic elements
        constexpr const list_type& periodic_elements_local_indices() const { return _periodic_elements_local_indices; }

        // query the number of non-sender elements
        constexpr const size_type& local_num_nonsender_elements() const { return _local_num_nonsender_elements; }


#ifdef _MPI
        // query the number of sender elements
        constexpr const size_type& local_num_sender_elements() const { return _local_num_sender_elements; }

        // query the list of elements that live in the partition (their global indices)
        constexpr const list_type& local_element_list() const { return _local_element_list; }

        // query the positions that the elements must occupy in the element containers that the mesh will have
        constexpr const list_type& elements_container_positions() const { return _elements_container_positions; }

        // query if a given element is sender or non-sender
        constexpr const std::vector<bool>& is_nonsender() const { return _is_nonsender; }

#endif

        // query total number of elements in the partition
        size_type local_num_elements() const
        {
            return _local_num_nonsender_elements
#ifdef _MPI
                + _local_num_sender_elements
#endif
                ;
        }


    private:

        template<typename... MeshFileArgs>
        scalar preprocess_mesh_impl(const bc_specification &bc_spec,
                                    bool needs_coloring,
                                    gradient_method chosen_gradient_method,
                                    bool GLobatto_mesh,
                                    std::size_t max_derivative_order_in_fluxes,
                                    MeshFileArgs&&... meshfile_args);


        Meshfile _mf;
        Mesh_partitioner _mprt;
        Periodic_adjacency_generator _padj;
        Mesh_colorer _mcl;
        list_type _periodic_elements_local_indices;  // local indices (== indices in this partition) of the elements that are periodic
        size_type _local_num_nonsender_elements;     // number of elements in this partition that do not need to communicate with other partitions


#ifdef _MPI
        size_type _local_num_sender_elements;        // number of elements in this partition that send info through an MPI_border
        list_type _local_element_list;               // a list of the global indices (== indices in the entire mesh, without partitioning) of the elements that live in this partition
        list_type _elements_container_positions;     // at position "i", stores the position of the element (whose local index is "i") in the mesh's element container that stores it (either mesh.elements or mesh.sender_elements)
        std::vector<bool> _is_nonsender;             // at position "i", = true if the element with local index "i" is not a sender, = false otherwise

#endif
    };


    //
    // Mesh_preprocessor impl
    //

    template<typename... MeshFileArgs>
    scalar Mesh_preprocessor::preprocess_mesh_impl(const bc_specification &bc_spec,
                                                   bool needs_coloring,
                                                   gradient_method chosen_gradient_method,
                                                   bool GLobatto_mesh,
                                                   std::size_t max_derivative_order_in_fluxes,
                                                   MeshFileArgs&&... meshfile_args)
    {
        //
        // Part mesh, generate periodic adjacencies, and generate the list of periodic elements
        // that live in this partition. Get to know which elements in this partition are senders and
        // which are nonsenders. Color the mesh if necessary. Returns the elapsed cpu wall time in secs.
        //

        // start timing
        const auto wtbegin = Timer::start();


        // read meshfile
        _mf.read_mesh(std::forward<MeshFileArgs>(meshfile_args)...);

        if_constexpr (log_preprocessing) {
            Console_logger::get() << "naiveDG::Mesh_preprocessor: preprocessing a global mesh of "
                                  << _mf.num_elements() << " elements..." << std::endl;
        }


#ifndef _MPI
        // just generate the adjacencies
        if_constexpr (log_preprocessing) {
            Console_logger::get() << "naiveDG::Mesh_preprocessor: generating mesh adjacencies..." << std::endl;
        }
        _mprt.part_mesh(_mf, 1);


        // generate periodicity info
        if_constexpr (log_preprocessing) {
            Console_logger::get() << "naiveDG::Mesh_preprocessor: generating periodic adjacencies...";
        }
        _padj.generate(_mf, bc_spec);

        if_constexpr (log_preprocessing) {
            if (_padj.empty()) {
                Console_logger::get() << " there are no periodic adjacencies in this mesh." << std::endl;
            }
            else {
                Console_logger::get() << std::endl;
            }
        }


        // final calculations
        const auto local_num_elements = _mf.num_elements();

        if (!_padj.empty()) {
            for (auto ecount = 0u; ecount < local_num_elements; ++ecount) {
                if (_padj.has_periodic_neighbours(ecount)) {
                    _periodic_elements_local_indices.push_back(ecount);
                }
            }
        }
        _local_num_nonsender_elements = local_num_elements;


#else
        // the master process does the analysis
        // and broadcasts its results to everyone
        const auto &p = MPI_process::get();

        if (p.master()) {
            // part mesh and generate adjacencies
            if_constexpr (log_preprocessing) {
                Console_logger::get() << "naiveDG::Mesh_preprocessor: dividing mesh into " << p.group_size() 
                                      << " parts and generating its adjacencies..." << std::endl;
            }

            _mprt.part_mesh(_mf, p.group_size());


            // periodicity info
            if_constexpr (log_preprocessing) {
                Console_logger::get() << "naiveDG::Mesh_preprocessor: generating periodic adjacencies...";
            }

            _padj.generate(_mf, bc_spec);

            if_constexpr (log_preprocessing) {
                if (_padj.empty()) {
                    Console_logger::get() << " there are no periodic adjacencies in this mesh." << std::endl;
                }
                else {
                    Console_logger::get() << std::endl;
                }
            }

        }
        _mprt.broadcast(MPI_MASTER_RANK);
        _padj.broadcast(MPI_MASTER_RANK);


        // generate my local list of elements, and see which of them are at an MPI_border
        // (by seeing if their neighbours live in another partition). Given the way they'll be
        // filled, these containers will be sorted, so we can use binary_find on them.
        if_constexpr (log_preprocessing) {
            Console_logger::get() << "naiveDG::Mesh_preprocessor: calculating sender and nonsender elements..." << std::endl;
        }

        // number of elements governed by this mesh: count how many elements belong to my rank
        const auto local_num_elements = std::count(_mprt.elements_partition().cbegin(), _mprt.elements_partition().cend(), p.rank());
        _local_element_list.resize(local_num_elements);
        _is_nonsender.resize(local_num_elements);
        _elements_container_positions.resize(local_num_elements);

        std::size_t global_elements_count = 0u;
        std::size_t local_sender_elements_count = 0u;
        std::size_t local_nonsender_elements_count = 0u;
        for (auto ecount = 0u; ecount < local_num_elements; ++ecount) {

            while (_mprt.elements_partition()[global_elements_count] != p.rank()) {
                ++global_elements_count;
            }
            const auto &element_global_index_ = _local_element_list[ecount] = global_elements_count++;

            // determine if the element is at an MPI_border
            bool is_at_MPI_border = false;

            // check the direct neighbour list
            const auto list_of_neighbours = _mprt.list_of_neighbours(element_global_index_);
            for (auto ncount = 0u; ncount < list_of_neighbours.size(); ++ncount) {
                const auto &neighbour_global_index = list_of_neighbours[ncount];

                if (_mprt.elements_partition()[neighbour_global_index] != p.rank()) {
                    is_at_MPI_border = true;
                    break;
                }
            }

            // check the periodic neighbour list (if we're in a periodic situation)
            if (!_padj.empty()) {
                const auto list_of_periodic_neighbours = _padj.list_of_periodic_neighbours(element_global_index_);
                const auto num_periodic_neighbours = list_of_periodic_neighbours.size();

                if (num_periodic_neighbours > 0) {
                    _periodic_elements_local_indices.push_back(ecount);

                    for (auto pncount = 0u; pncount < num_periodic_neighbours; ++pncount) {
                        const auto &periodic_neighbour_global_index = list_of_periodic_neighbours[pncount];

                        if (_mprt.elements_partition()[periodic_neighbour_global_index] != p.rank()) {
                            is_at_MPI_border = true;
                            break;
                        }
                    }
                }

            }

            // increment the corresponding vectors of info, so that later we can know if an element
            // is sender (lays at a MPI_border) or nonsender, from the value of its local index
            if (is_at_MPI_border) {
                _is_nonsender[ecount] = false;
                _elements_container_positions[ecount] = local_sender_elements_count++;
            }
            else {
                _is_nonsender[ecount] = true;
                _elements_container_positions[ecount] = local_nonsender_elements_count++;
            }

        }


        _local_num_sender_elements = local_sender_elements_count;
        _local_num_nonsender_elements = local_nonsender_elements_count;


#endif

        // shrink to fit since we've been reallocating this container without control
        // and it won't need to grow any more
        _periodic_elements_local_indices.shrink_to_fit();


        // color the mesh if necessary (element-wise coloring, depends on the neighbourhood relationships between the mesh's elements)
        if (needs_coloring) {
            // define the jacobian stencil: IP and BR2 have a compact stencil, so the depth is equal to the highest order of the
            // derivatives that appear in the fluxes (so that for NS, RANS, etc. we take depth = 1, since the diffusion fluxes
            // have at most first derivatives). For BR1 (gradient_method::BR1), we need to increment the depth.
            std::size_t coloring_depth;
            switch (chosen_gradient_method) {
            case gradient_method::IP: coloring_depth = max_derivative_order_in_fluxes; break;
            case gradient_method::BR2: coloring_depth = max_derivative_order_in_fluxes; break;
            case gradient_method::BR1: coloring_depth = max_derivative_order_in_fluxes + 1u; break;
            }

            // for (BR1 + GLobatto nodes + fluxes that contain at most first spatial derivatives (gradients)),
            // we can apply the more compact BR1-GLobatto stencil (it is like a reduced depth 2 stencil,
            // see class Mesh_colorer for more info on this)
            const auto apply_BR1_GLobatto_stencil = chosen_gradient_method == gradient_method::BR1 &&
                                                    GLobatto_mesh &&
                                                    (max_derivative_order_in_fluxes == 1u);


            if_constexpr (log_preprocessing) {
                Console_logger::get() << "naiveDG::Mesh_preprocessor: coloring mesh, with depth = " << coloring_depth;
                if (apply_BR1_GLobatto_stencil) {
                    Console_logger::get() << " and applying the BR1-Gauss-Lobatto stencil";
                }
                Console_logger::get() << "..." << std::endl;
            }


#ifdef _MPI
            if (p.master()) {
#endif
                _mcl.color_mesh(_mprt, _padj, coloring_depth, apply_BR1_GLobatto_stencil);
#ifdef _MPI
            }
            _mcl.broadcast(MPI_MASTER_RANK);
#endif

        }


        // stop timing & logout
        const auto cpu_wtime = Timer::stop(wtbegin);
        if_constexpr (log_preprocessing) {
            Console_logger::get() << "naiveDG::Mesh_preprocessor: done in " << cpu_wtime << " seconds." << std::endl;
        }


        return cpu_wtime;

    }


}


#endif
