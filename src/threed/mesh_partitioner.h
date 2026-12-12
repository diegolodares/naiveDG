#ifndef _NAIVEDG_MESH_PARTITIONER_H_
#define _NAIVEDG_MESH_PARTITIONER_H_
#pragma once


#include "threed/meshfile.h"
#include "threed/metis_extended.h"


//
// Defines the Mesh_partitioner class, which uses METIS to perform the
// partition of an input mesh description (specified via a Meshfile
// object), into the desired number of parts.
//


namespace naiveDG
{
    class Mesh_partitioner
    {
        //
        // Performs the partition of a mesh description and saves the results.
        //

    public:

        using size_type = METIS::idx_t;
        using list_type = std::vector<size_type>;


        Mesh_partitioner() = default;

        Mesh_partitioner(const Meshfile &meshfile, std::size_t desired_num_parts)
        {
            part_mesh(meshfile, desired_num_parts);
        }


        // part a mesh and save the results
        void part_mesh(const Meshfile &meshfile, std::size_t desired_num_parts) noexcept(false);


        // query total number of elements (globally)
        std::size_t num_elements() const { return _elements_partition.size(); }

        // query elements partition
        constexpr const list_type& elements_partition() const { return _elements_partition; }

        // query nodes partition
        constexpr const list_type& nodes_partition() const { return _nodes_partition; }

        // returns the list of neighbours of the queried element (only the non-periodic ones!)
        view<const list_type> list_of_neighbours(std::size_t element_index) const;

        // brodacasts through MPI the data contained in the object
        // that exists in the "root" rank, populating the objects
        // in the rest of ranks
        void broadcast(int root);


    private:

        list_type _elements_partition; // at position "i", contains the partition (the MPI rank) to which the i-th element belongs
        list_type _nodes_partition;    // at position "i", contains the partition (the MPI rank) to which the i-th node belongs

        list_type _elements_xadj;     // at position "i" contains the offset of the list of neighbours of the i-th element,
                                      // contained in _elements_adjncy. Its size is = num_elements + 1 (see METIS manual)

        list_type _elements_adjncy;   // from position "_elements_xadj[i]" onwards, contains the list of neighbours of the i-th element,
                                      // that lasts until position "_elements_xadj[i + 1] - 1". Its size is = 2 * num_graph_edges (see METIS manual)

    };


    //
    // Mesh_partitioner impl
    //

    inline void Mesh_partitioner::part_mesh(const Meshfile &meshfile, std::size_t desired_num_parts) noexcept(false)
    {
        //
        // Performs mesh partitioning calling METIS_PartMeshDual_extended, our home-made
        // extension of METIS_PartMeshDual that also returns the mesh adjacency matrix.
        //

        using namespace METIS;


        // preliminary variables
        static constexpr auto nodes_per_element = std::tuple_size<typename Meshfile::element_info::corner_list_type>::value;
        idx_t ncommon_{ 0 };
        idx_t max_neighbours{ 0 };

        if_constexpr (nodes_per_element == 8u) {
            ncommon_ = 4;
            max_neighbours = 6;
         }
         else {
            std::runtime_error excp("naiveDG::Mesh_partitioner::part_mesh: naiveDG only supports conforming meshes made out "
                                    "of hexahedral elements, so there always should be 8 nodes per element.");
            std::cerr << excp.what() << std::endl;
            throw excp;
         }


        //
        // METIS inputs
        //

        idx_t nparts = desired_num_parts;  // desired number of parts

        idx_t ncommon = ncommon_;   // number of common nodes that two elements must have in order
                                    // to put an edge between them in the dual graph. Use = 3 for
                                    // tetrahedral meshes, = 4 for hexahedral meshes

        // input mesh characterization
        idx_t ne = meshfile.num_elements(); // number of mesh elements
        idx_t nn = meshfile.num_nodes();    // number of mesh nodes

        std::vector<idx_t> eind(nodes_per_element * ne); // elements' lists of corners
        std::vector<idx_t> eptr(ne + 1);                 // offsets of each list in the eind vector
        for (auto ecount = 0u; ecount < ne; ++ecount) {

            const auto &element_info = meshfile.element_infos()[ecount];

            const auto eoffset = ecount * nodes_per_element;

            // corner list of each element
            for (auto corner = 0u; corner < nodes_per_element; ++corner) {
                eind[eoffset + corner] = element_info.corner_list[corner];
            }

            // offset in the eind vector of each element's corner list
            eptr[ecount] = eoffset;

        }
        eptr[ne] = ne * nodes_per_element; // eptr is defined in the METIS documentation as having size = ne + 1, so...

        // input options
        std::array<idx_t, METIS_NOPTIONS> options;
        METIS_SetDefaultOptions(&options[0]);
        options[METIS_OPTION_NUMBERING] = 0;               // when all the numbering is zero-based (use = 1 for Fortran)
        options[METIS_OPTION_PTYPE] = METIS_PTYPE_KWAY;    // can be METIS_PTYPE_KWAY or METIS_PTYPE_RB (KWAY is the default value for METIS's mesh parting routines)
        options[METIS_OPTION_OBJTYPE] = METIS_OBJTYPE_CUT; // can be METIS_OBJTYPE_CUT or METIS_OBJTYPE_VOL (CUT is lighweight and should be the default one,
                                                           // VOL is more like a brute-force algorithm)

        // input weights
        idx_t *vwgt = nullptr; // an array of size ne specifying the weights of the elements.
                               // A NULL value can be passed to indicate that all elements have an equal weight.

        idx_t *vsize = nullptr; // an array of size ne specifying the size of the elements that is used for computing
                                // the total communication volume. A NULL value can be passed when the objective is cut or
                                // when all elements have an equal size.

        real_t *tpwgts = nullptr; // an array of size nparts that specifies the desired weight for each partition. The target partition
                                  // weight for the ith partition is specified at tpwgts[i] (the numbering for the partitions starts from
                                  // 0). The sum of the tpwgts[] entries must be 1.0. --> It is like "the percentage of elements I want in
                                  // each partition"


        //
        // METIS outputs
        //

        auto &epart = _elements_partition; // resulting elements partition
        epart.resize(ne, size_type{ 0 });

        auto &npart = _nodes_partition; // resulting nodes partition
        npart.resize(nn, size_type{ 0 });

        idx_t objval = 0; // the final value of the cost function after running the partition algorithm

        // these two get allocated inside METIS
        idx_t *adjncy = nullptr;  // adjacency matrix: list of neighbours per element
        idx_t *xadj = nullptr;    // offsets of each list in the adjncy array


        //
        // Call METIS with the dual-graph-based algorithm (we use this one since we are also interested in
        // obtaining the element adjacency matrix).
        //

        const auto get_dual_graph = [&]() -> int
                                    {
                                       idx_t numflag = 0;
                                       try {
                                           return METIS_MeshToDual(&ne, &nn, &eptr[0], &eind[0], &ncommon, &numflag, &xadj, &adjncy);
                                       }
                                       catch (...) {
                                           std::runtime_error excp("naiveDG::Mesh_partitioner::part_mesh: function METIS_MeshToDual threw an exception.");
                                           std::cerr << excp.what() << std::endl;
                                           throw excp;
                                       }

                                    };


        int success;
        if (nparts > 1) {
#ifdef _MY_METIS_EXTENSIONS_
            try {
                success = METIS_PartMeshDual_extended(&ne, &nn, &eptr[0], &eind[0], &vwgt[0], &vsize[0],
                                                      &ncommon,
                                                      &nparts, &tpwgts[0], &options[0], &objval,
                                                      &epart[0], &npart[0],
                                                      &xadj, &adjncy);
            }
            catch (...) {
                std::runtime_error excp("naiveDG::Mesh_partitioner::part_mesh: function METIS_PartMeshDual_extended threw an exception.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

#else
            try {
                success = METIS_PartMeshDual(&ne, &nn, &eptr[0], &eind[0], &vwgt[0], &vsize[0],
                                             &ncommon,
                                             &nparts, &tpwgts[0], &options[0], &objval,
                                             &epart[0], &npart[0]);
            }
            catch (...) {
                std::runtime_error excp("naiveDG::Mesh_partitioner::part_mesh: function METIS_PartMeshDual threw an exception.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            if (success == METIS_OK) {
                success = get_dual_graph();
            }

#endif

        }
        else {
            // METIS raises an exception if nparts = 1
            success = get_dual_graph();

        }

        if (success != METIS_OK) {
            std::runtime_error excp("naiveDG::Mesh_partitioner::part_mesh: the call to METIS did not return METIS_OK.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


        // sanity check, see if all partitions have at least one element
        for (idx_t p = 0; p < nparts; ++p) {
            if (std::find(epart.cbegin(), epart.cend(), p) == epart.cend()) {
                std::runtime_error excp("naiveDG::Mesh_partitioner::part_mesh: there is at least one partition with no elements.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }

        // sanity check, see if the mesh is conforming
        bool sanity_check{ false };
        for (idx_t count = 0; count < ne; ++count) {
            const auto num_neighbours = xadj[count + 1] - xadj[count];

            if (num_neighbours > max_neighbours) {
                sanity_check = true;
                struct cerr_msg { cerr_msg(const std::string &msg) { std::cerr << msg << '\n'; } };
                unused static const auto msg = cerr_msg("naiveDG::Mesh_partitioner: naiveDG only supports conforming meshes made out of hexahedral elements, so, in normal conditions, "
                                                        "an element should not have more than 6 neighbours. The number of neighbours can be greater that 6 when an element has a collapsed "
                                                        "face, in that case, remember to use Gauss nodes to avoid null jacobians.");
                std::cerr << "    * Element " + std::to_string(count) + " has " + std::to_string(num_neighbours) + " neighbours.\n";
            }

        }
        if (sanity_check) {
            std::cerr << std::flush;
        }

        // convert the adjacency info into std::vectors
        _elements_xadj = list_type(xadj, xadj + ne + 1);
        _elements_adjncy = list_type(adjncy, adjncy + xadj[ne]);


        // free the arrays that were allocated inside METIS
        METIS_Free(xadj);
        METIS_Free(adjncy);

    }


    inline view<const Mesh_partitioner::list_type> Mesh_partitioner::list_of_neighbours(std::size_t element_index) const
    {
        // return the list of neighbours of the queried element
        return make_const_view(_elements_adjncy, range(_elements_xadj[element_index], _elements_xadj[element_index + 1] - 1));
    }


    inline void Mesh_partitioner::broadcast(int root)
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

        std::size_t elements_partition_size;
        std::size_t nodes_partition_size;
        std::size_t elements_xadj_size;
        std::size_t elements_adjncy_size;

        // the root rank should possess a perfectly filled object,
        // so we can get its sizes
        if (p.rank() == root) {
            nodes_partition_size = this->_nodes_partition.size();
            elements_partition_size = this->_elements_partition.size();
            elements_xadj_size = this->_elements_xadj.size();
            elements_adjncy_size = this->_elements_adjncy.size();
        }

        // the other ranks have empty objects:
        // here they get the sizes to allocate their data
        MPI_Bcast(&nodes_partition_size, root, p.comm());
        MPI_Bcast(&elements_partition_size, root, p.comm());
        MPI_Bcast(&elements_xadj_size, root, p.comm());
        MPI_Bcast(&elements_adjncy_size, root, p.comm());
        if (p.rank() != root) {
            this->_nodes_partition.resize(nodes_partition_size);
            this->_elements_partition.resize(elements_partition_size);
            this->_elements_xadj.resize(elements_xadj_size);
            this->_elements_adjncy.resize(elements_adjncy_size);
        }

        // here everyone finally gets the partition info from the
        // root rank
        MPI_Bcast(&this->_nodes_partition, root, p.comm());
        MPI_Bcast(&this->_elements_partition, root, p.comm());
        MPI_Bcast(&this->_elements_xadj, root, p.comm());
        MPI_Bcast(&this->_elements_adjncy, root, p.comm());

#endif

    }


}


#endif
