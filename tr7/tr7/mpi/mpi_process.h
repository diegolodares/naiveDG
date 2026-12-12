#ifndef _TR7_MPI_PROCESS_H_
#define _TR7_MPI_PROCESS_H_
#pragma once


#include <iostream>
#include <fstream>


#include "tr7/mpi/mpi_helpers.h"


//
// Defines the MPI_process class, a singleton that contains information about the running MPI process.
// Both initialized & accessed through the static MPI process::get() function. The first call to
// MPI process::get() to appear in our program may have arguments to initialize the object, but any
// arguments passed in subsequent calls will have no effect.
//


namespace tr7
{
    class MPI_process
    {
    public:

        // the first call to get() initializes the process, subsequent calls are only accessors and should
        // be done without arguments
        static const MPI_process& get(MPI_Comm comm = MPI_COMM_WORLD, int argc = 0, char *argv[] = nullptr)
        {
            static MPI_process process(comm, argc, argv);
            return process;
        }


        constexpr const int& rank() const { return _rank; }
        constexpr const int& group_size() const { return _group_size; }
        constexpr const bool& master() const { return _master; }
        constexpr const MPI_Comm& comm() const { return _comm; }


        void barrier() const { MPI_Barrier_(_comm); }


        static std::ostream& cout()
        {
            return std::cout;
        }

        std::ostream& cout(int rank_) const
        {
            if (rank_ == _rank) {
                return std::cout;
            }
            else {
                return const_cast<std::ofstream &>(sink);
            }
        }

        std::ostream& master_cout() const
        {
            return cout(MPI_MASTER_RANK);
        }


        MPI_process(const MPI_process&) = delete;
        void operator=(const MPI_process&) = delete;

        ~MPI_process()
        {
            int flag;
            MPI_Finalized_(&flag);
            if (!flag) {
                MPI_Finalize_();
            }

        }


    private:

        MPI_process(MPI_Comm comm, int argc, char *argv[]) : _comm{ comm }
        {

#ifndef _MPI_STUBS
            // initialize
            int initialized;
            MPI_Initialized_(&initialized);

            if (!initialized) {
                if (MPI_Init_(&argc, &argv) != MPI_SUCCESS) {
                    std::runtime_error excp("tr7::MPI_process::MPI_process(): call to MPI_Initialize() failed.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }
            }

            // get group size
            MPI_Comm_size_(_comm, &_group_size);

            // get rank
            MPI_Comm_rank_(_comm, &_rank);

            // check if master
            _master = _rank == MPI_MASTER_RANK;

#else
            // with _MPI_STUBS #defined, we can initialize the process to mimic any rank, just by
            // passing the desired int in the first call to MPI_process::get();
            (void)argc;
            (void)argv;
            _group_size = 1;
            _rank = static_cast<int>(comm);
            _master = true;
#endif

            // initialize the sinkstream
            sink.setstate(std::ios_base::badbit);

        }

        // data members
        const MPI_Comm _comm;
        int _group_size;
        int _rank;
        bool _master;

        // a helper null stream to output nothing
        std::ofstream sink;


    };


}


#endif