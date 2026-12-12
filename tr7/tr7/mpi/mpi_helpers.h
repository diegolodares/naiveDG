#ifndef _TR7_MPI_HELPERS_H_
#define _TR7_MPI_HELPERS_H_
#pragma once


#ifdef _MPI_STUBS
#include "tr7/mpi/mpi_stubs.h"
#else
#include <mpi.h>
#endif

#include <omp.h>
#include <type_traits>
#include <array>
#include <vector>

#include "tr7/tr7types.h"


//
// Defines some useful wrappers around the typical MPI functions. If _MPI_STUBS is #defined, they do nothing,
// so it is better to use these in our code than their actual MPI counterparts (but taking into account that
// results from operations like reductions, etc., will be wrong).
//


namespace tr7
{
    template <typename T, typename = void>
    struct get_mpi_type
    {
        static constexpr MPI_Datatype type = MPI_DATATYPE_NULL;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, char>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_CHAR;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, short int>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_SHORT;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, int>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_INT;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, long int>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_LONG;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, long long int>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_LONG_LONG;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, unsigned short int>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_UNSIGNED_SHORT;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, unsigned int>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_UNSIGNED;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, unsigned long int>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_UNSIGNED_LONG;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, unsigned long long int>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_UNSIGNED_LONG_LONG;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, float>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_FLOAT;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, double>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_DOUBLE;
    };

    template <typename T>
    struct get_mpi_type<T, std::void_t<std::enable_if_t<std::is_same<typename tr7::get_value_type<T>::type, long double>::value>>>
    {
        static constexpr MPI_Datatype type = MPI_LONG_DOUBLE;
    };


    //
    // Helper globals (some cannot be const because of the MPI function signatures)
    //

    static constexpr int MPI_DEFAULT_TAG = 99;
    static constexpr int MPI_MASTER_RANK = 0;


    //
    // Initialize & finalize
    //

    inline int MPI_Init_(int *argc = nullptr, char ***argv = nullptr)
    {
#ifndef _MPI_STUBS
        return ::MPI_Init(argc, argv);
#else
        (void)argc;
        (void)argv;
        return MPI_SUCCESS;
#endif
    }

    inline int MPI_Finalize_()
    {
#ifndef _MPI_STUBS
        return ::MPI_Finalize();
#else
        return MPI_SUCCESS;
#endif
    }


    //
    // Use these to check if MPI_Init and MPI_Finalize have already
    // been called (they should only be called once per process)
    //

    inline int MPI_Initialized_(int *flag)
    {
#ifndef _MPI_STUBS
        return ::MPI_Initialized(flag);
#else
        *flag = 1;
        return MPI_SUCCESS;
#endif
    }

    inline int MPI_Finalized_(int *flag)
    {
#ifndef _MPI_STUBS
        return ::MPI_Finalized(flag);
#else
        *flag = 1;
        return MPI_SUCCESS;
#endif

    }


    //
    // Get Comm Rank (process identifier) and Comm size (total number of processes)
    //

    inline int MPI_Comm_rank_(MPI_Comm comm, int *rank)
    {
#ifndef _MPI_STUBS
        return ::MPI_Comm_rank(comm, rank);
#else
        (void)comm;
        *rank = MPI_MASTER_RANK;
        return MPI_SUCCESS;
#endif
    }

    inline int MPI_Comm_size_(MPI_Comm comm, int *size)
    {
#ifndef _MPI_STUBS
        return ::MPI_Comm_size(comm, size);
#else
        (void)comm;
        *size = 1;
        return MPI_SUCCESS;
#endif
    }


    //
    // Request free (useful after a non-blocking send)
    //

    inline int MPI_Request_free_(MPI_Request *req)
    {
#ifndef _MPI_STUBS
        return ::MPI_Request_free(req);
#else
        (void)req;
        return MPI_SUCCESS;
#endif
    }


    //
    // Wait (useful after non-blocking receive) and Waitall (the same,
    // but for an array of requests instead of just one)
    //

    inline int MPI_Wait_(MPI_Request *req,
        MPI_Status *status = MPI_STATUS_IGNORE)
    {
#ifndef _MPI_STUBS
        return ::MPI_Wait(req, status);
#else
        (void)req;
        (void)status;
        return MPI_SUCCESS;
#endif
    }

    inline int MPI_Waitall_(int count, MPI_Request array_of_requests[],
        MPI_Status array_of_statuses[] = MPI_STATUSES_IGNORE)
    {
#ifndef _MPI_STUBS
        return ::MPI_Waitall(count, array_of_requests, array_of_statuses);
#else
        (void)count;
        (void)array_of_requests;
        (void)array_of_statuses;
        return MPI_SUCCESS;
#endif
    }


    //
    // Test (test if request is fulfilled: message sent/delivered)
    //

    inline int MPI_Test_(MPI_Request *request, int *is_fulfilled,
        MPI_Status *status = MPI_STATUS_IGNORE)
    {
#ifndef _MPI_STUBS
        return ::MPI_Test(request, is_fulfilled, status);
#else
        (void)request;
        (void)status;
        *is_fulfilled = 1;
        return MPI_SUCCESS;
#endif
    }


    //
    // Probe, Iprobe (nonblocking) and Cancel (marks for cancellation a pending, nonblocking communication operation)
    //

    inline int MPI_Iprobe_(int source, int tag, MPI_Comm comm, int *flag, MPI_Status *status)
    {
#ifndef _MPI_STUBS
        return ::MPI_Iprobe(source, tag, comm, flag, status);
#else
        (void)source;
        (void)tag;
        (void)comm;
        (void)flag;
        (void)status;
        return MPI_SUCCESS;
#endif
    }

    inline int MPI_Probe_(int source, int tag, MPI_Comm comm, MPI_Status *status)
    {
#ifndef _MPI_STUBS
        return ::MPI_Probe(source, tag, comm, status);
#else
        (void)source;
        (void)tag;
        (void)comm;
        (void)status;
        return MPI_SUCCESS;
#endif
    }

    inline int MPI_Cancel_(MPI_Request *request)
    {
#ifndef _MPI_STUBS
        return ::MPI_Cancel(request);
#else
        (void)request;
        return MPI_SUCCESS;
#endif
    }


    //
    // Get count (counts how many elements of a datatype have been received from input status)
    //

    inline int MPI_Get_count_(const MPI_Status *status, MPI_Datatype datatype, int *count)
    {
#ifndef _MPI_STUBS
        return ::MPI_Get_count(status, datatype, count);
#else
        (void)status;
        (void)datatype;
        (void)count;
        return MPI_SUCCESS;
#endif
    }


    //
    // Barrier (synchronize everybody)
    //

    inline int MPI_Barrier_(MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Barrier(comm);
#else
        (void)comm;
        return MPI_SUCCESS;
#endif
    }


    //
    // non-blocking send: plain, scalar, std::vector, std::array
    //

    inline int MPI_Isend_(const void *sendbuf, int count, MPI_Datatype datatype,
        int dest, MPI_Request *req, int tag = MPI_DEFAULT_TAG, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Isend(sendbuf, count, datatype, dest, tag, comm, req);
#else
        (void)sendbuf;
        (void)count;
        (void)datatype;
        (void)dest;
        (void)tag;
        (void)comm;
        (void)req;
        return MPI_SUCCESS;
#endif
    }

    template<typename T, typename std::enable_if_t<std::is_scalar<T>::value>* = nullptr>
    int MPI_Isend(const T *sendbuf,
        int dest, MPI_Request *req, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_DEFAULT_TAG)
    {
        return MPI_Isend_(sendbuf, 1, get_mpi_type<T>::type,
            dest, req, tag, comm);
    }

    template<typename T>
    int MPI_Isend(const std::vector<T> *sendbuf,
        int dest, MPI_Request *req, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_DEFAULT_TAG)
    {
        return MPI_Isend_(&(*sendbuf)[0], static_cast<int>(sendbuf->size()), get_mpi_type<T>::type,
            dest, req, tag, comm);
    }

    template<typename T, std::size_t N>
    int MPI_Isend(const std::array<T, N> *sendbuf,
        int dest, MPI_Request *req, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_DEFAULT_TAG)
    {
        return MPI_Isend_(&std::get<0>(*sendbuf), static_cast<int>(N), get_mpi_type<T>::type,
            dest, req, tag, comm);
    }


    //
    // non-blocking receive: plain, scalar, std::vector, std::array
    //

    inline int MPI_Irecv_(void *recvbuf, int count, MPI_Datatype datatype, MPI_Request *req,
        int source = MPI_ANY_SOURCE, int tag = MPI_ANY_TAG, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Irecv(recvbuf, count, datatype, source, tag, comm, req);
#else
        (void)recvbuf;
        (void)count;
        (void)datatype;
        (void)source;
        (void)tag;
        (void)comm;
        (void)req;
        return MPI_SUCCESS;
#endif
    }

    template<typename T, typename std::enable_if_t<std::is_scalar<T>::value>* = nullptr>
    int MPI_Irecv(T *recvbuf, MPI_Request *req,
        int source = MPI_ANY_SOURCE, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_ANY_TAG)
    {
        return MPI_Irecv_(recvbuf, 1, get_mpi_type<T>::type,
            req, source, tag, comm);
    }

    template<typename T>
    int MPI_Irecv(std::vector<T> *recvbuf, MPI_Request *req,
        int source = MPI_ANY_SOURCE, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_ANY_TAG)
    {
        return MPI_Irecv_(&(*recvbuf)[0], static_cast<int>(recvbuf->size()), get_mpi_type<T>::type,
            req, source, tag, comm);
    }

    template<typename T, std::size_t N>
    int MPI_Irecv(std::array<T, N> *recvbuf, MPI_Request *req,
        int source = MPI_ANY_SOURCE, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_ANY_TAG)
    {
        return MPI_Irecv_(&std::get<0>(*recvbuf), static_cast<int>(N), get_mpi_type<T>::type,
            req, source, tag, comm);
    }


    //
    // blocking send: plain, scalar, std::vector, std::array
    //

    inline int MPI_Send_(const void *sendbuf, int count, MPI_Datatype datatype,
        int dest, int tag = MPI_DEFAULT_TAG, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Send(sendbuf, count, datatype, dest, tag, comm);
#else
        (void)sendbuf;
        (void)count;
        (void)datatype;
        (void)dest;
        (void)tag;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    template<typename T, typename std::enable_if_t<std::is_scalar<T>::value>* = nullptr>
    int MPI_Send(const T *sendbuf,
        int dest, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_DEFAULT_TAG)
    {
        return MPI_Send_(sendbuf, 1, get_mpi_type<T>::type,
            dest, tag, comm);
    }

    template<typename T>
    int MPI_Send(const std::vector<T> *sendbuf,
        int dest, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_DEFAULT_TAG)
    {
        return MPI_Send_(&(*sendbuf)[0], static_cast<int>(sendbuf->size()), get_mpi_type<T>::type,
            dest, tag, comm);
    }

    template<typename T, std::size_t N>
    int MPI_Send(const std::array<T, N> *sendbuf,
        int dest, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_DEFAULT_TAG)
    {
        return MPI_Send_(&std::get<0>(*sendbuf), static_cast<int>(N), get_mpi_type<T>::type,
            dest, tag, comm);
    }


    //
    // blocking receive: plain, scalar, std::vector, std::array
    //

    inline int MPI_Recv_(void *recvbuf, int count, MPI_Datatype datatype,
        int source = MPI_ANY_SOURCE, int tag = MPI_ANY_TAG, MPI_Comm comm = MPI_COMM_WORLD, MPI_Status *status = MPI_STATUS_IGNORE)
    {
#ifndef _MPI_STUBS
        return ::MPI_Recv(recvbuf, count, datatype, source, tag, comm, status);
#else
        (void)recvbuf;
        (void)count;
        (void)datatype;
        (void)source;
        (void)tag;
        (void)comm;
        (void)status;
        return MPI_SUCCESS;
#endif
    }

    template<typename T, typename std::enable_if_t<std::is_scalar<T>::value>* = nullptr>
    int MPI_Recv(T *recvbuf,
        int source = MPI_ANY_SOURCE, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_ANY_TAG, MPI_Status *status = MPI_STATUS_IGNORE)
    {
        return MPI_Recv_(recvbuf, 1, get_mpi_type<T>::type,
            source, tag, comm, status);
    }

    template<typename T>
    int MPI_Recv(std::vector<T> *recvbuf,
        int source = MPI_ANY_SOURCE, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_ANY_TAG, MPI_Status *status = MPI_STATUS_IGNORE)
    {
        return MPI_Recv_(&(*recvbuf)[0], static_cast<int>(recvbuf->size()), get_mpi_type<T>::type,
            source, tag, comm, status);
    }

    template<typename T, std::size_t N>
    int MPI_Recv(std::array<T, N> *recvbuf,
        int source = MPI_ANY_SOURCE, MPI_Comm comm = MPI_COMM_WORLD, int tag = MPI_ANY_TAG, MPI_Status *status = MPI_STATUS_IGNORE)
    {
        return MPI_Recv_(&std::get<0>(*recvbuf), static_cast<int>(N), get_mpi_type<T>::type,
            source, tag, comm, status);
    }


    //
    // Broadcast (send info from one process to all of the others): plain, scalar, std::vector, std::array
    //

    inline int MPI_Bcast_(void *buffer, int count, MPI_Datatype datatype, int root,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Bcast(buffer, count, datatype, root, comm);
#else
        (void)buffer;
        (void)count;
        (void)datatype;
        (void)root;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    template<typename T, typename std::enable_if_t<std::is_scalar<T>::value>* = nullptr>
    int MPI_Bcast(T *buffer, int root,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Bcast_(buffer, 1, get_mpi_type<T>::type, root, comm);
    }

    template<typename T>
    int MPI_Bcast(std::vector<T> *buffer, int root,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Bcast_(&(*buffer)[0], static_cast<int>(buffer->size()), get_mpi_type<T>::type, root, comm);
    }

    template<typename T, std::size_t N>
    int MPI_Bcast(std::array<T, N> *buffer, int root,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Bcast_(&std::get<0>(*buffer), static_cast<int>(N), get_mpi_type<T>::type, root, comm);
    }


    //
    // Scatter (scatters a buffer from root into equal parts to all processes): plain, std::vector, std::array.
    //
    // Scatterv is the alternative in which you can specify how many elements of the buffer you send to each
    // process ("sendcounts" parameter), and the index offsets from where you start taking them per process ("displs" parameter).
    //

    inline int MPI_Scatter_(const void *sendbuf, int sendcount, MPI_Datatype sendtype,
        void *recvbuf, int recvcount, MPI_Datatype recvtype, int root,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        // remember that sendcount should be == to recvcount in the typical case
        return ::MPI_Scatter(sendbuf, sendcount, sendtype, recvbuf, recvcount, recvtype, root, comm);
#else
        (void)sendbuf;
        (void)sendcount;
        (void)sendtype;
        (void)recvbuf;
        (void)recvcount;
        (void)recvtype;
        (void)root;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    template<typename Tsend, typename Trecv>
    int MPI_Scatter(const std::vector<Tsend> *sendbuf, std::vector<Trecv> *recvbuf,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        const int count = recvbuf->size();
        return MPI_Scatter_(&(*sendbuf)[0], count, get_mpi_type<Tsend>::type, &(*recvbuf)[0], count, get_mpi_type<Trecv>::type, root, comm);
    }

    template<typename Tsend, std::size_t Nsend, typename Trecv, std::size_t Nrecv>
    int MPI_Scatter(const std::array<Tsend, Nsend> *sendbuf, std::array<Trecv, Nrecv> *recvbuf,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Scatter_(&std::get<0>(*sendbuf), static_cast<int>(Nrecv), get_mpi_type<Tsend>::type, &std::get<0>(*recvbuf), static_cast<int>(Nrecv), get_mpi_type<Trecv>::type, root, comm);
    }

    inline int MPI_Scatterv_(const void *sendbuf, const int *sendcounts, const int *displs,
        MPI_Datatype sendtype, void *recvbuf, int recvcount,
        MPI_Datatype recvtype,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        // sendcounts and displs should be arrays of size == the one returned from MPI_Comm_size
        return ::MPI_Scatterv(sendbuf, sendcounts, displs, sendtype, recvbuf, recvcount, recvtype, root, comm);
#else
        (void)sendbuf;
        (void)sendcounts;
        (void)displs;
        (void)sendtype;
        (void)recvbuf;
        (void)recvcount;
        (void)recvtype;
        (void)root;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    template<typename Tsend, typename Trecv>
    int MPI_Scatterv(const std::vector<Tsend> *sendbuf, std::vector<Trecv> *recvbuf,
        const std::vector<int> &sendcounts, const std::vector<int> &displs,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Scatterv_(&(*sendbuf)[0], &sendcounts[0], &displs[0], get_mpi_type<Tsend>::type, &(*recvbuf)[0], static_cast<int>(recvbuf->size()),
            get_mpi_type<Trecv>::type, root, comm);
    }

    template<typename Tsend, std::size_t Nsend, typename Trecv, std::size_t Nrecv>
    int MPI_Scatterv(const std::array<Tsend, Nsend> *sendbuf, std::array<Trecv, Nrecv> *recvbuf,
                     const std::vector<int> &displs,
                     int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        const std::vector<int> sendcounts(displs.size(), static_cast<int>(Nrecv));
        return MPI_Scatterv_(&std::get<0>(*sendbuf), &sendcounts[0], &displs[0], get_mpi_type<Tsend>::type, &std::get<0>(*recvbuf), static_cast<int>(Nrecv),
            get_mpi_type<Trecv>::type, root, comm);
    }


    //
    // Reduce and Allreduce (inverse of broadcast, combines info with an operation;
    //                       Reduce sends the result to a "root" rank, Allreduce sends
    //                       the result to everybody)
    //
    // Addmitted default reduce operations are:  MPI_MAX, MPI_MIN, MPI_SUM, MPI_PROD, --> arithmetic operations
    //                                           MPI_LAND, MPI_LOR, MPI_LXOR,         --> logical operations
    //                                           MPI_BAND, MPI_BOR, MPI_BXOR,         --> bit-wise operations
    //                                           MPI_MAXLOC, MPI_MINLOC,              --> these ones need a special data type
    //                                                                                    representing a pair of a double and an int,
    //                                                                                    e.g. a struct
    //
    // User defined functions have a fixed signature:
    //
    //            void user_fn(void* invec, void* inoutvec, int len, MPI_Datatype *datatype)
    //
    // Such that they should only perform operations <op> of the type:
    //
    //    for (int i = 0; i < size; i++)
    //        inoutvec[i] = invec[i] <op> inoutvec[i];
    //
    // They can be non-commutative, but the must be associative. They must be created with
    //
    //            int MPI_Op_Create(MPI_User_function *user_fn, int commutes, MPI_Op *op);
    //
    // And after usage, freed with
    //
    //            int MPI_Op_Free(MPI_Op *op)
    //
    //
    // MPI_Reduce_scatter performs a reduction (taking the complete send_buffer of each process) and scatters the result
    // amongst all processes
    //

    inline int MPI_Reduce_(const void *sendbuf, void *recvbuf, int count, MPI_Datatype datatype,
        MPI_Op op, int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Reduce(sendbuf, recvbuf, count, datatype, op, root, comm);
#else
        (void)sendbuf;
        (void)recvbuf;
        (void)count;
        (void)datatype;
        (void)op;
        (void)root;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    inline int MPI_Allreduce_(const void *sendbuf, void *recvbuf, int count, MPI_Datatype datatype,
        MPI_Op op, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Allreduce(sendbuf, recvbuf, count, datatype, op, comm);
#else
        (void)sendbuf;
        (void)recvbuf;
        (void)count;
        (void)datatype;
        (void)op;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    template<typename T, typename std::enable_if_t<std::is_scalar<T>::value>* = nullptr>
    int MPI_Reduce(const T *sendbuf, T *recvbuf, MPI_Op op,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Reduce_(sendbuf, recvbuf, 1, get_mpi_type<T>::type, op, root, comm);
    }

    template<typename T, typename std::enable_if_t<std::is_scalar<T>::value>* = nullptr>
    int MPI_Allreduce(const T *sendbuf, T *recvbuf, MPI_Op op,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Allreduce_(sendbuf, recvbuf, 1, get_mpi_type<T>::type, op, comm);
    }

    template<typename T>
    int MPI_Reduce(const std::vector<T> *sendbuf, std::vector<T> *recvbuf, MPI_Op op,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Reduce_(&(*sendbuf)[0], &(*recvbuf)[0], static_cast<int>(sendbuf->size()), get_mpi_type<T>::type, op, root, comm);
    }

    template<typename T>
    int MPI_Allreduce(const std::vector<T> *sendbuf, std::vector<T> *recvbuf, MPI_Op op,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Allreduce_(&(*sendbuf)[0], &(*recvbuf)[0], static_cast<int>(sendbuf->size()), get_mpi_type<T>::type, op, comm);
    }

    template<typename T, std::size_t N>
    int MPI_Reduce(const std::array<T, N> *sendbuf, std::array<T, N> *recvbuf, MPI_Op op,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Reduce_(&std::get<0>(*sendbuf), &std::get<0>(*recvbuf), static_cast<int>(N), get_mpi_type<T>::type, op, root, comm);
    }

    template<typename T, std::size_t N>
    int MPI_Allreduce(const std::array<T, N> *sendbuf, std::array<T, N> *recvbuf, MPI_Op op,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Allreduce_(&std::get<0>(*sendbuf), &std::get<0>(*recvbuf), static_cast<int>(N), get_mpi_type<T>::type, op, comm);
    }

    inline int MPI_Reduce_scatter_(const void *sendbuf, void *recvbuf, const int recvcounts[],
        MPI_Datatype datatype, MPI_Op op, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return MPI_Reduce_scatter_(sendbuf, recvbuf, recvcounts, datatype, op, comm);
#else
        (void)sendbuf;
        (void)recvbuf;
        (void)recvcounts;
        (void)datatype;
        (void)op;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    template<typename T>
    int MPI_Reduce_scatter(const std::vector<T> *sendbuf, std::vector<T> *recvbuf, const std::vector<int> &recvcounts,
        MPI_Op op, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Reduce_scatter_(&(*sendbuf)[0], &(*recvbuf)[0], &recvcounts[0], get_mpi_type<T>::type, op, comm);
    }

    template<typename T, std::size_t Nsend, std::size_t Nrecv>
    int MPI_Reduce_scatter(const std::array<T, Nsend> *sendbuf, std::array<T, Nrecv> *recvbuf, std::size_t group_size,
        MPI_Op op, MPI_Comm comm = MPI_COMM_WORLD)
    {
        const std::vector<int> recvcounts(group_size, static_cast<int>(Nrecv));
        return MPI_Reduce_scatter_(&std::get<0>(*sendbuf), &std::get<0>(*recvbuf), &recvcounts[0], get_mpi_type<T>::type, op, comm);
    }

    template<typename T, std::size_t Nsend, std::size_t Nrecv>
    int MPI_Reduce_scatter(const std::array<T, Nsend> *sendbuf, std::array<T, Nrecv> *recvbuf,
        MPI_Op op, MPI_Comm comm = MPI_COMM_WORLD)
    {
        int group_size;
        const auto err = ::MPI_Comm_size(comm, &group_size);
        if (err == MPI_SUCCESS) {
            return MPI_Reduce_scatter(sendbuf, recvbuf, group_size, op, comm);
        }
        else {
            return err;
        }
    }


    //
    // Gather and allgather (inverse of scatter, gathers together values from a group of processes into a root).
    // Gatherv and Allgatherv are the versions that allow different chunks sizes.
    //

    inline int MPI_Gather_(const void *sendbuf, int sendcount, MPI_Datatype sendtype,
        void *recvbuf, int recvcount, MPI_Datatype recvtype,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Gather(sendbuf, sendcount, sendtype, recvbuf, recvcount, recvtype, root, comm);
#else
        (void)sendbuf;
        (void)sendcount;
        (void)sendtype;
        (void)recvbuf;
        (void)recvcount;
        (void)recvtype;
        (void)root;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    inline int MPI_Allgather_(const void *sendbuf, int sendcount, MPI_Datatype sendtype,
        void *recvbuf, int recvcount, MPI_Datatype recvtype,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Allgather(sendbuf, sendcount, sendtype, recvbuf, recvcount, recvtype, comm);
#else
        (void)sendbuf;
        (void)sendcount;
        (void)sendtype;
        (void)recvbuf;
        (void)recvcount;
        (void)recvtype;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    template<typename Tsend, typename Trecv>
    int MPI_Gather(const Tsend *sendbuf, std::vector<Trecv> *recvbuf,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        // don�t forget that the recv_count parameter is the count of elements received per process,
        // not the total summation of counts from all processes
        return MPI_Gather_(sendbuf, 1, get_mpi_type<Tsend>::type, &(*recvbuf)[0], 1, get_mpi_type<Trecv>::type, root, comm);
    }

    template<typename Tsend, typename Trecv>
    int MPI_Allgather(const Tsend *sendbuf, std::vector<Trecv> *recvbuf,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        // don�t forget that the recv_count parameter is the count of elements received per process,
        // not the total summation of counts from all processes
        return MPI_Allgather_(sendbuf, 1, get_mpi_type<Tsend>::type, &(*recvbuf)[0], 1, get_mpi_type<Trecv>::type, comm);
    }

    template<typename Tsend, typename Trecv>
    int MPI_Gather(const std::vector<Tsend> *sendbuf, std::vector<Trecv> *recvbuf,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        const int count = sendbuf->size();
        return MPI_Gather_(&(*sendbuf)[0], count, get_mpi_type<Tsend>::type, &(*recvbuf)[0], count, get_mpi_type<Trecv>::type, root, comm);
    }

    template<typename Tsend, typename Trecv>
    int MPI_Allgather(const std::vector<Tsend> *sendbuf, std::vector<Trecv> *recvbuf,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        const int count = sendbuf->size();
        return MPI_Allgather_(&(*sendbuf)[0], count, get_mpi_type<Tsend>::type, &(*recvbuf)[0], count, get_mpi_type<Trecv>::type, comm);
    }

    template<typename Tsend, std::size_t Nsend, typename Trecv, std::size_t Nrecv>
    int MPI_Gather(const std::array<Tsend, Nsend> *sendbuf, std::array<Trecv, Nrecv> *recvbuf,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Gather_(&std::get<0>(*sendbuf), Nsend, get_mpi_type<Tsend>::type, &std::get<0>(*recvbuf), Nsend, get_mpi_type<Trecv>::type, root, comm);
    }

    template<typename Tsend, std::size_t Nsend, typename Trecv, std::size_t Nrecv>
    int MPI_Allgather(const std::array<Tsend, Nsend> *sendbuf, std::array<Trecv, Nrecv> *recvbuf,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Allgather_(&std::get<0>(*sendbuf), Nsend, get_mpi_type<Tsend>::type, &std::get<0>(*recvbuf), Nsend, get_mpi_type<Trecv>::type, comm);
    }

    inline int MPI_Gatherv_(const void *sendbuf, int sendcount, MPI_Datatype sendtype,
        void *recvbuf, const int *recvcounts, const int *displs,
        MPI_Datatype recvtype, int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Gatherv(sendbuf, sendcount, sendtype, recvbuf, recvcounts, displs, recvtype, root, comm);
#else
        (void)sendbuf;
        (void)sendcount;
        (void)sendtype;
        (void)recvbuf;
        (void)recvcounts;
        (void)displs;
        (void)recvtype;
        (void)root;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    inline int MPI_Allgatherv_(const void *sendbuf, int sendcount, MPI_Datatype sendtype,
        void *recvbuf, const int *recvcounts, const int *displs,
        MPI_Datatype recvtype, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Allgatherv(sendbuf, sendcount, sendtype, recvbuf, recvcounts, displs, recvtype, comm);
#else
        (void)sendbuf;
        (void)sendcount;
        (void)sendtype;
        (void)recvbuf;
        (void)recvcounts;
        (void)displs;
        (void)recvtype;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    template<typename Tsend, typename Trecv>
    int MPI_Gatherv(const std::vector<Tsend> *sendbuf,
        std::vector<Trecv> *recvbuf, const std::vector<int> &recvcounts, const std::vector<int> &displs,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Gatherv_(&(*sendbuf)[0], static_cast<int>(sendbuf->size()), get_mpi_type<Tsend>::type, &(*recvbuf)[0],
            &recvcounts[0], &displs[0], get_mpi_type<Trecv>::type, root, comm);
    }

    template<typename Tsend, typename Trecv>
    int MPI_Allgatherv(const std::vector<Tsend> *sendbuf,
        std::vector<Trecv> *recvbuf, const std::vector<int> &recvcounts, const std::vector<int> &displs,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Allgatherv_(&(*sendbuf)[0], static_cast<int>(sendbuf->size()), get_mpi_type<Tsend>::type, &(*recvbuf)[0],
            &recvcounts[0], &displs[0], get_mpi_type<Trecv>::type, comm);
    }

    template<typename Tsend, std::size_t Nsend, typename Trecv, std::size_t Nrecv>
    int MPI_Gatherv(const std::array<Tsend, Nsend> *sendbuf,
        std::array<Trecv, Nrecv> *recvbuf, const std::vector<int> &displs,
        int root, MPI_Comm comm = MPI_COMM_WORLD)
    {
        const std::vector<int> recvcounts(displs.size(), static_cast<int>(Nsend));
        return MPI_Gatherv_(&std::get<0>(*sendbuf), static_cast<int>(Nsend), get_mpi_type<Tsend>::type, &std::get<0>(*recvbuf),
            &recvcounts[0], &displs[0], get_mpi_type<Trecv>::type, root, comm);
    }

    template<typename Tsend, std::size_t Nsend, typename Trecv, std::size_t Nrecv>
    int MPI_Allgatherv(const std::array<Tsend, Nsend> *sendbuf,
        std::array<Trecv, Nrecv> *recvbuf, const std::vector<int> &displs,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        const std::vector<int> recvcounts(displs.size(), static_cast<int>(Nsend));
        return MPI_Allgatherv_(&std::get<0>(*sendbuf), static_cast<int>(Nsend), get_mpi_type<Tsend>::type, &std::get<0>(*recvbuf),
            &recvcounts[0], &displs[0], get_mpi_type<Trecv>::type, comm);
    }


    //
    // Scan: computes partial reductions of data on a collection of processes.
    // For example, the sum operation would result:
    //
    //        recvbuf[i] = recvbuf[i-1] + sendbuf[i]
    //
    //      process      sendbufs           recvbufs
    //        P0          [A]        scan       [A]
    //        P1          [B]       ----->    [A + B]
    //        P2          [C]                [A + B + c]
    //

    inline int MPI_Scan_(const void *sendbuf, void *recvbuf, int count, MPI_Datatype datatype,
        MPI_Op op, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Scan(sendbuf, recvbuf, count, datatype, op, comm);
#else
        (void)sendbuf;
        (void)recvbuf;
        (void)count;
        (void)datatype;
        (void)op;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    template<typename T, typename std::enable_if_t<std::is_scalar<T>::value>* = nullptr>
    int MPI_Scan(const T *sendbuf, T *recvbuf,
        MPI_Op op, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Scan_(sendbuf, recvbuf, 1, get_mpi_type<T>::type, op, comm);
    }

    template<typename T>
    int MPI_Scan(const std::vector<T> *sendbuf, std::vector<T> *recvbuf,
        MPI_Op op, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Scan_(&(*sendbuf)[0], &(*recvbuf)[0], static_cast<int>(sendbuf->size()), get_mpi_type<T>::type, op, comm);
    }

    template<typename T, std::size_t N>
    int MPI_Scan(const std::array<T, N> *sendbuf, std::array<T, N> *recvbuf,
        MPI_Op op, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Scan_(&std::get<0>(*sendbuf), &std::get<0>(*recvbuf), static_cast<int>(N), get_mpi_type<T>::type, op, comm);
    }


    //
    // AlltoAll: distributes different arrays in different processes. It would be equivalent to scatter each process
    // into each other (following the rank order). It is useful (e.g.) to compute the transposed matrix
    //
    //        process       sendbufs                 recvbufs
    //          P0         [A, B, C]    alltoall     [A, D, G]
    //          P1         [D, E, F]      -------->  [B, E, H]
    //          P2         [G, H, I]                 [C, F, I]
    //
    //    Alltoallv is the version that allows different chunk sizesfor each process
    //

    inline int MPI_Alltoall_(const void *sendbuf, int sendcount, MPI_Datatype sendtype,
        void *recvbuf, int recvcount, MPI_Datatype recvtype, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Alltoall(sendbuf, sendcount, sendtype, recvbuf, recvcount, recvtype, comm);
#else
        (void)sendbuf;
        (void)sendcount;
        (void)sendtype;
        (void)recvbuf;
        (void)recvcount;
        (void)recvtype;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    template<typename Tsend, typename Trecv>
    int MPI_Alltoall(const std::vector<Tsend> *sendbuf, std::vector<Trecv> *recvbuf,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Alltoall_(&(*sendbuf)[0], static_cast<int>(sendbuf->size()), get_mpi_type<Tsend>::type,
            &(*recvbuf)[0], static_cast<int>(recvbuf->size()), get_mpi_type<Trecv>::type, comm);
    }

    template<typename Tsend, std::size_t Nsend, typename Trecv, std::size_t Nrecv>
    int MPI_Alltoall(const std::array<Tsend, Nsend> *sendbuf, std::array<Trecv, Nrecv> *recvbuf,
        MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Alltoall_(&std::get<0>(*sendbuf), static_cast<int>(Nsend), get_mpi_type<Tsend>::type,
            &std::get<1>(*recvbuf), static_cast<int>(Nrecv), get_mpi_type<Trecv>::type, comm);
    }

    inline int MPI_Alltoallv_(const void *sendbuf, const int *sendcounts, const int *sdispls, MPI_Datatype sendtype,
        void *recvbuf, const int *recvcounts, const int *rdispls, MPI_Datatype recvtype, MPI_Comm comm = MPI_COMM_WORLD)
    {
#ifndef _MPI_STUBS
        return ::MPI_Alltoallv(sendbuf, sendcounts, sdispls, sendtype, recvbuf, recvcounts, rdispls, recvtype, comm);
#else
        (void)sendbuf;
        (void)sendcounts;
        (void)sdispls;
        (void)sendtype;
        (void)recvbuf;
        (void)recvcounts;
        (void)rdispls;
        (void)recvtype;
        (void)comm;
        return MPI_SUCCESS;
#endif
    }

    template<typename Tsend, typename Trecv>
    int MPI_Alltoallv_(const std::vector<Tsend> *sendbuf, const std::vector<int> &sendcounts, const std::vector<int> &sdispls,
        std::vector<Trecv> *recvbuf, const std::vector<int> &recvcounts, const std::vector<int> &rdispls, MPI_Comm comm = MPI_COMM_WORLD)
    {
        return MPI_Alltoallv_(&(*sendbuf)[0], &sendcounts[0], &sdispls[0],
            get_mpi_type<Tsend>::type, &(*recvbuf)[0], &recvcounts[0], &rdispls[0], get_mpi_type<Trecv>::type, comm);
    }

    template<typename Tsend, std::size_t Nsend, typename Trecv, std::size_t Nrecv>
    int MPI_Alltoallv_(const std::array<Tsend, Nsend> *sendbuf, const std::vector<int> &sdispls,
        std::array<Trecv, Nrecv> *recvbuf, const std::vector<int> &rdispls, MPI_Comm comm = MPI_COMM_WORLD)
    {
        const std::vector<int> sendcounts(sdispls.size(), static_cast<int>(Nrecv));
        const auto &recvcounts = sendcounts;
        return MPI_Alltoallv_(&std::get<0>(*sendbuf), &sendcounts[0], &sdispls[0],
            get_mpi_type<Tsend>::type, &std::get<0>(*recvbuf), &recvcounts[0], &rdispls[0], get_mpi_type<Trecv>::type, comm);
    }


    //
    // Commit & free a user-defined operation (for reductions and scans). See MPI_Reduce_ and MPI_Allreduce_
    // for an explanation on how the user_fn should be.
    //

    inline int MPI_Op_create_(MPI_User_function *user_fn, int commute, MPI_Op *op)
    {
#ifndef _MPI_STUBS
        return ::MPI_Op_create(user_fn, commute, op);
#else
        (void)user_fn;
        (void)commute;
        (void)op;
        return MPI_SUCCESS;
#endif
    }

    inline int MPI_Op_free_(MPI_Op *op)
    {
#ifndef _MPI_STUBS
        return ::MPI_Op_free(op);
#else
        (void)op;
        return MPI_SUCCESS;
#endif
    }


}


#endif