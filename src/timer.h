#ifndef _NAIVEDG_TIMER_H_
#define _NAIVEDG_TIMER_H_
#pragma once


#ifndef _MPI
#include <omp.h>
#else
#include "tr7/mpi/mpi_process.h"
#endif


//
// Defines a simple static timer that uses
// omp_get_wtime to measure elapsed times,
// in seconds.
//


namespace naiveDG
{
    class Timer
    {
        //
        // Purely static class that can be used to
        // measure the elapsed cpu wall time (in
        // seconds) between two points in our code.
        //

    public:

        using timestamp_type = double;


        static timestamp_type start()
        {
            //
            // Starts timing. Returns the value of the tbegin
            // timestamp (seconds), to be used as an input to stop().
            //

            return static_cast<timestamp_type>(omp_get_wtime());

        }

        static timestamp_type stop(timestamp_type wtbegin)
        {
            //
            // Returns the elapsed cpu wall time
            // from the input timestamp, in seconds.
            //

            // cpu elapsed wall time
            const auto cpu_wtime = static_cast<timestamp_type>(omp_get_wtime()) - wtbegin;

#ifndef _MPI
            return cpu_wtime;

#else
            // we'll return the mean cpu wall time of all the MPI processes
            using tr7::MPI_process;
            using tr7::MPI_Allreduce;
            timestamp_type cpu_wtime_sum;
            MPI_Allreduce(&cpu_wtime, &cpu_wtime_sum, MPI_SUM, MPI_process::get().comm());

            return cpu_wtime_sum / MPI_process::get().group_size();
#endif

        }


    };


}


#endif
