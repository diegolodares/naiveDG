#ifndef _NAIVEDG_CONSOLE_LOGGER_
#define _NAIVEDG_CONSOLE_LOGGER_
#pragma once


#include "env.h"


//
// Defines the Console_logger class, a singleton wrapper
// around std::cout thought for a simulation context
// with multiple MPI processes, periodic writing, etc.
//


namespace naiveDG
{
    class Console_logger
    {
        //
        // Singleton to use instead of std::cout in a parallel simulation
        // context. It has two modes: the normal (behaves like std::cout,
        // but, with MPI, only the master process (rank 0) will write), and
        // the periodic mode (enforces that we only write every n ticks, use
        // it during simulations).
        //

    public:

        // construct & get: the first call can be with ctor arguments, the rest are just getters
        static Console_logger& get(std::ostream *cout = nullptr)
        {
            static Console_logger cl(cout);
            return cl;
        }

        // set/unset periodic mode (write every "period" ticks, use it for simulation)
        void periodic_mode(bool active, std::size_t period = 1u) noexcept(false)
        {
            _periodic_mode = active;
            if (_periodic_mode) {
                if (period != 0u) {
                    _period = period;
                    _on_hit = true;

                }
                else {
                    std::runtime_error excp("naiveDG::Console_logger::periodic_mode: input \"period\" cannot be zero.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;

                }
            }

        }

        // turn off all console logging
        void turn_off(bool turnoff) 
        {
            _off = turnoff;
        }

        // get current period
        const std::size_t& period() const
        {
            return _period;
        }

        // set current tick (so that it knows if it needs to write or not)
        void at_tick(std::size_t tick)
        {
            if (_periodic_mode) {
                _on_hit = tick_hit(tick, _period);
            }
            else {
                log("naiveDG::Console_logger::at_tick: WARNING, setting the current tick has no effect if the "
                    "object is not on \"periodic_mode\".");
            }
        }


        // write something to cout
        template<typename T>
        Console_logger& operator<<(const T &msg)
        {
            if (should_log()) {
                log(msg);
            }
            return *this;
        }

        // overload for std::endl and std::flush to work (they're functions)
        Console_logger& operator<<(std::ostream&(*ostream_fun)(std::ostream&))
        {
            if (should_log()) {
                log(ostream_fun);
            }
            return *this;
        }


        // utility to know if we can write at a given tick
        static bool tick_hit(std::size_t tick, std::size_t period)
        {
            return !(tick % period);
        }

        // change the inner output stream (rarely used! The stream is std::cout by default,
        // and this is a console logger, so... in general, one would always use std::cout,
        // and redirect the program's output)
        void cout(std::ostream &cout)
        {
            _cout = &cout;
        }

        // query the inner output stream
        std::ostream& cout()
        {
            return *_cout;
        }

        // singelton impl
        Console_logger(const Console_logger&) = delete;
        void operator=(const Console_logger&) = delete;
        ~Console_logger() = default;


    private:

        bool _periodic_mode{ false };
        bool _off{ false };
        bool _on_hit;
        std::size_t _period;
        std::ostream *_cout;


        Console_logger(std::ostream *cout) : _cout{ cout ? cout : &std::cout } {}

        template<typename T>
        void log(const T &msg) const
        {
#ifdef _MPI
            if (MPI_process::get().master()) {
#endif
                *_cout << msg;
#ifdef _MPI
            }
#endif
        }

        bool should_log()
        {
            return !_off && (!_periodic_mode || (_periodic_mode && _on_hit));
        }

    };

}


#endif
