#pragma once


#include "tr7/simengine/details/solvers.h"


//
// tr7::Block_core implementation header, #included by "tr7/simengine/block.h"
//


namespace tr7
{

    Block_core::Block_core() : _solver{ tr7details::Solver::make(solveropts::Euler) } {}
    
    Block_core::Block_core(double sample_time, solveropts solveropt) : Model(sample_time), 
        _solver{ tr7details::Solver::make(solveropt) } {}

    Block_core::Block_core(const Block_core& other) : Model(other), _solver{ tr7details::Solver::clone(other.solver) },
        _tick{ other._tick },
        _started{ other._started },
        _is_continuous{ other._is_continuous },
        _num_cont_states{ other._num_cont_states }
         {}


    Block_core& Block_core::operator=(const Block_core &other)
    {
        // cannot use the copy-and-swap idiom with abstract classes
        Model::operator=(other);
        
        _solver = tr7details::Solver::clone(other._solver);
        _is_continuous = other._is_continuous;
        _num_cont_states = other._num_cont_states;
        _tick = other._tick;
        _started = other._started;

        return *this;
    }


    void Block_core::solver(solveropts solveropt)
    {
        _solver = tr7details::Solver::make(solveropt);
    }


    constexpr long int Block_core::tick() const
    {
        return _tick;
    }

    constexpr bool Block_core::started() const
    {
        return _started;
    }

    std::size_t Block_core::num_cont_states() const
    {
        if (_started) {
            return _num_cont_states;
        }
        else {
            return xc().size();
        }
    }

    constexpr bool Block_core::is_continuous() const
    {
        if (_started) {
            return _is_continuous;
        }
        else {
            return num_cont_states() > 0u;
        };
    }


    void Block_core::start(double t)
    {
        _started = false;

        _num_cont_states = num_cont_states();
        _is_continuous = is_continuous();

        _started = true;
        _tick = 0;
        
        initialize(t);
        
        if (_is_continuous) {
            _solver->prepare(_num_cont_states);
            cont_state_limiters(t);
        }

        
        outputs(t, false); //outputs(t, true);
        update(t);
        disc_state_limiters(t);
        outputs(t, true);

    }

    void Block_core::step(double t)
    {
        ++_tick;

        if (_is_continuous) {
            _solver->integrate(*this, t);
        }

        t += _sample_time;


// Macros that define how the simulation member functions are evaluated.
// The way in which this is done can slightly impact results. 
#define _UpOut_
//#define _UpOutUp_
//#define _OutUp_

#if defined _UpOut_
        // a good way, should be our standard
        
        update(t);
        disc_state_limiters(t);
        outputs(t, true);

#elif defined _OutUpOut_
        // the most strict + costly way (and the safest for models that are very sensitive
        // to the interaction between continuous & discrete states)
        
        outputs(t, false); //outputs(t, true);
        update(t);
        disc_state_limiters(t);
        outputs(t, true);

#elif defined _OutUp_
        // Simulink does it like this
        
        outputs(t, true);
        update(t);
        disc_state_limiters(t);

#else
        static_assert(false, "tr7::Block_core::step: undefined evaluation scheme.");

#endif

    }


    // empty-by-default functions
    tr7::Marray<double, 1> Block_core::xc() const 
    { 
        // Meant to access continuous states using array syntax.
        const auto xc_{ tr7::Marray<double, 1>(0) };
        return xc_; 
    }

    void Block_core::xc(const tr7::Marray<double, 1> &xc_) 
    { 
        // Meant to set continuous states using array syntax.
        // This method is the one called by the solver during integration.
        (void)xc_; 
    }

    void Block_core::initialize(double t) 
    {
        // Meant to provide initial conditions for the
        // discrete and/or continuous states(if any).
        // This function gets called at the beginning of the simulation.
        (void)t; 
    }

    void Block_core::outputs(double t, bool is_major_timestep) 
    {
        // Meant to calculate the output equation y = G(xc, xd, u, t).
        // is_major_timestep is an input flag used to signal when to calculate
        // discrete outputs (since this function gets called both at major and
        // minor timesteps):
        //
        // if (is_major_timestep) {
        //    [calculate discrete outputs in here]
        // }
        //
        (void)t;
        (void)is_major_timestep;
    }

    tr7::Marray<double, 1> Block_core::derivatives(double t) 
    { 
        // Meant to calculate the continuous state equation xcdot = Fc(xc, xd, y, u, t).
        // This function gets called at minor timesteps by the solver.
        // It should return a tr7::Marray<double, 1> containing
        // the xc_dot vector of continuous state derivatives.
        (void)t; 
        const auto xcdot{ tr7::Marray<double, 1>(0) };
        return xcdot;
    }

    void Block_core::update(double t)
    {
        // Meant to update discrete states, or to edit continuous states at 
        // major timesteps. Hence, this function only gets called at each major 
        // timestep.
        // It is highly recommendable to update the continuous outputs
        // that are affected by the updating of continuous states that 
        // may occur here.
        (void)t;     
    }

    void Block_core::cont_state_limiters(double t) 
    { 
        // Meant to limit, wrap, etc. continuous states if they 
        // are constrained for any reason.
        // This function gets called by the continuous solver
        // at both minor and major timesteps.
        (void)t; 
    }

    void Block_core::disc_state_limiters(double t) 
    { 
        // Meant to limit, wrap, etc. discrete states if they 
        // are constrained for any reason.
        // This function gets called only at major timesteps.
        (void)t; 
    }


}