#ifndef _TR7_SIMENGINE_MODEL_H_
#define _TR7_SIMENGINE_MODEL_H_
#pragma once


//
// Defines the Model parent class. Models are simulation objects that represent systems 
// that advance in time at a constant rate. A user-derived Model must provide 
// implementations of the following functions:
// 
//  * start: initialization.
//  * step: advances one timestep. At the end of the step, time = (input_time + sample_time).
//  
// Additionally, a user-derived Model may provide implementations of the following functions:
// 
//  * trim: meant to perform model trimming.
//  * pretrim: meant to apply any necessary operations previous to model trimming.
//  * prestart: meant to apply any necessary operations previous to initialization.
//  * prestep: meant to apply any necessary operations previous to advancing one timestep.
//  * pause: meant to put the model in a paused state.
//  * stop: meant to stop the model.
//


namespace tr7
{

    class Model
    {
    public:

        virtual ~Model() = default;

        // utilities
        virtual void sample_time(double sample_time) { _sample_time = sample_time; }
        double sample_time() const { return _sample_time; }

        // mandatory user overrides
        virtual void start(double t) = 0;
        virtual void step(double t) = 0;

        // empty-by-default methods
        virtual void pretrim(double t) { (void)t; };
        virtual void trim(double t) { (void)t; };

        virtual void prestart(double t) { (void)t; };

        virtual void prestep(double t) { (void)t; };

        virtual void pause(double t) { (void)t; };
        virtual void stop(double t) { (void)t; };


    protected:

        Model() = default;
        Model(double sample_time) : _sample_time{ sample_time } {}

        double _sample_time{ 1. };
    

    };
    

}


#endif
