#ifndef _TR7_SIMENGINE_BLOCK_H_
#define _TR7_SIMENGINE_BLOCK_H_
//#pragma once --> NEVER!!


#include <memory>
#include <utility>


#include "tr7/marray.h"
#include "tr7/simengine/solveropts.h"
#include "tr7/simengine/model.h"
#include "tr7/clonable.h"


//
// Defines the Block parent class. A Block is a Model with additional support 
// for continuous & discrete state integration. A user-derived Block may provide 
// implementations of the following functions (see "tr7/simengine/details/block_impl.h" 
// for more info on them):
// 
//  * initialize: initialization of continuous + discrete states.
//  * outputs: output equations.
//  * derivatives: continuous state ODEs.
//  * update: discrete state difference equations + discrete updating of continuous states.
//  * cont_state_limiters: applies bounds on the continuous states calculated by the solver.
//  * disc_state_limiters: applies bounds on the discrete states calculated by the update equation.
//
//  * get_xc: returns a Marray<double, 1> containing the values of the Block's continuous states.
//  * set_xc: sets the values of the continuous states, from an input Marray<double, 1> that contains
//            these values.
//
// NOTE: Block_core is just a helper class. Users must derive from the Block class defined after it:
//       declaring "class MyBlockChild : public Block<MyBlockChild>"
//       


namespace tr7
{

    namespace tr7details
    {
        class Solver;
    }


    class Block_core : public Model
    {

        friend class Flock;


    protected:

        Block_core();
        Block_core(double sample_time, solveropts solveropt = solveropts::Euler);
        Block_core(const Block_core& other);
        Block_core& operator=(const Block_core &other);


    public:

        void solver(solveropts solveropt);

        constexpr long int tick() const;
        constexpr bool started() const;
        constexpr bool is_continuous() const;

        virtual std::size_t num_cont_states() const;

        void start(double t) override;
        void step(double t) override;


        // empty-by-default functions
        virtual tr7::Marray<double, 1> xc() const;
        virtual void xc(const tr7::Marray<double, 1> &xc_);

        virtual void initialize(double t);
        virtual void outputs(double t, bool is_major_timestep);
        virtual tr7::Marray<double, 1> derivatives(double t);
        virtual void update(double t);

        virtual void cont_state_limiters(double t);
        virtual void disc_state_limiters(double t);


    private:

        virtual std::unique_ptr<Block_core> clone() const = 0;

        std::unique_ptr<tr7details::Solver> _solver;

        long int _tick{ -1 };
        bool _started{ false };
        bool _is_continuous{ false };
        std::size_t _num_cont_states{ 0 };


    };


    //
    // Block class: a template whose argument is the name of the user-defined derivation.
    //

    template<class BlockChild>
    using Block = Clonable<Block_core, BlockChild>;


}


#endif


// implementation header
#ifndef _TR7_HEADER_ONLY
#include "tr7/simengine/details/block_impl.h"
#endif
