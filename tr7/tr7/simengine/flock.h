#ifndef _TR7_SIMENGINE_FLOCK_H_
#define _TR7_SIMENGINE_FLOCK_H_
//#pragma once --> NEVER!!


#include <string>
#include <unordered_map>


#include "tr7/simengine/block.h"


//
// Defines the Flock parent class. A Flock is a collection of Blocks that advance at 
// a constant fixed rate, sharing the same solver. It is the best way to get consistent 
// results when using Runge-Kutta solvers, since the Flock ensures that all Blocks are
// always synchronized at the same instant. A user-derived Flock may provide
// implementations of the following functions (see "tr7/simengine/details/flock_impl.h" 
// for more info on them):
//
//  * outputs: calculates the output equations of each Block, and performs the required
//             input-output connections between them (by value).
//


namespace tr7
{

    class Flock : public Block<Flock>
    {
    public:

        using block_id_type = std::string;
        using container_t = std::unordered_map<block_id_type, std::unique_ptr<Block_core>>;


        Flock() = default;
        Flock(double sample_time, solveropts solveropt = solveropts::Euler);
        Flock(const Flock &other);

        Flock& operator=(Flock other);
        
        void insert(const block_id_type &id, const Block_core &blk);
        void insert(const Block_core &blk);

        template<class BlockChild = Block_core>
        BlockChild* get(const block_id_type &id);

        template<class BlockChild = Block_core>
        std::vector<std::pair<block_id_type, BlockChild *>> get();

        void erase(const block_id_type &id);

        void clear();

        std::size_t num_blocks() const;
        bool empty() const;
        std::size_t num_cont_states() const override final;
        std::vector<std::size_t> num_cont_states_per_block() const;

        void start(double t) override final;
        void step(double t) override final;

        tr7::Marray<double, 1> xc() const override final;
        void xc(const tr7::Marray<double, 1> &xc_) override final;

        void initialize(double t) override final;
        tr7::Marray<double, 1> derivatives(double t) override final;
        void update(double t) override final;

        void cont_state_limiters(double t) override final;
        void disc_state_limiters(double t) override final;

        // empty-by-default methods
        virtual void outputs(double t, bool is_major_timestep);

    
    protected:

        container_t _blocks;


    private:

        std::vector<std::size_t> _num_cont_states_per_block;


    };

    template<class BlockChild>
    BlockChild* Flock::get(const block_id_type &id)
    {
        const auto it{ _blocks.find(id) };
        if (it != _blocks.end()) {
            if (auto p = dynamic_cast<BlockChild *>(it->second.get())) {
                return p;
            }
        }

        return nullptr;
    }

    template<class BlockChild>
    auto Flock::get() -> std::vector<std::pair<block_id_type, BlockChild *>>
    {
        std::vector<std::pair<block_id_type, BlockChild *>> ret;
        for (const auto &b : _blocks) {
            if (auto p = dynamic_cast<BlockChild *>(b.second.get())) {
                ret.emplace_back(b.first, p);
            }
        }

        return ret;

    }


}


#endif


// implementation header
#ifndef _TR7_HEADER_ONLY
#include "tr7/simengine/details/block_impl.h"
#endif

