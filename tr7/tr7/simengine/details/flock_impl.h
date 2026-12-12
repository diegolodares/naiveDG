#pragma once


//
// tr7::Flock implementation header, #included by "tr7/simengine/flock.h"
//


namespace tr7
{

    Flock::Flock(double sample_time, solveropts solveropt) : Block<Flock>(sample_time, solveropt) {}
    
    Flock::Flock(const Flock& other) : Block<Flock>(other), _num_cont_states_per_block{ other._num_cont_states_per_block }
    {
        for (const auto &blk : other._blocks) {
            insert(blk.first, *blk.second);
        }
    }

    Flock& Flock::operator=(Flock other)
    {
        Block<Flock>::operator=(other);
        std::swap(_num_cont_states_per_block, other._num_cont_states_per_block);
        std::swap(_blocks, other._blocks);

        return *this;

    }


    void Flock::insert(const Block_core &blk)
    {
        // inserts a block with a default id, "block_i"
        const auto index{ num_blocks() };
        const block_id_type name{ "block_" + std::to_string(index) };

        insert(name, blk);

    }

    void Flock::insert(const block_id_type &id, const Block_core &blk)
    {

        _blocks.insert_or_assign(id, blk.clone());

        // we use a general Flock solver instead of each Block's one, so erase it
        _blocks[id]->solver.reset(nullptr);
        _blocks[id]->sample_time(_sample_time);

    }

    void Flock::erase(const block_id_type &id)
    {
        _blocks.erase(id);
    }

    void Flock::clear()
    {
        _blocks.clear();
    }

    
    std::size_t Flock::num_blocks() const
    {
        return _blocks.size();
    }

    bool Flock::empty() const
    {
        return _blocks.empty();
    }

    std::vector<std::size_t> Flock::num_cont_states_per_block() const
    {
        if (_started) {
            return _num_cont_states_per_block;
        }
        else {
            std::vector<std::size_t> ret(num_blocks());

            auto blk_it{ _blocks.begin() };
            for (auto &&r : ret) {
                r = blk_it->second->num_cont_states();
                ++blk_it;
            }

            return ret;
        }

    }

    int Flock::num_cont_states() const
    {
        if (_started) {
            return _num_cont_states;
        }
        else {
            const auto ns{ num_cont_states_per_block() };
            return std::accumulate(ns.cbegin(), ns.cend(), 0);
        }
    }

    
    void Flock::start(double t)
    {
        _num_cont_states_per_block = num_cont_states_per_block();

        for (auto &&blk : _blocks) {
            blk.second->_num_cont_states = blk.second->num_cont_states();
            blk.second->_is_continuous   = blk.second->is_continuous();
            blk.second->_started = true;
            blk.second->_tick = 0;
        }
        
        Block::start(t);

    }

    void Flock::step(double t)
    {
        for (auto &&blk : _blocks) {
            ++blk.second->_tick;
        }

        Block::step(t);

    }

    
    tr7::Marray<double, 1> Flock::xc() const
    {
        tr7::Marray<double, 1> xc_;
        xc_.reserve(num_cont_states());

        for (const auto &blk : _blocks) {
            if (blk.second->_is_continuous) {
                xc_.push_back(blk.second->xc());
            }
        }

        return xc_;
    }

    void Flock::xc(const tr7::Marray<double, 1> &xc_)
    {
        using namespace tr7;

        std::size_t from = 0u;
        for (auto &&blk : _blocks) {
            if (blk.second->_is_continuous) {
                const auto to = from + blk.second->num_cont_states() - 1u;
                blk.second->xc(xc_(range(from, to)));
                from = to + 1u;
            }
        }
        
    }


    void Flock::initialize(double t)
    {
        for (auto &&blk : _blocks) {
            blk.second->initialize(t);
        }
    }

    tr7::Marray<double, 1> Flock::derivatives(double t)
    {
        tr7::Marray<double, 1> xcdot;
        xcdot.reserve(num_cont_states());

        for (auto &&blk : _blocks) {
            if (blk.second->_is_continuous) {
                xcdot.push_back(blk.second->derivatives(t));
            }
        }

        return xcdot;

    }

    void Flock::update(double t)
    {
        for (auto &&blk : _blocks) {
            blk.second->update(t);
        }
    }

    void Flock::cont_state_limiters(double t)
    {
        for (auto &&blk : _blocks) {
            blk.second->cont_state_limiters(t);
        }
    }

    void Flock::disc_state_limiters(double t)
    {
        for (auto &&blk : _blocks) {
            blk.second->disc_state_limiters(t);
        }
    }


    // empty-by-default functions
    void Flock::outputs(double t, bool is_major_timestep)
    {
        // One MUST override this function to perform block connections (by value).
        // Use static_cast to the actual concrete type of each block 
        // in the "_blocks" list
        //
        // Example: for a Flock with 3 Block child objects (Aerodynamics, RigidBody and ControlLaws),
        //          the "outputs" function would be like this
        //
        //            auto aerodyn{ get<Aerodynamics>("Aero") }; ---> aliases for convenience
        //            auto aircraft{ get<RigidBody>("Aircraft") };
        //            auto fcl{ get<ControlLaws>("FCL") };
        //
        //            aircraft->outputs(t, is_major_timestep)                            ---> calculate RigidBody outputs
        //            aerodyn->inputBus.alpha = aircraft->outputBus.AOA;                 ---> connect 
        //            fcl->inputBus.beta      = aircraft->outputBus.AOS;                 ---> connect 
        //            aerodyn->outputs(t, is_major_timestep);                            ---> calculate Aerodynamics model outputs
        //            fcl->outputs(t, is_major_timestep);                                ---> calculate ControlLaws model outputs
        //            aircraft->inputBus.forces_ext  = aerodyn->outputBus.drag;          ---> connect for next step
        //            aircraft->inputBus.rudder_deflection = fcl->outputBus.delta        ---> connect for next step
        //
        //
        // NOTE: one could use the following loop for a Flock of unconnected blocks:
         for (auto &&blk : _blocks) {
            blk.second->outputs(t, is_major_timestep);
         }

    }


}




