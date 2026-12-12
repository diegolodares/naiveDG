#pragma once


//
// tr7::Manager implementation header, #included by "tr7/simengine/manager.h"
//


namespace tr7
{

    void Manager::insert(const model_id_type &id, model_nature type, Model *m)
    {
        _models.emplace_back(id, type, m);    
    }

    void Manager::insert(const model_id_type &id, Model *m)
    {
        // if a model is constant (sample_time = Inf or NaN, we can treat it
        // as a source)
        if (!std::isfinite(m->sample_time())) {
            insert(id, model_nature::source, m);
        }
        else {
            insert(id, model_nature::unknown, m);
        }

    }

    void Manager::insert(Model *m)
    {
        const auto index{ num_models() };
        const model_id_type name{ "model_" + std::to_string(index) };

        insert(name, m);
    }

    void Manager::remove(Model *m)
    {
        std::remove_if(_models.begin(), _models.end(), [m](const node_t &mdl) -> bool { return std::get<Model *>(mdl) == m; });
    }

    void Manager::remove(std::string name)
    {
        std::remove_if(_models.begin(), _models.end(), [name](const node_t &mdl) -> bool { return std::get<model_id_type>(mdl) == name; });
    }

    void Manager::clear()
    {
        _models.clear();
    }


    std::size_t Manager::num_models() const
    {
        return _models.size();
    }

    bool Manager::empty() const
    {
        return _models.empty();
    }


    double Manager::time() const
    {
        return _time;
    }

    long int Manager::tick() const
    {
        return _tick;
    }

    double Manager::fundamental_sample_time() const
    {
        return _fundamental_sample_time;
    }


    void Manager::play(double start_time, double stop_time)
    {
        _start_time = start_time;
        _stop_time = stop_time;

        _tick = 0;
        _time = _start_time;
        

        prestart();


        if (!_obey_insertion_order) {
            sort();
        }
        generate_sampling_pattern();


        for (auto &&m : _models) {
            std::get<Model *>(m)->prestart(_time);
            std::get<Model *>(m)->start(_time);
        }
        poststart(_time);


        while (_time <= _stop_time - _fundamental_sample_time) {
            ++_tick;

            auto hit{ _hit_pattern.cbegin() };
            for (auto &&m : _models) {
                

// Macros that specify how the _models are evaluated: the two possible schemes 
// only become different if we are simulating a multirate system (one that is 
// formed by Models with different sample times). For single-rate systems, they 
// are equivalent.
#define _PullModels_
//#define _PushModels_

#ifdef _PullModels_
                // standard way: a Model is advanced one step only when 
                // (_time + _fundamental_sample_time) = (time of the Model's previous hit) + (Model's sample time)
                // This achieves the results that are more similar to the ones we'd get if the system 
                // was single-rate
                if (_tick % *hit == 0) {
                    auto model_time{ _time - (*hit - 1) * _fundamental_sample_time };
                    std::get<Model *>(m)->prestep(model_time);
                    std::get<Model *>(m)->step(model_time);
                }

#elif defined _PushModels_
                // alternative way: a Model is advanced one step only when
                // _time = (time of the Model's previous hit) + (Model's sample time)
                // It is another valid criteria.
                if ((_tick - 1) % *hit == 0) {
                    std::get<Model *>(m)->prestep(_time);
                    std::get<Model *>(m)->step(_time);
                }

#else
                static_assert(false, "tr7::Manager::run: undefined evaluation scheme.");

#endif
                ++hit;
            }
            _time += _fundamental_sample_time;
            poststep(_time);
        }


    }

    void Manager::trim(double trim_time)
    {
        play(trim_time, trim_time);
        for (auto &&m : _models) {
            std::get<Model *>(m)->trim(trim_time);
        }

    }

    void Manager::pause()
    {
        for (auto &&m : _models) {
            std::get<Model *>(m)->pause(_time);
        }

    }

    void Manager::stop()
    {
        for (auto &&m : _models) {
            std::get<Model *>(m)->stop(_time);
        }
    }


    void Manager::set_model_nature(const model_id_type &id, model_nature nature)
    {
        for (auto &&mdl : _models) {
            if (std::get<model_id_type>(mdl) == id) {
                std::get<model_nature>(mdl) = nature;
            }
        }
    }

    void Manager::set_model_nature(Model *m, model_nature nature)
    {
        for (auto &&mdl : _models) {
            if (std::get<Model *>(mdl) == m) {
                std::get<model_nature>(mdl) = nature;
            }
        }
    }


    void Manager::obey_insertion_order(bool obey)
    {
        _obey_insertion_order = obey;
    }

    void Manager::sort()
    {
        // Establishes an execution order.
        //
        // The default execution order goes like this:
        // 
        // 1. Start with the _models that are sources (Manager::model_nature == source), in ascending order 
        //    of their sample_times.
        // 
        // 2. Start with the constant _models (those with sample_time = Inf or Nan) [std::isfinite(sample_time()) = false]
        // 
        // 3. Look for objects of Block or Flock classes that are continuous, and sort them in increasing order of
        //    their sample_times.
        //
        // 4. Sort the discrete Block_core and Flocks, and the rest of Model objects, in ascending order 
        //    of their sample_times.
        //
        // 5. End with the _models that are sinks (Manager::model_nature == sink), in ascending order 
        //    of their sample_times.
        //

        const auto less_than = [](const node_t &lhs, const node_t &rhs) -> bool {

            // Returns true if the lhs is "less_than" the rhs (goes before in execution order)

            const auto *mdl_lhs{ std::get<Model *>(lhs) };
            const auto *mdl_rhs{ std::get<Model *>(rhs) };


            // Rule (1.): put source Models at the top
            if (std::get<model_nature>(lhs) == model_nature::source && std::get<model_nature>(rhs) != model_nature::source) {
                return true;
            }
            else if (std::get<model_nature>(lhs) != model_nature::source && std::get<model_nature>(rhs) == model_nature::source) {
                return false;
            }
            else if (std::get<model_nature>(lhs) == model_nature::source && std::get<model_nature>(rhs) == model_nature::source) {
                return mdl_lhs->sample_time() < mdl_rhs->sample_time();
            }


            // Rule (5.): put sink Models at the bottom
            if (std::get<model_nature>(lhs) == model_nature::sink && std::get<model_nature>(rhs) != model_nature::sink) {
                return false;
            }
            else if (std::get<model_nature>(lhs) != model_nature::sink && std::get<model_nature>(rhs) == model_nature::sink) {
                return true;
            }
            else if (std::get<model_nature>(lhs) == model_nature::sink && std::get<model_nature>(rhs) == model_nature::sink) {
                return mdl_lhs->sample_time() < mdl_rhs->sample_time();
            }


            // Rule (2.): put constant Models at the top, after the sources
            if (!std::isfinite(mdl_lhs->sample_time()) && std::isfinite(mdl_rhs->sample_time())) {
                return true;
            }
            else if (!std::isfinite(mdl_rhs->sample_time())) {
                return false;
            }


            // check for Blocks/Flocks: both come from Block_core
            const auto *blk_lhs{ dynamic_cast<const Block_core *>(mdl_lhs) };
            const auto *blk_rhs{ dynamic_cast<const Block_core *>(mdl_rhs) };


            if (blk_lhs && blk_rhs) {

                // two Blocks/Flocks, order them by rules (2.) and (3.)
                if (blk_lhs->is_continuous() && blk_rhs->is_continuous()) {
                    return blk_lhs->sample_time() < blk_rhs->sample_time();
                }
                else if (blk_lhs->is_continuous()) {
                    return true;
                }
                else {
                    return false;
                }

            }
            else if (blk_lhs) {

                // one Block/Flock and one Model, order them by rules (2.) and (3.)
                if (blk_lhs->is_continuous()) {
                    return true;
                }
                else {
                    return blk_lhs->sample_time() < mdl_rhs->sample_time();
                }

            }
            else if (blk_rhs) {

                // one Model and one Block/Flock, order them by rules (2.) and (3.)
                if (blk_rhs->is_continuous()) {
                    return false;
                }
                else {
                    return mdl_lhs->sample_time() < blk_rhs->sample_time();
                }

            }
            else {
                // two Models, order them by rule (3.)
                return mdl_lhs->sample_time() < mdl_rhs->sample_time();
            }


        };


        std::sort(_models.begin(), _models.end(), less_than);

    }

    void Manager::generate_sampling_pattern() noexcept(false)
    {
        // Calculates fundamental sample time and hit_pattern for the simulation.
        //
        // The fundamental_sample_time of a discrete system is the
        // greatest integer divisor of the system's actual sample times. 
        // For example, suppose that a system has sample times of 0.25
        // and 0.5 second. The fundamental sample time in this case is
        // 0.25 second. Suppose, instead, the sample times are 0.5 and
        // 0.75 second. In this case, the fundamental sample time is
        // again 0.25 second.
        // https://es.mathworks.com/help/simulink/ug/managing-sample-times-in-systems.html
        //
        // The hit_pattern is a list of integers, each of them associated to 
        // a Model in the "_models" list. This number represents how
        // many fundamental sample timesteps have to elapse between 2 consecutive 
        // steps of the associated Model.
        //

        using namespace tr7;


        Marray<double, 1> sample_times(num_models());
        auto mit{ _models.begin() };
        for (auto &&s : sample_times) {
            s = std::get<Model *>(*mit)->sample_time();
            ++mit;
        }
        
        const auto tol{ 1e3 * eps };
        const auto min_sample_time{ min(sample_times) };

        auto n{ 1 };
        auto fst{ nan };
        auto found{ false };
        do {
            fst   = min_sample_time / static_cast<double>(n);
            found = all(abs((sample_times / fst) - round(sample_times / fst)) < tol);
            ++n;
            if (n > 1000) {
                // too many tries
                goto fst_error;
            }

        } while (!found);

        if (std::isfinite(fst) && fst > tol) {

            _fundamental_sample_time = fst;
            
            _hit_pattern.resize(sample_times.size());
            auto st = sample_times.cbegin();
            for (auto &&hp : _hit_pattern) {
                hp = static_cast<std::size_t>(std::floor(*st++ / _fundamental_sample_time));
            }

        }
        else {
            goto fst_error;
        }


        return;

    fst_error:
        std::runtime_error excp("tr7::Manager::generate_sampling_pattern: failed while trying to find a valid fundamental sample time.");
        std::cerr << excp.what() << std::endl;
        throw excp;


    }


    void Manager::prestart() 
    { 
        // Meant to perform any necessary operations before
        // the Models are started (file opening, etc).
    }

    void Manager::poststart(double t)
    {
        // Meant to perform any necessary operations after
        // the Models are started
        (void)t;
    }

    void Manager::poststep(double t) 
    {         
        // Meant to perform any necessary operations after
        // a fundamental sample timestep has been taken (file io, etc).
        (void)t; 
    }


}