#ifndef _TR7_SIMENGINE_MANAGER_H_
#define _TR7_SIMENGINE_MANAGER_H_
//#pragma once --> NEVER!!


#include <tuple>


#include "tr7/tr7math.h"
#include "tr7/simengine/model.h"
#include "tr7/simengine/block.h"


//
// Defines the Manager class. The Manager stores pointers to the collection 
// of Models that are part of the whole simulated system, evaluating them in 
// a given execution order. This execution order can be automatically deduced
// (see the sort() function) or equal to the order in which the pointers to the 
// Models where inserted (see the obey_insertion_order() function). A user-derived
// Manager may provide implementations of the following functions (see 
// "tr7/simengine/details/manager_impl.h" for more info on them):
// 
//    * sort: deduces an execution order for the implicated Models. The call to this  
//            function can be turned off if obey_insertion_order(false) is called
//            before play().
//
//  * generate_sampling_pattern: calculates the Manager's fundamental sample time and
//                               Model hit pattern (see "tr7/simengine/details/manager_impl.h").
//
//  * prestart: operations before the implicated Models are started.
//
//  * poststart: operations after the implicated Models are started.
// 
//  * poststep: operations after a fundamental timestep has been taken.
//


namespace tr7
{

    class Manager
    {
    public:

        enum class model_nature
        {
            sink,
            source,
            unknown
        };

        using model_id_type = std::string;
        using node_t = std::tuple<model_id_type, model_nature, Model *>;
        using container_t = std::vector<node_t>;


        Manager() = default;

        virtual ~Manager() = default;

        void insert(const model_id_type &id, model_nature nature, Model *m);
        void insert(const model_id_type &id, Model *m);
        void insert(Model *m);

        template<class ModelType = Model>
        ModelType* get(const model_id_type &id);

        template<class ModelType = Model>
        std::vector<std::pair<model_id_type, ModelType *>> get();

        void remove(const model_id_type &id);
        void remove(Model *m);

        void clear();

        std::size_t num_models() const;
        bool empty() const;

        double time() const;
        long int tick() const;
        double fundamental_sample_time() const;

        void play(double start_time = 0., double stop_time = Inf);
        void trim(double trim_time = 0.);
        void pause();
        void stop();

        void set_model_nature(const model_id_type &id, model_nature nature);
        void set_model_nature(Model *m, model_nature nature);

        void obey_insertion_order(bool obey = true);

        // empty-by-default methods
        virtual void prestart();
        virtual void poststart(double t);
        virtual void poststep(double t);


    protected:

        double _start_time{ 0. };
        double _stop_time{ inf };
        double _time{ 0. };
        long int _tick{ -1 };

        double _fundamental_sample_time{ inf };
        std::vector<std::size_t> _hit_pattern;
        
        container_t _models;


    private:

        virtual void sort();
        virtual void generate_sampling_pattern() noexcept(false);

        bool _obey_insertion_order{ false };


    };

    template<class ModelType>
    ModelType* Manager::get(const model_id_type &name)
    {
        // get the first encountered Model derivation of a certain type 
        // that has a certain name
        for (const auto &m : _models) {
            if (auto ptr = dynamic_cast<ModelType *>(std::get<Model *>(m))) {
                if (std::get<model_id_type>(m) == name) {
                    return ptr;
                }
            }
        }
        return nullptr;
    }

    template<class ModelType>
    std::vector<std::pair<model_id_type, ModelType *>> Manager::get()
    {
        // get all the Model derivations of a certain type
        std::vector<std::pair<model_id_type, ModelType *>> ret;
        for (const auto &m : _models) {
            if (auto ptr = dynamic_cast<ModelType *>(std::get<Model *>(m))) {
                ret.emplace_back(std::get<0>(m), ptr);
            }
        }

        return ret;

    }


}



#endif


// implementation header
#ifndef _TR7_HEADER_ONLY
#include "tr7/simengine/details/manager_impl.h"
#endif
