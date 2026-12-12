#ifndef _NAIVEDG_MESH_COMPONENT_H_
#define _NAIVEDG_MESH_COMPONENT_H_
#pragma once


#include "env.h"


//
// Defines the Mesh_component type, which serves as a base class for all
// the entities that form an active part of a mesh (elements, faces, bc's).
//


namespace naiveDG
{
    class Mesh_component
    {
        //
        // Represents a basic component of a Mesh, serves as base class for
        // elements, edges and externals (bc's).
        //

    public:

        // simulation functions
        virtual void initialize(scalar t) = 0;
        virtual void state(scalar t) = 0;
        virtual void outputs(scalar t) = 0;
        virtual void resize() = 0;


        virtual ~Mesh_component() = default;

        template<class Child>
        const Child& get_as() const
        {
            //// unsafe version
            //return static_cast<const Child &>(*this);

            // safe version
            if (const auto *p = dynamic_cast<const Child *>(this)) {
                return *p;
            }
            else {
                std::runtime_error excp("naiveDG::Mesh_component::get_as: invalid cast to child type.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }

        template<class Child>
        Child& get_as() { return const_cast<Child &>(static_cast<const Mesh_component *>(this)->get_as<Child>()); }


#ifdef _DEBUG
        // being able to easily distinguish between components
        // is really useful when debugging
        using id_type = std::size_t;

        const auto& id() const { return _id; }
        void id(id_type id_) { _id = id_; }

    private:

        id_type _id;
#endif

    };


}


#endif
