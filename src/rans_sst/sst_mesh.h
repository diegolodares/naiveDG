#ifndef _NAIVEDG_SST_MESH_H_
#define _NAIVEDG_SST_MESH_H_
#pragma once


#include "threed/meshes.h"
#include "rans_sst/sst_externals.h"
#include "rans_sst/sst_element.h"


//
// Defines the mesh type we have to use to solve the RANS-SST system.
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        template<class GrandParentMeshType>
        class SST_mesh : public RANS_mesh<GrandParentMeshType>
        {
            //
            // Adds mesh utilities to solve the RANS-SST system:
            //
            // * manages the additional boundary conditions we've defined for the system.
            //

        public:

            using base_type = RANS_mesh<GrandParentMeshType>;
            using typename GrandParentMeshType::element_interface_type;
            using typename GrandParentMeshType::element_holder_type;
            using typename GrandParentMeshType::state_type;
            using typename GrandParentMeshType::state_vector_type;
            using typename GrandParentMeshType::thermo_type;

            using SST_model_type = typename GrandParentMeshType::element_type::SST_model_type;


            // additional bc's defined for the RANS-SST system
           /* template<typename External>
            using boundary_face_type = typename GrandParentMeshType::template boundary_face_type<External>;

            using sa_inflow_bc = SA_inflow<element_interface_type, GrandParentMeshType::nondimensional, thermo_type>;
            using sa_farfield_Riemann_bc = compressible_Navier_Stokes::Farfield_Riemann<element_interface_type, GrandParentMeshType::nondimensional, thermo_type, sa_inflow_bc>;*/


            // standard ctor, like Hexamesh's one but supplying a SA_model as first parameter
            template<typename... Args>
            SST_mesh(const SST_model_type &model_, Args&&... args) :
                SST_mesh(base_type::template get_const_ref_from_pack<bc_specification>(std::forward<Args>(args)...), model_, std::forward<Args>(args)...) {}


            // a ctor for when we want to set the wall distances from a known field "wall_distance = wdspec(x, y, z)"
            // (manusols, tests, etc)
            template<typename WallDistanceSpec, typename... Args>
            SST_mesh(const WallDistanceSpec &wdspec, const SST_model_type &model_,
                     const References &refs_, const thermo_type &thermo_,
                     Args&&... args) :
                base_type(refs_, thermo_),
                _model{ model_ }
            {
                // delayed build() since we want to pass "_model" to all of the elements as a const ref
                this->build(std::forward<Args>(args)..., _model);

                // after building, establish_wall_distances() from the supplied specification
                this->establish_wall_distances(wdspec);

            }


        protected:

            void emplace_nonperiodic_boundary(const bc_description *bc_description,
                                              element_holder_type &current_element, side current_element_side) override
            {
                //
                // Emplaces the additional bc's we've defined for the RANS-SA system, or calls the base type to
                // apply the classic NS bc's
                //

               /* if (const auto *bif = dynamic_cast<const sa_inflow_bc_description *>(bc_description)) {

                    if (const auto *bff = dynamic_cast<const sa_farfield_Riemann_bc_description *>(bif)) {
                        this->externals.emplace_back(std::make_unique<sa_farfield_Riemann_bc>(this->_thermo, this->_refs,
                            bff->nu_tilde_factor, bff->density, bff->pressure, bff->Mach, bff->aoa_deg, bff->aos_deg));

                        this->faces.emplace_back(std::make_unique<boundary_face_type<sa_farfield_Riemann_bc>>(current_element, current_element_side,
                            *this->externals.back(), this->_thermo, this->_penalty_sigma0));

                    }
                    else {
                        this->externals.emplace_back(std::make_unique<sa_inflow_bc>(this->_thermo, this->_refs,
                            bif->nu_tilde_factor, bif->density, bif->pressure, bif->Mach, bif->aoa_deg, bif->aos_deg));

                        this->faces.emplace_back(std::make_unique<boundary_face_type<sa_inflow_bc>>(current_element, current_element_side,
                            *this->externals.back(), this->_thermo, this->_penalty_sigma0));
                    }

                }
                else {*/
                    base_type::emplace_nonperiodic_boundary(bc_description, current_element, current_element_side);
                //}

            }


        private:

            // SST model equations
            const SST_model_type _model;


        };


    }


}


#endif


