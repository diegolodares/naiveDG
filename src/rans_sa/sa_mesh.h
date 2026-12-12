#ifndef _NAIVEDG_SA_MESH_H_
#define _NAIVEDG_SA_MESH_H_
#pragma once


#include "threed/meshes.h"
#include "rans_sa/lm_imex_method.h"
#include "rans_sa/sa_externals.h"
#include "rans_sa/sa_element.h"


//
// Defines the mesh type we have to use to solve the RANS-Spalart-Allmaras system.
//


namespace naiveDG
{
    namespace compressible_RANS
    {
        template<class GrandParentMeshType>
        class SA_mesh : public RANS_mesh<GrandParentMeshType>
        {
            //
            // Adds mesh utilities to solve the RANS-Spalart-Allmaras system:
            //
            // * state limiter for the rhonu_tilde state variable, to clip it
            //   between [0, inf). Only applicable when not using the SA_negative
            //   model extension.
            //
            // * implicit method to solve the contribution of the SA equation's
            //   (production - destruction) source term. Only used if template
            //   parameter UseIMEXmethod is true.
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

            static constexpr bool uses_SA_negative_extension = GrandParentMeshType::element_type::uses_SA_negative_extension;
            using SA_model_type = typename GrandParentMeshType::element_type::SA_model_type;

            static constexpr bool uses_IMEX_method = GrandParentMeshType::element_type::uses_IMEX_method;


            // additional bc's defined for the RANS-SA system
            template<typename External>
            using boundary_face_type = typename GrandParentMeshType::template boundary_face_type<External>;

            using sa_inflow_bc = SA_inflow<element_interface_type, GrandParentMeshType::nondimensional, thermo_type>;
            using sa_farfield_Riemann_bc = compressible_Navier_Stokes::Farfield_Riemann<element_interface_type, GrandParentMeshType::nondimensional, thermo_type, sa_inflow_bc>;


            // standard ctor, like Hexamesh's one but supplying a SA_model as first parameter
            template<typename... Args>
            SA_mesh(const SA_model_type &model_, Args&&... args) :
                SA_mesh(base_type::template get_const_ref_from_pack<bc_specification>(std::forward<Args>(args)...), model_, std::forward<Args>(args)...) {}


            // a ctor for when we want to set the wall distances from a known field "wall_distance = wdspec(x, y, z)"
            // (manusols, tests, etc)
            template<typename WallDistanceSpec, typename... Args>
            SA_mesh(const WallDistanceSpec &wdspec, const SA_model_type &model_,
                    const References &refs_, const thermo_type &thermo_,
                    Args&&... args) :
                base_type(refs_, thermo_),
                _model{ model_ }
            {
                // delayed build() since we want to pass "_model" to all of the elements as a const ref
                base_type::build(std::forward<Args>(args)..., _model);

                // after building, establish_wall_distances() from the supplied specification
                base_type::establish_wall_distances(wdspec);

            }


            /// MIERDA PARA IB (poder llamar a su "emplace_nonperiodic_boundary")
            SA_mesh(bool tag_called_by_child, const SA_model_type &model_, const References &refs_, const thermo_type &thermo_) :
                base_type(refs_, thermo_),
                _model{ model_ }
            {
                // the child type must call build() and establish_wall_distances()
                if (!tag_called_by_child) { throw std::runtime_error("BAD TAG"); }
            }
            template<typename... Args>
            void build(bool tag_called_by_child, Args&&... args)
            {
                if (!tag_called_by_child) { throw std::runtime_error("BAD TAG"); }
                base_type::build(std::forward<Args>(args)..., _model);
            }
            /////////

            void initialize(scalar t) override
            {
                base_type::initialize(t);

                if_constexpr (uses_IMEX_method) {
                    // for the IMEX
                    implicit_initialize();
                }

            }


            void step(scalar t, scalar sample_time) override
            {
                //
                // Fixed-sample-time step override. 
                //           

                if_constexpr (uses_IMEX_method) {
                    // previous operations needed by the IMEX method
                    implicit_prestep();
                }


                // take the step
                base_type::step(t, sample_time);


                if_constexpr (uses_IMEX_method) {
                    // complete the step with the implicit part of the IMEX
                    implicit_step(t, sample_time);
                }

            }

            using base_type::step; // to use the CFL step


        protected:

            void emplace_nonperiodic_boundary(const bc_description *bc_description,
                                              element_holder_type &current_element, side current_element_side) override
            {
                //
                // Emplaces the additional bc's we've defined for the RANS-SA system, or calls the base type to
                // apply the classic NS bc's
                //

                if (const auto *bif = dynamic_cast<const sa_inflow_bc_description *>(bc_description)) {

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
                else {
                    base_type::emplace_nonperiodic_boundary(bc_description, current_element, current_element_side);
                }

            }


            void push_states(state_vector_type &&x, scalar t) override
            {
                //
                // Our state limiter for this system, just forces the
                // incoming rhonu_tilde state variable to be >= 0. Only
                // applied if the SA-negative extension of the model is
                // not employed.
                //

                if_constexpr (!uses_SA_negative_extension) {
#pragma omp parallel for schedule(static)
                    for (auto count = 0; count < this->_num_states; ++count) {
                        x[count].rhonu_tilde() = std::max(x[count].rhonu_tilde(), 0.);
                    }

                }

                base_type::push_states(std::forward<state_vector_type>(x), t);

            }


        private:

            // SA model equations
            const SA_model_type _model;

            // IMEX method
            template<bool IM, typename = void>
            struct imex_method_storage {};

            template<bool IM>
            struct imex_method_storage<IM,
                                       std::void_t<std::enable_if_t<IM>>>
            {
                unsigned short int startup_counter;
                std::vector<scalar> Dstates_explicit;
                LM_IMEX_method::buffer<std::vector<scalar>, std::tuple_size<decltype(LM_IMEX_method::TVB5::u_coeffs)>::value> states_buffer;
                LM_IMEX_method::buffer<std::vector<scalar>, std::tuple_size<decltype(LM_IMEX_method::TVB5::F_coeffs)>::value - 1> explicit_buffer;
                LM_IMEX_method::buffer<std::vector<scalar>, std::tuple_size<decltype(LM_IMEX_method::TVB5::G_coeffs)>::value> implicit_buffer;

                std::vector<range> element_ranges;
#ifdef _MPI
                std::vector<range> sender_element_ranges;
#endif

            };

            imex_method_storage<uses_IMEX_method> _imex;


            template<bool IM = uses_IMEX_method,
                     typename std::enable_if_t<IM>* = nullptr>
            void implicit_initialize()
            {
                _imex.Dstates_explicit.resize(this->_num_states);
                _imex.startup_counter = 0u;

                // reset the buffers
                _imex.states_buffer.clear();
                _imex.explicit_buffer.clear();
                _imex.implicit_buffer.clear();

                // save the ranges corresponding to each element
                _imex.element_ranges.resize(this->_num_nonsender_elements);
#pragma omp parallel for schedule(runtime)
                for (auto count = 0; count < this->_num_nonsender_elements; ++count) {
                    const auto from = this->elements[count].offset();
                    _imex.element_ranges[count] = tr7::range(from,
                                                             from + this->elements[count].total_points() - 1, 1);
                }

#ifdef _MPI
                // consider also the sender elements
                _imex.sender_element_ranges.resize(this->_num_sender_elements);
#pragma omp parallel for schedule(runtime)
                for (auto count = 0; count < this->_num_sender_elements; ++count) {
                    const auto from = this->sender_elements[count].offset();
                    _imex.sender_element_ranges[count] = tr7::range(from,
                                                                    from + this->sender_elements[count].total_points() - 1, 1);
                }
#endif

            }

            template<bool IM = uses_IMEX_method,
                     typename std::enable_if_t<IM>* = nullptr>
            void implicit_prestep()
            {
                // store current rhonu_tilde, which will get overwritten by the incoming explicit_step
                _imex.states_buffer.push(this->_states.cbegin(), this->_states.cend(),
                                        [](const state_type &q) -> scalar { return q.rhonu_tilde(); });
            }

            template<bool IM = uses_IMEX_method,
                     typename std::enable_if_t<IM>* = nullptr>
            void implicit_step(scalar t, scalar sample_time)
            {
                //
                // Calls the implicit_step() of each element
                //

                (void)t;


                // form the IMEX's Dstates_explicit array
                scalar jac_factor = sample_time;
                switch (_imex.startup_counter) {
                case 5:

                    /*LM_IMEX_method::explicit_state_increment<LM_IMEX_method::BDF5>(_imex.Dstates_explicit,
                                                                                   this->_num_states, sample_time,
                                                                                   _imex.states_buffer, _imex.explicit_buffer, _imex.implicit_buffer,
                                                                                   this->_statedots, [](const state_type &q) -> scalar { return q.rhonu_tilde(); });

                    jac_factor *= LM_IMEX_method::BDF5::jac_factor;*/


                    LM_IMEX_method::explicit_state_increment<LM_IMEX_method::TVB5>(_imex.Dstates_explicit,
                                                                                   this->_num_states, sample_time,
                                                                                   _imex.states_buffer, _imex.explicit_buffer, _imex.implicit_buffer,
                                                                                   this->_statedots, [](const state_type &q) -> scalar { return q.rhonu_tilde(); });

                    jac_factor *= LM_IMEX_method::TVB5::jac_factor;

                    break;

                case 4:

                    /*LM_IMEX_method::explicit_state_increment<LM_IMEX_method::BDF4>(_imex.Dstates_explicit,
                                                                                   this->_num_states, sample_time,
                                                                                   _imex.states_buffer, _imex.explicit_buffer, _imex.implicit_buffer,
                                                                                   this->_statedots, [](const state_type &q) -> scalar { return q.rhonu_tilde(); });

                    jac_factor *= LM_IMEX_method::BDF4::jac_factor;*/


                    LM_IMEX_method::explicit_state_increment<LM_IMEX_method::TVB4>(_imex.Dstates_explicit,
                                                                                   this->_num_states, sample_time,
                                                                                   _imex.states_buffer, _imex.explicit_buffer, _imex.implicit_buffer,
                                                                                   this->_statedots, [](const state_type &q) -> scalar { return q.rhonu_tilde(); });

                    jac_factor *= LM_IMEX_method::TVB4::jac_factor;

                    ++_imex.startup_counter;
                    break;

                case 2: case 3:

                    LM_IMEX_method::explicit_state_increment<LM_IMEX_method::Adams2>(_imex.Dstates_explicit,
                                                                                     this->_num_states, sample_time,
                                                                                     _imex.states_buffer, _imex.explicit_buffer, _imex.implicit_buffer,
                                                                                     this->_statedots, [](const state_type &q) -> scalar { return q.rhonu_tilde(); });

                    jac_factor *= LM_IMEX_method::Adams2::jac_factor;

                    ++_imex.startup_counter;
                    break;

                case 1:

                    LM_IMEX_method::explicit_state_increment<LM_IMEX_method::BDF2>(_imex.Dstates_explicit,
                                                                                   this->_num_states, sample_time,
                                                                                   _imex.states_buffer, _imex.explicit_buffer, _imex.implicit_buffer,
                                                                                   this->_statedots, [](const state_type &q) -> scalar { return q.rhonu_tilde(); });

                    jac_factor *= LM_IMEX_method::BDF2::jac_factor;

                    ++_imex.startup_counter;
                    break;

                default:

                    LM_IMEX_method::explicit_state_increment<LM_IMEX_method::Implicit_Euler>(_imex.Dstates_explicit,
                                                                                             this->_num_states, sample_time,
                                                                                             _imex.states_buffer, _imex.explicit_buffer, _imex.implicit_buffer,
                                                                                             this->_statedots, [](const state_type &q) -> scalar { return q.rhonu_tilde(); });

                    jac_factor *= LM_IMEX_method::Implicit_Euler::jac_factor;

                    ++_imex.startup_counter;

                }


                // allocate the IMEX's G
                std::vector<scalar> G(this->_num_states);


                // call the implicit_step() on each element
#pragma omp parallel
                {
#pragma omp for schedule(runtime) nowait
                    for (auto count = 0; count < this->_num_nonsender_elements; ++count) {
                        const auto &r = _imex.element_ranges[count];
                        this->elements[count].implicit_step(make_view_unchecked(G, r), jac_factor, make_const_view_unchecked(_imex.Dstates_explicit, r));

                    }

#ifdef _MPI
                    // consider also the sender elements
#pragma omp for schedule(runtime)
                    for (auto count = 0; count < this->_num_sender_elements; ++count) {
                        const auto &r = _imex.sender_element_ranges[count];
                        this->sender_elements[count].implicit_step(make_view_unchecked(G, r), jac_factor, make_const_view_unchecked(_imex.Dstates_explicit, r));

                    }
#endif
                }


                // store current explicit part of drhonu_tilde/dt
                _imex.explicit_buffer.push(this->_statedots.cbegin(), this->_statedots.cend(), [](const state_type &q) -> scalar { return q.rhonu_tilde(); });

                // store G
                _imex.implicit_buffer.push(std::move(G));

            }


#ifdef _MSC_VER
            template<bool IM = uses_IMEX_method,
                     typename std::enable_if_t<!IM>* = nullptr>
            void implicit_initialize() {}

            template<bool IM = uses_IMEX_method,
                     typename std::enable_if_t<!IM>* = nullptr>
            void implicit_prestep() {}

            template<bool IM = uses_IMEX_method,
                     typename std::enable_if_t<!IM>* = nullptr>
            void implicit_step(scalar, scalar) {}
#endif

        };


    }


}


#endif

