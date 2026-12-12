#ifndef _NAIVEDG_MESH_INTEGRALS_HELPER_H_
#define _NAIVEDG_MESH_INTEGRALS_HELPER_H_
#pragma once


#include "references.h"
#include "threed/geometry.h"


//
// Defines the Mesh_integrals_helper class, a collection of static functions
// that can be used to perform volume integrals on the elements of a mesh,
// and surface integrals across the elements/faces/externals that lay at
// its non-periodic boundaries. Used for monitorization.
//


namespace naiveDG
{
    template<class Mesh>
    struct Mesh_integrals_helper
    {
        //
        // Contains static functions to perform mesh reductions across its volume & non-periodic boundaries.
        //

        // inner types
        using state_type = typename Mesh::state_type;
        using element_interface_type = typename Mesh::element_interface_type;
        using face_interface_type = typename Mesh::face_interface_type;
        using external_interface_type = typename Mesh::external_interface_type;
        using thermo_type = typename Mesh::thermo_type;

        static constexpr bool nondimensional = Mesh::nondimensional;


        //
        // Volume integrals, to be used as inputs to a mesh object's domain_volumetric_reduction()
        //

        static scalar volume_integral(const element_interface_type &element)
        {
            //
            // Calculates the volume of an element.
            //

            scalar vol{ 0. };

            const auto &inv_jac = element.inv_jacobians();
            const auto &N = element.interp_x().num_points();
            const auto &M = element.interp_y().num_points();
            const auto &R = element.interp_z().num_points();

            for (auto k = 0u; k < R; ++k) {
                const auto &wz = element.interp_z().weights()[k];

                for (auto j = 0u; j < M; ++j) {
                    const auto &wy = element.interp_y().weights()[j];

                    for (auto i = 0u; i < N; ++i) {
                        const auto &wx = element.interp_x().weights()[i];
                        const auto ijk = i + N * (j + M * k);

                        vol += wx * wy * wz / inv_jac[ijk];

                    }
                }
            }

            return vol;

        };

        static state_type state_integral(const element_interface_type &element)
        {
            //
            // Calculates the integral of the state within an element.
            //

            state_type q{ 0. };

            const auto &states = element.states();
            const auto &inv_jac = element.inv_jacobians();
            const auto &N = element.interp_x().num_points();
            const auto &M = element.interp_y().num_points();
            const auto &R = element.interp_z().num_points();

            for (auto k = 0u; k < R; ++k) {
                const auto &wz = element.interp_z().weights()[k];

                for (auto j = 0u; j < M; ++j) {
                    const auto &wy = element.interp_y().weights()[j];

                    for (auto i = 0u; i < N; ++i) {
                        const auto &wx = element.interp_x().weights()[i];
                        const auto ijk = i + N * (j + M * k);

                        q += (wx * wy * wz / inv_jac[ijk]) * states[ijk];

                    }
                }
            }

            return q;

        };

        static scalar kinetic_energy_integral(const element_interface_type &element)
        {
            //
            // Calculates the integral of the kinetic energy within an element.
            //

            scalar K{ 0. };

            const auto &states = element.states();
            const auto &inv_jac = element.inv_jacobians();
            const auto &N = element.interp_x().num_points();
            const auto &M = element.interp_y().num_points();
            const auto &R = element.interp_z().num_points();

            for (auto k = 0u; k < R; ++k) {
                const auto &wz = element.interp_z().weights()[k];

                for (auto j = 0u; j < M; ++j) {
                    const auto &wy = element.interp_y().weights()[j];

                    for (auto i = 0u; i < N; ++i) {
                        const auto &wx = element.interp_x().weights()[i];
                        const auto ijk = i + N * (j + M * k);

                        // interpolated state
                        const auto &q = states[ijk];

                        K += 0.5 * (q.rhou() * q.rhou() + q.rhov() * q.rhov() + q.rhow() * q.rhow()) / (q.rho() * inv_jac[ijk]) * wx * wy * wz;

                    }
                }
            }

            return K;

        };

#ifdef ENTROPY_STABILITY_ANALYSIS
        // only active for entropy stability analysis
        template<typename StateType, typename EntropyVariablesType>
        static constexpr scalar mathematical_entropy_growth(const StateType &qdot, EntropyVariablesType w)
        {
            //
            // Returns the mathematical entropy growth dS /dt = dS/dq * qdot, where dS / dq is equal
            // to the "entropy variables", a.k.a "w".
            //

            // static checks
            static_assert(std::is_same<typename StateType::base_type, typename EntropyVariablesType::base_type>::value,
                          "naiveDG::Mesh_integrals_helper::mathematical_entropy_growth:"
                          " the state and \"entropy variables\" vectors are of different types.");


            // we need to eliminate Pirozzoli's temperature component
            if_constexpr (is_Pirozzoli_entropy_vector_or_gradient<EntropyVariablesType>::value) {
                w.T() = 0.;
            }


            // dS / dt =
            return dot(w, qdot);

        }

        template<typename StateType, typename EntropyVariablesType, typename GradientType, typename FluxType>
        static constexpr scalar mathematical_entropy_destruction(EntropyVariablesType w, GradientType g,
                                                                 const StateType &source_term, const FluxType &diff_flux)
        {
            //
            // Returns the mathematical entropy destruction D = -dot(grad(w), diffusion_flux) - dot(w, source_term).
            //

            // static checks
            static_assert(std::is_same<typename StateType::base_type, typename EntropyVariablesType::base_type>::value,
                          "naiveDG::Mesh_integrals_helper::mathematical_entropy_destruction:"
                          " the state and \"entropy variables\" vectors are of different types.");
            static_assert(std::is_same<typename GradientType::base_type, FluxType>::value,
                          "naiveDG::Mesh_integrals_helper::mathematical_entropy_destruction:"
                          " the diffusion flux and gradient matrices are of different types.");


            // we need to eliminate Pirozzoli's temperature component
            if_constexpr (is_Pirozzoli_entropy_vector_or_gradient<EntropyVariablesType>::value) {
                w.T() = 0.;
            }
            if_constexpr (is_Pirozzoli_entropy_vector_or_gradient<GradientType>::value) {
                g.dT_dx() = 0.; g.dT_dy() = 0.; g.dT_dz() = 0.;
            }


            // D =
            return -dot(g, diff_flux) - dot(w, source_term);

        }


        template<typename EntropyQuantityAtPointFun>
        static scalar mathematical_entropy_quantity_integral(EntropyQuantityAtPointFun fun,
                                                             const element_interface_type &element, const thermo_type &thermo)
        {
            //
            // Traverses an element and calls fun() on each point, calculating the
            // integral of its return value. Call this function to calculate the
            // "entropy_balance", "entropy_growth", or "entropy_destruction" integrals.
            //
            // The time derivative of the mathematical entropy S (i.e., the "entropy_growth")
            // is equal to
            //
            //                dS / dt = dS / dq * qdot,
            //
            // where dS / dq is equal to the "entropy variables", or "w", (i.e., what naiveDG calls
            // "output_state_type"). If "w" is a Chandrasekar entropy vector, then the "entropy_growth"
            // plus the "entropy_destruction"
            //
            //       volume_integral(dS / dt + D) =
            //           volume_integral(dS / dt - dot(grad(w), diffusion_flux) - dot(w, source_term)),
            //
            // where the diffusion_flux is linear in grad(w) and can be written as -B * grad(w),
            // should be ZERO (with a CENTRAL Riemann solver), with S being the actual physical
            // entropy, i.e., S = -rho * s / (gamma - 1). This subtraction is what we'll call the
            // "entropy_balance", and we can use it to test our implementations of schemes based
            // on Chandrashekar's entropy variables.
            //
            // On the other hand, if "w" contains Pirozzoli's entropy variables, and we use the central
            // Riemann solver, the "entropy balance" should be equal to minus an "extra pressure work"
            // (introduced by the inviscid flux) instead of zero
            //
            //            volume_integral(dS / dt + D) = -volume_and_surface_integral(W_p),
            //
            // where S now represents the kinetic energy.
            //
            // VERY IMPORTANT NOTE: remember that before calculating any of these things, the
            // "qdot" MUST BE CORRECTLY UPDATED.
            //

            scalar entropy_quantity{ 0. };

            const auto &statedots = element.statedots();
            const auto &states = element.states();
            const auto &grads = element.gradients();
            const auto &allsources = element.allsources();
            const auto &inv_jac = element.inv_jacobians();
            const auto &N = element.interp_x().num_points();
            const auto &M = element.interp_y().num_points();
            const auto &R = element.interp_z().num_points();

            for (auto k = 0u; k < R; ++k) {
                const auto &wz = element.interp_z().weights()[k];

                for (auto j = 0u; j < M; ++j) {
                    const auto &wy = element.interp_y().weights()[j];

                    for (auto i = 0u; i < N; ++i) {
                        const auto &wx = element.interp_x().weights()[i];
                        const auto ijk = i + N * (j + M * k);

                        const auto &qdot = statedots[ijk];
                        const auto &q = states[ijk];
                        const auto &g = grads[ijk];
                        const auto &source_term = allsources[ijk];

                        const auto w = typename element_interface_type::output_state_type(q, thermo);
                        const auto mu_and_kappa = element.total_viscosity_and_conductivity(ijk, q, g);
                        const auto diff_flux = element.diffusion_flux(ijk, q, g, mu_and_kappa, 0.);

                        entropy_quantity += wx * wy * wz * fun(qdot, w, g, source_term, diff_flux) / inv_jac[ijk];

                    }

                }

            }

            return entropy_quantity;

        }


        static scalar mathematical_entropy_growth_integral(const element_interface_type &element, const thermo_type &thermo)
        {
            return mathematical_entropy_quantity_integral([](const auto &qdot, const auto &w, const auto &, const auto &, const auto &)
                                                          {
                                                              return mathematical_entropy_growth(qdot, w);
                                                          },
                                                          element, thermo);

        }

        static scalar mathematical_entropy_destruction_integral(const element_interface_type &element, const thermo_type &thermo)
        {
            return mathematical_entropy_quantity_integral([](const auto &, const auto &w, const auto &g, const auto &source_term, const auto &diff_flux)
                                                          {
                                                              return mathematical_entropy_destruction(w, g, source_term, diff_flux);
                                                          },
                                                          element, thermo);

        }

        static scalar mathematical_entropy_balance_integral(const element_interface_type &element, const thermo_type &thermo)
        {
            return mathematical_entropy_quantity_integral([](const auto &qdot, const auto &w, const auto &g, const auto &source_term, const auto &diff_flux)
                                                          {
                                                              return mathematical_entropy_growth(qdot, w) + mathematical_entropy_destruction(w, g, source_term, diff_flux);
                                                          },
                                                          element, thermo);
        }


        static scalar mathematical_extra_pressure_work_integral(const element_interface_type &element, const thermo_type &thermo)
        {
            //
            // Calculates the "W_p" term that completes the entropy balance
            // formula when working with Pirozzoli's entropy variables, i.e.
            //
            //            volume_integral(dS / dt + D) = -volume_and_surface_integral(W_p),
            //
            // For a single element, this term is equal to
            //
            //    W_p = volume_integral(dot(vel, D(p))) +
            //        0.5 * surface_integral_on_interior_faces(average(vel_normal) * jump(p)),
            //
            // (the "0.5" factor exists so that we only account for interior faces
            // once when adding W_p accross the whole mesh, with the downside that
            // we're going to duplicate operations). Operator D(p) is the discrete
            // two-point divergence applied to the scalar pressure variable, in the
            // reference element coordinates.
            //
            // NOTE: I suppose that the optimal way to calculate W_p for the whole mesh
            // would be by posing its formula as a "strong form", using
            // "jump(a * b) - jump(a) * average(b) = average(a) * jump(b)",
            // then traverse all the mesh's elements using D_sharp on their volumetric
            // (vel * p), and finally traverse all the mesh's faces to add the "numerical"
            // component (which will have mixed products between the neighbouring elements'
            // interface pressures and normal speeds). On the other hand, given that
            // calculating W_p is just an academic curiosity, and for simplicity & compatibility
            // with all of the previous code I have, I prefer to have W_p calculated entirely
            // with a simple element traversal (calling the mesh's "domain_volumetric_reduction"
            // member function), duplicating operations on the common inner faces.
            //

            // get the differentiation matrices at the element's nodes, in the three directions,
            // we'll calculate them every time like a psycopath would do...
            const auto D_x = element.interp_x().interpolant().D();
            const auto D_y = element.interp_y().interpolant().D();
            const auto D_z = element.interp_z().interpolant().D();


            // volume contribution to W_p
            const auto &states = element.states();
            const auto &contrabasis = element.contravariant_basis();
            const auto &N = element.interp_x().num_points();
            const auto &M = element.interp_y().num_points();
            const auto &R = element.interp_z().num_points();

            scalar W_p_volume{ 0. };
            for (auto k = 0u; k < R; ++k) {
                const auto kNM = k * N * M;

                const auto &wz = element.interp_z().weights()[k];

                for (auto j = 0u; j < M; ++j) {
                    const auto jN = j * N;
                    const auto jk = jN + kNM;

                    const auto &wy = element.interp_y().weights()[j];

                    for (auto i = 0u; i < N; ++i) {
                        const auto ij = i + jN;
                        const auto ik = i + kNM;
                        const auto ijk = ij + kNM;

                        const auto &wx = element.interp_x().weights()[i];

                        const auto &Ja_x = std::get<0>(contrabasis[ijk]);
                        const auto &Ja_y = std::get<1>(contrabasis[ijk]);
                        const auto &Ja_z = std::get<2>(contrabasis[ijk]);

                        const auto &q = states[ijk];
                        const auto p = thermo.pressure(q);

                        // numerical two-point divergence of the pressure: naive implementation
                        auto Dp_divJ = Vector3d{ 0., 0., 0. };
                        for (auto m = 0u; m < N; ++m) {
                            const auto mjk = m + jk;
                            const auto p_avg = 0.5 * (p + thermo.pressure(states[mjk]));
                            const auto Ja_x_avg = 0.5 * (Ja_x + std::get<0>(contrabasis[mjk]));

                            Dp_divJ += (D_x[i + N * m] * p_avg) * Ja_x_avg;

                        }
                        for (auto m = 0u; m < M; ++m) {
                            const auto imk = ik + m * N;
                            const auto p_avg = 0.5 * (p + thermo.pressure(states[imk]));
                            const auto Ja_y_avg = 0.5 * (Ja_y + std::get<1>(contrabasis[imk]));

                            Dp_divJ += (D_y[j + M * m] * p_avg) * Ja_y_avg;

                        }
                        for (auto m = 0u; m < R; ++m) {
                            const auto ijm = ij + m * N * M;
                            const auto p_avg = 0.5 * (p + thermo.pressure(states[ijm]));
                            const auto Ja_z_avg = 0.5 * (Ja_z + std::get<2>(contrabasis[ijm]));

                            Dp_divJ += (D_z[k + R * m] * p_avg) * Ja_z_avg;

                        }
                        Dp_divJ *= 2.;

                        const auto vel = Vector3d{ thermo.velocity_x(q),
                                                   thermo.velocity_y(q),
                                                   thermo.velocity_z(q) };

                        W_p_volume += wx * wy * wz * dot(vel, Dp_divJ);

                    }

                }

            }


            // inner faces' contribution to W_p
#ifdef _MPI
            std::runtime_error excp("naiveDG::Mesh_integrals_helper::mathematical_extra_pressure_work_integral:"
                                    " this piece of code won't work with MPI.");
            std::cerr << excp.what() << std::endl;
            throw excp;
#endif
            scalar W_p_faces{ 0. };
            for (auto my_side : side_enumeration) {
                const auto &neighinfo = element.neighbours()[my_side];
                const auto neighbouring_element = neighinfo.element_handle;

                if (neighbouring_element) { // boundary elements have nullptr neighbours
                    if (neighinfo.i_am_transposed || neighinfo.i_am_reversed_along_x || neighinfo.i_am_reversed_along_y) {
                        std::runtime_error excp("naiveDG::Mesh_integrals_helper::mathematical_extra_pressure_work_integral:"
                                                " this piece of code only works with conforming faces in which both neighbouring"
                                                " elements share the face's orientation.");
                        std::cerr << excp.what() << std::endl;
                        throw excp;
                    }

                    const auto face = neighinfo.face_handle;
                    const auto &normal_tan1_tan2 = face->normal_tan1_tan2(&element);
                    const auto &absJa = face->scales(&element);
                    const auto interps = element.interp(my_side);
                    const auto &interp_xf = std::get<0>(interps);
                    const auto &interp_yf = std::get<1>(interps);
                    const auto &Mf = interp_yf.num_points();
                    const auto &Nf = interp_xf.num_points();
                    const auto &my_side_states = element.sides(my_side).states;
                    const auto &neigh_side_states = neighbouring_element->sides(neighinfo.side_of_the_neighbouring_element).states;

                    for (auto j = 0u; j < Mf; ++j) {
                        const auto &wyf = interp_yf.weights()[j];

                        for (auto i = 0u; i < Nf; ++i) {
                            const auto ij = i + Nf * j;
                            const auto &wxf = interp_xf.weights()[i];
                            const auto &n = std::get<0>(normal_tan1_tan2[ij]);
                            const auto &q_me = my_side_states[ij];
                            const auto &q_neigh = neigh_side_states[ij];

                            const auto p_me = thermo.pressure(q_me);
                            const auto vn_me = dot(n, Vector3d{ thermo.velocity_x(q_me),
                                                                thermo.velocity_y(q_me),
                                                                thermo.velocity_z(q_me) });

                            const auto p_neigh = thermo.pressure(q_neigh);
                            const auto vn_neigh = dot(n, Vector3d{ thermo.velocity_x(q_neigh),
                                                                   thermo.velocity_y(q_neigh),
                                                                   thermo.velocity_z(q_neigh) });

                            const auto i_am_minus = neighinfo.plane_of_the_neighbouring_face == plane::minus ? 1. : -1.;
                            const auto p_jump = i_am_minus * (p_neigh - p_me);
                            const auto vn_avg = 0.5 * (vn_me + vn_neigh);

                            W_p_faces += absJa[ij] * wxf * wyf * (vn_avg * p_jump);

                        }
                    }

                }

            }


            // W_p =
            return W_p_volume + 0.5 * W_p_faces;

        }

        static scalar mathematical_entropy_balance_plus_extra_pressure_work_integral(const element_interface_type &element, const thermo_type &thermo)
        {
            return mathematical_entropy_balance_integral(element, thermo) + mathematical_extra_pressure_work_integral(element, thermo);
        }

#endif

        //
        // Surface integrals, to be used as input to a mesh object's domain_boundary_reduction()
        //

        static scalar surface_integral(const element_interface_type &element, side side_of_element,
                                       const face_interface_type &face,
                                       const external_interface_type &external)
        {
            //
            // Calculates the surface area of an element's side.
            //

            (void)external;

            scalar surf{ 0. };

            // NOTE: strictly speaking, normals and scales have the face's orientation,
            // which in the case of a boundary is the same as the inner
            // element's orientation (see Boundary_face). States, diffusion
            // fluxes and quadrature weights have the inner element's orientation.
            const auto &absJa = face.scales(&element);
            const auto interps = element.interp(side_of_element);
            const auto &interp_xf = std::get<0>(interps);
            const auto &interp_yf = std::get<1>(interps);
            const auto &Mf = interp_yf.num_points();
            const auto &Nf = interp_xf.num_points();

            for (auto j = 0u; j < Mf; ++j) {
                const auto &wyf = interp_yf.weights()[j];

                for (auto i = 0u; i < Nf; ++i) {
                    const auto &wxf = interp_xf.weights()[i];
                    const auto ij = i + Nf * j;

                    surf += absJa[ij] * wxf * wyf;

                }
            }

            return surf;

        };

        static scalar mass_flow_integral(const element_interface_type &element, side side_of_element,
                                         const face_interface_type &face,
                                         const external_interface_type &external)
        {
            //
            // Calculates the total mass flow accross an element's side.
            //

            (void)external;

            scalar mflow{ 0. };

            // NOTE: strictly speaking, normals and scales have the face's orientation,
            // which in the case of a boundary is the same as the inner
            // element's orientation (see Boundary_face). States, diffusion
            // fluxes and quadrature weights have the inner element's orientation.
            const auto &side_states = element.sides(side_of_element).states;
            const auto &normal_tan1_tan2 = face.normal_tan1_tan2(&element);
            const auto &absJa = face.scales(&element);
            const auto interps = element.interp(side_of_element);
            const auto &interp_xf = std::get<0>(interps);
            const auto &interp_yf = std::get<1>(interps);
            const auto &Mf = interp_yf.num_points();
            const auto &Nf = interp_xf.num_points();

            for (auto j = 0u; j < Mf; ++j) {
                const auto &wyf = interp_yf.weights()[j];

                for (auto i = 0u; i < Nf; ++i) {
                    const auto &wxf = interp_xf.weights()[i];
                    const auto ij = i + Nf * j;

                    const auto &n = std::get<0>(normal_tan1_tan2[ij]);

                    // interpolated state
                    const auto &q = side_states[ij];

                    mflow += absJa[ij] * wxf * wyf * (q.rhou() * n.x() + q.rhov() * n.y() + q.rhow() * n.z());

                }
            }

            return mflow;

        };

        static scalar velocity_flow_integral(const element_interface_type &element, side side_of_element,
                                             const face_interface_type &face,
                                             const external_interface_type &external)
        {
            //
            // Calculates the total velocity flow accross an element's side.
            //

            (void)external;

            scalar vflow{ 0. };

            // NOTE: strictly speaking, normals and scales have the face's orientation,
            // which in the case of a boundary is the same as the inner
            // element's orientation (see Boundary_face). States, diffusion
            // fluxes and quadrature weights have the inner element's orientation.
            const auto &side_states = element.sides(side_of_element).states;
            const auto &normal_tan1_tan2 = face.normal_tan1_tan2(&element);
            const auto &absJa = face.scales(&element);
            const auto interps = element.interp(side_of_element);
            const auto &interp_xf = std::get<0>(interps);
            const auto &interp_yf = std::get<1>(interps);
            const auto &Mf = interp_yf.num_points();
            const auto &Nf = interp_xf.num_points();

            for (auto j = 0u; j < Mf; ++j) {
                const auto &wyf = interp_yf.weights()[j];

                for (auto i = 0u; i < Nf; ++i) {
                    const auto &wxf = interp_xf.weights()[i];
                    const auto ij = i + Nf * j;

                    const auto &n = std::get<0>(normal_tan1_tan2[ij]);

                    // interpolated state
                    const auto &q = side_states[ij];

                    vflow += absJa[ij] * wxf * wyf * (q.rhou() * n.x() + q.rhov() * n.y() + q.rhow() * n.z()) / q.rho();

                }
            }

            return vflow;

        };

        static Vector3d force_integral(const element_interface_type &element, side side_of_element,
                                       const face_interface_type &face,
                                       const external_interface_type &external,
                                       const thermo_type &thermo)
        {
            //
            // Calculates the total force exerted accross an element's side.
            //

            (void)external;

            Vector3d force{ 0. };

            // NOTE: strictly speaking, normals and scales have the face's orientation,
            // which in the case of a boundary is the same as the inner
            // element's orientation (see Boundary_face). States, diffusion
            // fluxes and quadrature weights have the inner element's orientation.
            const auto &side_states = element.sides(side_of_element).states;
            const auto &side_diffusions = element.sides(side_of_element).diffusion_fluxes;
            const auto &normal_tan1_tan2 = face.normal_tan1_tan2(&element);
            const auto &absJa = face.scales(&element);

            const auto interps = element.interp(side_of_element);
            const auto &interp_xf = std::get<0>(interps);
            const auto &interp_yf = std::get<1>(interps);
            const auto &Mf = interp_yf.num_points();
            const auto &Nf = interp_xf.num_points();

            for (auto j = 0u; j < Mf; ++j) {
                const auto &wyf = interp_yf.weights()[j];

                for (auto i = 0u; i < Nf; ++i) {
                    const auto &wxf = interp_xf.weights()[i];
                    const auto ij = i + Nf * j;

                    const auto &n = std::get<0>(normal_tan1_tan2[ij]);

                    // pressure from the interpolated state
                    const auto p = thermo.pressure(side_states[ij]);

                    // tau from the interpolated diffusion flux
                    const auto &minus_tau_xx = side_diffusions[ij](1, 0);
                    const auto &minus_tau_xy = side_diffusions[ij](1, 1);
                    const auto &minus_tau_xz = side_diffusions[ij](1, 2);
                    const auto &minus_tau_yy = side_diffusions[ij](2, 1);
                    const auto &minus_tau_yz = side_diffusions[ij](2, 2);
                    const auto &minus_tau_zz = side_diffusions[ij](3, 2);

                    // force = -p * n_ext + tau * n_ext, where n_ext is == n_body, which is = -n_element
                    const auto f = p * n + Vector3d{ minus_tau_xx * n.x() + minus_tau_xy * n.y() + minus_tau_xz * n.z(),
                                                     minus_tau_xy * n.x() + minus_tau_yy * n.y() + minus_tau_yz * n.z(),
                                                     minus_tau_xz * n.x() + minus_tau_yz * n.y() + minus_tau_zz * n.z() };

                    force += (absJa[ij] * wxf * wyf) * f;
                }
            }

            return force;

        }

        static Vector3d pressure_force_integral(const element_interface_type &element, side side_of_element,
                                                const face_interface_type &face,
                                                const external_interface_type &external,
                                                const thermo_type &thermo)
        {
            //
            // Calculates the pressure force exerted accross an element's side.
            //

            (void)external;

            Vector3d pforce{ 0. };

            // NOTE: strictly speaking, normals and scales have the face's orientation,
            // which in the case of a boundary is the same as the inner
            // element's orientation (see Boundary_face). States, diffusion
            // fluxes and quadrature weights have the inner element's orientation.
            const auto &side_states = element.sides(side_of_element).states;
            const auto &normal_tan1_tan2 = face.normal_tan1_tan2(&element);
            const auto &absJa = face.scales(&element);
            const auto interps = element.interp(side_of_element);
            const auto &interp_xf = std::get<0>(interps);
            const auto &interp_yf = std::get<1>(interps);
            const auto &Mf = interp_yf.num_points();
            const auto &Nf = interp_xf.num_points();

            for (auto j = 0u; j < Mf; ++j) {
                const auto &wyf = interp_yf.weights()[j];

                for (auto i = 0u; i < Nf; ++i) {
                    const auto &wxf = interp_xf.weights()[i];
                    const auto ij = i + Nf * j;

                    const auto &n = std::get<0>(normal_tan1_tan2[ij]);

                    // pressure from the interpolated state
                    const auto p = thermo.pressure(side_states[ij]);

                    // force = -p * n_ext, where n_ext is == n_body, which is = -n_element
                    const auto f = p * n;

                    pforce += (absJa[ij] * wxf * wyf) * f;
                }
            }

            return pforce;

        }

        static Vector3d viscous_force_integral(const element_interface_type &element, side side_of_element,
                                               const face_interface_type &face,
                                               const external_interface_type &external)
        {
            //
            // Calculates the viscous force exerted accross an element's side.
            //

            (void)external;

            Vector3d vforce{ 0. };

            // NOTE: strictly speaking, normals and scales have the face's orientation,
            // which in the case of a boundary is the same as the inner
            // element's orientation (see Boundary_face). States, diffusion
            // fluxes and quadrature weights have the inner element's orientation.
            const auto &side_diffusions = element.sides(side_of_element).diffusion_fluxes;
            const auto &normal_tan1_tan2 = face.normal_tan1_tan2(&element);
            const auto &absJa = face.scales(&element);
            const auto interps = element.interp(side_of_element);
            const auto &interp_xf = std::get<0>(interps);
            const auto &interp_yf = std::get<1>(interps);
            const auto &Mf = interp_yf.num_points();
            const auto &Nf = interp_xf.num_points();

            for (auto j = 0u; j < Mf; ++j) {
                const auto &wyf = interp_yf.weights()[j];

                for (auto i = 0u; i < Nf; ++i) {
                    const auto &wxf = interp_xf.weights()[i];
                    const auto ij = i + Nf * j;

                    const auto &n = std::get<0>(normal_tan1_tan2[ij]);

                    // tau from the interpolated diffusion flux
                    const auto &minus_tau_xx = side_diffusions[ij](1, 0);
                    const auto &minus_tau_xy = side_diffusions[ij](1, 1);
                    const auto &minus_tau_xz = side_diffusions[ij](1, 2);
                    const auto &minus_tau_yy = side_diffusions[ij](2, 1);
                    const auto &minus_tau_yz = side_diffusions[ij](2, 2);
                    const auto &minus_tau_zz = side_diffusions[ij](3, 2);

                    // force = tau * n_ext, where n_ext is == n_body, which is = -n_element.
                    const auto f = Vector3d{ minus_tau_xx * n.x() + minus_tau_xy * n.y() + minus_tau_xz * n.z(),
                                             minus_tau_xy * n.x() + minus_tau_yy * n.y() + minus_tau_yz * n.z(),
                                             minus_tau_xz * n.x() + minus_tau_yz * n.y() + minus_tau_zz * n.z() };

                    vforce += (absJa[ij] * wxf * wyf) * f;

                }
            }

            return vforce;

        }


        static Vector3d ib_steady_force_integral(const element_interface_type &element, side side_of_element,
                                                 const face_interface_type &face,
                                                 const external_interface_type &external,
                                                 const thermo_type &thermo)
        {
            //
            // Calculates the total force exerted accross an immersed boundary, this formula
            // is only strictly valid in steady-state conditions.
            //

            Vector3d force{ 0. };

            // NOTE: strictly speaking, normals and scales have the face's orientation,
            // which in the case of a boundary is the same as the inner
            // element's orientation (see Boundary_face). States, diffusion
            // fluxes and quadrature weights have the inner element's orientation.
            const auto &side_states_in = element.sides(side_of_element).states;
            const auto &side_diffusions_in = element.sides(side_of_element).diffusion_fluxes;

            const auto &side_states_out = external.side().states;
            const auto &side_diffusions_out = external.side().diffusion_fluxes;

            const auto &normal_tan1_tan2 = face.normal_tan1_tan2(&element);
            const auto &absJa = face.scales(&element);

            const auto interps = element.interp(side_of_element);
            const auto &interp_xf = std::get<0>(interps);
            const auto &interp_yf = std::get<1>(interps);
            const auto &Mf = interp_yf.num_points();
            const auto &Nf = interp_xf.num_points();

            for (auto j = 0u; j < Mf; ++j) {
                const auto &wyf = interp_yf.weights()[j];

                for (auto i = 0u; i < Nf; ++i) {
                    const auto &wxf = interp_xf.weights()[i];
                    const auto ij = i + Nf * j;

                    const auto &n = std::get<0>(normal_tan1_tan2[ij]);

                    const decltype(side_states_in[ij]) q_mid = 0.5 * (side_states_in[ij] + side_states_out[ij]);

                    // pressure from the interpolated state
                    const auto p_mid = thermo.pressure(q_mid);

                    // tau from the interpolated diffusion flux
                    const auto minus_tau_xx_mid = 0.5 * (side_diffusions_in[ij](1, 0) + side_diffusions_out[ij](1, 0));
                    const auto minus_tau_xy_mid = 0.5 * (side_diffusions_in[ij](1, 1) + side_diffusions_out[ij](1, 1));
                    const auto minus_tau_xz_mid = 0.5 * (side_diffusions_in[ij](1, 2) + side_diffusions_out[ij](1, 2));
                    const auto minus_tau_yy_mid = 0.5 * (side_diffusions_in[ij](2, 1) + side_diffusions_out[ij](2, 1));
                    const auto minus_tau_yz_mid = 0.5 * (side_diffusions_in[ij](2, 2) + side_diffusions_out[ij](2, 2));
                    const auto minus_tau_zz_mid = 0.5 * (side_diffusions_in[ij](3, 2) + side_diffusions_out[ij](3, 2));

                    // force = -p * n_ext + tau * n_ext, where n_ext is == n_body, which is = -n_element
                    const auto f = p_mid * n + Vector3d{ minus_tau_xx_mid * n.x() + minus_tau_xy_mid * n.y() + minus_tau_xz_mid * n.z(),
                                                         minus_tau_xy_mid * n.x() + minus_tau_yy_mid * n.y() + minus_tau_yz_mid * n.z(),
                                                         minus_tau_xz_mid * n.x() + minus_tau_yz_mid * n.y() + minus_tau_zz_mid * n.z() };

                    // momentum flux
                    const auto momentum = Vector3d{ q_mid.rhou(),  q_mid.rhov(),  q_mid.rhow() };
                    const auto mom_flux = momentum * (dot(momentum, n) / q_mid.rho());

                    // total force (only valid for steady state)
                    const auto f_ib = f + mom_flux;

                    force += (absJa[ij] * wxf * wyf) * f_ib;
                }
            }

            return force;

        }

    };


}


#endif
