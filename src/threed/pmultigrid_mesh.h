#ifndef _NAIVEDG_PMULTIGRID_MESH_H_
#define _NAIVEDG_PMULTIGRID_MESH_H_
#pragma once


#include <deque>
#include <list>


#include "console_logger.h"
#include "spatial.h"
#include "cuviews.h"


//
// Defines the Pmultigrid_mesh class, which at the same time
// represents a p-fine mesh and a container of p-coarser meshes,
// each step it takes will correspond to a p-multigrid cycle. It
// also defines an enum class and a struct to help define the
// p-multigrid scheme.
//


namespace naiveDG
{
    enum class multigrid_cycle_mode
    {
        //
        // Enumerates the kinds of multigrid cycles we can perform.
        //

        V,
        F,
        W
    };


    struct pmultigrid_options
    {
        //
        // Gathers parameters that control the p-multigrid method.
        //

        multigrid_cycle_mode cycle_mode{ multigrid_cycle_mode::V };

        std::size_t min_polydeg{ 1 };
        std::size_t polydeg_step{ 1 };

        scalar presmoothing_fraction{ 1.1 };
        std::size_t num_presmoothing_steps{ 20 };
        std::size_t max_presmoothing_sweeps{ 4 };

        scalar postsmoothing_fraction{ 1.0 };
        std::size_t num_postsmoothing_steps{ 20 };
        std::size_t max_postsmoothing_sweeps{ 4 };

    };


    template<class ParentMeshType>
    class Pmultigrid_mesh : public ParentMeshType
    {
        //
        // Represents the finest mesh in a multigrid context,
        // and additionally holds a container of (p-wise) coarser
        // meshes to apply p-multigrid cycles.
        //

    public:

        using base_type = ParentMeshType;
        using typename base_type::state_type;
        using typename base_type::state_vector_type;


        struct coarse_mesh_proxy_type : ParentMeshType
        {
            // just a dirty trick to access protected members of
            // the coarse meshes, which in reality are of
            // type ParentMeshType
            using base_type = ParentMeshType;
            friend class Pmultigrid_mesh<base_type>;
            using base_type::base_type;

        };


        template<typename... Args>
        Pmultigrid_mesh(const pmultigrid_options &pmg_opts,
                        Args&&... args) noexcept(false) :
            base_type(std::forward<Args>(args)...),
            _pmg_opts{ pmg_opts }
        {
            // get the spatial_specification of the original (finest) mesh, and check that it is a uniform_spatial_specification
            auto *&input_spatial_spec = std::get<const spatial_specification *&>(std::forward_as_tuple(args...));

            if (!dynamic_cast<const uniform_spatial_specification *>(input_spatial_spec)) {
                std::runtime_error excp("naiveDG::Pmultigrid_mesh::Pmultigrid_mesh: this class can only work with uniform spatial_specifications.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
            constexpr auto single_spatial_group = 0u; // there will be only one spatial_group defined in the spatial spec, with index 0


            // check the input options for correctness
            if (_pmg_opts.min_polydeg < 1) {
                std::runtime_error excp("naiveDG::Pmultigrid_mesh::Pmultigrid_mesh: the minimum selectable polydeg is 1. We always want to remain in a high-order context, "
                                        "we're not interested in using FV.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
            if (_pmg_opts.polydeg_step < 1) {
                std::runtime_error excp("naiveDG::Pmultigrid_mesh::Pmultigrid_mesh: invalid polydeg_step option, it must be greater or equal to 1.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            // generate the coarse meshes
            const auto node_mode_x = input_spatial_spec->node_mode_at(single_spatial_group)[0];
            const auto node_mode_y = input_spatial_spec->node_mode_at(single_spatial_group)[1];
            const auto node_mode_z = input_spatial_spec->node_mode_at(single_spatial_group)[2];

            auto coarser_p_x = input_spatial_spec->polydeg_at(single_spatial_group)[0];
            auto coarser_p_y = input_spatial_spec->polydeg_at(single_spatial_group)[1];
            auto coarser_p_z = input_spatial_spec->polydeg_at(single_spatial_group)[2];

            while (true) {
                const auto can_coarsen_x = coarser_p_x >= _pmg_opts.min_polydeg + _pmg_opts.polydeg_step;
                const auto can_coarsen_y = coarser_p_y >= _pmg_opts.min_polydeg + _pmg_opts.polydeg_step;
                const auto can_coarsen_z = coarser_p_z >= _pmg_opts.min_polydeg + _pmg_opts.polydeg_step;

                if (can_coarsen_x) coarser_p_x -= _pmg_opts.polydeg_step;
                if (can_coarsen_y) coarser_p_y -= _pmg_opts.polydeg_step;
                if (can_coarsen_z) coarser_p_z -= _pmg_opts.polydeg_step;

                if (can_coarsen_x || can_coarsen_y || can_coarsen_z) {
                    // formulate the new coarser spatial_specification
                    const auto coarser_spatial_spec = uniform_spatial_specification(coarser_p_x, node_mode_x,
                                                                                    coarser_p_y, node_mode_y,
                                                                                    coarser_p_z, node_mode_z);

                    // set up a coarser mesh, sending the new coarser_spatial_spec instead of the original one
                    input_spatial_spec = &coarser_spatial_spec;
                    _coarse_meshes.emplace_back(std::forward<Args>(args)...);

                }
                else {
                    break;
                }

            }

            if (_coarse_meshes.empty()) {
                std::runtime_error excp("naiveDG::Pmultigrid_mesh::Pmultigrid_mesh: the finest mesh cannot be coarsen.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            // set up the projection matrices that we need to interpolate things between
            // the meshes. We will make a coarse mesh store the forward and backward
            // matrices between it and its immediate finer counterpart.
            insert_projection_matrices_in_coarse(_coarse_meshes.begin(), this);
            for (auto mc = _coarse_meshes.begin(); mc != std::prev(_coarse_meshes.end()); ++mc) {
                insert_projection_matrices_in_coarse(std::next(mc), mc);
            }


            // determine max_level and allocate storage to save the iteration errors
            _max_level = _coarse_meshes.size() - 1;
            for (auto &&mc : _coarse_meshes) {
                _coarse_iteration_errors.emplace_back(mc._states.size(), state_type{ 0. });
            }


        }


        void initialize(scalar t) override
        {
            base_type::initialize(t);
            for (auto &&mc : _coarse_meshes) {
                mc.initialize(t);
            }

        }

        bool update(scalar t) override
        {
            auto ret = base_type::update(t);
            for (auto &&mc : _coarse_meshes) {
                ret = ret || mc.update(t);
            }
            return ret;
        }


        using base_type::step; // the fixed-step-size step is simply a step on the finest mesh! P-multigrid
                               // doesn't make much sense for a fixed step size, it is a steady-state driver 
                               // technique.

        std::tuple<scalar, scalar, scalar> step(scalar t, CFL_number &cfl_advection, CFL_number &cfl_diffusion, scalar remaining_time)
        {
            // sample time does not make much sense here... we'll return the one given by the
            // input CFL numbers on the fine mesh, as a kind of indication
#ifdef _MSC_VER
            scalar dt_advection_indicated, dt_diffusion_indicated;
            std::tie(dt_advection_indicated, dt_diffusion_indicated)
#else
            const auto [dt_advection_indicated, dt_diffusion_indicated]
#endif
                = this->max_sample_time(cfl_advection, cfl_diffusion);


            // initialize the source terms of
            // all of the coarse meshes
            initialize_coarse_sources();


            // do the multigrid cycle
            const auto level = _max_level;
            const auto &pm_opts = _pmg_opts;

            switch (_pmg_opts.cycle_mode) {
            case multigrid_cycle_mode::V:
                v_cycle(this,
                       _coarse_meshes.begin(),
                       _coarse_iteration_errors.begin(),
                       level,
                       pm_opts,
                       t, cfl_advection, cfl_diffusion, remaining_time);
                break;

            case multigrid_cycle_mode::F:
                f_cycle(this,
                        _coarse_meshes.begin(),
                        _coarse_iteration_errors.begin(),
                        level,
                        pm_opts,
                        t, cfl_advection, cfl_diffusion, remaining_time);
                break;
    
            case multigrid_cycle_mode::W:
                w_cycle(this,
                        _coarse_meshes.begin(),
                        _coarse_iteration_errors.begin(),
                        level,
                        pm_opts,
                        t, cfl_advection, cfl_diffusion, remaining_time);
                break;

            }


            const auto sample_time_indicated = std::min(remaining_time, std::min(dt_advection_indicated, dt_diffusion_indicated));
            return std::make_tuple(sample_time_indicated, dt_advection_indicated, dt_diffusion_indicated);
      

        }


    protected:

        void p_adapt(const spatial_specification*,
                     scalar,
                     const Mesh_colorer*,
                     bool) noexcept(false) override
        {
            std::runtime_error excp("naiveDG::Pmultigrid_mesh::p_adapt: this kind of mesh does not support p-adaptation."
                                    "We have a fixed fine mesh and coarser ones with less polynomial degree, that's it.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }


        void initialize_coarse_sources()
        {
            //
            // At the start of each step, we initialize the source terms
            // of the coarse meshes with the source term of the fine one,
            // without any multigrid-related terms, just the plain
            // original source term
            //

            source2coarse(_coarse_meshes.begin(), this);
            for (auto mc = _coarse_meshes.begin(); mc != std::prev(_coarse_meshes.end()); ++mc) {
                source2coarse(std::next(mc), mc);
            }

        }


        template<typename FineMesh, typename CoarseMesh>
        static void insert_projection_matrices_in_coarse(CoarseMesh coarse, FineMesh fine)
        {
            coarse->_projector.insert(*fine->_interp_x, *coarse->_interp_x);
            coarse->_projector.insert(*coarse->_interp_x, *fine->_interp_x);

            coarse->_projector.insert(*fine->_interp_y, *coarse->_interp_y);
            coarse->_projector.insert(*coarse->_interp_y, *fine->_interp_y);

            coarse->_projector.insert(*fine->_interp_z, *coarse->_interp_z);
            coarse->_projector.insert(*coarse->_interp_z, *fine->_interp_z);

        }


        template<typename FineMesh, typename CoarseMesh, typename... Args>
        static void v_cycle(FineMesh fine, CoarseMesh coarse, Args&&... args)
        {
            // the V-cycle is just equal to the basic cycle, with itself as recursive
            basic_cycle(v_cycle<CoarseMesh, CoarseMesh, Args...>,
                        fine, coarse,
                        std::forward<Args>(args)...);

        }

        template<typename FineMesh, typename CoarseMesh, typename... Args>
        static void f_cycle(FineMesh fine, CoarseMesh coarse, Args&&... args)
        {
            // the F-cycle is a basic cycle with itself as recursive + 
            // a basic cycle with V as recursive
            basic_cycle(f_cycle<CoarseMesh, CoarseMesh, Args...>,
                        fine, coarse,
                        std::forward<Args>(args)...);

            basic_cycle(v_cycle<CoarseMesh, CoarseMesh, Args...>,
                        fine, coarse,
                        std::forward<Args>(args)...);

        }

        template<typename FineMesh, typename CoarseMesh, typename... Args>
        static void w_cycle(FineMesh fine, CoarseMesh coarse, Args&&... args)
        {
            // the W-cycle consists in two basic cycles with itself as recursive
            basic_cycle(w_cycle<CoarseMesh, CoarseMesh, Args...>,
                        fine, coarse,
                        std::forward<Args>(args)...);

            basic_cycle(w_cycle<CoarseMesh, CoarseMesh, Args...>,
                        fine, coarse,
                        std::forward<Args>(args)...);

        }


        template<typename RecursiveCycleFun,
                 typename FineMesh, typename CoarseMesh, typename It>
        static void basic_cycle(RecursiveCycleFun recursive_cycle_fun,
                                FineMesh fine, CoarseMesh coarse,
                                It coarse_iteration_error,
                                std::size_t level,
                                const pmultigrid_options &pm_opts,
                                scalar t, CFL_number &cfl_advection, CFL_number &cfl_diffusion, scalar remaining_time)
        {
            //
            // Performs a basic p-multigrid cycle.
            //

            unused constexpr bool log_cycle = true;


            if_constexpr (log_cycle) {
                Console_logger::get() << "naiveDG::Pmultigrid_mesh: at level " << level 
                                      << " (p = " << ((level + 1) * pm_opts.polydeg_step + pm_opts.min_polydeg) << ")..." 
                                      << std::endl;
            }


            // get the input cfl before the fine mesh's presmoothing updates it,
            // to use it in the coarse one (the coarse meshes tend to crash if
            // we use the output cfl from the finer one's pre-smoothing, it may
            // be too high)
            auto cfl_advection_coarse = cfl_advection;
            auto cfl_diffusion_coarse = cfl_diffusion;


            // apply "pre-smoothing"and transfer the fine mesh's residual to the coarse mesh
#ifdef _MSC_VER
            state_type res_fine, res_coarse;
            scalar res_fine_scalar_pre, res_coarse_scalar_pre;
            std::tie(res_fine, res_fine_scalar_pre,
                     res_coarse, res_coarse_scalar_pre)
#else
            auto [res_fine, res_fine_scalar_pre,
                res_coarse, res_coarse_scalar_pre]
#endif
                = presmooth_and_transfer(coarse, fine,
                                         pm_opts,
                                         t, cfl_advection, cfl_diffusion, remaining_time);

            if_constexpr (log_cycle) {
                Console_logger::get() << "naiveDG::Pmultigrid_mesh: pre-smoothing done at level " << level
                                      << " (p = " << ((level + 1) * pm_opts.polydeg_step + pm_opts.min_polydeg) 
                                      << "), residual is = " << res_fine
                                      << ", last_min_cfl is = " << std::min(cfl_advection, cfl_diffusion) << std::endl;
            }


            // store the current coarse state to calculate the iteration error afterwards
            auto &coarse_iteration_error_v = *coarse_iteration_error;
#pragma omp parallel for schedule (static)
            for (auto i = 0; i < coarse->_num_states; ++i) {
                coarse_iteration_error_v[i] = coarse->_states[i];
            }


            if (level != 0) {
                // continue descending down the cycle
                recursive_cycle_fun(coarse, std::next(coarse), std::next(coarse_iteration_error),
                                    level - 1,
                                    pm_opts,
                                    t, cfl_advection_coarse, cfl_diffusion_coarse, remaining_time);

            }
            else {
                // smoothing of the coarsest mesh
                const auto res_target_scalar = std::min(res_coarse_scalar_pre, res_fine_scalar_pre);

                auto coarsest_smoothing_opts{ pm_opts };
                coarsest_smoothing_opts.num_postsmoothing_steps += pm_opts.num_presmoothing_steps;
                coarsest_smoothing_opts.max_postsmoothing_sweeps = std::max(pm_opts.max_presmoothing_sweeps, pm_opts.max_postsmoothing_sweeps);
                coarsest_smoothing_opts.postsmoothing_fraction = std::min(pm_opts.presmoothing_fraction, pm_opts.postsmoothing_fraction);
                
                std::tie(res_coarse, std::ignore) = postsmooth(coarse, res_target_scalar,
                                                               coarsest_smoothing_opts,
                                                               t, cfl_advection_coarse, cfl_diffusion_coarse, remaining_time);

                if_constexpr (log_cycle) {
                    Console_logger::get() << "naiveDG::Pmultigrid_mesh: done smoothing the coarsest grid (p = " << pm_opts.min_polydeg
                                          << "), residual is = " << res_coarse
                                          << ", last_min_cfl is = " << std::min(cfl_advection_coarse, cfl_diffusion_coarse) << std::endl;
                }

            }


            // calculate the iteration error for the coarse mesh, using its current states
#pragma omp parallel for schedule (static)
            for (auto i = 0; i < coarse->_num_states; ++i) {
                coarse_iteration_error_v[i] -= coarse->_states[i];
            }


            // correct the state of the fine mesh, using the projected coarse iteration error
            coarse2fine(fine, coarse, coarse_iteration_error_v);


            // "post-smoothing" of the fine mesh. This is necessary in DG, but not so typical in classic
            // FV h-multigrid
            std::tie(res_fine, std::ignore) = postsmooth(fine, res_fine_scalar_pre,
                                                         pm_opts,
                                                         t, cfl_advection, cfl_diffusion, remaining_time);

            if_constexpr (log_cycle) {
                Console_logger::get() << "naiveDG::Pmultigrid_mesh: post-smoothing done at level " << level
                                      << " (p = " << ((level + 1) * pm_opts.polydeg_step + pm_opts.min_polydeg) 
                                      << "), residual is = " << res_fine
                                      << ", last_min_cfl is = " << std::min(cfl_advection, cfl_diffusion) << std::endl;
            }


        }


        template<typename FineMesh, typename CoarseMesh>
        static std::tuple<state_type, scalar, state_type, scalar> presmooth_and_transfer(CoarseMesh coarse, FineMesh fine,
                                                                                         const pmultigrid_options &pm_opts,
                                                                                         scalar t, CFL_number &cfl_advection, CFL_number &cfl_diffusion, scalar remaining_time)
        {
            //
            // Presmooths the fine mesh (== takes some timesteps on it, until the residual
            // falls a bit, compared to the coarse mesh's one) and leaves the coarse mesh
            // prepared (residual & state transfer from fine to coarse). Returns residuals
            // from a per-statevar and from a scalar perspective.
            //

            state_type res_fine, res_coarse;
            scalar res_fine_scalar_pre, res_coarse_scalar_pre;
            auto total_sweeps{ 0u };
            do {
                // residual presmoothing steps
                for (auto s = 0u; s < pm_opts.num_presmoothing_steps; ++s) {
                    fine->base_type::step(t, cfl_advection, cfl_diffusion, remaining_time);
                }

                // evaluate the fine residual (instead of calculating the most updated one,
                // we'll settle for the last one before the last step... if you want the true one,
                // uncomment the next 2 lines)
                //fine->operator()(t);
                //fine->update_residuals();
                res_fine = fine->residual();
                res_fine_scalar_pre = std::abs(fine->scalar_residual());

                // transfer fine mesh's residual to the coarse mesh, creating the "artificial multigrid source term"
                fine2coarse(coarse, fine, t);

                // evaluate the coarse residual with its new source term (here we need the true one)
                coarse->operator()(t);
                coarse->update_residuals();
                res_coarse = coarse->residual();
                res_coarse_scalar_pre = std::abs(coarse->scalar_residual());

            } while (res_fine_scalar_pre > pm_opts.presmoothing_fraction * res_coarse_scalar_pre &&
                     ++total_sweeps < pm_opts.max_presmoothing_sweeps);

            return std::make_tuple(res_fine, res_fine_scalar_pre, res_coarse, res_coarse_scalar_pre);

        }

        template<typename Mesh>
        static std::tuple<state_type, scalar> postsmooth(Mesh mesh, scalar res_target_scalar,
                                                         const pmultigrid_options &pm_opts,
                                                         scalar t, CFL_number &cfl_advection, CFL_number &cfl_diffusion, scalar remaining_time)
        {
            //
            // Postsmooths a mesh, until its scalar residual falls under (postsmoothing_fraction * res_target_scalar).
            // Returns residuals from a statevar and scalar perspective.
            //

            state_type res;
            scalar res_scalar_post;
            auto total_sweeps{ 0u };
            do {
                // mesh postsmoothing steps
                for (auto s = 0u; s < pm_opts.num_postsmoothing_steps; ++s) {
                    mesh->base_type::step(t, cfl_advection, cfl_diffusion, remaining_time);
                }

                // mesh residual after postsmoothing (instead of calculating the most updated one,
                // we'll settle for the last one before the last step... if you want the true one,
                // uncomment the next 2 lines)
                //mesh->operator()(t);
                //mesh->update_residuals();
                res = mesh->residual();
                res_scalar_post = std::abs(mesh->scalar_residual());

            } while (res_scalar_post > pm_opts.postsmoothing_fraction * res_target_scalar &&
                     ++total_sweeps < pm_opts.max_postsmoothing_sweeps);

            return std::make_tuple(res, res_scalar_post);

        }


        template<typename FineMesh, typename CoarseMesh>
        static void fine2coarse(CoarseMesh coarse, FineMesh fine, scalar t)
        {
            //
            // Transfers the fine mesh's residual to the coarse source term,
            // creating the "artificial multigrid source term".
            //

            const auto num_elements = fine->_num_nonsender_elements
#ifdef _MPI
                + fine->_num_sender_elements
#endif
                ;


            // interpolate state to the coarse mesh
            state2coarse(coarse, fine);


            // evaluate the coarse statedots at the new state, we need them to calculate the multigrid source term
            coarse->operator()(t);


            // add the artificial source term for the coarse grid = projected_statedots_fine - statedots_coarse(at projected_state_fine)
#pragma omp parallel for schedule (static)
            for (auto ecount = 0; ecount < num_elements; ++ecount) {
                const auto &element_fine = fine->retrieve_element(ecount);
                const auto &element_coarse = coarse->retrieve_element(ecount);

                const auto Nx_fine = element_fine.interp_x().num_points();
                const auto Ny_fine = element_fine.interp_y().num_points();
                const auto Nz_fine = element_fine.interp_z().num_points();

                const auto Nx_coarse = element_coarse.interp_x().num_points();
                const auto Ny_coarse = element_coarse.interp_y().num_points();
                const auto Nz_coarse = element_coarse.interp_z().num_points();

                // project from fine to coarse, the coarse mesh has the projection matrices
                auto statedots_fine = element_fine.statedots();
                auto statedots_coarse = element_coarse.statedots();
                cuview<state_vector_type> sources_coarse = element_coarse.sources();

                const auto &Tx = coarse->_projector(Nx_fine, element_fine.interp_x().mode(), Nx_coarse, element_coarse.interp_x().mode());
                const auto &Ty = coarse->_projector(Ny_fine, element_fine.interp_y().mode(), Ny_coarse, element_coarse.interp_y().mode());
                const auto &Tz = coarse->_projector(Nz_fine, element_fine.interp_z().mode(), Nz_coarse, element_coarse.interp_z().mode());

                for (auto k = 0u; k < Nz_coarse; ++k) {
                    for (auto j = 0u; j < Ny_coarse; ++j) {
                        for (auto i = 0u; i < Nx_coarse; ++i) {
                            const auto ijk = i + Nx_coarse * (j + Ny_coarse * k);

                            sources_coarse[ijk] -= statedots_coarse[ijk];
                            for (auto k_f = 0u; k_f < Nz_fine; ++k_f) {
                                for (auto j_f = 0u; j_f < Ny_fine; ++j_f) {
                                    for (auto i_f = 0u; i_f < Nx_fine; ++i_f) {
                                        const auto ijk_f = i_f + Nx_fine * (j_f + Ny_fine * k_f);
                                        const auto T = Tx[i + Nx_coarse * i_f] * Ty[j + Ny_coarse * j_f] * Tz[k + Nz_coarse * k_f];

                                        sources_coarse[ijk] += T * statedots_fine[ijk_f];

                                    }
                                }
                            }

                        }
                    }
                }

            }

        }

        template<typename FineMesh, typename CoarseMesh>
        static void coarse2fine(FineMesh fine, CoarseMesh coarse, const state_vector_type &coarse_iteration_error)
        {
            //
            // Corrects the state on the fine mesh with the iteration error
            // of the coarse mesh.
            //

            const auto num_elements = fine->_num_nonsender_elements
#ifdef _MPI
                + fine->_num_sender_elements
#endif
                ;

#pragma omp parallel for schedule (static)
            for (auto ecount = 0; ecount < num_elements; ++ecount) {
                const auto &element_fine = fine->retrieve_element(ecount);
                const auto &element_coarse = coarse->retrieve_element(ecount);

                const auto Nx_fine = element_fine.interp_x().num_points();
                const auto Ny_fine = element_fine.interp_y().num_points();
                const auto Nz_fine = element_fine.interp_z().num_points();

                const auto Nx_coarse = element_coarse.interp_x().num_points();
                const auto Ny_coarse = element_coarse.interp_y().num_points();
                const auto Nz_coarse = element_coarse.interp_z().num_points();

                // project from coarse to fine, the coarse mesh has the projection matrices
                const auto *const correction_coarse = &coarse_iteration_error[element_coarse.offset()]; // pointer access
                cuview<state_vector_type> states_fine = element_fine.states();

                const auto &Tx = coarse->_projector(Nx_coarse, element_coarse.interp_x().mode(), Nx_fine, element_fine.interp_x().mode());
                const auto &Ty = coarse->_projector(Ny_coarse, element_coarse.interp_y().mode(), Ny_fine, element_fine.interp_y().mode());
                const auto &Tz = coarse->_projector(Nz_coarse, element_coarse.interp_z().mode(), Nz_fine, element_fine.interp_z().mode());

                for (auto k = 0u; k < Nz_fine; ++k) {
                    for (auto j = 0u; j < Ny_fine; ++j) {
                        for (auto i = 0u; i < Nx_fine; ++i) {
                            const auto ijk = i + Nx_fine * (j + Ny_fine * k);
 
                            for (auto k_c = 0u; k_c < Nz_coarse; ++k_c) {
                                for (auto j_c = 0u; j_c < Ny_coarse; ++j_c) {
                                    for (auto i_c = 0u; i_c < Nx_coarse; ++i_c) {
                                        const auto ijk_c = i_c + Nx_coarse * (j_c + Ny_coarse * k_c);
                                        const auto T = Tx[i + Nx_fine * i_c] * Ty[j + Ny_fine * j_c] * Tz[k + Nz_fine * k_c];

                                        states_fine[ijk] -= T * correction_coarse[ijk_c];

                                    }
                                }
                            }

                        }
                    }
                }

            }

        }


        template<typename FineMesh, typename CoarseMesh>
        static void state2coarse(CoarseMesh coarse, FineMesh fine)
        {
            // interpolate the state of the fine mesh onto the coarse mesh
            return property2coarse(coarse, fine, [](const auto &element) { return element.states(); });
        }

        template<typename FineMesh, typename CoarseMesh>
        static void source2coarse(CoarseMesh coarse, FineMesh fine)
        {
            // interpolate the source term of the fine mesh onto the coarse mesh
            return property2coarse(coarse, fine, [](const auto &element) { return element.sources(); });
        }

        template<typename FineMesh, typename CoarseMesh, typename GetElementView>
        static void property2coarse(CoarseMesh coarse, FineMesh fine,
                                    GetElementView get_element_view)
        {
            //
            // Interpolates a property (state, source, etc) of the fine mesh onto the
            // coarse one. This property is obtained from the meshes' elements calling
            // the get_element_view function on each element.
            //

            const auto num_elements = fine->_num_nonsender_elements
#ifdef _MPI
                + fine->_num_sender_elements
#endif
                ;

#pragma omp parallel for schedule (static)
            for (auto ecount = 0; ecount < num_elements; ++ecount) {
                const auto &element_fine = fine->retrieve_element(ecount);
                const auto &element_coarse = coarse->retrieve_element(ecount);

                const auto Nx_fine = element_fine.interp_x().num_points();
                const auto Ny_fine = element_fine.interp_y().num_points();
                const auto Nz_fine = element_fine.interp_z().num_points();

                const auto Nx_coarse = element_coarse.interp_x().num_points();
                const auto Ny_coarse = element_coarse.interp_y().num_points();
                const auto Nz_coarse = element_coarse.interp_z().num_points();

                // project property from fine to coarse, the coarse mesh has the projection matrices
                const auto property_fine = get_element_view(element_fine);
                cuview<state_vector_type> property_coarse = get_element_view(element_coarse);

                const auto &Tx = coarse->_projector(Nx_fine, element_fine.interp_x().mode(), Nx_coarse, element_coarse.interp_x().mode());
                const auto &Ty = coarse->_projector(Ny_fine, element_fine.interp_y().mode(), Ny_coarse, element_coarse.interp_y().mode());
                const auto &Tz = coarse->_projector(Nz_fine, element_fine.interp_z().mode(), Nz_coarse, element_coarse.interp_z().mode());

                for (auto k = 0u; k < Nz_coarse; ++k) {
                    for (auto j = 0u; j < Ny_coarse; ++j) {
                        for (auto i = 0u; i < Nx_coarse; ++i) {
                            const auto ijk = i + Nx_coarse * (j + Ny_coarse * k);

                            property_coarse[ijk] = 0.;
                            for (auto k_f = 0u; k_f < Nz_fine; ++k_f) {
                                for (auto j_f = 0u; j_f < Ny_fine; ++j_f) {
                                    for (auto i_f = 0u; i_f < Nx_fine; ++i_f) {
                                        const auto ijk_f = i_f + Nx_fine * (j_f + Ny_fine * k_f);
                                        const auto T = Tx[i + Nx_coarse * i_f] * Ty[j + Ny_coarse * j_f] * Tz[k + Nz_coarse * k_f];

                                        property_coarse[ijk] += T * property_fine[ijk_f];

                                    }
                                }
                            }

                        }
                    }
                }


            }

        }


        const pmultigrid_options _pmg_opts;
        std::size_t _max_level;
        std::deque<state_vector_type> _coarse_iteration_errors;
        std::list<coarse_mesh_proxy_type> _coarse_meshes;


    };


    //
    // String utility
    //

#define _STR2ENUM(_ENUM, _S) if (str == #_S) return _ENUM::_S;

    inline multigrid_cycle_mode str2multigrid_cycle_mode(const std::string &str) noexcept(false)
    {
        _STR2ENUM(multigrid_cycle_mode, V)
        _STR2ENUM(multigrid_cycle_mode, F)
        _STR2ENUM(multigrid_cycle_mode, W)

        std::runtime_error excp("naiveDG::str2multigrid_cycle_mode: undefined multigrid_cycle_mode.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    // macro cleanup
#undef _STR2ENUM



}


#endif
