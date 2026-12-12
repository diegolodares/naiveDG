#ifndef _NAIVEDG_SIMULATOR_H_
#define _NAIVEDG_SIMULATOR_H_
#pragma once


#include <iomanip>
#include <omp.h>
#include <chrono>


#include "console_logger.h"
#include "timer.h"
#include "ode.h"
#include "cfl_number.h"
#include "tec_writer.h"
#include "threed/states.h"
#include "threed/mesh_monitors.h"


//
// Defines the Simulator class, that sets up and carries out the time-advancing loop. It
// also writes the solution files (in Binary_resultfile format).
//


namespace naiveDG
{
    class Simulator
    {
    public:

        struct time_options
        {
            //
            // Defines how we want the simulation to proceed in (non-dimensional) time.
            //

            scalar start_time{ 0. };

            // stopping criteria (time >= stop_time || tick > stop_tick || residual <= residual_threshold)
            scalar stop_time{ inf };
            std::size_t stop_tick{ std::numeric_limits<std::size_t>::max() };
            scalar residual_threshold{ -inf };

            // use these ones to converge
            CFL_number cfl_advection{ inf };
            CFL_number cfl_diffusion{ inf };

            // use this one to propagate at
            // a fixed rate
            scalar sample_time{ inf };

        };

        struct solution_options
        {
            //
            // Defines how & where we write the simulation solution files. In general we will have a
            // folder (which we call "prefix") into which we'll save our results.
            //


#if defined(__GNUC__) || defined(__GNUG__)
            // gcc bug
            solution_options() {}
#endif

            std::string input_filename{ "" };                                             // file from where the input options were read (only to copy it into the solution folder)
            std_filesystem::path prefix{ std_filesystem::current_path() };                // folder where to place the solution files (if not specified, $pwd)
            std::string title{ "" };                                                      // printed to console at the start of the simulation

            bool cout{ false };                                                           // print to console
            std::size_t cout_ticks{ std::numeric_limits<std::size_t>::max() };            // tick period at which it writes to console

            bool save_mesh{ false };                                                      // save high-order nodes (on the first write, and every time the mesh is updated with any fundamental change)
            bool save_states{ false };                                                    // save states on every write
            bool save_initial_states{ false };                                            // save the initial states to a file
            bool save_gradients{ false };                                                 // save gradients on every write
            bool save_initial_gradients{ false };                                         // save the initial gradients to a file
            bool save_statedots{ false };                                                 // save statedots on every write
            bool save_initial_statedots{ false };                                         // save the initial statedots to a file
            bool exact_statedots{ false };                                                // save the 100 % exact statedots (evaluate the mesh's time derivative just before writing them down)

            bool create_tec{ false };                                                     // create .tec file on every write
            Tec_format tec_fmt{ Tec_format::point };                                      // format of the .tec file

            std::size_t solution_write_ticks{ std::numeric_limits<std::size_t>::max() };  // tick period at which it writes solutions (states, gradients, etc) to files
            std::size_t monitors_write_ticks{ std::numeric_limits<std::size_t>::max() };  // tick period at which monitors write to file

#ifdef _MSC_VER
            // in Visual Studio 2015 std::filesystem is not at 100%...
            std::string prefix_str() const { return std::string(prefix.native().cbegin(), prefix.native().cend()); }
#else
            std::string prefix_str() const { return prefix.native();  };
#endif

        };


        template<class Mesh, class MonitorTeam>
        static scalar converge(Mesh &mesh, MonitorTeam &monitors, time_options topts, solution_options solopts = solution_options{})
        {
            //
            // Runs a simulation from t = start_time until the residuals are below the threshold (or t = stop_time, or tick = stop_tick),
            // with a given cfl. Returns elapsed cpu wall time is secs.
            //

            return simulate(mesh, true, true, topts.start_time, topts.stop_time, topts.stop_tick, nan, topts.cfl_advection, topts.cfl_diffusion, topts.residual_threshold, monitors, solopts);

        }

        template<class Mesh, class MonitorTeam>
        static scalar propagate(Mesh &mesh, MonitorTeam &monitors, time_options topts, solution_options solopts = solution_options{})
        {
            //
            // Runs a simulation from t = start_time to t = stop_time (or tick = stop_tick), with a given sample time or cfl.
            // Returns elapsed cpu wall time in secs.
            //

            auto with_cfl = std::isfinite(topts.cfl_advection) || std::isfinite(topts.cfl_diffusion);
            auto with_dt = std::isfinite(topts.sample_time);

            if (with_cfl && !with_dt) {
                return simulate(mesh, true, false, topts.start_time, topts.stop_time, topts.stop_tick, nan, topts.cfl_advection, topts.cfl_diffusion, nan, monitors, solopts);
            }
            else if (with_dt && !with_cfl) {
                return simulate(mesh, false, false, topts.start_time, topts.stop_time, topts.stop_tick, topts.sample_time, nan, nan, nan, monitors, solopts);
            }
            else {
                std::runtime_error excp("naiveDG::Simulator::propagate: time options are ambiguous, check the input time_options.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }



    private:

        static constexpr bool check_crash{ true };  // selects if we want to check for a crash after each timestep


        template<class Mesh, class MonitorTeam>
        static scalar simulate(Mesh &mesh,
                               bool update_sample_time, bool test_convergence,
                               scalar start_time, scalar stop_time, std::size_t stop_tick, scalar sample_time,
                               CFL_number cfl_advection, CFL_number cfl_diffusion, scalar residual_threshold,
                               MonitorTeam &monitors,
                               const solution_options &sopts)
        {
            //
            // Implements the "converge" and "propagate" utilities, depending on the input arguments.
            // Returns elapsed cpu wall time is secs.
            //

            // static checks
            static_assert(std::is_base_of<ODE<typename Mesh::state_type>, Mesh>::value,
                "naiveDG::Simulator::simulate: this function should only simulate objects that inherit from class ODE.");


            // initialization
            const auto wtbegin = Timer::start();
            bool mesh_updated_for_solution = false;
            bool mesh_updated_for_monitors = false;
            auto t = start_time;

            mesh.initialize(t); // (also evaluates the initial residual, so that we can save it)

            // prepare console output
            Console_logger::get().turn_off(!sopts.cout);
            Console_logger::get() << std::setprecision(std::numeric_limits<scalar>::max_digits10);
            print_console_title(sopts.title);


            // prepare file output
            const auto write_ic = sopts.save_initial_states || sopts.save_initial_gradients || sopts.save_initial_statedots;
            const auto write_sol = sopts.save_mesh || sopts.save_states || sopts.save_gradients || sopts.save_statedots;
            const auto write_monis = !monitors.empty();
            const auto will_create_files = write_ic || write_sol || write_monis;

#ifdef _MPI
            if (MPI_process::get().master()) {
#endif
                // get the solution prefix and create it if it does not exist,
                const bool mkdir_needed = will_create_files && !std_filesystem::exists(sopts.prefix);
                if (mkdir_needed) {
                    std_filesystem::create_directory(sopts.prefix);
                }

                // copy the input file into the solution folder if it is not already there (test equivalent files, not only same name!)
                const auto inpfile = std_filesystem::path(sopts.input_filename);
                const auto copy_needed = will_create_files && (!sopts.input_filename.empty() && !std_filesystem::equivalent((sopts.prefix / inpfile.filename()), inpfile));
                if (copy_needed) {
                    std_filesystem::copy(inpfile, sopts.prefix, std_filesystem::copy_options::overwrite_existing);
                }

#ifdef _MPI
            }
#endif


            const auto &write_description = will_create_files;
            std::ofstream description_file;
            if (write_description) {
#ifdef _MPI
                if (MPI_process::get().master()) {
#endif
                    description_file.open(sopts.prefix_str() + "/description.dat");
                    description_file << std::setprecision(std::numeric_limits<scalar>::max_digits10);

                    write_description_intro(mesh, description_file, sopts.title);
                    description_file.close();
#ifdef _MPI
                }
#endif

            }

            Binary_resultfile<scalar> mesh_file;
            if (sopts.save_mesh) {
                mesh_file.open(sopts.prefix_str() + "/mesh.bdat");
            }

            std::ofstream timestamps_file;
            if (write_sol) {
#ifdef _MPI
                if (MPI_process::get().master()) {
#endif
                    timestamps_file.open(sopts.prefix_str() + "/timestamps.dat");
                    timestamps_file << std::setprecision(std::numeric_limits<scalar>::max_digits10);

                    timestamps_file << "# tick, time, residual\n";

#ifdef _MPI
                }
#endif
            }

            Binary_resultfile<scalar> states_file;
            if (sopts.save_states) {
                states_file.open(sopts.prefix_str() + "/states.bdat", mesh.states().size() * Mesh::state_type::size);
            }

            Binary_resultfile<scalar> grads_file;
            if (sopts.save_gradients) {
                grads_file.open(sopts.prefix_str() + "/gradients.bdat", mesh.states().size() * Mesh::gradient_type::size);
            }

            Binary_resultfile<scalar> statedots_file;
            if (sopts.save_statedots) {
                statedots_file.open(sopts.prefix_str() + "/statedots.bdat", mesh.states().size() * Mesh::state_type::size);
            }


            std::vector<std::ofstream> monitor_files;
#ifdef _MPI
            if (MPI_process::get().master()) {
#endif
                for (const auto &m : monitors) {
                    monitor_files.emplace_back(sopts.prefix_str() + "/" + m->name() + ".monitor.dat");
                    monitor_files.back() << std::setprecision(std::numeric_limits<scalar>::max_digits10);

                    monitor_files.back() << "# tick, time, monitored_value\n";

                }
                monitor_files.shrink_to_fit();
#ifdef _MPI
            }
#endif

            // save the initial mesh
            if (sopts.save_mesh) {
                write_mesh(mesh, mesh_file);
            }

            // save the initial states, statedots and gradients (if necessary)
            if (write_ic) {
                write_initial_condition(mesh, mesh_file, sopts);
            }


            // sim loop
            std::size_t tick{ 1u }; // initialize to 0u if you want to always save to file the first step

            Console_logger::get() << "naiveDG::Simulator: output set, starting simulation..." << std::endl;
            Console_logger::get().periodic_mode(true, sopts.cout_ticks);

            while ((t < stop_time) && (tick <= stop_tick)) {
                Console_logger::get().at_tick(tick);

                // take a timestep
                scalar dt_advection{ 0. }, dt_diffusion{ 0. };
                const scalar cfl_advection_input{ cfl_advection };
                const scalar cfl_diffusion_input{ cfl_diffusion };
                const auto remaining_time{ stop_time - t };
                if (update_sample_time) {
                    // the CFL timestep updates the CFL numbers (if necessary) and calculates the corresponding sample time
                    std::tie(sample_time, dt_advection, dt_diffusion) = mesh.step(t, cfl_advection, cfl_diffusion, remaining_time);

                }
                else {
                    // fixed-step-size step
                    sample_time = std::min(sample_time, remaining_time); // adjust for simulation correctness
                    mesh.step(t, sample_time);
                    mesh.update_residuals(); // the CFL step updates the residuals internally, the fixed-sample-time one does not

                }


#if ENTROPY_STABILITY_ANALYSIS
                // only for entropy stability analysis: we ALWAYS want to have the exact statedots
                // at the end of each step, before advancing the time (this seems better in case we're
                // analyzing stability with a manusol...)
                mesh(t);
#endif


                // advance time
                t += sample_time;


                // update call (p-adaptation, etc)
                const auto mup = mesh.update(t);
                mesh_updated_for_solution = mup || mesh_updated_for_solution;
                mesh_updated_for_monitors = mup || mesh_updated_for_monitors;


                // check if unstable solution (we can either check the mesh's state vector or the residual)
                const auto &resid = mesh.residual();
                if_constexpr (check_crash) {
                    if (has_crashed<Mesh>(resid)) {
                        Console_logger::get().periodic_mode(false);
                        Console_logger::get() << '\n' << "Crash!! At instant t = " << t << ", tick = " << tick << std::endl;
                        break;
                    }
                }


                // write solution to files at the desired rate
                if (write_sol && Console_logger::tick_hit(tick, sopts.solution_write_ticks)) {
                    if (sopts.save_statedots && sopts.exact_statedots) {
                        // we want to save the exact statedots, so we'll evaluate the mesh's time
                        // derivative just before writing to file
#ifndef ENTROPY_STABILITY_ANALYSIS
                        // (we already did it for the entropy stability analysis,
                        // though before advancing the time... I normally prefer to evaluate
                        // derivatives with updated inputs)
                        mesh(t);
#endif
                    }

                    write_solution(mesh, t, tick, mesh_updated_for_solution, mesh_file, timestamps_file, states_file, grads_file, statedots_file, sopts);

                    mesh_updated_for_solution = false;

                }

                // write monitors to files at the desired rate
                if (write_monis && Console_logger::tick_hit(tick, sopts.monitors_write_ticks)) {
                    // we should take care of updating the statedots if we ever have a monitor
                    // that considers them...
                    write_monitors(mesh, t, tick, mesh_updated_for_monitors, monitors, monitor_files);

                    mesh_updated_for_monitors = false;

                }


                // print console output
                if (update_sample_time) {
                    if (dt_advection <= dt_diffusion) {
                        Console_logger::get() << "tick = " << tick << ", t = " << t << ", cfl(a) = " << cfl_advection_input << ", residual = " << resid << std::endl;
                    }
                    else {
                        Console_logger::get() << "tick = " << tick << ", t = " << t << ", cfl(d) = " << cfl_diffusion_input << ", residual = " << resid << std::endl;
                    }

                }
                else {
                    Console_logger::get() << "tick = " << tick << ", t = " << t << ", dt = " << sample_time << ", residual = " << resid << std::endl;
                }


                // test convergence
                if (test_convergence && has_converged(resid, residual_threshold)) {
                    break;
                }


                // advance ticks
                ++tick;

            }

            // simulation done
            --tick;
            Console_logger::get().periodic_mode(false);


            // write the final solution
            if (write_sol) {
                if (sopts.save_statedots && sopts.exact_statedots) {
                    // we want to save the exact statedots, so we'll evaluate the mesh's time
                    // derivative just before writing to file
                    mesh(t);
                }

                write_solution(mesh, t, tick, mesh_updated_for_solution, mesh_file, timestamps_file, states_file, grads_file, statedots_file, sopts, true);

                mesh_updated_for_solution = false;

            }

            if (write_monis) {
                write_monitors(mesh, t, tick, mesh_updated_for_monitors, monitors, monitor_files);

                mesh_updated_for_monitors = false;

            }


            // cpu elapsed wall time
            const auto cpu_wtime = Timer::stop(wtbegin);

            Console_logger::get() << "naiveDG::Simulator: done in " << cpu_wtime << " seconds." << std::endl;


            // append the cpu time and the final residual to the description file
            if (write_description) {
#ifdef _MPI
                if (MPI_process::get().master()) {
#endif
                    description_file.open(sopts.prefix_str() + "/description.dat", std::ios_base::app);

                    const auto hours = static_cast<std::size_t>(cpu_wtime) / 3600;
                    const auto mins = (static_cast<std::size_t>(cpu_wtime) % 3600) / 60;
                    const auto secs = cpu_wtime - hours * 3600. - mins * 60.;

                    description_file << "final_residual = " << mesh.residual() << '\n';
                    description_file << "elapsed_time = " << cpu_wtime << " # s\n";
                    description_file << "elapsed_hms = " << '"' << hours << ':' << mins << ':' << secs << "\" # H:M:S\n";

#ifdef _MPI
                }
#endif

            }


            return cpu_wtime;

        }


        template<typename Mesh>
        static bool has_crashed(const typename Mesh::state_vector_type &state)
        {
            //
            // Check crash by looking at state vector, i.e.,
            // return any(!isfinite(state))
            //

            bool crashed = false;
#pragma omp parallel for schedule(static) shared(crashed)
            for (auto count = 0; count < static_cast<int>(state.size()); ++count) {
                if (crashed) {
                    continue; // "cut" thread
                }

                for (auto xi : state[count]) {
                    if (!std::isfinite(xi)) {
                        crashed = true;
                        break;
                    }
                }

            }


            // each process has a different state vector, so we have to check if
            // any of them crashed
#ifdef _MPI
            short unsigned int crashed_ = crashed;
            short unsigned int any_crashed;
            MPI_Allreduce(&crashed_, &any_crashed, MPI_LOR, MPI_process::get().comm());
            crashed = !!any_crashed;
#endif

            // if converged, we'll place a barrier to synchronize
#ifdef _MPI
            if (crashed) {
                MPI_process::get().barrier();
            }
#endif

            return crashed;

        }

        template<typename Mesh>
        static bool has_crashed(const typename Mesh::state_type &residual)
        {
            //
            // Check crash by looking at residual, i.e.,
            // return any(!isfinite(residual))
            //

            for (auto ri : residual) {
                if (!std::isfinite(ri)) {

                    // the residual is already shared by all MPI processes, so we
                    // do not have to MPI-reduce.. we'll place a barrier to
                    // synchronize the crash
#ifdef _MPI
                    MPI_process::get().barrier();
#endif
                    return true;
                }
            }

            return false;

        }

        template<typename StateType>
        static bool has_converged(const StateType &residual, scalar residual_threshold)
        {
            //
            // Check convergence by looking at the residual, i.e.,
            // all(abs(residual) < residual_threshold)
            //

            bool converged = true;
            for (auto r : residual) {
                if (std::abs(r) > residual_threshold) {
                    converged = false;
                    break;
                }
            }

            // the residual & threshold are already shared by all MPI processes, so we
            // do not have to MPI-reduce.. we'll place a barrier to
            // synchronize the convergence
#ifdef _MPI
            if (converged) {
                MPI_process::get().barrier();
            }
#endif

            return converged;

        }

        static bool time_hit(scalar t, scalar period, scalar sample_time)
        {
            static constexpr auto fac = 1e4;
            const auto m = mod_mat(t, period);
            const auto excess = m < sample_time - fac * eps;
            const auto defect = std::abs(m - period) < fac * eps;
            return excess || defect;
        }

        static void print_console_title(const std::string &title)
        {
            if (!title.empty()) {
                Console_logger::get() << "naiveDG::Simulator: \"" << title << "\"\n";
            }
            else {
                Console_logger::get() << "naiveDG::Simulator: \"your-title-here\"\n";
            }

#ifdef _MPI
            Console_logger::get() << "naiveDG::Simulator: using MPI with " << MPI_process::get().group_size() << " processes.\n";
#endif

#pragma omp parallel sections
            {
                Console_logger::get() << "naiveDG::Simulator: using OpenMP with " << omp_get_num_threads() << " threads per process.\n";
            }

            Console_logger::get() << std::flush;

        }

        template<class Mesh>
        static void write_solution(const Mesh &mesh, scalar t, std::size_t tick,
                                   bool mesh_updated,
                                   Binary_resultfile<scalar> &mesh_file,
                                   std::ofstream &timestamps_file,
                                   Binary_resultfile<scalar> &states_file,
                                   Binary_resultfile<scalar> &grads_file,
                                   Binary_resultfile<scalar> &statedots_file,
                                   const solution_options &sopts,
                                   bool final_solution = false)
        {
            Console_logger::get() << "naiveDG::Simulator: saving solution at tick = " << tick << "..." << std::endl;

            // timestamp (text format)
#ifdef _MPI
            if (MPI_process::get().master()) {
#endif
                timestamps_file << tick << ", " << t << ", " << mesh.residual();
#ifdef _MPI
            }
#endif

            // a possible p-adaptation or some other fundamental change may have
            // occurred during a call to mesh.update(). We have to start new
            // chapters in the result files if this happens
            if (mesh_updated) {
                if (sopts.save_mesh) {
                    Console_logger::get() << "naiveDG::Simulator: saving mesh..." << std::endl;
                    write_mesh(mesh, mesh_file);

                }

                if (sopts.save_states) {
                    states_file.new_chapter(mesh.states().size() * Mesh::state_type::size);
                }

                if (sopts.save_gradients) {
                    grads_file.new_chapter(mesh.states().size() * Mesh::gradient_type::size);
                }

                if (sopts.save_statedots) {
                    statedots_file.new_chapter(mesh.states().size() * Mesh::state_type::size);
                }

#ifdef _MPI
                if (MPI_process::get().master()) {
#endif
                    timestamps_file << ", mesh_update";
#ifdef _MPI
                }
#endif

            }


#ifdef _MPI
            if (MPI_process::get().master()) {
#endif
                timestamps_file << '\n';
#ifdef _MPI
            }
#endif


            // states (binary format)
            if (sopts.save_states) {
                Console_logger::get() << "naiveDG::Simulator: saving states..." << std::endl;
                states_file << mesh.states();

            }

            // gradients (binary format)
            if (sopts.save_gradients) {
                Console_logger::get() << "naiveDG::Simulator: saving gradients..." << std::endl;
                grads_file << mesh.gradients();

            }

            // statedots (binary format)
            if (sopts.save_statedots) {
                Console_logger::get() << "naiveDG::Simulator: saving statedots..." << std::endl;
                statedots_file << mesh.statedots();

            }


            // tec file
            if (sopts.create_tec) {
                // we have to flush all files before the Tec_writer can read them. Use 
                // unsafe_flush because we only need one barrier at the end (with flush,
                // we would have a barrier after each one)
                if (sopts.save_mesh) {
                    mesh_file.unsafe_flush();
                }
                if (sopts.save_states) {
                    states_file.unsafe_flush();
                }
                if (sopts.save_gradients) {
                    grads_file.unsafe_flush();
                }
                if (sopts.save_statedots) {
                    statedots_file.unsafe_flush();
                }

#ifdef _MPI
                MPI_process::get().barrier(); // needed after the flushes!

                if (MPI_process::get().master()) {
#endif
                    timestamps_file << std::flush;

                    const auto tec_filename = final_solution ? sopts.prefix_str() + "/solution.tec" :
                                                               sopts.prefix_str() + "/solution_tick_" + std::to_string(tick) + ".tec";

                    Console_logger::get() << "naiveDG::Simulator: creating tec file \"" << tec_filename << "\"..." << std::endl;

                    Tec_writer::write(sopts.tec_fmt, tec_filename, sopts.prefix_str());

#ifdef _MPI
                }
#endif

            }


        }

        template<class Mesh, class MonitorTeam>
        static void write_monitors(const Mesh &mesh, scalar t, std::size_t tick,
                                   bool mesh_updated,
                                   MonitorTeam &monitors,
                                   std::vector<std::ofstream> &monitor_files)
        {
            // a possible p-adaptation or some other fundamental change may have
            // occurred during a call to mesh.update(). For example point monitors
            // have to search for their point again in the new mesh configuration.
            if (mesh_updated) {
                for (auto &&m : monitors) {
                    m->resize(mesh);
                }
            }


            // write monitors (text format)
            auto mfile = monitor_files.begin();
            for (auto &&m : monitors) {
                // evaluate monitor
                m->peek(mesh, t);
#ifdef _MPI
                if (MPI_process::get().master()) {
#endif
                    // flush the file so that we can check the results immediately
                    *mfile++ << tick << ", " << t << ", " << *m << std::endl;
#ifdef _MPI
                }
#endif
            }


        }

        template<class Mesh>
        static void write_mesh(const Mesh &mesh, Binary_resultfile<scalar> &file)
        {
            //
            // A mesh file will have the following 4-chapter structure:
            // chapter0: a list of the mesh's elements' global indices.
            // chapter1: a list of triplets (nm_x, nm_y, nm_z) with
            //           the node_modes of the elements along each
            //           dimension (0 = Gauss, 1 = GLobatto).
            // chapter2: a list of triplets (p_x, p_y, p_z) with
            //           the polynomial degrees of the elements
            //           along each dimension.
            // chapter3: a list of global (cartesian) coordinates
            //           (x, y, z) of all of the mesh's elements' nodes.
            //
            // NOTE: all numbers have to be of type scalar.
            //

            const auto &num_elements = mesh.num_elements();

            // chapter0
            file.new_chapter(num_elements);
            file << mesh.template local_element_list<scalar>();

            // chapter1
            file.new_chapter(num_elements * 3);
            file << mesh.template local_element_node_modes<scalar>();

            // chapter2
            file.new_chapter(num_elements * 3);
            file << mesh.template local_element_polydegs<scalar>();

            // chapter3
            file.new_chapter(mesh.states().size() * 3);
            file << mesh.local_element_points();

        }

        template<class Mesh>
        static void write_description_intro(const Mesh &mesh, std::ofstream &file, const std::string &title)
        {
            file << "#\n";
            file << "# " << title << " (description file)\n";
            file << "#\n";
            file << '\n';


            auto t = std::time(nullptr);
            file << "launch_date_local = \"" << std::put_time(std::localtime(&t), "%a %b %d %H:%M:%S %Y %z") << "\"\n";
            file << "launch_date_UTC = \"" << std::put_time(std::gmtime(&t), "%a %b %d %H:%M:%S %Y %z") << "\"\n";


#ifdef _MPI
            file << "MPI_group_size = " << MPI_process::get().group_size() << '\n';
#endif

#pragma omp parallel sections
            {
                file << "OMP_num_threads = " << omp_get_num_threads() << '\n';
            }

            file << '\n';

            const auto state_labels = statetype2str<typename Mesh::state_type>();
            file << "state_labels =";
            for (const auto &sl : state_labels) {
                file << " \"" << sl << "\"";

            }
            file << '\n';

            const auto grad_labels = gradtype2str<typename Mesh::gradient_type>();
            file << "gradient_labels =";
            for (const auto &gl : grad_labels) {
                file << " \"" << gl << "\"";
            }
            file << '\n';


            file << '\n';

            // we always work in SI units, but we'll specify them anyways
            if_constexpr (Mesh::nondimensional) {
                file << "L_ref = " << mesh.references().L << " # m\n";
                file << "t_ref = " << mesh.references().t << " # s\n";
                file << "vel_ref = " << mesh.references().vel << " # m / s\n";
                file << "rho_ref = " << mesh.references().rho << " # kg / s\n";
                file << "p_ref = " << mesh.references().p << " # Pa\n";
                file << "T_ref = " << mesh.references().T << " # K\n";
                file << "nu_ref = " << mesh.references().nu << " # m^2 / s\n";

            }

            file << "gamma = " << mesh.references().gamma << '\n';
            file << "Rg = " << mesh.references().Rg << " # J / kg / K\n";

            file << '\n';

        }

        template<class Mesh>
        static void write_initial_condition(const Mesh &mesh, Binary_resultfile<scalar> &mesh_file, const solution_options &sopts)
        {

            Console_logger::get() << "naiveDG::Simulator: writing initial condition..." << std::endl;

            Binary_resultfile<scalar> initial_states_file;
            if (sopts.save_initial_states) {
                initial_states_file.open(sopts.prefix_str() + "/initial_states.bdat", mesh.states().size() * Mesh::state_type::size);
                initial_states_file << mesh.states();
            }

            Binary_resultfile<scalar> initial_grads_file;
            if (sopts.save_initial_gradients) {
                initial_grads_file.open(sopts.prefix_str() + "/initial_gradients.bdat", mesh.states().size() * Mesh::gradient_type::size);
                initial_grads_file << mesh.gradients();
            }

            Binary_resultfile<scalar> initial_statedots_file;
            if (sopts.save_initial_statedots) {
                initial_statedots_file.open(sopts.prefix_str() + "/initial_statedots.bdat", mesh.states().size() * Mesh::state_type::size);
                initial_statedots_file << mesh.statedots();
            }

            if (sopts.create_tec) {
                initial_states_file.close();
                initial_grads_file.close();
                initial_statedots_file.close();
                mesh_file.flush();

#ifdef _MPI
                if (MPI_process::get().master()) {
#endif
                    const std::string tec_filename = sopts.prefix_str() + "/initial_condition.tec";

                    Console_logger::get() << "naiveDG::Simulator: creating tec file \"" << tec_filename << "\"..." << std::endl;

                    Tec_writer::write(sopts.tec_fmt,
                        tec_filename,
                        "tec file for initial condition in folder " + sopts.prefix_str(),
                        mesh_file.filename(),
                        sopts.prefix_str() + "/description.dat",
                        initial_states_file.filename(),
                        initial_grads_file.filename(),
                        initial_statedots_file.filename(),
                        std::string{},
                        0u);

#ifdef _MPI
                }

#endif
            }
           
        }


    };


}


#endif
