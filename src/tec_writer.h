#ifndef _NAIVEDG_TEC_WRITER_H_
#define _NAIVEDG_TEC_WRITER_H_
#pragma once


#include <iostream>
#include <cstdlib>
#include <iomanip>


#include "env.h"


//
// Defines the Tec_writer class, used to create a .tec file from the files in a solution folder
//


namespace naiveDG
{
    enum class Tec_format
    {
        point,
        FEpoint,
    };


    class Tec_writer
    {
        //
        // Imports a solution & creates a "solution.tec" file. It only has one public
        // static function: Tec_writer::write. Its arguments should be the name
        // of the output tec file, the path to the folder that contains the
        // solution files, and the wtick ("write tick") we want to create a .tec
        // from (by default, it will look in $pwd and generate a .tec with the last wtick).
        //


    public:

        using wtick_type = Binary_results<scalar>::wtick_type;


        static void write(Tec_format tecfmt,
                          const std::string &tec_filename,
                          const std::string &tec_title,
                          const std::string &mesh_filename,
                          const std::string &labels_filename,
                          const std::string &states_filename = "",
                          const std::string &grads_filename = "",
                          const std::string &statedots_filename = "",
                          const std::string &timestamps_filename = "",
                          wtick_type wtick = -1)
        {
            write_impl(tecfmt, 
                       tec_filename, tec_title, 
                       mesh_filename, labels_filename,
                       states_filename, grads_filename, statedots_filename, timestamps_filename,
                       wtick);
        }


        static void write(Tec_format tecfmt, const std::string &tec_filename, const std::string &solution_path,
                          wtick_type wtick = -1)
        {
            // write with naiveDG's canonical filenames and tec_title
            write(tecfmt,
                  tec_filename,
                  "tec file for solution in folder " + solution_path,
                  solution_path + "/mesh.bdat",
                  solution_path + "/description.dat",
                  solution_path + "/states.bdat",
                  solution_path + "/gradients.bdat",
                  solution_path + "/statedots.bdat",
                  solution_path + "/timestamps.dat", 
                  wtick);
        }


    private:

        static void write_impl(Tec_format tecfmt,
                               const std::string &tec_filename,
                               const std::string &tec_title,
                               const std::string &mesh_filename,
                               const std::string &labels_filename,
                               const std::string &states_filename,
                               const std::string &grads_filename,
                               const std::string &statedots_filename,
                               const std::string &timestamps_filename,
                               wtick_type wtick) noexcept(false)
        {
            // import mesh (100% necessary)
            Binary_results<scalar> mesh(mesh_filename);


            // import labels (100% necessary)
            Paramfile labels(labels_filename);


            // import states (if existent)
            Binary_results<scalar> states;
            if (!states_filename.empty() && std_filesystem::exists(std_filesystem::status(std_filesystem::path(states_filename)))) {
                if (wtick == -1) {
                    states.read(states_filename, Binary_results<scalar>::mode::tail);
                }
                else {
                    states.read(states_filename, Binary_results<scalar>::mode::all);
                }

            }

            // import gradients (if existent)
            Binary_results<scalar> grads;
            if (!grads_filename.empty() && std_filesystem::exists(std_filesystem::status(std_filesystem::path(grads_filename)))) {
                if (wtick == -1) {
                    grads.read(grads_filename, Binary_results<scalar>::mode::tail);
                }
                else {
                    grads.read(grads_filename, Binary_results<scalar>::mode::all);
                }

            }

            // import statedots (if existent)
            Binary_results<scalar> statedots;
            if (!statedots_filename.empty() && std_filesystem::exists(std_filesystem::status(std_filesystem::path(statedots_filename)))) {
                if (wtick == -1) {
                    statedots.read(statedots_filename, Binary_results<scalar>::mode::tail);
                }
                else {
                    statedots.read(statedots_filename, Binary_results<scalar>::mode::all);
                }

            }


            // import timestamps (if existent)
            std::ifstream timestamps;
            if (!timestamps_filename.empty() && std_filesystem::exists(std_filesystem::status(std_filesystem::path(timestamps_filename)))) {
                timestamps.open(timestamps_filename);

                if (!timestamps.is_open()) {
                    std::runtime_error excp("naiveDG::Tec_writer::write_impl: cannot open timestamps file.");
                    std::cerr << excp.what() << std::endl;
                    throw excp;
                }

            }

            // create tec file
            create_tec(tecfmt,
                       tec_filename, tec_title,
                       mesh, states, grads, statedots, labels, timestamps,
                       wtick);

        }


        static void create_tec(Tec_format tecfmt,
                               const std::string &tec_filename,
                               const std::string &tec_title,
                               const Binary_results<scalar> &mesh,
                               const Binary_results<scalar> &states,
                               const Binary_results<scalar> &grads,
                               const Binary_results<scalar> &statedots,
                               const Paramfile &labels,
                               std::ifstream &timestamps,
                               wtick_type wtick) noexcept(false)
        {

            // check that the number of processes was the same for every file...
            const auto group_size = mesh.group_size();
            if ((!states.empty() && group_size != states.group_size()) ||
                (!grads.empty() && group_size != grads.group_size()) ||
                (!statedots.empty() && group_size != statedots.group_size())) {

                std::runtime_error excp("naiveDG::Tec_writer::create_tec: group_size is incoherent in the provided solution files.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            // open tec file and set precision
            std::ofstream tec_file(tec_filename);
            if (!tec_file.is_open()) {
                std::runtime_error excp("naiveDG::Tec_writer::create_tec: cannot create tec file.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
            tec_file << std::setprecision(std::numeric_limits<scalar>::digits10 + 1);
            tec_file << std::scientific;


            // title and variables
            tec_file << "TITLE = \"" << tec_title << "\"\n";
            tec_file << "VARIABLES = \"x\", \"y\", \"z\"";

            std::size_t state_unit_size{ 0 }; // = 5 for NS, = 6 for RANS-SA, etc
            std::vector<std::string> state_labels;
            if (!states.empty() || !statedots.empty()) {
                state_labels = labels.get<std::vector<std::string>>("state_labels");
                state_unit_size = state_labels.size();
            }

            if (!states.empty()) {
                for (const auto &sl : state_labels) {
                    tec_file << ", \"" << sl << '\"';
                }
            }

            std::size_t grad_unit_size{ 0 }; // = 15 for NS, = 18 for RANS-SA, etc
            if (!grads.empty()) {
                const auto grad_labels = labels.get<std::vector<std::string>>("gradient_labels");
                grad_unit_size = grad_labels.size();

                for (const auto &gl : grad_labels) {
                    tec_file << ", \"" << gl << '\"';
                }

            }

            if (!statedots.empty()) {
                for (const auto &sl : state_labels) {
                    tec_file << ", \"d" << sl << "_dt\"";
                }

            }

            tec_file << '\n';


            // calculate the chapter and line of the solution files we want to write
            // (either from the states or grads or statedots file, they should be
            // totally synchronized)
            std::size_t sol_chapter{ 0u };
            std::size_t sol_line{ 0u };
            if (!states.empty()) {
                std::tie(sol_chapter, sol_line) = states.wtick2loc(wtick);
            }
            else if (!grads.empty()) {
                std::tie(sol_chapter, sol_line) = grads.wtick2loc(wtick);
            }
            else if (!statedots.empty()) {
                std::tie(sol_chapter, sol_line) = statedots.wtick2loc(wtick);
            }

            // calculate the mesh chapter we want to write. It is the timestamps
            // file the one that controls the mesh chapter
            const auto mesh_global_indices_chapter = calculate_mesh_chapter(mesh, timestamps, wtick);
            const auto mesh_nodemodes_chapter = mesh_global_indices_chapter + 1;
            const auto mesh_polydegs_chapter = mesh_global_indices_chapter + 2;
            const auto mesh_coords_chapter = mesh_global_indices_chapter + 3;


            // the FEpoint mode is different for 2d and 3d meshes, and does not work for FV and 1d meshes, so we need this tweak...
            bool mesh2d = false;
            char dir2d = '-';
            if (tecfmt == Tec_format::FEpoint) {
                // for the FEpoint mode, we'll define a global zone of sub-elements (mini-elements defined by 
                // the points, this is, the high-order-nodes, of the actual elements). We first need to count
                // all of them.
                auto num_subelements = std::size_t{ 0u };
                auto num_points = std::size_t{ 0u };
                for (auto pcount = 0; pcount < group_size; ++pcount) {
                    const auto &all_polydegs_xyz = mesh(mesh_polydegs_chapter, 0, pcount);
                    const auto num_elements = mesh(mesh_global_indices_chapter, 0, pcount).size();
                    for (auto ecount = 0u; ecount < num_elements; ++ecount) {
                        const auto N = static_cast<std::size_t>(all_polydegs_xyz[3 * ecount] + 1);
                        const auto M = static_cast<std::size_t>(all_polydegs_xyz[3 * ecount + 1] + 1);
                        const auto R = static_cast<std::size_t>(all_polydegs_xyz[3 * ecount + 2] + 1);

                        if ((N == 1 && M == 1) || (N == 1 && R == 1) || (M == 1 && R == 1)) {
                            std::cerr << "naiveDG::Tec_writer: WARNING, \"Tec_format::FEpoint\" is not supported for finite volume or 1d solutions, "
                                         "reverting to \"Tec_format::point\"..." << std::endl;
                            tecfmt = Tec_format::point;
                            goto writing_loop;
                        }

                        if (N == 1 && !mesh2d) {
                            mesh2d = true;
                            dir2d = 'x';
                        }
                        else if (N == 1 && mesh2d && dir2d != 'x') {
                            std::runtime_error excp("naiveDG::Tec_writer: inconsistent 2d mesh specification. The inactive dimension is not always the same.");
                            std::cerr << excp.what() << std::endl;
                            throw excp;
                        }

                        if (M == 1 && !mesh2d) {
                            mesh2d = true;
                            dir2d = 'y';
                        }
                        else if (M == 1 && mesh2d && dir2d != 'y') {
                            std::runtime_error excp("naiveDG::Tec_writer: inconsistent 2d mesh specification. The inactive dimension is not always the same.");
                            std::cerr << excp.what() << std::endl;
                            throw excp;
                        }

                        if (R == 1 && !mesh2d) {
                            mesh2d = true;
                            dir2d = 'z';
                        }
                        else if (R == 1 && mesh2d && dir2d != 'z') {
                            std::runtime_error excp("naiveDG::Tec_writer: inconsistent 2d mesh specification. The inactive dimension is not always the same.");
                            std::cerr << excp.what() << std::endl;
                            throw excp;
                        }

                        num_points += N * M * R;
                        num_subelements += (N > 1u ? N - 1u : 1u) * (M > 1u ? M - 1u : 1u) * (R > 1u ? R - 1u : 1u);

                    }
 
                }

                if (!mesh2d) {
                    tec_file << "ZONE T = \"FLUID\", E = " << num_subelements << ", N = " << num_points << ", ET = BRICK, F = FEPOINT\n";
                }
                else {
                    tec_file << "ZONE T = \"FLUID\", E = " << num_subelements << ", N = " << num_points << ", ET = QUADRILATERAL, F = FEPOINT\n";
                }

            }


            writing_loop:
            for (auto pcount = 0; pcount < group_size; ++pcount) {
                // nodemodes, polydegs and coordinates
                const auto &all_global_indices = mesh(mesh_global_indices_chapter, 0, pcount);
                const auto &all_nodemodes_xyz = mesh(mesh_nodemodes_chapter, 0, pcount);
                const auto &all_polydegs_xyz = mesh(mesh_polydegs_chapter, 0, pcount);
                const auto &all_coords_xyz = mesh(mesh_coords_chapter, 0, pcount);

                // per element
                const auto num_elements = all_global_indices.size();
                std::size_t eoffset_coords = 0u;
                std::size_t eoffset_states = 0u;
                std::size_t eoffset_grads = 0u;
                for (auto ecount = 0u; ecount < num_elements; ++ecount) {
                    const auto N = static_cast<std::size_t>(all_polydegs_xyz[3 * ecount] + 1);
                    const auto M = static_cast<std::size_t>(all_polydegs_xyz[3 * ecount + 1] + 1);
                    const auto R = static_cast<std::size_t>(all_polydegs_xyz[3 * ecount + 2] + 1);
                    const auto total_points = N * M * R;


                    if (tecfmt == Tec_format::point) {
                        // in the point mode, we have one ZONE per element
                        const auto global_index = static_cast<std::size_t>(all_global_indices[ecount]);

                        const auto node_mode_x = static_cast<unsigned short>(all_nodemodes_xyz[3 * ecount]);
                        const auto node_mode_y = static_cast<unsigned short>(all_nodemodes_xyz[3 * ecount + 1]);
                        const auto node_mode_z = static_cast<unsigned short>(all_nodemodes_xyz[3 * ecount + 2]);

                        tec_file << "ZONE I = " << N << ", J = " << M << ", K = " << R << ", F = POINT";
                        tec_file << ", T = \"" << global_index << '-' << node_mode_x << node_mode_y << node_mode_z << "\"\n";

                    }


                    // per point of the element's common grid
                    for (auto pointcount = 0u; pointcount < total_points; ++pointcount) {
                        const auto coffset = eoffset_coords + 3 * pointcount;
                        const auto &x = all_coords_xyz[coffset];
                        const auto &y = all_coords_xyz[coffset + 1];
                        const auto &z = all_coords_xyz[coffset + 2];

                        const auto x_final = std::abs(x) > 10. * eps ? x : 0.;
                        const auto y_final = std::abs(y) > 10. * eps ? y : 0.;
                        const auto z_final = std::abs(z) > 10. * eps ? z : 0.;

                        tec_file << ' ' << x_final << ' ' << y_final << ' ' << z_final;

                        if (!states.empty()) {
                            const auto &allstates = states(sol_chapter, sol_line, pcount);
                            const auto soffset = eoffset_states + state_unit_size * pointcount;
                            for (auto scount = 0u; scount < state_unit_size; ++scount) {
                                tec_file << ' ' << allstates[soffset + scount];
                            }

                        }

                        if (!grads.empty()) {
                            const auto &allgrads = grads(sol_chapter, sol_line, pcount);
                            const auto goffset = eoffset_grads + grad_unit_size * pointcount;
                            for (auto gcount = 0u; gcount < grad_unit_size; ++gcount) {
                                tec_file << ' ' << allgrads[goffset + gcount];
                            }

                        }

                        if (!statedots.empty()) {
                            const auto &allstatedots = statedots(sol_chapter, sol_line, pcount);
                            const auto soffset = eoffset_states + state_unit_size * pointcount;
                            for (auto scount = 0u; scount < state_unit_size; ++scount) {
                                tec_file << ' ' << allstatedots[soffset + scount];
                            }

                        }


                        tec_file << '\n';

                    }
                    eoffset_coords += 3 * total_points;
                    eoffset_states += state_unit_size * total_points;
                    eoffset_grads += grad_unit_size * total_points;

                }

            }


            // for the FEpoint mode, we now need to write the connections
            // between the points
            if (tecfmt == Tec_format::FEpoint) {
                auto  global_FEpointcount = std::size_t{ 1u }; // points are one-based in the .tec

                for (auto pcount = 0; pcount < group_size; ++pcount) {
                    const auto &all_global_indices = mesh(mesh_global_indices_chapter, 0, pcount);
                    const auto &all_polydegs_xyz = mesh(mesh_polydegs_chapter, 0, pcount);
                    const auto num_elements = all_global_indices.size();

                    // per element
                    for (auto ecount = 0u; ecount < num_elements; ++ecount) {
                        const auto N = static_cast<std::size_t>(all_polydegs_xyz[3 * ecount] + 1);
                        const auto M = static_cast<std::size_t>(all_polydegs_xyz[3 * ecount + 1] + 1);
                        const auto R = static_cast<std::size_t>(all_polydegs_xyz[3 * ecount + 2] + 1);

                        // num subelements and increments along each dimension
                        std::size_t di;
                        std::size_t num_subelements_along_x;
                        if (N > 1u) {
                            di = 1u;
                            num_subelements_along_x = N - 1u;
                        }
                        else {
                            di = 0u;
                            num_subelements_along_x = 1u;
                        }

                        std::size_t dj;
                        std::size_t num_subelements_along_y;
                        if (M > 1u) {
                            dj = N;
                            num_subelements_along_y = M - 1u;
                        }
                        else {
                            dj = 0u;
                            num_subelements_along_y = 1u;
                        }

                        std::size_t dk;
                        std::size_t num_subelements_along_z;
                        if (R > 1u) {
                            dk = N * M;
                            num_subelements_along_z = R - 1u;
                        }
                        else {
                            dk = 0u;
                            num_subelements_along_z = 1u;
                        }
 
                        // per subelement
                        for (auto se_k = 0u; se_k < num_subelements_along_z; ++se_k) {
                            for (auto se_j = 0u; se_j < num_subelements_along_y; ++se_j) {
                                for (auto se_i = 0u; se_i < num_subelements_along_x; ++se_i) {

                                    // vertices of the subelement
                                    const auto v1 = global_FEpointcount;
                                    const auto v2 = v1 + di;
                                    const auto v3 = v2 + dj;
                                    const auto v4 = v1 + dj;

                                    const auto v5 = v1 + dk;
                                    const auto v6 = v2 + dk;
                                    const auto v7 = v3 + dk;
                                    const auto v8 = v4 + dk;

                                    if (!mesh2d) {
                                        tec_file << v1 << ' ' << v2 << ' ' << v3 << ' ' << v4 << ' ' << v5 << ' ' << v6 << ' ' << v7 << ' ' << v8 << '\n';
                                    }
                                    else if (dir2d == 'x') {
                                        tec_file << v1 << ' ' << v3 << ' ' << v7 << ' ' << v5 << '\n';
                                    }
                                    else if (dir2d == 'y') {
                                        tec_file << v1 << ' ' << v2 << ' ' << v6 << ' ' << v5 << '\n';
                                    }
                                    else if (dir2d == 'z') {
                                        tec_file << v1 << ' ' << v2 << ' ' << v3 << ' ' << v4 << '\n';
                                    }

                                    ++global_FEpointcount;

                                }
                                global_FEpointcount += di;

                            }
                            global_FEpointcount += dj;

                        }
                        global_FEpointcount += dk;

                    }

                }

            }


        }


        static std::size_t calculate_mesh_chapter(const Binary_results<scalar> &mesh,
                                                  std::ifstream &timestamps,
                                                  wtick_type wtick)
        {
            //
            // A mesh is represented by 4 chapters of a Binary_results object. Each
            // time there is a "mesh_update" indicated in the timestamps, the mesh was
            // updated and a new block of 4 chapters was written to the Binary_resultfile.
            //

            if ((wtick != -1) && timestamps.is_open()) {
                std::string line;
                if (wtick < 0) {
                    // wtick support negative indexing, convert to positive by
                    // counting the number of lines in the timestamps
                    std::size_t num_timestamps{ 0u };
                    while (std::getline(timestamps, line)) {
                        ++num_timestamps;
                    }
                    wtick += num_timestamps;

                    // return to the beginning of the timestamps, to read again
                    timestamps.clear();
                    timestamps.seekg(0, std::ios::beg);

                }

                // now get the chapter
                if (wtick >= 0) {
                    const auto wtick_positive = static_cast<std::size_t>(wtick);
                    auto linecount = 0u;
                    auto mesh_chaptercount = 0u;
                    while (std::getline(timestamps, line)) {
                        if (line.find("mesh_update") != std::string::npos) {
                            mesh_chaptercount += 4; // a mesh is represented by 4 chapters

                        }
                        if (wtick_positive == linecount) {
                            break;
                        }
                        ++linecount;
                    }

                    return mesh_chaptercount;
                }

            }

            // return the last written mesh
            // (either because there are no timestamps,
            // the wtick was -1 or invalid)
            return mesh.num_chapters() - 4;

        }


    };


    //
    // String utility
    //

#define _STR2ENUM(_ENUM, _S) if (str == #_S) return _ENUM::_S;

    inline Tec_format str2Tec_format(const std::string &str) noexcept(false)
    {
        _STR2ENUM(Tec_format, point)
        _STR2ENUM(Tec_format, FEpoint)

        std::runtime_error excp("naiveDG::str2Tec_format: undefined Tec_format.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    // macro cleanup
#undef _STR2ENUM


}


#endif