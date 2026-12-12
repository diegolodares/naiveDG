#ifndef NAIVEDG_IBVP_H
#define NAIVEDG_IBVP_H
#pragma once


#include "threed/meshes.h"

std::size_t NUM_DONOR_ATTEMPTS = 1000u;
double WALL_DISTANCE_INSIDE = 0.;

#include "immersed_boundaries/donor_points_cloud.h"

// for the test
#include "tr7/base/rotation_primitives.h"
#include "threed/case_launcher.h"


//
// IBVP method.
//


namespace naiveDG {


struct Penalty_solid
{
    Penalty_solid(const Paramfile &pf, const std::string &structname)
    {
        if (pf.fieldnames(structname).empty()) {
            momentum = pf.get<scalar>(structname);
            K = momentum;
            rhonu_tilde = momentum;
        }
        else {
            const auto structname_dot = structname + '.';
            pf.try_get(structname_dot + "momentum", momentum);
            pf.try_get(structname_dot + "K", K);
            pf.try_get(structname_dot + "rhonu_tilde", rhonu_tilde);
            pf.try_get(structname_dot + "nabla2_momentum", nabla2_momentum);
            pf.try_get(structname_dot + "nabla_momentum", nabla_momentum);
            pf.try_get(structname_dot + "nabla2_K", nabla2_K);
            pf.try_get(structname_dot + "nabla_K", nabla_K);
            pf.try_get(structname_dot + "nabla2_rhonutilde", nabla2_rhonutilde);
            pf.try_get(structname_dot + "nabla_rhonutilde", nabla_rhonutilde);
        }

#ifdef _MPI
        if (MPI_process::get().master()) {
#endif
            std::cout << structname << ".momentum = " << momentum << '\n'
                      << structname << ".K = " << K << '\n'
                      << structname << ".rhonu_tilde = " << rhonu_tilde << '\n'
                      << structname << ".nabla2_momentum = " << nabla2_momentum << '\n'
                      << structname << ".nabla_momentum = " << nabla_momentum << '\n'
                      << structname << ".nabla2_K = " << nabla2_K << '\n'
                      << structname << ".nabla_K = " << nabla_K << '\n'
                      << structname << ".nabla2_rhonutilde = " << nabla2_rhonutilde << '\n'
                      << structname << ".nabla_rhonutilde = " << nabla_rhonutilde << '\n';

#ifdef _MPI
        }
#endif

        _nablas_nonzero = nabla2_momentum != 0. ||
                          nabla_momentum != 0. ||
                          nabla2_K != 0. ||
                          nabla_K != 0. ||
                          nabla2_rhonutilde != 0. ||
                          nabla_rhonutilde != 0.;
    }

    scalar momentum{ 0 };
    scalar K{ 0 };
    scalar rhonu_tilde{ 0 };
    scalar nabla2_momentum{ 0 };
    scalar nabla_momentum{ 0 };
    scalar nabla2_K{ 0 };
    scalar nabla_K{ 0 };
    scalar nabla2_rhonutilde{ 0 };
    scalar nabla_rhonutilde{ 0 };

    const bool &nablas_nonzero() const
    {
        return _nablas_nonzero;
    }

private:

    bool _nablas_nonzero;
};


struct Penalty_wallmodel
{
    Penalty_wallmodel(const Paramfile &pf, const std::string &structname)
    {
        if (pf.fieldnames(structname).empty()) {
            rho = pf.get<scalar>(structname);
            momentum = rho;
            E = rho;
            rhonu_tilde = rho;
        }
        else {
            const auto structname_dot = structname + '.';
            pf.try_get(structname_dot + "rho", rho);
            pf.try_get(structname_dot + "momentum", momentum);
            pf.try_get(structname_dot + "velocity", velocity);
            pf.try_get(structname_dot + "E", E);
            pf.try_get(structname_dot + "K", K);
            pf.try_get(structname_dot + "V2", V2);
            pf.try_get(structname_dot + "rhonu_tilde", rhonu_tilde);
            pf.try_get(structname_dot + "nu_tilde", nu_tilde);
        }

#ifdef _MPI
        if (MPI_process::get().master()) {
#endif
            std::cout << structname << ".rho = " << rho << '\n'
                      << structname << ".momentum = " << momentum << '\n'
                      << structname << ".velocity = " << velocity << '\n'
                      << structname << ".E = " << E << '\n'
                      << structname << ".K = " << K << '\n'
                      << structname << ".V2 = " << V2 << '\n'
                      << structname << ".rhonu_tilde = " << rhonu_tilde << '\n'
                      << structname << ".nu_tilde = " << nu_tilde << '\n';
#ifdef _MPI
        }
#endif

        _nonzero = rho != 0. ||
                   momentum != 0. ||
                   velocity != 0. ||
                   E != 0. ||
                   K != 0. ||
                   V2 != 0. ||
                   rhonu_tilde != 0. ||
                   nu_tilde != 0.;
    }

    scalar rho{ 0 };
    scalar momentum{ 0 };
    scalar velocity{ 0 };
    scalar E{ 0 };
    scalar K{ 0 };
    scalar V2{ 0 };
    scalar rhonu_tilde{ 0 };
    scalar nu_tilde{ 0 };

    const bool &nonzero() const
    {
        return _nonzero;
    }

private:

    bool _nonzero;
};


enum class IBVP_node_marker_type : unsigned
{
    //
    // The types of marked nodes we can have in the
    // IBVP method.
    //

    unpenalized = 0u,
    penalized_with_solid = 1u,
    penalized_with_wallmodel = 2u,
    subcell_completely_surrounded = 3u,
};


template<typename IBVPElementType>
class Fake_IBVP_external_just_to_build_donor_points_cloud
{
    //
    // A class to mock an "IBVP_element" as if it were an
    // "IB_external" (see "ib_externals.h"), just to build
    // the donor points cloud.
    //

public:

    Fake_IBVP_external_just_to_build_donor_points_cloud(IBVPElementType &element) :
        _element{ element },
        _num_wallmodel_points{ static_cast<std::size_t>(
                                   std::count(_element.nodemarkers().cbegin(),
                                              _element.nodemarkers().cend(),
                                              IBVP_node_marker_type::penalized_with_wallmodel)) }
    {
        _wallmodel_coordinates.reserve(_num_wallmodel_points);
        for (auto ijk = 0u; ijk < element.coordinates().size(); ++ijk) {
            if (_element.nodemarkers()[ijk] == IBVP_node_marker_type::penalized_with_wallmodel) {
                _wallmodel_coordinates.push_back(_element.coordinates()[ijk]);
            }
        }
    }

    const std::size_t& total_points() const
    {
        //
        // Returns just the number of points that are penalized by the wall model formula.
        //

        return _num_wallmodel_points;
    }

    const std::vector<Vector3d>& side_coordinates() const
    {
        //
        // Returns the coordinates of the points that are penalized by the wall model formula.
        //

        return _wallmodel_coordinates;
    }

    template<typename... Args>
    void cloud_key(Args&&... args)
    {
        _element.cloud_key(std::forward<Args>(args)...);
    }

    template<typename... Args>
    void ib_geometric_info(Args&&... args)
    {
        _element.ib_geometric_info(std::forward<Args>(args)...);
    }

private:

    IBVPElementType &_element;
    std::size_t _num_wallmodel_points;
    std::vector<Vector3d> _wallmodel_coordinates;
};


template<class ParentMeshType>
class IBVP_mesh : public ParentMeshType
{
    //
    // Mesh for the IBVP method.
    //

public:

    using base_type = ParentMeshType;
    using typename base_type::state_type;
    using typename base_type::element_holder_type;
    using typename base_type::element_interface_type;
    using typename base_type::thermo_type;
    using typename base_type::face_interface_type;
    using typename base_type::state_vector_type;
#ifdef _MPI
    using typename base_type::MPI_border_type;
    using typename base_type::MPI_face_type;
#endif
    using typename base_type::linear_system_type;
    using typename base_type::linear_system_size_type;
    using typename base_type::linear_system_scalar_type;


    using ib_external_interface_type = Fake_IBVP_external_just_to_build_donor_points_cloud<typename base_type::element_type>;


    using donor_points_cloud_type = Donor_points_cloud<IBVP_mesh>;

    static constexpr auto RANS = is_RANS_mesh<ParentMeshType>::value;

    static constexpr auto nondimensional = ParentMeshType::nondimensional;

    template<typename External>
    using boundary_face_type = typename ParentMeshType::template boundary_face_type<External>;


    // RANS
    template<typename... Args,
             bool RANS_ = RANS,
             typename std::enable_if_t<RANS_>* = nullptr>
    IBVP_mesh(const Immersed_solid &solid,
              scalar wallmodel_layer_width,
              const std::array<scalar, 2> &donor_distance_limits,
              scalar min_boundary_wall_distance,
              bool mark_subcell_completely_surrounded,
              bool mark_solid_elements_if_any_inside,
              bool mark_solid_elements_if_any_inside_or_wall,
              Args&&... args) :
        base_type(Wall_distance_field(solid), std::forward<Args>(args)...),
        _solid{ solid },
        _wallmodel_layer_width{ wallmodel_layer_width },
        _donor_distance_limits{ donor_distance_limits },
        _min_boundary_wall_distance{ min_boundary_wall_distance },
        _donor_points_cloud(*this)
    {
        const auto wtbegin = Timer::start();
        Console_logger::get() << "naiveDG::IBVP_mesh: building the IBVP mesh... " << std::endl;

        std::vector<ib_external_interface_type> wallmodel_elements_as_externals;
        const auto nels = this->num_elements();

        for (auto el = 0u; el < nels; ++el) {
            auto &element = this->retrieve_element(el);
            auto is_wallmodel_element = false;
            auto any_inside = false;
            auto any_inside_or_wall = false;
            for (auto ijk = 0u; ijk < element.coordinates().size(); ++ijk) {
                const auto &xyz = element.coordinates()[ijk];
                if (solid.is_inside(xyz)) {
                    any_inside = true;
                    any_inside_or_wall = true;
                    element.nodemarkers()[ijk] = IBVP_node_marker_type::penalized_with_solid;
                }
                else {
                    // MIRA ESTOY HASTA LA POLLA DE ESTO!
                    if (solid.name() == "bump" && (xyz.x() < 0.3 || xyz.x() > 1.2)) {
                        continue;
                    }

                    const auto [surface_point, _] = solid.project_onto_surface(xyz); (void)_;
                    if (distance(surface_point, xyz) <= _wallmodel_layer_width) {
                        is_wallmodel_element = true;
                        any_inside_or_wall = true;
                        element.nodemarkers()[ijk] = IBVP_node_marker_type::penalized_with_wallmodel;
                    }
                }
            }

            if (mark_solid_elements_if_any_inside && any_inside) {
                for (auto ijk = 0u; ijk < element.coordinates().size(); ++ijk) {
                    element.nodemarkers()[ijk] = IBVP_node_marker_type::penalized_with_solid;
                }
            }

            if (mark_solid_elements_if_any_inside_or_wall && any_inside_or_wall) {
                is_wallmodel_element = true;
                std::for_each(element.nodemarkers().begin(),
                              element.nodemarkers().end(),
                              [](auto &marker)
                              {
                                   if (marker == IBVP_node_marker_type::unpenalized) {
                                        marker = IBVP_node_marker_type::penalized_with_wallmodel;
                                   }
                              });
            }

            if (is_wallmodel_element) {
                element.donor_points_cloud(&_donor_points_cloud);
                wallmodel_elements_as_externals.emplace_back(element);
            }
        }

        Console_logger::get() << " done in " << Timer::stop(wtbegin) << " seconds." << std::endl;


        const auto wtbegin_donors = Timer::start();
        Console_logger::get() << "naiveDG::IBVP_mesh: building the donor points cloud... " << std::endl;

        std::vector<ib_external_interface_type *> wallmodel_elements_as_externals_ptrs(wallmodel_elements_as_externals.size());
        std::transform(wallmodel_elements_as_externals.begin(), wallmodel_elements_as_externals.end(),
                       wallmodel_elements_as_externals_ptrs.begin(),
                       [](auto &el) { return &el; });

        _donor_points_cloud.build(wallmodel_elements_as_externals_ptrs, solid, donor_distance_limits, min_boundary_wall_distance);

        Console_logger::get() << " done in " << Timer::stop(wtbegin_donors) << " seconds." << std::endl;


        // for subcell elements
        if (base_type::element_type::has_subcells && mark_subcell_completely_surrounded) {
            const auto wtbegin_subcells_completely_surrounded = Timer::start();
            Console_logger::get() << "naiveDG::IBVP_mesh: marking subcells completely surrounded... " << std::endl;

#pragma omp parallel for schedule(runtime)
            for (auto el = 0u; el < nels; ++el) {
                auto &element = this->retrieve_element(el);
                const auto sc_left = element.side_coordinates(side::left);
                const auto sc_right = element.side_coordinates(side::right);
                const auto sc_bottom = element.side_coordinates(side::bottom);
                const auto sc_top = element.side_coordinates(side::top);
                const auto sc_front = element.side_coordinates(side::front);
                const auto sc_back = element.side_coordinates(side::back);
                const auto N = element.interp_x().num_points();
                const auto M = element.interp_y().num_points();
                const auto R = element.interp_z().num_points();

                for (auto k = 0u; k < R; ++k) {
                    for (auto j = 0u; j < M; ++j) {
                        for (auto i = 0u; i < N; ++i) {
                            const auto ijk = i + N * (j + M * k);

                            if (element.nodemarkers()[ijk] == IBVP_node_marker_type::penalized_with_solid) {
                                  bool surrounded_left, surrounded_right;
                                  if (i == 0u) {
                                      surrounded_left = solid.is_inside(sc_left[j + M * k]);
                                  }
                                  else {
                                      surrounded_left = element.nodemarkers()[i - 1u + N * (j + M * k)] == IBVP_node_marker_type::penalized_with_solid;
                                  }
                                  if (i == N - 1u) {
                                      surrounded_right = solid.is_inside(sc_right[j + M * k]);
                                  }
                                  else {
                                      surrounded_right = element.nodemarkers()[i + 1u + N * (j + M * k)] == IBVP_node_marker_type::penalized_with_solid;
                                  }
                                  const auto surrounded_x = surrounded_left && surrounded_right;


                                  bool surrounded_front, surrounded_back;
                                  if (j == 0u) {
                                      surrounded_front = solid.is_inside(sc_front[i + N * k]);
                                  }
                                  else {
                                      surrounded_front = element.nodemarkers()[i + N * (j - 1u + M * k)] == IBVP_node_marker_type::penalized_with_solid;
                                  }
                                  if (j == M - 1u) {
                                      surrounded_back = solid.is_inside(sc_back[i + N * k]);
                                  }
                                  else {
                                      surrounded_back = element.nodemarkers()[i + N * (j + 1u + M * k)] == IBVP_node_marker_type::penalized_with_solid;
                                  }
                                  const auto surrounded_y = surrounded_front && surrounded_back;

                                  bool surrounded_bottom, surrounded_top;
                                  if (k == 0u) {
                                      surrounded_bottom = solid.is_inside(sc_bottom[i + N * j]);
                                  }
                                  else {
                                      surrounded_bottom = element.nodemarkers()[i + N * (j + M * (k - 1u))] == IBVP_node_marker_type::penalized_with_solid;
                                  }
                                  if (k == R - 1u) {
                                      surrounded_top = solid.is_inside(sc_top[i + N * j]);
                                  }
                                  else {
                                      surrounded_top = element.nodemarkers()[i + N * (j + M * (k + 1u))] == IBVP_node_marker_type::penalized_with_solid;
                                  }
                                  const auto surrounded_z = surrounded_top && surrounded_bottom;

                                  if (surrounded_x && surrounded_y && surrounded_z) {
                                      element.nodemarkers()[ijk] = IBVP_node_marker_type::subcell_completely_surrounded;
                                  }
                            }
                        }
                    }
                }
            }

            Console_logger::get() << " done in " << Timer::stop(wtbegin_subcells_completely_surrounded) << " seconds." << std::endl;
        }
    }


    bool is_locally_disconnected(const element_interface_type *el) const
    {
        //
        // Just to build the donor points cloud: returns true if an element has ANY
        // penalized node.
        //

        const auto *element = dynamic_cast<const typename base_type::element_type *>(el);
        return std::any_of(element->nodemarkers().cbegin(), element->nodemarkers().cend(),
                           [](auto m) { return m != IBVP_node_marker_type::unpenalized; });
    }


private:

    const Immersed_solid &_solid;
    const scalar _wallmodel_layer_width;
    const std::array<scalar, 2> _donor_distance_limits;
    const scalar _min_boundary_wall_distance;
    donor_points_cloud_type _donor_points_cloud;


    struct Wall_distance_field
    {
        //
        // A helper functor to calculate wall distances. Defines a field
        // walldist = f(x, y, z). To be used in a RANS context.
        //

        Wall_distance_field(const Immersed_solid &solid) : _solid{ solid } {}

        scalar operator()(scalar x, scalar y, scalar z) const
        {
            return _solid.wall_distance(Vector3d{ x, y, z });
        }

     private:

         const Immersed_solid &_solid;
     };


public:

    const state_vector_type& operator()(scalar t) override
    {
        //
        // TEMP: I've copied here the main routine of Basic_mesh, for now. We have to see how to
        //       split Basic_mesh's operator() into mini-functions so that other meshes can do
        //       things like IBVP_mesh does (in this case, we evaluate the donor_points_cloud during
        //       the simulation).
        //
        using element_type = typename base_type::element_type;

        // reset statedots & gradients chunks, in the future, we'll be able to write (with #include <execution>)
        // std::fill(std::execution::par_unseq, _chunk.begin(), _chunk.end(), 0.);
#pragma omp parallel
        {
#pragma omp for schedule(static) nowait
            for (auto count = 0; count < this->_num_states; ++count) {
                this->_statedots[count] = 0.;
            }
#pragma omp for schedule(static)
            for (auto count = 0; count < this->_num_states; ++count) {
                this->_gradients[count] = 0.;
            }
        }


#ifdef _MPI

        // *** "Alternative": take the following 6 loops
        //     from here and copy them at the end of "initialize"
        //     and "push_states"

#pragma omp parallel for schedule(runtime)
        for (auto count = 0; count < this->_num_sender_elements; ++count) {
            call<element_holder_type>([](element_type &el, scalar t) { return el.state(t); }, this->sender_elements[count], t);
        }

        for (auto &&border : this->borders) {
            border.state_ping(t);
        }
#endif



#pragma omp parallel for schedule(runtime)
        for (auto count = 0; count < this->_num_nonsender_elements; ++count) {
            call<element_holder_type>([](element_type &el, scalar t) { return el.state(t); }, this->elements[count], t);
        }


        _donor_points_cloud.state(t);


#pragma omp parallel
        {
#pragma omp for schedule(runtime)
            for (auto count = 0; count < this->_num_externals; ++count) {
                this->externals[count]->state(t);
            }
#pragma omp for schedule(runtime)
            for (auto count = 0; count < this->_num_nonMPI_faces; ++count) {
                this->faces[count]->state(t);
            }
        }


#ifdef _MPI
        for (auto &&border : this->borders) {
            border.state_wait(t);
        }
        // *** end of "Alternative"


#pragma omp parallel for schedule(runtime)
        for (auto count = 0; count < this->_num_sender_elements; ++count) {
            call<element_holder_type>([](element_type &el, scalar t) { return el.outputs(t); }, this->sender_elements[count], t);
        }

        for (auto &&border : this->borders) {
            border.outputs_ping(t);
        }
#endif

#pragma omp parallel for schedule(runtime)
        for (auto count = 0; count < this->_num_nonsender_elements; ++count) {
            call<element_holder_type>([](element_type &el, scalar t) { return el.outputs(t); }, this->elements[count], t);
        }


        _donor_points_cloud.outputs(t);


#pragma omp parallel
        {
#pragma omp for schedule(runtime)
            for (auto count = 0; count < this->_num_externals; ++count) {
                this->externals[count]->outputs(t);
            }
#pragma omp for schedule(runtime)
            for (auto count = 0; count < this->_num_nonMPI_faces; ++count) {
                this->faces[count]->outputs(t);
            }

#pragma omp for schedule(runtime)
            for (auto count = 0; count < this->_num_nonsender_elements; ++count) {
                call<element_holder_type>([](element_type &el, scalar t) { return el(t); }, this->elements[count], t);
            }
        }


#ifdef _MPI
        for (auto &&border : this->borders) {
            border.outputs_wait(t);
        }

#pragma omp parallel for schedule(runtime)
        for (auto count = 0; count < this->_num_sender_elements; ++count) {
            call<element_holder_type>([](element_type &el, scalar t) { return el(t); }, this->sender_elements[count], t);
        }

        // synchronize everybody
        MPI_process::get().barrier();
#endif

        return  this->_statedots;
    }

};


// MEGATRAMPA, QUE LE FOLLEN
Wall_model<IB_wall_model_formula::SA> wall_model_SA{};


template<class GrandParentElementType,
         class RiemannSolverType,
         class DonorPointsCloudType = void>
class IBVP_element : public compressible_RANS::SA_element<GrandParentElementType, true>
{
public:

    using base_type = compressible_RANS::SA_element<GrandParentElementType, true>;
    using interface_type = typename base_type::interface_type;
    using typename base_type::thermo_type;
    using typename base_type::face_interface_type;
    using typename base_type::state_type;
    using typename base_type::output_state_type;
    using typename base_type::flux_type;
    using typename base_type::gradient_type;
    using typename base_type::Primitive_state_variables;
    using typename base_type::contraflux_star_type;
    using typename base_type::contrastate_star_type;

    using nabla_type = typename base_type::state_type::gradient_type;

    static constexpr DG_method chosen_DG_method = base_type::chosen_DG_method;
    static constexpr gradient_method chosen_gradient_method = base_type::chosen_gradient_method;
    static constexpr splitform_method chosen_splitform_method = base_type::chosen_splitform_method;
    static constexpr bool nondimensional = base_type::nondimensional;

    static constexpr bool has_subcells = false;

    // MEGATRAMPA, QUE LE FOLLEN
    using donor_points_cloud_type = std::conditional_t<
        std::is_same_v<DonorPointsCloudType, void>,
        Donor_points_cloud<IBVP_mesh<compressible_RANS::SA_mesh<Hexamesh<IBVP_element, RiemannSolverType> > > >,
        DonorPointsCloudType>;


    template<typename... BaseTypeArgs>
    IBVP_element(Penalty_solid eta_solid,
                 IB_wall_model_formula wall_model_formula,
                 Penalty_wallmodel eta_wallmodel,
                 bool initialize_solid_nodes,
                 bool initialize_wallmodel_nodes,
                 BaseTypeArgs&&... args) : base_type(std::forward<BaseTypeArgs>(args)...),
        _eta_solid{ eta_solid },
        _eta_wallmodel{ eta_wallmodel },
        _initialize_solid_nodes{ initialize_solid_nodes },
        _initialize_wallmodel_nodes{ initialize_wallmodel_nodes },
        _nodemarkers(this->N * this->M * this->R, IBVP_node_marker_type::unpenalized),
        _nablastates(this->N * this->M * this->R),
        _ijk2wallmodel_index(this->N * this->M * this->R)
    {
        if (wall_model_formula != IB_wall_model_formula::SA) {
            throw std::runtime_error("IBVP with IB_wall_model_formula NOT SUPPORTED.");
        }
    }


    std::vector<IBVP_node_marker_type>& nodemarkers()
    {
        return _nodemarkers;
    }

    const std::vector<IBVP_node_marker_type>& nodemarkers() const
    {
        return _nodemarkers;
    }

    void donor_points_cloud(const donor_points_cloud_type *donor_points_cloud)
    {
        _donor_points_cloud = donor_points_cloud;
    }

    void cloud_key(std::size_t cloud_key)
    {
        // sets the key to access the donor point cloud's containers.
        _cloud_key = cloud_key;
    }

    void ib_geometric_info(std::vector<Vector3d> &&wall_normals,
                           std::vector<scalar> &&boundary_wall_distances,
                           std::vector<scalar> &&donor_wall_distances)
    {
        _wall_normals = std::forward<std::vector<Vector3d>>(wall_normals);
        _boundary_wall_distances = std::forward<std::vector<scalar>>(boundary_wall_distances);
        _donor_wall_distances = std::forward<std::vector<scalar>>(donor_wall_distances);

        auto wallmodel_index = 0u;
        for (auto ijk = 0u; ijk < this->N * this->M * this->R; ++ijk) {
            if (_nodemarkers[ijk] == IBVP_node_marker_type::penalized_with_wallmodel) {
                _ijk2wallmodel_index[ijk] = wallmodel_index++;
            }
            else {
                _ijk2wallmodel_index[ijk] = std::numeric_limits<std::size_t>::max();
            }
        }
    }


    void initialize(scalar t) override
    {
        base_type::initialize(t);

        cuview<typename base_type::state_vector_type> sources_ = this->sources();

        if (_initialize_solid_nodes) {
            for (auto ijk = 0u; ijk < this->N * this->M * this->R; ++ijk) {
                if (_nodemarkers[ijk] == IBVP_node_marker_type::penalized_with_solid ||
                    _nodemarkers[ijk] == IBVP_node_marker_type::subcell_completely_surrounded) {

                    // initialize to zero velocity and rhonutilde
                    this->_states[ijk].rhou() = 0.;
                    this->_states[ijk].rhov() = 0.;
                    this->_states[ijk].rhow() = 0.;
                    this->_states[ijk].E() = this->_thermo.internal_energy(this->_states[ijk]);
                    this->_states[ijk].rhonu_tilde() = 0.;
                    sources_[ijk] = 0.;
                }
            }
        }

        if (_initialize_wallmodel_nodes) {
            for (auto ijk = 0u; ijk < this->N * this->M * this->R; ++ijk) {
                if (_nodemarkers[ijk] == IBVP_node_marker_type::penalized_with_wallmodel &&
                    _eta_wallmodel.nonzero()) {

                    // initialize to wall-model state using the actual initial state (freestream) as donor
                    const auto wallmodel_index = _ijk2wallmodel_index[ijk];
                    const auto donor_state = this->_states[ijk];

                    this->_states[ijk] = boundary_state(wall_model_SA,
                                                        this->_thermo,
                                                        donor_state,
                                                        _wall_normals[wallmodel_index],
                                                        _donor_wall_distances[wallmodel_index],
                                                        _boundary_wall_distances[wallmodel_index]);
                    sources_[ijk] = 0.;
                }
            }
        }
    }


    void outputs(scalar t) override
    {
        base_type::outputs(t);

        if (_eta_solid.nablas_nonzero()) {
            // calculate nablastates
            std::fill_n(&_nablastates[0][0], state_type::gradient_type::size * this->N * this->M * this->R, scalar{ 0 });

            // fetch useful data
            const auto &D_x = static_cast<const typename base_type::spatial_group_type &>(this->_interp_x).D();
            const auto &D_y = static_cast<const typename base_type::spatial_group_type &>(this->_interp_y).D();
            const auto &D_z = static_cast<const typename base_type::spatial_group_type &>(this->_interp_z).D();

            // calculate nabla via interpolant differentiation of the volumetric contrastate
            for (auto k = 0u; k < this->R; ++k) {
                const auto kNM = k * this->N * this->M;

                for (auto j = 0u; j < this->M; ++j) {
                    const auto jN = j * this->N;

                    for (auto i = 0u; i < this->N; ++i) {
                        const auto ij = i + jN;
                        const auto ijk = ij + kNM;

                        // volume contributions to nabla (only has volume terms) by the standard DG method
                        const auto &q = this->_states[ijk];
                        const auto &Ja_x = std::get<0>(this->_contravariant_basis[ijk]);
                        const auto &Ja_y = std::get<1>(this->_contravariant_basis[ijk]);
                        const auto &Ja_z = std::get<2>(this->_contravariant_basis[ijk]);

                        const auto cstate_x = outer(q, Ja_x);
                        const auto cstate_y = outer(q, Ja_y);
                        const auto cstate_z = outer(q, Ja_z);

                        for (auto n = 0u; n < this->N; ++n) {
                            const auto njk = n + jN + kNM;
                            const auto vol = (D_x[n + this->N * i] * this->_invJ[njk]) * cstate_x;
                            _nablastates[njk] += vol;
                        }
                        for (auto m = 0u; m < this->M; ++m) {
                            const auto imk = i + this->N * m + kNM;
                            const auto vol = (D_y[m + this->M * j] * this->_invJ[imk]) * cstate_y;
                            _nablastates[imk] += vol;
                        }
                        for (auto r = 0u; r < this->R; ++r) {
                            const auto ijr = ij + this->N * this->M * r;
                            const auto vol = (D_z[r + this->R * k] * this->_invJ[ijr]) * cstate_z;
                            _nablastates[ijr] += vol;
                        }

                    }
                }
            }
        }
    }


    state_type source_term(std::size_t ijk, state_type source_ext,
                           const state_type &q, const gradient_type &g,
                           const Vector3d &node_coordinates, scalar t) const override
    {
        //
        // Calls the IBVP source term.
        //

        constexpr auto square = [](auto x) { return x * x; };


        // call the base type source_term function to get the RANS-SA RHS
        source_ext = base_type::source_term(ijk, source_ext, q, g, node_coordinates, t);

        if (_nodemarkers[ijk] == IBVP_node_marker_type::penalized_with_solid) {
            const auto &nabla = _nablastates[ijk];

            const auto nabla2_rhou = square(nabla.drhou_dx()) + square(nabla.drhou_dy()) + square(nabla.drhou_dz());
            const auto nabla_rhou = std::sqrt(nabla2_rhou);

            const auto nabla2_rhov = square(nabla.drhov_dx()) + square(nabla.drhov_dy()) + square(nabla.drhov_dz());
            const auto nabla_rhov = std::sqrt(nabla2_rhov);

            const auto nabla2_rhow = square(nabla.drhow_dx()) + square(nabla.drhow_dy()) + square(nabla.drhow_dz());
            const auto nabla_rhow = std::sqrt(nabla2_rhow);

            source_ext.rhou() -= q.rhou() * _eta_solid.momentum + nabla2_rhou * _eta_solid.nabla2_momentum + nabla_rhou * _eta_solid.nabla_momentum;
            source_ext.rhov() -= q.rhov() * _eta_solid.momentum + nabla2_rhov * _eta_solid.nabla2_momentum + nabla_rhov * _eta_solid.nabla_momentum;
            source_ext.rhow() -= q.rhow() * _eta_solid.momentum + nabla2_rhow * _eta_solid.nabla2_momentum + nabla_rhow * _eta_solid.nabla_momentum;

            const auto K = this->_thermo.kinetic_energy(q);
            const auto nabla_uvw = nabla.velocity_gradient(q);
            const auto K_div_rho = K / q.rho();
            const auto &du_dx = nabla_uvw.xx();
            const auto &du_dy = nabla_uvw.xy();
            const auto &du_dz = nabla_uvw.xz();
            const auto &dv_dx = nabla_uvw.yx();
            const auto &dv_dy = nabla_uvw.yy();
            const auto &dv_dz = nabla_uvw.yz();
            const auto &dw_dx = nabla_uvw.zx();
            const auto &dw_dy = nabla_uvw.zy();
            const auto &dw_dz = nabla_uvw.zz();
            const auto dK_dx = K_div_rho * nabla.drho_dx() + q.rhou() * du_dx + q.rhov() * dv_dx + q.rhow() * dw_dx;
            const auto dK_dy = K_div_rho * nabla.drho_dy() + q.rhou() * du_dy + q.rhov() * dv_dy + q.rhow() * dw_dy;
            const auto dK_dz = K_div_rho * nabla.drho_dz() + q.rhou() * du_dz + q.rhov() * dv_dz + q.rhow() * dw_dz;
            const auto nabla2_K = square(dK_dx) + square(dK_dy) + square(dK_dz);
            const auto nabla_K = std::sqrt(nabla2_K);
            source_ext.E() -= K * _eta_solid.K + nabla2_K * _eta_solid.nabla2_K + nabla_K * _eta_solid.nabla_K;

            const auto nabla2_rhonu_tilde = square(nabla.drhonu_tilde_dx()) + square(nabla.drhonu_tilde_dy()) + square(nabla.drhonu_tilde_dz());
            const auto nabla_rhonu_tilde = std::sqrt(nabla2_rhonu_tilde);
            source_ext.rhonu_tilde() -= q.rhonu_tilde() * _eta_solid.rhonu_tilde + nabla2_rhonu_tilde * _eta_solid.nabla2_rhonutilde + nabla_rhonu_tilde * _eta_solid.nabla_rhonutilde;
        }
        else if (_nodemarkers[ijk] == IBVP_node_marker_type::penalized_with_wallmodel &&
                 _eta_wallmodel.nonzero()) {

            // calculate the state that the wall model yields
            const auto wallmodel_index = _ijk2wallmodel_index[ijk];
            const auto &donor_state = _donor_points_cloud->state_at(_cloud_key + wallmodel_index);

            const auto wallmodel_state = boundary_state(wall_model_SA,
                                                        this->_thermo,
                                                        donor_state,
                                                        _wall_normals[wallmodel_index],
                                                        _donor_wall_distances[wallmodel_index],
                                                        _boundary_wall_distances[wallmodel_index]);

            // state penalization
            //source_ext += _eta_wallmodel * (wallmodel_state - q);

            const auto wall_u = wallmodel_state.rhou() / wallmodel_state.rho();
            const auto wall_v = wallmodel_state.rhov() / wallmodel_state.rho();
            const auto wall_w = wallmodel_state.rhow() / wallmodel_state.rho();
            const auto wall_V2 = 0.5 * (wall_u * wall_u + wall_v * wall_v + wall_w * wall_w);
            const auto wall_K = wallmodel_state.rho() * wall_V2;

            const auto u = q.rhou() / q.rho();
            const auto v = q.rhov() / q.rho();
            const auto w = q.rhow() / q.rho();
            const auto V2 = 0.5 * (u * u + v * v + w * w);
            const auto K = q.rho() * V2;

            source_ext.rho() += _eta_wallmodel.rho * (wallmodel_state.rho() - q.rho());
            source_ext.rhou() += _eta_wallmodel.momentum * (wallmodel_state.rhou() - q.rhou()) + _eta_wallmodel.velocity * (wall_u - u);
            source_ext.rhov() += _eta_wallmodel.momentum * (wallmodel_state.rhov() - q.rhov()) + _eta_wallmodel.velocity * (wall_v - v);
            source_ext.rhow() += _eta_wallmodel.momentum * (wallmodel_state.rhow() - q.rhow()) + _eta_wallmodel.velocity * (wall_w - w);

            source_ext.E() += _eta_wallmodel.E * (wallmodel_state.E() - q.E()) +
                              _eta_wallmodel.V2 * (wall_V2 - V2) +
                              _eta_wallmodel.K * (wall_K - K);

            source_ext.rhonu_tilde() += _eta_wallmodel.rhonu_tilde * (wallmodel_state.rhonu_tilde() - q.rhonu_tilde()) +
                                        _eta_wallmodel.nu_tilde * (wallmodel_state.rhonu_tilde() / wallmodel_state.rho() - q.rhonu_tilde() / q.rho());
        }

        return source_ext;
    }


private:

    template<typename WallModelType,
             typename ThermoType>
    static state_type boundary_state(const WallModelType &wall_model,
                                     const ThermoType &thermo,
                                     const state_type &donor_state,
                                     const Vector3d &wall_normal,
                                     scalar donor_wall_distance,
                                     scalar boundary_wall_distance)
    {
        //
        // Boundary state for a no-slip wall using a "law of the wall" (Musker, log, SA)
        //

        const auto &rho_donor = donor_state.rho();
        const auto vel_donor = Vector3d{ donor_state.rhou() / rho_donor, donor_state.rhov() / rho_donor, donor_state.rhow() / rho_donor };
        const auto mu_donor = thermo.viscosity(donor_state);

        // normal and tangential velocity vector at the donor point
        const auto vel_n_donor = dot(vel_donor, wall_normal) * wall_normal;
        const auto vel_t_donor = vel_donor - vel_n_donor;
        const auto v_t_donor = vel_t_donor.norm();

        // if the momentum vector and the wall_normal velocity vector are parallel, we get zero tangential velocity and our wall
        // models would break.
        if (v_t_donor > eps) {
            // kinematic viscosity on the wall assuming that it is constant in the near region
            const auto nu_wall = mu_donor / rho_donor;

            // friction velocity (again constant in the near region) using the donor's velocity and wall distance
            const auto u_tau = friction_velocity(wall_model, v_t_donor, nu_wall, donor_wall_distance);

            // yplus of the boundary
            const auto yplus = boundary_wall_distance * u_tau / nu_wall;

            // magnitude of the tangential velocity at the boundary point using the wall function
            const auto v_t = wall_model.uplus(yplus) * u_tau;

            // tangential velocity vector at the boundary by using the normalized
            // tangential velocity at the donor point.
            const auto t = vel_t_donor / v_t_donor;
            const auto vel_t = v_t * t;

            // linear interpolation for the normal velocity at the boundary point
            const auto linear_weight = boundary_wall_distance / donor_wall_distance;
            const auto vel_n = linear_weight * vel_n_donor;

            // momentum at the boundary, assuming that density is constant in the near region
            const auto rhovel = rho_donor * (vel_n + vel_t);

            // modelled_state (as always, density and energy are taken constant in the near region)
            state_type modelled_state;
            modelled_state.rho() = rho_donor;
            modelled_state.E() = donor_state.E();

            modelled_state.rhou() = rhovel.x();
            modelled_state.rhov() = rhovel.y();
            modelled_state.rhow() = rhovel.z();

            // calculate rhonu_tilde for RANSSA
            finalize_boundary_state(modelled_state, u_tau, yplus, boundary_wall_distance, nu_wall, rho_donor, linear_weight, donor_state);

            return modelled_state;
        }
        else {
            // revert to the linear model for zero tangential velocities

            // the formula is state * linear_weight except for density and energy
            const auto linear_weight = boundary_wall_distance / donor_wall_distance;
            state_type modelled_state = donor_state * linear_weight;
            modelled_state.rho() = donor_state.rho();
            modelled_state.E() = donor_state.E();

            return modelled_state;
        }
    }

    template<typename WallModelType>
    static scalar friction_velocity(const WallModelType &wall_model,
                                    scalar v_t,
                                    scalar nu_wall,
                                    scalar wall_distance) noexcept(false)
    {
        //
        // Calculates u_tau given a tangential speed, a kinematic viscosity and a wall distance
        //

        // yplus = c / uplus
        const auto c = v_t * wall_distance / nu_wall;

        // we want to solve uplus = F(yplus) = F(c / uplus), where F is the law of the wall,
        // use a seed from the viscous sublayer
        static constexpr std::size_t max_iters = 1000u;
        static constexpr scalar tol = 1e-13;
        const auto seed = std::sqrt(c);


//#define _FPITER
#ifdef _FPITER
        // fixed point iteration
        const auto F = [c, &wall_model](scalar uplus)
        {
            const auto yplus = c / uplus;
            return wall_model.uplus(yplus);
        };

#ifdef _MSC_VER
        scalar uplus;
        int exitflag;
        std::tie(uplus, exitflag)
#else
        const auto [uplus, exitflag]
#endif
            = fixed_point_iteration<scalar>(F, seed, max_iters, tol);


#else
        // Newton
        const auto FN = [c, &wall_model](scalar uplus)
        {
            const auto yplus = c / uplus;
            return uplus - wall_model.uplus(yplus);
        };
        const auto dFN_duplus = [c, &wall_model](scalar uplus)
        {
            const auto yplus = c / uplus;
            const auto dyplus_duplus = -yplus / uplus;
            return 1. - wall_model.duplus_dyplus(yplus) * dyplus_duplus;
        };

#ifdef _MSC_VER
        scalar uplus;
        int exitflag;
        std::tie(uplus, std::ignore, exitflag)
#else
        const auto [uplus, __ignore, exitflag]
#endif
            = Newton_method(FN, dFN_duplus, seed, 1., max_iters, tol, tol);


#endif
#ifdef _FPITER
#undef _FPITER
#endif

        if (exitflag != tr7::numeric_success) {
            std::runtime_error excp("naiveDG::IB_external::Wall_model: unable to find uplus with the law of the wall.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        if (uplus > eps) {
            // return friction velocity u_tau = u / uplus
            return v_t / uplus;
        }
        else {
            return std::numeric_limits<scalar>::max();

        }
    }

    static void finalize_boundary_state(state_type &boundary_state,
                                        scalar u_tau,
                                        scalar yplus,
                                        scalar wall_dist,
                                        scalar nu_wall,
                                        scalar rho_wall,
                                        scalar linear_weight,
                                        const state_type &donor_state)
    {
        //
        // Calculates rhonu_tilde at the boundary and assigns it to boundary_state.rhonu_tilde()
        // Uses the mixing length assumption, nu_turb = k * u_tau * wall_dist * D, where k is
        // von Karman's constant and D is van Dryest's damping term, equal to (1 - exp(-yplus / Aplus))^2,
        // with Aplus being a constant equal to 19. Also, by Spalart-Allmaras' model,
        // nu_turb = fv1(nu_tilde / nu) * nu_tilde, so we get an equation to solve nu_tilde.
        //

        static constexpr scalar von_Karman_kappa = 0.41;
        static constexpr scalar inv_Aplus_van_Dryest = 1. / 19.;
        static constexpr scalar cv1_cube = 7.1 * 7.1 * 7.1;

        auto D_van_Dryest = 1. - std::exp(-yplus * inv_Aplus_van_Dryest);
        D_van_Dryest *= D_van_Dryest;


        // nu_tilde / nu = c * fv1(nu_tilde / nu) --> X = c * fv1(X)
        const auto c = von_Karman_kappa * u_tau * wall_dist * D_van_Dryest / nu_wall;

        if (std::abs(c) > eps) {
#define _ROOTS
#ifdef _ROOTS
            // roots of the quartic equation, we solve for X = nu_tilde / nu_wall
#ifdef _MSC_VER
            std::array<scalar, 4> roots;
            int num_real_roots;
            std::tie(roots, num_real_roots)
#else
            auto [roots, num_real_roots]
#endif
                = quartic_roots<scalar>(1., -c, 0., 0., -c * cv1_cube);

            // take the smallest positive real root
            auto real_roots_end = std::next(roots.begin(), num_real_roots);
            std::sort(roots.begin(), real_roots_end);
            const auto rit = std::lower_bound(roots.begin(), real_roots_end, 0.);
            const bool failure = (rit == real_roots_end);
            const auto X = failure ? 0. : *rit;

            // no positive real roots, solution failed
            if (failure) {
                std::runtime_error excp("naiveDG::finalize_boundary_state: unable to find nu_tilde with the mixing length assumption.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

#else
            // iterative method, we solve for X = nu_tilde / nu_wall
            static constexpr std::size_t max_iters = 1000u;
            static constexpr scalar tol = 1e-13;
            const auto seed = c;

//#define _FPITER
#ifdef _FPITER
            // fixed-point iteration
            const auto F = [c](scalar X)
            {
                const auto X3 = X * X * X;
                return c * (X3 + cv1_cube) / X3;
            
            };
#ifdef _MSC_VER
            scalar X;
            int exitflag;
            std::tie(X, exitflag)
#else
            const auto [X, exitflag]
#endif
                = fixed_point_iteration<scalar>(F, seed, max_iters, tol);


#else
            // Newton
            const auto FN = [c](scalar X)
            {
                const auto X3 = X * X * X;
                return X - c * (X3 + cv1_cube) / X3;
            
            };
            const auto dFN_dnu_tilde = [c](scalar X)
            {
                const auto X4 = X * X * X * X;
                return 1. + 3. * c * cv1_cube / X4;
            };
#ifdef _MSC_VER
            scalar X;
            int exitflag;
            std::tie(X, std::ignore, exitflag)
#else
            const auto [X, __ignore, exitflag]
#endif
                = Newton_method(FN, dFN_dnu_tilde, seed, 1., max_iters, tol, tol);


#endif
#ifdef _FPITER
#undef _FPITER
#endif
            if (exitflag != tr7::numeric_success) {
                std::runtime_error excp("naiveDG::finalize_boundary_state: unable to find nu_tilde with the mixing length assumption.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            X = std::max(X, 0.);

#endif
#ifdef _ROOTS
#undef _ROOTS
#endif
            boundary_state.rhonu_tilde() = X * nu_wall * rho_wall;

        }
        else {
            // linear interpolation when we have no equation to solve...
            boundary_state.rhonu_tilde() = linear_weight * donor_state.rhonu_tilde();

        }
    }


    const Penalty_solid _eta_solid;
    const Penalty_wallmodel _eta_wallmodel;
    const bool _initialize_solid_nodes;
    const bool _initialize_wallmodel_nodes;
    std::vector<IBVP_node_marker_type> _nodemarkers;
    std::vector<nabla_type> _nablastates;


protected:

    const donor_points_cloud_type *_donor_points_cloud{ nullptr };
    std::size_t _cloud_key{ std::numeric_limits<std::size_t>::max() };
    std::vector<std::size_t> _ijk2wallmodel_index;
    std::vector<Vector3d> _wall_normals;
    std::vector<scalar> _boundary_wall_distances;
    std::vector<scalar> _donor_wall_distances;
};


template<class GrandParentElementType,
         class RiemannSolverType>
class IBVPsubcell_element : public IBVP_element<GrandParentElementType,
                                                RiemannSolverType,
                                                Donor_points_cloud<IBVP_mesh<typename compressible_RANS::SA_mesh<Hexamesh<IBVPsubcell_element<GrandParentElementType, RiemannSolverType>, RiemannSolverType> > > > >
{
public:

    using base_type = IBVP_element<GrandParentElementType,
                                   RiemannSolverType,
                                   Donor_points_cloud<IBVP_mesh<typename compressible_RANS::SA_mesh<Hexamesh<IBVPsubcell_element, RiemannSolverType> > > > >;

    using interface_type = typename base_type::interface_type;
    using typename base_type::thermo_type;
    using typename base_type::face_interface_type;
    using typename base_type::state_type;
    using typename base_type::output_state_type;
    using typename base_type::flux_type;
    using typename base_type::gradient_type;
    using typename base_type::Primitive_state_variables;
    using typename base_type::contraflux_star_type;
    using typename base_type::contrastate_star_type;

    static constexpr DG_method chosen_DG_method = base_type::chosen_DG_method;
    static constexpr gradient_method chosen_gradient_method = base_type::chosen_gradient_method;
    static constexpr splitform_method chosen_splitform_method = base_type::chosen_splitform_method;
    static constexpr bool nondimensional = base_type::nondimensional;


    static constexpr bool has_subcells = true;
    static constexpr auto wall_nature = compressible_Navier_Stokes::wall_nature::adiabatic;
    static constexpr auto desired_wall_quantities = compressible_Navier_Stokes::desired_wall_quantities<wall_nature>(Vector3d::zeros());


    // MEGATRAMPA, QUE LE FOLLEN
    using donor_points_cloud_type = Donor_points_cloud<
        IBVP_mesh<compressible_RANS::SA_mesh<Hexamesh<IBVPsubcell_element, RiemannSolverType>>>>;


    template<typename... BaseTypeArgs>
    IBVPsubcell_element(bool slip_wall,
                        scalar mixfactor_grads,
                        scalar mixfactor_qdots,
                        scalar inner_penalty_sigma0,
                        BaseTypeArgs&&... args) : base_type(std::forward<BaseTypeArgs>(args)...),
        _slip_wall{ slip_wall },
        _mixfactor_grads{ std::clamp(mixfactor_grads, 0., 1.) },
        _mixfactor_qdots{ std::clamp(mixfactor_qdots, 0., 1.) },
        _inner_penalty_sigma0{ inner_penalty_sigma0 },
        _riemann_solver(this->_thermo),
        _ijk2tanspos(this->N * this->M * this->R, std::numeric_limits<std::size_t>::max())
    {}


    void initialize(scalar t) override
    {
        base_type::initialize(t);

        for (auto ijk = 0u; ijk < this->N * this->M * this->R; ++ijk) {
            if (this->nodemarkers()[ijk] == IBVP_node_marker_type::penalized_with_solid) {
                const auto &xyz = this->_coordinates[ijk];
                Vector3d a_x, a_y, a_z;
                std::tie(a_x, a_y, a_z) = this->mapping().covariant_basis(xyz.x(), xyz.y(), xyz.z());
                const auto &Ja_x = std::get<0>(this->_contravariant_basis[ijk]);
                const auto &Ja_y = std::get<1>(this->_contravariant_basis[ijk]);
                const auto &Ja_z = std::get<2>(this->_contravariant_basis[ijk]);

                _ijk2tanspos[ijk] = _tans_x.size();
                _tans_y.emplace_back(std::make_pair(normalize(a_x - dot(Ja_y, a_x) * Ja_y), normalize(cross(Ja_y, a_x))));
                _tans_z.emplace_back(std::make_pair(normalize(a_x - dot(Ja_z, a_x) * Ja_z), normalize(cross(Ja_z, a_x))));
                _tans_x.emplace_back(std::make_pair(normalize(a_y - dot(Ja_x, a_y) * Ja_x), normalize(cross(Ja_x, a_y))));
            }
        }

        _tans_y.shrink_to_fit();
        _tans_z.shrink_to_fit();
        _tans_x.shrink_to_fit();
    }


    void operator()(scalar t) override
    {
        this->base_type::operator()(t);

        traverse_nodes([this](auto ijk, auto i, auto j, auto k)
                       {
                           auto &qdot = this->_statedots[ijk];
                           if (this->nodemarkers()[ijk] == IBVP_node_marker_type::penalized_with_solid) {
                               const auto qdot_vib = vib([this](auto&&... args)
                                                         {
                                                             return inner_contraflux_vib(std::forward<decltype(args)>(args)...);
                                                         }, this->comms->contrafluxes_star, ijk, i, j, k);

                               qdot = (1. - _mixfactor_qdots) * qdot + _mixfactor_qdots * qdot_vib;
                           }
                           else if (this->nodemarkers()[ijk] == IBVP_node_marker_type::subcell_completely_surrounded) {
                               qdot = state_type::zeros();
                           }
                       });
    }


    void outputs(scalar t) override
    {
        (void)t;

        // calculate artificial viscosity & initialize average viscosity
        this->_artificial_viscosity = this->artificial_viscosity_formula();
        this->_average_viscosity = 0.;

        // calculate gradient: the way we do it dependes on the chosen_gradient_method template parameter
        this->template gradient_formula<chosen_gradient_method>();
 
        traverse_nodes([this](auto ijk, auto i, auto j, auto k)
                       {
                           auto &grad = this->_gradients[ijk];
                           if (this->nodemarkers()[ijk] == IBVP_node_marker_type::penalized_with_solid) {
                               const auto grad_vib = vib([this](auto&&... args)
                                                         {
                                                             return inner_contrastate_vib(std::forward<decltype(args)>(args)...);
                                                         }, this->comms->contrastates_star, ijk, i, j, k);

                               scalar mg;
                               if (_mixfactor_grads < 0.) {
                                   const auto &q = this->_states[ijk];
                                   const auto vel = Vector3d{ q.rhou(), q.rhov(), q.rhow() } / q.rho();
                                   const auto n_wall = -normalize(Vector3d{ this->_coordinates[ijk].x(), 0., this->_coordinates[ijk].z() });
                                   const auto vel_t = vel - dot(vel, n_wall) * n_wall;
                                   mg = vel_t.norm() / vel.safe_norm();
                               }
                               else {
                                   mg = _mixfactor_grads;
                               }
                               grad = (1. - mg) * grad + mg * grad_vib;

                           }
                           else if (this->nodemarkers()[ijk] == IBVP_node_marker_type::subcell_completely_surrounded) {
                               grad = gradient_type::zeros();
                           }
                       });

        this->template volume_loop<chosen_DG_method>();
    }


    state_type source_term(std::size_t ijk, state_type source_ext,
                           const state_type &q, const gradient_type &g,
                           const Vector3d &node_coordinates, scalar t) const override
    {
        if (this->nodemarkers()[ijk] == IBVP_node_marker_type::penalized_with_wallmodel) {
            source_ext = base_type::source_term(ijk, source_ext, q, g, node_coordinates, t);
        }
        else {
            source_ext = base_type::base_type::source_term(ijk, source_ext, q, g, node_coordinates, t);
        }

        return source_ext;
    }


private:

    template<typename Fun>
    void traverse_nodes(Fun fun)
    {
        for (auto k = 0u; k < this->R; ++k) {
            const auto kNM = k * this->N * this->M;
            for (auto j = 0u; j < this->M; ++j) {
                const auto jN = j * this->N;
                for (auto i = 0u; i < this->N; ++i) {
                    fun(i + jN + kNM, i, j, k);
                }
            }
        }
    }

    template<typename InnerContraFluxOrStateVibFun,
             typename CommsContraFluxesOrContraStatesStar>
    auto vib(InnerContraFluxOrStateVibFun inner_contraflux_or_contrastate_vib_fun,
             const CommsContraFluxesOrContraStatesStar &comms_contrafluxes_or_contrastates_star,
             std::size_t ijk, std::size_t i, std::size_t j, std::size_t k) const
    {
        (void)comms_contrafluxes_or_contrastates_star;


        // ONLY FOR CUBES: n, tan1, tan2 can be taken directly from the contravariant basis.
        // For general elements, (n = contra, tan1 = covariant, tan2 = cross(n, tan1)), see
        // "Mapping_evauator::conforming_side_evaluation_impl"
        const auto &Ja_x = std::get<0>(this->_contravariant_basis[ijk]);
        const auto &Ja_y = std::get<1>(this->_contravariant_basis[ijk]);
        const auto &Ja_z = std::get<2>(this->_contravariant_basis[ijk]);
        const auto s_x = Ja_x.safe_norm();
        const auto s_y = Ja_y.safe_norm();
        const auto s_z = Ja_z.safe_norm();
        const auto u_x = Ja_x / s_x;
        const auto u_y = Ja_y / s_y;
        const auto u_z = Ja_z / s_z;


        const auto jN = j * this->N;
        const auto NM = this->N * this->M;
        const auto kNM = k * NM;

        // front
        const auto ik = i + kNM;
        //const auto cstar_front = j != 0u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                           ik + this->N * (j - 1u),
        //                                                                           -u_y, u_x, u_z,
        //                                                                           s_y) : comms_contrafluxes_or_contrastates_star.front()(i, k) * this->_sidesigns.front();
        const auto tanspos = _ijk2tanspos[ijk];
        const auto &tans_y = _tans_y[tanspos];
        const auto cstar_front = inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                         ik + this->N * (j - 1u),
                                                                         j == 0u,
                                                                         -u_y, tans_y.first, -tans_y.second,
                                                                         s_y);

        // back
        //const auto cstar_back = j != this->M - 1u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                                    ik + this->N * (j + 1u),
        //                                                                                    u_y, u_x, -u_z,
        //                                                                                    s_y) : comms_contrafluxes_or_contrastates_star.back()(i, k) * this->_sidesigns.back();
        const auto cstar_back = inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                        ik + this->N * (j + 1u),
                                                                        j == this->M - 1u,
                                                                        u_y, tans_y.first, tans_y.second,
                                                                        s_y);


        // bottom
        const auto ij = i + jN;
        //const auto cstar_bottom = k != 0u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                            ij + NM * (k - 1u),
        //                                                                            -u_z, u_x, -u_y,
        //                                                                            s_z) : comms_contrafluxes_or_contrastates_star.bottom()(i, j) * this->_sidesigns.bottom();
        const auto &tans_z = _tans_z[tanspos];
        const auto cstar_bottom = inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                          ij + NM * (k - 1u),
                                                                          k == 0u,
                                                                          -u_z, tans_z.first, -tans_z.second,
                                                                          s_z);

        // right
        const auto jk = jN + kNM;
        //const auto cstar_right = i != this->N - 1u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                                     i + 1u + jk,
        //                                                                                     u_x, u_y, u_z,
        //                                                                                     s_x) : comms_contrafluxes_or_contrastates_star.right()(j, k) * this->_sidesigns.right();
        const auto &tans_x = _tans_x[tanspos];
        const auto cstar_right = inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                         i + 1u + jk,
                                                                         i == this->N - 1u,
                                                                         u_x, tans_x.first, tans_x.second,
                                                                         s_x);

        // top
        //const auto cstar_top = k != this->R - 1u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                                   ij + NM * (k + 1u),
        //                                                                                   u_z, u_x, u_y,
        //                                                                                   s_z) : comms_contrafluxes_or_contrastates_star.top()(i, j) * this->_sidesigns.top();
        const auto cstar_top = inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                       ij + NM * (k + 1u),
                                                                       k == this->R - 1u,
                                                                       u_z, tans_z.first, tans_z.second,
                                                                       s_z);

        // left
        //const auto cstar_left = i != 0u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                          i - 1u + jk,
        //                                                                          -u_x, u_y, -u_z,
        //                                                                          s_x) : comms_contrafluxes_or_contrastates_star.left()(j, k) * this->_sidesigns.left();
        const auto cstar_left =  inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                         i - 1u + jk,
                                                                         i == 0u,
                                                                         -u_x, tans_x.first, -tans_x.second,
                                                                         s_x);

        // FV approach
        return -this->_invJ[ijk] * (cstar_left + cstar_right +
                                    cstar_bottom + cstar_top +
                                    cstar_front + cstar_back);

    }


    contraflux_star_type inner_contraflux_vib(std::size_t my_node,
                                              std::size_t neigh_node,
                                              bool force_wall,
                                              const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2,
                                              scalar scale) const
    {
        const auto &q_me = this->_states[my_node];
        const auto &g_me = this->_gradients[my_node];
        const auto mu_and_kappa_me = this->total_viscosity_and_conductivity(my_node, q_me, g_me);
        const auto diffusion_flux_me = this->diffusion_flux(my_node, q_me, g_me, mu_and_kappa_me, this->_artificial_viscosity);

        contraflux_star_type cfluxstar;
        if (force_wall || (this->nodemarkers()[neigh_node] == IBVP_node_marker_type::penalized_with_solid)) {
            // wall state & diffusion flux
            //const auto n_wall = -normalize(Vector3d{ this->_coordinates[my_node].x(), 0., this->_coordinates[my_node].z() });
            const auto &n_wall = n;
            state_type wall_state;
            flux_type wall_diffusion_flux;
            std::tie(wall_state, wall_diffusion_flux) = nodal_wall_outputs<wall_nature>(_slip_wall, q_me, diffusion_flux_me, n_wall, desired_wall_quantities, this->_thermo);

            const auto mu_average = std::get<0>(mu_and_kappa_me);
            const auto mu_artificial = this->_artificial_viscosity;
            constexpr auto face_max_polydeg_plus2 = 2.;
            const auto inv_normal_distance = scale * this->_invJ[my_node];
            const auto penalty_factor = _inner_penalty_sigma0 * inv_normal_distance * face_max_polydeg_plus2;
            const auto penalty_sigma = penalty_factor * mu_average + mu_artificial * scale;
            const auto jump = q_me - wall_state;

            cfluxstar = _riemann_solver.advection_flux_star(q_me, wall_state, n, tan1, tan2) +
                        _riemann_solver.mean_flux(diffusion_flux_me, wall_diffusion_flux) * n + penalty_sigma * jump;

        }
        else {
            const auto &q_neigh = this->_states[neigh_node];
            const auto &g_neigh = this->_gradients[neigh_node];
            const auto mu_and_kappa_neigh = this->total_viscosity_and_conductivity(neigh_node, q_neigh, g_neigh);
            const auto diffusion_flux_neigh = this->diffusion_flux(neigh_node, q_neigh, g_neigh, mu_and_kappa_neigh, this->_artificial_viscosity);

            const auto mu_average = 0.5 * (std::get<0>(mu_and_kappa_me) + std::get<0>(mu_and_kappa_neigh));
            const auto mu_artificial = this->_artificial_viscosity;
            constexpr auto face_max_polydeg_plus2 = 2.;
            const auto inv_normal_distance = scale * std::max(this->_invJ[my_node], this->_invJ[neigh_node]);
            const auto penalty_factor = _inner_penalty_sigma0 * inv_normal_distance * face_max_polydeg_plus2;
            const auto penalty_sigma = penalty_factor * mu_average + mu_artificial * scale;
            const auto jump = q_me - q_neigh;

            cfluxstar = _riemann_solver.advection_flux_star(q_me, q_neigh, n, tan1, tan2) +
                        _riemann_solver.mean_flux(diffusion_flux_me, diffusion_flux_neigh) * n + penalty_sigma * jump;

        }

        return cfluxstar * scale;

    }


    template<compressible_Navier_Stokes::wall_nature nature>
    static std::pair<state_type, flux_type> nodal_wall_outputs(bool slip_wall,
                                                               const state_type &inner_state, const flux_type &inner_diffusion_flux,
                                                               const Vector3d &n,
                                                               compressible_Navier_Stokes::desired_wall_quantities<nature> desired_quantities,
                                                               const thermo_type &)
    {

        // wall state output equation
        state_type wall_state = -inner_state;
        wall_state.rho() = inner_state.rho();
        wall_state.E() = inner_state.E();

        const auto normal_relative_rhovel = (wall_state.rho() * desired_quantities.velocity.x() - inner_state.rhou()) * n.x() +
                                            (wall_state.rho() * desired_quantities.velocity.y() - inner_state.rhov()) * n.y() +
                                            (wall_state.rho() * desired_quantities.velocity.z() - inner_state.rhow()) * n.z();

        wall_state.rhou() = 2. * normal_relative_rhovel * n.x() + inner_state.rhou();
        wall_state.rhov() = 2. * normal_relative_rhovel * n.y() + inner_state.rhov();
        wall_state.rhow() = 2. * normal_relative_rhovel * n.z() + inner_state.rhow();


        // wall diffusion flux output equation
        flux_type wall_diffusion_flux = flux_type::zeros();

        const auto &inner_energy_flux_x = inner_diffusion_flux(4, 0);
        const auto &inner_energy_flux_y = inner_diffusion_flux(4, 1);
        const auto &inner_energy_flux_z = inner_diffusion_flux(4, 2);

        const auto &minus_tau_xx = inner_diffusion_flux(1, 0);
        const auto &minus_tau_xy = inner_diffusion_flux(1, 1);
        const auto &minus_tau_xz = inner_diffusion_flux(1, 2);
        const auto &minus_tau_yy = inner_diffusion_flux(2, 1);
        const auto &minus_tau_yz = inner_diffusion_flux(2, 2);
        const auto &minus_tau_zz = inner_diffusion_flux(3, 2);

        const auto inv_innerrho = 1. / inner_state.rho();
        const auto inner_minus_viscous_work_x = (minus_tau_xx * inner_state.rhou() + minus_tau_xy * inner_state.rhov() + minus_tau_xz * inner_state.rhow()) * inv_innerrho;
        const auto inner_minus_viscous_work_y = (minus_tau_xy * inner_state.rhou() + minus_tau_yy * inner_state.rhov() + minus_tau_yz * inner_state.rhow()) * inv_innerrho;
        const auto inner_minus_viscous_work_z = (minus_tau_xz * inner_state.rhou() + minus_tau_yz * inner_state.rhov() + minus_tau_zz * inner_state.rhow()) * inv_innerrho;

        const auto inner_minus_heat_flux_x = inner_energy_flux_x - inner_minus_viscous_work_x;
        const auto inner_minus_heat_flux_y = inner_energy_flux_y - inner_minus_viscous_work_y;
        const auto inner_minus_heat_flux_z = inner_energy_flux_z - inner_minus_viscous_work_z;
        const auto inner_minus_heat_flux_n = inner_minus_heat_flux_x * n.x() + inner_minus_heat_flux_y * n.y() + inner_minus_heat_flux_z * n.z();

        scalar desired_minus_heat_flux_x, desired_minus_heat_flux_y, desired_minus_heat_flux_z;
        if_constexpr (nature == compressible_Navier_Stokes::wall_nature::adiabatic) {
            desired_minus_heat_flux_x = inner_minus_heat_flux_x - inner_minus_heat_flux_n * n.x();
            desired_minus_heat_flux_y = inner_minus_heat_flux_y - inner_minus_heat_flux_n * n.y();
            desired_minus_heat_flux_z = inner_minus_heat_flux_z - inner_minus_heat_flux_n * n.z();

        }
        else if (nature == compressible_Navier_Stokes::wall_nature::isothermal) {
            desired_minus_heat_flux_x = inner_minus_heat_flux_n * n.x();
            desired_minus_heat_flux_y = inner_minus_heat_flux_n * n.y();
            desired_minus_heat_flux_z = inner_minus_heat_flux_n * n.z();

        }

        if (slip_wall) {
            wall_diffusion_flux(1, 0) = -minus_tau_xx;
            wall_diffusion_flux(1, 1) = -minus_tau_xy;
            wall_diffusion_flux(1, 2) = -minus_tau_xz;

            wall_diffusion_flux(2, 0) = -minus_tau_xy;
            wall_diffusion_flux(2, 1) = -minus_tau_yy;
            wall_diffusion_flux(2, 2) = -minus_tau_yz;

            wall_diffusion_flux(3, 0) = -minus_tau_xz;
            wall_diffusion_flux(3, 1) = -minus_tau_yz;
            wall_diffusion_flux(3, 2) = -minus_tau_zz;

            wall_diffusion_flux(4, 0) = 2. * desired_minus_heat_flux_x - inner_energy_flux_x;
            wall_diffusion_flux(4, 1) = 2. * desired_minus_heat_flux_y - inner_energy_flux_y;
            wall_diffusion_flux(4, 2) = 2. * desired_minus_heat_flux_z - inner_energy_flux_z;

        }
        else {
            const auto desired_minus_viscous_work_x = minus_tau_xx * desired_quantities.velocity.x() + minus_tau_xy * desired_quantities.velocity.y() + minus_tau_xz * desired_quantities.velocity.z();
            const auto desired_minus_viscous_work_y = minus_tau_xy * desired_quantities.velocity.x() + minus_tau_yy * desired_quantities.velocity.y() + minus_tau_yz * desired_quantities.velocity.z();
            const auto desired_minus_viscous_work_z = minus_tau_xz * desired_quantities.velocity.x() + minus_tau_yz * desired_quantities.velocity.y() + minus_tau_zz * desired_quantities.velocity.z();

            wall_diffusion_flux = inner_diffusion_flux;
            wall_diffusion_flux(4, 0) = 2. * (desired_minus_heat_flux_x + desired_minus_viscous_work_x) - inner_energy_flux_x;
            wall_diffusion_flux(4, 1) = 2. * (desired_minus_heat_flux_y + desired_minus_viscous_work_y) - inner_energy_flux_y;
            wall_diffusion_flux(4, 2) = 2. * (desired_minus_heat_flux_z + desired_minus_viscous_work_z) - inner_energy_flux_z;

        }

        return std::make_pair(wall_state, wall_diffusion_flux);

    }


    contrastate_star_type inner_contrastate_vib(std::size_t my_node,
                                                std::size_t neigh_node,
                                                bool force_wall,
                                                const Vector3d &n, const Vector3d &, const Vector3d &,
                                                scalar scale) const
    {
        const auto &q_me = this->_states[my_node];
        const auto q_me_out = output_state_type(q_me, this->_thermo);

        contrastate_star_type cstatestar;
        if (force_wall || (this->nodemarkers()[neigh_node] == IBVP_node_marker_type::penalized_with_solid)) {
           // wall state
           //const auto n_wall = -normalize(Vector3d{ this->_coordinates[my_node].x(), 0., this->_coordinates[my_node].z() });
           const auto &n_wall = n;
           const auto wall_state = nodal_wall_state<wall_nature>(_slip_wall, q_me, n_wall, desired_wall_quantities, this->_thermo);
           const auto wall_state_out = output_state_type(wall_state, this->_thermo);

           cstatestar = outer(_riemann_solver.state_star(q_me_out, wall_state_out), n);

        }
        else {
            const auto q_neigh_out = output_state_type(this->_states[neigh_node], this->_thermo);
            cstatestar = outer(_riemann_solver.state_star(q_me_out, q_neigh_out), n);

        }

        return cstatestar * scale;

    }


    template<compressible_Navier_Stokes::wall_nature nature>
    static state_type nodal_wall_state(bool slip_wall,
                                       const state_type &inner_state,
                                       const Vector3d &,
                                       compressible_Navier_Stokes::desired_wall_quantities<nature> desired_quantities,
                                       const thermo_type &thermo)
    {
        // wall state equation
        state_type wall_state;
        if (!slip_wall) {
            wall_state = -inner_state;
            wall_state.rho() = inner_state.rho();

            const auto desired_momentum = wall_state.rho() * desired_quantities.velocity;
            wall_state.rhou() = 2. * desired_momentum.x() - inner_state.rhou();
            wall_state.rhov() = 2. * desired_momentum.y() - inner_state.rhov();
            wall_state.rhow() = 2. * desired_momentum.z() - inner_state.rhow();

        }
        else {
            wall_state = inner_state;

        }

        const auto desired_internal_energy = compressible_Navier_Stokes::wall_internal_energy<nature>(inner_state, thermo, wall_state.rho(), desired_quantities);
        const auto desired_kinetic_energy = thermo.kinetic_energy(inner_state);
        wall_state.E() = 2. * (desired_internal_energy + desired_kinetic_energy) - inner_state.E();

        return wall_state;

    }

    bool _slip_wall;
    scalar _mixfactor_grads;
    scalar _mixfactor_qdots;
    scalar _inner_penalty_sigma0;

    RiemannSolverType _riemann_solver;

    std::vector<std::pair<Vector3d, Vector3d>> _tans_y;
    std::vector<std::pair<Vector3d, Vector3d>> _tans_z;
    std::vector<std::pair<Vector3d, Vector3d>> _tans_x;
    std::vector<std::size_t> _ijk2tanspos;
};



template<class GrandParentElementType,
         class RiemannSolverType>
class IBVPsubcellwithwallmodel_element : public IBVP_element<GrandParentElementType,
                                                             RiemannSolverType,
                                                             Donor_points_cloud<IBVP_mesh<typename compressible_RANS::SA_mesh<Hexamesh<IBVPsubcellwithwallmodel_element<GrandParentElementType, RiemannSolverType>, RiemannSolverType> > > > >
{
public:

    using base_type = IBVP_element<GrandParentElementType,
                                   RiemannSolverType,
                                   Donor_points_cloud<IBVP_mesh<typename compressible_RANS::SA_mesh<Hexamesh<IBVPsubcellwithwallmodel_element, RiemannSolverType> > > > >;

    using interface_type = typename base_type::interface_type;
    using typename base_type::thermo_type;
    using typename base_type::face_interface_type;
    using typename base_type::state_type;
    using typename base_type::output_state_type;
    using typename base_type::flux_type;
    using typename base_type::gradient_type;
    using typename base_type::Primitive_state_variables;
    using typename base_type::contraflux_star_type;
    using typename base_type::contrastate_star_type;

    static constexpr DG_method chosen_DG_method = base_type::chosen_DG_method;
    static constexpr gradient_method chosen_gradient_method = base_type::chosen_gradient_method;
    static constexpr splitform_method chosen_splitform_method = base_type::chosen_splitform_method;
    static constexpr bool nondimensional = base_type::nondimensional;


    static constexpr bool has_subcells = true;
    static constexpr auto wall_nature = compressible_Navier_Stokes::wall_nature::adiabatic;
    static constexpr auto desired_wall_quantities = compressible_Navier_Stokes::desired_wall_quantities<wall_nature>(Vector3d::zeros());


    // MEGATRAMPA, QUE LE FOLLEN
    using donor_points_cloud_type = Donor_points_cloud<
        IBVP_mesh<compressible_RANS::SA_mesh<Hexamesh<IBVPsubcellwithwallmodel_element, RiemannSolverType>>>>;


    template<typename... BaseTypeArgs>
    IBVPsubcellwithwallmodel_element(bool slip_wall,
                        scalar mixfactor_grads,
                        scalar mixfactor_qdots,
                        scalar inner_penalty_sigma0,
                        scalar inner_penalty_sigma0_wall,
                        scalar wall_diffusion_flag,
                        BaseTypeArgs&&... args) : base_type(std::forward<BaseTypeArgs>(args)...),
        _slip_wall{ slip_wall },
        _mixfactor_grads{ std::clamp(mixfactor_grads, 0., 1.) },
        _mixfactor_qdots{ std::clamp(mixfactor_qdots, 0., 1.) },
        _inner_penalty_sigma0{ inner_penalty_sigma0 },
        _inner_penalty_sigma0_wall{ inner_penalty_sigma0_wall },
        _wall_diffusion_flag{ wall_diffusion_flag },
        _riemann_solver(this->_thermo),
        _ijk2tanspos(this->N * this->M * this->R, std::numeric_limits<std::size_t>::max())
    {}


    void initialize(scalar t) override
    {
        base_type::initialize(t);

        for (auto ijk = 0u; ijk < this->N * this->M * this->R; ++ijk) {
            if (this->nodemarkers()[ijk] == IBVP_node_marker_type::penalized_with_solid) {

                const auto &xyz = this->_coordinates[ijk];
                Vector3d a_x, a_y, a_z;
                std::tie(a_x, a_y, a_z) = this->mapping().covariant_basis(xyz.x(), xyz.y(), xyz.z());
                const auto &Ja_x = std::get<0>(this->_contravariant_basis[ijk]);
                const auto &Ja_y = std::get<1>(this->_contravariant_basis[ijk]);
                const auto &Ja_z = std::get<2>(this->_contravariant_basis[ijk]);

                _ijk2tanspos[ijk] = _tans_x.size();
                _tans_y.emplace_back(std::make_pair(normalize(a_x - dot(Ja_y, a_x) * Ja_y), normalize(cross(Ja_y, a_x))));
                _tans_z.emplace_back(std::make_pair(normalize(a_x - dot(Ja_z, a_x) * Ja_z), normalize(cross(Ja_z, a_x))));
                _tans_x.emplace_back(std::make_pair(normalize(a_y - dot(Ja_x, a_y) * Ja_x), normalize(cross(Ja_x, a_y))));
            }
        }

        _tans_y.shrink_to_fit();
        _tans_z.shrink_to_fit();
        _tans_x.shrink_to_fit();
    }


    void operator()(scalar t) override
    {
        this->base_type::operator()(t);

        traverse_nodes([this](auto ijk, auto i, auto j, auto k)
                       {
                           auto &qdot = this->_statedots[ijk];
                           if (this->nodemarkers()[ijk] == IBVP_node_marker_type::penalized_with_solid) {

                               const auto qdot_vib = vib([this](auto&&... args)
                                                         {
                                                             return inner_contraflux_vib(std::forward<decltype(args)>(args)...);
                                                         }, this->comms->contrafluxes_star, ijk, i, j, k);

                               qdot = (1. - _mixfactor_qdots) * qdot + _mixfactor_qdots * qdot_vib;
                           }
                           else if (this->nodemarkers()[ijk] == IBVP_node_marker_type::subcell_completely_surrounded) {
                               qdot = state_type::zeros();
                           }
                       });
    }


    void outputs(scalar t) override
    {
        (void)t;

        // calculate artificial viscosity & initialize average viscosity
        this->_artificial_viscosity = this->artificial_viscosity_formula();
        this->_average_viscosity = 0.;

        // calculate gradient: the way we do it dependes on the chosen_gradient_method template parameter
        this->template gradient_formula<chosen_gradient_method>();
 
        traverse_nodes([this](auto ijk, auto i, auto j, auto k)
                       {
                           auto &grad = this->_gradients[ijk];
                           if (this->nodemarkers()[ijk] == IBVP_node_marker_type::penalized_with_solid) {
                               const auto grad_vib = vib([this](auto&&... args)
                                                         {
                                                             return inner_contrastate_vib(std::forward<decltype(args)>(args)...);
                                                         }, this->comms->contrastates_star, ijk, i, j, k);

                               scalar mg;
                               if (_mixfactor_grads < 0.) {
                                   const auto &q = this->_states[ijk];
                                   const auto vel = Vector3d{ q.rhou(), q.rhov(), q.rhow() } / q.rho();
                                   const auto n_wall = -normalize(Vector3d{ this->_coordinates[ijk].x(), 0., this->_coordinates[ijk].z() });
                                   const auto vel_t = vel - dot(vel, n_wall) * n_wall;
                                   mg = vel_t.norm() / vel.safe_norm();
                               }
                               else {
                                   mg = _mixfactor_grads;
                               }
                               grad = (1. - mg) * grad + mg * grad_vib;

                           }
                           else if (this->nodemarkers()[ijk] == IBVP_node_marker_type::subcell_completely_surrounded) {
                               grad = gradient_type::zeros();
                           }
                       });

        this->template volume_loop<chosen_DG_method>();
    }


    state_type source_term(std::size_t ijk, state_type source_ext,
                           const state_type &q, const gradient_type &g,
                           const Vector3d &node_coordinates, scalar t) const override
    {
        if (this->nodemarkers()[ijk] == IBVP_node_marker_type::penalized_with_wallmodel) {
            source_ext = base_type::source_term(ijk, source_ext, q, g, node_coordinates, t);
        }
        else {
            source_ext = base_type::base_type::source_term(ijk, source_ext, q, g, node_coordinates, t);
        }

        return source_ext;
    }


private:

    template<typename Fun>
    void traverse_nodes(Fun fun)
    {
        for (auto k = 0u; k < this->R; ++k) {
            const auto kNM = k * this->N * this->M;
            for (auto j = 0u; j < this->M; ++j) {
                const auto jN = j * this->N;
                for (auto i = 0u; i < this->N; ++i) {
                    fun(i + jN + kNM, i, j, k);
                }
            }
        }
    }

    template<typename InnerContraFluxOrStateVibFun,
             typename CommsContraFluxesOrContraStatesStar>
    auto vib(InnerContraFluxOrStateVibFun inner_contraflux_or_contrastate_vib_fun,
             const CommsContraFluxesOrContraStatesStar &comms_contrafluxes_or_contrastates_star,
             std::size_t ijk, std::size_t i, std::size_t j, std::size_t k) const
    {
        (void)comms_contrafluxes_or_contrastates_star;


        // ONLY FOR CUBES: n, tan1, tan2 can be taken directly from the contravariant basis.
        // For general elements, (n = contra, tan1 = covariant, tan2 = cross(n, tan1)), see
        // "Mapping_evauator::conforming_side_evaluation_impl"
        const auto &Ja_x = std::get<0>(this->_contravariant_basis[ijk]);
        const auto &Ja_y = std::get<1>(this->_contravariant_basis[ijk]);
        const auto &Ja_z = std::get<2>(this->_contravariant_basis[ijk]);
        const auto s_x = Ja_x.safe_norm();
        const auto s_y = Ja_y.safe_norm();
        const auto s_z = Ja_z.safe_norm();
        const auto u_x = Ja_x / s_x;
        const auto u_y = Ja_y / s_y;
        const auto u_z = Ja_z / s_z;


        const auto jN = j * this->N;
        const auto NM = this->N * this->M;
        const auto kNM = k * NM;

        // front
        const auto ik = i + kNM;
        //const auto cstar_front = j != 0u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                           ik + this->N * (j - 1u),
        //                                                                           -u_y, u_x, u_z,
        //                                                                           s_y) : comms_contrafluxes_or_contrastates_star.front()(i, k) * this->_sidesigns.front();
        const auto tanspos = _ijk2tanspos[ijk];
        const auto &tans_y = _tans_y[tanspos];
        const auto cstar_front = inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                         ik + this->N * (j - 1u),
                                                                         j == 0u,
                                                                         -u_y, tans_y.first, -tans_y.second,
                                                                         s_y);

        // back
        //const auto cstar_back = j != this->M - 1u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                                    ik + this->N * (j + 1u),
        //                                                                                    u_y, u_x, -u_z,
        //                                                                                    s_y) : comms_contrafluxes_or_contrastates_star.back()(i, k) * this->_sidesigns.back();
        const auto cstar_back = inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                        ik + this->N * (j + 1u),
                                                                        j == this->M - 1u,
                                                                        u_y, tans_y.first, tans_y.second,
                                                                        s_y);


        // bottom
        const auto ij = i + jN;
        //const auto cstar_bottom = k != 0u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                            ij + NM * (k - 1u),
        //                                                                            -u_z, u_x, -u_y,
        //                                                                            s_z) : comms_contrafluxes_or_contrastates_star.bottom()(i, j) * this->_sidesigns.bottom();
        const auto &tans_z = _tans_z[tanspos];
        const auto cstar_bottom = inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                          ij + NM * (k - 1u),
                                                                          k == 0u,
                                                                          -u_z, tans_z.first, -tans_z.second,
                                                                          s_z);

        // right
        const auto jk = jN + kNM;
        //const auto cstar_right = i != this->N - 1u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                                     i + 1u + jk,
        //                                                                                     u_x, u_y, u_z,
        //                                                                                     s_x) : comms_contrafluxes_or_contrastates_star.right()(j, k) * this->_sidesigns.right();
        const auto &tans_x = _tans_x[tanspos];
        const auto cstar_right = inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                         i + 1u + jk,
                                                                         i == this->N - 1u,
                                                                         u_x, tans_x.first, tans_x.second,
                                                                         s_x);

        // top
        //const auto cstar_top = k != this->R - 1u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                                   ij + NM * (k + 1u),
        //                                                                                   u_z, u_x, u_y,
        //                                                                                   s_z) : comms_contrafluxes_or_contrastates_star.top()(i, j) * this->_sidesigns.top();
        const auto cstar_top = inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                       ij + NM * (k + 1u),
                                                                       k == this->R - 1u,
                                                                       u_z, tans_z.first, tans_z.second,
                                                                       s_z);

        // left
        //const auto cstar_left = i != 0u ? inner_contraflux_or_contrastate_vib_fun(ijk,
        //                                                                          i - 1u + jk,
        //                                                                          -u_x, u_y, -u_z,
        //                                                                          s_x) : comms_contrafluxes_or_contrastates_star.left()(j, k) * this->_sidesigns.left();
        const auto cstar_left =  inner_contraflux_or_contrastate_vib_fun(ijk,
                                                                         i - 1u + jk,
                                                                         i == 0u,
                                                                         -u_x, tans_x.first, -tans_x.second,
                                                                         s_x);

        // FV approach
        return -this->_invJ[ijk] * (cstar_left + cstar_right +
                                    cstar_bottom + cstar_top +
                                    cstar_front + cstar_back);

    }


    contraflux_star_type inner_contraflux_vib(std::size_t my_node,
                                              std::size_t neigh_node,
                                              bool force_wall,
                                              const Vector3d &n, const Vector3d &tan1, const Vector3d &tan2,
                                              scalar scale) const
    {
        const auto &q_me = this->_states[my_node];
        const auto &g_me = this->_gradients[my_node];
        const auto mu_and_kappa_me = this->total_viscosity_and_conductivity(my_node, q_me, g_me);
        const auto diffusion_flux_me = this->diffusion_flux(my_node, q_me, g_me, mu_and_kappa_me, this->_artificial_viscosity);

        contraflux_star_type cfluxstar;
        if (force_wall || (this->nodemarkers()[neigh_node] == IBVP_node_marker_type::penalized_with_solid)) {
            // wall state & diffusion flux
            //const auto n_wall = -normalize(Vector3d{ this->_coordinates[my_node].x(), 0., this->_coordinates[my_node].z() });
            const auto &n_wall = n;
            state_type wall_state;
            flux_type wall_diffusion_flux;
            std::tie(wall_state, wall_diffusion_flux) = nodal_wall_outputs<wall_nature>(_slip_wall, q_me, diffusion_flux_me, n_wall, desired_wall_quantities, this->_thermo);

            const auto mu_average = std::get<0>(mu_and_kappa_me);
            const auto mu_artificial = this->_artificial_viscosity;
            constexpr auto face_max_polydeg_plus2 = 2.;
            const auto inv_normal_distance = scale * this->_invJ[my_node];
            const auto penalty_factor = _inner_penalty_sigma0 * inv_normal_distance * face_max_polydeg_plus2;
            const auto penalty_sigma = penalty_factor * mu_average + mu_artificial * scale;
            const auto jump = q_me - wall_state;

            cfluxstar = _riemann_solver.advection_flux_star(q_me, wall_state, n, tan1, tan2) +
                        _riemann_solver.mean_flux(diffusion_flux_me, wall_diffusion_flux) * n + penalty_sigma * jump;

        }
        else if (this->nodemarkers()[neigh_node] == IBVP_node_marker_type::penalized_with_wallmodel) {
            const auto wallmodel_index = this->_ijk2wallmodel_index[neigh_node];
            const auto &donor_state = this->_donor_points_cloud->state_at(this->_cloud_key + wallmodel_index);

             // state at the boundary, and tauw_wall, from a wall model
             const auto [boundary_state_, tau_wall] = boundary_state(wall_model_SA, this->_thermo,
                                                                     donor_state,
                                                                     this->_wall_normals[wallmodel_index],
                                                                     this->_donor_wall_distances[wallmodel_index],
                                                                     this->_boundary_wall_distances[wallmodel_index]);



             //const auto q_in = q_me;
             //const auto diffusion_flux_in = diffusion_flux_me;

             const auto &q_neigh = this->_states[neigh_node];
             const auto &g_neigh = this->_gradients[neigh_node];
             const auto mu_and_kappa_neigh = this->total_viscosity_and_conductivity(neigh_node, q_neigh, g_neigh);
             const auto diffusion_flux_neigh = this->diffusion_flux(neigh_node, q_neigh, g_neigh, mu_and_kappa_neigh, this->_artificial_viscosity);
             const auto q_in = q_neigh;
             const auto diffusion_flux_in = diffusion_flux_neigh;


             //state_type wall_state = 2. * boundary_state_ - q_in;
             //wall_state.rho() = boundary_state_.rho();
             //wall_state.E() = boundary_state_.E();
             auto wall_state = boundary_state_;


             const auto &donor_stress_tensor =
                 this->_donor_points_cloud->outputs_at(wallmodel_index).stress_tensor();

             auto wall_diffusion_flux = diffusion_flux_in;
             nearwall_diffusion_flux(wall_diffusion_flux,
                                     diffusion_flux_in,
                                     donor_stress_tensor,
                                     this->_wall_normals[wallmodel_index],
                                     boundary_state_,
                                     tau_wall,
                                     this->_boundary_wall_distances[wallmodel_index] / this->_donor_wall_distances[wallmodel_index],
                                     q_in,
                                     n);

             wall_diffusion_flux = (1. - _wall_diffusion_flag) * diffusion_flux_in + _wall_diffusion_flag * wall_diffusion_flux;

             const auto mu_average = std::get<0>(mu_and_kappa_me);
             const auto mu_artificial = this->_artificial_viscosity;
             constexpr auto face_max_polydeg_plus2 = 2.;
             const auto inv_normal_distance = scale * this->_invJ[my_node];
             const auto penalty_factor = _inner_penalty_sigma0_wall * inv_normal_distance * face_max_polydeg_plus2;
             const auto penalty_sigma = penalty_factor * mu_average + mu_artificial * scale;
             const auto jump = q_me - wall_state;

             cfluxstar = _riemann_solver.advection_flux_star(q_me, wall_state, n, tan1, tan2) +
                         _riemann_solver.mean_flux(diffusion_flux_me, wall_diffusion_flux) * n + penalty_sigma * jump;
        }
        else {
            const auto &q_neigh = this->_states[neigh_node];
            const auto &g_neigh = this->_gradients[neigh_node];
            const auto mu_and_kappa_neigh = this->total_viscosity_and_conductivity(neigh_node, q_neigh, g_neigh);
            const auto diffusion_flux_neigh = this->diffusion_flux(neigh_node, q_neigh, g_neigh, mu_and_kappa_neigh, this->_artificial_viscosity);

            const auto mu_average = 0.5 * (std::get<0>(mu_and_kappa_me) + std::get<0>(mu_and_kappa_neigh));
            const auto mu_artificial = this->_artificial_viscosity;
            constexpr auto face_max_polydeg_plus2 = 2.;
            const auto inv_normal_distance = scale * std::max(this->_invJ[my_node], this->_invJ[neigh_node]);
            const auto penalty_factor = _inner_penalty_sigma0 * inv_normal_distance * face_max_polydeg_plus2;
            const auto penalty_sigma = penalty_factor * mu_average + mu_artificial * scale;
            const auto jump = q_me - q_neigh;

            cfluxstar = _riemann_solver.advection_flux_star(q_me, q_neigh, n, tan1, tan2) +
                        _riemann_solver.mean_flux(diffusion_flux_me, diffusion_flux_neigh) * n + penalty_sigma * jump;

        }

        return cfluxstar * scale;

    }


    template<compressible_Navier_Stokes::wall_nature nature>
    static std::pair<state_type, flux_type> nodal_wall_outputs(bool slip_wall,
                                                               const state_type &inner_state, const flux_type &inner_diffusion_flux,
                                                               const Vector3d &n,
                                                               compressible_Navier_Stokes::desired_wall_quantities<nature> desired_quantities,
                                                               const thermo_type &)
    {

        // wall state output equation
        state_type wall_state = -inner_state;
        wall_state.rho() = inner_state.rho();
        wall_state.E() = inner_state.E();

        const auto normal_relative_rhovel = (wall_state.rho() * desired_quantities.velocity.x() - inner_state.rhou()) * n.x() +
                                            (wall_state.rho() * desired_quantities.velocity.y() - inner_state.rhov()) * n.y() +
                                            (wall_state.rho() * desired_quantities.velocity.z() - inner_state.rhow()) * n.z();

        wall_state.rhou() = 2. * normal_relative_rhovel * n.x() + inner_state.rhou();
        wall_state.rhov() = 2. * normal_relative_rhovel * n.y() + inner_state.rhov();
        wall_state.rhow() = 2. * normal_relative_rhovel * n.z() + inner_state.rhow();


        // wall diffusion flux output equation
        flux_type wall_diffusion_flux = flux_type::zeros();

        const auto &inner_energy_flux_x = inner_diffusion_flux(4, 0);
        const auto &inner_energy_flux_y = inner_diffusion_flux(4, 1);
        const auto &inner_energy_flux_z = inner_diffusion_flux(4, 2);

        const auto &minus_tau_xx = inner_diffusion_flux(1, 0);
        const auto &minus_tau_xy = inner_diffusion_flux(1, 1);
        const auto &minus_tau_xz = inner_diffusion_flux(1, 2);
        const auto &minus_tau_yy = inner_diffusion_flux(2, 1);
        const auto &minus_tau_yz = inner_diffusion_flux(2, 2);
        const auto &minus_tau_zz = inner_diffusion_flux(3, 2);

        const auto inv_innerrho = 1. / inner_state.rho();
        const auto inner_minus_viscous_work_x = (minus_tau_xx * inner_state.rhou() + minus_tau_xy * inner_state.rhov() + minus_tau_xz * inner_state.rhow()) * inv_innerrho;
        const auto inner_minus_viscous_work_y = (minus_tau_xy * inner_state.rhou() + minus_tau_yy * inner_state.rhov() + minus_tau_yz * inner_state.rhow()) * inv_innerrho;
        const auto inner_minus_viscous_work_z = (minus_tau_xz * inner_state.rhou() + minus_tau_yz * inner_state.rhov() + minus_tau_zz * inner_state.rhow()) * inv_innerrho;

        const auto inner_minus_heat_flux_x = inner_energy_flux_x - inner_minus_viscous_work_x;
        const auto inner_minus_heat_flux_y = inner_energy_flux_y - inner_minus_viscous_work_y;
        const auto inner_minus_heat_flux_z = inner_energy_flux_z - inner_minus_viscous_work_z;
        const auto inner_minus_heat_flux_n = inner_minus_heat_flux_x * n.x() + inner_minus_heat_flux_y * n.y() + inner_minus_heat_flux_z * n.z();

        scalar desired_minus_heat_flux_x, desired_minus_heat_flux_y, desired_minus_heat_flux_z;
        if_constexpr (nature == compressible_Navier_Stokes::wall_nature::adiabatic) {
            desired_minus_heat_flux_x = inner_minus_heat_flux_x - inner_minus_heat_flux_n * n.x();
            desired_minus_heat_flux_y = inner_minus_heat_flux_y - inner_minus_heat_flux_n * n.y();
            desired_minus_heat_flux_z = inner_minus_heat_flux_z - inner_minus_heat_flux_n * n.z();

        }
        else if (nature == compressible_Navier_Stokes::wall_nature::isothermal) {
            desired_minus_heat_flux_x = inner_minus_heat_flux_n * n.x();
            desired_minus_heat_flux_y = inner_minus_heat_flux_n * n.y();
            desired_minus_heat_flux_z = inner_minus_heat_flux_n * n.z();

        }

        if (slip_wall) {
            wall_diffusion_flux(1, 0) = -minus_tau_xx;
            wall_diffusion_flux(1, 1) = -minus_tau_xy;
            wall_diffusion_flux(1, 2) = -minus_tau_xz;

            wall_diffusion_flux(2, 0) = -minus_tau_xy;
            wall_diffusion_flux(2, 1) = -minus_tau_yy;
            wall_diffusion_flux(2, 2) = -minus_tau_yz;

            wall_diffusion_flux(3, 0) = -minus_tau_xz;
            wall_diffusion_flux(3, 1) = -minus_tau_yz;
            wall_diffusion_flux(3, 2) = -minus_tau_zz;

            wall_diffusion_flux(4, 0) = 2. * desired_minus_heat_flux_x - inner_energy_flux_x;
            wall_diffusion_flux(4, 1) = 2. * desired_minus_heat_flux_y - inner_energy_flux_y;
            wall_diffusion_flux(4, 2) = 2. * desired_minus_heat_flux_z - inner_energy_flux_z;

        }
        else {
            const auto desired_minus_viscous_work_x = minus_tau_xx * desired_quantities.velocity.x() + minus_tau_xy * desired_quantities.velocity.y() + minus_tau_xz * desired_quantities.velocity.z();
            const auto desired_minus_viscous_work_y = minus_tau_xy * desired_quantities.velocity.x() + minus_tau_yy * desired_quantities.velocity.y() + minus_tau_yz * desired_quantities.velocity.z();
            const auto desired_minus_viscous_work_z = minus_tau_xz * desired_quantities.velocity.x() + minus_tau_yz * desired_quantities.velocity.y() + minus_tau_zz * desired_quantities.velocity.z();

            wall_diffusion_flux = inner_diffusion_flux;
            wall_diffusion_flux(4, 0) = 2. * (desired_minus_heat_flux_x + desired_minus_viscous_work_x) - inner_energy_flux_x;
            wall_diffusion_flux(4, 1) = 2. * (desired_minus_heat_flux_y + desired_minus_viscous_work_y) - inner_energy_flux_y;
            wall_diffusion_flux(4, 2) = 2. * (desired_minus_heat_flux_z + desired_minus_viscous_work_z) - inner_energy_flux_z;

        }

        return std::make_pair(wall_state, wall_diffusion_flux);

    }


    contrastate_star_type inner_contrastate_vib(std::size_t my_node,
                                                std::size_t neigh_node,
                                                bool force_wall,
                                                const Vector3d &n, const Vector3d &, const Vector3d &,
                                                scalar scale) const
    {
        const auto &q_me = this->_states[my_node];
        const auto q_me_out = output_state_type(q_me, this->_thermo);

        contrastate_star_type cstatestar;
        if (force_wall || (this->nodemarkers()[neigh_node] == IBVP_node_marker_type::penalized_with_solid)) {
           // wall state
           //const auto n_wall = -normalize(Vector3d{ this->_coordinates[my_node].x(), 0., this->_coordinates[my_node].z() });
           const auto &n_wall = n;
           const auto wall_state = nodal_wall_state<wall_nature>(_slip_wall, q_me, n_wall, desired_wall_quantities, this->_thermo);
           const auto wall_state_out = output_state_type(wall_state, this->_thermo);

           cstatestar = outer(_riemann_solver.state_star(q_me_out, wall_state_out), n);

        }
        else if (this->nodemarkers()[neigh_node] == IBVP_node_marker_type::penalized_with_wallmodel) {
            const auto wallmodel_index = this->_ijk2wallmodel_index[neigh_node];
            const auto &donor_state = this->_donor_points_cloud->state_at(this->_cloud_key + wallmodel_index);

            // state at the boundary, and tauw_wall, from a wall model
            const auto[boundary_state_, tau_wall] = boundary_state(wall_model_SA, this->_thermo,
                donor_state,
                this->_wall_normals[wallmodel_index],
                this->_donor_wall_distances[wallmodel_index],
                this->_boundary_wall_distances[wallmodel_index]);


            //state_type wall_state = 2. * boundary_state_ - q_in;
            //wall_state.rho() = boundary_state_.rho();
            //wall_state.E() = boundary_state_.E();
            auto wall_state = boundary_state_;

            const auto wall_state_out = output_state_type(wall_state, this->_thermo);
            cstatestar = outer(_riemann_solver.state_star(q_me_out, wall_state_out), n);

        }
        else {
            const auto q_neigh_out = output_state_type(this->_states[neigh_node], this->_thermo);
            cstatestar = outer(_riemann_solver.state_star(q_me_out, q_neigh_out), n);

        }

        return cstatestar * scale;

    }


    template<compressible_Navier_Stokes::wall_nature nature>
    static state_type nodal_wall_state(bool slip_wall,
                                       const state_type &inner_state,
                                       const Vector3d &,
                                       compressible_Navier_Stokes::desired_wall_quantities<nature> desired_quantities,
                                       const thermo_type &thermo)
    {
        // wall state equation
        state_type wall_state;
        if (!slip_wall) {
            wall_state = -inner_state;
            wall_state.rho() = inner_state.rho();

            const auto desired_momentum = wall_state.rho() * desired_quantities.velocity;
            wall_state.rhou() = 2. * desired_momentum.x() - inner_state.rhou();
            wall_state.rhov() = 2. * desired_momentum.y() - inner_state.rhov();
            wall_state.rhow() = 2. * desired_momentum.z() - inner_state.rhow();

        }
        else {
            wall_state = inner_state;

        }

        const auto desired_internal_energy = compressible_Navier_Stokes::wall_internal_energy<nature>(inner_state, thermo, wall_state.rho(), desired_quantities);
        const auto desired_kinetic_energy = thermo.kinetic_energy(inner_state);
        wall_state.E() = 2. * (desired_internal_energy + desired_kinetic_energy) - inner_state.E();

        return wall_state;

    }


    template<typename WallModelType,
             typename ThermoType>
    static std::tuple<state_type, Vector3d> boundary_state(const WallModelType &wall_model,
                                                           const ThermoType &thermo,
                                                           const state_type &donor_state,
                                                           const Vector3d &wall_normal,
                                                           scalar donor_wall_distance,
                                                           scalar boundary_wall_distance)
    {
        //
        // Boundary state for a no-slip wall using a "law of the wall" (Musker, log, SA)
        //

        const auto &rho_donor = donor_state.rho();
        const auto vel_donor = Vector3d{ donor_state.rhou() / rho_donor, donor_state.rhov() / rho_donor, donor_state.rhow() / rho_donor };
        const auto mu_donor = thermo.viscosity(donor_state);

        // normal and tangential velocity vector at the donor point
        const auto vel_n_donor = dot(vel_donor, wall_normal) * wall_normal;
        const auto vel_t_donor = vel_donor - vel_n_donor;
        const auto v_t_donor = vel_t_donor.norm();


        // if the momentum vector and the wall_normal velocity vector are parallel, we get zero tangential velocity and our wall
        // models would break.
        if (v_t_donor > eps) {
            // kinematic viscosity on the wall assuming that it is constant in the near region
            const auto nu_wall = mu_donor / rho_donor;

            // friction velocity (again constant in the near region) using the donor's velocity and wall distance
            const auto u_tau = friction_velocity(wall_model, v_t_donor, nu_wall, donor_wall_distance);

            // yplus of the boundary
            const auto yplus = boundary_wall_distance * u_tau / nu_wall;

            // magnitude of the tangential velocity at the boundary point using the wall function
            const auto v_t = wall_model.uplus(yplus) * u_tau;

            // tangential velocity vector at the boundary by using the normalized
            // tangential velocity at the donor point.
            const auto t = vel_t_donor / v_t_donor;
            const auto vel_t = v_t * t;

            // linear interpolation for the normal velocity at the boundary point
            const auto linear_weight = boundary_wall_distance / donor_wall_distance;
            const auto vel_n = linear_weight * vel_n_donor;

            // momentum at the boundary, assuming that density is constant in the near region
            const auto rhovel = rho_donor * (vel_n + vel_t);

            // modelled_state (as always, density and energy are taken constant in the near region)
            state_type modelled_state;
            modelled_state.rho() = rho_donor;
            modelled_state.E() = donor_state.E();

            modelled_state.rhou() = rhovel.x();
            modelled_state.rhov() = rhovel.y();
            modelled_state.rhow() = rhovel.z();

            // calculate rhonu_tilde for RANSSA
            finalize_boundary_state(modelled_state, u_tau, yplus, boundary_wall_distance, nu_wall, rho_donor, linear_weight, donor_state);

            // viscous force vector (tau_w * tangent vector)
            const auto tau_wall = (rho_donor * u_tau * u_tau) * t;

            return std::make_tuple(modelled_state, tau_wall);

        }
        else {
            // revert to the linear model for zero tangential velocities
            // the formula is state * linear_weight except for density and energy
            const auto linear_weight = boundary_wall_distance / donor_wall_distance;

            state_type modelled_state = donor_state * linear_weight;

            modelled_state.rho() = donor_state.rho();
            modelled_state.E() = donor_state.E();

            // donor velocity
            const auto &rho_donor = donor_state.rho();
            const auto vel_donor = Vector3d{ donor_state.rhou() / rho_donor, donor_state.rhov() / rho_donor, donor_state.rhow() / rho_donor };
            const auto mu_donor = thermo.viscosity(donor_state);

            // normal and tangential velocity vector at the donor point
            const auto vel_n_donor = dot(vel_donor, wall_normal) * wall_normal;
            const auto vel_t_donor = vel_donor - vel_n_donor;
            const auto v_t_donor = vel_t_donor.norm();

            // tangent vector
            const auto t = vel_t_donor / v_t_donor;

            // tau_wall (linear formula)
            const auto tau_wall = (v_t_donor * mu_donor / donor_wall_distance) * t;

            return std::make_tuple(modelled_state, tau_wall);
        }

    }

    template<typename WallModelType>
    static scalar friction_velocity(const WallModelType &wall_model, scalar v_t, scalar nu_wall, scalar wall_distance)
    {
        //
        // Calculates u_tau given a tangential speed, a kinematic viscosity and a wall distance
        //

        // yplus = c / uplus
        const auto c = v_t * wall_distance / nu_wall;

        // we want to solve uplus = F(yplus) = F(c / uplus), where F is the law of the wall,
        // use a seed from the viscous sublayer
        static constexpr std::size_t max_iters = 1000u;
        static constexpr scalar tol = 1e-13;
        const auto seed = std::sqrt(c);


        //#define _FPITER
#ifdef _FPITER
            // fixed point iteration
        const auto F = [c, &wall_model](scalar uplus)
        {
            const auto yplus = c / uplus;
            return wall_model.uplus(yplus);
        };

#ifdef _MSC_VER
        scalar uplus;
        int exitflag;
        std::tie(uplus, exitflag)
#else
        const auto[uplus, exitflag]
#endif
            = fixed_point_iteration<scalar>(F, seed, max_iters, tol);


#else
            // Newton
        const auto FN = [c, &wall_model](scalar uplus)
        {
            const auto yplus = c / uplus;
            return uplus - wall_model.uplus(yplus);
        };
        const auto dFN_duplus = [c, &wall_model](scalar uplus)
        {
            const auto yplus = c / uplus;
            const auto dyplus_duplus = -yplus / uplus;
            return 1. - wall_model.duplus_dyplus(yplus) * dyplus_duplus;
        };

#ifdef _MSC_VER
        scalar uplus;
        int exitflag;
        std::tie(uplus, std::ignore, exitflag)
#else
        const auto[uplus, __ignore, exitflag]
#endif
            = Newton_method(FN, dFN_duplus, seed, 1., max_iters, tol, tol);


#endif
#ifdef _FPITER
#undef _FPITER
#endif

        if (exitflag != tr7::numeric_success) {
            std::runtime_error excp("naiveDG::IB_external::Wall_model: unable to find uplus with the law of the wall.");
            std::cerr << excp.what() << std::endl;
            throw excp;
        }

        if (uplus > eps) {
            // return friction velocity u_tau = u / uplus
            return v_t / uplus;
        }
        else {
            return std::numeric_limits<scalar>::max();

        }

    }

    static void finalize_boundary_state(state_type &boundary_state, scalar u_tau, scalar yplus, scalar wall_dist,
                                        scalar nu_wall, scalar rho_wall, scalar linear_weight, const state_type &donor_state)
    {
        //
        // Calculates rhonu_tilde at the boundary and assigns it to boundary_state.rhonu_tilde()
        // Uses the mixing length assumption, nu_turb = k * u_tau * wall_dist * D, where k is
        // von Karman's constant and D is van Dryest's damping term, equal to (1 - exp(-yplus / Aplus))^2,
        // with Aplus being a constant equal to 19. Also, by Spalart-Allmaras' model,
        // nu_turb = fv1(nu_tilde / nu) * nu_tilde, so we get an equation to solve nu_tilde.
        //

        static constexpr scalar von_Karman_kappa = 0.41;
        static constexpr scalar inv_Aplus_van_Dryest = 1. / 19.;
        static constexpr scalar cv1_cube = 7.1 * 7.1 * 7.1;

        auto D_van_Dryest = 1. - std::exp(-yplus * inv_Aplus_van_Dryest);
        D_van_Dryest *= D_van_Dryest;


        // nu_tilde / nu = c * fv1(nu_tilde / nu) --> X = c * fv1(X)
        const auto c = von_Karman_kappa * u_tau * wall_dist * D_van_Dryest / nu_wall;


        if (std::abs(c) > eps) {
#define _ROOTS
#ifdef _ROOTS
            // roots of the quartic equation, we solve for X = nu_tilde / nu_wall
#ifdef _MSC_VER
            std::array<scalar, 4> roots;
            int num_real_roots;
            std::tie(roots, num_real_roots)
#else
            auto[roots, num_real_roots]
#endif
                = quartic_roots<scalar>(1., -c, 0., 0., -c * cv1_cube);

            // take the smallest positive real root
            auto real_roots_end = std::next(roots.begin(), num_real_roots);
            std::sort(roots.begin(), real_roots_end);
            const auto rit = std::lower_bound(roots.begin(), real_roots_end, 0.);
            const bool failure = (rit == real_roots_end);
            const auto X = failure ? 0. : *rit;

            // no positive real roots, solution failed
            if (failure) {
                std::runtime_error excp("naiveDG::finalize_boundary_state: unable to find nu_tilde with the mixing length assumption.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

#else
            // iterative method, we solve for X = nu_tilde / nu_wall
            static constexpr std::size_t max_iters = 1000u;
            static constexpr scalar tol = 1e-13;
            const auto seed = c;

            //#define _FPITER
#ifdef _FPITER
                // fixed-point iteration
            const auto F = [c](scalar X)
            {
                const auto X3 = X * X * X;
                return c * (X3 + cv1_cube) / X3;

            };
#ifdef _MSC_VER
            scalar X;
            int exitflag;
            std::tie(X, exitflag)
#else
            const auto[X, exitflag]
#endif
                = fixed_point_iteration<scalar>(F, seed, max_iters, tol);


#else
                // Newton
            const auto FN = [c](scalar X)
            {
                const auto X3 = X * X * X;
                return X - c * (X3 + cv1_cube) / X3;

            };
            const auto dFN_dnu_tilde = [c](scalar X)
            {
                const auto X4 = X * X * X * X;
                return 1. + 3. * c * cv1_cube / X4;
            };
#ifdef _MSC_VER
            scalar X;
            int exitflag;
            std::tie(X, std::ignore, exitflag)
#else
            const auto[X, __ignore, exitflag]
#endif
                = Newton_method(FN, dFN_dnu_tilde, seed, 1., max_iters, tol, tol);


#endif
#ifdef _FPITER
#undef _FPITER
#endif
            if (exitflag != tr7::numeric_success) {
                std::runtime_error excp("naiveDG::finalize_boundary_state: unable to find nu_tilde with the mixing length assumption.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            X = std::max(X, 0.);

#endif
#ifdef _ROOTS
#undef _ROOTS
#endif
            boundary_state.rhonu_tilde() = X * nu_wall * rho_wall;

        }
        else {
            // linear interpolation when we have no equation to solve...
            boundary_state.rhonu_tilde() = linear_weight * donor_state.rhonu_tilde();

        }


    }

    static void nearwall_diffusion_flux(flux_type &outer_diffusion_flux, const flux_type &inner_diffusion_flux,
                                        const Matrix3x3 &donor_stress_tensor, const Vector3d &wall_normal,
                                        const state_type &boundary_state, const Vector3d &tau_wall, scalar linear_weight,
                                        const state_type &inner_state, const Vector3d &face_normal)
    {
        //
        // Interpolates to the boundary the tau_wall that arises from the wall model,
        // and edits outer_diffusion_flux accordingly.
        //
        // NOTE: on entry, outer_diffusion_flux MUST BE == inner_diffusion_flux
        //

        if (tau_wall.norm() > eps) {

            // wall stress tensor from the stress force
            const auto wall_stress_tensor = outer(tau_wall, wall_normal);

            // linear interpolation to obtain the desired stress tensor
            const auto desired_stress_tensor = linear_weight * (donor_stress_tensor - wall_stress_tensor) + wall_stress_tensor;

            // set the outer stress tensor
            const auto &inner_minus_tau_xx = inner_diffusion_flux(1, 0);
            const auto &inner_minus_tau_xy = inner_diffusion_flux(1, 1);
            const auto &inner_minus_tau_xz = inner_diffusion_flux(1, 2);
            const auto &inner_minus_tau_yy = inner_diffusion_flux(2, 1);
            const auto &inner_minus_tau_yz = inner_diffusion_flux(2, 2);
            const auto &inner_minus_tau_zz = inner_diffusion_flux(3, 2);

            const auto inner_minus_stress_tensor = Matrix3x3{ inner_minus_tau_xx, inner_minus_tau_xy, inner_minus_tau_xz,
                                                              inner_minus_tau_xy, inner_minus_tau_yy, inner_minus_tau_yz,
                                                              inner_minus_tau_xz, inner_minus_tau_yz, inner_minus_tau_zz };

            const auto outer_minus_stress_tensor = (-2.) * desired_stress_tensor - inner_minus_stress_tensor;

            outer_diffusion_flux(1, 0) = outer_minus_stress_tensor.xx();
            outer_diffusion_flux(1, 1) = outer_minus_stress_tensor.xy();
            outer_diffusion_flux(1, 2) = outer_minus_stress_tensor.xz();

            outer_diffusion_flux(2, 0) = outer_minus_stress_tensor.xy();
            outer_diffusion_flux(2, 1) = outer_minus_stress_tensor.yy();
            outer_diffusion_flux(2, 2) = outer_minus_stress_tensor.yz();

            outer_diffusion_flux(3, 0) = outer_minus_stress_tensor.xz();
            outer_diffusion_flux(3, 1) = outer_minus_stress_tensor.yz();
            outer_diffusion_flux(3, 2) = outer_minus_stress_tensor.zz();


            // get the inner energy flux
            const auto &inner_energy_flux_x = inner_diffusion_flux(4, 0);
            const auto &inner_energy_flux_y = inner_diffusion_flux(4, 1);
            const auto &inner_energy_flux_z = inner_diffusion_flux(4, 2);

            const auto inv_innerrho = 1. / inner_state.rho();
            const auto inner_minus_viscous_work_x = (inner_minus_tau_xx * inner_state.rhou() + inner_minus_tau_xy * inner_state.rhov() + inner_minus_tau_xz * inner_state.rhow()) * inv_innerrho;
            const auto inner_minus_viscous_work_y = (inner_minus_tau_xy * inner_state.rhou() + inner_minus_tau_yy * inner_state.rhov() + inner_minus_tau_yz * inner_state.rhow()) * inv_innerrho;
            const auto inner_minus_viscous_work_z = (inner_minus_tau_xz * inner_state.rhou() + inner_minus_tau_yz * inner_state.rhov() + inner_minus_tau_zz * inner_state.rhow()) * inv_innerrho;

            const auto inner_minus_heat_flux_x = inner_energy_flux_x - inner_minus_viscous_work_x;
            const auto inner_minus_heat_flux_y = inner_energy_flux_y - inner_minus_viscous_work_y;
            const auto inner_minus_heat_flux_z = inner_energy_flux_z - inner_minus_viscous_work_z;
            const auto inner_minus_heat_flux_n = inner_minus_heat_flux_x * wall_normal.x() + inner_minus_heat_flux_y * wall_normal.y() + inner_minus_heat_flux_z * wall_normal.z();

            // set the outer energy flux

            // we want a viscous work given by the desired stress tensor and the desired velocity
            const auto inv_boundaryrho = 1. / boundary_state.rho();
            const auto desired_minus_viscous_work_x = -(desired_stress_tensor.xx() * boundary_state.rhou() + desired_stress_tensor.xy() * boundary_state.rhov() + desired_stress_tensor.xz() * boundary_state.rhow()) * inv_boundaryrho;
            const auto desired_minus_viscous_work_y = -(desired_stress_tensor.xy() * boundary_state.rhou() + desired_stress_tensor.yy() * boundary_state.rhov() + desired_stress_tensor.yz() * boundary_state.rhow()) * inv_boundaryrho;
            const auto desired_minus_viscous_work_z = -(desired_stress_tensor.xz() * boundary_state.rhou() + desired_stress_tensor.yz() * boundary_state.rhov() + desired_stress_tensor.zz() * boundary_state.rhow()) * inv_boundaryrho;

            // we want a heat flux calculated from the inner one,
            // we'll only retain the tangent heat flux (adiabatic wall)
            const auto desired_minus_heat_flux_x = inner_minus_heat_flux_x - inner_minus_heat_flux_n * wall_normal.x();
            const auto desired_minus_heat_flux_y = inner_minus_heat_flux_y - inner_minus_heat_flux_n * wall_normal.y();
            const auto desired_minus_heat_flux_z = inner_minus_heat_flux_z - inner_minus_heat_flux_n * wall_normal.z();

            outer_diffusion_flux(4, 0) = 2. * (desired_minus_heat_flux_x + desired_minus_viscous_work_x) - inner_energy_flux_x;
            outer_diffusion_flux(4, 1) = 2. * (desired_minus_heat_flux_y + desired_minus_viscous_work_y) - inner_energy_flux_y;
            outer_diffusion_flux(4, 2) = 2. * (desired_minus_heat_flux_z + desired_minus_viscous_work_z) - inner_energy_flux_z;

        }
        else {
            // revert to what we do for the linear wall model

            // NOTE: on entry, outer_diffusion_flux MUST BE == inner_diffusion_flux
            //

            // get the inner energy flux
            const auto &inner_energy_flux_x = inner_diffusion_flux(4, 0);
            const auto &inner_energy_flux_y = inner_diffusion_flux(4, 1);
            const auto &inner_energy_flux_z = inner_diffusion_flux(4, 2);

            const auto &minus_tau_xx = inner_diffusion_flux(1, 0);
            const auto &minus_tau_xy = inner_diffusion_flux(1, 1);
            const auto &minus_tau_xz = inner_diffusion_flux(1, 2);
            const auto &minus_tau_yy = inner_diffusion_flux(2, 1);
            const auto &minus_tau_yz = inner_diffusion_flux(2, 2);
            const auto &minus_tau_zz = inner_diffusion_flux(3, 2);

            const auto inv_innerrho = 1. / inner_state.rho();
            const auto inner_minus_viscous_work_x = (minus_tau_xx * inner_state.rhou() + minus_tau_xy * inner_state.rhov() + minus_tau_xz * inner_state.rhow()) * inv_innerrho;
            const auto inner_minus_viscous_work_y = (minus_tau_xy * inner_state.rhou() + minus_tau_yy * inner_state.rhov() + minus_tau_yz * inner_state.rhow()) * inv_innerrho;
            const auto inner_minus_viscous_work_z = (minus_tau_xz * inner_state.rhou() + minus_tau_yz * inner_state.rhov() + minus_tau_zz * inner_state.rhow()) * inv_innerrho;

            const auto inner_minus_heat_flux_x = inner_energy_flux_x - inner_minus_viscous_work_x;
            const auto inner_minus_heat_flux_y = inner_energy_flux_y - inner_minus_viscous_work_y;
            const auto inner_minus_heat_flux_z = inner_energy_flux_z - inner_minus_viscous_work_z;
            const auto inner_minus_heat_flux_n = inner_minus_heat_flux_x * face_normal.x() + inner_minus_heat_flux_y * face_normal.y() + inner_minus_heat_flux_z * face_normal.z();


            // the stress tensor is the inner one, this is already set since, on entry,
            // outer_diffusion_flux == inner_diffusion_flux on. We have to set the outer
            // energy flux

            // we want a viscous work given by the inner stress tensor and the desired velocity
            const auto inv_boundaryrho = 1. / boundary_state.rho();
            const auto desired_minus_viscous_work_x = (minus_tau_xx * boundary_state.rhou() + minus_tau_xy * boundary_state.rhov() + minus_tau_xz * boundary_state.rhow()) * inv_boundaryrho;
            const auto desired_minus_viscous_work_y = (minus_tau_xy * boundary_state.rhou() + minus_tau_yy * boundary_state.rhov() + minus_tau_yz * boundary_state.rhow()) * inv_boundaryrho;
            const auto desired_minus_viscous_work_z = (minus_tau_xz * boundary_state.rhou() + minus_tau_yz * boundary_state.rhov() + minus_tau_zz * boundary_state.rhow()) * inv_boundaryrho;

            // we want a heat flux calculated from the inner one,
            // we'll only retain the tangent heat flux (adiabatic wall)
            const auto desired_minus_heat_flux_x = inner_minus_heat_flux_x - inner_minus_heat_flux_n * face_normal.x();
            const auto desired_minus_heat_flux_y = inner_minus_heat_flux_y - inner_minus_heat_flux_n * face_normal.y();
            const auto desired_minus_heat_flux_z = inner_minus_heat_flux_z - inner_minus_heat_flux_n * face_normal.z();

            outer_diffusion_flux(4, 0) = 2. * (desired_minus_heat_flux_x + desired_minus_viscous_work_x) - inner_energy_flux_x;
            outer_diffusion_flux(4, 1) = 2. * (desired_minus_heat_flux_y + desired_minus_viscous_work_y) - inner_energy_flux_y;
            outer_diffusion_flux(4, 2) = 2. * (desired_minus_heat_flux_z + desired_minus_viscous_work_z) - inner_energy_flux_z;
        }

    }


    bool _slip_wall;
    scalar _mixfactor_grads;
    scalar _mixfactor_qdots;
    scalar _inner_penalty_sigma0;
    scalar _inner_penalty_sigma0_wall;
   scalar _wall_diffusion_flag;
    RiemannSolverType _riemann_solver;

    std::vector<std::pair<Vector3d, Vector3d>> _tans_y;
    std::vector<std::pair<Vector3d, Vector3d>> _tans_z;
    std::vector<std::pair<Vector3d, Vector3d>> _tans_x;
    std::vector<std::size_t> _ijk2tanspos;
};


//
// The test.
//

template<typename ElementInterface>
using Face_interface_T_IBVP_RANSSA = Face_interface<ElementInterface, compressible_RANS::SA_state::contraflux_type>;


inline int testIBVP(const std::string &params_filename)
{
    using namespace compressible_Navier_Stokes;
    using namespace compressible_RANS;

    static constexpr bool nondimensional = true;


    Paramfile pf(params_filename);


    pf.try_get("NUM_DONOR_ATTEMPTS", NUM_DONOR_ATTEMPTS);
    pf.try_get("WALL_DISTANCE_INSIDE", WALL_DISTANCE_INSIDE);

    // read general parameters
    const auto sopts = Case_launcher::read_solution_options(pf, "");

    const auto topts = Case_launcher::read_time_options(pf, "");

    const auto solveropt = Case_launcher::read_solver(pf, "solver");

    const auto spatial_spec = Case_launcher::read_spatial_specification(pf, "");

    const auto refs = Case_launcher::read_references(pf, "");

    const auto freestream = Case_launcher::read_freestream(pf, refs, "");

    using thermo_type = Ideal_gas_thermo<Sutherland_viscosity_law, nondimensional>;
    using dimensional_thermo_type = Ideal_gas_thermo<Sutherland_viscosity_law, false>;
    std::shared_ptr<thermo_type> thermo;
    std::shared_ptr<dimensional_thermo_type> thermo_dimensional;
    std::tie(thermo, thermo_dimensional) = Case_launcher::read_thermo<thermo_type>(pf, refs, &freestream, "");

    const auto num_opts = Case_launcher::read_numerical_options(pf, "");

    const auto jac_opts = Case_launcher::read_jacobian_options(pf, "jacobian");


    // read the immersed body
    std::unique_ptr<Immersed_solid> body;
    std::string body_name = pf.get<std::string>("body");

    if (body_name == "cylinder") {
        const auto origin = Vector3d(pf.get<std::array<scalar, 3>>("origin")); // Vector3d{ 2., 0., 2. }
        const auto radius = pf.get<scalar>("radius"); // 0.45;

        const auto axis = Vector3d{ 0., 1., 0. };
        body = std::make_unique<Immersed_cylinder>(body_name, origin, axis, radius);

    }
    else if (body_name == "cuboid") {
        const auto origin = Vector3d(pf.get<std::array<scalar, 3>>("origin"));
        const auto length_x = pf.get<scalar>("length_x");
        const auto length_z = pf.get<scalar>("length_z");
        const auto pitch_deg = pf.get<scalar>("pitch_deg");

        const auto length_y = 2.;
        const auto yaw_deg = 0.;
        const auto roll_deg = 0.;

        // Earth2aero axes (Earth axes are the classic flight mechanics ones, aero are the mesh axes)
        const auto T_e2a = Matrix3x3{ -1., 0., 0.,
            0., 1., 0.,
            0., 0., -1. };
        // body2earth
        const auto T_b2e = Matrix3x3{ tr7::to_rotmat(tr7::Euler_angles{ deg2rad(yaw_deg), deg2rad(pitch_deg), deg2rad(roll_deg) }) };

        // body2areo
        const auto T_b2a = T_e2a * T_b2e;

        body = std::make_unique<Immersed_cuboid>(body_name, origin, T_b2a, length_x, length_y, length_z);


    }
    else if (body_name == "naca0012") {
        const auto pos_leading_edge = Vector3d(pf.get<std::array<scalar, 3>>("pos_leading_edge"));
        const auto chord = pf.get<scalar>("chord");
        const auto pitch_deg = pf.get<scalar>("pitch_deg");

        auto zmax_div_chord = Immersed_naca0012::zmax_div_chord_standard;
        pf.try_get("zmax_div_chord", zmax_div_chord);

        const auto span = 2.;
        const auto yaw_deg = 0.;
        const auto roll_deg = 0.;

        // Earth2aero axes (Earth axes are the classic flight mechanics ones, aero are the mesh axes)
        const auto T_e2a = Matrix3x3{ -1., 0., 0.,
            0., 1., 0.,
            0., 0., -1. };
        // body2earth
        const auto T_b2e = Matrix3x3{ tr7::to_rotmat(tr7::Euler_angles{ deg2rad(yaw_deg), deg2rad(pitch_deg), deg2rad(roll_deg) }) };

        // body2areo
        const auto T_b2a = T_e2a * T_b2e;

        body = std::make_unique<Immersed_naca0012>(body_name, pos_leading_edge, chord, T_b2a, span, zmax_div_chord);

    }
    else if (body_name == "bump") {
        body = std::make_unique<Immersed_bump>(body_name);
    }
    else {
        std::runtime_error excp("naiveDG::testIBVP: unknown body type.");
        std::cerr << excp.what() << std::endl;
        throw excp;
    }


    // read donor distance limits
    std::array<scalar, 2> donordist_limits;
    if (pf.contains("donordist")) {
        donordist_limits[0] = pf.get<scalar>("donordist");
        donordist_limits[1] = donordist_limits[0];
    }
    else {
        donordist_limits[0] = pf.get<scalar>("donordist_min");
        donordist_limits[1] = pf.get<scalar>("donordist_max");
    }


    // NS or RANSSAneg simulation
    if (pf.get<std::string>("equations") == "NS") {

        throw std::runtime_error("NS WITH IBVP IS NOT SUPPORTED");

    }
    else if (pf.get<std::string>("equations") == "RANSSAneg") {
        // Spalart-Allmaras
        const auto sa_model = Case_launcher::read_SA_model<true>(pf);

        // boundary conditions
        auto nu_tilde_factor_default = sa_inflow_bc_description::nu_tilde_factor_NASA;
        pf.try_get("nu_tilde_factor", nu_tilde_factor_default);
        const auto bc_spec = Case_launcher::read_boundary_conditions<compressible_RANS::SA_state>(pf, refs, &freestream, nu_tilde_factor_default);

        // source term & frame kinematics
        const auto source = Zero_source<compressible_RANS::SA_state>{};
        const auto frame_kinematics = Frame_kinematics<nondimensional>();

        // initial condition
        scalar aoa_deg = 0.;
        pf.try_get("aoa_deg", aoa_deg);
        const auto nu_tilde = nu_tilde_factor_default * thermo_dimensional->viscosity_law()(freestream.temperature) / freestream.density;
        const auto dir = Vector3d{ std::cos(deg2rad(aoa_deg)), 0., std::sin(deg2rad(aoa_deg)) };
        const auto u = freestream.velocity * dir.x();
        const auto v = freestream.velocity * dir.y();
        const auto w = freestream.velocity * dir.z();
        const auto q0 = Constant_initial_state<compressible_RANS::SA_state>(compressible_RANS::SA_state::from_primitives(freestream.density, u, v, w, freestream.pressure, nu_tilde, *thermo_dimensional));


        // Riemann solver type
        using Riemann_solver_type = SA_Riemann_solver<Riemann_formula::standard_Roe,
            gradient_method::BR1,
            splitform_method::Pirozzoli,
            nondimensional,
            thermo_type>;

        bool subcell = false;
        pf.try_get("subcell", subcell);
        bool subcell_with_wallmodel = false;
        pf.try_get("subcell_with_wallmodel", subcell_with_wallmodel);
        if (subcell_with_wallmodel && subcell) {
            throw std::runtime_error("NO SE PUEDE subcell y subcell_with_wallmodel A LA VEZ");
        }

        if (!subcell && !subcell_with_wallmodel) {
            // element type
            using element_type = IBVP_element<Element<Face_interface_T_IBVP_RANSSA,
                compressible_RANS::SA_state,
                compressible_RANS::SA_Pirozzoli_entropy_vector,
                DG_method::splitform,
                gradient_method::BR1,
                splitform_method::Pirozzoli,
                nondimensional,
                thermo_type>,
                Riemann_solver_type>;

            // mesh type
            using mesh_type = IBVP_mesh<SA_mesh<Hexamesh<element_type, Riemann_solver_type>>>;


            //// create monitors
            register_all_monitors<mesh_type>();
            monitor_team<mesh_type> mteam;
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::ib_steady_force, std::string("total_force_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::surface, std::string("surface_of_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::mass_flow, std::string("mass_flow_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::velocity_flow, std::string("velocity_flow_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::force, std::string("NONIB_total_force_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::pressure_force, std::string("NONIB_pressure_force_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::viscous_force, std::string("NONIB_viscous_force_force_over_body"), std::string(body->name())));


            // create mesh and converge it
            const auto create_ivbp_mesh = [&](const auto &IC, auto... args)
            {
                return mesh_type(*body,
                                  pf.get<scalar>("wallmodel_layer_width"),
                                  donordist_limits,
                                  pf.get<scalar>("min_boundary_wall_distance"),
                                  false,
                                  static_cast<bool>(pf.get<scalar>("mark_solid_elements_if_any_inside")),
                                  static_cast<bool>(pf.get<scalar>("mark_solid_elements_if_any_inside_or_wall")),
                                  sa_model,
                                  refs,
                                  *thermo,
                                  pf.get<std::string>("mesh_filename"),
                                  solveropt,
                                  bc_spec,
                                  spatial_spec.get(),
                                  dimensions_specification("xz"),
                                  IC,
                                  source,
                                  frame_kinematics,
                                  num_opts,
                                  jac_opts,
                                  Penalty_solid(pf, "eta_solid"),
                                  str2IB_wall_model_formula(pf.get<std::string>("wall_model_formula")),
                                  Penalty_wallmodel(pf, "eta_wallmodel"),
                                  static_cast<bool>(pf.get<scalar>("initialize_solid_nodes")),
                                  static_cast<bool>(pf.get<scalar>("initialize_wallmodel_nodes")),
                                  pf.get<scalar>("tol_wall_distance"));
            };

            auto mesh = pf.contains("initial_condition") ? create_ivbp_mesh(Case_launcher::read_mesh_restarter(pf)) : create_ivbp_mesh(q0);
            Simulator::converge(mesh, mteam, topts, sopts);

        }
        else if (subcell) {
            // element type
            using element_type = IBVPsubcell_element<Element<Face_interface_T_IBVP_RANSSA,
                compressible_RANS::SA_state,
                compressible_RANS::SA_Pirozzoli_entropy_vector,
                DG_method::splitform,
                gradient_method::BR1,
                splitform_method::Pirozzoli,
                nondimensional,
                thermo_type>,
                Riemann_solver_type>;

            // mesh type
            using mesh_type = IBVP_mesh<SA_mesh<Hexamesh<element_type, Riemann_solver_type>>>;


            //// create monitors
            register_all_monitors<mesh_type>();
            monitor_team<mesh_type> mteam;
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::ib_steady_force, std::string("total_force_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::surface, std::string("surface_of_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::mass_flow, std::string("mass_flow_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::velocity_flow, std::string("velocity_flow_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::force, std::string("NONIB_total_force_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::pressure_force, std::string("NONIB_pressure_force_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::viscous_force, std::string("NONIB_viscous_force_force_over_body"), std::string(body->name())));


            // create mesh and converge it
            const auto create_ivbpsubcell_mesh = [&](const auto &IC, auto... args)
            {
                return mesh_type(*body,
                                  pf.get<scalar>("wallmodel_layer_width"),
                                  donordist_limits,
                                  pf.get<scalar>("min_boundary_wall_distance"),
                                  static_cast<bool>(pf.get<scalar>("mark_subcell_completely_surrounded")),
                                  static_cast<bool>(pf.get<scalar>("mark_solid_elements_if_any_inside")),
                                  static_cast<bool>(pf.get<scalar>("mark_solid_elements_if_any_inside_or_wall")),
                                  sa_model,
                                  refs,
                                  *thermo,
                                  pf.get<std::string>("mesh_filename"),
                                  solveropt,
                                  bc_spec,
                                  spatial_spec.get(),
                                  dimensions_specification("xz"),
                                  IC,
                                  source,
                                  frame_kinematics,
                                  num_opts,
                                  jac_opts,
                                  std::isinf(freestream.Reynolds),
                                  pf.get<scalar>("mixfactor_grads"),
                                  pf.get<scalar>("mixfactor_qdots"),
                                  pf.get<scalar>("inner_penalty_sigma0"),
                                  Penalty_solid(pf, "eta_solid"),
                                  str2IB_wall_model_formula(pf.get<std::string>("wall_model_formula")),
                                  Penalty_wallmodel(pf, "eta_wallmodel"),
                                  static_cast<bool>(pf.get<scalar>("initialize_solid_nodes")),
                                  static_cast<bool>(pf.get<scalar>("initialize_wallmodel_nodes")),
                                  pf.get<scalar>("tol_wall_distance"));
            };

            auto mesh = pf.contains("initial_condition") ? create_ivbpsubcell_mesh(Case_launcher::read_mesh_restarter(pf)) : create_ivbpsubcell_mesh(q0);
            Simulator::converge(mesh, mteam, topts, sopts);
        }
        else if (subcell_with_wallmodel) {
            // element type
            using element_type = IBVPsubcellwithwallmodel_element<Element<Face_interface_T_IBVP_RANSSA,
                compressible_RANS::SA_state,
                compressible_RANS::SA_Pirozzoli_entropy_vector,
                DG_method::splitform,
                gradient_method::BR1,
                splitform_method::Pirozzoli,
                nondimensional,
                thermo_type>,
                Riemann_solver_type>;

            // mesh type
            using mesh_type = IBVP_mesh<SA_mesh<Hexamesh<element_type, Riemann_solver_type>>>;


            //// create monitors
            register_all_monitors<mesh_type>();
            monitor_team<mesh_type> mteam;
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::ib_steady_force, std::string("total_force_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::surface, std::string("surface_of_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::mass_flow, std::string("mass_flow_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::velocity_flow, std::string("velocity_flow_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::force, std::string("NONIB_total_force_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::pressure_force, std::string("NONIB_pressure_force_over_body"), std::string(body->name())));
            //mteam.push_back(Monitor_interface<mesh_type>::factory::make_child(monitored_property::viscous_force, std::string("NONIB_viscous_force_force_over_body"), std::string(body->name())));


            // create mesh and converge it
            const auto create_ivbpsubcell_mesh = [&](const auto &IC, auto... args)
            {
                return mesh_type(*body,
                                  pf.get<scalar>("wallmodel_layer_width"),
                                  donordist_limits,
                                  pf.get<scalar>("min_boundary_wall_distance"),
                                  static_cast<bool>(pf.get<scalar>("mark_subcell_completely_surrounded")),
                                  static_cast<bool>(pf.get<scalar>("mark_solid_elements_if_any_inside")),
                                  static_cast<bool>(pf.get<scalar>("mark_solid_elements_if_any_inside_or_wall")),
                                  sa_model,
                                  refs,
                                  *thermo,
                                  pf.get<std::string>("mesh_filename"),
                                  solveropt,
                                  bc_spec,
                                  spatial_spec.get(),
                                  dimensions_specification("xz"),
                                  IC,
                                  source,
                                  frame_kinematics,
                                  num_opts,
                                  jac_opts,
                                  std::isinf(freestream.Reynolds),
                                  pf.get<scalar>("mixfactor_grads"),
                                  pf.get<scalar>("mixfactor_qdots"),
                                  pf.get<scalar>("inner_penalty_sigma0"),
                                  pf.get<scalar>("inner_penalty_sigma0_wall"),
                                  pf.get<scalar>("wall_diffusion_flag"),
                                  Penalty_solid(pf, "eta_solid"),
                                  str2IB_wall_model_formula(pf.get<std::string>("wall_model_formula")),
                                  Penalty_wallmodel(pf, "eta_wallmodel"),
                                  static_cast<bool>(pf.get<scalar>("initialize_solid_nodes")),
                                  static_cast<bool>(pf.get<scalar>("initialize_wallmodel_nodes")),
                                  pf.get<scalar>("tol_wall_distance"));
            };

            auto mesh = pf.contains("initial_condition") ? create_ivbpsubcell_mesh(Case_launcher::read_mesh_restarter(pf)) : create_ivbpsubcell_mesh(q0);
            Simulator::converge(mesh, mteam, topts, sopts);
        }

    }
    else {
        std::runtime_error excp("naiveDG::testIBVP: unknown equations.");
        std::cerr << excp.what() << std::endl;
        throw excp;
    }

    return 0;

}


} // end namespace naiveDG

#endif