#ifndef _NAIVEDG_IB_MESH_H_
#define _NAIVEDG_IB_MESH_H_
#pragma once


#include "threed/meshes.h"
#include "immersed_boundaries/donor_points_cloud.h"


namespace naiveDG
{
    enum class blanked_jacobian_diagonal_strategy
    {
        //
        // Enumerates what we can do to fill the zero entries
        // that will appear the jacobian's diagonal when we
        // "disconnect" (i.e., blank out) elements from the
        // mesh (the ones occupied by an immersed solid).
        //

        ones,
        characteristic_value

    };


    template<class ParentMeshType,
             blanked_jacobian_diagonal_strategy BlankedJacobianDiagonalStrategy = blanked_jacobian_diagonal_strategy::ones>
    class IB_mesh : public ParentMeshType
    {
        //
        // IB mesh, adds the functionality of introducing an Immersed_solid
        // into a ParentMeshType.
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

        using donor_points_cloud_type = Donor_points_cloud<IB_mesh>;
        using ib_external_interface_type = IB_external_interface<donor_points_cloud_type, element_interface_type>;

        static constexpr auto RANS = is_RANS_mesh<ParentMeshType>::value;


        static constexpr auto nondimensional = ParentMeshType::nondimensional;

        static constexpr auto _blanked_jacobian_diagonal_strategy = BlankedJacobianDiagonalStrategy;

        template<typename External>
        using boundary_face_type = typename ParentMeshType::template boundary_face_type<External>;


        // the dummy density we assign to the disconnected elements, its only purpose is to
        // make the immersed solids distinguishable when seeing results in Paraview, Tecplot, etc.
        // Use values > 0 to avoid nans.
        static constexpr scalar SOLID_DENSITY = 100.;


        // non-RANS
        template<typename... Args,
                 bool R = RANS,
                 typename std::enable_if_t<!R>* = nullptr>
        IB_mesh(const Immersed_solid &solid,
                bool test_disconnections_using_the_common_grid,
                std::size_t num_breaks_per_dim_to_test_disconnections,
                IB_wall_model_formula wall_model_formula,
                const std::array<scalar, 2> &donor_distance_limits,
                Args&&... args) :
            base_type(std::forward<Args>(args)...),
            _solid{ solid },
            _test_disconnections_using_the_common_grid{ test_disconnections_using_the_common_grid },
            _num_breaks_per_dim_to_test_disconnections{ num_breaks_per_dim_to_test_disconnections },
            _wall_model_formula{ wall_model_formula },
            _donor_distance_limits{ donor_distance_limits },
            _donor_points_cloud(*this)
        {
            // store the original jacobian colorer (that doesn't have disconnected elements)
            if (is_implicit(this->_solver->id())) {
                _original_jac_colorer = std::move(this->_numjac.jac_colorer);
            }

            // to be called every time the solid changes
            identify_disconnected_elements(_disconnected_elements, _solid);
            _disconnected_elements.shrink_to_fit();
            update_me(_solid, _wall_model_formula, _donor_distance_limits);

        }



        // RANS (we need wall distances)
        template<typename... Args,
                 bool R = RANS,
                 typename std::enable_if_t<R>* = nullptr>
        IB_mesh(const Immersed_solid &solid,
                bool test_disconnections_using_the_common_grid,
                std::size_t num_breaks_per_dim_to_test_disconnections,
                IB_wall_model_formula wall_model_formula,
                const std::array<scalar, 2> &donor_distance_limits,
                scalar min_boundary_wall_distance,
                bool meshfile_already_ib,
                const typename ParentMeshType::SA_model_type &sa_model_,
                const References &refs_, const thermo_type &thermo_,
                Args&&... args) :
            base_type(true, sa_model_, refs_, thermo_),
            _solid{ solid },
            _test_disconnections_using_the_common_grid{ test_disconnections_using_the_common_grid },
            _num_breaks_per_dim_to_test_disconnections{ num_breaks_per_dim_to_test_disconnections },
            _wall_model_formula{ wall_model_formula },
            _donor_distance_limits{ donor_distance_limits },
            _min_boundary_wall_distance{ min_boundary_wall_distance },
            _meshfile_already_ib{ meshfile_already_ib },
            _donor_points_cloud(*this)
        {
            base_type::build(true, std::forward<Args>(args)...);
            base_type::establish_wall_distances(Wall_distance_field(solid));

            // store the original jacobian colorer (that doesn't have disconnected elements)
            if (is_implicit(this->_solver->id())) {
                _original_jac_colorer = std::move(this->_numjac.jac_colorer);
            }

            // to be called every time the solid changes
            identify_disconnected_elements(_disconnected_elements, _solid);

            if (_meshfile_already_ib && !_disconnected_elements.empty()) {
                throw std::runtime_error("MAL!!! HAY DISCONNECTED ELEMENTS EN UNA MALLA QUE YA ERA IB!");
            }

            _disconnected_elements.shrink_to_fit();
            update_me(_solid, _wall_model_formula, _donor_distance_limits, _min_boundary_wall_distance);

        }


        bool update(scalar t) override
        {
            // update my father
            //const auto ret = base_type::update(t);
            (void)t;

            // TODO: update me (call these if the solid has changed, for example)
            // update_wall_distances(_solid);
            // _disconnected_elements.clear();
            // identify_disconnected_elements(_disconnected_elements, _solid);
            // _disconnected_elements.shrink_to_fit();
            // update_me(_solid,  _wall_model_formula, _donor_distance, _min_boundary_wall_distance);

            return false;

        }


        std::string ib_summary(const std::string &immersed_solid_name) const
        {
            //
            // Returns a summary of the elements that lie at an immersed boundary, and their sides.
            //

            static const auto side2str = [](side s) -> std::string
            {
                switch (s) {
                case side::front: return "front";
                case side::back: return "back";
                case side::bottom: return "bottom";
                case side::right: return "right";
                case side::top: return "top";
                case side::left: return "left";
                }
            };

            const auto binfo = this->_domain_boundaries_info.find(immersed_solid_name);
            if (binfo != this->_domain_boundaries_info.cend()) {
                const auto &num_boundary_elements = binfo->second.size;
                const auto &list_of_elements = binfo->second.list_of_elements;
                const auto &sides_of_elements = binfo->second.sides_of_elements;

                std::stringstream ss;

#ifdef _MPI
                ss << "elements = ";
                for (auto count = 0u; count < this->num_elements(); ++count) {
                    ss << this->element_global_index(count) << ", ";
                }
                ss << '\n';
#endif

                ss << "# element_index, side";
                for (auto count = 0; count < num_boundary_elements; ++count) {
                    ss << '\n' << this->element_global_index(list_of_elements[count]) << ", " << side2str(sides_of_elements[count]);
                }

                return ss.str();

            }
            else {
                return std::string{};
            }

        }


        bool is_locally_disconnected(const element_interface_type *el) const
        {
            //
            // Tests if an element is disconnected, given a pointer to it (to have a valid pointer, the element must live in this partition).
            //

            return std::find(_disconnected_elements.cbegin(), _disconnected_elements.cend(), el) != _disconnected_elements.cend();
        }


    private:

        const Immersed_solid &_solid;
        const bool _test_disconnections_using_the_common_grid;
        const std::size_t _num_breaks_per_dim_to_test_disconnections; // only active if _test_disconnections_using_the_common_grid = false
        const IB_wall_model_formula _wall_model_formula;
        const std::array<scalar, 2> _donor_distance_limits;
        const scalar _min_boundary_wall_distance;
        const bool _meshfile_already_ib;
        donor_points_cloud_type _donor_points_cloud;
        std::vector<const element_interface_type *> _disconnected_elements;

        // only necessary when employing an implicit solver
        std::vector<linear_system_size_type> _disconnected_states_global_numbering;
        int _num_disconnected_states; // helper int size for omp loops
        Jacobian_colorer<linear_system_size_type> _original_jac_colorer;


        void identify_disconnected_elements(std::vector<const element_interface_type *> &disconnected_elements,
                                            const Immersed_solid &solid)
        {
            //
            // Generates the list of elements that have become immersed.
            // We consider that an element is immersed in the solid if
            // at least one of its points is inside the solid, or on its
            // surface. We'll have to disconnect these elements from the mesh.
            //

            // traverse all elements testing them: we can either test the points
            // of the elements' common grid, or a square grid of an optional number
            // of points 
            const auto traverse_elements_testing_if_inside_solid = [this, &solid, &disconnected_elements](const auto coordinates_of_element)
            {
                const auto nels = this->num_elements();
                for (auto el = 0u; el < nels; ++el) {
                    const auto &element = this->retrieve_element(el);

                    // only polyhedrals
                    //if (!this->_hexas[el].is_polyhedral()) {
                    //    std::runtime_error excp("naiveDG::IB_mesh::identify_disconnected_elements: only polyhedral elements are supported.");
                    //    std::cerr << excp.what() << std::endl;
                    //    throw excp;
                    //}

                    for (const auto &xyz : coordinates_of_element(element)) {
                        if (solid.is_inside(xyz)) {
                            disconnected_elements.emplace_back(&element);
                            break;
                        }
                    }

                }

            };

            if (_test_disconnections_using_the_common_grid) {
                // test the elements' common grid. The cheapest sort of test.
                traverse_elements_testing_if_inside_solid([](const auto &element) -> const std::vector<Vector3d>& { return element.coordinates(); });

            }
            else {
                // test a series of points at the elements by evaluating their mapping on a square
                // grid. Use this if you want a criteria that doesn't depend on the chosen polynomial
                // degree (e.g., when using p-multigrid, when restarting the mesh from a previous
                // solution that had a different polynomial degree...)
                static const auto breaks_along_surface_per_dim = linspace<scalar>(-1., 1., _num_breaks_per_dim_to_test_disconnections);
                traverse_elements_testing_if_inside_solid([](const auto &element)
                                                          {
                                                              return element.mapping()(breaks_along_surface_per_dim, breaks_along_surface_per_dim, breaks_along_surface_per_dim);
                                                          });
            }


        }

        void update_me(const Immersed_solid &solid, IB_wall_model_formula wall_model_formula, const std::array<scalar, 2> &donor_distance_limits, scalar min_boundary_wall_distance) noexcept(false)
        {

            if (!_meshfile_already_ib) {
#ifdef _MPI
                const auto &p = MPI_process::get();

                std::unordered_map<int, std::vector<std::size_t>> disconnections_across_border; // the key is the rank across the border, the value is a list of the positions as senders of
                                                                                            // the disconnected elements that lay at the border.
#endif

                // disconnect all of the immersed elements, change the faces, add bc's
                this->_domain_boundaries_info.erase(solid.name());

                for (auto el : _disconnected_elements) {
                auto &element = const_cast<element_interface_type &>(*el);
                auto &neighbours = element.neighbours();

                // find its non-immersed neighbours
                for (auto &&neigh : neighbours) {
                    auto *neigh_element_handle = const_cast<element_interface_type *>(neigh.element_handle);

                    if (neigh_element_handle != nullptr) {
                        // the neighbour lives in this partition
                        if (!is_locally_disconnected(neigh_element_handle)) {
                            // non_immersed neighbour, eliminate the face between them
                            erase_internal_face(neigh.face_handle, solid.name());

                            // create a IB_external and an exterior face at the adequate side of the neighbour
                            side side_of_neighbour{ side::front };
                            bool found = false;
                            for (auto s : side_enumeration) {
                                if (neigh_element_handle->neighbours()[s].element_handle == &element) {
                                    side_of_neighbour = s;
                                    found = true;
                                    break;
                                }
                            }
                            if (!found) {
                                std::runtime_error excp("naiveDG::IB_mesh::update_me: side_of_neighbour failure.");
                                std::cerr << excp.what() << std::endl;
                                throw excp;
                            }


                            // prueba: pongo adiabatic face si el elemento esta pegado a alguna boundary de la mesh
                            // (que no sea immersed boundary) lo hago pa resolver el bump, que tiene ib + pared mezcladas
                            bool neighbour_is_at_mesh_boundary = false;
                            const auto neigh_local_index = element_local_index(neigh_element_handle);
                            for (auto dbi : this->_domain_boundaries_info) {
                                if (dbi.first != solid.name()) {
                                    neighbour_is_at_mesh_boundary = std::find(dbi.second.list_of_elements.cbegin(),
                                                                              dbi.second.list_of_elements.cend(),
                                                                              neigh_local_index) != dbi.second.list_of_elements.cend();
                                    if (neighbour_is_at_mesh_boundary) {
                                        break;
                                    }
                                }
                            }


                            // add the IB external and boundary face
                            emplace_immersed_boundary(wall_model_formula, *neigh_element_handle, side_of_neighbour, neighbour_is_at_mesh_boundary);

                            // increment our boundary census
                            this->_domain_boundaries_info[solid.name()].list_of_elements.emplace_back(element_local_index(neigh_element_handle)); // the local index of the current element
                            this->_domain_boundaries_info[solid.name()].sides_of_elements.emplace_back(side_of_neighbour);                        // its side
                            this->_domain_boundaries_info[solid.name()].list_of_externals.emplace_back(this->externals.size() - 1);               // the local index of the new external we've just emplaced (see emplace_immersed_boundary())
                            this->_domain_boundaries_info[solid.name()].list_of_faces.emplace_back(this->faces.size() - 1);                       // the local index of the new face we've just emplaced (see emplace_immersed_boundary())

                        }

                    }
#ifdef _MPI
                    else if (const auto *face_handle = dynamic_cast<const MPI_face_type *>(neigh.face_handle)) {
                        // the neighbour lives in another partition, get the face, and get the element's position as a sender
                        const auto neighbour_pos_as_sender = face_handle->internal_neighbour_pos_as_sender(); // the neighbour's pos as sender is the same as the element's one, by definition

                        auto &border = const_cast<MPI_border_type &>(*face_handle->external_neighbour());
                        const auto neighbour_rank = border.rank_of_my_twin();

                        disconnections_across_border[neighbour_rank].push_back(neighbour_pos_as_sender);

                        // erase the face
                        border.erase_face(face_handle);

                    }
#endif
                }

                //
                // the immersed element is now disconnected, he remains in the mesh, but doing nothing... (eliminating it would be a bad idea, we'll may need to reconnect it in the future)
                // we'll set his states and source terms to zero to avoid numerical gibberish, and connect the null_face to its sides
                //

                const auto num_points_element = element.total_points();

                auto states_view = element.states();
                cuview<state_vector_type> sources_view = element.sources();

                for (auto i = 0u; i < num_points_element; ++i) {
                    states_view[i] = 0.;
                    states_view[i].rho() = SOLID_DENSITY;

                    sources_view[i] = 0.;

                }

                for (auto s : side_enumeration) {
                    this->null_face.connect_neighbour(&element, s);
                    element.connect_neighbouring_face(s, &this->null_face);
                }

            }


                // resize the null face so that it has a sufficient number of points
                this->null_face.resize();


#ifdef _MPI
                // send to the other ranks the disconnections_across_border info
                for (const auto &border : this->borders) {
                    const auto rank_across = border.rank_of_my_twin();
                    const auto disconnection = disconnections_across_border.find(rank_across);
                    if (disconnection != disconnections_across_border.cend()) {
                        MPI_Send(&disconnection->second, rank_across, p.comm());
                    }
                    else {
                        // zero-size message
                        MPI_Send_(nullptr, 0, get_mpi_type<std::size_t>::type, rank_across, MPI_DEFAULT_TAG, p.comm());
                    }

                }

                // receive from the other ranks their disconnections_across_border info and act on it
                for (auto &&border : this->borders) {
                    const auto rank_across = border.rank_of_my_twin();

                    int num_disconnected_neighbours;
                    MPI_Status status;
                    MPI_Probe_(rank_across, MPI_ANY_TAG, p.comm(), &status);
                    MPI_Get_count_(&status, get_mpi_type<std::size_t>::type, &num_disconnected_neighbours);

                    std::vector<std::size_t> disconnected_neighbours(num_disconnected_neighbours);
                    MPI_Recv(&disconnected_neighbours, border.rank_of_my_twin(), p.comm(), MPI_ANY_TAG);

                    // eliminate the faces that correspond to the disconnected neighbours accross the border,
                    // and place IB externals and boundary faces instead. We only need to do it if the neighbouring
                    // element in this partition was not disconnected.
                    for (auto disconnected_neighbour : disconnected_neighbours) {
                        const auto &element_info = border.sender_element_infos_at(disconnected_neighbour);
                        auto *element_handle = const_cast<element_interface_type *>(element_info.handle);
                        const auto element_side = element_info.side;

                        if (!is_locally_disconnected(element_handle)) {
                            const auto *face_to_erase = element_handle->neighbours()[element_side].face_handle;
                            border.erase_face(face_to_erase);


                            // prueba: pongo adiabatic face si el elemento esta pegado a alguna boundary de la mesh
                            // (que no sea immersed boundary) lo hago pa resolver el bump, que tiene ib + pared mezcladas
                            bool element_is_at_mesh_boundary = false;
                            const auto element_local_index_ = element_local_index(element_handle);
                            for (auto dbi : this->_domain_boundaries_info) {
                                if (dbi.first != solid.name()) {
                                    element_is_at_mesh_boundary = std::find(dbi.second.list_of_elements.cbegin(),
                                                                            dbi.second.list_of_elements.cend(),
                                                                            element_local_index_) != dbi.second.list_of_elements.cend();
                                    if (element_is_at_mesh_boundary) {
                                        break;
                                    }
                                }
                            }


                            // place a boundary face and an IB external
                            emplace_immersed_boundary(wall_model_formula, *element_handle, element_side, element_is_at_mesh_boundary);

                            // increment our boundary census
                            this->_domain_boundaries_info[solid.name()].list_of_elements.emplace_back(element_local_index(element_handle)); // the local index of the current element
                            this->_domain_boundaries_info[solid.name()].sides_of_elements.emplace_back(element_side);                       // its side
                            this->_domain_boundaries_info[solid.name()].list_of_externals.emplace_back(this->externals.size() - 1);         // the local index of the new external we've just emplaced (see emplace_immersed_boundary())
                            this->_domain_boundaries_info[solid.name()].list_of_faces.emplace_back(this->faces.size() - 1);                 // the local index of the new face we've just emplaced (see emplace_immersed_boundary())

                        }

                    }

                }
#endif

                //
                // TODO: reconnect all the elements that need it by creating new internal faces, and eliminating the immersed faces & BC's...
                // (needed when the solid changes/moves)
                //
            }


            // finalize the boundary census: ESTO ESTA AQUI PARA QUE EN TODAS LAS PARTICIONES DE LA MALLA SALGA ESTA MIERDA, AUNQUE SEA CON SIZE = 0
            this->_domain_boundaries_info[solid.name()].size = static_cast<int>(this->_domain_boundaries_info[solid.name()].list_of_elements.size());


            // build the donor points cloud corresponding to the solid
            build_donor_points_cloud(_donor_points_cloud, solid, donor_distance_limits, min_boundary_wall_distance);


            if (!_meshfile_already_ib) {
                // recolor the jacobian to discount the disconnected_elements
                if (is_implicit(this->_solver->id())) {
                    this->_numjac.jac_colorer = _original_jac_colorer; // set the jac_colorer to be equal to the original one (that didn't have disconnections)
                    recolor_jacobian(this->_numjac.jac_colorer, _disconnected_states_global_numbering, _num_disconnected_states, _disconnected_elements);
                }
            }
            else {
                if (is_implicit(this->_solver->id())) {
                    _num_disconnected_states = 0;
                    this->_numjac.jac_colorer = _original_jac_colorer;
                    if (!_disconnected_elements.empty()) {
                        throw std::runtime_error("MAL!!! HAY DISCONNECTED ELEMENTS EN UNA MALLA QUE YA ERA IB!");
                    }
                    _disconnected_states_global_numbering.clear();
                }
            }

        }

        void build_donor_points_cloud(donor_points_cloud_type &cloud, const Immersed_solid &solid, const std::array<scalar, 2> &donor_distance_limits, scalar min_boundary_wall_distance) const
        {
            //
            // Build the donor points cloud corresponding to an Immersed_solid, using a list of
            // the ib_externals affected by it.
            //

            const auto solid_domain_boundary = this->_domain_boundaries_info.find(solid.name());
            if (solid_domain_boundary == this->_domain_boundaries_info.cend()) {
                std::runtime_error excp("naiveDG::IB_Mesh::build_donor_points_cloud: cannot build the donor points cloud corresponding to solid " +
                                        solid.name() + ", since it is not a domain boundary.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

            std::vector<ib_external_interface_type *> ib_externals;
            for (auto external_index : solid_domain_boundary->second.list_of_externals) {
                auto *ib_external = dynamic_cast<ib_external_interface_type *>(this->externals[external_index].get());
                if (ib_external != nullptr) {
                    ib_externals.emplace_back(ib_external);
                }
                else {
                    std::cout << "ME SALTO ESTA CARA" << std::endl;
                }
            }

            cloud.build(ib_externals, solid, donor_distance_limits, min_boundary_wall_distance);
        }


        std::size_t element_local_index(const element_interface_type *element_handle) noexcept(false)
        {
            //
            // Returns an element's local index given a pointer to it
            //

            static const auto get_element_ptr = [](const element_interface_type &el) { return &el; };

            const auto nels = this->num_elements();
            for (auto e = 0u; e < nels; ++e) {
                if (call<element_holder_type>(get_element_ptr, this->retrieve_element(e)) == element_handle) {
                    return e;
                }
            }

            std::runtime_error excp("naiveDG::IB_mesh::element_local_index: cannot find the queried element.");
            std::cerr << excp.what() << std::endl;
            throw excp;

        }


        void erase_internal_face(const face_interface_type *face_handle, const std::string &solid_name) noexcept(false)
        {
            auto face_it = std::find_if(this->faces.cbegin(), this->faces.cend(),
                [face_handle](const auto &fp) { return dynamic_cast<const face_interface_type *>(fp.get()) == face_handle; });

            if (face_it != this->faces.cend()) {
                const std::size_t erased_face_global_index = std::distance(this->faces.cbegin(), face_it);

                this->faces.erase(face_it);

                // sanitize our boundary census
                for (auto &&binfo : this->_domain_boundaries_info) {
                    const bool immersed_boundary = binfo.first == solid_name;

                    for (auto &&face_index : binfo.second.list_of_faces) {
                        if (face_index > erased_face_global_index) {
                            --face_index;
                        }
                        else if (face_index == erased_face_global_index && !immersed_boundary) {
                            std::runtime_error excp("naiveDG::IB_mesh::erase_internal_face: should only erase internal faces.");
                            std::cerr << excp.what() << std::endl;
                            throw excp;
                        }

                    }

                }

            }
            else {
                std::runtime_error excp("naiveDG::IB_mesh::erase_internal_face: cannot erase face.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }


        template<typename... Args>
        void emplace_immersed_boundary(IB_wall_model_formula wall_model_formula, Args&&... args)
        {
#define _CASE_IB(_FORMULA) case IB_wall_model_formula::_FORMULA: emplace_immersed_boundary_impl<IB_wall_model_formula::_FORMULA>(std::forward<Args>(args)...); break;

            switch (wall_model_formula) {
            _CASE_IB(linear)
            _CASE_IB(logarithmic)
            _CASE_IB(Musker)
            _CASE_IB(SA)

            }

    // macro cleanup
#undef _CASE_IB

        }

        template<IB_wall_model_formula WallModelFormula>
        void emplace_immersed_boundary_impl(element_interface_type &neighbouring_element, side side_of_the_neighbouring_element, bool adiabatic_wall_instead_of_ib)
        {
            if (!adiabatic_wall_instead_of_ib) {
                using immersed_bc = IB_external<donor_points_cloud_type, element_interface_type, WallModelFormula, nondimensional, thermo_type>;

                this->externals.emplace_back(std::make_unique<immersed_bc>(this->_donor_points_cloud, this->_thermo));

                this->faces.emplace_back(std::make_unique<boundary_face_type<immersed_bc>>(neighbouring_element, side_of_the_neighbouring_element,
                                                                                           *this->externals.back(), this->_thermo, this->_penalty_sigma0));
            }
            else {
                std::cout << "PUTTING ADIABATIC WALL INSTEAD OF IB" << std::endl;

                // adiabatic Wall instead of IB (comment the previous lines and uncomment this)
                using adiabatic_wall_bc = typename base_type::adiabatic_wall_bc;

                this->externals.emplace_back(std::make_unique<adiabatic_wall_bc>(this->_thermo, this->_refs, Vector3d::zeros()));

                this->faces.emplace_back(std::make_unique<boundary_face_type<adiabatic_wall_bc>>(neighbouring_element, side_of_the_neighbouring_element,
                                                                                                 *this->externals.back(), this->_thermo, this->_penalty_sigma0));
            }
        }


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


        template<bool R = RANS,
            typename std::enable_if_t<R>* = nullptr>
        void update_wall_distances(const Immersed_solid &solid)
        {
            this->establish_wall_distances(Wall_distance_field(solid));
        }

        template<bool R = RANS,
            typename std::enable_if_t<!R>* = nullptr>
        void update_wall_distances(const Immersed_solid &) {}


        static void recolor_jacobian(Jacobian_colorer<linear_system_size_type> &jac_colorer,
                                     std::vector<linear_system_size_type> &disconnected_states_global_numbering,
                                     int &num_disconnected_states,
                                     const std::vector<const element_interface_type *> &disconnected_elements)
        {
            //
            // Recolors the jacobian discounting the disconnected elements, by editing the input
            // Jacobian_colorer. We will always maintain the its number of colors (easier). The
            // function also clears and refills the input disconnected_states_global_numbering
            // vector, and assigns a value to the num_disconnected_states counter.
            //

            // save a list of the disconnected states to eliminate them from the jacobian colorer
            const auto rank_state_offset = jac_colorer.rank_state_offset();
            num_disconnected_states = static_cast<int>(std::accumulate(disconnected_elements.cbegin(), disconnected_elements.cend(), std::size_t{ 0u },
                [](auto accum, const auto *el) { return accum + el->total_points(); }));

            disconnected_states_global_numbering.clear();
            disconnected_states_global_numbering.reserve(num_disconnected_states);
            for (auto el : disconnected_elements) {
                const auto local_state_offset = el->offset();
                for (auto s = 0u; s < el->total_points(); ++s) {
                    disconnected_states_global_numbering.emplace_back(static_cast<linear_system_size_type>(rank_state_offset + local_state_offset + s));
                }
            }
            disconnected_states_global_numbering.shrink_to_fit();


            // with the current implementation of "identify_disconnected_elements sorting would not be necessary,
            // but I leave it to stress the fact that the disconnected_states_global_numbering vector NEEDS to be sorted
            std::sort(disconnected_states_global_numbering.begin(), disconnected_states_global_numbering.end());


            // gather all the disconnected states in all partitions
#ifndef _MPI
            const auto &all_disconnected_states = disconnected_states_global_numbering;

#else
            const auto &p = MPI_process::get();

            std::vector<int> num_disconnected_states_per_process(p.group_size());
            MPI_Allgather(&num_disconnected_states, &num_disconnected_states_per_process, p.comm());

            std::vector<int> disconnected_states_displs(p.group_size());
            tr7::exclusive_scan(num_disconnected_states_per_process.cbegin(), num_disconnected_states_per_process.cend(), disconnected_states_displs.begin(), 0);

            const auto num_global_disconnected_states = std::accumulate(num_disconnected_states_per_process.cbegin(), num_disconnected_states_per_process.cend(), std::size_t{ 0 });
            std::vector<linear_system_size_type> all_disconnected_states(num_global_disconnected_states);

            MPI_Allgatherv(&disconnected_states_global_numbering, &all_disconnected_states,
                num_disconnected_states_per_process, disconnected_states_displs, p.comm());

#endif

            // discount the disconnected states in each statewise_color. Use const_cast to edit them, it would not make
            // sense for a Jacobian_colorer to return a non-const reference to its statewise_colors, what we do here is a hack.
            using statewise_color_type = typename Jacobian_colorer<linear_system_size_type>::statewise_color;
            using list_type = typename Jacobian_colorer<linear_system_size_type>::list_type;

            auto &statewise_colors = const_cast<std::vector<statewise_color_type> &>(jac_colorer.statewise_colors());
            for (auto &&color : statewise_colors) {
#ifdef _MPI
                list_type new_cols_of_jac_affecting_this_rank_global_numbering;
#endif
                list_type new_cols_of_jac_local_numbering;
                list_type new_rows_of_jac_global_numbering;
                list_type new_rows_of_jac_displs{ 0 };

#ifdef _MPI
                // discount the disconnected states from the columns in this partition
                for (auto colcount = 0; colcount < color.num_cols_of_jac; ++colcount) {
                    const auto col = color.cols_of_jac_local_numbering[colcount];
                    if (!std::binary_search(all_disconnected_states.cbegin(), all_disconnected_states.cend(), col + rank_state_offset)) {
                        new_cols_of_jac_local_numbering.emplace_back(col);
                    }
                }

                // discount the disconnected states from all the columns affecting this rank
                for (auto colcount = 0; colcount < color.num_cols_of_jac_affecting_this_rank; ++colcount)
#else
                for (auto colcount = 0; colcount < color.num_cols_of_jac; ++colcount)
#endif
                {
#ifdef _MPI
                    const auto col = color.cols_of_jac_affecting_this_rank_global_numbering[colcount];
#else
                    const auto col = color.cols_of_jac_local_numbering[colcount];
#endif

                    if (!std::binary_search(all_disconnected_states.cbegin(), all_disconnected_states.cend(), col)) {
#ifdef _MPI
                        new_cols_of_jac_affecting_this_rank_global_numbering.emplace_back(col);
#else
                        new_cols_of_jac_local_numbering.emplace_back(col);
#endif

                        // discount the disconnected states from the rows corresponding to the surviving column
                        const auto rows_offset = color.rows_of_jac_displs[colcount];
                        const auto num_rows = color.rows_of_jac_displs[colcount + 1] - rows_offset;
                        for (auto rowcount = 0; rowcount < num_rows; ++rowcount) {
                            const auto row = color.rows_of_jac_global_numbering[rows_offset + rowcount];
                            if (!std::binary_search(all_disconnected_states.cbegin(), all_disconnected_states.cend(), row)) {
                                new_rows_of_jac_global_numbering.emplace_back(row);
                            }
                        }
                        new_rows_of_jac_displs.emplace_back(static_cast<linear_system_size_type>(new_rows_of_jac_global_numbering.size()));

                    }

                }


#ifdef _MPI
                new_cols_of_jac_affecting_this_rank_global_numbering.shrink_to_fit();
#endif
                new_cols_of_jac_local_numbering.shrink_to_fit();
                new_rows_of_jac_global_numbering.shrink_to_fit();
                new_rows_of_jac_displs.shrink_to_fit();

                // redefine the statewise_color
                color = statewise_color_type(
#ifdef _MPI
                    std::move(new_cols_of_jac_affecting_this_rank_global_numbering),
#endif
                    std::move(new_cols_of_jac_local_numbering),
                    std::move(new_rows_of_jac_global_numbering),
                    std::move(new_rows_of_jac_displs));

            }


        }


    protected:

        void emplace_nonperiodic_boundary(const bc_description *bc_description,
                                          element_holder_type &current_element, side current_element_side) override
        {
            std::cout << "IBMESH-> emplace nonperiodic" << std::endl;
            if (dynamic_cast<const nearwall_immersed_bc_description *>(bc_description)) {
                if (!_meshfile_already_ib) {
                    throw std::runtime_error("MAL; MESHFILE NOT ALREADY IB!");
                }

                emplace_immersed_boundary(_wall_model_formula, current_element, current_element_side, false);
            }
            else {
                base_type::emplace_nonperiodic_boundary(bc_description, current_element, current_element_side);
            }

        }


        void put_jacobian(linear_system_type &linsys, scalar t, bool statedots_are_up_to_date = false) override
        {
            //
            // The base type calculates a jacobian with zeros in its diagonal.
            // We need to put some number in those positions for everything to work.
            //

            // basic jacobian, will not consider the disconnected elements
            base_type::put_jacobian(linsys, t, statedots_are_up_to_date);


            // helper to create a diagonal block
            static const auto diagonal_rowmaj_matrix = [](linear_system_scalar_type diag_val)
                                                       {
                                                           constexpr auto N = state_type::size;
                                                           constexpr auto NxN = N * N;
                                                           constexpr auto Np1 = N + 1;

                                                           std::array<linear_system_scalar_type, NxN> m{};
                                                           for (auto j = 0u; j < N; ++j) {
                                                               const auto jj = Np1 * j;
                                                               m[jj] = diag_val;
                                                           }
                                                           return m;
                                                       };


            // fill the disconnected diagonal attending to the chosen strategy
            if_constexpr (_blanked_jacobian_diagonal_strategy == blanked_jacobian_diagonal_strategy::ones) {
                // put ones in the zero diagonal entries (it seems that PETSc lets us use OpenMP here...)
                static const auto identity_block{ diagonal_rowmaj_matrix(1.) };
#pragma omp parallel for schedule(static)
                for (auto si = 0; si < _num_disconnected_states; ++si) {
                    linsys.set_matrix_values_blocked(&identity_block[0],
                                                     1, &_disconnected_states_global_numbering[si],
                                                     1, &_disconnected_states_global_numbering[si]);

                }


            }
            else if (_blanked_jacobian_diagonal_strategy == blanked_jacobian_diagonal_strategy::characteristic_value) {
                // fill the diagonal with the mean of the absolute values of its non-zero entries, to try to preserve
                // the jacobian's condition number.

                // pre-set zeros so that the assembly does not eliminate the diagonal  (it looks like PETSc lets us use OpenMP here...)
                static const auto zero_block{ diagonal_rowmaj_matrix(0.) };
#pragma omp parallel for schedule(static)
                for (auto si = 0; si < _num_disconnected_states; ++si) {
                    linsys.set_matrix_values_blocked(&zero_block[0],
                                                     1, &_disconnected_states_global_numbering[si],
                                                     1, &_disconnected_states_global_numbering[si]);

                }

                // perform a preliminary assembly to get the diagonal non-zeros and calculate the mean of their absolute values
                // (sadly, for this to work in PETSc we need to do a MAT_FINAL_ASSEMBLY)
                linsys.assemble_matrix();
                linsys.copy_matrix_diagonal_to_solution_vector();
                const auto characteristic_value = linsys.solution_norm(PETSc::NormType::NORM_1) / linsys.size();

                // change the zeros diagonal to the characteristic value  (it seems that PETSc lets us use OpenMP here...)
                const auto characteristic_block{ diagonal_rowmaj_matrix(characteristic_value) };
#pragma omp parallel for schedule(static)
                for (auto si = 0; si < _num_disconnected_states; ++si) {
                    linsys.set_matrix_values_blocked(&characteristic_block[0],
                                                     1, &_disconnected_states_global_numbering[si],
                                                     1, &_disconnected_states_global_numbering[si]);

                }

            }


        }


        void p_adapt(const spatial_specification *spatial_spec,
                     scalar t,
                     const Mesh_colorer *mesh_colorer = nullptr,
                     bool possible_return = false) override
        {
            throw std::runtime_error("EXTO SE HA JODIDO CON LO DE meshfile_already_ib!!");


            //
            // p-adapt the IB_mesh... we cannot simply call base_type::p_adapt because
            // we need to do things before the parent mesh is completely p_adapted
            //

            // base type updates its desired spatial_groups
            const auto new_num_states = base_type::p_adapt_spatial_groups(spatial_spec, possible_return);

            // base type resizes and re-samples states and source global chunks, and makes the elements aware of them
            base_type::p_adapt_general_chunks(new_num_states);

            // resize and re-sample wall distances, and makes the elements aware of them. We only need to do it for RANS meshes.
            p_adapt_wall_distances(new_num_states);

            // base type resizes the afected components and the jacobian storage (if necessary)
            base_type::p_adapt_components_and_jacobian_storage(new_num_states, mesh_colorer);

            // recolor the jacobian, this needs to be done before the "reinitialize" of the base type
            if (is_implicit(this->_solver->id())) {
                _original_jac_colorer = this->_numjac.jac_colorer; // store the original jac_colorer, without disconnections
                recolor_jacobian(this->_numjac.jac_colorer, _disconnected_states_global_numbering, _num_disconnected_states, _disconnected_elements); // refresh the jac colorer discounting the disconnected elements
            }

            // re-build the donor points cloud
            build_donor_points_cloud(_donor_points_cloud, _solid, _donor_distance_limits, _min_boundary_wall_distance);

            // base type reinitializes affected components to refresh connections between them
            base_type::p_adapt_reinitialize(t);

        }

        template<bool R = RANS,
                 typename std::enable_if_t<R>* = nullptr>
        void p_adapt_wall_distances(std::size_t new_num_states)
        {
            // resize & resample wall distances for the RANS mesh...
            // calls the one in the base_type
            base_type::p_adapt_wall_distances(new_num_states);
        }

        template<bool R = RANS,
                 typename std::enable_if_t<!R>* = nullptr>
        void p_adapt_wall_distances(std::size_t) {}


    public:

        const state_vector_type& operator()(scalar t) override
        {
            //
            // TEMP: I've copied here the main routine of Basic_mesh, for now. We have to see how to
            //       split Basic_mesh's operator() into mini-functions so that other meshes can do
            //       things like IB_mesh does (in this case, we evaluate the donor_points_cloud during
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


    //
    // String utilitiy
    //

#define _STR2ENUM(_ENUM, _S) if (str == #_S) return _ENUM::_S;

    inline blanked_jacobian_diagonal_strategy str2blanked_jacobian_diagonal_strategy(const std::string &str) noexcept(false)
    {
        _STR2ENUM(blanked_jacobian_diagonal_strategy, ones)
        _STR2ENUM(blanked_jacobian_diagonal_strategy, characteristic_value)

        std::runtime_error excp("naiveDG::str2blanked_jacobian_diagonal_strategy: undefined blanked_jacobian_diagonal_strategy.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    // macro cleanup
#undef _STR2ENUM


}


#endif
