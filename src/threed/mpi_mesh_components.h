#ifndef _NAIVEDG_MPI_MESH_COMPONENTS_H_
#define _NAIVEDG_MPI_MESH_COMPONENTS_H_
#pragma once


#include "threed/faces.h"


//
// Defines extra Mesh_component children to run a partitioned mesh:
//
//    * MPI_border: behaves like a giant external boundary of a mesh partition. Exchanges information with a "twin" MPI_border that lives in another
//                process. Each MPI_border should ideally affect many faces of our mesh partition, since it represents a big buffer of sent & received
//                info. An important concept to remember is that an MPI_border represents ALL the connections that may exist between 2 different ranks,
//                it should not be thought of as a "continuous" spatial boundary. Another thing to take into account is that the MPI_border has mortar
//                capabilities, this means that it interpolates all of information to the adequate polynomial degree before sending it to its twin.
//
//    * MPI_face: a face that exists at an MPI_border, connected to its send & receive buffers. It will be a small variation over the Boundary_face
//              from "faces.h" (since it may have to project values onto its neighbouring element).
//
//
//  * IMPORTANT NOTE: an MPI_border owns a container with its associated MPI_faces, and it's the one in charge of running them.
//


// If we #define this macro, recv operations will be non-blocking (Irecv + Wait);
// else, they'll be blocking (just Recv)
#define _NONBLOCKING_RECV


namespace naiveDG
{

    template<class MPIBorderType,
             class RiemannSolver>
    class MPI_face final : public Basic_external_face<Face_interface_conforming_impl<typename MPIBorderType::element_interface_type,
                                                                                     RiemannSolver, std::remove_const_t>,
                                                      const MPIBorderType *>
    {
        //
        // Face connected to an MPI_border. The "leading" neighbour (the one we get geometric info from) is the internal neighbour (the one that lives in this partition). It
        // can lay at either the "minus" or the "plus" plane of the face (the twin face at the other partition will have to be connected to an element at the opposite plane,
        // this is VITAL for numerical stability, since Riemman solvers are not 100% antisymmetric due to rounding errors and such).
        //

    public:

        using base_type = Basic_external_face<Face_interface_conforming_impl<typename MPIBorderType::element_interface_type, RiemannSolver, std::remove_const_t>, const MPIBorderType *>;
        using typename base_type::element_interface_type;
        using typename base_type::external_interface_type;

        using face_interface_implementation_type = typename base_type::face_interface_implementation_type;
        using neighcomms = typename face_interface_implementation_type::neighcomms;
        using thermo_type = typename face_interface_implementation_type::thermo_type;
        using typename face_interface_implementation_type::contraflux_star_type;
        using typename face_interface_implementation_type::contrastate_star_type;

        using surface_projection_mode = typename projection_group::surface_projection_mode;


        MPI_face(external_interface_type& my_master,
                 element_interface_type& internal_neighbour, side internal_neighbour_side,
                 bool internal_neighbour_is_the_minus_neighbour,
                 bool internal_neighbour_is_transposed, bool internal_neighbour_is_reversed_along_x, bool internal_neighbour_is_reversed_along_y,
                 const thermo_type &thermo, scalar penalty_sigma0) :

            base_type(internal_neighbour, internal_neighbour_side,
                      internal_neighbour_is_the_minus_neighbour,
                      internal_neighbour_is_transposed, internal_neighbour_is_reversed_along_x, internal_neighbour_is_reversed_along_y,
                      get_my_preliminary_Nx_from_the_internal_neighbour(internal_neighbour, internal_neighbour_side, internal_neighbour_is_transposed),
                      get_my_preliminary_Ny_from_the_internal_neighbour(internal_neighbour, internal_neighbour_side, internal_neighbour_is_transposed),
                      std::tie(std::get<0>(quadras_me), std::get<1>(quadras_me)),
                      thermo, penalty_sigma0),

            _internal_neighbour_pos_as_sender{ my_master.connect_sender_element(&internal_neighbour, internal_neighbour_side,
                                                                                internal_neighbour_is_transposed,
                                                                                internal_neighbour_is_reversed_along_x,
                                                                                internal_neighbour_is_reversed_along_y) },
            _internal_neighbour_is_my_minus_neighbour{ internal_neighbour_is_the_minus_neighbour },

            quadras_me{ get_my_preliminary_quadras_from_the_internal_neighbour(internal_neighbour,
                                                                               internal_neighbour_side, internal_neighbour_is_transposed) }
        {

            // connect neighbours
            const auto internal_neighbour_plane = _internal_neighbour_is_my_minus_neighbour ? plane::minus : plane::plus;

            this->connect_neighbour(internal_neighbour_plane, &internal_neighbour, internal_neighbour_side);

            internal_neighbour.connect_neighbouring_face(internal_neighbour_side, this, internal_neighbour_plane,
                internal_neighbour_is_transposed, internal_neighbour_is_reversed_along_x, internal_neighbour_is_reversed_along_y);


            this->connect_neighbour(!internal_neighbour_plane, &my_master);


            //
            // There is a final tweak we need to make... _normals, tangents and scales have been, at this point, calculated for the minus neighbour's degree.
            // If this degree is different from the one than the MPI_border adapts into, our numerical_flux and numerical_state formulas (see class
            // Face_interface_conforming_impl) are not going to work (since this face's true degree is the latter one). On the other hand, if our neighbouring
            // element asks us for his side normals/tangents/scales, we have to give him the ones corresponding to his own degree. Solution is simple: calculate
            // new normals/tangents/scales for the degree defined by the MPI_border (in the "initialize" function, after the MPI_border has been initialized), and
            // at the same time override the interrogation funtions (defined by
            // the Face_Interface base class) that our neighbour may call to return him the normals/tangents/scales of his degree.
            //
            _normal_tan1_tan2_for_the_internal_neighbour = std::move(this->_normal_tan1_tan2); // these ones will be the ones our internal neighbour is authorized to see
            _scales_for_the_internal_neighbour = std::move(this->_scales);

            const auto &sender = this->_external_neighbour->sender_element_infos_at(_internal_neighbour_pos_as_sender);
            const auto total_points_internal_neighbour_face = sender.num_points_along_x_face * sender.num_points_along_y_face;

            _contrafluxes_star_for_the_internal_neighbour.resize(total_points_internal_neighbour_face);
            _contrastates_star_for_the_internal_neighbour.resize(total_points_internal_neighbour_face);

        }


        constexpr const std::size_t& internal_neighbour_pos_as_sender() const
        {
            // NOTE: only used by IB_mesh
            return _internal_neighbour_pos_as_sender;
        }

        constexpr const MPIBorderType * external_neighbour() const
        {
            // NOTE: only used by IB_mesh
            return this->_external_neighbour;
        }


    private:

        // info about the internal neighbour
        std::vector<contraflux_star_type> _contrafluxes_star_for_the_internal_neighbour;
        std::vector<contrastate_star_type> _contrastates_star_for_the_internal_neighbour;
        std::vector<Vector3d::basis> _normal_tan1_tan2_for_the_internal_neighbour;
        std::vector<scalar> _scales_for_the_internal_neighbour;

        // the index corresponding to the internal neighbour in the MPI_border's storage
        std::size_t _internal_neighbour_pos_as_sender;

        // is the internal neighbour at my "minus" plane?
        bool _internal_neighbour_is_my_minus_neighbour;

        // diffusion treatment
        // I need to store a pair of quadrature_groups for my surface, since
        // the internal neighbour's ones may not have the correct mortar degree
        std::tuple<quadrature_group, quadrature_group> quadras_me;


        // interface functions
        const std::vector<contraflux_star_type>& contrafluxes_star(const element_interface_type *caller = nullptr) const override { (void)caller; return _contrafluxes_star_for_the_internal_neighbour; }

        const std::vector<contrastate_star_type>& contrastates_star(const element_interface_type *caller = nullptr) const override { (void)caller; return _contrastates_star_for_the_internal_neighbour; }

        const std::vector<Vector3d::basis>& normal_tan1_tan2(const element_interface_type *caller = nullptr) const override final { (void)caller; return _normal_tan1_tan2_for_the_internal_neighbour; }

        const std::vector<scalar>& scales(const element_interface_type *caller = nullptr) const override final { (void)caller; return _scales_for_the_internal_neighbour; }


        void resize() override
        {
            //
            // Instead of calling my father's resize, I'll better do the job myself, since here what we
            // have to do is resize only the internal-neighbour-related info
            //

            const auto &my_master = *this->_external_neighbour;
            const auto &sender = my_master.sender_element_infos_at(_internal_neighbour_pos_as_sender);

            const auto total_points_internal_neighbour_face = sender.num_points_along_x_face * sender.num_points_along_y_face;
            _contrafluxes_star_for_the_internal_neighbour.resize(total_points_internal_neighbour_face);
            _contrastates_star_for_the_internal_neighbour.resize(total_points_internal_neighbour_face);

            // refresh side characterization
            std::tie(_normal_tan1_tan2_for_the_internal_neighbour, _scales_for_the_internal_neighbour, this->_area) =
                sender.handle->conforming_side_evaluation(this->side_of_the_internal_neighbour,
                                                          sender.is_transposed,
                                                          sender.is_reversed_along_x,
                                                          sender.is_reversed_along_y);

            if (!_internal_neighbour_is_my_minus_neighbour) {
                // normals are always defined from "minus" plane to "plus" plane, so if the leading neighbour is the
                // one at the "plus" plane, we'll have to invert the normals calculated from its face (and also tan2,
                // since face orientations are always defined by tan2 = cross(normal, tan1))
                for (auto &&n_t1_t2 : _normal_tan1_tan2_for_the_internal_neighbour) {
                    auto &n = std::get<0>(n_t1_t2);
                    auto &t2 = std::get<2>(n_t1_t2);
                    n *= -1.;
                    t2 *= -1.;
                }

            }

        }

        void initialize(scalar t) override
        {
            (void)t;

            //
            // At this point, both the MPI_border's and my poly-degree-related info are 100% clear, since communication
            // has already taken place
            //

            const auto &my_master = *this->_external_neighbour;


            // now prepare our containers for our numerical_flux and numerial_state formulas
            const auto &mortar_Nx = my_master.mortar_num_points_along_x_at(_internal_neighbour_pos_as_sender);
            const auto &mortar_Ny = my_master.mortar_num_points_along_y_at(_internal_neighbour_pos_as_sender);
            const auto mortar_total_points = mortar_Nx * mortar_Ny;

            this->_num_points_along_x = &mortar_Nx;
            this->_num_points_along_y = &mortar_Ny;
            this->_contrafluxes_star_minus.resize(mortar_total_points);
            this->_contrastates_star_minus.resize(mortar_total_points);


            // adapt the neighbour's normals/tangents/scales to my mortar degree
            const auto &sender = my_master.sender_element_infos_at(_internal_neighbour_pos_as_sender);
            const auto &projmode = my_master.surface_projection_modes_at(_internal_neighbour_pos_as_sender);
            if (projmode != surface_projection_mode::none) {
                std::tie(this->_normal_tan1_tan2, this->_scales) =
                    my_master.projector().project_surface_mapping(_normal_tan1_tan2_for_the_internal_neighbour, _scales_for_the_internal_neighbour,
                                                                  sender.num_points_along_x_face, sender.node_mode_along_x_face,
                                                                  sender.num_points_along_y_face, sender.node_mode_along_y_face,
                                                                  mortar_Nx, static_cast<node_mode>(my_master.mortar_node_modes_along_x_at(_internal_neighbour_pos_as_sender)),
                                                                  mortar_Ny, static_cast<node_mode>(my_master.mortar_node_modes_along_y_at(_internal_neighbour_pos_as_sender)));
            }
            else {
                this->_normal_tan1_tan2 = _normal_tan1_tan2_for_the_internal_neighbour;
                this->_scales = _scales_for_the_internal_neighbour;

            }


            // establish my true comms since at this point both the MPI_border's and my poly-degree-related info are 100% clear
            this->comms = std::make_unique<const neighcomms>(create_my_comms(my_master,
                                                                             mortar_Nx, mortar_Ny, _internal_neighbour_pos_as_sender,
                                                                             _internal_neighbour_is_my_minus_neighbour));


            // diffusion treatment
            const auto face_max_polydeg_plus2 = std::max(mortar_Nx, mortar_Ny) + 1;

            // before
            //const auto &minus_neighbour = *this->_internal_neighbour;
            //const auto inv_normal_distance = _area / minus_neighbour.volume();

            // new form
            const auto inv_normal_distance = *std::max_element(this->_scales.cbegin(), this->_scales.cend()) * my_master.maxabs_inv_jacobians_along_border_at(_internal_neighbour_pos_as_sender);

            this->_penalty_factor = this->_penalty_sigma0 * inv_normal_distance * face_max_polydeg_plus2;


            // we also have to update our quadras if the mortar degree is different from the internal neighbour's one
            std::get<0>(quadras_me).resize(*this->_num_points_along_x);
            std::get<1>(quadras_me).resize(*this->_num_points_along_y);

        }

        void state(scalar t) override
        {
            (void)t;

            // calculate numerical_state, solution gets saved in this->_contrastate_star_minus
            this->numerical_state();

            // project it back onto the internal_neighbour
            take2internal(_contrastates_star_for_the_internal_neighbour, this->_contrastates_star_minus);

        }

        void outputs(scalar t) override
        {
            (void)t;

            // average & artificial viscosities: take the internal values (if not, we would
            // need another MPI communication step here, I consider it excessive...)
            const auto mu_average = this->_internal_neighbour->average_viscosity();
            const auto mu_artificial = this->_internal_neighbour->artificial_viscosity();

            // calculate numerical flux, solution gets saved in this->_contraflux_star_minus
            this->numerical_fluxes(mu_average, mu_artificial);

            // project it back onto the internal_neighbour
            take2internal(_contrafluxes_star_for_the_internal_neighbour, this->_contrafluxes_star_minus);

        }


        template<typename SourceType, typename DestType>
        void take2internal(DestType &internal_neighbour_property, const SourceType& mortar_property) const
        {
            // project the calculated mortar solution onto the internal neighbour
            const auto &my_master = *this->_external_neighbour;
            const auto &sender = my_master.sender_element_infos_at(_internal_neighbour_pos_as_sender);
            const auto &projmode = my_master.surface_projection_modes_at(_internal_neighbour_pos_as_sender);

            my_master.projector().project_surface_property(projmode,
                                                           mortar_property, internal_neighbour_property,
                                                           *this->_num_points_along_x, static_cast<node_mode>(my_master.mortar_node_modes_along_x_at(_internal_neighbour_pos_as_sender)),
                                                           *this->_num_points_along_y, static_cast<node_mode>(my_master.mortar_node_modes_along_y_at(_internal_neighbour_pos_as_sender)),
                                                           sender.num_points_along_x_face, sender.node_mode_along_x_face,
                                                           sender.num_points_along_y_face, sender.node_mode_along_y_face);
        }


        static neighcomms create_my_comms(const external_interface_type& my_master,
                                          std::size_t num_points_along_x, std::size_t num_points_along_y,
                                          std::size_t internal_neighbour_pos_as_sender,
                                          bool internal_neighbour_is_the_minus_neighbour)
        {
            //
            // comms creation once that the neighbouring MPI_border is completely formed. In reality, we only need to
            // take info from the MPI_border's sendbuffers and recvbuffers. Additionally, since it is the MPI border
            // the one in charge of interpolating the input info (element's states and diffusion fluxes), all of it
            // appears to the MPI_face as perfectly oriented and conforming.
            //

            // zones of the MPI_border sendbuffers & recvbuffers that correspond to me
            const auto &offset = my_master.buffer_offsets_at(internal_neighbour_pos_as_sender);
            const auto my_zone = range(offset, offset + num_points_along_x * num_points_along_y - 1);
            const auto my_sendbuffer_states = make_const_view(my_master.sendbufs().states, my_zone);
            const auto my_recvbuffer_states = make_const_view(my_master.recvbufs().states, my_zone);
            const auto my_sendbuffer_diffusion_fluxes = make_const_view(my_master.sendbufs().diffusion_fluxes, my_zone);
            const auto my_recvbuffer_diffusion_fluxes = make_const_view(my_master.recvbufs().diffusion_fluxes, my_zone);

            // surface_views of these zones
            const auto range_x = range(0, num_points_along_x - 1);
            const auto range_y = range(0, num_points_along_y - 1);

            if (internal_neighbour_is_the_minus_neighbour) {
                // sendbuffer is at the "minus" plane, recvbuffer is at the "plus" plane
                return neighcomms{ decltype(neighcomms::states) { make_const_surface_view(my_sendbuffer_states, num_points_along_x, range_x, range_y),
                                                                  make_const_surface_view(my_recvbuffer_states, num_points_along_x, range_x, range_y) },
                                   decltype(neighcomms::diffusion_fluxes) { make_const_surface_view(my_sendbuffer_diffusion_fluxes, num_points_along_x, range_x, range_y),
                                                                            make_const_surface_view(my_recvbuffer_diffusion_fluxes, num_points_along_x, range_x, range_y) } };
            }
            else {
                // sendbuffer is at the "plus" plane, recvbuffer is at the "minus" plane
                return neighcomms{ decltype(neighcomms::states) { make_const_surface_view(my_recvbuffer_states, num_points_along_x, range_x, range_y),
                                                                  make_const_surface_view(my_sendbuffer_states, num_points_along_x, range_x, range_y) },
                                   decltype(neighcomms::diffusion_fluxes) { make_const_surface_view(my_recvbuffer_diffusion_fluxes, num_points_along_x, range_x, range_y),
                                                                            make_const_surface_view(my_sendbuffer_diffusion_fluxes, num_points_along_x, range_x, range_y) } };

            }

        }


        // ctor helpers
        static const std::size_t& get_my_preliminary_Nx_from_the_internal_neighbour(const element_interface_type &internal_neighbour, side internal_neighbour_side, bool internal_neighbour_is_transposed)
        {
            return base_type::get_Nx_face_from_the_leading_neighbour(internal_neighbour, internal_neighbour_side, internal_neighbour_is_transposed);
        }

        static const std::size_t& get_my_preliminary_Ny_from_the_internal_neighbour(const element_interface_type &internal_neighbour, side internal_neighbour_side, bool internal_neighbour_is_transposed)
        {
            return base_type::get_Ny_face_from_the_leading_neighbour(internal_neighbour, internal_neighbour_side, internal_neighbour_is_transposed);
        }

        static decltype(quadras_me) get_my_preliminary_quadras_from_the_internal_neighbour(const element_interface_type &internal_neighbour, side internal_neighbour_side, bool internal_neighbour_is_transposed)
        {
            // get references to the internal neighbour's quadras
            const auto referenced_quadras = base_type::get_quadras_from_the_leading_neighbour(internal_neighbour, internal_neighbour_side, internal_neighbour_is_transposed);

            // copy them to generate my quadras, we will edit them if mortar degree != internal_neighbour degree
            return std::make_tuple(std::get<0>(referenced_quadras), std::get<1>(referenced_quadras));
        }


    };


    template<class ElementInterface>
    class MPI_border final
    {
    public:

        using element_interface_type = ElementInterface;
        using state_type = typename ElementInterface::state_type;
        using flux_type = typename ElementInterface::flux_type;
        using sideinfo = typename ElementInterface::sideinfo;
        using surface_projection_mode = typename projection_group::surface_projection_mode;


        // our MPI simulation message-passing tags. Make sure they're unique in the code during simulation!!!
        static constexpr int tag_num_points_x = 100;
        static constexpr int tag_node_modes_x = 101;
        static constexpr int tag_num_points_y = 102;
        static constexpr int tag_node_modes_y = 103;
        static constexpr int tag_inv_jacobians = 104;
        static constexpr int tag_state = 105;
        static constexpr int tag_outputs = 106;
        

        // sender_element_info: a struct to gather info about the mesh elements neighbouring the MPI_border
        struct sender_element_info
        {
            sender_element_info(const element_interface_type &element, side side_of_the_element_,
                                bool element_is_transposed,
                                bool element_is_reversed_along_x,
                                bool element_is_reversed_along_y) :
                handle{ &element },
                side{ side_of_the_element_ },
                is_transposed{ element_is_transposed },
                is_reversed_along_x{ element_is_reversed_along_x },
                is_reversed_along_y{ element_is_reversed_along_y },
                num_points_along_x_face{ get_my_Nx(element, side,
                                                   is_transposed) },
                node_mode_along_x_face{ get_my_node_mode_along_x_face(element, side,
                                                                      is_transposed) },
                num_points_along_y_face{ get_my_Ny(element, side,
                                                   is_transposed) },
                node_mode_along_y_face{ get_my_node_mode_along_y_face(element, side,
                                                                      is_transposed) }
            {
                resize();
            }

            void resize()
            {
                states.reset(create_my_view([](const sideinfo &info) -> const std::vector<state_type>& { return info.states; },
                                            num_points_along_x_face, num_points_along_y_face,
                                            *handle, side,
                                            is_transposed,
                                            is_reversed_along_x,
                                            is_reversed_along_y));

                diffusion_fluxes.reset(create_my_view([](const sideinfo &info) -> const std::vector<flux_type>& { return info.diffusion_fluxes; },
                                                      num_points_along_x_face, num_points_along_y_face,
                                                      *handle, side,
                                                      is_transposed,
                                                      is_reversed_along_x,
                                                      is_reversed_along_y));
            }


            // data members
            const element_interface_type *const handle;
            const naiveDG::side side;
            const bool is_transposed;
            const bool is_reversed_along_x;
            const bool is_reversed_along_y;
            const std::size_t &num_points_along_x_face;
            const node_mode &node_mode_along_x_face;
            const std::size_t &num_points_along_y_face;
            const node_mode &node_mode_along_y_face;

            surface_cuview<const std::vector<state_type>> states;
            surface_cuview<const std::vector<flux_type>> diffusion_fluxes;


            // ctor helpers
            static decltype(num_points_along_x_face) get_my_Nx(const ElementInterface &element, naiveDG::side side_of_the_element,
                                                                bool element_is_transposed)
            {
                const auto &np = element.num_points(side_of_the_element);
                const auto &Nx = element_is_transposed ? std::get<1>(np) : std::get<0>(np);
                return Nx;
            }

            static decltype(node_mode_along_x_face) get_my_node_mode_along_x_face(const ElementInterface &element, naiveDG::side side_of_the_element,
                                                                                   bool element_is_transposed)
            {
                const auto &quadras = element.interp(side_of_the_element);
                const auto &node_mode_x = element_is_transposed ? std::get<1>(quadras).mode() : std::get<0>(quadras).mode();
                return node_mode_x;
            }

            static decltype(num_points_along_y_face) get_my_Ny(const ElementInterface &element, naiveDG::side side_of_the_element,
                                                                bool element_is_transposed)
            {
                const auto &np = element.num_points(side_of_the_element);
                const auto &Ny = element_is_transposed ? std::get<0>(np) : std::get<1>(np);
                return Ny;
            }

            static decltype(node_mode_along_y_face) get_my_node_mode_along_y_face(const ElementInterface &element, naiveDG::side side_of_the_element,
                                                                                  bool element_is_transposed)
            {
                const auto &quadras = element.interp(side_of_the_element);
                const auto &node_mode_y = element_is_transposed ? std::get<0>(quadras).mode() : std::get<1>(quadras).mode();
                return node_mode_y;
            }

            template<typename PropertyExtractor>
            static auto create_my_view(PropertyExtractor extract,
                                       std::size_t num_points_along_x_face, std::size_t num_points_along_y_face,
                                       const ElementInterface &element, naiveDG::side side_of_the_element,
                                       bool element_is_transposed,
                                       bool element_is_reversed_along_x,
                                       bool element_is_reversed_along_y)
            {
                const range range_x_face = element_is_reversed_along_x ? range(num_points_along_x_face - 1, 0, -1) : range(0, num_points_along_x_face - 1);
                const range range_y_face = element_is_reversed_along_y ? range(num_points_along_y_face - 1, 0, -1) : range(0, num_points_along_y_face - 1);

                const std::size_t nrows = std::get<0>(element.num_points(side_of_the_element));

                return make_const_surface_view(extract(element.sides(side_of_the_element)), nrows, range_x_face, range_y_face, element_is_transposed);
            }

        };


        // buffers: all the info we need to keep sending & receiving across the MPI_border
        struct buffers
        {
            std::vector<state_type> states;
            std::vector<flux_type> diffusion_fluxes;
        };


        MPI_border(int rank_of_my_twin_, projection_group &projector_) : _rank_of_my_twin{ rank_of_my_twin_ },
            _projector{ projector_ } {}


        // manage the container of faces
        void reserve_faces(std::size_t expected_num_faces)
        {
            faces.reserve(expected_num_faces);
        }

        template<typename MPIFaceType, typename... Args>
        void emplace_face(Args&&... args)
        {
            static_assert(tr7::is_specialization<MPIFaceType, MPI_face>::value, "naiveDG::MPI_border::emplace_face: only specializations of the MPI_face class are addmitted.");
            faces.emplace_back(std::make_unique<MPIFaceType>(*this, std::forward<Args>(args)...));
        }


        void erase_face(const typename element_interface_type::face_interface_type *face_handle)
        {
            // NOTE: only used by IB_mesh
            auto face_it = std::find_if(this->faces.cbegin(), this->faces.cend(),
                [face_handle](const auto &fp) -> bool { return dynamic_cast<const typename element_interface_type::face_interface_type *>(fp.get()) == face_handle; });

            if (face_it != this->faces.cend()) {
                this->faces.erase(face_it);
            }
            else {
                std::runtime_error excp("naiveDG::MPI_border::erase_face: cannot erase face.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }

        }


        std::size_t num_faces() const
        {
            return faces.size();
        }


#ifdef _DEBUG
        void face_id(std::size_t pos, Mesh_component::id_type id)
        {
            faces[pos]->id(id);
        }

        Mesh_component::id_type face_id(std::size_t pos) const
        {
            return faces[pos]->id();
        }
#endif


        // manage sender elements
        std::size_t connect_sender_element(const element_interface_type *element, side side_of_the_element,
                                           bool element_is_transposed,
                                           bool element_is_reversed_along_x,
                                           bool element_is_reversed_along_y)
        {
            // we return the index corresponding to the connected sender_element_info
            _sender_element_infos.emplace_back(*element, side_of_the_element,
                                                element_is_transposed, element_is_reversed_along_x, element_is_reversed_along_y);

            return _sender_element_infos.size() - 1;
        }


        // query properties
        constexpr const int& rank_of_my_twin() const { return _rank_of_my_twin; }
        constexpr projection_group& projector() const { return _projector; }

        constexpr const sender_element_info& sender_element_infos_at(std::size_t pos) const { return _sender_element_infos[pos]; }
        constexpr const surface_projection_mode& surface_projection_modes_at(std::size_t pos) const { return mortar_projmodes[pos]; }

        constexpr const std::size_t& mortar_num_points_along_x_at(std::size_t pos) const { return mortar_num_points_along_x[pos]; }
        constexpr const unsigned short& mortar_node_modes_along_x_at(std::size_t pos) const { return mortar_node_modes_along_x[pos]; }

        constexpr const std::size_t& mortar_num_points_along_y_at(std::size_t pos) const { return mortar_num_points_along_y[pos]; }
        constexpr const unsigned short& mortar_node_modes_along_y_at(std::size_t pos) const { return mortar_node_modes_along_y[pos]; }

        constexpr const scalar& maxabs_inv_jacobians_along_border_at(std::size_t pos) const { return maxabs_inv_jacobians_along_border[pos]; }

        constexpr const std::size_t& buffer_offsets_at(std::size_t pos) const { return buffer_offsets[pos]; }
        constexpr const buffers& sendbufs() const { return _sendbufs; }
        constexpr const buffers& recvbufs() const { return _recvbufs; }


        void resize()
        {
#pragma omp parallel for schedule(runtime)
            for (auto ecount = 0; ecount < _num_sender_elements; ++ecount) {
                _sender_element_infos[ecount].resize();
            }

#pragma omp parallel for schedule(runtime)
            for (auto count = 0; count < _num_faces; ++count) {
                faces[count]->resize();
            }

        }


        //
        // Simulation functions are like those of a Mesh_component, but divided into 2 steps: _ping (comes first) and _wait (comes second)
        //
        //  * _ping: send message and request to receive one (the latter happens if _NONBLOCKING_RECV is #defined).
        //  * _wait: wait for an input message (only if _NONBLOCKING_RECV is #defined; else, just receive it) and act on it when available.
        //

        void initialize_ping(scalar t)
        {
            (void)t;

            //
            // Sends the polynomial orders to my twin
            //

            // the total number of elements connected to this MPI_border
            _num_sender_elements = static_cast<int>(_sender_element_infos.size());

            // projection-related things
            mortar_projmodes.resize(_num_sender_elements);

            mortar_num_points_along_x.resize(_num_sender_elements);
            mortar_node_modes_along_x.resize(_num_sender_elements);

            mortar_num_points_along_y.resize(_num_sender_elements);
            mortar_node_modes_along_y.resize(_num_sender_elements);


            // fill the polynomial degree sendbuffers
            std::vector<std::size_t> num_points_along_x_face_per_element(_num_sender_elements);
            std::transform(_sender_element_infos.cbegin(), _sender_element_infos.cend(), num_points_along_x_face_per_element.begin(),
                [](const sender_element_info &e) { return e.num_points_along_x_face; });

            std::vector<unsigned short> node_modes_along_x_face_per_element(_num_sender_elements);
            std::transform(_sender_element_infos.cbegin(), _sender_element_infos.cend(), node_modes_along_x_face_per_element.begin(),
                [](const sender_element_info &e) { return static_cast<unsigned short>(e.node_mode_along_x_face); });

            std::vector<std::size_t> num_points_along_y_face_per_element(_num_sender_elements);
            std::transform(_sender_element_infos.cbegin(), _sender_element_infos.cend(), num_points_along_y_face_per_element.begin(),
                [](const sender_element_info &e) { return e.num_points_along_y_face; });

            std::vector<unsigned short> node_modes_along_y_face_per_element(_num_sender_elements);
            std::transform(_sender_element_infos.cbegin(), _sender_element_infos.cend(), node_modes_along_y_face_per_element.begin(),
                [](const sender_element_info &e) { return static_cast<unsigned short>(e.node_mode_along_y_face); });


            // fill the maxabs_inv_jacobians buffer with the maxabs(inv_jacobians) of each sender element
            maxabs_inv_jacobians_along_border.resize(_num_sender_elements);
            std::transform(_sender_element_infos.cbegin(), _sender_element_infos.cend(), maxabs_inv_jacobians_along_border.begin(),
                [](const sender_element_info &e) { return *std::max_element(e.handle->inv_jacobians().cbegin(), e.handle->inv_jacobians().cend(), [](scalar a, scalar b) { return std::abs(a) < std::abs(b); }); });


            // send everything to my twin (it has to be blocking, or nonblocking + Wait, since we are sending temporary std::vectors)
            MPI_Send(&num_points_along_x_face_per_element, _rank_of_my_twin, MPI_process::get().comm(), tag_num_points_x);

            MPI_Send(&node_modes_along_x_face_per_element, _rank_of_my_twin, MPI_process::get().comm(), tag_node_modes_x);

            MPI_Send(&num_points_along_y_face_per_element, _rank_of_my_twin, MPI_process::get().comm(), tag_num_points_y);

            MPI_Send(&node_modes_along_y_face_per_element, _rank_of_my_twin, MPI_process::get().comm(), tag_node_modes_y);

            MPI_Send(&maxabs_inv_jacobians_along_border, _rank_of_my_twin, MPI_process::get().comm(), tag_inv_jacobians);


#ifdef _MPI_STUBS
            if (twin_border) {
                twin_border->mortar_num_points_along_x = num_points_along_x_face_per_element;
                twin_border->mortar_node_modes_along_x = node_modes_along_x_face_per_element;
                twin_border->mortar_num_points_along_y = num_points_along_y_face_per_element;
                twin_border->mortar_node_modes_along_y = node_modes_along_y_face_per_element;
                twin_border->_maxabs_inv_jacobians_along_border = _maxabs_inv_jacobians_along_border;
            }
            else {
                mortar_num_points_along_x = num_points_along_x_face_per_element;
                mortar_node_modes_along_x = node_modes_along_x_face_per_element;
                mortar_num_points_along_y = num_points_along_y_face_per_element;
                mortar_node_modes_along_y = node_modes_along_y_face_per_element;
            }
#endif

        }

        void initialize_wait(scalar t)
        {
            (void)t;

            //
            // Receives polynomial orders from my twin, and resizes the rest of buffers with this info.
            // We'll perform blocking receives, since we want to do things after receiving the info
            //

            // check (blocking) for the recv buffers, probing if we've received the correct sizes. This is like a
            // MPI_Wait, but using tags instead of requests
            MPI_Status status;
            int received_size_x_num_points;
            int received_size_x_node_modes;
            int received_size_y_num_points;
            int received_size_y_node_modes;
            int received_size_inv_jacobians;

            MPI_Probe_(_rank_of_my_twin, tag_num_points_x, MPI_process::get().comm(), &status);
            MPI_Get_count_(&status, get_mpi_type<typename decltype(mortar_num_points_along_x)::value_type>::type, &received_size_x_num_points);

            MPI_Probe_(_rank_of_my_twin, tag_node_modes_x, MPI_process::get().comm(), &status);
            MPI_Get_count_(&status, get_mpi_type<typename decltype(mortar_node_modes_along_x)::value_type>::type, &received_size_x_node_modes);

            MPI_Probe_(_rank_of_my_twin, tag_num_points_y, MPI_process::get().comm(), &status);
            MPI_Get_count_(&status, get_mpi_type<typename decltype(mortar_num_points_along_y)::value_type>::type, &received_size_y_num_points);

            MPI_Probe_(_rank_of_my_twin, tag_node_modes_y, MPI_process::get().comm(), &status);
            MPI_Get_count_(&status, get_mpi_type<typename decltype(mortar_node_modes_along_y)::value_type>::type, &received_size_y_node_modes);

            MPI_Probe_(_rank_of_my_twin, tag_inv_jacobians, MPI_process::get().comm(), &status);
            MPI_Get_count_(&status, get_mpi_type<typename decltype(maxabs_inv_jacobians_along_border)::value_type>::type, &received_size_inv_jacobians);


#ifdef _MPI_STUBS
            if (twin_border) {
                received_size_x_num_points = twin_border->_num_sender_elements;
                received_size_x_node_modes = twin_border->_num_sender_elements;
                received_size_y_num_points = twin_border->_num_sender_elements;
                received_size_y_node_modes = twin_border->_num_sender_elements;
                received_size_inv_jacobians = twin_border->_num_sender_elements;
            }
            else {
                received_size_x_num_points = _num_sender_elements;
                received_size_x_node_modes = _num_sender_elements;
                received_size_y_num_points = _num_sender_elements;
                received_size_y_node_modes = _num_sender_elements;
                received_size_inv_jacobians = _num_sender_elements;
            }
#endif

            int received_size_x;
            int received_size_y;
            if (received_size_x_num_points != received_size_x_node_modes || received_size_y_num_points != received_size_y_node_modes) {
                std::runtime_error excp("naiveDG::MPI_border::initialize_recv: incoming initialization messages are inconsistent (node_modes and num_points along the border).");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }
            else {
                received_size_x = received_size_x_num_points;
                received_size_y = received_size_y_num_points;

            }

            if (received_size_x != _num_sender_elements || received_size_y != _num_sender_elements || received_size_inv_jacobians != _num_sender_elements) {
                std::runtime_error excp("naiveDG::MPI_border::initialize_recv: the number of elements at each side of the MPI_border is not the same. Remember that "
                                        " all MPI_borders must be h-conforming.");
                std::cerr << excp.what() << std::endl;
                throw excp;
            }


            // call for a receive of the info. Store it in the non-temporary space dedicated to
            // the mortar_num_points, we will edit it afterwards.
            MPI_Recv(&mortar_num_points_along_x, _rank_of_my_twin, MPI_process::get().comm(), tag_num_points_x);
            MPI_Recv(&mortar_node_modes_along_x, _rank_of_my_twin, MPI_process::get().comm(), tag_node_modes_x);

            MPI_Recv(&mortar_num_points_along_y, _rank_of_my_twin, MPI_process::get().comm(), tag_num_points_y);
            MPI_Recv(&mortar_node_modes_along_y, _rank_of_my_twin, MPI_process::get().comm(), tag_node_modes_y);


            // now that we have all the info (it is stored in mortar_num_points_along_x/y), calculate the sizes of our simulation buffers:
            buffer_offsets.reserve(_num_sender_elements);
            buffer_size = 0u;
            for (auto count = 0; count < _num_sender_elements; ++count) {

                // calculate what has to be the true degree of the face (mortar criteria)
                const auto &Nx_element_face = _sender_element_infos[count].num_points_along_x_face;
                const auto &node_mode_x_element_face = _sender_element_infos[count].node_mode_along_x_face;

                const auto &Ny_element_face = _sender_element_infos[count].num_points_along_y_face;
                const auto &node_mode_y_element_face = _sender_element_infos[count].node_mode_along_y_face;

                const auto &Nx_across_face = mortar_num_points_along_x[count]; // we stored the info of the twin MPI_border here temporarily, see initialize_ping()
                const auto &node_mode_x_across_face = mortar_node_modes_along_x[count];

                const auto &Ny_across_face = mortar_num_points_along_y[count];
                const auto &node_mode_y_across_face = mortar_node_modes_along_y[count];

                if (Nx_element_face > Nx_across_face) {
                    mortar_num_points_along_x[count] = Nx_element_face;
                    mortar_node_modes_along_x[count] = static_cast<unsigned short>(node_mode_x_element_face);
                }
                else {
                    mortar_num_points_along_x[count] = Nx_across_face;
                    mortar_node_modes_along_x[count] = node_mode_x_across_face;
                }

                if (Ny_element_face > Ny_across_face) {
                    mortar_num_points_along_y[count] = Ny_element_face;
                    mortar_node_modes_along_y[count] = static_cast<unsigned short>(node_mode_y_element_face);
                }
                else {
                    mortar_num_points_along_y[count] = Ny_across_face;
                    mortar_node_modes_along_y[count] = node_mode_y_across_face;
                }

                const auto &Nx_mortar = mortar_num_points_along_x[count];
                const auto node_mode_x_mortar = static_cast<node_mode>(mortar_node_modes_along_x[count]);

                const auto &Ny_mortar = mortar_num_points_along_y[count];
                const auto node_mode_y_mortar = static_cast<node_mode>(mortar_node_modes_along_y[count]);


                // establish how we have to project the sender_element_info onto the sendbuffer
                mortar_projmodes[count] = projection_group::establish_surface_projection_mode(Nx_element_face, node_mode_x_element_face,
                                                                                              Ny_element_face, node_mode_y_element_face,
                                                                                              Nx_mortar, node_mode_x_mortar,
                                                                                              Ny_mortar, node_mode_y_mortar);

                // check if the necessary projection matrices exist!
                const auto needs_x = (mortar_projmodes[count] == surface_projection_mode::x_and_y) || (mortar_projmodes[count] == surface_projection_mode::x_only);
                const auto needs_y = (mortar_projmodes[count] == surface_projection_mode::x_and_y) || (mortar_projmodes[count] == surface_projection_mode::y_only);

                const auto x_ok = _projector.contains(Nx_element_face, node_mode_x_element_face, Nx_mortar, node_mode_x_mortar) &&
                                  _projector.contains(Nx_mortar, node_mode_x_mortar, Nx_element_face, node_mode_x_element_face);

                const auto y_ok = _projector.contains(Ny_element_face, node_mode_y_element_face, Ny_mortar, node_mode_y_mortar) &&
                                  _projector.contains(Ny_mortar, node_mode_y_mortar, Ny_element_face, node_mode_y_element_face);

                const auto quadras_neighbour = _sender_element_infos[count].handle->interp(_sender_element_infos[count].side);

                if (needs_x && !x_ok) {
                    const auto &quadra_neighbour_x = (_sender_element_infos[count].is_transposed) ? std::get<1>(quadras_neighbour) : std::get<0>(quadras_neighbour);
                    const auto quadra_mortar_x = quadrature_group(node_mode_x_mortar, Nx_mortar);

                    _projector.insert(quadra_mortar_x, quadra_neighbour_x);
                    _projector.insert(quadra_neighbour_x, quadra_mortar_x);
                }
                if (needs_y && !y_ok) {
                    const auto &quadra_neighbour_y = (_sender_element_infos[count].is_transposed) ? std::get<0>(quadras_neighbour) : std::get<1>(quadras_neighbour);
                    const auto quadra_mortar_y = quadrature_group(node_mode_y_mortar, Ny_mortar);

                    _projector.insert(quadra_mortar_y, quadra_neighbour_y);
                    _projector.insert(quadra_neighbour_y, quadra_mortar_y);
                }


                // the total buffer size gets incremented by the true degree
                buffer_offsets[count] = buffer_size;
                buffer_size += Nx_mortar * Ny_mortar;

            }


            // resize the send & receive buffers. They have the same sizes since an
            // MPI_border projects before sending.
            _sendbufs.states.resize(buffer_size);
            _sendbufs.diffusion_fluxes.resize(buffer_size);
            _recvbufs.states.resize(buffer_size);
            _recvbufs.diffusion_fluxes.resize(buffer_size);


            // calculate the maxabs_inv_jacobians
            std::vector<scalar> maxabs_inv_jacobians_other_side(_num_sender_elements);
            MPI_Recv(&maxabs_inv_jacobians_other_side, _rank_of_my_twin, MPI_process::get().comm(), tag_inv_jacobians);

            std::transform(maxabs_inv_jacobians_other_side.cbegin(), maxabs_inv_jacobians_other_side.cend(), maxabs_inv_jacobians_along_border.cbegin(), maxabs_inv_jacobians_along_border.begin(),
                [](scalar max_inv_jac_element_other_side, scalar max_inv_jac_element_this_side)
                {
                    return std::max(max_inv_jac_element_other_side, max_inv_jac_element_this_side);
                });


            // initialize the faces I own
            _num_faces = static_cast<int>(num_faces());

#pragma omp parallel for schedule(runtime)
            for (auto count = 0; count < _num_faces; ++count) {
                faces[count]->initialize(t);
            }


            // deallocate the _maxabs_inv_jacobians_along_border container, we don't need it after the faces have been initialized (they are their only users)
            maxabs_inv_jacobians_along_border.clear();
            maxabs_inv_jacobians_along_border.shrink_to_fit();


        }


        void state_ping(scalar t)
        {
            (void)t;

            // project the states of the sender elements onto the sendbuf
            take2sendbuffer(_sendbufs.states, [](const sender_element_info &e) -> const surface_cuview<const std::vector<state_type>>& { return e.states; });


            // call for a non-blocking send of the states at my MPIborder. A separate completion call (MPI_Wait)
            // just after it is not necessary: it would ensure that we can overwrite the sendbuffer, but
            // our code is written so that we do not need to write to this buffer until after the next barrier,
            // when all info has already been effectively received by our twin.
            MPI_Request sendstates_req;
            MPI_Isend_(&_sendbufs.states[0][0], static_cast<int>(buffer_size * state_type::size),
                get_mpi_type<scalar>::type, _rank_of_my_twin, &sendstates_req, tag_state, MPI_process::get().comm());
            MPI_Request_free(&sendstates_req);


#ifdef _NONBLOCKING_RECV
            // call for a non-blocking receive of the states from my twin MPIborder.
            // Re-generate the "receive request" to wait on it afterwards.
            MPI_Irecv_(&_recvbufs.states[0][0], static_cast<int>(buffer_size * state_type::size),
                get_mpi_type<scalar>::type, &state_recv_req, _rank_of_my_twin, tag_state, MPI_process::get().comm());
#endif


#ifdef _MPI_STUBS
            if (twin_border) {
                twin_border->_recvbufs.states = _sendbufs.states;
            }
            else {
                _recvbufs.states = _sendbufs.states;
            }
#endif

        }

        void state_wait(scalar t)
        {
            (void)t;

#ifdef _NONBLOCKING_RECV
            // wait on the state_recv_req
            MPI_Wait_(&state_recv_req);
#else
            // call for a blocking receive of the states from my twin border.
            MPI_Recv_(&_recvbufs.states[0][0], static_cast<int>(buffer_size * state_type::size),
                get_mpi_type<scalar>::type, _rank_of_my_twin, tag_state, MPI_process::get().comm());
#endif

            // state for the faces I own
#pragma omp parallel for schedule(runtime)
            for (auto count = 0; count < _num_faces; ++count) {
                faces[count]->state(t);
            }

        }


        void outputs_ping(scalar t)
        {
            (void)t;

            // project the diffusion fluxes of the sender elements onto the sendbuf
            take2sendbuffer(_sendbufs.diffusion_fluxes, [](const sender_element_info &e) -> const surface_cuview<const std::vector<flux_type>>& { return e.diffusion_fluxes; });


            // call for a non-blocking send of the outputs (diffusion fluxes) at my MPIborder. A separate
            // completion call (MPI_Wait) just after it is not necessary: it would ensure that we can overwrite
            // the sendbuffer, but our code is written so that we do not need to write to this buffer until after
            // the next barrier, when all info has already been effectively received by our twin.
            MPI_Request senddiffluxes_req;
            MPI_Isend_(&_sendbufs.diffusion_fluxes[0][0], static_cast<int>(buffer_size * flux_type::size),
                get_mpi_type<scalar>::type, _rank_of_my_twin, &senddiffluxes_req, tag_outputs, MPI_process::get().comm());
            MPI_Request_free(&senddiffluxes_req);


#ifdef _NONBLOCKING_RECV
            // call for a non-blocking receive of the diffusion fluxes from my twin MPIborder.
            // Re-generate the "receive request" to wait on it afterwards.
            MPI_Irecv_(&_recvbufs.diffusion_fluxes[0][0], static_cast<int>(buffer_size * flux_type::size),
                get_mpi_type<scalar>::type, &outputs_recv_req, _rank_of_my_twin, tag_outputs, MPI_process::get().comm());
#endif


#ifdef _MPI_STUBS
            if (twin_border) {
                twin_border->_recvbufs.diffusion_fluxes = _sendbufs.diffusion_fluxes;
            }
            else {
                _recvbufs.diffusion_fluxes = _sendbufs.diffusion_fluxes;
            }
#endif

        }

        void outputs_wait(scalar t)
        {
            (void)t;

#ifdef _NONBLOCKING_RECV
            // wait on the outputs_recv_req
            MPI_Wait_(&outputs_recv_req);
#else
            // call for a blocking receive of the diffusion fluxes from my twin.
            MPI_Recv_(&_recvbufs.diffusion_fluxes[0][0], static_cast<int>(buffer_size * flux_type::size),
                      get_mpi_type<scalar>::type, _rank_of_my_twin, tag_outputs, MPI_process::get().comm());
#endif

            // outputs for the faces I own
#pragma omp parallel for schedule(runtime)
            for (auto count = 0; count < _num_faces; ++count) {
                faces[count]->outputs(t);
            }

        }


#ifdef _MPI_STUBS
        void connect_twin_border(MPI_border &twin_border_)
        {
            twin_border = &twin_border_;
        }
#endif


    private:

        // the container with the faces I own, it is like the one in Basic_mesh
        std::vector<std::unique_ptr<Mesh_component>> faces;
        int _num_faces;

        const int _rank_of_my_twin;
        projection_group &_projector; // necessary projection matrices that have not been precalculated will be inserted

        std::vector<sender_element_info> _sender_element_infos;
        int _num_sender_elements; // omp loops need signed indices!

        std::size_t buffer_size;
        std::vector<std::size_t> buffer_offsets;
        buffers _sendbufs, _recvbufs;


#ifdef _NONBLOCKING_RECV
        // receiver requests, after calling for a non-blocking receive somebody will
        // have to wait on them. Only necessary if we're doing non-blocking receives.
        MPI_Request state_recv_req;
        MPI_Request outputs_recv_req;
#endif


        // info for projections
        std::vector<surface_projection_mode> mortar_projmodes;
        std::vector<std::size_t> mortar_num_points_along_x;
        std::vector<unsigned short> mortar_node_modes_along_x;
        std::vector<std::size_t> mortar_num_points_along_y;
        std::vector<unsigned short> mortar_node_modes_along_y;


        // diffusion treatment: for each pair of neighbouring elements across the border,
        // get the max(maxabs(element_at_this_border_inv_jacobians), maxabs(element_at_twin_border_inv_jacobians))
        std::vector<scalar> maxabs_inv_jacobians_along_border;


#ifdef _MPI_STUBS
        // a ptr to my twin border (which should have been created if we are in a _MPI_STUBS scenario, i.e.,
        // mimicking MPI but in a single process)
        MPI_border *twin_border{ nullptr };
#endif


        template<typename Sb, typename PropertyExtractor>
        void take2sendbuffer(Sb &sendbuf, PropertyExtractor extract) const
        {
            //
            // Projects a property from the _sender_element_infos (obtained applying "extract" to each
            // member of _sender_element_infos) onto the sendbuffer, mortar-style
            //

            // fill sendbuffer with projections: we can use omp here since the Basic_mesh loops
            // that visit each MPI_border do not have it. Remember that omp loops need signed
            // indices.
#pragma omp parallel for schedule(runtime)
            for (auto ecount = 0; ecount < _num_sender_elements; ++ecount) {
                const auto &element_property = extract(_sender_element_infos[ecount]);
                const auto &senderinfo = _sender_element_infos[ecount];

                // project neighbouring element solution onto the mortar (== the sendbuf)
                {
                    const auto &buffer_offset = buffer_offsets[ecount];
                    auto *bufptr = &(sendbuf[buffer_offset]);
                    _projector.project_surface_property(mortar_projmodes[ecount],
                                                        element_property, bufptr,
                                                        senderinfo.num_points_along_x_face, senderinfo.node_mode_along_x_face,
                                                        senderinfo.num_points_along_y_face, senderinfo.node_mode_along_y_face,
                                                        mortar_num_points_along_x[ecount], static_cast<node_mode>(mortar_node_modes_along_x[ecount]),
                                                        mortar_num_points_along_y[ecount], static_cast<node_mode>(mortar_node_modes_along_y[ecount]));
                }

            }

        }


    };


}


#endif
