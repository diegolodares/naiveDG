#ifndef _NAIVEDG_DONOR_POINTS_CLOUD_H_
#define _NAIVEDG_DONOR_POINTS_CLOUD_H_
#pragma once


#include "reorder.h"
#include "immersed_boundaries/immersed_solids.h"
#include "immersed_boundaries/ib_external.h"


//
// Defines the Donor_points_cloud class, which generates and
// evaluates properties (states, etc) at the collection of donor
// points that exist around an immersed solid.
//


namespace naiveDG
{
    template<class Mesh>
    class Donor_points_cloud
    {
        //
        // Evaluates properties at the cloud of donor points.
        //

    public:

        using mesh_type = Mesh;
        using state_type = typename mesh_type::state_type;
        using gradient_type = typename mesh_type::gradient_type;
        using element_interface_type = typename mesh_type::element_interface_type;
        using thermo_type = typename mesh_type::thermo_type;
        using ib_external_interface_type = typename mesh_type::ib_external_interface_type;


        // our MPI simulation message-passing tags. Make sure they're unique in the code during simulation!!!
        static constexpr int tag_state = 200;
        static constexpr int tag_outputs = 201;


        struct Donor_point_outputs
        {
            //
            // Defines the outputs that we'll evaluate
            // at a donor point (apart from the state,
            // which will always be evaluated).
            //

            static constexpr std::size_t size = Matrix3x3::size;
            //static constexpr std::size_t size = Matrix3x3::size + gradient_type::size;

            Donor_point_outputs() = default;

            Donor_point_outputs(Matrix3x3 stress_tensor) :
                _stress_tensor{ stress_tensor }
            {}
            //Donor_point_outputs(Matrix3x3 stress_tensor, gradient_type gradient) :
            //_stress_tensor{ stress_tensor }, _gradient{ gradient }
            //{}

            constexpr const auto &stress_tensor() const { return _stress_tensor; }
            //constexpr const auto &gradient() const { return _gradient; }


            Donor_point_outputs& operator=(scalar val)
            {
                _stress_tensor = val;
                //_gradient = val;
                return *this;
            }

            Donor_point_outputs& operator+=(const Donor_point_outputs &rhs)
            {
                _stress_tensor += rhs._stress_tensor;
                //_gradient += rhs._gradient;
                return *this;
            }

            friend Donor_point_outputs operator*(scalar val, const Donor_point_outputs &rhs)
            {
                return Donor_point_outputs{ val * rhs._stress_tensor };
                //return Donor_point_outputs{ val * rhs._stress_tensor, val * rhs._gradient };
            }


        private:

            Matrix3x3 _stress_tensor{ 0. };
            //gradient_type _gradient{ 0. };

        };

        struct Donor_point_generator
        {
            //
            // Gathers the info we need to generate a single
            // donor point, using the formula
            // donor_point = wall_point + d * wall_normal,
            // where "d" is a variable parameter limited by the
            // boundary_wall_distance = norm(boundary_point - wall_point)
            //

            static constexpr std::size_t size = 2 * Vector3d::size + 1;

            Donor_point_generator() = default;

            Donor_point_generator(const Vector3d &wall_point, const Vector3d &wall_normal, scalar boundary_wall_distance) :
                _wall_point{ wall_point }, _wall_normal{ wall_normal }, _boundary_wall_distance{ boundary_wall_distance }
            {}

            constexpr const Vector3d& wall_point() const { return _wall_point; }
            constexpr const Vector3d& wall_normal() const { return _wall_normal; }
            constexpr const scalar& boundary_wall_distance() const { return _boundary_wall_distance; }

        private:

            Vector3d _wall_point;
            Vector3d _wall_normal;
            scalar _boundary_wall_distance;

        };


        Donor_points_cloud(const mesh_type &mesh) : _mesh{ &mesh } {}


        void build(const std::vector<ib_external_interface_type *> &ib_externals,
                   const Immersed_solid &solid,
                   std::array<scalar, 2> donor_distance_limits,
                   scalar min_boundary_wall_distance)
        {
            //
            // Main construction routine, generates the cloud of donor points
            // around an Immersed_solid. The input ib_externals must already
            // be connected to their corresponding elements!
            //

            // store the donor point generators of the ib_externals in this partition,
            // and also store the index that each ib_external would use to access its
            // part if there was only one MPI process.
            std::vector<Donor_point_generator> local_generators;
            std::vector<std::size_t> cloud_keys(ib_externals.size());

            auto cloud_key = cloud_keys.begin();
            for (auto ib_external : ib_externals) {
                const auto boundary_points = ib_external->side_coordinates();

                // get the donor point generation info from the solid
                for (const auto &bp : boundary_points) {
#ifdef _MSC_VER
                    Vector3d wall_point, wall_normal;
                    std::tie(wall_point, wall_normal) 
#else
                    const auto [wall_point, wall_normal]
#endif
                        = solid.project_onto_surface(bp);

                    auto boundary_wall_distance = (bp - wall_point).safe_norm();
                    boundary_wall_distance = std::max(boundary_wall_distance, min_boundary_wall_distance); // un clampeo porque yo k se!!

                    local_generators.emplace_back(wall_point, wall_normal, boundary_wall_distance);

                }
                *cloud_key++ = ib_external->total_points();

            }

            local_generators.shrink_to_fit();

            tr7::exclusive_scan(cloud_keys.cbegin(), cloud_keys.cend(), cloud_keys.begin(), std::size_t{ 0 }); // cloud_keys now contains the index that
                                                                                                          // each ib_external will use to access its part


            // get all of the generators in every partition, and change the cloud keys to a global perspective that accounts for all of the
            // MPI processes.
#ifndef _MPI
            const auto &all_generators = local_generators;
#else
#ifdef _MSC_VER
            std::vector<Donor_point_generator> all_generators;
            std::vector<int> num_generators_per_rank;
            std::vector<int> generators_displs;
            std::tie(all_generators, num_generators_per_rank, generators_displs)
#else
            const auto [all_generators, num_generators_per_rank, generators_displs]
#endif
                = gather_all_generators(local_generators);
#endif

            // calculate all the donor points globally (we need to do it like this in order to locate them in the mesh).
#ifdef _MSC_VER
            std::vector<Vector3d> all_donor_points;
            std::vector<int> probed_element_ranks;
            std::tie(all_donor_points, probed_element_ranks)
#else
            const auto [all_donor_points, probed_element_ranks]
#endif
                = generate_all_donor_points(all_generators, donor_distance_limits);


            // write a file with a description of the donor-scheme: each generator and its corresponding donor point
#ifdef _MPI
            if (MPI_process::get().master()) {
#endif
                std::cout << "WRITING DONOR POINTS to donors_description.dat..." << std::endl;
                std::ofstream file("donors_description.dat");
                file << "wall_point_x, wall_point_y, wall_point_z,"
                        " wall_normal_x, wall_normal_y, wall_normal_z,"
                        " boundary_wall_distance,"
                        " donor_point_x, donor_point_y, donor_point_z" << std::endl;

                if (all_generators.size() != all_donor_points.size()) {
                    throw std::runtime_error("BAD DONOR POINT INFO SIZE!");
                }
                for (auto i = 0u; i < all_donor_points.size(); ++i) {
                    file << all_generators[i].wall_point()[0]
                         << ", " << all_generators[i].wall_point()[1]
                         << ", " << all_generators[i].wall_point()[2]
                         << ", " << all_generators[i].wall_normal()[0]
                         << ", " << all_generators[i].wall_normal()[1]
                         << ", " << all_generators[i].wall_normal()[2]
                         << ", " << all_generators[i].boundary_wall_distance()
                         << ", " << all_donor_points[i][0]
                         << ", " << all_donor_points[i][1]
                         << ", " << all_donor_points[i][2]
                         << '\n';
                }
#ifdef _MPI
            }
#endif

            // calculate some quantities that we'll employ when calling the probe
#ifndef _MPI
            _num_private_probes = static_cast<int>(probed_element_ranks.size());
            _state_at_donors.resize(_num_private_probes);
            _outputs_at_donors.resize(_num_private_probes);

#else
            prepare_cloud_probe(probed_element_ranks, num_generators_per_rank, generators_displs);
#endif


            // now that everything is done, we'll store the parts of the all_generators
            // and all_donor_points vectors that correspond to our rank in the ib_externals
            // (since they need this info for their inner formulas), and discard the rest.
            // We also have to communicate its cloud key to every ib_external, so that they
            // can access our global chunk of results.
#ifndef _MPI
            static constexpr auto rank_offset = 0u;
#else
            const auto rank_offset = std::accumulate(num_generators_per_rank.cbegin(), std::next(num_generators_per_rank.cbegin(), MPI_process::get().rank()),
                                                     std::size_t{ 0 });
#endif
            cloud_key = cloud_keys.begin();
            for (auto ib_external : ib_externals) {
                const auto num_points = ib_external->total_points();

                std::vector<Vector3d> wall_normals(num_points);
                std::vector<scalar> boundary_wall_distances(num_points);
                std::vector<scalar> donor_wall_distances(num_points);
                for (auto count = 0u; count < num_points; ++count) {
                    const auto pos = rank_offset + *cloud_key + count;
                    const auto &generator = all_generators[pos];
                    const auto &donor_point = all_donor_points[pos];

                    wall_normals[count] = generator.wall_normal();
                    boundary_wall_distances[count] = generator.boundary_wall_distance();
                    donor_wall_distances[count] = (donor_point - generator.wall_point()).safe_norm();

                }
                ib_external->cloud_key(*cloud_key);
                ib_external->ib_geometric_info(std::move(wall_normals), std::move(boundary_wall_distances), std::move(donor_wall_distances));

                ++cloud_key;

            }

        }


        void state(scalar t)
        {
            (void)t;
  
            cloud_probe<tag_state>(_state_at_donors,
#ifdef _MPI
                                   _state_sendbuffer,
                                   _my_supplier_state_sizes,
                                   _my_client_state_sizes,
#endif
                                   [](const element_interface_type*, std::size_t, const state_type &q, const gradient_type&)
                                   {
                                       return q;
                                   });

        }

        void outputs(scalar t)
        {
            (void)t;

            cloud_probe<tag_outputs>(_outputs_at_donors,
#ifdef _MPI
                                     _outputs_sendbuffer,
                                     _my_supplier_outputs_sizes,
                                     _my_client_outputs_sizes,
#endif
                                     [](const element_interface_type *elem, std::size_t ijk, const state_type &q, const gradient_type &g, const thermo_type &thermo)
                                     {
#ifdef _MSC_VER
                                         scalar mu;
                                         std::tie(mu, std::ignore)
#else
                                         const auto [mu, __ignore]
#endif
                                             = elem->total_viscosity_and_conductivity(ijk, q, g);

                                         const auto tau_sym = compressible_Navier_Stokes::stress_tensor(mu, thermo.second_viscosity(q), g.velocity_gradient(q, thermo));
                                         const auto &tau_xx = tau_sym[0];
                                         const auto &tau_xy = tau_sym[1];
                                         const auto &tau_xz = tau_sym[2];
                                         const auto &tau_yy = tau_sym[3];
                                         const auto &tau_yz = tau_sym[4];
                                         const auto &tau_zz = tau_sym[5];

                                         const auto tau = Matrix3x3{ tau_xx, tau_xy, tau_xz,
                                                                     tau_xy, tau_yy, tau_yz,
                                                                     tau_xz, tau_yz, tau_zz };

                                         return Donor_point_outputs{ tau };
                                         //return Donor_point_outputs{ tau, g };

                                     }, _mesh->thermo());

        }

        const state_type& state_at(std::size_t pos) const
        {
            return _state_at_donors[pos];
        }

        const Donor_point_outputs& outputs_at(std::size_t pos) const
        {
            return _outputs_at_donors[pos];
        }


    private:

        // necessary to evaluate properties
        const mesh_type *const _mesh;

        // donor points, we only store the locations of the ones
        // that live in our partition
        std::vector<const element_interface_type *> _probed_element_ptrs;
        std::vector<std::vector<scalar>> _l_xs;
        std::vector<std::vector<scalar>> _l_ys;
        std::vector<std::vector<scalar>> _l_zs;

        // the probe and its organization
        std::vector<state_type> _state_at_donors;
        std::vector<Donor_point_outputs> _outputs_at_donors;
        int _num_private_probes;
#ifdef _MPI
        std::vector<state_type> _state_sendbuffer;
        std::vector<Donor_point_outputs> _outputs_sendbuffer;

        int _num_public_probes;
        std::size_t _my_private_displ;

        std::size_t _num_supplier_ranks;
        std::vector<int> _my_supplier_ranks;
        std::vector<int> _my_supplier_displs;
        std::vector<int> _my_supplier_state_sizes;
        std::vector<int> _my_supplier_outputs_sizes;
        std::vector<std::size_t> _recvbuffers_reordering_indices;

        std::size_t _num_client_ranks;
        std::vector<int> _my_client_ranks;
        std::vector<int> _my_client_displs;
        std::vector<int> _my_client_state_sizes;
        std::vector<int> _my_client_outputs_sizes;
#endif


#ifdef _MPI
        static std::tuple<std::vector<Donor_point_generator>, std::vector<int>, std::vector<int>>
            gather_all_generators(const std::vector<Donor_point_generator> &local_generators)
        {
            //
            // Returns [all_generators, num_generators_per_rank, generators_displs].
            //

            // now that we have all of the generators in this partition, we need to share them with the rest of partitions
            const auto &p = MPI_process::get();

            auto num_local_generators = static_cast<int>(local_generators.size());
            std::vector<int> num_generators_per_rank(p.group_size());
            MPI_Allgather(&num_local_generators, &num_generators_per_rank, p.comm());

            // obtain the displs corresponding to the num_generators_per_rank with an exclusive scan
            std::vector<int> generators_displs(p.group_size());
            tr7::exclusive_scan(num_generators_per_rank.cbegin(), num_generators_per_rank.cend(), generators_displs.begin(), 0);

            // change to a perpective where we see a chunk of scalars, this is how we'll send info through MPI
            std::vector<int> num_generators_per_rank_as_chunk(p.group_size());
            std::transform(num_generators_per_rank.cbegin(), num_generators_per_rank.cend(), num_generators_per_rank_as_chunk.begin(),
                [](auto n) { return static_cast<int>(n * Donor_point_generator::size); });

            std::vector<int> generators_displs_as_chunk(p.group_size());
            std::transform(generators_displs.cbegin(), generators_displs.cend(), generators_displs_as_chunk.begin(),
                [](auto n) { return static_cast<int>(n * Donor_point_generator::size); });

            // get the whole collection of generators
            const auto num_global_generators = std::accumulate(num_generators_per_rank.cbegin(), num_generators_per_rank.cend(),
                int{ 0 });
            std::vector<Donor_point_generator> global_generators(num_global_generators);

            MPI_Allgatherv_(&local_generators[0], num_generators_per_rank_as_chunk[p.rank()], get_mpi_type<scalar>::type,
                &global_generators[0], &num_generators_per_rank_as_chunk[0], &generators_displs_as_chunk[0], get_mpi_type<scalar>::type,
                p.comm());

            return std::make_tuple(global_generators, num_generators_per_rank, generators_displs);

        }
#endif

        std::tuple<std::vector<Vector3d>, std::vector<int>> generate_all_donor_points(const std::vector<Donor_point_generator> &all_generators,
                                                                                      std::array<scalar, 2> donor_distance_limits)
        {
            //
            // Generates the donor points globally, stores their info, and returns
            // [all_donor_points_coordinates, ranks_of_all_the_elements_we_need_to_probe]
            //

            const auto num_generators = all_generators.size();

            const auto wtbegin = Timer::start();
            Console_logger::get() << "naiveDG::Donor_points_cloud: generate_all_donor_points(" << num_generators << ")... " << std::flush;

            std::vector<Vector3d> all_donor_points(num_generators);
            std::vector<int> probed_element_ranks(num_generators);

            static constexpr auto bfac1 = 1.05;
            static constexpr auto bfac2 = 1.2;
            const auto num_attempts = NUM_DONOR_ATTEMPTS;

            for (auto g = 0u; g < num_generators; ++g) {
                const auto &generator = all_generators[g];
                const auto &wall_point = generator.wall_point();
                const auto &wall_normal = generator.wall_normal();
                const auto &boundary_wall_distance = generator.boundary_wall_distance();

                const auto allowable_donor_distances = linspace(std::max(boundary_wall_distance * bfac1, donor_distance_limits[0]),
                    std::max(boundary_wall_distance * bfac2, donor_distance_limits[1]), num_attempts);

                bool success{ false };
                for (auto d : allowable_donor_distances) {
                    const auto donor_point_candidate = wall_point + d * wall_normal;

                    const element_interface_type *element_ptr;
                    int element_rank;
                    std::vector<scalar> lx, ly, lz;
                    std::tie(success, element_ptr, element_rank, lx, ly, lz) = try_locate_donor_point(donor_point_candidate, *_mesh);

                    if (success) {
#ifdef _MPI
                        if (element_rank == MPI_process::get().rank()) {
#endif
                            // sanity check
                            if (element_ptr == nullptr) {
                                std::runtime_error excp("naiveDG::Donor_point_cloud::generate_all_donor_points: inconsistent location specification.");
                                std::cerr << excp.what() << std::endl;
                                throw excp;
                            }

                            // invalid with openmp
                            _probed_element_ptrs.emplace_back(element_ptr);
                            _l_xs.emplace_back(lx);
                            _l_ys.emplace_back(ly);
                            _l_zs.emplace_back(lz);

#ifdef _MPI
                        }
#endif
                        all_donor_points[g] = donor_point_candidate;
                        probed_element_ranks[g] = element_rank;
                        break;

                    }

               }
               if (!success) {
                   std::runtime_error excp("naiveDG::Donor_point_cloud::generate_all_donor_points: donor points cannot fall inside disconnected elements.");
                   std::cerr << excp.what() << std::endl;
                   throw excp;
               }

            }


            // shrink these containers since they've been growing without an inaugural reserve
            _probed_element_ptrs.shrink_to_fit();
            _l_xs.shrink_to_fit();
            _l_ys.shrink_to_fit();
            _l_zs.shrink_to_fit();


            Console_logger::get() << " done in " << Timer::stop(wtbegin) << " seconds." << std::endl;


            return std::make_tuple(all_donor_points, probed_element_ranks);

        }


        static std::tuple<bool, const element_interface_type *, int,
            std::vector<scalar>, std::vector<scalar>, std::vector<scalar>> try_locate_donor_point(const Vector3d &donor_point_candidate, const Mesh &mesh)
        {
            //
            // Returns [success, result of mesh.locate_point()]
            //

#ifdef _MSC_VER
            const element_interface_type *probed_element_ptr;
            int probed_element_rank;
            std::vector<scalar> l_x, l_y, l_z;
            std::tie(probed_element_ptr, probed_element_rank, l_x, l_y, l_z)
#else
            const auto [probed_element_ptr, probed_element_rank, l_x, l_y, l_z]
#endif
                = mesh.locate_point(donor_point_candidate);


#ifndef _MPI
            return std::make_tuple(!mesh.is_locally_disconnected(probed_element_ptr), probed_element_ptr, probed_element_rank, l_x, l_y, l_z);

#else
            // we can only test if it is disconnected if the element lives in this rank
            int is_disconnected_flag = 1;
            if (probed_element_rank == MPI_process::get().rank()) {
                is_disconnected_flag = mesh.is_locally_disconnected(probed_element_ptr) ? 1 : 0;
                MPI_Bcast(&is_disconnected_flag, probed_element_rank, MPI_process::get().comm());

            }
            else {
                MPI_Bcast(&is_disconnected_flag, probed_element_rank, MPI_process::get().comm());

            }

            return std::make_tuple(is_disconnected_flag == 0, probed_element_ptr, probed_element_rank, l_x, l_y, l_z);
#endif
        }


#ifdef _MPI
        void prepare_cloud_probe(const std::vector<int> &probed_element_ranks,
                                 const std::vector<int> &num_generators_per_rank,
                                 const std::vector<int> &generators_displs)
        {

            const auto group_size = MPI_process::get().group_size();
            const auto my_rank = MPI_process::get().rank();

            // my region of probes
            const auto my_region_begin = std::next(probed_element_ranks.cbegin(), generators_displs[my_rank]);
            const auto my_region_end = std::next(my_region_begin, num_generators_per_rank[my_rank]);

            // determine what I have to send and receive
            std::vector<int> my_supplier_sizes;
            std::vector<int> my_client_sizes;
            for (auto r = 0; r < group_size; ++r) {
                if (r == my_rank) continue;

                // get my suppliers (in my region, how many times do they appear?).
                const auto incoming_size = static_cast<int>(std::count(my_region_begin, my_region_end, r));
                if (incoming_size != 0u) {
                    _my_supplier_ranks.emplace_back(r);
                    my_supplier_sizes.emplace_back(incoming_size);
                }

                 // get my clients (in their region, how many times do I appear?).
                const auto client_region_begin = std::next(probed_element_ranks.cbegin(), generators_displs[r]);
                const auto client_region_end = std::next(client_region_begin, num_generators_per_rank[r]);
                const auto delivered_size = static_cast<int>(std::count(client_region_begin, client_region_end, my_rank));
                if (delivered_size != 0u) {
                    _my_client_ranks.emplace_back(r);
                    my_client_sizes.emplace_back(delivered_size);
                }

            }

            _my_supplier_ranks.shrink_to_fit();
            _my_client_ranks.shrink_to_fit();

            _num_supplier_ranks = _my_supplier_ranks.size();
            _num_client_ranks = _my_client_ranks.size();


            // number of probes in my rank, divided into public (they are in my rank and probe me)
            const auto num_probes_in_my_rank = _probed_element_ptrs.size();
            _num_private_probes = static_cast<int>(std::count(my_region_begin, my_region_end, my_rank));
            _num_public_probes = static_cast<int>(num_probes_in_my_rank) - _num_private_probes;


            // the according displs
            _my_supplier_displs.resize(_num_supplier_ranks);
            tr7::exclusive_scan(my_supplier_sizes.cbegin(), my_supplier_sizes.cend(), _my_supplier_displs.begin(), 0);

            if (_num_private_probes > 0) {
                const auto up = std::upper_bound(_my_supplier_ranks.cbegin(), _my_supplier_ranks.cend(), my_rank);
                if (up != _my_supplier_ranks.cend()) {
                    const auto uppos = std::distance(_my_supplier_ranks.cbegin(), up);

                    _my_private_displ = _my_supplier_displs[uppos];
                    std::for_each(std::next(_my_supplier_displs.begin(), uppos), _my_supplier_displs.end(), [this](auto &d) { d += this->_num_private_probes; });

                }
                else {
                    _my_private_displ = _num_supplier_ranks != 0u ? _my_supplier_displs.back() + my_supplier_sizes.back() : 0u;
                }

            }

            _my_client_displs.resize(_num_client_ranks);
            tr7::exclusive_scan(my_client_sizes.cbegin(), my_client_sizes.cend(), _my_client_displs.begin(), 0);


            // translate sizes to chunks of scalars
            _my_supplier_state_sizes.resize(_num_supplier_ranks);
            _my_supplier_outputs_sizes.resize(_num_supplier_ranks);
            std::transform(my_supplier_sizes.cbegin(), my_supplier_sizes.cend(), _my_supplier_state_sizes.begin(), [](auto s) { return static_cast<int>(s * state_type::size); });
            std::transform(my_supplier_sizes.cbegin(), my_supplier_sizes.cend(), _my_supplier_outputs_sizes.begin(), [](auto s) { return static_cast<int>(s * Donor_point_outputs::size); });

            _my_client_state_sizes.resize(_num_client_ranks);
            _my_client_outputs_sizes.resize(_num_client_ranks);
            std::transform(my_client_sizes.cbegin(), my_client_sizes.cend(), _my_client_state_sizes.begin(), [](auto s) { return static_cast<int>(s * state_type::size); });
            std::transform(my_client_sizes.cbegin(), my_client_sizes.cend(), _my_client_outputs_sizes.begin(), [](auto s) { return static_cast<int>(s * Donor_point_outputs::size); });


            // buffers that I receive (recvbuffers)
            _state_at_donors.resize(num_generators_per_rank[my_rank]);
            _outputs_at_donors.resize(num_generators_per_rank[my_rank]);
            _recvbuffers_reordering_indices = sort_indices(my_region_begin, my_region_end); // to reorder, since the incoming info will be placed in the buffer
                                                                                            // ordered by increasing rank, and I want it in the original probes
                                                                                            // order (so that externals can access it contiguously)


            // buffers that I send (sendbuffers)
            _state_sendbuffer.resize(_num_public_probes);
            _outputs_sendbuffer.resize(_num_public_probes);


            // the probes that are for me (private_probes) will be placed in front using std::rotate.
            if (_num_private_probes > 0) {
                auto low = std::upper_bound(_my_client_ranks.cbegin(), _my_client_ranks.cend(), my_rank);
                if (low != _my_client_ranks.cbegin()) {
                    --low;
                    const auto lowpos = std::distance(_my_client_ranks.cbegin(), low);
                    const auto from = _my_client_displs[lowpos] + my_client_sizes[lowpos];
                    const auto to = from + _num_private_probes;

                    std::rotate(_probed_element_ptrs.begin(), std::next(_probed_element_ptrs.begin(), from), std::next(_probed_element_ptrs.begin(), to));
                    std::rotate(_l_xs.begin(), std::next(_l_xs.begin(), from), std::next(_l_xs.begin(), to));
                    std::rotate(_l_ys.begin(), std::next(_l_ys.begin(), from), std::next(_l_ys.begin(), to));
                    std::rotate(_l_zs.begin(), std::next(_l_zs.begin(), from), std::next(_l_zs.begin(), to));

                }
            }

        }

#endif


        template<int tag_property, typename Container, typename DonorPointPropertyEvaluator, typename... Args>
        void cloud_probe(Container &properties_at_donors,
#ifdef _MPI
                         Container &properties_sendbuffer,
                         const std::vector<int> &supplier_sizes,
                         const std::vector<int> &client_sizes,
#endif
                         DonorPointPropertyEvaluator propeval, Args&&... args) const
        {

#ifndef _MPI
            std::fill(properties_at_donors.begin(), properties_at_donors.end(), 0.);
            evaluate_probes(properties_at_donors.begin(), 0u, _num_private_probes, propeval, std::forward<Args>(args)...);

#else

            // evaluate the private probes, which will get placed in the recvbuffer
            if (_num_private_probes > 0) {
                auto my_private_recvbuffer_chunk = std::next(properties_at_donors.begin(), _my_private_displ);
                std::fill(my_private_recvbuffer_chunk, std::next(my_private_recvbuffer_chunk, _num_private_probes), 0.);
                evaluate_probes(my_private_recvbuffer_chunk, 0u, _num_private_probes, propeval, std::forward<Args>(args)...);
            }


            // evaluate the public probes that will go to the sendbuffer
            if (_num_public_probes > 0) {
                std::fill(properties_sendbuffer.begin(), properties_sendbuffer.end(), 0.);
                evaluate_probes(properties_sendbuffer.begin(), _num_private_probes, _num_public_probes, propeval, std::forward<Args>(args)...);
            }


            // send to clients
            for (auto count = 0u; count < _num_client_ranks; ++count) {
                MPI_Request send_req;
                MPI_Isend_(&properties_sendbuffer[_my_client_displs[count]], client_sizes[count], get_mpi_type<scalar>::type,
                           _my_client_ranks[count], &send_req, tag_property, MPI_process::get().comm());
                MPI_Request_free(&send_req);

            }


            // receive from suppliers
            std::vector<MPI_Request> recv_requests(_num_supplier_ranks);
            for (auto count = 0u; count < _num_supplier_ranks; ++count) {
                MPI_Irecv_(&properties_at_donors[_my_supplier_displs[count]], supplier_sizes[count], get_mpi_type<scalar>::type,
                           &recv_requests[count], _my_supplier_ranks[count], tag_property, MPI_process::get().comm());

            }
            MPI_Waitall_(static_cast<int>(_num_supplier_ranks), &recv_requests[0]);


            // reorder the result since MPI_Recv leaves the chunk ordered by ranks, and this would violate
            // the requisite that all points that an IB_external will read from MUST be contiguous.
#define _DESTRUCTIVE_REORDERING
#ifdef _DESTRUCTIVE_REORDERING
            auto indices = _recvbuffers_reordering_indices;
            reorder_destructive(indices.begin(), indices.end(), properties_at_donors.begin());
#else
            reorder(_recvbuffers_reordering_indices.cbegin(), _recvbuffers_reordering_indices.cend(), properties_at_donors.begin());
#endif

        // macro cleanup
#ifdef _DESTRUCTIVE_REORDERING
#undef _DESTRUCTIVE_REORDERING
#endif

#endif

        }


        template<typename It, typename DonorPointPropertyEvaluator, typename... Args>
        void evaluate_probes(It properties_at_donors,
                             std::size_t probes_offset, int num_probes,
                             DonorPointPropertyEvaluator propeval, Args&&... args) const
        {
            // local probing by interpolation
#pragma omp parallel for schedule(static)
            for (auto count = 0; count < num_probes; ++count) {
                const auto probe_index = probes_offset + count;
                const auto *probed_element_ptr = _probed_element_ptrs[probe_index];

                const auto &l_x = _l_xs[probe_index];
                const auto &l_y = _l_ys[probe_index];
                const auto &l_z = _l_zs[probe_index];

                const auto &N = probed_element_ptr->interp_x().num_points();
                const auto &M = probed_element_ptr->interp_y().num_points();
                const auto &R = probed_element_ptr->interp_z().num_points();

                const auto &probed_element_states = probed_element_ptr->states();
                const auto &probed_element_grads = probed_element_ptr->gradients();

                auto &p = properties_at_donors[count];
                for (auto k = 0u; k < R; ++k) {
                    for (auto j = 0u; j < M; ++j) {
                        for (auto i = 0u; i < N; ++i) {
                            const auto ijk = i + N * (j + M * k);
                            p += (l_x[i] * l_y[j] * l_z[k]) * propeval(probed_element_ptr, ijk, probed_element_states[ijk], probed_element_grads[ijk], std::forward<Args>(args)...);
                        }
                    }
                }

            }

        }


    };


}


#endif


//
// Alternative implementation: a GLOBAL Donor_points_cloud in
// which all the donor points info is AllGathered
//

//#ifndef _NAIVEDG_DONOR_POINTS_CLOUD_H_
//#define _NAIVEDG_DONOR_POINTS_CLOUD_H_
//#pragma once
//
//
//#include "reorder.h"
//#include "immersed_boundaries/immersed_solids.h"
//#include "immersed_boundaries/ib_external.h"
//
//
//namespace naiveDG
//{
//    template<class Mesh>
//    class Donor_points_cloud
//    {
//        //
//        // Evaluates properties at the cloud of donor points.
//        //
//
//    public:
//
//        using mesh_type = Mesh;
//        using state_type = typename mesh_type::state_type;
//        using gradient_type = typename mesh_type::gradient_type;
//        using element_interface_type = typename mesh_type::element_interface_type;
//        using thermo_type = typename mesh_type::thermo_type;
//        using ib_external_interface_type = typename mesh_type::ib_external_interface_type;
//
//        struct Donor_point_outputs
//        {
//            //
//            // Defines the outputs that we'll evaluate
//            // at a donor point (apart from the state,
//            // which will always be evaluated).
//            //
//
//            static constexpr std::size_t size = Matrix3x3::size;
//            //static constexpr std::size_t size = Matrix3x3::size + gradient_type::size;
//
//            Donor_point_outputs() = default;
//
//            Donor_point_outputs(Matrix3x3 stress_tensor) :
//                _stress_tensor{ stress_tensor }
//            {}
//            //Donor_point_outputs(Matrix3x3 stress_tensor, gradient_type gradient) :
//            //_stress_tensor{ stress_tensor }, _gradient{ gradient }
//            //{}
//
//            constexpr const auto &stress_tensor() const { return _stress_tensor; }
//            //constexpr const auto &gradient() const { return _gradient; }
//
//
//            Donor_point_outputs& operator=(scalar val)
//            {
//                _stress_tensor = val;
//                //_gradient = val;
//                return *this;
//            }
//
//            Donor_point_outputs& operator+=(const Donor_point_outputs &rhs)
//            {
//                _stress_tensor += rhs._stress_tensor;
//                //_gradient += rhs._gradient;
//                return *this;
//            }
//
//            friend Donor_point_outputs operator*(scalar val, const Donor_point_outputs &rhs)
//            {
//                return Donor_point_outputs{ val * rhs._stress_tensor };
//                //return Donor_point_outputs{ val * rhs._stress_tensor, val * rhs._gradient };
//            }
//
//
//        private:
//
//            Matrix3x3 _stress_tensor{ 0. };
//            //gradient_type _gradient{ 0. };
//
//        };
//
//        struct Donor_point_generator
//        {
//            //
//            // Gathers the info we need to generate a single
//            // donor point, using the formula
//            // donor_point = wall_point + d * wall_normal,
//            // where "d" is a variable parameter limited by the
//            // boundary_wall_distance = norm(boundary_point - wall_point)
//            //
//
//            static constexpr std::size_t size = 2 * Vector3d::size + 1;
//
//            Donor_point_generator() = default;
//
//            Donor_point_generator(const Vector3d &wall_point, const Vector3d &wall_normal, scalar boundary_wall_distance) :
//                _wall_point{ wall_point }, _wall_normal{ wall_normal }, _boundary_wall_distance{ boundary_wall_distance }
//            {}
//
//            constexpr const Vector3d& wall_point() const { return _wall_point; }
//            constexpr const Vector3d& wall_normal() const { return _wall_normal; }
//            constexpr const scalar& boundary_wall_distance() const { return _boundary_wall_distance; }
//
//        private:
//
//            Vector3d _wall_point;
//            Vector3d _wall_normal;
//            scalar _boundary_wall_distance;
//
//        };
//
//
//        Donor_points_cloud(const mesh_type &mesh) : _mesh{ &mesh } {}
//
//        void build(const std::vector<ib_external_interface_type *> &ib_externals,
//                   const Immersed_solid &solid,
//                   std::array<scalar, 2> donor_distance_limits)
//        {
//            //
//            // Returns true if successful, false otherwise. The input ib_externals must already be connected to their corresponding elements!
//            //
//
//            // store the donor point generators of the ib_externals in this partition,
//            // and also store the index that each ib_external would use to access its
//            // part if there was only one MPI process.
//            std::vector<Donor_point_generator> local_generators;
//            std::vector<std::size_t> cloud_keys(ib_externals.size());
//
//            auto cloud_key = cloud_keys.begin();
//            for (auto ib_external : ib_externals) {
//                const auto boundary_points = ib_external->side_coordinates();
//
//                // get the donor point generation info from the solid
//                for (const auto &bp : boundary_points) {
//#ifdef _MSC_VER
//                    Vector3d wall_point, wall_normal;
//                    std::tie(wall_point, wall_normal)
//#else
//                    const auto [wall_point, wall_normal]
//#endif
//                        = solid.project_onto_surface(bp);
//
//                    const auto boundary_wall_distance = (bp - wall_point).safe_norm();
//
//                    local_generators.emplace_back(wall_point, wall_normal, boundary_wall_distance);
//
//                }
//                *cloud_key++ = ib_external->total_points();
//
//            }
//
//            local_generators.shrink_to_fit();
//
//            tr7::exclusive_scan(cloud_keys.cbegin(), cloud_keys.cend(), cloud_keys.begin(), std::size_t{ 0 }); // cloud_keys now contains the index that
//                                                                                                          // each ib_external would use to access its part
//                                                                                                          // if there was only one MPI process.
//
//
//            // get all of the generators in every partition, and change the cloud keys to a global perspective that accounts for all of the
//            // MPI processes.
//            const auto all_generators = gather_all_generators_and_globalize_cloud_keys(cloud_keys, std::move(local_generators));
//
//
//            // calculate all the donor points globally (we need to do it like this in order to locate them in the mesh).
//#ifdef _MSC_VER
//            std::vector<Vector3d> all_donor_points;
//            std::vector<int> probed_element_ranks;
//            std::tie(all_donor_points, probed_element_ranks)
//#else
//            const auto [all_donor_points, probed_element_ranks]
//#endif
//                = generate_all_donor_points(all_generators, donor_distance_limits);
//
//
//            // calculate some quantities that we'll employ when calling the probe
//            prepare_cloud_probe(probed_element_ranks);
//
//
//            // now that everything is done, we'll store the parts of the all_generators
//            // and all_donor_points vectors that correspond to our rank in the ib_externals
//            // (since they need this info for their inner formulas), and discard the rest.
//            // We also have to communicate its cloud key to every ib_external, so that they
//            // can access our global chunk of results.
//            cloud_key = cloud_keys.begin();
//            for (auto ib_external : ib_externals) {
//                const auto num_points = ib_external->total_points();
//
//                std::vector<Vector3d> wall_normals(num_points);
//                std::vector<scalar> boundary_wall_distances(num_points);
//                std::vector<scalar> donor_wall_distances(num_points);
//                for (auto count = 0u; count < num_points; ++count) {
//                    const auto pos = *cloud_key + count;
//                    const auto &generator = all_generators[pos];
//                    const auto &donor_point = all_donor_points[pos];
//
//                    wall_normals[count] = generator.wall_normal();
//                    boundary_wall_distances[count] = generator.boundary_wall_distance();
//                    donor_wall_distances[count] = (donor_point - generator.wall_point()).safe_norm();
//
//                }
//                ib_external->cloud_key(*cloud_key);
//                ib_external->ib_geometric_info(std::move(wall_normals), std::move(boundary_wall_distances), std::move(donor_wall_distances));
//
//                ++cloud_key;
//
//            }
//
//        }
//
//
//        void state(scalar t)
//        {
//            (void)t;
//
//            cloud_probe(_all_states_at_donors,
//#ifdef _MPI
//                        _probe_state_recvcounts, _probe_state_displs,
//#endif
//                        [](const element_interface_type*, std::size_t, const state_type &q, const gradient_type&)
//                        {
//                            return q;
//                        });
//
//        }
//
//        void outputs(scalar t)
//        {
//            (void)t;
//
//            cloud_probe(_all_outputs_at_donors,
//#ifdef _MPI
//                        _probe_outputs_recvcounts, _probe_outputs_displs,
//#endif
//                        [](const element_interface_type *elem, std::size_t ijk, const state_type &q, const gradient_type &g, const thermo_type &thermo)
//                        {
//#ifdef _MSC_VER
//                            scalar mu;
//                            std::tie(mu, std::ignore)
//#else
//                            const auto [mu, __ignore]
//#endif
//                                = elem->total_viscosity_and_conductivity(ijk, q, g);
//
//                            const auto tau_sym = compressible_Navier_Stokes::stress_tensor(mu, thermo.second_viscosity(q), g.velocity_gradient(q, thermo));
//
//                            const auto tau = Matrix3x3{ tau_sym[0], tau_sym[1], tau_sym[2],
//                                                        tau_sym[1], tau_sym[3], tau_sym[4],
//                                                        tau_sym[2], tau_sym[4], tau_sym[5] };
//
//                            return Donor_point_outputs{ tau };
//                            //return Donor_point_outputs{ tau, g };
//
//                        }, _mesh->thermo());
//
//        }
//
//        const state_type& state_at(std::size_t pos) const
//        {
//            return _all_states_at_donors[pos];
//        }
//
//        const Donor_point_outputs& outputs_at(std::size_t pos) const
//        {
//            return _all_outputs_at_donors[pos];
//        }
//
//
//    private:
//
//        // necessary to evaluate properties
//        const mesh_type *const _mesh;
//
//        // donor points, we only store the locations of the ones
//        // that live in our partition
//        std::vector<const element_interface_type *> _probed_element_ptrs;
//        std::vector<std::vector<scalar>> _l_xs;
//        std::vector<std::vector<scalar>> _l_ys;
//        std::vector<std::vector<scalar>> _l_zs;
//
//        // the probe and its organization
//        std::vector<state_type> _all_states_at_donors;
//        std::vector<Donor_point_outputs> _all_outputs_at_donors;
//        int _num_probes_in_my_rank;
//#ifdef _MPI
//        std::vector<std::size_t> _probe_reordering_indices;
//        std::vector<int> _probe_state_recvcounts;
//        std::vector<int> _probe_outputs_recvcounts;
//        std::vector<int> _probe_state_displs;
//        std::vector<int> _probe_outputs_displs;
//#endif
//
//
//        static std::vector<Donor_point_generator> gather_all_generators_and_globalize_cloud_keys(std::vector<std::size_t> &cloud_keys,
//                                                                                                 std::vector<Donor_point_generator> &&local_generators)
//        {
//#ifndef _MPI
//            (void)cloud_keys;
//            return std::forward<std::vector<Donor_point_generator>>(local_generators);
//
//#else
//            // now that we have all of the generators in this partition, we need to share them with the rest of partitions
//            const auto &p = MPI_process::get();
//
//            auto num_local_generators = static_cast<int>(local_generators.size());
//            std::vector<int> num_generators_per_rank(p.group_size());
//            MPI_Allgather(&num_local_generators, &num_generators_per_rank, p.comm());
//
//            const auto num_global_generators = std::accumulate(num_generators_per_rank.cbegin(), num_generators_per_rank.cend(),
//                static_cast<std::size_t>(0));
//
//
//            // with the result, we can modify the cloud_keys to access the point in the global chunk of generators
//            const auto my_rank_offset = std::accumulate(num_generators_per_rank.cbegin(), std::next(num_generators_per_rank.cbegin(), p.rank()),
//                static_cast<std::size_t>(0));
//
//            std::for_each(cloud_keys.begin(), cloud_keys.end(), [my_rank_offset](auto &c) { c += my_rank_offset; }); // we now have the global cloud keys
//
//
//            // change to a perpective where we see a chunk of scalars, this is how we'll send info through MPI
//            num_local_generators *= Donor_point_generator::size;
//            std::for_each(num_generators_per_rank.begin(), num_generators_per_rank.end(), [](auto &n) { n *= Donor_point_generator::size; });
//
//            // perform an exclusive scan to generate the input "displs" to MPI_Allgatherv
//            std::vector<int> displs(p.group_size());
//            tr7::exclusive_scan(num_generators_per_rank.cbegin(), num_generators_per_rank.cend(), displs.begin(), 0);
//
//            // get the whole collection of generators
//            std::vector<Donor_point_generator> global_generators(num_global_generators);
//
//            MPI_Allgatherv_(&local_generators[0], num_local_generators, get_mpi_type<scalar>::type,
//                &global_generators[0], &num_generators_per_rank[0], &displs[0], get_mpi_type<scalar>::type,
//                p.comm());
//
//            return global_generators;
//#endif
//
//        }
//
//
//        std::tuple<std::vector<Vector3d>, std::vector<int>> generate_all_donor_points(const std::vector<Donor_point_generator> &all_generators,
//                                                                                      std::array<scalar, 2> donor_distance_limits)
//        {
//            //
//            // Generates the donor points globally, stores their info, and returns
//            // [all_donor_points_coordinates, ranks_of_all_the_elements_we_need_to_probe]
//            //
//
//            std::vector<Vector3d> all_donor_points(all_generators.size());
//            std::vector<int> probed_element_ranks(all_generators.size());
//
//            static constexpr auto bfac1 = 1.05;
//            static constexpr auto bfac2 = 1.2;
//            static constexpr auto num_attempts = 1000;
//
//            auto count = std::size_t{ 0 };
//            for (const auto &generator : all_generators) {
//                const auto &wall_point = generator.wall_point();
//                const auto &wall_normal = generator.wall_normal();
//                const auto &boundary_wall_distance = generator.boundary_wall_distance();
//
//                const auto allowable_donor_distances = linspace(std::max(boundary_wall_distance * bfac1, donor_distance_limits[0]),
//                    std::max(boundary_wall_distance * bfac2, donor_distance_limits[1]), num_attempts);
//
//                bool success{ false };
//                for (auto d : allowable_donor_distances) {
//                    const auto donor_point_candidate = wall_point + d * wall_normal;
//
//                    const element_interface_type *element_ptr;
//                    int element_rank;
//                    std::vector<scalar> l_x, l_y, l_z;
//                    std::tie(success, element_ptr, element_rank, l_x, l_y, l_z) = try_locate_donor_point(donor_point_candidate, *_mesh);
//
//                    if (success) {
//#ifdef _MPI
//                        if (element_rank == MPI_process::get().rank()) {
//#endif
//                            // sanity check
//                            if (element_ptr == nullptr) {
//                                std::runtime_error excp("naiveDG::Donor_point_cloud::generate_all_donor_points: inconsistent location specification.");
//                                std::cerr << excp.what() << std::endl;
//                                throw excp;
//                            }
//
//                            _probed_element_ptrs.emplace_back(element_ptr);
//                            _l_xs.emplace_back(l_x);
//                            _l_ys.emplace_back(l_y);
//                            _l_zs.emplace_back(l_z);
//#ifdef _MPI
//                        }
//#endif
//                        all_donor_points[count] = donor_point_candidate;
//                        probed_element_ranks[count] = element_rank;
//                        ++count;
//                        break;
//
//                    }
//
//                }
//                if (!success) {
//                    std::runtime_error excp("naiveDG::Donor_point_cloud::generate_all_donor_points: donor points cannot fall inside disconnected elements.");
//                    std::cerr << excp.what() << std::endl;
//                    throw excp;
//                }
//
//            }
//
//            // shrink these containers since they've been growing without an inaugural reserve
//            _probed_element_ptrs.shrink_to_fit();
//            _l_xs.shrink_to_fit();
//            _l_ys.shrink_to_fit();
//            _l_zs.shrink_to_fit();
//
//
//            return std::make_tuple(all_donor_points, probed_element_ranks);
//
//        }
//
//
//        static std::tuple<bool, const element_interface_type *, int,
//            std::vector<scalar>, std::vector<scalar>, std::vector<scalar>> try_locate_donor_point(const Vector3d &donor_point_candidate, const Mesh &mesh)
//        {
//            //
//            // Returns [success, result of mesh.locate_point()]
//            //
//
//#ifdef _MSC_VER
//            const element_interface_type *probed_element_ptr;
//            int probed_element_rank;
//            std::vector<scalar> l_x, l_y, l_z;
//            std::tie(probed_element_ptr, probed_element_rank, l_x, l_y, l_z)
//#else
//            const auto [probed_element_ptr, probed_element_rank, l_x, l_y, l_z]
//#endif
//                = mesh.locate_point(donor_point_candidate);
//
//
//#ifndef _MPI
//            return std::make_tuple(!mesh.is_locally_disconnected(probed_element_ptr), probed_element_ptr, probed_element_rank, l_x, l_y, l_z);
//
//#else
//            // we can only test if it is disconnected if the element lives in this rank
//            int is_disconnected_flag = 1;
//            if (probed_element_rank == MPI_process::get().rank()) {
//                is_disconnected_flag = mesh.is_locally_disconnected(probed_element_ptr) ? 1 : 0;
//                MPI_Bcast(&is_disconnected_flag, probed_element_rank, MPI_process::get().comm());
//
//            }
//            else {
//                MPI_Bcast(&is_disconnected_flag, probed_element_rank, MPI_process::get().comm());
//
//            }
//
//            return std::make_tuple(is_disconnected_flag == 0, probed_element_ptr, probed_element_rank, l_x, l_y, l_z);
//#endif
//        }
//
//
//        void prepare_cloud_probe(const std::vector<int> &probed_element_ranks)
//        {
//            // the global containers that will hold the properties at all of the donor points
//            const auto num_global_probes = probed_element_ranks.size();
//            _all_states_at_donors.resize(num_global_probes);
//            _all_outputs_at_donors.resize(num_global_probes);
//
//
//#ifndef _MPI
//            _num_probes_in_my_rank = static_cast<int>(num_global_probes);
//
//#else
//            const auto group_size = MPI_process::get().group_size();
//
//            // recvcounts: to call MPI_Allgatherv (with a chunk of scalars)
//            _probe_state_recvcounts.resize(group_size);
//            _probe_outputs_recvcounts.resize(group_size);
//            for (auto i = 0; i < group_size; ++i) {
//                const auto num_ranks_equal_to_i = std::count(probed_element_ranks.cbegin(), probed_element_ranks.cend(), i);
//                _probe_state_recvcounts[i] = static_cast<int>(state_type::size * num_ranks_equal_to_i);
//                _probe_outputs_recvcounts[i] = static_cast<int>(Donor_point_outputs::size * num_ranks_equal_to_i);
//
//                if (i == MPI_process::get().rank()) {
//                    // number of probed elements that live in my rank
//                    _num_probes_in_my_rank = static_cast<int>(num_ranks_equal_to_i);
//                }
//            }
//
//            // displs: to call MPI_Allgatherv (with a chunk of scalars)
//            _probe_state_displs.resize(group_size);
//            tr7::exclusive_scan(_probe_state_recvcounts.cbegin(), _probe_state_recvcounts.cend(), _probe_state_displs.begin(), 0);
//
//            _probe_outputs_displs.resize(group_size);
//            tr7::exclusive_scan(_probe_outputs_recvcounts.cbegin(), _probe_outputs_recvcounts.cend(), _probe_outputs_displs.begin(), 0);
//
//            // reordering indices: to reorder MPI_Allgatherv's output
//            _probe_reordering_indices = sort_indices(probed_element_ranks);
//
//#endif
//
//        }
//
//        template<typename Container, typename DonorPointPropertyEvaluator, typename... Args>
//        void cloud_probe(Container &all_properties_at_donors,
//#ifdef _MPI
//                         const std::vector<int> &probe_property_recvcounts, const std::vector<int> &probe_property_displs,
//#endif
//                         DonorPointPropertyEvaluator propeval, Args&&... args) const
//        {
//            //
//            // Like Hexamesh::element_point_probe but for a collection of elements.
//            //
//
//#ifndef _MPI
//            auto &local_properties = all_properties_at_donors;
//            std::fill(local_properties.begin(), local_properties.end(), 0.);
//#else
//            std::vector<typename Container::value_type> local_properties(_num_probes_in_my_rank);
//#endif
//
//            // local probing by interpolation
//#pragma omp parallel for schedule(static)
//            for (auto count = 0; count < _num_probes_in_my_rank; ++count) {
//
//                const auto *probed_element_ptr = _probed_element_ptrs[count];
//
//                const auto &l_x = _l_xs[count];
//                const auto &l_y = _l_ys[count];
//                const auto &l_z = _l_zs[count];
//
//                const auto &N = probed_element_ptr->interp_x().num_points();
//                const auto &M = probed_element_ptr->interp_y().num_points();
//                const auto &R = probed_element_ptr->interp_z().num_points();
//
//                const auto &probed_element_states = probed_element_ptr->states();
//                const auto &probed_element_grads = probed_element_ptr->gradients();
//
//                auto &p = local_properties[count];
//                for (auto k = 0u; k < R; ++k) {
//                    for (auto j = 0u; j < M; ++j) {
//                        for (auto i = 0u; i < N; ++i) {
//                            const auto ijk = i + N * (j + M * k);
//                            p += (l_x[i] * l_y[j] * l_z[k]) * propeval(probed_element_ptr, ijk, probed_element_states[ijk], probed_element_grads[ijk], std::forward<Args>(args)...);
//                        }
//                    }
//                }
//
//            }
//
//
//#ifdef _MPI
//            MPI_Allgatherv_(&local_properties[0], probe_property_recvcounts[MPI_process::get().rank()], get_mpi_type<scalar>::type,
//                &all_properties_at_donors[0], &probe_property_recvcounts[0], &probe_property_displs[0], get_mpi_type<scalar>::type,
//                MPI_process::get().comm());
//
//            // reorder the result since MPI_Allgatherv leaves the chunk ordered by ranks, and this would violate
//            // the requisite that all points that an IB_external will read from MUST be contiguous.
////#define _DESTRUCTIVE_REORDERING
//#ifdef _DESTRUCTIVE_REORDERING
//            auto indices = _probe_reordering_indices;
//            reorder_destructive(indices.begin(), indices.end(), all_properties_at_donors.begin());
//#else
//            reorder(_probe_reordering_indices.begin(), _probe_reordering_indices.end(), all_properties_at_donors.begin());
//#endif
//
//        // macro cleanup
//#ifdef _DESTRUCTIVE_REORDERING
//#undef _DESTRUCTIVE_REORDERING
//#endif
//
//#endif
//
//        }
//
//
//    };
//
//
//}
//
//
//#endif
