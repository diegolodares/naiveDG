#ifndef _NAIVEDG_MESH_MONITORS_H_
#define _NAIVEDG_MESH_MONITORS_H_
#pragma once


#include "threed/mesh_integrals_helper.h"
#include "threed/fluxes.h"


//
// Defines the "Monitor_interface" class and its children (Point_monitor, Surface_monitor
// and Volume_monitor), which can be used to evaluate properties of a mesh through the
// integrals defined in "mesh_integrals_helper.h". It also defines the template function
// register_all_monitors, which MUST be called before we start creating monitors, once
// the mesh type is determined.
//


namespace naiveDG
{
    enum_class monitored_property
    {
        // calculated by volume monitors (integral values)
        volume,
        state,
        kinetic_energy,
#ifdef ENTROPY_STABILITY_ANALYSIS
        mathematical_entropy_balance,
        mathematical_entropy_growth,
        mathematical_entropy_destruction,
        mathematical_extra_pressure_work,
        mathematical_entropy_balance_plus_extra_pressure_work,

#endif

        // calculated by surface monitors (integral values)
        surface,
        mass_flow,
        velocity_flow,
        force,
        pressure_force,
        viscous_force,
        ib_steady_force,

        // calculated by point monitors (point values)
        density,
        momentum,
        total_energy,
        velocity,
        pressure,
        temperature,
        stress_tensor,  // 6d vector with the triangular part { tau_xx, tau_xy, tau_xz, tau_yy, tau_yz, tau_zz }
        heat_flux       // kappa * { dT_dx, dT_dy, dT_dz }

    };


    template<class Mesh>
    class Monitor_interface : Factory<Monitor_interface<Mesh>, monitored_property>
    {
        //
        // Defined what the outside world will see from a monitor.
        //

    public:

        using factory = Factory<Monitor_interface, monitored_property>;


        constexpr const std::string& name() const { return _name; }

        virtual void peek(const Mesh &mesh, scalar t) = 0;

        virtual void write(std::ostream &os) = 0;

        virtual void resize(const Mesh &mesh) { (void)mesh; return; }

        virtual ~Monitor_interface() = default;


    protected:

        Monitor_interface(std::string &&name) : _name{ std::move(name) } {}

        std::string _name;

    };


    template<class Mesh>
    using monitor_team = typename std::vector<std::unique_ptr<Monitor_interface<Mesh>>>;


    template<class Mesh>
    std::ostream& operator<<(std::ostream &os, Monitor_interface<Mesh> &mon)
    {
        mon.write(os);
        return os;
    }


    template<class Mesh, monitored_property prop, typename Child>
    class Generic_monitor : public Monitor_interface<Mesh>
    {
        //
        // Helper intermediate class that implements
        // some common behaviour for our main monitor
        // classes.
        //

    protected:

        template<typename... Args>
        Generic_monitor(Args&&... args) :
            Monitor_interface<Mesh>(std::forward<Args>(args)...) {}


        template<typename T>
        void assign(T &&val)
        {
#ifdef _MPI
            if (MPI_process::get().master()) {
#endif
                _value = val;
#ifdef _MPI
             }
#endif
        }


    private:

        void write(std::ostream &os) override
        {
            os << _value;
        }

        void peek(const Mesh &mesh, scalar t) override
        {
            static_cast<Child *>(this)->peek_impl(mesh, t);
        }


        // by default we store scalar properties
        template<monitored_property mp, typename = void>
        struct value { using type = scalar; };

        // some monitors need other types
        template<monitored_property mp>
        struct value<mp, std::void_t<std::enable_if_t<mp == monitored_property::state>>> { using type = typename Mesh::state_type; };

        template<monitored_property mp>
        struct value<mp, std::void_t<std::enable_if_t<mp == monitored_property::force ||
                                                      mp == monitored_property::pressure_force ||
                                                      mp == monitored_property::viscous_force ||
                                                      mp == monitored_property::ib_steady_force ||
                                                      mp == monitored_property::momentum ||
                                                      mp == monitored_property::velocity ||
                                                      mp == monitored_property::heat_flux>>> { using type = Vector3d; };

        template<monitored_property mp>
        struct value<mp, std::void_t<std::enable_if_t<mp == monitored_property::stress_tensor>>> { using type = Vector6d; };


        typename value<prop>::type _value;

    };


    template<class Mesh, monitored_property prop>
    class Volume_monitor : public Generic_monitor<Mesh, prop, Volume_monitor<Mesh, prop>>
    {
        //
        // Peeks a mesh to evaluate volume integrals across its whole domain.
        //

    public:

        using base_type = Generic_monitor<Mesh, prop, Volume_monitor>;

        friend base_type;

        using mesh_integrals_helper = Mesh_integrals_helper<Mesh>;


        Volume_monitor(std::string name) : base_type(std::move(name)) {}


    private:

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::volume>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_volumetric_reduction(mesh_integrals_helper::volume_integral));
        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::state>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_volumetric_reduction(mesh_integrals_helper::state_integral));
        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::kinetic_energy>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_volumetric_reduction(mesh_integrals_helper::kinetic_energy_integral));
        }


#ifdef ENTROPY_STABILITY_ANALYSIS
        // only active for entropy stability analysis
        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::mathematical_entropy_balance>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_volumetric_reduction(mesh_integrals_helper::mathematical_entropy_balance_integral, mesh.thermo()));
        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::mathematical_entropy_growth>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_volumetric_reduction(mesh_integrals_helper::mathematical_entropy_growth_integral, mesh.thermo()));
        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::mathematical_entropy_destruction>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_volumetric_reduction(mesh_integrals_helper::mathematical_entropy_destruction_integral, mesh.thermo()));
        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::mathematical_extra_pressure_work>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_volumetric_reduction(mesh_integrals_helper::mathematical_extra_pressure_work_integral, mesh.thermo()));
        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::mathematical_entropy_balance_plus_extra_pressure_work>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_volumetric_reduction(mesh_integrals_helper::mathematical_entropy_balance_plus_extra_pressure_work_integral, mesh.thermo()));
        }

#endif

    };


    template<class Mesh, monitored_property prop>
    class Surface_monitor : public Generic_monitor<Mesh, prop, Surface_monitor<Mesh, prop>>
    {
        //
        // Peeks a mesh to evaluate surface integrals along its non-periodic boundaries.
        //

    public:

        using base_type = Generic_monitor<Mesh, prop, Surface_monitor>;

        friend base_type;

        using mesh_integrals_helper = Mesh_integrals_helper<Mesh>;


        Surface_monitor(std::string name, std::string surface_name) :
            base_type(std::move(name)), _surface_name{ std::move(surface_name) } {}


    private:

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::surface>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_boundary_reduction(_surface_name, mesh_integrals_helper::surface_integral));
        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::mass_flow>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_boundary_reduction(_surface_name, mesh_integrals_helper::mass_flow_integral));
        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::velocity_flow>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_boundary_reduction(_surface_name, mesh_integrals_helper::velocity_flow_integral));
        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::force>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_boundary_reduction(_surface_name, mesh_integrals_helper::force_integral, mesh.thermo()));
        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::pressure_force>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_boundary_reduction(_surface_name, mesh_integrals_helper::pressure_force_integral, mesh.thermo()));

        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::viscous_force>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_boundary_reduction(_surface_name, mesh_integrals_helper::viscous_force_integral));
        }

        template<monitored_property mp = prop,
                 typename std::enable_if_t<mp == monitored_property::ib_steady_force>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.domain_boundary_reduction(_surface_name, mesh_integrals_helper::ib_steady_force_integral, mesh.thermo()));
        }


        std::string _surface_name;


    };


    template<class Mesh, monitored_property prop>
    class Point_monitor : public Generic_monitor<Mesh, prop, Point_monitor<Mesh, prop>>
    {
        //
        // Peeks a mesh to evaluate properties point-wise.
        //

    public:

        using base_type = Generic_monitor<Mesh, prop, Point_monitor>;

        friend base_type;

        using state_type = typename Mesh::state_type;
        using gradient_type = typename Mesh::gradient_type;
        using thermo_type = typename Mesh::thermo_type;
        using element_interface_type = typename Mesh::element_interface_type;


        Point_monitor(std::string name, const Vector3d &coords, const Mesh &mesh) : base_type(std::move(name)), _coordinates{ coords }
        {
            resize(mesh);
        }

        void resize(const Mesh &mesh) override
        {
            std::tie(_element, _root_rank, _l_x, _l_y, _l_z) = mesh.locate_point(_coordinates);
        }


    private:

        template<monitored_property mp = prop,
            typename std::enable_if_t<mp == monitored_property::density>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.element_point_probe(_element, _root_rank, _l_x, _l_y, _l_z,
                         [](std::size_t, const state_type &q, const gradient_type &) { return q.rho(); }));
        }

        template<monitored_property mp = prop,
            typename std::enable_if_t<mp == monitored_property::momentum>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.element_point_probe(_element, _root_rank, _l_x, _l_y, _l_z,
                         [](std::size_t, const state_type &q, const gradient_type &) { return Vector3d{ q.rhou(), q.rhov(), q.rhow() }; }));
        }

        template<monitored_property mp = prop,
            typename std::enable_if_t<mp == monitored_property::total_energy>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.element_point_probe(_element, _root_rank, _l_x, _l_y, _l_z,
                         [](std::size_t, const state_type &q, const gradient_type &) { return q.E(); }));
        }

        template<monitored_property mp = prop,
            typename std::enable_if_t<mp == monitored_property::velocity>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.element_point_probe(_element, _root_rank, _l_x, _l_y, _l_z,
                         [](std::size_t, const state_type &q, const gradient_type &) { const auto inv_rho = 1. / q.rho(); return Vector3d{ q.rhou() * inv_rho, q.rhov() * inv_rho, q.rhow() * inv_rho }; }));
        }

        template<monitored_property mp = prop,
            typename std::enable_if_t<mp == monitored_property::pressure>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.element_point_probe(_element, _root_rank, _l_x, _l_y, _l_z,
                         [](std::size_t, const state_type &q, const gradient_type &, const thermo_type &thermo) { return thermo.pressure(q); }, mesh.thermo()));
        }

        template<monitored_property mp = prop,
            typename std::enable_if_t<mp == monitored_property::temperature>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.element_point_probe(_element, _root_rank, _l_x, _l_y, _l_z,
                         [](std::size_t, const state_type &q, const gradient_type &, const thermo_type &thermo) { return thermo.temperature(q); }, mesh.thermo()));
        }

        template<monitored_property mp = prop,
            typename std::enable_if_t<mp == monitored_property::stress_tensor>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.element_point_probe(_element, _root_rank, _l_x, _l_y, _l_z,
                         [](std::size_t ijk, const state_type &q, const gradient_type &g, const thermo_type &thermo, const element_interface_type *_elem)
                         {
#ifdef _MSC_VER
                             scalar mu;
                             std::tie(mu, std::ignore)
#else
                             const auto [mu, __ignore]
#endif
                                 = _elem->total_viscosity_and_conductivity(ijk, q, g);

                             return compressible_Navier_Stokes::stress_tensor(mu, thermo.second_viscosity(q), g.velocity_gradient(q, thermo));

                         }, mesh.thermo(), _element));

        }

        template<monitored_property mp = prop,
            typename std::enable_if_t<mp == monitored_property::heat_flux>* = nullptr>
        void peek_impl(const Mesh &mesh, scalar t)
        {
            (void)t;
            this->assign(mesh.element_point_probe(_element, _root_rank, _l_x, _l_y, _l_z,
                         [](std::size_t ijk, const state_type &q, const gradient_type &g, const thermo_type &thermo, const element_interface_type *_elem)
                         {
#ifdef _MSC_VER
                             scalar kappa;
                             std::tie(std::ignore, kappa)
#else
                             const auto [__ignore, kappa]
#endif
                                 = _elem->total_viscosity_and_conductivity(ijk, q, g);

                             return kappa * g.temperature_gradient(q, thermo, g.velocity_gradient(q, thermo));

                         }, mesh.thermo(), _element));

        }


        const element_interface_type *_element;
        int _root_rank;
        std::vector<scalar> _l_x;
        std::vector<scalar> _l_y;
        std::vector<scalar> _l_z;
        Vector3d _coordinates;


    };


    //
    // Children registration
    //

    template<class Mesh>
    inline void register_all_monitors()
    {
        //
        // Monitor registration routine: MUST be called (no matter where) before we start creating monitors.
        //

        using factory = typename Monitor_interface<Mesh>::factory;


        // register all volume monitors
#define _REG_VMONITOR(_PROPERTY) static const auto R_##_PROPERTY = \
                                 factory::template register_child<Volume_monitor<Mesh, monitored_property::_PROPERTY>, std::string>(monitored_property::_PROPERTY); \
                                 (void) R_##_PROPERTY;

        _REG_VMONITOR(volume)
        _REG_VMONITOR(state)
        _REG_VMONITOR(kinetic_energy)
#ifdef ENTROPY_STABILITY_ANALYSIS
        // only active for entropy stability analysis
        _REG_VMONITOR(mathematical_entropy_balance)
        _REG_VMONITOR(mathematical_entropy_growth)
        _REG_VMONITOR(mathematical_entropy_destruction)
        _REG_VMONITOR(mathematical_extra_pressure_work)
        _REG_VMONITOR(mathematical_entropy_balance_plus_extra_pressure_work)

#endif


        // register all surface monitors
#define _REG_SMONITOR(_PROPERTY) static const auto R_##_PROPERTY = \
                                 factory::template register_child<Surface_monitor<Mesh, monitored_property::_PROPERTY>, std::string, std::string>(monitored_property::_PROPERTY); \
                                 (void) R_##_PROPERTY;

         _REG_SMONITOR(surface)
         _REG_SMONITOR(mass_flow)
         _REG_SMONITOR(velocity_flow)
         _REG_SMONITOR(force)
         _REG_SMONITOR(pressure_force)
         _REG_SMONITOR(viscous_force)
         _REG_SMONITOR(ib_steady_force)


        // register all point monitors
#define _REG_PMONITOR(_PROPERTY) static const auto R_##_PROPERTY = \
                                 factory::template register_child<Point_monitor<Mesh, monitored_property::_PROPERTY>, std::string, const Vector3d &, const Mesh &>(monitored_property::_PROPERTY); \
                                 (void) R_##_PROPERTY;

        _REG_PMONITOR(density)
        _REG_PMONITOR(momentum)
        _REG_PMONITOR(total_energy)
        _REG_PMONITOR(velocity)
        _REG_PMONITOR(pressure)
        _REG_PMONITOR(temperature)
        _REG_PMONITOR(stress_tensor)
        _REG_PMONITOR(heat_flux)


    // macro cleanup
#undef _REG_VMONITOR
#undef _REG_SMONITOR
#undef _REG_PMONITOR

    }


    //
    // String utility
    //

#define _STR2ENUM(_ENUM, _S) if (str == #_S) return _ENUM::_S;

    inline monitored_property str2monitored_property(const std::string &str) noexcept(false)
    {
        _STR2ENUM(monitored_property, volume)
        _STR2ENUM(monitored_property, state)
        _STR2ENUM(monitored_property, kinetic_energy)
#ifdef ENTROPY_STABILITY_ANALYSIS
        // only active for entropy stability analysis
        _STR2ENUM(monitored_property, mathematical_entropy_balance)
        _STR2ENUM(monitored_property, mathematical_entropy_growth)
        _STR2ENUM(monitored_property, mathematical_entropy_destruction)
        _STR2ENUM(monitored_property, mathematical_extra_pressure_work)
        _STR2ENUM(monitored_property, mathematical_entropy_balance_plus_extra_pressure_work)

#endif

        _STR2ENUM(monitored_property, surface)
        _STR2ENUM(monitored_property, mass_flow)
        _STR2ENUM(monitored_property, velocity_flow)
        _STR2ENUM(monitored_property, force)
        _STR2ENUM(monitored_property, pressure_force)
        _STR2ENUM(monitored_property, viscous_force)
        _STR2ENUM(monitored_property, ib_steady_force)
        
        _STR2ENUM(monitored_property, density)
        _STR2ENUM(monitored_property, momentum)
        _STR2ENUM(monitored_property, total_energy)
        _STR2ENUM(monitored_property, velocity)
        _STR2ENUM(monitored_property, pressure)
        _STR2ENUM(monitored_property, temperature)
        _STR2ENUM(monitored_property, stress_tensor)

        std::runtime_error excp("naiveDG::str2monitored_property: undefined monitored_property.");
        std::cerr << excp.what() << std::endl;
        throw excp;

    }

    // macro cleanup
#undef _STR2ENUM


}


#endif
