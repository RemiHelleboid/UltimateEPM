#pragma once
namespace uepm::device_io { class TrajectoryWriter; }

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "bbox.hpp"
#include "boundary_reflection.hpp"
#include "device.hpp"
#include "fbmc_transport_kernel.hpp"
#include "fbmc_device_poisson.hpp"

namespace uepm::device_io { struct ParticleState; class ParticleSink; }

namespace uepm::fbmc {
struct RamoCurrents;
void restore_full_band_particle(particle& carrier, mesh_bz::ElectronPhonon& mesh,
                                fbmc_transport_kernel& transport, const device_io::ParticleState& row);


struct scheduled_fbmc_injection {
    double        m_time_s = 0.0;
    mesh::vector3 m_position_um{};
    particle_type m_particle_type = particle_type::electron;
    double        m_weight = 1.0;
    bool          m_done = false;
};

struct fbmc_contact_injection_source {
    mesh::vector3 m_position_um{};
    mesh::vector3 m_inward_direction{};
    particle_type m_particle_type = particle_type::electron;
    double        m_particles_per_second = 0.0;
    double        m_weight = 1.0;
    double        m_fractional_particle_accumulator = 0.0;
    std::string   m_contact_name{};
    std::optional<std::size_t> m_contact_index{};
};

struct fbmc_current_probe {
    bool       m_enabled = false;
    mesh::bbox m_box_um{};
};

struct options_device_FBMC {
    double        m_lattice_temperature_K = 300.0;
    double        m_time_step_s = 1.0e-15;
    double        m_final_time_s = 1.0e-12;
    double        m_max_energy_eV = 10.0;
    double        m_self_scattering_safety_factor = 1.2;
    double        m_maximum_geometry_subsegment_time_s = 1.0e-16;
    std::size_t   m_max_number_particles = 1000000;
    particle_type m_particle_type = particle_type::electron;
    bool          m_enable_impact_ionization = false;
    bool          m_enable_particle_creation = true;
    double        m_impurity_scattering_rate_s_1 = 0.0;
    KeldyshImpactIonization m_impact_ionization_model{};
    mesh::boundary_reflection_model m_boundary_reflection_model = mesh::boundary_reflection_model::specular;
    std::string   m_transport_material = "Silicon";
    std::uint64_t m_random_seed = 1234;
    std::size_t   m_nb_threads = 1;
    bool          m_keep_particle_history = false;
    double        m_contact_current_window_s = 0.0;
    bool          m_stop_when_empty = true;
    bool          m_stop_when_no_electrons = false;
    std::string   m_ramo_weighting_field_name = "RamoUnitaryPotential_gradient";
    bool          m_enable_ramo_current = false;
    bool          m_use_constant_ramo_weighting_field = false;
    vector3       m_constant_ramo_weighting_field_per_m{0.0, 0.0, 0.0};
    fbmc_current_probe m_current_probe{};
    std::vector<scheduled_fbmc_injection> m_scheduled_injections{};
    std::vector<fbmc_contact_injection_source> m_contact_injection_sources{};
    std::optional<double> m_contact_injection_weight{};
    contact_injection_distribution m_contact_injection_distribution =
        contact_injection_distribution::velocity_weighted_maxwellian;
    double m_device_field_to_V_per_m = 100.0;
    bool    m_use_constant_electric_field = false;
    vector3 m_constant_electric_field_V_per_m{};

    void validate() const;
};

struct device_fbmc_particle {
    particle       m_carrier;
    mesh::element* m_containing_element = nullptr;
    double         m_weight = 1.0;
    bool           m_collected = false;
    std::optional<std::size_t> m_collected_contact_index{};
};

struct device_fbmc_history_sample {
    double      m_time_s = 0.0;
    std::size_t m_electrons = 0;
    std::size_t m_holes = 0;
    double      m_electron_weight = 0.0;
    double      m_hole_weight = 0.0;
    double      m_mean_electron_energy_eV = 0.0;
    double      m_mean_hole_energy_eV = 0.0;
    std::size_t m_cumulative_impact_ionization_events = 0;
    double      m_ramo_electron_current_A = 0.0;
    double      m_ramo_hole_current_A = 0.0;
    double      m_probe_ramo_electron_A = 0.0, m_probe_ramo_hole_A = 0.0;
    std::vector<double> m_collected_contact_currents_A{};
    std::vector<double> m_cumulative_collected_contact_charge_C{};
    std::vector<double> m_injected_contact_currents_A{};
    std::vector<double> m_cumulative_injected_contact_charge_C{};
};

struct device_fbmc_statistics {
    std::size_t              m_real_scattering_events = 0;
    std::size_t              m_self_scattering_events = 0;
    std::size_t              m_impact_ionization_events = 0;
    std::size_t              m_impurity_scattering_events = 0;
    std::size_t              m_reservoir_injected_particles = 0;
    std::vector<std::size_t> m_collected_particles_per_contact;
    std::vector<double>      m_collected_weight_per_contact;
    std::vector<double>      m_cumulative_collected_charge_C;
    std::vector<double>      m_cumulative_collected_electron_charge_C;
    std::vector<std::size_t> m_injected_particles_per_contact;
    std::vector<double>      m_cumulative_injected_charge_C;
};

/** Full-band electron/hole device simulation with optional Poisson coupling. */
class device_fbmc_simulation {
 public:
    void set_trajectories(device_io::TrajectoryWriter* writer) { m_trajectories = writer; }
    device_fbmc_simulation(const device::device&          simulation_device,
                           uepm::mesh_bz::ElectronPhonon* carrier_bz_mesh,
                           const options_device_FBMC&     options = {});
    device_fbmc_simulation(const device::device&          simulation_device,
                           uepm::mesh_bz::ElectronPhonon* electron_bz_mesh,
                           uepm::mesh_bz::ElectronPhonon* hole_bz_mesh,
                           const options_device_FBMC&     options = {});
    ~device_fbmc_simulation();

    void enable_self_consistency(const physics::material_database& materials, fbmc_poisson_config config);

    void add_particle_at_position(const mesh::vector3& position_um, double weight = 1.0);
    void add_particle_at_position(const mesh::vector3& position_um, particle_type type, double weight = 1.0);
    void add_contact_flux_particle(const mesh::vector3& position_um,
                                   const mesh::vector3& inward_direction,
                                   particle_type       type,
                                   double              weight = 1.0,
                                   std::optional<std::size_t> contact_index = std::nullopt);
    std::size_t load_particles_from_state_csv(const std::filesystem::path& filename);
    void export_particles_state_csv(const std::filesystem::path& filename) const;
    void write_particles(device_io::ParticleSink& out) const;

    void advance_particles_one_time_step();
    void run();
    bool can_advance() const;

    std::pair<double, double> compute_ramo_current() const;
    std::pair<double, double> compute_probe_ramo_current() const;
    const device::ContactVoltages& applied_voltages() const { return m_poisson->applied_voltages(); }
    double time_s() const noexcept { return m_time_s; }
    std::size_t iteration() const noexcept { return m_iteration; }
    std::size_t number_of_particles() const noexcept { return m_particles.size(); }
    std::size_t number_of_electrons() const noexcept;
    std::size_t number_of_holes() const noexcept;
    const std::vector<device_fbmc_particle>& particles() const noexcept { return m_particles; }
    const std::vector<device_fbmc_particle>& archived_particles() const noexcept { return m_archived_particles; }
    const device_fbmc_statistics& statistics() const noexcept { return m_statistics; }
    device_fbmc_history_sample current_sample() const;
    const std::vector<device_fbmc_history_sample>& history() const noexcept { return m_history; }
    double gamma_max(particle_type type) const;

 private:
    device_io::TrajectoryWriter* m_trajectories = nullptr;
    device::device                  m_device;
    uepm::mesh_bz::ElectronPhonon* m_electron_bz_mesh = nullptr;
    uepm::mesh_bz::ElectronPhonon* m_hole_bz_mesh = nullptr;
    options_device_FBMC             m_options{};
    std::unique_ptr<fbmc_transport_kernel> m_electron_transport;
    std::unique_ptr<fbmc_transport_kernel> m_hole_transport;
    std::unique_ptr<fbmc_device_poisson> m_poisson;
    std::unique_ptr<device_contact_reservoirs> m_contact_reservoirs;
    std::vector<device_fbmc_particle> m_particles;
    std::vector<device_fbmc_particle> m_archived_particles;
    device_fbmc_statistics          m_statistics{};
    std::vector<device_fbmc_history_sample> m_history;
    double                          m_time_s = 0.0;
    std::size_t                     m_iteration = 0;
    std::size_t                     m_next_particle_index = 0;

    fbmc_transport_kernel& transport_for(particle_type type);
    const fbmc_transport_kernel& transport_for(particle_type type) const;
    uepm::mesh_bz::ElectronPhonon* mesh_for(particle_type type) const;
    vector3 local_electric_field_V_per_m(const device_fbmc_particle& entry) const;
    bool update_device_location(device_fbmc_particle& entry, const mesh::vector3& previous_position);
    void reflect_at_boundary(device_fbmc_particle& entry,
                             const mesh::vector3& previous_position,
                             const mesh::boundary_exit_hit* hit);
    void process_scheduled_injections();
    void process_contact_injections(double dt);
    void update_contact_reservoirs(double duration, bool inject);
    void add_particle(const mesh::vector3& position_um, particle_type type, double weight,
                      const mesh::vector3* inward_normal);
    RamoCurrents ramo_currents() const;
    void record_history_sample();
};

}  // namespace uepm::fbmc
