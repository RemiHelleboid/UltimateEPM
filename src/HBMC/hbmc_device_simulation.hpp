#pragma once
namespace uepm::device_io { class TrajectoryWriter; }

#include "device_history.hpp"

#include <random>
#include <variant>

#include "hbmc_device_config.hpp"
#include "pbmc_transport_kernel.hpp"

namespace uepm::hbmc {

struct carrier_snapshot {
    double time_s;
    mesh::vector3 position_um;
    mesh::vector3 velocity_m_per_s;
    double energy_eV;
    bool full_band;
};

struct hbmc_carrier {
    std::variant<PBMC::pbmc_particle, fbmc::particle> transport_state;
    std::size_t id;
    fbmc::particle_type type;
    double weight;
    mesh::element* element;
    std::size_t last_pbmc_valley;
    std::optional<std::string> collected_contact;
    std::vector<carrier_snapshot> history;

    carrier_snapshot snapshot() const;
};

struct band_transfer {
    std::size_t particle_id;
    double weight;
    carrier_snapshot source;
    carrier_snapshot destination;
    fbmc::particle_type type;
};

struct model_compute_times {
    double pbmc_s = 0.0;
    double fbmc_s = 0.0;
    std::size_t pbmc_particle_operations = 0;
    std::size_t fbmc_particle_operations = 0;

    double pbmc_s_per_particle_operation() const {
        return pbmc_particle_operations > 0 ? pbmc_s / static_cast<double>(pbmc_particle_operations) : 0.0;
    }
    double fbmc_s_per_particle_operation() const {
        return fbmc_particle_operations > 0 ? fbmc_s / static_cast<double>(fbmc_particle_operations) : 0.0;
    }
};

class hbmc_device_simulation {
 public:
    void set_trajectories(device_io::TrajectoryWriter* writer) { m_trajectories = writer; }
    hbmc_device_simulation(device::device& device, mesh_bz::ElectronPhonon& bz,
                           PBMC::pbmc_material_model pbmc_material, const hbmc_device_config& config,
                           mesh_bz::ElectronPhonon* hole_bz = nullptr);

    void add_electron(mesh::vector3 position_um);
    void add_hole(mesh::vector3 position_um);
    std::size_t load_particles_from_state_csv(const std::filesystem::path& filename);
    void enable_self_consistency(const physics::material_database& materials);
    void finalize_electrostatics();
    void advance(double target_time_s);

    const std::vector<hbmc_carrier>& carriers() const { return m_carriers; }
    const std::vector<band_transfer>& transfers() const { return m_transfers; }
    double candidate_rate_s_1() const { return m_candidate_rate_s_1; }
    const auto& contact_charges() const { return m_contact_charges; }
    std::size_t injected_electrons() const { return m_injected_electrons; }
    std::size_t injected_holes() const { return m_injected_holes; }
    std::size_t impact_ionization_events() const { return m_impact_ionization_events; }
    std::size_t active_carriers() const { return m_active_count; }
    const device::ContactVoltages& applied_voltages() const { return m_poisson->applied_voltages(); }
    double time_s() const { return m_time_s; }
    bool has_pending_injections() const;
    model_compute_times compute_times() const {
        return {m_pbmc_compute_time_s, m_fbmc_compute_time_s,
                m_pbmc_particle_operations, m_fbmc_particle_operations};
    }

 private:
    device_io::TrajectoryWriter* m_trajectories = nullptr;
    device::device& m_device;
    mesh_bz::ElectronPhonon& m_bz;
    mesh_bz::ElectronPhonon* m_hole_bz;
    const hbmc_device_config& m_config;
    PBMC::pbmc_transport_kernel m_pbmc;
    fbmc::fbmc_transport_kernel m_fbmc;
    std::optional<PBMC::pbmc_transport_kernel> m_pbmc_holes;
    std::optional<fbmc::fbmc_transport_kernel> m_fbmc_holes;
    std::unique_ptr<fbmc::fbmc_device_poisson> m_poisson;
    std::unique_ptr<fbmc::device_contact_reservoirs> m_reservoirs;
    std::vector<fbmc::scheduled_fbmc_injection> m_scheduled_injections;
    std::vector<fbmc::fbmc_contact_injection_source> m_contact_injection_sources;
    std::vector<fbmc::poisson_carrier_charge> m_charge_samples;
    std::mt19937_64 m_rng;
    double m_candidate_rate_s_1 = 0.0;
    double m_time_s = 0.0;
    std::size_t m_next_particle_id = 0;
    std::size_t m_active_count = 0;
    std::map<std::string, device_io::ContactCharge> m_contact_charges;
    std::vector<std::string> m_contact_names;
    std::size_t m_injected_electrons = 0;
    std::size_t m_injected_holes = 0;
    std::size_t m_impact_ionization_events = 0;
    double m_pbmc_compute_time_s = 0.0;
    double m_fbmc_compute_time_s = 0.0;
    std::size_t m_pbmc_particle_operations = 0;
    std::size_t m_fbmc_particle_operations = 0;
    std::vector<hbmc_carrier> m_carriers;
    std::vector<band_transfer> m_transfers;

    PBMC::pbmc_transport_kernel& pbmc_for(fbmc::particle_type type);
    fbmc::fbmc_transport_kernel& fbmc_for(fbmc::particle_type type);
    void add_carrier(mesh::vector3 position_um, fbmc::particle_type type, double weight,
                     const mesh::vector3* inward = nullptr, bool use_configured_initial_state = true);
    void add_injected_carrier(mesh::vector3 position_um, fbmc::particle_type type, double weight,
                              const mesh::vector3* inward = nullptr);
    void process_scheduled_injections();
    void process_contact_injections(double duration_s);
    void accumulate_charge(double duration_s);
    void update_poisson(bool final_step);
    mesh::element* transport_element(const mesh::vector3& position_um, mesh::element* cached = nullptr);
    void transfer(hbmc_carrier& carrier, const mesh::vector3& inward, const mesh::vector3& direction);
    bool drift(hbmc_carrier& carrier, double duration_s);
    bool collide(hbmc_carrier& carrier);
    void check_energy(const hbmc_carrier& carrier) const;
};

}  // namespace uepm::hbmc
