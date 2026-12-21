#pragma once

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

class hbmc_device_simulation {
 public:
    hbmc_device_simulation(device::device& device, mesh_bz::ElectronPhonon& bz,
                           PBMC::pbmc_material_model pbmc_material, const hbmc_device_config& config,
                           mesh_bz::ElectronPhonon* hole_bz = nullptr);

    void add_electron(mesh::vector3 position_um);
    void add_hole(mesh::vector3 position_um);
    void enable_self_consistency(const physics::material_database& materials);
    void finalize_electrostatics();
    void advance(double target_time_s);

    const std::vector<hbmc_carrier>& carriers() const { return m_carriers; }
    const std::vector<band_transfer>& transfers() const { return m_transfers; }
    double candidate_rate_s_1() const { return m_candidate_rate_s_1; }
    std::size_t injected_electrons() const { return m_injected_electrons; }
    std::size_t injected_holes() const { return m_injected_holes; }

 private:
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
    std::vector<fbmc::poisson_carrier_charge> m_charge_samples;
    std::mt19937_64 m_rng;
    double m_candidate_rate_s_1 = 0.0;
    double m_time_s = 0.0;
    std::size_t m_active_count = 0;
    std::size_t m_injected_electrons = 0;
    std::size_t m_injected_holes = 0;
    std::vector<hbmc_carrier> m_carriers;
    std::vector<band_transfer> m_transfers;

    PBMC::pbmc_transport_kernel& pbmc_for(fbmc::particle_type type);
    fbmc::fbmc_transport_kernel& fbmc_for(fbmc::particle_type type);
    void add_carrier(mesh::vector3 position_um, fbmc::particle_type type, double weight,
                     const mesh::vector3* inward = nullptr);
    void accumulate_charge(double duration_s);
    void update_poisson(bool final_step);
    mesh::element* transport_element(const mesh::vector3& position_um, mesh::element* cached = nullptr);
    void transfer(hbmc_carrier& carrier, const mesh::vector3& inward, const mesh::vector3& direction);
    bool drift(hbmc_carrier& carrier, double duration_s);
    void collide(hbmc_carrier& carrier);
    void check_energy(const hbmc_carrier& carrier) const;
};

}  // namespace uepm::hbmc
