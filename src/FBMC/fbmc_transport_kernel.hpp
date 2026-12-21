#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>

#include "electron_phonon.hpp"
#include "keldysh_impactio.hpp"
#include "particle.hpp"

namespace uepm::fbmc {

enum class contact_injection_distribution { maxwellian, velocity_weighted_maxwellian };

struct fbmc_transport_config {
    particle_type           m_particle_type = particle_type::electron;
    double                  m_lattice_temperature_K = 300.0;
    double                  m_max_energy_eV = 10.0;
    double                  m_self_scattering_safety_factor = 1.2;
    bool                    m_enable_impact_ionization = false;
    double                  m_impurity_scattering_rate_s_1 = 0.0;
    KeldyshImpactIonization m_impact_ionization_model{};
    std::uint64_t           m_random_seed = 1234;

    void validate() const;
};

struct fbmc_transport_step_result {
    std::size_t m_real_scattering_events = 0;
    std::size_t m_self_scattering_events = 0;
    std::size_t m_impact_ionization_events = 0;
    std::size_t m_impurity_scattering_events = 0;
    std::vector<vector3> m_impact_ionization_positions{};
};

/** Event-driven full-band transport shared by bulk and device simulations. */
class fbmc_transport_kernel {
 public:
    using electric_field_provider = std::function<vector3(const particle&)>;
    using segment_handler = std::function<bool(particle&, const vector3&)>;

    fbmc_transport_kernel(uepm::mesh_bz::ElectronPhonon* mesh, fbmc_transport_config config);

    void initialize_particle(particle& carrier, double temperature_K);
    void initialize_contact_particle(particle& carrier, const vector3& inward_normal,
                                     contact_injection_distribution distribution);

    /**
     * Advance one carrier for dt. Electric field is in V/m. Particle positions
     * are updated by displacement_scale_per_m (1 for metres, 1e6 for microns).
     */
    fbmc_transport_step_result advance(particle&      carrier,
                                       const vector3& electric_field_V_per_m,
                                       double         dt,
                                       double         displacement_scale_per_m = 1.0) const;

    /** Device variant: refreshes the field and geometry after every subsegment. */
    fbmc_transport_step_result advance_in_device(particle&                       carrier,
                                                 double                          dt,
                                                 double                          displacement_scale_per_m,
                                                 double                          maximum_subsegment_time_s,
                                                 const electric_field_provider&  field_provider,
                                                 const segment_handler&          segment_callback) const;

    void set_velocity_direction_preserving_energy(particle& carrier,
                                                  const vector3& desired_direction,
                                                  std::size_t attempts = 128,
                                                  const vector3& required_inward_normal = {}) const;

    void drift_particle(particle& carrier, const vector3& field_V_per_m, double dt,
                        double displacement_scale_per_m) const;
    void process_collision_candidate(particle& carrier, double candidate_rate_s_1,
                                     fbmc_transport_step_result& result) const;

    double gamma_max() const noexcept { return m_gamma_max_s_1; }
    const fbmc_transport_config& config() const noexcept { return m_config; }

 private:
    uepm::mesh_bz::ElectronPhonon* m_mesh = nullptr;
    fbmc_transport_config          m_config{};
    double                         m_gamma_max_s_1 = 0.0;

    struct contact_proposal {
        std::size_t tetra_index;
        std::size_t band_index;
        double minimum_energy_eV;
    };
    std::vector<contact_proposal> m_contact_proposals;
    std::discrete_distribution<std::size_t> m_contact_proposal_distribution;
    double m_contact_max_speed = 0.0;

    void prepare_contact_proposals();
    void attach_to_bz_tetra(particle& carrier) const;
};

}  // namespace uepm::fbmc
