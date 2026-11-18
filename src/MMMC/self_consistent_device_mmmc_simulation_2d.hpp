/**
 * @file self_consistent_device_mmmc_simulation_2d.hpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2026-07-10
 *
 * @copyright Copyright (c) 2026
 *
 */

#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

#include "admc_transport.hpp"
#include "device_admc_simulation.hpp"
#include "mmmc_particle_pools.hpp"
#include "mmmc_policy.hpp"
#include "pbmc_self_consistent_device_simulation_base.hpp"
#include "poisson_solver_2d.hpp"

namespace uepm::MMMC {

struct options_device_MMMC {
    PBMC::options_device_PBMC m_pbmc{};
    ADMC::options_device_ADMC m_admc{};

    void synchronize_from_pbmc();
    void validate() const;
};

struct options_self_consistent_device_MMMC_2d {
    PBMC::options_self_consistent_device_pbmc_common m_common{};
    bbox_transport_policy                            m_policy{};
    double                                           m_effective_depth_um = 1.0;

    void validate() const;
};

class self_consistent_device_mmmc_simulation_2d : public PBMC::self_consistent_device_pbmc_simulation_base {
 public:
    self_consistent_device_mmmc_simulation_2d(const device::device&                         simulation_device,
                                              const options_device_MMMC&                    simulation_options,
                                              const options_self_consistent_device_MMMC_2d& self_consistent_options,
                                              const physics::material_database&             material_database,
                                              int                                           seed_random_generator = 0);

    self_consistent_device_mmmc_simulation_2d(const device::device&                         simulation_device,
                                              const options_device_MMMC&                    simulation_options,
                                              const options_self_consistent_device_MMMC_2d& self_consistent_options,
                                              const physics::material_database&             material_database,
                                              const mesh::vector3&                          starting_position,
                                              std::size_t                                   number_electrons_start,
                                              std::size_t                                   number_holes_start,
                                              int                                           seed_random_generator = 0);

    void run_self_consistent_transport_simulation();

    [[nodiscard]] std::size_t get_total_number_electrons() const;
    [[nodiscard]] std::size_t get_total_number_holes() const;
    [[nodiscard]] double      get_total_electron_weight() const;
    [[nodiscard]] double      get_total_hole_weight() const;
    [[nodiscard]] std::size_t get_number_pbmc_particles() const noexcept;
    [[nodiscard]] std::size_t get_number_admc_particles() const noexcept;
    [[nodiscard]] std::size_t total_pbmc_to_admc_transfers() const noexcept;
    [[nodiscard]] std::size_t total_admc_to_pbmc_transfers() const noexcept;

    void export_current_mmmc_snapshot() const;
    void export_mmmc_particle_state_csv(const std::string& filename) const;
    void export_all_mmmc_trajectories_as_csv(const std::string& directory) const;
    void export_interface_diagnostics_csv(const std::string& filename) const;

    void reset_element_charges();
    void add_particle_charges_to_elements();
    void recompute_vertex_space_charge_from_element_charges(std::size_t accumulation_steps);

 private:
    struct transfer_counters {
        std::size_t pbmc_to_admc = 0;
        std::size_t admc_to_pbmc = 0;
    };

    struct transfer_memory {
        transfer_direction direction = transfer_direction::pbmc_to_admc;
        std::size_t        iteration = 0;
    };

    struct interface_diagnostic_sample {
        std::size_t iteration                          = 0;
        double      time_s                             = 0.0;
        std::size_t pbmc_particle_count                = 0;
        std::size_t admc_particle_count                = 0;
        double      pbmc_total_weight                  = 0.0;
        double      admc_total_weight                  = 0.0;
        std::size_t pbmc_buffer_particle_count         = 0;
        std::size_t admc_buffer_particle_count         = 0;
        double      pbmc_buffer_weight                 = 0.0;
        double      admc_buffer_weight                 = 0.0;
        std::size_t pbmc_to_admc_attempt_count         = 0;
        std::size_t admc_to_pbmc_attempt_count         = 0;
        std::size_t pbmc_to_admc_filter_eligible_count = 0;
        std::size_t admc_to_pbmc_filter_eligible_count = 0;
        std::size_t pbmc_to_admc_rejected_count        = 0;
        std::size_t admc_to_pbmc_rejected_count        = 0;
        std::size_t pbmc_to_admc_count                 = 0;
        std::size_t admc_to_pbmc_count                 = 0;
        double      pbmc_to_admc_weight                = 0.0;
        double      admc_to_pbmc_weight                = 0.0;
        double      net_weight_rate_per_s              = 0.0;
        double      signed_charge_transfer_current_A   = 0.0;
        std::size_t rapid_recross_count                = 0;
        double      rapid_recross_weight               = 0.0;
        double      mean_rapid_recross_interval_steps  = 0.0;
        std::size_t buffer_exit_count                  = 0;
        double      mean_buffer_residence_steps        = 0.0;
    };

    options_device_MMMC                     m_mmmc_options{};
    options_self_consistent_device_MMMC_2d  m_self_consistent_options{};
    ADMC::admc_transport_kernel             m_admc_transport{};
    std::vector<ADMC::device_admc_particle> m_admc_particles;
    fem::poisson_solver_2d                  m_poisson_solver;
    fem::EigenVector                        m_previous_poisson_solution;
    fem::EigenSparseMatrix                  m_unconstrained_poisson_stiffness;

    std::vector<std::size_t>                    m_list_element_contact;
    std::vector<std::shared_ptr<mesh::element>> m_list_element_contact_ptr;
    std::vector<std::size_t>                    m_list_element_contact_owner_index;
    std::vector<double>                         m_list_element_contact_equilibrium_charge;
    std::vector<mesh::vector3>                  m_list_element_contact_inward_direction;
    std::vector<std::vector<mesh::vector3>>     m_list_element_contact_face_vertices;

    std::minstd_rand                                   m_contact_rng;
    std::mt19937_64                                    m_admc_rng;
    std::uint64_t                                      m_policy_seed = 0;
    std::normal_distribution<double>                   m_standard_normal{0.0, 1.0};
    transfer_counters                                  m_last_transfer_counters{};
    transfer_counters                                  m_last_transfer_attempt_counters{};
    transfer_counters                                  m_last_filter_eligible_counters{};
    transfer_counters                                  m_last_rejected_transfer_counters{};
    transfer_counters                                  m_total_transfer_counters{};
    std::vector<transfer_event>                        m_step_transfer_events{};
    std::vector<interface_diagnostic_sample>           m_interface_diagnostics{};
    std::unordered_map<std::uint64_t, transfer_memory> m_last_transfer_by_particle{};
    std::unordered_map<std::uint64_t, std::size_t>     m_buffer_entry_iteration{};

    void validate_self_consistent_options() const;
    void initialize_contact_elements();
    void initialize_poisson_solver();
    void compute_unitary_potential();
    void initialize_particles_for_self_consistent_run();
    void place_initial_charges_according_to_doping(double particle_weight);
    void update_self_consistent_potential(bool publish_mesh_functions = true);
    void update_nonlinear_self_consistent_potential();

    double scale_integrated_2d_doping_to_carriers(double integrated_doping) const;
    double charge_deposition_factor(std::size_t accumulation_steps) const;
    double current_density_cell_volume_m3(const mesh::element& element) const override;

    void add_charges_at_contacts(std::size_t poisson_frequency);
    void add_missing_contact_charge_to_poisson_reservoir(std::size_t accumulation_steps);
    void apply_transport_policy(bool filter_crossings = true);
    void record_interface_diagnostics(std::size_t completed_iteration, double sample_time_s);
    void advance_mmmc_particles_one_time_step();
    void advance_admc_particles_one_time_step(double dt_s);
    void update_admc_element_and_check_boundary(ADMC::device_admc_particle& particle);
    void remove_collected_admc_particles();
    void export_current_mmmc_particles_as_vtp(const std::string& directory) const;

    [[nodiscard]] ADMC::admc_local_environment local_admc_environment(const ADMC::device_admc_particle& particle) const;
    [[nodiscard]] ADMC::vector3                draw_standard_normal();
    [[nodiscard]] mesh::vector3                to_mesh_position_um(const ADMC::vector3& position_m) const;
    [[nodiscard]] ADMC::vector3                to_admc_position_m(const mesh::vector3& position_um) const;
    [[nodiscard]] PBMC::particle_type          to_pbmc_type(ADMC::carrier_type type) const;

    [[nodiscard]] std::pair<double, double> compute_admc_ramo_current(bool restrict_to_probe = false) const;
    [[nodiscard]] double compute_admc_ramo_current_for_particle(const ADMC::device_admc_particle& particle) const;
    [[nodiscard]] double max_admc_particle_electric_field_V_per_cm() const;
};

}  // namespace uepm::MMMC
