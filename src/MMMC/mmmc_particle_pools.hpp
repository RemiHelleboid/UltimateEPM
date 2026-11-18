/**
 * @file mmmc_particle_pools.hpp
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
#include <vector>

#include "device_admc_simulation.hpp"
#include "mmmc_policy.hpp"
#include "pbmc_particle.hpp"
#include "pbmc_transport_kernel.hpp"

namespace uepm::MMMC {

struct transfer_counters {
    std::size_t m_pbmc_to_admc = 0;
    std::size_t m_admc_to_pbmc = 0;

    void reset() noexcept;
};

enum class transfer_direction { pbmc_to_admc, admc_to_pbmc };

struct transfer_event {
    std::size_t         particle_index = 0;
    PBMC::particle_type particle_type  = PBMC::particle_type::electron;
    transfer_direction  direction      = transfer_direction::pbmc_to_admc;
    double              weight         = 0.0;
};

[[nodiscard]] double equilibrium_pbmc_incident_flux_velocity_m_per_s(
    const PBMC::pbmc_transport_kernel& transport,
    double temperature_K,
    const mesh::vector3& interface_normal);

class particle_pools {
 public:
    std::vector<std::unique_ptr<PBMC::pbmc_particle>> m_pbmc_particles;
    std::vector<ADMC::device_admc_particle>           m_admc_particles;
    transfer_counters                                 m_last_transfer_attempt_counters{};
    transfer_counters                                 m_last_filter_eligible_counters{};
    transfer_counters                                 m_last_rejected_transfer_counters{};
    transfer_counters                                 m_last_transfer_counters{};
    transfer_counters                                 m_total_transfer_counters{};
    std::vector<transfer_event>                       m_last_transfer_events{};

    [[nodiscard]] std::size_t size() const noexcept;
    [[nodiscard]] std::size_t pbmc_size() const noexcept;
    [[nodiscard]] std::size_t admc_size() const noexcept;

    void apply_policy(const bbox_transport_policy& policy,
                      std::uint64_t                policy_seed,
                      PBMC::pbmc_transport_kernel& electron_transport,
                      PBMC::pbmc_transport_kernel& hole_transport,
                      std::uint64_t                acceptance_epoch = 0,
                      bool                         filter_crossings = true,
                      double                       time_step_s = 0.0);
};

}  // namespace uepm::MMMC
