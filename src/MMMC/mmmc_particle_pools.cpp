/**
 * @file mmmc_particle_pools.cpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2026-07-10
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "mmmc_particle_pools.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "mmmc_particle_transfer.hpp"
#include "physical_constants.hpp"
#include "unit_conversion.hpp"

namespace uepm::MMMC {
namespace {

mesh::vector3 admc_position_um(const ADMC::device_admc_particle& particle) {
    const auto& position_m = particle.particle.state().position_m;
    return {position_m.x() * units::meter_to_micron,
            position_m.y() * units::meter_to_micron,
            position_m.z() * units::meter_to_micron};
}

PBMC::pbmc_transport_kernel& pbmc_transport_for(ADMC::carrier_type           type,
                                                PBMC::pbmc_transport_kernel& electron_transport,
                                                PBMC::pbmc_transport_kernel& hole_transport) {
    return type == ADMC::carrier_type::electron ? electron_transport : hole_transport;
}

}  // namespace

double equilibrium_pbmc_incident_flux_velocity_m_per_s(const PBMC::pbmc_transport_kernel& transport,
                                                       double temperature_K,
                                                       const mesh::vector3& interface_normal) {
    if (!std::isfinite(temperature_K) || temperature_K <= 0.0) {
        throw std::invalid_argument("MMMC PBMC incident flux requires a positive finite temperature.");
    }
    auto normal = interface_normal;
    normal.re_normalize();
    if (normal.norm_squared() == 0.0) {
        throw std::invalid_argument("MMMC PBMC incident flux requires a non-zero interface normal.");
    }
    const auto& valleys = transport.valleys();
    if (valleys.empty()) {
        throw std::invalid_argument("MMMC PBMC incident flux requires an initialized transport kernel.");
    }

    const double minimum_energy_eV = std::min_element(valleys.begin(), valleys.end(), [](const auto& lhs, const auto& rhs) {
                                         return lhs.energy_offset() < rhs.energy_offset();
                                     })->energy_offset();
    const double kT_eV = constants::k_b_eV * temperature_K;
    double weighted_incident_velocity = 0.0;
    double weight_sum                 = 0.0;
    for (const auto& valley : valleys) {
        const auto normal_valley = valley.to_valley_frame(normal);
        const double inverse_normal_mass =
            (normal_valley.x() * normal_valley.x() + normal_valley.y() * normal_valley.y()) /
                valley.transverse_effective_mass() +
            normal_valley.z() * normal_valley.z() / valley.longitudinal_effective_mass();
        const double sigma_normal_m_per_s = std::sqrt(constants::k_B * temperature_K * inverse_normal_mass);
        const double density_of_states_mass = valley.density_of_states_effective_mass();
        const double weight = static_cast<double>(valley.degeneracy()) *
                              std::pow(density_of_states_mass, 1.5) *
                              std::exp(-(valley.energy_offset() - minimum_energy_eV) / kT_eV);
        weighted_incident_velocity += weight * sigma_normal_m_per_s / std::sqrt(2.0 * constants::pi);
        weight_sum += weight;
    }
    if (!std::isfinite(weight_sum) || weight_sum <= 0.0) {
        throw std::runtime_error("MMMC PBMC incident flux valley weights are invalid.");
    }
    return weighted_incident_velocity / weight_sum;
}

void transfer_counters::reset() noexcept {
    m_pbmc_to_admc = 0;
    m_admc_to_pbmc = 0;
}

std::size_t particle_pools::size() const noexcept { return pbmc_size() + admc_size(); }

std::size_t particle_pools::pbmc_size() const noexcept { return m_pbmc_particles.size(); }

std::size_t particle_pools::admc_size() const noexcept { return m_admc_particles.size(); }

void particle_pools::apply_policy(const bbox_transport_policy& policy,
                                  std::uint64_t                policy_seed,
                                  PBMC::pbmc_transport_kernel& electron_transport,
                                  PBMC::pbmc_transport_kernel& hole_transport,
                                  std::uint64_t                acceptance_epoch,
                                  bool                         filter_crossings,
                                  double                       time_step_s) {
    m_last_transfer_attempt_counters.reset();
    m_last_filter_eligible_counters.reset();
    m_last_rejected_transfer_counters.reset();
    m_last_transfer_counters.reset();
    m_last_transfer_events.clear();

    for (std::size_t i = 0; i < m_pbmc_particles.size();) {
        const auto& particle = *m_pbmc_particles[i];
        if (policy.method_for_particle(particle.state().position, particle.index(), policy_seed) ==
            transport_method::admc) {
            ++m_last_transfer_attempt_counters.m_pbmc_to_admc;
            const double admc_probability = policy.admc_probability_at(particle.state().position);
            if (filter_crossings && admc_probability > 0.0 && admc_probability < 1.0) {
                ++m_last_filter_eligible_counters.m_pbmc_to_admc;
                if (!policy.accepts_conversion(transport_method::pbmc,
                                               particle.state().position,
                                               particle.index(),
                                               policy_seed,
                                               acceptance_epoch)) {
                    ++m_last_rejected_transfer_counters.m_pbmc_to_admc;
                    ++i;
                    continue;
                }
            }
            m_last_transfer_events.push_back({.particle_index = particle.index(),
                                              .particle_type  = particle.type(),
                                              .direction      = transfer_direction::pbmc_to_admc,
                                              .weight         = particle.weight()});
            m_admc_particles.push_back(convert_pbmc_to_admc(particle, particle.index()));
            m_pbmc_particles[i] = std::move(m_pbmc_particles.back());
            m_pbmc_particles.pop_back();
            ++m_last_transfer_counters.m_pbmc_to_admc;
            continue;
        }
        ++i;
    }

    for (std::size_t i = 0; i < m_admc_particles.size();) {
        const auto& particle = m_admc_particles[i];
        const auto position_um = admc_position_um(particle);
        if (policy.method_for_particle(position_um, particle.particle.index(), policy_seed) ==
            transport_method::pbmc) {
            ++m_last_transfer_attempt_counters.m_admc_to_pbmc;
            auto& transport = pbmc_transport_for(particle.particle.type(), electron_transport, hole_transport);
            const auto previous_position_um = mesh::vector3{
                particle.particle.state().previous_position_m.x() * units::meter_to_micron,
                particle.particle.state().previous_position_m.y() * units::meter_to_micron,
                particle.particle.state().previous_position_m.z() * units::meter_to_micron,
            };
            const auto& normal_reference_position =
                policy.m_inside_method == transport_method::pbmc ? previous_position_um : position_um;
            const auto pbmc_inward_normal = policy.pbmc_inward_normal_at(normal_reference_position);
            const double admc_probability = policy.admc_probability_at(position_um);
            if (filter_crossings && admc_probability > 0.0 && admc_probability < 1.0) {
                ++m_last_filter_eligible_counters.m_admc_to_pbmc;
                double acceptance = policy.m_admc_to_pbmc_acceptance;
                if (policy.m_crossing_acceptance_model == crossing_acceptance_model::equilibrium_flux) {
                    const double incident_flux_velocity = equilibrium_pbmc_incident_flux_velocity_m_per_s(
                        transport, particle.particle.state().lattice_temperature_K, pbmc_inward_normal);
                    acceptance = policy.equilibrium_flux_admc_to_pbmc_acceptance(
                        particle.particle.state().diffusion_m2_per_s, time_step_s, incident_flux_velocity);
                }
                if (!policy.accepts_conversion_with_probability(transport_method::admc,
                                                                position_um,
                                                                particle.particle.index(),
                                                                policy_seed,
                                                                acceptance_epoch,
                                                                acceptance)) {
                    ++m_last_rejected_transfer_counters.m_admc_to_pbmc;
                    ++i;
                    continue;
                }
            }
            // For a PBMC-inside box, the source position identifies the face through which the
            // particle entered even if one ADMC step overshot deep into the box. For a
            // PBMC-outside box, the destination position identifies the outward face.
            auto converted = convert_admc_to_pbmc(particle,
                                                  particle.particle.index(),
                                                  transport,
                                                  pbmc_inward_normal);
            m_last_transfer_events.push_back({.particle_index = particle.particle.index(),
                                              .particle_type  = converted.type(),
                                              .direction      = transfer_direction::admc_to_pbmc,
                                              .weight         = particle.weight});
            m_pbmc_particles.push_back(std::make_unique<PBMC::pbmc_particle>(std::move(converted)));
            m_admc_particles[i] = std::move(m_admc_particles.back());
            m_admc_particles.pop_back();
            ++m_last_transfer_counters.m_admc_to_pbmc;
            continue;
        }
        ++i;
    }

    m_total_transfer_counters.m_pbmc_to_admc += m_last_transfer_counters.m_pbmc_to_admc;
    m_total_transfer_counters.m_admc_to_pbmc += m_last_transfer_counters.m_admc_to_pbmc;
}

}  // namespace uepm::MMMC
