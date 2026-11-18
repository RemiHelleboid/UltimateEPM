/**
 * @file mmmc_policy.cpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2026-07-10
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "mmmc_policy.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physical_constants.hpp"

namespace uepm::MMMC {
namespace {

std::uint64_t splitmix64(std::uint64_t value) noexcept {
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31U);
}

}  // namespace

std::string_view transport_method_name(transport_method method) noexcept {
    switch (method) {
        case transport_method::pbmc:
            return "PBMC";
        case transport_method::admc:
            return "ADMC";
    }
    return "unknown";
}

std::string_view crossing_acceptance_model_name(crossing_acceptance_model model) noexcept {
    switch (model) {
        case crossing_acceptance_model::manual:
            return "manual";
        case crossing_acceptance_model::equilibrium_flux:
            return "equilibrium_flux";
    }
    return "unknown";
}

void bbox_transport_policy::validate() const {
    if (!std::isfinite(m_transport_region_um.get_x_min()) || !std::isfinite(m_transport_region_um.get_x_max()) ||
        !std::isfinite(m_transport_region_um.get_y_min()) || !std::isfinite(m_transport_region_um.get_y_max()) ||
        !std::isfinite(m_transport_region_um.get_z_min()) || !std::isfinite(m_transport_region_um.get_z_max())) {
        throw std::invalid_argument("MMMC transport bbox coordinates must be finite.");
    }
    if (!m_transport_region_um.check_order()) {
        throw std::invalid_argument("MMMC transport bbox min/max coordinates are not ordered.");
    }
    if (!std::isfinite(m_buffer_width_um) || m_buffer_width_um < 0.0) {
        throw std::invalid_argument("MMMC transport bbox buffer width must be finite and non-negative.");
    }
    const auto validate_acceptance = [](double value, const char* name) {
        if (!std::isfinite(value) || value < 0.0 || value > 1.0) {
            throw std::invalid_argument(std::string("MMMC ") + name + " must be finite and in [0, 1].");
        }
    };
    validate_acceptance(m_pbmc_to_admc_acceptance, "PBMC-to-ADMC crossing acceptance");
    validate_acceptance(m_admc_to_pbmc_acceptance, "ADMC-to-PBMC crossing acceptance");
}

double bbox_transport_policy::admc_probability_at(const mesh::vector3& position_um) const noexcept {
    const bool admc_inside = m_inside_method == transport_method::admc;
    if (!std::isfinite(position_um.x()) || !std::isfinite(position_um.y()) || !std::isfinite(position_um.z())) {
        return admc_inside ? 0.0 : 1.0;
    }
    if (m_transport_region_um.is_inside(position_um)) {
        return admc_inside ? 1.0 : 0.0;
    }
    if (m_buffer_width_um <= 0.0) {
        return admc_inside ? 0.0 : 1.0;
    }

    const std::array<double, 6> distances_outside{
        m_transport_region_um.get_x_min() - position_um.x(),
        position_um.x() - m_transport_region_um.get_x_max(),
        m_transport_region_um.get_y_min() - position_um.y(),
        position_um.y() - m_transport_region_um.get_y_max(),
        m_transport_region_um.get_z_min() - position_um.z(),
        position_um.z() - m_transport_region_um.get_z_max(),
    };
    const double distance_into_buffer_um =
        std::max(0.0, *std::max_element(distances_outside.begin(), distances_outside.end()));
    const double buffer_coordinate = std::clamp(distance_into_buffer_um / m_buffer_width_um, 0.0, 1.0);
    // Proba : d^2 * (3 - 2d) with d in [0,1] to have a smooth transition from 0 to 1 (Pour avoir
    // une transition douce de 0 à 1, C1 en gros )
    const double pbmc_box_admc_probability = buffer_coordinate * buffer_coordinate * (3.0 - 2.0 * buffer_coordinate);
    return admc_inside ? 1.0 - pbmc_box_admc_probability : pbmc_box_admc_probability;
}

double bbox_transport_policy::particle_threshold(std::size_t particle_index, std::uint64_t seed) const noexcept {
    const std::uint64_t mixed            = splitmix64(static_cast<std::uint64_t>(particle_index) ^ splitmix64(seed));
    constexpr double    inverse_2_pow_53 = 1.0 / 9007199254740992.0;
    return (static_cast<double>(mixed >> 11U) + 0.5) * inverse_2_pow_53;
}

double bbox_transport_policy::crossing_acceptance_threshold(std::size_t      particle_index,
                                                            std::uint64_t    seed,
                                                            std::uint64_t    epoch,
                                                            transport_method source_method) const noexcept {
    constexpr std::uint64_t pbmc_salt      = 0x6a09e667f3bcc909ULL;
    constexpr std::uint64_t admc_salt      = 0xbb67ae8584caa73bULL;
    const std::uint64_t     direction_salt = source_method == transport_method::pbmc ? pbmc_salt : admc_salt;
    const std::uint64_t     mixed =
        splitmix64(static_cast<std::uint64_t>(particle_index) ^ splitmix64(seed) ^ splitmix64(epoch) ^ direction_salt);
    constexpr double inverse_2_pow_53 = 1.0 / 9007199254740992.0;
    return (static_cast<double>(mixed >> 11U) + 0.5) * inverse_2_pow_53;
}

bool bbox_transport_policy::accepts_conversion(transport_method     source_method,
                                               const mesh::vector3& position_um,
                                               std::size_t          particle_index,
                                               std::uint64_t        seed,
                                               std::uint64_t        epoch) const noexcept {
    const double admc_probability = admc_probability_at(position_um);
    // A pure region has strict ownership. Acceptance only filters conversions in
    // the overlap buffer, where both transport descriptions are permitted.
    if (admc_probability <= 0.0 || admc_probability >= 1.0) {
        return true;
    }
    const double acceptance =
        source_method == transport_method::pbmc ? m_pbmc_to_admc_acceptance : m_admc_to_pbmc_acceptance;
    return accepts_conversion_with_probability(
        source_method, position_um, particle_index, seed, epoch, acceptance);
}

bool bbox_transport_policy::accepts_conversion_with_probability(transport_method     source_method,
                                                                const mesh::vector3& position_um,
                                                                std::size_t          particle_index,
                                                                std::uint64_t        seed,
                                                                std::uint64_t        epoch,
                                                                double acceptance) const noexcept {
    const double admc_probability = admc_probability_at(position_um);
    if (admc_probability <= 0.0 || admc_probability >= 1.0) {
        return true;
    }
    if (acceptance <= 0.0) {
        return false;
    }
    if (acceptance >= 1.0) {
        return true;
    }
    return crossing_acceptance_threshold(particle_index, seed, epoch, source_method) < acceptance;
}

double bbox_transport_policy::equilibrium_flux_admc_to_pbmc_acceptance(
    double admc_diffusion_m2_per_s,
    double time_step_s,
    double pbmc_incident_flux_velocity_m_per_s) const {
    if (!std::isfinite(admc_diffusion_m2_per_s) || admc_diffusion_m2_per_s <= 0.0) {
        throw std::invalid_argument("MMMC automatic flux matching requires positive finite ADMC diffusion.");
    }
    if (!std::isfinite(time_step_s) || time_step_s <= 0.0) {
        throw std::invalid_argument("MMMC automatic flux matching requires a positive finite timestep.");
    }
    if (!std::isfinite(pbmc_incident_flux_velocity_m_per_s) || pbmc_incident_flux_velocity_m_per_s < 0.0) {
        throw std::invalid_argument("MMMC automatic flux matching requires a finite non-negative PBMC incident flux velocity.");
    }
    const double admc_trial_flux_velocity_m_per_s =
        std::sqrt(admc_diffusion_m2_per_s / (constants::pi * time_step_s));
    return std::clamp(m_pbmc_to_admc_acceptance * pbmc_incident_flux_velocity_m_per_s /
                          admc_trial_flux_velocity_m_per_s,
                      0.0,
                      1.0);
}

transport_method bbox_transport_policy::method_for_position(const mesh::vector3& position_um) const {
    if (m_transport_region_um.is_inside(position_um)) {
        return m_inside_method;
    }
    return m_inside_method == transport_method::pbmc ? transport_method::admc : transport_method::pbmc;
}

transport_method bbox_transport_policy::method_for_particle(const mesh::vector3& position_um,
                                                            std::size_t          particle_index,
                                                            std::uint64_t        seed) const noexcept {
    const double admc_probability = admc_probability_at(position_um);
    if (admc_probability <= 0.0) {
        return transport_method::pbmc;
    }
    if (admc_probability >= 1.0) {
        return transport_method::admc;
    }
    return admc_probability >= particle_threshold(particle_index, seed) ? transport_method::admc
                                                                        : transport_method::pbmc;
}

mesh::vector3 bbox_transport_policy::pbmc_inward_normal_at(const mesh::vector3& position_um) const noexcept {
    const double x_min = m_transport_region_um.get_x_min();
    const double x_max = m_transport_region_um.get_x_max();
    const double y_min = m_transport_region_um.get_y_min();
    const double y_max = m_transport_region_um.get_y_max();

    mesh::vector3 normal_toward_box{};
    const double  outside_x_min            = x_min - position_um.x();
    const double  outside_x_max            = position_um.x() - x_max;
    const double  outside_y_min            = y_min - position_um.y();
    const double  outside_y_max            = position_um.y() - y_max;
    const double  maximum_outside_distance = std::max({outside_x_min, outside_x_max, outside_y_min, outside_y_max});

    if (maximum_outside_distance > 0.0) {
        if (maximum_outside_distance == outside_x_min) {
            normal_toward_box = {1.0, 0.0, 0.0};
        } else if (maximum_outside_distance == outside_x_max) {
            normal_toward_box = {-1.0, 0.0, 0.0};
        } else if (maximum_outside_distance == outside_y_min) {
            normal_toward_box = {0.0, 1.0, 0.0};
        } else {
            normal_toward_box = {0.0, -1.0, 0.0};
        }
    } else {
        const std::array<double, 4> distances_to_face{
            position_um.x() - x_min,
            x_max - position_um.x(),
            position_um.y() - y_min,
            y_max - position_um.y(),
        };
        const auto nearest_face = std::min_element(distances_to_face.begin(), distances_to_face.end());
        switch (std::distance(distances_to_face.begin(), nearest_face)) {
            case 0:
                normal_toward_box = {1.0, 0.0, 0.0};
                break;
            case 1:
                normal_toward_box = {-1.0, 0.0, 0.0};
                break;
            case 2:
                normal_toward_box = {0.0, 1.0, 0.0};
                break;
            default:
                normal_toward_box = {0.0, -1.0, 0.0};
                break;
        }
    }

    return m_inside_method == transport_method::pbmc ? normal_toward_box : -1.0 * normal_toward_box;
}

bool bbox_transport_policy::uses_pbmc_at(const mesh::vector3& position_um) const {
    return method_for_position(position_um) == transport_method::pbmc;
}

}  // namespace uepm::MMMC
