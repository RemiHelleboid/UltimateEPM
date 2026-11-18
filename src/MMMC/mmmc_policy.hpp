/**
 * @file mmmc_policy.hpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2026-07-10
 *
 * @copyright Copyright (c) 2026
 *
 */
#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string_view>

#include "bbox.hpp"
#include "vector_mesh.hpp"

namespace uepm::MMMC {

enum class transport_method { pbmc, admc };

enum class transport_policy { bbox, electric_field };

enum class crossing_acceptance_model { manual, equilibrium_flux };

std::string_view transport_method_name(transport_method method) noexcept;
std::string_view crossing_acceptance_model_name(crossing_acceptance_model model) noexcept;

struct bbox_transport_policy {
    mesh::bbox       m_transport_region_um{};
    double           m_buffer_width_um{0.0};
    transport_method m_inside_method{transport_method::pbmc};
    double           m_pbmc_to_admc_acceptance{1.0};
    double           m_admc_to_pbmc_acceptance{1.0};
    crossing_acceptance_model m_crossing_acceptance_model{crossing_acceptance_model::manual};

    void                           validate() const;
    [[nodiscard]] double           admc_probability_at(const mesh::vector3& position_um) const noexcept;
    [[nodiscard]] double           particle_threshold(std::size_t particle_index, std::uint64_t seed) const noexcept;
    [[nodiscard]] double           crossing_acceptance_threshold(std::size_t      particle_index,
                                                                 std::uint64_t    seed,
                                                                 std::uint64_t    epoch,
                                                                 transport_method source_method) const noexcept;
    [[nodiscard]] bool             accepts_conversion(transport_method     source_method,
                                                      const mesh::vector3& position_um,
                                                      std::size_t          particle_index,
                                                      std::uint64_t        seed,
                                                      std::uint64_t        epoch) const noexcept;
    [[nodiscard]] bool             accepts_conversion_with_probability(transport_method     source_method,
                                                                       const mesh::vector3& position_um,
                                                                       std::size_t          particle_index,
                                                                       std::uint64_t        seed,
                                                                       std::uint64_t        epoch,
                                                                       double acceptance) const noexcept;
    [[nodiscard]] double           equilibrium_flux_admc_to_pbmc_acceptance(
        double admc_diffusion_m2_per_s,
        double time_step_s,
        double pbmc_incident_flux_velocity_m_per_s) const;
    [[nodiscard]] transport_method method_for_position(const mesh::vector3& position_um) const;
    [[nodiscard]] transport_method method_for_particle(const mesh::vector3& position_um,
                                                       std::size_t          particle_index,
                                                       std::uint64_t        seed) const noexcept;
    [[nodiscard]] mesh::vector3    pbmc_inward_normal_at(const mesh::vector3& position_um) const noexcept;
    [[nodiscard]] bool             uses_pbmc_at(const mesh::vector3& position_um) const;
};

struct electric_field_transport_policy {
    double m_pbmc_electric_field_threshold_V_per_cm{0.0};

    void validate() const {
        if (!std::isfinite(m_pbmc_electric_field_threshold_V_per_cm)) {
            throw std::invalid_argument("MMMC PBMC electric field threshold must be finite.");
        }
        if (m_pbmc_electric_field_threshold_V_per_cm < 0.0) {
            throw std::invalid_argument("MMMC PBMC electric field threshold must be non-negative.");
        }
    }

    [[nodiscard]] transport_method method_for_electric_field(double electric_field_V_per_cm) const {
        return (electric_field_V_per_cm <= m_pbmc_electric_field_threshold_V_per_cm) ? transport_method::pbmc
                                                                                     : transport_method::admc;
    }

    [[nodiscard]] bool uses_pbmc_at(double electric_field_V_per_cm) const {
        return method_for_electric_field(electric_field_V_per_cm) == transport_method::pbmc;
    }
};

struct mmmc_policy {
    transport_policy                m_transport_policy{transport_policy::bbox};
    bbox_transport_policy           m_bbox_policy{};
    electric_field_transport_policy m_electric_field_policy{};

    void validate() const {
        switch (m_transport_policy) {
            case transport_policy::bbox:
                m_bbox_policy.validate();
                break;
            case transport_policy::electric_field:
                m_electric_field_policy.validate();
                break;
        }
    }
};

}  // namespace uepm::MMMC
