#include "hbmc_device_config.hpp"

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace uepm::hbmc {

bool hbmc_region::contains(const mesh::vector3& p) const {
    return p.x() >= minimum_um.x() && p.x() <= maximum_um.x() &&
           p.y() >= minimum_um.y() && p.y() <= maximum_um.y();
}

void hbmc_device_config::validate() const {
    const auto& options = device.m_options;
    options.validate();
    if (device.m_material_symbol != "Si" ||
        options.m_impurity_scattering_rate_s_1 != 0.0 ||
        options.m_enable_ramo_current || options.m_current_probe.m_enabled) {
        throw std::invalid_argument("HBMC supports silicon phonon transport with collecting contacts and optional Poisson. "
                                    "Impurity scattering and current probes are unsupported.");
    }
    if (device.m_electron_rates_file.empty()) {
        throw std::invalid_argument("HBMC requires fbmc.electron_rates");
    }
    if (options.m_enable_impact_ionization && options.m_enable_particle_creation &&
        device.m_hole_rates_file.empty()) {
        throw std::invalid_argument("HBMC impact-ionization pair creation requires fbmc.hole_rates");
    }
    const bool injects_holes = std::ranges::any_of(options.m_scheduled_injections, [](const auto& injection) {
                                   return injection.m_particle_type == fbmc::particle_type::hole;
                               }) ||
                               std::ranges::any_of(options.m_contact_injection_sources, [](const auto& source) {
                                   return source.m_particle_type == fbmc::particle_type::hole &&
                                          source.m_particles_per_second > 0.0;
                               });
    if ((device.m_initial_holes || !device.m_initial_hole_positions_um.empty() || injects_holes) &&
        device.m_hole_rates_file.empty()) {
        throw std::invalid_argument("HBMC hole transport requires fbmc.hole_rates");
    }
    const auto& lo = fbmc_region.minimum_um;
    const auto& hi = fbmc_region.maximum_um;
    if (!std::isfinite(lo.x()) || !std::isfinite(lo.y()) ||
        !std::isfinite(hi.x()) || !std::isfinite(hi.y()) || !(lo.x() < hi.x() && lo.y() < hi.y())) {
        throw std::invalid_argument("hbmc.fbmc_region requires finite, ordered x and y bounds");
    }
    if (!(device.m_initial_particle_weight > 0.0) || !std::isfinite(device.m_initial_particle_weight)) {
        throw std::invalid_argument("Invalid initial HBMC particle weight or count");
    }
    auto capacity = options.m_max_number_particles;
    for (const auto count : {device.m_initial_electrons, device.m_initial_holes,
                            device.m_initial_electron_positions_um.size(), device.m_initial_hole_positions_um.size()}) {
        if (count > capacity) throw std::invalid_argument("Initial HBMC particle count exceeds simulation.max_particles");
        capacity -= count;
    }
    if (device.m_initialize_from_doping &&
        (!(device.m_effective_depth_um > 0.0) || !std::isfinite(device.m_effective_depth_um))) {
        throw std::invalid_argument("Doping initialization requires a finite, positive geometry_2d.effective_depth_um");
    }
    if (initial_energy_eV && !(*initial_energy_eV > 0.0 && *initial_energy_eV <= options.m_max_energy_eV)) {
        throw std::invalid_argument("hbmc.initial_energy_eV must be positive and within transport.max_energy_eV");
    }
    if (initial_direction && (!(initial_direction->norm() > 0.0) ||
                              !std::isfinite(initial_direction->norm()))) {
        throw std::invalid_argument("hbmc.initial_direction must be finite and nonzero");
    }
}

hbmc_device_config load_hbmc_device_config(const std::filesystem::path& filename) {
    hbmc_device_config config;
    config.device = fbmc::load_fbmc_device_config(filename);
    const auto root = YAML::LoadFile(filename.string());
    const auto hybrid = root["hbmc"];
    if (!hybrid || !hybrid.IsMap() || !hybrid["fbmc_region"] || !hybrid["fbmc_region"].IsMap()) {
        throw std::invalid_argument("hbmc.fbmc_region is required");
    }
    const auto region = hybrid["fbmc_region"];
    config.fbmc_region = {{region["x_min_um"].as<double>(), region["y_min_um"].as<double>(), 0.0},
                          {region["x_max_um"].as<double>(), region["y_max_um"].as<double>(), 0.0}};
    if (hybrid["pbmc_parameters"]) config.pbmc_parameters = hybrid["pbmc_parameters"].as<std::string>();
    if (hybrid["initial_energy_eV"]) config.initial_energy_eV = hybrid["initial_energy_eV"].as<double>();
    if (const auto direction = hybrid["initial_direction"]) {
        config.initial_direction = mesh::vector3{direction["x"].as<double>(0.0),
                                                 direction["y"].as<double>(0.0),
                                                 direction["z"].as<double>(0.0)};
    }
    if (!root["run"] || !root["run"]["output_directory"]) {
        config.device.m_output_directory = (filename.parent_path() / "device_hbmc_output").string();
    }
    config.validate();
    return config;
}

}  // namespace uepm::hbmc
