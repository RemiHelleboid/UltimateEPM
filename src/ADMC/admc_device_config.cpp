/**
 * @file admc_device_config.cpp
 * @brief YAML configuration support for self-consistent ADMC device simulation.
 */

#include "admc_device_config.hpp"

#include <fmt/format.h>

#include <algorithm>
#include <stdexcept>
#include <string_view>
#include <utility>

#include "device_values.hpp"

namespace uepm::ADMC {
using device_io::nested_value_at;
using device_io::value_at;

self_consistent_device_admc_run_config load_device_admc_config(const std::filesystem::path&    config_file,
                                                               const std::vector<std::string>& overrides) {
    return parse_admc_device_config(device_io::read_config(device_io::Method::ADMC, config_file, overrides));
}

self_consistent_device_admc_run_config parse_admc_device_config(const YAML::Node& config) {
    self_consistent_device_admc_run_config result;
    result.mesh_file       = value_at<std::string>(config, "input", "device_mesh");
    result.material_root   = value_at<std::string>(config, "input", "material_root");
    result.material_symbol = value_at<std::string>(config, "input", "material");
    result.output_dir      = value_at<std::string>(config, "run", "output_directory");
    result.simulation_name = value_at<std::string>(config, "run", "name");
    result.random_seed     = value_at<std::uint64_t>(config, "run", "seed");
    if (result.mesh_file.empty()) {
        throw std::invalid_argument("input.device_mesh is required.");
    }

    const YAML::Node contacts = config["contacts"]["voltages_V"];
    for (const auto& entry : contacts) {
        result.self_consistent_options_2d.m_common.m_contact_voltages_V.emplace(entry.first.as<std::string>(),
                                                                                entry.second.as<double>());
    }
    const YAML::Node collecting = config["contacts"]["collecting"];
    for (const auto& entry : collecting) {
        if (entry.second.as<bool>()) {
            result.collecting_contacts.push_back(entry.first.as<std::string>());
        }
    }
    const bool frozen_field_mode = !value_at<bool>(config, "poisson", "enabled");
    if (result.collecting_contacts.empty() && !frozen_field_mode) {
        throw std::invalid_argument("At least one contacts.collecting entry must be enabled.");
    }

    auto& device                                 = result.device_options;
    device.m_final_time_s                        = value_at<double>(config, "simulation", "final_time_s");
    device.m_time_step_s                         = value_at<double>(config, "simulation", "time_step_s");
    device.m_lattice_temperature_K               = value_at<double>(config, "simulation", "temperature_K");
    device.m_max_number_particles                = value_at<std::size_t>(config, "simulation", "max_particles");
    device.m_stop_when_no_electrons              = value_at<bool>(config, "simulation", "stop_when_no_electrons");
    device.m_export_time_step                    = nested_value_at<bool>(config, "output", "visualization", "enabled");
    device.m_frequency_export                    = nested_value_at<int>(config, "output", "visualization", "frequency");
    device.m_export_mesh_particle_local_averages = value_at<bool>(config, "output", "mesh_particle_local_averages");
    device.m_boundary_reflection_model =
        mesh::parse_boundary_reflection_model(value_at<std::string>(config, "transport", "boundary_reflection"));
    device.m_enable_scheduled_particle_injection = value_at<bool>(config, "scheduled_injection", "enabled");
    device.m_scheduled_injection_time_s          = value_at<double>(config, "scheduled_injection", "time_s");
    device.m_scheduled_injection_position_um =
        mesh::vector3{nested_value_at<double>(config, "scheduled_injection", "position", "x_um"),
                      nested_value_at<double>(config, "scheduled_injection", "position", "y_um"),
                      nested_value_at<double>(config, "scheduled_injection", "position", "z_um")};
    const auto injection_type = value_at<std::string>(config, "scheduled_injection", "type");
    if (injection_type == "electron" || injection_type == "e") {
        device.m_scheduled_injection_type = carrier_type::electron;
    } else if (injection_type == "hole" || injection_type == "h") {
        device.m_scheduled_injection_type = carrier_type::hole;
    } else {
        throw std::invalid_argument("scheduled_injection.type must be electron/e or hole/h.");
    }
    device.m_scheduled_injection_weight = value_at<double>(config, "scheduled_injection", "weight");
    device.m_current_probe.m_enabled    = value_at<bool>(config, "current_probe", "enabled");
    device.m_current_probe.m_box_um     = mesh::bbox{value_at<double>(config, "current_probe", "x_min_um"),
                                                 value_at<double>(config, "current_probe", "x_max_um"),
                                                 value_at<double>(config, "current_probe", "y_min_um"),
                                                 value_at<double>(config, "current_probe", "y_max_um"),
                                                 value_at<double>(config, "current_probe", "z_min_um"),
                                                 value_at<double>(config, "current_probe", "z_max_um")};

    result.number_electrons_start = value_at<std::size_t>(config, "particles", "initial_electrons");
    result.number_holes_start     = value_at<std::size_t>(config, "particles", "initial_holes");
    result.starting_position_um =
        mesh::vector3{nested_value_at<double>(config, "particles", "initial_position", "x_um"),
                      nested_value_at<double>(config, "particles", "initial_position", "y_um"),
                      nested_value_at<double>(config, "particles", "initial_position", "z_um")};

    auto& common                            = result.self_consistent_options_2d.m_common;
    common.m_frozen_field_mode              = frozen_field_mode;
    common.m_poisson_frequency              = value_at<std::size_t>(config, "poisson", "frequency");
    common.m_ramo_electrode                 = value_at<std::string>(config, "contacts", "ramo_electrode");
    common.m_enable_built_in_potential      = value_at<bool>(config, "contacts", "apply_built_in_potential");
    common.m_built_in_contact_voltage_scale = value_at<double>(config, "contacts", "built_in_voltage_scale");
    common.m_contact_voltage_schedule =
        device_io::parse_contact_voltage_schedule<scheduled_contact_voltage_event>(config);
    common.m_enable_poisson_mixing = nested_value_at<bool>(config, "poisson", "mixing", "enabled");
    common.m_poisson_mixing_old_solution_fraction =
        nested_value_at<double>(config, "poisson", "mixing", "old_solution_fraction");
    common.m_initialize_particles_from_doping  = value_at<bool>(config, "particles", "initialize_from_doping");
    common.m_initial_particle_weight           = value_at<double>(config, "particles", "initial_weight");
    common.m_initial_particle_state_file       = value_at<std::string>(config, "particles", "initial_state_file");
    common.m_contact_injection_particle_weight = value_at<double>(config, "particles", "contact_injection_weight");

    result.self_consistent_options_2d.m_effective_depth_um =
        value_at<double>(config, "geometry_2d", "effective_depth_um");

    result.device_options.validate();
    result.self_consistent_options_2d.validate();
    return result;
}

void write_basic_device_admc_config(const std::filesystem::path& config_file) {
    device_io::write_template(device_io::Method::ADMC, config_file);
}

}  // namespace uepm::ADMC
