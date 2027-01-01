/**
 * @file pbmc_device_config.cpp
 * @brief YAML configuration support for the self-consistent PBMC device runner.
 */

#include "pbmc_device_config.hpp"

#include <fmt/format.h>

#include <algorithm>
#include <stdexcept>
#include <string_view>
#include <utility>

#include "device_values.hpp"
#include "pbmc_device_setup.hpp"

namespace uepm::PBMC {
using device_io::nested_value_at;
using device_io::value_at;

self_consistent_device_pbmc_run_config load_device_pbmc_config(const std::filesystem::path&    config_file,
                                                               const std::vector<std::string>& overrides) {
    return parse_pbmc_device_config(device_io::read_config(device_io::Method::PBMC, config_file, overrides));
}

self_consistent_device_pbmc_run_config parse_pbmc_device_config(const YAML::Node& config) {
    self_consistent_device_pbmc_run_config result;
    result.mesh_file                     = value_at<std::string>(config, "input", "device_mesh");
    result.material_root                 = value_at<std::string>(config, "input", "material_root");
    result.material_symbol               = value_at<std::string>(config, "input", "material");
    result.output_dir                    = value_at<std::string>(config, "run", "output_directory");
    result.simulation_name               = value_at<std::string>(config, "run", "name");
    result.seed_random_generator         = value_at<int>(config, "run", "seed");
    const YAML::Node collecting_contacts = config["contacts"]["collecting"];
    for (const auto& entry : collecting_contacts) {
        if (entry.second.as<bool>()) {
            result.collecting_contacts.push_back(entry.first.as<std::string>());
        }
    }
    const bool frozen_field_mode = !value_at<bool>(config, "poisson", "enabled");
    if (result.collecting_contacts.empty() && !frozen_field_mode) {
        throw std::invalid_argument("At least one contacts.collecting entry must be enabled.");
    }

    if (result.mesh_file.empty()) {
        throw std::invalid_argument("input.device_mesh is required.");
    }

    auto& device                        = result.device_options;
    device.m_t_max                      = value_at<double>(config, "simulation", "final_time_s");
    device.m_time_step                  = value_at<double>(config, "simulation", "time_step_s");
    device.m_geometry_subsegment_time_s = value_at<double>(config, "simulation", "geometry_subsegment_time_s");
    device.m_lattice_temperature        = value_at<double>(config, "simulation", "temperature_K");
    device.m_max_number_particle        = value_at<std::size_t>(config, "simulation", "max_particles");
    device.m_stop_simu_when_no_electron_remaining = value_at<bool>(config, "simulation", "stop_when_no_electrons");
    device.m_nb_threads                           = value_at<int>(config, "run", "threads");
    device.m_max_energy_eV                        = value_at<double>(config, "transport", "max_energy_eV");
    device.m_self_scattering_safety_factor        = value_at<double>(config, "transport", "gamma_safety_factor");
    device.m_gamma_max_energy_samples             = value_at<std::size_t>(config, "transport", "gamma_samples");
    const auto scattering_mode                    = value_at<std::string>(config, "transport", "scattering_mode");
    if (scattering_mode != "fixed_step" && scattering_mode != "event_driven") {
        throw std::invalid_argument("transport.scattering_mode must be fixed_step or event_driven");
    }
    device.m_event_driven_scattering     = scattering_mode == "event_driven";
    device.m_activate_impact_ionization  = value_at<bool>(config, "transport", "impact_ionization");
    device.m_particle_creation_activated = value_at<bool>(config, "transport", "particle_creation");
    device.m_enable_impurity_scattering  = value_at<bool>(config, "transport", "impurity_scattering");
    device.m_impurity_scattering_model =
        parse_impurity_model(value_at<std::string>(config, "transport", "impurity_model"));
    device.m_impurity_screening_model =
        parse_impurity_screening_model(value_at<std::string>(config, "transport", "impurity_screening"));
    device.m_boundary_reflection_model =
        mesh::parse_boundary_reflection_model(value_at<std::string>(config, "transport", "boundary_reflection"));
    device.m_export_time_step            = nested_value_at<bool>(config, "output", "visualization", "enabled");
    device.m_frequency_export_trajectory = nested_value_at<int>(config, "output", "visualization", "frequency");
    device.m_contact_current_window_s    = value_at<double>(config, "output", "contact_current_window_s");

    device.m_enable_scheduled_particle_injection = value_at<bool>(config, "scheduled_injection", "enabled");
    auto& injection                              = device.m_scheduled_particle_injection;
    injection.m_time_s                           = value_at<double>(config, "scheduled_injection", "time_s");
    injection.m_position_um = mesh::vector3{nested_value_at<double>(config, "scheduled_injection", "position", "x_um"),
                                            nested_value_at<double>(config, "scheduled_injection", "position", "y_um"),
                                            nested_value_at<double>(config, "scheduled_injection", "position", "z_um")};
    injection.m_particle_type = parse_particle_type(value_at<std::string>(config, "scheduled_injection", "type"));
    injection.m_weight        = value_at<double>(config, "scheduled_injection", "weight");

    device.m_current_probe.m_enabled = value_at<bool>(config, "current_probe", "enabled");
    device.m_current_probe.m_box_um  = mesh::bbox{value_at<double>(config, "current_probe", "x_min_um"),
                                                 value_at<double>(config, "current_probe", "x_max_um"),
                                                 value_at<double>(config, "current_probe", "y_min_um"),
                                                 value_at<double>(config, "current_probe", "y_max_um"),
                                                 value_at<double>(config, "current_probe", "z_min_um"),
                                                 value_at<double>(config, "current_probe", "z_max_um")};

    result.starting_position = mesh::vector3{nested_value_at<double>(config, "particles", "initial_position", "x_um"),
                                             nested_value_at<double>(config, "particles", "initial_position", "y_um"),
                                             nested_value_at<double>(config, "particles", "initial_position", "z_um")};
    result.number_electrons_start = value_at<std::size_t>(config, "particles", "initial_electrons");
    result.number_holes_start     = value_at<std::size_t>(config, "particles", "initial_holes");

    options_self_consistent_device_pbmc_common common;
    common.m_poisson_frequency     = value_at<std::size_t>(config, "poisson", "frequency");
    common.m_frozen_field_mode     = frozen_field_mode;
    const std::string poisson_mode = value_at<std::string>(config, "poisson", "mode");
    if (poisson_mode == "linear_transient") {
        common.m_nonlinear_steady_state_poisson = false;
    } else if (poisson_mode == "nonlinear_steady_state") {
        common.m_nonlinear_steady_state_poisson = true;
    } else {
        throw std::invalid_argument("poisson.mode must be 'linear_transient' or 'nonlinear_steady_state'.");
    }
    auto& nonlinear = common.m_nonlinear_poisson_options;
    common.m_nonlinear_poisson_warmup_steps =
        nested_value_at<std::size_t>(config, "poisson", "nonlinear", "warmup_steps");
    nonlinear.max_iterations = nested_value_at<std::size_t>(config, "poisson", "nonlinear", "max_iterations");
    nonlinear.relative_residual_tolerance =
        nested_value_at<double>(config, "poisson", "nonlinear", "relative_residual_tolerance");
    nonlinear.potential_tolerance_V = nested_value_at<double>(config, "poisson", "nonlinear", "potential_tolerance_V");
    nonlinear.maximum_update_V      = nested_value_at<double>(config, "poisson", "nonlinear", "maximum_update_V");
    nonlinear.minimum_damping       = nested_value_at<double>(config, "poisson", "nonlinear", "minimum_damping");
    nonlinear.armijo_coefficient    = nested_value_at<double>(config, "poisson", "nonlinear", "armijo_coefficient");
    for (const auto& entry : config["contacts"]["voltages_V"]) {
        common.m_contact_voltages_V.emplace(entry.first.as<std::string>(), entry.second.as<double>());
    }
    common.m_ramo_electrode = value_at<std::string>(config, "contacts", "ramo_electrode");
    for (const auto& contact_name : result.collecting_contacts) {
        if (!common.m_contact_voltages_V.contains(contact_name)) {
            throw std::invalid_argument("Collecting contact '" + contact_name +
                                        "' is not present in contacts.voltages_V.");
        }
    }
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
    common.m_contact_injection_distribution    = parse_contact_injection_distribution(
        value_at<std::string>(config, "particles", "contact_injection_distribution"));
    common.m_passive_quench_circuit.m_enabled        = value_at<bool>(config, "quench_circuit", "enabled");
    common.m_passive_quench_circuit.m_resistance_ohm = value_at<double>(config, "quench_circuit", "resistance_ohm");
    common.m_passive_quench_circuit.m_capacitance_F  = value_at<double>(config, "quench_circuit", "capacitance_F");
    common.m_quench_biased_contact               = value_at<std::string>(config, "quench_circuit", "biased_contact");
    common.m_ramo_current_to_quench_current_sign = value_at<double>(config, "quench_circuit", "ramo_current_sign");
    common.m_background_ramo_current_A    = value_at<double>(config, "quench_circuit", "background_ramo_current_A");
    common.m_auto_background_ramo_current = value_at<bool>(config, "quench_circuit", "auto_background_ramo_current");
    common.m_avalanche_voltage_drop_threshold_V   = value_at<double>(config, "avalanche_detection", "voltage_drop_V");
    common.m_quench_high_field_threshold_V_per_cm = value_at<double>(config, "quench_detection", "high_field_V_per_cm");
    common.m_quench_quiet_time_s                  = value_at<double>(config, "quench_detection", "quiet_time_s");

    double biased_voltage = 0.0;
    if (common.m_passive_quench_circuit.m_enabled) {
        const auto biased_contact_it = common.m_contact_voltages_V.find(common.m_quench_biased_contact);
        if (biased_contact_it == common.m_contact_voltages_V.end()) {
            throw std::invalid_argument("quench_circuit.biased_contact must name a configured contact.");
        }
        biased_voltage = biased_contact_it->second;
    }
    common.m_passive_quench_circuit.m_bias_voltage_V           = biased_voltage;
    common.m_passive_quench_circuit.m_initial_device_voltage_V = biased_voltage;

    result.self_consistent_options_2d.m_common = common;
    result.self_consistent_options_2d.m_effective_depth_um =
        value_at<double>(config, "geometry_2d", "effective_depth_um");
    result.self_consistent_options_3d.m_common = common;

    device.validate();
    common.validate();
    const double poisson_batch_duration_s = device.m_time_step * static_cast<double>(common.m_poisson_frequency);
    if (device.m_contact_current_window_s > 0.0 && device.m_contact_current_window_s < poisson_batch_duration_s) {
        throw std::invalid_argument(
            "output.contact_current_window_s must be zero or span at least one complete Poisson batch.");
    }
    return result;
}

void write_basic_device_pbmc_config(const std::filesystem::path& config_file) {
    device_io::write_template(device_io::Method::PBMC, config_file);
}

}  // namespace uepm::PBMC
