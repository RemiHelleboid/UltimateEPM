#include "device_defaults.hpp"

namespace uepm::device_io {
namespace {
YAML::Node common_defaults() {
    YAML::Node config;
    config["input"]["device_mesh"]                       = "";
    config["input"]["material_root"]                     = "";
    config["input"]["material"]                          = "Si";
    config["run"]["output_directory"]                    = "";
    config["run"]["threads"]                             = 1;
    config["run"]["seed"]                                = 0;
    config["simulation"]["final_time_s"]                 = 100.0e-12;
    config["simulation"]["temperature_K"]                = 300.0;
    config["poisson"]["enabled"]                         = true;
    config["transport"]["max_energy_eV"]                 = 1.0;
    config["transport"]["gamma_safety_factor"]           = 1.2;
    config["transport"]["gamma_samples"]                 = 1000;
    config["transport"]["impurity_scattering"]           = false;
    config["transport"]["impurity_model"]                = "mobility";
    config["transport"]["impurity_screening"]            = "debye";
    config["contacts"]["voltages_V"]["anode"]            = 0.0;
    config["contacts"]["voltages_V"]["cathode"]          = 0.0;
    config["contacts"]["collecting"]["anode"]            = true;
    config["contacts"]["collecting"]["cathode"]          = true;
    config["contacts"]["ramo_electrode"]                 = "anode";
    config["contacts"]["apply_built_in_potential"]       = true;
    config["contacts"]["built_in_voltage_scale"]         = 1.0;
    config["contact_voltage_schedule"]["enabled"]        = false;
    config["contact_voltage_schedule"]["events"]         = YAML::Node(YAML::NodeType::Sequence);
    config["poisson"]["mixing"]["enabled"]               = false;
    config["poisson"]["mixing"]["old_solution_fraction"] = 0.0;
    config["particles"]["initial_electrons"]             = 0;
    config["particles"]["initial_holes"]                 = 0;
    config["particles"]["initial_position"]["x_um"]      = 0.0;
    config["particles"]["initial_position"]["y_um"]      = 0.0;
    config["particles"]["initial_position"]["z_um"]      = 0.0;
    config["particles"]["initialize_from_doping"]        = true;
    config["particles"]["initial_weight"]                = 1.0;
    config["particles"]["initial_state_file"]            = "";
    config["particles"]["contact_injection_weight"]      = 1.0;
    config["geometry_2d"]["effective_depth_um"]          = 1.0;
    config["scheduled_injection"]["enabled"]             = false;
    config["scheduled_injection"]["time_s"]              = 0.0;
    config["scheduled_injection"]["position"]["x_um"]    = 0.0;
    config["scheduled_injection"]["position"]["y_um"]    = 0.0;
    config["scheduled_injection"]["position"]["z_um"]    = 0.0;
    config["scheduled_injection"]["type"]                = "electron";
    config["scheduled_injection"]["weight"]              = 1.0;
    config["current_probe"]["enabled"]                   = false;
    config["current_probe"]["x_min_um"]                  = 0.0;
    config["current_probe"]["x_max_um"]                  = 0.0;
    config["current_probe"]["y_min_um"]                  = 0.0;
    config["current_probe"]["y_max_um"]                  = 0.0;
    config["current_probe"]["z_min_um"]                  = 0.0;
    config["current_probe"]["z_max_um"]                  = 0.0;
    config["output"]["visualization"] = YAML::Load("{enabled: true, frequency: 1000, format: binary, preset: standard, particles: {enabled: true}, x_cut: false}");
    config["output"]["history"]       = YAML::Load("{enabled: true, frequency: 1, flush_frequency: 100}");
    config["output"]["contact_current_window_s"]             = 0.0;
    config["output"]["trajectories"]["enabled"]              = false;
    config["quench_circuit"]["enabled"]                      = false;
    config["quench_circuit"]["resistance_ohm"]               = 1.0;
    config["quench_circuit"]["capacitance_F"]                = 1.0;
    config["quench_circuit"]["biased_contact"]               = "cathode";
    config["quench_circuit"]["ramo_current_sign"]            = -1.0;
    config["quench_circuit"]["background_ramo_current_A"]    = 0.0;
    config["quench_circuit"]["auto_background_ramo_current"] = false;
    config["avalanche_detection"]["voltage_drop_V"]          = 1.0;
    config["quench_detection"]["high_field_V_per_cm"]        = 1.0e5;
    config["quench_detection"]["quiet_time_s"]               = 1.0e-11;
    return config;
}

YAML::Node admc_defaults() {
    auto config                                      = common_defaults();
    config["run"]["name"]                            = "self_consistent_ADMC";
    config["simulation"]["time_step_s"]              = 1.0e-15;
    config["simulation"]["max_particles"]            = 100000000;
    config["poisson"]["frequency"]                   = 10;
    config["simulation"]["stop_when_no_electrons"]   = false;
    config["transport"]["impact_ionization"]         = false;
    config["transport"]["particle_creation"]         = false;
    config["transport"]["boundary_reflection"]       = "reverse";
    config["output"]["mesh_particle_local_averages"] = true;
    return config;
}

YAML::Node pbmc_defaults() {
    auto config                                                   = common_defaults();
    config["run"]["name"]                                         = "self_consistent_PBMC";
    config["simulation"]["time_step_s"]                           = 5.0e-16;
    config["simulation"]["geometry_subsegment_time_s"]            = 1.0e-16;
    config["simulation"]["max_particles"]                         = 1000000000;
    config["poisson"]["frequency"]                                = 5;
    config["simulation"]["stop_when_no_electrons"]                = true;
    config["transport"]["scattering_mode"]                        = "fixed_step";
    config["transport"]["impact_ionization"]                      = true;
    config["transport"]["particle_creation"]                      = true;
    config["transport"]["boundary_reflection"]                    = "specular";
    config["poisson"]["mode"]                                     = "linear_transient";
    config["poisson"]["nonlinear"]["max_iterations"]              = 30;
    config["poisson"]["nonlinear"]["warmup_steps"]                = 10;
    config["poisson"]["nonlinear"]["relative_residual_tolerance"] = 1.0e-8;
    config["poisson"]["nonlinear"]["potential_tolerance_V"]       = 1.0e-6;
    config["poisson"]["nonlinear"]["maximum_update_V"]            = 0.05;
    config["poisson"]["nonlinear"]["minimum_damping"]             = 1.0 / 1024.0;
    config["poisson"]["nonlinear"]["armijo_coefficient"]          = 1.0e-4;
    config["particles"]["contact_injection_distribution"]         = "velocity_weighted_maxwellian";
    config["output"]["contact_current_window_s"]                  = 1.0e-13;
    config["mmmc"]["box_method"]                                  = "PBMC";
    config["mmmc"]["transport_bbox_um"]["x_min"]                  = 0.0;
    config["mmmc"]["transport_bbox_um"]["x_max"]                  = 1.0;
    config["mmmc"]["transport_bbox_um"]["y_min"]                  = 0.0;
    config["mmmc"]["transport_bbox_um"]["y_max"]                  = 1.0;
    config["mmmc"]["transport_bbox_um"]["z_min"]                  = 0.0;
    config["mmmc"]["transport_bbox_um"]["z_max"]                  = 0.0;
    config["mmmc"]["bbox_buffer_width_um"]                        = 0.0;
    config["mmmc"]["crossing_acceptance"]["mode"]                 = "manual";
    config["mmmc"]["crossing_acceptance"]["pbmc_to_admc"]         = 1.0;
    config["mmmc"]["crossing_acceptance"]["admc_to_pbmc"]         = 1.0;
    return config;
}

YAML::Node fbmc_template() {
    return YAML::Load(R"(input:
  device_mesh: device.msh
  material: Si
  material_root: ""
fbmc:
  bz_mesh: bz.msh
  electron_rates: electron_rates.csv
  hole_rates: hole_rates.csv
  phonon_parameters: remi-2026
  conduction_bands: -1
  valence_bands: -1
  bz_domain: full
  stop_when_empty: true
  impurity_scattering_rate_s_1: 0.0
  material_region: Silicon
  use_constant_field: false
  constant_Ex_V_per_m: 0.0
  constant_Ey_V_per_m: 0.0
  constant_Ez_V_per_m: 0.0
  ramo_current: false
  ramo_weighting_field: RamoUnitaryPotential_gradient
  use_constant_ramo_field: false
  ramo_x_per_m: 0.0
  ramo_y_per_m: 0.0
  ramo_z_per_m: 0.0
run:
  name: frozen_field_FBMC
  output_directory: device_fbmc_output
  threads: 1
  seed: 1234
simulation:
  geometry_subsegment_time_s: 1.0e-16
  final_time_s: 1.0e-12
  time_step_s: 1.0e-15
  temperature_K: 300.0
  max_particles: 1000000
  stop_when_no_electrons: false
transport:
  max_energy_eV: 10.0
  gamma_safety_factor: 1.2
  impact_ionization: true
  particle_creation: true
  impurity_scattering: false
  boundary_reflection: specular
contacts:
  voltages_V: {anode: 0.0, cathode: 0.0}
  ramo_electrode: ""
  apply_built_in_potential: false
  built_in_voltage_scale: 1.0
  collecting:
    anode: true
    cathode: true
contact_voltage_schedule: {enabled: false, events: []}
current_probe:
  enabled: false
  x_min_um: 0.0
  x_max_um: 0.0
  y_min_um: 0.0
  y_max_um: 0.0
  z_min_um: 0.0
  z_max_um: 0.0
particles:
  initial_weight: 1.0
  # contact_injection_weight: 1.0  # Enable doping-based replenishment for self-consistent 2D runs.
  contact_injection_distribution: velocity_weighted_maxwellian
  initialize_from_doping: false
  initial_state_file: ""
  initial_electrons: 1
  initial_holes: 0
  initial_position: {x_um: 0.5, y_um: 0.5, z_um: 0.0}
geometry_2d:
  effective_depth_um: 1.0
poisson:
  mode: linear_transient
  enabled: false
  frequency: 2
  mixing: {enabled: false, old_solution_fraction: 0.0}
scheduled_injection:
  enabled: false
  time_s: 0.0
  position: {x_um: 0.0, y_um: 0.0, z_um: 0.0}
  type: electron
  weight: 1.0
output:
  visualization: {enabled: true, frequency: 1000, format: binary, preset: standard, particles: {enabled: true}, x_cut: false}
  history: {enabled: true, frequency: 1, flush_frequency: 100}
  trajectories: {enabled: false}
  contact_current_window_s: 1.0e-13
)");
}
}  // namespace

// A runnable template supplies sample inputs. A sparse YAML file must never
// acquire example mesh names, contacts or particles from the template.
YAML::Node defaults(Method method) {
    if (method == Method::ADMC) {
        return admc_defaults();
    }
    if (method == Method::PBMC || method == Method::MMMC) {
        auto result = pbmc_defaults();
        if (method == Method::MMMC) {
            result["run"]["name"] = "self_consistent_MMMC";
        }
        return result;
    }

    auto result                    = fbmc_template();
    result["input"]["device_mesh"] = "";
    for (auto key : {"bz_mesh", "electron_rates", "hole_rates"}) {
        result["fbmc"][key] = "";
    }
    result["run"]["output_directory"]        = method == Method::HBMC ? "device_hbmc_output" : "device_fbmc_output";
    result["poisson"]["frequency"]           = 5;
    result["transport"]["impact_ionization"] = false;
    result["contacts"]["collecting"]         = YAML::Node(YAML::NodeType::Map);
    result["contacts"]["voltages_V"]         = YAML::Node(YAML::NodeType::Map);
    result["particles"]["initial_electrons"] = 0;
    result["particles"]["initial_position"]["x_um"] = 0.0;
    result["particles"]["initial_position"]["y_um"] = 0.0;
    return result;
}

void write_template(Method method, const std::filesystem::path& file) {
    auto config              = method == Method::FBMC || method == Method::HBMC ? fbmc_template() : defaults(method);
    config["schema_version"] = 1;
    config["input"]["device_mesh"] = "device.msh";
    if (method == Method::PBMC) {
        config.remove("mmmc");
    }
    if (method == Method::ADMC) {
        config["admc"]["mobility_model"] = "arora-canali";
    }
    if (method == Method::HBMC) {
        config["run"]["name"]             = "frozen_field_HBMC";
        config["run"]["output_directory"] = "device_hbmc_output";
        config["hbmc"]["fbmc_region"]     = YAML::Load("{x_min_um: 0.2, x_max_um: 0.8, y_min_um: 0.0, y_max_um: 1.0}");
    }
    write_config(file, config);
}
}  // namespace uepm::device_io
