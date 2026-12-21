#include "fbmc_device_runner.hpp"

#include <yaml-cpp/yaml.h>

#include <fstream>
#include <stdexcept>

namespace uepm::fbmc {
namespace {

template <typename T>
T read(const YAML::Node& node, const char* key, const T& fallback) {
    return node && node[key] ? node[key].as<T>() : fallback;
}

template <typename T>
T read_with_legacy(const YAML::Node& node, const char* key,
                   const YAML::Node& legacy, const char* legacy_key, const T& fallback) {
    return node && node[key] ? node[key].as<T>() : read(legacy, legacy_key, fallback);
}

mesh::vector3 read_position(const YAML::Node& node) {
    return {read(node, "x_um", 0.0), read(node, "y_um", 0.0), read(node, "z_um", 0.0)};
}

particle_type read_type(const std::string& value) {
    if (value == "electron" || value == "e") return particle_type::electron;
    if (value == "hole" || value == "h") return particle_type::hole;
    throw std::invalid_argument("FBMC injection type must be electron or hole");
}

std::string resolve(const std::filesystem::path& config, const std::string& value) {
    if (value.empty()) return value;
    const std::filesystem::path path(value);
    return path.is_absolute() ? path.lexically_normal().string()
                              : (config.parent_path() / path).lexically_normal().string();
}

}  // namespace

fbmc_device_run_config load_fbmc_device_config(const std::filesystem::path& filename) {
    const YAML::Node root = YAML::LoadFile(filename.string());
    fbmc_device_run_config config;
    const auto input = root["input"];
    const auto fbmc = root["fbmc"];
    config.m_device_mesh_file = resolve(filename, read(input, "device_mesh", std::string{}));
    config.m_bz_mesh_file =
        resolve(filename, read_with_legacy(fbmc, "bz_mesh", input, "bz_mesh", std::string{}));
    config.m_electron_rates_file =
        resolve(filename, read_with_legacy(fbmc, "electron_rates", input, "electron_rates", std::string{}));
    config.m_hole_rates_file =
        resolve(filename, read_with_legacy(fbmc, "hole_rates", input, "hole_rates", std::string{}));
    config.m_material_symbol = read(input, "material", std::string{"Si"});
    config.m_material_root = resolve(filename, read(input, "material_root", std::string{}));
    config.m_phonon_parameter_set =
        read_with_legacy(fbmc, "phonon_parameters", input, "phonon_parameters", std::string{"remi-2026"});
    config.m_conduction_bands = read_with_legacy(fbmc, "conduction_bands", input, "conduction_bands", -1);
    config.m_valence_bands = read_with_legacy(fbmc, "valence_bands", input, "valence_bands", -1);
    const auto domain = read_with_legacy(fbmc, "bz_domain", input, "bz_domain", std::string{"full"});
    config.m_bz_domain_mode = domain == "octant" ? mesh_bz::BZDomainMode::positive_octant : mesh_bz::BZDomainMode::full;

    const auto run = root["run"];
    config.m_name = read(run, "name", config.m_name);
    const auto output_directory = read(run, "output_directory", std::string{});
    config.m_output_directory = resolve(filename, output_directory.empty() ? "device_fbmc_output" : output_directory);
    config.m_options.m_nb_threads = read(run, "threads", std::size_t{1});
    config.m_options.m_random_seed = read(run, "seed", std::uint64_t{1234});
    const auto output = root["output"];
    config.m_export_frequency = read_with_legacy(
        output, "export_frequency", run, "export_frequency",
        read(output, "export_time_steps", static_cast<bool>(fbmc)) ? std::size_t{1000} : std::size_t{0});
    config.m_export_time_steps = read(output, "export_time_steps", true);

    const auto simulation = root["simulation"];
    config.m_frozen_field_mode = read(simulation, "frozen_field_mode", true);
    config.m_options.m_final_time_s = read(simulation, "final_time_s", 1.0e-12);
    config.m_options.m_time_step_s = read(simulation, "time_step_s", 1.0e-15);
    config.m_options.m_maximum_geometry_subsegment_time_s =
        read_with_legacy(fbmc, "geometry_subsegment_time_s", simulation, "geometry_subsegment_time_s", 1.0e-16);
    config.m_options.m_lattice_temperature_K = read(simulation, "temperature_K", 300.0);
    config.m_options.m_max_number_particles = read(simulation, "max_particles", std::size_t{1000000});
    config.m_options.m_stop_when_empty = read_with_legacy(fbmc, "stop_when_empty", simulation, "stop_when_empty", true);
    config.m_options.m_stop_when_no_electrons = read(simulation, "stop_when_no_electrons", false);

    const auto transport = root["transport"];
    config.m_options.m_max_energy_eV = read(transport, "max_energy_eV", 10.0);
    config.m_options.m_self_scattering_safety_factor = read(transport, "gamma_safety_factor", 1.2);
    config.m_options.m_enable_impact_ionization = read(transport, "impact_ionization", false);
    config.m_options.m_enable_particle_creation = read(transport, "particle_creation", true);
    const auto impurity_rate =
        read_with_legacy(fbmc, "impurity_scattering_rate_s_1", transport, "impurity_scattering_rate_s_1", 0.0);
    if (read(transport, "impurity_scattering", impurity_rate != 0.0)) {
        if (!(impurity_rate > 0.0)) {
            throw std::invalid_argument("FBMC impurity scattering requires fbmc.impurity_scattering_rate_s_1 > 0");
        }
        config.m_options.m_impurity_scattering_rate_s_1 = impurity_rate;
    }
    config.m_options.m_transport_material =
        read_with_legacy(fbmc, "material_region", transport, "material_region", std::string{"Silicon"});
    config.m_options.m_boundary_reflection_model =
        mesh::parse_boundary_reflection_model(read(transport, "boundary_reflection", std::string{"specular"}));
    config.m_options.m_use_constant_electric_field =
        read_with_legacy(fbmc, "use_constant_field", transport, "use_constant_field", false);
    config.m_options.m_constant_electric_field_V_per_m =
        {read_with_legacy(fbmc, "constant_Ex_V_per_m", transport, "constant_Ex_V_per_m", 0.0),
         read_with_legacy(fbmc, "constant_Ey_V_per_m", transport, "constant_Ey_V_per_m", 0.0),
         read_with_legacy(fbmc, "constant_Ez_V_per_m", transport, "constant_Ez_V_per_m", 0.0)};

    const auto contacts = root["contacts"];
    if (contacts && contacts["collecting"]) {
        const auto collecting = contacts["collecting"];
        if (collecting.IsMap()) {
            for (const auto& entry : collecting) {
                if (entry.second.as<bool>()) config.m_collecting_contacts.push_back(entry.first.as<std::string>());
            }
        } else if (collecting.IsSequence()) {
            for (const auto& entry : collecting) config.m_collecting_contacts.push_back(entry.as<std::string>());
        } else {
            throw std::invalid_argument("contacts.collecting must map contact names to booleans");
        }
    }
    config.m_options.m_ramo_weighting_field_name =
        read_with_legacy(fbmc, "ramo_weighting_field", contacts, "ramo_weighting_field",
                         std::string{"RamoUnitaryPotential_gradient"});
    config.m_options.m_enable_ramo_current = read_with_legacy(fbmc, "ramo_current", contacts, "ramo_current", false);
    config.m_options.m_use_constant_ramo_weighting_field =
        read_with_legacy(fbmc, "use_constant_ramo_field", contacts, "use_constant_ramo_field", false);
    config.m_options.m_constant_ramo_weighting_field_per_m =
        {read_with_legacy(fbmc, "ramo_x_per_m", contacts, "ramo_x_per_m", 0.0),
         read_with_legacy(fbmc, "ramo_y_per_m", contacts, "ramo_y_per_m", 0.0),
         read_with_legacy(fbmc, "ramo_z_per_m", contacts, "ramo_z_per_m", 0.0)};

    const auto probe = root["current_probe"];
    config.m_options.m_current_probe.m_enabled = read(probe, "enabled", false);
    if (config.m_options.m_current_probe.m_enabled) {
        config.m_options.m_current_probe.m_box_um = mesh::bbox(
            {read(probe, "x_min_um", 0.0), read(probe, "y_min_um", 0.0), read(probe, "z_min_um", 0.0)},
            {read(probe, "x_max_um", 0.0), read(probe, "y_max_um", 0.0), read(probe, "z_max_um", 0.0)});
    }

    const auto particles = root["particles"];
    config.m_initial_electrons = read(particles, "initial_electrons", std::size_t{0});
    config.m_initial_holes = read(particles, "initial_holes", std::size_t{0});
    if (particles) config.m_initial_position_um = read_position(particles["initial_position"]);
    config.m_initial_particle_weight = read(particles, "initial_weight", 1.0);
    config.m_initialize_from_doping = read(particles, "initialize_from_doping", false);
    const auto distribution = read(particles, "contact_injection_distribution", std::string{"velocity_weighted_maxwellian"});
    if (distribution == "maxwellian") {
        config.m_options.m_contact_injection_distribution = contact_injection_distribution::maxwellian;
    } else if (distribution != "velocity_weighted_maxwellian") {
        throw std::invalid_argument("particles.contact_injection_distribution must be maxwellian or velocity_weighted_maxwellian");
    }
    if (particles && particles["contact_injection_weight"]) {
        if (config.m_frozen_field_mode) {
            throw std::invalid_argument("FBMC contact reservoirs require self-consistent Poisson");
        }
        config.m_options.m_contact_injection_weight = particles["contact_injection_weight"].as<double>();
    }
    config.m_effective_depth_um =
        read_with_legacy(root["geometry_2d"], "effective_depth_um", particles, "effective_depth_um", 1.0);
    config.m_restart_particles_file = resolve(
        filename, read_with_legacy(particles, "initial_state_file", particles, "restart_file", std::string{}));
    const auto electron_positions = fbmc && fbmc["electrons"] ? fbmc["electrons"]
                                                              : particles ? particles["electrons"] : YAML::Node{};
    if (electron_positions && !electron_positions.IsNull()) {
        for (const auto& node : electron_positions) config.m_initial_electron_positions_um.push_back(read_position(node));
    }
    const auto hole_positions = fbmc && fbmc["holes"] ? fbmc["holes"]
                                                      : particles ? particles["holes"] : YAML::Node{};
    if (hole_positions && !hole_positions.IsNull()) {
        for (const auto& node : hole_positions) config.m_initial_hole_positions_um.push_back(read_position(node));
    }
    const auto injections = fbmc && fbmc["scheduled_injections"] ? fbmc["scheduled_injections"]
                                                                : root["scheduled_injections"];
    if (injections) {
        for (const auto& node : injections) {
            config.m_options.m_scheduled_injections.push_back(
                {.m_time_s = read(node, "time_s", 0.0),
                 .m_position_um = read_position(node),
                 .m_particle_type = read_type(read(node, "type", std::string{"electron"})),
                 .m_weight = read(node, "weight", 1.0)});
        }
    }
    const auto scheduled = root["scheduled_injection"];
    if (read(scheduled, "enabled", false)) {
        config.m_options.m_scheduled_injections.push_back(
            {.m_time_s = read(scheduled, "time_s", 0.0),
             .m_position_um = read_position(scheduled["position"]),
             .m_particle_type = read_type(read(scheduled, "type", std::string{"electron"})),
             .m_weight = read(scheduled, "weight", 1.0)});
    }
    const auto contact_injections = fbmc && fbmc["contact_injections"] ? fbmc["contact_injections"]
                                                                      : root["contact_injections"];
    if (contact_injections) {
        for (const auto& node : contact_injections) {
            config.m_options.m_contact_injection_sources.push_back(
                {.m_position_um = read_position(node),
                 .m_inward_direction = {read(node, "inward_x", 1.0),
                                        read(node, "inward_y", 0.0),
                                        read(node, "inward_z", 0.0)},
                 .m_particle_type = read_type(read(node, "type", std::string{"electron"})),
                 .m_particles_per_second = read(node, "particles_per_second", 0.0),
                 .m_weight = read(node, "weight", 1.0),
                 .m_contact_name = read(node, "contact", std::string{})});
        }
    }
    config.m_options.m_keep_particle_history = read(output, "keep_particle_history", false);
    config.m_options.m_contact_current_window_s =
        read(output, "contact_current_window_s", fbmc ? 1.0e-13 : 0.0);
    if (!config.m_frozen_field_mode) {
        const auto mode = read(root["poisson"], "mode", std::string{"linear_transient"});
        if (mode != "linear_transient" ||
            read(root["contact_voltage_schedule"], "enabled", false) ||
            read(root["quench_circuit"], "enabled", false) ||
            read(contacts, "apply_built_in_potential", false)) {
            throw std::invalid_argument(
                "Self-consistent FBMC supports linear_transient and fixed total contact voltages. "
                "Disable the voltage schedule, quench circuit, and automatic built-in offsets.");
        }
        if (config.m_options.m_use_constant_electric_field) {
            throw std::invalid_argument("Set fbmc.use_constant_field to false for self-consistent FBMC");
        }
        config.m_poisson.frequency = read(simulation, "poisson_frequency", std::size_t{5});
        config.m_poisson.effective_depth_um = config.m_effective_depth_um;
        config.m_poisson.ramo_electrode = read(contacts, "ramo_electrode", std::string{});
        if (contacts && contacts["voltages_V"]) {
            const auto voltages = contacts["voltages_V"];
            if (!voltages.IsMap()) throw std::invalid_argument("contacts.voltages_V must be a mapping");
            for (const auto& entry : voltages) {
                config.m_poisson.contact_voltages_V.emplace(entry.first.as<std::string>(), entry.second.as<double>());
            }
        }
        const auto mixing = root["poisson_mixing"];
        if (read(mixing, "enabled", false)) {
            config.m_poisson.old_potential_fraction = read(mixing, "old_solution_fraction", 0.0);
        }
        config.m_poisson.validate();
    }
    config.m_options.validate();
    if (config.m_device_mesh_file.empty() || config.m_bz_mesh_file.empty()) {
        throw std::invalid_argument("input.device_mesh and fbmc.bz_mesh are required");
    }
    return config;
}

void write_basic_fbmc_device_config(const std::filesystem::path& filename) {
    std::ofstream out(filename);
    if (!out) throw std::runtime_error("Could not write FBMC device configuration");
    out << R"(input:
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
  geometry_subsegment_time_s: 1.0e-16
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
  frozen_field_mode: true
  poisson_frequency: 5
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
  collecting:
    anode: true
    cathode: true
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
poisson_mixing:
  enabled: false
  old_solution_fraction: 0.0
scheduled_injection:
  enabled: false
  time_s: 0.0
  position: {x_um: 0.0, y_um: 0.0, z_um: 0.0}
  type: electron
  weight: 1.0
output:
  keep_particle_history: false
  export_time_steps: true
  export_frequency: 1000
  contact_current_window_s: 1.0e-13
)";
}

}  // namespace uepm::fbmc
