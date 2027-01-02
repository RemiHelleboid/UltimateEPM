#include <stdexcept>

#include "device_config.hpp"
#include "device_values.hpp"
#include "fbmc_device_runner.hpp"

namespace uepm::fbmc {
namespace {

template <typename T>
T read(const YAML::Node& node, const char* key, const T& fallback) {
    return node && node[key] ? node[key].as<T>() : fallback;
}

mesh::vector3 read_position(const YAML::Node& node) {
    return {read(node, "x_um", 0.0), read(node, "y_um", 0.0), read(node, "z_um", 0.0)};
}

particle_type read_type(const std::string& value) {
    if (value == "electron" || value == "e") {
        return particle_type::electron;
    }
    if (value == "hole" || value == "h") {
        return particle_type::hole;
    }
    throw std::invalid_argument("FBMC injection type must be electron or hole");
}

}  // namespace

fbmc_device_run_config load_fbmc_device_config(const std::filesystem::path& filename) {
    return parse_fbmc_device_config(device_io::read_config(device_io::Method::FBMC, filename));
}

fbmc_device_run_config parse_fbmc_device_config(const YAML::Node& root) {
    fbmc_device_run_config config;
    const auto             input  = root["input"];
    const auto             fbmc   = root["fbmc"];
    config.m_device_mesh_file     = read(input, "device_mesh", std::string{});
    config.m_bz_mesh_file         = read(fbmc, "bz_mesh", std::string{});
    config.m_electron_rates_file  = read(fbmc, "electron_rates", std::string{});
    config.m_hole_rates_file      = read(fbmc, "hole_rates", std::string{});
    config.m_material_symbol      = read(input, "material", std::string{"Si"});
    config.m_material_root        = read(input, "material_root", std::string{});
    config.m_phonon_parameter_set = read(fbmc, "phonon_parameters", std::string{"remi-2026"});
    config.m_conduction_bands     = read(fbmc, "conduction_bands", -1);
    config.m_valence_bands        = read(fbmc, "valence_bands", -1);
    const auto domain             = read(fbmc, "bz_domain", std::string{"full"});
    config.m_bz_domain_mode = domain == "octant" ? mesh_bz::BZDomainMode::positive_octant : mesh_bz::BZDomainMode::full;

    const auto run                 = root["run"];
    config.m_name                  = read(run, "name", config.m_name);
    const auto output_directory    = read(run, "output_directory", std::string{});
    config.m_output_directory      = output_directory.empty() ? "device_fbmc_output" : output_directory;
    config.m_options.m_nb_threads  = read(run, "threads", std::size_t{1});
    config.m_options.m_random_seed = read(run, "seed", std::uint64_t{1234});
    const auto output              = root["output"];
    config.m_export_frequency      = output["visualization"]["frequency"].as<std::size_t>();
    config.m_export_time_steps     = output["visualization"]["enabled"].as<bool>();

    const auto simulation                                 = root["simulation"];
    config.m_frozen_field_mode                            = !root["poisson"]["enabled"].as<bool>();
    config.m_options.m_final_time_s                       = read(simulation, "final_time_s", 1.0e-12);
    config.m_options.m_time_step_s                        = read(simulation, "time_step_s", 1.0e-15);
    config.m_options.m_maximum_geometry_subsegment_time_s = read(simulation, "geometry_subsegment_time_s", 1.0e-16);
    config.m_options.m_lattice_temperature_K              = read(simulation, "temperature_K", 300.0);
    config.m_options.m_max_number_particles               = read(simulation, "max_particles", std::size_t{1000000});
    config.m_options.m_stop_when_empty                    = read(fbmc, "stop_when_empty", true);
    config.m_options.m_stop_when_no_electrons             = read(simulation, "stop_when_no_electrons", false);

    const auto transport                             = root["transport"];
    config.m_options.m_max_energy_eV                 = read(transport, "max_energy_eV", 10.0);
    config.m_options.m_self_scattering_safety_factor = read(transport, "gamma_safety_factor", 1.2);
    config.m_options.m_enable_impact_ionization      = read(transport, "impact_ionization", false);
    config.m_options.m_enable_particle_creation      = read(transport, "particle_creation", true);
    const auto impurity_rate                         = read(fbmc, "impurity_scattering_rate_s_1", 0.0);
    if (read(transport, "impurity_scattering", impurity_rate != 0.0)) {
        if (!(impurity_rate > 0.0)) {
            throw std::invalid_argument("FBMC impurity scattering requires fbmc.impurity_scattering_rate_s_1 > 0");
        }
        config.m_options.m_impurity_scattering_rate_s_1 = impurity_rate;
    }
    config.m_options.m_transport_material = read(fbmc, "material_region", std::string{"Silicon"});
    config.m_options.m_boundary_reflection_model =
        mesh::parse_boundary_reflection_model(read(transport, "boundary_reflection", std::string{"specular"}));
    config.m_options.m_use_constant_electric_field     = read(fbmc, "use_constant_field", false);
    config.m_options.m_constant_electric_field_V_per_m = {read(fbmc, "constant_Ex_V_per_m", 0.0),
                                                          read(fbmc, "constant_Ey_V_per_m", 0.0),
                                                          read(fbmc, "constant_Ez_V_per_m", 0.0)};

    const auto contacts = root["contacts"];
    if (contacts && contacts["collecting"]) {
        const auto collecting = contacts["collecting"];
        if (collecting.IsMap()) {
            for (const auto& entry : collecting) {
                if (entry.second.as<bool>()) {
                    config.m_collecting_contacts.push_back(entry.first.as<std::string>());
                }
            }
        } else if (collecting.IsSequence()) {
            for (const auto& entry : collecting) {
                config.m_collecting_contacts.push_back(entry.as<std::string>());
            }
        } else {
            throw std::invalid_argument("contacts.collecting must map contact names to booleans");
        }
    }
    config.m_options.m_ramo_weighting_field_name =
        read(fbmc, "ramo_weighting_field", std::string{"RamoUnitaryPotential_gradient"});
    config.m_options.m_enable_ramo_current                 = read(fbmc, "ramo_current", false);
    config.m_options.m_use_constant_ramo_weighting_field   = read(fbmc, "use_constant_ramo_field", false);
    config.m_options.m_constant_ramo_weighting_field_per_m = {read(fbmc, "ramo_x_per_m", 0.0),
                                                              read(fbmc, "ramo_y_per_m", 0.0),
                                                              read(fbmc, "ramo_z_per_m", 0.0)};

    const auto probe                           = root["current_probe"];
    config.m_options.m_current_probe.m_enabled = read(probe, "enabled", false);
    if (config.m_options.m_current_probe.m_enabled) {
        config.m_options.m_current_probe.m_box_um =
            mesh::bbox({read(probe, "x_min_um", 0.0), read(probe, "y_min_um", 0.0), read(probe, "z_min_um", 0.0)},
                       {read(probe, "x_max_um", 0.0), read(probe, "y_max_um", 0.0), read(probe, "z_max_um", 0.0)});
    }

    const auto particles       = root["particles"];
    config.m_initial_electrons = read(particles, "initial_electrons", std::size_t{0});
    config.m_initial_holes     = read(particles, "initial_holes", std::size_t{0});
    if (particles) {
        config.m_initial_position_um = read_position(particles["initial_position"]);
    }
    config.m_initial_particle_weight = read(particles, "initial_weight", 1.0);
    config.m_initialize_from_doping  = read(particles, "initialize_from_doping", false);
    const auto distribution =
        read(particles, "contact_injection_distribution", std::string{"velocity_weighted_maxwellian"});
    if (distribution == "maxwellian") {
        config.m_options.m_contact_injection_distribution = contact_injection_distribution::maxwellian;
    } else if (distribution != "velocity_weighted_maxwellian") {
        throw std::invalid_argument(
            "particles.contact_injection_distribution must be maxwellian or velocity_weighted_maxwellian");
    }
    if (particles && particles["contact_injection_weight"]) {
        if (config.m_frozen_field_mode) {
            throw std::invalid_argument("FBMC contact reservoirs require self-consistent Poisson");
        }
        config.m_options.m_contact_injection_weight = particles["contact_injection_weight"].as<double>();
    }
    config.m_effective_depth_um     = read(root["geometry_2d"], "effective_depth_um", 1.0);
    config.m_restart_particles_file = read(particles, "initial_state_file", std::string{});
    const auto electron_positions   = particles["electrons"];
    if (electron_positions && !electron_positions.IsNull()) {
        for (const auto& node : electron_positions) {
            config.m_initial_electron_positions_um.push_back(read_position(node));
        }
    }
    const auto hole_positions = particles["holes"];
    if (hole_positions && !hole_positions.IsNull()) {
        for (const auto& node : hole_positions) {
            config.m_initial_hole_positions_um.push_back(read_position(node));
        }
    }
    const auto injections = root["scheduled_injections"];
    if (injections) {
        for (const auto& node : injections) {
            config.m_options.m_scheduled_injections.push_back(
                {.m_time_s        = read(node, "time_s", 0.0),
                 .m_position_um   = read_position(node),
                 .m_particle_type = read_type(read(node, "type", std::string{"electron"})),
                 .m_weight        = read(node, "weight", 1.0)});
        }
    }
    const auto scheduled = root["scheduled_injection"];
    if (read(scheduled, "enabled", false)) {
        config.m_options.m_scheduled_injections.push_back(
            {.m_time_s        = read(scheduled, "time_s", 0.0),
             .m_position_um   = read_position(scheduled["position"]),
             .m_particle_type = read_type(read(scheduled, "type", std::string{"electron"})),
             .m_weight        = read(scheduled, "weight", 1.0)});
    }
    const auto contact_injections = root["contact_injections"];
    if (contact_injections) {
        for (const auto& node : contact_injections) {
            config.m_options.m_contact_injection_sources.push_back(
                {.m_position_um          = read_position(node),
                 .m_inward_direction     = {read(node, "inward_x", 1.0),
                                            read(node, "inward_y", 0.0),
                                            read(node, "inward_z", 0.0)},
                 .m_particle_type        = read_type(read(node, "type", std::string{"electron"})),
                 .m_particles_per_second = read(node, "particles_per_second", 0.0),
                 .m_weight               = read(node, "weight", 1.0),
                 .m_contact_name         = read(node, "contact", std::string{})});
        }
    }
    config.m_options.m_contact_current_window_s = read(output, "contact_current_window_s", fbmc ? 1.0e-13 : 0.0);
    if (config.m_frozen_field_mode && read(root["contact_voltage_schedule"], "enabled", false)) {
        throw std::invalid_argument("Frozen field mode is incompatible with scheduled contact voltages.");
    }
    if (!config.m_frozen_field_mode) {
        const auto mode = read(root["poisson"], "mode", std::string{"linear_transient"});
        if (mode != "linear_transient" || read(root["quench_circuit"], "enabled", false)) {
            throw std::invalid_argument("Self-consistent FBMC requires linear_transient without a quench circuit.");
        }
        config.m_poisson.schedule = device_io::parse_contact_voltage_schedule<device::VoltageEvent>(root);
        if (read(contacts, "apply_built_in_potential", false)) {
            if (config.m_material_symbol != "Si" && config.m_material_symbol != "Silicon") {
                throw std::invalid_argument("Automatic built-in offsets require silicon");
            }
            config.m_poisson.built_in_contacts = config.m_collecting_contacts;
            config.m_poisson.temperature_K = config.m_options.m_lattice_temperature_K;
            config.m_poisson.built_in_scale = read(contacts, "built_in_voltage_scale", 1.0);
        }
        if (config.m_options.m_use_constant_electric_field) {
            throw std::invalid_argument("Set fbmc.use_constant_field to false for self-consistent FBMC");
        }
        config.m_poisson.frequency          = root["poisson"]["frequency"].as<std::size_t>();
        config.m_poisson.effective_depth_um = config.m_effective_depth_um;
        config.m_poisson.ramo_electrode     = read(contacts, "ramo_electrode", std::string{});
        if (contacts && contacts["voltages_V"]) {
            const auto voltages = contacts["voltages_V"];
            if (!voltages.IsMap()) {
                throw std::invalid_argument("contacts.voltages_V must be a mapping");
            }
            for (const auto& entry : voltages) {
                config.m_poisson.contact_voltages_V.emplace(entry.first.as<std::string>(), entry.second.as<double>());
            }
        }
        const auto mixing = root["poisson"]["mixing"];
        if (read(mixing, "enabled", false)) {
            config.m_poisson.old_potential_fraction = read(mixing, "old_solution_fraction", 0.0);
        }
        config.m_poisson.validate();
    }
    if (!config.m_frozen_field_mode && !config.m_poisson.ramo_electrode.empty() &&
        !config.m_options.m_use_constant_ramo_weighting_field) {
        config.m_options.m_enable_ramo_current = true;
        config.m_options.m_ramo_weighting_field_name = "RamoUnitaryPotential_gradient";
    }
    if (config.m_options.m_current_probe.m_enabled && !config.m_options.m_enable_ramo_current) {
        throw std::invalid_argument("current_probe requires contacts.ramo_electrode with Poisson or fbmc.ramo_current");
    }
    config.m_options.validate();
    if (config.m_device_mesh_file.empty() || config.m_bz_mesh_file.empty()) {
        throw std::invalid_argument("input.device_mesh and fbmc.bz_mesh are required");
    }
    return config;
}

void write_basic_fbmc_device_config(const std::filesystem::path& filename) {
    device_io::write_template(device_io::Method::FBMC, filename);
}

}  // namespace uepm::fbmc
