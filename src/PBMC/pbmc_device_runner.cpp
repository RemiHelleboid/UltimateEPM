/**
 * @file pbmc_device_runner.cpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2026-06-09
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "device_particles.hpp"
#include "pbmc_device_runner.hpp"

#include <fmt/chrono.h>
#include <fmt/core.h>
#include <fmt/format.h>

#include <chrono>
#include <filesystem>
#include <stdexcept>
#include <thread>

#include "device.hpp"
#include "materials.hpp"
#include "msh_file.hpp"
#include "pbmc_device_setup.hpp"

namespace uepm::PBMC {

device_io::RunResult run_self_consistent_device_pbmc_simulation(const self_consistent_device_pbmc_run_config& config, device_io::RunOutputs outputs) {
    validate_material_symbol(config.material_symbol);
    auto device_options               = config.device_options;
    device_options.m_simulation_name  = config.simulation_name;
    device_options.m_output_directory = config.output_dir;

    auto self_consistent_options_2d = config.self_consistent_options_2d;
    auto self_consistent_options_3d = config.self_consistent_options_3d;

    device_options.validate();
    self_consistent_options_2d.validate();

    const std::string output_dir =
        config.output_dir.empty() ? make_default_output_directory(config.mesh_file) : config.output_dir;
    device_options.m_output_directory = output_dir;

    std::filesystem::create_directories(output_dir);

    fmt::print("Loading mesh: {}\n", config.mesh_file);

    uepm::file::msh_file msh_file(config.mesh_file);
    msh_file.read_mesh();
    msh_file.read_states();

    uepm::mesh::mesh* mesh = msh_file.get_p_mesh();
    if (mesh == nullptr) {
        throw std::runtime_error("Mesh loading failed.");
    }

    const int mesh_dimension = mesh->get_dimension();
    if (mesh_dimension != 2 && mesh_dimension != 3) {
        throw std::runtime_error("Only 2D and 3D meshes are supported.");
    }

    fmt::print("Mesh dimension: {}D\n", mesh_dimension);
    const uepm::physics::material_repository material_repository =
        config.material_root.empty() ? uepm::physics::material_repository{}
                                     : uepm::physics::material_repository{config.material_root};
    fmt::print("Loading materials from repository: {}\n", material_repository.root().string());

    uepm::physics::material_database material_database = material_repository.load_all_materials();
    const auto&                      common_material   = material_database.require(config.material_symbol);
    device_options.m_material_model                    = load_pbmc_material_model(material_repository, common_material);

    uepm::device::device simulation_device(mesh);
    add_collecting_contacts(simulation_device, *mesh, config.collecting_contacts);

    const std::string material_symbol = config.material_symbol;

    const auto& common_options =
        mesh_dimension == 2 ? self_consistent_options_2d.m_common : self_consistent_options_3d.m_common;

    fmt::print("Self-consistent PBMC {}D simulation\n", mesh_dimension);
    fmt::print("  mesh vertices: {}\n", mesh->get_nb_vertices());
    fmt::print("  output directory: {}\n", output_dir);
    fmt::print("  material: {}\n", material_symbol);
    fmt::print("  final time: {:.6e} s\n", config.device_options.m_t_max);
    fmt::print("  time step: {:.6e} s\n", config.device_options.m_time_step);
    fmt::print("  electric field mode: {}\n",
               common_options.m_frozen_field_mode ? "frozen zero field" : "self-consistent");
    if (!common_options.m_frozen_field_mode) {
        fmt::print("  Poisson frequency: {}\n", common_options.m_poisson_frequency);
    }
    fmt::print("  contact voltages:\n");
    for (const auto& [contact_name, voltage_V] : config.self_consistent_options_2d.m_common.m_contact_voltages_V) {
        fmt::print("    {}: {:.6e} V\n", contact_name, voltage_V);
    }
    if (!common_options.m_contact_voltage_schedule.empty()) {
        fmt::print("\n  scheduled contact voltage events:\n");
        for (const auto& event : common_options.m_contact_voltage_schedule) {
            fmt::print("    t={:.6e} s", event.m_time_s);
            for (const auto& [contact_name, voltage_V] : event.m_contact_voltages_V) {
                fmt::print(" {}={:.6e} V", contact_name, voltage_V);
            }
            fmt::print("\n");
        }
    }
    fmt::print("  Ramo electrode: {}\n", config.self_consistent_options_2d.m_common.m_ramo_electrode);
    fmt::print("  collecting contacts:");
    for (const auto& contact_name : config.collecting_contacts) {
        fmt::print(" {}", contact_name);
    }
    fmt::print("\n");
    fmt::print("  built-in potential: {}\n",
               config.self_consistent_options_2d.m_common.m_enable_built_in_potential ? "enabled" : "disabled");
    fmt::print("  Poisson mixing: {}\n", common_options.m_enable_poisson_mixing ? "enabled" : "disabled");
    fmt::print("  Poisson mode: {}\n",
               common_options.m_nonlinear_steady_state_poisson ? "nonlinear_steady_state" : "linear_transient");
    if (common_options.m_nonlinear_steady_state_poisson) {
        const auto& nonlinear = common_options.m_nonlinear_poisson_options;
        fmt::print("    warm-up steps per batch: {}\n", common_options.m_nonlinear_poisson_warmup_steps);
        fmt::print("    max iterations: {}\n", nonlinear.max_iterations);
        fmt::print("    relative residual tolerance: {:.6e}\n", nonlinear.relative_residual_tolerance);
        fmt::print("    potential tolerance: {:.6e} V\n", nonlinear.potential_tolerance_V);
        fmt::print("    maximum update: {:.6e} V\n", nonlinear.maximum_update_V);
        fmt::print("    minimum damping: {:.6e}\n", nonlinear.minimum_damping);
        fmt::print("    Armijo coefficient: {:.6e}\n", nonlinear.armijo_coefficient);
    }
    if (common_options.m_enable_poisson_mixing) {
        fmt::print("    old solution fraction: {:.6e}\n", common_options.m_poisson_mixing_old_solution_fraction);
    }
    if (config.self_consistent_options_2d.m_common.m_enable_built_in_potential) {
        fmt::print("  intrinsic concentration at {:.3f} K: {:.6e} cm^-3\n",
                   config.device_options.m_lattice_temperature,
                   silicon_intrinsic_concentration_cm_3(config.device_options.m_lattice_temperature));
    }
    fmt::print("  export time steps: {}\n", config.device_options.m_export_time_step ? "enabled" : "disabled");
    if (!common_options.m_initial_particle_state_file.empty()) {
        fmt::print("  initial particle state: {}\n", common_options.m_initial_particle_state_file);
    }
    fmt::print("  current probe: {}\n", device_options.m_current_probe.m_enabled ? "enabled" : "disabled");
    if (device_options.m_current_probe.m_enabled) {
        const auto& box = device_options.m_current_probe.m_box_um;
        fmt::print("    x: [{:.6e}, {:.6e}] um\n", box.get_x_min(), box.get_x_max());
        fmt::print("    y: [{:.6e}, {:.6e}] um\n", box.get_y_min(), box.get_y_max());
        fmt::print("    z: [{:.6e}, {:.6e}] um\n", box.get_z_min(), box.get_z_max());
    }
    if (mesh_dimension == 2) {
        fmt::print("  effective depth: {:.6e} um\n", config.self_consistent_options_2d.m_effective_depth_um);
    }
    fmt::print("  initial electrons: {}\n", config.number_electrons_start);
    fmt::print("  initial holes: {}\n", config.number_holes_start);
    fmt::print("  initial position: ({:.6e}, {:.6e}, {:.6e})\n",
               config.starting_position.x(),
               config.starting_position.y(),
               config.starting_position.z());

    std::size_t       remaining_electrons        = 0;
    std::size_t       remaining_holes            = 0;
    std::size_t       impact_events              = 0;
    double            final_time_s               = 0.0;
    double            total_electron_weight      = 0.0;
    double            total_hole_weight          = 0.0;
    double            final_ramo_current_A       = 0.0;
    bool              avalanche_detected         = false;
    double            avalanche_time_s           = 0.0;
    double            avalanche_voltage_drop_V   = 0.0;
    bool              successful_quench_detected = false;
    double            successful_quench_time_s   = 0.0;
    std::size_t       iterations = 0;
    const auto final_particle_state_file = (std::filesystem::path(output_dir) / device_io::particle_file).string();

    const auto start = std::chrono::high_resolution_clock::now();

    if (mesh_dimension == 2) {
        self_consistent_device_pbmc_simulation_2d simulation(simulation_device,
                                                             device_options,
                                                             config.self_consistent_options_2d,
                                                             material_database,
                                                             config.starting_position,
                                                             config.number_electrons_start,
                                                             config.number_holes_start,
                                                             config.seed_random_generator);

        simulation.set_outputs(outputs);
        simulation.run_self_consistent_transport_simulation();
        simulation.export_particle_state_csv(final_particle_state_file);
        fmt::print("Wrote {}\n", final_particle_state_file);

        fmt::print("Remaining electrons: {}\n", simulation.get_number_electrons());
        fmt::print("Remaining holes: {}\n", simulation.get_number_holes());
        remaining_electrons   = simulation.get_number_electrons();
        remaining_holes       = simulation.get_number_holes();
        total_electron_weight = simulation.get_total_electron_weight();
        total_hole_weight     = simulation.get_total_hole_weight();
        iterations            = simulation.iteration();
        final_time_s          = simulation.get_current_time().value_or(0.0);
        const auto& history   = simulation.get_simulation_history();
        impact_events         = history.m_impact_ionization_positions.size();
        if (!history.m_list_ramo_current.empty()) {
            final_ramo_current_A = history.m_list_ramo_current.back();
        }
        const auto& avalanche = simulation.avalanche_detection();
        avalanche_detected    = avalanche.m_detected;
        if (avalanche.m_time_s.has_value()) {
            avalanche_time_s = *avalanche.m_time_s;
        }
        if (avalanche.m_voltage_drop_V.has_value()) {
            avalanche_voltage_drop_V = *avalanche.m_voltage_drop_V;
        }
        const auto& successful_quench = simulation.successful_quench_detection();
        successful_quench_detected    = successful_quench.m_detected;
        if (successful_quench.m_time_s.has_value()) {
            successful_quench_time_s = *successful_quench.m_time_s;
        }
    } else {
        self_consistent_device_pbmc_simulation_3d simulation(simulation_device,
                                                             device_options,
                                                             self_consistent_options_3d,
                                                             material_database,
                                                             config.starting_position,
                                                             config.number_electrons_start,
                                                             config.number_holes_start,
                                                             config.seed_random_generator);

        simulation.set_outputs(outputs);
        simulation.run_self_consistent_transport_simulation();
        simulation.export_particle_state_csv(final_particle_state_file);
        fmt::print("Wrote {}\n", final_particle_state_file);

        fmt::print("Remaining electrons: {}\n", simulation.get_number_electrons());
        fmt::print("Remaining holes: {}\n", simulation.get_number_holes());
        remaining_electrons   = simulation.get_number_electrons();
        remaining_holes       = simulation.get_number_holes();
        total_electron_weight = simulation.get_total_electron_weight();
        total_hole_weight     = simulation.get_total_hole_weight();
        iterations            = simulation.iteration();
        final_time_s          = simulation.get_current_time().value_or(0.0);
        const auto& history   = simulation.get_simulation_history();
        impact_events         = history.m_impact_ionization_positions.size();
        if (!history.m_list_ramo_current.empty()) {
            final_ramo_current_A = history.m_list_ramo_current.back();
        }
        const auto& avalanche = simulation.avalanche_detection();
        avalanche_detected    = avalanche.m_detected;
        if (avalanche.m_time_s.has_value()) {
            avalanche_time_s = *avalanche.m_time_s;
        }
        if (avalanche.m_voltage_drop_V.has_value()) {
            avalanche_voltage_drop_V = *avalanche.m_voltage_drop_V;
        }
        const auto& successful_quench = simulation.successful_quench_detection();
        successful_quench_detected    = successful_quench.m_detected;
        if (successful_quench.m_time_s.has_value()) {
            successful_quench_time_s = *successful_quench.m_time_s;
        }
        if (device_options.m_enable_scheduled_particle_injection) {
            const auto& injection = device_options.m_scheduled_particle_injection;
            fmt::print("  scheduled injection: enabled\n");
            fmt::print("    time: {:.6e} s\n", injection.m_time_s);
            fmt::print("    position: ({:.6e}, {:.6e}, {:.6e}) um\n",
                       injection.m_position_um.x(),
                       injection.m_position_um.y(),
                       injection.m_position_um.z());
            fmt::print("    type: {}\n", injection.m_particle_type == particle_type::electron ? "electron" : "hole");
            fmt::print("    weight: {:.6e}\n", injection.m_weight);
        }
    }

    const auto                          stop    = std::chrono::high_resolution_clock::now();
    const std::chrono::duration<double> elapsed = stop - start;
    fmt::print("Simulation completed in {:.3f} s\n", elapsed.count());

    outputs.results["total_electron_weight"] = total_electron_weight;
    outputs.results["total_hole_weight"] = total_hole_weight;
    outputs.results["impact_ionization_events"] = impact_events;
    outputs.results["final_ramo_current_A"] = final_ramo_current_A;
    outputs.results["avalanche_detected"] = avalanche_detected;
    if (avalanche_detected) {
        outputs.results["avalanche_time_s"] = avalanche_time_s;
        outputs.results["avalanche_voltage_drop_V"] = avalanche_voltage_drop_V;
    }
    outputs.results["successful_quench_detected"] = successful_quench_detected;
    if (successful_quench_detected) {
        outputs.results["successful_quench_time_s"] = successful_quench_time_s;
        outputs.results["avalanche_to_successful_quench_s"] = successful_quench_time_s - avalanche_time_s;
    }
    outputs.record_mesh(*mesh);
    outputs.results["material_file"] = material_repository.material_file(config.material_symbol).string();
    return {final_time_s, iterations, remaining_electrons, remaining_holes};
}

}  // namespace uepm::PBMC
