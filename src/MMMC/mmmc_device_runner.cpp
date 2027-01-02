/**
 * @file mmmc_device_runner.cpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2026-07-10
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "device_output.hpp"
#include "device_particles.hpp"
#include "mmmc_device_runner.hpp"

#include <fmt/core.h>

#include <chrono>
#include <filesystem>
#include <sstream>
#include <stdexcept>
#include <thread>

#include "materials.hpp"
#include "msh_file.hpp"
#include "pbmc_device_setup.hpp"
#include "pbmc_material_model.hpp"

namespace uepm::MMMC {
namespace {

std::string make_default_mmmc_output_directory(const std::string& mesh_file) {
    return fmt::format("self_consistent_mmmc_{}", std::filesystem::path(mesh_file).stem().string());
}

}  // namespace

device_io::RunResult run_self_consistent_device_mmmc_simulation(const self_consistent_device_mmmc_run_config& config, device_io::RunOutputs outputs) {
    PBMC::validate_material_symbol(config.material_symbol);

    const std::string output_dir =
        config.output_dir.empty() ? make_default_mmmc_output_directory(config.mesh_file) : config.output_dir;
    std::filesystem::create_directories(output_dir);

    fmt::print("Loading mesh: {}\n", config.mesh_file);
    file::msh_file msh_file(config.mesh_file);
    msh_file.read_mesh();
    msh_file.read_states();
    auto* mesh = msh_file.get_p_mesh();
    if (mesh == nullptr) {
        throw std::runtime_error("MMMC mesh loading failed.");
    }
    if (mesh->get_dimension() != 2) {
        throw std::runtime_error("MMMC self-consistent device mode currently supports 2D meshes.");
    }

    const physics::material_repository material_repository = config.material_root.empty()
                                                                 ? physics::material_repository{}
                                                                 : physics::material_repository{config.material_root};
    physics::material_database         material_database   = material_repository.load_all_materials();
    const auto&                        common_material     = material_database.require(config.material_symbol);

    auto device_options                      = config.device_options;
    device_options.m_pbmc.m_simulation_name  = config.simulation_name;
    device_options.m_pbmc.m_output_directory = output_dir;
    device_options.m_pbmc.m_material_model   = PBMC::load_pbmc_material_model(material_repository, common_material);
    device_options.synchronize_from_pbmc();
    device_options.validate();

    device::device simulation_device(mesh);
    PBMC::add_collecting_contacts(simulation_device, *mesh, config.collecting_contacts);

    fmt::print("Self-consistent MMMC 2D simulation\n");
    fmt::print("  output directory: {}\n", output_dir);
    fmt::print("  material: {}\n", config.material_symbol);
    fmt::print("  final time: {:.6e} s\n", device_options.m_pbmc.m_t_max);
    fmt::print("  time step: {:.6e} s\n", device_options.m_pbmc.m_time_step);
    fmt::print(
        "  electric field mode: {}\n",
        config.self_consistent_options_2d.m_common.m_frozen_field_mode ? "frozen zero field" : "self-consistent");
    if (!config.self_consistent_options_2d.m_common.m_frozen_field_mode) {
        fmt::print("  Poisson frequency: {}\n", config.self_consistent_options_2d.m_common.m_poisson_frequency);
    }
    fmt::print("  {} bbox: x=[{:.6e},{:.6e}] y=[{:.6e},{:.6e}] z=[{:.6e},{:.6e}] um\n",
               transport_method_name(config.self_consistent_options_2d.m_policy.m_inside_method),
               config.self_consistent_options_2d.m_policy.m_transport_region_um.get_x_min(),
               config.self_consistent_options_2d.m_policy.m_transport_region_um.get_x_max(),
               config.self_consistent_options_2d.m_policy.m_transport_region_um.get_y_min(),
               config.self_consistent_options_2d.m_policy.m_transport_region_um.get_y_max(),
               config.self_consistent_options_2d.m_policy.m_transport_region_um.get_z_min(),
               config.self_consistent_options_2d.m_policy.m_transport_region_um.get_z_max());
    fmt::print("  bbox buffer width: {:.6e} um\n", config.self_consistent_options_2d.m_policy.m_buffer_width_um);
    fmt::print("  crossing acceptance mode: {}\n",
               crossing_acceptance_model_name(
                   config.self_consistent_options_2d.m_policy.m_crossing_acceptance_model));
    fmt::print("  PBMC->ADMC crossing acceptance: {:.6f}\n",
               config.self_consistent_options_2d.m_policy.m_pbmc_to_admc_acceptance);
    if (config.self_consistent_options_2d.m_policy.m_crossing_acceptance_model ==
        crossing_acceptance_model::manual) {
        fmt::print("  ADMC->PBMC crossing acceptance: {:.6f}\n",
                   config.self_consistent_options_2d.m_policy.m_admc_to_pbmc_acceptance);
    } else {
        fmt::print("  ADMC->PBMC crossing acceptance: computed from local equilibrium flux balance\n");
    }

    const auto                                start = std::chrono::high_resolution_clock::now();
    self_consistent_device_mmmc_simulation_2d simulation(simulation_device,
                                                         device_options,
                                                         config.self_consistent_options_2d,
                                                         material_database,
                                                         config.starting_position,
                                                         config.number_electrons_start,
                                                         config.number_holes_start,
                                                         config.seed_random_generator);
    simulation.set_outputs(outputs);
    simulation.run_self_consistent_transport_simulation();
    const auto                          stop    = std::chrono::high_resolution_clock::now();
    const std::chrono::duration<double> elapsed = stop - start;

    const auto final_particle_state_file = (std::filesystem::path(output_dir) / device_io::particle_file).string();
    simulation.export_mmmc_particle_state_csv(final_particle_state_file);
    fmt::print("Wrote {}\n", final_particle_state_file);

    const std::string interface_diagnostics_file =
        (std::filesystem::path(output_dir) / device_io::interface_file).string();
    simulation.export_interface_diagnostics_csv(interface_diagnostics_file);
    fmt::print("Wrote {}\n", interface_diagnostics_file);
    fmt::print("Remaining electrons: {}\n", simulation.get_total_number_electrons());
    fmt::print("Remaining holes: {}\n", simulation.get_total_number_holes());
    fmt::print("Final PBMC particles: {}\n", simulation.get_number_pbmc_particles());
    fmt::print("Final ADMC particles: {}\n", simulation.get_number_admc_particles());
    fmt::print("Total transfers PBMC->ADMC: {}\n", simulation.total_pbmc_to_admc_transfers());
    fmt::print("Total transfers ADMC->PBMC: {}\n", simulation.total_admc_to_pbmc_transfers());
    fmt::print("Simulation completed in {:.3f} s\n", elapsed.count());

    const auto& history = simulation.get_simulation_history();
    outputs.results["total_electron_weight"] = simulation.get_total_electron_weight();
    outputs.results["total_hole_weight"] = simulation.get_total_hole_weight();
    outputs.results["final_pbmc_particles"] = simulation.get_number_pbmc_particles();
    outputs.results["final_admc_particles"] = simulation.get_number_admc_particles();
    outputs.results["total_pbmc_to_admc_transfers"] = simulation.total_pbmc_to_admc_transfers();
    outputs.results["total_admc_to_pbmc_transfers"] = simulation.total_admc_to_pbmc_transfers();
    outputs.results["impact_ionization_events"] = history.m_impact_ionization_positions.size();
    if (!history.m_list_ramo_current.empty()) {
        outputs.results["final_ramo_current_A"] = history.m_list_ramo_current.back();
    }
    outputs.results["avalanche_detected"] = simulation.avalanche_detection().m_detected;
    outputs.results["successful_quench_detected"] = simulation.successful_quench_detection().m_detected;
    outputs.record_mesh(*mesh);
    outputs.results["material_file"] = material_repository.material_file(config.material_symbol).string();
    return {simulation.get_current_time().value_or(0.0), simulation.iteration(), simulation.get_total_number_electrons(), simulation.get_total_number_holes()};
}

}  // namespace uepm::MMMC
