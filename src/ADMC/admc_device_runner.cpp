/**
 * @file admc_device_runner.cpp
 * @brief Runner support for self-consistent ADMC device simulations.
 */

#include "device_particles.hpp"
#include "admc_device_runner.hpp"

#include <fmt/core.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <optional>
#include <sstream>
#include <stdexcept>

#include "msh_file.hpp"

namespace uepm::ADMC {
namespace {

std::string make_default_output_directory(const std::string& mesh_file) {
    return fmt::format("self_consistent_admc_{}", std::filesystem::path(mesh_file).stem().string());
}

void validate_material_symbol(const std::string& material_symbol) {
    if (material_symbol != "Si") {
        throw std::invalid_argument("Only Si is currently supported by the ADMC mobility model.");
    }
}

void add_collecting_contacts(uepm::device::device&           simulation_device,
                             uepm::mesh::mesh&               mesh,
                             const std::vector<std::string>& contact_names) {
    constexpr double contact_collection_depth = 0.0025;
    constexpr double contact_margin           = 10.0;
    constexpr double ohmic_resistance         = 0.0;

    const mesh::bbox device_bbox   = mesh.get_bounding_box();
    const double     tolerance     = 1.0e-8 * std::max(device_bbox.get_diagonal_size(), 1.0);
    const auto       bulk_elements = mesh.get_list_bulk_element();

    for (const auto& contact_name : contact_names) {
        const auto* region = mesh.get_p_region(contact_name);
        if (region == nullptr) {
            throw std::runtime_error("Collecting contact region '" + contact_name + "' does not exist in the mesh.");
        }
        if (region->get_region_type() != mesh::RegionType::contact) {
            throw std::runtime_error("Collecting contact '" + contact_name + "' is not a mesh contact region.");
        }

        const mesh::bbox            region_bbox = region->compute_bounding_box();
        const std::array<double, 3> region_min{region_bbox.get_x_min(),
                                               region_bbox.get_y_min(),
                                               region_bbox.get_z_min()};
        const std::array<double, 3> region_max{region_bbox.get_x_max(),
                                               region_bbox.get_y_max(),
                                               region_bbox.get_z_max()};
        std::array<double, 3>       box_min{};
        std::array<double, 3>       box_max{};
        std::optional<std::size_t>  normal_axis;

        for (std::size_t axis = 0; axis < 3; ++axis) {
            const double region_size = region_max[axis] - region_min[axis];
            const double device_size = axis == 0   ? device_bbox.get_x_size()
                                       : axis == 1 ? device_bbox.get_y_size()
                                                   : device_bbox.get_z_size();
            if (device_size > tolerance && region_size <= tolerance) {
                if (normal_axis.has_value()) {
                    throw std::runtime_error("Cannot determine a unique normal for collecting contact '" +
                                             contact_name + "'.");
                }
                normal_axis = axis;
            } else if (device_size <= tolerance) {
                box_min[axis] = region_min[axis] - contact_margin;
                box_max[axis] = region_max[axis] + contact_margin;
            } else {
                box_min[axis] = region_min[axis] - tolerance;
                box_max[axis] = region_max[axis] + tolerance;
            }
        }

        if (!normal_axis.has_value()) {
            throw std::runtime_error("Cannot determine the normal of collecting contact '" + contact_name + "'.");
        }

        const auto adjacent_indices = mesh.get_idx_bulk_elements_adjacent_to_contact_region(contact_name);
        if (adjacent_indices.empty()) {
            throw std::runtime_error("Collecting contact '" + contact_name + "' has no adjacent bulk element.");
        }

        double mean_adjacent_coordinate = 0.0;
        for (const auto element_index : adjacent_indices) {
            if (element_index >= bulk_elements.size()) {
                throw std::runtime_error("Contact-adjacent bulk element index is out of range.");
            }
            const auto barycenter = bulk_elements[element_index]->get_barycenter();
            mean_adjacent_coordinate += (*normal_axis == 0   ? barycenter.x()
                                         : *normal_axis == 1 ? barycenter.y()
                                                             : barycenter.z());
        }
        mean_adjacent_coordinate /= static_cast<double>(adjacent_indices.size());

        const double contact_plane = 0.5 * (region_min[*normal_axis] + region_max[*normal_axis]);
        if (mean_adjacent_coordinate < contact_plane) {
            box_min[*normal_axis] = contact_plane - contact_collection_depth;
            box_max[*normal_axis] = contact_plane + contact_margin;
        } else {
            box_min[*normal_axis] = contact_plane - contact_margin;
            box_max[*normal_axis] = contact_plane + contact_collection_depth;
        }

        simulation_device.add_contact(contact_name,
                                      mesh::vector3{box_min[0], box_min[1], box_min[2]},
                                      mesh::vector3{box_max[0], box_max[1], box_max[2]},
                                      ohmic_resistance);
    }
}

}  // namespace

device_io::RunResult run_self_consistent_device_admc_simulation(const self_consistent_device_admc_run_config& config, device_io::RunOutputs outputs) {
    validate_material_symbol(config.material_symbol);
    config.device_options.validate();
    config.self_consistent_options_2d.validate();

    const std::string output_dir =
        config.output_dir.empty() ? make_default_output_directory(config.mesh_file) : config.output_dir;
    std::filesystem::create_directories(output_dir);
    auto device_options               = config.device_options;
    device_options.m_output_directory = output_dir;

    fmt::print("Loading mesh: {}\n", config.mesh_file);
    uepm::file::msh_file msh_file(config.mesh_file);
    msh_file.read_mesh();
    msh_file.read_states();
    auto* mesh = msh_file.get_p_mesh();
    if (mesh == nullptr) {
        throw std::runtime_error("Mesh loading failed.");
    }
    if (mesh->get_dimension() != 2) {
        throw std::runtime_error("ADMC self-consistent device mode currently supports 2D meshes.");
    }

    const uepm::physics::material_repository material_repository =
        config.material_root.empty() ? uepm::physics::material_repository{}
                                     : uepm::physics::material_repository{config.material_root};
    auto material_database = material_repository.load_all_materials();
    (void)material_database.require(config.material_symbol);

    uepm::device::device simulation_device(mesh);
    add_collecting_contacts(simulation_device, *mesh, config.collecting_contacts);

    fmt::print("Self-consistent ADMC 2D simulation\n");
    fmt::print("  output directory: {}\n", output_dir);
    fmt::print("  material: {}\n", config.material_symbol);
    fmt::print("  final time: {:.6e} s\n", device_options.m_final_time_s);
    fmt::print("  time step: {:.6e} s\n", device_options.m_time_step_s);
    fmt::print(
        "  electric field mode: {}\n",
        config.self_consistent_options_2d.m_common.m_frozen_field_mode ? "frozen zero field" : "self-consistent");
    if (!config.self_consistent_options_2d.m_common.m_frozen_field_mode) {
        fmt::print("  Poisson frequency: {}\n", config.self_consistent_options_2d.m_common.m_poisson_frequency);
    }
    fmt::print("  contact voltages:\n");
    for (const auto& [contact_name, voltage_V] : config.self_consistent_options_2d.m_common.m_contact_voltages_V) {
        fmt::print("    {}: {:.6e} V\n", contact_name, voltage_V);
    }
    if (!config.self_consistent_options_2d.m_common.m_contact_voltage_schedule.empty()) {
        fmt::print(" \n scheduled contact voltage events:\n");
        for (const auto& event : config.self_consistent_options_2d.m_common.m_contact_voltage_schedule) {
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
    fmt::print("  Poisson mixing: {}\n",
               config.self_consistent_options_2d.m_common.m_enable_poisson_mixing ? "enabled" : "disabled");
    if (config.self_consistent_options_2d.m_common.m_enable_poisson_mixing) {
        fmt::print("    old solution fraction: {:.6e}\n",
                   config.self_consistent_options_2d.m_common.m_poisson_mixing_old_solution_fraction);
    }
    if (config.self_consistent_options_2d.m_common.m_enable_built_in_potential) {
        fmt::print("  intrinsic concentration at {:.3f} K: {:.6e} cm^-3\n",
                   device_options.m_lattice_temperature_K,
                   silicon_intrinsic_concentration_admc_cm_3(device_options.m_lattice_temperature_K));
    }
    fmt::print("  export time steps: {}\n", device_options.m_export_time_step ? "enabled" : "disabled");
    fmt::print("  current probe: {}\n", device_options.m_current_probe.m_enabled ? "enabled" : "disabled");
    if (device_options.m_current_probe.m_enabled) {
        const auto& box = device_options.m_current_probe.m_box_um;
        fmt::print("    x: [{:.6e}, {:.6e}] um\n", box.get_x_min(), box.get_x_max());
        fmt::print("    y: [{:.6e}, {:.6e}] um\n", box.get_y_min(), box.get_y_max());
        fmt::print("    z: [{:.6e}, {:.6e}] um\n", box.get_z_min(), box.get_z_max());
    }
    fmt::print("  effective depth: {:.6e} um\n", config.self_consistent_options_2d.m_effective_depth_um);
    fmt::print("  initial electrons: {}\n", config.number_electrons_start);
    fmt::print("  initial holes: {}\n", config.number_holes_start);
    fmt::print("  initial position: ({:.6e}, {:.6e}, {:.6e})\n",
               config.starting_position_um.x(),
               config.starting_position_um.y(),
               config.starting_position_um.z());
    if (device_options.m_enable_scheduled_particle_injection) {
        fmt::print("  scheduled injection: enabled\n");
        fmt::print("    time: {:.6e} s\n", device_options.m_scheduled_injection_time_s);
        fmt::print("    position: ({:.6e}, {:.6e}, {:.6e}) um\n",
                   device_options.m_scheduled_injection_position_um.x(),
                   device_options.m_scheduled_injection_position_um.y(),
                   device_options.m_scheduled_injection_position_um.z());
        fmt::print("    type: {}\n",
                   device_options.m_scheduled_injection_type == carrier_type::electron ? "electron" : "hole");
        fmt::print("    weight: {:.6e}\n", device_options.m_scheduled_injection_weight);
    }

    const auto                                start = std::chrono::high_resolution_clock::now();
    self_consistent_device_admc_simulation_2d simulation(simulation_device,
                                                         device_options,
                                                         config.self_consistent_options_2d,
                                                         material_database,
                                                         config.starting_position_um,
                                                         config.number_electrons_start,
                                                         config.number_holes_start,
                                                         config.random_seed);
    simulation.set_outputs(outputs);
    simulation.run_self_consistent_transport_simulation();
    simulation.export_particle_state_csv((std::filesystem::path(output_dir) / device_io::particle_file).string());
    const auto                          stop    = std::chrono::high_resolution_clock::now();
    const std::chrono::duration<double> elapsed = stop - start;

    fmt::print("Remaining electrons: {}\n", simulation.get_number_electrons());
    fmt::print("Remaining holes: {}\n", simulation.get_number_holes());
    fmt::print("Simulation completed in {:.3f} s\n", elapsed.count());

    outputs.record_mesh(*mesh);
    outputs.results["material_file"] = material_repository.material_file(config.material_symbol).string();
    outputs.results["total_electron_weight"] = simulation.get_total_electron_weight();
    outputs.results["total_hole_weight"] = simulation.get_total_hole_weight();
    return {simulation.current_time_s(), simulation.iteration(), simulation.get_number_electrons(), simulation.get_number_holes()};
}

}  // namespace uepm::ADMC
