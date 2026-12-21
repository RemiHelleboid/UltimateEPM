#pragma once

#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "bz_domain.hpp"
#include "device_fbmc_simulation.hpp"

namespace uepm::fbmc {

struct fbmc_device_run_config {
    std::string m_device_mesh_file;
    std::string m_bz_mesh_file;
    std::string m_electron_rates_file;
    std::string m_hole_rates_file;
    std::string m_material_symbol = "Si";
    std::string m_material_root;
    std::string m_phonon_parameter_set = "remi-2026";
    std::string m_name = "frozen_field_FBMC";
    std::string m_output_directory = "device_fbmc_output";
    std::vector<std::string> m_collecting_contacts;
    mesh_bz::BZDomainMode m_bz_domain_mode = mesh_bz::BZDomainMode::full;
    int m_conduction_bands = -1;
    int m_valence_bands = -1;
    options_device_FBMC m_options{};
    bool m_frozen_field_mode = true;
    fbmc_poisson_config m_poisson{};
    mesh::vector3 m_initial_position_um{};
    std::size_t m_initial_electrons = 0;
    std::size_t m_initial_holes = 0;
    std::vector<mesh::vector3> m_initial_electron_positions_um;
    std::vector<mesh::vector3> m_initial_hole_positions_um;
    double m_initial_particle_weight = 1.0;
    bool m_initialize_from_doping = false;
    double m_effective_depth_um = 1.0;
    std::string m_restart_particles_file;
    bool m_export_time_steps = true;
    std::size_t m_export_frequency = 0;
};

fbmc_device_run_config load_fbmc_device_config(const std::filesystem::path& filename);
void write_basic_fbmc_device_config(const std::filesystem::path& filename);
void run_fbmc_device(const fbmc_device_run_config& config);
std::unique_ptr<mesh_bz::ElectronPhonon> load_bz_transport(const fbmc_device_run_config& config,
    const pseudopotential::epm_material& material, const physics::material_repository& repository, particle_type type);
void add_collecting_contacts(device::device& simulation_device, mesh::mesh& device_mesh,
                             const std::vector<std::string>& names);
void write_device_paraview_scene(const std::filesystem::path& directory, const std::string& particle_scalar,
                                 std::optional<std::pair<double, double>> color_range = std::nullopt);

}  // namespace uepm::fbmc
