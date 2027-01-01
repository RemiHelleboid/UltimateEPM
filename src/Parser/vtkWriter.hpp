/**
 * @file vtkWritter.hpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2022-11-08
 *
 * @copyright Copyright (c) 2022
 *
 */

#pragma once

#include <fstream>
#include <filesystem>
#include <iostream>
#include <span>
#include <string>
#include <vector>

#include "mesh.hpp"

namespace uepm {

namespace file {

void write_vtk_geometry(std::ofstream& file, const mesh::mesh& MyMesh);

void write_vtk_data(std::ofstream& file, const mesh::mesh& MyMesh);

void export_as_vtk(const mesh::mesh& mesh, const std::string& filename);

void export_as_vtu(const mesh::mesh& mesh, const std::string& filename);

struct device_cell_diagnostics {
    double average_energy_eV = 0.0;
    double average_speed_m_per_s = 0.0;
    mesh::vector3 current_density_A_per_m2{};
    mesh::vector3 electric_field_V_per_m{};
    std::size_t count{};
    double weight{}, mobility{}, diffusion{}, mean_field{}, admc_weight{};

};

void export_as_vtu(const mesh::mesh& mesh, const std::string& filename,
                   std::span<const device_cell_diagnostics> diagnostics, bool binary = false, bool averages = true);

struct vtk_time_series_record {
    double m_time_s;
    std::string m_filename;
};

void write_vtk_time_collection(const std::filesystem::path& filename, std::vector<vtk_time_series_record> records);

}  // namespace file

}  // namespace uepm
