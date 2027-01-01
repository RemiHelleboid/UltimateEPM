/**
 * @file vtkWritter.cpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2022-11-08
 *
 * @copyright Copyright (c) 2022
 *
 */

#include "vtkWriter.hpp"
#include "vtk_xml.hpp"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "mesh.hpp"

namespace uepm {

namespace file {

constexpr int VTK_LINE       = 3;
constexpr int VTK_TRIANGLE   = 5;
constexpr int VTK_TETRA      = 10;
constexpr int VTK_HEXAHEDRON = 12;

int get_number_vertices_per_elements(int dimension) {
    if (dimension == 2) {
        return 3;
    } else if (dimension == 3) {
        return 4;
    } else {
        std::cerr << "Error: dimension not supported" << std::endl;
        throw std::invalid_argument("dimension not supported");
    }
}

void write_vtk_geometry(std::ofstream& file, const mesh::mesh& MyMesh) {
    file << "# vtk DataFile Version 2.1" << std::endl;
    file << "vtk output" << std::endl;
    file << "ASCII" << std::endl;
    file << "DATASET UNSTRUCTURED_GRID" << std::endl;
    file << "POINTS " << MyMesh.get_nb_vertices() << " double" << std::endl;
    auto list_vertices = MyMesh.get_list_vertices();
    for (const auto& vertex : list_vertices) {
        file << vertex.x() << " " << vertex.y() << " " << vertex.z() << std::endl;
    }
    file << "\n";
    // Cells
    const int   dimension                 = MyMesh.get_dimension();
    auto        list_bulk_elements        = MyMesh.get_list_bulk_element();
    std::size_t nb_cells                  = list_bulk_elements.size();
    int         nb_nodes_per_bulk_element = get_number_vertices_per_elements(dimension);
    file << "CELLS " << nb_cells << " " << nb_cells * (nb_nodes_per_bulk_element + 1) << std::endl;
    for (const auto& element : list_bulk_elements) {
        file << nb_nodes_per_bulk_element << " ";
        for (const auto& vertex_index : element->get_vertices_index()) {
            file << vertex_index << " ";
        }
        file << std::endl;
    }
    // Cell types
    file << "CELL_TYPES " << nb_cells << std::endl;
    const int cell_type = (dimension == 2) ? VTK_TRIANGLE : VTK_TETRA;
    for (std::size_t i = 0; i < nb_cells; ++i) {
        file << cell_type << std::endl;
    }
    file << "\n";
}

void write_vtk_data(std::ofstream& file, const mesh::mesh& MyMesh) {
    auto                                  list_scalar_functions = MyMesh.get_list_scalar_functions();
    auto                                  list_vector_functions = MyMesh.get_list_vector_functions();
    std::vector<mesh::sp_scalar_function> list_scalar_vertex_function;
    std::vector<mesh::sp_scalar_function> list_scalar_element_function;
    std::vector<mesh::sp_vector_function> list_vector_vertex_function;
    std::vector<mesh::sp_vector_function> list_vector_element_function;
    for (const auto& scalar_function : list_scalar_functions) {
        if (scalar_function->get_location_type() == mesh::DataLocationType::vertex) {
            list_scalar_vertex_function.push_back(scalar_function);
        } else if (scalar_function->get_location_type() == mesh::DataLocationType::cell) {
            list_scalar_element_function.push_back(scalar_function);
        }
    }
    for (const auto& vector_function : list_vector_functions) {
        if (vector_function->get_location_type() == mesh::DataLocationType::vertex) {
            list_vector_vertex_function.push_back(vector_function);
        } else if (vector_function->get_location_type() == mesh::DataLocationType::cell) {
            list_vector_element_function.push_back(vector_function);
        }
    }

    file << "POINT_DATA " << MyMesh.get_nb_vertices() << std::endl;
    auto list_vertices = MyMesh.get_list_vertices();
    for (const auto& my_function : list_scalar_vertex_function) {
        const std::string field_name = my_function->get_name();
        file << "SCALARS " << field_name << " double 1" << std::endl;
        file << "LOOKUP_TABLE default" << std::endl;
        for (const auto& vertex : list_vertices) {
            file << vertex.get_scalar_data(field_name) << std::endl;
        }
        file << "\n";
    }
    // Vector fields on vertices
    for (const auto& my_function : list_vector_vertex_function) {
        const std::string field_name = my_function->get_name();
        // std::cout << "Exporting vector field: " << field_name << std::endl;
        file << "VECTORS " << field_name << " double" << std::endl;
        for (const auto& vertex : list_vertices) {
            mesh::vector3 vector = vertex.get_vector_data(field_name);
            file << vector.x() << " " << vector.y() << " " << vector.z() << std::endl;
        }
        file << "\n";
    }
    // Scalar fields on elements
    // Debug file
    file << "CELL_DATA " << MyMesh.get_list_bulk_element().size() << std::endl;
    auto list_bulk_elements = MyMesh.get_list_bulk_element();
    for (const auto& my_function : list_scalar_element_function) {
        const std::string field_name = my_function->get_name();
        file << "SCALARS " << field_name << " double 1" << std::endl;
        file << "LOOKUP_TABLE default" << std::endl;
        for (const auto& element : list_bulk_elements) {
            file << element->get_scalar_data(field_name) << std::endl;
        }
        file << "\n";
    }
    // Vector fields on elements
    for (const auto& my_function : list_vector_element_function) {
        const std::string field_name = my_function->get_name();
        // std::cout << "Exporting vector field: " << field_name << std::endl;
        file << "VECTORS " << field_name << " double" << std::endl;
        for (const auto& element : list_bulk_elements) {
            mesh::vector3 vector = element->get_vector_data(field_name);
            file << vector.x() << " " << vector.y() << " " << vector.z() << std::endl;
        }
        file << "\n";
    }

    file.close();
}

void export_as_vtk(const mesh::mesh& mesh, const std::string& filename) {
    std::ofstream file;
    file.open(filename);
    write_vtk_geometry(file, mesh);
    write_vtk_data(file, mesh);
    file.close();
}

void export_as_vtu(const mesh::mesh& mesh, const std::string& filename) {
    export_as_vtu(mesh, filename, {});
}

void export_as_vtu(const mesh::mesh&                        mesh,
                   const std::string&                       filename,
                   std::span<const device_cell_diagnostics> diagnostics,
                   bool                                     binary,
                   bool                                     averages) {
    const auto list_bulk_elements = mesh.get_list_bulk_element();
    if (!diagnostics.empty() && diagnostics.size() != list_bulk_elements.size()) {
        throw std::invalid_argument("VTU diagnostics must match the number of mesh cells");
    }
    const auto& vertices = mesh.get_list_vertices();
    const auto  cells    = list_bulk_elements.size();
    const auto  width    = get_number_vertices_per_elements(mesh.get_dimension());
    VtkXml      out(filename, "UnstructuredGrid", binary);
    auto&       xml = out.xml;
    xml << "<Piece NumberOfPoints=\"" << vertices.size() << "\" NumberOfCells=\"" << cells << "\">\n<Points>\n";
    out.array(
        "position_um",
        vertices.size(),
        [&](auto i) { return mesh::vector3{vertices[i].x(), vertices[i].y(), vertices[i].z()}; },
        3);
    xml << "</Points>\n<Cells>\n";
    std::vector<std::int64_t> indices;
    indices.reserve(cells * width);
    for (const auto& cell : list_bulk_elements) {
        const auto& ids = cell->get_vertices_index();
        if (ids.size() != static_cast<std::size_t>(width)) {
            throw std::invalid_argument("Expected simplex mesh for VTU export");
        }
        indices.insert(indices.end(), ids.begin(), ids.end());
    }
    out.array<std::int64_t>("connectivity", indices.size(), [&](auto i) { return indices[i]; });
    out.array<std::int64_t>("offsets", cells, [&](auto i) { return (i + 1) * width; });
    out.array<std::uint8_t>("types", cells, [&](auto) { return width == 3 ? VTK_TRIANGLE : VTK_TETRA; });
    xml << "</Cells>\n";
    const auto fields = [&](auto location, std::size_t count, auto at) {
        for (const auto& field : mesh.get_list_scalar_functions()) {
            if (field->get_location_type() != location) {
                continue;
            }
            const auto& name = field->get_name();
            out.array(name, count, [&](auto i) { return at(i).get_scalar_data(name); });
        }
        for (const auto& field : mesh.get_list_vector_functions()) {
            if (field->get_location_type() != location) {
                continue;
            }
            const auto& name = field->get_name();
            out.array(name, count, [&](auto i) { return at(i).get_vector_data(name); }, 3);
        }
    };
    xml << "<PointData>\n";
    fields(mesh::DataLocationType::vertex, vertices.size(), [&](auto i) -> const auto& { return vertices[i]; });
    xml << "</PointData>\n<CellData>\n";
    fields(mesh::DataLocationType::cell, cells, [&](auto i) -> const auto& { return *list_bulk_elements[i]; });
    if (!diagnostics.empty()) {
        auto field = [&](const char* name, auto member, int n = 1) {
            out.array(name, cells, [&](auto i) { return diagnostics[i].*member; }, n);
        };
        using D = device_cell_diagnostics;
        field("electric_field_V_per_m", &D::electric_field_V_per_m, 3);
        if (averages) {
            field("particle_local_count", &D::count);
            field("particle_local_total_weight", &D::weight);
            field("particle_local_average_energy_eV", &D::average_energy_eV);
            field("particle_local_average_speed_m_per_s", &D::average_speed_m_per_s);
            field("particle_local_current_density_A_per_m2", &D::current_density_A_per_m2, 3);
            field("particle_local_average_mobility_m2_per_V_s", &D::mobility);
            field("particle_local_average_diffusion_m2_per_s", &D::diffusion);
            field("particle_local_average_electric_field_norm_V_per_m", &D::mean_field);
        }
    }
    xml << "</CellData>\n";
    out.finish();
}

void write_vtk_time_collection(const std::filesystem::path& filename, std::vector<vtk_time_series_record> records) {
    std::sort(records.begin(), records.end(), [](const auto& lhs, const auto& rhs) {
        return lhs.m_time_s < rhs.m_time_s;
    });
    std::ofstream stream(filename);
    if (!stream) throw std::runtime_error("Could not open VTK collection file: " + filename.string());
    stream << std::setprecision(std::numeric_limits<double>::max_digits10)
           << "<?xml version=\"1.0\"?>\n"
              "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
              "  <Collection>\n";
    for (const auto& record : records) {
        stream << "    <DataSet timestep=\"" << record.m_time_s << "\" group=\"\" part=\"0\" file=\""
               << record.m_filename << "\"/>\n";
    }
    stream << "  </Collection>\n</VTKFile>\n";
    stream.close();
    if (!stream) throw std::runtime_error("Could not write VTK collection file: " + filename.string());
}

}  // namespace file

}  // namespace uepm
