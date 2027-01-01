#include "device_visualization.hpp"

#include <fmt/format.h>

#include <cmath>
#include <limits>
#include <unordered_map>

#include "physical_constants.hpp"
#include "vtkWriter.hpp"
#include "vtk_xml.hpp"

namespace uepm::device_io {
namespace fs = std::filesystem;
namespace {
using mesh::vector3;
constexpr double missing_value = std::numeric_limits<double>::quiet_NaN();

struct Sample {
    ParticleState state;
    vector3       field;
    double        temperature;
    double        doping;
    double        charge() const { return (state.hole ? 1 : -1) * constants::q_e * state.weight; }
};

class Snapshot final : public ParticleSink {
    const VisualizationOptions&                           options;
    std::unordered_map<const mesh::element*, std::size_t> indices;
    std::vector<Sample>                                   samples;
    std::vector<file::device_cell_diagnostics>            cells;

    vector3 field_at(const mesh::element& element, const vector3& p) const {
        if (options.constant_field_V_per_m) {
            return options.constant_field_V_per_m->as<vector3>();
        }
        return element.interpolate_electric_field_at_location(p) * options.field_scale;
    }

 public:
    Snapshot(const mesh::mesh& device, const VisualizationOptions& settings) : options(settings) {
        const auto elements = device.get_list_bulk_element();
        cells.resize(elements.size());
        for (std::size_t i = 0; i < elements.size(); ++i) {
            const auto& cell = *elements[i];
            indices.emplace(&cell, i);
            cells[i].electric_field_V_per_m = field_at(cell, cell.get_barycenter());
        }
    }

    void write(const ParticleState& row, const mesh::element* element) override {
        if (!element) {
            throw std::invalid_argument("Active visualization particle has no containing element");
        }
        const auto position = row.position_um.as<vector3>();
        auto&      sample   = samples.emplace_back(row,
                                            field_at(*element, position),
                                            element->interpolate_temperature_at_location(position),
                                            element->interpolate_doping_at_location(position));
        if (!options.averages) {
            return;
        }
        auto&      cell     = cells.at(indices.at(element));
        const auto velocity = row.velocity_m_per_s.as<vector3>();
        ++cell.count;
        cell.weight += row.weight;
        cell.average_speed_m_per_s += row.weight * velocity.norm();
        cell.mean_field += row.weight * sample.field.norm();
        cell.current_density_A_per_m2 += sample.charge() * velocity;
        if (row.model == Transport::ADMC) {
            cell.admc_weight += row.weight;
            cell.mobility += row.weight * row.mobility;
            cell.diffusion += row.weight * row.diffusion;
        } else {
            cell.average_energy_eV += row.weight * row.energy_eV;
        }
    }

    void mesh_file(const mesh::mesh& device, const fs::path& path) {
        if (options.averages) {
            for (const auto& [element, index] : indices) {
                auto&      cell            = cells[index];
                const auto kinetic         = cell.weight - cell.admc_weight;
                cell.average_energy_eV     = kinetic > 0 ? cell.average_energy_eV / kinetic : missing_value;
                cell.mobility              = cell.admc_weight > 0 ? cell.mobility / cell.admc_weight : missing_value;
                cell.diffusion             = cell.admc_weight > 0 ? cell.diffusion / cell.admc_weight : missing_value;
                cell.average_speed_m_per_s = cell.weight > 0 ? cell.average_speed_m_per_s / cell.weight : missing_value;
                cell.mean_field            = cell.weight > 0 ? cell.mean_field / cell.weight : missing_value;
                const auto volume =
                    std::abs(element->get_measure()) * (device.get_dimension() == 2 ? options.depth_um : 1.0) * 1e-18;
                if (volume > 0) {
                    cell.current_density_A_per_m2 /= volume;
                }
            }
        }
        file::export_as_vtu(device, path.string(), cells, options.binary, options.averages);
    }

    void particle_file(const fs::path& path) const {
        file::VtkXml out(path, "PolyData", options.binary);
        auto&        xml = out.xml;
        const auto   n   = samples.size();
        xml << "<Piece NumberOfPoints=\"" << n << "\" NumberOfVerts=\"" << n
            << "\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n"
               "<PointData GlobalIds=\"particle_index\" Scalars=\"particle_type\" Vectors=\"velocity_m_per_s\">\n";
        auto integer = [&](const char* name, auto get) {
            out.array<std::int64_t>(name, n, [&](auto i) { return get(samples[i].state); });
        };
        auto scalar = [&](const char* name, auto get) {
            out.array(name, n, [&](auto i) { return get(samples[i].state); });
        };
        integer("particle_index", [](const auto& r) { return r.id; });
        integer("particle_type", [](const auto& r) { return r.hole ? 1 : 0; });
        integer("transport_model", [](const auto& r) {
            return r.model == Transport::PBMC ? 0 : r.model == Transport::ADMC ? 1 : 2;
        });
        integer("valley_index",
                [](const auto& r) { return r.model == Transport::PBMC ? static_cast<std::int64_t>(r.valley) : -1; });
        integer("band_index",
                [](const auto& r) { return r.model == Transport::FBMC ? static_cast<std::int64_t>(r.band) : -1; });
        scalar("time_s", [](const auto& r) { return r.time_s; });
        scalar("weight", [](const auto& r) { return r.weight; });
        scalar("energy_eV", [](const auto& r) { return r.model == Transport::ADMC ? missing_value : r.energy_eV; });
        scalar("gamma_eV", [](const auto& r) { return r.model == Transport::PBMC ? r.gamma_eV : missing_value; });
        scalar("mobility_m2_per_V_s",
               [](const auto& r) { return r.model == Transport::ADMC ? r.mobility : missing_value; });
        scalar("diffusion_m2_per_s",
               [](const auto& r) { return r.model == Transport::ADMC ? r.diffusion : missing_value; });
        out.array("signed_charge_C", n, [&](auto i) { return samples[i].charge(); });
        out.array("lattice_temperature_K", n, [&](auto i) { return samples[i].temperature; });
        out.array("doping_concentration_cm_3", n, [&](auto i) { return samples[i].doping; });
        out.array("electric_field_norm_V_per_m", n, [&](auto i) { return samples[i].field.norm(); });
        out.array("electric_field_V_per_m", n, [&](auto i) { return samples[i].field; }, 3);
        const vector3 unavailable{missing_value, missing_value, missing_value};
        auto vector = [&](const char* name, Components ParticleState::* member, std::optional<Transport> model = {}) {
            out.array(
                name,
                n,
                [&](std::size_t i) {
                    const auto& row = samples[i].state;
                    return model && row.model != *model ? unavailable : (row.*member).as<vector3>();
                },
                3);
        };
        vector("velocity_m_per_s", &ParticleState::velocity_m_per_s);
        vector("drift_velocity_m_per_s", &ParticleState::drift_m_per_s, Transport::ADMC);
        vector("local_k_1_per_m", &ParticleState::k_per_m, Transport::PBMC);
        vector("k_1_per_m", &ParticleState::k_per_m, Transport::FBMC);
        xml << "</PointData>\n<Points>\n";
        vector("position_um", &ParticleState::position_um);
        xml << "</Points>\n<Verts>\n";
        out.array<std::int64_t>("connectivity", n, [](auto i) { return i; });
        out.array<std::int64_t>("offsets", n, [](auto i) { return i + 1; });
        xml << "</Verts>\n";
        out.finish();
    }
};

std::string mesh_name(std::size_t step) { return fmt::format("mesh_{:012d}.vtu", step); }
std::string particle_name(std::size_t step) { return fmt::format("particles_{:012d}.vtp", step); }
}  // namespace

Visualization::Visualization(fs::path directory, VisualizationOptions options)
    : directory_(std::move(directory)),
      options_(options) {
    if (!options.frequency) {
        throw std::invalid_argument("Visualization frequency must be positive");
    }
    fs::create_directories(directory_ / "mesh");
    fs::create_directories(directory_ / "particles");
}

bool Visualization::due(std::size_t step, bool final) const {
    return (frames_.empty() || step != frames_.back().step) && (step % options_.frequency == 0 || final);
}

void Visualization::frame(std::size_t                               step,
                          double                                    time_s,
                          const mesh::mesh&                         device,
                          const std::function<void(ParticleSink&)>& particles) {
    if (!frames_.empty() && step == frames_.back().step) {
        return;
    }
    if (device.get_dimension() == 2 && !(options_.depth_um > 0)) {
        throw std::invalid_argument("Visualization requires a positive effective depth");
    }
    Snapshot snapshot(device, options_);
    particles(snapshot);
    snapshot.mesh_file(device, directory_ / "mesh" / mesh_name(step));
    snapshot.particle_file(directory_ / "particles" / particle_name(step));
    if (options_.x_cut) {
        const auto       box = device.get_bounding_box();
        constexpr double dx  = 1e-3;
        const auto       ny  = static_cast<std::size_t>((box.get_y_max() - box.get_y_min()) / dx) + 1;
        const auto       nz =
            device.get_dimension() == 3 ? static_cast<std::size_t>((box.get_z_max() - box.get_z_min()) / dx) + 1 : 1;
        device.export_x_profile((directory_ / "mesh" / fmt::format("mesh_x_cut_{:012d}.csv", step)).string(),
                                dx,
                                ny,
                                nz);
    }
    frames_.push_back({step, time_s});
}

void Visualization::finish() {
    std::vector<file::vtk_time_series_record> meshes, particles;
    for (const auto& frame : frames_) {
        meshes.push_back({frame.time, mesh_name(frame.step)});
        particles.push_back({frame.time, particle_name(frame.step)});
    }
    file::write_vtk_time_collection(directory_ / "mesh/mesh.pvd", std::move(meshes));
    file::write_vtk_time_collection(directory_ / "particles/particles.pvd", std::move(particles));
    std::ofstream script;
    script.exceptions(std::ios::badbit | std::ios::failbit);
    script.open(directory_ / "open_scene.py");
    script << R"PY(from pathlib import Path
from paraview.simple import ColorBy, GetActiveViewOrCreate, GetAnimationScene, OpenDataFile, Render, ResetCamera, Show

directory = Path(__file__).resolve().parent if "__file__" in globals() else Path()PY"
           << std::quoted(fs::absolute(directory_).generic_string()) << R"PY()
mesh = OpenDataFile(str(directory / "mesh" / "mesh.pvd"))
particles = OpenDataFile(str(directory / "particles" / "particles.pvd"))
view = GetActiveViewOrCreate("RenderView")
display_mesh = Show(mesh, view)
display_mesh.Representation = "Surface"
ColorBy(display_mesh, ("POINTS", "PoissonSolution"))
display = Show(particles, view)
display.Representation = "Points"
display.PointSize = 6
ColorBy(display, ("POINTS", "particle_type"))
GetAnimationScene().UpdateAnimationUsingDataTimeSteps()
ResetCamera(view)
Render(view)
)PY";
    script.close();
}
}  // namespace uepm::device_io
