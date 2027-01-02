#include "device_visualization.hpp"

#include <fmt/format.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>

#include "materials.hpp"
#include "physical_constants.hpp"
#include "vtkWriter.hpp"
#include "vtk_xml.hpp"

namespace uepm::device_io {
namespace fs = std::filesystem;
namespace {
// Publish complete files so a concurrent ParaView reload never reads partial XML.
template <class Write>
void publish_file(const fs::path& destination, Write write) {
    const fs::path temp = destination.string() + ".tmp";
    if (fs::exists(temp) || fs::is_symlink(temp)) {
        throw std::runtime_error("Temporary visualization path already in use: " + temp.string());
    }
    try {
        write(temp);
        fs::rename(temp, destination);
    } catch (...) {
        std::error_code ignored;
        fs::remove(temp, ignored);
        throw;
    }
}

using mesh::vector3;
constexpr double missing_value = std::numeric_limits<double>::quiet_NaN();

struct Sample {
    ParticleState state;
    vector3       field;
    double        temperature;
    double        doping;
    double        charge() const { return (state.hole ? 1 : -1) * constants::q_e * state.weight; }
};

// Vertex fields are registered in solver units. Only expose the device schema.
void write_points(file::VtkXml& out, const mesh::mesh& device, const VisualizationOptions& options) {
    const auto& vertices = device.get_list_vertices();
    const auto  n        = vertices.size();
    const auto  scalars  = device.get_list_scalar_functions();
    const auto  vectors  = device.get_list_vector_functions();
    auto        has      = [](const auto& fields, const std::string& name) {
        return std::any_of(fields.begin(), fields.end(), [&](const auto& f) {
            return f->get_location_type() == mesh::DataLocationType::vertex && f->get_name() == name;
        });
    };
    auto scalar = [&](const std::string& source, const char* name, double scale = 1.) {
        if (has(scalars, source)) {
            out.array(name, n, [&](auto i) { return vertices[i].get_scalar_data(source) * scale; });
        }
    };
    auto gradient = [&](const std::string& source, const char* name, const char* norm) {
        if (has(vectors, source)) {
            // FEM stores the negative gradient per cm.
            out.array(name, n, [&](auto i) { return vertices[i].get_vector_data(source) * options.field_scale; }, 3);
            scalar(source + "_norm", norm, options.field_scale);
        }
    };
    if (options.electrostatics) {
        scalar("PoissonSolution", "potential_V");
        gradient("PoissonSolution_gradient", "electric_field_V_per_m", "electric_field_norm_V_per_m");
    }
    if (options.weighting_field) {
        scalar("RamoUnitaryPotential", "weighting_potential");
        gradient("RamoUnitaryPotential_gradient", "weighting_field_1_per_m", "weighting_field_norm_1_per_m");
    }
    if (options.materials) {
        scalar("Temperature", "lattice_temperature_K");
    }
    if (options.doping) {
        scalar("DonorConcentration", "donor_density_cm_3");
        scalar("AcceptorConcentration", "acceptor_density_cm_3");
        scalar("DopingConcentration", "net_doping_cm_3");
    }
    scalar("MCC_ElectronDensity", "electron_density_cm_3");
    scalar("MCC_HoleDensity", "hole_density_cm_3");
    if (options.charge_density) {
        constexpr double charge = constants::q_e * 1e6;
        scalar("MCC_Density", "net_mobile_density_cm_3");
        scalar("DopingConcentration", "fixed_charge_density_C_per_m3", charge);
        scalar("MCC_Density", "mobile_charge_density_C_per_m3", charge);
        if (has(scalars, "MCC_Density") && has(scalars, "DopingConcentration")) {
            out.array("space_charge_density_C_per_m3", n, [&](auto i) {
                return vertices[i].get_space_charge() * charge;
            });
        }
    }
}

struct Moments {
    std::size_t count{};
    double      weight{}, kinetic_weight{}, energy{}, speed{};
    vector3     velocity{}, current{};

    void add(const ParticleState& row, const vector3& v, double speed_m_per_s) {
        ++count;
        weight += row.weight;
        speed += row.weight * speed_m_per_s;
        velocity += row.weight * v;
        current += ((row.hole ? 1 : -1) * constants::q_e * row.weight) * v;
        if (row.model != Transport::ADMC) {
            kinetic_weight += row.weight;
            energy += row.weight * row.energy_eV;
        }
    }
};

struct Cell {
    double                volume{};
    std::int64_t          region{};
    VisualizationMaterial material{};
    vector3               field{};
};

struct TransportStats {
    double admc{}, pbmc{}, fbmc{}, mobility{}, diffusion{}, field_norm{};
};

double mean(double sum, double weight) { return weight > 0 ? sum / weight : missing_value; }

class Snapshot final : public ParticleSink {
    const VisualizationOptions&                           options;
    std::unordered_map<const mesh::element*, std::size_t> indices;
    std::vector<Sample>                                   samples;
    std::vector<Cell>                                     cells;
    std::vector<Moments>                                  total, electrons, holes;
    std::vector<TransportStats>                           transport;

    vector3 field_at(const mesh::element& element, const vector3& p) const {
        if (options.constant_field_V_per_m) {
            return options.constant_field_V_per_m->as<vector3>();
        }
        return element.interpolate_electric_field_at_location(p) * options.field_scale;
    }

    void write_moments(file::VtkXml& out, const std::vector<Moments>& data, const std::string& prefix) const {
        const auto n = data.size();
        out.array<std::int64_t>(prefix + "particle_count", n, [&](auto i) { return data[i].count; });
        out.array(prefix + (prefix.empty() ? "particle_weight_sum" : "weight_sum"), n, [&](auto i) {
            return data[i].weight;
        });
        if (options.method != Method::ADMC) {
            out.array(prefix + "mean_energy_eV", n, [&](auto i) {
                return mean(data[i].energy, data[i].kinetic_weight);
            });
        }
        out.array(prefix + "mean_speed_m_per_s", n, [&](auto i) { return mean(data[i].speed, data[i].weight); });
        if (!prefix.empty()) {
            out.array(
                prefix + "mean_velocity_m_per_s",
                n,
                [&](auto i) { return data[i].velocity * mean(1., data[i].weight); },
                3);
        }
        out.array(
            prefix + "current_density_A_per_m2",
            n,
            [&](auto i) { return data[i].current * mean(1., cells[i].volume); },
            3);
    }

    void write_cells(file::VtkXml& out) const {
        const auto n = cells.size();
        if (options.electrostatics) {
            out.array("cell_electric_field_V_per_m", n, [&](auto i) { return cells[i].field; }, 3);
        }
        if (options.materials) {
            out.array<std::int64_t>("region_id", n, [&](auto i) { return cells[i].region; });
            out.array<std::int64_t>("material_id", n, [&](auto i) { return cells[i].material.id; });
            out.array("relative_permittivity", n, [&](auto i) { return cells[i].material.permittivity; });
            out.array("cell_volume_m3", n, [&](auto i) { return cells[i].volume; });
        }
        if (options.averages) {
            write_moments(out, total, "");
            out.array("mean_particle_field_norm_V_per_m", n, [&](auto i) {
                return mean(transport[i].field_norm, total[i].weight);
            });
            if (options.method == Method::ADMC || options.method == Method::MMMC) {
                out.array("mean_mobility_m2_per_V_s", n, [&](auto i) {
                    return mean(transport[i].mobility, transport[i].admc);
                });
                out.array("mean_diffusion_m2_per_s", n, [&](auto i) {
                    return mean(transport[i].diffusion, transport[i].admc);
                });
            }
        }
        if (options.carrier_resolved) {
            write_moments(out, electrons, "electron_");
            write_moments(out, holes, "hole_");
        }
        if (options.model_fractions && (options.method == Method::MMMC || options.method == Method::HBMC)) {
            auto fraction = [&](const char* name, double TransportStats::* member) {
                out.array(name, n, [&](auto i) {
                    const auto& t = transport[i];
                    return mean(t.*member, t.admc + t.pbmc + t.fbmc);
                });
            };
            fraction("pbmc_weight_fraction", &TransportStats::pbmc);
            if (options.method == Method::MMMC) {
                fraction("admc_weight_fraction", &TransportStats::admc);
            } else {
                fraction("fbmc_weight_fraction", &TransportStats::fbmc);
            }
        }
    }

 public:
    Snapshot(const mesh::mesh&                         device,
             const VisualizationOptions&               settings,
             const std::vector<VisualizationMaterial>& materials)
        : options(settings) {
        const double scale = (device.get_dimension() == 2 ? options.depth_um : 1.) * 1e-18;
        // Match mesh::get_list_bulk_element ordering, including noncontiguous region IDs.
        const auto& regions = device.get_list_bulk_region();
        for (std::size_t r = 0; r < regions.size(); ++r) {
            const auto& region   = regions[r];
            const auto  material = options.materials ? materials.at(r) : VisualizationMaterial{};
            region.for_each_element([&](const mesh::element& element) {
                if (options.averages || options.carrier_resolved || options.model_fractions) {
                    indices.emplace(&element, cells.size());
                }
                auto& cell    = cells.emplace_back();
                cell.volume   = std::abs(element.get_measure()) * scale;
                cell.region   = region.get_index();
                cell.material = material;
                if (options.electrostatics) {
                    cell.field = field_at(element, element.get_barycenter());
                }
            });
        }
        if (options.averages) {
            total.resize(cells.size());
        }
        if (options.averages || options.model_fractions) {
            transport.resize(cells.size());
        }
        if (options.carrier_resolved) {
            electrons.resize(cells.size());
            holes.resize(cells.size());
        }
    }

    void write(const ParticleState& row, const mesh::element* element) override {
        if (!element) {
            throw std::invalid_argument("Active visualization particle has no containing element");
        }
        const auto position = row.position_um.as<vector3>();
        const auto field    = options.particles || options.averages ? field_at(*element, position) : vector3{};
        if (options.particles) {
            samples.emplace_back(row,
                                 field,
                                 element->interpolate_temperature_at_location(position),
                                 element->interpolate_doping_at_location(position));
        }
        if (!options.averages && !options.carrier_resolved && !options.model_fractions) {
            return;
        }
        const auto i        = indices.at(element);
        const auto velocity = row.velocity_m_per_s.as<vector3>();
        const auto speed    = velocity.norm();
        if (options.averages) {
            total[i].add(row, velocity, speed);
        }
        if (options.carrier_resolved) {
            (row.hole ? holes : electrons)[i].add(row, velocity, speed);
        }
        if (!transport.empty()) {
            auto& t = transport[i];
            if (options.averages) {
                t.field_norm += row.weight * field.norm();
            }
            switch (row.model) {
                case Transport::ADMC:
                    t.admc += row.weight;
                    t.mobility += row.weight * row.mobility;
                    t.diffusion += row.weight * row.diffusion;
                    break;
                case Transport::PBMC:
                    t.pbmc += row.weight;
                    break;
                case Transport::FBMC:
                    t.fbmc += row.weight;
                    break;
            }
        }
    }

    void mesh_file(const mesh::mesh& device, const fs::path& path) const {
        file::export_as_vtu(device,
                            path.string(),
                            options.binary,
                            [&](file::VtkXml& out, mesh::DataLocationType location) {
                                if (location == mesh::DataLocationType::vertex) {
                                    write_points(out, device, options);
                                } else {
                                    write_cells(out);
                                }
                            });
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
    if (options_.particles) {
        fs::create_directories(directory_ / "particles");
    }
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
    if (options_.materials && materials_.empty()) {
        const auto repository = options_.material_root.empty() ? physics::material_repository{}
                                                               : physics::material_repository{options_.material_root};
        const auto db         = repository.load_all_materials();
        for (const auto& region : device.get_list_bulk_region()) {
            const auto name = region.get_material();
            if (db.contains(name)) {
                const auto& material = db.require(name);
                const auto  eps      = material.static_relative_permittivity;
                materials_.push_back({static_cast<std::int64_t>(material.id), eps > 0 ? eps : missing_value});
            } else {
                materials_.push_back({-1, missing_value});
            }
        }
    }
    Snapshot snapshot(device, options_, materials_);
    if (options_.particles || options_.averages || options_.carrier_resolved || options_.model_fractions) {
        particles(snapshot);
    }
    snapshot.mesh_file(device, directory_ / "mesh" / mesh_name(step));
    if (options_.particles) {
        snapshot.particle_file(directory_ / "particles" / particle_name(step));
    }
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
    publish_series();
    if (frames_.size() == 1) {
        publish_file(directory_ / "open_scene.py", [&](const auto& path) { write_scene(path); });
    }
}

void Visualization::publish_series() const {
    std::vector<file::vtk_time_series_record> meshes, particles;
    for (const auto& frame : frames_) {
        meshes.push_back({frame.time, mesh_name(frame.step)});
        if (options_.particles) {
            particles.push_back({frame.time, particle_name(frame.step)});
        }
    }
    publish_file(directory_ / "mesh/mesh.pvd",
                 [&](const auto& path) { file::write_vtk_time_collection(path, std::move(meshes)); });
    if (options_.particles) {
        publish_file(directory_ / "particles/particles.pvd",
                     [&](const auto& path) { file::write_vtk_time_collection(path, std::move(particles)); });
    }
}

void Visualization::write_scene(const fs::path& path) const {
    std::ofstream script;
    script.exceptions(std::ios::badbit | std::ios::failbit);
    script.open(path);
    script << R"PY(from pathlib import Path
from paraview.simple import ColorBy, GetActiveViewOrCreate, GetAnimationScene, OpenDataFile, Render, ResetCamera, Show

directory = Path(__file__).resolve().parent if "__file__" in globals() else Path()PY"
           << std::quoted(fs::absolute(directory_).generic_string()) << R"PY()
mesh = OpenDataFile(str(directory / "mesh" / "mesh.pvd"))
readers = [mesh]
has_particles = )PY"
           << (options_.particles ? "True" : "False") << R"PY(
if has_particles:
    particles = OpenDataFile(str(directory / "particles" / "particles.pvd"))
    readers.append(particles)
view = GetActiveViewOrCreate("RenderView")
display_mesh = Show(mesh, view)
display_mesh.Representation = "Surface"
mesh.UpdatePipeline()
for association, arrays, name in (
    ("POINTS", mesh.PointData, "potential_V"),
    ("CELLS", mesh.CellData, "cell_electric_field_V_per_m"),
    ("POINTS", mesh.PointData, "net_doping_cm_3"),
    ("POINTS", mesh.PointData, "electron_density_cm_3"),
    ("CELLS", mesh.CellData, "region_id"),
):
    if name in arrays.keys():
        ColorBy(display_mesh, (association, name))
        display_mesh.RescaleTransferFunctionToDataRange(True, False)
        break
if has_particles:
    display = Show(particles, view)
    display.Representation = "Points"
    display.PointSize = 6
    ColorBy(display, ("POINTS", "particle_type"))

def refresh_scene():
    """Reload the active collections and jump to their latest shared frame."""
    from paraview.simple import ReloadFiles
    for reader in readers:
        ReloadFiles(reader)
        reader.UpdatePipelineInformation()
    scene = GetAnimationScene()
    scene.UpdateAnimationUsingDataTimeSteps()
    shared = set.intersection(*(set(reader.TimestepValues) for reader in readers))
    if shared:
        scene.AnimationTime = max(shared)
    Render(view)

GetAnimationScene().UpdateAnimationUsingDataTimeSteps()
ResetCamera(view)
Render(view)
)PY";
    script.close();
}
}  // namespace uepm::device_io
