#include "fbmc_device_runner.hpp"

#include <fmt/core.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <memory>
#include <random>
#include <stdexcept>
#include <vector>

#include "electron_phonon.hpp"
#include "epm_material.hpp"
#include "keldysh_impactio.hpp"
#include "materials.hpp"
#include "msh_file.hpp"
#include "unit_conversion.hpp"
#include "vtkWriter.hpp"

namespace uepm::fbmc {
namespace {

void require_file(const std::string& filename, const char* description) {
    if (filename.empty() || !std::filesystem::is_regular_file(filename)) {
        throw std::runtime_error(std::string(description) + " does not exist: " + filename);
    }
}

}  // namespace

void write_device_paraview_scene(const std::filesystem::path& directory, const std::string& particle_scalar,
                                 std::optional<std::pair<double, double>> color_range) {
    const auto filename = directory / "open_scene.py";
    std::ofstream script(filename);
    script << R"PY(from pathlib import Path
from paraview.simple import ColorBy, GetActiveViewOrCreate, GetAnimationScene, OpenDataFile, Render, ResetCamera, Show

directory = Path(__file__).resolve().parent if "__file__" in globals() else Path()PY"
           << std::quoted(std::filesystem::absolute(directory).lexically_normal().generic_string()) << R"PY()
mesh = OpenDataFile(str(directory / "mesh" / "mesh.pvd"))
particles = OpenDataFile(str(directory / "particles" / "particles.pvd"))
view = GetActiveViewOrCreate("RenderView")
mesh_display = Show(mesh, view)
mesh_display.Representation = "Wireframe"
particle_display = Show(particles, view)
particle_display.Representation = "Points"
particle_display.PointSize = 7
ColorBy(particle_display, ("POINTS", )PY" << std::quoted(particle_scalar) << "))\n";
    if (color_range) {
        script << "from paraview.simple import GetColorTransferFunction\n"
               << "lookup = GetColorTransferFunction(" << std::quoted(particle_scalar) << ")\n"
               << "lookup.RescaleTransferFunction(" << color_range->first << ", " << color_range->second << ")\n";
    }
    script << R"PY(GetAnimationScene().UpdateAnimationUsingDataTimeSteps()
ResetCamera(view)
Render(view)
)PY";
    script.close();
    if (!script) throw std::runtime_error("Could not write ParaView scene: " + filename.string());
}

void add_collecting_contacts(device::device& simulation_device,
                  mesh::mesh&     device_mesh,
                  const std::vector<std::string>& names) {
    const double margin = std::max(1.0e-8 * device_mesh.get_bounding_box().get_diagonal_size(), 1.0e-10);
    for (const auto& name : names) {
        const auto* region = device_mesh.get_p_region(name);
        if (region == nullptr || region->get_region_type() != mesh::RegionType::contact) {
            throw std::invalid_argument("Unknown or non-contact mesh region: " + name);
        }
        const auto box = region->compute_bounding_box();
        simulation_device.add_contact(name,
                                      {box.get_x_min() - margin, box.get_y_min() - margin, box.get_z_min() - margin},
                                      {box.get_x_max() + margin, box.get_y_max() + margin, box.get_z_max() + margin});
    }
}

std::unique_ptr<mesh_bz::ElectronPhonon> load_bz_transport(
    const fbmc_device_run_config&                  config,
    const pseudopotential::epm_material&           material,
    const physics::material_repository&            repository,
    particle_type                                  type) {
    const std::string& rates = type == particle_type::electron ? config.m_electron_rates_file
                                                                : config.m_hole_rates_file;
    if (rates.empty()) return nullptr;
    require_file(rates, type == particle_type::electron ? "Electron rate file" : "Hole rate file");
    auto bz = std::make_unique<mesh_bz::ElectronPhonon>(material);
    bz->set_domain_mode(config.m_bz_domain_mode);
    bz->set_number_threads_mesh_ops(static_cast<int>(config.m_options.m_nb_threads));
    bz->set_max_energy_global(config.m_options.m_max_energy_eV);
    bz->read_mesh_geometry_from_msh_file(config.m_bz_mesh_file);
    bz->build_search_tree();
    bz->read_mesh_bands_from_msh_file(config.m_bz_mesh_file,
                                      config.m_conduction_bands,
                                      config.m_valence_bands,
                                      true,
                                      type == particle_type::hole);
    const auto mesh_type = type == particle_type::electron ? mesh_bz::MeshParticleType::conduction
                                                           : mesh_bz::MeshParticleType::valence;
    bz->set_particle_type(mesh_type);
    bz->set_nb_bands_elph(bz->get_number_bands(mesh_type));
    bz->set_temperature(config.m_options.m_lattice_temperature_K);
    bz->load_phonon_parameters(repository, config.m_phonon_parameter_set);
    bz->read_phonon_scattering_rates_from_file(rates);
    return bz;
}

namespace {

void initialize_from_doping(device_fbmc_simulation& simulation,
                            mesh::mesh&              device_mesh,
                            const fbmc_device_run_config& config) {
    if (!config.m_initialize_from_doping) return;
    if (!(config.m_initial_particle_weight > 0.0) || !(config.m_effective_depth_um > 0.0)) {
        throw std::invalid_argument("Doping initialization weight and effective depth must be positive");
    }
    const double volume_conversion = device_mesh.get_dimension() == 3
                                         ? units::micron3_to_cm3
                                         : units::micron3_to_cm3 * config.m_effective_depth_um;
    const double donors = volume_conversion * device_mesh.integrate_over_mesh("DonorConcentration");
    const double acceptors = volume_conversion * device_mesh.integrate_over_mesh("AcceptorConcentration");
    if (!std::isfinite(donors) || !std::isfinite(acceptors)) {
        throw std::invalid_argument("Doping initialization requires finite DonorConcentration and AcceptorConcentration fields");
    }
    const double planned_electrons = std::floor(std::max(0.0, donors) / config.m_initial_particle_weight);
    const double planned_holes = std::floor(std::max(0.0, acceptors) / config.m_initial_particle_weight);
    fmt::print("Initializing FBMC particles from doping: {:.0f} electrons, {:.0f} holes (weight {:.6g})\n",
               planned_electrons, planned_holes, config.m_initial_particle_weight);
    std::fflush(stdout);
    const auto available_slots = config.m_options.m_max_number_particles - simulation.number_of_particles();
    if (planned_electrons + planned_holes > static_cast<double>(available_slots)) {
        throw std::invalid_argument("Doping initialization exceeds simulation.max_particles. Increase particles.initial_weight or the particle limit.");
    }
    const auto electron_count = static_cast<std::size_t>(planned_electrons);
    const auto hole_count = static_cast<std::size_t>(planned_holes);
    if ((electron_count > 0 && config.m_electron_rates_file.empty()) ||
        (hole_count > 0 && config.m_hole_rates_file.empty())) {
        throw std::invalid_argument("Doping initialization requires scattering rates for each carrier type it creates");
    }
    std::minstd_rand rng(static_cast<unsigned int>(config.m_options.m_random_seed));
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    const auto box = device_mesh.get_bounding_box();
    const double max_donor = device_mesh.get_argmax_max_of_function("DonorConcentration").second;
    const double max_acceptor = device_mesh.get_argmax_max_of_function("AcceptorConcentration").second;
    const auto place = [&](std::size_t count, const std::string& field, double maximum, particle_type type) {
        if (count == 0) return;
        using clock = std::chrono::steady_clock;
        const auto start = clock::now();
        auto last_report = start;
        const auto label = type == particle_type::electron ? "electrons" : "holes";
        const auto report = [&](std::size_t created, clock::time_point now) {
            const auto elapsed = std::chrono::duration<double>(now - start).count();
            fmt::print("FBMC doping initialization: {}/{} {} ({:.1f}%) | elapsed {:.1f} s\n",
                       created, count, label, 100.0 * static_cast<double>(created) / static_cast<double>(count), elapsed);
            std::fflush(stdout);
        };
        std::size_t created = 0;
        std::size_t trials = 0;
        while (created < count && trials++ < 1000 * std::max<std::size_t>(count, 1)) {
            auto position = box.draw_uniform_random_point_inside_box(rng);
            if (device_mesh.get_dimension() == 2) position.to_2d_inplace();
            const double density = device_mesh.interpolate_scalar_at_location(field, position);
            if (maximum > 0.0 && density > 0.0 && unit(rng) <= density / maximum) {
                try {
                    simulation.add_particle_at_position(position, type, config.m_initial_particle_weight);
                    ++created;
                } catch (const std::invalid_argument&) {
                }
            }
            const auto now = clock::now();
            if (created < count && now - last_report >= std::chrono::seconds(2)) {
                report(created, now);
                last_report = now;
            }
        }
        if (created != count) throw std::runtime_error("Could not place all doping-initialized FBMC particles");
        report(created, clock::now());
    };
    place(electron_count, "DonorConcentration", max_donor, particle_type::electron);
    place(hole_count, "AcceptorConcentration", max_acceptor, particle_type::hole);
}

}  // namespace

void run_fbmc_device(const fbmc_device_run_config& input_config) {
    auto config = input_config;
    require_file(config.m_device_mesh_file, "Device mesh");
    require_file(config.m_bz_mesh_file, "BZ mesh");
    const physics::material_repository repository = config.m_material_root.empty()
                                                        ? physics::material_repository{}
                                                        : physics::material_repository{config.m_material_root};
    if (config.m_options.m_enable_impact_ionization) {
        config.m_options.m_impact_ionization_model =
            load_keldysh_impact_ionization(repository, config.m_material_symbol, "keldysh");
    }
    config.m_options.validate();

    file::msh_file device_file(config.m_device_mesh_file);
    device_file.read_mesh();
    device_file.read_states();
    auto* device_mesh = device_file.get_p_mesh();
    if (device_mesh == nullptr || (device_mesh->get_dimension() != 2 && device_mesh->get_dimension() != 3)) {
        throw std::runtime_error("FBMC device mesh must be two- or three-dimensional");
    }
    device::device simulation_device(device_mesh);
    add_collecting_contacts(simulation_device, *device_mesh, config.m_collecting_contacts);

    pseudopotential::Materials materials;
    materials.load_material(repository, config.m_material_symbol, "chel");
    const auto material = materials.materials.at(config.m_material_symbol);
    auto electrons = load_bz_transport(config, material, repository, particle_type::electron);
    auto holes = load_bz_transport(config, material, repository, particle_type::hole);

    std::filesystem::create_directories(config.m_output_directory);
    std::filesystem::create_directories(std::filesystem::path(config.m_output_directory) / "particles");
    std::filesystem::create_directories(std::filesystem::path(config.m_output_directory) / "mesh");
    device_fbmc_simulation simulation(simulation_device, electrons.get(), holes.get(), config.m_options);
    {
        std::ofstream manifest(std::filesystem::path(config.m_output_directory) / "run_info.txt");
        manifest << "name = " << config.m_name << '\n'
                 << "device_mesh = " << config.m_device_mesh_file << '\n'
                 << "bz_mesh = " << config.m_bz_mesh_file << '\n'
                 << "electron_rates = " << config.m_electron_rates_file << '\n'
                 << "hole_rates = " << config.m_hole_rates_file << '\n'
                 << "material = " << config.m_material_symbol << '\n'
                 << "temperature_K = " << config.m_options.m_lattice_temperature_K << '\n'
                 << "time_step_s = " << config.m_options.m_time_step_s << '\n'
                 << "final_time_s = " << config.m_options.m_final_time_s << '\n'
                 << "max_energy_eV = " << config.m_options.m_max_energy_eV << '\n'
                 << "seed = " << config.m_options.m_random_seed << '\n'
                 << "threads = " << config.m_options.m_nb_threads << '\n'
                 << "impact_ionization = " << config.m_options.m_enable_impact_ionization << '\n'
                 << "particle_creation = " << config.m_options.m_enable_particle_creation << '\n'
                 << "impurity_scattering_rate_s_1 = " << config.m_options.m_impurity_scattering_rate_s_1 << '\n'
                 << "self_consistent = " << std::boolalpha << !config.m_frozen_field_mode << '\n';
        if (config.m_options.m_contact_injection_weight || !config.m_options.m_contact_injection_sources.empty()) {
            const auto distribution = config.m_options.m_contact_injection_distribution;
            manifest << "contact_injection_distribution = "
                     << (distribution == contact_injection_distribution::maxwellian
                             ? "maxwellian" : "velocity_weighted_maxwellian") << '\n';
        }
        if (!config.m_frozen_field_mode) {
            manifest << "poisson_frequency = " << config.m_poisson.frequency << '\n';
            if (config.m_options.m_contact_injection_weight) {
                manifest << "contact_injection_weight = " << *config.m_options.m_contact_injection_weight << '\n';
            }
            for (const auto& [name, voltage] : config.m_poisson.contact_voltages_V) {
                manifest << "contact_voltage_V." << name << " = " << voltage << '\n';
            }
        }
    }
    if (!config.m_restart_particles_file.empty()) {
        simulation.load_particles_from_state_csv(config.m_restart_particles_file);
    }
    initialize_from_doping(simulation, *device_mesh, config);
    for (std::size_t i = 0; i < config.m_initial_electrons; ++i) {
        simulation.add_particle_at_position(config.m_initial_position_um, particle_type::electron,
                                            config.m_initial_particle_weight);
    }
    for (std::size_t i = 0; i < config.m_initial_holes; ++i) {
        simulation.add_particle_at_position(config.m_initial_position_um, particle_type::hole,
                                            config.m_initial_particle_weight);
    }
    for (const auto& position : config.m_initial_electron_positions_um) {
        simulation.add_particle_at_position(position, particle_type::electron, config.m_initial_particle_weight);
    }
    for (const auto& position : config.m_initial_hole_positions_um) {
        simulation.add_particle_at_position(position, particle_type::hole, config.m_initial_particle_weight);
    }

    if (!config.m_frozen_field_mode) {
        config.m_poisson.effective_depth_um = config.m_effective_depth_um;
        fmt::print("Solving initial FBMC electrostatics (Poisson every {} transport steps)\n",
                   config.m_poisson.frequency);
        std::fflush(stdout);
        simulation.enable_self_consistency(repository.load_all_materials(), config.m_poisson);
    }

    fmt::print("{} FBMC device simulation: {} particles, dt={:.3e} s, tmax={:.3e} s\n",
               config.m_frozen_field_mode ? "Frozen-field" : "Self-consistent",
               simulation.number_of_particles(),
               config.m_options.m_time_step_s,
               config.m_options.m_final_time_s);
    const std::filesystem::path output_directory(config.m_output_directory);
    std::vector<file::vtk_time_series_record> particle_frames;
    std::vector<file::vtk_time_series_record> mesh_frames;
    const auto export_snapshot = [&] {
        const auto particle_name = fmt::format("particles_{:012d}.vtp", simulation.iteration());
        if (!particle_frames.empty() && particle_frames.back().m_filename == particle_name) return;
        const auto mesh_name = fmt::format("mesh_{:012d}.vtu", simulation.iteration());
        simulation.export_particles_vtp(output_directory / "particles" / particle_name);
        simulation.export_mesh_vtu(output_directory / "mesh" / mesh_name, config.m_effective_depth_um);
        particle_frames.push_back({simulation.time_s(), particle_name});
        mesh_frames.push_back({simulation.time_s(), mesh_name});
    };

    using progress_clock = std::chrono::steady_clock;
    constexpr auto progress_interval = std::chrono::seconds(2);
    constexpr double seconds_to_ps = 1.0e12;
    const auto transport_start = progress_clock::now();
    auto last_report = transport_start;
    const double start_time_s = simulation.time_s();
    const double final_time_s = config.m_options.m_final_time_s;
    const auto report_progress = [&](progress_clock::time_point now, bool finished) {
        const double simulated_time_s = simulation.time_s();
        const double elapsed_s = std::chrono::duration<double>(now - transport_start).count();
        const double percent = 100.0 * std::clamp(simulated_time_s / final_time_s, 0.0, 1.0);
        const double advanced_s = simulated_time_s - start_time_s;
        const auto electrons_alive = simulation.number_of_electrons();
        const auto holes_alive = simulation.number_of_particles() - electrons_alive;
        std::string status;
        if (finished) {
            status = simulated_time_s >= final_time_s ? " | final time reached" : " | carrier stop condition reached";
        } else if (advanced_s > 0.0 && elapsed_s > 0.0) {
            status = fmt::format(" | ETA ~{:.1f} s", elapsed_s * ((final_time_s - simulated_time_s) / advanced_s));
        }
        fmt::print("FBMC progress: {:5.1f}% | {:.6g}/{:.6g} ps | step {} | {} electrons, {} holes | "
                   "{} impact events | elapsed {:.1f} s{}\n",
                   percent, simulated_time_s * seconds_to_ps, final_time_s * seconds_to_ps, simulation.iteration(),
                   electrons_alive, holes_alive, simulation.statistics().m_impact_ionization_events, elapsed_s, status);
        std::fflush(stdout);
    };

    report_progress(transport_start, false);
    while (simulation.can_advance()) {
        simulation.advance_particles_one_time_step();
        if (config.m_export_time_steps && config.m_export_frequency > 0 &&
            simulation.iteration() % config.m_export_frequency == 0) {
            export_snapshot();
        }
        const auto now = progress_clock::now();
        if (now - last_report >= progress_interval && simulation.time_s() < final_time_s) {
            report_progress(now, false);
            last_report = now;
        }
    }
    report_progress(progress_clock::now(), true);
    fmt::print("Writing FBMC results to {}\n", output_directory.string());
    std::fflush(stdout);
    export_snapshot();
    file::write_vtk_time_collection(output_directory / "particles" / "particles.pvd", std::move(particle_frames));
    file::write_vtk_time_collection(output_directory / "mesh" / "mesh.pvd", std::move(mesh_frames));
    write_device_paraview_scene(output_directory, "particle_type");
    simulation.export_history_csv(output_directory / "history.csv");
    simulation.export_particles_state_csv(output_directory / "final_particles.csv");
    simulation.export_particles_vtp(output_directory / "final_particles.vtp");
    if (config.m_options.m_keep_particle_history) {
        const auto trajectory_dir = std::filesystem::path(config.m_output_directory) / "trajectories";
        std::filesystem::create_directories(trajectory_dir);
        for (const auto& entry : simulation.particles()) {
            entry.m_carrier.export_history_to_csv(
                (trajectory_dir / fmt::format("particle_{}.csv", entry.m_carrier.get_index())).string());
        }
        for (const auto& entry : simulation.archived_particles()) {
            entry.m_carrier.export_history_to_csv(
                (trajectory_dir / fmt::format("particle_{}.csv", entry.m_carrier.get_index())).string());
        }
    }
    if (config.m_options.m_contact_injection_weight) {
        fmt::print("FBMC contact reservoirs injected {} particles\n", simulation.statistics().m_reservoir_injected_particles);
    }
    fmt::print("FBMC device complete: {} electrons, {} holes, {} impact events\n",
               simulation.number_of_electrons(),
               simulation.number_of_holes(),
               simulation.statistics().m_impact_ionization_events);
}

}  // namespace uepm::fbmc
