#include "fbmc_ramo.hpp"
#include "device_visualization.hpp"
#include "device_output.hpp"
#include "device_trajectories.hpp"
#include "device_history.hpp"
#include "hbmc_device_simulation.hpp"

#include <fmt/core.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <random>
#include <stdexcept>

#include "materials.hpp"
#include "msh_file.hpp"
#include "unit_conversion.hpp"
#include "vtkWriter.hpp"

namespace uepm::hbmc {
namespace {

using fbmc::particle_type;

const char* carrier_name(particle_type type) { return type == particle_type::electron ? "electron" : "hole"; }

struct doped_element {
    const mesh::element* element;
    double peak_density_cm_3;
};

struct doping_initialization {
    std::vector<doped_element> elements;
    std::vector<double> integrated_densities;
    std::size_t count = 0;
    std::string field;
    particle_type type = particle_type::electron;
};

doping_initialization plan_doping_initialization(device::device& device, mesh::mesh& mesh,
                                                 const fbmc::fbmc_device_run_config& config,
                                                 std::size_t capacity, particle_type type) {
    doping_initialization plan;
    if (!config.m_initialize_from_doping || (type == particle_type::hole && config.m_hole_rates_file.empty())) return plan;
    plan.type = type;
    plan.field = type == particle_type::electron ? "DonorConcentration" : "AcceptorConcentration";
    if (!mesh.scalar_function_exists(plan.field)) {
        throw std::invalid_argument("HBMC doping initialization requires the " + plan.field + " mesh field");
    }
    long double integrated_density = 0.0;
    for (const auto& element : mesh.get_list_bulk_element()) {
        if (device.get_material_name_at_element(element.get()) != config.m_options.m_transport_material) continue;
        double peak_density = 0.0;
        for (const auto* vertex : element->get_vertices()) {
            const double density = vertex->get_scalar_data(plan.field);
            if (!std::isfinite(density) || density < 0.0) {
                throw std::invalid_argument(plan.field + " must be finite and non-negative in silicon");
            }
            peak_density = std::max(peak_density, density);
        }
        const double integrated = element->integrate_scalar(plan.field);
        if (!std::isfinite(integrated) || integrated < 0.0) {
            throw std::invalid_argument("Invalid integrated " + plan.field + " in silicon");
        }
        if (integrated > 0.0) {
            plan.elements.push_back({element.get(), peak_density});
            plan.integrated_densities.push_back(integrated);
            integrated_density += integrated;
        }
    }
    // The 2D element integral already converts its area from µm² to cm².
    const long double physical_carriers =
        integrated_density * config.m_effective_depth_um * units::micron_to_cm;
    const long double count = std::floor(physical_carriers / config.m_initial_particle_weight);
    if (!std::isfinite(count) || count > capacity) {
        throw std::invalid_argument("HBMC doping initialization exceeds simulation.max_particles. "
                                    "Increase particles.initial_weight or simulation.max_particles.");
    }
    plan.count = static_cast<std::size_t>(count);
    fmt::print("HBMC doping initialization: {} {} particles at weight {:.6g} | effective depth {:.6g} µm\n",
               plan.count, carrier_name(plan.type), config.m_initial_particle_weight, config.m_effective_depth_um);
    std::fflush(stdout);
    return plan;
}

void place_doping_carriers(const doping_initialization& plan, hbmc_device_simulation& simulation,
                            std::uint64_t seed) {
    if (plan.count == 0) return;
    std::minstd_rand rng(seed);
    std::discrete_distribution<std::size_t> draw_element(plan.integrated_densities.begin(),
                                                        plan.integrated_densities.end());
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    using clock = std::chrono::steady_clock;
    auto last_report = clock::now();
    for (std::size_t i = 0; i < plan.count; ++i) {
        // Select a triangle by its integrated carrier density, then sample the density within it.
        const auto& cell = plan.elements[draw_element(rng)];
        mesh::vector3 position;
        do {
            position = cell.element->draw_uniform_random_point_inside_element(rng);
        } while (uniform(rng) * cell.peak_density_cm_3 >=
                 cell.element->interpolate_scalar_at_location(plan.field, position));
        if (plan.type == particle_type::electron) simulation.add_electron(position);
        else simulation.add_hole(position);
        const auto now = clock::now();
        if (now - last_report >= std::chrono::seconds(2)) {
            fmt::print("HBMC doping initialization: placed {}/{} {} particles\n", i + 1, plan.count, carrier_name(plan.type));
            std::fflush(stdout);
            last_report = now;
        }
    }
}

std::ofstream open_output(const std::filesystem::path& path) {
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << std::setprecision(17);
    return out;
}

const char* model_name(bool full_band) { return full_band ? "FBMC" : "PBMC"; }

void write_particles(const hbmc_device_simulation& simulation, device_io::ParticleSink& out) {
    for (const auto& carrier : simulation.carriers()) {
        if (!carrier.collected_contact) {
            const auto s = carrier.snapshot();
            device_io::ParticleState row{carrier.id, carrier.type == particle_type::hole, carrier.weight, simulation.time_s(),
                device_io::Components::from(s.position_um), device_io::Components::from(s.velocity_m_per_s)};
            if (const auto* fb = std::get_if<fbmc::particle>(&carrier.transport_state)) {
                row.from_fbmc(fb->state());
                row.last_pbmc_valley = carrier.last_pbmc_valley;
            } else {
                row.from_pbmc(std::get<PBMC::pbmc_particle>(carrier.transport_state).state());
            }
            out.write(row, carrier.element);
        }
    }
}

void write_csv_results(const std::filesystem::path& directory, const hbmc_device_simulation& simulation) {
    auto transfers = open_output(directory / device_io::band_file);
    transfers << "particle_index,weight,time_s,x_um,y_um,z_um,source,destination,source_energy_eV,"
                 "destination_energy_eV,particle_type\n";
    for (const auto& transfer : simulation.transfers()) {
        const auto& s = transfer.source;
        const auto& d = transfer.destination;
        transfers << transfer.particle_id << ',' << transfer.weight << ',' << s.time_s << ',' << s.position_um.x()
                  << ',' << s.position_um.y() << ',' << s.position_um.z() << ',' << model_name(s.full_band) << ','
                  << model_name(d.full_band) << ',' << s.energy_eV << ',' << d.energy_eV << ','
                  << carrier_name(transfer.type) << '\n';
    }
    transfers.close();

    device_io::ParticleWriter final(directory / device_io::particle_file);
    write_particles(simulation,final);
    final.finish();
}

}  // namespace

device_io::RunResult run_hbmc_device(const hbmc_device_config& input_config, device_io::RunOutputs outputs) {
    auto* writer = outputs.history;
    auto* visualization = outputs.visualization;
    auto config = input_config;
    const physics::material_repository repository = config.device.m_material_root.empty()
        ? physics::material_repository{} : physics::material_repository{config.device.m_material_root};
    if (config.device.m_options.m_enable_impact_ionization) {
        config.device.m_options.m_impact_ionization_model =
            fbmc::load_keldysh_impact_ionization(repository, config.device.m_material_symbol, "keldysh");
    }
    config.validate();
    const auto& device_config = config.device;
    const auto& options = device_config.m_options;
    const auto explicit_count = device_config.m_initial_electrons + device_config.m_initial_electron_positions_um.size() +
                                device_config.m_initial_holes + device_config.m_initial_hole_positions_um.size();
    fmt::print("HBMC initialization: {} explicitly placed carriers, weight {:.6g}, dt={:.3e} s, final time={:.3e} s\n",
               explicit_count, device_config.m_initial_particle_weight, options.m_time_step_s, options.m_final_time_s);
    std::fflush(stdout);
    for (const auto& path : {device_config.m_device_mesh_file, device_config.m_bz_mesh_file}) {
        if (!std::filesystem::is_regular_file(path)) throw std::invalid_argument("Mesh file does not exist: " + path);
    }
    file::msh_file device_file(device_config.m_device_mesh_file);
    device_file.read_mesh();
    device_file.read_states();
    auto* mesh = device_file.get_p_mesh();
    if (!mesh || mesh->get_dimension() != 2) throw std::invalid_argument("HBMC requires a 2D device mesh");
    device::device device(mesh);
    fbmc::add_collecting_contacts(device, *mesh, device_config.m_collecting_contacts);
    pseudopotential::Materials materials;
    materials.load_material(repository, device_config.m_material_symbol, "chel");
    auto bz = fbmc::load_bz_transport(device_config, materials.materials.at(device_config.m_material_symbol),
                                      repository, fbmc::particle_type::electron);
    auto hole_bz = fbmc::load_bz_transport(device_config, materials.materials.at(device_config.m_material_symbol),
                                           repository, fbmc::particle_type::hole);
    auto pbmc_material = PBMC::load_pbmc_material_model(repository, device_config.m_material_symbol,
                                                       config.pbmc_parameters);
    fmt::print("HBMC initialization: building collision bounds and placing carriers\n");
    std::fflush(stdout);
    hbmc_device_simulation simulation(device, *bz, std::move(pbmc_material), config, hole_bz.get());
    if (!device_config.m_restart_particles_file.empty()) {
        const auto loaded = simulation.load_particles_from_state_csv(device_config.m_restart_particles_file);
        fmt::print("HBMC restart: loaded {} particles at {:.6g} ps from {}\n",
                   loaded, simulation.time_s() * 1.0e12, device_config.m_restart_particles_file);
    }
    const auto available_capacity = options.m_max_number_particles - simulation.active_carriers();
    if (explicit_count > available_capacity) {
        throw std::invalid_argument("HBMC restart and explicit initial particles exceed simulation.max_particles");
    }
    const auto doping_capacity = available_capacity - explicit_count;
    const auto donors = plan_doping_initialization(device, *mesh, device_config, doping_capacity,
                                                   particle_type::electron);
    const auto acceptors = plan_doping_initialization(device, *mesh, device_config,
                                                      doping_capacity - donors.count, particle_type::hole);
    place_doping_carriers(donors, simulation, options.m_random_seed);
    place_doping_carriers(acceptors, simulation, options.m_random_seed + 1);
    for (std::size_t i = 0; i < device_config.m_initial_electrons; ++i) {
        simulation.add_electron(device_config.m_initial_position_um);
    }
    for (const auto& position : device_config.m_initial_electron_positions_um) simulation.add_electron(position);
    for (std::size_t i = 0; i < device_config.m_initial_holes; ++i) {
        simulation.add_hole(device_config.m_initial_position_um);
    }
    for (const auto& position : device_config.m_initial_hole_positions_um) simulation.add_hole(position);
    const bool self_consistent = !device_config.m_frozen_field_mode;
    if (self_consistent) simulation.enable_self_consistency(repository.load_all_materials());

    const std::filesystem::path directory(device_config.m_output_directory);
    std::filesystem::create_directories(directory);
    double time_s = simulation.time_s();
    std::size_t step = static_cast<std::size_t>(std::llround(time_s / options.m_time_step_s));
    simulation.set_trajectories(outputs.trajectories);
    const auto export_frame = [&](bool final = false) {
        if (outputs.trajectories) outputs.trajectories->sample(step, time_s, [&](auto& sink) { write_particles(simulation, sink); });
        if (!visualization || !visualization->due(step, final)) return;
        visualization->frame(step, time_s, *mesh, [&](auto& sink) { write_particles(simulation, sink); });
    };
    struct species_counts { std::size_t pbmc{}, fbmc{}, collected{}; double weight{}, energy{}; };
    species_counts electrons, holes;
    const auto record = [&] {
        fbmc::RamoCurrents currents;
        electrons = {};
        holes = {};
        for (const auto& carrier : simulation.carriers()) {
            auto& count = carrier.type == particle_type::electron ? electrons : holes;
            if (carrier.collected_contact) {
                ++count.collected;
                continue;
            }
            const auto snapshot = carrier.snapshot();
            if (writer && options.m_enable_ramo_current) {
                currents.add(options, mesh->get_dimension(), *carrier.element, snapshot.position_um,
                             snapshot.velocity_m_per_s, carrier.type, carrier.weight);
            }
            if (snapshot.full_band) ++count.fbmc;
            else ++count.pbmc;
            count.weight += carrier.weight;
            count.energy += carrier.weight * snapshot.energy_eV;
        }
        if (writer) {
            device_io::HistorySample row;
            row.time_s = time_s;
            row.step = step;
            row.electrons = electrons.pbmc + electrons.fbmc;
            row.holes = holes.pbmc + holes.fbmc;
            row.electron_weight = electrons.weight;
            row.hole_weight = holes.weight;
            if (electrons.weight > 0) row.electron_energy_eV = electrons.energy / electrons.weight;
            if (holes.weight > 0) row.hole_energy_eV = holes.energy / holes.weight;
            row.impact_events = simulation.impact_ionization_events();
            if (options.m_enable_ramo_current) {
                row.ramo_electron_A = currents.electron;
                row.ramo_hole_A = currents.hole;
                if (options.m_current_probe.m_enabled) {
                    row.probe_electron_A = currents.probe_electron;
                    row.probe_hole_A = currents.probe_hole;
                }
            }
            if (self_consistent) {
                for (const auto& [name, voltage] : simulation.applied_voltages()) row.contacts[name].voltage_V = voltage;
            }
            for (const auto& [name, charge] : simulation.contact_charges()) row.contacts[name].charge = charge;
            const auto times = simulation.compute_times();
            row.hybrid = device_io::HybridDiagnostics{
                electrons.pbmc, electrons.fbmc, holes.pbmc, holes.fbmc,
                electrons.collected, holes.collected, simulation.injected_electrons(), simulation.injected_holes(),
                simulation.transfers().size(), times.pbmc_s, times.fbmc_s,
                times.pbmc_particle_operations, times.fbmc_particle_operations,
                times.pbmc_s_per_particle_operation(), times.fbmc_s_per_particle_operation()};
            writer->record(row);
        }
    };
    record();
    export_frame();
    fmt::print("{} HBMC transport started: {} electrons, {} holes | candidate rate {:.6g} s^-1 "
               "| FBMC impact ionization {} | pair creation {}\n",
               self_consistent ? "Self-consistent" : "Frozen-field", electrons.pbmc + electrons.fbmc,
               holes.pbmc + holes.fbmc, simulation.candidate_rate_s_1(),
               options.m_enable_impact_ionization ? "on" : "off",
               options.m_enable_particle_creation ? "on" : "off");
    std::fflush(stdout);
    using clock = std::chrono::steady_clock;
    const auto started = clock::now();
    auto last_report = started;
    const auto can_transport = [&] {
        const auto active_electrons = electrons.pbmc + electrons.fbmc;
        const auto active = active_electrons + holes.pbmc + holes.fbmc;
        return options.m_contact_injection_weight || simulation.has_pending_injections() ||
               ((!options.m_stop_when_empty || active > 0) &&
                (!options.m_stop_when_no_electrons || active_electrons > 0));
    };
    while (time_s < options.m_final_time_s && can_transport()) {
        ++step;
        const double next_time_s = std::min(options.m_final_time_s, time_s + options.m_time_step_s);
        simulation.advance(next_time_s);
        time_s = next_time_s;
        record();
        if (time_s < options.m_final_time_s && can_transport()) export_frame();
        const auto now = clock::now();
        if (now - last_report >= std::chrono::seconds(2)) {
            fmt::print("HBMC progress: {:.1f}% | step {} | {} electrons, {} holes | {} transfers | {} impact events | elapsed {:.1f} s\n",
                       100.0 * time_s / options.m_final_time_s, step, electrons.pbmc + electrons.fbmc, holes.pbmc + holes.fbmc,
                       simulation.transfers().size(), simulation.impact_ionization_events(),
                       std::chrono::duration<double>(now - started).count());
            std::fflush(stdout);
            last_report = now;
        }
    }
    simulation.finalize_electrostatics();
    export_frame(true);
    write_csv_results(directory, simulation);
    const auto compute_times = simulation.compute_times();
    const double model_compute_time_s = compute_times.pbmc_s + compute_times.fbmc_s;
    const double pbmc_percent = model_compute_time_s > 0.0 ? 100.0 * compute_times.pbmc_s / model_compute_time_s : 0.0;
    const double fbmc_percent = model_compute_time_s > 0.0 ? 100.0 * compute_times.fbmc_s / model_compute_time_s : 0.0;
    fmt::print("HBMC model compute time: PBMC {:.6f} s ({:.1f}%) | FBMC {:.6f} s ({:.1f}%)\n",
               compute_times.pbmc_s, pbmc_percent, compute_times.fbmc_s, fbmc_percent);
    fmt::print("HBMC compute time per particle operation: PBMC {:.3f} us ({} ops) | "
               "FBMC {:.3f} us ({} ops)\n",
               1.0e6 * compute_times.pbmc_s_per_particle_operation(), compute_times.pbmc_particle_operations,
               1.0e6 * compute_times.fbmc_s_per_particle_operation(), compute_times.fbmc_particle_operations);
    fmt::print("HBMC complete at {:.6g} ps: {} electrons, {} holes | injected {} electrons and {} holes "
               "| collected {} electrons and {} holes | {} transfers | {} impact events | {}\n",
               time_s * 1.0e12, electrons.pbmc + electrons.fbmc, holes.pbmc + holes.fbmc,
               simulation.injected_electrons(), simulation.injected_holes(), electrons.collected, holes.collected,
               simulation.transfers().size(), simulation.impact_ionization_events(), directory.string());
    outputs.record_mesh(*mesh);
    outputs.results["band_transfers"] = simulation.transfers().size();
    outputs.results["impact_ionization_events"] = simulation.impact_ionization_events();
    outputs.results["pbmc_compute_s"] = compute_times.pbmc_s;
    outputs.results["fbmc_compute_s"] = compute_times.fbmc_s;
    return {time_s, step, electrons.pbmc + electrons.fbmc, holes.pbmc + holes.fbmc};
}

}  // namespace uepm::hbmc
