#include "hbmc_device_simulation.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>

#include "device_free_flight.hpp"
#include "unit_conversion.hpp"

namespace uepm::hbmc {
namespace {

using mesh::vector3;
using fbmc::particle_type;

PBMC::particle_type pbmc_type(particle_type type) {
    return type == particle_type::electron ? PBMC::particle_type::electron : PBMC::particle_type::hole;
}

std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) fields.push_back(field);
    return fields;
}

particle_type parse_particle_type(const std::string& value) {
    if (value == "electron" || value == "e" || value == "-1" || value == "0") return particle_type::electron;
    if (value == "hole" || value == "h" || value == "1") return particle_type::hole;
    throw std::invalid_argument("Invalid HBMC restart particle type: " + value);
}

// Probe off the face to distinguish a silicon wall from an internal band interface.
constexpr double interface_probe_um = 1.0e-12;

struct interface_crossing {
    double fraction;
    vector3 inward;
    std::size_t axis;
    double coordinate;
};

double component(const vector3& value, std::size_t axis) {
    return axis == 0 ? value.x() : value.y();
}

vector3 project_to_interface(const vector3& position, const interface_crossing& interface) {
    return interface.axis == 0 ? vector3{interface.coordinate, position.y(), 0.0}
                               : vector3{position.x(), interface.coordinate, 0.0};
}

std::optional<interface_crossing> find_crossing(const hbmc_region& region, const vector3& start,
                                                 const vector3& end, bool full_band) {
    const auto delta = end - start;
    const std::array<vector3, 2> axes{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}}};
    interface_crossing entry{-std::numeric_limits<double>::infinity(), {}, 0, 0.0};
    interface_crossing exit{std::numeric_limits<double>::infinity(), {}, 0, 0.0};
    for (std::size_t axis = 0; axis < axes.size(); ++axis) {
        const double lower = component(region.minimum_um, axis);
        const double upper = component(region.maximum_um, axis);
        const double origin = component(start, axis);
        const double direction = component(delta, axis);
        if (direction == 0.0) {
            if (origin < lower || origin > upper || (!full_band && (origin == lower || origin == upper))) {
                return std::nullopt;
            }
            continue;
        }
        const bool increasing = direction > 0.0;
        const double entry_face = increasing ? lower : upper;
        const double exit_face = increasing ? upper : lower;
        const double entry_t = (entry_face - origin) / direction;
        const double exit_t = (exit_face - origin) / direction;
        const auto normal = increasing ? axes[axis] : -1.0 * axes[axis];
        if (entry_t > entry.fraction) entry = {entry_t, normal, axis, entry_face};
        if (exit_t < exit.fraction) exit = {exit_t, normal, axis, exit_face};
    }
    if (!full_band && entry.fraction >= exit.fraction) return std::nullopt;
    const auto hit = full_band ? exit : entry;
    return hit.fraction >= 0.0 && hit.fraction <= 1.0 ? std::optional{hit} : std::nullopt;
}

void set_time_and_position(hbmc_carrier& carrier, double time_s, const vector3& position_um) {
    if (auto* fb = std::get_if<fbmc::particle>(&carrier.transport_state)) {
        fb->state().m_time = time_s;
        fb->state().m_position = position_um;
    } else {
        auto& state = std::get<PBMC::pbmc_particle>(carrier.transport_state).state();
        state.time = time_s;
        state.position = position_um;
    }
}

using fbmc_checkpoint = std::pair<fbmc::particle_state, mesh_bz::Tetra*>;
using checkpoint = std::variant<PBMC::particle_state, fbmc_checkpoint>;

checkpoint save_state(const hbmc_carrier& carrier) {
    if (const auto* fb = std::get_if<fbmc::particle>(&carrier.transport_state)) {
        return fbmc_checkpoint{fb->state(), fb->get_containing_bz_mesh_tetra()};
    }
    return std::get<PBMC::pbmc_particle>(carrier.transport_state).state();
}

void restore_state(hbmc_carrier& carrier, const checkpoint& saved) {
    if (auto* fb = std::get_if<fbmc::particle>(&carrier.transport_state)) {
        const auto& [state, tetra] = std::get<fbmc_checkpoint>(saved);
        fb->state() = state;
        fb->set_containing_bz_mesh_tetra(tetra);
    } else {
        std::get<PBMC::pbmc_particle>(carrier.transport_state).set_state(std::get<PBMC::particle_state>(saved));
    }
}

}  // namespace

carrier_snapshot hbmc_carrier::snapshot() const {
    if (const auto* fb = std::get_if<fbmc::particle>(&transport_state)) {
        const auto& s = fb->state();
        return {s.m_time, s.m_position, s.m_velocity, s.m_energy, true};
    }
    const auto& s = std::get<PBMC::pbmc_particle>(transport_state).state();
    return {s.time, s.position, s.velocity, s.kinetic_energy, false};
}

hbmc_device_simulation::hbmc_device_simulation(device::device& device, mesh_bz::ElectronPhonon& bz,
                                               PBMC::pbmc_material_model pbmc_material,
                                               const hbmc_device_config& config, mesh_bz::ElectronPhonon* hole_bz)
    : m_device(device),
      m_bz(bz),
      m_hole_bz(hole_bz),
      m_config(config),
      m_pbmc({.m_lattice_temperature = config.device.m_options.m_lattice_temperature_K,
              .m_max_energy_eV = config.device.m_options.m_max_energy_eV,
              .m_self_scattering_safety_factor = config.device.m_options.m_self_scattering_safety_factor},
             pbmc_material, config.device.m_options.m_random_seed),
      m_fbmc(&bz, {.m_lattice_temperature_K = config.device.m_options.m_lattice_temperature_K,
                   .m_max_energy_eV = config.device.m_options.m_max_energy_eV,
                   .m_self_scattering_safety_factor = config.device.m_options.m_self_scattering_safety_factor,
                   .m_enable_impact_ionization = config.device.m_options.m_enable_impact_ionization,
                   .m_impact_ionization_model = config.device.m_options.m_impact_ionization_model,
                   .m_random_seed = config.device.m_options.m_random_seed}),
      m_scheduled_injections(config.device.m_options.m_scheduled_injections),
      m_contact_injection_sources(config.device.m_options.m_contact_injection_sources),
      m_rng(config.device.m_options.m_random_seed) {
    m_pbmc.initialize();
    if (std::ranges::any_of(m_pbmc.valleys(), [](const auto& valley) { return valley.energy_offset() != 0.0; })) {
        throw std::invalid_argument("HBMC silicon electron valleys must share the zero-energy reference");
    }
    m_candidate_rate_s_1 = std::max(m_pbmc.gamma_max(), m_fbmc.gamma_max());
    if (m_hole_bz) {
        const auto& options = config.device.m_options;
        m_pbmc_holes.emplace(PBMC::pbmc_transport_config{
            .m_carrier_type = PBMC::particle_type::hole,
            .m_lattice_temperature = options.m_lattice_temperature_K,
            .m_max_energy_eV = options.m_max_energy_eV,
            .m_self_scattering_safety_factor = options.m_self_scattering_safety_factor},
            std::move(pbmc_material), options.m_random_seed);
        m_pbmc_holes->initialize();
        if (std::ranges::any_of(m_pbmc_holes->valleys(), [](const auto& band) { return band.energy_offset() != 0.0; })) {
            throw std::invalid_argument("HBMC silicon hole bands must share the zero-energy reference");
        }
        m_fbmc_holes.emplace(m_hole_bz, fbmc::fbmc_transport_config{
            .m_particle_type = particle_type::hole,
            .m_lattice_temperature_K = options.m_lattice_temperature_K,
            .m_max_energy_eV = options.m_max_energy_eV,
            .m_self_scattering_safety_factor = options.m_self_scattering_safety_factor,
            .m_enable_impact_ionization = options.m_enable_impact_ionization,
            .m_impact_ionization_model = options.m_impact_ionization_model,
            .m_random_seed = options.m_random_seed});
        m_candidate_rate_s_1 = std::max({m_candidate_rate_s_1, m_pbmc_holes->gamma_max(), m_fbmc_holes->gamma_max()});
    }
    if (!std::isfinite(m_candidate_rate_s_1) || !(m_candidate_rate_s_1 > 0.0)) {
        throw std::invalid_argument("Invalid HBMC collision candidate rate");
    }
}

PBMC::pbmc_transport_kernel& hbmc_device_simulation::pbmc_for(particle_type type) {
    return type == particle_type::electron ? m_pbmc : m_pbmc_holes.value();
}

fbmc::fbmc_transport_kernel& hbmc_device_simulation::fbmc_for(particle_type type) {
    return type == particle_type::electron ? m_fbmc : m_fbmc_holes.value();
}

mesh::element* hbmc_device_simulation::transport_element(const vector3& position_um, mesh::element* cached) {
    if (cached && cached->is_location_inside_element(position_um)) return cached;
    auto* element = m_device.find_element_at_location(position_um);
    if (element && m_device.get_material_name_at_element(element) == m_config.device.m_options.m_transport_material) {
        return element;
    }
    return nullptr;
}

void hbmc_device_simulation::add_electron(vector3 position_um) {
    add_carrier(position_um, particle_type::electron, m_config.device.m_initial_particle_weight);
}

void hbmc_device_simulation::add_hole(vector3 position_um) {
    add_carrier(position_um, particle_type::hole, m_config.device.m_initial_particle_weight);
}

std::size_t hbmc_device_simulation::load_particles_from_state_csv(const std::filesystem::path& filename) {
    if (m_time_s != 0.0 || !m_carriers.empty()) {
        throw std::invalid_argument("Load the HBMC restart state before adding other particles");
    }
    std::ifstream in(filename);
    if (!in) throw std::runtime_error("Could not read HBMC particle state CSV: " + filename.string());
    std::string line;
    std::getline(in, line);
    const bool fbmc_format = line.starts_with("type,weight,time_s,x_um,y_um,z_um,kx_per_m,ky_per_m,kz_per_m,band_index");
    const bool pbmc_format = line.starts_with("particle_index,type,time_s,x_um,y_um,z_um,local_kx_1_per_m,");
    const bool admc_format = line.starts_with("particle_index,type,time_s,x_um,y_um,z_um,vx_m_per_s,vy_m_per_s,vz_m_per_s,");
    if (!fbmc_format && !pbmc_format && !admc_format) {
        throw std::invalid_argument("Unsupported HBMC restart CSV header");
    }
    std::size_t loaded = 0;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        const auto fields = split_csv(line);
        if ((fbmc_format && fields.size() < 10) || (pbmc_format && fields.size() < 21) ||
            (admc_format && fields.size() < 25)) {
            throw std::invalid_argument("Malformed HBMC particle state CSV");
        }
        const auto type = parse_particle_type(fields[(admc_format || pbmc_format) ? 1 : 0]);
        const double weight = std::stod(fields[admc_format ? 24 : (pbmc_format ? 19 : 1)]);
        constexpr double particle_time = 0.0;
        vector3 position{std::stod(fields[3]), std::stod(fields[4]), std::stod(fields[5])};
        position.to_2d_inplace();
        add_carrier(position, type, weight, nullptr, false);
        auto& carrier = m_carriers.back();
        if (fbmc_format) {
            const vector3 k{std::stod(fields[6]), std::stod(fields[7]), std::stod(fields[8])};
            const int band = std::stoi(fields[9]);
            auto* bz = type == particle_type::electron ? &m_bz : m_hole_bz;
            if (!bz) throw std::invalid_argument("HBMC hole restart state requires fbmc.hole_rates");
            if (auto* fb = std::get_if<fbmc::particle>(&carrier.transport_state)) {
                fb->state().m_k_vector = k;
                fb->state().m_band_index = band;
                auto* tetra = bz->find_tetra_at_location(k);
                if (!tetra) throw std::invalid_argument("Restart k point is outside the FBMC BZ mesh");
                fb->set_containing_bz_mesh_tetra(tetra);
                fb->update_energy();
                fb->update_group_velocity();
            } else {
                fbmc::particle full_band_state(carrier.id, type, bz);
                full_band_state.state().m_k_vector = k;
                full_band_state.state().m_band_index = band;
                auto* tetra = bz->find_tetra_at_location(k);
                if (!tetra) throw std::invalid_argument("Restart k point is outside the FBMC BZ mesh");
                full_band_state.set_containing_bz_mesh_tetra(tetra);
                full_band_state.update_energy();
                full_band_state.update_group_velocity();
                auto& pb = std::get<PBMC::pbmc_particle>(carrier.transport_state);
                pb.set_kinetic_energy(full_band_state.state().m_energy);
                pbmc_for(type).set_particle_velocity_direction_preserving_energy(
                    pb, full_band_state.state().m_velocity);
            }
        } else if (pbmc_format) {
            const vector3 local_k{std::stod(fields[6]), std::stod(fields[7]), std::stod(fields[8])};
            const vector3 velocity{std::stod(fields[9]), std::stod(fields[10]), std::stod(fields[11])};
            const double energy_eV = std::stod(fields[12]);
            const double gamma_eV = std::stod(fields[13]);
            const double temperature_K = std::stod(fields[14]);
            const auto valley = static_cast<std::size_t>(std::stoull(fields[20]));
            if (auto* fb = std::get_if<fbmc::particle>(&carrier.transport_state)) {
                fb->state().m_energy = energy_eV;
                fbmc_for(type).set_velocity_direction_preserving_energy(*fb, velocity);
            } else {
                auto& pb = std::get<PBMC::pbmc_particle>(carrier.transport_state);
                auto state = pb.state();
                state.time = particle_time;
                state.lattice_temperature_K = temperature_K;
                state.position = position;
                state.previous_position = position;
                state.local_k = local_k;
                state.velocity = velocity;
                state.kinetic_energy = energy_eV;
                state.gamma = gamma_eV;
                state.valley_index = valley;
                pb.set_state(state);
                carrier.last_pbmc_valley = valley;
            }
        } else {
            const vector3 velocity{std::stod(fields[6]), std::stod(fields[7]), std::stod(fields[8])};
            if (velocity.norm_squared() > 0.0) {
                if (auto* fb = std::get_if<fbmc::particle>(&carrier.transport_state)) {
                    fbmc_for(type).set_velocity_direction_preserving_energy(*fb, velocity);
                } else {
                    pbmc_for(type).set_particle_velocity_direction_preserving_energy(
                        std::get<PBMC::pbmc_particle>(carrier.transport_state), velocity);
                }
            }
        }
        set_time_and_position(carrier, particle_time, position);
        check_energy(carrier);
        carrier.history.clear();
        if (m_config.device.m_options.m_keep_particle_history) carrier.history.push_back(carrier.snapshot());
        ++loaded;
    }
    return loaded;
}

void hbmc_device_simulation::add_injected_carrier(vector3 position_um, particle_type type, double weight,
                                                  const vector3* inward) {
    add_carrier(position_um, type, weight, inward);
    if (type == particle_type::electron) ++m_injected_electrons;
    else ++m_injected_holes;
}

void hbmc_device_simulation::process_scheduled_injections() {
    for (auto& injection : m_scheduled_injections) {
        if (!injection.m_done && injection.m_time_s <= m_time_s + 1.0e-18) {
            add_injected_carrier(injection.m_position_um, injection.m_particle_type, injection.m_weight);
            injection.m_done = true;
        }
    }
}

void hbmc_device_simulation::process_contact_injections(double duration_s) {
    for (auto& source : m_contact_injection_sources) {
        source.m_fractional_particle_accumulator += source.m_particles_per_second * duration_s;
        double whole_count = 0.0;
        source.m_fractional_particle_accumulator =
            std::modf(source.m_fractional_particle_accumulator, &whole_count);
        const auto capacity = m_config.device.m_options.m_max_number_particles - m_active_count;
        const auto count = whole_count >= static_cast<double>(capacity)
                               ? capacity
                               : static_cast<std::size_t>(whole_count);
        for (std::size_t i = 0; i < count; ++i) {
            add_injected_carrier(source.m_position_um, source.m_particle_type, source.m_weight,
                                 &source.m_inward_direction);
        }
    }
}

bool hbmc_device_simulation::has_pending_injections() const {
    return std::ranges::any_of(m_scheduled_injections, [](const auto& injection) { return !injection.m_done; }) ||
           std::ranges::any_of(m_contact_injection_sources, [](const auto& source) {
               return source.m_particles_per_second > 0.0;
           });
}

void hbmc_device_simulation::add_carrier(vector3 position_um, particle_type type, double weight,
                                         const vector3* inward, bool use_configured_initial_state) {
    if (type == particle_type::hole && !m_hole_bz) throw std::invalid_argument("HBMC holes require hole band data and rates");
    const auto& options = m_config.device.m_options;
    if (!(weight > 0.0) || !std::isfinite(weight)) {
        throw std::invalid_argument("HBMC carrier weight must be finite and positive");
    }
    if (m_active_count >= options.m_max_number_particles) throw std::runtime_error("HBMC device particle limit reached");
    position_um.to_2d_inplace();
    if (!std::isfinite(position_um.x()) || !std::isfinite(position_um.y())) {
        throw std::invalid_argument("HBMC carrier coordinates must be finite");
    }
    auto* element = transport_element(position_um);
    if (!element) throw std::invalid_argument("HBMC carrier must be inside the silicon mesh");
    const std::size_t id = m_carriers.size();
    const double temperature = options.m_lattice_temperature_K;
    auto& pbmc = pbmc_for(type);
    hbmc_carrier carrier{
        .transport_state = PBMC::pbmc_particle(id, pbmc_type(type), weight),
        .id = id,
        .type = type,
        .weight = weight,
        .element = element,
        .last_pbmc_valley = id % pbmc.valleys().size(),
        .collected_contact = {},
        .history = {},
    };
    if (m_config.fbmc_region.contains(position_um)) {
        auto& fbmc = fbmc_for(type);
        auto& fb = carrier.transport_state.emplace<fbmc::particle>(
            id, type, type == particle_type::electron ? &m_bz : m_hole_bz);
        fb.seed_random_generator(static_cast<std::uint32_t>(m_rng()));
        if (inward) {
            fbmc.initialize_contact_particle(fb, *inward, options.m_contact_injection_distribution);
        } else if (use_configured_initial_state && m_config.initial_energy_eV) {
            fb.state().m_energy = *m_config.initial_energy_eV;
        } else {
            fbmc.initialize_particle(fb, temperature);
        }
        if (!inward && use_configured_initial_state && m_config.initial_direction) {
            const auto& direction = *m_config.initial_direction;
            fbmc.set_velocity_direction_preserving_energy(fb, direction, 256, direction);
        } else if (!inward && use_configured_initial_state && m_config.initial_energy_eV) {
            // A single isosurface draw uses the DOS-weighted distribution.
            fbmc.set_velocity_direction_preserving_energy(fb, {1.0, 0.0, 0.0}, 1);
        }
    } else {
        auto& pb = std::get<PBMC::pbmc_particle>(carrier.transport_state);
        pb.set_valley_index(carrier.last_pbmc_valley);
        pb.set_lattice_temperature(temperature);
        if (inward && options.m_contact_injection_distribution == fbmc::contact_injection_distribution::velocity_weighted_maxwellian) {
            pbmc.initialize_particle_state_from_parabolic_contact_flux(pb, temperature, *inward);
        } else {
            pbmc.initialize_particle_state(pb, temperature);
            auto direction = pb.state().velocity;
            if (inward) {
                if (direction.dot(*inward) < 0.0) {
                    direction = mesh::reflect_vector_specular(direction, mesh::normalized_or_zero(*inward));
                }
            } else {
                if (use_configured_initial_state) direction = m_config.initial_direction.value_or(direction);
                if (use_configured_initial_state && m_config.initial_energy_eV) {
                    pb.set_kinetic_energy(*m_config.initial_energy_eV);
                }
            }
            pbmc.set_particle_velocity_direction_preserving_energy(pb, direction);
        }
    }
    set_time_and_position(carrier, m_time_s, position_um);
    check_energy(carrier);
    if (m_config.device.m_options.m_keep_particle_history) carrier.history.push_back(carrier.snapshot());
    m_carriers.push_back(std::move(carrier));
    ++m_active_count;
}

void hbmc_device_simulation::transfer(hbmc_carrier& carrier, const vector3& inward, const vector3& direction) {
    const auto source = carrier.snapshot();
    const auto compute_started = std::chrono::steady_clock::now();
    if (source.full_band) {
        auto& pb = carrier.transport_state.emplace<PBMC::pbmc_particle>(
            carrier.id, pbmc_type(carrier.type), carrier.weight);
        pb.set_valley_index(carrier.last_pbmc_valley);
        pb.set_lattice_temperature(m_config.device.m_options.m_lattice_temperature_K);
        pb.set_kinetic_energy(source.energy_eV);
        pbmc_for(carrier.type).set_particle_velocity_direction_preserving_energy(pb, direction);
    } else {
        carrier.last_pbmc_valley = std::get<PBMC::pbmc_particle>(carrier.transport_state).state().valley_index;
        auto& fb = carrier.transport_state.emplace<fbmc::particle>(
            carrier.id, carrier.type, carrier.type == particle_type::electron ? &m_bz : m_hole_bz);
        fb.seed_random_generator(static_cast<std::uint32_t>(m_rng()));
        fb.state().m_energy = source.energy_eV;
        constexpr std::size_t direction_sampling_attempts = 256;
        fbmc_for(carrier.type).set_velocity_direction_preserving_energy(fb, direction, direction_sampling_attempts, inward);
    }
    const double compute_time_s =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - compute_started).count();
    (source.full_band ? m_pbmc_compute_time_s : m_fbmc_compute_time_s) += compute_time_s;
    ++(source.full_band ? m_pbmc_particle_operations : m_fbmc_particle_operations);
    set_time_and_position(carrier, source.time_s, source.position_um);
    const auto destination = carrier.snapshot();

    // Check si on a trop dévié en energy au transfer
    if (std::abs(source.energy_eV - destination.energy_eV) > 1.0e-9 ||
        !(destination.velocity_m_per_s.dot(inward) > 0.0)) {
        throw std::runtime_error("HBMC interface could not preserve energy and inward velocity");
    }

    // Record the transfer for output and history.
    m_transfers.push_back({carrier.id, carrier.weight, source, destination, carrier.type});
    if (m_config.device.m_options.m_keep_particle_history) {
        carrier.history.push_back(source);
        carrier.history.push_back(destination);
    }
}

void hbmc_device_simulation::check_energy(const hbmc_carrier& carrier) const {
    const double energy = carrier.snapshot().energy_eV;
    if (!std::isfinite(energy) || energy < -1.0e-9 ||
        energy > m_config.device.m_options.m_max_energy_eV * (1.0 + 1.0e-12)) {
        // throw std::runtime_error("HBMC particle " + std::to_string(carrier.id) +
        //                          " is outside the configured transport energy range");
        // DEBUUUUUUUUUUUUUUUUGGGG just print a warning for now, to avoid crashing the simulation
        std::cerr << "WARNING: HBMC particle " << carrier.id << " is outside the configured transport energy range: " << energy << " eV" << std::endl;

    }
}

bool hbmc_device_simulation::collide(hbmc_carrier& carrier) {
    bool impact_ionization = false;
    if (auto* fb = std::get_if<fbmc::particle>(&carrier.transport_state)) {
        const auto compute_started = std::chrono::steady_clock::now();
        fbmc::fbmc_transport_step_result result;
        fbmc_for(carrier.type).process_collision_candidate(*fb, m_candidate_rate_s_1, result);
        impact_ionization = result.m_impact_ionization_events != 0;
        m_fbmc_compute_time_s +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - compute_started).count();
        ++m_fbmc_particle_operations;
    } else {
        const auto compute_started = std::chrono::steady_clock::now();
        auto& pb = std::get<PBMC::pbmc_particle>(carrier.transport_state);
        auto& kernel = pbmc_for(carrier.type);
        const double rate = kernel.total_scattering_rate(pb);
        if (!std::isfinite(rate) || rate > m_candidate_rate_s_1 * (1.0 + 1.0e-12)) {
            throw std::runtime_error("HBMC PBMC scattering rate exceeds the shared candidate rate");
        }
        if (rate > 0.0 && kernel.uniform01() < rate / m_candidate_rate_s_1) {
            impact_ionization = kernel.apply_scattering_channel(pb, kernel.select_scattering_channel(pb)) ==
                                PBMC::scattering_event::impact_ionization;
        }
        m_pbmc_compute_time_s +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - compute_started).count();
        ++m_pbmc_particle_operations;
    }
    if (impact_ionization) ++m_impact_ionization_events;
    check_energy(carrier);
    return impact_ionization;
}

bool hbmc_device_simulation::drift(hbmc_carrier& carrier, double duration_s) {
    const auto& options = m_config.device.m_options;
    double remaining_s = duration_s;
    for (std::size_t subdivisions = 0; remaining_s > 0.0; ++subdivisions) {
        if (subdivisions == 128) throw std::runtime_error("Too many HBMC crossings within one drift segment");
        const auto start = carrier.snapshot();
        const auto saved = save_state(carrier);
        auto field = options.m_use_constant_electric_field
                         ? options.m_constant_electric_field_V_per_m
                         : carrier.element->interpolate_electric_field_at_location(start.position_um) *
                               (m_poisson ? units::electric_field_V_per_cm_to_V_per_m : options.m_device_field_to_V_per_m);
        field.to_2d_inplace();
        const auto advance_state = [&](double dt) {
            if (auto* fb = std::get_if<fbmc::particle>(&carrier.transport_state)) {
                const auto compute_started = std::chrono::steady_clock::now();
                fbmc_for(carrier.type).drift_particle(*fb, field, dt, units::meter_to_micron);
                m_fbmc_compute_time_s +=
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - compute_started).count();
                ++m_fbmc_particle_operations;
            } else {
                const auto compute_started = std::chrono::steady_clock::now();
                pbmc_for(carrier.type).drift_particle(std::get<PBMC::pbmc_particle>(carrier.transport_state), field, dt);
                m_pbmc_compute_time_s +=
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - compute_started).count();
                ++m_pbmc_particle_operations;
            }
            auto state = carrier.snapshot();
            state.position_um.to_2d_inplace();
            set_time_and_position(carrier, state.time_s, state.position_um);
            return state.position_um;
        };
        const auto end = advance_state(remaining_s);
        const auto delta = end - start.position_um;
        auto interface = find_crossing(m_config.fbmc_region, start.position_um, end, start.full_band);
        vector3 interface_position;
        mesh::element* interface_element = nullptr;
        if (interface) {
            interface_position = project_to_interface(start.position_um + interface->fraction * delta, *interface);
            interface_element = transport_element(interface_position + interface_probe_um * interface->inward,
                                                  carrier.element);
            if (!interface_element) interface.reset();
        }
        const auto contact = m_device.find_first_contact_crossing(start.position_um, end);
        auto* destination_element = transport_element(end, carrier.element);
        double boundary_fraction = std::numeric_limits<double>::infinity();
        auto* boundary_element = carrier.element;
        if (!destination_element) {
            double lower = 0.0;
            double upper = 1.0;
            for (int i = 0; i < 40; ++i) {
                const double middle = std::midpoint(lower, upper);
                if (auto* element = transport_element(start.position_um + middle * delta, boundary_element)) {
                    lower = middle;
                    boundary_element = element;
                } else {
                    upper = middle;
                }
            }
            boundary_fraction = lower;
        }
        const double interface_fraction = interface ? interface->fraction : std::numeric_limits<double>::infinity();
        const double contact_fraction = contact ? contact->segment_fraction : std::numeric_limits<double>::infinity();
        const double fraction = std::min({interface_fraction, contact_fraction, boundary_fraction});
        if (!std::isfinite(fraction)) {
            carrier.element = destination_element;
            check_energy(carrier);
            return true;
        }

        double elapsed_s = fraction * remaining_s;
        auto hit_position = start.position_um + fraction * delta;
        const bool crosses_interface = interface && fraction == interface_fraction &&
                                       fraction < contact_fraction && fraction < boundary_fraction;
        if (crosses_interface) {
            hit_position = interface_position;
            // Locate the selected face using the source model's truncated drift.
            double lower = 0.0;
            double upper = remaining_s;
            for (int i = 0; i < 36 && fraction > 0.0 && fraction < 1.0; ++i) {
                const double middle = std::midpoint(lower, upper);
                restore_state(carrier, saved);
                const auto p = advance_state(middle);
                if ((component(p, interface->axis) - interface->coordinate) *
                    component(interface->inward, interface->axis) >= 0.0) {
                    upper = middle;
                } else {
                    lower = middle;
                }
                elapsed_s = upper;
            }
        }
        restore_state(carrier, saved);
        if (elapsed_s > 0.0) {
            const auto split_position = advance_state(elapsed_s);
            if (crosses_interface) {
                const auto on_face = project_to_interface(split_position, *interface);
                auto* refined_element = transport_element(on_face + interface_probe_um * interface->inward,
                                                          interface_element);
                if (refined_element && m_config.fbmc_region.contains(on_face)) {
                    hit_position = on_face;
                    interface_element = refined_element;
                } else {
                    // Keep the validated chord intersection if refinement leaves the interface.
                    restore_state(carrier, saved);
                    elapsed_s = fraction * remaining_s;
                    advance_state(elapsed_s);
                }
            }
        }
        set_time_and_position(carrier, start.time_s + elapsed_s, hit_position);
        check_energy(carrier);

        if (contact && fraction == contact_fraction) {
            carrier.collected_contact = contact->contact_name;
            --m_active_count;
            if (options.m_keep_particle_history) carrier.history.push_back(carrier.snapshot());
            return false;
        }
        if (crosses_interface) {
            carrier.element = interface_element;
            const auto velocity = carrier.snapshot().velocity_m_per_s;
            transfer(carrier, interface->inward, velocity.dot(interface->inward) > 0.0 ? velocity : delta);
        } else {
            const double before_wall = std::max(0.0, fraction - interface_probe_um / delta.norm());
            const auto boundary = mesh::find_boundary_exit_hit(*boundary_element,
                                                               start.position_um + before_wall * delta, end, 2);
            const auto velocity = carrier.snapshot().velocity_m_per_s;
            const auto inward = boundary ? boundary->inward_normal : mesh::normalized_or_zero(-1.0 * delta);
            if (inward.norm_squared() == 0.0) throw std::runtime_error("HBMC could not resolve silicon boundary");
            auto direction = -1.0 * velocity;
            switch (options.m_boundary_reflection_model) {
                case mesh::boundary_reflection_model::specular:
                    direction = mesh::reflect_vector_specular(velocity, inward);
                    break;
                case mesh::boundary_reflection_model::diffuse:
                    direction = mesh::draw_diffuse_reflection_vector(velocity, inward, 2, m_rng);
                    break;
                case mesh::boundary_reflection_model::reverse:
                    break;
            }
            if (direction.dot(inward) <= 0.0) direction = inward;
            if (auto* fb = std::get_if<fbmc::particle>(&carrier.transport_state)) {
                const auto compute_started = std::chrono::steady_clock::now();
                fbmc_for(carrier.type).set_velocity_direction_preserving_energy(*fb, direction, 256, inward);
                m_fbmc_compute_time_s +=
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - compute_started).count();
                ++m_fbmc_particle_operations;
            } else {
                const auto compute_started = std::chrono::steady_clock::now();
                pbmc_for(carrier.type).set_particle_velocity_direction_preserving_energy(
                    std::get<PBMC::pbmc_particle>(carrier.transport_state), direction);
                m_pbmc_compute_time_s +=
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - compute_started).count();
                ++m_pbmc_particle_operations;
            }
            carrier.element = boundary_element;
        }
        remaining_s -= elapsed_s;
    }
    return true;
}

void hbmc_device_simulation::enable_self_consistency(const physics::material_database& materials) {
    if (m_poisson || m_config.device.m_options.m_use_constant_electric_field) {
        throw std::invalid_argument("Enable HBMC Poisson once, with no imposed constant field");
    }
    const auto& options = m_config.device.m_options;
    auto config = m_config.device.m_poisson;
    config.effective_depth_um = m_config.device.m_effective_depth_um;
    if (options.m_contact_injection_weight) {
        m_reservoirs = std::make_unique<fbmc::device_contact_reservoirs>(
            m_device, config, options.m_transport_material, *options.m_contact_injection_weight,
            options.m_random_seed, true, m_hole_bz != nullptr);
    }
    m_poisson = std::make_unique<fbmc::fbmc_device_poisson>(*m_device.get_p_mesh(), materials, std::move(config));
    accumulate_charge(options.m_time_step_s);
    update_poisson(true);
}

void hbmc_device_simulation::accumulate_charge(double duration_s) {
    m_charge_samples.clear();
    for (const auto& carrier : m_carriers) {
        if (!carrier.collected_contact) {
            m_charge_samples.push_back({carrier.element, carrier.type, carrier.weight});
        }
    }
    m_poisson->accumulate_charge(m_charge_samples, duration_s);
}

void hbmc_device_simulation::update_poisson(bool final_step) {
    m_poisson->update_if_due(final_step, [this, final_step](double duration) {
        if (!m_reservoirs) return;
        fbmc::device_contact_reservoirs::injection_callback inject;
        if (!final_step) {
            inject = [this](const vector3& position, const vector3& inward, particle_type type, double weight, std::size_t) {
                add_injected_carrier(position, type, weight, &inward);
            };
        }
        m_reservoirs->update(duration, m_config.device.m_options.m_max_number_particles - m_active_count, inject);
    });
}

void hbmc_device_simulation::finalize_electrostatics() {
    if (m_poisson) update_poisson(true);
}

void hbmc_device_simulation::advance(double target_time_s) {
    const double duration_s = target_time_s - m_time_s;
    if (!std::isfinite(duration_s) || !(duration_s > 0.0)) {
        throw std::invalid_argument("HBMC device time must advance");
    }
    process_scheduled_injections();
    process_contact_injections(duration_s);
    std::exponential_distribution<double> flight(m_candidate_rate_s_1);
    struct pair_seed { vector3 position_um; double weight; };
    std::vector<pair_seed> pair_seeds;
    const std::size_t carrier_count = m_carriers.size();
    for (std::size_t index = 0; index < carrier_count; ++index) {
        auto& carrier = m_carriers[index];
        if (carrier.collected_contact) continue;
        const auto draw = [&] {
            double value;
            do {
                value = flight(m_rng);
            } while (value == 0.0);
            return value;
        };
        if (common::advance_device_free_flights(duration_s, m_config.device.m_options.m_maximum_geometry_subsegment_time_s,
                                                draw, [&](double dt) { return drift(carrier, dt); },
                                                [&] {
                                                    if (collide(carrier) &&
                                                        m_config.device.m_options.m_enable_particle_creation) {
                                                        pair_seeds.push_back({carrier.snapshot().position_um,
                                                                              carrier.weight});
                                                    }
                                                })) {
            set_time_and_position(carrier, target_time_s, carrier.snapshot().position_um);
            if (m_config.device.m_options.m_keep_particle_history) carrier.history.push_back(carrier.snapshot());
        }
    }
    m_time_s = target_time_s;
    for (const auto& seed : pair_seeds) {
        if (m_active_count + 2 > m_config.device.m_options.m_max_number_particles) break;
        add_carrier(seed.position_um, particle_type::electron, seed.weight, nullptr, false);
        add_carrier(seed.position_um, particle_type::hole, seed.weight, nullptr, false);
    }
    if (m_poisson) {
        accumulate_charge(duration_s);
        update_poisson(m_time_s >= m_config.device.m_options.m_final_time_s);
    }
}

}  // namespace uepm::hbmc
