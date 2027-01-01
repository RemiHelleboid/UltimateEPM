/**
 * @file device_pbmc_simulation.cpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2026-05-04
 *
 *
 */

#include "device_trajectories.hpp"
#include "device_particles.hpp"
#include "device_pbmc_simulation.hpp"
#include "device_history.hpp"

#include <fmt/chrono.h>
#include <fmt/core.h>
#include <fmt/format.h>
#include <fmt/ostream.h>
#include <fmt/ranges.h>
#include <fmt/xchar.h>
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <atomic>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "device_free_flight.hpp"

#include "physical_constants.hpp"
#include "unit_conversion.hpp"
#include "vtkWriter.hpp"

namespace uepm::PBMC {
void device_pbmc_simulation::publish_history(double electron_weight, double hole_weight, bool frozen) {
    const auto& h = m_simulation_history;
    device_io::HistorySample row;
    row.step = m_state.m_iteration;
    row.time_s = h.m_list_times.back();
    row.electrons = h.m_list_nb_electrons.back();
    row.holes = h.m_list_nb_holes.back();
    row.electron_weight = electron_weight;
    row.hole_weight = hole_weight;
    if (row.electrons) row.electron_energy_eV = h.m_list_mean_electron_kinetic_energy_eV.back();
    if (row.holes) row.hole_energy_eV = h.m_list_mean_hole_kinetic_energy_eV.back();
    row.impact_events = h.m_list_nb_impact_ionization.back();
    if (row.electrons || row.holes) row.particle_energy_eV = h.m_list_mean_particle_kinetic_energy_eV.back();
    row.ramo_voltage_V = h.m_list_ramo_electrode_voltage_V.back();
    row.reference_voltage_V = h.m_list_reference_electrode_voltage_V.back();
    row.quench_bias_V = h.m_list_quench_bias_voltage_V.back();
    row.quench_device_A = h.m_list_quench_device_current_A.back();
    row.quench_resistor_A = h.m_list_quench_resistor_current_A.back();
    row.quench_drop_V = h.m_list_quench_voltage_drop_V.back();
    if (!frozen) {
        row.ramo_electron_A = h.m_list_ramo_current_electron.back();
        row.ramo_hole_A = h.m_list_ramo_current_hole.back();
        row.corrected_ramo_A = h.m_list_ramo_current.back();
        if (m_simulation_options.m_current_probe.m_enabled) {
            row.probe_electron_A = h.m_list_probe_ramo_current_electron.back();
            row.probe_hole_A = h.m_list_probe_ramo_current_hole.back();
        }
    }
    row.max_field_V_per_m = 100.0 * h.m_max_electric_field.back();
    row.set_contacts(h.m_contact_voltage_names, h.m_list_contact_voltages_V.back(), h.m_contact_flow_names,
                     h.m_list_cumulative_collected_charge_C.back(), h.m_list_cumulative_injected_charge_C.back());
    for (std::size_t i = 0; i < h.m_contact_flow_names.size(); ++i) {
        row.contacts.at(h.m_contact_flow_names[i]).charge->collected_electron_C = m_cumulative_collected_electron_charge_C.at(i);
    }
    m_history_writer->record(row);
}


struct impact_ionization_pair_seed {
    mesh::vector3 position;
    double        weight = 1.0;
};

void options_device_PBMC::validate() const {
    if (m_event_driven_scattering) {
        if (!(m_geometry_subsegment_time_s > 0.0) || !std::isfinite(m_geometry_subsegment_time_s) ||
            !(m_time_step > 0.0) || !std::isfinite(m_time_step) ||
            !(m_max_energy_eV > 0.0) || !std::isfinite(m_max_energy_eV) ||
            !(m_self_scattering_safety_factor >= 1.0) || !std::isfinite(m_self_scattering_safety_factor)) {
            throw std::invalid_argument("Event-driven PBMC requires finite positive time steps and max_energy_eV, and gamma_safety_factor >= 1");
        }
        if (m_enable_impurity_scattering) {
            throw std::invalid_argument("Event-driven PBMC requires transport.impurity_scattering: false because its device rate bound does not cover local impurities");
        }
    }
    if (m_time_step <= 0.0) {
        throw std::invalid_argument("--dt must be positive.");
    }
    if (m_t_max <= 0.0) {
        throw std::invalid_argument("--time must be positive.");
    }
    if (m_lattice_temperature < 0.0) {
        throw std::invalid_argument("--temperature must be non-negative.");
    }
    if (m_max_energy_eV <= 0.0) {
        throw std::invalid_argument("--max-energy must be positive.");
    }
    if (m_self_scattering_safety_factor <= 0.0) {
        throw std::invalid_argument("--gamma-safety must be positive.");
    }
    if (m_gamma_max_energy_samples < 2) {
        throw std::invalid_argument("--gamma-samples must be at least 2.");
    }
    if (m_max_number_particle == 0) {
        throw std::invalid_argument("--max-particles must be positive.");
    }
    if (m_frequency_export_trajectory <= 0) {
        throw std::invalid_argument("--export-frequency must be positive.");
    }
    if (!std::isfinite(m_contact_current_window_s) || m_contact_current_window_s < 0.0) {
        throw std::invalid_argument("Contact-current averaging window must be finite and non-negative.");
    }
    if (m_nb_threads <= 0) {
        throw std::invalid_argument("--nthreads must be positive.");
    }
    if (m_enable_scheduled_particle_injection) {
        const auto &injection = m_scheduled_particle_injection;
        if (injection.m_time_s < 0.0) {
            throw std::invalid_argument("--inject-time must be non-negative.");
        }
        if (injection.m_time_s > m_t_max) {
            throw std::invalid_argument("--inject-time cannot be larger than --time.");
        }
        if (injection.m_weight <= 0.0) {
            throw std::invalid_argument("--inject-weight must be positive.");
        }
    }
}

vector3 device_pbmc_simulation::get_RamoUnitaryElectricField_at_position(const mesh::vector3 &position) const {
    return get_RamoUnitaryElectricField_at_position(position, nullptr);
}

vector3 device_pbmc_simulation::get_RamoUnitaryElectricField_at_position(
    const mesh::vector3 &position,
    const mesh::element *containing_element) const {
    if (m_state.m_use_constant_RamoUnitaryElectricField) {
        return m_state.m_RamoUnitaryElectricField_Vm_per_cm;
    }
    if (containing_element != nullptr) {
        return containing_element->interpolate_vector_at_location("RamoUnitaryPotential_gradient", position);
    }
    vector3 ramo_unitary_electric_field =
        m_device.interpolate_vector_at_location("RamoUnitaryPotential_gradient", position);
    return ramo_unitary_electric_field;
}

double device_pbmc_simulation::get_total_electron_weight() const {
    double total = 0.0;
    for (const auto &particle : m_list_particles) {
        if (particle->type() == particle_type::electron) {
            total += particle->weight();
        }
    }
    return total;
}

double device_pbmc_simulation::get_total_hole_weight() const {
    double total = 0.0;
    for (const auto &particle : m_list_particles) {
        if (particle->type() == particle_type::hole) {
            total += particle->weight();
        }
    }
    return total;
}

pbmc_transport_config device_pbmc_simulation::make_transport_config(const options_device_PBMC &options,
                                                                    particle_type              carrier_type) {
    pbmc_transport_config cfg;
    cfg.m_carrier_type                     = carrier_type;
    cfg.m_lattice_temperature              = options.m_lattice_temperature;
    cfg.m_max_energy_eV                    = options.m_max_energy_eV;
    cfg.m_self_scattering_safety_factor    = options.m_self_scattering_safety_factor;
    cfg.m_gamma_max_energy_samples         = options.m_gamma_max_energy_samples;
    cfg.m_enable_impact_ionization         = options.m_activate_impact_ionization;
    cfg.m_enable_impurity_scattering       = options.m_enable_impurity_scattering;
    cfg.m_impurity_density_source          = impurity_density_source::particle_local;
    cfg.m_background_impurity_density_cm_3 = 0.0;
    if (options.m_enable_impurity_scattering) {
        cfg.m_impurity_scattering_model = options.m_impurity_scattering_model;
        cfg.m_impurity_screening_model  = options.m_impurity_screening_model;
    }
    return cfg;
}

pbmc_transport_kernel &device_pbmc_simulation::transport_for(particle_type type) {
    if (type == particle_type::electron) {
        return m_electron_transport;
    }

    return m_hole_transport;
}

const pbmc_transport_kernel &device_pbmc_simulation::transport_for(particle_type type) const {
    if (type == particle_type::electron) {
        return m_electron_transport;
    }

    return m_hole_transport;
}

void device_pbmc_simulation::initialize_thread_transports(int seed_random_generator) {
    const auto number_threads = static_cast<std::size_t>(m_simulation_options.m_nb_threads);
    if (number_threads <= 1) {
        return;
    }

    m_thread_electron_transports.assign(number_threads, m_electron_transport);
    m_thread_hole_transports.assign(number_threads, m_hole_transport);

    for (std::size_t thread_index = 0; thread_index < number_threads; ++thread_index) {
        const auto offset = static_cast<std::uint64_t>(7919 * thread_index);
        m_thread_electron_transports[thread_index].seed(static_cast<std::uint64_t>(seed_random_generator) + offset);
        m_thread_hole_transports[thread_index].seed(static_cast<std::uint64_t>(seed_random_generator) + offset + 1);
    }
}

pbmc_transport_kernel &device_pbmc_simulation::transport_for(particle_type type, std::size_t thread_index) {
    if (m_thread_electron_transports.empty()) {
        return transport_for(type);
    }

    if (type == particle_type::electron) {
        return m_thread_electron_transports.at(thread_index);
    }
    return m_thread_hole_transports.at(thread_index);
}

void device_pbmc_simulation::initialize_particle_transport_state(pbmc_particle &particle) {
    auto &transport = transport_for(particle.type());

    if (transport.valleys().empty()) {
        throw std::runtime_error("transport kernel has no valleys/bands");
    }

    particle.state().valley_index = particle.index() % transport.valleys().size();

    particle.set_data_from_device(m_dimension, m_simulation_options.m_enable_impurity_scattering);
    transport.initialize_particle_state(particle, particle.get_lattice_temperature());

    if (m_simulation_options.m_keep_particles_history) {
        particle.record_state();
    }
}

void device_pbmc_simulation::flatten_particle_positions_for_2d() {
    if (m_dimension != 2) {
        return;
    }
    for (auto &p_particle : m_list_particles) {
        p_particle->state().position.set_z(0.0);
        p_particle->state().previous_position.set_z(0.0);
    }
}

void device_pbmc_simulation::initialize_scheduled_particle_injection() {
    m_state.m_scheduled_particle_injection_done = !m_simulation_options.m_enable_scheduled_particle_injection;
    if (!m_simulation_options.m_enable_scheduled_particle_injection) {
        return;
    }
    const auto &injection = m_simulation_options.m_scheduled_particle_injection;
    if (injection.m_time_s < 0.0) {
        throw std::invalid_argument("Scheduled particle injection time must be non-negative.");
    }
    if (injection.m_weight <= 0.0) {
        throw std::invalid_argument("Scheduled particle injection weight must be positive.");
    }
}

bool device_pbmc_simulation::has_pending_scheduled_particle_injection() const {
    if (!m_simulation_options.m_enable_scheduled_particle_injection) {
        return false;
    }
    if (m_state.m_scheduled_particle_injection_done) {
        return false;
    }
    return m_simulation_options.m_scheduled_particle_injection.m_time_s <= m_simulation_options.m_t_max;
}

void device_pbmc_simulation::validate_time_step_against_scattering_rate() const {
    const double gamma_max_s_1 = std::max(m_electron_transport.gamma_max(), m_hole_transport.gamma_max());
    if (gamma_max_s_1 <= 0.0) {
        throw std::invalid_argument("PBMC gamma_max must be positive before validating the device time step.");
    }

    const double     scattering_step_ratio = m_simulation_options.m_time_step * gamma_max_s_1;
    constexpr double warning_ratio         = 0.05;
    constexpr double error_ratio           = 0.10;

    if (scattering_step_ratio > error_ratio) {
        throw std::invalid_argument(fmt::format(
            "PBMC device time step is too large for fixed-step scattering: dt * gamma_max = {:.6e} "
            "(dt = {:.6e} s, gamma_max = {:.6e} s^-1). Device PBMC applies at most one scattering event per "
            "fixed time step, so use dt <= {:.6e} s or increase gamma/max-energy settings only if gamma_max is "
            "underestimated.",
            scattering_step_ratio,
            m_simulation_options.m_time_step,
            gamma_max_s_1,
            error_ratio / gamma_max_s_1));
    }

    if (scattering_step_ratio > warning_ratio) {
        fmt::print(stderr,
                   "WARNING: PBMC device time step is close to the fixed-step scattering limit: "
                   "dt * gamma_max = {:.6e} (dt = {:.6e} s, gamma_max = {:.6e} s^-1). "
                   "For better accuracy, prefer dt <= {:.6e} s.\n",
                   scattering_step_ratio,
                   m_simulation_options.m_time_step,
                   gamma_max_s_1,
                   warning_ratio / gamma_max_s_1);
    }
}

void device_pbmc_simulation::initialize_device_scattering() {
    if (m_simulation_options.m_event_driven_scattering) m_simulation_options.validate();
    m_electron_transport.initialize();
    m_hole_transport.initialize();
    if (!m_simulation_options.m_event_driven_scattering) {
        validate_time_step_against_scattering_rate();
        return;
    }
    double max_temperature_K = m_simulation_options.m_lattice_temperature;
    for (const auto& vertex : m_device.get_p_mesh()->get_list_vertices()) {
        max_temperature_K = std::max(max_temperature_K, vertex.get_temperature());
    }
    for (auto* kernel : {&m_electron_transport, &m_hole_transport}) {
        double bound = 0.0;
        // The phonon and impact rates are nondecreasing in energy and
        // temperature. Use the highest mesh temperature for the device bound.
        for (std::size_t band = 0; band < kernel->valleys().size(); ++band) {
            bound = std::max(bound, kernel->total_scattering_rate_for_energy(
                                        band, m_simulation_options.m_max_energy_eV, max_temperature_K));
        }
        kernel->ensure_gamma_max_covers(bound);
    }
}

void device_pbmc_simulation::inject_scheduled_particle_if_due() {
    if (!has_pending_scheduled_particle_injection()) {
        return;
    }

    const auto &injection = m_simulation_options.m_scheduled_particle_injection;

    // Inject at the first transport-step boundary at or after the requested
    // time. This avoids creating the particle at the beginning of the
    // preceding step and propagating it for a full dt before it exists.
    if (m_state.m_time_s < injection.m_time_s) {
        return;
    }

    if (m_list_particles.size() >= m_simulation_options.m_max_number_particle) {
        fmt::print(stderr,
                   "Warning: scheduled particle injection skipped at t={:.6e} s "
                   "because max particle count was reached.\n",
                   injection.m_time_s);

        m_state.m_scheduled_particle_injection_done                = true;
        m_simulation_options.m_scheduled_particle_injection.m_done = true;
        return;
    }
    add_particle_at_position(injection.m_position_um, injection.m_particle_type, injection.m_weight);
    m_state.m_scheduled_particle_injection_done                = true;
    m_simulation_options.m_scheduled_particle_injection.m_done = true;
    fmt::print("\nScheduled particle injected at t={:.6e} s, "
               "position=({:.6e}, {:.6e}, {:.6e}) um, weight={:.6e}\n",
               injection.m_time_s,
               injection.m_position_um.x(),
               injection.m_position_um.y(),
               injection.m_position_um.z(),
               injection.m_weight);
}

device_pbmc_simulation::device_pbmc_simulation(const device::device      &simulation_device,
                                               const options_device_PBMC &simulation_option,
                                               int                        seed_random_generator)
    : m_device(simulation_device),
      m_electron_transport(make_transport_config(simulation_option, particle_type::electron),
                           simulation_option.m_material_model,
                           seed_random_generator),
      m_hole_transport(make_transport_config(simulation_option, particle_type::hole),
                       simulation_option.m_material_model,
                       seed_random_generator + 1),
      m_dimension(m_device.get_dimension()),
      m_simulation_options(simulation_option),
      m_boundary_reflection_rng(static_cast<unsigned int>(seed_random_generator + 2)) {
    m_simulation_history.m_initial_seed_rng = seed_random_generator;
    initialize_device_scattering();
    initialize_thread_transports(seed_random_generator);
    initialize_scheduled_particle_injection();
    initialize_contact_flow_tracking();
}

device_pbmc_simulation::device_pbmc_simulation(const device::device      &device_simulation,
                                               const options_device_PBMC &simulation_option,
                                               const mesh::vector3       &starting_position,
                                               std::size_t                number_electrons_start,
                                               std::size_t                number_holes_start,
                                               int                        seed_random_generator)
    : m_device(device_simulation),
      m_electron_transport(make_transport_config(simulation_option, particle_type::electron),
                           simulation_option.m_material_model,
                           seed_random_generator),
      m_hole_transport(make_transport_config(simulation_option, particle_type::hole),
                       simulation_option.m_material_model,
                       seed_random_generator + 1),
      m_dimension(m_device.get_dimension()),
      m_simulation_options(simulation_option),
      m_boundary_reflection_rng(static_cast<unsigned int>(seed_random_generator + 2)) {
    initialize_device_scattering();
    initialize_thread_transports(seed_random_generator);
    m_simulation_history.m_initial_seed_rng = seed_random_generator;
    initialize_contact_flow_tracking();
    if (number_electrons_start + number_holes_start == 0) {
        initialize_scheduled_particle_injection();
        return;
    }
    mesh::element *first_element{nullptr};
    if (m_dimension == 2) {
        first_element = m_device.find_element_at_location(starting_position.to_2d());
    } else {
        first_element = m_device.find_element_at_location(starting_position);
    }
    if (first_element == nullptr) {
        std::cout << "Error : particle can't find its first element. No particle created.    " << starting_position
                  << std::endl;
        return;
    }
    // Creation of electrons and then holes
    m_list_particles.reserve(number_electrons_start + number_holes_start);

    for (std::size_t i = 0; i < number_electrons_start; ++i) {
        const std::size_t particle_index = m_state.m_counter_particles_created++;
        m_list_particles.push_back(std::make_unique<pbmc_particle>(particle_index, particle_type::electron));
    }

    for (std::size_t i = 0; i < number_holes_start; ++i) {
        const std::size_t particle_index = m_state.m_counter_particles_created++;
        m_list_particles.push_back(std::make_unique<pbmc_particle>(particle_index, particle_type::hole));
    }

    //  Setup the initial position (unique), random number for RPLA and set containing elements for each particles.
    for (auto &p_particle : m_list_particles) {
        auto particle_position = starting_position;
        if (m_dimension == 2) {
            particle_position.set_z(0.0);
        }
        p_particle->set_position(particle_position);
        p_particle->set_weight(1.0);
        p_particle->set_containing_element(first_element);

        initialize_particle_transport_state(*p_particle);
    }

    initialize_scheduled_particle_injection();
}

void device_pbmc_simulation::initialize_contact_flow_tracking() {
    const auto contacts = m_device.get_list_contacts();
    m_contact_flow_names.clear();
    m_contact_flow_names.reserve(contacts.size());
    for (const auto &contact : contacts) {
        m_contact_flow_names.push_back(contact.get_contact_name());
    }
    m_step_collected_electron_charge_C.assign(contacts.size(), 0.0);
    m_step_collected_hole_charge_C.assign(contacts.size(), 0.0);
    m_cumulative_collected_charge_C.assign(contacts.size(), 0.0);
    m_cumulative_collected_electron_charge_C.assign(contacts.size(), 0.0);
    m_step_injected_charge_C.assign(contacts.size(), 0.0);
    m_cumulative_injected_charge_C.assign(contacts.size(), 0.0);
    m_simulation_history.set_contact_flow_names(m_contact_flow_names);
    m_simulation_history.set_contact_current_window_s(m_simulation_options.m_contact_current_window_s);
}

void device_pbmc_simulation::reset_step_contact_flow() {
    std::fill(m_step_collected_electron_charge_C.begin(), m_step_collected_electron_charge_C.end(), 0.0);
    std::fill(m_step_collected_hole_charge_C.begin(), m_step_collected_hole_charge_C.end(), 0.0);
    std::fill(m_step_injected_charge_C.begin(), m_step_injected_charge_C.end(), 0.0);
}

void device_pbmc_simulation::record_contact_collection(const pbmc_particle &particle, std::size_t contact_index) {
    record_contact_collection(particle.type(), particle.weight(), contact_index);
    if (m_trajectories) m_trajectories->collect(particle.index(),device_io::Transport::PBMC);
}

void device_pbmc_simulation::record_contact_collection(particle_type type,
                                                        double        weight,
                                                        std::size_t   contact_index) {
    if (contact_index >= m_contact_flow_names.size()) {
        throw std::out_of_range("collected-particle contact index is out of range");
    }
    const double collected_charge_C =
        weight * (type == particle_type::electron ? -uepm::constants::q_e : uepm::constants::q_e);
    if (type == particle_type::electron) {
        m_step_collected_electron_charge_C[contact_index] += collected_charge_C;
        m_cumulative_collected_electron_charge_C[contact_index] += collected_charge_C;
    } else {
        m_step_collected_hole_charge_C[contact_index] += collected_charge_C;
    }
    m_cumulative_collected_charge_C[contact_index] += collected_charge_C;
}

void device_pbmc_simulation::record_contact_injection(particle_type type,
                                                       double        weight,
                                                       std::size_t   contact_index) {
    if (contact_index >= m_contact_flow_names.size()) {
        throw std::out_of_range("injected-particle contact index is out of range");
    }
    const double injected_charge_C =
        weight * (type == particle_type::electron ? -uepm::constants::q_e : uepm::constants::q_e);
    m_step_injected_charge_C[contact_index] += injected_charge_C;
    m_cumulative_injected_charge_C[contact_index] += injected_charge_C;
}

std::vector<double> device_pbmc_simulation::collected_contact_electron_currents_A() const {
    std::vector<double> currents = m_step_collected_electron_charge_C;
    for (auto &current : currents) {
        current /= m_simulation_options.m_time_step;
    }
    return currents;
}

std::vector<double> device_pbmc_simulation::collected_contact_hole_currents_A() const {
    std::vector<double> currents = m_step_collected_hole_charge_C;
    for (auto &current : currents) {
        current /= m_simulation_options.m_time_step;
    }
    return currents;
}

std::vector<double> device_pbmc_simulation::collected_contact_total_currents_A() const {
    auto       currents      = collected_contact_electron_currents_A();
    const auto hole_currents = collected_contact_hole_currents_A();
    for (std::size_t index = 0; index < currents.size(); ++index) {
        currents[index] += hole_currents[index];
    }
    return currents;
}

std::vector<double> device_pbmc_simulation::injected_contact_currents_A() const {
    std::vector<double> currents = m_step_injected_charge_C;
    for (auto& current : currents) {
        current /= m_simulation_options.m_time_step;
    }
    return currents;
}

std::vector<double> device_pbmc_simulation::net_contact_currents_A() const {
    auto currents = collected_contact_total_currents_A();
    const auto injected_currents = injected_contact_currents_A();
    for (std::size_t index = 0; index < currents.size(); ++index) {
        currents[index] -= injected_currents[index];
    }
    return currents;
}

std::vector<double> device_pbmc_simulation::cumulative_net_contact_charges_C() const {
    auto charges = m_cumulative_collected_charge_C;
    for (std::size_t index = 0; index < charges.size(); ++index) {
        charges[index] -= m_cumulative_injected_charge_C[index];
    }
    return charges;
}

void device_pbmc_simulation::add_particle_at_position(const mesh::vector3 &location,
                                                      particle_type        type_of_particle,
                                                      double               weight) {
    const auto count = m_list_particles.size();
    add_particle_at_time(location, type_of_particle, weight, m_state.m_time_s);
    if (m_trajectories && m_list_particles.size()>count)
        m_trajectories->inject(m_list_particles.back()->index(),device_io::Transport::PBMC);
}

void device_pbmc_simulation::add_particle_at_time(const mesh::vector3 &location,
                                                 particle_type type_of_particle, double weight, double time_s) {
    mesh::vector3 particle_location = location;
    if (m_dimension == 2) {
        particle_location.set_z(0.0);
    }
    mesh::element *first_element{nullptr};
    if (m_dimension == 2) {
        first_element = m_device.find_element_at_location(particle_location);
    } else {
        first_element = m_device.find_element_at_location(particle_location);
    }
    if (first_element == nullptr) {
        std::cout << "Error : particle can't find its first element. No particle created.    " << location << std::endl;
        return;
    }
    const std::size_t idx_particle = m_state.m_counter_particles_created++;
    particle_state    initial_state{};
    initial_state.time              = time_s;
    initial_state.position          = particle_location;
    initial_state.previous_position = particle_location;
    if (type_of_particle == particle_type::electron) {
        m_list_particles.push_back(
            std::make_unique<pbmc_particle>(idx_particle, particle_type::electron, initial_state, weight));
    } else {
        m_list_particles.push_back(
            std::make_unique<pbmc_particle>(idx_particle, particle_type::hole, initial_state, weight));
    }
    auto &particle = *m_list_particles.back();

    particle.set_containing_element(first_element);
    particle.set_weight(weight);

    initialize_particle_transport_state(particle);
}

void device_pbmc_simulation::add_particles_at_positions(const std::vector<mesh::vector3> &positions,
                                                        particle_type                     type_of_particle,
                                                        double                            weight) {
    // Reserve memory for all particles upfront
    m_list_particles.reserve(m_list_particles.size() + positions.size());
    for (const auto &location : positions) {
        mesh::vector3 particle_location = location;
        if (m_dimension == 2) {
            particle_location.set_z(0.0);
        }
        mesh::element *first_element{nullptr};
        if (m_dimension == 2) {
            first_element = m_device.find_element_at_location(particle_location);
        } else {
            first_element = m_device.find_element_at_location(particle_location);
        }

        if (first_element == nullptr) {
            std::cout << "Error : particle can't find its first element. No particle created.    " << location
                      << std::endl;
            continue;
        }

        const std::size_t idx_particle = m_state.m_counter_particles_created++;
        particle_state    initial_state{};
        initial_state.position          = particle_location;
        initial_state.previous_position = particle_location;
        if (type_of_particle == particle_type::electron) {
            m_list_particles.push_back(
                std::make_unique<pbmc_particle>(idx_particle, particle_type::electron, initial_state, weight));
        } else {
            m_list_particles.push_back(
                std::make_unique<pbmc_particle>(idx_particle, particle_type::hole, initial_state, weight));
        }
        auto &particle = *m_list_particles.back();

        particle.set_containing_element(first_element);
        particle.set_weight(weight);

        initialize_particle_transport_state(particle);
    }
}

void device_pbmc_simulation::add_particles_at_positions_with_directions(
    const std::vector<mesh::vector3> &positions,
    const std::vector<mesh::vector3> &directions,
    particle_type                     type_of_particle,
    double                            weight,
    contact_injection_distribution    distribution) {
    if (positions.size() != directions.size()) {
        throw std::invalid_argument("Contact particle positions and directions must have the same size.");
    }

    for (std::size_t index = 0; index < positions.size(); ++index) {
        const std::size_t particle_count_before_add = m_list_particles.size();
        add_particle_at_position(positions[index], type_of_particle, weight);
        if (m_list_particles.size() == particle_count_before_add) {
            continue;
        }

        auto &particle = *m_list_particles.back();
        auto inward_normal = directions[index];
        inward_normal.re_normalize();
        auto& transport = transport_for(type_of_particle);
        switch (distribution) {
            case contact_injection_distribution::maxwellian:
                if (particle.state().velocity.dot(inward_normal) < 0.0) {
                    const auto inward_velocity_direction =
                        mesh::reflect_vector_specular(particle.state().velocity, inward_normal);
                    transport.set_particle_velocity_direction_preserving_energy(particle, inward_velocity_direction);
                }
                break;
            case contact_injection_distribution::velocity_weighted_maxwellian:
                transport.initialize_particle_state_from_parabolic_contact_flux(
                    particle, particle.get_lattice_temperature(), inward_normal);
                break;
        }
    }
}

void device_pbmc_simulation::restore_particle(const device_io::ParticleState& row) {
    if (m_list_particles.size() >= m_simulation_options.m_max_number_particle)
        throw std::invalid_argument("PBMC restart exceeds simulation.max_particles");
    const auto type = row.hole ? particle_type::hole : particle_type::electron;
    auto& transport = transport_for(type);
    particle_state state{};
    state.position = row.position_um.as<mesh::vector3>();
    if (m_dimension == 2) state.position.to_2d_inplace();
    state.previous_position = state.position;
    auto* element = m_device.find_element_at_location(state.position);
    if (!element || m_device.get_material_name_at_element(element) != "Silicon")
        throw std::invalid_argument("Particle outside silicon transport region");
    auto particle = std::make_unique<pbmc_particle>(row.id, type, state, row.weight);
    particle->set_containing_element(element);
    particle->set_data_from_device(m_dimension, m_simulation_options.m_enable_impurity_scattering);
    auto& restored = particle->state();
    const auto velocity = row.velocity_m_per_s.as<mesh::vector3>();
    if (row.model == device_io::Transport::PBMC) {
        if (row.valley >= transport.valleys().size()) throw std::invalid_argument("Invalid PBMC valley");
        restored.valley_index = row.valley;
        restored.local_k = row.k_per_m.as<mesh::vector3>();
        restored.velocity = velocity;
        restored.kinetic_energy = row.energy_eV;
        restored.gamma = row.gamma_eV;
    } else {
        restored.valley_index = row.last_pbmc_valley.value_or(row.id % transport.valleys().size());
        if (restored.valley_index >= transport.valleys().size()) throw std::invalid_argument("Invalid PBMC valley");
        transport.initialize_particle_state(*particle, particle->get_lattice_temperature());
        if (row.model == device_io::Transport::FBMC) restored.kinetic_energy = row.energy_eV;
        transport.set_particle_velocity_direction_preserving_energy(*particle,
            velocity.norm_squared() > 0 ? velocity : mesh::vector3{1,0,0});
    }
    if (m_simulation_options.m_keep_particles_history) particle->record_state();
    m_state.m_counter_particles_created = std::max(m_state.m_counter_particles_created, row.id + 1);
    m_list_particles.push_back(std::move(particle));
}

std::size_t device_pbmc_simulation::load_particles_from_state_csv(const std::string &filename) {
    m_list_particles.clear();
    m_state.m_counter_particles_created = 0;
    return device_io::read_particles(filename, [this](const auto& row) { restore_particle(row); });
}

std::size_t device_pbmc_simulation::get_number_electrons() const {
    std::size_t nb_electron =
        std::accumulate(m_list_particles.begin(),
                        m_list_particles.end(),
                        0,
                        [](const std::size_t nb_part, const auto &p_part) {
                            return nb_part + static_cast<std::size_t>(p_part->type() == particle_type::electron);
                        });
    return nb_electron;
}

std::size_t device_pbmc_simulation::get_number_holes() const {
    std::size_t nb_hole =
        std::accumulate(m_list_particles.begin(),
                        m_list_particles.end(),
                        0,
                        [](const std::size_t nb_part, const auto &p_part_2) {
                            return nb_part + static_cast<std::size_t>(p_part_2->type() == particle_type::hole);
                        });
    return nb_hole;
}

std::array<double, 3> device_pbmc_simulation::get_mean_kinetic_energies_eV() const {
    double      electron_energy_sum_eV = 0.0;
    double      hole_energy_sum_eV     = 0.0;
    std::size_t nb_electrons           = 0;
    std::size_t nb_holes               = 0;

    for (const auto &particle : m_list_particles) {
        if (particle->type() == particle_type::electron) {
            electron_energy_sum_eV += particle->state().kinetic_energy;
            ++nb_electrons;
        } else {
            hole_energy_sum_eV += particle->state().kinetic_energy;
            ++nb_holes;
        }
    }

    const double undefined_mean = std::numeric_limits<double>::quiet_NaN();
    const double mean_electron_energy_eV =
        nb_electrons == 0 ? undefined_mean : electron_energy_sum_eV / static_cast<double>(nb_electrons);
    const double mean_hole_energy_eV =
        nb_holes == 0 ? undefined_mean : hole_energy_sum_eV / static_cast<double>(nb_holes);
    const std::size_t nb_particles = nb_electrons + nb_holes;
    const double      mean_particle_energy_eV =
        nb_particles == 0 ? undefined_mean
                               : (electron_energy_sum_eV + hole_energy_sum_eV) / static_cast<double>(nb_particles);

    return {mean_electron_energy_eV, mean_hole_energy_eV, mean_particle_energy_eV};
}

double device_pbmc_simulation::ramo_current_scale_factor() const {
    // The mesh stores the weighting field in cm^-1, whereas particle
    // velocities are expressed in m/s. Convert cm^-1 to m^-1 so that
    // q * v dot E_weighting is returned in amperes.
    return uepm::units::electric_field_V_per_cm_to_V_per_m;
}

// Compute Ramo current for a given single particle
double device_pbmc_simulation::compute_ramo_current_for_particle(const pbmc_particle &particle) const {
    const double scale_factor = ramo_current_scale_factor();
    auto         position     = particle.state().position;
    if (m_dimension == 2) {
        position.to_2d_inplace();
    }
    const auto weighting_field_m =
        get_RamoUnitaryElectricField_at_position(position, particle.get_containing_element());
    double current_contribution = scale_factor * particle.weight() * particle.get_signed_charge() *
                                  particle.state().velocity.dot(weighting_field_m);
    return current_contribution;
}

std::pair<double, double> device_pbmc_simulation::compute_ramo_current() const {
    const auto currents = compute_ramo_currents(true, false);
    return std::make_pair(currents.electron, currents.hole);
}

device_pbmc_simulation::ramo_current_components device_pbmc_simulation::compute_ramo_currents(
    bool include_full,
    bool include_probe) const {
    ramo_current_components currents{};
    const double            scale_factor           = ramo_current_scale_factor();
    const bool              current_probe_enabled  = m_simulation_options.m_current_probe.m_enabled;
    const bool              include_probe_currents = include_probe && current_probe_enabled;

    for (const auto &particle : m_list_particles) {
        auto position = particle->state().position;

        if (m_dimension == 2) {
            position.to_2d_inplace();
        }

        const bool inside_probe =
            current_probe_enabled &&
            ((m_dimension == 2) ? m_simulation_options.m_current_probe.m_box_um.is_inside_2d(position)
                                : m_simulation_options.m_current_probe.m_box_um.is_inside(position));
        if (!include_full && !(include_probe_currents && inside_probe)) {
            continue;
        }

        const auto weighting_field_m =
            get_RamoUnitaryElectricField_at_position(position, particle->get_containing_element());
        const auto current = scale_factor * particle->weight() * particle->get_signed_charge() *
                             particle->state().velocity.dot(weighting_field_m);

        if (particle->type() == particle_type::electron) {
            if (include_full) {
                currents.electron += current;
            }
            if (include_probe_currents && inside_probe) {
                currents.probe_electron += current;
            }
        } else {
            if (include_full) {
                currents.hole += current;
            }
            if (include_probe_currents && inside_probe) {
                currents.probe_hole += current;
            }
        }
    }

    return currents;
}

std::pair<double, double> device_pbmc_simulation::compute_probe_ramo_current() const {
    if (!m_simulation_options.m_current_probe.m_enabled) {
        return {0.0, 0.0};
    }
    const auto currents = compute_ramo_currents(false, true);
    return {currents.probe_electron, currents.probe_hole};
}

void device_pbmc_simulation::transport_particles_one_time_step() {
    reset_step_contact_flow();
    inject_scheduled_particle_if_due();
    const double                             dt = m_simulation_options.m_time_step;
    if (m_simulation_options.m_event_driven_scattering) {
        transport_event_driven(dt);
        return;
    }
    const auto                               number_particles = static_cast<std::int64_t>(m_list_particles.size());

#pragma omp parallel for if (m_simulation_options.m_nb_threads > 1) num_threads(m_simulation_options.m_nb_threads)
    for (std::int64_t particle_index = 0; particle_index < number_particles; ++particle_index) {
        auto &particle                     = *m_list_particles[static_cast<std::size_t>(particle_index)];
        particle.state().previous_position = particle.state().position;
        particle.set_data_from_device(m_dimension, m_simulation_options.m_enable_impurity_scattering);
        const auto thread_index = static_cast<std::size_t>(omp_get_thread_num());
        auto      &transport    = transport_for(particle.type(), thread_index);
        // Electric field is in V/cm, but we need it in V/m for the transport kernel, so we convert it here.
        constexpr double cm_to_m = 1.0e2;
        transport.drift_particle(particle, particle.state().electric_field * cm_to_m, dt);
    }
    flatten_particle_positions_for_2d();
    update_element_and_check_boundary();
    remove_collected_particles();

    const auto scattering_particle_count = static_cast<std::int64_t>(m_list_particles.size());
    m_scattering_events_scratch.resize(static_cast<std::size_t>(scattering_particle_count));

#pragma omp parallel for if (m_simulation_options.m_nb_threads > 1) num_threads(m_simulation_options.m_nb_threads)
    for (std::int64_t particle_index = 0; particle_index < scattering_particle_count; ++particle_index) {
        auto &particle = *m_list_particles[static_cast<std::size_t>(particle_index)];
        particle.set_data_from_device(m_dimension, m_simulation_options.m_enable_impurity_scattering);

        // Scattering
        const auto thread_index = static_cast<std::size_t>(omp_get_thread_num());
        auto      &transport    = transport_for(particle.type(), thread_index);
        m_scattering_events_scratch[static_cast<std::size_t>(particle_index)] =
            transport.scatter_particle(particle, dt);

        if (m_simulation_options.m_keep_particles_history) {
            particle.record_state();
        }
    }

    for (std::size_t particle_index = 0; particle_index < m_scattering_events_scratch.size(); ++particle_index) {
        auto &particle = *m_list_particles[particle_index];
        const auto channel = m_scattering_events_scratch[particle_index];
        if (m_trajectories && channel!=scattering_event::self_scattering)
            m_trajectories->scatter(particle.index(),device_io::Transport::PBMC,channel==scattering_event::impact_ionization);
        if (channel == scattering_event::impact_ionization) {
            record_impact_pair(particle.state().position, particle.weight(), m_state.m_time_s + dt);
        }
    }

    if (m_list_particles.size() > m_scattering_events_scratch.size()) {
        flatten_particle_positions_for_2d();
        update_element_and_check_boundary();
        remove_collected_particles();
    }
}

void device_pbmc_simulation::record_impact_pair(const mesh::vector3 &position, double weight, double time_s) {
    m_simulation_history.m_last_impact_ionization_position = position;
    m_simulation_history.m_impact_ionization_positions.push_back(position);
    if (m_simulation_options.m_particle_creation_activated &&
        (m_simulation_options.m_scheduled_particle_injection.m_done ||
         (m_simulation_options.m_event_driven_scattering && !m_simulation_options.m_enable_scheduled_particle_injection)) &&
        m_list_particles.size() + 2 <= m_simulation_options.m_max_number_particle) {
        add_particle_at_time(position, particle_type::electron, weight, time_s);
        add_particle_at_time(position, particle_type::hole, weight, time_s);
    }
}

void device_pbmc_simulation::advance_particles_one_time_step() {
    transport_particles_one_time_step();
    m_state.m_time_s += m_simulation_options.m_time_step;
    ++m_state.m_iteration;
}

void device_pbmc_simulation::set_particles_transport_data_from_device() {
    for (auto &p_particle : m_list_particles) {
        p_particle->set_data_from_device(m_dimension, m_simulation_options.m_enable_impurity_scattering);
    }
}

void reflect_particle_to_previous_position(pbmc_particle &particle) {
    auto &state = particle.state();

    state.position = state.previous_position;

    state.velocity *= -1.0;
    state.local_k *= -1.0;
}

void reflect_particle_to_previous_position(pbmc_particle                  &particle,
                                           mesh::boundary_reflection_model reflection_model,
                                           const mesh::element            &old_element,
                                           int                             dimension,
                                           const pbmc_transport_kernel    &transport,
                                           std::minstd_rand               &rng) {
    auto &state = particle.state();

    if (reflection_model == mesh::boundary_reflection_model::reverse) {
        reflect_particle_to_previous_position(particle);
        return;
    }

    const auto hit = mesh::find_boundary_exit_hit(old_element, state.previous_position, state.position, dimension);
    if (!hit.has_value()) {
        reflect_particle_to_previous_position(particle);
        return;
    }

    const mesh::vector3 trial_position         = state.position;
    const mesh::vector3 remaining_displacement = trial_position - hit->position;

    if (reflection_model == mesh::boundary_reflection_model::specular) {
        const mesh::vector3 outgoing_velocity_direction =
            mesh::reflect_vector_specular(state.velocity, hit->inward_normal);
        transport.set_particle_velocity_direction_preserving_energy(particle, outgoing_velocity_direction);
        const mesh::vector3 outgoing_displacement =
            mesh::reflect_vector_specular(remaining_displacement, hit->inward_normal);
        state.position = mesh::place_reflected_position_inside(old_element,
                                                               state.previous_position,
                                                               trial_position,
                                                               *hit,
                                                               outgoing_displacement,
                                                               dimension);
        return;
    }

    const mesh::vector3 outgoing_velocity_direction =
        mesh::draw_diffuse_reflection_vector(state.velocity, hit->inward_normal, dimension, rng);
    transport.set_particle_velocity_direction_preserving_energy(particle, outgoing_velocity_direction);
    const mesh::vector3 outgoing_displacement =
        mesh::align_displacement_with_direction(remaining_displacement, state.velocity);
    state.position = mesh::place_reflected_position_inside(old_element,
                                                           state.previous_position,
                                                           trial_position,
                                                           *hit,
                                                           outgoing_displacement,
                                                           dimension);
}

std::optional<std::size_t> device_pbmc_simulation::check_particle_boundary(
    pbmc_particle &particle, const pbmc_transport_kernel &transport, std::minstd_rand &reflection_rng) {
    const bool is_2d = m_dimension == 2;
    const auto* old_element = particle.get_containing_element();
    if (old_element == nullptr) {
        particle.set_crossed_contact(true);
        return std::nullopt;
    }
    auto current_position = particle.state().position;
    auto previous_position = particle.state().previous_position;
    if (is_2d) {
        current_position.to_2d_inplace();
        previous_position.to_2d_inplace();
    }
    if (old_element->is_location_inside_element(current_position)) return std::nullopt;
    if (const auto crossing = m_device.find_first_contact_crossing(previous_position, current_position)) {
        particle.set_crossed_contact(true);
        return crossing->contact_index;
    }
    auto* new_element = m_device.find_element_at_location(current_position);
    if (new_element != nullptr && m_device.get_material_name_at_element(new_element) == "Silicon") {
        particle.set_containing_element(new_element);
    } else {
        reflect_particle_to_previous_position(particle, m_simulation_options.m_boundary_reflection_model,
                                              *old_element, m_dimension, transport, reflection_rng);
    }
    return std::nullopt;
}

void device_pbmc_simulation::transport_event_driven(double dt) {
    struct particle_events {
        std::optional<std::size_t> contact;
        std::vector<mesh::vector3> impact_positions;
    };
    const auto count = m_list_particles.size();
    std::vector<particle_events> events(count);
    // Each worker writes only its own particle's events. Flush in particle order.
    std::vector<std::vector<scattering_event>> collisions(m_trajectories ? count : 0);
    std::atomic<bool> abort_requested{false};
    std::exception_ptr failure;

#pragma omp parallel for if (m_simulation_options.m_nb_threads > 1) num_threads(m_simulation_options.m_nb_threads)
    for (std::size_t i = 0; i < count; ++i) {
        if (abort_requested.load(std::memory_order_relaxed)) continue;
        try {
            auto& particle = *m_list_particles[i];
            auto& state = particle.state();
            auto& transport = transport_for(particle.type(), static_cast<std::size_t>(omp_get_thread_num()));
            std::minstd_rand reflection_rng;
            if (m_simulation_options.m_boundary_reflection_model == mesh::boundary_reflection_model::diffuse) {
                reflection_rng.seed(static_cast<std::minstd_rand::result_type>(transport.uniform01() * reflection_rng.max()));
            }
            if (particle.get_containing_element() == nullptr) {
                particle.set_crossed_contact(true);
                continue;
            }
            const auto check_energy = [&] {
                if (!std::isfinite(state.kinetic_energy) || state.kinetic_energy < 0.0 ||
                    state.kinetic_energy > m_simulation_options.m_max_energy_eV) {
                    throw std::runtime_error(fmt::format(
                        "Event-driven PBMC carrier {} has energy {:.6g} eV outside transport.max_energy_eV = {:.6g} eV",
                        particle.index(), state.kinetic_energy, m_simulation_options.m_max_energy_eV));
                }
            };
            const auto collide = [&] {
                const double bound = transport.gamma_max();
                const double rate = transport.total_scattering_rate(particle);
                if (!std::isfinite(rate) || rate < 0.0 || rate > bound * (1.0 + 1.0e-12)) {
                    throw std::runtime_error("Event-driven PBMC scattering rate exceeds its bound or is invalid");
                }
                if (transport.uniform01() * bound < rate) {
                    const auto channel = transport.select_scattering_channel(particle);
                    const auto event = transport.apply_scattering_channel(particle, channel);
                    if (m_trajectories && event!=scattering_event::self_scattering) collisions[i].push_back(event);
                    if (event == scattering_event::impact_ionization) {
                        events[i].impact_positions.push_back(state.position);
                    }
                    check_energy();
                }
            };
            const auto drift = [&](double segment_s) {
                state.previous_position = state.position;
                transport.drift_particle(particle, state.electric_field * 100.0, segment_s);
                check_energy();
                if (m_dimension == 2) state.position.to_2d_inplace();
                events[i].contact = check_particle_boundary(particle, transport, reflection_rng);
                if (state.m_crossed_contact) return false;
                particle.set_data_from_device(m_dimension, false);
                return true;
            };
            state.time = m_state.m_time_s;
            particle.set_data_from_device(m_dimension, false);
            check_energy();
            if (common::advance_device_free_flights(dt, m_simulation_options.m_geometry_subsegment_time_s,
                                                    [&] { return transport.gamma_max() > 0.0
                                                                     ? transport.sample_free_flight_time()
                                                                     : std::numeric_limits<double>::infinity(); },
                                                    drift, collide)) {
                state.time = m_state.m_time_s + dt;
            }
            if (m_simulation_options.m_keep_particles_history) particle.record_state();
        } catch (...) {
            abort_requested.store(true, std::memory_order_relaxed);
#pragma omp critical(pbmc_device_flight_exception)
            {
                if (!failure) failure = std::current_exception();
            }
        }
    }
    if (failure) std::rethrow_exception(failure);

    std::vector<impact_ionization_pair_seed> impact_seeds;
    for (std::size_t i = 0; i < count; ++i) {
        const auto& particle = *m_list_particles[i];
        if (m_trajectories) {
            for (auto event : collisions[i])
                m_trajectories->scatter(particle.index(),device_io::Transport::PBMC,event==scattering_event::impact_ionization);
        }
        if (events[i].contact) record_contact_collection(particle, *events[i].contact);
        for (const auto& position : events[i].impact_positions) {
            impact_seeds.push_back({position, particle.weight()});
        }
    }
    remove_collected_particles();
    for (const auto& seed : impact_seeds) {
        record_impact_pair(seed.position, seed.weight, m_state.m_time_s + dt);
    }
}

void device_pbmc_simulation::update_element_and_check_boundary() {
    for (auto &particle : m_list_particles) {
        const auto contact = check_particle_boundary(*particle, transport_for(particle->type()), m_boundary_reflection_rng);
        if (contact) record_contact_collection(*particle, *contact);
    }
}

void device_pbmc_simulation::remove_collected_particles() {
    std::erase_if(m_list_particles, [](auto &&p_part) { return p_part->state().m_crossed_contact; });
}

void device_pbmc_simulation::run() {
    while (m_state.m_time_s < m_simulation_options.m_t_max) {
        if (m_list_particles.empty()) {
            break;
        }
        if (m_simulation_options.m_stop_simu_when_no_electron_remaining && get_number_electrons() == 0) {
            break;
        }
        if (has_reached_particle_limit()) {
            break;
        }
        advance_particles_one_time_step();
        const auto nb_electrons         = get_number_electrons();
        const auto nb_holes             = get_number_holes();
        const auto nb_impact_ionization = m_simulation_history.m_impact_ionization_positions.size();
        const auto mean_energies_eV     = get_mean_kinetic_energies_eV();

        double dumb_ramo_current_e_h_total = 0.0;
        double dumb_0                      = 0.0;
        m_simulation_history.add_data_to_history(m_state.m_time_s,
                                                 nb_electrons,
                                                 nb_holes,
                                                 mean_energies_eV[0],
                                                 mean_energies_eV[1],
                                                 mean_energies_eV[2],
                                                 nb_impact_ionization,
                                                 dumb_ramo_current_e_h_total,
                                                 dumb_ramo_current_e_h_total,
                                                 dumb_ramo_current_e_h_total,
                                                 dumb_ramo_current_e_h_total,
                                                 dumb_ramo_current_e_h_total,
                                                 dumb_ramo_current_e_h_total,
                                                 0.0,
                                                 dumb_0,
                                                 dumb_0,
                                                 dumb_0,
                                                 dumb_0,
                                                 dumb_0,
                                                 dumb_0,
                                                 {},
                                                 collected_contact_electron_currents_A(),
                                                 collected_contact_hole_currents_A(),
                                                 collected_contact_total_currents_A(),
                                                 cumulative_collected_contact_charges_C(),
                                                 injected_contact_currents_A(),
                                                 net_contact_currents_A(),
                                                 cumulative_injected_contact_charges_C(),
                                                 cumulative_net_contact_charges_C());

    }
}

std::vector<mesh::vector3> device_pbmc_simulation::get_all_particles_position() const {
    std::vector<mesh::vector3> all_positions(m_list_particles.size());
    std::transform(m_list_particles.begin(), m_list_particles.end(), all_positions.begin(), [](auto &&p_particle) {
        return p_particle->state().position;
    });
    return all_positions;
}

std::pair<double, double> device_pbmc_simulation::compute_depletion_region() const {
    double x_min = std::numeric_limits<double>::max();
    double x_max = std::numeric_limits<double>::max();
    // Compute the distance of the particles to the center of the device. xmin is the maximal distance to the center
    // towards the anode and xmax is the maximal distance to the center towards the cathode.
    double center_x = m_device.get_p_mesh()->get_bounding_box().get_x_min() +
                      0.5 * (m_device.get_p_mesh()->get_bounding_box().get_x_max() -
                             m_device.get_p_mesh()->get_bounding_box().get_x_min());
    for (const auto &p_particle : m_list_particles) {
        double distance_to_center = p_particle->state().position.x() - center_x;
        if (distance_to_center < 0) {
            x_min = std::min(std::abs(x_min), std::abs(distance_to_center));
        } else {
            x_max = std::min(x_max, distance_to_center);
        }
    }
    x_min = center_x - std::abs(x_min);
    x_max = center_x + std::abs(x_max);
    return {x_min, x_max};
}

void device_pbmc_simulation::write_pbmc_particles(device_io::ParticleSink& out) const {
    for (const auto& p : m_list_particles) {
        const auto& state = p->state();
        device_io::ParticleState row{p->index(), p->type() == particle_type::hole, p->weight(), m_state.m_time_s,
            device_io::Components::from(state.position), device_io::Components::from(state.velocity)};
        row.from_pbmc(state);
        out.write(row,p->get_containing_element());
    }
}

void device_pbmc_simulation::export_particle_state_csv(const std::string &filename) const {
    device_io::ParticleWriter out(filename);
    write_pbmc_particles(out);
    out.finish();
}

}  // namespace uepm::PBMC
