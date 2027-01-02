/**
 * @file pbmc_self_consistent_device_simulation_base.cpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2026-06-09
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "pbmc_self_consistent_device_simulation_base.hpp"

#include <fmt/core.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "physical_constants.hpp"

namespace uepm::PBMC {

void options_self_consistent_device_pbmc_common::validate() const {
    if (m_poisson_frequency == 0) {
        throw std::invalid_argument("Poisson frequency must be positive.");
    }
    const auto& nonlinear = m_nonlinear_poisson_options;
    if (nonlinear.max_iterations == 0 || !(nonlinear.relative_residual_tolerance > 0.0) ||
        !(nonlinear.potential_tolerance_V > 0.0) || !(nonlinear.maximum_update_V > 0.0) ||
        !(nonlinear.minimum_damping > 0.0 && nonlinear.minimum_damping <= 1.0) ||
        !(nonlinear.armijo_coefficient > 0.0 && nonlinear.armijo_coefficient < 1.0)) {
        throw std::invalid_argument("Invalid nonlinear Poisson options.");
    }
    if (m_nonlinear_steady_state_poisson && !m_contact_voltage_schedule.empty()) {
        throw std::invalid_argument(
            "Scheduled contact-voltage events are incompatible with nonlinear_steady_state Poisson; "
            "use separate stationary bias points instead.");
    }
    if (m_frozen_field_mode && !m_contact_voltage_schedule.empty()) {
        throw std::invalid_argument("Frozen field mode is incompatible with scheduled contact voltages.");
    }
    if (m_frozen_field_mode && m_passive_quench_circuit.m_enabled) {
        throw std::invalid_argument("Frozen field mode is incompatible with the passive quench circuit.");
    }
    if (m_contact_voltages_V.empty()) {
        throw std::invalid_argument("At least one contact voltage must be configured.");
    }
    for (const auto& [contact_name, voltage_V] : m_contact_voltages_V) {
        if (contact_name.empty()) {
            throw std::invalid_argument("Contact names must not be empty.");
        }
        if (!std::isfinite(voltage_V)) {
            throw std::invalid_argument("Contact voltage must be finite.");
        }
    }
    if (m_ramo_electrode.empty()) {
        throw std::invalid_argument("Ramo electrode must be specified.");
    }
    if (!m_contact_voltages_V.contains(m_ramo_electrode)) {
        throw std::invalid_argument("Ramo electrode '" + m_ramo_electrode +
                                    "' is not present in the contact voltage map.");
    }
    device::validate_schedule(m_contact_voltage_schedule, m_contact_voltages_V);
    if (m_passive_quench_circuit.m_enabled && !m_contact_voltages_V.contains(m_quench_biased_contact)) {
        throw std::invalid_argument("Quench biased contact '" + m_quench_biased_contact +
                                    "' is not present in the contact voltage map.");
    }
    if (!std::isfinite(m_built_in_contact_voltage_scale)) {
        throw std::invalid_argument("Built-in contact voltage scale must be finite.");
    }
    if (!std::isfinite(m_poisson_mixing_old_solution_fraction) || m_poisson_mixing_old_solution_fraction < 0.0 ||
        m_poisson_mixing_old_solution_fraction > 1.0) {
        throw std::invalid_argument("Poisson mixing old solution fraction must be in [0, 1].");
    }
    if (!std::isfinite(m_contact_injection_particle_weight) || m_contact_injection_particle_weight <= 0.0) {
        throw std::invalid_argument("Contact injection particle weight must be positive.");
    }
    if (!std::isfinite(m_initial_particle_weight) || m_initial_particle_weight <= 0.0) {
        throw std::invalid_argument("Initial particle weight must be positive.");
    }
    if (!std::isfinite(m_ramo_current_to_quench_current_sign) || m_ramo_current_to_quench_current_sign == 0.0) {
        throw std::invalid_argument("Ramo current to quench current sign must be finite and non-zero.");
    }
    if (!std::isfinite(m_avalanche_voltage_drop_threshold_V) || m_avalanche_voltage_drop_threshold_V <= 0.0) {
        throw std::invalid_argument("Avalanche voltage-drop threshold must be positive and finite.");
    }
    if (!std::isfinite(m_quench_high_field_threshold_V_per_cm) || m_quench_high_field_threshold_V_per_cm <= 0.0) {
        throw std::invalid_argument("Quench high-field threshold must be positive and finite.");
    }
    if (!std::isfinite(m_quench_quiet_time_s) || m_quench_quiet_time_s <= 0.0) {
        throw std::invalid_argument("Quench quiet time must be positive and finite.");
    }
}

self_consistent_device_pbmc_simulation_base::self_consistent_device_pbmc_simulation_base(
    const device::device&                             simulation_device,
    const options_device_PBMC&                        simulation_options,
    const options_self_consistent_device_pbmc_common& common_options,
    int                                               seed_random_generator)
    : device_pbmc_simulation(simulation_device, simulation_options, seed_random_generator),
      m_common_options(common_options),
      m_quench_circuit(common_options.m_passive_quench_circuit),
      m_avalanche_detector(common_options.m_avalanche_voltage_drop_threshold_V),
      m_successful_quench_detector(common_options.m_quench_quiet_time_s) {
    validate_common_self_consistent_options();
    std::vector<std::string> contact_names;
    contact_names.reserve(m_common_options.m_contact_voltages_V.size());
    for (const auto& [contact_name, unused_voltage] : m_common_options.m_contact_voltages_V) {
        static_cast<void>(unused_voltage);
        contact_names.push_back(contact_name);
    }
    m_simulation_history.set_contact_voltage_names(contact_names);
}

self_consistent_device_pbmc_simulation_base::self_consistent_device_pbmc_simulation_base(
    const device::device&                             simulation_device,
    const options_device_PBMC&                        simulation_options,
    const options_self_consistent_device_pbmc_common& common_options,
    const mesh::vector3&                              starting_position,
    std::size_t                                       number_electrons_start,
    std::size_t                                       number_holes_start,
    int                                               seed_random_generator)
    : device_pbmc_simulation(simulation_device,
                             simulation_options,
                             starting_position,
                             number_electrons_start,
                             number_holes_start,
                             seed_random_generator),
      m_common_options(common_options),
      m_quench_circuit(common_options.m_passive_quench_circuit),
      m_avalanche_detector(common_options.m_avalanche_voltage_drop_threshold_V),
      m_successful_quench_detector(common_options.m_quench_quiet_time_s) {
    validate_common_self_consistent_options();
    std::vector<std::string> contact_names;
    contact_names.reserve(m_common_options.m_contact_voltages_V.size());
    for (const auto& [contact_name, unused_voltage] : m_common_options.m_contact_voltages_V) {
        static_cast<void>(unused_voltage);
        contact_names.push_back(contact_name);
    }
    m_simulation_history.set_contact_voltage_names(contact_names);
}

void self_consistent_device_pbmc_simulation_base::validate_common_self_consistent_options() const {
    m_common_options.validate();
}

double silicon_intrinsic_concentration_cm_3(double temperature_K) {
    return device::silicon_intrinsic_concentration_cm_3(temperature_K);
}

void self_consistent_device_pbmc_simulation_base::update_built_in_contact_voltage_offset(
    const std::string& contact_name) {
    if (m_common_options.m_enable_built_in_potential) {
        m_built_in_contact_voltage_offsets_V[contact_name] = device::silicon_contact_offset(
            *m_device.get_p_mesh(), contact_name, m_simulation_options.m_lattice_temperature, m_common_options.m_built_in_contact_voltage_scale);
    }
}

bool self_consistent_device_pbmc_simulation_base::is_transport_material_element(mesh::element& element) {
    const std::string material_name = m_device.get_material_name_at_element(&element);

    switch (m_simulation_options.m_material_model.m_id) {
        case uepm::physics::material_id::silicon:
            return material_name == "Si" || material_name == "Silicon";
        default:
            return false;
    }
}

const options_self_consistent_device_pbmc_common& self_consistent_device_pbmc_simulation_base::common_options() const {
    return m_common_options;
}

const std::map<std::string, double>& self_consistent_device_pbmc_simulation_base::contact_voltages_V() const {
    return m_common_options.m_contact_voltages_V;
}

const std::string& self_consistent_device_pbmc_simulation_base::ramo_electrode() const {
    return m_common_options.m_ramo_electrode;
}

std::size_t self_consistent_device_pbmc_simulation_base::poisson_frequency() const {
    return m_common_options.m_poisson_frequency;
}

double self_consistent_device_pbmc_simulation_base::contact_voltage_for_poisson(const std::string& contact_name) const {
    const auto contact_it = m_common_options.m_contact_voltages_V.find(contact_name);
    if (contact_it == m_common_options.m_contact_voltages_V.end()) {
        throw std::invalid_argument("Unknown configured contact '" + contact_name + "'.");
    }

    double voltage_V = contact_it->second;
    if (m_quench_circuit.is_enabled() && m_common_options.m_quench_biased_contact == contact_name) {
        voltage_V = m_quench_circuit.device_voltage_V();
    }
    const auto offset_it = m_built_in_contact_voltage_offsets_V.find(contact_name);

    return voltage_V + (offset_it == m_built_in_contact_voltage_offsets_V.end() ? 0.0 : offset_it->second);
}

bool self_consistent_device_pbmc_simulation_base::apply_scheduled_contact_voltage_events(double time_s) {
    return device::apply_schedule(m_common_options.m_contact_voltage_schedule,
                                  m_next_contact_voltage_event_index, time_s,
                                  m_common_options.m_contact_voltages_V);
}

double self_consistent_device_pbmc_simulation_base::ramo_electrode_voltage_for_history() const {
    return contact_voltage_for_poisson(m_common_options.m_ramo_electrode);
}

double self_consistent_device_pbmc_simulation_base::reference_electrode_voltage_for_history() const {
    for (const auto& [contact_name, unused_voltage] : m_common_options.m_contact_voltages_V) {
        static_cast<void>(unused_voltage);
        if (contact_name != m_common_options.m_ramo_electrode) {
            return contact_voltage_for_poisson(contact_name);
        }
    }
    return 0.0;
}

double self_consistent_device_pbmc_simulation_base::device_bias_voltage_for_history() const {
    return ramo_electrode_voltage_for_history() - reference_electrode_voltage_for_history();
}

void self_consistent_device_pbmc_simulation_base::advance_quench_circuit(double averaged_ramo_current_A,
                                                                         double dt_s,
                                                                         double sample_time_s) {
    if (!m_quench_circuit.is_enabled()) {
        return;
    }
    const double circuit_current_A = m_common_options.m_ramo_current_to_quench_current_sign * averaged_ramo_current_A;
    m_quench_circuit.advance(circuit_current_A, dt_s);
    m_avalanche_detector.update(true, sample_time_s, m_quench_circuit.voltage_drop_V());
}

void self_consistent_device_pbmc_simulation_base::update_successful_quench_detection(
    double      sample_time_s,
    std::size_t impact_events_before_step) {
    const bool had_impact_ionization_event =
        m_simulation_history.m_impact_ionization_positions.size() > impact_events_before_step;
    const bool has_high_field_particle =
        max_particle_electric_field_V_per_cm() >= m_common_options.m_quench_high_field_threshold_V_per_cm;
    m_successful_quench_detector.update(m_avalanche_detector.state().m_detected,
                                        sample_time_s,
                                        has_high_field_particle,
                                        had_impact_ionization_event);
}

double self_consistent_device_pbmc_simulation_base::max_particle_electric_field_V_per_cm() const {
    double max_field_V_per_cm = 0.0;
    for (const auto& particle : m_list_particles) {
        max_field_V_per_cm = std::max(max_field_V_per_cm, particle->state().electric_field.norm());
    }
    return max_field_V_per_cm;
}

bool self_consistent_device_pbmc_simulation_base::quench_enabled() const { return m_quench_circuit.is_enabled(); }

double self_consistent_device_pbmc_simulation_base::quench_supply_voltage_for_history() const {
    if (!m_quench_circuit.is_enabled()) {
        return 0.0;
    }
    return m_quench_circuit.options().m_bias_voltage_V;
}

double self_consistent_device_pbmc_simulation_base::quench_node_voltage_for_history() const {
    if (!m_quench_circuit.is_enabled()) {
        return 0.0;
    }
    return m_quench_circuit.device_voltage_V();
}

double self_consistent_device_pbmc_simulation_base::quench_device_current_for_history() const {
    if (!m_quench_circuit.is_enabled()) {
        return 0.0;
    }
    return m_quench_circuit.device_current_A();
}

double self_consistent_device_pbmc_simulation_base::quench_resistor_current_for_history() const {
    if (!m_quench_circuit.is_enabled()) {
        return 0.0;
    }
    return m_quench_circuit.resistor_current_A();
}

double self_consistent_device_pbmc_simulation_base::quench_voltage_drop_for_history() const {
    if (!m_quench_circuit.is_enabled()) {
        return 0.0;
    }
    return m_quench_circuit.voltage_drop_V();
}

const avalanche_detection_state& self_consistent_device_pbmc_simulation_base::avalanche_detection() const {
    return m_avalanche_detector.state();
}

const successful_quench_detection_state& self_consistent_device_pbmc_simulation_base::successful_quench_detection()
    const {
    return m_successful_quench_detector.state();
}

}  // namespace uepm::PBMC
