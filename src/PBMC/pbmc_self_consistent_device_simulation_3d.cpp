/**
 * @file pbmc_self_consistent_device_simulation_3d.cpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2026-05-26
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "device_visualization.hpp"
#include "device_trajectories.hpp"
#include "pbmc_self_consistent_device_simulation_3d.hpp"

#include <fmt/core.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "unit_conversion.hpp"

namespace uepm::PBMC {

void self_consistent_device_pbmc_simulation_3d::validate_self_consistent_options() const {
    if (m_dimension != 3) {
        throw std::invalid_argument("self_consistent_device_pbmc_simulation_3d requires a 3D device.");
    }

    if (poisson_frequency() == 0) {
        throw std::invalid_argument("Poisson frequency must be positive.");
    }
    if (common_options().m_nonlinear_steady_state_poisson) {
        throw std::invalid_argument("nonlinear_steady_state Poisson is currently implemented for 2D PBMC only.");
    }
}

/**
 * @brief We need to identify the elements adjacent to the contacts, and compute their equilibrium charge (integral of
 * doping concentration) to be able to properly update their charge during the simulation (so that they are not fixed at
 * the equilibrium charge, but can exchange charge with the device while still having a reference equilibrium charge for
 * the poisson solver).
 *
 */
void self_consistent_device_pbmc_simulation_3d::initialize_contact_elements() {
    const auto list_bulk_elements = m_device.get_p_mesh()->get_list_bulk_element();

    m_list_element_contact.clear();
    m_list_element_contact_ptr.clear();
    m_list_element_contact_owner_index.clear();
    m_list_element_contact_equilibrium_charge.clear();
    m_list_element_contact_inward_direction.clear();
    m_list_element_contact_face_vertices.clear();

    const auto contacts = m_device.get_list_contacts();
    for (std::size_t contact_index = 0; contact_index < contacts.size(); ++contact_index) {
        const auto&       device_contact = contacts[contact_index];
        const std::string contact_name   = device_contact.get_contact_name();
        if (!contact_voltages_V().contains(contact_name)) {
            throw std::runtime_error("Particle-collection contact '" + contact_name +
                                     "' has no configured Poisson voltage.");
        }
        const auto element_indices =
            m_device.get_p_mesh()->get_idx_bulk_elements_adjacent_to_contact_region(contact_name);
        const auto* contact_region = m_device.get_p_mesh()->get_p_region(contact_name);
        if (contact_region == nullptr) {
            throw std::runtime_error("Cannot find contact region '" + contact_name + "'.");
        }
        const auto&                                 contact_vertex_indices = contact_region->get_unique_vertices();
        std::vector<std::shared_ptr<mesh::element>> contact_elements;
        contact_elements.reserve(element_indices.size());

        for (const auto element_index : element_indices) {
            if (element_index >= list_bulk_elements.size()) {
                throw std::runtime_error("Contact-adjacent bulk element index is out of range.");
            }
            auto element = list_bulk_elements[element_index];
            if (!is_transport_material_element(*element)) {
                continue;
            }

            std::vector<mesh::vector3> contact_face_vertices;
            mesh::vector3              contact_face_center{};
            for (const auto* vertex : element->get_vertices()) {
                if (contact_vertex_indices.contains(static_cast<unsigned int>(vertex->get_index()))) {
                    contact_face_vertices.push_back(*vertex);
                    contact_face_center += *vertex;
                }
            }
            if (contact_face_vertices.size() != 3) {
                continue;
            }
            contact_face_center *= 1.0 / 3.0;
            auto inward_direction = cross_product(contact_face_vertices[1] - contact_face_vertices[0],
                                                  contact_face_vertices[2] - contact_face_vertices[0]);
            if (inward_direction.dot(element->get_barycenter() - contact_face_center) < 0.0) {
                inward_direction *= -1.0;
            }
            if (inward_direction.norm_squared() == 0.0) {
                throw std::runtime_error("Cannot determine inward injection direction for contact '" + contact_name +
                                         "'.");
            }

            contact_elements.push_back(element);
            m_list_element_contact.push_back(element_index);
            m_list_element_contact_ptr.push_back(element);
            m_list_element_contact_owner_index.push_back(contact_index);
            m_list_element_contact_equilibrium_charge.push_back(element->integrate_scalar("DopingConcentration"));
            m_list_element_contact_inward_direction.push_back(inward_direction);
            m_list_element_contact_face_vertices.push_back(std::move(contact_face_vertices));
        }

        if (!contact_elements.empty()) {
            update_built_in_contact_voltage_offset(contact_name, contact_elements);
        }
    }
}

void self_consistent_device_pbmc_simulation_3d::place_initial_charges_according_to_doping(double particle_weight) {
    if (particle_weight <= 0.0) {
        throw std::invalid_argument("particle_weight must be positive.");
    }

    const std::string donor_field_name    = "DonorConcentration";
    const std::string acceptor_field_name = "AcceptorConcentration";

    auto* mesh = m_device.get_p_mesh();

    const double      total_donor_charge    = units::micron3_to_cm3 * mesh->integrate_over_mesh(donor_field_name);
    const double      total_acceptor_charge = units::micron3_to_cm3 * mesh->integrate_over_mesh(acceptor_field_name);
    const std::size_t number_electrons = static_cast<std::size_t>(std::floor(total_donor_charge / particle_weight));
    const std::size_t number_holes     = static_cast<std::size_t>(std::floor(total_acceptor_charge / particle_weight));

    constexpr double min_probability = 25e-2;

    fmt::print("Initial doping charge:\n");
    fmt::print("  donor carriers:    {:.6e}\n", total_donor_charge);
    fmt::print("  acceptor carriers: {:.6e}\n", total_acceptor_charge);
    fmt::print("Initial numerical particles:\n");
    fmt::print("  particle weight: {:.6e}\n", particle_weight);
    fmt::print("  electrons: {}\n", number_electrons);
    fmt::print("  holes:     {}\n", number_holes);

    if (number_electrons == 0 && number_holes == 0) {
        fmt::print("No initial doping particles created. Decrease particle weight.\n");
        return;
    }

    std::vector<mesh::vector3> electron_positions;
    std::vector<mesh::vector3> hole_positions;

    electron_positions.reserve(number_electrons);
    hole_positions.reserve(number_holes);

    std::uniform_real_distribution<double> uniform01(0.0, 1.0);

    const double max_donor_concentration    = mesh->get_argmax_max_of_function(donor_field_name).second;
    const double max_acceptor_concentration = mesh->get_argmax_max_of_function(acceptor_field_name).second;

    if (number_electrons > 0 && max_donor_concentration <= 0.0) {
        throw std::runtime_error("Donor concentration maximum is non-positive.");
    }

    if (number_holes > 0 && max_acceptor_concentration <= 0.0) {
        throw std::runtime_error("Acceptor concentration maximum is non-positive.");
    }

    const mesh::bbox device_bbox = mesh->get_bounding_box();

    while (electron_positions.size() < number_electrons) {
        const mesh::vector3 position         = device_bbox.draw_uniform_random_point_inside_box(m_contact_rng);
        const double        donor_density    = mesh->interpolate_scalar_at_location(donor_field_name, position);
        const double        acceptor_density = mesh->interpolate_scalar_at_location(acceptor_field_name, position);
        if (acceptor_density > donor_density) {
            continue;
        }

        const double probability = donor_density / max_donor_concentration;

        if (probability > min_probability && uniform01(m_contact_rng) < probability) {
            electron_positions.push_back(position);
        }
    }

    while (hole_positions.size() < number_holes) {
        const mesh::vector3 position         = device_bbox.draw_uniform_random_point_inside_box(m_contact_rng);
        const double        acceptor_density = mesh->interpolate_scalar_at_location(acceptor_field_name, position);
        const double        donor_density    = mesh->interpolate_scalar_at_location(donor_field_name, position);

        if (donor_density > acceptor_density) {
            continue;
        }

        const double probability = acceptor_density / max_acceptor_concentration;
        if (probability > min_probability && uniform01(m_contact_rng) < probability) {
            hole_positions.push_back(position);
        }
    }

    m_list_particles.clear();
    m_list_particles.reserve(electron_positions.size() + hole_positions.size());

    add_particles_at_positions(electron_positions, particle_type::electron, particle_weight);

    add_particles_at_positions(hole_positions, particle_type::hole, particle_weight);

    if (common_options().m_frozen_field_mode) {
        reset_element_charges();
        fmt::print("Initial particles placed according to doping.\n");
        return;
    }

    reset_element_charges();
    add_particle_charges_to_elements();
    recompute_vertex_space_charge_from_element_charges(1);
    update_self_consistent_potential();
    reset_element_charges();

    fmt::print("Initial particles placed according to doping.\n");
}

void self_consistent_device_pbmc_simulation_3d::add_charges_at_contacts(std::size_t poisson_frequency) {
    if (poisson_frequency == 0) {
        throw std::invalid_argument("Poisson frequency must be positive.");
    }

    const double particle_weight = common_options().m_contact_injection_particle_weight;

    if (particle_weight <= 0.0) {
        throw std::invalid_argument("Contact injection particle weight must be positive.");
    }

    const std::size_t number_contact_elements = m_list_element_contact_ptr.size();
    if (number_contact_elements == 0) {
        return;
    }

    std::vector<double> electron_charge_to_add(number_contact_elements, 0.0);
    std::vector<double> hole_charge_to_add(number_contact_elements, 0.0);
    double              total_electron_charge_to_add = 0.0;
    double              total_hole_charge_to_add     = 0.0;

    for (std::size_t i = 0; i < number_contact_elements; ++i) {
        auto& element = m_list_element_contact_ptr[i];

        const double element_charge          = element->get_n_charge() - element->get_p_charge();
        const double averaged_element_charge = element_charge / static_cast<double>(poisson_frequency);
        const double equilibrium_charge      = m_list_element_contact_equilibrium_charge[i];
        const double charge_to_add           = equilibrium_charge - averaged_element_charge;

        if (equilibrium_charge > 0.0 && charge_to_add > 0.0) {
            electron_charge_to_add[i] = charge_to_add;
            total_electron_charge_to_add += charge_to_add;
        } else if (equilibrium_charge < 0.0 && charge_to_add < 0.0) {
            hole_charge_to_add[i] = -charge_to_add;
            total_hole_charge_to_add += -charge_to_add;
        }
    }

    const std::size_t number_electrons_to_place =
        static_cast<std::size_t>(std::floor(total_electron_charge_to_add / particle_weight));

    const std::size_t number_holes_to_place =
        static_cast<std::size_t>(std::floor(total_hole_charge_to_add / particle_weight));

    std::vector<mesh::vector3> electron_positions;
    std::vector<mesh::vector3> hole_positions;
    std::vector<mesh::vector3> electron_directions;
    std::vector<mesh::vector3> hole_directions;

    electron_positions.reserve(number_electrons_to_place);
    hole_positions.reserve(number_holes_to_place);

    std::uniform_real_distribution<double> uniform01(0.0, 1.0);
    const auto                             contacts                      = m_device.get_list_contacts();
    const auto                             draw_contact_surface_position = [&](std::size_t element_index) {
        const auto&  face_vertices = m_list_element_contact_face_vertices[element_index];
        const double sqrt_u        = std::sqrt(uniform01(m_contact_rng));
        const double v             = uniform01(m_contact_rng);
        const auto   surface_position =
            (1.0 - sqrt_u) * face_vertices[0] + sqrt_u * (1.0 - v) * face_vertices[1] + sqrt_u * v * face_vertices[2];
        const auto barycenter = m_list_element_contact_ptr[element_index]->get_barycenter();
        const auto owner_index = m_list_element_contact_owner_index[element_index];

        double inward_fraction = 1.0e-12;
        while (inward_fraction < 1.0) {
            const auto position = (1.0 - inward_fraction) * surface_position + inward_fraction * barycenter;
            if (m_list_element_contact_ptr[element_index]->is_location_inside_element(position) &&
                !contacts.at(owner_index).point_in_contact_box(position)) {
                return position;
            }
            inward_fraction *= 10.0;
        }
        throw std::runtime_error("Could not place a contact-injected particle inside the semiconductor element.");
    };

    const auto has_capacity = [&]() {
        return m_list_particles.size() + electron_positions.size() + hole_positions.size() <
               m_simulation_options.m_max_number_particle;
    };

    std::uniform_int_distribution<std::size_t> contact_index_distribution(0, number_contact_elements - 1);

    while (electron_positions.size() < number_electrons_to_place && has_capacity()) {
        const std::size_t i = contact_index_distribution(m_contact_rng);

        if (electron_charge_to_add[i] <= 0.0) {
            continue;
        }

        electron_positions.push_back(draw_contact_surface_position(i));
        electron_directions.push_back(m_list_element_contact_inward_direction[i]);
        record_contact_injection(particle_type::electron, particle_weight, m_list_element_contact_owner_index[i]);

        electron_charge_to_add[i] -= particle_weight;
    }

    while (hole_positions.size() < number_holes_to_place && has_capacity()) {
        const std::size_t i = contact_index_distribution(m_contact_rng);

        if (hole_charge_to_add[i] <= 0.0) {
            continue;
        }

        hole_positions.push_back(draw_contact_surface_position(i));
        hole_directions.push_back(m_list_element_contact_inward_direction[i]);
        record_contact_injection(particle_type::hole, particle_weight, m_list_element_contact_owner_index[i]);

        hole_charge_to_add[i] -= particle_weight;
    }

    add_particles_at_positions_with_directions(electron_positions,
                                               electron_directions,
                                               particle_type::electron,
                                               particle_weight,
                                               common_options().m_contact_injection_distribution);
    add_particles_at_positions_with_directions(hole_positions,
                                               hole_directions,
                                               particle_type::hole,
                                               particle_weight,
                                               common_options().m_contact_injection_distribution);
}

void self_consistent_device_pbmc_simulation_3d::add_missing_contact_charge_to_poisson_reservoir(
    std::size_t accumulation_steps) {
    if (accumulation_steps == 0) {
        throw std::invalid_argument("accumulation_steps must be positive.");
    }

    const double accumulation_factor = static_cast<double>(accumulation_steps);

    for (std::size_t i = 0; i < m_list_element_contact_ptr.size(); ++i) {
        auto& element = m_list_element_contact_ptr[i];

        const double equilibrium_charge        = m_list_element_contact_equilibrium_charge[i];
        const double accumulated_mobile_charge = element->get_n_charge() - element->get_p_charge();
        const double target_accumulated_charge = equilibrium_charge * accumulation_factor;
        const double correction                = target_accumulated_charge - accumulated_mobile_charge;
        if (correction > 0.0) {
            element->add_n_charge(correction);
        } else if (correction < 0.0) {
            element->add_p_charge(-correction);
        }
    }
}

void self_consistent_device_pbmc_simulation_3d::compute_unitary_potential() {
    m_poisson_solver.compute_second_member(0.0);
    for (const auto& [contact_name, unused_voltage] : contact_voltages_V()) {
        static_cast<void>(unused_voltage);
        m_poisson_solver.apply_dirichlet_condition(contact_name, contact_name == ramo_electrode() ? 1.0 : 0.0);
    }
    m_poisson_solver.decompose_matrix();
    m_poisson_solver.solve_system();

    constexpr bool add_gradient = true;
    m_poisson_solver.add_solution_to_mesh_functions("RamoUnitaryPotential", add_gradient);

    const double unitary_potential_max =
        m_device.get_p_mesh()->get_argmax_max_of_function("RamoUnitaryPotential_gradient_norm").second;
    const double unitary_potential_min =
        m_device.get_p_mesh()->get_argmin_min_of_function("RamoUnitaryPotential_gradient_norm").second;
    if (std::abs(unitary_potential_max - unitary_potential_min) < 1e-6) {
        fmt::print("INFO : Unitary potential is constant across the device (max = {:.6e}, min = {:.6e}). The Constant "
                   "Unitary Electric Field will be used.\n",
                   unitary_potential_max,
                   unitary_potential_min);
        m_state.m_use_constant_RamoUnitaryElectricField = true;
        const auto& bulk_elements                       = m_device.get_p_mesh()->get_list_bulk_element();
        if (bulk_elements.empty()) {
            throw std::runtime_error("Cannot sample the unitary electric field from an empty 3D mesh.");
        }
        m_state.m_RamoUnitaryElectricField_Vm_per_cm =
            bulk_elements.front()->interpolate_vector_at_location("RamoUnitaryPotential_gradient",
                                                                  bulk_elements.front()->get_barycenter());
    } else {
        fmt::print("Unitary potential computed. Max value: {:.6e}, Min value: {:.6e}\n",
                   unitary_potential_max,
                   unitary_potential_min);
    }
}

void self_consistent_device_pbmc_simulation_3d::initialize_poisson_solver() {
    m_poisson_solver.compute_stiffness_matrix();
    compute_unitary_potential();

    const double unitary_potential_max =
        m_device.get_p_mesh()->get_argmax_max_of_function("RamoUnitaryPotential").second;
    if (unitary_potential_max <= 0.0) {
        throw std::runtime_error("Unitary potential maximum is non-positive.");
    }
    fmt::print("Unitary potential computed. Max value: {:.6e}\n", unitary_potential_max);

    if (common_options().m_frozen_field_mode) {
        m_poisson_solver.set_solution(
            fem::EigenVector::Zero(static_cast<Eigen::Index>(m_device.get_p_mesh()->get_nb_vertices())));
        m_poisson_solver.add_solution_to_mesh_functions("PoissonSolution", true);
        return;
    }

    m_poisson_solver.compute_stiffness_matrix();
    m_poisson_solver.compute_second_member(0.0);
    for (const auto& [contact_name, unused_voltage] : contact_voltages_V()) {
        static_cast<void>(unused_voltage);
        m_poisson_solver.apply_dirichlet_condition(contact_name, contact_voltage_for_poisson(contact_name));
    }
    m_poisson_solver.decompose_matrix();
}

self_consistent_device_pbmc_simulation_3d::self_consistent_device_pbmc_simulation_3d(
    const device::device&                         simulation_device,
    const options_device_PBMC&                    simulation_options,
    const options_self_consistent_device_pbmc_3d& self_consistent_options,
    const physics::material_database&             material_database,
    int                                           seed_random_generator)
    : self_consistent_device_pbmc_simulation_base(simulation_device,
                                                  simulation_options,
                                                  self_consistent_options.m_common,
                                                  seed_random_generator),
      m_self_consistent_options(self_consistent_options),
      m_poisson_solver(m_device.get_p_mesh(), m_device.get_p_mesh()->get_nb_vertices(), material_database),
      m_contact_rng(seed_random_generator + 1) {
    validate_self_consistent_options();
    apply_scheduled_contact_voltage_events(0.0);
    initialize_contact_elements();
    initialize_poisson_solver();
    initialize_particles_for_self_consistent_run();
}

self_consistent_device_pbmc_simulation_3d::self_consistent_device_pbmc_simulation_3d(
    const device::device&                         simulation_device,
    const options_device_PBMC&                    simulation_options,
    const options_self_consistent_device_pbmc_3d& self_consistent_options,
    const physics::material_database&             material_database,
    const mesh::vector3&                          starting_position,
    std::size_t                                   number_electrons_start,
    std::size_t                                   number_holes_start,
    int                                           seed_random_generator)
    : self_consistent_device_pbmc_simulation_base(simulation_device,
                                                  simulation_options,
                                                  self_consistent_options.m_common,
                                                  starting_position,
                                                  number_electrons_start,
                                                  number_holes_start,
                                                  seed_random_generator),
      m_self_consistent_options(self_consistent_options),
      m_poisson_solver(m_device.get_p_mesh(), m_device.get_p_mesh()->get_nb_vertices(), material_database),
      m_contact_rng(seed_random_generator + 1) {
    validate_self_consistent_options();
    apply_scheduled_contact_voltage_events(0.0);
    initialize_contact_elements();
    initialize_poisson_solver();
    initialize_particles_for_self_consistent_run();
}

void self_consistent_device_pbmc_simulation_3d::initialize_particles_for_self_consistent_run() {
    if (!common_options().m_initial_particle_state_file.empty()) {
        load_particles_from_state_csv(common_options().m_initial_particle_state_file);
        if (common_options().m_frozen_field_mode) {
            for (auto& particle : m_list_particles) {
                particle->state().electric_field = {};
            }
            reset_element_charges();
            return;
        }
        reset_element_charges();
        add_particle_charges_to_elements();
        recompute_vertex_space_charge_from_element_charges(1);
        update_self_consistent_potential();
        reset_element_charges();
        return;
    }

    if (common_options().m_initialize_particles_from_doping) {
        place_initial_charges_according_to_doping(common_options().m_initial_particle_weight);
    }
    if (common_options().m_frozen_field_mode) {
        for (auto& particle : m_list_particles) {
            particle->state().electric_field = {};
        }
        reset_element_charges();
    }
}

void self_consistent_device_pbmc_simulation_3d::add_particle_charges_to_elements() {
    for (const auto& p_particle : m_list_particles) {
        auto* element = p_particle->get_containing_element();
        if (element == nullptr) {
            continue;
        }
        if (p_particle->type() == particle_type::electron) {
            element->add_n_charge(p_particle->weight());
        } else {
            element->add_p_charge(p_particle->weight());
        }
    }
}

void self_consistent_device_pbmc_simulation_3d::reset_element_charges() {
    m_device.get_p_mesh()->for_each_bulk_element([](mesh::element& element) { element.reset_charge(); });
}

void self_consistent_device_pbmc_simulation_3d::recompute_vertex_space_charge_from_element_charges(
    std::size_t accumulation_steps) {
    if (accumulation_steps == 0) {
        throw std::invalid_argument("accumulation_steps must be positive.");
    }
    const double factor = 1.0 / static_cast<double>(accumulation_steps);
    m_device.get_p_mesh()->convert_charge_on_element_into_charge_at_vtx(factor);
}

void self_consistent_device_pbmc_simulation_3d::update_self_consistent_potential() {
    if (common_options().m_frozen_field_mode) {
        return;
    }
    m_poisson_solver.update_second_member();
    for (const auto& [contact_name, unused_voltage] : contact_voltages_V()) {
        static_cast<void>(unused_voltage);
        m_poisson_solver.apply_dirichlet_condition_second_member(contact_name,
                                                                 contact_voltage_for_poisson(contact_name));
    }
    m_poisson_solver.solve_system();
    if (common_options().m_enable_poisson_mixing) {
        if (m_previous_poisson_solution.size() == m_poisson_solver.get_solution().size()) {
            if (m_previous_poisson_solution.allFinite()) {
                m_poisson_solver.mix_solution_with(m_previous_poisson_solution,
                                                   common_options().m_poisson_mixing_old_solution_fraction);
            } else {
                fmt::print("WARNING: previous PBMC Poisson solution is non-finite; skipping Poisson mixing for this "
                           "update.\n");
            }
        }
        m_previous_poisson_solution = m_poisson_solver.get_solution();
    }
    constexpr bool add_gradient = true;
    m_poisson_solver.add_solution_to_mesh_functions("PoissonSolution", add_gradient);
}

void self_consistent_device_pbmc_simulation_3d::run_self_consistent_transport_simulation() {
    const std::size_t total_iterations =
        static_cast<std::size_t>(std::ceil(m_simulation_options.m_t_max / m_simulation_options.m_time_step));

    fmt::print("START 3D SELF-CONSISTENT PBMC SIMULATION\n");
    fmt::print("Total iterations: {}\n", total_iterations);
    fmt::print("Electric field mode: {}\n",
               common_options().m_frozen_field_mode ? "frozen zero field" : "self-consistent");
    if (!common_options().m_frozen_field_mode) {
        fmt::print("Poisson frequency: {}\n", poisson_frequency());
    }

    double accumulator_ramo_current_electron       = 0.0;
    double accumulator_ramo_current_hole           = 0.0;
    double ramo_current_electron                   = 0.0;
    double ramo_current_hole                       = 0.0;
    double ramo_current                            = 0.0;
    double accumulator_probe_ramo_current_electron = 0.0;
    double accumulator_probe_ramo_current_hole     = 0.0;
    double probe_ramo_current_electron             = 0.0;
    double probe_ramo_current_hole                 = 0.0;
    double probe_ramo_current                      = 0.0;

    std::size_t poisson_sample_count = 0;

    const auto export_frame = [&](bool final = false) {
        if (m_trajectories) m_trajectories->sample(m_state.m_iteration, m_state.m_time_s, [&](auto& sink) { write_pbmc_particles(sink); });
        if (!m_visualization || !m_visualization->due(m_state.m_iteration, final)) return;
        m_visualization->frame(m_state.m_iteration, m_state.m_time_s, *m_device.get_p_mesh(),
                               [&](auto& sink) { write_pbmc_particles(sink); });
    };
    export_frame();
    while (m_state.m_time_s <= m_simulation_options.m_t_max && !m_list_particles.empty()) {
        if (m_simulation_options.m_stop_simu_when_no_electron_remaining && get_number_electrons() == 0) {
            fmt::print("Stop: no electrons remaining in device.\n");
            break;
        }

        if (has_reached_particle_limit()) {
            fmt::print("Stop: hard particle limit reached.\n");
            break;
        }

        const std::size_t impact_events_before_step = m_simulation_history.m_impact_ionization_positions.size();
        transport_particles_one_time_step();
        if (!common_options().m_frozen_field_mode) {
            add_particle_charges_to_elements();
            ++poisson_sample_count;
        }

        const auto currents = compute_ramo_currents(true, true);
        if (common_options().m_frozen_field_mode) {
            ramo_current_electron = currents.electron;
            ramo_current_hole     = currents.hole;
            ramo_current          = currents.electron + currents.hole - common_options().m_background_ramo_current_A;
            probe_ramo_current_electron = currents.probe_electron;
            probe_ramo_current_hole     = currents.probe_hole;
            probe_ramo_current          = currents.probe_electron + currents.probe_hole;
        } else {
            accumulator_ramo_current_electron += currents.electron;
            accumulator_ramo_current_hole += currents.hole;
            accumulator_probe_ramo_current_electron += currents.probe_electron;
            accumulator_probe_ramo_current_hole += currents.probe_hole;
        }

        const bool should_update_poisson =
            !common_options().m_frozen_field_mode && poisson_sample_count == poisson_frequency();

        if (should_update_poisson) {
            const double poisson_sample_time_s = m_state.m_time_s + m_simulation_options.m_time_step;
            apply_scheduled_contact_voltage_events(poisson_sample_time_s);

            const double sample_count = static_cast<double>(poisson_sample_count);
            ramo_current_electron     = accumulator_ramo_current_electron / sample_count;
            ramo_current_hole         = accumulator_ramo_current_hole / sample_count;
            ramo_current              = ramo_current_electron + ramo_current_hole;
            ramo_current -= common_options().m_background_ramo_current_A;
            probe_ramo_current_electron             = accumulator_probe_ramo_current_electron / sample_count;
            probe_ramo_current_hole                 = accumulator_probe_ramo_current_hole / sample_count;
            probe_ramo_current                      = probe_ramo_current_electron + probe_ramo_current_hole;
            accumulator_ramo_current_electron       = 0.0;
            accumulator_ramo_current_hole           = 0.0;
            accumulator_probe_ramo_current_electron = 0.0;
            accumulator_probe_ramo_current_hole     = 0.0;

            if (m_simulation_options.m_scheduled_particle_injection.m_done) {
                const double circuit_dt_s  = m_simulation_options.m_time_step * sample_count;
                const double sample_time_s = m_state.m_time_s + m_simulation_options.m_time_step;
                advance_quench_circuit(ramo_current, circuit_dt_s, sample_time_s);
            }

            add_charges_at_contacts(poisson_sample_count);
            add_missing_contact_charge_to_poisson_reservoir(poisson_sample_count);
            recompute_vertex_space_charge_from_element_charges(poisson_sample_count);
            update_self_consistent_potential();
            reset_element_charges();
            poisson_sample_count = 0;

            if (m_common_options.m_auto_background_ramo_current && m_state.m_scheduled_particle_injection_done &&
                m_common_options.m_background_ramo_current_A == 0.0) {
                const double time_window = 1e-12;
                const double bg_current  = m_simulation_history.extract_final_current(time_window);
                fmt::print("Extracted background Ramo current from history: {:.3e} A\n", bg_current);
                m_common_options.m_background_ramo_current_A = bg_current;
            }
        }

        m_state.m_time_s += m_simulation_options.m_time_step;
        ++m_state.m_iteration;
        update_successful_quench_detection(m_state.m_time_s, impact_events_before_step);

        const double max_electric_field_V_per_cm = max_particle_electric_field_V_per_cm();
        const auto   mean_energies_eV            = get_mean_kinetic_energies_eV();
        m_simulation_history.add_data_to_history(
            m_state.m_time_s,
            get_number_electrons(),
            get_number_holes(),
            mean_energies_eV[0],
            mean_energies_eV[1],
            mean_energies_eV[2],
            m_simulation_history.m_impact_ionization_positions.size(),
            ramo_current_electron,
            ramo_current_hole,
            ramo_current,
            probe_ramo_current_electron,
            probe_ramo_current_hole,
            probe_ramo_current,
            max_electric_field_V_per_cm,
            ramo_electrode_voltage_for_history(),
            reference_electrode_voltage_for_history(),
            quench_supply_voltage_for_history(),
            quench_device_current_for_history(),
            quench_resistor_current_for_history(),
            quench_voltage_drop_for_history(),
            m_simulation_history.contact_voltage_values_from_map(contact_voltages_V()),
            collected_contact_electron_currents_A(),
            collected_contact_hole_currents_A(),
            collected_contact_total_currents_A(),
            cumulative_collected_contact_charges_C(),
            injected_contact_currents_A(),
            net_contact_currents_A(),
            cumulative_injected_contact_charges_C(),
            cumulative_net_contact_charges_C());
        if (m_history_writer) {
            publish_history(get_total_electron_weight(), get_total_hole_weight(), common_options().m_frozen_field_mode);
        }

        if (m_state.m_iteration == 1 ||
            m_state.m_iteration % static_cast<std::size_t>(m_simulation_options.m_frequency_export_trajectory) == 0) {
            fmt::print("\rIteration at time {:<10.3e}ps - {:>9d} / {} ({:.1f}%) -- number of particles: {}",
                       m_state.m_time_s * 1e12,
                       m_state.m_iteration,
                       total_iterations,
                       static_cast<double>(m_state.m_iteration) / static_cast<double>(total_iterations) * 100.0,
                       m_list_particles.size());
            std::fflush(stdout);
        }
        export_frame();
    }
    export_frame(true);
    fmt::print("END 3D SELF-CONSISTENT PBMC SIMULATION\n");
}

}  // namespace uepm::PBMC
