#include "fbmc_transport_kernel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>
#include <limits>
#include <vector>

#include "physical_constants.hpp"
#include "device_free_flight.hpp"
#include "bz_domain.hpp"

namespace uepm::fbmc {
namespace {

uepm::mesh_bz::MeshParticleType mesh_particle_type(particle_type type) {
    return type == particle_type::electron ? uepm::mesh_bz::MeshParticleType::conduction
                                           : uepm::mesh_bz::MeshParticleType::valence;
}

std::pair<vector3, std::size_t> draw_state(uepm::mesh_bz::ElectronPhonon& mesh,
                                           particle_type                  type,
                                           double                         energy_eV,
                                           std::mt19937&                  rng) {
    std::vector<std::size_t> bands;
    std::vector<double>      weights;
    for (const auto band : mesh.get_band_indices(mesh_particle_type(type))) {
        const auto [minimum, maximum] = mesh.get_min_max_energy_at_band(static_cast<int>(band));
        if (energy_eV < minimum || energy_eV > maximum) {
            continue;
        }
        const double dos = mesh.compute_dos_at_energy_and_band(energy_eV, static_cast<int>(band));
        if (dos > 0.0 && std::isfinite(dos)) {
            bands.push_back(band);
            weights.push_back(dos);
        }
    }
    if (bands.empty()) {
        throw std::runtime_error("No FBMC band has non-zero DOS at the sampled energy");
    }
    std::discrete_distribution<std::size_t> distribution(weights.begin(), weights.end());
    const auto band = bands[distribution(rng)];
    return {mesh.draw_random_k_point_at_energy(energy_eV, band, rng), band};
}

}  // namespace

void fbmc_transport_config::validate() const {
    if (!(m_lattice_temperature_K > 0.0) || !std::isfinite(m_lattice_temperature_K)) {
        throw std::invalid_argument("FBMC lattice temperature must be finite and positive");
    }
    if (!(m_max_energy_eV > 0.0) || !std::isfinite(m_max_energy_eV)) {
        throw std::invalid_argument("FBMC maximum energy must be finite and positive");
    }
    if (!(m_self_scattering_safety_factor >= 1.0) || !std::isfinite(m_self_scattering_safety_factor)) {
        throw std::invalid_argument("FBMC self-scattering safety factor must be finite and at least one");
    }
    if (!(m_impurity_scattering_rate_s_1 >= 0.0) || !std::isfinite(m_impurity_scattering_rate_s_1)) {
        throw std::invalid_argument("FBMC impurity scattering rate must be finite and non-negative");
    }
}

fbmc_transport_kernel::fbmc_transport_kernel(uepm::mesh_bz::ElectronPhonon* mesh, fbmc_transport_config config)
    : m_mesh(mesh), m_config(std::move(config)) {
    m_config.validate();
    if (m_mesh == nullptr) {
        throw std::invalid_argument("FBMC transport requires a BZ mesh");
    }
    if (m_mesh->get_particle_type() != mesh_particle_type(m_config.m_particle_type)) {
        throw std::invalid_argument("FBMC transport carrier type does not match its BZ mesh");
    }
    const double phonon_bound = m_mesh->compute_P_Gamma();
    const double impact_bound = m_config.m_enable_impact_ionization
                                    ? m_config.m_impact_ionization_model.compute_rate(m_config.m_max_energy_eV)
                                    : 0.0;
    m_gamma_max_s_1 = (phonon_bound + impact_bound + m_config.m_impurity_scattering_rate_s_1) *
                      m_config.m_self_scattering_safety_factor;
    if (!(m_gamma_max_s_1 > 0.0) || !std::isfinite(m_gamma_max_s_1)) {
        throw std::runtime_error("FBMC transport computed an invalid self-scattering bound");
    }
}

void fbmc_transport_kernel::attach_to_bz_tetra(particle& carrier) const {
    auto* tetra = m_mesh->find_tetra_at_location(carrier.state().m_k_vector);
    if (tetra == nullptr) {
        carrier.state().m_k_vector = m_mesh->retrieve_k_inside_mesh_geometry(carrier.state().m_k_vector);
        tetra = m_mesh->find_tetra_at_location(carrier.state().m_k_vector);
    }
    if (tetra == nullptr) {
        throw std::runtime_error("FBMC carrier is outside the BZ after periodic folding");
    }
    carrier.set_containing_bz_mesh_tetra(tetra);
}

void fbmc_transport_kernel::initialize_particle(particle& carrier, double temperature_K) {
    if (carrier.get_type() != m_config.m_particle_type) {
        throw std::invalid_argument("FBMC particle and transport carrier types do not match");
    }
    if (!(temperature_K > 0.0) || !std::isfinite(temperature_K)) {
        throw std::invalid_argument("FBMC particle temperature must be finite and positive");
    }
    std::gamma_distribution<double> thermal_energy(1.5, uepm::constants::k_b_eV * temperature_K);
    bool initialized = false;
    for (std::size_t attempt = 0; attempt < 10000 && !initialized; ++attempt) {
        const double energy = thermal_energy(carrier.get_random_generator());
        if (energy > m_config.m_max_energy_eV) {
            continue;
        }
        try {
            auto [k, band] = draw_state(*m_mesh, carrier.get_type(), energy, carrier.get_random_generator());
            carrier.state().m_k_vector = k;
            carrier.state().m_band_index = static_cast<int>(band);
            initialized = true;
        } catch (const std::runtime_error&) {
        }
    }
    if (!initialized) {
        throw std::runtime_error("Could not initialize an FBMC carrier in the loaded bands");
    }
    attach_to_bz_tetra(carrier);
    carrier.update_energy();
    carrier.update_group_velocity();
}

void fbmc_transport_kernel::prepare_contact_proposals() {
    const double kT = constants::k_b_eV * m_config.m_lattice_temperature_K;
    const auto& tetras = m_mesh->get_list_tetrahedra();
    const auto bands = m_mesh->get_band_indices(mesh_particle_type(m_config.m_particle_type));
    double band_edge = std::numeric_limits<double>::infinity();
    for (const auto band : bands) {
        band_edge = std::min(band_edge, m_mesh->get_min_max_energy_at_band(static_cast<int>(band)).first);
    }

    std::vector<contact_proposal> proposals;
    std::vector<double> weights;
    double max_speed = 0.0;
    for (const auto band : bands) {
        for (std::size_t i = 0; i < tetras.size(); ++i) {
            const auto& tetra = tetras[i];
            const auto energies = tetra.get_band_energies_at_vertices(band);
            const double minimum = *std::min_element(energies.begin(), energies.end());
            if (minimum >= m_config.m_max_energy_eV) continue;
            const double weight = std::abs(tetra.get_signed_volume()) * std::exp(-(minimum - band_edge) / kT);
            if (!(weight > 0.0)) continue;
            for (const auto* vertex : tetra.get_list_vertices()) {
                const double speed = vertex->get_energy_gradient_at_band(band).norm() / constants::h_bar_eV;
                if (!std::isfinite(speed)) throw std::runtime_error("Non-finite FBMC contact band velocity");
                max_speed = std::max(max_speed, speed);
            }
            proposals.push_back({i, band, minimum});
            weights.push_back(weight);
        }
    }
    if (proposals.empty() || !(max_speed > 0.0)) {
        throw std::runtime_error("No FBMC band states are available for contact injection");
    }
    m_contact_proposal_distribution = std::discrete_distribution<std::size_t>(weights.begin(), weights.end());
    m_contact_proposals = std::move(proposals);
    m_contact_max_speed = max_speed;
}

void fbmc_transport_kernel::initialize_contact_particle(particle& carrier, const vector3& inward_normal,
                                                        contact_injection_distribution distribution) {
    const double normal_length = inward_normal.norm();
    if (carrier.get_type() != m_config.m_particle_type || !(normal_length > 0.0) ||
        !std::isfinite(normal_length)) {
        throw std::invalid_argument("FBMC contact injection requires a matching carrier type and finite inward normal");
    }
    if (m_contact_proposals.empty()) prepare_contact_proposals();

    const auto inward = inward_normal / normal_length;
    const double kT = constants::k_b_eV * m_config.m_lattice_temperature_K;
    auto& rng = carrier.get_random_generator();
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    std::uniform_int_distribution<std::size_t> sign_image(0, mesh_bz::positive_octant_images.size() - 1);
    const auto& tetras = m_mesh->get_list_tetrahedra();
    for (std::size_t attempt = 0; attempt < 100000; ++attempt) {
        const auto& proposal = m_contact_proposals[m_contact_proposal_distribution(rng)];
        const auto& tetra = tetras[proposal.tetra_index];
        const auto& vertices = tetra.get_list_vertices();
        const auto band = proposal.band_index;
        // The gaps between three sorted uniform points give uniform barycentric coordinates.
        std::array<double, 3> cuts{uniform(rng), uniform(rng), uniform(rng)};
        std::sort(cuts.begin(), cuts.end());
        const std::array barycentric{cuts[0], cuts[1] - cuts[0], cuts[2] - cuts[1], 1.0 - cuts[2]};
        double energy = 0.0;
        vector3 k;
        vector3 gradient;
        for (std::size_t i = 0; i < vertices.size(); ++i) {
            energy += barycentric[i] * vertices[i]->get_energy_at_band(band);
            k += barycentric[i] * vertices[i]->get_position();
            gradient += barycentric[i] * vertices[i]->get_energy_gradient_at_band(band);
        }
        if (energy > m_config.m_max_energy_eV ||
            uniform(rng) >= std::exp(-(energy - proposal.minimum_energy_eV) / kT)) continue;

        if (m_mesh->stores_positive_octant()) {
            const auto& signs = mesh_bz::positive_octant_images[sign_image(rng)];
            k = mesh_bz::apply_sign_image(k, signs);
            gradient = mesh_bz::apply_sign_image(gradient, signs);
        }
        const auto velocity = gradient / constants::h_bar_eV;
        const double normal_speed = velocity.dot(inward);
        if (!(normal_speed > 0.0)) continue;
        if (distribution == contact_injection_distribution::velocity_weighted_maxwellian &&
            uniform(rng) * m_contact_max_speed >= normal_speed) continue;

        carrier.state().m_k_vector = k;
        carrier.state().m_band_index = static_cast<int>(band);
        attach_to_bz_tetra(carrier);
        carrier.update_energy();
        carrier.update_group_velocity();
        if (carrier.state().m_velocity.dot(inward) > 0.0) return;
    }
    throw std::runtime_error("Could not sample an inward thermal FBMC contact state");
}

fbmc_transport_step_result fbmc_transport_kernel::advance(particle&      carrier,
                                                           const vector3& electric_field_V_per_m,
                                                           double         dt,
                                                           double displacement_scale_per_m) const {
    if (carrier.get_type() != m_config.m_particle_type) {
        throw std::invalid_argument("FBMC particle and transport carrier types do not match");
    }
    if (!(dt >= 0.0) || !std::isfinite(dt)) {
        throw std::invalid_argument("FBMC transport time step must be finite and non-negative");
    }
    if (!(displacement_scale_per_m > 0.0) || !std::isfinite(displacement_scale_per_m)) {
        throw std::invalid_argument("FBMC displacement scale must be finite and positive");
    }

    const electric_field_provider field_provider = [&electric_field_V_per_m](const particle&) {
        return electric_field_V_per_m;
    };
    const segment_handler segment_callback = [](particle&, const vector3&) { return true; };
    return advance_in_device(carrier,
                             dt,
                             displacement_scale_per_m,
                             std::numeric_limits<double>::infinity(),
                             field_provider,
                             segment_callback);
}

void fbmc_transport_kernel::process_collision_candidate(particle& carrier, double candidate_rate_s_1,
                                                        fbmc_transport_step_result& result) const {
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    const auto rates = carrier.interpolate_phonon_scattering_rate_at_location(carrier.state().m_k_vector);
    const double phonon_rate = std::accumulate(rates.begin(), rates.end(), 0.0);
    const double impact_rate = m_config.m_enable_impact_ionization
                                   ? m_config.m_impact_ionization_model.compute_rate(carrier.state().m_energy)
                                   : 0.0;
    const double impurity_rate = m_config.m_impurity_scattering_rate_s_1;
    const double total_rate = phonon_rate + impact_rate + impurity_rate;
    carrier.state().m_gamma = total_rate;
    if (!std::isfinite(total_rate) || total_rate < 0.0 ||
        !std::isfinite(candidate_rate_s_1) || !(candidate_rate_s_1 > 0.0)) {
        throw std::runtime_error("Invalid FBMC collision rate");
    }
    if (total_rate > candidate_rate_s_1 * (1.0 + 1.0e-12)) {
        throw std::runtime_error("FBMC self-scattering bound was exceeded; increase the safety factor");
    }
    if (!(total_rate > 0.0) || unit(carrier.get_random_generator()) > total_rate / candidate_rate_s_1) {
        ++result.m_self_scattering_events;
        carrier.add_scattering_event_to_history(9);
        return;
    }

    const double selection = unit(carrier.get_random_generator()) * total_rate;
    if (selection > phonon_rate + impact_rate) {
        auto [k, band] = draw_state(*m_mesh,
                                    carrier.get_type(),
                                    carrier.state().m_energy,
                                    carrier.get_random_generator());
        carrier.state().m_k_vector = k;
        carrier.state().m_band_index = static_cast<int>(band);
        attach_to_bz_tetra(carrier);
        carrier.update_energy();
        carrier.update_group_velocity();
        carrier.add_scattering_event_to_history(10);
        ++result.m_impurity_scattering_events;
    } else if (selection > phonon_rate) {
        carrier.select_final_state_after_impact_ionization(m_config.m_impact_ionization_model.m_E_threshold);
        carrier.add_scattering_event_to_history(8);
        ++result.m_impact_ionization_events;
        result.m_impact_ionization_positions.push_back(carrier.state().m_position);
    } else {
        double cumulative = 0.0;
        std::size_t branch = 0;
        for (; branch + 1 < rates.size(); ++branch) {
            cumulative += rates[branch];
            if (selection <= cumulative) {
                break;
            }
        }
        carrier.select_final_state_after_phonon_scattering(branch);
        carrier.add_scattering_event_to_history(branch);
    }
    ++result.m_real_scattering_events;
}

void fbmc_transport_kernel::drift_particle(particle& carrier, const vector3& field_V_per_m,
                                           double dt, double displacement_scale_per_m) const {
    const vector3 old_velocity = carrier.state().m_velocity;
    carrier.state().m_free_flight_time = dt;
    carrier.update_k_vector(field_V_per_m);
    attach_to_bz_tetra(carrier);
    carrier.update_energy();
    carrier.update_group_velocity();
    carrier.update_position(0.5 * (old_velocity + carrier.state().m_velocity) * displacement_scale_per_m, dt);
    carrier.advance_time_by_free_flight();
}

fbmc_transport_step_result fbmc_transport_kernel::advance_in_device(
    particle&                      carrier,
    double                         dt,
    double                         displacement_scale_per_m,
    double                         maximum_subsegment_time_s,
    const electric_field_provider& field_provider,
    const segment_handler&         segment_callback) const {
    if (carrier.get_type() != m_config.m_particle_type) {
        throw std::invalid_argument("FBMC particle and transport carrier types do not match");
    }
    if (!(dt >= 0.0) || !std::isfinite(dt)) {
        throw std::invalid_argument("FBMC transport time step must be finite and non-negative");
    }
    if (!(displacement_scale_per_m > 0.0) || !std::isfinite(displacement_scale_per_m)) {
        throw std::invalid_argument("FBMC displacement scale must be finite and positive");
    }
    if (!(maximum_subsegment_time_s > 0.0)) {
        throw std::invalid_argument("FBMC maximum geometry subsegment time must be positive");
    }
    if (!field_provider || !segment_callback) {
        throw std::invalid_argument("FBMC device transport callbacks must be provided");
    }

    fbmc_transport_step_result result;
    const double target_time = carrier.state().m_time + dt;

    const auto draw = [&] {
        carrier.draw_free_flight_time(m_gamma_max_s_1);
        return carrier.state().m_free_flight_time;
    };
    const auto drift = [&](double flight) {
        const vector3 old_position = carrier.state().m_position;
        drift_particle(carrier, field_provider(carrier), flight, displacement_scale_per_m);
        if (carrier.state().m_energy > m_config.m_max_energy_eV) {
            throw std::runtime_error("FBMC device carrier exceeded the configured maximum energy");
        }
        return segment_callback(carrier, old_position);
    };
    if (common::advance_device_free_flights(dt, maximum_subsegment_time_s, draw, drift,
                                           [&] { process_collision_candidate(carrier, m_gamma_max_s_1, result); })) {
        carrier.state().m_time = target_time;
    }
    return result;
}

void fbmc_transport_kernel::set_velocity_direction_preserving_energy(particle& carrier,
                                                                     const vector3& desired_direction,
                                                                     std::size_t attempts,
                                                                     const vector3& required_inward_normal) const {
    if (attempts == 0 || desired_direction.norm_squared() == 0.0) {
        return;
    }
    const double energy = carrier.state().m_energy;
    particle_state best_state = carrier.state();
    uepm::mesh_bz::Tetra* best_tetra = carrier.get_containing_bz_mesh_tetra();
    double best_alignment = -std::numeric_limits<double>::infinity();
    const vector3 direction = desired_direction / desired_direction.norm();
    for (std::size_t attempt = 0; attempt < attempts; ++attempt) {
        auto [k, band] = draw_state(*m_mesh, carrier.get_type(), energy, carrier.get_random_generator());
        carrier.state().m_k_vector = k;
        carrier.state().m_band_index = static_cast<int>(band);
        attach_to_bz_tetra(carrier);
        carrier.update_energy();
        carrier.update_group_velocity();
        if (required_inward_normal.norm_squared() > 0.0 &&
            carrier.state().m_velocity.dot(required_inward_normal) <= 0.0) {
            continue;
        }
        const double speed = carrier.state().m_velocity.norm();
        const double alignment = speed > 0.0 ? carrier.state().m_velocity.dot(direction) / speed : -1.0;
        if (alignment > best_alignment) {
            best_alignment = alignment;
            best_state = carrier.state();
            best_tetra = carrier.get_containing_bz_mesh_tetra();
        }
    }
    carrier.state() = best_state;
    carrier.set_containing_bz_mesh_tetra(best_tetra);
    if (required_inward_normal.norm_squared() > 0.0 && !std::isfinite(best_alignment)) {
        throw std::runtime_error("No sampled FBMC state travels into the destination at this energy");
    }
}

}  // namespace uepm::fbmc
