#include "device_fbmc_simulation.hpp"

#include <omp.h>
#include <fmt/format.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <exception>
#include <type_traits>
#include <unordered_map>

#include "physical_constants.hpp"
#include "unit_conversion.hpp"
#include "vtkWriter.hpp"

namespace uepm::fbmc {
namespace {

fbmc_transport_config make_transport_config(const options_device_FBMC& options, particle_type type) {
    return fbmc_transport_config{.m_particle_type = type,
                                 .m_lattice_temperature_K = options.m_lattice_temperature_K,
                                 .m_max_energy_eV = options.m_max_energy_eV,
                                 .m_self_scattering_safety_factor = options.m_self_scattering_safety_factor,
                                 .m_enable_impact_ionization = options.m_enable_impact_ionization,
                                 .m_impurity_scattering_rate_s_1 = options.m_impurity_scattering_rate_s_1,
                                 .m_impact_ionization_model = options.m_impact_ionization_model,
                                 .m_random_seed = options.m_random_seed};
}

std::uint32_t particle_seed(std::uint64_t base_seed, std::size_t index) {
    std::uint64_t value = base_seed + 0x9e3779b97f4a7c15ULL * (index + 1);
    value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
    value ^= value >> 31U;
    return static_cast<std::uint32_t>(value ^ (value >> 32U));
}

std::vector<std::string> split_csv(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) {
        fields.push_back(field);
    }
    return fields;
}

particle_type parse_type(const std::string& value) {
    if (value == "electron" || value == "e" || value == "-1") {
        return particle_type::electron;
    }
    if (value == "hole" || value == "h" || value == "1") {
        return particle_type::hole;
    }
    throw std::invalid_argument("Invalid FBMC particle type in state CSV: " + value);
}

const char* type_name(particle_type type) {
    return type == particle_type::electron ? "electron" : "hole";
}

double signed_charge_C(particle_type type) {
    return type == particle_type::electron ? -uepm::constants::q_e : uepm::constants::q_e;
}

}  // namespace

void options_device_FBMC::validate() const {
    if (!std::isfinite(m_contact_current_window_s) || m_contact_current_window_s < 0.0) {
        throw std::invalid_argument("FBMC contact current window must be finite and non-negative");
    }
    if (!(m_lattice_temperature_K > 0.0) || !std::isfinite(m_lattice_temperature_K)) {
        throw std::invalid_argument("FBMC device temperature must be finite and positive");
    }
    if (!(m_time_step_s > 0.0) || !std::isfinite(m_time_step_s)) {
        throw std::invalid_argument("FBMC device time step must be finite and positive");
    }
    if (!(m_final_time_s > 0.0) || !std::isfinite(m_final_time_s)) {
        throw std::invalid_argument("FBMC device final time must be finite and positive");
    }
    if (!(m_maximum_geometry_subsegment_time_s > 0.0) ||
        !std::isfinite(m_maximum_geometry_subsegment_time_s)) {
        throw std::invalid_argument("FBMC geometry subsegment time must be finite and positive");
    }
    if (m_max_number_particles == 0 || m_nb_threads == 0) {
        throw std::invalid_argument("FBMC device particle limit and thread count must be positive");
    }
    if (m_transport_material.empty()) {
        throw std::invalid_argument("FBMC device transport material must not be empty");
    }
    if (!(m_device_field_to_V_per_m > 0.0) || !std::isfinite(m_device_field_to_V_per_m)) {
        throw std::invalid_argument("FBMC device field conversion must be finite and positive");
    }
    if (!std::isfinite(m_constant_electric_field_V_per_m.x()) ||
        !std::isfinite(m_constant_electric_field_V_per_m.y()) ||
        !std::isfinite(m_constant_electric_field_V_per_m.z())) {
        throw std::invalid_argument("FBMC constant electric field must be finite");
    }
    make_transport_config(*this, particle_type::electron).validate();
    auto hole_config = make_transport_config(*this, particle_type::hole);
    hole_config.m_enable_impact_ionization = false;
    hole_config.validate();
    for (const auto& injection : m_scheduled_injections) {
        if (!std::isfinite(injection.m_time_s) || injection.m_time_s < 0.0 || injection.m_time_s > m_final_time_s ||
            !std::isfinite(injection.m_weight) || injection.m_weight <= 0.0) {
            throw std::invalid_argument("Invalid scheduled FBMC particle injection");
        }
    }
    for (const auto& source : m_contact_injection_sources) {
        const double normal_length = source.m_inward_direction.norm();
        if (!std::isfinite(source.m_particles_per_second) || source.m_particles_per_second < 0.0 ||
            !std::isfinite(source.m_weight) || source.m_weight <= 0.0 ||
            !(normal_length > 0.0) || !std::isfinite(normal_length)) {
            throw std::invalid_argument("Invalid FBMC contact injection source");
        }
    }
}

device_fbmc_simulation::device_fbmc_simulation(const device::device&          simulation_device,
                                               uepm::mesh_bz::ElectronPhonon* carrier_bz_mesh,
                                               const options_device_FBMC&     options)
    : device_fbmc_simulation(
          simulation_device,
          carrier_bz_mesh != nullptr &&
                  carrier_bz_mesh->get_particle_type() == uepm::mesh_bz::MeshParticleType::conduction
              ? carrier_bz_mesh
              : nullptr,
          carrier_bz_mesh != nullptr &&
                  carrier_bz_mesh->get_particle_type() == uepm::mesh_bz::MeshParticleType::valence
              ? carrier_bz_mesh
              : nullptr,
          options) {}

device_fbmc_simulation::device_fbmc_simulation(const device::device&          simulation_device,
                                               uepm::mesh_bz::ElectronPhonon* electron_bz_mesh,
                                               uepm::mesh_bz::ElectronPhonon* hole_bz_mesh,
                                               const options_device_FBMC&     options)
    : m_device(simulation_device),
      m_electron_bz_mesh(electron_bz_mesh),
      m_hole_bz_mesh(hole_bz_mesh),
      m_options(options) {
    m_options.validate();
    if (m_electron_bz_mesh == nullptr && m_hole_bz_mesh == nullptr) {
        throw std::invalid_argument("FBMC device requires an electron and/or hole BZ mesh");
    }
    if (m_electron_bz_mesh != nullptr) {
        m_electron_transport =
            std::make_unique<fbmc_transport_kernel>(m_electron_bz_mesh,
                                                    make_transport_config(m_options, particle_type::electron));
    }
    if (m_hole_bz_mesh != nullptr) {
        m_hole_transport =
            std::make_unique<fbmc_transport_kernel>(m_hole_bz_mesh,
                                                    make_transport_config(m_options, particle_type::hole));
    }
    if (m_options.m_enable_particle_creation && m_options.m_enable_impact_ionization &&
        (m_electron_transport == nullptr || m_hole_transport == nullptr)) {
        throw std::invalid_argument("FBMC impact pair creation requires both electron and hole BZ meshes");
    }
    const auto contacts = m_device.get_list_contacts();
    const auto count = contacts.size();
    m_statistics.m_collected_particles_per_contact.assign(count, 0);
    m_statistics.m_collected_weight_per_contact.assign(count, 0.0);
    m_statistics.m_cumulative_collected_charge_C.assign(count, 0.0);
    m_statistics.m_injected_particles_per_contact.assign(count, 0);
    m_statistics.m_cumulative_injected_charge_C.assign(count, 0.0);
    for (auto& source : m_options.m_contact_injection_sources) {
        if (source.m_contact_name.empty()) continue;
        const auto contact = std::find_if(contacts.begin(), contacts.end(), [&](const auto& entry) {
            return entry.get_contact_name() == source.m_contact_name;
        });
        if (contact == contacts.end()) {
            throw std::invalid_argument("Unknown FBMC injection contact: " + source.m_contact_name);
        }
        source.m_contact_index = static_cast<std::size_t>(contact - contacts.begin());
    }
    record_history_sample();
}

device_fbmc_simulation::~device_fbmc_simulation() = default;

void device_fbmc_simulation::enable_self_consistency(const physics::material_database& materials,
                                                    fbmc_poisson_config config) {
    if (m_poisson || m_history.size() != 1) {
        throw std::logic_error("Enable FBMC Poisson once, after initial particle placement and before transport");
    }
    if (m_options.m_use_constant_electric_field) {
        throw std::invalid_argument("Self-consistent FBMC cannot use a constant imposed electric field");
    }
    const bool use_solved_weighting_field = !config.ramo_electrode.empty() &&
                                           !m_options.m_use_constant_ramo_weighting_field;
    if (!use_solved_weighting_field) config.ramo_electrode.clear();
    if (m_options.m_contact_injection_weight) {
        m_contact_reservoirs = std::make_unique<device_contact_reservoirs>(
            m_device, config, m_options.m_transport_material, *m_options.m_contact_injection_weight,
            m_options.m_random_seed, m_electron_bz_mesh != nullptr, m_hole_bz_mesh != nullptr);
    }
    auto poisson = std::make_unique<fbmc_device_poisson>(*m_device.get_p_mesh(), materials, std::move(config));
    poisson->accumulate(m_particles, m_options.m_time_step_s);
    poisson->update_if_due(true, [this](double duration) { update_contact_reservoirs(duration, false); });
    m_poisson = std::move(poisson);
    m_options.m_device_field_to_V_per_m = units::electric_field_V_per_cm_to_V_per_m;
    if (use_solved_weighting_field) {
        m_options.m_enable_ramo_current = true;
        m_options.m_ramo_weighting_field_name = "RamoUnitaryPotential_gradient";
    }
    m_history.clear();
    record_history_sample();
}

uepm::mesh_bz::ElectronPhonon* device_fbmc_simulation::mesh_for(particle_type type) const {
    return type == particle_type::electron ? m_electron_bz_mesh : m_hole_bz_mesh;
}

fbmc_transport_kernel& device_fbmc_simulation::transport_for(particle_type type) {
    auto* transport = type == particle_type::electron ? m_electron_transport.get() : m_hole_transport.get();
    if (transport == nullptr) {
        throw std::runtime_error(std::string("No FBMC ") + type_name(type) + " transport mesh was provided");
    }
    return *transport;
}

const fbmc_transport_kernel& device_fbmc_simulation::transport_for(particle_type type) const {
    return const_cast<device_fbmc_simulation*>(this)->transport_for(type);
}

void device_fbmc_simulation::add_particle_at_position(const mesh::vector3& position_um, double weight) {
    add_particle_at_position(position_um, m_options.m_particle_type, weight);
}

void device_fbmc_simulation::add_particle_at_position(const mesh::vector3& position_um,
                                                      particle_type       type,
                                                      double              weight) {
    add_particle(position_um, type, weight, nullptr);
}

void device_fbmc_simulation::add_particle(const mesh::vector3& position_um, particle_type type, double weight,
                                          const mesh::vector3* inward_normal) {
    if (!(weight > 0.0) || !std::isfinite(weight)) {
        throw std::invalid_argument("FBMC device particle weight must be finite and positive");
    }
    if (m_particles.size() >= m_options.m_max_number_particles) {
        throw std::runtime_error("FBMC device particle limit reached");
    }
    if (!std::isfinite(position_um.x()) || !std::isfinite(position_um.y()) || !std::isfinite(position_um.z())) {
        throw std::invalid_argument("FBMC device particle coordinates must be finite");
    }
    auto device_position = position_um;
    if (m_device.get_dimension() == 2) {
        device_position.to_2d_inplace();
    }
    auto* element = m_device.find_element_at_location(device_position);
    if (element == nullptr) {
        throw std::invalid_argument(fmt::format(
            "FBMC particle position ({:.8g}, {:.8g}, {:.8g}) um is outside the device mesh",
            device_position.x(), device_position.y(), device_position.z()));
    }
    const auto material = m_device.get_material_name_at_element(element);
    if (material != m_options.m_transport_material) {
        throw std::invalid_argument(fmt::format(
            "FBMC particle position ({:.8g}, {:.8g}, {:.8g}) um is in material '{}', expected '{}'",
            device_position.x(), device_position.y(), device_position.z(), material, m_options.m_transport_material));
    }
    auto* bz_mesh = mesh_for(type);
    if (bz_mesh == nullptr) {
        throw std::invalid_argument(std::string("No ") + type_name(type) + " BZ mesh was supplied");
    }
    particle carrier(m_next_particle_index, type, bz_mesh);
    carrier.seed_random_generator(particle_seed(m_options.m_random_seed, carrier.get_index()));
    carrier.state().m_position = device_position;
    carrier.state().m_time = m_time_s;
    auto& transport = transport_for(type);
    if (inward_normal) {
        transport.initialize_contact_particle(carrier, *inward_normal, m_options.m_contact_injection_distribution);
    } else {
        transport.initialize_particle(carrier, m_options.m_lattice_temperature_K);
    }
    if (m_options.m_keep_particle_history) {
        carrier.update_history();
    }
    m_particles.push_back(device_fbmc_particle{.m_carrier = std::move(carrier),
                                                .m_containing_element = element,
                                                .m_weight = weight});
    ++m_next_particle_index;
}

void device_fbmc_simulation::add_contact_flux_particle(const mesh::vector3& position_um,
                                                       const mesh::vector3& inward_direction,
                                                       particle_type       type,
                                                       double              weight,
                                                       std::optional<std::size_t> contact_index) {
    if (contact_index && *contact_index >= m_statistics.m_injected_particles_per_contact.size()) {
        throw std::out_of_range("FBMC injection contact index is out of range");
    }
    add_particle(position_um, type, weight, &inward_direction);
    if (contact_index) {
        ++m_statistics.m_injected_particles_per_contact[*contact_index];
        m_statistics.m_cumulative_injected_charge_C[*contact_index] += weight * signed_charge_C(type);
    }
}

vector3 device_fbmc_simulation::local_electric_field_V_per_m(const device_fbmc_particle& entry) const {
    if (m_options.m_use_constant_electric_field) return m_options.m_constant_electric_field_V_per_m;
    return entry.m_containing_element->interpolate_electric_field_at_location(entry.m_carrier.state().m_position) *
           m_options.m_device_field_to_V_per_m;
}

void device_fbmc_simulation::reflect_at_boundary(device_fbmc_particle&          entry,
                                                 const mesh::vector3&           previous_position,
                                                 const mesh::boundary_exit_hit* hit) {
    auto& carrier = entry.m_carrier;
    if (m_options.m_boundary_reflection_model == mesh::boundary_reflection_model::reverse || hit == nullptr) {
        carrier.state().m_position = previous_position;
        carrier.state().m_k_vector *= -1.0;
        auto* bz_mesh = mesh_for(carrier.get_type());
        auto* tetra = bz_mesh->find_tetra_at_location(carrier.state().m_k_vector);
        if (tetra == nullptr) {
            carrier.state().m_k_vector = bz_mesh->retrieve_k_inside_mesh_geometry(carrier.state().m_k_vector);
            tetra = bz_mesh->find_tetra_at_location(carrier.state().m_k_vector);
        }
        if (tetra == nullptr) {
            throw std::runtime_error("Could not place reflected FBMC carrier in the BZ");
        }
        carrier.set_containing_bz_mesh_tetra(tetra);
        carrier.update_energy();
        carrier.update_group_velocity();
        return;
    }

    const auto trial_position = carrier.state().m_position;
    const auto remaining = trial_position - hit->position;
    vector3 direction;
    vector3 displacement;
    if (m_options.m_boundary_reflection_model == mesh::boundary_reflection_model::specular) {
        direction = mesh::reflect_vector_specular(carrier.state().m_velocity, hit->inward_normal);
        displacement = mesh::reflect_vector_specular(remaining, hit->inward_normal);
    } else {
        direction = mesh::draw_diffuse_reflection_vector(carrier.state().m_velocity,
                                                         hit->inward_normal,
                                                         m_device.get_dimension(),
                                                         carrier.get_random_generator());
        displacement = mesh::align_displacement_with_direction(remaining, direction);
    }
    transport_for(carrier.get_type()).set_velocity_direction_preserving_energy(carrier, direction, 256);
    carrier.state().m_position = mesh::place_reflected_position_inside(*entry.m_containing_element,
                                                                       previous_position,
                                                                       trial_position,
                                                                       *hit,
                                                                       displacement,
                                                                       m_device.get_dimension());
}

bool device_fbmc_simulation::update_device_location(device_fbmc_particle& entry,
                                                    const mesh::vector3& previous_position) {
    auto position = entry.m_carrier.state().m_position;
    if (m_device.get_dimension() == 2) {
        position.to_2d_inplace();
        entry.m_carrier.state().m_position = position;
    }
    if (entry.m_containing_element != nullptr && entry.m_containing_element->is_location_inside_element(position)) {
        return true;
    }
    if (const auto crossing = m_device.find_first_contact_crossing(previous_position, position); crossing.has_value()) {
        entry.m_collected = true;
        entry.m_collected_contact_index = crossing->contact_index;
        return false;
    }
    auto* new_element = m_device.find_element_at_location(position);
    if (new_element != nullptr &&
        m_device.get_material_name_at_element(new_element) == m_options.m_transport_material) {
        entry.m_containing_element = new_element;
        return true;
    }
    const auto hit = entry.m_containing_element == nullptr
                         ? std::optional<mesh::boundary_exit_hit>{}
                         : mesh::find_boundary_exit_hit(*entry.m_containing_element,
                                                        previous_position,
                                                        position,
                                                        m_device.get_dimension());
    reflect_at_boundary(entry, previous_position, hit ? &*hit : nullptr);
    return true;
}

void device_fbmc_simulation::process_scheduled_injections() {
    for (auto& injection : m_options.m_scheduled_injections) {
        if (!injection.m_done && injection.m_time_s <= m_time_s + 1.0e-18) {
            add_particle_at_position(injection.m_position_um, injection.m_particle_type, injection.m_weight);
            injection.m_done = true;
        }
    }
}

void device_fbmc_simulation::process_contact_injections(double dt) {
    for (auto& source : m_options.m_contact_injection_sources) {
        source.m_fractional_particle_accumulator += source.m_particles_per_second * dt;
        double whole_count = 0.0;
        source.m_fractional_particle_accumulator = std::modf(source.m_fractional_particle_accumulator, &whole_count);
        const auto capacity = m_options.m_max_number_particles - m_particles.size();
        const auto count = whole_count >= static_cast<double>(capacity) ? capacity : static_cast<std::size_t>(whole_count);
        for (std::size_t i = 0; i < count; ++i) {
            add_contact_flux_particle(source.m_position_um,
                                      source.m_inward_direction,
                                      source.m_particle_type,
                                      source.m_weight, source.m_contact_index);
        }
    }
}

void device_fbmc_simulation::update_contact_reservoirs(double duration, bool inject) {
    if (!m_contact_reservoirs) return;
    device_contact_reservoirs::injection_callback callback;
    if (inject) {
        callback = [this](const auto& position, const auto& inward, auto type, double weight, std::size_t contact) {
            add_contact_flux_particle(position, inward, type, weight, contact);
            ++m_statistics.m_reservoir_injected_particles;
        };
    }
    m_contact_reservoirs->update(duration, m_options.m_max_number_particles - m_particles.size(), callback);
}

void device_fbmc_simulation::advance_particles_one_time_step() {
    const double dt = std::min(m_options.m_time_step_s, m_options.m_final_time_s - m_time_s);
    if (!(dt > 0.0)) {
        return;
    }
    process_scheduled_injections();
    process_contact_injections(dt);
    struct step_result {
        fbmc_transport_step_result transport{};
    };
    std::vector<step_result> results(m_particles.size());
    const auto particle_count = static_cast<std::int64_t>(m_particles.size());
    std::atomic<bool> abort_requested{false};
    std::exception_ptr parallel_exception;

#pragma omp parallel for if (m_options.m_nb_threads > 1) num_threads(m_options.m_nb_threads) schedule(static)
    for (std::int64_t index = 0; index < particle_count; ++index) {
        if (abort_requested.load(std::memory_order_relaxed)) continue;
        try {
            auto& entry = m_particles[static_cast<std::size_t>(index)];
            auto& transport = transport_for(entry.m_carrier.get_type());
            const auto field_provider = [this, &entry](const particle&) { return local_electric_field_V_per_m(entry); };
            const auto segment_handler = [this, &entry](particle&, const vector3& previous) {
                return update_device_location(entry, previous);
            };
            results[static_cast<std::size_t>(index)].transport =
                transport.advance_in_device(entry.m_carrier,
                                            dt,
                                            1.0e6,
                                            m_options.m_maximum_geometry_subsegment_time_s,
                                            field_provider,
                                            segment_handler);
            if (m_options.m_keep_particle_history) entry.m_carrier.update_history();
        } catch (...) {
            abort_requested.store(true, std::memory_order_relaxed);
#pragma omp critical(fbmc_device_exception)
            {
                if (parallel_exception == nullptr) parallel_exception = std::current_exception();
            }
        }
    }
    if (parallel_exception != nullptr) std::rethrow_exception(parallel_exception);

    struct pair_seed { mesh::vector3 position; double weight; };
    std::vector<pair_seed> pair_seeds;
    for (std::size_t index = 0; index < m_particles.size(); ++index) {
        const auto& result = results[index].transport;
        m_statistics.m_real_scattering_events += result.m_real_scattering_events;
        m_statistics.m_self_scattering_events += result.m_self_scattering_events;
        m_statistics.m_impact_ionization_events += result.m_impact_ionization_events;
        m_statistics.m_impurity_scattering_events += result.m_impurity_scattering_events;
        auto& entry = m_particles[index];
        if (entry.m_collected_contact_index) {
            const auto contact = *entry.m_collected_contact_index;
            ++m_statistics.m_collected_particles_per_contact.at(contact);
            m_statistics.m_collected_weight_per_contact.at(contact) += entry.m_weight;
            const double charge = entry.m_weight * signed_charge_C(entry.m_carrier.get_type());
            m_statistics.m_cumulative_collected_charge_C.at(contact) += charge;
            if (m_options.m_keep_particle_history) m_archived_particles.push_back(entry);
        }
        if (m_options.m_enable_particle_creation) {
            for (const auto& position : result.m_impact_ionization_positions) {
                pair_seeds.push_back({position, entry.m_weight});
            }
        }
    }
    std::erase_if(m_particles, [](const device_fbmc_particle& entry) { return entry.m_collected; });
    m_time_s += dt;
    for (const auto& seed : pair_seeds) {
        if (m_particles.size() + 2 > m_options.m_max_number_particles) {
            break;
        }
        add_particle_at_position(seed.position, particle_type::electron, seed.weight);
        add_particle_at_position(seed.position, particle_type::hole, seed.weight);
    }
    ++m_iteration;
    if (m_poisson) {
        m_poisson->accumulate(m_particles, dt);
        const bool final_step = !can_advance();
        m_poisson->update_if_due(final_step, [this, final_step](double duration) {
            update_contact_reservoirs(duration, !final_step);
        });
    }
    record_history_sample();
}

std::pair<double, double> device_fbmc_simulation::compute_ramo_current() const {
    if (!m_options.m_enable_ramo_current) return {0.0, 0.0};
    double electron = 0.0;
    double hole = 0.0;
    for (const auto& entry : m_particles) {
        const auto& state = entry.m_carrier.state();
        const vector3 weighting = m_options.m_use_constant_ramo_weighting_field
                                      ? m_options.m_constant_ramo_weighting_field_per_m
                                      : entry.m_containing_element->interpolate_vector_at_location(
                                            m_options.m_ramo_weighting_field_name, state.m_position) * 100.0;
        const double current = entry.m_weight * signed_charge_C(entry.m_carrier.get_type()) *
                               state.m_velocity.dot(weighting);
        (entry.m_carrier.get_type() == particle_type::electron ? electron : hole) += current;
    }
    return {electron, hole};
}

std::pair<double, double> device_fbmc_simulation::compute_probe_ramo_current() const {
    if (!m_options.m_enable_ramo_current || !m_options.m_current_probe.m_enabled) {
        return {0.0, 0.0};
    }
    double electron = 0.0;
    double hole = 0.0;
    for (const auto& entry : m_particles) {
        const auto& position = entry.m_carrier.state().m_position;
        const bool inside = m_device.get_dimension() == 2 ? m_options.m_current_probe.m_box_um.is_inside_2d(position)
                                                          : m_options.m_current_probe.m_box_um.is_inside(position);
        if (!inside) {
            continue;
        }
        const vector3 weighting = m_options.m_use_constant_ramo_weighting_field
                                      ? m_options.m_constant_ramo_weighting_field_per_m
                                      : entry.m_containing_element->interpolate_vector_at_location(
                                            m_options.m_ramo_weighting_field_name, position) * 100.0;
        const double current = entry.m_weight * signed_charge_C(entry.m_carrier.get_type()) *
                               entry.m_carrier.state().m_velocity.dot(weighting);
        (entry.m_carrier.get_type() == particle_type::electron ? electron : hole) += current;
    }
    return {electron, hole};
}

void device_fbmc_simulation::record_history_sample() {
    device_fbmc_history_sample sample;
    sample.m_time_s = m_time_s;
    double electron_energy = 0.0;
    double hole_energy = 0.0;
    for (const auto& entry : m_particles) {
        if (entry.m_carrier.get_type() == particle_type::electron) {
            ++sample.m_electrons;
            sample.m_electron_weight += entry.m_weight;
            electron_energy += entry.m_weight * entry.m_carrier.state().m_energy;
        } else {
            ++sample.m_holes;
            sample.m_hole_weight += entry.m_weight;
            hole_energy += entry.m_weight * entry.m_carrier.state().m_energy;
        }
    }
    sample.m_mean_electron_energy_eV = sample.m_electron_weight > 0.0
                                           ? electron_energy / sample.m_electron_weight
                                           : std::numeric_limits<double>::quiet_NaN();
    sample.m_mean_hole_energy_eV = sample.m_hole_weight > 0.0
                                       ? hole_energy / sample.m_hole_weight
                                       : std::numeric_limits<double>::quiet_NaN();
    sample.m_cumulative_impact_ionization_events = m_statistics.m_impact_ionization_events;
    std::tie(sample.m_ramo_electron_current_A, sample.m_ramo_hole_current_A) = compute_ramo_current();
    // std::tie(sample.m_ramo_electron_current_A, sample.m_ramo_hole_current_A) = {0.0, 0.0};
    const auto probe = compute_probe_ramo_current();
    sample.m_probe_ramo_current_A = probe.first + probe.second;
    sample.m_cumulative_collected_contact_charge_C = m_statistics.m_cumulative_collected_charge_C;
    sample.m_cumulative_injected_contact_charge_C = m_statistics.m_cumulative_injected_charge_C;
    const auto count = m_statistics.m_cumulative_collected_charge_C.size();
    sample.m_collected_contact_currents_A.resize(count, 0.0);
    sample.m_injected_contact_currents_A.resize(count, 0.0);
    if (!m_history.empty()) {
        const double previous_time = m_history.back().m_time_s;
        const double requested_start = m_options.m_contact_current_window_s > 0.0
                                        ? std::max(m_history.front().m_time_s,
                                                   m_time_s - m_options.m_contact_current_window_s)
                                        : previous_time;
        const double window_start = requested_start < m_time_s ? requested_start : previous_time;
        auto left = std::prev(m_history.end());
        auto right = left;
        double fraction = 0.0;
        if (window_start < previous_time) {
            right = std::upper_bound(m_history.begin(), m_history.end(), window_start,
                                               [](double time, const auto& entry) { return time < entry.m_time_s; });
            left = std::prev(right);
            fraction = (window_start - left->m_time_s) / (right->m_time_s - left->m_time_s);
        }
        const double duration = m_time_s - window_start;
        for (std::size_t i = 0; i < count; ++i) {
            const double collected_before = std::lerp(left->m_cumulative_collected_contact_charge_C[i],
                                                      right->m_cumulative_collected_contact_charge_C[i], fraction);
            const double injected_before = std::lerp(left->m_cumulative_injected_contact_charge_C[i],
                                                     right->m_cumulative_injected_contact_charge_C[i], fraction);
            sample.m_collected_contact_currents_A[i] =
                (sample.m_cumulative_collected_contact_charge_C[i] - collected_before) / duration;
            sample.m_injected_contact_currents_A[i] =
                (sample.m_cumulative_injected_contact_charge_C[i] - injected_before) / duration;
        }
    }
    m_history.push_back(std::move(sample));
}

std::size_t device_fbmc_simulation::number_of_electrons() const noexcept {
    return static_cast<std::size_t>(std::count_if(m_particles.begin(), m_particles.end(), [](const auto& entry) {
        return entry.m_carrier.get_type() == particle_type::electron;
    }));
}

std::size_t device_fbmc_simulation::number_of_holes() const noexcept {
    return m_particles.size() - number_of_electrons();
}

double device_fbmc_simulation::gamma_max(particle_type type) const { return transport_for(type).gamma_max(); }

bool device_fbmc_simulation::can_advance() const {
    if (m_time_s >= m_options.m_final_time_s) return false;
    if (m_contact_reservoirs) return true;
    const bool pending_injection = std::any_of(m_options.m_scheduled_injections.begin(),
                                              m_options.m_scheduled_injections.end(),
                                              [](const auto& injection) { return !injection.m_done; }) ||
                                   std::any_of(m_options.m_contact_injection_sources.begin(),
                                               m_options.m_contact_injection_sources.end(),
                                               [](const auto& source) { return source.m_particles_per_second > 0.0; });
    if (pending_injection) return true;
    if (m_options.m_stop_when_empty && m_particles.empty()) return false;
    return !m_options.m_stop_when_no_electrons || m_iteration <= 10 || number_of_electrons() > 0;
}

void device_fbmc_simulation::run() {
    while (can_advance()) {
        advance_particles_one_time_step();
    }
}

void device_fbmc_simulation::export_particles_state_csv(const std::filesystem::path& filename) const {
    std::ofstream out(filename);
    if (!out) throw std::runtime_error("Could not write FBMC particle state CSV: " + filename.string());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "type,weight,time_s,x_um,y_um,z_um,kx_per_m,ky_per_m,kz_per_m,band_index\n";
    for (const auto& entry : m_particles) {
        const auto& s = entry.m_carrier.state();
        out << type_name(entry.m_carrier.get_type()) << ',' << entry.m_weight << ',' << s.m_time << ','
            << s.m_position.x() << ',' << s.m_position.y() << ',' << s.m_position.z() << ',' << s.m_k_vector.x()
            << ',' << s.m_k_vector.y() << ',' << s.m_k_vector.z() << ',' << s.m_band_index << '\n';
    }
}

std::size_t device_fbmc_simulation::load_particles_from_state_csv(const std::filesystem::path& filename) {
    std::ifstream in(filename);
    if (!in) throw std::runtime_error("Could not read FBMC particle state CSV: " + filename.string());
    std::string line;
    std::getline(in, line);
    std::size_t loaded = 0;
    std::optional<double> restart_time;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        const auto f = split_csv(line);
        if (f.size() < 10) throw std::invalid_argument("Malformed FBMC particle state CSV");
        const auto type = parse_type(f[0]);
        add_particle_at_position({std::stod(f[3]), std::stod(f[4]), std::stod(f[5])}, type, std::stod(f[1]));
        auto& carrier = m_particles.back().m_carrier;
        const double particle_time = std::stod(f[2]);
        if (restart_time && std::abs(*restart_time - particle_time) > 1.0e-18) {
            throw std::invalid_argument("All FBMC restart particles must have the same time");
        }
        restart_time = particle_time;
        carrier.state().m_time = particle_time;
        carrier.state().m_k_vector = {std::stod(f[6]), std::stod(f[7]), std::stod(f[8])};
        carrier.state().m_band_index = std::stoi(f[9]);
        auto* bz_mesh = mesh_for(type);
        auto* tetra = bz_mesh->find_tetra_at_location(carrier.state().m_k_vector);
        if (tetra == nullptr) throw std::invalid_argument("Restart k point is outside the FBMC BZ mesh");
        carrier.set_containing_bz_mesh_tetra(tetra);
        carrier.update_energy();
        carrier.update_group_velocity();
        ++loaded;
    }
    if (restart_time) {
        m_time_s = *restart_time;
        m_iteration = static_cast<std::size_t>(std::llround(m_time_s / m_options.m_time_step_s));
        m_history.clear();
        record_history_sample();
    }
    return loaded;
}

void device_fbmc_simulation::export_history_csv(const std::filesystem::path& filename) const {
    std::ofstream out(filename);
    if (!out) throw std::runtime_error("Could not write FBMC history CSV: " + filename.string());
    out << "time_s,electrons,holes,electron_weight,hole_weight,mean_electron_energy_eV,mean_hole_energy_eV,"
           "impact_events,ramo_electron_A,ramo_hole_A,probe_ramo_A";
    const auto contacts = m_device.get_list_contacts();
    for (const auto& contact : contacts) out << ",contact_" << contact.get_contact_name() << "_A";
    for (const auto& contact : contacts) out << ",contact_" << contact.get_contact_name() << "_charge_C";
    for (const auto& contact : contacts) out << ",contact_" << contact.get_contact_name() << "_injected_A";
    for (const auto& contact : contacts) out << ",contact_" << contact.get_contact_name() << "_injected_charge_C";
    for (const auto& contact : contacts) out << ",contact_" << contact.get_contact_name() << "_net_A";
    for (const auto& contact : contacts) out << ",contact_" << contact.get_contact_name() << "_net_charge_C";
    out << '\n' << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (const auto& s : m_history) {
        out << s.m_time_s << ',' << s.m_electrons << ',' << s.m_holes << ',' << s.m_electron_weight << ','
            << s.m_hole_weight << ',' << s.m_mean_electron_energy_eV << ',' << s.m_mean_hole_energy_eV << ','
            << s.m_cumulative_impact_ionization_events << ',' << s.m_ramo_electron_current_A << ','
            << s.m_ramo_hole_current_A << ',' << s.m_probe_ramo_current_A;
        for (double value : s.m_collected_contact_currents_A) out << ',' << value;
        for (double value : s.m_cumulative_collected_contact_charge_C) out << ',' << value;
        for (double value : s.m_injected_contact_currents_A) out << ',' << value;
        for (double value : s.m_cumulative_injected_contact_charge_C) out << ',' << value;
        for (std::size_t i = 0; i < contacts.size(); ++i) {
            out << ',' << s.m_collected_contact_currents_A[i] - s.m_injected_contact_currents_A[i];
        }
        for (std::size_t i = 0; i < contacts.size(); ++i) {
            out << ',' << s.m_cumulative_collected_contact_charge_C[i] - s.m_cumulative_injected_contact_charge_C[i];
        }
        out << '\n';
    }
}

void device_fbmc_simulation::export_particles_vtp(const std::filesystem::path& filename) const {
    std::ofstream out(filename);
    if (!out) throw std::runtime_error("Could not write FBMC VTP file: " + filename.string());
    const auto write_array = [&](const char* name, const char* type, int components, const auto& value_at) {
        out << "<DataArray type=\"" << type << "\" Name=\"" << name << "\" NumberOfComponents=\""
            << components << "\" format=\"ascii\">\n";
        for (const auto& entry : m_particles) {
            const auto value = value_at(entry);
            if constexpr (std::is_same_v<decltype(value), const vector3>) {
                out << value.x() << ' ' << value.y() << ' ' << value.z() << ' ';
            } else {
                out << value << ' ';
            }
        }
        out << "\n</DataArray>\n";
    };
    const auto field_V_per_cm = [this](const auto& entry) {
        return local_electric_field_V_per_m(entry) / units::electric_field_V_per_cm_to_V_per_m;
    };
    out << std::setprecision(std::numeric_limits<double>::max_digits10)
        << "<?xml version=\"1.0\"?>\n<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
           "<PolyData><Piece NumberOfPoints=\"" << m_particles.size() << "\" NumberOfVerts=\"" << m_particles.size()
        << "\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n"
           "<PointData Scalars=\"energy_eV\" Vectors=\"velocity_m_per_s\" GlobalIds=\"particle_index\">\n";
    write_array("particle_index", "Int64", 1, [](const auto& entry) { return entry.m_carrier.get_index(); });
    write_array("particle_type", "Int32", 1, [](const auto& entry) {
        return entry.m_carrier.get_type() == particle_type::electron ? 0 : 1;
    });
    write_array("time_s", "Float64", 1, [](const auto& entry) { return entry.m_carrier.state().m_time; });
    write_array("energy_eV", "Float64", 1, [](const auto& entry) { return entry.m_carrier.state().m_energy; });
    write_array("lattice_temperature_K", "Float64", 1, [this](const auto&) { return m_options.m_lattice_temperature_K; });
    write_array("weight", "Float64", 1, [](const auto& entry) { return entry.m_weight; });
    write_array("band_index", "Int32", 1, [](const auto& entry) { return entry.m_carrier.state().m_band_index; });
    write_array("signed_charge_C", "Float64", 1, [](const auto& entry) {
        return signed_charge_C(entry.m_carrier.get_type());
    });
    write_array("electric_field_norm_V_per_cm", "Float64", 1, [&](const auto& entry) {
        return field_V_per_cm(entry).norm();
    });
    write_array("velocity_m_per_s", "Float64", 3, [](const auto& entry) { return entry.m_carrier.state().m_velocity; });
    write_array("k_1_per_m", "Float64", 3, [](const auto& entry) { return entry.m_carrier.state().m_k_vector; });
    write_array("electric_field_V_per_cm", "Float64", 3, field_V_per_cm);
    out << "</PointData><Points>\n";
    write_array("position_um", "Float64", 3, [](const auto& entry) { return entry.m_carrier.state().m_position; });
    out << "</Points><Verts><DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
    for (std::size_t i = 0; i < m_particles.size(); ++i) out << i << ' ';
    out << "\n</DataArray><DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
    for (std::size_t i = 1; i <= m_particles.size(); ++i) out << i << ' ';
    out << "\n</DataArray></Verts></Piece></PolyData></VTKFile>\n";
    out.close();
    if (!out) throw std::runtime_error("Could not finish writing FBMC VTP file: " + filename.string());
}

void device_fbmc_simulation::export_mesh_vtu(const std::filesystem::path& filename, double effective_depth_um) const {
    const auto& mesh = *m_device.get_p_mesh();
    const auto elements = mesh.get_list_bulk_element();
    const bool is_2d = mesh.get_dimension() == 2;
    if (is_2d && (!(effective_depth_um > 0.0) || !std::isfinite(effective_depth_um))) {
        throw std::invalid_argument("FBMC VTU export requires a finite positive 2D effective depth");
    }
    std::unordered_map<const mesh::element*, std::size_t> indices;
    indices.reserve(elements.size());
    for (std::size_t i = 0; i < elements.size(); ++i) indices.emplace(elements[i].get(), i);

    std::vector<file::device_cell_diagnostics> diagnostics(elements.size());
    std::vector<double> weights(elements.size());
    std::vector<std::size_t> counts(elements.size());
    for (const auto& entry : m_particles) {
        const auto index = indices.at(entry.m_containing_element);
        const auto& state = entry.m_carrier.state();
        auto& cell = diagnostics[index];
        weights[index] += entry.m_weight;
        ++counts[index];
        cell.average_energy_eV += entry.m_weight * state.m_energy;
        cell.average_speed_m_per_s += state.m_velocity.norm();
        cell.current_density_A_per_m2 += entry.m_weight * signed_charge_C(entry.m_carrier.get_type()) * state.m_velocity;
    }
    for (std::size_t i = 0; i < elements.size(); ++i) {
        const auto& element = *elements[i];
        auto& cell = diagnostics[i];
        if (counts[i] > 0) {
            cell.average_energy_eV /= weights[i];
            cell.average_speed_m_per_s /= static_cast<double>(counts[i]);
        }
        const double volume_m3 = std::abs(element.get_measure()) * (is_2d ? effective_depth_um : 1.0) *
                                 std::pow(units::micron_to_meter, 3);
        if (volume_m3 > 0.0) cell.current_density_A_per_m2 /= volume_m3;
        const auto field_V_per_m = m_options.m_use_constant_electric_field
                                       ? m_options.m_constant_electric_field_V_per_m
                                       : element.interpolate_electric_field_at_location(element.get_barycenter()) *
                                             m_options.m_device_field_to_V_per_m;
        cell.electric_field_V_per_cm = field_V_per_m / units::electric_field_V_per_cm_to_V_per_m;
    }
    file::export_as_vtu(mesh, filename.string(), diagnostics);
}

}  // namespace uepm::fbmc
