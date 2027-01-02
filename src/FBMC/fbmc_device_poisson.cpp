#include "fbmc_device_poisson.hpp"

#include <cmath>
#include <set>
#include <stdexcept>
#include <variant>

#include "device_fbmc_simulation.hpp"
#include "poisson_solver_2d.hpp"
#include "poisson_solver_3d.hpp"

namespace uepm::fbmc {

void fbmc_poisson_config::validate() const {
    device::validate_schedule(schedule, contact_voltages_V);
    if (!std::isfinite(built_in_scale)) throw std::invalid_argument("Built-in voltage scale must be finite");
    for (const auto& name : built_in_contacts) {
        if (!contact_voltages_V.contains(name)) throw std::invalid_argument("Missing voltage for collecting contact " + name);
    }
    if (frequency == 0 || contact_voltages_V.empty()) {
        throw std::invalid_argument("Self-consistent FBMC requires a positive simulation.poisson_frequency and contacts.voltages_V");
    }
    if (!std::isfinite(old_potential_fraction) || old_potential_fraction < 0.0 || old_potential_fraction >= 1.0) {
        throw std::invalid_argument("FBMC Poisson mixing old solution fraction must be in [0, 1)");
    }
    if (!ramo_electrode.empty() && !contact_voltages_V.contains(ramo_electrode)) {
        throw std::invalid_argument("FBMC Ramo electrode must be present in contacts.voltages_V");
    }
    for (const auto& [name, voltage] : contact_voltages_V) {
        if (name.empty() || !std::isfinite(voltage)) {
            throw std::invalid_argument("FBMC Poisson contacts require names and finite voltages");
        }
    }
}

struct fbmc_device_poisson::implementation {
    using solver_variant = std::variant<std::unique_ptr<fem::poisson_solver_2d>, std::unique_ptr<fem::poisson_solver_3d>>;

    mesh::mesh& device_mesh;
    fbmc_poisson_config config;
    solver_variant solver;
    device::ContactVoltages offsets;
    std::size_t next_event = 0;
    fem::EigenVector previous_potential;
    double accumulated_duration = 0.0;
    std::size_t samples = 0;
    double inverse_depth = 1.0;

    implementation(mesh::mesh& mesh, const physics::material_database& materials, fbmc_poisson_config settings)
        : device_mesh(mesh), config(std::move(settings)) {
        config.validate();
        if (mesh.get_nb_vertices() == 0) throw std::invalid_argument("FBMC Poisson requires a nonempty device mesh");
        if (mesh.get_dimension() == 2) {
            if (!(config.effective_depth_um > 0.0) || !std::isfinite(config.effective_depth_um)) {
                throw std::invalid_argument("2D FBMC Poisson requires a finite positive geometry_2d.effective_depth_um");
            }
            inverse_depth = 1.0 / config.effective_depth_um;
            solver = std::make_unique<fem::poisson_solver_2d>(&mesh, mesh.get_nb_vertices(), materials);
        } else if (mesh.get_dimension() == 3) {
            solver = std::make_unique<fem::poisson_solver_3d>(&mesh, mesh.get_nb_vertices(), materials);
        } else {
            throw std::invalid_argument("FBMC Poisson requires a 2D or 3D device mesh");
        }

        std::set<std::size_t> constrained_vertices;
        for (const auto& [name, voltage] : config.contact_voltages_V) {
            const auto* region = mesh.get_p_region(name);
            if (region == nullptr || region->get_region_type() != mesh::RegionType::contact ||
                region->get_number_elements() == 0) {
                throw std::invalid_argument("FBMC Poisson contact is missing or empty: " + name);
            }
            for (const auto index : region->get_unique_vertices_as_vector()) {
                if (!constrained_vertices.insert(index).second) {
                    throw std::invalid_argument("FBMC Poisson contacts share a mesh vertex at contact: " + name);
                }
            }
        }

        for (const auto& [name, voltage] : config.contact_voltages_V) offsets[name] = 0;
        for (const auto& name : config.built_in_contacts) {
            offsets[name] = device::silicon_contact_offset(mesh, name, config.temperature_K, config.built_in_scale);
        }
        device::apply_schedule(config.schedule, next_event, 0, config.contact_voltages_V);
        std::visit([&](auto& system) {
            if (!config.ramo_electrode.empty()) {
                assemble(*system, true);
                system->solve_system();
                system->add_solution_to_mesh_functions("RamoUnitaryPotential", true);
            }
            assemble(*system, false);
        }, solver);
        reset_charge();
    }

    void assemble(auto& system, bool weighting) const {
        system.compute_stiffness_matrix();
        system.compute_second_member(0.0);
        for (const auto& [name, voltage] : config.contact_voltages_V) {
            system.apply_dirichlet_condition(name, weighting ? double(name == config.ramo_electrode) : voltage + offsets.at(name));
        }
        system.decompose_matrix();
    }

    void reset_charge() {
        device_mesh.for_each_bulk_element([](mesh::element& element) { element.reset_charge(); });
        accumulated_duration = 0.0;
        samples = 0;
    }

    void count_sample(double duration) {
        if (!(duration > 0.0) || !std::isfinite(duration)) {
            throw std::invalid_argument("Poisson accumulation duration must be finite and positive");
        }
        accumulated_duration += duration;
        ++samples;
    }

    static void deposit(const poisson_carrier_charge& charge, double duration) {
        const double weighted_duration = charge.weight * duration;
        if (charge.type == particle_type::electron) charge.element->add_n_charge(weighted_duration);
        else charge.element->add_p_charge(weighted_duration);
    }

    void update() {
        device_mesh.convert_charge_on_element_into_charge_at_vtx(inverse_depth / accumulated_duration);
        std::visit([&](auto& system) {
            system->update_second_member();
            for (const auto& [name, voltage] : config.contact_voltages_V) {
                system->apply_dirichlet_condition_second_member(name, voltage + offsets.at(name));
            }
            system->solve_system();
            if (config.old_potential_fraction > 0.0 && previous_potential.size() > 0) {
                system->mix_solution_with(previous_potential, config.old_potential_fraction);
            }
            previous_potential = system->get_solution();
            system->add_solution_to_mesh_functions("PoissonSolution", true);
        }, solver);
        reset_charge();
    }
};

fbmc_device_poisson::fbmc_device_poisson(mesh::mesh& mesh, const physics::material_database& materials,
                                       fbmc_poisson_config config)
    : m_impl(std::make_unique<implementation>(mesh, materials, std::move(config))) {}

fbmc_device_poisson::~fbmc_device_poisson() = default;

void fbmc_device_poisson::accumulate(std::span<const device_fbmc_particle> particles, double duration) {
    m_impl->count_sample(duration);
    for (const auto& entry : particles) {
        if (entry.m_collected || entry.m_containing_element == nullptr) continue;
        m_impl->deposit({entry.m_containing_element, entry.m_carrier.get_type(), entry.m_weight}, duration);
    }
}

void fbmc_device_poisson::accumulate_charge(std::span<const poisson_carrier_charge> particles, double duration) {
    m_impl->count_sample(duration);
    for (const auto& charge : particles) m_impl->deposit(charge, duration);
}

const device::ContactVoltages& fbmc_device_poisson::applied_voltages() const {
    return m_impl->config.contact_voltages_V;
}

void fbmc_device_poisson::update_if_due(bool final_step, const std::function<void(double)>& before_solve, double time_s) {
    if (!m_impl->samples) return;
    auto& config = m_impl->config;
    const bool changed = device::apply_schedule(config.schedule, m_impl->next_event, time_s, config.contact_voltages_V);
    // Finish the partial charge window and avoid mixing across a bias step.
    if (changed) m_impl->previous_potential.resize(0);
    if (changed || final_step || m_impl->samples >= config.frequency) {
        if (before_solve) before_solve(m_impl->accumulated_duration);
        m_impl->update();
    }
}

device_contact_reservoirs::device_contact_reservoirs(device::device& device, const fbmc_poisson_config& config,
                                                     const std::string& material, double weight, std::uint64_t seed,
                                                     bool electrons, bool holes)
    : m_device(device), m_weight(weight), m_rng(seed) {
    auto& mesh = *m_device.get_p_mesh();
    if (mesh.get_dimension() != 2 || !std::isfinite(weight) || weight <= 0.0) {
        throw std::invalid_argument("Device contact reservoirs require a 2D mesh and positive finite injection weight");
    }
    if (!mesh.scalar_dataset_exists("DopingConcentration") && !mesh.scalar_function_exists("DopingConcentration")) {
        throw std::invalid_argument("Device contact reservoirs require a DopingConcentration field");
    }
    const auto contacts = m_device.get_list_contacts();
    const auto bulk_elements = mesh.get_list_bulk_element();
    std::vector<contact_reservoir_cell> cells;
    for (std::size_t index = 0; index < contacts.size(); ++index) {
        const auto& name = contacts[index].get_contact_name();
        const auto* region = mesh.get_p_region(name);
        if (!region || !config.contact_voltages_V.contains(name)) {
            throw std::invalid_argument("Device reservoir contact requires a mesh region and Poisson voltage: " + name);
        }
        const auto& boundary = region->get_unique_vertices();
        for (const auto element_index : mesh.get_idx_bulk_elements_adjacent_to_contact_region(name)) {
            auto* element = bulk_elements.at(element_index).get();
            if (device.get_material_name_at_element(element) != material) continue;
            std::vector<mesh::vector3> face;
            for (const auto* vertex : element->get_vertices()) {
                if (boundary.contains(static_cast<unsigned int>(vertex->get_index()))) face.push_back(*vertex);
            }
            if (face.size() != 2) continue;
            const auto edge = face[1] - face[0];
            mesh::vector3 inward{-edge.y(), edge.x(), 0.0};
            if (inward.dot(element->get_barycenter() - face[0]) < 0.0) inward *= -1.0;
            constexpr double micron_to_cm = 1.0e-4;
            const double equilibrium =
                element->integrate_scalar("DopingConcentration") * config.effective_depth_um * micron_to_cm;
            if (!std::isfinite(equilibrium) || inward.norm_squared() == 0.0 ||
                (equilibrium > 0.0 && !electrons) || (equilibrium < 0.0 && !holes)) {
                throw std::invalid_argument("Invalid Device reservoir geometry, doping, or missing carrier bands at " + name);
            }
            cells.push_back({element, face[0], face[1], inward, index, equilibrium});
        }
    }
    if (cells.empty()) throw std::invalid_argument("Device contact reservoirs require collecting faces in the transport material");
    m_cells = std::move(cells);
}

void device_contact_reservoirs::update(double duration, std::size_t capacity, const injection_callback& inject) {
    const auto contacts = m_device.get_list_contacts();
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    for (const auto& cell : m_cells) {
        auto& element = *cell.element;
        const double correction = cell.equilibrium_charge * duration - (element.get_n_charge() - element.get_p_charge());
        // Match PBMC's equilibrium reservoir charge in the Poisson right-hand side.
        if (correction > 0.0) element.add_n_charge(correction);
        if (correction < 0.0) element.add_p_charge(-correction);
        if (!inject || cell.equilibrium_charge == 0.0 || correction == 0.0 ||
            (cell.equilibrium_charge > 0.0) != (correction > 0.0)) continue;

        const double exact_count = std::abs(correction) / duration / m_weight;
        const double whole_count = std::floor(exact_count);
        const auto count = whole_count >= static_cast<double>(capacity)
                               ? capacity
                               : static_cast<std::size_t>(whole_count) + (uniform(m_rng) < exact_count - whole_count);
        const auto type = correction > 0.0 ? particle_type::electron : particle_type::hole;
        for (std::size_t i = 0; i < count; ++i) {
            const auto surface = cell.face_start + uniform(m_rng) * (cell.face_end - cell.face_start);
            bool placed = false;
            for (double fraction = 1.0e-12; fraction < 1.0; fraction *= 10.0) {
                const auto position = surface + fraction * (element.get_barycenter() - surface);
                if (element.is_location_inside_element(position) &&
                    !contacts[cell.contact_index].point_in_contact_box(position)) {
                    inject(position, cell.inward, type, m_weight, cell.contact_index);
                    --capacity;
                    placed = true;
                    break;
                }
            }
            if (!placed) throw std::runtime_error("Could not place an Device reservoir particle inside its contact cell");
        }
    }
}

}  // namespace uepm::fbmc
