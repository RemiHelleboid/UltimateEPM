#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN

#include <doctest/doctest.h>

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

#include "device.hpp"
#include "device_trajectories.hpp"
#include "device_pbmc_simulation.hpp"
#include "element2d.hpp"
#include "pbmc_device_history.hpp"
#include "msh_file.hpp"
#include "vertex.hpp"

namespace {

class contact_flow_harness : public uepm::PBMC::device_pbmc_simulation {
 public:
    using device_pbmc_simulation::device_pbmc_simulation;
    using device_pbmc_simulation::write_pbmc_particles;

    const auto& particles() const { return m_list_particles; }

    void direct_first_carrier(const uepm::mesh::vector3& direction) {
        auto& particle = *m_list_particles.front();
        transport_for(particle.type()).set_particle_velocity_direction_preserving_energy(particle, direction);
    }

    void use_constant_weighting_field_per_cm(const uepm::mesh::vector3& weighting_field_per_cm) {
        m_state.m_use_constant_RamoUnitaryElectricField = true;
        m_state.m_RamoUnitaryElectricField_Vm_per_cm    = weighting_field_per_cm;
    }

    void collect(const uepm::PBMC::pbmc_particle& particle, std::size_t contact_index) {
        record_contact_collection(particle, contact_index);
    }

    void reset_step() { reset_step_contact_flow(); }
    void inject(uepm::PBMC::particle_type type, double weight, std::size_t contact_index) {
        record_contact_injection(type, weight, contact_index);
    }

    void process_crossing(const uepm::mesh::vector3& previous,
                          const uepm::mesh::vector3& current,
                          uepm::PBMC::particle_type  type,
                          double                     weight,
                          uepm::mesh::element*       containing_element) {
        auto particle                       = std::make_unique<uepm::PBMC::pbmc_particle>(0, type, weight);
        particle->state().previous_position = previous;
        particle->set_position(current);
        particle->set_containing_element(containing_element);
        m_list_particles.push_back(std::move(particle));
        update_element_and_check_boundary();
        remove_collected_particles();
    }
};

TEST_CASE("PBMC Ramo current converts the weighting field from inverse centimeters to inverse meters") {
    uepm::mesh::mesh mesh;
    mesh.set_dimension(2);
    uepm::device::device device{&mesh};

    uepm::PBMC::options_device_PBMC options;
    options.m_time_step = 1.0e-16;
    contact_flow_harness simulation{device, options, 3};
    simulation.use_constant_weighting_field_per_cm({2.0, 0.0, 0.0});

    uepm::PBMC::pbmc_particle electron{0, uepm::PBMC::particle_type::electron, 3.0};
    electron.state().velocity = {4.0, 0.0, 0.0};

    constexpr double elementary_charge_C = 1.602176634e-19;
    const double expected_current_A = -3.0 * elementary_charge_C * 4.0 * 2.0 * 100.0;
    CHECK(simulation.compute_ramo_current_for_particle(electron) == doctest::Approx(expected_current_A));
}

TEST_CASE("device reports the first named contact crossed by a particle segment") {
    uepm::mesh::mesh     mesh;
    uepm::device::device device{&mesh};
    device.add_contact("far", {2.0, -1.0, -1.0}, {2.1, 1.0, 1.0});
    device.add_contact("near", {1.0, -1.0, -1.0}, {1.1, 1.0, 1.0});

    const auto crossing = device.find_first_contact_crossing({0.0, 0.0, 0.0}, {3.0, 0.0, 0.0});

    REQUIRE(crossing.has_value());
    CHECK(crossing->contact_name == "near");
    CHECK(crossing->contact_index == 1);
    CHECK(crossing->segment_fraction == doctest::Approx(1.0 / 3.0));
}

TEST_CASE("PBMC collected-contact current uses signed weighted particle charge per timestep") {
    uepm::mesh::mesh mesh;
    mesh.set_dimension(2);
    uepm::device::device device{&mesh};
    device.add_contact("source", {-1.0, -1.0, -1.0}, {-0.9, 1.0, 1.0});
    device.add_contact("drain", {0.9, -1.0, -1.0}, {1.0, 1.0, 1.0});

    uepm::PBMC::options_device_PBMC options;
    options.m_time_step = 1.0e-16;
    contact_flow_harness simulation{device, options, 3};

    uepm::PBMC::pbmc_particle electron{0, uepm::PBMC::particle_type::electron, 4.0};
    uepm::PBMC::pbmc_particle hole{1, uepm::PBMC::particle_type::hole, 1.5};
    simulation.collect(electron, 1);
    simulation.collect(hole, 1);

    constexpr double elementary_charge_C = 1.602176634e-19;
    const auto       electron_currents   = simulation.collected_contact_electron_currents_A();
    const auto       hole_currents       = simulation.collected_contact_hole_currents_A();
    const auto       total_currents      = simulation.collected_contact_total_currents_A();
    const auto&      cumulative_charges  = simulation.cumulative_collected_contact_charges_C();

    REQUIRE(electron_currents.size() == 2);
    CHECK(electron_currents[0] == 0.0);
    CHECK(electron_currents[1] == doctest::Approx(-4.0 * elementary_charge_C / options.m_time_step));
    CHECK(hole_currents[1] == doctest::Approx(1.5 * elementary_charge_C / options.m_time_step));
    CHECK(total_currents[1] == doctest::Approx(-2.5 * elementary_charge_C / options.m_time_step));
    CHECK(cumulative_charges[1] == doctest::Approx(-2.5 * elementary_charge_C));

    simulation.inject(uepm::PBMC::particle_type::electron, 1.0, 1);
    CHECK(simulation.injected_contact_currents_A()[1] == doctest::Approx(-elementary_charge_C / options.m_time_step));
    CHECK(simulation.net_contact_currents_A()[1] == doctest::Approx(-1.5 * elementary_charge_C / options.m_time_step));
    CHECK(simulation.cumulative_net_contact_charges_C()[1] == doctest::Approx(-1.5 * elementary_charge_C));

    simulation.reset_step();
    CHECK(simulation.collected_contact_total_currents_A()[1] == 0.0);
    CHECK(simulation.cumulative_collected_contact_charges_C()[1] == doctest::Approx(-2.5 * elementary_charge_C));
}

TEST_CASE("PBMC transport attributes a segment crossing to its contact before removing the particle") {
    uepm::mesh::mesh mesh;
    mesh.set_dimension(2);
    uepm::device::device device{&mesh};
    device.add_contact("drain", {0.9, -1.0, -1.0}, {1.0, 1.0, 1.0});

    uepm::PBMC::options_device_PBMC options;
    options.m_time_step = 5.0e-17;
    contact_flow_harness simulation{device, options, 9};

    uepm::mesh::vertex    v0{0, 0.0, 0.0, 0.0};
    uepm::mesh::vertex    v1{1, 0.5, 0.0, 0.0};
    uepm::mesh::vertex    v2{2, 0.0, 0.5, 0.0};
    uepm::mesh::element2d element{&v0, &v1, &v2};

    simulation.process_crossing({0.1, 0.1, 0.0}, {1.2, 0.1, 0.0}, uepm::PBMC::particle_type::electron, 2.0, &element);

    constexpr double elementary_charge_C = 1.602176634e-19;
    CHECK(simulation.get_number_electrons() == 0);
    CHECK(simulation.collected_contact_total_currents_A()[0] ==
          doctest::Approx(-2.0 * elementary_charge_C / options.m_time_step));
}

TEST_CASE("PBMC trajectory events match the physical collision count") {
    uepm::file::msh_file input(std::string(PROJECT_SRC_DIR) + "/examples/PBMC/PN/pn_2d.msh");
    input.read_mesh();
    uepm::device::device device{input.get_p_mesh()};
    for (bool event_driven : {false, true}) {
        uepm::PBMC::options_device_PBMC options;
        options.m_event_driven_scattering = event_driven;
        options.m_activate_impact_ionization = false;
        options.m_time_step = 1.0e-16;
        options.m_nb_threads = 2;
        contact_flow_harness simulation(device, options, {0.25, 0.125, 0.0}, 128, 0, 3);
        uepm::device_io::TrajectoryWriter writer(event_driven ? "flight_events" : "fixed_events");
        simulation.set_outputs({.trajectories = &writer, .results = {}});
        const auto enumerate = [&](auto& sink) { simulation.write_pbmc_particles(sink); };
        writer.sample(0, 0, enumerate);
        for (std::size_t step = 1; step <= 20; ++step) {
            simulation.advance_particles_one_time_step();
            writer.sample(step, step * options.m_time_step, enumerate);
        }
        writer.finish();
        REQUIRE(simulation.particles().size() == 128);
        std::size_t collisions = 0;
        for (const auto& particle : simulation.particles()) {
            collisions += particle->history().total_scattering_event_count();
        }
        CHECK(writer.events() == 128 + collisions);
    }
}

TEST_CASE("Event-driven PBMC processes multiple collisions and synchronizes survivors") {
    uepm::file::msh_file input(std::string(PROJECT_SRC_DIR) + "/examples/PBMC/PN/pn_2d.msh");
    input.read_mesh();
    uepm::device::device device{input.get_p_mesh()};
    uepm::PBMC::options_device_PBMC options;
    options.m_time_step = 2.0e-13;
    options.m_activate_impact_ionization = false;
    options.m_nb_threads = 2;
    CHECK_THROWS_AS(contact_flow_harness(device, options, 3), std::invalid_argument);

    options.m_event_driven_scattering = true;
    options.m_geometry_subsegment_time_s = 2.0e-15;
    contact_flow_harness simulation(device, options, {0.25, 0.125, 0.0}, 128, 16, 3);
    simulation.advance_particles_one_time_step();
    REQUIRE(simulation.particles().size() == 144);
    bool multiple_collisions = false;
    for (const auto& particle : simulation.particles()) {
        CHECK(particle->state().time == options.m_time_step);
        CHECK(particle->state().position.z() == 0.0);
        multiple_collisions |= particle->history().total_scattering_event_count() > 1;
    }
    CHECK(multiple_collisions);
}

TEST_CASE("Event-driven PBMC collects a carrier during a free flight") {
    uepm::file::msh_file input(std::string(PROJECT_SRC_DIR) + "/examples/PBMC/PN/pn_2d.msh");
    input.read_mesh();
    uepm::device::device device{input.get_p_mesh()};
    device.add_contact("anode", {0.5, 0.0, -0.01}, {0.6, 0.25, 0.01});
    uepm::PBMC::options_device_PBMC options;
    options.m_event_driven_scattering = true;
    options.m_activate_impact_ionization = false;
    options.m_time_step = 1.0e-14;
    contact_flow_harness simulation(device, options, 3);
    simulation.add_particle_at_position({0.499999, 0.125, 0.0}, uepm::PBMC::particle_type::electron, 2.0);
    REQUIRE(simulation.particles().size() == 1);
    simulation.direct_first_carrier({1.0, 0.0, 0.0});
    simulation.advance_particles_one_time_step();
    CHECK(simulation.particles().empty());
    CHECK(simulation.collected_contact_total_currents_A().at(0) ==
          doctest::Approx(-2.0 * 1.602176634e-19 / options.m_time_step).scale(0.0));
}

TEST_CASE("PBMC device scattering modes agree with a fine fixed-step reference") {
    uepm::file::msh_file input(std::string(PROJECT_SRC_DIR) + "/examples/PBMC/PN/pn_2d.msh");
    input.read_mesh();
    auto* mesh = input.get_p_mesh();
    for (std::size_t i = 0; i < mesh->get_nb_vertices(); ++i) {
        mesh->get_p_vertex(i)->set_electric_field({-1.0e4, 0.0, 0.0});
    }
    uepm::device::device device{mesh};
    constexpr double duration_s = 1.0e-13;
    constexpr std::size_t carriers = 1024;
    constexpr double start_x_um = 0.25;
    const auto run = [&](bool event_driven, double dt_s) {
        uepm::PBMC::options_device_PBMC options;
        options.m_event_driven_scattering = event_driven;
        options.m_activate_impact_ionization = false;
        options.m_time_step = dt_s;
        options.m_geometry_subsegment_time_s = 5.0e-16;
        contact_flow_harness simulation(device, options, {start_x_um, 0.125, 0.0}, carriers, 0, 42);
        simulation.use_constant_weighting_field_per_cm({1.0, 0.0, 0.0});
        for (auto steps = std::llround(duration_s / dt_s); steps > 0; --steps) {
            simulation.advance_particles_one_time_step();
        }
        REQUIRE(simulation.particles().size() == carriers);
        double displacement_um = 0.0;
        std::size_t collisions = 0;
        for (const auto& particle : simulation.particles()) {
            displacement_um += particle->state().position.x() - start_x_um;
            collisions += particle->history().total_scattering_event_count();
        }
        return std::array<double, 3>{
            displacement_um * 1.0e-6 / (duration_s * carriers),
            static_cast<double>(collisions) / carriers,
            simulation.compute_ramo_current().first};
    };
    const auto fixed = run(false, 1.0e-16);
    const auto event = run(true, 1.0e-14);
    INFO("Fixed-step / event-driven drift (m/s): ", fixed[0], " / ", event[0],
         ", collisions/carrier: ", fixed[1], " / ", event[1], ", Ramo current (A): ", fixed[2], " / ", event[2]);
    CHECK(fixed[0] > 0.0);
    CHECK(event[0] == doctest::Approx(fixed[0]).scale(0.0).epsilon(0.20));
    CHECK(event[1] == doctest::Approx(fixed[1]).scale(0.0).epsilon(0.15));
    CHECK(event[2] == doctest::Approx(fixed[2]).scale(0.0).epsilon(0.25));
}

TEST_CASE("PBMC history retains named contact-flow current and cumulative charge") {
    uepm::PBMC::history_device_PBMC history;
    history.set_contact_flow_names({"drain"});
    history.add_data_to_history(1.0,
                                1,
                                0,
                                0.1,
                                0.0,
                                0.1,
                                0,
                                0.0,
                                0.0,
                                0.0,
                                0.0,
                                0.0,
                                0.0,
                                1.0,
                                0.0,
                                0.0,
                                0.0,
                                0.0,
                                0.0,
                                0.0,
                                {},
                                {-2.0},
                                {0.5},
                                {-1.5},
                                {-3.0e-19},
                                {-0.5},
                                {-1.0},
                                {-1.0e-19},
                                {-2.0e-19});

    CHECK(history.m_list_collected_current_electron_A.back().at(0) == -2.0);
    CHECK(history.m_list_collected_current_hole_A.back().at(0) == 0.5);
    CHECK(history.m_list_cumulative_collected_charge_C.back().at(0) == -3.0e-19);
    CHECK(history.m_list_cumulative_net_contact_charge_C.back().at(0) == -2.0e-19);
}

TEST_CASE("PBMC history averages every contact-current component over one trailing window") {
    uepm::PBMC::history_device_PBMC history;
    history.set_contact_flow_names({"drain"});
    history.set_contact_current_window_s(2.0);

    const auto add_contact_sample = [&](double time_s,
                                        double collected_electron_A,
                                        double collected_hole_A,
                                        double injected_A,
                                        double cumulative_collected_C,
                                        double cumulative_injected_C) {
        history.add_data_to_history(time_s,
                                    1,
                                    0,
                                    0.1,
                                    0.0,
                                    0.1,
                                    0,
                                    0.0,
                                    0.0,
                                    0.0,
                                    0.0,
                                    0.0,
                                    0.0,
                                    1.0,
                                    0.0,
                                    0.0,
                                    0.0,
                                    0.0,
                                    0.0,
                                    0.0,
                                    {},
                                    {collected_electron_A},
                                    {collected_hole_A},
                                    {collected_electron_A + collected_hole_A},
                                    {cumulative_collected_C},
                                    {injected_A},
                                    {collected_electron_A + collected_hole_A - injected_A},
                                    {cumulative_injected_C},
                                    {cumulative_collected_C - cumulative_injected_C});
    };

    add_contact_sample(1.0, 2.0, 1.0, 0.5, 3.0, 0.5);
    add_contact_sample(2.0, 0.0, 0.0, 0.0, 3.0, 0.5);

    CHECK(history.m_list_collected_current_electron_A.back()[0] == doctest::Approx(1.0));
    CHECK(history.m_list_collected_current_hole_A.back()[0] == doctest::Approx(0.5));
    CHECK(history.m_list_collected_current_A.back()[0] == doctest::Approx(1.5));
    CHECK(history.m_list_injected_current_A.back()[0] == doctest::Approx(0.25));
    CHECK(history.m_list_net_contact_current_A.back()[0] == doctest::Approx(1.25));

    add_contact_sample(3.0, 4.0, 0.0, 1.0, 7.0, 1.5);

    CHECK(history.m_list_collected_current_electron_A.back()[0] == doctest::Approx(2.0));
    CHECK(history.m_list_collected_current_hole_A.back()[0] == doctest::Approx(0.0));
    CHECK(history.m_list_collected_current_A.back()[0] == doctest::Approx(2.0));
    CHECK(history.m_list_injected_current_A.back()[0] == doctest::Approx(0.5));
    CHECK(history.m_list_net_contact_current_A.back()[0] == doctest::Approx(1.5));
    CHECK(history.m_list_cumulative_collected_charge_C.back()[0] == doctest::Approx(7.0));
    CHECK(history.m_list_cumulative_injected_charge_C.back()[0] == doctest::Approx(1.5));
    CHECK(history.m_list_cumulative_net_contact_charge_C.back()[0] == doctest::Approx(5.5));
}

}  // namespace
