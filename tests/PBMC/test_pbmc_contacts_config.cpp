#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include <filesystem>
#include <fstream>
#include <string>

#include "pbmc_device_config.hpp"
#include "pbmc_self_consistent_device_simulation_base.hpp"

namespace {

std::filesystem::path write_contact_config(const std::string& contents) {
    const auto path = std::filesystem::temp_directory_path() / "ultimate_epm_pbmc_contacts.yaml";
    std::ofstream(path) << contents;
    return path;
}

}  // namespace

TEST_CASE("PBMC config enables event-driven scattering with a geometry substep") {
    const auto path = write_contact_config(R"(
input: {device_mesh: device.msh}
simulation: {frozen_field_mode: true, geometry_subsegment_time_s: 2.0e-16}
transport: {scattering_mode: event_driven}
contacts:
  voltages_V: {anode: 0.0, cathode: 0.0}
)");
    const auto config = uepm::PBMC::load_device_pbmc_config(path);
    CHECK(config.device_options.m_event_driven_scattering);
    CHECK(config.device_options.m_geometry_subsegment_time_s == 2.0e-16);
    CHECK_THROWS_AS(uepm::PBMC::load_device_pbmc_config(path, {"transport.scattering_mode=unknown"}),
                    std::invalid_argument);
    CHECK_THROWS_AS(uepm::PBMC::load_device_pbmc_config(path, {"transport.impurity_scattering=true"}),
                    std::invalid_argument);
}

TEST_CASE("PBMC config accepts named NMOS contacts and one Ramo electrode") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: nmos.msh
fbmc:
  bz_mesh: bands.msh
  electron_rates: electron_rates.csv
geometry_2d:
  effective_depth_um: 0.25
contacts:
  voltages_V:
    source: 0.0
    drain: 0.1
    body: 0.0
    gate: 1.2
  collecting:
    source: true
    drain: true
  ramo_electrode: drain
quench_circuit:
  enabled: false
output:
  export_time_steps: true
  export_frequency: 7
  contact_current_window_s: 2.0e-13
)");

    const auto  config   = uepm::PBMC::load_device_pbmc_config(path, {"contacts.voltages_V.drain=0.25"});
    const auto& contacts = config.self_consistent_options_2d.m_common.m_contact_voltages_V;

    CHECK(contacts.size() == 4);
    CHECK(contacts.at("drain") == doctest::Approx(0.25));
    CHECK(contacts.at("gate") == doctest::Approx(1.2));
    CHECK(config.self_consistent_options_2d.m_common.m_ramo_electrode == "drain");
    CHECK(config.collecting_contacts.size() == 2);
    CHECK(config.collecting_contacts[0] == "source");
    CHECK(config.collecting_contacts[1] == "drain");
    CHECK(config.device_options.m_contact_current_window_s == doctest::Approx(2.0e-13));
    CHECK(config.device_options.m_export_time_step);
    CHECK(config.device_options.m_frequency_export_trajectory == 7);
}

TEST_CASE("PBMC contact-current window must cover at least one Poisson batch") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: pn.msh
simulation:
  time_step_s: 1.0e-16
  poisson_frequency: 2
contacts:
  voltages_V:
    anode: 0.0
    cathode: 0.0
  collecting:
    anode: true
    cathode: true
  ramo_electrode: anode
output:
  contact_current_window_s: 1.0e-16
quench_circuit:
  enabled: false
)");

    CHECK_THROWS_WITH_AS(uepm::PBMC::load_device_pbmc_config(path),
                         "output.contact_current_window_s must be zero or span at least one complete Poisson batch.",
                         std::invalid_argument);
    CHECK_NOTHROW(uepm::PBMC::load_device_pbmc_config(path, {"output.contact_current_window_s=2.0e-16"}));
}

TEST_CASE("PBMC config accepts named PN contacts") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: pn.msh
contacts:
  voltages_V:
    anode: 2.0
    cathode: 0.0
  collecting:
    anode: true
    cathode: true
  ramo_electrode: anode
quench_circuit:
  enabled: false
)");

    const auto  config = uepm::PBMC::load_device_pbmc_config(path);
    const auto& common = config.self_consistent_options_2d.m_common;

    CHECK(common.m_contact_voltages_V.size() == 2);
    CHECK(common.m_contact_voltages_V.at("anode") == doctest::Approx(2.0));
    CHECK(common.m_ramo_electrode == "anode");
    CHECK(config.collecting_contacts.size() == 2);
    CHECK(config.collecting_contacts[0] == "anode");
    CHECK(config.collecting_contacts[1] == "cathode");
}

TEST_CASE("PBMC frozen field mode accepts a closed device without collecting contacts") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: pn.msh
simulation:
  frozen_field_mode: true
contacts:
  voltages_V:
    anode: 0.0
    cathode: 0.0
  collecting:
    anode: false
    cathode: false
  ramo_electrode: anode
quench_circuit:
  enabled: false
)");

    const auto config = uepm::PBMC::load_device_pbmc_config(path);
    CHECK(config.collecting_contacts.empty());
}

TEST_CASE("PBMC non-frozen mode still requires a collecting contact") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: pn.msh
contacts:
  voltages_V:
    anode: 0.0
    cathode: 0.0
  collecting:
    anode: false
    cathode: false
  ramo_electrode: anode
quench_circuit:
  enabled: false
)");

    CHECK_THROWS_WITH_AS(uepm::PBMC::load_device_pbmc_config(path),
                         "At least one contacts.collecting entry must be enabled.",
                         std::invalid_argument);
}

TEST_CASE("PBMC config selects nonlinear steady-state Poisson explicitly") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: pn.msh
poisson:
  mode: nonlinear_steady_state
  nonlinear:
    warmup_steps: 23
    max_iterations: 17
    relative_residual_tolerance: 2.0e-7
    potential_tolerance_V: 3.0e-6
    maximum_update_V: 0.04
    minimum_damping: 0.001
    armijo_coefficient: 2.0e-4
contacts:
  voltages_V:
    anode: 0.0
    cathode: 0.0
  collecting:
    anode: true
    cathode: true
  ramo_electrode: anode
quench_circuit:
  enabled: false
)");

    const auto config = uepm::PBMC::load_device_pbmc_config(path);
    CHECK(config.self_consistent_options_2d.m_common.m_nonlinear_steady_state_poisson);
    const auto& options = config.self_consistent_options_2d.m_common.m_nonlinear_poisson_options;
    CHECK(config.self_consistent_options_2d.m_common.m_nonlinear_poisson_warmup_steps == 23);
    CHECK(options.max_iterations == 17);
    CHECK(options.relative_residual_tolerance == doctest::Approx(2.0e-7));
    CHECK(options.potential_tolerance_V == doctest::Approx(3.0e-6));
    CHECK(options.maximum_update_V == doctest::Approx(0.04));
    CHECK(options.minimum_damping == doctest::Approx(0.001));
    CHECK(options.armijo_coefficient == doctest::Approx(2.0e-4));
}

TEST_CASE("PBMC config keeps linear transient Poisson as the default") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: pn.msh
contacts:
  voltages_V:
    anode: 0.0
    cathode: 0.0
  collecting:
    anode: true
    cathode: true
  ramo_electrode: anode
quench_circuit:
  enabled: false
)");

    const auto config = uepm::PBMC::load_device_pbmc_config(path);
    CHECK_FALSE(config.self_consistent_options_2d.m_common.m_nonlinear_steady_state_poisson);
    CHECK(config.device_options.m_boundary_reflection_model == uepm::mesh::boundary_reflection_model::specular);
    CHECK(config.self_consistent_options_2d.m_common.m_contact_injection_distribution ==
          uepm::PBMC::contact_injection_distribution::velocity_weighted_maxwellian);
}

TEST_CASE("PBMC config enables shared frozen zero-field mode") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: pn.msh
simulation:
  frozen_field_mode: true
contacts:
  voltages_V:
    anode: 0.0
    cathode: 0.0
  collecting:
    anode: true
    cathode: true
  ramo_electrode: anode
quench_circuit:
  enabled: false
)");

    const auto config = uepm::PBMC::load_device_pbmc_config(path);
    CHECK(config.self_consistent_options_2d.m_common.m_frozen_field_mode);
    CHECK(config.self_consistent_options_3d.m_common.m_frozen_field_mode);
}

TEST_CASE("PBMC config parses scheduled contact voltage events") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: nmos.msh
contacts:
  voltages_V:
    source: 0.0
    drain: 0.0
    gate: 0.0
  collecting:
    source: true
    drain: true
  ramo_electrode: drain
quench_circuit:
  enabled: false
contact_voltage_schedule:
  enabled: true
  events:
    - time_s: 5.0e-12
      voltages_V:
        drain: 0.5
    - time_s: 2.0e-12
      voltages_V:
        gate: 1.0
)");

    const auto  config   = uepm::PBMC::load_device_pbmc_config(path);
    const auto& schedule = config.self_consistent_options_2d.m_common.m_contact_voltage_schedule;

    REQUIRE(schedule.size() == 2);
    CHECK(schedule[0].m_time_s == doctest::Approx(2.0e-12));
    CHECK(schedule[0].m_contact_voltages_V.at("gate") == doctest::Approx(1.0));
    CHECK(schedule[1].m_time_s == doctest::Approx(5.0e-12));
    CHECK(schedule[1].m_contact_voltages_V.at("drain") == doctest::Approx(0.5));
}

TEST_CASE("PBMC config rejects scheduled voltage for unknown contact") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: nmos.msh
contacts:
  voltages_V:
    source: 0.0
    drain: 0.0
  collecting:
    source: true
    drain: true
  ramo_electrode: drain
quench_circuit:
  enabled: false
contact_voltage_schedule:
  enabled: true
  events:
    - time_s: 2.0e-12
      voltages_V:
        gate: 1.0
)");

    CHECK_THROWS_WITH_AS(uepm::PBMC::load_device_pbmc_config(path),
                         "Scheduled contact-voltage event references unknown contact 'gate'.",
                         std::invalid_argument);
}

TEST_CASE("PBMC nonlinear steady-state mode rejects scheduled voltage events") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: nmos.msh
poisson:
  mode: nonlinear_steady_state
contacts:
  voltages_V:
    source: 0.0
    gate: 0.0
  collecting:
    source: true
  ramo_electrode: source
quench_circuit:
  enabled: false
contact_voltage_schedule:
  enabled: true
  events:
    - time_s: 2.0e-12
      voltages_V:
        gate: 1.0
)");

    CHECK_THROWS_WITH_AS(uepm::PBMC::load_device_pbmc_config(path),
                         "Scheduled contact-voltage events are incompatible with nonlinear_steady_state Poisson; use "
                         "separate stationary bias points instead.",
                         std::invalid_argument);
}

TEST_CASE("PBMC config parses boundary reflection model") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: pn.msh
transport:
  boundary_reflection: specular
contacts:
  voltages_V:
    anode: 2.0
    cathode: 0.0
  collecting:
    anode: true
    cathode: true
  ramo_electrode: anode
quench_circuit:
  enabled: false
)");

    const auto config = uepm::PBMC::load_device_pbmc_config(path);
    CHECK(config.device_options.m_boundary_reflection_model == uepm::mesh::boundary_reflection_model::specular);
}

TEST_CASE("PBMC config selects velocity-weighted Maxwellian contact injection") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: pn.msh
particles:
  contact_injection_distribution: velocity_weighted_maxwellian
contacts:
  voltages_V:
    anode: 0.0
    cathode: 0.0
  collecting:
    anode: true
    cathode: true
  ramo_electrode: anode
quench_circuit:
  enabled: false
)");

    const auto config = uepm::PBMC::load_device_pbmc_config(path);
    CHECK(config.self_consistent_options_2d.m_common.m_contact_injection_distribution ==
          uepm::PBMC::contact_injection_distribution::velocity_weighted_maxwellian);
}

TEST_CASE("PBMC config rejects an unknown contact injection distribution") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: pn.msh
particles:
  contact_injection_distribution: unknown
contacts:
  voltages_V:
    anode: 0.0
    cathode: 0.0
  collecting:
    anode: true
    cathode: true
  ramo_electrode: anode
quench_circuit:
  enabled: false
)");

    CHECK_THROWS_WITH_AS(
        uepm::PBMC::load_device_pbmc_config(path),
        "particles.contact_injection_distribution must be either maxwellian or velocity_weighted_maxwellian.",
        std::invalid_argument);
}

TEST_CASE("PBMC config rejects an unknown Ramo electrode") {
    const auto path = write_contact_config(R"(
input:
  device_mesh: device.msh
contacts:
  voltages_V:
    source: 0.0
    drain: 0.1
  collecting:
    source: true
    drain: true
  ramo_electrode: gate
quench_circuit:
  enabled: false
)");

    CHECK_THROWS_WITH_AS(uepm::PBMC::load_device_pbmc_config(path),
                         "Ramo electrode 'gate' is not present in the contact voltage map.",
                         std::invalid_argument);
}

TEST_CASE("PBMC silicon intrinsic concentration follows temperature") {
    CHECK(uepm::PBMC::silicon_intrinsic_concentration_cm_3(300.0) == doctest::Approx(1.0e10));
    CHECK(uepm::PBMC::silicon_intrinsic_concentration_cm_3(350.0) >
          uepm::PBMC::silicon_intrinsic_concentration_cm_3(300.0));
    CHECK(uepm::PBMC::silicon_intrinsic_concentration_cm_3(250.0) <
          uepm::PBMC::silicon_intrinsic_concentration_cm_3(300.0));
    CHECK_THROWS_AS(uepm::PBMC::silicon_intrinsic_concentration_cm_3(0.0), std::invalid_argument);
}
