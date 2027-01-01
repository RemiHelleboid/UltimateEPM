#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN

#include <doctest/doctest.h>

#include <filesystem>
#include <fstream>
#include <string>

#include "mmmc_device_config.hpp"

namespace {

std::filesystem::path write_mmmc_config(const std::string& contents) {
    const auto path = std::filesystem::temp_directory_path() / "ultimate_epm_mmmc_config.yaml";
    std::ofstream(path) << contents;
    return path;
}

constexpr auto minimal_mmmc_config = R"(
input:
  device_mesh: device.msh
poisson:
  enabled: false
contacts:
  voltages_V:
    anode: 0.0
  collecting:
    anode: true
  ramo_electrode: anode
mmmc:
  box_method: PBMC
  transport_bbox_um:
    x_min: 0.0
    x_max: 1.0
    y_min: 0.0
    y_max: 1.0
    z_min: 0.0
    z_max: 0.0
)";

}  // namespace

TEST_CASE("MMMC config enables frozen zero-field mode") {
    const auto config = uepm::MMMC::load_device_mmmc_config(write_mmmc_config(minimal_mmmc_config));

    CHECK(config.self_consistent_options_2d.m_common.m_frozen_field_mode);
}

TEST_CASE("MMMC frozen field mode accepts a closed device without collecting contacts") {
    const auto path = write_mmmc_config(R"(
input:
  device_mesh: device.msh
poisson:
  enabled: false
contacts:
  voltages_V:
    anode: 0.0
    cathode: 0.0
  collecting:
    anode: false
    cathode: false
  ramo_electrode: anode
mmmc:
  box_method: PBMC
  transport_bbox_um:
    x_min: 0.0
    x_max: 1.0
    y_min: 0.0
    y_max: 1.0
    z_min: 0.0
    z_max: 0.0
)");

    const auto config = uepm::MMMC::load_device_mmmc_config(path);
    CHECK(config.collecting_contacts.empty());
}

TEST_CASE("MMMC command-line override controls frozen zero-field mode") {
    const auto config = uepm::MMMC::load_device_mmmc_config(write_mmmc_config(minimal_mmmc_config),
                                                            {"poisson.enabled=true"});

    CHECK_FALSE(config.self_consistent_options_2d.m_common.m_frozen_field_mode);
}

TEST_CASE("MMMC rejects retired aliases") {
    const auto path = write_mmmc_config(minimal_mmmc_config);
    CHECK_THROWS_AS(uepm::MMMC::load_device_mmmc_config(path, {"mmmc.frozen_field_mode=false"}), std::invalid_argument);
    CHECK_THROWS_AS(uepm::MMMC::load_device_mmmc_config(path, {"mmmc.pbmc_bbox_um.x_min=1"}), std::invalid_argument);
}

TEST_CASE("MMMC config selects ADMC inside the generalized transport box") {
    const auto path = write_mmmc_config(R"(
input:
  device_mesh: device.msh
contacts:
  voltages_V:
    anode: 0.0
  collecting:
    anode: true
  ramo_electrode: anode
mmmc:
  box_method: ADMC
  transport_bbox_um:
    x_min: 1.0
    x_max: 2.0
    y_min: 3.0
    y_max: 4.0
    z_min: 0.0
    z_max: 0.0
)");

    const auto  config = uepm::MMMC::load_device_mmmc_config(path);
    const auto& policy = config.self_consistent_options_2d.m_policy;
    CHECK(policy.m_inside_method == uepm::MMMC::transport_method::admc);
    CHECK(policy.method_for_position({1.5, 3.5, 0.0}) == uepm::MMMC::transport_method::admc);
    CHECK(policy.method_for_position({0.0, 0.0, 0.0}) == uepm::MMMC::transport_method::pbmc);
}

TEST_CASE("MMMC transport box selects PBMC inside") {
    const auto  config = uepm::MMMC::load_device_mmmc_config(write_mmmc_config(minimal_mmmc_config));
    const auto& policy = config.self_consistent_options_2d.m_policy;

    CHECK(policy.m_inside_method == uepm::MMMC::transport_method::pbmc);
    CHECK(policy.method_for_position({0.5, 0.5, 0.0}) == uepm::MMMC::transport_method::pbmc);
}

TEST_CASE("MMMC config loads and overrides directional crossing acceptances") {
    const auto path = write_mmmc_config(R"(
input:
  device_mesh: device.msh
poisson:
  enabled: false
contacts:
  voltages_V:
    anode: 0.0
  collecting:
    anode: true
  ramo_electrode: anode
mmmc:
  box_method: PBMC
  transport_bbox_um:
    x_min: 0.0
    x_max: 1.0
    y_min: 0.0
    y_max: 1.0
    z_min: 0.0
    z_max: 0.0
  bbox_buffer_width_um: 0.1
  crossing_acceptance:
    mode: manual
    pbmc_to_admc: 0.75
    admc_to_pbmc: 0.25
)");

    const auto config = uepm::MMMC::load_device_mmmc_config(
        path,
        {"mmmc.crossing_acceptance.mode=equilibrium_flux",
         "mmmc.crossing_acceptance.pbmc_to_admc=0.5",
         "mmmc.crossing_acceptance.admc_to_pbmc=0.125"});
    const auto& policy = config.self_consistent_options_2d.m_policy;
    CHECK(policy.m_crossing_acceptance_model == uepm::MMMC::crossing_acceptance_model::equilibrium_flux);
    CHECK(policy.m_pbmc_to_admc_acceptance == doctest::Approx(0.5));
    CHECK(policy.m_admc_to_pbmc_acceptance == doctest::Approx(0.125));
}

TEST_CASE("MMMC frozen field mode rejects field-changing voltage schedules") {
    auto options                          = uepm::MMMC::options_self_consistent_device_MMMC_2d{};
    options.m_common.m_frozen_field_mode  = true;
    options.m_common.m_contact_voltages_V = {{"anode", 0.0}};
    options.m_common.m_ramo_electrode     = "anode";
    options.m_common.m_contact_voltage_schedule.push_back({1.0e-12, {{"anode", 1.0}}});
    options.m_policy.m_transport_region_um = uepm::mesh::bbox{0.0, 1.0, 0.0, 1.0, 0.0, 0.0};

    CHECK_THROWS_WITH_AS(options.validate(),
                         "Frozen field mode is incompatible with scheduled contact voltages.",
                         std::invalid_argument);
}
