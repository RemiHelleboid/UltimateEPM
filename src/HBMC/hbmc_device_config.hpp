#pragma once

#include "device_result.hpp"

namespace YAML { class Node; }

#include <optional>

#include "fbmc_device_runner.hpp"

namespace uepm::hbmc {

struct hbmc_region {
    mesh::vector3 minimum_um{};
    mesh::vector3 maximum_um{};
    bool contains(const mesh::vector3& position_um) const;
};

struct hbmc_device_config {
    fbmc::fbmc_device_run_config device;
    hbmc_region fbmc_region;
    std::string pbmc_parameters = "default";
    std::optional<double> initial_energy_eV;
    std::optional<mesh::vector3> initial_direction;

    void validate() const;
};

hbmc_device_config parse_hbmc_device_config(const YAML::Node& config);
hbmc_device_config load_hbmc_device_config(const std::filesystem::path& filename);
device_io::RunResult run_hbmc_device(const hbmc_device_config& config, device_io::RunOutputs outputs = {});

}  // namespace uepm::hbmc
