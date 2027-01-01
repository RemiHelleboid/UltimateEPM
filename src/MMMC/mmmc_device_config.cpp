/**
 * @file mmmc_device_config.cpp
 * @author remzerrr (remi.helleboid@gmail.com)
 * @brief
 * @version 0.1
 * @date 2026-07-10
 *
 * @copyright Copyright (c) 2026
 *
 */

#include "mmmc_device_config.hpp"

#include <fmt/core.h>

#include <filesystem>
#include <stdexcept>

#include "device_config.hpp"
#include "pbmc_device_config.hpp"

namespace uepm::MMMC {
namespace {

double yaml_value_or(const YAML::Node& node, const char* key, double fallback) {
    return node && node[key] ? node[key].as<double>() : fallback;
}

transport_method parse_box_method(const YAML::Node& mmmc_node) {
    const std::string method =
        mmmc_node && mmmc_node["box_method"] ? mmmc_node["box_method"].as<std::string>() : "PBMC";
    if (method == "PBMC" || method == "pbmc") {
        return transport_method::pbmc;
    }
    if (method == "ADMC" || method == "admc") {
        return transport_method::admc;
    }
    throw std::invalid_argument("mmmc.box_method must be 'PBMC' or 'ADMC'.");
}

crossing_acceptance_model parse_crossing_acceptance_model(const YAML::Node& crossing_acceptance) {
    const std::string model =
        crossing_acceptance && crossing_acceptance["mode"] ? crossing_acceptance["mode"].as<std::string>() : "manual";
    if (model == "manual") {
        return crossing_acceptance_model::manual;
    }
    if (model == "equilibrium_flux" || model == "automatic_flux") {
        return crossing_acceptance_model::equilibrium_flux;
    }
    throw std::invalid_argument("mmmc.crossing_acceptance.mode must be 'manual' or 'equilibrium_flux'.");
}

bbox_transport_policy parse_policy(const YAML::Node& config) {
    const auto mmmc_node = config["mmmc"];
    const auto bbox_node = mmmc_node["transport_bbox_um"];
    if (!bbox_node) {
        throw std::invalid_argument("MMMC configuration requires mmmc.transport_bbox_um.");
    }
    bbox_transport_policy policy;
    policy.m_transport_region_um       = mesh::bbox{yaml_value_or(bbox_node, "x_min", 0.0),
                                              yaml_value_or(bbox_node, "x_max", 0.0),
                                              yaml_value_or(bbox_node, "y_min", 0.0),
                                              yaml_value_or(bbox_node, "y_max", 0.0),
                                              yaml_value_or(bbox_node, "z_min", 0.0),
                                              yaml_value_or(bbox_node, "z_max", 0.0)};
    policy.m_buffer_width_um           = yaml_value_or(mmmc_node, "bbox_buffer_width_um", 0.0);
    policy.m_inside_method             = parse_box_method(mmmc_node);
    const auto crossing_acceptance     = mmmc_node["crossing_acceptance"];
    policy.m_pbmc_to_admc_acceptance   = yaml_value_or(crossing_acceptance, "pbmc_to_admc", 1.0);
    policy.m_admc_to_pbmc_acceptance   = yaml_value_or(crossing_acceptance, "admc_to_pbmc", 1.0);
    policy.m_crossing_acceptance_model = parse_crossing_acceptance_model(crossing_acceptance);
    policy.validate();
    return policy;
}

}  // namespace

self_consistent_device_mmmc_run_config load_device_mmmc_config(const std::filesystem::path&    config_file,
                                                               const std::vector<std::string>& overrides) {
    return parse_mmmc_device_config(device_io::read_config(device_io::Method::MMMC, config_file, overrides));
}

self_consistent_device_mmmc_run_config parse_mmmc_device_config(const YAML::Node& raw_config) {
    auto                                   pbmc_config = PBMC::parse_pbmc_device_config(raw_config);
    self_consistent_device_mmmc_run_config result;
    result.mesh_file       = pbmc_config.mesh_file;
    result.material_root   = pbmc_config.material_root;
    result.material_symbol = pbmc_config.material_symbol;
    result.output_dir      = pbmc_config.output_dir;
    result.simulation_name =
        pbmc_config.simulation_name == "self_consistent_PBMC" ? "self_consistent_MMMC" : pbmc_config.simulation_name;
    result.collecting_contacts    = pbmc_config.collecting_contacts;
    result.starting_position      = pbmc_config.starting_position;
    result.number_electrons_start = pbmc_config.number_electrons_start;
    result.number_holes_start     = pbmc_config.number_holes_start;
    result.seed_random_generator  = pbmc_config.seed_random_generator;
    result.device_options.m_pbmc  = pbmc_config.device_options;
    result.device_options.synchronize_from_pbmc();
    result.self_consistent_options_2d.m_common = pbmc_config.self_consistent_options_2d.m_common;
    result.self_consistent_options_2d.m_effective_depth_um =
        pbmc_config.self_consistent_options_2d.m_effective_depth_um;
    result.self_consistent_options_2d.m_policy = parse_policy(raw_config);
    result.device_options.validate();
    result.self_consistent_options_2d.validate();
    return result;
}

void write_basic_device_mmmc_config(const std::filesystem::path& config_file) {
    device_io::write_template(device_io::Method::MMMC, config_file);
}

}  // namespace uepm::MMMC
