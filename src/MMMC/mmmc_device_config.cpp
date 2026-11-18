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
#include <yaml-cpp/yaml.h>

#include <filesystem>
#include <fstream>
#include <stdexcept>

#include "pbmc_device_config.hpp"

namespace uepm::MMMC {
namespace {

double yaml_value_or(const YAML::Node& node, const char* key, double fallback) {
    return node && node[key] ? node[key].as<double>() : fallback;
}

bool yaml_value_or(const YAML::Node& node, const char* key, bool fallback) {
    return node && node[key] ? node[key].as<bool>() : fallback;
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
    const std::string model = crossing_acceptance && crossing_acceptance["mode"]
                                  ? crossing_acceptance["mode"].as<std::string>()
                                  : "manual";
    if (model == "manual") {
        return crossing_acceptance_model::manual;
    }
    if (model == "equilibrium_flux" || model == "automatic_flux") {
        return crossing_acceptance_model::equilibrium_flux;
    }
    throw std::invalid_argument(
        "mmmc.crossing_acceptance.mode must be 'manual' or 'equilibrium_flux'.");
}

void apply_scalar_override(YAML::Node& root, const std::string& assignment) {
    const auto equals = assignment.find('=');
    if (equals == std::string::npos) {
        return;
    }
    const std::string path  = assignment.substr(0, equals);
    const std::string value = assignment.substr(equals + 1);
    if (path == "mmmc.bbox_buffer_width_um") {
        root["mmmc"]["bbox_buffer_width_um"] = value;
    } else if (path == "mmmc.frozen_field_mode") {
        root["mmmc"]["frozen_field_mode"] = value;
    } else if (path == "mmmc.box_method") {
        root["mmmc"]["box_method"] = value;
    } else if (path == "mmmc.crossing_acceptance.pbmc_to_admc") {
        root["mmmc"]["crossing_acceptance"]["pbmc_to_admc"] = value;
    } else if (path == "mmmc.crossing_acceptance.admc_to_pbmc") {
        root["mmmc"]["crossing_acceptance"]["admc_to_pbmc"] = value;
    } else if (path == "mmmc.crossing_acceptance.mode") {
        root["mmmc"]["crossing_acceptance"]["mode"] = value;
    } else if (path.starts_with("mmmc.transport_bbox_um.")) {
        const std::string key                  = path.substr(std::string("mmmc.transport_bbox_um.").size());
        root["mmmc"]["transport_bbox_um"][key] = value;
    } else if (path.starts_with("mmmc.pbmc_bbox_um.")) {
        const std::string key             = path.substr(std::string("mmmc.pbmc_bbox_um.").size());
        root["mmmc"]["pbmc_bbox_um"][key] = value;
    }
}

bbox_transport_policy parse_policy(const YAML::Node& config) {
    const auto mmmc_node       = config["mmmc"];
    const bool has_new_bbox    = mmmc_node && mmmc_node["transport_bbox_um"];
    const bool has_legacy_bbox = mmmc_node && mmmc_node["pbmc_bbox_um"];
    if (has_new_bbox && has_legacy_bbox) {
        throw std::invalid_argument(
            "MMMC configuration cannot define both mmmc.transport_bbox_um and legacy mmmc.pbmc_bbox_um.");
    }
    const auto bbox_node =
        has_new_bbox ? mmmc_node["transport_bbox_um"] : (has_legacy_bbox ? mmmc_node["pbmc_bbox_um"] : YAML::Node{});
    if (!bbox_node) {
        throw std::invalid_argument("MMMC configuration requires mmmc.transport_bbox_um.");
    }
    bbox_transport_policy policy;
    policy.m_transport_region_um     = mesh::bbox{yaml_value_or(bbox_node, "x_min", 0.0),
                                              yaml_value_or(bbox_node, "x_max", 0.0),
                                              yaml_value_or(bbox_node, "y_min", 0.0),
                                              yaml_value_or(bbox_node, "y_max", 0.0),
                                              yaml_value_or(bbox_node, "z_min", 0.0),
                                              yaml_value_or(bbox_node, "z_max", 0.0)};
    policy.m_buffer_width_um         = yaml_value_or(mmmc_node, "bbox_buffer_width_um", 0.0);
    policy.m_inside_method           = has_legacy_bbox ? transport_method::pbmc : parse_box_method(mmmc_node);
    const auto crossing_acceptance   = mmmc_node["crossing_acceptance"];
    policy.m_pbmc_to_admc_acceptance = yaml_value_or(crossing_acceptance, "pbmc_to_admc", 1.0);
    policy.m_admc_to_pbmc_acceptance = yaml_value_or(crossing_acceptance, "admc_to_pbmc", 1.0);
    policy.m_crossing_acceptance_model = parse_crossing_acceptance_model(crossing_acceptance);
    if (has_legacy_bbox && mmmc_node["box_method"] && parse_box_method(mmmc_node) != transport_method::pbmc) {
        throw std::invalid_argument("Legacy mmmc.pbmc_bbox_um cannot be combined with mmmc.box_method=ADMC.");
    }
    policy.validate();
    return policy;
}

}  // namespace

self_consistent_device_mmmc_run_config load_device_mmmc_config(const std::filesystem::path&    config_file,
                                                               const std::vector<std::string>& overrides) {
    auto pbmc_config = PBMC::load_device_pbmc_config(config_file, overrides);

    YAML::Node raw_config;
    try {
        raw_config = YAML::LoadFile(config_file.string());
    } catch (const std::exception& error) {
        throw std::runtime_error(
            fmt::format("Could not read MMMC configuration '{}': {}", config_file.string(), error.what()));
    }
    for (const auto& override : overrides) {
        apply_scalar_override(raw_config, override);
    }

    self_consistent_device_mmmc_run_config result;
    result.mesh_file       = pbmc_config.mesh_file;
    result.material_root   = pbmc_config.material_root;
    result.material_symbol = pbmc_config.material_symbol;
    result.output_dir      = pbmc_config.output_dir;
    result.simulation_name =
        pbmc_config.simulation_name == "self_consistent_PBMC" ? "self_consistent_MMMC" : pbmc_config.simulation_name;
    result.command_line           = pbmc_config.command_line;
    result.collecting_contacts    = pbmc_config.collecting_contacts;
    result.starting_position      = pbmc_config.starting_position;
    result.number_electrons_start = pbmc_config.number_electrons_start;
    result.number_holes_start     = pbmc_config.number_holes_start;
    result.seed_random_generator  = pbmc_config.seed_random_generator;
    result.device_options.m_pbmc  = pbmc_config.device_options;
    result.device_options.synchronize_from_pbmc();
    result.self_consistent_options_2d.m_common = pbmc_config.self_consistent_options_2d.m_common;
    if (raw_config["mmmc"] && raw_config["mmmc"]["frozen_field_mode"]) {
        result.self_consistent_options_2d.m_common.m_frozen_field_mode =
            yaml_value_or(raw_config["mmmc"], "frozen_field_mode", false);
    }
    result.self_consistent_options_2d.m_effective_depth_um =
        pbmc_config.self_consistent_options_2d.m_effective_depth_um;
    result.self_consistent_options_2d.m_policy = parse_policy(raw_config);
    result.device_options.validate();
    result.self_consistent_options_2d.validate();
    return result;
}

void write_basic_device_mmmc_config(const std::filesystem::path& config_file) {
    PBMC::write_basic_device_pbmc_config(config_file);
}

}  // namespace uepm::MMMC
