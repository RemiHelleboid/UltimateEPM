#include "device_config.hpp"

#include <cmath>
#include <fstream>
#include <set>
#include <stdexcept>

#include "device_defaults.hpp"

namespace uepm::device_io {
namespace {
namespace fs = std::filesystem;
using YAML::Node;

bool full_band(Method method) { return method == Method::FBMC || method == Method::HBMC; }

// Overlay mappings recursively. Contact names belong to the device, so an
// explicit contact map replaces the example anode/cathode pair in full.
void merge(Node target, const Node& source, const std::string& path = "") {
    for (const auto& entry : source) {
        const auto key   = entry.first.as<std::string>();
        const auto value = entry.second;
        if (value.IsMap() && target[key].IsMap() &&
            !(path == "contacts" && (key == "voltages_V" || key == "collecting"))) {
            merge(target[key], value, key);
        } else {
            target[key] = YAML::Clone(value);
        }
    }
}

// Use the same key definitions for templates, YAML files and CLI overrides.
// Optional fields that cannot have a default are described only here.
Node schema() {
    Node       fields = defaults(Method::PBMC);
    const Node full   = defaults(Method::FBMC);
    merge(fields, full);
    fields["output"]["mesh_particle_local_averages"] = true;
    fields["output"]["visualization"]["mesh"] = YAML::Load(R"(
electrostatics: true
doping: true
materials: true
weighting_field: true
charge_density: true
particle_statistics: true
carrier_resolved: false
transport_model_fractions: false
)");
    fields["hbmc"]                                   = YAML::Load(R"(
fbmc_region: {x_min_um: 0, x_max_um: 0, y_min_um: 0, y_max_um: 0}
initial_direction: {x: 0, y: 0, z: 0}
initial_energy_eV: 0
pbmc_parameters: ""
)");
    fields["admc"]["mobility_model"]                 = "arora-canali";
    fields["schema_version"]                         = 1;
    fields["contact_voltage_schedule"]["events"]     = YAML::Load("[{time_s: 0, voltages_V: {}}]");
    fields["scheduled_injections"] = YAML::Load("[{time_s: 0, type: e, weight: 1, x_um: 0, y_um: 0, z_um: 0}]");
    fields["contact_injections"] = YAML::Load("[{contact: '', type: e, weight: 1, x_um: 0, y_um: 0, z_um: 0, inward_x: "
                                              "0, inward_y: 0, inward_z: 0, particles_per_second: 0}]");
    for (auto key : {"electrons", "holes"}) {
        fields["particles"][key].push_back(full["particles"]["initial_position"]);
    }
    return fields;
}

void check_keys(const Node& values, const Node& fields, const std::string& path = "") {
    if (values.Type() != fields.Type()) {
        throw std::invalid_argument("Wrong YAML type at '" + (path.empty() ? std::string("<root>") : path) + "'.");
    }
    if (values.IsSequence()) {
        for (size_t i = 0; i < values.size(); ++i) {
            check_keys(values[i], fields[0], path + "[" + std::to_string(i) + "]");
        }
    }
    if (!values.IsMap()) {
        return;
    }
    std::set<std::string> seen;
    const bool            contacts = path == "contacts.collecting" || path.ends_with(".voltages_V");
    for (const auto& entry : values) {
        auto       key  = entry.first.as<std::string>();
        const auto name = path.empty() ? key : path + "." + key;
        if (key.empty() || !seen.insert(key).second) {
            throw std::invalid_argument("Empty or duplicate key '" + name + "'.");
        }
        if (contacts) {
            if (!entry.second.IsScalar()) {
                throw std::invalid_argument("Expected scalar at " + name);
            }
            continue;
        }
        if (!fields[key]) {
            throw std::invalid_argument("Unknown configuration key '" + name + "'.");
        }
        check_keys(entry.second, fields[key], name);
    }
}

void override_value(Node node, const std::string& text) {
    auto equals = text.find('=');
    if (equals == std::string::npos) {
        throw std::invalid_argument("Expected path=value for --set");
    }
    const auto path  = text.substr(0, equals);
    size_t     start = 0;
    while (true) {
        auto dot = path.find('.', start);
        auto key = path.substr(start, dot - start);
        if (key.empty() || (node.IsDefined() && !node.IsMap() && !node.IsNull())) {
            throw std::invalid_argument("Invalid override path '" + path + "'.");
        }
        if (dot == std::string::npos) {
            if (node[key] && !node[key].IsScalar()) {
                throw std::invalid_argument("Expected a scalar override at " + path);
            }
            node[key] = text.substr(equals + 1);
            return;
        }
        node.reset(node[key]);
        start = dot + 1;
    }
}

void resolve(Node section, const char* key, const fs::path& directory) {
    if (!section || !section[key]) {
        return;
    }
    auto value = section[key].as<std::string>();
    if (!value.empty()) {
        section[key] = (directory / value).lexically_normal().string();
    }
}

}  // namespace

YAML::Node read_config(Method method, const fs::path& file, const std::vector<std::string>& overrides) {
    try {
        auto input  = YAML::LoadFile(file.string());
        auto result = defaults(method);
        // A single CLI voltage must not discard the other default contacts.
        for (const auto& assignment : overrides) {
            for (auto key : {"voltages_V", "collecting"}) {
                if (assignment.starts_with(std::string("contacts.") + key + ".") && !input["contacts"][key]) {
                    input["contacts"][key] = YAML::Clone(result["contacts"][key]);
                }
            }
            override_value(input, assignment);
        }
        if (input["schema_version"] && input["schema_version"].as<int>() != 1) {
            throw std::invalid_argument("Unsupported device schema_version. Expected 1.");
        }
        check_keys(input, schema());
        if (full_band(method) && input["fbmc"] && input["fbmc"]["impurity_scattering_rate_s_1"] &&
            !input["transport"]["impurity_scattering"]) {
            result["transport"]["impurity_scattering"] =
                input["fbmc"]["impurity_scattering_rate_s_1"].as<double>() != 0;
        }
        merge(result, input);
        result["schema_version"] = 1;
        const auto visualization = result["output"]["visualization"];
        const auto format        = visualization["format"].as<std::string>();
        if (format != "ascii" && format != "binary") {
            throw std::invalid_argument("output.visualization.format must be ascii or binary");
        }
        visualization["x_cut"].as<bool>();
        visualization["particles"]["enabled"].as<bool>();
        const auto preset = visualization["preset"].as<std::string>();
        if (preset != "minimal" && preset != "standard" && preset != "full") {
            throw std::invalid_argument("output.visualization.preset must be minimal, standard or full");
        }
        if (const auto mesh = visualization["mesh"]) {
            for (const auto& entry : mesh) {
                entry.second.as<bool>();
            }
        }
        if (result["output"]["mesh_particle_local_averages"]) {
            result["output"]["mesh_particle_local_averages"].as<bool>();
        }
        result["output"]["trajectories"]["enabled"].as<bool>();
        visualization["enabled"].as<bool>();
        if (visualization["frequency"].as<int>() <= 0) {
            throw std::invalid_argument("output.visualization.frequency must be positive");
        }
        result["poisson"]["enabled"].as<bool>();
        if (result["poisson"]["frequency"].as<int>() <= 0) {
            throw std::invalid_argument("poisson.frequency must be positive");
        }
        const auto history = result["output"]["history"];
        history["enabled"].as<bool>();
        for (auto key : {"frequency", "flush_frequency"}) {
            if (history[key].as<int>() <= 0) {
                throw std::invalid_argument(std::string("output.history.") + key + " must be positive");
            }
        }
        const double window = result["output"]["contact_current_window_s"].as<double>();
        if (!std::isfinite(window) || window < 0) {
            throw std::invalid_argument("output.contact_current_window_s must be finite and nonnegative");
        }

        if (method == Method::ADMC || method == Method::MMMC) {
            if (result["admc"] && result["admc"]["mobility_model"].as<std::string>("arora-canali") != "arora-canali") {
                throw std::invalid_argument("Only admc.mobility_model=arora-canali is supported");
            }
        }
        auto run        = result["run"];
        auto simulation = result["simulation"];
        if (run["threads"].as<int>() <= 0) {
            throw std::invalid_argument("run.threads must be positive");
        }
        for (auto key : {"time_step_s", "temperature_K"}) {
            const double value = simulation[key].as<double>();
            if (!std::isfinite(value) || value <= 0) {
                throw std::invalid_argument(std::string("Expected a finite positive simulation.") + key);
            }
        }
        if (method != Method::FBMC && result["input"]["material"].as<std::string>() != "Si") {
            throw std::invalid_argument("This device solver requires input.material=Si");
        }
        if (method == Method::ADMC) {
            for (auto key : {"impact_ionization", "impurity_scattering"}) {
                if (result["transport"][key].as<bool>()) {
                    throw std::invalid_argument(std::string("ADMC does not implement transport.") + key);
                }
            }
            if (result["quench_circuit"]["enabled"].as<bool>()) {
                throw std::invalid_argument("ADMC does not implement quench_circuit.enabled");
            }
            if (result["poisson"] &&
                result["poisson"]["mode"].as<std::string>("linear_transient") != "linear_transient") {
                throw std::invalid_argument("ADMC requires poisson.mode=linear_transient");
            }
        }
        if (full_band(method)) {
            const auto domain = result["fbmc"]["bz_domain"].as<std::string>();
            if (domain != "octant" && domain != "full") {
                throw std::invalid_argument("fbmc.bz_domain must be full or octant");
            }
        }
        const auto directory = fs::absolute(file).parent_path();
        resolve(result["input"], "device_mesh", directory);
        resolve(result["input"], "material_root", directory);
        resolve(result["particles"], "initial_state_file", directory);
        // An imported population replaces all initial placement, including the default doping fill.
        auto particles = result["particles"];
        if (!particles["initial_state_file"].as<std::string>().empty()) {
            particles["initialize_from_doping"] = false;
            for (auto species : {"electrons", "holes"}) {
                particles[std::string("initial_") + species] = 0;
                particles.remove(species);
            }
        }
        if (result["fbmc"]) {
            for (auto key : {"bz_mesh", "electron_rates", "hole_rates"}) {
                resolve(result["fbmc"], key, directory);
            }
        }
        if (run["output_directory"].as<std::string>().empty()) {
            const auto name         = method == Method::ADMC   ? "admc"
                                      : method == Method::PBMC ? "pbmc"
                                      : method == Method::MMMC ? "mmmc"
                                      : method == Method::FBMC ? "fbmc"
                                                               : "hbmc";
            run["output_directory"] = std::string("device_") + name + "_output";
        }
        resolve(run, "output_directory", directory);
        return result;
    } catch (const YAML::Exception& e) {
        throw std::invalid_argument("Could not read " + file.string() + ": " + e.what());
    }
}

void write_config(const fs::path& file, const Node& config) {
    if (file.has_parent_path()) {
        fs::create_directories(file.parent_path());
    }
    std::ofstream out(file);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << config << '\n';
    out.close();
}

void check_inputs(Method method, const Node& config) {
    auto check = [](const Node& section, const char* key) {
        if (!section[key]) {
            return;
        }
        const auto path = section[key].as<std::string>();
        if (!path.empty() && (!fs::is_regular_file(path) || !std::ifstream(path))) {
            throw std::invalid_argument(std::string("Cannot read ") + key + ": " + path);
        }
    };
    check(config["input"], "device_mesh");
    check(config["particles"], "initial_state_file");
    const auto materials = config["input"]["material_root"].as<std::string>();
    if (!materials.empty() && !fs::is_directory(materials)) {
        throw std::invalid_argument("Invalid material_root: " + materials);
    }
    if (full_band(method)) {
        const auto fbmc = config["fbmc"];
        for (auto name : {"bz_mesh", "electron_rates", "hole_rates"}) {
            check(fbmc, name);
        }
        const auto particles = config["particles"];
        for (auto kind : {"electron", "hole"}) {
            const std::string carrier(kind);
            const auto        plural = carrier + "s";
            const bool        required =
                particles["initial_" + plural].as<size_t>() || (particles[plural] && particles[plural].size());
            if (required && fbmc[carrier + "_rates"].as<std::string>().empty()) {
                throw std::invalid_argument("Missing fbmc." + carrier + "_rates for initial " + plural);
            }
        }
        if (fbmc["electron_rates"].as<std::string>().empty() && fbmc["hole_rates"].as<std::string>().empty()) {
            throw std::invalid_argument("Full-band transport requires electron or hole rates");
        }
    }
}
}  // namespace uepm::device_io
