#pragma once
#include <fmt/format.h>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string_view>
#include <utility>

#include "device_config.hpp"

namespace uepm::device_io {
template <typename T>
T value_at(const YAML::Node& config, std::string_view section, std::string_view key) {
    try {
        return config[std::string(section)][std::string(key)].as<T>();
    } catch (const YAML::Exception& error) {
        throw std::invalid_argument(fmt::format("Invalid value for '{}.{}': {}", section, key, error.what()));
    }
}

template <typename T>
T nested_value_at(const YAML::Node& config,
                  std::string_view  section,
                  std::string_view  subsection,
                  std::string_view  key) {
    try {
        return config[std::string(section)][std::string(subsection)][std::string(key)].as<T>();
    } catch (const YAML::Exception& error) {
        throw std::invalid_argument(
            fmt::format("Invalid value for '{}.{}.{}': {}", section, subsection, key, error.what()));
    }
}

template <typename Event>
std::vector<Event> parse_contact_voltage_schedule(const YAML::Node& config) {
    if (!config["contact_voltage_schedule"] || !value_at<bool>(config, "contact_voltage_schedule", "enabled")) {
        return {};
    }
    const YAML::Node events = config["contact_voltage_schedule"]["events"];
    if (!events || !events.IsSequence()) {
        throw std::invalid_argument("contact_voltage_schedule.events must be a sequence.");
    }

    std::vector<Event> schedule;
    schedule.reserve(events.size());
    for (std::size_t event_index = 0; event_index < events.size(); ++event_index) {
        const YAML::Node event_node = events[event_index];
        if (!event_node.IsMap()) {
            throw std::invalid_argument("Each contact_voltage_schedule event must be a mapping.");
        }
        if (!event_node["time_s"]) {
            throw std::invalid_argument("Each contact_voltage_schedule event must define time_s.");
        }
        if (!event_node["voltages_V"] || !event_node["voltages_V"].IsMap()) {
            throw std::invalid_argument("Each contact_voltage_schedule event must define a voltages_V mapping.");
        }

        Event event;
        event.m_time_s = event_node["time_s"].as<double>();
        if (!std::isfinite(event.m_time_s) || event.m_time_s < 0) {
            throw std::invalid_argument("Scheduled contact-voltage event time must be finite and non-negative.");
        }
        for (const auto& voltage_entry : event_node["voltages_V"]) {
            event.m_contact_voltages_V.emplace(voltage_entry.first.as<std::string>(),
                                               voltage_entry.second.as<double>());
        }
        schedule.push_back(std::move(event));
    }

    std::stable_sort(schedule.begin(), schedule.end(), [](const Event& lhs, const Event& rhs) {
        return lhs.m_time_s < rhs.m_time_s;
    });
    return schedule;
}

}  // namespace uepm::device_io
