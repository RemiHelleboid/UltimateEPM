#pragma once

#include <functional>

#include "device_config.hpp"
#include "device_result.hpp"

namespace uepm::device_io {

struct Invocation {
    YAML::Node            config;
    std::string           command_line;
    bool                  run;
    Method                method;
    std::filesystem::path source;

    // Called after the method-specific configuration has passed validation.
    void simulate(const std::function<RunResult(RunOutputs)>& solve) const;
};

int invoke(int argc, const char** argv, Method method, void (*execute)(const Invocation&));
}  // namespace uepm::device_io
