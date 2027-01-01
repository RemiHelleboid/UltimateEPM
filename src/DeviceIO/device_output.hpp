#pragma once

#include "device_config.hpp"

namespace uepm::device_io {
// Normalize the output path once, before passing it to the native solver.
void resolve_output_directory(Method method, YAML::Node config);
}  // namespace uepm::device_io
