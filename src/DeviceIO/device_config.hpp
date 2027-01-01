#pragma once

#include <yaml-cpp/yaml.h>

#include <filesystem>
#include <string>
#include <vector>

namespace uepm::device_io {

enum class Method { ADMC, PBMC, MMMC, FBMC, HBMC };

YAML::Node read_config(Method                          method,
                       const std::filesystem::path&    file,
                       const std::vector<std::string>& overrides = {});
void       write_template(Method method, const std::filesystem::path& file);
void       write_config(const std::filesystem::path& file, const YAML::Node& config);
void       check_inputs(Method method, const YAML::Node& config);

}  // namespace uepm::device_io
