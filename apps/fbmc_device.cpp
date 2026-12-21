#include <fmt/core.h>
#include <tclap/CmdLine.h>

#include <filesystem>
#include <string>

#include "fbmc_device_runner.hpp"

int main(int argc, const char** argv) {
    try {
        TCLAP::CmdLine cmd("Full-band Monte Carlo device simulation with optional Poisson coupling.", ' ', "1.0");
        TCLAP::ValueArg<std::string> config("c", "config", "YAML configuration file", false, "", "path");
        TCLAP::ValueArg<std::string> write_config("", "write-config", "Write a complete example configuration",
                                                  false, "", "path");
        cmd.add(config);
        cmd.add(write_config);
        cmd.parse(argc, argv);
        if (!write_config.getValue().empty()) {
            uepm::fbmc::write_basic_fbmc_device_config(write_config.getValue());
            fmt::print("Wrote FBMC device configuration to {}\n", write_config.getValue());
            return 0;
        }
        if (config.getValue().empty()) throw std::invalid_argument("--config is required");
        uepm::fbmc::run_fbmc_device(uepm::fbmc::load_fbmc_device_config(config.getValue()));
        return 0;
    } catch (const TCLAP::ArgException& error) {
        fmt::print(stderr, "Argument error: {} for {}\n", error.error(), error.argId());
    } catch (const std::exception& error) {
        fmt::print(stderr, "Error: {}\n", error.what());
    }
    return 1;
}
