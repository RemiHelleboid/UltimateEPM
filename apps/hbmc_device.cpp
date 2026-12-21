#include <fmt/core.h>
#include <tclap/CmdLine.h>

#include "hbmc_device_config.hpp"

int main(int argc, const char** argv) {
    try {
        TCLAP::CmdLine cmd("Hybrid PBMC/FBMC device simulation.", ' ', "1.0");
        TCLAP::ValueArg<std::string> config("c", "config", "YAML configuration file", true, "", "path");
        cmd.add(config);
        cmd.parse(argc, argv);
        uepm::hbmc::run_hbmc_device(uepm::hbmc::load_hbmc_device_config(config.getValue()));
        return 0;
    } catch (const TCLAP::ArgException& error) {
        fmt::print(stderr, "Argument error: {} for {}\n", error.error(), error.argId());
    } catch (const std::exception& error) {
        fmt::print(stderr, "Error: {}\n", error.what());
    }
    return 1;
}
