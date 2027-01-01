#include "device_cli.hpp"
#include "pbmc_device_config.hpp"

int main(int argc, const char** argv) {
    return uepm::device_io::invoke(argc, argv, uepm::device_io::Method::PBMC, [](const auto& args) {
        auto config         = uepm::PBMC::parse_pbmc_device_config(args.config);
        args.simulate([&](auto outputs) { return uepm::PBMC::run_self_consistent_device_pbmc_simulation(config, outputs); });
    });
}
