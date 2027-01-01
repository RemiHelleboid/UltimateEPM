#include "device_cli.hpp"
#include "mmmc_device_config.hpp"

int main(int argc, const char** argv) {
    return uepm::device_io::invoke(argc, argv, uepm::device_io::Method::MMMC, [](const auto& args) {
        auto config         = uepm::MMMC::parse_mmmc_device_config(args.config);
        args.simulate([&](auto outputs) { return uepm::MMMC::run_self_consistent_device_mmmc_simulation(config, outputs); });
    });
}
