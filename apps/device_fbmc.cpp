#include "device_cli.hpp"
#include "fbmc_device_runner.hpp"

int main(int argc, const char** argv) {
    return uepm::device_io::invoke(argc, argv, uepm::device_io::Method::FBMC, [](const auto& args) {
        auto config = uepm::fbmc::parse_fbmc_device_config(args.config);
        args.simulate([&](auto outputs) { return uepm::fbmc::run_fbmc_device(config, outputs); });
    });
}
