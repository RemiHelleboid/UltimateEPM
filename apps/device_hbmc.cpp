#include "device_cli.hpp"
#include "hbmc_device_config.hpp"

int main(int argc, const char** argv) {
    return uepm::device_io::invoke(argc, argv, uepm::device_io::Method::HBMC, [](const auto& args) {
        auto config = uepm::hbmc::parse_hbmc_device_config(args.config);
        args.simulate([&](auto outputs) { return uepm::hbmc::run_hbmc_device(config, outputs); });
    });
}
