#include "admc_device_config.hpp"
#include "device_cli.hpp"

int main(int argc, const char** argv) {
    return uepm::device_io::invoke(argc, argv, uepm::device_io::Method::ADMC, [](const auto& args) {
        auto config         = uepm::ADMC::parse_admc_device_config(args.config);
        args.simulate([&](auto outputs) { return uepm::ADMC::run_self_consistent_device_admc_simulation(config, outputs); });
    });
}
