#include "device_cli.hpp"

#include <fmt/format.h>
#include <tclap/CmdLine.h>
#include <tclap/MultiArg.h>

#include <cstdio>
#include <iomanip>
#include <sstream>

#include "device_output.hpp"
#include "device_particles.hpp"

namespace uepm::device_io {
namespace fs = std::filesystem;

int invoke(int argc, const char** argv, Method method, void (*execute)(const Invocation&)) {
    try {
        std::ostringstream command;
        for (int i = 0; i < argc; ++i) {
            if (i) {
                command << ' ';
            }
            const std::string arg = argv[i];
            if (arg.empty() || arg.find_first_of(" \t\"'\\") != std::string::npos) {
                command << std::quoted(arg);
            } else {
                command << arg;
            }
        }
        // Retain both historical spellings, including negative values.
        std::vector<std::string> arguments;
        for (int i = 0; i < argc; ++i) {
            arguments.emplace_back(argv[i]);
            if (arguments.back() == "--set" && i + 2 < argc &&
                std::string_view(argv[i + 1]).find('=') == std::string_view::npos) {
                arguments.emplace_back(std::string(argv[i + 1]) + "=" + argv[i + 2]);
                i += 2;
            }
        }

        TCLAP::CmdLine               cmd("UltimateEPM device simulation", ' ', UEPM_VERSION);
        TCLAP::ValueArg<std::string> config("c", "config", "Device YAML file", false, "", "path", cmd);
        TCLAP::ValueArg<std::string>
            generate("", "write-config", "Write a solver template and exit", false, "", "path", cmd);
        TCLAP::ValueArg<std::string> dump("", "dump-config", "Write resolved YAML and exit", false, "", "path", cmd);
        TCLAP::MultiArg<std::string> assignments("",
                                                 "set",
                                                 "Override path=value or path value",
                                                 false,
                                                 "assignment",
                                                 cmd);
        TCLAP::ValueArg<std::string>
            output("o", "output", "Output directory relative to the working directory", false, "", "path", cmd);
        TCLAP::ValueArg<std::string>
            restart("", "restart", "Load active particles and start at time zero", false, "", "path", cmd);
        TCLAP::ValueArg<int>         threads("j", "threads", "Requested worker count", false, 1, "integer", cmd);
        TCLAP::ValueArg<std::string> seed("", "seed", "Random seed", false, "", "integer", cmd);
        TCLAP::SwitchArg             validate("", "validate", "Check settings and input paths without running", cmd);
        TCLAP::SwitchArg             quiet("", "quiet", "Suppress normal simulation output", cmd);
        cmd.parse(arguments);
        if (generate.isSet()) {
            if (config.isSet() || restart.isSet() || validate.isSet() || dump.isSet() || output.isSet() ||
                seed.isSet() || threads.isSet() || assignments.isSet()) {
                throw std::invalid_argument("--write-config must be used on its own");
            }
            write_template(method, generate.getValue());
            return 0;
        }
        if (!config.isSet()) {
            throw std::invalid_argument("--config is required unless --write-config is used");
        }
        auto overrides = assignments.getValue();
        if (restart.isSet()) {
            overrides.push_back("particles.initial_state_file=" + fs::absolute(restart.getValue()).string());
        }
        if (output.isSet()) {
            overrides.push_back("run.output_directory=" + fs::absolute(output.getValue()).string());
        }
        if (method == Method::ADMC && threads.isSet() && threads.getValue() > 1) {
            throw std::invalid_argument("Device ADMC is serial. Use --threads 1.");
        }
        if (threads.isSet()) {
            overrides.push_back("run.threads=" + std::to_string(threads.getValue()));
        }
        if (seed.isSet()) {
            overrides.push_back("run.seed=" + seed.getValue());
        }
        auto resolved = read_config(method, config.getValue(), overrides);
        if (method == Method::ADMC && resolved["run"]["threads"].as<int>() > 1) {
            fmt::print(stderr, "Warning: device ADMC is serial. Using run.threads=1.\n");
            resolved["run"]["threads"] = 1;
        }
        const bool run = !validate.isSet() && !dump.isSet();
        if (run || validate.isSet()) {
            check_inputs(method, resolved);
            const auto state = resolved["particles"]["initial_state_file"].as<std::string>();
            if (validate.isSet() && !state.empty()) {
                const auto  limit = resolved["simulation"]["max_particles"].as<std::size_t>();
                std::size_t count = 0;
                read_particles(state, [&](const ParticleState& row) {
                    if (++count > limit) {
                        throw std::invalid_argument("Particle state exceeds simulation.max_particles");
                    }
                    if (method == Method::FBMC || method == Method::HBMC) {
                        auto key = row.hole ? "hole_rates" : "electron_rates";
                        if (resolved["fbmc"][key].as<std::string>().empty()) {
                            throw std::invalid_argument(std::string("Missing fbmc.") + key + " for initial state");
                        }
                    }
                });
            }
        }
        if (run && quiet.isSet()) {
#ifdef _WIN32
            constexpr auto sink = "NUL";
#else
            constexpr auto sink = "/dev/null";
#endif
            if (!std::freopen(sink, "w", stdout)) {
                throw std::runtime_error("Cannot redirect simulation output");
            }
        }
        if (run) {
            resolve_output_directory(method, resolved);
        }
        execute({resolved, command.str(), run, method, fs::absolute(config.getValue()).lexically_normal()});
        if (dump.isSet()) {
            if (fs::exists(dump.getValue()) && fs::equivalent(config.getValue(), dump.getValue())) {
                throw std::invalid_argument("--dump-config must differ from the input file");
            }
            write_config(dump.getValue(), resolved);
        }
        if (validate.isSet() && !quiet.isSet()) {
            fmt::print("Validated {}\n", config.getValue());
        }
        return 0;
    } catch (const TCLAP::ArgException& e) {
        fmt::print(stderr, "Argument error: {} for {}\n", e.error(), e.argId());
    } catch (const std::exception& e) {
        fmt::print(stderr, "Error: {}\n", e.what());
    }
    return 1;
}
}  // namespace uepm::device_io
