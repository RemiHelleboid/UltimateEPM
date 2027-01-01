#pragma once

#include <deque>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace uepm::device_io {
inline constexpr double missing = std::numeric_limits<double>::quiet_NaN();

struct ContactCharge {
    double collected_C{};
    double injected_C{};
    double collected_electron_C{};
};

struct ContactSample {
    double                       voltage_V = missing;
    std::optional<ContactCharge> charge;
};

struct HybridDiagnostics {
    std::size_t pbmc_electrons, fbmc_electrons, pbmc_holes, fbmc_holes;
    std::size_t collected_electrons, collected_holes, injected_electrons, injected_holes, band_transfers;
    double      pbmc_compute_time_s, fbmc_compute_time_s;
    std::size_t pbmc_operations, fbmc_operations;
    double      pbmc_seconds_per_operation, fbmc_seconds_per_operation;
};

struct HistorySample {
    std::optional<HybridDiagnostics> hybrid;
    double                           probe_electron_A = missing, probe_hole_A = missing;
    double                           particle_energy_eV = missing, corrected_ramo_A = missing;
    double                           ramo_voltage_V = missing, reference_voltage_V = missing;
    double quench_bias_V = missing, quench_device_A = missing, quench_resistor_A = missing, quench_drop_V = missing;
    std::size_t                          step{};
    double                               time_s{};
    std::size_t                          electrons{}, holes{};
    double                               electron_weight = missing, hole_weight = missing;
    double                               electron_energy_eV = missing, hole_energy_eV = missing;
    std::optional<std::size_t>           impact_events;
    double                               ramo_electron_A = missing, ramo_hole_A = missing;
    double                               max_field_V_per_m = missing;
    std::map<std::string, ContactSample> contacts;

    void set_contacts(const std::vector<std::string>& voltage_names,
                      const std::vector<double>&      voltages,
                      const std::vector<std::string>& flow_names,
                      const std::vector<double>&      collected,
                      const std::vector<double>&      injected);
};

class HistoryWriter {
 public:
    HistoryWriter(const std::filesystem::path& directory,
                  std::size_t                  frequency,
                  std::size_t                  flush_frequency,
                  double                       window_s);
    void        record(const HistorySample& sample);
    void        finish();
    std::size_t rows() const { return rows_; }

 private:
    struct Point {
        double        time_s;
        ContactCharge charge;
    };
    struct Interval {
        double        duration_s;
        ContactCharge delta;
    };
    Interval update(const std::string& name, Point now);

    std::ofstream                            history_, contacts_;
    std::size_t                              frequency_, flush_frequency_, rows_{};
    double                                   window_s_;
    std::map<std::string, std::deque<Point>> windows_;
    std::optional<double>                    last_time_;
    std::string                              history_row_, contact_rows_;
    void                                     emit();
};
}  // namespace uepm::device_io
