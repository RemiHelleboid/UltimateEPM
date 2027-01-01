#include "device_history.hpp"

#include <fmt/format.h>

#include <algorithm>
#include <stdexcept>

namespace uepm::device_io {
namespace fs = std::filesystem;
namespace {
std::string csv_name(const std::string& name) {
    if (name.find_first_of(",\"\r\n") == std::string::npos) {
        return name;
    }
    std::string result = "\"";
    for (char c : name) {
        if (c == '"') {
            result += '"';
        }
        result += c;
    }
    return result + '"';
}
}  // namespace

void HistorySample::set_contacts(const std::vector<std::string>& voltage_names,
                                 const std::vector<double>&      voltages,
                                 const std::vector<std::string>& flow_names,
                                 const std::vector<double>&      collected,
                                 const std::vector<double>&      injected) {
    for (std::size_t i = 0; i < voltage_names.size(); ++i) {
        contacts[voltage_names[i]].voltage_V = voltages.at(i);
    }
    for (std::size_t i = 0; i < flow_names.size(); ++i) {
        contacts[flow_names[i]].charge = ContactCharge{collected.at(i), injected.at(i)};
    }
}

HistoryWriter::HistoryWriter(const fs::path& directory,
                             std::size_t     frequency,
                             std::size_t     flush_frequency,
                             double          window_s)
    : frequency_(frequency),
      flush_frequency_(flush_frequency),
      window_s_(window_s) {
    if (!frequency || !flush_frequency || !(window_s >= 0 && window_s <= std::numeric_limits<double>::max())) {
        throw std::invalid_argument("Invalid device history settings");
    }
    if (fs::is_symlink(directory)) {
        throw std::runtime_error("Refusing symlink for observables directory");
    }
    fs::create_directories(directory);
    auto open = [&](std::ofstream& stream, const char* name, const char* header) {
        const auto  path = directory / name;
        std::string previous;
        if (fs::is_symlink(path) ||
            (fs::exists(path) &&
             (!fs::is_regular_file(path) || !std::getline(std::ifstream(path), previous) || previous != header))) {
            throw std::runtime_error("Refusing to overwrite unrelated file " + path.string());
        }
        stream.exceptions(std::ios::badbit | std::ios::failbit);
        stream.open(path);
        stream << header << std::endl;
    };
    open(history_,
         "history.csv",
         "step,time_s,electron_count,hole_count,electron_weight,hole_weight,"
         "mean_electron_energy_eV,mean_hole_energy_eV,impact_ionization_events_total,"
         "ramo_electron_A,ramo_hole_A,ramo_total_A,probe_ramo_total_A,max_electric_field_V_per_m,"
         "probe_ramo_electron_A,probe_ramo_hole_A,mean_particle_energy_eV,ramo_corrected_A,"
         "ramo_electrode_voltage_V,reference_electrode_voltage_V,quench_bias_voltage_V,quench_device_current_A,"
         "quench_resistor_current_A,quench_voltage_drop_V,pbmc_electrons,fbmc_electrons,pbmc_holes,fbmc_holes,"
         "collected_electrons,collected_holes,injected_electrons,injected_holes,band_transfers,"
         "pbmc_compute_time_s,fbmc_compute_time_s,pbmc_particle_operations,fbmc_particle_operations,"
         "pbmc_compute_time_per_particle_operation_s,fbmc_compute_time_per_particle_operation_s");
    open(contacts_,
         "contacts.csv",
         "step,time_s,contact,voltage_V,collected_A,injected_A,net_A,"
         "cumulative_collected_charge_C,cumulative_injected_charge_C,cumulative_net_charge_C,window_s,collected_"
         "electron_A,collected_hole_A");
}

// Retain the two samples bracketing the trailing edge, even on irregular time grids.
HistoryWriter::Interval HistoryWriter::update(const std::string& name, Point now) {
    auto& points = windows_[name];
    if (points.empty() && !last_time_ && now.time_s > 0) {
        points.push_back({0, {}});
    }
    const double start = points.empty()   ? now.time_s
                         : window_s_ == 0 ? points.back().time_s
                                          : std::max(points.front().time_s, now.time_s - window_s_);
    points.push_back(now);
    while (points.size() > 1 && points[1].time_s <= start) {
        points.pop_front();
    }
    if (points.size() == 1) {
        return {0, {missing, missing}};
    }
    const auto&  a        = points[0];
    const auto&  b        = points[1];
    const double fraction = (start - a.time_s) / (b.time_s - a.time_s);
    auto         delta    = [&](double ContactCharge::* field) {
        return (now.charge.*field - a.charge.*field) - fraction * (b.charge.*field - a.charge.*field);
    };
    return {now.time_s - start,
            {delta(&ContactCharge::collected_C),
             delta(&ContactCharge::injected_C),
             delta(&ContactCharge::collected_electron_C)}};
}

void HistoryWriter::record(const HistorySample& s) {
    if (last_time_ && s.time_s <= *last_time_) {
        throw std::runtime_error("Device history time must increase");
    }
    history_row_ = fmt::format("{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
                               s.step,
                               s.time_s,
                               s.electrons,
                               s.holes,
                               s.electron_weight,
                               s.hole_weight,
                               s.electron_energy_eV,
                               s.hole_energy_eV,
                               s.impact_events ? std::to_string(*s.impact_events) : "nan",
                               s.ramo_electron_A,
                               s.ramo_hole_A,
                               s.ramo_electron_A + s.ramo_hole_A,
                               s.probe_electron_A + s.probe_hole_A,
                               s.max_field_V_per_m);
    history_row_ += fmt::format(",{},{},{},{},{},{},{},{},{},{}",
                                s.probe_electron_A,
                                s.probe_hole_A,
                                s.particle_energy_eV,
                                s.corrected_ramo_A,
                                s.ramo_voltage_V,
                                s.reference_voltage_V,
                                s.quench_bias_V,
                                s.quench_device_A,
                                s.quench_resistor_A,
                                s.quench_drop_V);
    if (s.hybrid) {
        const auto& h = *s.hybrid;
        history_row_ += fmt::format(",{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
                                    h.pbmc_electrons,
                                    h.fbmc_electrons,
                                    h.pbmc_holes,
                                    h.fbmc_holes,
                                    h.collected_electrons,
                                    h.collected_holes,
                                    h.injected_electrons,
                                    h.injected_holes,
                                    h.band_transfers,
                                    h.pbmc_compute_time_s,
                                    h.fbmc_compute_time_s,
                                    h.pbmc_operations,
                                    h.fbmc_operations,
                                    h.pbmc_seconds_per_operation,
                                    h.fbmc_seconds_per_operation);
    } else {
        history_row_ += ",nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan";
    }
    history_row_ += '\n';
    contact_rows_.clear();
    for (const auto& [name, contact] : s.contacts) {
        const auto   q         = contact.charge.value_or(ContactCharge{missing, missing});
        const auto   interval  = contact.charge ? update(name, {s.time_s, q}) : Interval{missing, {}};
        const auto   dt        = interval.duration_s;
        const double collected = dt > 0 ? interval.delta.collected_C / dt : missing;
        const double injected  = dt > 0 ? interval.delta.injected_C / dt : missing;
        const double electrons = dt > 0 ? interval.delta.collected_electron_C / dt : missing;
        contact_rows_ += fmt::format("{},{},{},{},{},{},{},{},{},{},{},{},{}\n",
                                     s.step,
                                     s.time_s,
                                     csv_name(name),
                                     contact.voltage_V,
                                     collected,
                                     injected,
                                     collected - injected,
                                     q.collected_C,
                                     q.injected_C,
                                     q.collected_C - q.injected_C,
                                     dt,
                                     electrons,
                                     collected - electrons);
    }
    last_time_ = s.time_s;
    if (!rows_ || s.step % frequency_ == 0) {
        emit();
    }
}

void HistoryWriter::emit() {
    history_ << history_row_;
    contacts_ << contact_rows_;
    history_row_.clear();
    if (++rows_ % flush_frequency_ == 0) {
        history_.flush();
        contacts_.flush();
    }
}

void HistoryWriter::finish() {
    if (!history_row_.empty()) {
        emit();
    }
    history_.close();
    contacts_.close();
}
}  // namespace uepm::device_io
