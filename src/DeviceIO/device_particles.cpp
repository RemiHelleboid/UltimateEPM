#include "device_particles.hpp"

#include <fmt/format.h>

#include <array>
#include <bit>
#include <charconv>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <unordered_set>

namespace uepm::device_io {
namespace fs = std::filesystem;
namespace {
constexpr auto header = "schema_version,particle_id,type,weight,time_s,x_um,y_um,z_um,vx_m_per_s,vy_m_per_s,vz_m_per_s,"
                        "transport_model,energy_eV,local_kx_per_m,local_ky_per_m,local_kz_per_m,gamma_eV,valley_index,"
                        "kx_per_m,ky_per_m,kz_per_m,band_index,drift_vx_m_per_s,drift_vy_m_per_s,drift_vz_m_per_s,"
                        "mobility_m2_per_V_s,diffusion_m2_per_s";

// Keep validation effective even in builds using -ffast-math.
bool finite(double v) { return (std::bit_cast<std::uint64_t>(v) & 0x7ff0000000000000ULL) != 0x7ff0000000000000ULL; }
template <class T>
T number(std::string_view text) {
    T    value{};
    auto end    = text.data() + text.size();
    auto result = std::from_chars(text.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end || !finite(value)) {
        throw std::invalid_argument("Invalid particle number '" + std::string(text) + "'");
    }
    return value;
}
void validate(const ParticleState& s) {
    if (s.id == std::numeric_limits<std::size_t>::max() || !finite(s.weight) || s.weight <= 0 || !finite(s.time_s) ||
        s.time_s < 0) {
        throw std::invalid_argument("Invalid particle ID, weight or time");
    }
    for (auto v : {s.position_um, s.velocity_m_per_s, s.k_per_m, s.drift_m_per_s}) {
        if (!finite(v.x) || !finite(v.y) || !finite(v.z)) {
            throw std::invalid_argument("Non-finite particle vector");
        }
    }
    for (double v : {s.energy_eV, s.gamma_eV, s.mobility, s.diffusion}) {
        if (!finite(v) || v < 0) {
            throw std::invalid_argument("Invalid particle energy or transport coefficient");
        }
    }
}
ParticleState parse(std::string_view line) {
    std::array<std::string_view, 27> f;
    for (auto& field : f) {
        const auto comma = line.find(',');
        if ((comma == line.npos) != (&field == &f.back())) {
            throw std::invalid_argument("Wrong particle column count");
        }
        field = line.substr(0, comma);
        if (comma != line.npos) {
            line.remove_prefix(comma + 1);
        }
    }
    if (f[0] != "1") {
        throw std::invalid_argument("Unsupported particle schema version");
    }
    if (f[2] != "electron" && f[2] != "hole") {
        throw std::invalid_argument("Unknown particle type");
    }
    auto d      = [&](int i) { return number<double>(f[i]); };
    auto vec    = [&](int i) { return Components{d(i), d(i + 1), d(i + 2)}; };
    auto unused = [&](int first, int end) {
        for (int i = first; i < end; ++i) {
            if (!f[i].empty()) {
                throw std::invalid_argument("Unexpected field for particle model");
            }
        }
    };
    ParticleState s{number<std::size_t>(f[1]), f[2] == "hole", d(3), d(4), vec(5), vec(8)};
    if (f[11] == "ADMC") {
        unused(12, 22);
        s.model         = Transport::ADMC;
        s.drift_m_per_s = vec(22);
        s.mobility      = d(25);
        s.diffusion     = d(26);
    } else if (f[11] == "PBMC") {
        unused(18, 27);
        s.model     = Transport::PBMC;
        s.energy_eV = d(12);
        s.k_per_m   = vec(13);
        s.gamma_eV  = d(16);
        s.valley    = number<std::size_t>(f[17]);
    } else if (f[11] == "FBMC") {
        unused(13, 17);
        if (!f[17].empty()) {
            s.last_pbmc_valley = number<std::size_t>(f[17]);
        }
        unused(22, 27);
        s.model     = Transport::FBMC;
        s.energy_eV = d(12);
        s.k_per_m   = vec(18);
        s.band      = number<std::size_t>(f[21]);
    } else {
        throw std::invalid_argument("Unknown transport model");
    }
    validate(s);
    return s;
}
}  // namespace

std::size_t read_particles(const fs::path& path, const std::function<void(const ParticleState&)>& accept) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("Cannot open particle state " + path.string());
    }
    std::string line;
    auto        next = [&] {
        if (!std::getline(in, line)) {
            return false;
        }
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        return true;
    };
    if (!next() || line != header) {
        throw std::invalid_argument("Invalid particle state header in " + path.string());
    }
    std::unordered_set<std::size_t> ids;
    std::optional<double>           time;
    std::size_t                     n = 1;
    while (next()) {
        ++n;
        try {
            const auto row = parse(line);
            if (!ids.insert(row.id).second) {
                throw std::invalid_argument("Duplicate particle ID");
            }
            if (time && *time != row.time_s) {
                throw std::invalid_argument("Inconsistent particle snapshot times");
            }
            time = row.time_s;
            accept(row);
        } catch (const std::exception& e) {
            throw std::invalid_argument(fmt::format("{}:{}: {}", path.string(), n, e.what()));
        }
    }
    if (in.bad()) {
        throw std::runtime_error("Failed reading " + path.string());
    }
    return ids.size();
}

ParticleWriter::ParticleWriter(const fs::path& path) : destination_(path), temporary_(path.string() + ".tmp") {
    if (path.has_parent_path()) {
        fs::create_directories(path.parent_path());
    }
    std::string first;
    if (fs::exists(temporary_) || fs::is_symlink(temporary_) || fs::is_symlink(path) ||
        (fs::exists(path) &&
         (!fs::is_regular_file(path) || !std::getline(std::ifstream(path), first) || first != header))) {
        throw std::runtime_error("Particle state path already in use: " + path.string());
    }
    out_.exceptions(std::ios::failbit | std::ios::badbit);
    out_.open(temporary_);
    out_ << header << '\n';
}
ParticleWriter::~ParticleWriter() {
    if (!temporary_.empty()) {
        out_.exceptions(std::ios::goodbit);
        if (out_.is_open()) {
            out_.close();
        }
        std::error_code ignored;
        fs::remove(temporary_, ignored);
    }
}
void ParticleWriter::write(const ParticleState& s, const mesh::element*) {
    validate(s);
    const auto p = s.position_um, v = s.velocity_m_per_s, k = s.k_per_m, d = s.drift_m_per_s;
    out_ << fmt::format("1,{},{},{},{},{},{},{},{},{},{},",
                        s.id,
                        s.hole ? "hole" : "electron",
                        s.weight,
                        s.time_s,
                        p.x,
                        p.y,
                        p.z,
                        v.x,
                        v.y,
                        v.z);
    switch (s.model) {
        case Transport::ADMC:
            out_ << fmt::format("ADMC,,,,,,,,,,,{},{},{},{},{}\n", d.x, d.y, d.z, s.mobility, s.diffusion);
            break;
        case Transport::PBMC:
            out_ << fmt::format("PBMC,{},{},{},{},{},{},,,,,,,,,\n", s.energy_eV, k.x, k.y, k.z, s.gamma_eV, s.valley);
            break;
        case Transport::FBMC:
            out_ << fmt::format("FBMC,{},,,,,{},{},{},{},{},,,,,\n",
                                s.energy_eV,
                                s.last_pbmc_valley ? std::to_string(*s.last_pbmc_valley) : "",
                                k.x,
                                k.y,
                                k.z,
                                s.band);
            break;
    }
}
void ParticleWriter::finish() {
    out_.close();
    fs::rename(temporary_, destination_);
    temporary_.clear();
}
}  // namespace uepm::device_io
