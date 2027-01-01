#pragma once

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <functional>
#include <optional>

namespace uepm::mesh {
class element;
}
namespace uepm::device_io {
inline constexpr auto particle_file = "state/particles.csv";
enum class Transport { ADMC, PBMC, FBMC };

struct Components {
    double x{}, y{}, z{};
    template <class Vector>
    static Components from(const Vector& v) {
        return {v.x(), v.y(), v.z()};
    }
    template <class Vector>
    Vector as() const {
        return {x, y, z};
    }
};

// Positions use device mesh units. The meaning of k depends on the transport model.
struct ParticleState {
    std::size_t id{};
    bool        hole{};
    double      weight{};
    double      time_s{};
    Components  position_um, velocity_m_per_s;
    Transport   model{};
    Components  k_per_m{};
    double      energy_eV{}, gamma_eV{};
    std::size_t valley{}, band{};
    // HBMC uses the previous valley when a full-band particle returns to PBMC.
    std::optional<std::size_t> last_pbmc_valley{};
    Components                 drift_m_per_s{};
    double                     mobility{}, diffusion{};

    template <class State>
    void from_pbmc(const State& state) {
        model     = Transport::PBMC;
        k_per_m   = Components::from(state.local_k);
        energy_eV = state.kinetic_energy;
        gamma_eV  = state.gamma;
        valley    = state.valley_index;
    }
    template <class State>
    void from_fbmc(const State& state) {
        model     = Transport::FBMC;
        k_per_m   = Components::from(state.m_k_vector);
        energy_eV = state.m_energy;
        band      = state.m_band_index;
    }
    template <class State>
    void from_admc(const State& state) {
        model         = Transport::ADMC;
        drift_m_per_s = Components::from(state.drift_velocity_m_per_s);
        mobility      = state.mobility_m2_per_V_s;
        diffusion     = state.diffusion_m2_per_s;
    }
    template <class State>
    void restore_admc(State& state) const {
        state.total_velocity_m_per_s = velocity_m_per_s.as<decltype(state.total_velocity_m_per_s)>();
        if (model == Transport::ADMC) {
            state.drift_velocity_m_per_s = drift_m_per_s.as<decltype(state.drift_velocity_m_per_s)>();
            state.mobility_m2_per_V_s    = mobility;
            state.diffusion_m2_per_s     = diffusion;
        }
    }
};

std::size_t read_particles(const std::filesystem::path& path, const std::function<void(const ParticleState&)>& accept);

class ParticleSink {
 public:
    virtual ~ParticleSink()                                                    = default;
    virtual void write(const ParticleState& row, const mesh::element* element) = 0;
};

class ParticleWriter : public ParticleSink {
 public:
    explicit ParticleWriter(const std::filesystem::path& path);
    ~ParticleWriter();
    void write(const ParticleState& row, const mesh::element* = nullptr) override;
    void finish();

 private:
    std::filesystem::path destination_, temporary_;
    std::ofstream         out_;
};
}  // namespace uepm::device_io
