#pragma once

#include <map>
#include <vector>

#include "device_particles.hpp"

namespace uepm::device_io {
// Compare consecutive populations by stable ID. A change of model is a
// transition of one particle, never a new particle.
class TrajectoryWriter final : private ParticleSink {
 public:
    explicit TrajectoryWriter(const std::filesystem::path& directory);
    // Called on the serial side of the solver. Events are stamped with the
    // completed step, even if a particle leaves before the next snapshot.
    void        inject(std::size_t id, Transport model);
    void        collect(std::size_t id, Transport model);
    void        transfer(std::size_t id, Transport from, Transport to);
    void        scatter(std::size_t id, Transport model, bool impact);
    void        sample(std::size_t step, double time_s, const std::function<void(ParticleSink&)>& enumerate);
    void        finish();
    std::size_t rows() const { return rows_; }
    std::size_t events() const { return event_count_; }

 private:
    void write(const ParticleState&, const mesh::element*) override;
    void event(std::size_t id, const char* type, const char* before, const char* after);
    struct Event {
        std::size_t              id;
        const char*              type;
        std::optional<Transport> from, to;
    };
    std::vector<Event>               pending_;
    ParticleWriter                   particles_;
    std::ofstream                    events_;
    std::map<std::size_t, Transport> previous_, current_;
    std::optional<std::size_t>       step_;
    double                           time_s_{};
    std::size_t                      rows_{}, event_count_{};
};
}  // namespace uepm::device_io
