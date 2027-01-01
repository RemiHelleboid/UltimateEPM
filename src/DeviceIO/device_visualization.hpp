#pragma once
#include <vector>

#include "device_particles.hpp"

namespace uepm::mesh {
class mesh;
}
namespace uepm::device_io {
struct VisualizationOptions {
    std::size_t               frequency = 1;
    double                    depth_um  = 1;
    bool                      binary    = false;
    bool                      averages  = true;
    bool                      x_cut     = false;
    std::optional<Components> constant_field_V_per_m{};
    double                    field_scale = 100;
};

class Visualization {
 public:
    Visualization(std::filesystem::path directory, VisualizationOptions options);
    bool        due(std::size_t step, bool final = false) const;
    void        frame(std::size_t                               step,
                      double                                    time_s,
                      const mesh::mesh&                         device,
                      const std::function<void(ParticleSink&)>& particles);
    std::size_t size() const { return frames_.size(); }
    void        finish();

 private:
    std::filesystem::path directory_;
    VisualizationOptions  options_;
    struct Frame {
        std::size_t step;
        double      time;
    };
    std::vector<Frame> frames_;
};
}  // namespace uepm::device_io
