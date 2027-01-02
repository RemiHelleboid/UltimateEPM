#pragma once
#include <vector>

#include "device_config.hpp"
#include "device_particles.hpp"

namespace uepm::mesh {
class mesh;
}
namespace uepm::device_io {
struct VisualizationOptions {
    std::size_t frequency      = 1;
    double      depth_um       = 1;
    bool        binary         = false;
    Method      method         = Method::PBMC;
    bool        particles      = true;
    bool        electrostatics = true, doping = true, materials = true, weighting_field = true, charge_density = true;
    bool        averages = true, carrier_resolved = false, model_fractions = false;
    std::filesystem::path     material_root;
    bool                      x_cut = false;
    std::optional<Components> constant_field_V_per_m{};
    double                    field_scale = 100;
};

struct VisualizationMaterial {
    std::int64_t id;
    double       permittivity;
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

 private:
    void                  publish_series() const;
    void                  write_scene(const std::filesystem::path& path) const;
    std::filesystem::path directory_;
    VisualizationOptions  options_;
    struct Frame {
        std::size_t step;
        double      time;
    };
    std::vector<Frame>                 frames_;
    std::vector<VisualizationMaterial> materials_;
};
}  // namespace uepm::device_io
