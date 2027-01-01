#pragma once

#include <yaml-cpp/yaml.h>

#include <cstddef>

namespace uepm::device_io {

class HistoryWriter;
class Visualization;
class TrajectoryWriter;
struct RunOutputs {
    HistoryWriter*    history       = nullptr;
    Visualization*    visualization = nullptr;
    TrajectoryWriter* trajectories  = nullptr;
    YAML::Node        results;

    template <class Mesh>
    void record_mesh(const Mesh& mesh) {
        results["mesh_dimension"] = mesh.get_dimension();
        results["mesh_vertices"]  = mesh.get_nb_vertices();
        results["mesh_regions"]   = mesh.get_nb_regions();
    }
};

// Measurements reported by the solver at exit, independent of history sampling.
struct RunResult {
    double      final_time_s;
    std::size_t iterations;
    std::size_t remaining_electrons;
    std::size_t remaining_holes;
};

}  // namespace uepm::device_io
