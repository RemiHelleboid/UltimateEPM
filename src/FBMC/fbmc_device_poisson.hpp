#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <span>
#include <string>
#include <random>
#include <vector>

#include "vector_mesh.hpp"
#include "device_contacts.hpp"

namespace uepm::mesh { class mesh; class element; }
namespace uepm::physics { class material_database; }
namespace uepm::device { class device; }

namespace uepm::fbmc {

struct device_fbmc_particle;
enum class particle_type;

struct poisson_carrier_charge {
    mesh::element* element;
    particle_type type;
    double weight;
};

struct fbmc_poisson_config {
    std::size_t frequency = 5;
    std::map<std::string, double> contact_voltages_V;
    std::string ramo_electrode;
    double old_potential_fraction = 0.0;
    double effective_depth_um = 1.0;
    std::vector<device::VoltageEvent> schedule;
    std::vector<std::string> built_in_contacts;
    double built_in_scale = 1.0;
    double temperature_K = 300.0;

    void validate() const;
};

class fbmc_device_poisson {
 public:
    fbmc_device_poisson(mesh::mesh& mesh, const physics::material_database& materials, fbmc_poisson_config config);
    ~fbmc_device_poisson();

    void accumulate(std::span<const device_fbmc_particle> particles, double duration);
    void accumulate_charge(std::span<const poisson_carrier_charge> particles, double duration);
    void update_if_due(bool final_step, const std::function<void(double)>& before_solve = {}, double time_s = 0);
    const device::ContactVoltages& applied_voltages() const;

 private:
    struct implementation;
    std::unique_ptr<implementation> m_impl;
};

class device_contact_reservoirs {
 public:
    using injection_callback = std::function<void(const mesh::vector3&, const mesh::vector3&,
                                                   particle_type, double, std::size_t)>;

    device_contact_reservoirs(device::device& device, const fbmc_poisson_config& config,
                              const std::string& material, double weight, std::uint64_t seed,
                              bool electrons, bool holes);
    void update(double duration, std::size_t capacity, const injection_callback& inject = {});

 private:
    struct contact_reservoir_cell {
        mesh::element* element;
        mesh::vector3 face_start;
        mesh::vector3 face_end;
        mesh::vector3 inward;
        std::size_t contact_index;
        double equilibrium_charge;
    };
    const device::device& m_device;
    double m_weight;
    std::mt19937_64 m_rng;
    std::vector<contact_reservoir_cell> m_cells;
};

}  // namespace uepm::fbmc
