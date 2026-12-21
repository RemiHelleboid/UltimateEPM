#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include <cmath>
#include <fstream>
#include <random>

#include "hbmc_device_simulation.hpp"
#include "materials.hpp"
#include "msh_file.hpp"

namespace {

class test_bands : public uepm::mesh_bz::ElectronPhonon {
 public:
    explicit test_bands(const uepm::pseudopotential::epm_material& material,
                        uepm::mesh_bz::MeshParticleType type = uepm::mesh_bz::MeshParticleType::conduction)
        : ElectronPhonon(material) {
        set_number_threads_mesh_ops(1);
        set_domain_mode(uepm::mesh_bz::BZDomainMode::positive_octant);
        read_mesh_geometry_from_msh_file(std::string(PROJECT_SRC_DIR) + "/examples/meshes/bz_mesh.msh");
        std::vector<double> energies;
        std::vector<uepm::mesh_bz::vector3> gradients;
        constexpr double dispersion_eV_m = 1.0e-11;
        for (const auto& vertex : get_list_vertices()) {
            const auto& k = vertex.get_position();
            energies.push_back(dispersion_eV_m * k.norm());
            gradients.push_back(k.norm() > 0.0 ? (dispersion_eV_m / k.norm()) * k : uepm::mesh_bz::vector3{});
        }
        append_band(type, energies, gradients);
        set_particle_type(type);
        set_nb_bands_elph(1);
        compute_min_max_energies_at_tetras();
        compute_energy_gradient_at_tetras();
        for (auto& tetra : m_list_tetrahedra) tetra.pre_compute_sorted_slots_per_band();
        recompute_tetra_ordered_energies();
        build_search_tree();
    }
};

struct temporary_rates {
    std::filesystem::path path = std::filesystem::temp_directory_path() /
        ("uepm_hbmc_rates_" + std::to_string(std::random_device{}()) + ".csv");

    ~temporary_rates() {
        std::error_code error;
        std::filesystem::remove(path, error);
    }
};

}  // namespace

TEST_CASE("HBMC resolves band transfers and silicon walls within a synchronized step") {
    const uepm::physics::material_repository repository;
    uepm::pseudopotential::Materials material;
    material.load_material(repository, "Si", "chel");
    test_bands bands(material.materials.at("Si"));
    temporary_rates rates;
    {
        std::ofstream out(rates.path);
        out << "vertex_index,local_band_index,energy_eV,rate_ac_L_ab,rate_ac_T_ab,rate_op_L_ab,rate_op_T_ab,"
               "rate_ac_L_em,rate_ac_T_em,rate_op_L_em,rate_op_T_em\n"
               "1,0,0,1,0,0,0,0,0,0,0\n";
    }
    bands.read_phonon_scattering_rates_from_file(rates.path);
    uepm::file::msh_file input(std::string(PROJECT_SRC_DIR) + "/examples/PBMC/PN/pn_2d.msh");
    input.read_mesh();
    uepm::device::device device(input.get_p_mesh());
    uepm::hbmc::hbmc_device_config config;
    config.fbmc_region = {{0.24, 0.0, 0.0}, {0.240001, 0.25, 0.0}};
    config.initial_energy_eV = 0.04;
    config.initial_direction = uepm::mesh::vector3{1.0, 0.0, 0.0};
    config.device.m_initial_particle_weight = 2.5;
    auto& options = config.device.m_options;
    options.m_max_energy_eV = 0.2;
    options.m_use_constant_electric_field = true;
    options.m_keep_particle_history = true;
    constexpr double target_time = 3.0e-16;
    options.m_maximum_geometry_subsegment_time_s = target_time;

    SUBCASE("An electron can cross both interfaces") {
        uepm::hbmc::hbmc_device_simulation simulation(device, bands, uepm::PBMC::load_pbmc_material_model(), config);
        simulation.add_electron({0.239999, 0.12, 0.0});
        simulation.add_electron({0.10, 0.12, 0.0});
        simulation.advance(target_time);
        const auto& transfers = simulation.transfers();
        REQUIRE(transfers.size() == 2);
        CHECK_FALSE(transfers[0].source.full_band);
        CHECK(transfers[0].destination.full_band);
        CHECK(transfers[1].source.full_band);
        CHECK_FALSE(transfers[1].destination.full_band);
        CHECK(transfers[0].source.time_s > 0.0);
        CHECK(transfers[1].source.time_s > transfers[0].source.time_s);
        CHECK(transfers[1].source.time_s < target_time);
        CHECK(transfers[0].source.position_um.x() == 0.24);
        CHECK(transfers[1].source.position_um.x() == 0.240001);
        for (const auto& transfer : transfers) {
            CHECK(transfer.particle_id == 0);
            CHECK(transfer.weight == 2.5);
            CHECK(transfer.destination.time_s == transfer.source.time_s);
            CHECK(transfer.destination.position_um.x() == transfer.source.position_um.x());
            CHECK(transfer.destination.position_um.y() == transfer.source.position_um.y());
            CHECK(transfer.destination.velocity_m_per_s.x() > 0.0);
            CHECK(std::abs(transfer.destination.energy_eV - transfer.source.energy_eV) < 1.0e-9);
        }
        const auto& carriers = simulation.carriers();
        REQUIRE(carriers.size() == 2);
        CHECK_FALSE(carriers[0].snapshot().full_band);
        CHECK(carriers[0].snapshot().position_um.x() > 0.240001);
        CHECK(carriers[0].snapshot().time_s == target_time);
        CHECK(carriers[1].snapshot().time_s == target_time);
        CHECK(carriers[0].history.size() == 6);
    }

    SUBCASE("A hole crosses both interfaces and preserves its charge species") {
        test_bands hole_bands(material.materials.at("Si"), uepm::mesh_bz::MeshParticleType::valence);
        hole_bands.read_phonon_scattering_rates_from_file(rates.path);
        uepm::hbmc::hbmc_device_simulation simulation(
            device, bands, uepm::PBMC::load_pbmc_material_model(), config, &hole_bands);
        simulation.add_hole({0.239999, 0.12, 0.0});
        simulation.advance(target_time);
        const auto& transfers = simulation.transfers();
        REQUIRE(transfers.size() == 2);
        CHECK(transfers[0].destination.full_band);
        CHECK_FALSE(transfers[1].destination.full_band);
        for (const auto& transfer : transfers) {
            CHECK(transfer.type == uepm::fbmc::particle_type::hole);
            CHECK(transfer.particle_id == 0);
            CHECK(transfer.weight == 2.5);
            CHECK(transfer.destination.velocity_m_per_s.x() > 0.0);
            CHECK(std::abs(transfer.destination.energy_eV - transfer.source.energy_eV) < 1.0e-9);
        }
        REQUIRE(simulation.carriers().size() == 1);
        const auto& carrier = simulation.carriers().front();
        const auto* pbmc = std::get_if<uepm::PBMC::pbmc_particle>(&carrier.transport_state);
        REQUIRE(pbmc != nullptr);
        CHECK(pbmc->type() == uepm::PBMC::particle_type::hole);
    }

    SUBCASE("An FBMC face that coincides with the silicon wall reflects the electron") {
        config.fbmc_region = {{0.20, 0.0, 0.0}, {0.30, 0.25, 0.0}};
        config.initial_direction = uepm::mesh::vector3{0.0, -1.0, 0.0};
        uepm::hbmc::hbmc_device_simulation simulation(device, bands, uepm::PBMC::load_pbmc_material_model(), config);
        simulation.add_electron({0.24, 1.0e-6, 0.0});
        REQUIRE(simulation.carriers().front().snapshot().velocity_m_per_s.y() < -1.0e4);

        simulation.advance(target_time);

        CHECK(simulation.transfers().empty());
        const auto carrier = simulation.carriers().front().snapshot();
        CHECK(carrier.full_band);
        CHECK(carrier.position_um.y() > 0.0);
        CHECK(carrier.velocity_m_per_s.y() > 0.0);
        CHECK(carrier.time_s == target_time);
        CHECK(std::abs(carrier.energy_eV - *config.initial_energy_eV) < 1.0e-9);
    }
}
