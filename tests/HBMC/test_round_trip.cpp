#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "device_particles.hpp"
#include <doctest/doctest.h>

#include <cmath>
#include <fstream>
#include <limits>
#include <random>

#include "hbmc_device_simulation.hpp"
#include "fbmc_ramo.hpp"
#include "materials.hpp"
#include "msh_file.hpp"
#include "physical_constants.hpp"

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

    SUBCASE("Both transport populations contribute to the same signed Ramo probe") {
        options.m_enable_ramo_current = true;
        options.m_use_constant_ramo_weighting_field = true;
        options.m_constant_ramo_weighting_field_per_m = {2e6, 0, 0};
        options.m_current_probe.m_enabled = true;
        options.m_current_probe.m_box_um = uepm::mesh::bbox({0.2, 0, 0}, {0.3, 0.25, 0});
        uepm::hbmc::hbmc_device_simulation simulation(device, bands, uepm::PBMC::load_pbmc_material_model(), config);
        simulation.add_electron({0.2400005, 0.12, 0});
        simulation.add_electron({0.1, 0.12, 0});
        uepm::fbmc::RamoCurrents measured;
        for (const auto& carrier : simulation.carriers()) {
            const auto state = carrier.snapshot();
            measured.add(options, 2, *carrier.element, state.position_um, state.velocity_m_per_s,
                         carrier.type, carrier.weight);
        }
        const auto first = simulation.carriers()[0].snapshot();
        const auto second = simulation.carriers()[1].snapshot();
        REQUIRE(first.full_band);
        REQUIRE_FALSE(second.full_band);
        const auto factor = -uepm::constants::q_e * 2.5 * 2e6;
        CHECK(measured.probe_electron / factor == doctest::Approx(first.velocity_m_per_s.x()));
        CHECK(measured.electron / factor == doctest::Approx(first.velocity_m_per_s.x() + second.velocity_m_per_s.x()));
        CHECK(measured.hole == 0);
    }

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
        const auto compute_times = simulation.compute_times();
        CHECK(compute_times.pbmc_s > 0.0);
        CHECK(compute_times.fbmc_s > 0.0);
        CHECK(compute_times.pbmc_particle_operations > 0);
        CHECK(compute_times.fbmc_particle_operations > 0);
        CHECK(compute_times.pbmc_s_per_particle_operation() > 0.0);
        CHECK(compute_times.fbmc_s_per_particle_operation() > 0.0);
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

    SUBCASE("Scheduled injection adds electrons and holes through the hybrid transport selector") {
        config.fbmc_region = {{0.20, 0.0, 0.0}, {0.30, 0.25, 0.0}};
        test_bands hole_bands(material.materials.at("Si"), uepm::mesh_bz::MeshParticleType::valence);
        hole_bands.read_phonon_scattering_rates_from_file(rates.path);
        options.m_scheduled_injections = {
            {.m_time_s = 0.0,
             .m_position_um = {0.10, 0.12, 0.0},
             .m_particle_type = uepm::fbmc::particle_type::electron,
             .m_weight = 2.0},
            {.m_time_s = 0.0,
             .m_position_um = {0.24, 0.12, 0.0},
             .m_particle_type = uepm::fbmc::particle_type::hole,
             .m_weight = 3.0},
        };
        uepm::hbmc::hbmc_device_simulation simulation(
            device, bands, uepm::PBMC::load_pbmc_material_model(), config, &hole_bands);

        CHECK(simulation.has_pending_injections());
        simulation.advance(target_time);

        CHECK_FALSE(simulation.has_pending_injections());
        CHECK(simulation.injected_electrons() == 1);
        CHECK(simulation.injected_holes() == 1);
        REQUIRE(simulation.carriers().size() == 2);
        CHECK(simulation.carriers()[0].weight == 2.0);
        CHECK(simulation.carriers()[1].weight == 3.0);
        CHECK_FALSE(simulation.carriers()[0].snapshot().full_band);
        CHECK(simulation.carriers()[1].snapshot().full_band);
    }

    SUBCASE("Fixed-rate contact injection preserves fractional arrivals") {
        options.m_contact_injection_sources = {
            {.m_position_um = {0.10, 0.12, 0.0},
             .m_inward_direction = {1.0, 0.0, 0.0},
             .m_particle_type = uepm::fbmc::particle_type::electron,
             .m_particles_per_second = 2.5 / target_time,
             .m_weight = 4.0,
             .m_contact_name = "source"},
        };
        uepm::hbmc::hbmc_device_simulation simulation(
            device, bands, uepm::PBMC::load_pbmc_material_model(), config);

        simulation.advance(target_time);

        CHECK(simulation.has_pending_injections());
        CHECK(simulation.injected_electrons() == 2);
        CHECK(simulation.contact_charges().at("source").injected_C / uepm::constants::q_e == doctest::Approx(-8.0));
        CHECK(simulation.injected_holes() == 0);
        REQUIRE(simulation.carriers().size() == 2);
        CHECK(simulation.carriers()[0].weight == 4.0);
        CHECK(simulation.carriers()[1].weight == 4.0);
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

    SUBCASE("FBMC impact ionization creates an electron-hole pair in HBMC") {
        config.fbmc_region = {{0.20, 0.0, 0.0}, {0.30, 0.25, 0.0}};
        options.m_enable_impact_ionization = true;
        options.m_enable_particle_creation = true;
        options.m_impact_ionization_model = {1.0e20, 0.0, 0.03};
        options.m_max_number_particles = 10;
        test_bands hole_bands(material.materials.at("Si"), uepm::mesh_bz::MeshParticleType::valence);
        hole_bands.read_phonon_scattering_rates_from_file(rates.path);
        uepm::hbmc::hbmc_device_simulation simulation(
            device, bands, uepm::PBMC::load_pbmc_material_model(), config, &hole_bands);
        simulation.add_electron({0.24, 0.12, 0.0});

        simulation.advance(target_time);

        CHECK(simulation.impact_ionization_events() == 1);
        REQUIRE(simulation.carriers().size() == 3);
        std::size_t electrons = 0;
        std::size_t holes = 0;
        for (const auto& carrier : simulation.carriers()) {
            if (carrier.type == uepm::fbmc::particle_type::electron) ++electrons;
            else ++holes;
        }
        CHECK(electrons == 2);
        CHECK(holes == 1);
        CHECK(simulation.carriers()[1].snapshot().time_s == target_time);
        CHECK(simulation.carriers()[2].snapshot().time_s == target_time);
        CHECK(simulation.carriers()[1].weight == config.device.m_initial_particle_weight);
        CHECK(simulation.carriers()[2].weight == config.device.m_initial_particle_weight);
    }

    SUBCASE("Enabling FBMC impact ionization leaves PBMC ionization disabled") {
        options.m_enable_impact_ionization = true;
        options.m_enable_particle_creation = false;
        options.m_impact_ionization_model = {0.0, 1.0, 0.03};
        auto pbmc_material = uepm::PBMC::load_pbmc_material_model();
        // This bound becomes non-finite only if the shared FBMC option leaks into PBMC.
        pbmc_material.m_impact_ionization.m_electron.m_prefactor_s_1 =
            std::numeric_limits<double>::infinity();
        uepm::hbmc::hbmc_device_simulation simulation(
            device, bands, std::move(pbmc_material), config);
        simulation.add_electron({0.10, 0.12, 0.0});

        simulation.advance(target_time);

        CHECK(simulation.impact_ionization_events() == 0);
        REQUIRE(simulation.carriers().size() == 1);
        CHECK_FALSE(simulation.carriers().front().snapshot().full_band);
    }

    SUBCASE("A restart CSV restores FBMC state and converts particles in the PBMC region") {
        uepm::fbmc::fbmc_transport_kernel transport(
            &bands, {.m_max_energy_eV = options.m_max_energy_eV});
        uepm::fbmc::particle source(0, uepm::fbmc::particle_type::electron, &bands);
        source.seed_random_generator(1234);
        transport.initialize_particle(source, options.m_lattice_temperature_K);
        const auto& state = source.state();
        const auto restart_path = std::filesystem::temp_directory_path() /
            ("uepm_hbmc_restart_" + std::to_string(std::random_device{}()) + ".csv");
        {
            uepm::device_io::ParticleWriter out(restart_path);
            std::size_t id = 5;
            for (const double x : {0.2400005, 0.10}) {
                uepm::device_io::ParticleState row{id++, false, 2.5, 1e-16, {x,0.12,0},
                    uepm::device_io::Components::from(state.m_velocity)};
                row.from_fbmc(state);
                out.write(row);
            }
            out.finish();
        }
        uepm::hbmc::hbmc_device_simulation simulation(
            device, bands, uepm::PBMC::load_pbmc_material_model(), config);

        const auto loaded = simulation.load_particles_from_state_csv(restart_path);
        std::error_code remove_error;
        std::filesystem::remove(restart_path, remove_error);

        CHECK(loaded == 2);
        CHECK(simulation.carriers().at(0).id == 5);
        CHECK(simulation.time_s() == 0.0);
        REQUIRE(simulation.carriers().size() == 2);
        CHECK(simulation.carriers()[0].snapshot().full_band);
        CHECK_FALSE(simulation.carriers()[1].snapshot().full_band);
        CHECK(simulation.carriers()[0].snapshot().energy_eV == doctest::Approx(state.m_energy));
        CHECK(simulation.carriers()[1].snapshot().energy_eV == doctest::Approx(state.m_energy));
        CHECK(simulation.carriers()[0].weight == 2.5);
        CHECK(simulation.carriers()[1].weight == 2.5);
    }

    SUBCASE("An ADMC snapshot CSV is lifted into an HBMC particle state") {
        const auto restart_path = std::filesystem::temp_directory_path() /
            ("uepm_hbmc_admc_restart_" + std::to_string(std::random_device{}()) + ".csv");
        {
            uepm::device_io::ParticleWriter out(restart_path);
            uepm::device_io::ParticleState row{8311, false, 3.0, 1e-16, {0.10,0.12,0}, {100000,0,0}};
            row.model = uepm::device_io::Transport::ADMC;
            out.write(row);
            out.finish();
        }
        uepm::hbmc::hbmc_device_simulation simulation(
            device, bands, uepm::PBMC::load_pbmc_material_model(), config);

        const auto loaded = simulation.load_particles_from_state_csv(restart_path);
        std::error_code remove_error;
        std::filesystem::remove(restart_path, remove_error);

        CHECK(loaded == 1);
        CHECK(simulation.time_s() == 0.0);
        REQUIRE(simulation.carriers().size() == 1);
        const auto& carrier = simulation.carriers().front();
        CHECK(carrier.type == uepm::fbmc::particle_type::electron);
        CHECK(carrier.weight == 3.0);
        CHECK_FALSE(carrier.snapshot().full_band);
        CHECK(carrier.snapshot().velocity_m_per_s.x() > 0.0);
    }

    SUBCASE("A PBMC particle-state CSV restores the exact PBMC transport state") {
        const auto restart_path = std::filesystem::temp_directory_path() /
            ("uepm_hbmc_pbmc_restart_" + std::to_string(std::random_device{}()) + ".csv");
        {
            uepm::device_io::ParticleWriter out(restart_path);
            uepm::device_io::ParticleState row{8311, false, 2.5, 1e-16, {0.10,0.12,0}, {100000,200000,300000}};
            row.model = uepm::device_io::Transport::PBMC;
            row.k_per_m = {1e8,2e8,3e8};
            row.energy_eV = 0.04;
            row.gamma_eV = 0.041;
            out.write(row);
            out.finish();
        }
        uepm::hbmc::hbmc_device_simulation simulation(
            device, bands, uepm::PBMC::load_pbmc_material_model(), config);

        const auto loaded = simulation.load_particles_from_state_csv(restart_path);
        std::error_code remove_error;
        std::filesystem::remove(restart_path, remove_error);

        CHECK(loaded == 1);
        REQUIRE(simulation.carriers().size() == 1);
        const auto& carrier = simulation.carriers().front();
        const auto* pbmc = std::get_if<uepm::PBMC::pbmc_particle>(&carrier.transport_state);
        REQUIRE(pbmc != nullptr);
        CHECK(pbmc->state().local_k.x() == 1.0e8);
        CHECK(pbmc->state().local_k.y() == 2.0e8);
        CHECK(pbmc->state().local_k.z() == 3.0e8);
        CHECK(pbmc->state().kinetic_energy == 0.04);
        CHECK(pbmc->state().gamma == 0.041);
        CHECK(pbmc->state().valley_index == 0);
        CHECK(carrier.weight == 2.5);
    }
}

TEST_CASE("HBMC configuration accepts enabled impact ionization and requires hole rates for pair creation") {
    uepm::hbmc::hbmc_device_config config;
    config.fbmc_region = {{0.2, 0.0, 0.0}, {0.3, 0.1, 0.0}};
    config.device.m_electron_rates_file = "electron_rates.csv";
    config.device.m_hole_rates_file = "hole_rates.csv";
    config.device.m_options.m_enable_impact_ionization = true;
    config.device.m_options.m_enable_particle_creation = true;
    config.device.m_restart_particles_file = "restart.csv";

    CHECK_NOTHROW(config.validate());

    config.device.m_hole_rates_file.clear();
    CHECK_THROWS_WITH_AS(config.validate(),
                         "HBMC impact-ionization pair creation requires fbmc.hole_rates",
                         std::invalid_argument);
}
