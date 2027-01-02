#include "device_visualization.hpp"
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include <cmath>
#include <limits>
#include <random>
#include <filesystem>
#include <fstream>
#include <sstream>

#include "keldysh_impactio.hpp"
#include "particle.hpp"
#include "single_part_fbmc.hpp"
#include "device_fbmc_simulation.hpp"
#include "fbmc_transport_kernel.hpp"
#include "fbmc_device_runner.hpp"
#include "msh_file.hpp"
#include "vtkWriter.hpp"

TEST_CASE("Keldysh impact ionization is zero below threshold and follows the excess-energy law") {
    const uepm::fbmc::KeldyshImpactIonization model(2.0e11, 2.0, 1.5);

    CHECK(model.compute_rate(1.49) == doctest::Approx(0.0));
    CHECK(model.compute_rate(1.5) == doctest::Approx(0.0));
    CHECK(model.compute_rate(2.0) == doctest::Approx(5.0e10));
}

TEST_CASE("Keldysh impact ionization rejects invalid inputs") {
    const uepm::fbmc::KeldyshImpactIonization model;

    CHECK_THROWS_AS(model.compute_rate(std::numeric_limits<double>::quiet_NaN()), std::invalid_argument);
    CHECK_THROWS_AS(uepm::fbmc::KeldyshImpactIonization(-1.0, 2.0, 1.0).compute_rate(2.0), std::invalid_argument);
    CHECK_THROWS_AS(uepm::fbmc::KeldyshImpactIonization(1.0, -2.0, 1.0).compute_rate(2.0), std::invalid_argument);
    CHECK_THROWS_AS(uepm::fbmc::KeldyshImpactIonization(1.0, 2.0, -1.0).compute_rate(2.0), std::invalid_argument);
}

TEST_CASE("Keldysh impact ionization loads explicit YAML parameters") {
    const YAML::Node                    node = YAML::Load(R"(
P0: 2.5e11
alpha: 3.25
energy_threshold: 1.4
)");
    uepm::fbmc::KeldyshImpactIonization model;
    model.load_from_yaml(node);

    CHECK(model.m_P0 == doctest::Approx(2.5e11));
    CHECK(model.m_alpha == doctest::Approx(3.25));
    CHECK(model.m_E_threshold == doctest::Approx(1.4));
    CHECK(model.compute_rate(1.4) == doctest::Approx(0.0));
}

TEST_CASE("Keldysh impact ionization rejects incomplete YAML parameters") {
    uepm::fbmc::KeldyshImpactIonization model;
    CHECK_THROWS_AS(model.load_from_yaml(YAML::Load("P0: 1.0e11")), std::invalid_argument);
}

TEST_CASE("FBMC particle free-flight draw is reproducible and stores gamma") {
    uepm::fbmc::particle particle(7, uepm::fbmc::particle_type::electron, nullptr);
    particle.set_random_generator(std::mt19937(1234));

    std::mt19937                           expected_rng(1234);
    std::uniform_real_distribution<double> distribution(0.0, 1.0);
    const double                           expected_u  = distribution(expected_rng);
    const double                           gamma_s_1   = 4.0e12;
    const double                           expected_dt = -std::log(expected_u) / gamma_s_1;

    particle.draw_free_flight_time(gamma_s_1);

    CHECK(particle.state().m_gamma == doctest::Approx(gamma_s_1));
    CHECK(particle.state().m_free_flight_time == doctest::Approx(expected_dt));
}

TEST_CASE("FBMC particle history-derived statistics are safe for empty histories") {
    const uepm::fbmc::particle particle(0, uepm::fbmc::particle_type::electron, nullptr);

    CHECK(particle.compute_mean_energy() == doctest::Approx(0.0));
    CHECK(particle.compute_mean_energy(1.0e-12) == doctest::Approx(0.0));
    CHECK(particle.extract_impact_ionization_coeff() == doctest::Approx(0.0));
    CHECK(particle.extract_global_average_velocity() == doctest::Approx(0.0));
    CHECK(particle.extract_global_average_velocity(1.0e-12) == doctest::Approx(0.0));
}

TEST_CASE("FBMC particle rejects invalid free-flight gamma") {
    uepm::fbmc::particle particle(0, uepm::fbmc::particle_type::electron, nullptr);

    CHECK_THROWS_AS(particle.draw_free_flight_time(0.0), std::runtime_error);
    CHECK_THROWS_AS(particle.draw_free_flight_time(-1.0), std::runtime_error);
    CHECK_THROWS_AS(particle.draw_free_flight_time(std::numeric_limits<double>::infinity()), std::runtime_error);
}

TEST_CASE("FBMC electron and hole acceleration have opposite signs") {
    uepm::fbmc::particle electron(0, uepm::fbmc::particle_type::electron, nullptr);
    uepm::fbmc::particle hole(1, uepm::fbmc::particle_type::hole, nullptr);
    electron.state().m_free_flight_time = 1.0e-15;
    hole.state().m_free_flight_time     = 1.0e-15;

    const uepm::fbmc::vector3 field(1.0e5, 0.0, 0.0);
    electron.update_k_vector(field);
    hole.update_k_vector(field);

    CHECK(electron.get_signed_charge() == doctest::Approx(-1.0));
    CHECK(hole.get_signed_charge() == doctest::Approx(1.0));
    CHECK(electron.state().m_k_vector.x() < 0.0);
    CHECK(hole.state().m_k_vector.x() > 0.0);
    CHECK(hole.state().m_k_vector.x() == doctest::Approx(-electron.state().m_k_vector.x()));
}

TEST_CASE("FBMC particle statistics can discard an initial warmup window") {
    uepm::fbmc::particle particle(0, uepm::fbmc::particle_type::electron, nullptr);

    particle.state().m_time     = 0.0;
    particle.state().m_position = uepm::fbmc::vector3(0.0, 0.0, 0.0);
    particle.state().m_energy   = 0.0;
    particle.update_history();

    particle.state().m_time     = 1.0;
    particle.state().m_position = uepm::fbmc::vector3(10.0, 0.0, 0.0);
    particle.state().m_energy   = 10.0;
    particle.update_history();

    particle.state().m_time     = 3.0;
    particle.state().m_position = uepm::fbmc::vector3(30.0, 0.0, 0.0);
    particle.state().m_energy   = 30.0;
    particle.update_history();

    CHECK(particle.compute_mean_energy() == doctest::Approx(70.0 / 3.0));
    CHECK(particle.compute_mean_energy(1.0) == doctest::Approx(30.0));
    CHECK(particle.compute_mean_energy(0.5) == doctest::Approx(26.0));

    CHECK(particle.extract_global_average_velocity() == doctest::Approx(10.0));
    CHECK(particle.extract_global_average_velocity(1.0) == doctest::Approx(10.0));
    CHECK(particle.extract_global_average_velocity(0.5) == doctest::Approx(10.0));
}

TEST_CASE("FBMC bulk impact-ionization statistics use carrier time and cm^-1 output") {
    uepm::fbmc::impact_ionization_coefficient_statistics stats;
    stats.m_events                         = 20;
    stats.m_carrier_time_s                 = 2.0e-9;
    stats.m_drift_velocity_time_integral_m = 4.0e-4;
    stats.m_endpoint_displacement_m        = 2.0e-4;

    CHECK(stats.event_rate_per_carrier_s_1() == doctest::Approx(1.0e10));
    CHECK(stats.average_drift_velocity_m_per_s() == doctest::Approx(2.0e5));
    CHECK(stats.ionization_coefficient_cm_1() == doctest::Approx(500.0));
    CHECK(stats.endpoint_displacement_coefficient_cm_1() == doctest::Approx(1000.0));
}

TEST_CASE("FBMC bulk impact-ionization statistics are safe without samples") {
    const uepm::fbmc::impact_ionization_coefficient_statistics stats;

    CHECK(stats.event_rate_per_carrier_s_1() == doctest::Approx(0.0));
    CHECK(stats.average_drift_velocity_m_per_s() == doctest::Approx(0.0));
    CHECK(stats.ionization_coefficient_cm_1() == doctest::Approx(0.0));
    CHECK(stats.endpoint_displacement_coefficient_cm_1() == doctest::Approx(0.0));
}

TEST_CASE("FBMC transport configuration validates device-safe null-collision parameters") {
    uepm::fbmc::fbmc_transport_config config;
    CHECK_NOTHROW(config.validate());

    config.m_self_scattering_safety_factor = 0.99;
    CHECK_THROWS_AS(config.validate(), std::invalid_argument);

    config = {};
    config.m_particle_type = uepm::fbmc::particle_type::hole;
    config.m_enable_impact_ionization = true;
    CHECK_NOTHROW(config.validate());

    config = {};
    config.m_impurity_scattering_rate_s_1 = -1.0;
    CHECK_THROWS_AS(config.validate(), std::invalid_argument);
}

TEST_CASE("FBMC device options validate time, field units, and implemented boundary models") {
    uepm::fbmc::options_device_FBMC options;
    CHECK_NOTHROW(options.validate());

    options.m_time_step_s = 0.0;
    CHECK_THROWS_AS(options.validate(), std::invalid_argument);

    options = {};
    options.m_device_field_to_V_per_m = 0.0;
    CHECK_THROWS_AS(options.validate(), std::invalid_argument);

    options = {};
    options.m_boundary_reflection_model = uepm::mesh::boundary_reflection_model::specular;
    CHECK_NOTHROW(options.validate());

    options.m_maximum_geometry_subsegment_time_s = 0.0;
    CHECK_THROWS_AS(options.validate(), std::invalid_argument);
}

TEST_CASE("FBMC device YAML template round trips through the frozen-field runner configuration") {
    const auto filename = std::filesystem::temp_directory_path() / "uepm_fbmc_device_config_test.yaml";
    uepm::fbmc::write_basic_fbmc_device_config(filename);
    const auto config = uepm::fbmc::load_fbmc_device_config(filename);

    CHECK(config.m_material_symbol == "Si");
    CHECK(config.m_options.m_boundary_reflection_model == uepm::mesh::boundary_reflection_model::specular);
    CHECK(config.m_options.m_enable_impact_ionization);
    CHECK(config.m_options.m_maximum_geometry_subsegment_time_s == doctest::Approx(1.0e-16));
    CHECK(config.m_collecting_contacts.size() == 2);
    CHECK(config.m_initial_electrons == 1);
    CHECK(config.m_export_frequency == 1000);
    CHECK(config.m_export_time_steps);

    std::filesystem::remove(filename);
}

TEST_CASE("FBMC reads shared configuration and rejects legacy keys") {
    const auto filename = std::filesystem::temp_directory_path() / "uepm_fbmc_device_shared_config_test.yaml";
    {
        std::ofstream out(filename);
        out << R"(input: {device_mesh: device.msh}
fbmc: {bz_mesh: bands.msh}
contacts:
  collecting: {anode: true, cathode: false}
particles:
  initial_electrons: 3
  initial_position: {x_um: 0.25}
  contact_injection_distribution: maxwellian
contact_injections:
  - {contact: anode, particles_per_second: 2.0e12}
geometry_2d: {effective_depth_um: 2.5}
scheduled_injection:
  enabled: true
  time_s: 1e-15
  position: {x_um: 0.5}
  type: h
output: {visualization: {enabled: false, frequency: 1}, trajectories: {enabled: true}}
)";
    }
    const auto config = uepm::fbmc::load_fbmc_device_config(filename);
    CHECK(config.m_export_frequency == 1);
    CHECK_FALSE(config.m_export_time_steps);
    CHECK_FALSE(config.m_options.m_keep_particle_history); // DeviceIO streams trajectories independently.
    CHECK(config.m_collecting_contacts == std::vector<std::string>{"anode"});
    CHECK(config.m_initial_electrons == 3);
    CHECK(config.m_initial_position_um.x() == 0.25);
    CHECK(config.m_options.m_contact_injection_distribution == uepm::fbmc::contact_injection_distribution::maxwellian);
    REQUIRE(config.m_options.m_contact_injection_sources.size() == 1);
    CHECK(config.m_options.m_contact_injection_sources.front().m_contact_name == "anode");
    CHECK(config.m_effective_depth_um == 2.5);
    REQUIRE(config.m_options.m_scheduled_injections.size() == 1);
    CHECK(config.m_options.m_scheduled_injections.front().m_particle_type == uepm::fbmc::particle_type::hole);

    {
        std::ofstream out(filename);
        out << "input: {device_mesh: device.msh, bz_mesh: bands.msh}\nrun: {export_frequency: 25}\n";
    }
    CHECK_THROWS_AS(uepm::fbmc::load_fbmc_device_config(filename), std::invalid_argument);
    std::filesystem::remove(filename);
}

TEST_CASE("FBMC exports mesh diagnostics and VTK metadata even with an empty particle ensemble") {
    uepm::file::msh_file input(std::string(PROJECT_SRC_DIR) + "/examples/PBMC/PN/pn_2d.msh");
    input.read_mesh();
    const uepm::device::device device(input.get_p_mesh());
    uepm::mesh_bz::ElectronPhonon bands(uepm::pseudopotential::epm_material{});
    bands.set_particle_type(uepm::mesh_bz::MeshParticleType::conduction);
    uepm::fbmc::options_device_FBMC options;
    options.m_impurity_scattering_rate_s_1 = 1.0e12;
    options.m_use_constant_electric_field = true;
    options.m_constant_electric_field_V_per_m = {1500.0, 0.0, 0.0};
    const uepm::fbmc::device_fbmc_simulation simulation(device, &bands, options);
    const auto base = std::filesystem::temp_directory_path() / "uepm_fbmc_snapshot_test";
    uepm::device_io::VisualizationOptions settings;
    settings.depth_um = 2.5;
    settings.method = uepm::device_io::Method::FBMC;
    settings.constant_field_V_per_m = uepm::device_io::Components{1500, 0, 0};
    uepm::device_io::Visualization output(base, settings);
    output.frame(0, 0, *input.get_p_mesh(), [&](auto& sink) { simulation.write_particles(sink); });
    const auto vtp = base / "particles/particles_000000000000.vtp";
    const auto vtu = base / "mesh/mesh_000000000000.vtu";
    const auto pvd = base / "test.pvd";
    uepm::file::write_vtk_time_collection(pvd, {{2.0e-15, "second.vtp"}, {1.0e-15, "first.vtp"}});

    const auto read_file = [](const auto& path) {
        std::ifstream input_file(path);
        std::ostringstream contents;
        contents << input_file.rdbuf();
        return contents.str();
    };
    const auto scene = read_file(base / "open_scene.py");
    REQUIRE(scene.find("def refresh_scene()") != std::string::npos);
    const auto mesh_index = base / "mesh/mesh.pvd";
    const auto particle_index = base / "particles/particles.pvd";
    CHECK(read_file(mesh_index).find(vtu.filename().string()) != std::string::npos);
    CHECK(read_file(particle_index).find(vtp.filename().string()) != std::string::npos);
    output.frame(2, 2e-15, *input.get_p_mesh(), [&](auto& sink) { simulation.write_particles(sink); });
    CHECK(read_file(mesh_index).find("mesh_000000000002.vtu") != std::string::npos);
    CHECK(read_file(particle_index).find("particles_000000000002.vtp") != std::string::npos);
    CHECK(read_file(base / "open_scene.py") == scene);
    CHECK_THROWS(output.frame(3, 3e-15, *input.get_p_mesh(), [](auto&) { throw std::runtime_error("incomplete"); }));
    CHECK(read_file(mesh_index).find("mesh_000000000003.vtu") == std::string::npos);
    CHECK(read_file(particle_index).find("particles_000000000003.vtp") == std::string::npos);
    const auto particles = read_file(vtp);
    CHECK(particles.find("NumberOfPoints=\"0\"") != std::string::npos);
    CHECK(particles.find("GlobalIds=\"particle_index\"") != std::string::npos);
    CHECK(particles.find("Name=\"velocity_m_per_s\"") != std::string::npos);
    CHECK(particles.find("Name=\"band_index\"") != std::string::npos);
    const auto mesh = read_file(vtu);
    CHECK(mesh.find("Name=\"current_density_A_per_m2\"") != std::string::npos);
    CHECK(mesh.find("Name=\"cell_electric_field_V_per_m\" NumberOfComponents=\"3\" format=\"ascii\">\n1500 0 0") !=
          std::string::npos);
    const auto series = read_file(pvd);
    CHECK(series.find("file=\"first.vtp\"") < series.find("file=\"second.vtp\""));
    CHECK(series.find("file=\"second.vtp\"") != std::string::npos);

    std::filesystem::remove_all(base);
}

TEST_CASE("FBMC Poisson reproduces electrode fields and updates them after mobile charge deposition") {
    const auto verify = [](const std::string& path, bool is_2d, const std::string& low, const std::string& high) {
        uepm::file::msh_file input(std::string(PROJECT_SRC_DIR) + path);
        input.read_mesh();
        auto& mesh = *input.get_p_mesh();
        uepm::physics::material_database materials;
        materials.add({.name = is_2d ? "Silicon" : "bulk", .symbol = "Si", .static_relative_permittivity = 11.7});
        uepm::fbmc::fbmc_poisson_config config;
        config.contact_voltages_V = {{low, 0.0}, {high, 1.0}};
        config.ramo_electrode = high;
        config.frequency = 2;
        config.effective_depth_um = 2.0;
        config.schedule = {{0, {{high, 1.0}}}, {5e-15, {{high, 2.0}}}};
        config.contact_voltages_V[high] = 0;
        uepm::fbmc::fbmc_device_poisson poisson(mesh, materials, config);
        const uepm::mesh::vector3 probe = is_2d ? uepm::mesh::vector3{0.24, 0.12, 0.0}
                                                : uepm::mesh::vector3{0.47, 0.49, 0.51};
        auto* element = mesh.find_element_at_location(probe);
        REQUIRE(element != nullptr);
        poisson.accumulate({}, 1.0e-15);
        poisson.update_if_due(true);
        const auto initial = element->interpolate_electric_field_at_location(probe);
        CHECK((is_2d ? initial.x() : initial.z()) == doctest::Approx(is_2d ? -2.0e4 : -1.0e4).epsilon(1.0e-6));
        const auto potential = element->interpolate_scalar_at_location("PoissonSolution", probe);
        CHECK(potential == doctest::Approx(is_2d ? 0.48 : 0.51).epsilon(1.0e-6));
        const auto weighting = element->interpolate_vector_at_location("RamoUnitaryPotential_gradient", probe);
        CHECK((initial - weighting).norm() < 1.0e-5);

        uepm::fbmc::device_fbmc_particle electron{
            .m_carrier = uepm::fbmc::particle(0, uepm::fbmc::particle_type::electron, nullptr),
            .m_containing_element = element,
            .m_weight = 10.0};
        poisson.accumulate(std::span(&electron, 1), 1.0e-15);
        poisson.update_if_due(false);
        CHECK(element->interpolate_scalar_at_location("PoissonSolution", probe) == potential);
        poisson.accumulate({}, 2.0e-15);
        poisson.update_if_due(false);
        CHECK(element->interpolate_scalar_at_location("PoissonSolution", probe) < potential);
        CHECK((element->interpolate_electric_field_at_location(probe) - initial).norm() > 1.0e-4);
        CHECK(element->get_vertices().front()->get_electron_density() > 0.0);
        CHECK(element->get_n_charge() == 0.0);

        poisson.accumulate({}, 1.0e-15);
        poisson.update_if_due(true);
        CHECK(element->interpolate_scalar_at_location("PoissonSolution", probe) == doctest::Approx(potential));
        CHECK(element->get_vertices().front()->get_electron_density() == 0.0);

        // A scheduled step interrupts a partially accumulated charge window.
        CHECK(poisson.applied_voltages().at(high) == 1.0);
        double duration = 0;
        poisson.accumulate({}, 1e-15);
        poisson.update_if_due(false, [&](double dt) { duration = dt; }, 5e-15);
        CHECK(duration == 1e-15);
        CHECK(poisson.applied_voltages().at(high) == 2.0);
        CHECK(element->interpolate_scalar_at_location("PoissonSolution", probe) == doctest::Approx(2 * potential));
        CHECK((element->interpolate_vector_at_location("RamoUnitaryPotential_gradient", probe) - weighting).norm() < 1e-5);
    };
    SUBCASE("2D PN mesh") { verify("/examples/PBMC/PN/pn_2d.msh", true, "cathode", "anode"); }
    SUBCASE("3D cube mesh") { verify("/tests/test_data/cube.msh", false, "z_min", "z_max"); }
}

TEST_CASE("FBMC selects self consistency with the PBMC Poisson and contact YAML keys") {
    const auto filename = std::filesystem::temp_directory_path() / "uepm_fbmc_poisson_config_test.yaml";
    {
        std::ofstream out(filename);
        out << R"(input: {device_mesh: device.msh}
fbmc: {bz_mesh: bands.msh}
poisson:
  enabled: true
  frequency: 3
  mixing: {enabled: true, old_solution_fraction: 0.3}
contacts:
  voltages_V: {anode: 0.2, cathode: 0}
  ramo_electrode: anode
geometry_2d: {effective_depth_um: 2}
)";
    }
    const auto config = uepm::fbmc::load_fbmc_device_config(filename);
    CHECK_FALSE(config.m_frozen_field_mode);
    CHECK(config.m_poisson.frequency == 3);
    CHECK(config.m_poisson.contact_voltages_V.at("anode") == 0.2);
    CHECK(config.m_poisson.ramo_electrode == "anode");
    CHECK(config.m_poisson.old_potential_fraction == 0.3);
    CHECK(config.m_poisson.effective_depth_um == 2.0);
    std::filesystem::remove(filename);
}

TEST_CASE("A moving FBMC carrier sees the self-consistent field on the next transport step") {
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
            for (auto& vertex : m_list_vertices) vertex.set_nb_electron_phonon_rates(1);
            compute_min_max_energies_at_tetras();
            compute_energy_gradient_at_tetras();
            for (auto& tetra : m_list_tetrahedra) tetra.pre_compute_sorted_slots_per_band();
            recompute_tetra_ordered_energies();
            build_search_tree();
        }
    };
    const uepm::physics::material_repository repository;
    uepm::pseudopotential::Materials material;
    material.load_material(repository, "Si", "chel");
    test_bands bands(material.materials.at("Si"));
    uepm::file::msh_file input(std::string(PROJECT_SRC_DIR) + "/examples/PBMC/PN/pn_2d.msh");
    input.read_mesh();
    uepm::device::device device(input.get_p_mesh());
    uepm::fbmc::options_device_FBMC options;
    options.m_impurity_scattering_rate_s_1 = 1.0;
    SUBCASE("Contact injection records the inward thermal state and signed charge") {
        device.add_contact("cathode", {-1.0e-8, 0.0, 0.0}, {1.0e-8, 0.25, 0.0});
        options.m_time_step_s = 1.0e-14;
        options.m_final_time_s = 2.0e-14;
        options.m_use_constant_electric_field = true;
        options.m_keep_particle_history = true;
        options.m_contact_injection_sources.push_back({
            .m_position_um = {0.24, 0.12, 0.0},
            .m_inward_direction = {1.0, 0.0, 0.0},
            .m_particles_per_second = 4.05e15,
            .m_weight = 2.0,
            .m_contact_name = "cathode",
        });
        uepm::fbmc::device_fbmc_simulation simulation(device, &bands, options);
        simulation.advance_particles_one_time_step();
        REQUIRE(simulation.number_of_electrons() == 40);
        bool oblique_birth = false;
        for (const auto& entry : simulation.particles()) {
            const auto& history = entry.m_carrier.get_history();
            REQUIRE(history.get_number_of_steps() == 2);
            const auto& velocity = history.m_velocities.front();
            CHECK(history.m_time_history.front() == 0.0);
            CHECK(velocity.x() > 0.0);
            oblique_birth = oblique_birth || velocity.x() / velocity.norm() < 0.9;
        }
        CHECK(oblique_birth);
        const auto& sample = simulation.history().back();
        const double charge = -80.0 * uepm::constants::q_e;
        CHECK(simulation.statistics().m_injected_particles_per_contact.at(0) == 40);
        CHECK(sample.m_cumulative_injected_contact_charge_C.at(0) / charge == doctest::Approx(1.0));
        CHECK(sample.m_injected_contact_currents_A.at(0) / (charge / options.m_time_step_s) == doctest::Approx(1.0));
        CHECK(sample.m_collected_contact_currents_A.at(0) == 0.0);
    }
    SUBCASE("Impact pairs are born at the synchronized step boundary") {
        test_bands holes(material.materials.at("Si"), uepm::mesh_bz::MeshParticleType::valence);
        options.m_enable_impact_ionization = true;
        options.m_impact_ionization_model = {1.0e15, 0.0, 0.0};
        options.m_max_number_particles = 3;
        options.m_time_step_s = 1.0e-14;
        options.m_final_time_s = options.m_time_step_s;
        options.m_use_constant_electric_field = true;
        options.m_keep_particle_history = true;
        uepm::fbmc::device_fbmc_simulation simulation(device, &bands, &holes, options);
        simulation.add_particle_at_position({0.24, 0.12, 0.0});
        simulation.advance_particles_one_time_step();
        REQUIRE(simulation.number_of_particles() == 3);
        for (const auto& entry : simulation.particles()) {
            CHECK(entry.m_carrier.state().m_time == simulation.time_s());
        }
    }
    SUBCASE("A carrier accelerates in the self-consistent field") {
        options.m_final_time_s = 2.0 * options.m_time_step_s;
        uepm::fbmc::device_fbmc_simulation simulation(device, &bands, options);
        CHECK_THROWS_WITH_AS(simulation.add_particle_at_position({2.0, 0.5, 0.0}),
                             "FBMC particle position (2, 0.5, 0) um is outside the device mesh",
                             std::invalid_argument);
        CHECK(simulation.number_of_particles() == 0);
        simulation.add_particle_at_position({0.24, 0.12, 0.0}, 10.0);

        uepm::fbmc::fbmc_poisson_config poisson;
        poisson.contact_voltages_V = {{"cathode", 0.0}, {"anode", 0.2}};
        poisson.ramo_electrode = "anode";
        poisson.frequency = 1;
        simulation.enable_self_consistency(repository.load_all_materials(), poisson);
        const auto& initial_particle = simulation.particles().front().m_carrier.state();
        const auto initial_current = simulation.history().front().m_ramo_electron_current_A;
        const double expected_current = 10.0 * uepm::constants::q_e * 2.0e6 * initial_particle.m_velocity.x();
        CHECK(initial_current == doctest::Approx(expected_current).epsilon(1.0e-6).scale(0.0));
        const auto initial_k = simulation.particles().front().m_carrier.state().m_k_vector;
        simulation.advance_particles_one_time_step();
        REQUIRE(simulation.number_of_particles() == 1);
        CHECK(simulation.particles().front().m_carrier.state().m_k_vector.x() > initial_k.x());
        CHECK(simulation.statistics().m_real_scattering_events == 0);
        simulation.run();
        CHECK(simulation.iteration() == 2);
        CHECK(simulation.time_s() == options.m_final_time_s);
    }
}
