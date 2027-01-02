#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include <limits>
#include <vector>

#include "device_particles.hpp"
#include "device_trajectories.hpp"

namespace {
using namespace uepm::device_io;

TEST_CASE("one particle snapshot round-trips mixed transport models and sparse IDs") {
    const auto     path = "mixed_particles.csv";
    ParticleWriter writer(path);
    ParticleState  row{7, false, 1.25, 1.25e-14, {0.1, 0.02, 0.0}, {-500, 300, 10}};
    row.model         = Transport::ADMC;
    row.drift_m_per_s = {1, 2, 3};
    row.mobility      = 0.014;
    row.diffusion     = 0.002;
    writer.write(row);
    row.id        = 42;
    row.model     = Transport::PBMC;
    row.hole      = true;
    row.valley    = 2;
    row.k_per_m   = {-3.456789012345678e8, -1.0, 3.0};
    row.energy_eV = 0.051;
    row.gamma_eV  = 0.055;
    writer.write(row);
    row.id               = 3;
    row.model            = Transport::FBMC;
    row.band             = 4;
    row.last_pbmc_valley = 3;
    writer.write(row);
    writer.finish();

    std::vector<ParticleState> rows;
    read_particles(path, [&](const auto& p) { rows.push_back(p); });
    REQUIRE(rows.size() == 3);
    CHECK(rows[0].model == Transport::ADMC);
    CHECK(rows[0].mobility == 0.014);
    CHECK(rows[0].drift_m_per_s.y == 2);
    CHECK(rows[1].id == 42);
    CHECK(rows[1].model == Transport::PBMC);
    CHECK(rows[1].hole);
    CHECK(rows[1].gamma_eV == 0.055);
    CHECK(rows[1].valley == 2);
    CHECK(rows[2].model == Transport::FBMC);
    CHECK(rows[2].band == 4);
    CHECK(rows[2].last_pbmc_valley.value() == 3);
    CHECK(rows[2].k_per_m.x == row.k_per_m.x);
    CHECK(rows[2].time_s == row.time_s);
    CHECK(rows[2].weight == row.weight);
}

TEST_CASE("invalid particle files are rejected and interrupted writes preserve the last snapshot") {
    const auto     path  = "validated_particles.csv";
    auto           count = [&] { return read_particles(path, [](const auto&) {}); };
    ParticleWriter empty(path);
    empty.finish();
    CHECK(count() == 0);
    ParticleState row{1, false, 1, 1e-14, {}, {}};
    {
        ParticleWriter writer(path);
        writer.write(row);
        row.weight = -1;
        CHECK_THROWS_AS(writer.write(row), std::invalid_argument);
        row.weight = std::numeric_limits<double>::quiet_NaN();
        CHECK_THROWS_AS(writer.write(row), std::invalid_argument);
    }
    CHECK(count() == 0);
    row.weight = 1;
    SUBCASE("duplicate IDs") {
        ParticleWriter writer(path);
        writer.write(row);
        writer.write(row);
        writer.finish();
        CHECK_THROWS_WITH_AS(count(), doctest::Contains("Duplicate particle ID"), std::invalid_argument);
    }
    SUBCASE("inconsistent time") {
        ParticleWriter writer(path);
        writer.write(row);
        ++row.id;
        row.time_s *= 2;
        writer.write(row);
        writer.finish();
        CHECK_THROWS_WITH_AS(count(), doctest::Contains("snapshot times"), std::invalid_argument);
    }
    SUBCASE("incomplete row") {
        std::ofstream(path, std::ios::app) << "1,3,hole,1,1e-14\n";
        CHECK_THROWS_AS(count(), std::invalid_argument);
    }
}
TEST_CASE("trajectories retain within-step events and sample each active particle once") {
    const std::filesystem::path directory = "test_device_trajectories";
    TrajectoryWriter writer(directory);
    ParticleState row{42, false, 1, 0, {}, {}};
    row.model = Transport::PBMC;
    auto sample = [&](ParticleSink& sink) { sink.write(row, nullptr); };
    writer.sample(0, 0, sample);
    writer.inject(99, Transport::ADMC);
    writer.transfer(99, Transport::ADMC, Transport::PBMC);
    writer.collect(99, Transport::PBMC);
    writer.scatter(42, Transport::PBMC, false);
    writer.transfer(42, Transport::PBMC, Transport::FBMC);
    writer.scatter(42, Transport::FBMC, true);
    row.time_s = 1;
    row.model = Transport::FBMC;
    writer.sample(1, 1, sample);
    writer.sample(1, 1, sample);
    writer.finish();
    CHECK(writer.rows() == 2);
    CHECK(writer.events() == 7);

    std::ifstream events(directory / "events.csv");
    std::string line;
    for (auto expected : {"step,time_s,particle_id,event,from_model,to_model",
                          "0,0,42,initial,,PBMC",
                          "1,1,99,injection,,ADMC",
                          "1,1,99,transfer,ADMC,PBMC",
                          "1,1,99,collection,PBMC,",
                          "1,1,42,scattering,PBMC,PBMC",
                          "1,1,42,transfer,PBMC,FBMC",
                          "1,1,42,impact_ionization,FBMC,FBMC"}) {
        REQUIRE(std::getline(events, line).good());
        CHECK(line == expected);
    }
    CHECK_FALSE(std::getline(events, line).good());
}
}  // namespace
