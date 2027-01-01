#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "device_history.hpp"

namespace {
using namespace uepm::device_io;

std::vector<std::string> lines(const std::filesystem::path& path) {
    std::ifstream            input(path);
    std::vector<std::string> rows;
    for (std::string line; std::getline(input, line);) {
        rows.push_back(line);
    }
    return rows;
}

TEST_CASE("contact windows interpolate skipped samples and retain the final step") {
    HistoryWriter writer("unified_interpolation", 3, 1, 2);
    HistorySample s;
    auto&         contact = s.contacts["a,\"b"];
    contact.voltage_V     = 1;
    auto record           = [&](double time, double collected, double injected) {
        ++s.step;
        s.time_s       = time;
        contact.charge = ContactCharge{collected, injected, collected};
        writer.record(s);
    };
    record(1, -2, 0);
    record(3, -6, 2);
    record(4, -10, 3);
    // At t=2 the interpolated collected and injected charges are -4 and 1.
    const auto live = lines("unified_interpolation/contacts.csv");
    REQUIRE(live.size() == 3);
    CHECK(live[1] == "1,1,\"a,\"\"b\",1,-2,0,-2,-2,0,-2,1,-2,0");
    CHECK(live[2] == "3,4,\"a,\"\"b\",1,-3,1,-4,-10,3,-13,2,-3,0");
    record(5, -12, 4);
    writer.finish();
    CHECK(writer.rows() == 3);
    CHECK(lines("unified_interpolation/history.csv").size() == 4);
    CHECK(lines("unified_interpolation/contacts.csv").back() == "4,5,\"a,\"\"b\",1,-3,1,-4,-12,4,-16,2,-3,0");
}

TEST_CASE("zero window uses one step and voltage-only contacts have no flow") {
    HistoryWriter writer("unified_one_step", 1, 100, 0);
    HistorySample s;
    s.set_contacts({"gate"}, {2}, {"drain"}, {0}, {0});
    writer.record(s);
    s.step                     = 1;
    s.time_s                   = 2;
    s.contacts["drain"].charge = ContactCharge{0, -4};
    writer.record(s);
    CHECK_THROWS_AS(writer.record(s), std::runtime_error);
    writer.finish();
    const auto csv = lines("unified_one_step/contacts.csv");
    REQUIRE(csv.size() == 5);
    CHECK(csv[1] == "0,0,drain,nan,nan,nan,nan,0,0,0,0,nan,nan");
    CHECK(csv[3] == "1,2,drain,nan,0,-2,2,0,-4,4,2,0,0");
    CHECK(csv[4] == "1,2,gate,2,nan,nan,nan,nan,nan,nan,nan,nan,nan");
}

TEST_CASE("empty simulations still publish both headers") {
    HistoryWriter writer("unified_empty", 1, 1, 0);
    writer.finish();
    const auto history  = lines("unified_empty/history.csv");
    const auto contacts = lines("unified_empty/contacts.csv");
    REQUIRE(history.size() == 1);
    REQUIRE(contacts.size() == 1);
    CHECK(history.front().starts_with("step,time_s,electron_count,hole_count,"));
    CHECK(contacts.front().starts_with("step,time_s,contact,voltage_V,"));
}
}  // namespace
