#pragma once

#include <algorithm>
#include <stdexcept>

namespace uepm::common {

// Advance one carrier to the device-step boundary. A drift callback returns
// false if the carrier was collected. Geometry subdivisions keep the same
// collision draw until it fires or the device step ends.
template <typename DrawFlight, typename Drift, typename Collide>
bool advance_device_free_flights(double duration_s, double max_segment_s,
                                 DrawFlight&& draw_flight, Drift&& drift, Collide&& collide) {
    double step_remaining_s = duration_s;
    while (step_remaining_s > 0.0) {
        const double flight_s = draw_flight();
        if (!(flight_s > 0.0)) {
            throw std::runtime_error("Device free-flight draw must be positive");
        }
        const bool collision_due = flight_s <= step_remaining_s;
        const double elapsed_s = std::min(flight_s, step_remaining_s);
        const double next_remaining_s = step_remaining_s - elapsed_s;
        if (next_remaining_s == step_remaining_s) {
            throw std::runtime_error("Device free flight is below timestep resolution");
        }
        double flight_remaining_s = elapsed_s;
        while (flight_remaining_s > 0.0) {
            const double segment_s = std::min(flight_remaining_s, max_segment_s);
            if (!drift(segment_s)) return false;
            const double next_segment_remaining_s = flight_remaining_s - segment_s;
            if (next_segment_remaining_s == flight_remaining_s) {
                throw std::runtime_error("Device drift segment is below free-flight resolution");
            }
            flight_remaining_s = next_segment_remaining_s;
        }

        if (collision_due) collide();
        step_remaining_s = next_remaining_s;
    }
    return true;
}

}  // namespace uepm::common
