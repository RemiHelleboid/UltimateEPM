#include "device_trajectories.hpp"

#include <fmt/format.h>

namespace uepm::device_io {
namespace {
const char* name(Transport model) {
    switch (model) {
        case Transport::ADMC:
            return "ADMC";
        case Transport::PBMC:
            return "PBMC";
        case Transport::FBMC:
            return "FBMC";
    }
    throw std::logic_error("Unknown particle model");
}
}  // namespace

TrajectoryWriter::TrajectoryWriter(const std::filesystem::path& directory) : particles_(directory / "particles.csv") {
    const auto     path   = directory / "events.csv";
    constexpr auto header = "step,time_s,particle_id,event,from_model,to_model";
    std::string    first;
    if (std::filesystem::is_symlink(path) ||
        (std::filesystem::exists(path) &&
         (!std::filesystem::is_regular_file(path) || !std::getline(std::ifstream(path), first) || first != header))) {
        throw std::runtime_error("Trajectory path already in use: " + path.string());
    }
    events_.exceptions(std::ios::badbit | std::ios::failbit);
    events_.open(path);
    events_ << header << '\n';
}

void TrajectoryWriter::inject(std::size_t id, Transport model) {
    if (step_) {
        pending_.push_back({id, "injection", {}, model});
    }
}
void TrajectoryWriter::collect(std::size_t id, Transport model) {
    if (step_) {
        pending_.push_back({id, "collection", model, {}});
    }
}
void TrajectoryWriter::transfer(std::size_t id, Transport from, Transport to) {
    if (step_) {
        pending_.push_back({id, "transfer", from, to});
    }
}
void TrajectoryWriter::scatter(std::size_t id, Transport model, bool impact) {
    if (step_) {
        pending_.push_back({id, impact ? "impact_ionization" : "scattering", model, model});
    }
}

void TrajectoryWriter::event(std::size_t id, const char* type, const char* before, const char* after) {
    events_ << fmt::format("{},{},{},{},{},{}\n", *step_, time_s_, id, type, before, after);
    ++event_count_;
}

void TrajectoryWriter::write(const ParticleState& row, const mesh::element* element) {
    if (!current_.emplace(row.id, row.model).second) {
        throw std::logic_error("Duplicate active particle ID");
    }
    auto it = previous_.find(row.id);
    if (it == previous_.end()) {
        event(row.id, *step_ == 0 ? "initial" : "created", "", name(row.model));
    } else if (it->second != row.model) {
        event(row.id, "transfer", name(it->second), name(row.model));
    }
    particles_.write(row, element);
    ++rows_;
}

void TrajectoryWriter::sample(std::size_t step, double time_s, const std::function<void(ParticleSink&)>& enumerate) {
    if (step_ == step) {
        return;
    }
    step_   = step;
    time_s_ = time_s;
    for (const auto& e : pending_) {
        event(e.id, e.type, e.from ? name(*e.from) : "", e.to ? name(*e.to) : "");
        // Reconcile observed changes with the active population below.
        if (e.from == e.to) {
            continue;
        }
        if (e.to) {
            previous_[e.id] = *e.to;
        } else {
            previous_.erase(e.id);
        }
    }
    pending_.clear();
    enumerate(*this);
    for (const auto& [id, model] : previous_) {
        if (!current_.contains(id)) {
            event(id, "removed", name(model), "");
        }
    }
    previous_.swap(current_);
    current_.clear();
}

void TrajectoryWriter::finish() {
    events_.close();
    particles_.finish();
}
}  // namespace uepm::device_io
