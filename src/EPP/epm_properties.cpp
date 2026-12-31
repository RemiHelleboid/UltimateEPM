#include "epm_properties.hpp"

#include <fmt/format.h>

#include <limits>
#include <stdexcept>
#include <vector>

#include "BandStructure.h"

namespace uepm::pseudopotential {
namespace {

struct k_sample {
    std::string      label;
    Vector3D<double> k_reduced;
};

std::vector<k_sample> make_samples(int delta_samples) {
    if (delta_samples < 2) {
        throw std::invalid_argument("delta sample count must be at least 2");
    }

    std::vector<k_sample> samples{
        {"Gamma", Vector3D<double>(0.0, 0.0, 0.0)},
        {"X", Vector3D<double>(1.0, 0.0, 0.0)},
        {"L", Vector3D<double>(0.5, 0.5, 0.5)},
    };

    for (int i = 0; i < delta_samples; ++i) {
        const double t = static_cast<double>(i) / static_cast<double>(delta_samples - 1);
        samples.push_back({fmt::format("Delta_{:.8g}", t), Vector3D<double>(t, 0.0, 0.0)});
    }
    return samples;
}

std::size_t find_label(const std::vector<k_sample>& samples, const std::string& label) {
    for (std::size_t i = 0; i < samples.size(); ++i) {
        if (samples[i].label == label) {
            return i;
        }
    }
    throw std::runtime_error("internal error: missing sample label '" + label + "'");
}

band_edge make_edge(const std::vector<k_sample>&            samples,
                    const std::vector<std::vector<double>>& energies,
                    std::size_t                             sample_index,
                    std::size_t                             band_index) {
    return band_edge{samples.at(sample_index).label,
                     samples.at(sample_index).k_reduced,
                     band_index,
                     energies.at(sample_index).at(band_index)};
}

edge_report analyze_edges(const std::vector<k_sample>&            samples,
                          const std::vector<std::vector<double>>& energies,
                          std::size_t                             valence_band,
                          std::size_t                             conduction_band) {
    if (samples.empty() || energies.empty()) {
        throw std::runtime_error("no band samples available");
    }
    if (energies.front().size() <= conduction_band || valence_band >= conduction_band) {
        throw std::invalid_argument("invalid valence/conduction band indices");
    }

    edge_report report;
    report.vbm.energy_eV       = std::numeric_limits<double>::lowest();
    report.cbm.energy_eV       = std::numeric_limits<double>::infinity();
    report.delta_cbm.energy_eV = std::numeric_limits<double>::infinity();

    for (std::size_t i = 0; i < samples.size(); ++i) {
        const auto& bands = energies.at(i);
        for (std::size_t b = 0; b <= valence_band; ++b) {
            if (bands.at(b) > report.vbm.energy_eV) {
                report.vbm = make_edge(samples, energies, i, b);
            }
        }
        if (bands.at(conduction_band) < report.cbm.energy_eV) {
            report.cbm = make_edge(samples, energies, i, conduction_band);
        }
        if (samples[i].label.rfind("Delta_", 0) == 0 && bands.at(conduction_band) < report.delta_cbm.energy_eV) {
            report.delta_cbm = make_edge(samples, energies, i, conduction_band);
        }
    }

    const std::size_t gamma_index = find_label(samples, "Gamma");
    const std::size_t x_index     = find_label(samples, "X");
    const std::size_t l_index     = find_label(samples, "L");

    report.gamma_vbm = make_edge(samples, energies, gamma_index, valence_band);
    report.gamma_cbm = make_edge(samples, energies, gamma_index, conduction_band);
    report.x_cbm     = make_edge(samples, energies, x_index, conduction_band);
    report.l_cbm     = make_edge(samples, energies, l_index, conduction_band);

    report.indirect_gap_eV = report.cbm.energy_eV - report.vbm.energy_eV;
    report.gamma_gap_eV    = report.gamma_cbm.energy_eV - report.gamma_vbm.energy_eV;
    return report;
}

std::vector<Vector3D<double>> make_stencil(const Vector3D<double>& k0, double radius, int shells) {
    if (!(radius > 0.0)) {
        throw std::invalid_argument("radius must be positive");
    }
    if (shells <= 0) {
        throw std::invalid_argument("shell count must be positive");
    }

    std::vector<Vector3D<double>> kpoints;
    kpoints.push_back(k0);
    for (int shell = 1; shell <= shells; ++shell) {
        const double h = radius * static_cast<double>(shell) / static_cast<double>(shells);
        for (int ix = -1; ix <= 1; ++ix) {
            for (int iy = -1; iy <= 1; ++iy) {
                for (int iz = -1; iz <= 1; ++iz) {
                    if (ix == 0 && iy == 0 && iz == 0) {
                        continue;
                    }
                    kpoints.emplace_back(k0.X + h * static_cast<double>(ix),
                                         k0.Y + h * static_cast<double>(iy),
                                         k0.Z + h * static_cast<double>(iz));
                }
            }
        }
    }
    return kpoints;
}

void compute_bands(BandStructure&                       bands,
                   const epm_material&                  material,
                   const epm_sampling_options&          options,
                   const std::vector<Vector3D<double>>& kpoints,
                   std::size_t                          count) {
    if (options.threads <= 0 || options.nearest_neighbors <= 0) {
        throw std::invalid_argument("threads and nearestNeighbors must be positive");
    }
    bands.Initialize(material,
                     count,
                     kpoints,
                     static_cast<unsigned int>(options.nearest_neighbors),
                     options.nonlocal,
                     options.soc);
    bands.Compute_parallel(options.threads);
}

}  // namespace

edge_report compute_band_edges(const epm_material&         material,
                               const epm_sampling_options& options,
                               int                         nbands,
                               int                         valence_band,
                               int                         conduction_band,
                               int                         delta_samples) {
    if (valence_band < 0 || conduction_band <= valence_band || nbands <= conduction_band) {
        throw std::invalid_argument("expected 0 <= valence-band < conduction-band < nbands");
    }
    const auto                    samples = make_samples(delta_samples);
    std::vector<Vector3D<double>> kpoints;
    kpoints.reserve(samples.size());
    for (const auto& sample : samples) {
        kpoints.push_back(sample.k_reduced);
    }

    BandStructure bands;
    compute_bands(bands, material, options, kpoints, nbands);
    return analyze_edges(samples, bands.get_band_energies(), valence_band, conduction_band);
}

effective_mass_fit_result fit_epm_valley(const epm_material&         material,
                                         const epm_sampling_options& options,
                                         const Vector3D<double>&     k0,
                                         const valley_options&       valley) {
    if (valley.band < 0) {
        throw std::invalid_argument("band index must be non-negative");
    }
    // Both stencils start at k0. Evaluate the shared center only once.
    auto       points       = make_stencil(k0, valley.mass_radius, valley.mass_shells);
    const auto mass_count   = points.size();
    const auto alpha_points = make_stencil(k0, valley.radius, valley.shells);
    points.insert(points.end(), alpha_points.begin() + 1, alpha_points.end());
    BandStructure bands;
    compute_bands(bands, material, options, points, static_cast<std::size_t>(valley.band) + 1);

    const auto&                    energies = bands.get_band_energies();
    std::vector<valley_fit_sample> mass, alpha;
    mass.reserve(mass_count);
    alpha.reserve(alpha_points.size());
    for (std::size_t i = 0; i < points.size(); ++i) {
        const valley_fit_sample sample{points[i], energies.at(i).at(valley.band)};
        if (i < mass_count) {
            mass.push_back(sample);
        }
        if (i == 0 || i >= mass_count) {
            alpha.push_back(sample);
        }
    }
    return fit_effective_mass_then_nonparabolicity(mass,
                                                   alpha,
                                                   k0,
                                                   mass.front().energy_eV,
                                                   material.get_lattice_constant_meter(),
                                                   valley.edge,
                                                   valley.alpha_max_energy,
                                                   valley.clamp_nonnegative);
}

}  // namespace uepm::pseudopotential
