#pragma once

#include <cstddef>
#include <string>

#include "effective_mass.hpp"
#include "epm_material.hpp"

namespace uepm::pseudopotential {

struct band_edge {
    std::string      label;
    Vector3D<double> k_reduced;
    std::size_t      band_index = 0;
    double           energy_eV  = 0.0;
};

struct edge_report {
    band_edge vbm;
    band_edge cbm;
    band_edge gamma_vbm;
    band_edge gamma_cbm;
    band_edge x_cbm;
    band_edge l_cbm;
    band_edge delta_cbm;
    double    indirect_gap_eV = 0.0;
    double    gamma_gap_eV    = 0.0;
};

struct epm_sampling_options {
    int  nearest_neighbors = 10;
    int  threads           = 1;
    bool nonlocal          = false;
    bool soc               = false;
};

struct valley_options {
    int            band              = 4;
    band_edge_kind edge              = band_edge_kind::minimum;
    double         mass_radius       = 0.01;
    int            mass_shells       = 2;
    double         radius            = 0.04;
    int            shells            = 4;
    double         alpha_max_energy  = 0.3;
    bool           clamp_nonnegative = true;
};

edge_report compute_band_edges(const epm_material&         material,
                               const epm_sampling_options& options,
                               int                         nbands,
                               int                         valence_band,
                               int                         conduction_band,
                               int                         delta_samples);

effective_mass_fit_result fit_epm_valley(const epm_material&         material,
                                         const epm_sampling_options& options,
                                         const Vector3D<double>&     k0,
                                         const valley_options&       valley);

}  // namespace uepm::pseudopotential
