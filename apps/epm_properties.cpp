#include "epm_properties.hpp"

#include <fmt/format.h>
#include <tclap/CmdLine.h>

#include <cmath>
#include <cstddef>
#include <fstream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>

#include "Vector3D.h"
#include "epm_material.hpp"
#include "materials.hpp"

namespace {

using uepm::pseudopotential::band_edge;
using uepm::pseudopotential::edge_report;

Vector3D<double> parse_kpoint(const std::string& value) {
    std::istringstream input(value);
    double             x, y, z;
    char               sep1, sep2;
    if (!(input >> x >> sep1 >> y >> sep2 >> z) || sep1 != ',' || sep2 != ',' || !(input >> std::ws).eof() ||
        !std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z)) {
        throw std::invalid_argument("k-point must have the form kx,ky,kz");
    }
    return Vector3D<double>(x, y, z);
}

void print_edge(const std::string& name, const band_edge& edge, double vbm_eV) {
    fmt::print("  {}: band {} at {} k=({:.8g}, {:.8g}, {:.8g}) raw={:.8g} eV rel_vbm={:.8g} eV\n",
               name,
               edge.band_index,
               edge.label,
               edge.k_reduced.X,
               edge.k_reduced.Y,
               edge.k_reduced.Z,
               edge.energy_eV,
               edge.energy_eV - vbm_eV);
}

void print_report(const edge_report& report) {
    fmt::print("Band-edge report\n");
    fmt::print("  indirect gap: {:.8g} eV\n", report.indirect_gap_eV);
    fmt::print("  direct Gamma gap: {:.8g} eV\n", report.gamma_gap_eV);
    print_edge("VBM", report.vbm, report.vbm.energy_eV);
    print_edge("CBM", report.cbm, report.vbm.energy_eV);
    print_edge("Gamma conduction", report.gamma_cbm, report.vbm.energy_eV);
    print_edge("X conduction", report.x_cbm, report.vbm.energy_eV);
    print_edge("L conduction", report.l_cbm, report.vbm.energy_eV);
    print_edge("Delta-line conduction", report.delta_cbm, report.vbm.energy_eV);
}

void write_csv(std::ostream& file, const edge_report& report) {
    const auto write_edge = [&](const std::string& name, const band_edge& edge) {
        file << name << "_label," << edge.label << "\n";
        file << name << "_band," << edge.band_index << "\n";
        file << name << "_kx_reduced," << edge.k_reduced.X << "\n";
        file << name << "_ky_reduced," << edge.k_reduced.Y << "\n";
        file << name << "_kz_reduced," << edge.k_reduced.Z << "\n";
        file << name << "_raw_eV," << edge.energy_eV << "\n";
        file << name << "_rel_vbm_eV," << edge.energy_eV - report.vbm.energy_eV << "\n";
    };

    file << "indirect_gap_eV," << report.indirect_gap_eV << "\n";
    file << "gamma_gap_eV," << report.gamma_gap_eV << "\n";
    write_edge("vbm", report.vbm);
    write_edge("cbm", report.cbm);
    write_edge("gamma_cbm", report.gamma_cbm);
    write_edge("x_cbm", report.x_cbm);
    write_edge("l_cbm", report.l_cbm);
    write_edge("delta_cbm", report.delta_cbm);
}

void write_csv(std::ostream& file, const uepm::pseudopotential::effective_mass_fit_result& result) {
    file << "edge_kind," << uepm::pseudopotential::to_string(result.edge_kind) << "\n";
    file << "k0_x_reduced," << result.k0_reduced.X << "\n";
    file << "k0_y_reduced," << result.k0_reduced.Y << "\n";
    file << "k0_z_reduced," << result.k0_reduced.Z << "\n";
    file << "edge_energy_eV," << result.edge_energy_eV << "\n";
    file << "m1_m0," << result.principal_masses_m0[0] << "\n";
    file << "m2_m0," << result.principal_masses_m0[1] << "\n";
    file << "m3_m0," << result.principal_masses_m0[2] << "\n";
    file << "non_parabolicity_eV_inv," << result.non_parabolicity_eV_inv << "\n";
    file << "mass_rms_error_meV," << result.mass_rms_error_meV << "\n";
    file << "alpha_rms_error_meV," << result.alpha_rms_error_meV << "\n";
    file << "sample_count," << result.sample_count << "\n";
    file << "mass_sample_count," << result.mass_sample_count << "\n";
    file << "alpha_sample_count," << result.alpha_sample_count << "\n";
}

void print_result(const uepm::pseudopotential::effective_mass_fit_result& result) {
    fmt::print("Valley fit ({})\n", uepm::pseudopotential::to_string(result.edge_kind));
    fmt::print("  k0 reduced: ({:.8g}, {:.8g}, {:.8g})\n",
               result.k0_reduced.X,
               result.k0_reduced.Y,
               result.k0_reduced.Z);
    fmt::print("  edge energy: {:.8g} eV\n", result.edge_energy_eV);
    fmt::print("  principal masses: {:.8g}, {:.8g}, {:.8g} m0\n",
               result.principal_masses_m0[0],
               result.principal_masses_m0[1],
               result.principal_masses_m0[2]);
    fmt::print("  non-parabolicity: {:.8g} 1/eV\n", result.non_parabolicity_eV_inv);
    fmt::print("  RMS mass residual: {:.8g} meV over {} mass samples\n",
               result.mass_rms_error_meV,
               result.mass_sample_count);
    fmt::print("  RMS fixed-mass Kane residual: {:.8g} meV over {} alpha samples\n",
               result.alpha_rms_error_meV,
               result.alpha_sample_count);
    if (result.alpha_rms_error_meV > 5.0) {
        fmt::print("  Warning: alpha fit residual is large; shrink --radius or --alpha-max-energy.\n");
    }
    fmt::print("  principal axes are columns:\n");
    for (std::size_t row = 0; row < 3; ++row) {
        fmt::print("    [{: .8g}, {: .8g}, {: .8g}]\n",
                   result.principal_axes[row][0],
                   result.principal_axes[row][1],
                   result.principal_axes[row][2]);
    }
}

}  // namespace

int main(int argc, char* argv[]) try {
    TCLAP::CmdLine cmd("Compute EPM band edges and fit effective masses and Kane non-parabolicity.", ' ', "1.0");
    TCLAP::ValueArg<std::string>
        mode("", "mode", "Compute both (default), edges or valley", false, "both", "string", cmd);
    TCLAP::ValueArg<std::string> arg_material("m", "material", "Material symbol", false, "Si", "string", cmd);
    TCLAP::ValueArg<std::string>
                         arg_epm_set("d", "epm-set", "Named EPM parameter set", false, "local-cohen", "string", cmd);
    TCLAP::ValueArg<int> arg_nbands("b", "nbands", "Number of bands to compute", false, 8, "int", cmd);
    TCLAP::ValueArg<int> arg_vband("v", "valence-band", "Highest valence band index", false, 3, "int", cmd);
    TCLAP::ValueArg<int> arg_cband("c", "conduction-band", "Lowest conduction band index", false, 4, "int", cmd);
    TCLAP::ValueArg<int> arg_delta_samples("", "delta-samples", "Samples on Gamma-X line", false, 401, "int", cmd);
    TCLAP::ValueArg<int> arg_neighbors("n", "nearestNeighbors", "Number of EPM basis shells", false, 10, "int", cmd);
    TCLAP::ValueArg<int> arg_threads("j", "nthreads", "Number of threads", false, 1, "int", cmd);
    TCLAP::ValueArg<std::string> arg_out("o", "out", "Optional CSV output file", false, "", "path", cmd);
    TCLAP::SwitchArg arg_nonlocal("C", "nonlocal-correction", "Enable non-local EPM correction", cmd, false);
    TCLAP::SwitchArg arg_soc("S", "soc", "Enable spin-orbit coupling", cmd, false);

    TCLAP::ValueArg<int>
        arg_band("", "band", "Zero-based band index to fit (default: conduction-band)", false, 4, "int", cmd);
    TCLAP::ValueArg<std::string> arg_k0(
        "",
        "k0",
        "Reduced valley center kx,ky,kz (default: Delta minimum in both mode, 0.85,0,0 in valley mode)",
        false,
        "0.85,0,0",
        "string",
        cmd);
    TCLAP::ValueArg<std::string> arg_edge("e", "edge", "Band edge kind: min or max", false, "min", "string", cmd);
    TCLAP::ValueArg<double>
        arg_radius("", "radius", "Reduced-coordinate alpha sampling radius", false, 0.04, "float", cmd);
    TCLAP::ValueArg<int> arg_shells("", "shells", "Number of alpha stencil shells", false, 4, "int", cmd);
    TCLAP::ValueArg<double>
        arg_mass_radius("", "mass-radius", "Near-edge mass sampling radius", false, 0.01, "float", cmd);
    TCLAP::ValueArg<int>    arg_mass_shells("", "mass-shells", "Number of mass stencil shells", false, 2, "int", cmd);
    TCLAP::ValueArg<double> arg_alpha_max_energy("",
                                                 "alpha-max-energy",
                                                 "Maximum kinetic energy used for alpha fit",
                                                 false,
                                                 0.3,
                                                 "float",
                                                 cmd);
    TCLAP::SwitchArg        arg_allow_negative_alpha("",
                                              "allow-negative-alpha",
                                              "Do not clamp negative alpha to zero",
                                              cmd,
                                              false);

    cmd.parse(argc, argv);

    if (mode.getValue() != "both" && mode.getValue() != "edges" && mode.getValue() != "valley") {
        throw std::invalid_argument("--mode must be both, edges or valley");
    }
    const uepm::physics::material_repository repository;
    uepm::pseudopotential::Materials         materials;
    materials.load_material(repository, arg_material.getValue(), arg_epm_set.getValue());
    const auto& material = materials.materials.at(arg_material.getValue());

    const uepm::pseudopotential::epm_sampling_options sampling{.nearest_neighbors = arg_neighbors.getValue(),
                                                               .threads           = arg_threads.getValue(),
                                                               .nonlocal          = arg_nonlocal.isSet(),
                                                               .soc               = arg_soc.isSet()};

    std::optional<edge_report>                                      edges;
    std::optional<uepm::pseudopotential::effective_mass_fit_result> fit;
    if (mode.getValue() != "valley") {
        edges = compute_band_edges(material,
                                   sampling,
                                   arg_nbands.getValue(),
                                   arg_vband.getValue(),
                                   arg_cband.getValue(),
                                   arg_delta_samples.getValue());
        print_report(*edges);
    }
    if (mode.getValue() != "edges") {
        const auto center = edges && !arg_k0.isSet() ? edges->delta_cbm.k_reduced : parse_kpoint(arg_k0.getValue());
        const uepm::pseudopotential::valley_options valley{
            .band              = arg_band.isSet() ? arg_band.getValue() : arg_cband.getValue(),
            .edge              = uepm::pseudopotential::band_edge_kind_from_string(arg_edge.getValue()),
            .mass_radius       = arg_mass_radius.getValue(),
            .mass_shells       = arg_mass_shells.getValue(),
            .radius            = arg_radius.getValue(),
            .shells            = arg_shells.getValue(),
            .alpha_max_energy  = arg_alpha_max_energy.getValue(),
            .clamp_nonnegative = !arg_allow_negative_alpha.isSet()};
        fit = fit_epm_valley(material, sampling, center, valley);
        print_result(*fit);
    }
    if (!arg_out.getValue().empty()) {
        std::ofstream file(arg_out.getValue());
        if (!file) {
            throw std::runtime_error("cannot open output file '" + arg_out.getValue() + "'");
        }
        file << "quantity,value\n";
        if (edges) {
            write_csv(file, *edges);
        }
        if (fit) {
            write_csv(file, *fit);
        }
        file.close();
        if (!file) {
            throw std::runtime_error("cannot write output file '" + arg_out.getValue() + "'");
        }
        fmt::print("Wrote {}\n", arg_out.getValue());
    }
    return 0;
} catch (const std::exception& error) {
    fmt::print(stderr, "epm_properties: {}\n", error.what());
    return 1;
}
