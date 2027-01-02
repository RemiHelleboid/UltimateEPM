# UltimateEPM

[![Build and test](https://github.com/RemiHelleboid/UltimateEPM/actions/workflows/ci.yaml/badge.svg)](https://github.com/RemiHelleboid/UltimateEPM/actions/workflows/ci.yaml)
![C++20](https://img.shields.io/badge/C%2B%2B-20-00599C)
[![License](https://img.shields.io/badge/license-GPLv3-blue)](../LICENSE)

**From electronic band structure to semiconductor device simulation**

UltimateEPM is a C++ framework for computing semiconductor band structures with the empirical pseudopotential method (EPM) and simulating carrier transport with Monte Carlo methods. You can trace a band along a crystal symmetry path, use a full Brillouin zone mesh to calculate scattering rates, or follow electrons and holes through a device as their charge changes the electric field.

[Runnable examples](../examples/README.md) · [Quick start](#quick-start) · [Density of states](#density-of-states) · [Bulk transport](#bulk-transport) · [ADMC](#advection-diffusion-monte-carlo) · [Device simulation](#device-simulation) · [Applications](#applications) · [Materials](#materials) · [Project status and roadmap](roadmap.md)

| Silicon band structure | Hybrid Monte Carlo device simulation |
| :---: | :---: |
| ![Silicon band energies along a high-symmetry path](img/band_structure_Si.png) | ![Particles in a device cross section, colored by energy in eV](img/HBMC_00.png) |
| Band energies along a path in reciprocal space | Carrier energies across a device in real space |

## How the calculations fit together

A path through the Brillouin zone is enough to plot a band diagram. For the density of states or full-band transport, sample a volume instead. A parabolic-band device simulation can start directly from a device mesh and material parameters.

```mermaid
flowchart LR
    EPM[Empirical pseudopotentials] --> Path[Band diagram]
    EPM --> BZ[Bands on a 3D mesh]
    BZ --> DOS[Density of states]
    BZ --> Rates[Electron-phonon rates]
    Rates --> FB[Full-band Monte Carlo]
    FB --> Bulk[Bulk transport]
    FB --> Device[Device transport]
    PB[Parabolic-band Monte Carlo] --> Bulk
    PB --> Device
    Mobility[Mobility model] --> AD[Advection-diffusion Monte Carlo]
    AD --> Bulk
    AD --> Device
    Device -->|Charge density| Poisson[Poisson solver]
    Poisson -->|Electric field| Device
```

## Quick start

### Build

Install Git, CMake 3.15 or newer, a C++20 compiler with OpenMP support, and the Gmsh development files (`gmsh.h` and the Gmsh library). CMake downloads Eigen, yaml-cpp, fmt and rapidcsv during configuration. MPI is optional and enables the dielectric function application.

```bash
git clone https://github.com/RemiHelleboid/UltimateEPM.git
cd UltimateEPM
mkdir build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
cmake --build . --parallel 4
```

If Gmsh is installed outside the system search path, set `GMSH_DIR` to its installation prefix before configuring. Stay in `build/` for the examples below.

<details>
<summary>Build options and tests</summary>

| CMake option | Default | Effect |
| --- | --- | --- |
| `ENABLE_MPI_BUILD` | ON | Build `epm_dielectric.epm` when MPI is available |
| `ENABLE_BUILD_TEST` | OFF | Build the test suite |
| `ENABLE_BUILD_DOC` | OFF | Enable Doxygen documentation |
| `ENABLE_MARCH_NATIVE` | ON | Optimize for the build machine's CPU |

```bash
cmake .. -DENABLE_BUILD_TEST=ON -DBUILD_TESTING=ON
cmake --build . --parallel 4
ctest --output-on-failure
```

</details>

### Compute eight silicon bands

Sample 100 points along **L → Γ → X**. The path string uses `G` for Γ.

```bash
./apps/epm_bands.epm \
  -m Si -p LGX -b 8 -N 100 -n 10 -j 4 -r si
```

Open `si/EPM_Si_nb_bands_8_path_LGX_size_basis_137.txt`. The header identifies the symmetry points. Each data row gives eight energies in eV at one k-point, with the valence band maximum set to zero. This example gives a gap of about **1.06 eV** along the sampled path.

To explore a different model, use `-d` to select a [silicon parameter set](../data/materials/Si/epm/). The path application also supports nonlocal corrections (`-C`) and spin–orbit coupling (`-S`) with suitable parameters.

### Band edges and valley properties

From `build/`, compute sampled band gaps and fit effective masses and Kane nonparabolicity at the conduction minimum along Γ–X.

```bash
./apps/epm_properties.epm -m Si -d local-cohen -j 4 -o properties.csv
```

The default `--mode both` passes the sampled Δ minimum directly to the valley fit.
Use `--mode edges` for gaps and extrema alone, or `--mode valley --k0 0.85,0,0`
to fit a specified center in reduced coordinates. Valley-only mode defaults to
`0.85,0,0`. An explicit `--k0` also overrides the fit center in combined mode.
Use `--band` for the zero-based fit index and `-b` / `--nbands` for the number
of bands in the edge search. The Python EPM fitter reads one
`properties_XXXX.csv` per band evaluation.

## Density of states

Generate a Brillouin zone mesh, compute four valence and two conduction bands at its vertices, then integrate over the mesh. Keep the band counts consistent between the last two commands.

```bash
./apps/bz_mesh.epm --mode conduction --level 0 --mesh 0.3 \
  --bz-domain full --nogui -o bz_geometry.msh
./apps/bz_bands.epm -f bz_geometry.msh -m Si -c 2 -v 4 -n 10 \
  --bz-domain full -j 4 -o bz_bands.msh
./apps/bz_dos.epm -f bz_bands.msh -m Si -c 2 -v 4 \
  --bz-domain full -e 200 -j 4
```

Inspect the energy fields in `bz_bands.msh` with Gmsh. The file `DOS_bz_bands.csv` contains an energy column and a density-of-states column for each band. This coarse mesh keeps the example fast. Refine the mesh and check convergence before using the values quantitatively.

<details>
<summary>Explore an isoenergy surface, silicon density of states and dielectric response</summary>

![Rotating constant-energy surface of the fourth band](img/rotation_animation_4th_band_iso.gif)

| Silicon density of states by band | Silicon dielectric function |
| :---: | :---: |
| ![Contributions of individual silicon bands to the density of states](img/silicon_dos_per_band.png) | ![Calculated dielectric function of silicon](img/dielectric_func_Si.png) |

</details>

## Bulk transport

### Advection-diffusion Monte Carlo

Advection–diffusion Monte Carlo (ADMC) advances each carrier by combining drift in the electric field with a random displacement due to diffusion. For silicon, the [Arora–Canali mobility model](../data/materials/Si/admc/arora-canali.yaml) accounts for doping, temperature and field strength. You can run ADMC directly without preparing a Brillouin zone mesh or scattering tables.

Track 10,000 electrons for 10 ps at 300 K in a uniform field of 1,000 V/cm along +x.

```bash
./apps/bulk_admc.epm -p electron -N 10000 -T 300 \
  --doping 1e16 --Ex 1000 -t 1e-11 --dt 1e-13 --seed 1234 \
  --export-displacements -d admc_bulk
```

In `admc_bulk/observables.csv`, look for a **negative electron drift velocity** along x. Compare the three measured diffusion coefficients with the Einstein prediction $D = \mu k_B T / q$, about 0.0029 m²/s for this example. The command accepts fields in V/cm and reports them in V/m. Use `final_displacements.csv` to plot the spread of individual carriers.

### Full-band Monte Carlo

For full-band Monte Carlo (FBMC), start with a mesh containing band energies and gradients. Use `scattering_elph_fbmc.epm` to compute electron–phonon scattering rates, then pass the rates and mesh to `bulk_fbmc.epm`. Keep the carrier type, temperature and band selection consistent across stages.

If you're fitting deformation potentials, export the scattering kernels once. You can then change the deformation potential parameters and regenerate rates without repeating the search for final states.

- [Follow the kernel, rate and bulk transport workflow](elph_fbmc_runtime.md)
- [Inspect the rate fitting script](../examples/bulk/fbmc/rates_fit_workflow.sh)
- [Browse reference data for mobility, drift velocity and mean energy](../examples/references/)

## Device simulation

See the [shared device CLI and YAML guide](device_io.md) to validate inputs, save resolved configurations and run all five methods on one junction.

### PN junction with PBMC

The device solvers couple particle transport to Poisson's equation. Start with the supplied **reverse-biased silicon PN junction** to run a short parabolic-band Monte Carlo (PBMC) calculation. The YAML file locates the device mesh relative to its own directory.

```bash
./apps/device_pbmc.epm -c ../examples/device_simulation/pn_junction/pbmc/pn_reverse.yaml \
  --set simulation.final_time_s=1e-15 \
  --set run.output_directory="$PWD/pn_test"
```

This 1 fs run checks initialization and output. Inspect `observables/history.csv` and `state/particles.csv` in `pn_test/`. Remove the time override to run the configured 10 ps simulation.

Start a new 1 fs run with the saved active particles. The clock and random streams start fresh.

```bash
./apps/device_pbmc.epm -c pn_test/config.yaml --restart pn_test/state/particles.csv -o pn_restarted
```

### PN junction with ADMC

Reuse the same junction mesh, bias and contact settings with the ADMC solver. This short run advances the carriers for ten 1 fs steps and updates the electric field self-consistently.

```bash
./apps/device_admc.epm -c ../examples/device_simulation/pn_junction/pbmc/pn_reverse.yaml \
  --set simulation.final_time_s=1e-14 --set simulation.time_step_s=1e-15 \
  --set transport.impact_ionization=false -o "$PWD/admc_pn"
```

Check `admc_pn/manifest.yaml` for the run settings and `observables/history.csv` for the time evolution. Both junction examples are short startup checks. For a comparison of the two models, choose a common physical duration and check time-step convergence for each solver.

### More device examples

| To explore | Start with |
| --- | --- |
| Forward and reverse bias | [Junction examples for all five methods](../examples/device_simulation/pn_junction/) |
| Gate bias and terminal currents | [nMOS configurations](../examples/device_simulation/nmos/) and [current plotting notebook](../examples/device_simulation/nmos/pbmc/plot_currents.ipynb) |
| Full-band transport in a junction | [FBMC workflow script](../examples/device_simulation/pn_junction/fbmc/run.sh) |
| Switching between PBMC and FBMC in different device regions | [Hybrid Monte Carlo walkthrough](../examples/device_simulation/pn_junction/hbmc/README.md) |

## Applications

Executables are in `apps/`. Use `--help` for the options supported by each application.

| Transport model | Bulk | Self-consistent device |
| --- | --- | --- |
| Full-band Monte Carlo | `bulk_fbmc.epm` | `device_fbmc.epm` |
| Parabolic-band Monte Carlo | `bulk_pbmc.epm` | `device_pbmc.epm` |
| Advection–diffusion Monte Carlo | `bulk_admc.epm` | `device_admc.epm` |
| Hybrid PBMC/FBMC | — | `device_hbmc.epm` |
| Mixed method Monte Carlo | — | `device_mmmc.epm` |

| Calculation | Executables |
| --- | --- |
| Band structure along a symmetry path | `epm_bands.epm` |
| Brillouin zone meshing and band energies | `bz_mesh.epm`, `bz_bands.epm` |
| Band edges and valley fitting | `epm_properties.epm` |
| Eigenstates on original and shifted k-point meshes | `epm_eigenstates.epm` |
| Density of states and dielectric response | `bz_dos.epm`, `epm_dielectric.epm` (MPI) |
| Full-band electron–phonon scattering | `scattering_elph_fbmc.epm` |
| Parabolic-band electron–phonon scattering | `scattering_elph_pbmc.epm` |
| Microscopic impact ionization (experimental, rate calculation incomplete) | `scattering_impact.epm` |

## Materials

Each [material directory](../data/materials/) contains a `material.yaml` file and the parameter sets available for that material. Check the directory for the model you intend to use. For example, [silicon](../data/materials/Si/) has separate parameter sets for electronic structure, electron–phonon scattering and impact ionization.

See the [material database guide](../data/materials/README.md) for the file layout and the [comparison of local and nonlocal band structures](img/bands_many_mat_vert.png) for examples across eight materials.

## Performance

Enable `-DENABLE_BENCHMARKS=ON` and run `cmake --build build --target benchmark` from the repository root to time six applications. See the [benchmark guide](../benchmarks/README.md) for profiles, output checks and build comparisons.

Band energies at different k-points can be computed independently. Use `-j` to set the OpenMP thread count in the band and DOS examples. The [band structure](img/BandsOnBZ_Computation_Time.png) and [DOS](img/DOS_Computation_Time.png) scaling plots show historical measurements. Their MPI curves refer to earlier implementations.

## Scientific references

### Key publications on Monte Carlo transport and SPAD simulation

1. **Space charge and quenching** — R. Helleboid et al., [Modeling and simulation of SPAD quenching including space-charge effect](https://doi.org/10.1088/1361-6463/ae9d86), *Journal of Physics D: Applied Physics* **59**, 365101 (2026). [ResearchGate](https://www.researchgate.net/publication/413588177_Modeling_and_simulation_of_SPAD_quenching_including_space-charge_effect)
2. **Doctoral thesis** — R. Helleboid, [Advanced modeling and simulation of Single-Photon Avalanche Diodes](https://theses.fr/s302725) (2024). [DOI](https://doi.org/10.70675/56cbb37bz7179z4357z91a5z2852363aa0af)
3. **ADMC and avalanche simulation** — R. Helleboid et al., [A Fokker–Planck-based Monte Carlo method for electronic transport and avalanche simulation in single-photon avalanche diodes](https://doi.org/10.1088/1361-6463/ac9b6a), *Journal of Physics D: Applied Physics* **55**, 505102 (2022). [PDF](https://iopscience.iop.org/article/10.1088/1361-6463/ac9b6a/pdf)

### Further reading on carrier transport and SPADs

- **Hot-carrier transport** — R. Helleboid et al., [Full-Band Monte Carlo Study of Hot Carriers for Advection-Diffusion Monte Carlo Simulations](https://doi.org/10.23919/SISPAD57422.2023.10319557), SISPAD (2023).
- **Photon detection and timing** — R. Helleboid et al., [Comprehensive Modeling and Characterization of Photon Detection Efficiency and Jitter Tail in Advanced SPAD Devices](https://doi.org/10.1109/JEDS.2022.3168365), IEEE Journal of the Electron Devices Society (2022).
- **Avalanche breakdown in germanium** — P. Dollfus et al., [Avalanche breakdown and quenching in Ge SPAD using 3D Monte Carlo simulation](https://doi.org/10.1016/j.sse.2022.108361), Solid-State Electronics **194**, 108361 (2022).
- **Quenching in silicon** — T. Cazimajou et al., [Quenching Statistics of Silicon Single Photon Avalanche Diodes](https://doi.org/10.1109/JEDS.2021.3127013), IEEE Journal of the Electron Devices Society (2021).

See [Rémi Helleboid’s ResearchGate profile](https://www.researchgate.net/profile/Remi-Helleboid) for more publications on carrier transport and single-photon avalanche diodes (SPADs).

### Empirical pseudopotentials and electron–phonon coupling

- M. L. Cohen and T. K. Bergstresser, [Band Structures and Pseudopotential Form Factors for Fourteen Semiconductors of the Diamond and Zinc-blende Structures](https://doi.org/10.1103/PhysRev.141.789), Phys. Rev. **141**, 789–796 (1966).
- J. R. Chelikowsky and M. L. Cohen, [Nonlocal pseudopotential calculations for the electronic structure of eleven diamond and zinc-blende semiconductors](https://doi.org/10.1103/PhysRevB.14.556), Phys. Rev. B **14**, 556–582 (1976).
- W. Pötz and P. Vogl, [Theory of optical-phonon deformation potentials in tetrahedral semiconductors](https://doi.org/10.1103/PhysRevB.24.2025), Phys. Rev. B **24**, 2025–2037 (1981).

## Contributing

When proposing a material parameter set, include the source, units and a calculation that others can reproduce. For a numerical issue, include the command, material parameters, mesh or configuration, and the expected and observed results.

## Acknowledgements and license

UltimateEPM began as a fork of Adrian Roman's [EmpiricalPseudopotential](https://github.com/aromanro/EmpiricalPseudopotential). Thanks to Jeremy Grebot for the [Brillouin zone meshing script](https://github.com/JGrebot/fcc-bz-mesh) and to Marco Pala and Alessandro Pilotto for their support with nonlocal corrections.

UltimateEPM is distributed under the [GNU General Public License v3](../LICENSE).
