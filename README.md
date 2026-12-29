# UltimateEPM

[![Build](https://github.com/RemiHelleboid/UltimateEPM/actions/workflows/ci_comp.yaml/badge.svg)](https://github.com/RemiHelleboid/UltimateEPM/actions/workflows/ci_comp.yaml)
[![Unit tests](https://github.com/RemiHelleboid/UltimateEPM/actions/workflows/ci.yaml/badge.svg)](https://github.com/RemiHelleboid/UltimateEPM/actions/workflows/ci.yaml)
![C++20](https://img.shields.io/badge/C%2B%2B-20-00599C)
[![License](https://img.shields.io/badge/license-GPLv3-blue)](LICENSE)

**From electronic band structure to semiconductor device simulation**

UltimateEPM is a C++ framework for computing semiconductor band structures with the empirical pseudopotential method (EPM) and simulating carrier transport with Monte Carlo methods. You can trace a band along a crystal symmetry path, use a full Brillouin zone mesh to calculate scattering rates, or follow electrons and holes through a device as their charge changes the electric field.

[Quick start](#quick-start) · [Density of states](#density-of-states) · [Bulk transport](#bulk-transport) · [ADMC](#advection-diffusion-monte-carlo) · [Device simulation](#device-simulation) · [Applications](#applications) · [Materials](#materials)

|                             Silicon band structure                             |                       Hybrid Monte Carlo device simulation                       |
| :----------------------------------------------------------------------------: | :------------------------------------------------------------------------------: |
| ![Silicon band energies along a high-symmetry path](doc/img/band_structure_Si.png) | ![Particles in a device cross section, colored by energy in eV](doc/img/HBMC_00.png) |
|                 Band energies along a path in reciprocal space                 |                  Carrier energies across a device in real space                  |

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
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
```

If Gmsh is installed outside the system search path, set `GMSH_DIR` to its installation prefix before configuring. Run the examples below from the repository root.

<details>
<summary>Build options and tests</summary>

| CMake option          | Default | Effect                                    |
| --------------------- | ------- | ----------------------------------------- |
| `ENABLE_MPI_BUILD`    | ON      | Build `epsilon.epm` when MPI is available |
| `ENABLE_BUILD_TEST`   | OFF     | Build the test suite                      |
| `ENABLE_BUILD_DOC`    | OFF     | Enable Doxygen documentation              |
| `ENABLE_MARCH_NATIVE` | ON      | Optimize for the build machine's CPU      |

```bash
cmake -S . -B build -DENABLE_BUILD_TEST=ON
cmake --build build --parallel 4
(cd build && ctest --output-on-failure)
```

</details>

### Compute eight silicon bands

Sample 100 points along **L → Γ → X**. The path string uses `G` for Γ.

```bash
./build/apps/EmpiricalPseudoPotentialMain \
  -m Si -p LGX -b 8 -N 100 -n 10 -j 4 -r build/si
```

Open `build/si/EPM_Si_nb_bands_8_path_LGX_size_basis_137.txt`. The header identifies the symmetry points. Each data row gives eight energies in eV at one k-point, with the valence band maximum set to zero. This example gives a gap of about **1.06 eV** along the sampled path.

To explore a different model, use `-d` to select a [silicon parameter set](data/materials/Si/epm/). The path application also supports nonlocal corrections (`-C`) and spin–orbit coupling (`-S`) with suitable parameters.

## Density of states

Generate a Brillouin zone mesh, compute four valence and two conduction bands at its vertices, then integrate over the mesh. Keep the band counts consistent between the last two commands.

```bash
(
  cd build || exit 1
  ./apps/bz_meshing.epm --mode conduction --level 0 --mesh 0.3 \
    --bz-domain full --nogui -o bz_geometry.msh
  ./apps/BandsOnBZ -f bz_geometry.msh -m Si -c 2 -v 4 -n 10 \
    --bz-domain full -j 4 -o bz_bands.msh
  ./apps/DOS_MeshBZ -f bz_bands.msh -m Si -c 2 -v 4 \
    --bz-domain full -e 200 -j 4
)
```

Inspect the energy fields in `build/bz_bands.msh` with Gmsh. The file `build/DOS_bz_bands.csv` contains an energy column and a density-of-states column for each band. This coarse mesh keeps the example fast. Refine the mesh and check convergence before using the values quantitatively.

<details>
<summary>Explore an isoenergy surface, silicon density of states and dielectric response</summary>

![Rotating constant-energy surface of the fourth band](doc/img/rotation_animation_4th_band_iso.gif)

|                                  Silicon density of states by band                                  |                       Silicon dielectric function                        |
| :-------------------------------------------------------------------------------------------------: | :----------------------------------------------------------------------: |
| ![Contributions of individual silicon bands to the density of states](doc/img/silicon_dos_per_band.png) | ![Calculated dielectric function of silicon](doc/img/dielectric_func_Si.png) |

</details>

## Bulk transport

### Advection-diffusion Monte Carlo

Advection–diffusion Monte Carlo (ADMC) advances each carrier by combining drift in the electric field with a random displacement due to diffusion. For silicon, the [Arora–Canali mobility model](data/materials/Si/admc/arora-canali.yaml) accounts for doping, temperature and field strength. You can run ADMC directly without preparing a Brillouin zone mesh or scattering tables.

Track 10,000 electrons for 10 ps at 300 K in a uniform field of 1,000 V/cm along +x.

```bash
./build/apps/admc_bulk.epm -p electron -N 10000 -T 300 \
  --doping 1e16 --Ex 1000 -t 1e-11 --dt 1e-13 --seed 1234 \
  --export-displacements -d build/admc_bulk
```

In `build/admc_bulk/observables.csv`, look for a **negative electron drift velocity** along x. Compare the three measured diffusion coefficients with the Einstein prediction $D = \mu k_B T / q$, about 0.0029 m²/s for this example. The command accepts fields in V/cm and reports them in V/m. Use `final_displacements.csv` to plot the spread of individual carriers.

### Full-band Monte Carlo

For full-band Monte Carlo (FBMC), start with a mesh containing band energies and gradients. Use `elph.epm` to compute electron–phonon scattering rates, then pass the rates and mesh to `fbmc.epm`. Keep the carrier type, temperature and band selection consistent across stages.

If you're fitting deformation potentials, export the scattering kernels once. You can then change the deformation potential parameters and regenerate rates without repeating the search for final states.

- [Follow the kernel, rate and bulk transport workflow](doc/elph_fbmc_runtime.md)
- [Inspect the rate fitting script](examples/fbmc/rates_fit_workflow.sh)
- [Browse reference data for mobility, drift velocity and mean energy](examples/references/)

## Device simulation

### PN junction with PBMC

The device solvers couple particle transport to Poisson's equation. Start with the supplied **reverse-biased silicon PN junction** to run a short parabolic-band Monte Carlo (PBMC) calculation. The YAML file locates the device mesh relative to its own directory.

```bash
./build/apps/device_pbmc.epm -c examples/PBMC/PN/pn_reverse.yaml \
  --set simulation.final_time_s=1e-15 \
  --set run.output_directory="$PWD/build/pn_test"
```

This 1 fs run checks initialization and output. Inspect `device_history.csv` and `final_particle_state.csv` in `build/pn_test/`. Remove the time override to run the configured 10 ps simulation.

### PN junction with ADMC

Reuse the same junction mesh, bias and contact settings with the ADMC solver. This short run advances the carriers for ten 1 fs steps and updates the electric field self-consistently.

```bash
./build/apps/device_admc.epm -c examples/PBMC/PN/pn_reverse.yaml \
  --set simulation.final_time_s=1e-14 --set simulation.time_step_s=1e-15 \
  --set run.output_directory="$PWD/build/admc_pn"
```

Check `build/admc_pn/simulation_manifest.txt` for the run settings and `device_history.csv` for the time evolution. Both junction examples are short startup checks. For a comparison of the two models, choose a common physical duration and check time-step convergence for each solver.

### More device examples

| To explore                                                  | Start with                                                                                                               |
| ----------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------ |
| Forward and reverse bias                                    | [PBMC junction configurations and mesh](examples/PBMC/PN/)                                                            |
| Gate bias and terminal currents                             | [nMOS configurations](examples/PBMC/nMOS/) and [current plotting notebook](examples/PBMC/nMOS/plot_currents.ipynb) |
| Full-band transport in a junction                           | [FBMC workflow script](examples/fbmc/pn_reverse_workflow.sh)                                                          |
| Switching between PBMC and FBMC in different device regions | [Hybrid Monte Carlo walkthrough](examples/HBMC/README.md)                                                             |

## Applications

Executables are in `build/apps/`. Use `--help` for the options supported by each application.

| Transport model                 | Bulk            | Self-consistent device |
| ------------------------------- | --------------- | ---------------------- |
| Full-band Monte Carlo           | `fbmc.epm`      | `device_fbmc.epm`      |
| Parabolic-band Monte Carlo      | `pbmc.epm`      | `device_pbmc.epm`      |
| Advection–diffusion Monte Carlo | `admc_bulk.epm` | `device_admc.epm`      |
| Hybrid PBMC/FBMC                | —               | `device_hbmc.epm`      |
| Mixed method Monte Carlo        | —               | `device_mmmc.epm`      |

| Calculation                                        | Executables                        |
| -------------------------------------------------- | ---------------------------------- |
| Band structure along a symmetry path               | `EmpiricalPseudoPotentialMain`     |
| Brillouin zone meshing and band energies           | `bz_meshing.epm`, `BandsOnBZ`      |
| Band edges and valley fitting                      | `epm_band_edges`, `epm_valley_fit` |
| Eigenstates on original and shifted k-point meshes | `fullstates.epm`                   |
| Density of states and dielectric response          | `DOS_MeshBZ`, `epsilon.epm` (MPI)  |
| Electron–phonon scattering and impact ionization   | `elph.epm`, `impact_io.epm`        |
| Parabolic-band scattering rates                    | `pbmc_rates`                       |

## Materials

Each [material directory](data/materials/) contains a `material.yaml` file and the parameter sets available for that material. Check the directory for the model you intend to use. For example, [silicon](data/materials/Si/) has separate parameter sets for electronic structure, electron–phonon scattering and impact ionization.

See the [material database guide](data/materials/README.md) for the file layout and the [comparison of local and nonlocal band structures](doc/img/bands_many_mat_vert.png) for examples across eight materials.

## Performance

Band energies at different k-points can be computed independently. Use `-j` to set the OpenMP thread count in the band and DOS examples. The [band structure](doc/img/BandsOnBZ_Computation_Time.png) and [DOS](doc/img/DOS_Computation_Time.png) scaling plots show historical measurements. Their MPI curves refer to earlier implementations.

## Scientific references

### Key publications on Monte Carlo transport and SPAD simulation

1. **Space charge and quenching** — R. Helleboid et al., [Modeling and simulation of SPAD quenching including space-charge effect](https://doi.org/10.1088/1361-6463/ae9d86), *Journal of Physics D: Applied Physics* **59**, 365101 (2026). [ResearchGate](https://www.researchgate.net/publication/413588177_Modeling_and_simulation_of_SPAD_quenching_including_space-charge_effect)
2. **Doctoral thesis** — R. Helleboid, [Advanced modeling and simulation of Single-Photon Avalanche Diodes](https://theses.fr/2024UPAST193) (2024). [DOI](https://doi.org/10.70675/56cbb37bz7179z4357z91a5z2852363aa0af)
3. **ADMC and avalanche simulation** — R. Helleboid et al., [A Fokker–Planck-based Monte Carlo method for electronic transport and avalanche simulation in single-photon avalanche diodes](https://doi.org/10.1088/1361-6463/ac9b6a), *Journal of Physics D: Applied Physics* **55**, 505102 (2022). [PDF](https://iopscience.iop.org/article/10.1088/1361-6463/ac9b6a/pdf)

### Empirical pseudopotentials and electron–phonon coupling

- M. L. Cohen and T. K. Bergstresser, [Band Structures and Pseudopotential Form Factors for Fourteen Semiconductors of the Diamond and Zinc-blende Structures](https://doi.org/10.1103/PhysRev.141.789), Phys. Rev. **141**, 789–796 (1966).
- J. R. Chelikowsky and M. L. Cohen, [Nonlocal pseudopotential calculations for the electronic structure of eleven diamond and zinc-blende semiconductors](https://doi.org/10.1103/PhysRevB.14.556), Phys. Rev. B **14**, 556–582 (1976).
- W. Pötz and P. Vogl, [Theory of optical-phonon deformation potentials in tetrahedral semiconductors](https://doi.org/10.1103/PhysRevB.24.2025), Phys. Rev. B **24**, 2025–2037 (1981).

## Contributing

When proposing a material parameter set, include the source, units and a calculation that others can reproduce. For a numerical issue, include the command, material parameters, mesh or configuration, and the expected and observed results.

## Acknowledgements and license

UltimateEPM began as a fork of Adrian Roman's [EmpiricalPseudopotential](https://github.com/aromanro/EmpiricalPseudopotential). Thanks to Jeremy Grebot for the [Brillouin zone meshing script](https://github.com/JGrebot/fcc-bz-mesh) and to Marco Pala and Alessandro Pilotto for their support with nonlocal corrections to the EMPs.

UltimateEPM is distributed under the [GNU General Public License v3](LICENSE).
