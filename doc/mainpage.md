# BzMeshBandsDos {#mainpage}

Band structure and DOS computation using empirical pseudopotentials on the full Brillouin-Zone.


This repository was initially a fork from : [EmpiricalPseudopotential](https://github.com/aromanro/EmpiricalPseudopotential) of [Adrian Roman](https://compphys.go.ro/empirical-pseudopotential/).

---

## Features

You can do two types of calculations:

### Compute the electronic band structure over a path of high-symmetry points (e.g. $L\Gamma X U K \Gamma$) for a given material, and plot the results 
<img src="@PROJECT_SRC_DIR@/doc/EEP_Si_nb_bands_16_path_LGXUG_size_basis_181.png" width="450">

---

### Compute the electronic band structure over all k-points of an input mesh of the Brillouin Zone (or a fraction of it). The result can then be visualized, for example, through iso-energy surface

<img src="@PROJECT_SRC_DIR@/doc/rotation_animation_4th_band_iso.gif" width="450">

---

### Compute the density of states over the all Brillouin Zone
<img src="@PROJECT_SRC_DIR@/doc/silicon_dos_per_band.png" width="450">  

<img src="@PROJECT_SRC_DIR@/doc/silicon_total_dos.png" width="450">

---

## Build and Compilation

### Dependencies

This project relies on these libraries:

-   [Eigen](https://eigen.tuxfamily.org)
-   [GMSH](https://gmsh.info/)
-   [OpenMP](https://www.openmp.org/)
-   [tclap](http://tclap.sourceforge.net/)

Use a C++20 compiler with OpenMP support. CMake downloads Eigen and the repository includes TCLAP.

### Compilation

Clone the project and enter its directory.

```bash
git clone https://github.com/RemiHelleboid/UltimateEPM.git
cd UltimateEPM
```

On Debian or Ubuntu, install Gmsh if needed.

```bash
bash utils/gmsh_install.sh
source ~/.bashrc
```

Build UltimateEPM and run applications from `./apps/` inside the build directory.

```bash
mkdir build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
cmake --build . --parallel 4
```

---

## Usage

## Available Material

## Brillouin Zone Meshing
To get the required mesh of the Brillouin Zone, you can use the BZ.py script from the great J. Grebot, there: [fcc-bz-mesh](https://github.com/JGrebot/fcc-bz-mesh).

<img src="@PROJECT_SRC_DIR@/doc/bz_mesh_jg_8.png" width="450">
