# UltimateEPM 
Band structure and DOS computation using empirical pseudopotentials on the full Brillouin-Zone using Empirical Pseudo-Potential Method. It includes the following features:
* Standard __EPM over high symmetry k-points__ in the Brillouin zone, including __nonlocal correction__ and __spin orbit coupling__.
* Calculation of the __band structure and DOS on a mesh of k-points in the Brillouin zone__.
* MPI and OpenMP __parallelization__.

[![CI Build](https://github.com/RemiHelleboid/UltimateEPM/actions/workflows/ci_comp.yaml/badge.svg)](https://github.com/RemiHelleboid/UltimateEPM/actions/workflows/ci_comp.yaml)
[![CI Unit Tests](https://github.com/RemiHelleboid/UltimateEPM/actions/workflows/ci.yaml/badge.svg)](https://github.com/RemiHelleboid/UltimateEPM/actions/workflows/ci.yaml)

---

This repository was initially a fork from : [EmpiricalPseudopotential](https://github.com/aromanro/EmpiricalPseudopotential) of [Adrian Roman](https://compphys.go.ro/empirical-pseudopotential/).

---

## Features

UltimateEPM supports :
-  __Band structure over a path of high-symmetry points__ in the Brillouin zone.
-  __Band structure over all k-points__ of an input mesh of the Brillouin Zone (or a fraction of it).
-  __Electronic propreties__ including __density of states, Dielectric function computation (q-dependent)__
-  __Electron-phonon interaction__ : electron-phonon scattering rates
-  __Electronic transport__ : Monte Carlo based transport (Full-Band, Parabolic Band, Advection-Diffusion Monte Carlo)
-  __Self-Consistent Device simulation__ : Particle-based device simulation with Monte Carlo transport and Poisson electrostatics solved together. 

---

__Compute the electronic band structure over a path of high-symmetry points (e.g. $L \Gamma XWKULWXK \Gamma$) for a given material, and plot the results.__

![Band structure of Silicon](doc/img/band_structure_Si.png)

The SOC can be included in the computation:

![Band structure of Ge with SOC](doc/img/GeSOC.png)

---

__Compute the electronic band structure over all k-points of an input mesh of the Brillouin Zone (or a fraction of it). The result can then be visualized, for example, through iso-energy surface.__  
<img src="doc/img/rotation_animation_4th_band_iso.gif" width="600">

---

__Compute the density of states over the all Brillouin Zone.__   
![Band structure of Silicon](doc/img/silicon_dos_per_band.png)
![Band structure of Silicon](doc/img/dos_total_silicon.png)

---

__Dielectric function computation (q-dependent)__
![Band structure of Silicon](/doc/img/dielectric_func_Si.png)
![Maps of the dielectric function](/doc/img/dielectric_map_Si.png)

## Build and Compilation

### Dependencies

This project relies on these libraries:

-   [Eigen](https://eigen.tuxfamily.org)
-   [GMSH](https://gmsh.info/)
-   [OpenMP](https://www.openmp.org/)
-   [tclap](http://tclap.sourceforge.net/)

You will also need standard packages such as CMake, Make, a C++ compiler, etc.
A **minimal installation** command would look like:  
`sudo apt-get update && sudo apt-get install -y apt-utils cmake g++ libopenmpi-dev`

If you don't have **Eigen** install on your system, the sources will be automatically fetched by CMake when you'll compile the project. You don't need to do anything. [Eigen Website](https://eigen.tuxfamily.org).

The **tclap** library is headers-only and embedded in the sources of the project.
You do not need to install it.

You can install **GMSH** from sources straightforwardly :  
Go wherever you want to install the library and run:  
`git clone https://gitlab.onelab.info/gmsh/gmsh.git && cd gmsh && mkdir build && cd build && cmake -DCMAKE_BUILD_TYPE=Release -DENABLE_BUILD_SHARED=1 -DENABLE_PRIVATE_API=1 .. && make -j 8 shared && make install/fast && cd .. && rm -rf gmsh `  
Find more informations on [GMSH Website](https://gmsh.info/).

### Compilation

*    `git clone https://github.com/RemiHelleboid/EmpiricalPseudopotential.git`  
*    `cd UltimateEPM`  
*    `mkdir build && cd build`  
*    `cmake ..`  
*    `make`  

---

## Usage



### Band structure plot over a __path of high symmetry points__

To plot the band structure over a path $LKW \Gamma XWL \Gamma K$ for a given materials, use:  
`./apps/EmpiricalPseudoPotentialMain -m Si -b 16 -N 2000 -n 10 -r output_dir -j 4 -p LGXWKULWXKG -C -P`  
* The `-m Si` sets the __material__ on which the band structure is computed to Silicon.
* The `-b 16` option means to compute and export __16 bands__. 
* The `-N 2000` option means that the path will be __discretized in 2000 points__.
* The `-n 10` option specifies the __number of nearest neighbors__ used to compute the band structure. 
* The `-C` option means that the __nonlocal corrections__ are used.  
* The `-r output_dir` means that the results of the computation will be __stored in the output_dir directory__ (it is created if it does not exist yet).
* The `-j 4` option requires the computation to be run with __parallelization on 4 CPUs.__
* The `-p LGXWKULWXKG ` option specifies the __path__ on which the band structure must be computed. G stands for $\Gamma$.
* The -P option will trigger a call to a __python script that will plot__ the calculated band structure after it has been computed.

___Additional possibilities___
* If you __don't specify the material__ with the `-m SymBol` option, the computation __will be done for all the available materials.__
* If you want to get __all material__ on __many different paths__, use the `-A` option, and don't specify either material or path.
* Use `./apps/EmpiricalPseudoPotentialMain --help` to `display the help` of the program.

___Outputs___
* The energies at each point in the path, for each band, is stored in a file with the form `EEP_Si_nb_bands_16_path_LGXWKULWXKG_size_basis_137.txt`.
* If the `-P` option was set, the plot of the band structured is also stored as .png and .pdf files.

---
### __Band structure computation over a mesh of the Brillouin Zone__


To compute the electronic band structure over a mesh of the Brillouin zone, the command is:  
`./apps/BandsOnBZ -f bz_mesh.msh -m Si -b 12 -n 10 -C -j 8 -o output_file 
`
* The `-m Si` sets the __material__ on which the band structure is computed to Silicon.
* The `-C` option means that the __nonlocal corrections__ are used.  
* The `-b 12` option means to compute and export __16 bands__. 
* The `-j 8` option requires the computation to be run with __parallelization on 8 CPUs.__ (OpenMP)
* `-o output_file` can be used to set the name of the __output file__.

___MPI___  
This program has an __MPI version__, for the same arguments as previously, the command is:  
`mpirun -np 8 ./apps/mpiBandsOnBZ -f bz_mesh.msh -m Si -b 12 -n 10 -o output_file`  
* The parallelization is performed over the k-points of the BZ mesh.


___Output___ 
* The result of the computation, i.e. the energy of each band at each vertex of the input mesh, is stored as follows: for each band the energies are store as a gmsh "view" which is the name for the physical data (scalar, vector field, tensor, ...) in the mesh. 

![Band structure of Silicon](doc/img/gmsh_band_views.png)

---
### __Density of States Computation__
The command to compute the Density of State is:  
`./apps/DOS_MeshBZ -f input_mesh_with_bands.msh -m Si -b 12 -e 500  -j 8 -P`  

* The `-f input_mesh_with_bands.msh` the __mesh file with the energy bands computed__, resulting from the computation with `BandsOnBZ` program.
* The `-m Si` sets the __material__ on which the band structure is computed to Germanium.
* The `-b 12` the number of bands to consider, here: __16 bands.__
* The `-e 500` option sets the __number of energies with whom the energy range of each band is discretized.__ 
* The `-j 8` option requires the computation to be run with __parallelization on 8 CPUs.__
* The -P option will trigger a call to a __python script that will plot__ the density of states after it has been computed.
* `-o output_file` can be used to set the name of the __output file.__

___MPI___  
This program has an __MPI version__, for the same arguments as previously, the command is:  
`mpirun -np 8 ./apps/mpiDOS_MeshBZ -f input_mesh_with_bands.msh -m Si -b 12 -e 500 -P `   
* The parallelization is performed over the bands and the energies.

---



### __Full-Band Monte Carlo Workflow__

To run a bulk transport Monte Carlo, the steps are : 
 
* Generation of a BZ mesh : `bz_meshing.epm --mode conduction --level 0 --mesh 0.1 --bz-domain full --nogui -o bz_geometry.msh`
* Computation of the electronic band structure over the mesh : `BandsOnBZ -f bz_geometry.msh -m Si -c 2 -v 2 -n 10   --bz-domain full -j 8 -w -o bz_bands.msh`
* Computation of the electron-phonon scattering rates : `elph.epm -f bz_bands.msh -m Si --carrier electron -c 2 -v 0 --phonon-params fischetti --bz-domain full -T 300 -E 0.5 -j 8 -w --rates-only --skip-mesh-vtk --export-rates --rates-out electron_rates.csv`
* Bulkk Full-Band Monte Carlo run : `fbmc.epm -f bz.msh   -p electron_rates.csv   -m Si  --carrier electron   --phonon-params remi-2026  --impact-ionization-params keldysh   -c 2 -v 0   -N 1000   -j 16   -T 300   -e 2.5   -t 50e-12   --Ex 5.0e5   --seed 1234   -d fbmc_results`


## Performances

This section reports some performances of the code. We show comparison between parallelization with OpenMP and MPI. The numbers are shown only as a rough estimation, and one should not rely to much on the accuracy here.
### Band structure computation
![Band structure of Silicon](doc/img/BandsOnBZ_Computation_Time.png)


_Band structure computation of Silicon for 16 bands, on a full BZ mesh of around 300K points with local EPM._

For band structure code, the parallelization is done over the k-points.
Computation for every k-points is completely independent from the others, which leads to a very good scaling, as the above image shows. MPI enables to reach higher number of cores, so that the total computation time falls under one minute.

### Density of states computation

![Band structure of Silicon](doc/img/DOS_Computation_Time.png)

---
## Brillouin Zone Meshing
To get the required mesh of the Brillouin Zone, you can use the BZ.py script from the great J. Grebot, there: [fcc-bz-mesh](https://github.com/JGrebot/fcc-bz-mesh).

![Band structure of Silicon](doc/img/bz_mesh_jg_8.png)

---

## Available Materials

If you have data for materials that are not yet available in the code, feel free to contact us, we would be glad to add it.

| Material   |  Local  |  Nonlocal |
|------------|:-------:|----------:|
| Si         |   Yes   |    Yes    |
| Ge         |   Yes   |    Yes    |
| GaP        |   Yes   |    Yes    |
| GaAs       |   Yes   |    Yes    |
| AlSb       |   Yes   |    No     |
| InP        |   Yes   |    Yes    |
| InAs       |   Yes   |    Yes    |
| InSb       |   Yes   |    Yes    |
| AlAs       |   Yes   |    No     |
| ZnSe       |   No    |    Yes    |
| CdTe       |   No    |    Yes    |

### Comparison of the standard EPM with the nonlocal EPM for 8 materials. 
![With and without nonlocal correction](doc/img/bands_many_mat_vert.png)
---
## References
1. Cohen, M. L. & Bergstresser, T. K. Band Structures and Pseudopotential Form Factors for Fourteen Semiconductors of the Diamond and Zinc-blende Structures. Phys. Rev. 141, 789–796 (1966).    
2. Chelikowsky, J. R. & Cohen, M. L. Nonlocal pseudopotential calculations for the electronic structure of eleven diamond and zinc-blende semiconductors. Phys. Rev. B 14, 556–582 (1976).    
3. Pötz, W. & Vogl, P. Theory of optical-phonon deformation potentials in tetrahedral semiconductors. Phys. Rev. B 24, 2025–2037 (1981).  


## Acknowledgements
* Adrian Roman for the initial version of the code.
* Jeremy Grebot for the BZ meshing script.
* Marco Pala and Alessandro Pilotto: support for the non-local corrections.
