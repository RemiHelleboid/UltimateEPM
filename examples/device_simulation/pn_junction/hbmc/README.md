# Reverse-biased PN junction with HBMC

This example runs electrons and holes together in a 2D silicon junction at
0.15 V reverse bias, with self-consistent Poisson and contact replenishment.

Start from the repository root. The mesh generator needs the `gmsh` and
`numpy` Python modules.

```bash
mkdir -p build
cd build
cmake ..
cmake --build . --target bz_mesh.epm bz_bands.epm scattering_elph_fbmc.epm device_hbmc.epm -j4
```

## Run each stage by hand

```bash
set -e
project_dir=$(cd .. && pwd)
apps="$PWD/apps"
mkdir pn_reverse_hbmc_manual
cd pn_reverse_hbmc_manual
cp "$project_dir/examples/device_simulation/pn_junction/fbmc/pn_reverse.yaml" pn_reverse.yaml

# 1. Generate the 2D diode mesh with donor and acceptor doping.
python3 "$project_dir/python/PBMC/pn_generator.py" pn_2d.msh \
  --device-type pn --dimension 2 --length 0.25 --width 0.08 \
  --hmin 0.008 --hmax 0.015 --diffusion-length 0.065 \
  --n-level 1e17 --p-level 1e17 \
  --contact-doping-length 0.015 --contact-doping-level 1e17 --no-plot

# 2. Generate the silicon Brillouin-zone mesh.
"$apps/bz_mesh.epm" --mode conduction --level 0 --mesh 0.1 \
  --bz-domain full --nogui -o bz_geometry.msh

# 3. Compute two conduction and two valence bands on that mesh.
"$apps/bz_bands.epm" -f bz_geometry.msh -m Si -c 2 -v 2 -n 10 \
  --bz-domain full -j 8 -w -o bz_bands.msh

# 4. Generate the electron–phonon rate table for conduction bands.
"$apps/scattering_elph_fbmc.epm" -f bz_bands.msh -m Si --carrier electron -c 2 -v 0 \
  --phonon-params fischetti --bz-domain full -T 300 -E 0.5 -j 8 -w \
  --rates-only --skip-mesh-vtk --export-rates --rates-out electron_rates.csv

# 5. Generate the hole–phonon rate table for valence bands.
"$apps/scattering_elph_fbmc.epm" -f bz_bands.msh -m Si --carrier hole -c 0 -v 2 \
  --phonon-params fischetti --bz-domain full -T 300 -E 0.5 -j 8 -w \
  --rates-only --skip-mesh-vtk --export-rates --rates-out hole_rates.csv

# 6. Run bipolar HBMC with self-consistent Poisson.
"$apps/device_hbmc.epm" --config pn_reverse.yaml
```

## Run with the launcher

Run the launcher from `build/`. If you just ran the manual stages, return there with `cd ..`.

```bash
bash ../examples/device_simulation/pn_junction/hbmc/run.sh pn_reverse_hbmc_demo
```

The script generates both meshes and both phonon-rate tables. To reuse the
band mesh from that run, leave its k-star map beside it and pass the mesh as
the second argument. Each workflow invocation needs a fresh output directory.

```bash
bash ../examples/device_simulation/pn_junction/hbmc/run.sh pn_reverse_hbmc_reuse \
  pn_reverse_hbmc_demo/bz_bands.msh
```

The generated `pn_reverse.yaml` contains the contact voltages and hybrid
region. Check `results/observables/history.csv` for particle counts and the cumulative
model timings, particle-operation counts, and normalized compute time per
particle operation for PBMC and FBMC, and
`results/diagnostics/band_transfers.csv` for interface crossings. Open
`results/visualization/mesh/mesh.pvd` and `results/visualization/particles/particles.pvd` in ParaView.

HBMC also accepts the shared FBMC injection configuration. A one-shot
electron or hole can be added with `scheduled_injection` or
`scheduled_injections`, while `contact_injections` defines continuous
contact-flux sources. Injected particles automatically start in PBMC or FBMC
according to the position of `hbmc.fbmc_region`. Self-consistent
`particles.contact_injection_weight` reservoirs remain available as well.
