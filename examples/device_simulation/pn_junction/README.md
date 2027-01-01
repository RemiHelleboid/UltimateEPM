# Silicon PN junction

Run the following commands from this directory. The two pairs of examples use different biases, meshes and durations. Compare solvers within each pair only after checking their transport settings.

## Quick startup checks at 10 V reverse bias

```bash
./admc/run.sh
./pbmc/run.sh
```

Both launchers use [the same configuration](pbmc/pn_reverse.yaml) and supplied 2D mesh. They shorten the simulation to 1 fs, usually a few seconds of wall time. Check particle counts and Ramo current in `build/examples/device_simulation/pn_junction/<method>/results/observables/history.csv`. The transient is too short to estimate steady-state current.

For longer runs, pass one of the [PBMC configurations](pbmc/) directly to `device_pbmc.epm`. For example, from this directory

```bash
../../../build/apps/device_pbmc.epm -c pbmc/pn_forward.yaml \
  --set run.output_directory="$PWD/../../../build/pn_forward"
```

The other cases cover forward bias with Poisson mixing, reverse bias and a higher reverse voltage for avalanche studies.

### Reuse the PBMC population

From this directory, load the active carriers from the short PBMC run into ADMC. This starts a new calculation with a fresh clock and seed. See [particle restarts](../../../doc/device_io.md#particle-state-and-restarts) for model conversion details.

```bash
build=../../../build
run="$build/examples/device_simulation/pn_junction/pbmc/results"
"$build/apps/device_admc.epm" -c "$run/config.yaml" --restart "$run/state/particles.csv" -o "$run-admc"
```

## Full-band and hybrid transport at 0.15 V reverse bias

Install the Python modules `gmsh` and `numpy` for the mesh generator. These launchers generate a diode, prepare electron and hole scattering tables and simulate 0.1 ps. Allow extra time for mesh generation and rate calculations.

```bash
./fbmc/run.sh
./hbmc/run.sh
```

Check `results/observables/history.csv` and `results/observables/contacts.csv` under `build/pn_reverse_fbmc` and `build/pn_reverse_hbmc`. All five methods use [the same columns](../../../doc/device_io.md#shared-observables-version-2). Compare rows at matching times and use the same contact current window across runs. HBMC also records transitions between models in `band_transfers.csv`.

Each run requires a fresh directory. Pass a new directory as the first argument to repeat a calculation. The second argument can reuse an existing full-zone mesh with two conduction and two valence bands and its adjacent k-star map.

```bash
./hbmc/run.sh ../../../build/hbmc_reuse ../../../build/pn_reverse_fbmc/bz_bands.msh
```

Use the default mesh size of 0.1 for this walkthrough. A coarser 0.3 mesh failed to supply an inward thermal contact state in FBMC. See the [HBMC walkthrough](hbmc/) for the individual commands.
