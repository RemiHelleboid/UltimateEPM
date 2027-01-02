# UltimateEPM examples

Start with [silicon band structure](band_structure/silicon/). It needs no external mesh or rate tables and takes about a second on a recent laptop after compilation.

From the repository root, follow the [build instructions](../doc/installation.md), then run

```bash
cd examples/band_structure/silicon
./run.sh
python3 plot.py
```

Open `build/examples/band_structure/silicon/bands.png` under the repository root. Plotting uses Python 3, NumPy and Matplotlib. The solvers run independently of plotting.

## Choose a calculation

| Question | Example | What to inspect |
|---|---|---|
| Where are the silicon band edges? | [Band structure](band_structure/silicon/) | Valence maximum at Γ and conduction minimum along Γ–X |
| How are states distributed in energy? | [Density of states](density_of_states/) | Six separate band contributions |
| How does silicon respond to light? | [Dielectric function](dielectric_function/) | Real and imaginary parts of ε |
| How do electrons move in a uniform field? | [Bulk transport](bulk/) | ADMC, PBMC and FBMC observables |
| How do carriers cross a junction? | [PN junction](device_simulation/pn_junction/) | Particle counts, current and hybrid model transfers |
| What changes when the gate switches? | [nMOS](device_simulation/nmos/) | Time-dependent terminal currents |

Run each `run.sh` with Bash. The scripts locate the repo from their own path. The launchers call commands such as `device_pbmc.epm` directly. They search `UEPM_APPS_DIR` first when set, then your `PATH`, then the repository’s `build/apps`. To select one build for the examples and your own commands, run this from the repository root.

```bash
export PATH="$PWD/build/apps:$PATH"
device_pbmc.epm --help
```

The band and scattering calculations use `NTHREADS` where supported.

Quick runs put generated files under `build/examples/` and reuse that location on subsequent runs. Copy any results you want to keep before rerunning. The longer FBMC and HBMC junction workflows require a **new** run directory. Full nMOS runs can take hours, especially with full-band transport.

## Additional resources

- [Reference datasets and sources](references/references.md) for transport and optical properties
- [Electron–phonon rate fitting](bulk/fbmc/rates_fit_workflow.sh), a separate multi-stage fit to run from an empty working directory

The older `PBMC/PN` and `PBMC/nMOS` paths are compatibility links. Use the device directories above for new work.
