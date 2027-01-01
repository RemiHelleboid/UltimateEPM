# Device configuration and output

The five device applications share a command-line parser, YAML loader and path rules through [DeviceIO](../src/DeviceIO/). Each executable selects its own solver, numerical defaults and required inputs. All five share history, contact and particle-state tables. Each method can initialize its population from any of the five solvers.

## Run a short calculation

From the repository root after [building](installation.md), validate a reverse-biased junction and save a configuration for a 1 fs run.

```bash
./build/apps/device_pbmc.epm \
    -c examples/device_simulation/pn_junction/pbmc/pn_reverse.yaml \
    --set simulation.final_time_s=1e-15 --seed 1234 -j 1 \
    -o build/diode --validate --dump-config build/diode.yaml

./build/apps/device_pbmc.epm -c build/diode.yaml
```

Open `build/diode/observables/history.csv`. The time override shortens the example to check initialization and output. Use a longer simulation for current measurements.

## Shared options

| Option | Behavior |
|---|---|
| `-c FILE`, `--config FILE` | Read the YAML file. |
| `--write-config FILE` | Write a version 1 template for the selected solver and exit. Replace placeholder input paths before validating. |
| `--set KEY=VALUE` | Override a scalar. Repeat for multiple keys. The spelling `--set KEY VALUE` also works. |
| `-o DIR`, `--output DIR` | Set the output directory relative to the current working directory. |
| `-j N`, `--threads N` | Request a positive worker count. Device ADMC runs serially and accepts only `-j 1`. |
| `--restart FILE` | Load a particle population from a CSV relative to the working directory. Replaces initial placement. |
| `--seed N` | Set the random seed within the solver's supported range. |
| `--validate` | Parse settings and check input file readability, then exit without stepping the solver. |
| `--dump-config FILE` | Write the merged YAML and exit. Combine with `--validate` to check files as well. |
| `--quiet` | Suppress normal stdout. Diagnostics on stderr remain visible. |
| `--help`, `--version` | Print usage or version information. |

Dedicated flags take precedence over `--set` for the same key. Repeated assignments to a key use the last value. The loader rejects unknown keys. Supply contact names under `contacts.voltages_V` and `contacts.collecting`. Each explicit contact map replaces the defaults.

Validation checks the structure, solver settings and paths. It does not load the mesh, inspect its contact regions, verify rate table compatibility or establish physical convergence. A short run is still useful.

## One device, five methods

The [FBMC junction launcher](../examples/device_simulation/pn_junction/fbmc/run.sh) generates the device mesh, band mesh, scattering tables and a YAML file. It requires the Python packages Gmsh and NumPy. Use a fresh directory for the preparation run.

```bash
./examples/device_simulation/pn_junction/fbmc/run.sh build/pn_shared

for method in admc pbmc mmmc fbmc hbmc
do
    app="./build/apps/device_${method}.epm"
    "$app" -c build/pn_shared/pn_reverse.yaml \
        --set simulation.final_time_s=2e-16 --seed 1234 -j 1 \
        -o "build/pn_shared/$method" --validate \
        --dump-config "build/pn_shared/saved/$method.yaml" || exit 1
    "$app" -c "build/pn_shared/saved/$method.yaml" || exit 1
done
```

The example uses explicit total contact potentials without an extra built-in offset. These short runs check the workflow. Models can use different carrier statistics, current windows and output times. Compare their resolved settings before comparing observables.

## YAML and compatibility

Use `schema_version: 1` in new files. Relative inputs and `run.output_directory` are resolved against the source YAML. Without a version, ADMC, PBMC and MMMC keep their historical working-directory-relative output paths. FBMC and HBMC resolve them against the YAML. An explicit `-o` works identically in all five applications. Resolved inputs are absolute, so moving a dump on the same machine preserves the input paths.

Common sections include `input`, `run`, `simulation`, `geometry_2d`, `transport`, `particles`, `contacts` and `output`. Use the template to see the defaults and available options for the selected method.

| Section | Relevant settings |
|---|---|
| `admc` | The supported silicon mobility model is `arora-canali`. |
| `pbmc` | PBMC and MMMC can specialize `max_energy_eV`, `gamma_safety_factor`, `gamma_samples`, `scattering_mode`, `impurity_model` and `impurity_screening`. These take precedence over the same fields in `transport`. |
| `mmmc` | Configure the transport box, inside method, buffer and crossing policy. |
| `fbmc` | Supply band mesh, rate files, band counts and phonon parameters for FBMC and HBMC. The other methods skip file checks for this section. |
| `hbmc` | Set `fbmc_region` and optional hybrid initialization parameters. HBMC uses `hbmc.pbmc_parameters` for the PBMC material parameter set. |

The following equivalent spellings are accepted. Use only one spelling for a setting, including CLI overrides. Dumps use the established solver keys.

| Grouped spelling | Established spelling |
|---|---|
| `poisson.enabled` | Inverse of `simulation.frozen_field_mode` |
| `poisson.frequency` | `simulation.poisson_frequency` |
| `poisson.mixing` | `poisson_mixing` |
| `output.visualization.enabled` | `output.export_time_steps` |
| `output.visualization.frequency` | `output.export_frequency` |

A dump contains the selected solver's defaults, input values, active overrides and any retained sections for other models. Use the original common file when changing solvers. A dump is specific to the solver that produced it.

## Output metadata

Every device executable writes three files in the selected output directory when it starts a simulation. Validation, template generation and configuration dumps do not start a run.

| File | Contents |
|---|---|
| `config.yaml` | Resolved solver configuration with defaults, CLI overrides and absolute input and output paths. |
| `manifest.yaml` | Versioned YAML with run status, build settings, timing, results and relative paths to solver outputs. |
| `simulation.log` | Start command, timestamps, completion status and any caught runtime error. Use shell redirection for the full console transcript. |

Choose a separate output directory for each run. Reusing one can replace generated files and leave older solver outputs in place. If `config.yaml` is the input or an unrelated file, DeviceIO uses `resolved_config.yaml`. It refuses to overwrite unrelated files at the remaining metadata paths.

The version 2 manifest uses `files.history` and `files.contacts` for the shared tables. The input YAML remains at version 1. The application publishes a complete manifest at startup and replaces it at exit. Read `simulation.status` first.

- `running` means the calculation started. A hard interruption can leave this status behind.
- `completed` means the solver returned successfully. Check `simulation.termination_reason` for `final_time_reached` or `early_stop`.
- `failed` records a caught solver exception in `simulation.error`. Errors during argument parsing and input validation occur before a run starts.

The `results` section distinguishes `requested_final_time_s` and `actual_final_time_s`. The latter can exceed the requested time by a solver step. The solver also reports its final iteration counter and remaining carrier counts. The counter starts at zero on every run. The `software` section records the build type, compiler and optimization settings. Git revision and working tree status describe the checkout at CMake configuration time when available.

## Visualization in ParaView (version 1)

All five device applications use the same settings. For example, this configuration saves every 100th step in binary.

```yaml
output:
  visualization:
    enabled: true
    frequency: 100
    format: binary
    x_cut: false
  mesh_particle_local_averages: true
```

Choose a positive frequency. Each series includes step zero, each multiple of the frequency and the final step, including early stops. A step appears only once. The default encoding is `ascii`. The `binary` option uses uncompressed appended VTK XML data. Both carry the same arrays. Set `enabled: false` to skip all visualization files while keeping the final particle state and independent history settings.

Run `visualization/open_scene.py` from ParaView's Python shell or open both PVD files together. Keep the subdirectories together when moving a run. The two collections use identical times in seconds and relative frame paths.

| Manifest key | Path in the run directory |
|---|---|
| `files.mesh_series` | `visualization/mesh/mesh.pvd` |
| `files.particle_series` | `visualization/particles/particles.pvd` |
| `files.scene` | `visualization/open_scene.py` |

The manifest records `visualization_schema_version` and `results.visualization_frames`. Each frame pairs `mesh_<step>.vtu` with `particles_<step>.vtp`, using a 12-digit step number. The final frame replaces separate final VTK files. For PNGs, run `python python/PBMC/plot_all_frames.py results` from the repository root, replacing `results` with a run directory or its parent.

**Particles.** Each active carrier is a point in µm. Use `particle_index` to track it across frames. The `particle_type` values are 0 for electrons and 1 for holes. The `transport_model` values are 0 for PBMC, 1 for ADMC and 2 for FBMC. Both hybrid solvers include both populations in a single frame. Common arrays include `time_s`, `weight`, `signed_charge_C` (including weight), `velocity_m_per_s`, `electric_field_V_per_m`, `electric_field_norm_V_per_m`, `lattice_temperature_K` and `doping_concentration_cm_3`.

| Model | Additional populated arrays |
|---|---|
| PBMC | `energy_eV`, `gamma_eV`, `valley_index`, `local_k_1_per_m` |
| ADMC | `mobility_m2_per_V_s`, `diffusion_m2_per_s`, `drift_velocity_m_per_s` |
| FBMC | `energy_eV`, `band_index`, `k_1_per_m` |

Unavailable floating-point values are NaN and unavailable indices are −1.

**Mesh.** The VTU contains the solver's native mesh fields and the cell field `electric_field_V_per_m`. By default, `particle_local_*` arrays include count, total weight, weighted means and signed current density in A/m². Energy averages use PBMC and FBMC carriers. Mobility and diffusion averages use ADMC carriers. Current density sums signed, weighted charge times velocity over all active carriers in the cell and divides by cell volume. In 2D the volume uses `geometry_2d.effective_depth_um`. Set `mesh_particle_local_averages: false` to omit the local arrays. Set `x_cut: true` to additionally write `visualization/mesh/mesh_x_cut_<step>.csv`.

## Particle state and restarts

Each completed run writes `state/particles.csv`, even when history and visualization are disabled. The manifest records `files.final_particles` and `particle_schema_version: 1`. The table has one row per active particle, including both transport regions of a hybrid simulation. Collected particles are excluded. An empty population produces a header-only file.

To reuse the short calculation above, run these commands from the repository root.

```bash
./build/apps/device_pbmc.epm -c build/diode/config.yaml \
    --restart build/diode/state/particles.csv -o build/diode_restarted

./build/apps/device_admc.epm -c build/diode/config.yaml \
    --restart build/diode/state/particles.csv -o build/diode_admc
```

The equivalent YAML setting resolves relative to the YAML file.

```yaml
particles:
  initial_state_file: diode/state/particles.csv
```

A **population restart** begins at time and step zero. The saved `time_s` identifies the source snapshot. The new run uses its own seed, duration, fields, bias schedule, contact reservoirs and injection events. Poisson initialization uses the imported charge. RNG streams, scattering clocks, circuit state, current windows and previous history are not restored. A split run can therefore differ from one continuous trajectory.

The file replaces initial doping placement, initial particle counts and explicit initial positions. Those settings are cleared in the resolved configuration. Use a separate output directory to protect the input. The manifest records the input under `execution.initial_state_file` and sets `execution.restart_mode` to `population`.

### Particle CSV schema

All rows contain `schema_version`, `particle_id`, `type` (`electron` or `hole`), `weight`, `time_s`, position in micrometres, velocity in m/s and `transport_model`. Model-specific fields are empty when unavailable.

| Model | State |
| --- | --- |
| ADMC | Drift velocity in m/s, mobility in m²/(V·s) and diffusion in m²/s |
| PBMC | Energy and gamma in eV, valley index and valley-local wave vector in m⁻¹ |
| FBMC | Energy in eV, full-band wave vector in m⁻¹ and band index. HBMC also retains the last PBMC valley for return crossings. |

Use compatible device geometry, material parameters and band data. The destination solver assigns models according to its own regions. A matching PBMC state retains the local wave vector and valley. FBMC locates the wave vector on the destination mesh and recomputes energy and group velocity. Between band models the importer uses energy and velocity direction to construct the destination state. FBMC samples candidate band states, which can add significant startup time. ADMC provides no microscopic energy, so band models initialize a thermal state and use the incoming velocity direction when available.

Use `--validate --restart FILE` to check the schema, IDs, numeric values, common snapshot time, capacity and required rate paths. Actual mesh containment, band and valley compatibility are checked during initialization. Earlier solver-specific CSV formats are unsupported.

## Shared observables (version 2)

Use these tables to compare ADMC, PBMC, MMMC, FBMC and HBMC. A completed run records the shared paths under `files.history` and `files.contacts`, the schema under `observables_schema_version` and the number of saved time samples under `results.history_samples`.

```yaml
output:
  history:
    enabled: true
    frequency: 1
    flush_frequency: 100
  contact_current_window_s: 1.0e-13
```

The example saves every step and flushes both streams every 100 saved samples. Both frequencies must be positive integers. The writer always saves the first available sample and the final one, including an early stop. Other rows are saved when the step is divisible by `frequency`. FBMC and HBMC include the initial state. ADMC, PBMC and MMMC start after the first transport step. Align runs by `time_s`, since step sizes and stopping criteria can differ. Set `enabled: false` to skip both tables. This leaves particle state, trajectories, visualization and other diagnostics under their own output settings. These are the only device history tables. Use a fresh directory when switching schemas because the writer protects files with unrecognized headers.

### `observables/history.csv`

Each row starts with `step,time_s`. Unavailable quantities appear as `nan`.

| Columns | Meaning |
| --- | --- |
| `electron_count`, `hole_count` | Active simulated particles, summed across models for hybrid solvers |
| `electron_weight`, `hole_weight` | Sum of active particle weights per species |
| `mean_electron_energy_eV`, `mean_hole_energy_eV` | Mean kinetic energy where available. ADMC has no kinetic energy observable. |
| `impact_ionization_events_total` | Cumulative events recorded by the solver |
| `ramo_electron_A`, `ramo_hole_A`, `ramo_total_A` | Induced currents and their sum before background subtraction |
| `ramo_corrected_A` | PBMC and MMMC total current after background subtraction. The PBMC I–V runner defaults to this column. |
| `mean_particle_energy_eV` | Combined mean kinetic energy reported by PBMC and MMMC |
| `ramo_electrode_voltage_V`, `reference_electrode_voltage_V` | PBMC and MMMC electrode potentials |
| `quench_bias_voltage_V`, `quench_voltage_drop_V`, `quench_device_current_A`, `quench_resistor_current_A` | PBMC and MMMC quench circuit diagnostics |
| `probe_ramo_electron_A`, `probe_ramo_hole_A`, `probe_ramo_total_A` | Induced current in the configured probe when enabled and supported |
| `max_electric_field_V_per_m` | Maximum field sampled at particles, converted to V/m for PBMC and MMMC |

HBMC also reports electron and hole counts by model, cumulative collections, injections and band transfers, and each model’s compute time, particle operations and seconds per operation. HBMC has no Ramo measurements. FBMC and HBMC do not report the maximum field.

### `observables/contacts.csv`

Each saved sample has one row per named contact. Join on `step,time_s` and select the electrode by `contact`. A voltage-only electrode has `voltage_V` and missing flow data. Injections without a named contact are excluded.

The columns `cumulative_collected_charge_C` and `cumulative_injected_charge_C` use negative electron charge and positive hole charge, scaled by particle weight. Collected minus injected gives `cumulative_net_charge_C`. The same convention applies to `collected_A`, `injected_A` and `net_A`. The signed components `collected_electron_A` and `collected_hole_A` sum to `collected_A`. These measure carrier crossings separately from Ramo currents.

Each current is the change in signed charge divided by the actual elapsed `window_s`. A positive `output.contact_current_window_s` selects a trailing interval clipped to available history, with linear interpolation between transport samples. Zero selects the previous transport step. The initial state has zero duration and unavailable currents. Output sampling does not change this calculation. For comparisons, explicitly set the same window for every solver and cover at least one Poisson batch for PBMC and MMMC when using a positive window.

### Find outputs from Python

Read file paths relative to the manifest and check that shared output was enabled.

```python
from pathlib import Path
import yaml

directory = Path("build/diode")
run = yaml.safe_load((directory / "manifest.yaml").read_text())
if run["simulation"]["status"] == "completed" and "history" in run["files"]:
    history = directory / run["files"]["history"]
    print(run["simulation"]["method"], run["results"]["actual_final_time_s"], history)
```

To repeat the short PBMC example, use the saved configuration with a fresh output directory. The referenced mesh and material data must remain available.

```bash
./build/apps/device_pbmc.epm -c build/diode/config.yaml -o build/diode_repeat
```
