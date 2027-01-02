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

## YAML settings

The loader uses schema version 1 when `schema_version` is omitted. All five solvers resolve relative input files and `run.output_directory` against the YAML file. Use `-o` for a path relative to the working directory. A resolved dump includes the selected solver's defaults and overrides. Start with the original input when switching solvers.

Templates, dumps, YAML files and `--set` use the same keys. Retired spellings are rejected. For example, a short simulation with trajectories and no visualization can use these settings.

```yaml
schema_version: 1
poisson:
  enabled: true
  frequency: 2
  mixing: {enabled: false, old_solution_fraction: 0.0}
output:
  visualization: {enabled: false, frequency: 100}
  trajectories: {enabled: true}
```

| Section | Relevant settings |
|---|---|
| `simulation` | Duration, time step, temperature, particle limit and geometry substeps. |
| `geometry_2d` | The physical depth is `effective_depth_um`. |
| `particles` | Initial counts, positions and optional `initial_state_file`. |
| `transport` | Scattering, particle creation, energy limits and reflection settings. Put PBMC scattering parameters here. |
| `contacts` | Map each contact name to a voltage in `voltages_V` and a boolean in `collecting`. |
| `admc` | The supported silicon mobility model is `arora-canali`. |
| `mmmc` | Use `transport_bbox_um` and `box_method` to choose the region and its model. |
| `fbmc` | Band mesh, rate files, band counts, phonon parameters and constant-field options for FBMC and HBMC. |
| `hbmc` | Full-band region, hybrid initialization and `pbmc_parameters`. |

### Contact voltages and local current

All five self-consistent device solvers accept the same silicon contact and probe settings. This excerpt uses the [dynamic nMOS case](../examples/device_simulation/nmos/pbmc/config_nmos_Vg_dynamic.yaml).

```yaml
contacts:
  voltages_V: {source: 0.0, drain: 0.1, gate: 0.0, body: 0.0}
  collecting: {source: true, drain: true}
  ramo_electrode: drain
  apply_built_in_potential: true
  built_in_voltage_scale: 1.0
contact_voltage_schedule:
  enabled: true
  events:
    - {time_s: 2e-12, voltages_V: {gate: 1.0}}
    - {time_s: 5e-12, voltages_V: {drain: 0.5}}
current_probe:
  enabled: true
  x_min_um: 0.06
  x_max_um: 0.19
  y_min_um: 0.08
  y_max_um: 0.20
```

Set `apply_built_in_potential` explicitly when comparing solvers. It defaults to true for ADMC, PBMC and MMMC and false for FBMC and HBMC. When enabled, the solver averages doping over silicon cells sharing a face with each collecting contact. It computes a temperature-dependent offset, multiplies it by `built_in_voltage_scale` and adds it to the applied voltage for Poisson. The `voltage_V` column in `contacts.csv` tracks the applied voltage before this offset.

Scheduled voltages replace the named biases and leave other contacts unchanged. Events at zero apply before the initial solve. Later changes take effect at the first transport step boundary at or after the event. A change ends the current Poisson batch early and skips mixing with the previous bias for that solve. Frozen fields cannot follow a voltage schedule. FBMC and HBMC support linear transient Poisson without an external quench circuit.

The Ramo current sums signed particle charge times weight times the dot product of velocity (m/s) and weighting field (1/m). The probe restricts this sum to an inclusive box in µm. In 2D only x and y matter. Both populations of a hybrid simulation contribute. ADMC uses the total displacement velocity, including diffusion. The mesh weighting field is stored internally in 1/cm and converted to 1/m for all methods. Older ADMC results omitted this factor of 100.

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

The YAML manifest is the only run manifest. It includes mesh dimension, vertex and region counts and method-specific results such as avalanche detection or model transfer counts. Use `files.configuration` for the resolved numerical settings.

## Trajectories and diagnostics

Enable `output.trajectories.enabled` to record every active particle at step zero and after every completed transport step. It defaults to false. Sampling is independent of history and visualization. Files can be large because every active particle contributes one row per step.

| Manifest key | File | Contents |
|---|---|---|
| `files.trajectories` | `trajectories/particles.csv` | The [particle columns](#particle-csv-schema) repeated over time. Group by `particle_id` and sort by `time_s`. |
| `files.trajectory_events` | `trajectories/events.csv` | Step, time in seconds, particle ID, event, source model and destination model. |
| `files.interface_transfers` | `diagnostics/interface_transfers.csv` | MMMC per-step interface statistics, including attempts, rejections and rapid recrossings. |
| `files.band_transfers` | `diagnostics/band_transfers.csv` | HBMC individual band transfers, including positions and energies. |

The event table records `initial`, `injection`, `collection`, `transfer`, `scattering` and `impact_ionization` where applicable. A particle that enters and leaves during one step can have events without a corresponding active row. Additional population changes appear as `created` or `removed`. Events carry the completed step's time. Their order within a step does not establish exact collision times. For HBMC crossing times, read the band transfer diagnostics.

The manifest records `trajectory_schema_version`, `results.trajectory_samples` and `results.trajectory_events` when enabled. Hybrid diagnostics are independent of this switch. Use `state/particles.csv` for a population restart.

## Visualization in ParaView (version 1)

All five device applications use the same settings. For example, this configuration saves every 100th step in binary.

```yaml
output:
  visualization:
    enabled: true
    frequency: 100
    format: binary
    preset: standard
    particles: {enabled: true}
    x_cut: false
  mesh_particle_local_averages: true
```

Choose a positive frequency. Each series includes step zero, each multiple of the frequency and the final step, including early stops. A step appears only once. The default `binary` encoding uses uncompressed appended VTK XML data. Choose `ascii` for text files with the same arrays. Set `enabled: false` to skip all visualization files while keeping the final particle state and independent history settings.

Choose a mesh preset with `output.visualization.preset`.

| Preset | Content |
|---|---|
| `minimal` | Electrostatics and deposited electron and hole densities when available |
| `standard` (default) | Minimal fields plus doping, materials, weighting field, charge densities and combined particle statistics |
| `full` | Standard fields plus separate electron and hole statistics and hybrid transport fractions |

Override individual groups under `output.visualization.mesh`. For example, this saves a mesh with carrier statistics and skips particle files. The final CSV and trajectories are independent.

```yaml
output:
  visualization:
    preset: standard
    mesh: {carrier_resolved: true, weighting_field: false}
    particles: {enabled: false}
```

Set `output.mesh_particle_local_averages: false` to suppress all three particle statistics groups, including explicit overrides. Set `output.visualization.x_cut: true` to additionally write the native profile at `visualization/mesh/mesh_x_cut_<step>.csv`.

### Watching a running simulation

As soon as the first frame is ready, run `visualization/open_scene.py` in ParaView's Python Shell. The solver updates each PVD index after every complete frame. The scene uses potential when available and falls back to the cell field or another available quantity. To reload the enabled series and jump to their latest shared time, enter this in the same shell.

```python
refresh_scene()
```

Refresh is manual. You can also open the two PVD files directly. Keep the subdirectories together when moving a run. The two collections use identical times in seconds and relative frame paths.

| Manifest key | Path in the run directory |
|---|---|
| `files.mesh_series` | `visualization/mesh/mesh.pvd` |
| `files.particle_series` | `visualization/particles/particles.pvd` |
| `files.scene` | `visualization/open_scene.py` |

The manifest records `visualization_schema_version: 2` and `results.visualization_frames`. Mesh-only runs omit the particle series. With particles enabled, each frame pairs `mesh_<step>.vtu` with `particles_<step>.vtp`, using a 12-digit step number. The final frame replaces separate final VTK files. For PNGs, run `python python/PBMC/plot_all_frames.py results` from the repository root, replacing `results` with a run directory or its parent.

**Particles.** Each active carrier is a point in µm. Use `particle_index` to track it across frames. The `particle_type` values are 0 for electrons and 1 for holes. The `transport_model` values are 0 for PBMC, 1 for ADMC and 2 for FBMC. Both hybrid solvers include both populations in a single frame. Common arrays include `time_s`, `weight`, `signed_charge_C` (including weight), `velocity_m_per_s`, `electric_field_V_per_m`, `electric_field_norm_V_per_m`, `lattice_temperature_K` and `doping_concentration_cm_3`.

| Model | Additional populated arrays |
|---|---|
| PBMC | `energy_eV`, `gamma_eV`, `valley_index`, `local_k_1_per_m` |
| ADMC | `mobility_m2_per_V_s`, `diffusion_m2_per_s`, `drift_velocity_m_per_s` |
| FBMC | `energy_eV`, `band_index`, `k_1_per_m` |

Unavailable floating-point values are NaN and unavailable indices are −1.

### Device mesh fields (VTU schema 2)

Coordinates are in µm. Each group below corresponds to a boolean override in `output.visualization.mesh`. Solvers omit fields they do not produce. Frozen-field runs can have a cell field without a potential or deposited densities.

| Group | Point arrays |
|---|---|
| All presets when deposited | `electron_density_cm_3`, `hole_density_cm_3` |
| `electrostatics` | `potential_V`, `electric_field_V_per_m`, `electric_field_norm_V_per_m` |
| `weighting_field` | `weighting_potential`, `weighting_field_1_per_m`, `weighting_field_norm_1_per_m` |
| `materials` | `lattice_temperature_K` |
| `doping` | `donor_density_cm_3`, `acceptor_density_cm_3`, `net_doping_cm_3` |
| `charge_density` | `net_mobile_density_cm_3`, `mobile_charge_density_C_per_m3`, `fixed_charge_density_C_per_m3`, `space_charge_density_C_per_m3` |

Both vector fields are negative gradients. Net doping is donors minus acceptors. Net mobile density is holes minus electrons. Multiplying each by the positive elementary charge and 10⁶ gives fixed and mobile charge in C/m³. Space charge is their sum. Deposited densities follow the Poisson update schedule and may span several transport steps.

| Group | Cell arrays |
|---|---|
| `electrostatics` | `cell_electric_field_V_per_m` at the barycenter |
| `materials` | `region_id`, `material_id`, `relative_permittivity`, `cell_volume_m3` |
| `particle_statistics` | `particle_count`, `particle_weight_sum`, `mean_energy_eV`, `mean_speed_m_per_s`, `current_density_A_per_m2`, `mean_particle_field_norm_V_per_m`, `mean_mobility_m2_per_V_s`, `mean_diffusion_m2_per_s` |
| `carrier_resolved` | Each of `electron_` and `hole_` followed by `particle_count`, `weight_sum`, `mean_energy_eV`, `mean_speed_m_per_s`, `mean_velocity_m_per_s` or `current_density_A_per_m2` |
| `transport_model_fractions` | `pbmc_weight_fraction` with `admc_weight_fraction` for MMMC or `fbmc_weight_fraction` for HBMC |

Region IDs come from the bulk mesh. Material IDs use the [material enumeration](../src/Physics/materials.hpp). Unknown materials have ID −1 and unavailable permittivity is NaN. In 2D the volume uses `geometry_2d.effective_depth_um`.

Cell statistics use the active particles at the frame time. Counts are unweighted. Means and model fractions use particle weights and are NaN when the relevant weight is zero. Energy uses PBMC and FBMC carriers. Mobility and diffusion use ADMC carriers. The particle field statistic averages field magnitudes sampled at particle positions. Current density sums signed, weighted charge times velocity and divides by cell volume. Empty cells have zero current. ADMC velocities include stochastic motion.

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
