# Application benchmarks

Measure whole UltimateEPM commands on silicon workloads. Hyperfine times process
startup, input loading, numerical work and normal output. Fixture generation,
compilation and output validation are outside the timer.

## Run

From the repository root, use Python 3.9 or newer with PyYAML.

```bash
cmake -S . -B build -DENABLE_BENCHMARKS=ON
cmake --build build --target benchmark --parallel 4
```

CMake builds the required applications and runs the quick profile. To select a
group, replace `benchmark` with `benchmark_epm`, `benchmark_bz`, `benchmark_bulk`
or `benchmark_device`. The build parallelism controls compilation only.
Run one benchmark target at a time on an idle machine.

Benchmarks are disabled by default. When enabled, CMake looks for Hyperfine
on PATH. You can set `-DHYPERFINE_EXECUTABLE=/path/to/hyperfine`. If absent, CPM
downloads the [Hyperfine 2.0.0 release](https://github.com/sharkdp/hyperfine/releases/tag/v2.0.0)
for the host and verifies its SHA-256 digest. Archives are configured for Linux,
macOS and Windows on x86-64 and ARM64. Other hosts require a local executable.
The runner supports the JSON formats of Hyperfine 1.19 and 2.0.

## Select workloads

After building the applications, use the Python runner for individual cases,
thread counts and repetition settings. It reads the Hyperfine path recorded by
CMake in the selected build directory.

```bash
python3 benchmarks/run.py --list
python3 benchmarks/run.py --profile smoke
python3 benchmarks/run.py --suite bulk --threads 4 --profile standard
python3 benchmarks/run.py --case bulk_pbmc --threads 2 --warmup 2 --repeat 5
```

| Profile | Warm-ups | Measured runs | Use |
| --- | ---: | ---: | --- |
| smoke | 0 | 1 | Verify inputs and output checks |
| quick | 1 | 3 | Development feedback |
| standard | 1 | 7 | Compare builds on the same host |

The [suite definition](suite.yaml) fixes the sizes and command arguments for
each profile. Keep the inputs and profile constant when comparing revisions.
Increment the suite version when changing the workload definitions.

| Case | Workload | Output checks |
| --- | --- | --- |
| `epm_bands` | Eight bands along L–Γ–X | k-point count, finite energies and plausible sampled gap |
| `bz_dos` | Six bands on a coarse full-zone mesh | Grid length and finite, nonempty DOS per band |
| `bulk_admc` | Electron drift and diffusion | Particle count, finite drift and positive diffusion |
| `bulk_pbmc` | Self-scattering electron transport | Positive sample weight and mean energy, finite velocity |
| `bulk_fbmc` | Full-band electron transport | Same transport checks plus completion flag |
| `device_pbmc` | Reverse-biased PN junction | Final time reached and finite terminal current |

The runner generates the BZ mesh and bands once per invocation when needed.
FBMC also needs a rate table, generated once before timing. Each repetition
writes fresh output in a temporary directory. Hyperfine runs [the validation
hook](validate.py) after each execution and the runner removes temporary data
at the end. These checks detect incomplete or implausible runs. They do not
establish statistical equivalence of Monte Carlo results.

The default thread count is one. The runner sets the OpenMP thread count,
disables dynamic OpenMP teams and limits OpenBLAS and MKL to one thread.
Bulk ADMC has no explicit thread argument. Bulk PBMC uses the existing
per-thread seed policy, so changing the thread count can change trajectories.
Other stochastic workloads request seed 1234.

## Compare two builds

Run the same cases with `--build-dir build-a` and `--build-dir build-b`.
Each invocation prints its timestamped result directory. Pass those paths
in baseline, candidate order. Each argument can also be the path to a
`summary.csv` file with its sibling `environment.json`.

```bash
python3 benchmarks/compare.py benchmarks/results/BASELINE benchmarks/results/CANDIDATE
```

Speedup is baseline median divided by candidate median. Values above 1 indicate
a faster candidate. The comparison rejects different case sets, suite contents,
profiles, thread counts or repetition settings. When fixture hashes differ,
affected cases show both medians and `N/A` for speedup. If no comparable
cases remain, the command exits with an error. Check run-to-run spread
before interpreting a small change.

Results default to the Git-ignored `benchmarks/results/` directory. Override
it with `--results-dir`. Each completed run contains:

- `summary.csv` with wall times in seconds and peak RSS in MiB when available.
- `environment.json` with the checkout revision and dirty flag, CMake settings,
  CPU, platform, Hyperfine version, workload hash and input checksums.
- Per-case Hyperfine JSON with the command and raw measurements.
- Per-case checks in JSON Lines format, including warm-ups, and `preparation.log`.

The Git revision describes the checkout at measurement time. Rebuild before
running Python directly to ensure the executable matches the checkout.
