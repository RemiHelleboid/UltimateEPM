"""Hyperfine --conclude hook. Validate and isolate each run outside the timer."""

import csv
import json
import math
import sys
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(line for line in stream if not line.startswith("#")))


def number(row, field):
    value = float(row[field])
    check(math.isfinite(value), f"non-finite {field}")
    return value


def validate(case, size, output):
    if case == "epm_bands":
        data = rows(next(output.glob("EPM_Si_nb_bands_8_path_LGX_*.txt")))
        check(len(data) == int(size), "unexpected k-point count")
        bands = [[number(row, f"band_{i}") for i in range(8)] for row in data]
        gap = min(b[4] for b in bands) - max(b[3] for b in bands)
        check(0.8 < gap < 1.4, f"unexpected silicon gap {gap} eV")
        return {"gap_eV": gap}
    if case == "bz_dos":
        data = rows(output)
        check(len(data) == int(size), "unexpected DOS grid size")
        for i in range(6):
            check(max(number(row, f"dos_band_{i}") for row in data) > 0, f"empty DOS band {i}")
        return {"energies": len(data)}
    if case == "device_pbmc":
        data = rows(output / "observables" / "history.csv")
        end = number(data[-1], "time_s")
        check(end >= float(size) * (1 - 1e-9), "device stopped early")
        return {"time_s": end, "ramo_total_A": number(data[-1], "ramo_total_A")}

    (row,) = rows(output / "observables.csv")
    if case == "bulk_admc":
        check(number(row, "number_particles") == int(size), "wrong particle count")
        check(number(row, "measured_diffusion_x_m2_per_s") > 0, "invalid diffusion")
        return {"velocity": number(row, "measured_drift_x_m_per_s")}
    if case == "bulk_fbmc":
        check(number(row, "run_complete") == 1, "FBMC did not complete")
    check(number(row, "sample_count") > 0, "empty transport sample")
    energy = number(row, "mean_kinetic_energy_eV")
    check(energy > 0, "invalid mean kinetic energy")
    return {"energy_eV": energy, "velocity": number(row, "mean_velocity_x_m_per_s")}


if __name__ == "__main__":
    case, size = sys.argv[1:]
    output = Path("DOS_bz_bands.csv" if case == "bz_dos" else "out")
    result = validate(case, size, output)
    # The runner gives each benchmark a fresh temporary working directory.
    output.rename(f"sample-{len(list(Path.cwd().glob('sample-*')))}")
    with Path("checks.jsonl").open("a") as log:
        print(json.dumps(result), file=log)
