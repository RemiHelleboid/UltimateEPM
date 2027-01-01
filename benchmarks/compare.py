#!/usr/bin/env python3
"""Compare median wall times for two matching UltimateEPM benchmark runs."""

import argparse
import csv
import json
from pathlib import Path


# Suite v1 stored hashes for the whole run, including cases with no fixtures.
FIXTURE_USERS = {
    "bz_bands.msh": {"bz_dos", "bulk_fbmc"},
    "rates.csv": {"bulk_fbmc"},
    "pn_reverse.yaml": {"device_pbmc"},
    "pn_2d.msh": {"device_pbmc"},
}


def load(path):
    directory = path.parent if path.name == "summary.csv" and not path.is_dir() else path
    if not directory.is_dir():
        raise ValueError(f"{path}: expected a benchmark directory or its summary.csv")
    environment = json.loads((directory / "environment.json").read_text())
    with (directory / "summary.csv").open(newline="") as stream:
        times = {row["case"]: float(row["median_s"]) for row in csv.DictReader(stream)}
    return environment, times


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline", "candidate"):
        parser.add_argument(name, type=Path, help="Run directory or its summary.csv")
    args = parser.parse_args()
    try:
        base, before = load(args.baseline)
        candidate, after = load(args.candidate)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.error(f"Cannot read benchmark results: {error}")
    for field in ("suite_sha256", "profile", "threads", "warmup", "repeat"):
        if base.get(field) != candidate.get(field):
            parser.error(f"Cannot compare runs with different {field}")
    if before.keys() != after.keys():
        parser.error("Select the same cases for both runs")
    if not all(isinstance(run.get("fixtures"), dict) for run in (base, candidate)):
        parser.error("Missing fixture metadata in environment.json")
    excluded = set()
    for fixture in sorted(base["fixtures"].keys() | candidate["fixtures"].keys()):
        if base["fixtures"].get(fixture) != candidate["fixtures"].get(fixture):
            # Unknown dependencies must never produce a misleading speedup.
            users = FIXTURE_USERS.get(fixture, before.keys()) & before.keys()
            excluded.update(users)
            print(f"Warning: {fixture} differs. Skipping speedup for {', '.join(sorted(users))}.")
    for field in ("host", "cpu", "hyperfine"):
        if base.get(field) != candidate.get(field):
            print(f"Warning: different {field} ({base.get(field)} vs {candidate.get(field)})")
    print(f"{'Case':<18} {'Baseline (s)':>14} {'Candidate (s)':>14} {'Speedup':>10}")
    for name, seconds in before.items():
        speedup = "N/A" if name in excluded else f"{seconds / after[name]:.3f}x"
        print(f"{name:<18} {seconds:14.5f} {after[name]:14.5f} {speedup:>10}")
    if excluded == before.keys():
        parser.error("No comparable cases remain. Run both builds with identical fixtures.")


if __name__ == "__main__":
    main()
