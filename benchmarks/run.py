#!/usr/bin/env python3
"""Run the UltimateEPM application benchmarks with Hyperfine."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import platform
import shlex
import shutil
import statistics
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SUITE = HERE / "suite.yaml"


def positive(value):
    count = int(value)
    if count < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return count


def arguments(suite):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path, default=ROOT / "build")
    parser.add_argument("--apps-dir", type=Path, help="Override the executable directory")
    parser.add_argument("--hyperfine", type=Path, help="Override CMake discovery")
    parser.add_argument("--profile", choices=suite["profiles"], default="quick")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--suite", choices=["all", "epm", "bz", "bulk", "device"], default="all")
    selection.add_argument("--case", choices=suite["cases"])
    parser.add_argument("--threads", type=positive, default=1)
    parser.add_argument("--repeat", type=positive)
    parser.add_argument("--warmup", type=int)
    parser.add_argument("--results-dir", type=Path, default=HERE / "results")
    parser.add_argument("--list", action="store_true", help="List workloads without running them")
    args = parser.parse_args()
    defaults = suite["profiles"][args.profile]
    args.repeat = args.repeat or defaults["repeat"]
    if args.warmup is None:
        args.warmup = defaults["warmup"]
    if args.warmup < 0:
        parser.error("--warmup must be non-negative")
    args.build_dir = args.build_dir.resolve()
    args.apps_dir = (args.apps_dir or args.build_dir / "apps").resolve()
    return args


def find_hyperfine(args):
    configured = args.build_dir / "benchmarks" / "hyperfine-path.txt"
    if args.hyperfine:
        return args.hyperfine.resolve()
    if configured.exists():
        return Path(configured.read_text().strip())
    path = shutil.which("hyperfine")
    if not path:
        raise RuntimeError("Hyperfine missing. Configure CMake with -DENABLE_BENCHMARKS=ON.")
    return Path(path)


def measurements(report):
    (result,) = report["results"]
    if "times" in result:  # Hyperfine 1.x
        return result["times"], None
    times, peaks = [], []
    for sample in result["measurements"]:
        wall = sample["time_wall_clock"]
        if wall["unit"] != "second":
            raise ValueError(f"Unknown time unit: {wall['unit']}")
        times.append(wall["value"])
        peak = sample.get("memory_peak_resident")
        if peak and peak["unit"] == "byte":
            peaks.append(peak["value"] / 2**20)
    return times, max(peaks, default=None)


def metadata(args, hyperfine, suite):
    cache = args.build_dir / "CMakeCache.txt"
    options = {}
    if cache.exists():
        for line in cache.read_text().splitlines():
            if (
                line.startswith(("ENABLE_", "CMAKE_CXX_", "CMAKE_BUILD_TYPE:"))
                and "=" in line
                and ":INTERNAL=" not in line
            ):
                key, value = line.split("=", 1)
                options[key.split(":")[0]] = value
    revision = dirty = None
    if shutil.which("git") and (ROOT / ".git").exists():
        revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
        dirty = bool(subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT))
    cpu = platform.processor()
    if Path("/proc/cpuinfo").exists():
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu = line.partition(":")[2].strip()
                break
    return {
        "suite_version": suite["version"],
        "suite_sha256": hashlib.sha256(SUITE.read_bytes()).hexdigest(),
        "commit": revision,
        "dirty": dirty,
        "cpu": cpu,
        "host": platform.node(),
        "platform": platform.platform(),
        "logical_cpus": os.cpu_count(),
        "cmake": options,
        "hyperfine": subprocess.check_output([hyperfine, "--version"], text=True).strip(),
        "profile": args.profile,
        "threads": args.threads,
        "repeat": args.repeat,
        "warmup": args.warmup,
    }


def executable(args, name):
    return args.apps_dir / (name + ".exe" if os.name == "nt" else name)


def run_case(args, hyperfine, name, case, temp, results):
    work = temp / name
    work.mkdir()
    size = case["sizes"][args.profile]
    values = dict(root=ROOT, fixtures=temp, output=work / "out", threads=args.threads, size=size)
    command = [str(executable(args, name + ".epm"))]
    command.extend(str(arg).format(**values) for arg in case["args"])
    validate = [sys.executable, str(HERE / "validate.py"), name, str(size)]
    report = results / (name + ".json")
    print(f"\n{name} ({args.profile}, size {size})", flush=True)
    join = subprocess.list2cmdline if os.name == "nt" else shlex.join
    subprocess.run(
        [
            hyperfine,
            "--shell=none",
            "--warmup",
            str(args.warmup),
            "--runs",
            str(args.repeat),
            "--conclude",
            join(validate),
            "--export-json",
            report,
            join(command),
        ],
        cwd=work,
        check=True,
    )
    checks = work / "checks.jsonl"
    if len(checks.read_text().splitlines()) < args.repeat:
        raise RuntimeError(f"Missing output checks for {name}")
    shutil.copyfile(checks, results / f"{name}-checks.jsonl")
    times, peak = measurements(json.loads(report.read_text()))
    if len(times) != args.repeat:
        raise RuntimeError(f"Unexpected sample count for {name}")
    return dict(
        case=name,
        size=size,
        runs=len(times),
        median_s=statistics.median(times),
        mean_s=statistics.mean(times),
        stdev_s=statistics.stdev(times) if len(times) > 1 else None,
        min_s=min(times),
        max_s=max(times),
        peak_rss_mib=peak,
    )


def main():
    suite = yaml.safe_load(SUITE.read_text())
    args = arguments(suite)
    cases = {
        name: case
        for name, case in suite["cases"].items()
        if (not args.case or args.case == name) and (args.suite == "all" or name.startswith(args.suite + "_"))
    }
    if args.list:
        for name, case in cases.items():
            print(name, case["sizes"])
        return

    hyperfine = find_hyperfine(args)
    info = metadata(args, hyperfine, suite)
    fixtures = {f for case in cases.values() for f in case.get("fixtures", [])}
    commands = [cmd for key, steps in suite["fixtures"].items() if key in fixtures for cmd in steps]
    for exe in [cmd[0] for cmd in commands] + [name + ".epm" for name in cases]:
        if not executable(args, exe).is_file():
            raise RuntimeError(f"Missing {args.apps_dir / exe}. Build the corresponding CMake target first.")

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")
    results = args.results_dir.resolve() / f"{stamp}-{args.profile}"
    results.mkdir(parents=True)
    print(f"Results: {results}", flush=True)
    os.environ.update(
        OMP_NUM_THREADS=str(args.threads), OMP_DYNAMIC="FALSE", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"
    )
    with tempfile.TemporaryDirectory(prefix="uepm-bench-") as directory:
        temp = Path(directory)
        with (results / "preparation.log").open("w") as log:
            for exe, *params in commands:
                print(f"Preparing inputs with {exe}", flush=True)
                subprocess.run(
                    [executable(args, exe), *map(str, params)],
                    cwd=temp,
                    check=True,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                )
        inputs = [p for p in (temp / "bz_bands.msh", temp / "rates.csv") if p.exists()]
        if "device_pbmc" in cases:
            inputs.extend(ROOT / "examples/PBMC/PN" / name for name in ("pn_reverse.yaml", "pn_2d.msh"))
        info["fixtures"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
        (results / "environment.json").write_text(json.dumps(info, indent=2) + "\n")
        summaries = [run_case(args, hyperfine, name, case, temp, results) for name, case in cases.items()]
    with (results / "summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=summaries[0].keys())
        writer.writeheader()
        writer.writerows(summaries)
    print("\nMedian wall time")
    for row in summaries:
        print(f"{row['case']:<18} {row['median_s']:9.4f} s")
    print(f"\nValidated {len(summaries)} workloads. Summary: {results / 'summary.csv'}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"Benchmark failed: {error}")
