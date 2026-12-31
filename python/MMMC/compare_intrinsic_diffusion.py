#!/usr/bin/env python3
"""Compare intrinsic-silicon electron diffusion in bulk ADMC and PBMC.

The benchmark deliberately removes device, interface, field, and impurity
effects.  Each simulator starts an electron ensemble at the origin and the
directional diffusion estimator is evaluated at the requested observation
lags:

    D_i(tau) = Var[x_i(tau)] / (2 tau).

PBMC is ballistic at very short lag and only approaches a diffusion plateau
after momentum randomisation.  ADMC is a Brownian model and is diffusive by
construction at every lag.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import shutil
import subprocess
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/uepm-matplotlib")
os.environ.setdefault("XDG_CACHE_HOME", "/tmp/uepm-xdg-cache")

import matplotlib.pyplot as plt
import numpy as np


K_B = 1.380649e-23
Q_E = 1.602176634e-19
TEMPERATURE_K = 300.0
LAGS_PS = np.array([0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0])


def run_checked(command: list[str], log_path: Path) -> None:
    result = subprocess.run(command, text=True, capture_output=True, check=False)
    log_path.write_text(result.stdout + result.stderr)
    if result.returncode != 0:
        raise RuntimeError(f"Command failed ({result.returncode}); see {log_path}")


def read_single_row(path: Path) -> dict[str, str]:
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 1:
        raise RuntimeError(f"Expected one data row in {path}, found {len(rows)}")
    return rows[0]


def run_benchmark(repo: Path, output: Path, particles: int, threads: int) -> None:
    admc = repo / "build/apps/bulk_admc.epm"
    pbmc = repo / "build/apps/bulk_pbmc.epm"
    for executable in (admc, pbmc):
        if not executable.is_file():
            raise FileNotFoundError(f"Missing executable: {executable}")

    raw = output / "raw"
    if raw.exists():
        shutil.rmtree(raw)
    raw.mkdir(parents=True)

    records: list[dict[str, float | str | int]] = []
    for lag_ps in LAGS_PS:
        lag_s = lag_ps * 1.0e-12
        lag_tag = f"{lag_ps:g}ps"

        admc_dir = raw / f"admc_{lag_tag}"
        run_checked(
            [
                str(admc), "-d", str(admc_dir), "-p", "electron",
                "-N", str(particles), "-t", f"{lag_s:.17g}",
                "--dt", f"{lag_s:.17g}", "-T", "300", "--doping", "0",
                "--Ex", "0", "--Ey", "0", "--Ez", "0", "--seed", "5489",
            ],
            raw / f"admc_{lag_tag}.log",
        )
        row = read_single_row(admc_dir / "observables.csv")
        records.append(
            {
                "model": "ADMC", "lag_ps": lag_ps, "particles": particles,
                "Dx_m2_per_s": float(row["measured_diffusion_x_m2_per_s"]),
                "Dy_m2_per_s": float(row["measured_diffusion_y_m2_per_s"]),
                "Dz_m2_per_s": float(row["measured_diffusion_z_m2_per_s"]),
                "model_reference_D_m2_per_s": float(row["einstein_diffusion_m2_per_s"]),
            }
        )

        pbmc_dir = raw / f"pbmc_{lag_tag}"
        run_checked(
            [
                str(pbmc), "-d", str(pbmc_dir), "-m", "Si", "-p", "electron",
                "--runner", "self-scattering", "-N", str(particles),
                "-j", str(threads), "-t", f"{lag_s:.17g}", "-T", "300",
                "--Ex", "0", "--impurity-density", "0", "--warmup", "0",
                "-e", "2", "--gamma-samples", "500",
            ],
            raw / f"pbmc_{lag_tag}.log",
        )
        row = read_single_row(pbmc_dir / "observables.csv")
        records.append(
            {
                "model": "PBMC", "lag_ps": lag_ps, "particles": particles,
                "Dx_m2_per_s": float(row["diffusion_x_m2_per_s"]),
                "Dy_m2_per_s": float(row["diffusion_y_m2_per_s"]),
                "Dz_m2_per_s": float(row["diffusion_z_m2_per_s"]),
                "model_reference_D_m2_per_s": math.nan,
            }
        )

    fields = list(records[0])
    with (output / "diffusion_vs_lag.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)


def load_data(path: Path) -> dict[str, dict[str, np.ndarray]]:
    grouped: dict[str, list[dict[str, str]]] = {"ADMC": [], "PBMC": []}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            grouped[row["model"]].append(row)

    result: dict[str, dict[str, np.ndarray]] = {}
    for model, rows in grouped.items():
        rows.sort(key=lambda row: float(row["lag_ps"]))
        result[model] = {
            "lag_ps": np.array([float(row["lag_ps"]) for row in rows]),
            "D": np.array(
                [[float(row[f"D{axis}_m2_per_s"]) for axis in "xyz"] for row in rows]
            ),
            "reference_D": np.array(
                [float(row["model_reference_D_m2_per_s"]) for row in rows]
            ),
        }
    return result


def linear_diffusion_fit(lag_ps: np.ndarray, diffusion: np.ndarray, minimum_lag_ps: float) -> tuple[float, float]:
    mask = lag_ps >= minimum_lag_ps
    tau_s = lag_ps[mask] * 1.0e-12
    mean_squared_displacement = 2.0 * tau_s * diffusion[mask].mean(axis=1)
    slope, intercept = np.polyfit(2.0 * tau_s, mean_squared_displacement, 1)
    return float(slope), float(intercept)


def plot_and_summarize(output: Path, fit_minimum_ps: float) -> None:
    data = load_data(output / "diffusion_vs_lag.csv")
    admc = data["ADMC"]
    pbmc = data["PBMC"]

    admc_reference = float(admc["reference_D"][np.isfinite(admc["reference_D"])][0])
    admc_measured = float(np.mean(admc["D"]))
    pbmc_fit, pbmc_intercept = linear_diffusion_fit(pbmc["lag_ps"], pbmc["D"], fit_minimum_ps)
    pbmc_final_apparent = float(pbmc["D"][-1].mean())
    thermal_voltage = K_B * TEMPERATURE_K / Q_E
    admc_mobility = admc_reference / thermal_voltage
    pbmc_equivalent_mobility = pbmc_fit / thermal_voltage
    relative_difference = (pbmc_fit / admc_reference - 1.0) * 100.0

    summary_rows = [
        ("temperature_K", TEMPERATURE_K, "K"),
        ("electric_field_V_per_m", 0.0, "V/m"),
        ("doping_cm_3", 0.0, "cm^-3"),
        ("admc_einstein_D", admc_reference, "m^2/s"),
        ("admc_measured_D", admc_measured, "m^2/s"),
        ("admc_mobility", admc_mobility, "m^2/(V s)"),
        ("pbmc_long_time_D_fit", pbmc_fit, "m^2/s"),
        ("pbmc_apparent_D_at_maximum_lag", pbmc_final_apparent, "m^2/s"),
        ("pbmc_equivalent_mobility", pbmc_equivalent_mobility, "m^2/(V s)"),
        ("pbmc_minus_admc", relative_difference, "%"),
        ("pbmc_fit_minimum_lag", fit_minimum_ps, "ps"),
        ("pbmc_msd_fit_intercept", pbmc_intercept, "m^2"),
    ]
    with (output / "summary.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["quantity", "value", "unit"])
        writer.writerows(summary_rows)

    with (output / "pbmc_fit_sensitivity.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["minimum_lag_ps", "fitted_D_m2_per_s", "msd_intercept_m2"])
        for minimum_lag in (1.0, 2.0, 5.0, 10.0):
            fitted_D, fitted_intercept = linear_diffusion_fit(pbmc["lag_ps"], pbmc["D"], minimum_lag)
            writer.writerow([minimum_lag, fitted_D, fitted_intercept])

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), constrained_layout=True)
    colors = {"ADMC": "tab:blue", "PBMC": "tab:orange"}
    for model, values in data.items():
        lag = values["lag_ps"]
        directional = values["D"]
        mean = directional.mean(axis=1)
        low = directional.min(axis=1)
        high = directional.max(axis=1)
        axes[0].plot(lag, mean, "o-", color=colors[model], label=model)
        axes[0].fill_between(lag, low, high, color=colors[model], alpha=0.16)

        tau_s = lag * 1.0e-12
        msd = 2.0 * tau_s * mean
        axes[1].loglog(lag, msd, "o-", color=colors[model], label=model)

    axes[0].axhline(admc_reference, color="black", linestyle="--", linewidth=1.3,
                    label=r"ADMC Einstein $D=\mu k_BT/q$")
    axes[0].axhline(pbmc_fit, color="tab:orange", linestyle=":", linewidth=1.8,
                    label=f"PBMC fit, lag >= {fit_minimum_ps:g} ps")
    axes[0].axvspan(LAGS_PS.min(), fit_minimum_ps, color="0.5", alpha=0.08,
                    label="PBMC transient regime")
    axes[0].set_xscale("log")
    axes[0].set_xlabel("Observation lag (ps)")
    axes[0].set_ylabel(r"Apparent directional diffusion $D_i(\tau)$ (m$^2$/s)")
    axes[0].set_title("Diffusion coefficient versus observation lag")
    axes[0].grid(True, which="both", alpha=0.3)
    axes[0].legend(fontsize=8)

    lag_line = np.geomspace(LAGS_PS.min(), LAGS_PS.max(), 300)
    axes[1].loglog(lag_line, 2.0 * admc_reference * lag_line * 1.0e-12,
                   "k--", linewidth=1.3, label="Einstein diffusive slope")
    axes[1].set_xlabel("Observation lag (ps)")
    axes[1].set_ylabel(r"Mean directional MSD (m$^2$)")
    axes[1].set_title("Ballistic-to-diffusive crossover")
    axes[1].grid(True, which="both", alpha=0.3)
    axes[1].legend(fontsize=8)

    fig.suptitle("Intrinsic Si electrons: 300 K, zero field, zero doping")
    fig.savefig(output / "intrinsic_diffusion_comparison.png", dpi=180)
    fig.savefig(output / "intrinsic_diffusion_comparison.pdf")
    plt.close(fig)

    print(f"ADMC Einstein D       = {admc_reference:.6e} m^2/s")
    print(f"PBMC long-time fit D  = {pbmc_fit:.6e} m^2/s")
    print(f"PBMC - ADMC           = {relative_difference:+.2f} %")
    print(f"Results written to {output}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--particles", type=int, default=20_000)
    parser.add_argument("--threads", type=int, default=1,
                        help="Use one thread for deterministic PBMC results")
    parser.add_argument("--fit-minimum-ps", type=float, default=2.0)
    parser.add_argument("--plot-only", action="store_true",
                        help="Reuse an existing diffusion_vs_lag.csv")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    repo = Path(__file__).resolve().parents[2]
    output = (args.output or (repo / "python/MMMC/intrinsic_diffusion_300K")).resolve()
    output.mkdir(parents=True, exist_ok=True)
    if not args.plot_only:
        run_benchmark(repo, output, args.particles, args.threads)
    plot_and_summarize(output, args.fit_minimum_ps)


if __name__ == "__main__":
    main()
