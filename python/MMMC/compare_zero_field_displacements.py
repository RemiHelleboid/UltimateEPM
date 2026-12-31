#!/usr/bin/env python3
"""Compare zero-field ADMC/PBMC displacement distributions at several lags."""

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


LAGS_PS = np.array([0.00067, 0.01, 0.1, 1.0, 5.0, 20.0])
AXES = ("x", "y", "z")
COLORS = {"ADMC": "tab:blue", "PBMC": "tab:orange"}
ADMC_D_M2_PER_S = 3.464167971382362e-3


def run_checked(command: list[str], log: Path) -> None:
    result = subprocess.run(command, text=True, capture_output=True, check=False)
    log.write_text(result.stdout + result.stderr)
    if result.returncode != 0:
        raise RuntimeError(f"Command failed ({result.returncode}); see {log}")


def lag_tag(lag_ps: float) -> str:
    return f"{lag_ps:g}ps"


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

    for lag_ps in LAGS_PS:
        lag_s = lag_ps * 1.0e-12
        tag = lag_tag(lag_ps)

        admc_dir = raw / f"admc_{tag}"
        run_checked(
            [
                str(admc), "-d", str(admc_dir), "-p", "electron", "-N", str(particles),
                "-t", f"{lag_s:.17g}", "--dt", f"{lag_s:.17g}", "-T", "300",
                "--doping", "0", "--Ex", "0", "--Ey", "0", "--Ez", "0",
                "--seed", "5489", "--export-displacements",
            ],
            raw / f"admc_{tag}.log",
        )

        pbmc_dir = raw / f"pbmc_{tag}"
        run_checked(
            [
                str(pbmc), "-d", str(pbmc_dir), "-m", "Si", "-p", "electron",
                "--runner", "self-scattering", "-N", str(particles), "-j", str(threads),
                "-t", f"{lag_s:.17g}", "-T", "300", "--Ex", "0",
                "--impurity-density", "0", "--warmup", "0", "-e", "2",
                "--gamma-samples", "500", "--export-displacements",
            ],
            raw / f"pbmc_{tag}.log",
        )


def load_displacements(path: Path) -> np.ndarray:
    values = np.genfromtxt(path, delimiter=",", names=True)
    return np.column_stack([values[f"d{axis}_m"] for axis in AXES])


def all_data(output: Path) -> dict[tuple[str, float], np.ndarray]:
    result: dict[tuple[str, float], np.ndarray] = {}
    for lag_ps in LAGS_PS:
        tag = lag_tag(lag_ps)
        for model in ("ADMC", "PBMC"):
            path = output / "raw" / f"{model.lower()}_{tag}" / "final_displacements.csv"
            result[(model, lag_ps)] = load_displacements(path)
    return result


def central_moments(values: np.ndarray) -> tuple[float, float, float, float]:
    mean = float(values.mean())
    centered = values - mean
    std = float(centered.std(ddof=1))
    if std == 0.0:
        return mean, std, math.nan, math.nan
    skew = float(np.mean((centered / std) ** 3))
    excess_kurtosis = float(np.mean((centered / std) ** 4) - 3.0)
    return mean, std, skew, excess_kurtosis


def write_statistics(output: Path, data: dict[tuple[str, float], np.ndarray]) -> None:
    rows: list[dict[str, float | str | int]] = []
    isotropy_rows: list[dict[str, float | str]] = []
    for lag_ps in LAGS_PS:
        for model in ("ADMC", "PBMC"):
            displacement = data[(model, lag_ps)]
            stds = []
            for axis_index, axis in enumerate(AXES):
                values = displacement[:, axis_index]
                mean, std, skew, kurtosis = central_moments(values)
                stds.append(std)
                q01, q05, q50, q95, q99 = np.quantile(values, [0.01, 0.05, 0.5, 0.95, 0.99])
                rows.append(
                    {
                        "model": model, "lag_ps": lag_ps, "axis": axis,
                        "sample_count": len(values), "mean_m": mean, "std_m": std,
                        "skewness": skew, "excess_kurtosis": kurtosis,
                        "q01_m": q01, "q05_m": q05, "median_m": q50,
                        "q95_m": q95, "q99_m": q99,
                    }
                )
            correlation = np.corrcoef(displacement, rowvar=False)
            isotropy_rows.append(
                {
                    "model": model, "lag_ps": lag_ps,
                    "max_std_over_min_std": max(stds) / min(stds),
                    "corr_xy": correlation[0, 1], "corr_xz": correlation[0, 2],
                    "corr_yz": correlation[1, 2],
                }
            )

    with (output / "displacement_statistics.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    with (output / "isotropy_statistics.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(isotropy_rows[0]))
        writer.writeheader()
        writer.writerows(isotropy_rows)


def normal_pdf(x: np.ndarray) -> np.ndarray:
    return np.exp(-0.5 * x * x) / math.sqrt(2.0 * math.pi)


def plot_raw_components(output: Path, data: dict[tuple[str, float], np.ndarray]) -> None:
    fig, axes = plt.subplots(len(LAGS_PS), 3, figsize=(14, 3.2 * len(LAGS_PS)), constrained_layout=True)
    for row_index, lag_ps in enumerate(LAGS_PS):
        combined = np.concatenate([data[(model, lag_ps)].ravel() for model in ("ADMC", "PBMC")]) * 1.0e9
        limit = float(np.quantile(np.abs(combined), 0.997))
        bins = np.linspace(-limit, limit, 100)
        for axis_index, axis in enumerate(AXES):
            ax = axes[row_index, axis_index]
            for model in ("ADMC", "PBMC"):
                values_nm = data[(model, lag_ps)][:, axis_index] * 1.0e9
                ax.hist(values_nm, bins=bins, density=True, histtype="step", linewidth=1.5,
                        color=COLORS[model], label=model)
            ax.axvline(0.0, color="black", linewidth=0.8, alpha=0.5)
            ax.set_title(rf"$\Delta {axis}$, $\tau={lag_ps:g}$ ps")
            ax.set_xlabel("Displacement (nm)")
            ax.set_ylabel("Density (1/nm)")
            ax.grid(True, alpha=0.25)
            if row_index == 0 and axis_index == 0:
                ax.legend()
    fig.suptitle("Zero-field displacement-component distributions — intrinsic Si electrons, 300 K")
    fig.savefig(output / "displacement_components_by_lag.png", dpi=170)
    fig.savefig(output / "displacement_components_by_lag.pdf")
    plt.close(fig)


def plot_standardized(output: Path, data: dict[tuple[str, float], np.ndarray]) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(14, 8), constrained_layout=True)
    axes_flat = axes.flat
    bins = np.linspace(-5.0, 5.0, 120)
    normal_x = np.linspace(-5.0, 5.0, 500)
    for index, lag_ps in enumerate(LAGS_PS):
        ax = axes_flat[index]
        for model in ("ADMC", "PBMC"):
            displacement = data[(model, lag_ps)]
            standardized_axes = []
            for axis_index in range(3):
                values = displacement[:, axis_index]
                standardized_axes.append((values - values.mean()) / values.std(ddof=1))
            standardized = np.concatenate(standardized_axes)
            ax.hist(standardized, bins=bins, density=True, histtype="step", linewidth=1.5,
                    color=COLORS[model], label=model)
        ax.plot(normal_x, normal_pdf(normal_x), "k--", linewidth=1.1, label="Normal distribution")
        ax.set_title(rf"$\tau={lag_ps:g}$ ps, pooled $x/y/z$")
        ax.set_xlabel(r"Standardized displacement $(\Delta_i-\bar\Delta_i)/\sigma_i$")
        ax.set_ylabel("Density")
        ax.grid(True, alpha=0.25)
        ax.legend(fontsize=8)
    axes_flat[-1].axis("off")
    fig.suptitle("Shape comparison independent of displacement width")
    fig.savefig(output / "standardized_displacement_distributions.png", dpi=170)
    fig.savefig(output / "standardized_displacement_distributions.pdf")
    plt.close(fig)


def plot_width_and_shape(output: Path, data: dict[tuple[str, float], np.ndarray]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)
    for model in ("ADMC", "PBMC"):
        std = np.array(
            [[data[(model, lag_ps)][:, axis].std(ddof=1) for axis in range(3)] for lag_ps in LAGS_PS]
        )
        kurtosis = []
        for lag_ps in LAGS_PS:
            axis_kurtosis = [central_moments(data[(model, lag_ps)][:, axis])[3] for axis in range(3)]
            kurtosis.append(np.mean(axis_kurtosis))
        axes[0].plot(LAGS_PS, std.mean(axis=1) * 1.0e9, "o-", color=COLORS[model], label=model)
        axes[0].fill_between(LAGS_PS, std.min(axis=1) * 1.0e9, std.max(axis=1) * 1.0e9,
                             color=COLORS[model], alpha=0.15)
        axes[1].plot(LAGS_PS, np.asarray(kurtosis), "o-", color=COLORS[model], label=model)

    tau_s = LAGS_PS * 1.0e-12
    axes[0].plot(LAGS_PS, np.sqrt(2.0 * ADMC_D_M2_PER_S * tau_s) * 1.0e9,
                 "k--", label=r"$\sqrt{2D_\mathrm{ADMC}\tau}$")

    pbmc_sigma = np.array(
        [[data[("PBMC", lag_ps)][:, axis].std(ddof=1) for axis in range(3)] for lag_ps in LAGS_PS]
    ).mean(axis=1)
    admc_sigma = np.array(
        [[data[("ADMC", lag_ps)][:, axis].std(ddof=1) for axis in range(3)] for lag_ps in LAGS_PS]
    ).mean(axis=1)
    axes[2].plot(LAGS_PS, pbmc_sigma / admc_sigma, "o-", color="tab:purple", label="PBMC / ADMC")
    axes[2].axhline(1.0, color="black", linestyle="--")

    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlabel("Lag $\\tau$ (ps)")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8)
    axes[0].set_yscale("log")
    axes[0].set_ylabel("Mean component standard deviation (nm)")
    axes[0].set_title("Distribution width")
    axes[1].axhline(0.0, color="black", linestyle="--")
    axes[1].set_ylabel("Mean excess kurtosis")
    axes[1].set_title("Non-Gaussianity")
    axes[2].set_ylabel(r"$\sigma_\mathrm{PBMC}/\sigma_\mathrm{ADMC}$")
    axes[2].set_title("Relative jump width")
    fig.suptitle("Zero-field displacement evolution with observation lag")
    fig.savefig(output / "displacement_moments_vs_lag.png", dpi=180)
    fig.savefig(output / "displacement_moments_vs_lag.pdf")
    plt.close(fig)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--particles", type=int, default=20_000)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--plot-only", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    repo = Path(__file__).resolve().parents[2]
    output = (args.output or repo / "python/MMMC/zero_field_displacements_300K").resolve()
    output.mkdir(parents=True, exist_ok=True)
    if not args.plot_only:
        run_benchmark(repo, output, args.particles, args.threads)
    data = all_data(output)
    write_statistics(output, data)
    plot_raw_components(output, data)
    plot_standardized(output, data)
    plot_width_and_shape(output, data)
    print(f"Results written to {output}")


if __name__ == "__main__":
    main()
