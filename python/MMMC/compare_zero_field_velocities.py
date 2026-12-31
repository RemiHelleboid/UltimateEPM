#!/usr/bin/env python3
"""Compare finite-lag and native ADMC/PBMC velocities at zero field."""

from __future__ import annotations

import argparse
import csv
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


def load_endpoint(path: Path) -> tuple[np.ndarray, np.ndarray, float]:
    values = np.genfromtxt(path, delimiter=",", names=True)
    displacement = np.column_stack([values[f"d{axis}_m"] for axis in AXES])
    native_velocity = np.column_stack([values[f"v{axis}_m_per_s"] for axis in AXES])
    time_s = float(np.asarray(values["time_s"]).flat[0])
    return displacement, native_velocity, time_s


def load_all(output: Path) -> dict[tuple[str, float, str], np.ndarray]:
    result: dict[tuple[str, float, str], np.ndarray] = {}
    for lag_ps in LAGS_PS:
        tag = lag_tag(lag_ps)
        for model in ("ADMC", "PBMC"):
            path = output / "raw" / f"{model.lower()}_{tag}" / "final_displacements.csv"
            displacement, native_velocity, time_s = load_endpoint(path)
            result[(model, lag_ps, "lag_average")] = displacement / time_s
            result[(model, lag_ps, "native")] = native_velocity
    return result


def moments(values: np.ndarray) -> tuple[float, float, float, float]:
    mean = float(values.mean())
    centered = values - mean
    std = float(centered.std(ddof=1))
    skewness = float(np.mean((centered / std) ** 3))
    kurtosis = float(np.mean((centered / std) ** 4) - 3.0)
    return mean, std, skewness, kurtosis


def write_statistics(output: Path, data: dict[tuple[str, float, str], np.ndarray]) -> None:
    component_rows: list[dict[str, float | str | int]] = []
    speed_rows: list[dict[str, float | str | int]] = []
    for definition in ("lag_average", "native"):
        for lag_ps in LAGS_PS:
            for model in ("ADMC", "PBMC"):
                velocity = data[(model, lag_ps, definition)]
                for axis_index, axis in enumerate(AXES):
                    mean, std, skewness, kurtosis = moments(velocity[:, axis_index])
                    component_rows.append(
                        {
                            "definition": definition, "model": model, "lag_ps": lag_ps,
                            "axis": axis, "sample_count": len(velocity), "mean_m_per_s": mean,
                            "std_m_per_s": std, "skewness": skewness,
                            "excess_kurtosis": kurtosis,
                        }
                    )
                speed = np.linalg.norm(velocity, axis=1)
                q05, q50, q95, q99 = np.quantile(speed, [0.05, 0.5, 0.95, 0.99])
                speed_rows.append(
                    {
                        "definition": definition, "model": model, "lag_ps": lag_ps,
                        "sample_count": len(speed), "mean_speed_m_per_s": speed.mean(),
                        "std_speed_m_per_s": speed.std(ddof=1), "q05_m_per_s": q05,
                        "median_m_per_s": q50, "q95_m_per_s": q95, "q99_m_per_s": q99,
                    }
                )
    with (output / "velocity_component_statistics.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(component_rows[0]))
        writer.writeheader()
        writer.writerows(component_rows)
    with (output / "speed_statistics.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(speed_rows[0]))
        writer.writeheader()
        writer.writerows(speed_rows)


def plot_component_grid(
    output: Path,
    data: dict[tuple[str, float, str], np.ndarray],
    definition: str,
    filename: str,
    title: str,
) -> None:
    fig, axes = plt.subplots(len(LAGS_PS), 3, figsize=(14, 3.2 * len(LAGS_PS)), constrained_layout=True)
    for row_index, lag_ps in enumerate(LAGS_PS):
        combined = np.concatenate(
            [data[(model, lag_ps, definition)].ravel() for model in ("ADMC", "PBMC")]
        ) / 1.0e3
        limit = float(np.quantile(np.abs(combined), 0.997))
        bins = np.linspace(-limit, limit, 100)
        for axis_index, axis in enumerate(AXES):
            ax = axes[row_index, axis_index]
            for model in ("ADMC", "PBMC"):
                values_km_per_s = data[(model, lag_ps, definition)][:, axis_index] / 1.0e3
                ax.hist(values_km_per_s, bins=bins, density=True, histtype="step",
                        linewidth=1.5, color=COLORS[model], label=model)
            ax.axvline(0.0, color="black", linewidth=0.8, alpha=0.5)
            ax.set_title(rf"${axis}$ component, $\tau={lag_ps:g}$ ps")
            ax.set_xlabel("Velocity (km/s)")
            ax.set_ylabel("Density (s/km)")
            ax.grid(True, alpha=0.25)
            if row_index == 0 and axis_index == 0:
                ax.legend()
    fig.suptitle(title)
    fig.savefig(output / f"{filename}.png", dpi=170)
    fig.savefig(output / f"{filename}.pdf")
    plt.close(fig)


def plot_speed_grid(
    output: Path,
    data: dict[tuple[str, float, str], np.ndarray],
    definition: str,
    filename: str,
    title: str,
) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(14, 8), constrained_layout=True)
    for index, lag_ps in enumerate(LAGS_PS):
        ax = axes.flat[index]
        speeds = {
            model: np.linalg.norm(data[(model, lag_ps, definition)], axis=1) / 1.0e3
            for model in ("ADMC", "PBMC")
        }
        limit = float(np.quantile(np.concatenate(list(speeds.values())), 0.997))
        bins = np.linspace(0.0, limit, 100)
        for model in ("ADMC", "PBMC"):
            ax.hist(speeds[model], bins=bins, density=True, histtype="step",
                    linewidth=1.5, color=COLORS[model], label=model)
        ax.set_title(rf"$\tau={lag_ps:g}$ ps")
        ax.set_xlabel("Speed (km/s)")
        ax.set_ylabel("Density (s/km)")
        ax.grid(True, alpha=0.25)
        ax.legend(fontsize=8)
    fig.suptitle(title)
    fig.savefig(output / f"{filename}.png", dpi=170)
    fig.savefig(output / f"{filename}.pdf")
    plt.close(fig)


def plot_widths(output: Path, data: dict[tuple[str, float, str], np.ndarray]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), constrained_layout=True)
    for definition, linestyle in (("lag_average", "-"), ("native", "--")):
        for model in ("ADMC", "PBMC"):
            std = np.array(
                [[data[(model, lag_ps, definition)][:, axis].std(ddof=1)
                  for axis in range(3)] for lag_ps in LAGS_PS]
            ).mean(axis=1)
            axes[0].plot(LAGS_PS, std / 1.0e3, marker="o", linestyle=linestyle,
                         color=COLORS[model], label=f"{model}, {definition}")

    for model in ("ADMC", "PBMC"):
        average_speed = np.array(
            [np.linalg.norm(data[(model, lag_ps, "lag_average")], axis=1).mean()
             for lag_ps in LAGS_PS]
        )
        native_speed = np.array(
            [np.linalg.norm(data[(model, lag_ps, "native")], axis=1).mean()
             for lag_ps in LAGS_PS]
        )
        axes[1].plot(LAGS_PS, average_speed / 1.0e3, "o-", color=COLORS[model], label=model)
        axes[2].plot(LAGS_PS, native_speed / 1.0e3, "o-", color=COLORS[model], label=model)

    for ax in axes:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Lag $\\tau$ (ps)")
        ax.set_ylabel("Velocity scale (km/s)")
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8)
    axes[0].set_title("Component standard deviation")
    axes[1].set_title(r"Mean finite-lag speed $|\Delta r|/\tau$")
    axes[2].set_title("Mean native stored speed")
    fig.suptitle("Velocity scales versus observation lag")
    fig.savefig(output / "velocity_moments_vs_lag.png", dpi=180)
    fig.savefig(output / "velocity_moments_vs_lag.pdf")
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
    output = (args.output or repo / "python/MMMC/zero_field_velocities_300K").resolve()
    output.mkdir(parents=True, exist_ok=True)
    if not args.plot_only:
        run_benchmark(repo, output, args.particles, args.threads)
    data = load_all(output)
    write_statistics(output, data)
    plot_component_grid(
        output, data, "lag_average", "finite_lag_velocity_components",
        r"Finite-lag velocity distributions $\Delta r_i/\tau$ — common ADMC/PBMC definition",
    )
    plot_component_grid(
        output, data, "native", "native_velocity_components",
        "Native stored velocity distributions — different model meanings",
    )
    plot_speed_grid(
        output, data, "lag_average", "finite_lag_speed_distributions",
        r"Finite-lag speed distributions $|\Delta\mathbf{r}|/\tau$",
    )
    plot_speed_grid(
        output, data, "native", "native_speed_distributions",
        "Native stored speed distributions",
    )
    plot_widths(output, data)
    print(f"Results written to {output}")


if __name__ == "__main__":
    main()
