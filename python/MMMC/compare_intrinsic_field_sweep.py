#!/usr/bin/env python3
"""Low-field ADMC/PBMC comparison for intrinsic Si electrons at 300 K."""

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
EV_J = Q_E
TEMPERATURE_K = 300.0
THERMAL_VOLTAGE_V = K_B * TEMPERATURE_K / Q_E
EQUILIBRIUM_ENERGY_EV = 1.5 * K_B * TEMPERATURE_K / EV_J
FIELDS_V_PER_CM = np.array([10.0, 30.0, 100.0, 300.0, 1000.0])
MOBILITY_FIT_MAX_FIELD_V_PER_CM = 300.0
ADMC_ZERO_FIELD_MOBILITY_M2_PER_V_S = 0.1340


def run_checked(command: list[str], log: Path) -> None:
    result = subprocess.run(command, text=True, capture_output=True, check=False)
    log.write_text(result.stdout + result.stderr)
    if result.returncode != 0:
        raise RuntimeError(f"Command failed ({result.returncode}); see {log}")


def read_row(path: Path) -> dict[str, str]:
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 1:
        raise RuntimeError(f"Expected one row in {path}, found {len(rows)}")
    return rows[0]


def field_tag(field: float) -> str:
    return f"{field:+g}Vcm".replace("+", "p").replace("-", "m")


def run_sweep(repo: Path, output: Path, particles: int, time_ps: float, threads: int) -> None:
    admc_exe = repo / "build/apps/bulk_admc.epm"
    pbmc_exe = repo / "build/apps/bulk_pbmc.epm"
    for executable in (admc_exe, pbmc_exe):
        if not executable.is_file():
            raise FileNotFoundError(f"Missing executable: {executable}")

    raw = output / "raw"
    if raw.exists():
        shutil.rmtree(raw)
    raw.mkdir(parents=True)
    time_s = time_ps * 1.0e-12

    records: list[dict[str, float | str | int]] = []
    for field in FIELDS_V_PER_CM:
        # ADMC state quantities are deterministic; two particles suffice to run
        # the CLI while mobility, drift, and Einstein D are read from the model.
        admc_dir = raw / f"admc_{field_tag(field)}"
        run_checked(
            [
                str(admc_exe), "-d", str(admc_dir), "-p", "electron", "-N", "2",
                "-t", "1e-15", "--dt", "1e-15", "-T", "300", "--doping", "0",
                "--Ex", f"{field:.17g}", "--seed", "5489",
            ],
            raw / f"admc_{field_tag(field)}.log",
        )
        row = read_row(admc_dir / "observables.csv")
        mobility = float(row["mobility_m2_per_V_s"])
        field_si = field * 100.0
        records.append(
            {
                "model": "ADMC", "field_V_per_cm": field, "particles": 2,
                "observation_time_ps": 0.001,
                "drift_speed_m_per_s": mobility * field_si,
                "mobility_m2_per_V_s": mobility,
                "mobility_cm2_per_V_s": mobility * 1.0e4,
                "D_parallel_m2_per_s": float(row["einstein_diffusion_m2_per_s"]),
                "D_transverse_m2_per_s": float(row["einstein_diffusion_m2_per_s"]),
                "mean_energy_eV": math.nan,
            }
        )

        signed_rows: dict[int, dict[str, str]] = {}
        for sign in (-1, 1):
            signed_field = sign * field
            pbmc_dir = raw / f"pbmc_{field_tag(signed_field)}"
            run_checked(
                [
                    str(pbmc_exe), "-d", str(pbmc_dir), "-m", "Si", "-p", "electron",
                    "--runner", "self-scattering", "-N", str(particles),
                    "-j", str(threads), "-t", f"{time_s:.17g}", "-T", "300",
                    "--Ex", f"{signed_field:.17g}", "--impurity-density", "0",
                    "--warmup", "0.2", "-e", "2", "--gamma-samples", "500",
                ],
                raw / f"pbmc_{field_tag(signed_field)}.log",
            )
            signed_rows[sign] = read_row(pbmc_dir / "observables.csv")

        minus, plus = signed_rows[-1], signed_rows[1]
        vx_minus = float(minus["mean_velocity_x_m_per_s"])
        vx_plus = float(plus["mean_velocity_x_m_per_s"])
        # Electron drift is opposite E. Pairing +/- E extracts the odd response
        # and cancels the common statistical velocity offset.
        drift_speed = -0.5 * (vx_plus - vx_minus)
        mobility = drift_speed / field_si
        d_parallel = 0.5 * (
            float(minus["diffusion_x_m2_per_s"]) + float(plus["diffusion_x_m2_per_s"])
        )
        d_transverse = 0.25 * sum(
            float(row[f"diffusion_{axis}_m2_per_s"])
            for row in (minus, plus)
            for axis in ("y", "z")
        )
        energy = 0.5 * (
            float(minus["mean_kinetic_energy_eV"]) + float(plus["mean_kinetic_energy_eV"])
        )
        records.append(
            {
                "model": "PBMC", "field_V_per_cm": field, "particles": particles,
                "observation_time_ps": time_ps,
                "drift_speed_m_per_s": drift_speed,
                "mobility_m2_per_V_s": mobility,
                "mobility_cm2_per_V_s": mobility * 1.0e4,
                "D_parallel_m2_per_s": d_parallel,
                "D_transverse_m2_per_s": d_transverse,
                "mean_energy_eV": energy,
            }
        )

    fields = list(records[0])
    with (output / "field_sweep.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)


def load_csv(path: Path) -> dict[str, dict[str, np.ndarray]]:
    groups: dict[str, list[dict[str, str]]] = {"ADMC": [], "PBMC": []}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            groups[row["model"]].append(row)
    result: dict[str, dict[str, np.ndarray]] = {}
    numeric = (
        "field_V_per_cm", "drift_speed_m_per_s", "mobility_m2_per_V_s",
        "mobility_cm2_per_V_s", "D_parallel_m2_per_s", "D_transverse_m2_per_s",
        "mean_energy_eV",
    )
    for model, rows in groups.items():
        rows.sort(key=lambda row: float(row["field_V_per_cm"]))
        result[model] = {key: np.array([float(row[key]) for row in rows]) for key in numeric}
    return result


def plot_results(output: Path) -> None:
    data = load_csv(output / "field_sweep.csv")
    admc, pbmc = data["ADMC"], data["PBMC"]
    field_si = pbmc["field_V_per_cm"] * 100.0
    fit_mask = pbmc["field_V_per_cm"] <= MOBILITY_FIT_MAX_FIELD_V_PER_CM
    pbmc_fit_mu = float(
        np.sum(field_si[fit_mask] * pbmc["drift_speed_m_per_s"][fit_mask])
        / np.sum(field_si[fit_mask] ** 2)
    )
    pbmc_fit_D = pbmc_fit_mu * THERMAL_VOLTAGE_V
    admc_mu0 = ADMC_ZERO_FIELD_MOBILITY_M2_PER_V_S
    admc_D0 = admc_mu0 * THERMAL_VOLTAGE_V

    with (output / "summary.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["quantity", "value", "unit"])
        writer.writerows(
            [
                ("temperature", TEMPERATURE_K, "K"),
                ("doping", 0.0, "cm^-3"),
                ("maximum_field", float(FIELDS_V_PER_CM.max()), "V/cm"),
                ("mobility_fit_maximum_field", MOBILITY_FIT_MAX_FIELD_V_PER_CM, "V/cm"),
                ("admc_low_field_mobility", admc_mu0 * 1.0e4, "cm^2/(V s)"),
                ("pbmc_zero_intercept_mobility_fit", pbmc_fit_mu * 1.0e4, "cm^2/(V s)"),
                ("admc_einstein_diffusion", admc_D0, "m^2/s"),
                ("pbmc_einstein_D_from_fitted_mobility", pbmc_fit_D, "m^2/s"),
                ("pbmc_mean_measured_D_parallel", float(pbmc["D_parallel_m2_per_s"].mean()), "m^2/s"),
                ("pbmc_mean_measured_D_transverse", float(pbmc["D_transverse_m2_per_s"].mean()), "m^2/s"),
            ]
        )

    colors = {"ADMC": "tab:blue", "PBMC": "tab:orange"}
    fig, axes = plt.subplots(2, 3, figsize=(16, 9.2), constrained_layout=True)

    for model, values in data.items():
        field = values["field_V_per_cm"]
        axes[0, 0].plot(field, values["drift_speed_m_per_s"], "o-", color=colors[model], label=model)
        if model == "ADMC":
            axes[0, 1].plot(field, values["mobility_cm2_per_V_s"], "o-", color=colors[model], label=model)
        else:
            reliable_point_mask = field >= 30.0
            axes[0, 1].plot(field[reliable_point_mask], values["mobility_cm2_per_V_s"][reliable_point_mask],
                            "o", color=colors[model], label="PBMC pointwise (noisy)")
    axes[0, 0].plot(pbmc["field_V_per_cm"], pbmc_fit_mu * field_si, "k:", label="PBMC linear fit")
    axes[0, 0].axvspan(FIELDS_V_PER_CM.min(), 30.0, color="0.5", alpha=0.10,
                       label="direct drift is noise-dominated")
    axes[0, 1].axhline(pbmc_fit_mu * 1.0e4, color="tab:orange", linestyle=":",
                       label=r"PBMC fit ($E\leq300$ V/cm)")
    axes[0, 1].axvspan(FIELDS_V_PER_CM.min(), 30.0, color="0.5", alpha=0.10)
    axes[0, 1].set_ylim(1150.0, 1580.0)

    axes[0, 2].plot(admc["field_V_per_cm"], admc["D_parallel_m2_per_s"], "o-",
                    color=colors["ADMC"], label="ADMC isotropic")
    axes[0, 2].plot(pbmc["field_V_per_cm"], pbmc["D_parallel_m2_per_s"], "o-",
                    color=colors["PBMC"], label=r"PBMC $D_\parallel$")
    axes[0, 2].plot(pbmc["field_V_per_cm"], pbmc["D_transverse_m2_per_s"], "s--",
                    color="tab:green", label=r"PBMC $D_\perp$")
    axes[0, 2].axhline(pbmc_fit_D, color="black", linestyle=":", label="Einstein from PBMC fit")

    admc_ratio = admc["D_parallel_m2_per_s"] / (admc["mobility_m2_per_V_s"] * THERMAL_VOLTAGE_V)
    pbmc_ratio_parallel = pbmc["D_parallel_m2_per_s"] / pbmc_fit_D
    pbmc_ratio_transverse = pbmc["D_transverse_m2_per_s"] / pbmc_fit_D
    axes[1, 0].plot(admc["field_V_per_cm"], admc_ratio, "o-", color=colors["ADMC"], label="ADMC")
    axes[1, 0].plot(pbmc["field_V_per_cm"], pbmc_ratio_parallel, "o-",
                    color=colors["PBMC"], label=r"PBMC $D_\parallel$")
    axes[1, 0].plot(pbmc["field_V_per_cm"], pbmc_ratio_transverse, "s--",
                    color="tab:green", label=r"PBMC $D_\perp$")
    axes[1, 0].axhline(1.0, color="black", linestyle=":")

    axes[1, 1].plot(pbmc["field_V_per_cm"], pbmc["mean_energy_eV"], "o-",
                    color=colors["PBMC"], label="PBMC")
    axes[1, 1].axhline(EQUILIBRIUM_ENERGY_EV, color="black", linestyle="--",
                       label=r"$3k_BT/2$")

    anisotropy = pbmc["D_parallel_m2_per_s"] / pbmc["D_transverse_m2_per_s"]
    axes[1, 2].plot(pbmc["field_V_per_cm"], anisotropy, "o-", color=colors["PBMC"], label="PBMC")
    axes[1, 2].axhline(1.0, color="black", linestyle=":")

    titles = (
        "Drift velocity", "Mobility", "Directional diffusion",
        "Einstein consistency", "Mean kinetic energy", "PBMC diffusion anisotropy",
    )
    ylabels = (
        "Drift speed (m/s)", r"Mobility (cm$^2$/(V s))", r"Diffusion (m$^2$/s)",
        r"$D/(\mu_\mathrm{fit} k_BT/q)$", "Mean energy (eV)", r"$D_\parallel/D_\perp$",
    )
    for ax, title, ylabel in zip(axes.flat, titles, ylabels):
        ax.set_xscale("log")
        ax.set_xlabel("Electric field magnitude (V/cm)")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8)

    fig.suptitle("Intrinsic Si electrons — low-field ADMC/PBMC comparison at 300 K")
    fig.savefig(output / "intrinsic_low_field_dashboard.png", dpi=180)
    fig.savefig(output / "intrinsic_low_field_dashboard.pdf")
    plt.close(fig)

    print(f"ADMC mobility = {admc_mu0 * 1e4:.3f} cm^2/(V s)")
    print(f"PBMC mobility = {pbmc_fit_mu * 1e4:.3f} cm^2/(V s)")
    print(f"Results written to {output}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--particles", type=int, default=10_000)
    parser.add_argument("--time-ps", type=float, default=20.0)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--plot-only", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    repo = Path(__file__).resolve().parents[2]
    output = (args.output or repo / "python/MMMC/intrinsic_low_field_300K").resolve()
    output.mkdir(parents=True, exist_ok=True)
    if not args.plot_only:
        run_sweep(repo, output, args.particles, args.time_ps, args.threads)
    plot_results(output)


if __name__ == "__main__":
    main()
