"""Show the signed velocities from the three bulk workflow checks."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt

directory = Path(__file__).resolve().parents[2] / "build/examples/bulk"
velocities = {}
for method in ("admc", "pbmc", "fbmc"):
    path = directory / method / "out/observables.csv"
    if not path.exists():
        raise SystemExit(f"Run examples/bulk/{method}/run.sh first.")
    with path.open() as stream:
        row, = csv.DictReader(stream)
    column = "measured_drift_x_m_per_s" if method == "admc" else "mean_velocity_x_m_per_s"
    velocities[method.upper()] = float(row[column]) / 1000

fig, ax = plt.subplots(figsize=(7, 3.5), layout="constrained")
bars = ax.barh(list(velocities), list(velocities.values()), color=["#224a87", "#168275", "#b74416"])
ax.bar_label(bars, fmt="%.2f", padding=4)
ax.axvline(0, color="black", linewidth=0.8)
ax.margins(x=0.18)
ax.set(title="Silicon electrons  /  2 ps workflow checks", xlabel="Reported x velocity (km/s)")
fig.savefig(directory / "velocity.png", dpi=160)
