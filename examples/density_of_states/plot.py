"""Each band in the DOS file has its own energy grid."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

directory = Path(__file__).resolve().parents[2] / "build/examples/density_of_states"
data = np.genfromtxt(directory / "DOS_bz_bands.csv", delimiter=",", names=True)
fig, ax = plt.subplots(figsize=(8, 4), layout="constrained")
for i in range(6):
    ax.plot(data[f"energy_band_{i}"], data[f"dos_band_{i}"], label=f"Band {i}")
ax.set(title="Silicon  /  Density of states", xlabel="Energy (eV)", ylabel="DOS (arb. units)")
ax.legend(ncol=3, frameon=False)
fig.savefig(directory / "dos.png", dpi=160)
