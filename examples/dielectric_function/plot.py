"""Plot the real and imaginary parts of the optical response."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

directory = Path(__file__).resolve().parents[2] / "build/examples/dielectric_function"
energy, real, imag = np.loadtxt(directory / "Si_00000_0_0_0.csv", delimiter=",", skiprows=1).T
fig, ax = plt.subplots(figsize=(8, 4), layout="constrained")
ax.plot(energy, real, label="Real")
ax.plot(energy, imag, label="Imaginary")
ax.set(title="Silicon  /  Optical response", xlabel="Energy (eV)", ylabel="Dielectric function")
ax.legend(frameon=False)
fig.savefig(directory / "epsilon.png", dpi=160)
