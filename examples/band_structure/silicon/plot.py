"""Plot the eight silicon bands written by run.sh."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def main():
    directory = Path(__file__).resolve().parents[3] / "build/examples/band_structure/silicon"
    source = directory / "EPM_Si_nb_bands_8_path_LGX_size_basis_137.txt"
    if not source.exists():
        raise SystemExit("Run examples/band_structure/silicon/run.sh first.")
    with source.open() as stream:
        for line in stream:
            if line.startswith("# Symmetry points:"):
                ticks = [int(value) for value in line.split(":")[1].split()]
            if line.startswith("band_"):
                break
        bands = np.loadtxt(stream, delimiter=",")
    x = np.arange(len(bands))
    vbm = bands[:, :4].max()
    cbm = bands[:, 4:].min()
    gap = cbm - vbm
    print(f"Sampled indirect gap: {gap:.4f} eV")

    fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
    ax.axvspan(ticks[0], ticks[-1], color="#f6f8fa")
    ax.axhspan(vbm, cbm, color="#e1efe6")
    ax.axvline(ticks[1], color="#a6b0bd", lw=1)
    valence = ax.plot(x, bands[:, :4], color="#224a87", lw=1.6)
    conduction = ax.plot(x, bands[:, 4:], color="#b74416", lw=1.6)
    ax.scatter([bands[:, 3].argmax(), bands[:, 4].argmin()], [vbm, cbm],
               c=["#224a87", "#b74416"], zorder=3)
    ax.text(3, (vbm + cbm) / 2, f"Gap  {gap:.3f} eV", va="center", color="#17482b")
    ax.set_xticks(ticks, ["L", "Γ", "X"], fontsize=12)
    ax.set(xlim=(ticks[0], ticks[-1]), ylabel="Energy relative to valence maximum (eV)")
    ax.set_title("Silicon  /  Electronic bands", loc="left", weight="bold", pad=14)
    ax.legend([valence[0], conduction[0]], ["Valence", "Conduction"],
              ncol=2, loc="lower center", frameon=False, bbox_to_anchor=(0.5, -0.17))
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(directory / "bands.png", dpi=160)


if __name__ == "__main__":
    main()
