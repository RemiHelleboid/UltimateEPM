# Silicon band structure

Find the valence maximum and conduction minimum along L → Γ → X. The extrema occur at different wave vectors, illustrating silicon’s indirect gap.

```bash
./run.sh
python3 plot.py
```

![Eight silicon bands with the sampled indirect gap highlighted](preview.png)

The [launcher](run.sh) runs `epm_bands.epm` with the default [silicon EPM parameters](../../../data/materials/Si/epm/), ten reciprocal shells, eight bands and 100 path samples. It uses the local model without spin–orbit coupling. Expect roughly a second for the calculation on a recent laptop.

Look in `build/examples/band_structure/silicon/` for the text file and `bands.png`. The header gives the symmetry-point indices. Each row contains four valence and four conduction energies in eV. The plot marks the highest valence energy at Γ and the lowest sampled conduction energy between Γ and X.

The default calculation gives about **1.059 eV**. This is a sampled model result. To check path resolution, increase `-N` in the launcher and rerun both commands. Sampling a path alone cannot establish the global extrema throughout the Brillouin zone.

Next, [sample a three-dimensional mesh](../../density_of_states/) to compute the density of states.
