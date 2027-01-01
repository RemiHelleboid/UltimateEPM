# Electron transport in bulk silicon

From this directory, run the three models at 300 K with 5,000 electrons, a field of 1,000 V/cm along +x and a duration of 2 ps. Expect seconds per run after compilation, with extra preparation time for FBMC.

```bash
./admc/run.sh
./pbmc/run.sh
./fbmc/run.sh
python3 plot.py
```

Open `build/examples/bulk/velocity.png` under the repository root. Each method writes `out/observables.csv` in its own output directory.

| Model | Input and output |
|---|---|
| [ADMC](admc/run.sh) | Uses a mobility model with doping of 10¹⁶ cm⁻³. Compare measured diffusion with the Einstein prediction. |
| [PBMC](pbmc/run.sh) | Uses parabolic valleys and self-scattering. Inspect mean kinetic energy and velocity. |
| [FBMC](fbmc/run.sh) | Builds a full-zone mesh and electron–phonon rate table before tracking particles. Keep the k-star map with the mesh. |

**Interpret the sign carefully.** Electrons normally drift opposite the applied field. In the short example, FBMC produced a positive mean x velocity even after mesh refinement. The cause is unresolved. The plot preserves the reported signs.

These examples exercise different models with different scattering assumptions, doping and averaging windows. Before using them for mobility comparisons, reconcile those settings, check field and velocity conventions, and test convergence with duration, mesh density and independent samples.

For a separate parameter-fitting workflow, see [the rate fitting script](fbmc/rates_fit_workflow.sh) and [the scattering guide](../../doc/elph_fbmc_runtime.md).
