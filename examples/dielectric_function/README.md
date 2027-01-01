# Optical response of silicon

```bash
./run.sh
python3 plot.py
```

The launcher uses [the silicon input](si.epsilon.yaml) and selects optical mode, so no external q-point list is needed. It overrides the integration grid to 4 × 4 × 4 and the energy step to 0.1 eV for a quick demonstration, typically a few seconds.

Inspect the real and imaginary parts in `build/examples/dielectric_function/epsilon.png` and `Si_00000_0_0_0.csv`. Check convergence in k-point sampling, band count and smearing before comparing peaks with [reference data](../references/references.md).
