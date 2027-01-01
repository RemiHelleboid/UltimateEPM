# Silicon density of states

Run from this directory after [building](../../doc/installation.md) the applications.

```bash
./run.sh
python3 plot.py
```

The [mesh preparation script](../mesh.sh) generates a full Brillouin zone and evaluates four valence and two conduction bands. The launcher integrates each band on its own 200-point energy grid. This takes a few seconds on a recent laptop.

Open `build/examples/density_of_states/dos.png` and `DOS_bz_bands.csv`. The region between valence and conduction states should be empty. Use each band’s own energy column when plotting. Refine the coarse mesh before drawing quantitative conclusions.
