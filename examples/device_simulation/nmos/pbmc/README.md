# Gate bias and terminal currents in a silicon nMOS device

The 2D PBMC solver updates the electric field self-consistently. The supplied `nmos.msh` defines source, drain, body and gate contacts. Run from this directory after building `device_pbmc.epm`.

## Start with a short check

```bash
./run.sh 0V
```

The default duration is 1 fs, usually a few seconds of wall time. Inspect `build/examples/device_simulation/nmos/pbmc/nMOS_Vg_0V_short/observables/history.csv` under the repository root. This verifies initialization. It ends before any scheduled voltage changes.

## Compare full traces

Each full 10 ps simulation can take around an hour, depending on hardware. Choose the cases you need.

| Command | Bias conditions |
|---|---|
| `./run.sh 0V --full` | Gate 0 V, drain 0.1 V |
| `./run.sh 1V --full` | Gate 1 V, drain 0.1 V |
| `./run.sh 1V_relaxed --full` | Same voltages with Poisson mixing |
| `./run.sh dynamic --full` | Gate steps to 1 V at 2 ps, then drain steps to 0.5 V at 5 ps |

Open [plot_currents.ipynb](plot_currents.ipynb) with Jupyter, NumPy, pandas and Matplotlib. The notebook reads the full run directories under `build/examples/device_simulation/nmos/pbmc/`. It can display live traces during simulation. Inspect the raw signal alongside the smoothed trace and choose an averaging window after the transient.
