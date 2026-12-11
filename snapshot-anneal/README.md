# snapshot-anneal

Configurations of the dimer model at a few (T, βμ) points: "VBS / zigzag pattern
plus thermal noise", annealed from a higher T without crossing the phase
boundaries visible in Patrick's `dimer-jobs/vbs.results.json` and
`afm-fe-zigzag.results.json`. New files only; nothing existing is modified.

- `anneal.jl`: one run (ordered start -> cool -> βμ ramp -> hold, saving snapshots)
- `run_all.sh`: batch 1 = (-15, 10 K) for vbs + zigzag in parallel; then batch 2 =
  the other four in parallel; then plots
- `plot_snapshots.jl`: dimer + η picture for every snapshot, plus time series

## Path

| | couplings (ε_r, a_M) | H₀ (meV) | start (T0, βμ0) | 10 K | 2.5 K |
|---|---|---|---|---|---|
| vbs | (10, 7) | 41.216 | (0.040 = 19.1 K, −5) | T = 0.02091 | T = 0.00523 |
| zigzag | (11, 10) | 32.985 | (0.045 = 17.2 K, 0) | T = 0.02613 | T = 0.00653 |

Leg 1: cool T0 → T at fixed βμ0 (20k sweeps). Leg 2: ramp βμ0 → βμ at the target
T (10k sweeps; skipped if βμ = βμ0). Leg 3: hold 20k sweeps, snapshot every 2k.
Cooling first is required: at T0 the target βμ = −15 or −20 is on the monomer side
(the dimer/monomer boundary moves to more negative βμ as T drops). L = 72.

## Reference values (Patrick's averages, nearest grid points)

Compare with `E_per_site`, `n_monomer`, `vbs_dimer`, `eta_*` in `out/<label>.log.csv`.

| target | grid point | E/site | n_mono | VBS dimer | η stripe | η AFM-FE | η AFM-AFE |
|---|---|---|---|---|---|---|---|
| vbs (−15, 10 K) | T=0.0206, βμ=−14.5 / −16.1 | −0.5248 / −0.5228 | 5e-4 / 3e-3 | 0.49 / 0.45 | 0 | 0.056 | 0.27 |
| vbs (0, 10 K) | T=0.0206, βμ=−5 (grid ends at −5) | −0.5206 | 6e-3 | 0.43 | 0 | 0.056 | 0.26 |
| vbs (−20, 2.5 K) | T=0.0075, βμ=−19.2 / −20.8 | −0.5385 | 0 | 0.500 | 0 | 0.059 | 0.285 |
| zigzag (−15, 10 K) | T=0.02–0.03, βμ=−12.6 | −0.744 to −0.734 | 0 | 0 | 0.21 | 0.15 | 0 |
| | T=0.02–0.03, βμ=−16.6 | −0.730 to −0.722 | 2–3e-3 | 0.01 | 0.006 | 0.01–0.09 | 0.005 |
| zigzag (0, 10 K) | T=0.02–0.03, βμ=−0.8 | −0.744 to −0.734 | 0 | 0 | 0.21 | 0.15 | 0 |
| zigzag (−20, 2.5 K) | T=0.01, βμ=−20.5 / −16.6 | −0.7417 / −0.7400 | 4e-3 / 3e-3 | 0.01 | 0.006 / 0.015 | 0.009 / 0.13 | 0.004 / 0.013 |

The two zigzag points at βμ = −15 and −20 sit where the zigzag (stripe + AFM-FE
η) order disappears in Patrick's data (between βμ = −12.6 and −16.6 at every
T ≤ 0.05), so the βμ ramp cannot avoid that line. Whatever you see there is the
zigzag pattern responding to it.
The vbs (−15, 10 K) target sits on the T = 0.0206 row, where Patrick's C_V spikes.

## Run

    ./run_all.sh smoke      # ~1–3 min, L = 12, checks the pipeline end to end
    ./run_all.sh            # full runs; outputs in out/, plots in out/plots/

Progress: `tail -f out/*.stdout`. Each line shows s/sweep and an ETA.
