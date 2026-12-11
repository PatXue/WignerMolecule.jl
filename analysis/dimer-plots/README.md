# dimer-plots

Figures and intermediate results for the semiclassical dimer model. Every script refuses to overwrite its outputs, so each version has its own folder.

## Current figures

| figure | folder | script | rebuild (from `analysis/`) |
|---|---|---|---|
| FM point, βμ–T and μ–T | `fm_v7b/` (`fm_phase_diagram_v7`, `fm_phase_diagram_mu_v4`) | `plot_fm_phase_diagrams_v7.py` | `python3 plot_fm_phase_diagrams_v7.py dimer-plots/fm_mu/fm_phase_points.npy bmpt-data,../dimer-melt/from_damini/out_bmpt48_low OUTDIR` |
| VBS / AFM-AFE point, βμ–T and μ–T | `vbs_pd3/` (`vbs_phase_diagram_v2`, `vbs_phase_diagram_mu_v2`) | `plot_vbs_phase_diagrams_v2.py` | `python3 plot_vbs_phase_diagrams_v2.py OUTDIR` |
| stripe point (tentative) | `stripe_pd3/` | `plot_stripe_phase_diagram.py` | `python3 plot_stripe_phase_diagram.py dimer-plots/stripe_pd2/stripe_phase_map.npy dimer-plots/stripe_pd2/stripe_phase_points.npy OUTDIR` |
| all four points, cartoon | `phase_cartoons_all4_v3.*` | `phase_cartoons_all4_v3.py` | see the script's docstring |

The rebuilds were checked on 2026-12-11: all four outputs are pixel-identical to the files here. They need `scipy` installed.

## Inputs kept here

- `fm_mu/fm_phase_points.npy`, `fm_mu/fm_phase_map.npy` (from `point_phase_diagram.py fm … XMAX=400 NX=1681`)
- `stripe_pd2/stripe_phase_{map,points}.npy`
- `ti_fm_results.npy`, `ti_free_energy_fm.txt` (`ti_free_energy.py`)
- `ti_report.txt` (`run_all_ti.py`: TI coexistence lines for all four anneals)

## Diagnostics

- `bmpt48/`, `bmpt24_48/`, `bmpt_low/`: FM βμ parallel-tempering scans near the end point (`analyze_bmpt.py`)
- `vbs_melt_partial/`: VBS heating/cooling sweep, 37 of 54 shards (`analyze_vbs_melt.py`). It was replaced by `dimer-melt/vbs_ti.jl`.
- `fm_thermo_sweeps.*`, `ti_overview.*`, `ti_contours_fm_v2.*`
- `phase_diagram_{fm,stripe,vbs,afm_fe}.pdf`, `fm_phases.pdf`: Patrick-style βμ–T heat maps of the raw anneal data

## `_superseded/`

Earlier drafts, kept for reference: FM v1–v7, z and 1/z axes, VBS v1, stripe v1, cartoon v1–v2.
