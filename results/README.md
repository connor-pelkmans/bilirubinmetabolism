# Results

## `batch1/` — sensitivity sweep, batch 1

Output of `sweep/lhs_cc3d_analyze.py` on 15 Nov 2026, covering the first 60 parameter sets
run as both healthy and Gilbert's. Batch 2 was still running when this was committed, so
these are interim: the reportable numbers come from the combined 120-set analysis.

| File | What it holds |
|---|---|
| `analysis_log.txt` | Full human-readable analysis: run quality, target table, PRCC rankings, zonation, stop rule |
| `cc3d_lhs_plan.json` | The pre-registered plan, its amendments, and the stop-rule evaluation |
| `cc3d_lhs_results.csv` | One row per design point: all swept inputs and every scored output, per arm |
| `cc3d_lhs_prcc.csv` | PRCC per output × parameter, with q-values and bootstrap intervals |
| `cc3d_lhs_priors.csv` | The prior distribution, width and realised sampling range of each input |
| `cc3d_lhs_interactions.csv` | Post-hoc interaction screen (exploratory, not pre-registered) |
| `cc3d_lhs_summary.json` | Machine-readable headline counts |
| `cc3d_lhs_pilot.csv` | Pilot runs used to choose the scoring window |
| `cc3d_lhs_replicates.csv` | Seed replicates used to size simulation noise |
| `lhs_plan_state.json` | Batch progress and stop-rule state |
| `sweep_manifest.csv`, `monodi_screen.csv` | Earlier screening work that preceded the sweep |

Reading `cc3d_lhs_results.csv`: valid runs have `<arm>_status == 'ok'`; scored values are the
columns ending in `__last`; `hit_all` marks the sets that pass all six validation targets.

One cosmetic defect: the analysis log labels the target table "projected steady state",
but the values shown are the last-window scores used everywhere else, as pre-registered.

## `runs/` — matched validation runs, September 2026

Diagnostics from single full-lobule runs of each arm. Healthy, Gilbert's and Crigler-Najjar
type II differ only in UGT1A1 activity (100%, 30%, 5%); nothing else is refitted. Eight of
nine clinical targets fall inside range across these runs.

Each folder holds `bilirubin_diag.csv` (time series of plasma, hepatocyte and serum pools),
`lobule_radial_diag.csv` (zonal profiles) and `sin_cell_diag.csv` (per-sinusoid-cell state).
The `hemolysis/` folder additionally carries the geometry and flow diagnostics
(`DIAG_*`, `flow_diag.csv`) written during the same session.
