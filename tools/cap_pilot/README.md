# Reuptake-cap pilot

Set up 31 Dec 2026. Question: does the damped reuptake supply cap (commit `72d8236`,
`REUP_DAMP`, default 0.2) close the conjugate ledger **without moving the biology**?

The cap has never been run in CompuCell3D. Its single-cell reproduction closed the
ledger, but a related fix tested on design point 21 (`fa2b066`) closed the ledger and broke
bile BMG (42.35% to 20.50%) and systemic conjugate (1.27 to 5.23 uM). This pilot is the
cheap test before anyone decides to re-run the sweep.

## What it runs

Three design points, each as a **pair** (cap OFF, then cap ON), 3,000 MCS, CPM seed 12345
(from the design file), 6 runs in total:

| Design point | Arm | Why |
|---|---|---|
| 21 | healthy | Worst ledger error in batch 1 (7.21%). Known baseline from `fa2b066`. |
| 10 | healthy | Already passing (ledger 0.062%, `rec_closure` 0.985). Physics must not move. |
| 41 | gilbert | Passes the 5% gate (3.32%) but `rec_closure` 0.707: net budget 29% off. |

Both runs of a pair use the **same current steppables** (hash `3288c3dadb2a`). They differ
only in `ReupSupplyDamp`: 0.2 (ON) or 0 (OFF). With 0 the per-cell fraction stays 1.0 and
the added lines are inert, so the OFF run is a same-code, same-seed, same-length control.
Do not compare against the old 15,000 MCS batch 1 numbers.

Nothing pre-registered is touched. The wrapper copies the steppables and sets the damping
inside each per-run work copy only. The master Simulation folder, the sweep hash
(`e699cee1168d`) and all batch 1 results are unchanged.

## Before you start

1. Check Studio (`GET /api/plan`) that **no sweep is running**. Do not edit anything in the
   master Simulation folder while one is.
2. Copy the contents of this folder into the folder that holds `lhs_cc3d_run.py` and
   `lhs_config.py` (same convention as `tools/convergence/`). Also copy the repo's current
   `model/BilirubinLobuleSteppables.py` somewhere the wrapper can reach, or pass
   `--steppables PATH`. By default it looks at `..\..\model\` relative to the wrapper,
   which only works from inside a repo checkout.
3. The wrapper prints a warning if the steppables hash is not `3288c3dadb2a`.
4. Output goes to `E:\CC3D_cap_pilot` (`C:` had under 1% free on 14 Dec).

## Run it

Double-click `Run cap pilot.bat`. It starts three streams; each stream runs its OFF run then
its ON run. Expect roughly 1.5 to 2 hours per run at about 2 s/MCS (the figure in
`lhs_config.py` for several concurrent runs), so about 3 to 4 hours in total. This is an
estimate, not a measurement. Logs: `E:\CC3D_cap_pilot\_cap_*.log`, each ending in `DONE`.

Then:

```
python compare_cap_pilot.py
```

## Criteria (written before any run; edit them before the runs, not after)

Values are the mean of the last 5 diagnostic rows (last 1,000 MCS), ON versus OFF.

| # | Criterion | PASS | REVIEW | FAIL |
|---|---|---|---|---|
| 1 | `hep_cb_balance_pct`, abs, cap ON | < 0.1% | 0.1 to 1% | > 1% |
| 2 | `rec_closure`, cap ON | >= 0.80 and not worse than OFF | | otherwise |
| 3 | `serum_ucb_mean`, `bmg_frac_inst_pct`, `systemic_CB_uM`, `cell_bmg_pct`, `v_BMG_reuptake_realized`: change ON vs OFF | <= 0.6% | 0.6 to 5% | > 5% |

The 0.6% bar is the seed-noise figure from batch 1 (stated for the sweep's 15,000 MCS
scoring, so it is optimistic at 3,000 MCS). The 5% bar is deliberately far below the 50 to
300% that the reverted variant caused. Both are my proposals. Tell me before the runs if you
want different bars.

Also read, but not scored: `reup_realized_frac` should rise toward 1 and
`cb_return_failed_pct` should fall toward 0 with the cap ON.

## Sanity check on the control

If the added code really is inert, the **design point 21 cap-OFF run should match the
Dec 8 baseline** in `fa2b066` (same 3,000 MCS): ledger about 7.03%, `bmg_frac_inst_pct`
about 42.35, `systemic_CB_uM` about 1.27, `v_BMG_reuptake_realized` about 1.03. If it does
not, the code difference is not inert, or the master files have changed. Stop and find out
before reading the ON results.

## How to read the result

- **All PASS:** the cap is a candidate. Next step is to re-run the 8 discarded batch 1 runs
  (design points 3, 21, 54, 55, 59) and the fast-MRP3 quintile with it, reported as a
  sensitivity analysis beside the unchanged batch 1 results.
- **Any FAIL, or REVIEW on bile BMG or systemic conjugate:** do not adopt the cap. Report
  the defect with the batch 1 numbers and move the cap to future work.
- **Not a verdict on the paper's model version** by itself. It tests whether the cap
  distorts or fixes the model over 3,000 MCS, not whether the steady state at 15,000 MCS
  holds.

## Not tested here

Healthy-arm steady state at 15,000 MCS, the whole design space, the haemolysis and
Crigler-Najjar arms, and the shared-serum-neighbour behaviour across all 3,158 cells beyond
what these three points show.

## Files

| File | Role |
|---|---|
| `lhs_cap_pilot.py` | Wrapper around `lhs_cc3d_run.py`; `--cap on|off` |
| `compare_cap_pilot.py` | Reads the pairs and prints PASS/REVIEW/FAIL |
| `Run cap pilot.bat`, `cap_*.bat` | Launchers (3 streams, OFF then ON) |
