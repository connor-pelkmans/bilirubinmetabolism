# Sensitivity sweep

Pre-registered Latin-hypercube sweep over the uncertain kinetic and zonation inputs of the
lobule model. Everything the plan fixes — targets, validity rules, scoring window, the FDR
and dummy-threshold procedure, and the stop rule — lives in `lhs_config.py`.

## Files

| File | Role |
|---|---|
| `lhs_config.py` | The pre-registered plan: arms, batch sizes, targets, validity, stop rule |
| `lhs_priors.py` | Prior distribution for each swept parameter, including the no-effect dummy |
| `lhs_sampling.py` | Latin-hypercube sampling and the transform to parameter space |
| `lhs_cc3d_design.py` | Builds the design matrix → `lhs_design.csv`, `lhs_design_info.json` |
| `lhs_cc3d_run.py` | Runs one design point for one arm in CompuCell3D |
| `lhs_warmstart.py` | Conjugate warm start, so runs reach steady state within the budget |
| `lhs_cc3d_analyze.py` | PRCC, FDR, bootstrap intervals, target scoring, stop-rule check |
| `lhs_screen.py`, `monodi_screen.py`, `collate_sweep.py` | Earlier screening and collation utilities |
| `lhs.bat` | Convenience entry point for a full batch |

## Design in brief

120 parameter sets in two batches of 60. Each set is run as a healthy lobule and as a
Gilbert's lobule (UGT1A1 at 30%), 15,000 MCS each. Outputs are scored as the mean of the
last ten 2,000-MCS windows; bile composition uses the instantaneous columns, since the
cumulative ones carry the start-up transient and depend on run length.

A run is discarded, rather than counted as a parameter failure, if any mass ledger misses
by more than 5%.

A parameter is called influential only when it is significant after Benjamini–Hochberg
correction (q < 0.05) **and** its |PRCC| exceeds the 95th percentile of the bootstrap |PRCC|
of `Dummy_NoEffect`, a parameter wired into nothing. That dummy is the control: if it ever
comes out influential, the method is raising false alarms.

The sweep stops early only if classification stability reaches 0.90 and 95% confidence
interval half-widths fall to 0.15 or less wherever |PRCC| ≥ 0.3. It is capped at two
batches either way.

## Running it

```
python lhs_cc3d_design.py          # build the design matrix
python lhs_cc3d_run.py --only N --arms healthy   # one design point, one arm
python lhs_cc3d_analyze.py         # score, rank and check the stop rule
```

Runs are independent, so several can run at once. `../tools/cpu_pinner.py` gives each
concurrent run its own block of physical cores and raises it to Windows High priority,
which keeps them from fighting over the same cores.
