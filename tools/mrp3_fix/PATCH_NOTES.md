# MRP3 conjugate-ledger leak — diagnosis and fix

## What the sweep showed

`hep_cb_balance_pct` is not a pass/fail property of individual runs. It is a
smooth, strictly one-sided bias that scales with MRP3 turnover:

| `Vmax_MRP3/Km_MRP3` quintile | median error | max |
|---|---|---|
| lowest  | 0.06 % | 0.30 % |
| 2nd     | 0.11 % | 0.66 % |
| 3rd     | 0.20 % | 0.48 % |
| 4th     | 0.52 % | 1.11 % |
| highest | 2.21 % | 7.21 % |

ρ(error, turnover) = +0.84 healthy, +0.89 Gilbert's. Every error is positive.
The 8 discarded runs are simply the ones whose tail crossed 5 %; every run in the
top quintile carries the same bias.

## Where it comes from

Reproduced outside CC3D with libRoadRunner on `Bilirubin_Metabolism_V2.xml`,
stepping at `FreqSBML = 5 MCS` and booking fluxes exactly as the steppable does
(`repro.py`, `repro3.py`, `fixes.py`, `prefix.py`).

1. **The SBML coupling is not the cause.** With serum conjugate absent the ledger
   closes to ~1e-9 %, and the residual *decreases* with turnover. The trapezoidal
   `0.5*(pre+post)*dt` estimate is not the problem.
2. **The cause is the unmet-reuptake claw-back.** With serum conjugate present the
   reuptake reactions carry flux, serum can only supply part of the demand
   (`reup_realized_frac` = 0.555 in the matched run), and the steppable removes the
   shortfall from the hepatocyte *after* the SBML has already credited it.
   That reproduces the real behaviour: all errors positive, ρ = +0.98 against
   turnover, median 1.1 %, max 15 %, 22/144 over the 5 % limit.

The leak is at `BilirubinLobuleSteppables.py:4276-4284`, in the loop that returns
unmet reuptake. `_cum_cb_return_failed` is computed there but never enters
`_hep_in` or `_hep_out` (lines 4958-4963), so the shortfall is measured and then
dropped.

## Why the obvious fixes do not work

| Variant | mean abs error | worst |
|---|---|---|
| as shipped | 2.45 % | +15.3 % |
| A — book `_cum_cb_return_failed` in `_hep_out` | 2.22 % | **−8.9 %** |
| B — claw back from the ligandin-bound pools too | 2.43 % | +15.2 % |
| C — B plus carry the remainder forward | 2.17 % | **−8.8 %** |
| **D — cap reuptake before the SBML step** | **0.0000 %** | **0.0000 %** |

A and C shrink the positive tail but overshoot into a negative one: booking the
shortfall as removed asserts a removal that never happened. B barely helps,
because the unbound pools are usually large enough — the clamp is not the issue.
No post-hoc correction can conserve mass, because by the time it runs the SBML
has already created it.

## The fix

Apply the serum limit *before* the step, so the mass is never created. Scale the
reuptake Vmax by the fraction serum could actually supply on the previous step:

```python
# in the per-cell loop, before timestep_sbml()
_rf = getattr(self, '_reup_realized_frac', 1.0)       # from the previous step
_rf = min(1.0, max(0.0, _rf))
m['Vmax_Reuptake_BMG'] = _VMAX_REUP_BMG0 * _rf
m['Vmax_Reuptake_BDG'] = _VMAX_REUP_BDG0 * _rf
```

and record the realised fraction once per coupling step, where
`_reup_applied` and `_reup_unmet` are already accumulated (line ~4258):

```python
_dem = _reup_applied + _reup_unmet
self._reup_realized_frac = (_reup_applied / _dem) if _dem > 0.0 else 1.0
```

The claw-back block at 4261-4291 then becomes dead code and should be removed,
along with `_cum_cb_return_failed`. Keep `_cum_cb_reup_unmet` as a diagnostic: it
should fall to ~0 once the cap is applied up front.

This is a one-step-lagged cap, so it is not exact on the step where serum
availability changes abruptly. If `cb_return_failed_pct` does not fall below
0.01 % in a fast-MRP3 test run, iterate the cap twice per coupling step.

## How to verify

1. Re-run design points 4, 22, 55, 56 and 60 (the ones that failed) with the fix.
   `hep_cb_balance_pct` should drop below 0.1 % and lose its correlation with
   `Vmax_MRP3/Km_MRP3`.
2. Confirm `serum_ucb_mean` and `bmg_frac_inst_pct` move by less than the seed
   noise (0.6 %) on a passing run — the fix must not change the physics anywhere
   the ledger was already closing.
3. Re-run the full batch and check that the discard count falls to zero. The
   fast-MRP3 corner of the prior is currently under-sampled because of this.

## Why it matters for the paper

MRP3 is the dominant driver of systemic conjugated bilirubin (PRCC +0.89), which
is the readout closest to drug-induced hyperbilirubinemia. The bias was largest
in exactly the parameter region that matters most for the atazanavir case, and
the validity rule was removing those runs rather than fixing them.
