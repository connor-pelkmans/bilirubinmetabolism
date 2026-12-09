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
| D — cap reuptake before the step, undamped | 0.23 % | 1.39 % |
| **D — cap reuptake before the step, damped** | **−0.02 %** | **0.20–0.27 %** |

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
_rf = min(1.0, max(0.0, getattr(self, '_reup_realized_frac', 1.0)))
m['Vmax_Reuptake_BMG'] = _VMAX_REUP_BMG0 * _rf
m['Vmax_Reuptake_BDG'] = _VMAX_REUP_BDG0 * _rf
```

and record the realised fraction once per coupling step, where
`_reup_applied` and `_reup_unmet` are already accumulated (line ~4258):

```python
_dem = _reup_applied + _reup_unmet
_rf_new = (_reup_applied / _dem) if _dem > 0.0 else 1.0
_rf_old = getattr(self, '_reup_realized_frac', 1.0)
self._reup_realized_frac = _rf_old + REUP_DAMP * (_rf_new - _rf_old)   # REUP_DAMP = 0.2
```

**The damping is not optional.** Without it the loop is a lagged negative feedback
with unit gain and it oscillates: capping Vmax cuts demand, which sends the realised
fraction to 1, which restores Vmax, which sends it back to 0. In the reproduction the
realised fraction flipped between 0.000 and 1.000 on every single step, a period-2
limit cycle, and the worst-case ledger error stayed at 1.39 %. Any damping factor
between 0.05 and 0.5 removes the oscillation completely; 0.2 settles quickly and
leaves a worst case of 0.25 %.

The claw-back block at 4261-4291 then becomes dead code and should be removed,
along with `_cum_cb_return_failed`. Keep `_cum_cb_reup_unmet` as a diagnostic: it
should fall to ~0 once the cap is applied up front.

This is a one-step-lagged cap, so it is not exact. A residual of roughly 0.2 %
remains in the reproduction even when damped, from the lag itself and from ordinary
time discretisation. That is about 60× better than the 15 % the current code reaches
in the fast-MRP3 corner, and comfortably inside the 5 % validity rule, but it is not
zero — do not describe it as exact.

## Why damping, and not a multiplicative update

A multiplicative update (`rf <- rf * measured`) looks attractive on paper: it lands
directly on `supply/D`, the scaling that makes demand equal supply, in one step and
with no tuning constant. It also leaves far less unmet demand (5% against 64%).

It is nonetheless the worse choice, because unmet demand is not an error. The cell
genuinely wants more conjugate than the blood beside it holds; a faithful reference
shows the same shortfall.

Tested against that reference -- serum as a finite pool that depletes *within* the
coupling step, so uptake self-limits as substrate runs out, as in a real sinusoid:

| Rule | reuptake flux vs reference | hepatocyte pool vs reference |
|---|---|---|
| `rf <- rf + 0.2*(measured - rf)` | 0.00 % | **+/-2.4 %** |
| `rf <- rf * measured` | 0.00 % | +/-4.5 % |

Both move the same total mass, since serum supply is the binding constraint either
way. They differ in the cell's internal trajectory. In reality uptake is fast while
serum conjugate is high and slows as the blood is drawn down; damping keeps Vmax high
and lets the supply cap do the limiting, which reproduces that profile. The
multiplicative rule throttles Vmax uniformly across the step, so uptake is too slow
early and the trajectory is wrong even though the total is right.

`biology.py` and `update_rule.py` run this comparison.

### Sub-stepping is not worth pursuing

The obvious alternative is to sub-step the coupling interval with a depletable serum
pool rather than pre-scaling Vmax. Measured against a converged reference, it loses
on both axes:

| Variant | pool error (median / max) | relative cost |
|---|---|---|
| **damped cap** | **-0.35 % / 0.39 %** | **1.0x** |
| 1 sub-step | +99 % | 0.9x |
| 2 sub-steps | +48 % | 4.4x |
| 3 sub-steps | +31 % | 5.7x |
| 5 sub-steps | +18 % | 8.2x |
| 10 sub-steps | +7.5 % | 14.4x |

Convergence is roughly 1/n, so ten sub-steps is still 7.5 % off at fourteen times the
cost. The damped cap is twenty times more accurate and the cheapest option tested.

Caveat: this sub-stepping is a crude explicit depletion scheme, which is why it is
first-order. A properly implicit scheme would converge faster. It would have to beat
0.4 % at under 1x cost to displace the damped cap.

This also corrects the 2.4 % residual quoted earlier for the damped cap, which was
measured against a 25-sub-step reference that was itself several percent from
convergence. Against a better-converged reference the figure is 0.4 %.

`nsub.py` runs this comparison.

## What has NOT been verified

Be clear about the limits of the evidence above:

- **The reproduction is not the model.** It matches the real behaviour on sign,
  scaling (ρ = +0.98 against +0.84/+0.89), magnitude and roughly the failure rate,
  which is strong circumstantial evidence that this is the same mechanism. It is not
  proof. The leak in CompuCell3D has not been observed directly.
- **The patch has never been executed.** `_reup_realized_frac`, `_VMAX_REUP_BMG0` and
  `REUP_DAMP` do not exist yet; the insertion points were inferred by reading the file.
- **The reproduction is one hepatocyte.** The lobule has 3,158, each with its own
  serum neighbours and its own realised fraction. Per-cell damping may behave
  differently from the single-cell case, particularly where cells share a serum cell.
- **Serum supply was a fixed cap.** In the lobule it varies with flow and with what
  neighbouring hepatocytes have already taken.
- **The claim that the fix does not change the physics is untested.** Step 2 of the
  verification below is what would establish it.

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
