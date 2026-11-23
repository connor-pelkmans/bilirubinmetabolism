# HANDOFF — Virtual Bilirubin Clearance Model, end of Session 4

Files that matter, all in the simulation directory:
`BilirubinLobuleSteppables.py`, `Bilirubin_Metabolism_V2.xml` (contents are V4 —
filename deliberately kept as V2), `pDictBilirubin.csv`, `bilirubin_diag.csv`
(171 columns), `sin_cell_diag.csv` (38 columns).

---

## 1. THE ONE OPEN DEFECT — start here

**`rec_closure = 1.8238`. Conjugate is eliminated at 1.82× production.**

This is real physics in the model, not a reporting artifact. That was
established, not assumed: the reconciliation columns added at the end of the
session recompute every conjugate rate from its own cumulative µmol counter
through one scaling chain, and **every reporter agrees** —

| check | value | meaning |
|---|---|---|
| `chk_bile_ratio` | 0.9987 | reported bile rate is correctly based |
| `chk_mrp3_ratio` | 0.9984 | reported MRP3 rate is correctly based |
| `rec_net_serum_pct` vs `net_serum_cb_pct` | 85.37 vs 85.37 | identical |
| `rec_reflux_pct` vs `reflux_frac_pct` | 51.35 vs 51.353 | identical |

So the earlier suspicion of a scaling mismatch was **wrong and is withdrawn**.

### The arithmetic

```
bile     259.0 mg/day
outlet   213.1
washout    7.5
       = 479.7  eliminated
BRP    = 263.0  produced
excess = 216.7
```

Realized reuptake is 48.8 mg/day at `reup_realized_frac` ≈ 0.18, so demand is
≈271 mg/day and **unmet ≈ 222 mg/day — matching the 216.7 excess to a few
percent.** That coincidence is the diagnosis.

### The mechanism

The SBML `BMG_Reuptake` / `BDG_Reuptake` reactions credit the hepatocyte with
conjugate returning from plasma. CC3D then tries to remove that mass from the
adjacent serum cells and can only supply ~18% of it. **The other 82% is added to
the hepatocyte but never subtracted from serum** — mass created from nothing,
then conjugated onward and exported. That is the 1.82×.

It also explains the two downstream symptoms:
- serum CB 0.460 µM against a measured 0.22 (≈2× high) — export is inflated
- `cb_balance_pct` reads a clean 1.41% — the creation happens *inside the SBML*,
  upstream of where the CC3D conjugate ledger starts counting

### The fix (not implemented — do this first)

Close the loop: when reuptake demand is unmet, subtract the shortfall back from
the hepatocyte's `BMG_Unbound` / `BDG` SBML species so the cell only gains what
serum actually supplied. `_cum_cb_reup_unmet` is already computed and reported
(`cb_reup_unmet_pct`) but **never applied back**.

**Why it was not done in-session:** demand is currently aggregated per SERUM
CELL (`_dem[nb.id]`, line ~4839), not per hepatocyte. Applying the shortfall
correctly needs per-hepatocyte attribution, which is a structural change to the
settlement. Several bugs this session came from building structural changes at
the end of a session; this one sits in the most load-bearing coupling code in
the model.

**Implementation sketch.** In `_couple_sbml`:
- at the demand loop (~line 4839) also record `_dem_by_hep[(cell.id, nb.id)]`
- in the settlement (~lines 4907–5039), apportion each serum cell's `_unmet`
  back to its demanding hepatocytes in proportion to their demand share
- write the per-hepatocyte shortfall into that cell's SBML `BMG_Unbound` / `BDG`
  before the next integration step
- keep `_reup_applied` / `_reup_unmet` booked exactly as now

**Acceptance test:** `rec_closure` → 1.0. Secondary: serum CB falls from 0.460
toward 0.22; the six anchors must not move.

---

## 2. VERIFIED WORKING — do not re-litigate

Converged 3010 min (MCS 180600), 3158 hepatocytes, 1841 serum cells.

### Anchors

| quantity | model | target |
|---|---|---|
| Bile output | **259.3 mg/day** | Berk 1969: 263 (−1.4%) |
| Bile BMG fraction | **24.75%** | Fevery 1977: 27.2 ± 7.8% |
| Reflux fraction | **51.35%** | van de Steeg 2010: ~50% |
| Plasma UCB | **6.857 µM** | human male serum 6.77 ± 2.7 |
| Hepatic extraction | 5.513% | — |
| Bile UCB fraction | 1.524% | — |
| `bile_bdg_bmg_ratio` | 3.04 | bile BDG-rich, in vivo ~1.5 direction ✓ |

### Ledgers — all clean, all instrumented

```
ucb_balance_pct          -0.259
cb_balance_pct           +1.410
cb_out_check_umol         1.8e-18
diffuse_imbal_umol       -1.3e-24
advect_bmg_resid_umol     7.1e-22
blb_rate_x_brp           +0.000
n_bad_reactions           0
conjugation_frac / clearance_frac   0.9848 / 0.9727  (ss_residual 0.0121)
sat_UGT2_pct              1.02   (Zhou first-order condition holds in vivo)
```

### Parameters (SBML, contents V4)

```
Vmax_Conjugation    16.5468   Km_Conjugation      0.44
Vmax_UGT_step2      16.5468   Km_UGT_step2        2.7
Vmax_MRP2            0.9407   Km_MRP2             0.9
Vmax_MRP2_BMG        1.4186   Km_MRP2_BMG         0.7
Vmax_MRP3           18.5428   Km_MRP3             5.0
Vmax_MRP3_BDG        3.4409   Km_MRP3_BDG         5.0
Vmax_Reuptake_BMG    0.21762  Km_Reuptake_BMG     0.10
Vmax_Reuptake_BDG    0.45461  Km_Reuptake_BDG     0.28
```

**Two locks that must never be broken:**
- `Vmax_MRP2_BMG / Vmax_MRP2 = 1.508` — Kamisako 1999, MEASURED. Re-derive
  `Vmax_MRP2_BMG` whenever `Vmax_MRP2` changes. Never tune it to bile
  composition; that makes the Fevery anchor circular.
- `Vmax_UGT_step2 / Vmax_Conjugation = 1.0` — same enzyme, so the Vmax ratio is
  the kcat ratio. Makes genotype and zonal scaling structurally exact.

---

## 3. FIXED THIS SESSION — with the evidence, so it is not redone

Each was verified numerically, not by inspection.

1. **Reuptake hard cap** `min(demand, have)` emptied serum cells to exactly zero
   (1227 of 1841 measured). Replaced with the exponential draw
   `have × (1 − exp(−demand/have))` — the exact solution of first-order removal
   over a step. Operator-splitting artifact, same class as the documented
   Jacobi/Gauss-Seidel bug in `_advect`.
2. **UCB ledger species mismatch.** `_total_mass_in` books UCB only;
   `_total_mass_out` booked `m_ub + m_cb`. Every µmol of conjugate export was
   charged against the UCB budget → −4.0% plateau (fitted asymptote −4.03%,
   τ 3.4 min: flattened rather than decayed, which is the signature of a
   systematic term). Now uses `_cum_ucb_outlet`.
3. **`conjugation_frac` inferred from export.** Was `bile + mrp3 − reuptake`,
   which double-counted conjugate that refluxed and was then advected out (booked
   to `_cum_mrp3_umol`, never to `_cum_cb_reuptake`). Read 1.34 while
   `ucb_balance` was −0.29% and `clearance_frac` 0.971 — both cannot hold if
   UGT1A1 over-runs by 34%. Now integrates `Conjugation_Step1_UGT1A1` directly.
   `conjugation_frac_export` retained for reconciliation.
4. **Universal dispersion, no threshold.** Dispersion acts on every adjacent
   serum pair; flow-motion enhancement scaled continuously by `w = 1 − Q/Q_ref`.
   No free threshold anywhere in the physics; `Q_ADVECT_MIN` is now only the
   advection CFL floor.
5. **Dirichlet inlet cells excluded from dispersion.** UCB moved into an inlet
   cell is overwritten by the clamp and destroyed. Harmless until dispersion went
   universal (inlet cells are 10.5% of serum).
6. **Plasma conjugate speciated.** `plasma_BMG` / `plasma_BDG` are now real state
   variables; `conj_bili` survives as a DERIVED total via `_sync_conj` (only two
   direct writes remain, both init). Per-species MRP3 deposition, per-species
   reuptake with Cui 2001 Km (BMG 0.10, BDG 0.28) finally acting on real
   substrate, per-species dispersion.
7. **Per-species advection by linearity.** `cnj_b` transported through the
   identical operator; `BDG = total − BMG`. Exact, not approximate. BMG clamped
   to the total so BDG cannot go negative; both species washed by the same `f_in`
   at inlets. Verified on 400 randomized networks: max per-species mass error
   1.3e-14, zero clamp violations. Runtime check `advect_bmg_resid_umol` = 7e-22.
   **Withdrawn predecessor:** rescaling species by the receiving cell's own mono
   fraction — violates per-species conservation while the total ledger stays
   perfect. Do not reintroduce.
8. **Reuptake ledger booked from per-species draws.** Briefly re-derived a lumped
   `_take` after per-species depletion; exp() of a sum ≠ sum of exps, so
   `cb_balance_pct` hit 29.5%. Now one arithmetic path. Verified: 20000 random
   cells, max ledger error 4.1e-16.
9. **`v_BMG_reuptake` was the SBML REQUEST, not realized flux.** Added
   `v_BMG_reuptake_realized` / `v_BDG_reuptake_realized` / `reup_realized_frac`.
   **The "futile cycle" chased across several sessions does not exist** —
   realized 0.0191 vs `v_conj1` 0.2197, i.e. 8.7%, not 106%. Every prior
   comparison was request-versus-realized.
10. **Own-deposit exclusion** in the reuptake settlement: a hepatocyte cannot
    reabsorb what it just released, but CAN take up conjugate delivered from
    upstream. `_own_deposit[(hep, sin)]`. **Withdrawn predecessor:** a whole-pool
    pre-efflux snapshot, which barred everything that arrived that step — at ~1 s
    transit that is nearly all of it (unmet 37% → 84%). Note this fix did NOT
    restore reuptake, which is what led to the correct diagnosis in §1.

---

## 4. NEW DIAGNOSTIC COLUMNS

Reconciliation (added last, the ones that cracked §1):
`rec_bile_mgday, rec_mrp3_mgday, rec_outlet_mgday, rec_reup_mgday,
rec_wash_mgday, rec_deposited_mgday, rec_brp_mgday, rec_closure,
chk_bile_ratio, chk_mrp3_ratio, rec_net_serum_pct, rec_reflux_pct`

Plasma species: `plasma_BMG_uM, plasma_BDG_uM, plasma_BDG_BMG_ratio,
advect_bmg_resid_umol`
Realized reuptake: `v_BMG_reuptake_realized, v_BDG_reuptake_realized,
reup_realized_frac`
Serum split: `serum_cb_flow_uM, serum_cb_stag_uM, n_sin_stag_diag,
n_orphan_sin, n_orphan_paired`
Recirculation (gated off): `systemic_CB_uM, systemic_CB_BMG_uM,
cum_cb_portal_in_umol`

`sin_cell_diag.csv` — per-serum-cell dump, 38 columns covering volume, MRP3
deposition, advection reach, dispersion reach, chain position, orphaning,
spatial position, uptake, and reuptake draw. This is what found the exact-zero
cause after four wrong inferences from renderings. **Use it early.**

---

## 5. GATED OFF, NOT DELETED

**`CBRecirculation` = 0** (`pDictBilirubin.csv`). The systemic conjugate loop
(`_update_plasma_cb` + Dirichlet conjugate inlet) is physiologically motivated —
lobules are in PARALLEL, so conjugate leaving the central vein reaches the
systemic pool and returns to every portal inlet on the next pass, exactly as UCB
does. But the conjugate ledger has not been rederived for a non-zero inlet:
enabling it took `cb_balance_pct` 0.7% → −18.8% while `ucb_balance_pct` stayed
clean. Mass added at the inlet is booked once to `_cum_cb_portal_in`, then on the
next step is part of `c_old`, washed out, and booked AGAIN to `_cum_cb_washout`.

Fixing it means deriving the balance for a Dirichlet conjugate boundary, not
patching a term. Do it AFTER §1 — §1 may change how much conjugate is available
to recirculate.

---

## 6. QUEUE AFTER §1

1. **Re-fit `Vmax_Reuptake_BMG` / `Vmax_Reuptake_BDG`** against
   `v_*_reuptake_realized`. Both were fitted in earlier sessions against the
   REQUEST. Likely too high — they generate demand serum cannot meet.
2. **Flow-motion duty sweep**: 0.00 / 0.19 / 0.53 / 0.81 / 0.93, each a measured
   MacPhee value; 0.00 is the pre-fix control. Report the six anchors at each. If
   they hold, the threshold question is closed permanently.
3. **Conjugate recirculation ledger** (§5).
4. **Atazanavir matrix.** Do not start before §1 — the drug perturbs exactly the
   MRP2/MRP3/reuptake loop that is currently creating mass.
5. **`BDG_Bound` sensitivity arm** (Wolkoff Kd 10 µM). Analytically invariant at
   steady state; run only to test whether the §5.3 dynamic finding survives BDG
   buffering.

---

## 7. REPORTED CONFLICTS — disclose, do not tune away

- **Rotor**: `rotor_implied_fold` 1.2 (was 26 at session start). Moved by
  legitimate fixes, not tuned. Still a reported measured-vs-modelled conflict.
- **Lengyel BEI 62.5%** (37.5% basolateral) vs the model's fitted 51.4% reflux.
  Different systems (human sandwich culture vs in vivo mouse) and not obviously
  reconcilable. Report alongside Rotor.
- **Gilbert's out-of-sample**: bile BMG ~52% vs Fevery's measured 48.6 ± 9.8%.
  Never tuned to. Report as-is.
- **Plasma conjugate species vs human serum** (male BMG 0.10 ± 0.04, BDG
  0.12 ± 0.06, ratio 1.20; female 0.90; CB/TB 1.2–9.9%): the SDs admit roughly
  0.8–1.4, so record the target as a band, not a point. The model's ratio has
  tracked 1.18–1.23 across runs — good — but absolute values are ~2× high and
  will not be trustworthy until §1 is fixed.

**Species caution:** Lengyel/Jemnitz 2005 sinusoidal BDG:BMG 0.55 and Mesa 1997
serum 0.6 are RAT, and agree with the rat row of the human serum table
(0.06/0.04 = 0.67). Human is ~1.0–1.2. Lengyel show the species differ
systematically (human microsomes BDG/BMG 0.10 vs rat 0.04). **Do not import the
rat value into this human model.**

---

## 8. PROCESS NOTE FOR THE NEXT SESSION

The failure pattern this session was consistent and worth acting on directly:

- **Inference from renderings and code-reading was wrong four times in a row**
  (BDG ligandin buffering, orphan cells, perimeter clustering, short cells).
  **Instrumentation was right on the first attempt every time.** When a
  distribution looks wrong, add the per-cell dump before forming a hypothesis.
- **Four separate "physics" defects turned out to be mis-scaled or mislabelled
  diagnostics** (`conjugation_frac`, the UCB ledger, `v_BMG_reuptake`, and the
  suspected throughput scaling — which then turned out to be real, but only
  because the reconciliation ruled the alternative out). **Verify the meaning of
  a number before fitting a parameter to it.**
- **Several bugs came from editing near sequential `post_*` bindings in
  `_couple_sbml`** — use-before-definition twice, an indentation-scope error, and
  one insertion silently overwritten by a later edit reusing the same anchor.
  After any edit there, programmatically check: every accumulator has exactly one
  reset and one accumulation, reset precedes accumulate, and every `post_*` is
  bound before use. Also re-check `bilirubin_diag.csv` header/row parity (171).
- **Numerical verification on randomized inputs caught real bugs three times**
  before they reached a run. Keep doing it for anything touching mass.
