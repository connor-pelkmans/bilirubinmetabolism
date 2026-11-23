# HANDOFF — Virtual Bilirubin Clearance Model (Session 3)

**Purpose:** upload this at the start of a new chat to resume with full context.
**Companion files to upload:** `BilirubinLobuleSteppables.py`, `Bilirubin_Metabolism_V2.xml`,
`pDictBilirubin.csv`, and the latest `bilirubin_diag.csv`.

**Read §2 and §9 first.** §2 is the converged healthy baseline. §9 is an open,
diagnosed, unfixed defect that must not be forgotten.

**Immediate next action:** run the four-run atazanavir matrix (§7) on the current
baseline. The MRP2 defect in §9 does NOT contaminate it — atazanavir acts on OATP
and UGT, not on the MRP2 BMG/BDG split.

---

## 1. What changed in Session 3

Session 2 ended with a model whose conjugate arm was broken (serum CB collapsing
to 7e-132) and whose atazanavir driver was a flat concentration. Session 3:

- **Atazanavir driver rebuilt** as a label-anchored two-compartment PK model with
  absorption lag, replacing the static Cavg. Verified in-simulation against the
  REYATAZ label to <1% on Cmax and Tmax.
- **Conjugate circuit rebuilt**: reuptake settlement pass (fixed a geometric
  mass-removal bug), MRP3 BDG efflux leg added, BDG reuptake leg added, Cui 2001
  Km values adopted, UCB competition on OATP added, Vmax re-solved.
- **Six literature anchors now hold simultaneously** in the healthy state (§2).
- **New diagnostics**: dosing-interval window statistics, `reflux_frac_pct`
  (+ zonal), `cb_reup_unmet_pct`, `rotor_implied_fold`.
- **One new provenance defect found and left unfixed** (§9).

---

## 2. Converged healthy baseline — CURRENT STATE

Run: healthy, no drug, 353 min, `blb_rate_x_brp` = 0.001, `n_bad_reactions` = 0.

| Quantity | Model | Literature anchor | Type |
|---|---|---|---|
| Plasma UCB | **6.945 µM** | 6.0–7.5, Berk 1969 JCI 48:2176 | MEASURED |
| Hepatic extraction | **5.457%** | 5.27%, Berk 1969 | MEASURED |
| Bile output | **260.7 mg/day** | 263 (BRP), Berk 1969 | BALANCE |
| Bile BMG fraction | **28.37%** | 27.2 ± 7.8%, Fevery 1977 JCI 60:970 | MEASURED |
| Bile UCB fraction | **1.516%** | 1.5 ± 1.3%, Fevery 1983 Hepatol 3:177 | MEASURED |
| Sinusoidal reflux | **50.01%** | ~50%, van de Steeg 2010 JCI 120:2942 | MEASURED |
| Serum CB (sinusoidal) | 0.219 µM | <1 µM, Dekker 2018 | BOUND, satisfied |

Mass balance: UCB −0.738%, CB +0.212%, zero bad reactions.
Zonal: `BLC` PP 0.500 / MZ 0.570 / PV 0.624 µM; `reflux` PP 47.99 / MZ 50.43 / PV 52.25%.

**This is the best state the model has been in. Protect it.** Any change must
re-verify all six.

### Not satisfied

`rotor_implied_fold` = 14.7× against Sayin's simulated 106×. Recapture plateaued
at 93.05% (`cb_reup_unmet_pct` 7.03%, i.e. partly supply-limited) rather than the
97.9% solved for. **Do not chase this.** It conflicts with the bile-output anchor:
bile = production − escape, and at 6.8% escape bile is 260.7, essentially perfect.
Forcing escape to 1% would not improve bile and risks the other five. The Rotor
figure is a *simulation output* (Sayin & Kuepfer 2026 PSP 15:e70183), not an
observation; `Bilirubin_Validation_Targets.docx` lists Rotor serum CB only
qualitatively. Report as a measured-vs-modelled constraint conflict.

---

## 3. Key parameter values (SBML)

```
--- OATP reuptake of refluxed conjugate ---
Vmax_Reuptake_BMG = 0.061      Km_Reuptake_BMG = 0.10   Cui 2001 JBC 276:9626 (MEASURED Km)
Vmax_Reuptake_BDG = 0.45461    Km_Reuptake_BDG = 0.28   Cui 2001 (MEASURED Km)
   Vmax values FITTED (ratio 7.4526 = MRP3 efflux composition; scale from reflux+bile)
--- MRP3 sinusoidal efflux ---
Vmax_MRP3     = 0.5097   Km_MRP3     = 5.0    both FITTED/ASSUMED, no published kinetics
Vmax_MRP3_BDG = 12.822   Km_MRP3_BDG = 5.0    (Lee 2004 confirms transport, gives no Km/Vmax)
--- MRP2 biliary efflux ---
Vmax_MRP2     = 2.0      Km_MRP2     = 0.9    Km from Kamisako 1999 (MEASURED)
Vmax_MRP2_BMG = 0.2402   Km_MRP2_BMG = 0.7    Km from Kamisako 1999 (MEASURED)
   *** Vmax RATIO IS WRONG — see §9 ***
--- competition / conjugation ---
Ki_UCB_on_OATP   = 0.16      (convention: Ki = competitor's Km, per Sayin)
Vmax_Conjugation = 16.5468   Km_Conjugation = 0.44
Vmax_UGT_step2   = 3.0       Km_UGT_step2   = 4.094   FITTED to healthy 27% BMG
```

SBML: 26 reactions, 20 species, 72 parameters. **Zero errors under full libSBML
consistency checking including units** — the file did not pass before Session 3.

---

## 4. Atazanavir PK driver (`AtazanavirMode = 2`)

Analytic triexponential: two compartments + first-order absorption + lag, with
exact multiple-dose superposition. No state, no timestep sensitivity.

```
Atazanavir2C_ka_h   = 1.150213
Atazanavir2C_k10_h  = 0.427504
Atazanavir2C_k12_h  = 0.504337
Atazanavir2C_k21_h  = 0.312295
Atazanavir2C_tlag_h = 1.43390
AtazanavirCavg_uM   = 1.66      AtazanavirFu = 0.14
AtazanavirPreAccumulated = 1    AtazanavirPreAccumulatedN = 40
AtazanavirStart_min = 0.0
```

**These five are a SET, fitted together to four REYATAZ-label statistics**
(healthy n=14, 400 mg q.d. fed): Cmax 5199 ng/mL, AUC 28132 ng·h/mL, Cmin 159
ng/mL, Tmax 2.5 h → at MW 704.9, Cmax 7.3755 / Cavg 1.6629 / Cmin 0.2256 µM.
All four reproduced to <0.01%. Cross-checked against numerical ODE integration
(4e-6 relative). A runtime guard raises if the rebuilt profile drifts >10%.
**Not independently adjustable.**

Verified in-simulation: peak 7.360 µM at exactly t = 2.50 h.

### Why one compartment failed
For a 1-cpt steady state, Cmax/Cavg is bounded by ke·τ/(1−e^−ke·τ). Fitting ke
and ka jointly to Cmax and Cmin degenerates to ka→∞ (Tmax 0) and still reaches
only 5.7 µM against the label 7.38. The 7.9 h label half-life is a *terminal*
half-life with a faster distribution phase ahead of it, and that phase carries
the peak.

### Why not the OSP model
Sayin used the OSP library atazanavir model (Dallmann 2020). Its parameters
CANNOT be ported: PK-Sim *generates* distribution from logP/fu/pKa via Rodgers &
Rowland across ~15 organ compartments, so no k12/k21/V exist. It reports GMFE
1.50, so it is not more precise — only differently constrained. **Cite the
REYATAZ label; cite Dallmann only as precedent that multi-compartment is needed.**

### Honest limitation
Exact at four points, **unconstrained between them**. Implied terminal t½ 5.84 h
vs the label's 7.9 h (Cmin and t½ are not simultaneously reachable at τ=24).
Cmin was preferred because the trough governs how much clearance is preserved
between doses. **Report as label-ANCHORED, not label-VALIDATED.** To close:
digitise the label Figure 1 profile (WebPlotDigitizer, as Sayin did) and refit.

### Regimen scope
Fitted to 400 mg q.d. Amplitude anchoring lets another regimen run by changing
`AtazanavirCavg_uM`, but it inherits the 400 mg SHAPE. Atazanavir PK is nonlinear
(>dose-proportional 200–800 mg, CYP3A4 autoinhibition), so ATV/r 300/100 and
Dekker 300 BID are approximations and must be declared. The runtime label check
is skipped for any other regimen by design.

---

## 5. Emergent findings from Session 3 (predict-before-run discipline held)

### 5.1 Within-day bilirubin ripple, and a ~2.1 h phase lag
Under dynamic dosing, TB swings **10.95 → 13.96 µM within one dose cycle (~24% of
mean; `win_TB_swing_pct` 41%)**, and **TB peaks ~2.1 h AFTER the drug peaks** —
the tissue relaxation constant (τ ≈ 174 min) filtering the drug profile. Falls
out of the model, not fitted.

Clinically relevant: a trough-timed bilirubin draw underestimates the peak by
~24%. No comparator reports phase — Dong and Sayin give Cmax/AUC only.

### 5.2 Jensen effect on the drug axis, and it is ASYMMETRIC
Flux carries 1/(1+I/Ki), which is **convex** in I, so a static Cavg driver
**overstates** inhibition. Interval-mean preserved clearance:

| leg | static | 1-cpt | 2-cpt |
|---|---|---|---|
| OATP1B1 | 0.4915 | 0.5257 | 0.6045 (+23.0%) |
| OATP1B3 | 0.3475 | 0.3891 | 0.4885 (+40.6%) |
| UGT1A1  | 0.6823 | 0.7004 | 0.7446 (+9.1%) |

**1B3 gains 4.5× what UGT does, so this MOVES the OATP:UGT attribution.** Predict
73% → roughly 65–68% before running the matrix.

### 5.3 Transient intermediate accumulation under uniform cascade inhibition
`bmg_frac_inst_pct` swings **22% → 51% → back to ~28%** within a dose cycle, and
**reproduced on cycle 2** (44.9% peak) — dose-locked, not a startup artifact.

Mechanism, and note it is NOT differential inhibition: both UGT steps use the
same enzyme, same Ki, same competitive form, and retain 33.2% vs 33.9% of
velocity at peak drug — identical. The swing comes from **buffering asymmetry**:
step 2's substrate (BMG, free ~0.25 µM) responds in seconds, while step 1's
substrate (UCB) is buffered by ligandin and the membrane partition. Consumption
throttles immediately; supply throttles late. The intermediate transiently
accumulates.

General form: *in a serial enzyme cascade, uniform inhibition transiently favours
the intermediate whenever the upstream substrate is more strongly buffered than
the intermediate.* Not bilirubin-specific.

**Depends on §4-Session-2 architecture decisions**: the linear membrane partition
and ligandin pool are what make UCB slow. With the old Langmuir Kd=1.0 µM the
buffering would saturate and this would vanish.

No comparator can produce it — needs dynamic drug exposure AND explicit two-step
conjugation AND a buffered upstream pool. Dong lacks the third, Sayin the second.

**Before claiming it:** (a) confirm on a third cycle, (b) report the ATV-off
baseline swing (if the drug-free run also swings 22–51%, it is numerical), (c)
show it survives both Dong Ki sets.

### 5.4 Zonal version of 5.3 — the strongest available claim
`bmgfrac_PP_pct` / `_MZ_` / `_PV_` columns were specified for this. Uniform
inhibition (same drug, same Ki everywhere) produces **non-uniform effects**
because zonated enzyme/transporter density puts hepatocytes at different points
on their own saturation curves. Requires zonation + dynamic driver + two-step
conjugation simultaneously — no comparator has all three.

Report the **spread across zones**, not absolute values, and only over a complete
interval. Existing evidence the gradient is real: `reflux` PP 47.99 → PV 52.25%,
`BLC` PP 0.500 → PV 0.624 µM.

**NOTE:** the `bmgfrac_*` columns were specified but LOST in a steppable rebuild
(see §10) and are not in the current file. Re-add before running the zonal case.

---

## 6. Diagnostics added in Session 3

**Dosing-interval window** (all gated on `win_complete`, which is 1 only when the
buffer spans a full τ AND the drug has been on a full τ):
`win_TB_mean_uM/max/min`, `win_UCB_mean/max`, `win_CB_mean/max`,
`win_TB_mean_fold` (→ Dong Css,avg %change), `win_TB_peak_fold` (→ **Song 2011
observed 3.54-fold**), `win_UCB_rise_mgdL` (→ **Dong 2025 Fig 4b observed 1.01
mg/dL in UGT1A1 EM**), `win_CB_frac_pct` (falsification), `win_TB_swing_pct`.

Needed because dynamic dosing makes every instantaneous row depend on sampling
phase. **`TB_pct_change` is a Css,avg quantity and must NEVER be compared with a
reported peak** — that was a real error early in Session 3.

**Conjugate circuit:** `reflux_frac_pct` (+ `_PP_/_MZ_/_PV_`), `cb_reup_unmet_pct`,
`rotor_implied_fold`.

**Baseline auto-capture:** an ATV-off run writes `bilirubin_atv_baseline.json`,
keyed by genotype + CN type + haemolysis + UGT fraction; an ATV-on run reads it
back. Refuses to store a run with `|blb_rate_x_brp| > 0.05`. Capture is gated on
`_atv_total_uM(t) <= 0.0`, so the pre-dose window of a delayed-dosing run counts.
**`AtazanavirBaselineTB_uM` and `..UCB_uM` are still 0.0 — every fold-change
column reads `nan` until an ATV-off run records them.**

---

## 7. Run protocol and budget

At 60 MCS/simulated minute, τ_fast 11 min, τ_slow 174 min (two-mode fit).

```
Baseline run (ATV off, converged scalar, no window)  520 min =  31,000 MCS
Each ATV arm (1 τ settle + ONE FULL DOSING INTERVAL) 1614 min = 97,000 MCS
Full four-run matrix                                        ~322,000 MCS
Screening run (direction only, win_complete = 0)     350 min =  21,000 MCS
```

**The 24 h window is irreducible** — 86,400 MCS, 89% of an arm. Css,avg and peak
are *defined* over a dosing interval. The only lever is regimen (τ=12 h halves it
and gives the Dekker comparator, at the cost of the inherited 400 mg shape).

**DO NOT raise MCS2MIN to buy time.** Sinusoid transit is ~1 s at ~200 µm/s, of
order one MCS already; a coarser step destroys the advection that is the entire
reason the L2 layer exists.

**`AtazanavirStart_min = 0` with `PreAccumulated = 1`** so the warm start aims
directly at the drugged steady state; take the baseline from a separate short
ATV-off run. A delayed-dosing run is warm-started into a state it is not in and
must relax across the whole gap — measured cost of getting this wrong: plasma
started 13.25 µM against a 7.07 asymptote, needing ~870 min of pure relaxation.

### Atazanavir matrix
Healthy background (`GilbertsEnabled = 0`, `CriglerNajjarType = 0`,
`HemolysisEnabled = 0`), `AtazanavirMode = 2`, `Cavg = 1.66`:

| Run | Enabled | InhibitOATP | InhibitUGT | Dong 2026 Fig 1c |
|---|---|---|---|---|
| baseline | 0 | — | — | — |
| all pathways | 1 | 1 | 1 | **+102%** |
| OATP only | 1 | 1 | 0 | **+72%** |
| UGT only | 1 | 0 | 1 | **+28%** |

Headline is the **attribution ratio (~70:30 OATP:UGT), not the absolute**. Report
as a bracket across Dong's original AND adjusted Ki sets. Run
`WarmStartBracket` 0.7 and 1.3 and show they meet — never quote a single arm.

Watch `win_CB_frac_pct`: clinical atazanavir hyperbilirubinaemia is predominantly
*unconjugated*, and Dong reports CB staying <2 mg/dL and <20% of TB. A large
conjugated fraction is a genuine falsification route.

---

## 8. Comparator data (additions/corrections from Session 3)

| Source | Condition | Value |
|---|---|---|
| REYATAZ US label | healthy n=14, 400 mg q.d. fed | Cmax 5199 ng/mL, AUC 28132, Cmin 159, Tmax 2.5 h, t½ 7.9 h |
| Song 2011 BJCP 72:103 | ATV 400 q.d. | **observed peak TB 3.54-fold** (Dong sim 4.07) |
| Dong 2025 CPT 118:497 Fig 4b | ATV 400 q.d., genotyped | **observed UCB rise 1.01 / 1.23 / 2.38 mg/dL** (EM/IM/PM); sim 1.10 / 1.61 / 1.86 |
| Dong 2026 CPT 119:583 Fig 1c | ATV alone, adjusted | all 102%, OATP-only 72%, UGT-only 28% |
| Sayin & Kuepfer 2026 PSP 15:e70183 | ATV 400 q.d. × 30 d | UB Cmax **+34%**, AUC +15% (healthy); Gilbert +67% / +52%. Rotor CB **106.2-fold** (SIMULATED) |
| van de Steeg 2010 JCI 120:2942 | Oatp1a/1b KO mouse | **≥50% of glucuronide formed undergoes sinusoidal secretion + reuptake** (MEASURED) |
| Cui/König 2001 JBC 276:9626 | OATP1B1, HEK293 | **Km BMG 0.10 µM, BDG 0.28 µM** (MEASURED) |
| Kamisako 1999 | human MRP2 vesicles | **Km BMG 0.7, BDG 0.9 µM; rates 183 / 104 pmol/mg/min at 0.5 µM** |
| Wolkoff 1978 | intrahepatic pool | "almost exclusively monoglucuronide"; ligandin Kd BMG 3, BDG 10 µM |
| Lengyel/Jemnitz 2005 DMD 33:1355 | **human** sandwich hepatocytes | canalicular vs sinusoidal BMG/BDG disposition, BEI species-resolved — **NOT YET IN REFERENCE SET, get this** |
| Chang 2013 Mol Pharm 10:3067 | ATV vs MRP2 | **IC50 > 100 µM — atazanavir does NOT inhibit MRP2** |
| Dallmann 2020 | OSP atazanavir model | GMFE 1.50; UGT1A1 Ki 0.22 µM, α 4.5 (mixed), Ki_c 0.190 / Ki_u 0.854 — independent chain from Zhang 2005 |

**Retired:** the "ninefold" ATV rise is Dekker 2011 ATVB 31:458 at **300 mg b.d.,
day-3 trough** — three mismatches to a 400 q.d. Css,avg endpoint. Dong's own model
gives 6.10 against it. Cite Dekker directly as the upper end of the clinical
envelope, never as a validation target.

---

## 9. OPEN DEFECT — MRP2 Vmax ratio inverted vs Kamisako

**Diagnosed, quantified, deliberately NOT fixed. Do not lose this.**

Kamisako's rates were measured at S = 0.5 µM; converting through each Km:
- BMG: 183 = Vmax·0.5/(0.7+0.5) → **Vmax = 439.2**
- BDG: 104 = Vmax·0.5/(0.9+0.5) → **Vmax = 291.2**
- **True Vmax ratio BMG/BDG = 1.508**

Model: `Vmax_MRP2_BMG`/`Vmax_MRP2` = 0.2402/2.0 = **0.120**. Inverted, off 12.6×.

**The basis is genuinely comparable** — this was checked three times and the first
two answers were wrong. `MRP2_Bile_BMG` uses `BMG_Unbound` (free); `BDG` has NO
ligandin binding reaction, so the species *is* free BDG. Both legs run on free
concentrations, same as Kamisako's vesicle assay. There is no basis mismatch.

**Second, linked defect:** Wolkoff gives BDG ligandin Kd = 10 µM (~87% bound at
70 µM ligandin), but the model has BDG 100% free — free BDG over-represented ~8×.
These **compound**, not offset: both inflate BDG's biliary export relative to BMG,
which is how bile reaches 72% BDG despite MRP2 intrinsically preferring BMG.

**Likely origin:** `Bilirubin_Pathway_References.docx` states "BDG is the preferred
substrate (higher Vmax)" and then quotes Kamisako's numbers, which say the
opposite. The narrative contradicts the data it cites. The reasoning is also
wrong — bile is BDG-dominant because UGT step 2 converts most BMG to BDG *before*
transport, not because MRP2 prefers BDG.

**Fix requires (a rework, not a tweak):**
1. Add `BDG_Bound` + binding/unbinding, Kd = 10 µM (Wolkoff, same table as the
   existing BMG Kd = 3 µM)
2. Set MRP2 Vmax ratio to 1.508 (Kamisako)
3. Re-solve `Km_UGT_step2` / `Vmax_UGT_step2` — both changes cut BDG export hard,
   so BDG production must rise substantially
4. Re-verify all six anchors, regenerate the baseline

**Decision taken:** finish the atazanavir matrix on the current baseline first —
atazanavir acts on OATP and UGT, not the MRP2 split, so it is uncontaminated.
Then do the correction as a documented **v3**. If Kamisako's ratio plus Wolkoff's
BDG binding can still produce Fevery's 27.2%, the model is much stronger. If they
cannot, that is a real finding about the constraint set, not a tuning failure.

### Also unresolved / to check
- **Intracellular BMG fraction** currently reported as 76% using *free* BMG vs
  *total* BDG — a basis error in the reporting, not the model. Recompute on total
  BMG (`BMG_Unbound + BMG_Bound`) vs BDG; it may become a hit against Wolkoff.
- Wolkoff's claim is specifically about the **protein-bound** pool ("BDG does not
  significantly accumulate within the general intrahepatocellular pool of
  protein-bound bile pigments"), NOT about cytosolic BDG generally. Modern
  consensus (Erlinger 2014 Gastroenterology 146:1625) has BDG cytosolic and
  diffusing to either pole — so **do NOT add a canalicular microdomain**; that
  moves away from consensus.
- `Km_MRP3` = `Km_MRP3_BDG` = 5 µM is ASSUMED (class prior "<20 µM"); no data
  exists. `Vmax_MRP3*` fitted to the reflux fraction, per the project's own
  recommendation.

---

## 10. Bugs fixed in Session 3 (patterns to watch)

1. **Geometric CB depletion.** Reuptake removed mass per hepatocyte as a fraction
   of the *whole shared neighbour pool*, so a serum cell touched by N hepatocytes
   was drained (1−f)^N per sweep. Deposition was additive and correct; only
   removal was multiplicative. **Introduced TWICE** — the second time by me,
   rebuilding the steppable from a stale copy. Signature: `serum_cb_mean`
   collapses (7e-132, then 1.8e-07), `cb_reuptake_pct` pins at exactly 100.00,
   `cb_outlet` freezes. The `min(reup, avail)` cap looked like a guard but was
   not: `avail` was the full pool, so each hepatocyte could take all of it. It
   kept concentrations non-negative, which is why `n_bad_reactions` stayed 0.
   Fixed by a demand ledger + single settlement pass, demand split by contact area.
2. **Warm start read zero drug** in dynamic mode — the Bateman profile is
   identically 0 at t=0, so the warm start silently targeted the untreated state.
3. **Warm start targeted the DRUGGED state under delayed dosing** — the mirror
   image of (2). Cost ~870 min of relaxation.
4. **Pre-accumulation drug-free gap** — `PreAccumulated` pinned the dose index at
   steady state but still returned 0 during the first absorption lag, so the run
   started warm-started-drugged with no drug. Fixed by wrapping into the previous
   interval.
5. **PK guard sampled the trough at the wrong phase** — with a 1.43 h lag the
   trough sits *after* the interval end; the guard read 0.267 vs 0.225 µM (+18%)
   and fired on a correct profile.
6. **`_dem` initialised in the wrong method** — scope error; the name did not
   exist in `_couple_sbml`.
7. **SBML modifier declarations missing** (`Bilirubin_Plasma`, `Atazanavir_Free`
   on both reuptake reactions) — the file failed unit-consistency validation.
8. **`Vmax_MRP3_BDG` declared with concentration units** (copied from a Km block).
9. **`k_*_Reuptake_SBML` misnamed** — they sit in the Vmax position of a
   Michaelis–Menten law and carry µmol/L/min. The name invited treating their
   *sum* as a conserved capacity across legs with different Km, which it is not.
   Renamed `Vmax_Reuptake_BMG/BDG`.

### Lessons
- **A diagnostic that disappears is itself a defect signal.** `cb_reuptake_pct`
  reading exactly 100.00 should have prompted a check that the settlement code
  was present, before reaching for a parameter.
- **Diff against the last SHIPPED file before editing**, not against the uploaded
  copy — the uploads lag and this caused (1), and nearly caused a stale-SBML load
  that would have reverted the membrane architecture.
- **Read the rate law before reasoning about it.** The MRP2 basis question got
  three different answers in three turns; the query that settled it took seconds.
- The narrow use-before-assignment scan passes if a name is assigned *anywhere*.
  Run the **scope-aware** version (every local loaded in a method must be bound in
  that method).
- After every change: `ast.parse`, header/row field-count parity, scope audit,
  and `libsbml` consistency including units.

---

## 11. Constraint relationships (derived in Session 3 — do not re-derive)

**`net escape ≈ reflux × (1 − recapture)`, and `Rotor fold ≈ 1 / net escape`.**

A recapture target calibrated at one reflux level does NOT transfer to another.
The old 93% recapture was set when reflux was 9.4% (giving Rotor 152× and looking
fine); at the corrected 48% reflux the same 93% gives Rotor 29.8×. Reaching ~100×
would need ~97.9% recapture, which the supply-limited loop cannot deliver
(`cb_reup_unmet_pct` 7%).

**`bile = production − escape`**, so bile output and escape are the same quantity
from two sides. At 6.8% escape, bile is 260.7 mg/day — essentially perfect.

**Anchor sensitivity to the reuptake Vmax scale** (measured across a 10× bracket):
`reflux_frac_pct` moved 2 points (invariant), `Plasma_uM` 0.2% (invariant),
`bmg_frac_inst_pct` 5.4 points (sensitive — the one at risk), `bile_mgday_wl`
tracks escape directly.

---

## 12. Publication status

**Score ~68/100** (was 63 at end of Session 2).

Strong: PK driver (~92), instrumentation (~85), L1 kinetics/genotype (~80),
conjugate circuit (~70, was ~15).
Weak: atazanavir bilirubin response (~45, unrun), zonal predictions (~25,
unfalsifiable — Gap 2, no human comparator), **parameter provenance (~35)**.

**Provenance is the blocker, not the code.** §9 of the Session-2 handoff found
three broken citations in a small sample (`Ki_Atazanavir_UGT1A1` a copy-paste of a
Km; `Km_UGT_step2 = 20` with no source; `FuAlbumin` not reproducing from Simons &
Vander Jagt). Session 3 added a fourth (§9 above). A reviewer who spot-checks
three parameters and finds one wrong discounts everything.

**The systematic provenance audit is worth more than any further simulation.**
Deliverable: a table labelling every parameter MEASURED / FITTED / ASSUMED, with
the constraining anchor named for each fitted one. Roughly, the UCB arm is mostly
measured; the conjugate arm is mostly fitted-to-anchors.

**Honest claim for the paper:** *six independent measured outputs are reproduced
simultaneously by a model whose conjugate-transport capacities are fitted to two
of them.* Claiming all six as validation would not survive review.

Framing that works: **mechanistic plausibility with quantified bulk validation,
plus a spatial dimension no comparator has** — not "validated zonal prediction."

---

## 13. Working style that has worked

- State fitted vs emergent explicitly for every number.
- Predict before running; report the prediction even when the run fails it.
- When a validation fails, localise the defect before changing anything.
- Beware directed search: with two knobs and three targets it is easy to walk
  them into agreement without the result meaning anything.
- Be willing to retract. Session 3 required retracting: that BMG_Reuptake lacked
  ATV inhibition (it did not); that serum CB should target 30–40% net escape (the
  anchor is ~1–3%); that `serum_cb_mean` is comparable to systemic CB (it is
  lobular sinusoidal — a category error made three times); that the MRP2 basis
  mismatch excused the inverted ratio (it does not); and a "fix it now" that
  should have been "let it converge first."
- Report constraint conflicts between a measured and a modelled anchor as
  findings, not as tuning failures.
