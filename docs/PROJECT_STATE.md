# Project state — Virtual Bilirubin Clearance Model

**As of 31 December 2026.** This is the single place to start: what the model is, what has been
established, what is wrong with it, and what to do next. It consolidates the repository, the
session handoffs, the pre-registered sweep plan, the batch 1 analyses and the December
investigations, which until now were spread across the repo and several living documents.

Where a number here comes from a living document rather than a committed file, the document is
linked. Where something has *not* been verified, this file says so explicitly — several claims in
the history were later withdrawn, and the distinction between measured, reproduced and inferred
matters more than usual in this project.

---

## 1. What this is

The L1 (subcellular kinetics) and L2 (lobular/tissue) modelling layers of the Human Liver Virtual
Twin, built under the Dassault Systèmes Living Liver Project. The aim is to predict serum
bilirubin and its spatial distribution across lobular zones under healthy, genetic (Gilbert's
syndrome, Crigler-Najjar type II) and drug-induced (atazanavir) conditions, from
literature-anchored parameters rather than fitting.

| Layer | What it is | Files |
|---|---|---|
| **L1** | Single-hepatocyte kinetics, built in COPASI, exported as SBML Level 3: OATP1B1/1B3 uptake, passive permeation, ligandin and membrane binding, two-step UGT1A1 conjugation (UCB → BMG → BDG), MRP2 export to bile, MRP3 export to blood, OATP recapture of serum conjugate | `model/Bilirubin_Metabolism_V2.xml` (contents are V4; filename deliberately unchanged) |
| **L2** | A Cellular Potts lobule in CompuCell3D 4.8.0: 3,158 hepatocytes each running their own copy of L1 through RoadRunner, 1,841 serum cells, sinusoids radiating from six portal triads to the central vein, pressure-driven advection, ~1 s transit at ~200 µm/s, 1 MCS = 1 s | `model/BilirubinLobule.{py,xml}`, `model/BilirubinLobuleSteppables.py` |
| **Whole body** | Plasma ODE closing the loop: 263 mg/day production into a 1.4 L adult liver equivalent, extrahepatic exchange from Berk 1969 | in the steppables |

**Zonation.** For fold ratio R = Vmax(pericentral) / Vmax(periportal), the scaling is
mean-preserving — `scale(0.5) = 1.0` exactly, so the midzone equals the well-stirred calibrated
Vmax (formula in the root `README.md`). Baseline: UGT1A1 R = 3.0, OATP1B3 R = 2.0, both
pericentral-enriched; OATP1B1, MRP2 and MRP3 uniform. All five editable in
`model/pDictBilirubin.csv`.

**Arms.** Healthy; Gilbert's (UGT1A1 at 30%); Crigler-Najjar type II (5%); haemolysis (production
×10). Only UGT1A1 activity changes between the first three — nothing else is refitted, which is
what makes the genotype ladder a real test rather than a fit.

**Two parameter locks that must never be broken** (from session 4):
`Vmax_MRP2_BMG / Vmax_MRP2 = 1.508` (Kamisako 1999, measured — re-derive whenever `Vmax_MRP2`
changes; tuning it to bile composition makes the Fevery anchor circular) and
`Vmax_UGT_step2 / Vmax_Conjugation = 1.0` (same enzyme, so the Vmax ratio is the kcat ratio; makes
genotype and zonal scaling structurally exact).

---

## 2. What is established

### Matched validation runs (September 2026, V11/V12)

Single full-lobule runs per arm, converged at 3,010 sim-minutes. **Eight of nine clinical targets
in range.**

| Quantity | Model | Target |
|---|---|---|
| Bile output | 259.3 mg/day | Berk 1969: 263 (−1.4%) |
| Bile BMG fraction | 24.75% | Fevery 1977: 27.2 ± 7.8% |
| Reflux fraction | 51.35% | van de Steeg 2010: ~50% |
| Plasma UCB | 6.857 µM | human male serum 6.77 ± 2.7 |
| Gilbert's bile BMG | 38.98% | 35.5 [34.2–42.9] |
| Haemolysis bile BMG | 16.98% | Fevery 1983: 19.2 [13–25] |
| Haemolysis serum diester share | 0.818 | 0.36 ± 0.22 — **out of range, open** |

Diagnostics live in `results/runs/`. All five mass ledgers close (`ucb_balance_pct` −0.259%,
`cb_out_check_umol` 1.8e-18, `advect_bmg_resid_umol` 7.1e-22, zero bad reactions).

### Sensitivity sweep, batch 1 (analysis of 15 Nov 2026)

Pre-registered Latin-hypercube sweep over ~20 uncertain kinetic and zonation inputs: 120 parameter
sets in 2 batches of 60, each run healthy and Gilbert's, 15,000 MCS. Plan, targets, validity rule,
scoring, FDR procedure and stop rule are all in `sweep/lhs_config.py`; the realised design is in
`sweep/lhs_design.csv`; outputs in `results/batch1/`. All 120 runs used model code hash
`e699cee1168d`.

- **112 of 120 runs valid**, all settled, seed noise under 0.6% of the sweep spread.
- **Serum UCB in range in every valid run**: 6.0–7.7 µM healthy, 18.9–20.8 µM Gilbert's; Gilbert's
  is 2.7–3.2× healthy in every set (median 2.99, close to 1 ÷ 0.3).
- **12 of 55 sets pass all six targets** (design points 1, 6, 8, 9, 23, 25, 33, 36, 37, 50, 51,
  52). The bile BMG share is the binding constraint.
- **Drivers are clean and biologically sensible.** OATP1B1 sets serum UCB (PRCC −0.995) but the
  level is strongly buffered. Bile composition is a race between UGT1A1 step 2 and MRP2 BMG
  export. MRP3 BDG export sets systemic conjugated bilirubin (+0.887). The no-effect dummy is
  never flagged for any output.
- **Zonation holds in direction**: conjugate higher pericentrally in 56 of 57 healthy sets (median
  PV/PP 1.55) and 53 of 55 Gilbert's; free UCB 13% lower pericentrally (5% in Gilbert's). The size
  of the gradient is loosely constrained.
- **The stop rule was not met** — 174 failed checks (93 stability, 81 precision), mostly on the
  zonal outputs and intracellular conjugate, and it is unlikely to be met after batch 2 (the median
  failing precision check would need ~320 sets per arm; batch 2 brings each arm to ~115).

Full write-ups: [Batch 1 Interim Analysis](https://claude.ai/artifact/2djsZAfS1iEomSm8UWw1wA),
[Batch 1 Numerical Results](https://claude.ai/artifact/KD9vv8L5W5X9EPRtUFZsRr).

### Four December investigations

Reported in full in the [Batch 1 Follow-Up](https://claude.ai/artifact/8Aw6NDnTBsJSASyy5qamvG);
figures in `results/figures/`.

1. **The MRP3 ledger leak is not an integration error** — see §3.1.
2. **The Gilbert's arm cannot vary, by construction** — see §3.2.
3. **Bile BMG share reduces to one ratio.** Rank correlation between the race index (UGT1A1
   step-2 Vmax/Km ÷ MRP2 BMG-export Vmax/Km) and the bile BMG share is −0.9985 across all 55
   paired runs; a single-ratio fit gives R² = 0.999, residual SD 0.36 points, and both fitted
   exponents are 1 within error. It reduces to the textbook two-pathway competition formula,
   reproduced emergently from a flow-coupled spatial simulation — worth stating in the paper as an
   analytical result. The Gilbert's coefficient is the healthy one scaled by 0.30 with no
   refitting (1.066 × 0.30 = 0.32 against a fitted 0.334).
4. **The clinical frame.** The decision this model can inform is the genotype-stratified bilirubin
   stopping rule: distinguishing benign transporter/enzyme inhibition from hepatocellular injury
   under Hy's law. The discriminating readout is bile composition, which §2 shows is tightly
   constrained; the zonal readout is the one no well-mixed model can produce at all. The headline
   number: **at 30% UGT1A1 inhibition, 98% of 2×ULN threshold crossings come from the 10.9% of
   subjects who are \*28/\*28** (86% at 50% inhibition). The drug-caused fold-rise is nearly
   identical across genotypes — 1.8× to 2.0× at 50% inhibition — so what differs is the baseline.

### Convergence study (14 December 2026, latest commit)

`tools/convergence/` runs selected design points at a smaller SBML coupling interval (`FreqSBML`
1 s and 2 s against the production 5 s) **without touching any pre-registered file** — the wrapper
patches only the per-run work copy, and redirects output to `E:\CC3D_convergence` because `C:` had
under 1% free on 14 Dec. The master folder, the model hash and every sweep result are untouched.
Points: healthy 10, 21, 40 and Gilbert's 41. **Results not yet collated into this repository.**

---

## 3. What is wrong with it

Ordered by how much it blocks everything else.

### 3.1 The conjugate ledger leaks (blocking)

`hep_cb_balance_pct` is not a per-run failure. It is a smooth, strictly one-sided bias that scales
with MRP3 turnover: median error rises 0.06 → 0.11 → 0.20 → 0.52 → 2.21% across quintiles of
`Vmax_MRP3/Km_MRP3`, ρ = +0.84 healthy and +0.89 Gilbert's, and **every error is positive**. The
8 discarded runs are simply the ones whose tail crossed the 5% validity limit; every run in the top
quintile carries the same bias. The validity rule was deleting the fast-MRP3 corner rather than
fixing it — and that is exactly the region that matters most for the atazanavir case, since MRP3
is the dominant driver of systemic conjugated bilirubin.

**Cause.** The SBML `BMG_Reuptake` / `BDG_Reuptake` reactions credit the hepatocyte with conjugate
returning from plasma; the steppable then tries to remove that mass from the adjacent serum cells
and can only supply part of it (`reup_realized_frac` ≈ 0.555 in the matched reproduction, ≈ 0.18 in
the session-4 run). The shortfall is measured as `_cum_cb_return_failed` and then dropped — it
never enters `_hep_in` or `_hep_out`. Leak at `BilirubinLobuleSteppables.py:4261–4291`, with the
booking at 4958–4963.

**Fix.** Cap reuptake *before* the SBML step so the mass is never created: scale
`Vmax_Reuptake_BMG/BDG` by the fraction serum could supply on the previous step, with damping
(`REUP_DAMP = 0.2`) on the realised fraction. Code and insertion points in
`tools/mrp3_fix/PATCH_NOTES.md`. The damping is **not optional** — undamped, the loop is a lagged
negative feedback with unit gain and oscillates in a period-2 limit cycle between realised
fractions of 0.000 and 1.000.

**Why nothing simpler works.** No post-hoc correction can conserve mass, because by the time it
runs the SBML has already created it. Booking the shortfall as removed asserts a removal that never
happened and overshoots into a negative tail (variants A and C: −8.9% worst case). Clawing back
from the ligandin-bound pools barely helps (B: 15.2%), because the unbound pools are usually large
enough. Sub-stepping the coupling interval with a depletable serum pool loses on both accuracy and
cost (10 sub-steps is still 7.5% off at 14× the cost; the damped cap is 0.4% at 1×). A
multiplicative update lands on the right total but the wrong intracellular trajectory.

**Not verified — be careful how this is written up.** The reproduction is a libRoadRunner
single-hepatocyte harness, not the model: it matches on sign, scaling, magnitude and roughly the
failure rate, which is strong circumstantial evidence but not proof. The leak has never been
observed directly in CompuCell3D. **The patch has never been executed** — `_reup_realized_frac`,
`_VMAX_REUP_BMG0` and `REUP_DAMP` do not exist in the code yet; the insertion points were inferred
by reading the file. The lobule has 3,158 hepatocytes with shared serum neighbours, where per-cell
damping may behave differently, and serum supply was a fixed cap in the reproduction. The residual
is ~0.2–0.4%, not zero — do not describe the fix as exact.

**Verification protocol.** (1) Re-run the failed design points — 4, 22, 55, 56, 60 per the
follow-up; 3, 21, 54, 55, 59 per the interim analysis, so confirm the list against
`cc3d_lhs_results.csv` before running — and check `hep_cb_balance_pct` falls below 0.1% and loses
its correlation with turnover. (2) Confirm `serum_ucb_mean` and `bmg_frac_inst_pct` move by less
than seed noise (0.6%) on a run that was already passing. (3) Re-run the full batch and check the
discard count falls to zero.

### 3.2 The Gilbert's arm cannot reproduce patient variation

The sweep gives 18.9–20.8 µM across all 55 valid sets, a CV of 2.3%. This is arithmetic, not a
modelling failure: the three parameters that drive patient-to-patient variation —
`GilbertsUGTFraction` (0.30), `BilirubinProductionRate` (263 mg/day) and `FuAlbumin` (0.0011) —
are all held fixed, and serum UCB is strongly buffered against everything the sweep does vary.

Sweeping them turns a 1.1-fold range into 3.7-fold (UGT1A1 activity alone 3.2-fold, production
1.8-fold). A prior fitted to both clinical anchors at once — `GilbertsUGTFraction` lognormal,
median 0.229, GSD 1.62; `BilirubinProductionRate` normal at CV 18% — reproduces 75% penetrance
against ~67% observed, a diagnosed-cohort mean of 32.5 µM against 31.7–37.8, and a diagnosed SD of
14.3 against up to 13.3. **The implication is that the current 0.30 is too high**: landing on the
clinical cohort mean needs UGT1A1 at about 17–23% of normal.

There is also a **selection-bias problem in the comparison itself**. The 17–42 µM target is
conditioned on diagnosis; the model is not. Population-genetic penetrance figures describe all
\*28/\*28 homozygotes unselected, while clinical cohorts describe people selected on having
elevated bilirubin. Applying the same diagnostic filter to the model output before comparing is a
one-line change and a defensible methods paragraph.

### 3.3 The bile priors are sampled in the wrong coordinates

Four kinetic parameters are sampled independently (ranges 5.4× to 13.7×) and their uncertainties
multiply, giving the race index a 117-fold span — 0.54 to 63 — against a clinical target that pins
it to 3.84–6.86, a 1.8-fold window. Hence 14 of 57 sets land in it. Sampling the race index
directly (lognormal, median 5.13, GSD 1.19) plus one nuisance parameter for overall conjugation
speed lifts usable prior volume from 25% to 92% of draws for the healthy band and 38% to 97% for
Gilbert's, recovering the four original constants afterwards so nothing mechanistic is lost.

Reframe the reporting with it: "the bile composition target constrains one kinetic ratio to within
a factor of 1.8, out of a prior spanning two orders of magnitude" is a calibration result;
"14 of 57 sets passed" reads as a failure rate for the same information.

### 3.4 Serum conjugate speciation under load (open since V12)

Healthy and Gilbert's serum speciation are in range, but the model over-produces serum diconjugate
as bilirubin load rises — the haemolysis serum diester share is 0.818 against 0.36 ± 0.22.
Intracellular di/mono ratios spread far more across arms than the serum data allow, so no single
linear efflux setting fits every arm. V12's saturable MRP3 on the di branch moves the right way but
has not closed the gap. Crigler-Najjar is the hardest test: Muraca found no detectable diester in
CN patients while the model produces it.

### 3.5 Structural: the intracellular conjugate split

The healthy intracellular BMG share tops out at 86.6% across the whole sweep (design point 9)
against a measured value above 90%. **No parameter set reaches it**, so this is structural, not a
parameter problem — which is itself a reportable result, and it was a pre-registered aim of the
sweep to establish it. The intracellular mono/di balance is inverted relative to physiology, and
the MRP3 corrections compensate for that rather than fix it. Open question: fix it upstream at UGT
step 2, or report it as a limitation. Note that it correlates |ρ| ≤ 0.25 with every target, so the
serum and bile results hold regardless of it.

### 3.6 Smaller issues and conflicts to disclose, not tune away

- **Key MRP3 kinetics are unmeasured.** No human MRP3 kinetics exist for bilirubin glucuronides
  (Lee 2004 is qualitative). Both constants began as placeholders, so any serum speciation result
  rests on identified, not measured, values and must be presented as a sensitivity range.
- **39 of the 107 workbook parameters marked "Fitted" still lack a named target.**
- **`FuAlbumin` is unreconciled**: 0.0011 in the workbook against 0.0015 in the steppable
  (Weisiger 2001 vs the other source). It is fixed in the sweep, so the value must be settled.
- **Conjugate recirculation is gated off** (`CBRecirculation = 0`). Physiologically motivated —
  lobules are in parallel — but the conjugate ledger has not been rederived for a Dirichlet
  conjugate boundary; enabling it took `cb_balance_pct` from 0.7% to −18.8% because inlet mass is
  booked once to `_cum_cb_portal_in` and again to `_cum_cb_washout` on the next step. Do it after
  §3.1, which may change how much conjugate is available to recirculate.
- **OATP1B3's effect on serum bilirubin is non-monotone** in four outputs; PRCC assumes
  monotonicity, so check the scatter before quoting −0.72 / −0.78.
- **One interaction was found post hoc** (MRP3 Vmax × Km on the healthy bile UCB share, +0.87 at
  low Km against +0.38) and must be labelled exploratory.
- **The two bile BMG targets are one constraint, not two** (ρ 0.999).
- **Four amendments dated 7 Nov 2026** — conjugate warm start, systemic BMG mass-balance fix,
  model-code hashing in the run and analysis scripts — must be reported as deviations.
- **Reported measured-vs-modelled conflicts**: Rotor (`rotor_implied_fold` 1.2), Lengyel BEI 62.5%
  against the model's 51.4% reflux, Gilbert's bile BMG ~52% against Fevery's 48.6 ± 9.8%. Report
  as-is; none was tuned to.
- **Species caution**: Lengyel/Jemnitz 2005 and Mesa 1997 sinusoidal/serum BDG:BMG ratios are
  *rat* (~0.55–0.6); human is ~1.0–1.2. Do not import the rat value.
- **Cosmetic**: the analysis log labels the target table "projected steady state" but shows
  last-window scores, as pre-registered (`lhs_cc3d_analyze.py`, around line 893).

---

## 4. What runs where

**Workstation.** Connor's Windows PC, reached through the linked-computer tools. The `Simulation`
folder holds the model, the `lhs_*` scripts, all results and Bilirubin Studio. Staging and
committing files works; the device shell has failed with "Workspace unavailable", and File Explorer
is click-only under computer use, so `.bat` files are launched by hand. Python:
`C:\CompuCell3D\miniforge3\envs\cc3d_env\python.exe`. `C:` was under 1% free on 14 Dec (3.67 GB of
475 GB) while `E:` is nearly empty.

**Bilirubin Studio** (`studio/`) is a local web app on `http://127.0.0.1:47821` that queues and
runs the sweep four points at a time, applies the validity and stop rules, and drives
`lhs_cc3d_analyze.py`. Drive it from a browser with `javascript_tool`: read the token from the
served page (`TOKEN = "..."`) and send it as `X-Studio-Token`; `GET /api/plan` returns queue and
stop-rule state; `POST /api/plan/action` takes `{act: 'start_b1' | 'start_b2' | 'check_stop'}`.
`start_b1`/`start_b2` also requeue runs that stopped when the PC went down. The packaged `.exe` is
not tracked — rebuild from source with `Build Studio.bat`.

**CPU pinning.** `tools/cpu_pinner.py` plus `Start CPU pinning.bat` give each concurrent run its
own block of physical cores (8 P-cores with hyper-threading, 8 E-cores) and raise it to Windows
**High** priority — never Realtime, which can starve Windows. It must be started by double-clicking
the `.bat`; last seen running 13 Nov, and the High-priority version has not yet run. Task Manager's
CPU column shows usage, not core assignment — check `cpu_pinner_log.txt`.

**Outages.** The PC went down overnight four or more times during batch 1–2. Requeue with
`start_b2` each time. Sleep should be set to Never and Windows Update paused for the length of a
sweep.

---

## 5. Status of the running work

**Batch 2 of the sweep.** Started 15 Nov 12:27. Last recorded check, 17 Nov ~02:37: 24 of 120 runs
done, 4 running, 92 queued — roughly 38 hours per 24 runs, so about 6 more days if the PC stayed
up. **No status has been recorded since; check Studio's `/api/plan` before assuming anything.**

**The pending decision has probably been overtaken.** The November handover framed it as: if the
model structure will change before the paper, pause batch 2 and rerun all 120 sets on the final
model; otherwise let it finish and run the combined analysis. The December MRP3 finding largely
settles it — the fix changes which runs are valid and batch 2 inherits the same bias, so the
combined analysis should be run **after the fix**, not after batch 2 alone.

**Rating for paper support** (given in chat, batch 1 as it stands): about 6/10 as is; about
7–7.5/10 if the intracellular conjugate gap is stated as a limitation and zonation is presented as
robust in direction under literature-based estimates.

---

## 6. What to do next

**Do first — this gates everything else.**

1. Apply the pre-step reuptake cap (§3.1) and run the verification protocol. Re-run the failed
   design points first, then a passing one to confirm the physics does not move.
2. Re-run the combined analysis after the fix, not after batch 2 alone.

**Then.**

3. A small dedicated variability sweep over `GilbertsUGTFraction` (lognormal, median 0.229,
   GSD 1.62), `BilirubinProductionRate` (CV 18%) and `FuAlbumin`, at a fixed passing kinetic set.
   Compare distributions, not ranges, with the diagnostic filter applied. Cheap, since the kinetics
   are already constrained, and it converts the flattest part of the current results into a result.
4. Reparameterise the bile priors onto the race index (§3.3).
5. Collate the coupling-step convergence results into `results/` and close out §4 of the paper
   outline.
6. Re-fit `Vmax_Reuptake_BMG/BDG` against the *realised* reuptake columns — both were originally
   fitted against the request, so they are likely too high and generate demand serum cannot meet.
7. Flow-motion duty sweep (0.00 / 0.19 / 0.53 / 0.81 / 0.93, each a measured MacPhee value, 0.00
   as the pre-fix control), reporting the six anchors at each. If they hold, the threshold question
   closes permanently.
8. Conjugate recirculation ledger (§3.6), after §3.1.
9. Haemolysis and CN-II validation runs on current code, warm-started from each condition's own
   predicted hepatocyte-to-plasma ratio; CN-II needs a bracket (start 5% above and below, report
   where both converge) because its 1.04 lobule-to-single-cell correction was never measured.
10. Atazanavir matrix — **not before §3.1**, since the drug perturbs exactly the MRP2/MRP3/reuptake
    loop that is currently creating mass. If atazanavir is in paper 1, run the single-cell ceiling
    test first (~1 hour, no PC time): if complete OATP blocking cannot reach ~9×, the uptake split
    must change and a finished sweep would have to be redone.

**In parallel, no compute needed.**

11. Add the competition law and the Gilbert's 0.30 scaling check to the manuscript as an emergent
    analytical result.
12. Draft the clinical section around the stopping-rule decision and the mechanism-signature table.
13. Reproducibility package for Zenodo or the supplement: design file with seeds, pilot and
    replicate assignments, checksums of every model and script file used, per-run results, and the
    pre-registered settings with the date they were fixed.

**Before the clinical claim can be made at all**: a PBPK exposure front-end so "30% inhibition"
becomes a dose; one named decision with a threshold, reported as a probability of crossing it with
ensemble uncertainty; and validation against published genotype-stratified atazanavir
dose-ranging data without refitting. Until those exist the honest framing is "a mechanistic
platform that reproduces the known genotype–drug interaction and generates testable mechanism
signatures", not "a clinical prediction tool".

---

## 7. Deliverables outstanding

Asked for in November and not yet delivered:

1. A concise 5-slide PowerPoint of the important batch 1 results and what they mean for the
   project.
2. A PowerPoint with visuals and values explaining Connor's "Key Conclusions Batch 1" note (he has
   the note; it needs attaching).
3. A neat, concise doc of key conclusions: what is working, what isn't, and what the tests suggest
   should change. **Sections 2, 3 and 6 of this file are that document** — it needs only to be cut
   down and exported.
4. An answer to "what are the real problems with the model revealed by these runs?" — §3.

For the decks: the Dassault template is 10 × 5.625 in, theme colours 005386, 009FDE, FFCD00,
E87722, C8D300, fonts "3ds SemiBold" and Arial Narrow; useful layouts 0 Cover, 22 Graph + text,
26 Graph only, 28 Boxes, 32 Key numbers, 6 Text only; drop the sample slides before adding new
ones. **Branding rule for convention material: no non-Dassault software names** (CompuCell3D,
COPASI, SBML, Studio). Method names — Cellular Potts, Michaelis–Menten, ODEs — are fine. Videos on
slides must fill the whole slide.

Already delivered and held outside this repo: the convention deck
(`Bilirubin_Lobule_Dassault.pptx`), nine full-screen convention videos plus lattice timelapses, and
the CPU pinner. The build scripts were in an earlier session's workspace and are not recoverable;
ask for the deck, the videos or `Dassault.pptx` if they are needed again.

**Blocked:** slides with the manuscript in Drive — the connected Google Drive returns no files;
the manuscript is most likely on Dassault 3DDrive, which needs the desktop app linked. Per-cell
output from a *healthy* run for the third panel of the hexagon figure (only the haemolysis session
wrote `DIAG_percell.csv`).

---

## 8. How to work on this

Lessons that were paid for, from session 4 and since:

- **Instrument before hypothesising.** Inference from renderings and code-reading was wrong four
  times in a row; the per-cell dump was right on the first attempt every time. When a distribution
  looks wrong, add the dump before forming a theory. `sin_cell_diag.csv` (38 columns) is what found
  the exact-zero serum cells after four wrong inferences.
- **Verify what a number means before fitting a parameter to it.** Four separate "physics" defects
  turned out to be mis-scaled or mislabelled diagnostics — `conjugation_frac`, the UCB ledger,
  `v_BMG_reuptake` (request, not realised flux), and the suspected throughput scaling. The
  "futile cycle" chased across several sessions did not exist: every prior comparison was
  request-versus-realised.
- **Fast checks do not predict the spatial model.** Reduced and standalone models have been off by
  2–11 points and have misjudged effect sizes. Only full spatial runs are decisive, and loaded arms
  converge slowly (haemolysis ~2,200 sim-min).
- **Outputs are tightly coupled.** Assumed invariances have failed repeatedly; recheck all arms
  after any change.
- **Be careful editing near the sequential `post_*` bindings in `_couple_sbml`.** Several bugs came
  from there — use-before-definition twice, an indentation-scope error, and one insertion silently
  overwritten by a later edit reusing the same anchor. After any edit, check programmatically that
  every accumulator has exactly one reset and one accumulation, reset precedes accumulate, every
  `post_*` is bound before use, and `bilirubin_diag.csv` header/row parity still holds at 171.
- **Numerical verification on randomised inputs** caught real bugs three times before they reached
  a run. Keep doing it for anything touching mass.
- **Do not edit model files in the Simulation folder while the sweep runs** — each run copies them
  when it starts.
- Three SBML prerequisites must hold before the lobule will couple correctly: the two uptake Vmax
  values are plain constants, not assignment rules; `fu_Albumin = 1.0` in the XML (the albumin
  correction is applied at the coupling boundary, and applying it twice overestimates uptake
  roughly 17-fold); and the named reaction rate IDs are reachable through RoadRunner.

---

## 9. Where everything lives

| What | Where |
|---|---|
| Model, geometry, parameter switches | `model/` |
| Sweep design, runner, analysis, pre-registered plan | `sweep/` |
| Batch 1 outputs, matched run diagnostics, figures | `results/` |
| Equations, provenance, validation targets, literature review, session handoffs | `docs/` |
| MRP3 diagnosis, patch and reproduction scripts | `tools/mrp3_fix/` |
| Convergence study wrappers | `tools/convergence/` |
| Living analysis documents (not frozen here) | `docs/analysis/README.md` |
| Handover with workstation and Studio access detail | [Session Handover](https://claude.ai/artifact/5SY7e4S64Ee1zQqHx4k1bN) |
| Manuscript outline, equation appendix, parameter tiers | [Progress Package V12](https://claude.ai/artifact/QTzJc2Yr66MeZB1VUCeY4U) |
| Full sweep plan with phases and decision rules | [CC3D Sensitivity Sweep Plan](https://claude.ai/artifact/7AgafEAcTYQ9tqNesrozfG) |

Key references behind the targets: Berk et al. 1969 (serum bilirubin and hepatic kinetics), Fevery
et al. 1977/1983 (bile pigment composition), Muraca (serum conjugate), Köller et al. 2021
(population variability), Kamisako 1999 (MRP2), Wolkoff 1978 (ligandin), Dong 2026 (OATP Km and
atazanavir Ki), König 2000 (OATP1B3 zonation), Black & Billing 1969 / Kadakol 2000 (genotype
activity fractions).
