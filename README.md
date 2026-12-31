# Virtual Bilirubin Clearance Model

A spatially resolved, mechanistic model of hepatic bilirubin clearance: single-hepatocyte
kinetics (L1) embedded in a virtual hepatic lobule (L2). Built as the L1/L2 modelling layers
of the Human Liver Virtual Twin under the Dassault Systèmes Living Liver Project.

The model predicts serum bilirubin and its spatial distribution across lobular zones under
healthy, genetic (Gilbert's syndrome, Crigler-Najjar type II) and drug-induced
(atazanavir) conditions.

**Start here: [`docs/PROJECT_STATE.md`](docs/PROJECT_STATE.md)** — the consolidated state of the
project as of 31 December 2026: what is established, what is wrong with it, what runs where, and
what to do next, with every claim marked as measured, reproduced or inferred.

---

## What is here

| Folder | Contents |
|---|---|
| `model/` | The L1 kinetic model (SBML) and the L2 lobule simulation (CompuCell3D) |
| `model/geometry/` | Sinusoid network and hepatocyte seeding inputs, plus the scripts that generate them |
| `sweep/` | Latin-hypercube sensitivity sweep: design, runner, analysis and the pre-registered plan |
| `studio/` | Bilirubin Studio, the application that queues and runs the sweep and enforces the stop rule |
| `results/batch1/` | Outputs of the batch 1 sweep analysis (15 Nov 2026) |
| `results/runs/` | Diagnostics from the matched September 2026 validation runs |
| `results/figures/` | Analysis figures: the lobule in 2D, the MRP3 ledger diagnosis, Gilbert's variability, the bile reparameterisation, clinical stratification |
| `docs/` | Equation reference, provenance notes, validation targets, literature review, session handoffs |
| `tools/` | CPU pinning helper and convenience batch files |
| `tools/mrp3_fix/` | Diagnosis and patch for the conjugate-ledger leak, with the libRoadRunner reproduction scripts |
| `docs/analysis/` | Index of the analysis reports, with headline numbers and known issues |

Generated per-run dumps, `_before_*` working backups and the packaged Bilirubin Studio
executable are deliberately not tracked here; the Studio source is, so the executable
can be rebuilt. See `.gitignore`.

---

## Model structure

**L1 — single hepatocyte** (`model/Bilirubin_Metabolism_V2.xml`, SBML Level 3)

OATP1B1/1B3-mediated uptake → ligandin binding → UGT1A1 two-step conjugation
(UCB → BMG → BDG) → MRP2 export to bile and MRP3 export back to blood.

**L2 — lobule** (`model/BilirubinLobule*.py`, `model/BilirubinLobule.xml`)

A Cellular Potts lobule in CompuCell3D 4.8.0 with 3,158 hepatocytes, each running its own
copy of the L1 model. Sinusoids radiate from the portal triads at the hexagonal periphery
to the central vein. Red blood cell and serum pseudo-cells are advected under a constant
pressure force and deleted on arrival at the central vein, giving a transit time of about
1 s at roughly 200 µm/s. One Monte Carlo step is one second.

Bilirubin exchanges diffusively between blood and hepatocytes across each sinusoid contact
surface; transporter-mediated uptake is a Michaelis–Menten flux at the hepatocyte boundary.

**Zonation.** For a protein with fold ratio R = Vmax(pericentral) / Vmax(periportal):

```
scale_CV = 2R / (1 + R)              # pericentral, zone_frac = 0
scale_PT = 2  / (1 + R)              # periportal,  zone_frac = 1
scale(f) = scale_CV + f × (scale_PT − scale_CV)
```

`scale(0.5) = 1.0` exactly, so the midzone equals the well-stirred calibrated Vmax and the
gradient is mean-preserving. Baseline: UGT1A1 R = 3.0 and OATP1B3 R = 2.0 (both pericentral
enriched); OATP1B1, MRP2 and MRP3 uniform. All five are editable in
`model/pDictBilirubin.csv` without touching code.

**Arms.** Healthy; Gilbert's (UGT1A1 at 30%); Crigler-Najjar type II (5%); haemolysis.
Only UGT1A1 activity changes between the first three — nothing else is refitted.

---

## Running the lobule model

Requires CompuCell3D 4.8.0.

1. Copy the contents of `model/` into a CC3D `Simulation/` folder, with the files in
   `model/geometry/` placed in a `csv_lobule/` subfolder beside them.
2. Open `BilirubinLobule.xml` in the CC3D Player.
3. Diagnostics are written next to the scripts: `bilirubin_diag.csv` (time series),
   `lobule_radial_diag.csv` (zonal profiles), `sin_cell_diag.csv`, `flow_diag.csv`.

Before running, check the three SBML prerequisites in `docs/README_original.md`: the two
uptake Vmax values must be plain constants rather than assignment rules, `fu_Albumin` must
be 1.0 in the XML (the albumin correction is applied at the coupling boundary, and applying
it twice overestimates uptake roughly 17-fold), and the named reaction rate IDs must be
reachable through RoadRunner.

Perturbations are switches in `model/pDictBilirubin.csv`: `ZonationEnabled`,
`GilbertsEnabled`, `CriglerNajjarType`, `HemolysisEnabled`, `AtazanavirEnabled`.

---

## The sensitivity sweep

A pre-registered Latin-hypercube sweep over about 20 uncertain kinetic and zonation inputs.

- **Design:** 120 parameter sets in 2 batches of 60; each set run as healthy and as
  Gilbert's; 15,000 MCS per run. Priors are in `sweep/lhs_priors.py` and the realised design
  in `sweep/lhs_design.csv`.
- **Scoring:** mean of the last ten 2,000-MCS windows. Bile composition is scored on the
  instantaneous columns, not the cumulative ones.
- **Six validation targets** (`sweep/lhs_config.py`): healthy serum UCB 5.1–8.5 µM; healthy
  bile BMG 12–20%; healthy bile UCB 0.2–3%; healthy systemic conjugated ≤1 µM; Gilbert's
  serum UCB 17–42 µM; Gilbert's bile BMG 30–48%.
- **Validity:** a run is discarded if any mass ledger misses by more than 5%.
- **Sensitivity:** PRCC with Benjamini–Hochberg FDR (q < 0.05) and 1,000 bootstraps. A
  parameter counts as influential only if it is significant *and* its |PRCC| exceeds the
  95th percentile of a no-effect dummy parameter's |PRCC|.
- **Stop rule:** classification stability ≥ 0.90 and 95% CI half-width ≤ 0.15 where
  |PRCC| ≥ 0.3, capped at two batches.

Run it with `sweep/lhs.bat`, or step through design → run → analyse with
`lhs_cc3d_design.py`, `lhs_cc3d_run.py` and `lhs_cc3d_analyze.py`.

---

## Batch 1 results in brief

From `results/batch1/` (analysis of 15 Nov 2026). Batch 2 was running when this repository
was created; these numbers are interim and should be replaced by the combined 120-set
analysis.

- **112 of 120 runs valid**, all settled, seed noise under 0.6% of the sweep spread. The
  8 discarded runs all failed the hepatocyte conjugate balance and all sit in the fast-MRP3
  corner of the input space.
- **Serum unconjugated bilirubin is in range in every valid run**: 6.0–7.7 µM healthy,
  18.9–20.8 µM Gilbert's. Gilbert's is 2.7–3.2× healthy in every set.
- **12 of 55 sets pass all six targets.** The bile monoglucuronide share is the binding
  constraint, and the healthy and Gilbert's bile targets move together (ρ 0.999), so they
  act as one check rather than two.
- **Clear mechanistic drivers.** OATP1B1 sets serum bilirubin (PRCC −0.995) but the level
  is strongly buffered. Bile composition is a race between UGT1A1 step 2 and MRP2 export of
  monoglucuronide. MRP3 sets conjugated bilirubin in blood (+0.89). The dummy parameter is
  never flagged.
- **Zonation holds in direction**: conjugate is higher pericentrally in 56 of 57 healthy
  sets (median PV/PP 1.55), but the size of the gradient is loosely constrained.
- **The stop rule was not met**, mostly on precision for the zonal outputs, and is unlikely
  to be met after batch 2.

Known limitations to carry into any write-up: the healthy intracellular monoglucuronide
share tops out at 86.6% against a measured value above 90%; OATP1B3's effect on serum
bilirubin is not monotone in four outputs; one MRP3 Vmax × Km interaction was found post
hoc and is exploratory; four amendments dated 7 Nov 2026 are recorded in the plan and must
be reported as deviations.

---

## Known issues

Three things to resolve before the final combined analysis. All three are
documented in `docs/analysis/README.md`, with the first in full detail in
`tools/mrp3_fix/PATCH_NOTES.md`.

1. **The conjugate ledger leaks.** `hep_cb_balance_pct` is a one-sided bias that
   scales with MRP3 turnover, not a per-run failure. It comes from clawing back
   unmet serum reuptake after the SBML step has already credited it. Capping the
   reuptake before the step closes the ledger exactly. This changes which runs
   are valid, so apply it before re-running the analysis.
2. **The Gilbert's arm cannot vary.** `GilbertsUGTFraction`, `BilirubinProductionRate`
   and `FuAlbumin` are all fixed, and serum bilirubin is buffered against
   everything the sweep does vary.
3. **The bile priors are sampled independently.** Four kinetic parameters whose
   ratio is what matters, giving a 117-fold spread in a quantity the clinical
   target pins to within a factor of 1.8.

## Provenance

All 120 sweep runs used the same model code (hash `e699cee1168d`). The pre-registered plan,
its amendments and the stop-rule evaluation are recorded in `results/batch1/cc3d_lhs_plan.json`
and `results/batch1/analysis_log.txt`.

Key references for the validation targets are listed in
`docs/Bilirubin_Validation_Targets_2026.docx`; the principal sources are Berk et al. 1969
(serum bilirubin and hepatic kinetics), Fevery et al. 1977/1983 (bile pigment composition)
and Köller et al. 2021 (population variability).
