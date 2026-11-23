# Model

## L1 — single hepatocyte

`Bilirubin_Metabolism_V2.xml` is the SBML Level 3 kinetic model built in COPASI: OATP1B1 and
OATP1B3 uptake, ligandin binding, UGT1A1 conjugation in two steps (UCB → BMG → BDG), MRP2
export into bile and MRP3 export back into blood. One copy runs inside every hepatocyte of
the lobule, stepped through RoadRunner.

Three things must hold before the lobule model will couple to it correctly:

- `Vmax_Uptake_1B1` and `Vmax_Uptake_1B3` are plain constant parameters, not assignment
  rules, so each can be set independently per cell for 1B1 vs 1B3 zonation.
- `fu_Albumin = 1.0` in the XML. The albumin correction is applied at the coupling boundary
  in the steppable; applying it in both places overestimates uptake roughly 17-fold.
- The reaction rate IDs `Hepatic_Uptake_1B1`, `Hepatic_Uptake_1B3`, `MRP3_Sinusoidal_Efflux`,
  `MRP2_Bile_Secretion` and `MRP2_Bile_BMG` are reachable through the RoadRunner dictionary;
  `_couple_sbml()` integrates them trapezoidally.

## L2 — lobule

| File | Role |
|---|---|
| `BilirubinLobule.xml` | CC3D configuration; this is the file to open in the Player |
| `BilirubinLobule.py` | Main script, auto-loaded by CC3D |
| `BilirubinLobuleSteppables.py` | All three steppables: construction, hepatocyte seeding, transport |
| `SinusoidSteppables.py` | Standalone sinusoid-only variant, used for flow development |
| `pDictBilirubin.csv` | Every tunable parameter and perturbation switch |
| `pDictLiverXeno.csv` | Parameter set for the earlier xenobiotic lobule work |

The steppables run in registration order. `LobuleSinusoidConstruction` loads the geometry
CSVs, solves Kirchhoff flow, paints sinusoid, central vein, portal triad and wall voxels,
and builds the conveyor. `LobuleHepatocyteConstruction` seeds hepatocytes and assigns each
a `zone_frac` from 0 at the central vein to 1 at the portal edge. `BilirubinTransport` runs
every MCS: attach SBML, apply zonation and perturbations, advect blood cells, diffuse
bilirubin across contact surfaces, couple the fluxes and write diagnostics.

## `geometry/`

Inputs that define the lobule: the sinusoid network (`loc-`, `adj-`, `inlet-`,
`outlet-lobule-rings-seed-12.csv`), hepatocyte seeding (`hep_fill.csv`, `cell.csv`) and the
per-cell zonation assignment (`zonation_map.csv`, written at runtime and kept here as the
reference copy). `gen_pinto_network.py` and `gen_hep_seeds.py` regenerate the network and
the seeds.

When running in CC3D these belong in a `csv_lobule/` folder beside the scripts.

> **Missing file:** `adj-lobule-rings-seed-12.csv` (12 MB, the sinusoid adjacency matrix)
> could not be transferred when this repository was created and must be copied in by hand
> from the working folder, or regenerated with `gen_pinto_network.py`.
