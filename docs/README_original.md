# Virtual Hepatic Lobule — Bilirubin Clearance Model
## CC3D 4.8.0 — File Placement & Usage Guide

---

### Directory layout

Place everything under one folder (e.g. `BilirubinLobule/`):

```
BilirubinLobule/
├── Simulation/
│   ├── BilirubinLobule.xml              ← open in CC3D Player
│   ├── BilirubinLobule.py               ← CC3D main script (auto-loaded)
│   ├── BilirubinLobuleSteppables.py     ← all three steppable classes
│   ├── pDictBilirubin.csv               ← all tunable parameters
│   ├── Bilirubin_Metabolism_V2.xml      ← copy from project (SBML L1)
│   └── csv_lobule/
│       ├── adj-lobule-rings-seed-12.csv
│       ├── loc-lobule-rings-seed-12.csv
│       ├── inlet-lobule-rings-seed-12.csv
│       └── outlet-lobule-rings-seed-12.csv
├── bilirubin_diag.csv     ← written at runtime (inside Simulation/)
└── zonation_map.csv       ← written at runtime (inside Simulation/)
```

> **Both output CSVs are written into `Simulation/` alongside the scripts.**

---

### SBML prerequisites

Copy `Bilirubin_Metabolism_V2.xml` into `Simulation/`. Before running, verify:

| Requirement | Why |
|---|---|
| `Vmax_Uptake_1B1` and `Vmax_Uptake_1B3` are plain `<Parameter constant="true">` (not assignment rules) | Allows RoadRunner to set them independently per-cell for 1B1 vs 1B3 zonation |
| `fu_Albumin = 1.0` in the XML | Albumin correction (×0.0015) is applied at the CC3D↔SBML boundary in the steppable; applying it twice gives ~17× overestimation of uptake |
| Reaction rate IDs `Hepatic_Uptake_1B1`, `Hepatic_Uptake_1B3`, `MRP3_Sinusoidal_Efflux`, `MRP2_Bile_Secretion`, `MRP2_Bile_BMG` exist and are accessible via the RoadRunner dict | Used in `_couple_sbml()` for trapezoidal flux integration |

---

### CC3D 4.8.0 API — key patterns used throughout

```python
from cc3d.core.PySteppables import *   # 4.8.0 import
from cc3d import CompuCellSetup        # 4.8.0 registration

# Cell creation / iteration
cell = self.new_cell(self.HEP)
for cell in self.cell_list_by_type(self.HEP): ...

# Cell field
self.cell_field[x, y, z] = cell

# Per-cell dict
cell.dict['key'] = value

# Volume / surface (snake_case in 4.8.0)
cell.target_volume  = 1000
cell.target_surface = 400
cell.lambda_volume  = 20.0
cell.lambda_surface = 10.0

# Neighbours
for nb, area in self.get_cell_neighbor_data_list(cell): ...

# SBML
self.add_sbml_to_cell(model_file=..., model_name=...,
                       cell=cell, step_size=...)
self.timestep_sbml()
m = cell.sbml.bilirubin_kinetics   # attribute access by model name
m['ParameterID'] = value           # read/write SBML parameter

# Scalar visualisation field
fld = self.create_scalar_field_cell_level_py("FieldName")
fld[cell] = float_value

# Fetch cell by ID
c = self.fetch_cell_by_id(cid)
```

---

### Three steppables — execution order

CC3D calls `start()` in registration order, then `step(mcs)` each MCS.

| # | Class | When | Role |
|---|---|---|---|
| 1 | `LobuleSinusoidConstruction` | `start()` only | Load CSVs → Kirchhoff flow → paint SIN/CV/PT/WALL → build conveyor |
| 2 | `LobuleHepatocyteConstruction` | `start()` only | Seed HEP cells → assign zone_frac |
| 3 | `BilirubinTransport` | `start()` + every MCS | Attach SBML → zonation → perturbations → advect → diffuse → couple → diagnostics |

---

### Zonation formula

For each protein with fold ratio R = Vmax_pericentral / Vmax_periportal:

```
scale_CV = 2R / (1 + R)     # pericentral (zone_frac = 0)
scale_PT = 2  / (1 + R)     # periportal  (zone_frac = 1)
scale(f) = scale_CV + f × (scale_PT − scale_CV)
```

`scale(0.5) = 1.0` exactly — midzone equals the well-stirred calibrated Vmax.

| Protein | Default R | Direction |
|---|---|---|
| OATP1B1 | 1.0 | Uniform |
| OATP1B3 | 2.0 | Pericentral enriched |
| UGT1A1  | 3.0 | Pericentral enriched |
| MRP2    | 1.0 | Uniform |
| MRP3    | 1.0 | Uniform at baseline |

All five R values are editable in `pDictBilirubin.csv` without touching code.

---

### Perturbation switches (pDictBilirubin.csv)

| Parameter | Default | Effect |
|---|---|---|
| `ZonationEnabled` | 1 | Set 0 for uniform well-stirred sensitivity run |
| `GilbertsEnabled` | 0 | Set 1 to apply UGT1A1 × GilbertsUGTFraction (0.30) |
| `AtazanavirEnabled` | 0 | Set 1 to inject Atazanavir_Free into every SBML replica |

---

### Diagnostic output (`bilirubin_diag.csv`)

| Column | Description |
|---|---|
| `MCS`, `simtime_min` | Time |
| `Plasma_uM` | Mean free UCB injected into SBML Bilirubin_Plasma |
| `BLU_uM`, `BLB_uM`, `BLC_uM` | Mean HEP pools (free, ligandin-bound, conjugated) |
| `Ligandin_free` | Mean free ligandin sites (µM) |
| `serum_ucb_mean/min/max` | SIN UCB statistics |
| `serum_cb_mean` | SIN conjugated bilirubin mean |
| `BLC/BLU_PP/MZ/PV_mean_uM` | Zonal hepatocyte pool means |
| `cumUCB_PP/MZ/PV` | Cumulative hepatocyte conjugated bili per zone |
| `serum_UCB_PP/MZ/PV` | Zonal SIN UCB means |

---

### Validation sequence

1. **Standalone SBML** in COPASI: pin Bilirubin_Plasma = 9.35×0.0015 = 0.014025 µM free.
   Confirm intracellular pools reach physiological steady state (BLU+BLB ~20 µM, BLC ~42 µM).

2. **Single HEP in CC3D**: attach one SBML replica, hold SIN concentration constant,
   verify trajectory matches COPASI. Any divergence = API or time-base error.

3. **Mass conservation**: static tissue, no flow. UCB lost from SIN = UCB gained in HEP.

4. **Full flow**: enable advection. Confirm PP serum ≈ inflow concentration and
   PP→PV gradient emerges in serum and hepatocyte pools.

5. **Zonation**: gradient should produce steeper BLC at PV vs PP.
   Gilbert: elevated serum UCB. Atazanavir: dose-dependent hyperbilirubinemia.
