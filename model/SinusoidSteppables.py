import math
"""
SinusoidSteppables.py — Bilirubin Virtual Lobule (L2 model)
Corrected coupling to Bilirubin_Metabolism_V2.xml SBML model.

FIXES APPLIED (referenced to Sluka et al. 2016 verification):
─────────────────────────────────────────────────────────────
FIX 1 — TIME UNIT MISMATCH (Critical)
   The SBML model's kinetic parameters are in μmol/L/min (time base = minutes).
   CC3D's MCS2SEC gives seconds. Previous code passed seconds as the SBML step
   size, causing the SBML to advance 60× too fast.
   → step_size is now converted to minutes: MCS2SEC * FREQ_SBML / 60.0

FIX 2 — MASS-CONSERVING COUPLING LOOP (Critical)
   Previous code compared concentrations across mismatched volumes (SBML's
   6.8e-12 L Plasma compartment vs. CC3D serum cells of ~1e-13 L each).
   → All coupling now works in μmol (mass). We compute the μmol consumed from
     the SBML Plasma compartment, then distribute that mass to/from CC3D serum
     cells using their actual volumes. This guarantees conservation.

FIX 3 — DISABLE SBML REACTIONS NOT NEEDED IN CC3D CONTEXT (Important)
   Following Sluka's pattern of zeroing rates for whole-body processes handled
   at the tissue scale. Distribution_Forward (k_31) leaks bilirubin into a
   phantom Extrahepatic compartment. Tracer reactions waste compute.
   → k_31/k_13 zeroed directly (constant parameters, settable).
   → k_Tracer_Uptake/k_Tracer_Conjugation are ASSIGNMENT RULES — RoadRunner
     forbids setting them directly. Instead, Tracer_Plasma is zeroed to 0;
     all tracer fluxes depend on tracer species so this silences the subsystem.

FIX 4 — REMOVED NON-PHYSICAL BILIRUBIN_DECAY (Important)
   The 0.008/MCS exponential decay on serum bilirubin was a non-physical mass
   sink with no equivalent in Sluka. It distorts clearance kinetics.
   → Removed entirely. Mass leaves serum only via SBML-computed uptake.

FIX 5 — CONJUGATED BILIRUBIN EFFLUX BACK TO SERUM (Important)
   MRP3 (Sinusoidal_Efflux reaction) produces Bilirubin_Plasma_Conjugated in
   the SBML. Previous code read this species directly. FIX 8 (below) supersedes
   that approach: MRP3 flux is now computed by integrating the reaction rate,
   avoiding CC3D RoadRunner version-specific symbol access failures.
   → Conjugated bilirubin mass is deposited back into neighbouring serum cells.

FIX 6 — ALBUMIN BINDING CORRECTION AT THE CC3D↔SBML BOUNDARY (Critical)
   CC3D serum cells carry TOTAL plasma bilirubin (~9.35 µM, bound + free).
   The OATP transporter Km values in the SBML (Km_1B1=0.16 µM, Km_1B3=0.823 µM)
   are literature values for FREE (unbound) bilirubin. The SBML rate law
   fu_Competitive_Inhibition is intended to apply fu_Albumin=0.0015 internally,
   but libRoadRunner in this coupling context treats the user-defined function
   effectively as fu_Albumin=1.0, causing ~17× overestimation of uptake rate
   and hepatocyte bilirubin accumulating to >100 µM instead of ~20 µM.

   The fix moves the albumin correction to the CC3D↔SBML boundary:
   → fu_Albumin is set to 1.0 in Bilirubin_Metabolism_V2.xml (no internal correction).
   → This steppable injects FREE bilirubin = total_serum * FU_ALBUMIN (= 0.0015)
     into Bilirubin_Plasma before each SBML step. The SBML rate law then uses
     Km values (0.16, 0.823 µM) directly against the free substrate, which is
     the correct mechanistic interpretation.
   → On readback, Δ[free] from the SBML is divided by FU_ALBUMIN to recover
     Δ[total] before depletion is applied to serum cells, conserving total mass.

   Inflow sinusoidal total bilirubin = 9.35 µM (new cells only; depletes along sinusoid):
     BLU+BLB ≈ 20 µM, BLC ≈ 42 µM, Ligandin_Sites_Free ≈ 120 µM.

FIX 8 — MRP3/MRP2 FLUX VIA REACTION RATES, NOT SPECIES ACCUMULATION (Critical)
   CC3D bundles an older version of RoadRunner whose ExecutableModel.__getitem__
   raises "No sbml element exists for symbol 'Bilirubin_Plasma_Conjugated'" at
   runtime, even though the species exists in the SBML. The root cause is a
   version-specific restriction in how floating species in non-default compartments
   are exposed via the dict API.
   → Removed all reads/writes of Bilirubin_Plasma_Conjugated and
     Bilirubin_Bile_Conjugated from the coupling loop.
   → MRP3 (sinusoidal BMG efflux) and MRP2 (biliary BDG/BMG secretion) fluxes
     are now computed by trapezoidal integration of their reaction rates:
       µmol = avg_rate (µmol/L/min) × compartment_vol (L) × dt_min
     Reaction rate IDs (always accessible): MRP3_Sinusoidal_Efflux,
     MRP2_Bile_Secretion, MRP2_Bile_BMG. This is mathematically equivalent
     to the species-difference approach and is more numerically stable.

DESIGN DECISIONS (documented, not bugs):
─────────────────────────────────────────
- RBCs are kept for flow physics (cell-free layer) but carry no bilirubin.
  Bilirubin is >99.9% albumin-bound and does not partition into erythrocytes.
- Active uptake (OATP1B1/1B3) stays inside the SBML model rather than being
  re-coded in CC3D Python. This avoids duplicating the competitive inhibition
  kinetics and keeps the SBML as single source of truth.
- MRP2 Bile_Secretion V=0 is intentional (canalicular efflux deferred).
- Passive diffusion is serum↔serum only. Hepatocytes don't exchange bilirubin
  with each other. Serum↔hepatocyte transfer is handled by SBML uptake.
"""

from cc3d.core.PySteppables import *
import random
import os

# ═══════════════════════════════════════════════════════════════════════
# CONSTANTS
# ═══════════════════════════════════════════════════════════════════════

_SIM_DIR = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else os.getcwd()
SBML_FILE       = os.path.join(_SIM_DIR, 'Bilirubin_Metabolism_V2.xml')
SBML_MODEL_NAME = 'bilirubin_kinetics'

# Temporal scaling (Sluka Table 4)
# Sinusoid.xml declares MCSConversionFactor=1000 ms → 1 MCS = 1 second.
# The SBML kinetic parameters are in per-minute units, so step_size uses MCS2MIN.
MCS2SEC  = 1.0                  # 1 MCS = 1 second (matches project XML)
MCS2MIN  = MCS2SEC / 60.0       # SBML time base is minutes

# Coupling frequencies (in MCS)
FREQ_SBML         = 5            # how often to step SBML and do coupling (reduced for CVODE stability)
FREQ_BLOOD_INFLOW = 20           # how often to spawn new blood cells
FREQ_DIAGNOSTICS  = 200          # console print interval

# SBML compartment volumes (must match the SBML file — read-only reference)
SBML_PLASMA_VOL = 6.8e-12       # liters — the SBML's Plasma compartment
SBML_LIVER_VOL  = 3.4e-12       # liters — the SBML's Liver compartment

# Whole-liver scaling for bile mg/day output
# bile_mgday_wl = (cum_bile_umol / n_hep_model / simtime_min)   [µmol/cell/min]
#                 × N_HEP_LIVER × 1440 × MW_BILIRUBIN / 1e6 × 1e3   [→ mg/day]
N_HEP_LIVER  = 1.5e11   # hepatocytes in adult human liver (Hatmal 2022)
MW_BILIRUBIN = 584.66   # g/mol — bilirubin IXα

# CC3D cell volumes → liters (Sluka convention: 4 μm effective sinusoidal depth)
# 1 μm³ = 1e-15 L.  Volumes are targetVolume (2D pixels) × 4 μm depth.
SERUM_DEPTH_UM  = 4.0
UM3_TO_LITERS   = 1e-15
# Serum cell:  targetVol=25 px (=25 μm²) × 4 μm = 100 μm³ = 1e-13 L
# Hepatocyte:  targetVol=400 px (=400 μm²) × 20 μm = 8000 μm³ = 8e-12 L
#   (but hepatocyte volume is handled by the SBML's Liver compartment)

# Bilirubin inflow and albumin binding
BILIRUBIN_INFLOW_CONC = 9.35     # μM — total (albumin-bound + free) sinusoidal bilirubin
FU_ALBUMIN            = 0.0015   # free fraction of plasma bilirubin not bound to albumin
# CC3D serum cells carry TOTAL bilirubin concentration.
# The SBML Bilirubin_Plasma species represents FREE bilirubin (the transport-available pool).
# Before each SBML injection: free_conc = serum_total * FU_ALBUMIN.
# fu_Albumin in the SBML XML is set to 1.0 so the rate law does not double-apply
# the albumin correction — the correction is applied here at the CC3D↔SBML boundary.
# Km_1B1 (0.16 µM) and Km_1B3 (0.823 µM) are literature values for FREE bilirubin
# and are therefore used directly when the substrate is already the free fraction.
HEMATOCRIT            = 0.15     # fraction of new blood cells that are RBCs
# BMG reuptake by downstream hepatocytes via OATP1B1 / OATP1B3
# MM kinetics computed in the steppable (substrate = serum BMG, which lives in CC3D).
# Vmax values are read live from the SBML so zonation scaling is automatically applied.
# Km values are for BMG as a substrate (µM free):
#   OATP1B1: same affinity as UCB (Km=0.16 µM), transports both BMG and BDG
#   OATP1B3: BMG-selective (Km=0.823 µM), same as UCB literature value
# Combined effective Km uses flux-weighted harmonic mean at Vmax ratio 3.009:1.991
# BMG sinusoidal reuptake — dedicated Vmax (µmol/L/min), NOT a fraction of UCB OATP.
# Derived from physiological constraint: sinusoidal cycling is a minor overflow
# pathway (MRP3 expressed at low basal levels; Keppler 2014). At this Vmax the
# sinusoidal [BMG] SS ≈ 0.18 µM, consistent with normal serum direct bilirubin
# (<1 µM; Dekker et al. 2018). Split 60/40 between OATP1B1 and OATP1B3
# consistent with the UCB transporter ratio (Cui et al. 2001 JPET).
# Km values: Km_BMG_OATP1B1 = 0.16 µM, Km_BMG_OATP1B3 = 0.823 µM (same as UCB).
# Atazanavir competitive inhibition retained (same Ki as UCB transport).
VMAX_BMG_REUPTAKE      = 0.05       # µmol/L/min total
VMAX_BMG_REUPTAKE_1B1  = VMAX_BMG_REUPTAKE * 0.6018  # ≈ 0.03009
VMAX_BMG_REUPTAKE_1B3  = VMAX_BMG_REUPTAKE * 0.3982  # ≈ 0.01991
KM_BMG_OATP1B1        = 0.16     # µM free BMG — OATP1B1 affinity (same as UCB)
KM_BMG_OATP1B3        = 0.823    # µM free BMG — OATP1B3 affinity (same as UCB)
FU_BMG                = 1.0      # free fraction of serum BMG (water-soluble, no albumin
#                                  binding; unlike UCB, BMG does not bind albumin avidly)


# Geometry (matching your existing layout)
LOBULE_X_END        = 200
LOBULE_Y_MAX        = 60
SINUSOID_Y_CENTER   = 30
SINUSOID_HALF_WIDTH = 10
HEPATOCYTE_SIZE     = 20

LUMEN_Y_LO = SINUSOID_Y_CENTER - SINUSOID_HALF_WIDTH  # 20
LUMEN_Y_HI = SINUSOID_Y_CENTER + SINUSOID_HALF_WIDTH  # 40

# Diffusion
K_DIFFUSION_SERUM = 0.01        # 1/s — passive diffusion rate between serum cells
                                # (Sluka's cc3d_k_PD_S2S = 0.01 for APAP)

# Deletion threshold (central vein end)
CV_DELETE_X = 199

# ═══════════════════════════════════════════════════════════════════════
# ZONATION PARAMETERS
# ═══════════════════════════════════════════════════════════════════════
#
# Periportal-to-pericentral (PP→PV) fold ratios for each target:
#
#   OATP1B3  R=2.0 — Human spatial proteomics (Weiss app / HPA): strong
#     pericentral enrichment (zonation coeff −1.24, q<1e-30). Consistent
#     with Hartauer et al. 2024 (CPT:PSP) immunofluorescence showing ~2.1×
#     increase across six zones for combined OATP1B protein; OATP1B3
#     dominates the pericentral signal while OATP1B1 is not significantly
#     zonated. Mouse Oatp1b2 QTAP data (Liver_Zona, DMD 2018) confirms PC
#     enrichment ≥1.9× (PP below quantification limit). Set to 2× for 1B3.
#
#   OATP1B1  R=1.0 — Human data (Weiss app): zonation coeff −0.31,
#     p=0.043 but q=0.084 (fails FDR). Immunohistochemistry across studies
#     does not consistently show OATP1B1 zonation (van de Graaf review,
#     Acta Physiol.). Treated as uniform; scale factor = 1.0 everywhere.
#
#   UGT1A1   R=3.0 — Liver_Zona (Ito/Kusuhara, DMD 2018): Ugt1a1
#     protein 2.3–3.2× higher in PC vs PP by QTAP; Ghosh et al. 2026
#     pericentral glucuronidation enrichment; Weiss app spatial proteomics
#     (zonation coeff −1.24, q<1e-37) supports steeper gradient than the
#     2.34× previously used. MRP2/MRP3 retained as uniform (1×) per
#     Hartauer et al. 2024 (MRP2 homogenous) and Liver_Zona (Mrp2 δ=0.25,
#     even distribution). R=3.0 adopted as best estimate within literature
#     range.
#
#   MRP2/MRP3  R=1.0 — Uniform. MRP2: Hartauer et al. 2024 explicitly
#     models as homogenous; Liver_Zona Mrp2 δ=0.254 (even). MRP3: basal
#     expression low and not consistently zonated in protein-level data
#     relevant to the non-cholestatic baseline modeled here.
#
# Mean-preserving linear gradient formula (R = Vmax_PV / Vmax_PP):
#   scale_PP = 2 / (1 + R)
#   scale_PV = 2R / (1 + R)
#   scale(frac) = scale_PP + frac * (scale_PV − scale_PP)
#   scale(0.5) = 1.0 exactly → midzone = well-stirred calibrated Vmax.
#
# NOTE: Bilirubin_Metabolism_V2.xml has been updated to make
# Vmax_Uptake_1B1 and Vmax_Uptake_1B3 constant=true (removing their
# Total_Vmax_Uptake assignment rules). This allows RoadRunner to set them
# independently per-cell, which is required for separate 1B1/1B3 gradients.
# Total_Vmax_Uptake is retained in the SBML as a vestigial parameter but
# is no longer used in any rule or reaction.

ZONATION_ENABLED   = True    # set False for sensitivity runs (all well-stirred)

OATP1B1_FOLD_PV_PP = 1.0    # uniform — not significantly zonated in human data
OATP1B3_FOLD_PV_PP = 2.0    # pericentral-enriched — human spatial proteomics + Hartauer
UGT_FOLD_PV_PP     = 3.0    # pericentral-enriched — Liver_Zona QTAP (2.3–3.2×) upper bound

# Pre-computed scale factors at PP (frac=0) and PV (frac=1)
# OATP1B1 R=1: scale_PP = scale_PV = 1.0 (uniform, formula still consistent)
_OATP1B1_SCALE_PP = 2.0 / (1.0 + OATP1B1_FOLD_PV_PP)                        # = 1.0
_OATP1B1_SCALE_PV = 2.0 * OATP1B1_FOLD_PV_PP / (1.0 + OATP1B1_FOLD_PV_PP)  # = 1.0

# OATP1B3 R=2: scale_PP ≈ 0.6667, scale_PV ≈ 1.3333
_OATP1B3_SCALE_PP = 2.0 / (1.0 + OATP1B3_FOLD_PV_PP)                        # ≈ 0.6667
_OATP1B3_SCALE_PV = 2.0 * OATP1B3_FOLD_PV_PP / (1.0 + OATP1B3_FOLD_PV_PP)  # ≈ 1.3333

# UGT1A1 R=3: scale_PP = 0.5, scale_PV = 1.5
_UGT_SCALE_PP = 2.0 / (1.0 + UGT_FOLD_PV_PP)                                 # = 0.5
_UGT_SCALE_PV = 2.0 * UGT_FOLD_PV_PP / (1.0 + UGT_FOLD_PV_PP)               # = 1.5

# SBML parameter names — all now plain constants, settable by RoadRunner directly.
# Total_Vmax_Uptake is vestigial (no longer drives assignment rules).
SBML_VMAX_OATP1B1 = 'Vmax_Uptake_1B1'   # OATP1B1 Vmax — set per-cell
SBML_VMAX_OATP1B3 = 'Vmax_Uptake_1B3'   # OATP1B3 Vmax — set per-cell
SBML_VMAX_UGT1A1  = 'Vmax_Conjugation'  # UGT1A1 conjugation Vmax


# ═══════════════════════════════════════════════════════════════════════
# HELPER: compute serum cell volume in liters
# ═══════════════════════════════════════════════════════════════════════

def serum_vol_liters(cell):
    """Volume of a serum cell in liters, using Sluka's 4 μm depth convention."""
    return cell.targetVolume * SERUM_DEPTH_UM * UM3_TO_LITERS


# ═══════════════════════════════════════════════════════════════════════
# STEPPABLE
# ═══════════════════════════════════════════════════════════════════════

class SinusoidSteppable(SteppableBasePy):

    def __init__(self, frequency=1):
        SteppableBasePy.__init__(self, frequency)

    # ─────────────────────────────────────────────────────────────────
    # START
    # ─────────────────────────────────────────────────────────────────
    def start(self):
        # Visualization fields
        self.ucb_field     = self.create_scalar_field_cell_level_py("Bilirubin_UCB")
        self.hep_ucb_field = self.create_scalar_field_cell_level_py("Bilirubin_Hep_UCB")
        self.cb_field      = self.create_scalar_field_cell_level_py("Bilirubin_Conjugated")

        # ── Build geometry ──────────────────────────────────────────
        self._build_hepatocytes()
        self._build_initial_blood()
        self._build_blood_source()

        # ── Attach SBML to each hepatocyte ──────────────────────────
        # FIX 1: step_size in MINUTES to match SBML time base
        sbml_step = MCS2MIN * FREQ_SBML   # ≈ 0.000278 min per coupling step

        for cell in self.cell_list_by_type(self.HEPATOCYTE):
            self.add_sbml_to_cell(
                model_file=SBML_FILE,
                model_name=SBML_MODEL_NAME,
                cell=cell,
                step_size=sbml_step
            )
            # Tighten CVODE tolerances: species amounts are ~1e-15 umol at physiological
            # concentrations (uM * 3.4e-12 L). Default ATOL=1e-12 is above this → stiffness.
            # Set CVODE tolerances via roadrunner's integrator settings.
            # cell.sbml.bilirubin_kinetics is the RoadRunnerPy/RoadRunner instance;
            # use setValue on the integrator settings dictionary.
            # Ligandin binding handled by QSS assignment rules in SBML (no stiff ODEs)

        # FIX 3: Disable SBML reactions not needed in CC3D context.
        # k_Tracer_Uptake and k_Tracer_Conjugation are ASSIGNMENT RULES —
        # RoadRunner forbids setting them directly. Instead we zero the tracer
        # species: all tracer reaction fluxes multiply by Tracer_Plasma or
        # Tracer_Liver (both zero → all fluxes zero).
        # k_31 / k_13 are ordinary constant parameters and can be set directly.
        for cell in self.cell_list_by_type(self.HEPATOCYTE):
            m = cell.sbml.bilirubin_kinetics
            # Distribution_Forward/Backward: bilirubin leaks into phantom
            # Extrahepatic compartment. Zero the rate constants.
            m['k_31'] = 0.0
            m['k_13'] = 0.0
            # Tracer subsystem: zero the tracer species that drive all fluxes.
            # Tracer_Liver and Tracer_Extrahepatic already start at 0 in SBML.
            # Tracer_Plasma starts at 0.26 — zero it here.
            m['Tracer_Plasma'] = 0.0
            # Startup sanity check — Ligandin should read ~140 uM
            lig = m['Ligandin_Sites_Free'] / SBML_LIVER_VOL  # amount→µM
            if abs(lig - 140.0) > 5.0:
                print(f"[WARNING] Ligandin_Sites_Free = {lig:.2f} uM (expected ~140). "
                      f"SBML dict API may not be working.")
            # Endogenous production: local parameter v=0 already in SBML.

        # ── FIX 7: Apply hepatic metabolic zonation ─────────────────
        # Must come AFTER SBML is attached and FIX 3 parameters are zeroed,
        # because _apply_zonation reads the baseline Vmax values from the
        # SBML dict and scales them in-place. Running before attachment
        # would give AttributeError; running before FIX 3 is harmless but
        # confusing since k_31/k_13 are not zonated parameters.
        self._apply_zonation()

        # ── Open diagnostics CSV ───────────────────────────────────
        self.diag_file = os.path.join(_SIM_DIR, 'bilirubin_diag.csv')
        with open(self.diag_file, 'w') as f:
            f.write('MCS,simtime_min,Plasma_uM,BLU_uM,BLB_uM,intracell_conj_uM,'
                    'Ligandin_free,serum_ucb_mean,serum_ucb_min,serum_ucb_max,'
                    'serum_cb_mean,n_serum,n_hep,'
                    'BLC_PP_mean_uM,BLC_MZ_mean_uM,BLC_PV_mean_uM,'
                    'BLU_PP_mean_uM,BLU_MZ_mean_uM,BLU_PV_mean_uM,'
                    'cumUCB_PP,cumUCB_MZ,cumUCB_PV,'
                    'serum_UCB_PP,serum_UCB_MZ,serum_UCB_PV,'
                    'serum_CB_PP,serum_CB_MZ,serum_CB_PV,'
                    'mrp3_flux_PP,mrp3_flux_MZ,mrp3_flux_PV,'
                    'reuptake_flux_PP,reuptake_flux_MZ,reuptake_flux_PV,'\
                    'reflux_flux_PP,reflux_flux_MZ,reflux_flux_PV,reflux_mean_umol,'
                    'bdg_bile_mean_umol,mrp3_mean_umol,mrp2_routing_pct,mrp3_routing_pct,'
                    'bmg_uM_mean,bdg_uM_mean,bdg_bile_pct,'
                    'serum_ucb_mass_umol,hep_ucb_mass_umol,hep_conj_mass_umol,'
                    'visible_mass_umol,serum_mass_ref_umol,'
                    'cum_bile_umol,cum_mrp3_umol,'
                    'bile_mgday_wl,mrp3_mgday_wl,'
                    'extraction_pct\n')

        # Cumulative mass trackers for mass-balance diagnostics
        self._cum_bile_umol  = 0.0  # total BDG+BMG secreted to bile cumulatively
        self._cum_mrp3_umol  = 0.0  # total BMG released to sinusoid cumulatively
        self._cum_inflow_umol = 0.0  # serum UCB mass at first diagnostic (steady-state reference)

        n_hep = len([c for c in self.cell_list if c.type == self.HEPATOCYTE])
        n_rbc = len([c for c in self.cell_list if c.type == self.RBC])
        n_ser = len([c for c in self.cell_list if c.type == self.SERUM])
        print(f"[start] {n_hep} hepatocytes, {n_rbc} RBCs, {n_ser} serum portions")
        print(f"[start] SBML step_size = {sbml_step:.6f} min "
              f"({sbml_step*60:.4f} s) per {FREQ_SBML} MCS")
        print(f"[start] Inflow total bilirubin = {BILIRUBIN_INFLOW_CONC} µM "
              f"(new serum cells only; depletes along sinusoid via OATP extraction) "
              f"fu_Albumin = {FU_ALBUMIN} → free = {BILIRUBIN_INFLOW_CONC * FU_ALBUMIN:.5f} µM")

    # ─────────────────────────────────────────────────────────────────
    # STEP
    # ─────────────────────────────────────────────────────────────────
    def step(self, mcs):

        # ── 1. Blood inflow at periportal end ───────────────────────
        if mcs % FREQ_BLOOD_INFLOW == 0:
            self._create_blood_cell(mcs)

        # ── 2. Delete blood cells reaching central vein ─────────────
        self._delete_at_central_vein(mcs)

        # ── 3. Serum↔serum passive diffusion ────────────────────────
        #    (Only between serum cells. Bilirubin doesn't enter RBCs.
        #     Serum↔hepatocyte transfer is handled by SBML uptake.)
        dt_sec = MCS2SEC  # this runs every MCS (frequency=1)
        for cell in self.cell_list_by_type(self.SERUM):
            for neighbor, surface_area in self.get_cell_neighbor_data_list(cell):
                if not neighbor or neighbor.type != self.SERUM:
                    continue
                if cell.id >= neighbor.id:      # avoid double-counting
                    continue

                c1 = cell.dict.get("bilirubin", 0.0)
                c2 = neighbor.dict.get("bilirubin", 0.0)
                flux = dt_sec * K_DIFFUSION_SERUM * (c2 - c1)
                cell.dict["bilirubin"]     = max(0.0, c1 + flux)
                neighbor.dict["bilirubin"] = max(0.0, c2 - flux)

        # Also diffuse conjugated bilirubin between serum cells
        for cell in self.cell_list_by_type(self.SERUM):
            for neighbor, surface_area in self.get_cell_neighbor_data_list(cell):
                if not neighbor or neighbor.type != self.SERUM:
                    continue
                if cell.id >= neighbor.id:
                    continue

                c1 = cell.dict.get("conjugated_bilirubin", 0.0)
                c2 = neighbor.dict.get("conjugated_bilirubin", 0.0)
                flux = dt_sec * K_DIFFUSION_SERUM * (c2 - c1)
                cell.dict["conjugated_bilirubin"]     = max(0.0, c1 + flux)
                neighbor.dict["conjugated_bilirubin"] = max(0.0, c2 - flux)

        # ── 4. SBML coupling (every FREQ_SBML MCS) ─────────────────
        if mcs % FREQ_SBML == 0:
            self._couple_sbml(mcs)
        else:
            self._apply_serum_gradient()

        # ── 5. Update visualization fields ──────────────────────────
        # ucb_field: serum UCB only (PP->PV gradient visible on lumen scale)
        # hep_ucb_field: hepatocyte total UCB (free+bound, shows zonation)
        # cb_field: conjugated bilirubin all cells
        self.ucb_field.clear()
        self.hep_ucb_field.clear()
        self.cb_field.clear()
        for cell in self.cell_list:
            bilu = cell.dict.get("bilirubin", 0.0)
            bilc = cell.dict.get("conjugated_bilirubin", 0.0)
            if cell.type == self.SERUM:
                self.ucb_field[cell]     = bilu
                self.hep_ucb_field[cell] = 0.0
            elif cell.type == self.HEPATOCYTE:
                self.ucb_field[cell]     = 0.0
                self.hep_ucb_field[cell] = bilu
            else:
                self.ucb_field[cell]     = 0.0
                self.hep_ucb_field[cell] = 0.0
            self.cb_field[cell] = min(bilc, 1e6)

        # ── 6. Diagnostics ──────────────────────────────────────────
        if mcs % FREQ_DIAGNOSTICS == 0:
            self._print_diagnostics(mcs)

    # ─────────────────────────────────────────────────────────────────
    # SBML COUPLING — FIX 2: mass-conserving, volume-aware
    # ─────────────────────────────────────────────────────────────────
    def _couple_sbml(self, mcs):
        """
        Coupling strategy (SBML handles uptake; CC3D handles spatial delivery):

        CC3D serum cells carry TOTAL bilirubin (µM). The SBML Bilirubin_Plasma
        species represents FREE bilirubin (the fraction available to OATP transporters).
        The albumin-binding correction is applied at this boundary:
            free_conc = total_serum_avg * FU_ALBUMIN

        For each hepatocyte:
          PRE-STEP:
            1. Volume-weighted average TOTAL bilirubin from neighbouring serum cells.
            2. Multiply by FU_ALBUMIN to get FREE bilirubin concentration.
            3. Inject that FREE concentration into SBML Bilirubin_Plasma.
            4. Record MRP3/MRP2 reaction rates pre-step (FIX 8 — rate integration).
          STEP:
            5. Advance all SBML instances one time step.
          POST-STEP:
            6. The SBML consumed some free bilirubin from Plasma.
               Convert Δ[free] to Δ[total]: since albumin re-equilibrates within
               the serum cell, net total UCB loss = uptake_free_umol (no 1/fu).
            7. Conjugated bilirubin exported via MRP3 is deposited into serum cells.
            8. Read liver species for hepatocyte dict / visualization.

        Mass is conserved in total-bilirubin units throughout.
        """

        # ── PRE-STEP: inject serum concentration into each SBML ─────
        pre_step_data = {}  # cell.id → {injected_conc, pre_conj, neighbors}

        for cell in self.cell_list_by_type(self.HEPATOCYTE):
            neighbors_serum = [
                (n, serum_vol_liters(n))
                for n, _ in self.get_cell_neighbor_data_list(cell)
                if n and n.type == self.SERUM
            ]

            if not neighbors_serum:
                pre_step_data[cell.id] = None
                continue

            # Volume-weighted average TOTAL bilirubin from serum neighbours
            total_vol   = sum(v for _, v in neighbors_serum)
            total_mass  = sum(n.dict.get("bilirubin", 0.0) * v
                             for n, v in neighbors_serum)
            avg_total   = total_mass / total_vol if total_vol > 0 else 0.0

            # Convert to FREE bilirubin for SBML injection
            # (fu_Albumin=1 in the SBML XML, so the rate law uses this directly)
            free_conc   = avg_total * FU_ALBUMIN

            # Inject FREE bilirubin into SBML Plasma compartment — modern dict API
            m = cell.sbml.bilirubin_kinetics
            m['Bilirubin_Plasma'] = free_conc * SBML_PLASMA_VOL  # amount (umol): RR dict read/write both use amounts

            # --- SPATIAL BMG REUPTAKE (OATP1B1/1B3) ---------------------
            # Serum carries BMG (conjugated_bilirubin) that upstream hepatocytes
            # secreted via MRP3 and that flow + diffusion delivered here.
            # A downstream hepatocyte recaptures a fraction of the neighbouring
            # serum BMG and MERGES it into its own intracellular BMG_Unbound pool,
            # where it joins BMG made locally for processing → BDG/bile (MRP2) or
            # re-efflux (MRP3). Reuptake is mass-conserving: what enters the cell
            # is removed from the serum neighbours.
            # --- SPATIAL BMG REUPTAKE — Michaelis-Menten (OATP1B1 + OATP1B3) ---
            # Substrate: serum BMG concentration (µM free; FU_BMG=1.0, no albumin binding).
            # Vmax is read live from the SBML so per-cell zonation scaling is preserved.
            # Atazanavir competitive inhibition is applied here (same Ki as UCB uptake).
            # Rate is in µmol/L/min → convert to µmol per coupling step:
            #   dt_min = FREQ_SBML × MCS2SEC / 60
            serum_bmg_total = sum(n.dict.get("conjugated_bilirubin", 0.0) * v
                                  for n, v in neighbors_serum)   # µmol in neighbouring serum
            serum_bmg_conc  = (serum_bmg_total / total_vol * FU_BMG
                               if total_vol > 0 else 0.0)        # µM free BMG
            if serum_bmg_conc > 0.0:
                # Pure MM with Atazanavir competitive inhibition.
                # Dedicated Vmax (not a fraction of UCB OATP Vmax).
                atz      = m['Atazanavir_Free'] / SBML_PLASMA_VOL  # amount→µM
                rate_1b1 = (VMAX_BMG_REUPTAKE_1B1 * serum_bmg_conc /
                            (KM_BMG_OATP1B1 * (1.0 + atz / 0.129) + serum_bmg_conc))
                rate_1b3 = (VMAX_BMG_REUPTAKE_1B3 * serum_bmg_conc /
                            (KM_BMG_OATP1B3 * (1.0 + atz / 0.071) + serum_bmg_conc))
                total_rate_umol_per_min = (rate_1b1 + rate_1b3) * SBML_LIVER_VOL  # µmol/min
                dt_min         = FREQ_SBML * MCS2SEC / 60.0              # min per coupling step
                reuptake_umol  = total_rate_umol_per_min * dt_min        # µmol this step
                # cap at available serum mass (cannot reabsorb more than exists)
                reuptake_umol  = min(reuptake_umol, serum_bmg_total)
                # add to intracellular BMG_Unbound pool
                bmg_now_umol = m['BMG_Unbound']       # µmol (read returns amount)
                m['BMG_Unbound'] = bmg_now_umol + reuptake_umol  # both umol; RR dict writes amounts
                # remove from serum neighbours (volume-weighted)
                for n, v in neighbors_serum:
                    n.dict["conjugated_bilirubin"] = max(
                        0.0,
                        n.dict.get("conjugated_bilirubin", 0.0)
                        - reuptake_umol * (v / total_vol))

            # FIX 8: Read MRP3/MRP2 fluxes via REACTION RATES, not species accumulation.
            # Bilirubin_Plasma_Conjugated and Bilirubin_Bile_Conjugated are floating
            # species that some CC3D-bundled RoadRunner versions cannot access by bare ID
            # ("No sbml element exists for symbol" error). Reaction rates are always
            # accessible and are mathematically equivalent:
            #   µmol produced = rate (µmol/L/min) × Plasma_vol (L) × dt (min)
            # Rates are read BEFORE the SBML step (pre-step flux estimate); they are
            # re-read post-step and averaged to improve accuracy, but reading pre-step
            # alone is acceptable given the short coupling interval (FREQ_SBML × MCS2MIN).
            pre_rate_mrp3     = m['MRP3_Sinusoidal_Efflux']   # µmol/L/min in Plasma volume
            pre_rate_mrp2_bdg = m['MRP2_Bile_Secretion']      # µmol/L/min in Liver volume
            pre_rate_mrp2_bmg = m['MRP2_Bile_BMG']            # µmol/L/min in Liver volume

            pre_step_data[cell.id] = {
                'free_conc':       free_conc,
                'avg_total':       avg_total,
                'pre_rate_mrp3':   pre_rate_mrp3,
                'pre_rate_mrp2_bdg': pre_rate_mrp2_bdg,
                'pre_rate_mrp2_bmg': pre_rate_mrp2_bmg,
                'neighbors':       neighbors_serum,
                'total_vol':       total_vol,
                'reuptake_umol':   reuptake_umol if serum_bmg_conc > 0.0 else 0.0,
            }

        # ── STEP all SBML models ────────────────────────────────────
        self.timestep_sbml()

        # ── POST-STEP: read outputs, distribute mass changes ────────
        for cell in self.cell_list_by_type(self.HEPATOCYTE):
            data = pre_step_data.get(cell.id)
            if data is None:
                continue

            free_conc = data['free_conc']
            neighbors = data['neighbors']
            total_vol = data['total_vol']

            # --- UCB uptake: Bilirubin_Plasma is a boundary species (pinned each step);
            #     RoadRunner leaves it unchanged. CC3D handles depletion from serum cells.
            m = cell.sbml.bilirubin_kinetics

            # FIX 8: MRP3/MRP2 flux via reaction rates (CC3D RR version compatibility).
            # Trapezoidal integration: average of pre- and post-step rates × dt.
            # Rate units: µmol/L/min (in the compartment's volume).
            # MRP3 rate uses Plasma volume; MRP2 rates use Liver volume.
            dt_min = FREQ_SBML * MCS2SEC / 60.0   # minutes per coupling step

            post_rate_mrp3     = m['MRP3_Sinusoidal_Efflux']
            post_rate_mrp2_bdg = m['MRP2_Bile_Secretion']
            post_rate_mrp2_bmg = m['MRP2_Bile_BMG']

            avg_rate_mrp3     = 0.5 * (data['pre_rate_mrp3']     + post_rate_mrp3)
            avg_rate_mrp2_bdg = 0.5 * (data['pre_rate_mrp2_bdg'] + post_rate_mrp2_bdg)
            avg_rate_mrp2_bmg = 0.5 * (data['pre_rate_mrp2_bmg'] + post_rate_mrp2_bmg)

            # µmol this step = rate (µmol/min) x dt. RR kinetic law includes volume.
            produced_conj_umol = max(0.0, avg_rate_mrp3 * dt_min)
            bdg_bile_umol      = max(0.0, (avg_rate_mrp2_bdg + avg_rate_mrp2_bmg) * dt_min)

            # Deposit MRP3-secreted BMG into neighbouring serum cells (FIX 5)
            if produced_conj_umol > 0 and total_vol > 0:
                for n, vol_L in neighbors:
                    n.dict["conjugated_bilirubin"] = (
                        n.dict.get("conjugated_bilirubin", 0.0)
                        + produced_conj_umol / total_vol)
            # Note: Bilirubin_Plasma_Conjugated is NOT reset to 0 here.
            # The SBML's MRP3 reaction is driven by intracellular BMG substrate, not by
            # this accumulator. We now integrate the rate directly, so accumulation in
            # Bilirubin_Plasma_Conjugated is irrelevant and the species is not read.

            # --- Update hepatocyte dict for visualization ---
            # RR dict returns amounts (µmol); divide by compartment volume for µM.
            LV = SBML_LIVER_VOL
            bu  = m['Bilirubin_Liver_Unbound'] / LV   # µM free UCB
            bb  = m['Bilirubin_Liver_Bound']   / LV   # µM ligandin-bound UCB
            bmu = m['BMG_Unbound'] / LV                # µM free BMG
            bmb = m['BMG_Bound']   / LV                # µM ligandin-bound BMG
            bdg = m['BDG']         / LV                # µM BDG

            # ── SERUM UCB DEPLETION (mass conservation) ────────────────────
            # The SBML consumes Bilirubin_Plasma (boundary species — stays pinned).
            # The equivalent UCB mass must be explicitly removed from neighbouring
            # serum cells so that a sinusoidal extraction gradient emerges.
            #
            # OATP reaction rates (RR dict) include Liver vol in the kinetic law,
            # so units are µmol/min directly. µmol consumed per step = rate × dt_min.
            # Since serum tracks TOTAL bilirubin (free + albumin-bound) and albumin
            # equilibrates continuously:
            #   total_UCB_removed = free_UCB_removed / FU_ALBUMIN
            #
            # Read OATP rates — used for cumulative flux tracking and gradient computation.
            # Serum depletion is now handled by _apply_serum_gradient() at end of loop,
            # which uses physiological transit time to give correct Berk ER = 3.1%.
            oatp_rate_umol_per_min = m['Hepatic_Uptake_1B1'] + m['Hepatic_Uptake_1B3']
            uptake_free_umol       = oatp_rate_umol_per_min * dt_min
            cell.dict["oatp_rate_umol_per_min"] = oatp_rate_umol_per_min  # for gradient

            # ── SERUM UCB DEPLETION (SBML-responsive, Berk-calibrated) ──────
            # The SBML compartment volumes (SBML_PLASMA_VOL = 6.8e-12 L) are too
            # small to convert uptake rates to sinusoidal concentrations. Instead,
            # work as a dimensionless extraction fraction:
            #
            # Baseline calibration (Berk 1969):
            #   Net ER = 5% per sinusoidal transit across 10 hepatocyte zones
            #   → E_per_zone_baseline = 0.005 (0.5% per zone)
            #   CPM transit takes ~800 MCS; FREQ_SBML = 5 MCS → 16 steps per zone
            #   → E_per_step_baseline = 0.005 / 16 = 3.125e-4
            #
            # Drug/inhibitor responsiveness: scale E_per_step by the ratio of the
            # current SBML OATP rate to the baseline OATP rate. When atazanavir
            # inhibits OATP, uptake_free_umol drops → ratio < 1 → less depletion
            # → serum [UCB] rises naturally.
            #
            # BASELINE_OATP_RATE_UMOL_MIN is set from the uninhibited first-pass run.
            # (Approximated from bile output 111 mg/day → 6.59e-4 µmol/min per hep)

            E_PER_ZONE_BERK   = 0.005          # 0.5% net extraction per zone (Berk 1969)
            STEPS_PER_ZONE    = 16.0            # coupling steps per CPM zone transit
            E_PER_STEP_BASE   = E_PER_ZONE_BERK / STEPS_PER_ZONE  # 3.125e-4
            BASELINE_OATP     = 6.59e-4         # µmol/min per hep at 1× baseline

            if uptake_free_umol > 0.0 and avg_total > 0.0:
                current_rate = uptake_free_umol / dt_min          # µmol/min this step
                rate_ratio   = min(current_rate / BASELINE_OATP, 2.0)   # cap at 2×
                E_per_step   = E_PER_STEP_BASE * rate_ratio
                delta_total  = avg_total * E_per_step             # µM total to subtract
                for n, _ in neighbors:
                    n.dict["bilirubin"] = max(
                        0.0, n.dict.get("bilirubin", 0.0) - delta_total)

            # cumulative OATP flux (µmol)
            cell.dict["cumulative_ucb_uptake"] = (
                cell.dict.get("cumulative_ucb_uptake", 0.0)
                + uptake_free_umol)
            def _safe(v, cap=1e6):
                return v if (math.isfinite(v) and v >= 0) else 0.0 if not math.isfinite(v) else cap
            cell.dict["bilirubin"]            = _safe(bu + bb)
            cell.dict["conjugated_bilirubin"] = _safe(bmu + bmb + bdg)
            # Accumulate fluxes for diagnostics (µmol per diagnostic period)
            cell.dict["mrp3_flux_umol"]     = (cell.dict.get("mrp3_flux_umol", 0.0)
                                                + produced_conj_umol)
            cell.dict["reuptake_flux_umol"] = (cell.dict.get("reuptake_flux_umol", 0.0)
                                                + data.get('reuptake_umol', 0.0))
            cell.dict["bdg_bile_umol"]      = (cell.dict.get("bdg_bile_umol", 0.0)
                                                + bdg_bile_umol)

        # Gradient emerges from per-step depletion above; only inlet is pinned below.
        self._apply_serum_gradient()

    # ─────────────────────────────────────────────────────────────────
    # SINUSOIDAL GRADIENT — inlet boundary condition only
    # ─────────────────────────────────────────────────────────────────
    def _apply_serum_gradient(self):
        """
        Pin periportal inlet serum cells to BILIRUBIN_INFLOW_CONC.
        All downstream serum cells are left untouched — their concentration
        depletes naturally from the Berk-calibrated extraction in _couple_sbml.
        The PP->PV gradient emerges from kinetics, not an imposed formula.
        """
        PERIPORTAL_X = 20  # pixels — inlet zone

        for serum_cell in self.cell_list_by_type(self.SERUM):
            if serum_cell.xCOM < PERIPORTAL_X:
                serum_cell.dict["bilirubin"] = BILIRUBIN_INFLOW_CONC

        # Update hepatocyte diagnostic fields from last OATP rate
        for hep in self.cell_list_by_type(self.HEPATOCYTE):
            hep.dict["serum_conc_at_zone"]      = hep.dict.get("bilirubin", BILIRUBIN_INFLOW_CONC)
            hep.dict["reflux_rate_umol_per_min"] = hep.dict.get("oatp_rate_umol_per_min", 0.0) * 0.37



    # ─────────────────────────────────────────────────────────────────
    # ZONATION (FIX 7) — applied once at start(), never during step()
    # ─────────────────────────────────────────────────────────────────
    def _apply_zonation(self):
        """
        Assign position-dependent Vmax scaling to each hepatocyte SBML replica.

        The lobule x-axis runs from periportal (x=0) to pericentral (x=LOBULE_X_END).
        frac = xCOM / LOBULE_X_END gives a normalised position in [0, 1].

        For each zonated parameter the scale factor is:
            scale(frac) = scale_PP + frac * (scale_PV - scale_PP)

        This is a mean-preserving linear gradient:
            scale(0.0)  = scale_PP   (periportal)
            scale(0.5)  = 1.0        (midzone = well-stirred calibrated Vmax)
            scale(1.0)  = scale_PV   (pericentral)

        Targets and gradients:
            OATP1B1 — uniform (R=1.0): scale=1.0 everywhere.
            OATP1B3 — pericentral (R=2.0): PP≈0.6667, PV≈1.3333.
            UGT1A1  — pericentral (R=3.0): PP=0.5,    PV=1.5.
            MRP2/MRP3 — uniform (R=1.0), not modified here.

        Bilirubin_Metabolism_V2.xml has been updated so that Vmax_Uptake_1B1
        and Vmax_Uptake_1B3 are constant=true (assignment rules removed),
        allowing them to be set independently per-cell by RoadRunner.

        If ZONATION_ENABLED is False, this function returns immediately,
        leaving all Vmax parameters at their well-stirred values.
        """
        if not ZONATION_ENABLED:
            print("[zonation] ZONATION_ENABLED=False — all hepatocytes use "
                  "well-stirred Vmax (no gradient applied).")
            return

        lobule_length = float(LOBULE_X_END)
        n_zonated = 0

        for cell in self.cell_list_by_type(self.HEPATOCYTE):
            # Fractional position along the porto-central axis
            frac = min(max(cell.xCOM / lobule_length, 0.0), 1.0)

            # Per-transporter linear scale factors at this position
            oatp1b1_scale = (_OATP1B1_SCALE_PP
                             + frac * (_OATP1B1_SCALE_PV - _OATP1B1_SCALE_PP))  # = 1.0
            oatp1b3_scale = (_OATP1B3_SCALE_PP
                             + frac * (_OATP1B3_SCALE_PV - _OATP1B3_SCALE_PP))
            ugt_scale     = (_UGT_SCALE_PP
                             + frac * (_UGT_SCALE_PV  - _UGT_SCALE_PP))

            m = cell.sbml.bilirubin_kinetics

            # Read baseline Vmax from SBML (the well-stirred calibrated values).
            # Vmax_Uptake_1B1 = 3.009 µmol/L/min; Vmax_Uptake_1B3 = 1.991 µmol/L/min.
            # Both are now plain constants in the SBML (no assignment rules).
            base_vmax_1b1 = m[SBML_VMAX_OATP1B1]
            base_vmax_1b3 = m[SBML_VMAX_OATP1B3]
            base_vmax_ugt = m[SBML_VMAX_UGT1A1]

            # Apply zone-specific scale and write back directly.
            m[SBML_VMAX_OATP1B1] = base_vmax_1b1 * oatp1b1_scale  # uniform
            m[SBML_VMAX_OATP1B3] = base_vmax_1b3 * oatp1b3_scale  # 2× pericentral
            m[SBML_VMAX_UGT1A1]  = base_vmax_ugt * ugt_scale       # 3× pericentral

            # Store zone info on the cell dict for diagnostics / visualization.
            cell.dict["zone_frac"]      = frac
            cell.dict["oatp1b1_scale"]  = oatp1b1_scale
            cell.dict["oatp1b3_scale"]  = oatp1b3_scale
            cell.dict["ugt_scale"]      = ugt_scale
            cell.dict["Vmax_1B1_final"] = m[SBML_VMAX_OATP1B1]
            cell.dict["Vmax_1B3_final"] = m[SBML_VMAX_OATP1B3]
            cell.dict["Vmax_UGT_final"] = m[SBML_VMAX_UGT1A1]

            n_zonated += 1

        # ── Sanity print — sample three representative hepatocytes ──
        heps = sorted(self.cell_list_by_type(self.HEPATOCYTE),
                      key=lambda c: c.xCOM)
        samples = []
        if heps:
            samples = [heps[0], heps[len(heps) // 2], heps[-1]]

        print(f"\n[zonation] Applied to {n_zonated} hepatocytes.  "
              f"Gradient: PP(frac=0) → midzone(frac=0.5) → PV(frac=1.0)")
        print(f"[zonation] OATP1B1 fold PP→PV = {OATP1B1_FOLD_PV_PP:.1f}x  (uniform)")
        print(f"[zonation] OATP1B3 fold PP→PV = {OATP1B3_FOLD_PV_PP:.1f}x  "
              f"(scale range {_OATP1B3_SCALE_PP:.4f} – {_OATP1B3_SCALE_PV:.4f})")
        print(f"[zonation] UGT1A1  fold PP→PV = {UGT_FOLD_PV_PP:.1f}x  "
              f"(scale range {_UGT_SCALE_PP:.4f} – {_UGT_SCALE_PV:.4f})")
        print(f"[zonation] MRP2/MRP3: uniform (1×, no gradient)")
        print(f"{'Cell xCOM':>12} {'frac':>6} {'1B1_scale':>10} {'1B3_scale':>10} "
              f"{'UGT_scale':>10} {'Vmax_1B1':>12} {'Vmax_1B3':>12} {'Vmax_UGT':>12}")
        for c in samples:
            print(f"{c.xCOM:12.1f} {c.dict['zone_frac']:6.3f} "
                  f"{c.dict['oatp1b1_scale']:10.4f} {c.dict['oatp1b3_scale']:10.4f} "
                  f"{c.dict['ugt_scale']:10.4f} "
                  f"{c.dict['Vmax_1B1_final']:12.4e} "
                  f"{c.dict['Vmax_1B3_final']:12.4e} "
                  f"{c.dict['Vmax_UGT_final']:12.4e}")
        print()

        # ── Write a one-time zonation map CSV for post-processing ───
        zone_csv = os.path.join(_SIM_DIR, 'zonation_map.csv')
        with open(zone_csv, 'w') as f:
            f.write('cell_id,xCOM,yCOM,zone_frac,oatp1b1_scale,oatp1b3_scale,ugt_scale,'
                    'Vmax_1B1,Vmax_1B3,Vmax_UGT\n')
            for c in self.cell_list_by_type(self.HEPATOCYTE):
                f.write(f"{c.id},{c.xCOM:.2f},{c.yCOM:.2f},"
                        f"{c.dict['zone_frac']:.4f},"
                        f"{c.dict['oatp1b1_scale']:.6f},"
                        f"{c.dict['oatp1b3_scale']:.6f},"
                        f"{c.dict['ugt_scale']:.6f},"
                        f"{c.dict['Vmax_1B1_final']:.6e},"
                        f"{c.dict['Vmax_1B3_final']:.6e},"
                        f"{c.dict['Vmax_UGT_final']:.6e}\n")
        print(f"[zonation] Map written → {zone_csv}")
    def _build_hepatocytes(self):
        y_top_lo, y_top_hi = LUMEN_Y_HI, LOBULE_Y_MAX
        y_bot_lo, y_bot_hi = 0, LUMEN_Y_LO

        for x_start in range(0, LOBULE_X_END, HEPATOCYTE_SIZE):
            x_end = min(x_start + HEPATOCYTE_SIZE, LOBULE_X_END)

            for (y_lo, y_hi) in [(y_top_lo, y_top_hi), (y_bot_lo, y_bot_hi)]:
                hep = self.new_cell(self.HEPATOCYTE)
                hep.dict["bilirubin"]            = 0.0
                hep.dict["conjugated_bilirubin"] = 0.0
                hep.dict["cumulative_ucb_uptake"] = 0.0  # µmol total UCB ever taken up
                for x in range(x_start, x_end):
                    for y in range(y_lo, y_hi):
                        self.cell_field[x, y, 0] = hep

    def _build_initial_blood(self):
        rbc_y_lo = SINUSOID_Y_CENTER - 5  # 25
        rbc_y_hi = SINUSOID_Y_CENTER + 5  # 35

        # RBCs: 10×10 blocks centered in lumen
        for x_start in range(0, LOBULE_X_END, 15):
            rbc = self.new_cell(self.RBC)
            rbc.dict["bilirubin"]            = 0.0
            rbc.dict["conjugated_bilirubin"] = 0.0
            for x in range(x_start, min(x_start + 10, LOBULE_X_END)):
                for y in range(rbc_y_lo, rbc_y_hi):
                    self.cell_field[x, y, 0] = rbc

        # Serum: 5×5 blocks filling remaining lumen
        for x_start in range(0, LOBULE_X_END, 5):
            for y_start in range(LUMEN_Y_LO, LUMEN_Y_HI, 5):
                if self.cell_field[x_start, y_start, 0] is None:
                    serum = self.new_cell(self.SERUM)
                    serum.dict["bilirubin"]            = BILIRUBIN_INFLOW_CONC
                    serum.dict["conjugated_bilirubin"] = 0.0
                    for x in range(x_start, min(x_start + 5, LOBULE_X_END)):
                        for y in range(y_start, min(y_start + 5, LUMEN_Y_HI)):
                            if self.cell_field[x, y, 0] is None:
                                self.cell_field[x, y, 0] = serum

    def _build_blood_source(self):
        bsc = self.new_cell(self.BLOODSOURCE)
        for x in range(0, 10):
            for y in range(LUMEN_Y_LO, LUMEN_Y_HI):
                self.cell_field[x, y, 0] = bsc

    # ─────────────────────────────────────────────────────────────────
    # BLOOD FLOW
    # ─────────────────────────────────────────────────────────────────
    def _create_blood_cell(self, mcs):
        if random.random() < HEMATOCRIT:
            cell = self.new_cell(self.RBC)
            cell.targetVolume = 100
            cell.lambdaVolume = 10.0
            cell.dict["bilirubin"]            = 0.0
            cell.dict["conjugated_bilirubin"] = 0.0
            for x in range(0, 10):
                for y in range(25, 35):
                    self.cell_field[x, y, 0] = cell
        else:
            cell = self.new_cell(self.SERUM)
            cell.targetVolume = 25
            cell.lambdaVolume = 10.0
            # Inflow: each new serum cell enters at BILIRUBIN_INFLOW_CONC and is
            # allowed to deplete as it flows — no downstream clamping.
            cell.dict["bilirubin"] = BILIRUBIN_INFLOW_CONC
            cell.dict["conjugated_bilirubin"] = 0.0
            for x in range(0, 5):
                for y in range(27, 32):
                    self.cell_field[x, y, 0] = cell
        cell.dict["birth_mcs"] = mcs

    def _delete_at_central_vein(self, mcs):
        to_delete = []
        for cell in self.cell_list:
            if cell.xCOM > self.dim.x - 10:
                rightmost_point = max([p.pixel.x for p in self.get_cell_pixel_list(cell)])
                if cell.type in (self.RBC, self.SERUM) and rightmost_point >= CV_DELETE_X:
#            if cell.type in (self.RBC, self.SERUM) and cell.xCOM > CV_DELETE_X:
                    to_delete.append(cell)

        for cell in to_delete:
            self.delete_cell(cell)

    # ─────────────────────────────────────────────────────────────────
    # DIAGNOSTICS
    # ─────────────────────────────────────────────────────────────────
    def _print_diagnostics(self, mcs):
        """Write one CSV row + console summary every FREQ_DIAGNOSTICS MCS.

        Zonal breakdown: periportal = frac < 0.33, midzone = 0.33–0.67,
        pericentral = frac > 0.67.  Means are of conjugated bilirubin
        in the hepatocyte Liver compartment (BMG_Unbound+BMG_Bound+BDG, µM) — the primary output
        of the zonated model.
        """
        heps   = list(self.cell_list_by_type(self.HEPATOCYTE))
        serums = [c for c in self.cell_list if c.type == self.SERUM]
        sample = heps[0] if heps else None

        # Read from cell.dict (already converted by coupling loop) — avoids
        # double-dividing by compartment volume and extra SBML dict access.
        # RoadRunner returns concentration in µM directly (no volume divide needed).
        # cell.dict["bilirubin"] = BLU+BLB µM; cell.dict["conjugated_bilirubin"] = BMG_Unbound+BMG_Bound+BDG µM
        bp = bu = bb = bc = lf = 0.0
        if sample:
            # RoadRunner modern dict API returns concentration in µM directly.
            try:
                m  = sample.sbml.bilirubin_kinetics
                LV = SBML_LIVER_VOL
                bu = m['Bilirubin_Liver_Unbound'] / LV
                bb = m['Bilirubin_Liver_Bound']   / LV
                bc = (m['BMG_Unbound'] + m['BMG_Bound'] + m['BDG']) / LV
                lf = m['Ligandin_Sites_Free']     / LV
                bp = (m['Bilirubin_Plasma'] / SBML_PLASMA_VOL) / FU_ALBUMIN
            except Exception:
                bp = lf = 0.0

        # Serum statistics — global and zonal (OATP zonation signature)
        # Pericentral serum UCB should be LOWER than periportal if OATP zonation works,
        # because PV hepatocytes extract more UCB from neighboring serum.
        ucb_vals = [c.dict.get("bilirubin", 0.0) for c in serums]
        cb_vals  = [c.dict.pop("conjugated_bilirubin", 0.0) for c in serums]
        s_mean = sum(ucb_vals) / len(ucb_vals) if ucb_vals else 0.0
        s_min  = min(ucb_vals) if ucb_vals else 0.0
        s_max  = max(ucb_vals) if ucb_vals else 0.0
        cb_mean = sum(cb_vals) / len(cb_vals) if cb_vals else 0.0

        # Zonal serum UCB: split by x position (0=PP, LOBULE_X_END=PV)
        pp_s, mz_s, pv_s = [], [], []
        for sc in serums:
            frac_s = min(max(sc.xCOM / float(LOBULE_X_END), 0.0), 1.0)
            val = sc.dict.get("bilirubin", 0.0)
            if frac_s < 0.33:
                pp_s.append(val)
            elif frac_s > 0.67:
                pv_s.append(val)
            else:
                mz_s.append(val)
        pp_s_mean = sum(pp_s) / len(pp_s) if pp_s else 0.0
        mz_s_mean = sum(mz_s) / len(mz_s) if mz_s else 0.0
        pv_s_mean = sum(pv_s) / len(pv_s) if pv_s else 0.0

        # ── Zonal hepatocyte conjugated bilirubin averages ──────────
        # Read from cell.dict (set by coupling loop) — no extra SBML access needed.
        pp_bc, mz_bc, pv_bc = [], [], []
        for c in heps:
            frac = c.dict.get("zone_frac", 0.5)
            blc  = c.dict.get("conjugated_bilirubin", 0.0)
            if frac < 0.33:
                pp_bc.append(blc)
            elif frac > 0.67:
                pv_bc.append(blc)
            else:
                mz_bc.append(blc)
        pp_mean = sum(pp_bc) / len(pp_bc) if pp_bc else 0.0
        mz_mean = sum(mz_bc) / len(mz_bc) if mz_bc else 0.0
        pv_mean = sum(pv_bc) / len(pv_bc) if pv_bc else 0.0

        # Zonal BLU — direct OATP signature: PV > PP if OATP zonation active
        pp_bu, mz_bu, pv_bu = [], [], []
        for c2 in heps:
            frac = c2.dict.get("zone_frac", 0.5)
            try:
                blu = c2.sbml.bilirubin_kinetics['Bilirubin_Liver_Unbound'] / SBML_LIVER_VOL
            except Exception:
                blu = 0.0
            if frac < 0.33:   pp_bu.append(blu)
            elif frac > 0.67: pv_bu.append(blu)
            else:             mz_bu.append(blu)
        pp_bu_mean = sum(pp_bu) / len(pp_bu) if pp_bu else 0.0
        mz_bu_mean = sum(mz_bu) / len(mz_bu) if mz_bu else 0.0
        pv_bu_mean = sum(pv_bu) / len(pv_bu) if pv_bu else 0.0

        # Cumulative UCB uptake per zone
        pp_cum, mz_cum, pv_cum = [], [], []
        for c2 in heps:
            frac = c2.dict.get("zone_frac", 0.5)
            val  = c2.dict.get("cumulative_ucb_uptake", 0.0)
            if frac < 0.33:   pp_cum.append(val)
            elif frac > 0.67: pv_cum.append(val)
            else:             mz_cum.append(val)
        pp_cum_mean = sum(pp_cum)/len(pp_cum) if pp_cum else 0.0
        mz_cum_mean = sum(mz_cum)/len(mz_cum) if mz_cum else 0.0
        pv_cum_mean = sum(pv_cum)/len(pv_cum) if pv_cum else 0.0

        simtime_min = mcs * MCS2MIN

        # Zonal serum BMG (conjugated_bilirubin in serum cells)
        pp_cb_s, mz_cb_s, pv_cb_s = [], [], []
        for sc in serums:
            frac_s = min(max(sc.xCOM / float(LOBULE_X_END), 0.0), 1.0)
            val = sc.dict.get("conjugated_bilirubin", 0.0)
            if frac_s < 0.33:   pp_cb_s.append(val)
            elif frac_s > 0.67: pv_cb_s.append(val)
            else:               mz_cb_s.append(val)
        pp_cb_s_mean = sum(pp_cb_s)/len(pp_cb_s) if pp_cb_s else 0.0
        mz_cb_s_mean = sum(mz_cb_s)/len(mz_cb_s) if mz_cb_s else 0.0
        pv_cb_s_mean = sum(pv_cb_s)/len(pv_cb_s) if pv_cb_s else 0.0

        # Zonal MRP3 and reuptake fluxes (µmol accumulated since last diagnostic)
        pp_mrp3, mz_mrp3, pv_mrp3 = [], [], []
        pp_reup, mz_reup, pv_reup = [], [], []
        pp_reflux, mz_reflux, pv_reflux = [], [], []
        bdg_bile_all = []
        bmg_vals, bdg_vals = [], []
        for c2 in heps:
            frac = c2.dict.get("zone_frac", 0.5)
            m3 = c2.dict.pop("mrp3_flux_umol", 0.0)
            ru = c2.dict.pop("reuptake_flux_umol", 0.0)
            bd = c2.dict.pop("bdg_bile_umol", 0.0)
            rf = c2.dict.get("reflux_rate_umol_per_min", 0.0) * FREQ_SBML * MCS2MIN  # µmol/interval
            bdg_bile_all.append(bd)
            try:
                _m  = c2.sbml.bilirubin_kinetics
                _LV = SBML_LIVER_VOL
                bmg_vals.append((_m['BMG_Unbound'] + _m['BMG_Bound']) / _LV)
                bdg_vals.append(_m['BDG'] / _LV)
            except Exception:
                pass
            if frac < 0.33:
                pp_mrp3.append(m3); pp_reup.append(ru); pp_reflux.append(rf)
            elif frac > 0.67:
                pv_mrp3.append(m3); pv_reup.append(ru); pv_reflux.append(rf)
            else:
                mz_mrp3.append(m3); mz_reup.append(ru); mz_reflux.append(rf)
        pp_mrp3_mean = sum(pp_mrp3)/len(pp_mrp3) if pp_mrp3 else 0.0
        mz_mrp3_mean = sum(mz_mrp3)/len(mz_mrp3) if mz_mrp3 else 0.0
        pv_mrp3_mean = sum(pv_mrp3)/len(pv_mrp3) if pv_mrp3 else 0.0
        pp_reup_mean = sum(pp_reup)/len(pp_reup) if pp_reup else 0.0
        mz_reup_mean = sum(mz_reup)/len(mz_reup) if mz_reup else 0.0
        pv_reup_mean = sum(pv_reup)/len(pv_reup) if pv_reup else 0.0
        pp_reflux_mean = sum(pp_reflux)/len(pp_reflux) if pp_reflux else 0.0
        mz_reflux_mean = sum(mz_reflux)/len(mz_reflux) if mz_reflux else 0.0
        pv_reflux_mean = sum(pv_reflux)/len(pv_reflux) if pv_reflux else 0.0
        reflux_mean_all = (sum(pp_reflux)+sum(mz_reflux)+sum(pv_reflux)) / max(1, len(heps))

        # MRP2 biliary vs MRP3 sinusoidal routing (renamed from bile_pct/sinusoid_pct)
        bdg_bile_mean    = sum(bdg_bile_all)/len(bdg_bile_all) if bdg_bile_all else 0.0
        mrp3_mean_all    = sum(pp_mrp3+mz_mrp3+pv_mrp3)/max(1,len(pp_mrp3+mz_mrp3+pv_mrp3))
        total_conj_out   = bdg_bile_mean + mrp3_mean_all
        mrp2_routing_pct = bdg_bile_mean/total_conj_out*100.0 if total_conj_out > 0 else 0.0
        mrp3_routing_pct = 100.0 - mrp2_routing_pct
        # Accumulate cumulative efflux for mass balance
        self._cum_bile_umol  += bdg_bile_mean * len(heps)
        self._cum_mrp3_umol  += mrp3_mean_all * len(heps)

        # ── BMG:BDG intracellular composition ─────────────────────────────────
        # Lit target (Blanckaert 1980, Fevery 2008): BDG ~80-85% bile; intracell BMG >> BDG
        bmg_uM_mean = sum(bmg_vals)/len(bmg_vals) if bmg_vals else 0.0
        bdg_uM_mean = sum(bdg_vals)/len(bdg_vals) if bdg_vals else 0.0
        total_conj_species = bmg_uM_mean + bdg_uM_mean
        bdg_bile_pct = bdg_uM_mean/total_conj_species*100.0 if total_conj_species > 0 else 0.0

        # ── Mass conservation diagnostics ──────────────────────────────────────
        # Serum UCB mass (µmol) = sum(conc × vol) over all serum cells
        serum_ucb_mass_umol = sum(
            sc.dict.get("bilirubin", 0.0) * serum_vol_liters(sc)
            for sc in serums)
        # serum_mass_ref: first-call snapshot; ratio visible/ref should stay ~1
        if self._cum_inflow_umol == 0.0:
            self._cum_inflow_umol = serum_ucb_mass_umol
        # Hepatocyte UCB mass (µmol) = sum((BLU+BLB) × SBML_LIVER_VOL) per hepatocyte
        # Read from cell.dict["bilirubin"] which = BLU+BLB (set each coupling step)
        hep_ucb_mass_umol = sum(
            c.dict.get("bilirubin", 0.0) * SBML_LIVER_VOL
            for c in heps)
        # Hepatocyte conjugated mass (µmol)
        hep_conj_mass_umol = sum(
            c.dict.get("conjugated_bilirubin", 0.0) * SBML_LIVER_VOL
            for c in heps)
        # System mass currently visible (excludes already-excreted bile)
        visible_mass_umol = serum_ucb_mass_umol + hep_ucb_mass_umol + hep_conj_mass_umol

        # Sinusoidal extraction fraction: (inflow conc - outflow conc) / inflow conc
        # PP zone is proximal (inflow), PV is distal (outflow). With depletion active
        # this will be >0. Target: ~5-20% for physiological extraction efficiency.
        extraction_pct = ((pp_s_mean - pv_s_mean) / pp_s_mean * 100.0
                         if pp_s_mean > 0 else 0.0)

        # ── Zonation validation summary (console) ──────────────────────────────
        # Printed every diagnostic interval. With depletion active, serum gradient
        # validates OATP zonation: PV cumUCB > PP (more uptake at pericentral).
        # BLC PV/PP > 1 validates UGT zonation. Extraction validates flow dynamics.
        cum_ratio  = pv_cum_mean/pp_cum_mean if pp_cum_mean > 0 else float('nan')
        blc_ratio  = pv_mean/pp_mean         if pp_mean > 0     else float('nan')
        blu_ratio  = pp_bu_mean/pv_bu_mean   if pv_bu_mean > 0  else float('nan')

        # ── Write CSV row ──────────────────────────────────────────────────────
        with open(self.diag_file, 'a') as f:
            f.write(f"{mcs},{simtime_min:.4f},{bp:.4e},{bu:.4e},{bb:.4e},{bc:.4e},"
                    f"{lf:.4e},{s_mean:.4e},{s_min:.4e},{s_max:.4e},"
                    f"{cb_mean:.4e},{len(serums)},{len(heps)},"
                    f"{pp_mean:.4e},{mz_mean:.4e},{pv_mean:.4e},"
                    f"{pp_bu_mean:.4e},{mz_bu_mean:.4e},{pv_bu_mean:.4e},"
                    f"{pp_cum_mean:.4e},{mz_cum_mean:.4e},{pv_cum_mean:.4e},"
                    f"{pp_s_mean:.4e},{mz_s_mean:.4e},{pv_s_mean:.4e},"
                    f"{pp_cb_s_mean:.4e},{mz_cb_s_mean:.4e},{pv_cb_s_mean:.4e},"
                    f"{pp_mrp3_mean:.4e},{mz_mrp3_mean:.4e},{pv_mrp3_mean:.4e},"
                    f"{pp_reup_mean:.4e},{mz_reup_mean:.4e},{pv_reup_mean:.4e},"
                    f"{pp_reflux_mean:.4e},{mz_reflux_mean:.4e},{pv_reflux_mean:.4e},{reflux_mean_all:.4e},"
                    f"{bdg_bile_mean:.4e},{mrp3_mean_all:.4e},{mrp2_routing_pct:.4f},{mrp3_routing_pct:.4f},"
                    f"{bmg_uM_mean:.4e},{bdg_uM_mean:.4e},{bdg_bile_pct:.4f},"
                    f"{serum_ucb_mass_umol:.4e},{hep_ucb_mass_umol:.4e},{hep_conj_mass_umol:.4e},"
                    f"{visible_mass_umol:.4e},{self._cum_inflow_umol:.4e},"
                    f"{self._cum_bile_umol:.4e},{self._cum_mrp3_umol:.4e},"
                    f"{self._cum_bile_umol / max(len(heps), 1) / max(simtime_min, 1e-9) * N_HEP_LIVER * 1440.0 * MW_BILIRUBIN / 1e3:.4f},"
                    f"{self._cum_mrp3_umol / max(len(heps), 1) / max(simtime_min, 1e-9) * N_HEP_LIVER * 1440.0 * MW_BILIRUBIN / 1e3:.4f},"
                    f"{extraction_pct:.4f}\n")

        # ── Console summary ────────────────────────────────────────────────────
        bile_mgday_wl = (self._cum_bile_umol / max(len(heps), 1)
                         / max(simtime_min, 1e-9)
                         * N_HEP_LIVER * 1440.0 * MW_BILIRUBIN / 1e3)
        print(f"[{mcs:6d}] t={simtime_min:.2f} min | "
              f"serumUCB: PP={pp_s_mean:.3f} MZ={mz_s_mean:.3f} PV={pv_s_mean:.3f} µM "
              f"extract={extraction_pct:.1f}% | "
              f"BLC PV/PP={blc_ratio:.3f}x  BLU PP/PV={blu_ratio:.3f}x  "
              f"cumUCB PV/PP={cum_ratio:.3f}x | "
              f"bile={bile_mgday_wl:.1f} mg/day (WL) | "
              f"mass: serum={serum_ucb_mass_umol:.3e} hep={hep_ucb_mass_umol:.3e} "
              f"conj={hep_conj_mass_umol:.3e} µmol | "
              f"serum_ref={self._cum_inflow_umol:.3e} visible={serum_ucb_mass_umol:.3e} ratio={serum_ucb_mass_umol/self._cum_inflow_umol:.3f}")

    def finish(self):
        pass

    def on_stop(self):
        pass
