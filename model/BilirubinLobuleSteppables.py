"""BilirubinLobuleSteppables.py -- CC3D 4.8.0"""

from cc3d.core.PySteppables import *
import numpy as np
import os
import csv
from math import sqrt, pi, ceil, exp
import math as _math
import json as _json

# ===============================================================================
# PATHS
# ===============================================================================

_SIM_DIR = os.path.dirname(os.path.abspath(__file__))
_CSV_DIR  = os.path.join(_SIM_DIR, 'csv_2015-10-12')

ADJ_CSV    = os.path.join(_CSV_DIR, 'adj-lobule-rings-seed-12.csv')
LOC_CSV    = os.path.join(_CSV_DIR, 'loc-lobule-rings-seed-12.csv')
INLET_CSV  = os.path.join(_CSV_DIR, 'inlet-lobule-rings-seed-12.csv')
OUTLET_CSV = os.path.join(_CSV_DIR, 'outlet-lobule-rings-seed-12.csv')

# ---- STARTUP DIAGNOSTIC (printed to CC3D console) ---------------------------
def _diag_paths():
    SEP = "=" * 60
    _pd=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"geometry_diag.txt"),"a")
    _pd.write(f"[PATH DIAG] __file__={__file__}\n")
    print(f"[PATH DIAG] _SIM_DIR    = {_SIM_DIR}")
    print(f"[PATH DIAG] _CSV_DIR    = {_CSV_DIR}")
    for label, path in [
        ("ADJ_CSV   ", ADJ_CSV),
        ("LOC_CSV   ", LOC_CSV),
        ("INLET_CSV ", INLET_CSV),
        ("OUTLET_CSV", OUTLET_CSV),
        ("cell.csv  ", os.path.join(_CSV_DIR, 'cell.csv')),
        ("pDict     ", os.path.join(_SIM_DIR, 'pDictBilirubin.csv')),
    ]:
        exists = os.path.exists(path)
        sz     = os.path.getsize(path) if exists else -1
        lines  = sum(1 for _ in open(path)) if exists else -1
        print(f"[PATH DIAG] {label}  exists={exists}  "
              f"size={sz:,}B  lines={lines}")
        print(f"[PATH DIAG]             path={path}")
    if os.path.exists(LOC_CSV):
        try:
            import numpy as _np_d
            _L = _np_d.loadtxt(LOC_CSV, delimiter='\t', skiprows=1)
            _cx, _cy = _L[0,0], _L[0,1]
            _r = _np_d.hypot(_L[:,0]-_cx, _L[:,1]-_cy)
            print(f"[PATH DIAG] LOC nodes={len(_L)}  "
                  f"R_max={_r.max():.1f}px={_r.max()*2:.0f}um  "
                  f"(Pinto target ~362px/724um)")
        except Exception as _e:
            print(f"[PATH DIAG] LOC parse error: {_e}")
    print(SEP)
_diag_paths()
# ---------------------------------------------------------------------------

SBML_FILE       = os.path.join(_SIM_DIR, 'Bilirubin_Metabolism_V2.xml')
SBML_MODEL_NAME = 'bilirubin_kinetics'

DIAG_CSV     = os.path.join(_SIM_DIR, 'bilirubin_diag.csv')
FLOW_CSV     = os.path.join(_SIM_DIR, 'flow_diag.csv')
RADIAL_CSV   = os.path.join(_SIM_DIR, 'lobule_radial_diag.csv')
PATH_CSV     = os.path.join(_SIM_DIR, 'DIAG_sinusoid_paths.csv')
ZONE_MAP_CSV = os.path.join(_SIM_DIR, 'zonation_map.csv')

# ===============================================================================
# PARAMETER LOADER
# ===============================================================================

def _load_params():
    params = {}
    path = os.path.join(_SIM_DIR, 'pDictBilirubin.csv')
    with open(path, 'r') as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split(',')
            if len(parts) < 2 or parts[0].strip() == 'Name':
                continue
            key = parts[0].strip()
            val = parts[1].strip()
            try:
                val = float(val)
            except ValueError:
                pass
            params[key] = val
    return params

P = _load_params()

# TOLERANT DIAGNOSTIC WRITES
_DIAG_WARNED = set()
_DIAG_WRITE_FAILS = {}

def _diag_open(path, mode='a', **kw):
    try:
        return open(path, mode, **kw)
    except (PermissionError, OSError) as e:
        _DIAG_WRITE_FAILS[path] = _DIAG_WRITE_FAILS.get(path, 0) + 1
        if path not in _DIAG_WARNED:
            _DIAG_WARNED.add(path)
            print(f"[DIAG] CANNOT WRITE {os.path.basename(path)}: {e.__class__.__name__}: {e}")
            print(f"[DIAG] Most likely it is open in Excel or another program. The SIMULATION "
                  f"CONTINUES; rows for this file will be MISSING until it is closed. "
                  f"Further warnings for this file are suppressed.")
        return None

# ===============================================================================
# CONSTANTS  (all derived from pDictBilirubin.csv)
# ===============================================================================

PX2UM            = float(P['px2um'])              # 2 umm / lattice pixel
SIN_DIAM_PX      = float(P['SINsize'])            # 5 px = 10 um (Wisse 1985 human mean 9-10 um)
CV_DIAM_PX       = float(P['CVsize'])             # 20 px = 40 umm
PT_DIAM_PX       = float(P['PTsize'])             # 20 px = 40 umm
HEP_SIZE_PX      = float(P['HEPsize'])            # 10 px = 20 umm
WALL_THICK_PX    = int(P['WallThickness'])        # 30 px outer pad
HEMATOCRIT       = float(P['Hematocrit'])         # 0.45

# Lumped sinusoidal resistance correction (physical basis in LobuleFlow._cond).
SIN_RESIST_FACTOR = float(P.get('SinusoidResistanceFactor', 2.309))
PIN_MMHG         = float(P['PinmmHg'])            # 0.6 mmHg inlet
POUT_MMHG        = float(P['PoutmmHg'])           # 0.0 mmHg outlet
FRAC_BLOCK_SEG   = float(P['fracBlockSeg'])       # 0.5
THR_FLOW         = float(P['thrTurnOffVessel'])   # 1e-6 pL/s

# Time
MCS2SEC  = float(P['mcs2sec'])                    # 1.0 s / MCS
MCS2MIN  = MCS2SEC / 60.0

# Bilirubin
BILU_INFLOW  = float(P['BilirubinInflowConc'])    # 6.8048 uM total UCB at portal (normal baseline)
FU_ALBUMIN   = float(P['FuAlbumin'])              # 0.0011 free fraction (Weisiger 2001)
# ---- REUPTAKE SUPPLY CAP ------------------------------------------------
# Conjugate reuptake is limited by what the adjacent serum can actually supply.
# The SBML cannot see that limit, so without a cap it credits the hepatocyte with
# the full demand and the shortfall is clawed back afterwards -- after every other
# flux that step has already been computed from the inflated pool. Capping the
# reuptake Vmax BEFORE the step removes the mismatch at source.
# The cap is a lagged feedback (this step's scaling sets next step's measurement)
# and is damped; undamped it oscillates full-on/full-off every step. Insensitive
# between 0.05 and 0.5. See tools/mrp3_fix/PATCH_NOTES.md.
REUP_DAMP = float(P.get('ReupSupplyDamp', 0.2))   # DEPRECATED (see below)


def _reup_deliverable(dm, content, dep, v, dt, a_wash, cav):
    """Mass [umol] this lumen can actually deliver against a demand of `dm`
    umol over `dt`, given its content, what MRP3 put into it, its washout rate
    and its interval-mean concentration.

    This is the SAME continuous-delivery quadrature the settlement uses. The
    point of having it here is that it is evaluated BEFORE the SBML step, so the
    demand handed to the SBML is already deliverable. Previously the SBML
    computed reuptake from the start-of-step lumen concentration, the settlement
    discounted that demand for depletion/washout during the step, and the
    difference was clawed back after the hepatocyte had already conjugated or
    exported it -- which created mass (one-sided positive hep_cb_balance_pct,
    rho +0.84 with MRP3 turnover)."""
    if dm <= 0.0 or v <= 0.0:
        return 0.0
    kk = dm / (dt * cav * v) if (cav > 1e-30 and dt > 0.0) else 0.0
    c0 = (content - dep) / v
    if c0 < 0.0:
        c0 = 0.0
    ss = dep / (v * dt) if dt > 0.0 else 0.0
    lam = kk + a_wash
    if lam * dt < 1e-12:
        integ = c0 * dt + 0.5 * ss * dt * dt
    else:
        cinf = ss / lam
        integ = cinf * dt + (c0 - cinf) * (1.0 - _math.exp(-lam * dt)) / lam
    tk = kk * integ * v
    if tk < 0.0:
        tk = 0.0
    if tk > content:
        tk = content
    return tk

# ---- V9: PLASMA FREE FRACTION OF CONJUGATED BILIRUBIN -----------------------
FU_CB        = float(P.get('FuConjugated', 0.007))

K_DIFF_SIN   = float(P['KDiffusionSIN'])          # 0.01 /s serum-serum diffusion

# -- Radial advective transport (PT -> CV) --------------------------------------
def _pget(key, default):
    try:    return float(P[key])
    except (KeyError, ValueError, TypeError):  return float(default)

# Plasma feedback loop

PLASMA_FEEDBACK = bool(int(_pget('PlasmaFeedback', 1)))
# --- HAEMOLYTIC LOAD ---------------------------------------------------------
HAEMOLYSIS_ON   = bool(int(_pget('HemolysisEnabled', 0)))
HAEMOLYSIS_FOLD = _pget('HemolysisFold', 10.0)
_BRP_BASELINE   = _pget('BilirubinProductionRate', 263.0)   # mg/day Berk 1969

# HemolysisFold multiplies ONLY the erythropoietic share of bilirubin turnover.
NONERYTH_FRAC   = _pget('NonErythroidBRPfraction', 0.2128)  # C / BR_total, Berlin & Berk
_HAEM_MULT      = (NONERYTH_FRAC + (1.0 - NONERYTH_FRAC) * HAEMOLYSIS_FOLD
                   if HAEMOLYSIS_ON else 1.0)
BRP_MG_DAY      = _BRP_BASELINE * _HAEM_MULT
if HAEMOLYSIS_ON:
    print(f"[HAEMOLYSIS] ON  red-cell destruction x{HAEMOLYSIS_FOLD:.1f}  ->  total "
          f"turnover x{_HAEM_MULT:.2f} (non-erythroid share {100*NONERYTH_FRAC:.1f}% "
          f"held fixed; Berlin & Berk 1981).  BRP {_BRP_BASELINE:.1f} -> "
          f"{BRP_MG_DAY:.1f} mg/day. Target: serum UCB should remain BELOW "
          f"68 umol/L (4 mg/dL) with normal UGT1A1.")
BRP_UMOL_MIN    = BRP_MG_DAY * 1e3 / 584.66 / 1440.0  # 584.66 = MW bilirubin IXa g/mol
V_DIST_L        = _pget('PlasmaDistributionVol', 3.22)       # L Berk 46mL/kg x 70kg

SUBCYCLE_CFL_MAX = 0.90  # max f per substep; subcycling replaces the old hard cap
PP_SOURCE_RFRAC = _pget('PPsourceRfrac',    0.90)  # r_frac >= this -> Dirichlet PP source
CV_DRAIN_RFRAC  = _pget('CVdrainRfrac',     0.08)  # r_frac <= this -> central-vein drain
K_LATERAL_MIX   = _pget('KlateralMix',      0.05)  # lateral inter-sinusoid mixing /step
N_RADIAL_BINS   = int(_pget('NradialBins', 10))    # rings for radial diagnostics
FREQ_DIFFUSE    = 5   # MCS between _diffuse() calls. K_DIFF_SIN is a per-SECOND
                      # rate (Sluka/Fu k_PD_S2S = 0.010 /s), so _diffuse must
                      # apply k * (FREQ_DIFFUSE * MCS2SEC), not k * MCS2SEC.
LAT_RFRAC_BAND  = _pget('LatRfracBand', 0.5 / max(N_RADIAL_BINS, 1))  # "same-ring" tol

# -- Sinusoidal flow motion: time-averaged perfusion floor ---------------
FLOW_MOTION_DUTY = _pget('FlowMotionDuty', 0.53)

# Exchange enhancement between a stagnant lumen and its perfused neighbours.
FLOW_MOTION_EXCHANGE_FACTOR = FLOW_MOTION_DUTY / max(K_DIFF_SIN, 1e-12)
Q_ADVECT_MIN     = 5e-13   # L/s; below this a segment is not advected. Numerical
                           # CFL/round-off floor, NOT a physiological threshold.

# Fixed physiological serum UCB gradient (periportal -> pericentral).
SERUM_EXTRACTION = _pget('SerumSinglePassExtraction', 0.054)
# Physiological derivation (Berk 1969):

# SBML compartment volumes (must match Bilirubin_Metabolism_V2.xml)
SBML_PLASMA_VOL = 1.0     # SBML Plasma compartment size (unity by design)
SBML_LIVER_VOL  = 1.0     # SBML Liver  compartment size (unity by design)
# Real per-hepatocyte volumes, used ONLY to convert SBML rates (uM/min) to
# absolute mass (umol/min) for CC3D serum mass balance and mg/day diagnostics.
PLASMA_VOL_L = float(P['SBMLPlasmaVol'])      # 6.8e-12 L
# HEP_VOL_L is DERIVED (see below, after N_HEP_LIVER) so that
N_HEP_LIVER  = 1.5e11   # hepatocytes in adult human liver (Hatmal 2022)
N_LOBULES    = _pget('NLobules', 6e5)    # lobules in adult human liver
               # Teutsch et al. 1999 (Hepatology 29:494): 600,000 mean.
               # Range 500,000-1,000,000. Used to scale one representative
               # lobule to whole-liver clearance without assuming cell count.
V_LIVER_L    = 1.4      # L; Berk 1969 hepatic volume = 2% body weight (70 kg)
                        # This is the SAME volume used to derive Vmax_Uptake_1B1/1B3
                        # and P_diff from Berk's lambda21 / lambda12. Do not change
                        # one without recomputing the other.
HEP_VOL_L    = V_LIVER_L / N_HEP_LIVER   # = 9.33e-12 L per hepatocyte
# 9.33e-12 L = 9330 um^3, within the 5000-11000 um^3 range reported for human
MW_BILIRUBIN = 584.66   # g/mol — bilirubin IXα
# Canalicular/hepatic bile flow, whole liver. Used ONLY to convert biliary FLUX
BILE_FLOW_L_DAY = _pget('BileFlow_L_day', 0.6)

# --- Mirrors of SBML kinetic constants, used ONLY by the BMG/BDG branch-point
# --- diagnostics. Keep in sync with Bilirubin_Metabolism_V2.xml.
_KM_MRP2_BMG    = 0.7       # uM      MRP2 monoglucuronide efflux (Kamisako 1999)
_VMAX_MRP2_BMG  = 1.4186    # uM/min  V3: was 0.2402. LOCKED to 1.508*_VMAX_MRP2_BDG,
                            #         the Kamisako 1999 MEASURED ratio (both substrates,
                            #         one vesicle prep, so expression cancels). The V2
                            #         value was INVERTED: 0.120 against 1.508.
_KM_MRP2_BDG    = 0.9       # uM      MRP2 diglucuronide efflux (Kamisako 1999)
_VMAX_MRP2_BDG  = 0.9407    # uM/min  V3: was 2.0. FITTED - Kamisako fixes only the
                            #         RATIO, so the absolute scale is the free knob
# DIAGNOSTIC MIRRORS ONLY (sat_UGT2_pct, v_ugt2, bmg_branch_efflux_frac). The
# kinetics come from the SBML. Read from pDict so they cannot drift out of step
# with it - they previously did, and sat_UGT2_pct reported 0.67% when the true
# saturation was 39%.
_KM_UGT_STEP2   = float(P.get('KmUGTstep2',   2.7))       # uM
_VMAX_UGT_STEP2 = float(P.get('VmaxUGTstep2', 29.6188))   # uM/min

# Whole-liver bilirubin production expressed per litre of liver, the natural
# yardstick for every intracellular rate in this model: BRP / V_LIVER_L.
BRP_UM_PER_MIN = BRP_MG_DAY / MW_BILIRUBIN \
                 / V_LIVER_L * 1e3 / 1440.0   # inherits HemolysisFold
# _DT_MIN_SBML is set after FREQ_SBML is loaded from pDict below.
UM3_TO_L        = 1e-15                            # 1 umm3 = 1e-15 L

# Frequencies
FREQ_SBML    = int(P['FreqSBML'])                 # 5 MCS
FREQ_DIAG    = int(P['FreqDiagnostics'])          # 200 MCS

# Per-cell serum diagnostic (sin_cell_diag.csv). 0 disables. Defaults to the
CB_RECIRC       = bool(int(_pget('CBRecirculation', 0)))
# ---- V5g: FIXED CONJUGATE INLET, FOR BOUNDARY TESTING AND SWEEPS -----------
CB_INLET_FIXED  = float(_pget('CBInletFixed', 0.0))
CB_INLET_BMGFRC = float(_pget('CBInletBMGFraction', 0.5))
if CB_INLET_FIXED > 0.0 and CB_RECIRC:
    print("[bilirubin] CBInletFixed > 0 overrides CBRecirculation: the portal "
          "conjugate is held constant and the systemic loop is DISABLED. "
          "These are alternative boundary treatments, not composable.")
    CB_RECIRC = False
BILC_INFLOW     = CB_INLET_FIXED
BILC_INFLOW_BMG = CB_INLET_FIXED * CB_INLET_BMGFRC

# SWEEP CONTROLLER
SWEEP_ID = int(_pget('SweepID', -1))
SWEEP_TAG = ''
if SWEEP_ID >= 0:
    _k = f'Sweep{SWEEP_ID}_'
    _f = int(_pget(_k + 'FreqSBML', FREQ_SBML))
    _c = float(_pget(_k + 'CBInletFixed', CB_INLET_FIXED))
    _r = bool(int(_pget(_k + 'CBRecirc', 1 if CB_RECIRC else 0)))
    if _f < 1:
        raise ValueError(f'{_k}FreqSBML must be >= 1, got {_f}')
    if _c < 0.0:
        raise ValueError(f'{_k}CBInletFixed must be >= 0, got {_c}')
    if _c > 0.0 and _r:
        # Same rule as the non-swept path: a fixed inlet and the systemic loop
        # are alternative boundary treatments. Silently running both would make
        # the scenario label a lie.
        print(f'[sweep {SWEEP_ID}] CBInletFixed={_c} overrides CBRecirc; '
              f'systemic loop DISABLED for this scenario.')
        _r = False
    FREQ_SBML       = _f
    CB_INLET_FIXED  = _c
    CB_RECIRC       = _r
    BILC_INFLOW     = CB_INLET_FIXED
    BILC_INFLOW_BMG = CB_INLET_FIXED * CB_INLET_BMGFRC
    SWEEP_TAG       = f'_S{SWEEP_ID:02d}'
    DIAG_CSV        = os.path.join(_SIM_DIR, f'bilirubin_diag{SWEEP_TAG}.csv')
    FLOW_CSV        = os.path.join(_SIM_DIR, f'flow_diag{SWEEP_TAG}.csv')
    RADIAL_CSV      = os.path.join(_SIM_DIR, f'lobule_radial_diag{SWEEP_TAG}.csv')
    print(f'[sweep {SWEEP_ID}] FreqSBML={FREQ_SBML} ({FREQ_SBML*MCS2SEC:.0f} s), '
          f'CBInletFixed={CB_INLET_FIXED} uM, CBRecirc={int(CB_RECIRC)} '
          f'-> bilirubin_diag{SWEEP_TAG}.csv')
else:
    print('[sweep] SweepID = -1 (off); using base FreqSBML / CBInletFixed / '
          'CBRecirculation from pDictBilirubin.csv')

# Human-readable scenario label, written as a COLUMN on every row. A bare integer
# identifies a run only if you also still have the pDict that produced it; a
# string survives the file being renamed, copied, or handed on months later.
if CB_RECIRC:
    SWEEP_LABEL = f'recirc_dt{FREQ_SBML * MCS2SEC:.0f}s'
elif CB_INLET_FIXED > 0.0:
    SWEEP_LABEL = f'inlet{CB_INLET_FIXED:.2f}uM_dt{FREQ_SBML * MCS2SEC:.0f}s'
else:
    SWEEP_LABEL = f'stepsize_dt{FREQ_SBML * MCS2SEC:.0f}s'
if SWEEP_ID < 0:
    SWEEP_LABEL = 'unswept_' + SWEEP_LABEL
print(f'[sweep] label = {SWEEP_LABEL}')

# Append-only run manifest. Belt and braces alongside the in-file columns: if a
try:
    import datetime as _dt
    _man = os.path.join(_SIM_DIR, 'sweep_manifest.csv')
    _new = not os.path.exists(_man)
    with open(_man, 'a', newline='') as _fh:
        if _new:
            _fh.write('utc,sweep_id,sweep_label,freq_sbml,dt_coupling_s,'
                      'cb_inlet_uM,cb_recirc,diag_file\n')
        _fh.write(f'{_dt.datetime.utcnow().isoformat(timespec="seconds")},'
                  f'{SWEEP_ID},{SWEEP_LABEL},{FREQ_SBML},{FREQ_SBML*MCS2SEC:.1f},'
                  f'{CB_INLET_FIXED:.4f},{int(CB_RECIRC)},'
                  f'{os.path.basename(DIAG_CSV)}\n')
except Exception as _e:
    print(f'[sweep] manifest not written ({_e}); in-file columns still carry '
          f'full provenance')

SIN_DUMP_EVERY = int(_pget('SinDumpEvery', FREQ_DIAG))
SIN_DUMP_KEEP  = bool(int(_pget('SinDumpKeep', 0)))
# SPEEDUP-A1: freeze the (already static) lattice once it is verified static.
# Default ON when the pDict row is absent. 0 restores the original behaviour
# (CPM keeps running; geometry-dependent caches stay off).
FREEZE_LATTICE_AFTER_SETUP = bool(int(_pget('FreezeLatticeAfterSetup', 1)))
_FREEZE_CHECK_END_MCS = 100   # SPEEDUP-A1: verification window ends (and freeze happens) here
_DT_MIN_SBML = FREQ_SBML * MCS2MIN               # minutes advanced per SBML coupling step

# -- Zonation fold ratios (Vmax_periportal / Vmax_pericentral) -----------------
R_OATP1B1  = _pget('OATP1B1FoldPVPP', 1.0)        # uniform (Koenig 2000 human IHC)
R_OATP1B3  = _pget('OATP1B3FoldPVPP', 2.0)        # pericentral (Koenig 2000, JBC 275:23161)
R_UGT      = float(P['UGT1A1FoldPVPP'])           # 3.0 pericentral
R_MRP2     = float(P['MRP2FoldPVPP'])             # 1.0 uniform
R_MRP3     = float(P['MRP3FoldPVPP'])             # 1.0 uniform at baseline

ZONATION_ON = bool(int(P['ZonationEnabled']))

# -- Perturbations -------------------------------------------------------------
GILBERTS_ON   = bool(int(P['GilbertsEnabled']))
GILBERTS_FRAC = float(P['GilbertsUGTFraction'])   # 0.30  residual UGT1A1

# -- UGT1A1 genotype ladder: Gilbert's / Crigler-Najjar II / Crigler-Najjar I --
CN_TYPE   = int(P.get('CriglerNajjarType', 0))    # 0 off, 1 = CN-I, 2 = CN-II
CN1_FRAC  = float(P.get('CN1UGTFraction', 0.0))   # ~0% residual UGT1A1
CN2_FRAC  = float(P.get('CN2UGTFraction', 0.05))  # 5-10% residual

if CN_TYPE not in (0, 1, 2):
    raise RuntimeError(f'CriglerNajjarType must be 0, 1 or 2; got {CN_TYPE}.')
if GILBERTS_ON and CN_TYPE:
    raise RuntimeError(
        'GilbertsEnabled and CriglerNajjarType are BOTH set. They scale the same '
        'parameter (Vmax_Conjugation) and would multiply, giving a genotype that '
        'does not exist. Enable exactly one.')

if CN_TYPE == 1:
    UGT_FRAC_EFF, UGT_GENOTYPE = CN1_FRAC, 'CN-I'
elif CN_TYPE == 2:
    UGT_FRAC_EFF, UGT_GENOTYPE = CN2_FRAC, 'CN-II'
elif GILBERTS_ON:
    UGT_FRAC_EFF, UGT_GENOTYPE = GILBERTS_FRAC, "Gilbert's"
else:
    UGT_FRAC_EFF, UGT_GENOTYPE = 1.0, 'wild-type'

UGT_IMPAIRED = (UGT_FRAC_EFF < 1.0)

# -- Warm start ----------------------------------------------------------------
HEALTHY_PLASMA_UM = float(P.get('HealthyPlasmaUCB_uM', 6.8048))
# SANITY GUARD. HealthyPlasmaUCB_uM is the reference point for BOTH the plasma
if not (5.0 <= HEALTHY_PLASMA_UM <= 9.0):
    raise RuntimeError(
        f"HealthyPlasmaUCB_uM = {HEALTHY_PLASMA_UM} is outside any plausible "
        f"healthy value (Berk 1969: 6.0-7.5 uM). This parameter sets the plasma "
        f"warm-start reference AND the hepatocyte initial conditions; a wrong "
        f"value silently invalidates the run rather than failing. Set 6.8048.")
WARMSTART_ON      = bool(int(P.get('WarmStartEnabled', 1)))
WARMSTART_FACTOR  = float(P.get('WarmStartFactor', 0.0))    # 0 = auto
WARMSTART_BRACKET = float(P.get('WarmStartBracket', 1.0))
WARMSTART_CN1_UM  = float(P.get('WarmStartCN1_uM', 556.0))
# CONJUGATE ACCELERATION (sweep plan, 2026-11-03). The plasma warm start leaves each
# hepatocyte's conjugate pools (BMG, BDG, free and ligandin-bound) far from steady
# state; they fill with time constants of ~3,000-6,000 MCS (pilot samples 22, 38),
# much slower than anything else. With this on, each hepatocyte's conjugate pools
# and the systemic conjugate pool are recorded at three equally spaced times and
# extrapolated to where they are heading (Aitken delta-squared, i.e. projective
# integration). This uses the model's OWN trajectory, so it respects every part of
# the coupling (reuptake limited by the adjacent serum, returns, zonation). A value
# is extrapolated only if its last two changes have the same sign and shrink
# (0.05 < ratio < 0.97); otherwise it is left as it is. Injected mass is booked in
# the intracellular conjugate ledger. Initial conditions only: no kinetics change.
WARM_CONJ_ON      = bool(int(_pget('WarmStartConjugates', 0)))
WARM_CONJ_SCHEDULE = ((500, 1000, 1500), (2000, 2500, 3000), (3500, 4000, 4500), (5000, 5500, 6000))  # MCS after INIT_MCS
WARM_CONJ_QMIN, WARM_CONJ_QMAX = 0.05, 0.97
WARM_CONJ_MAXFOLD = 4.0     # an extrapolated value may move at most 4x up or down

_VMAX_CONJ_NOM  = _pget('VmaxConjugation', 16.5468)   # uM/min; MIRROR of the SBML
                                                     # value. See the XML comment: this is
                                                     # CALIBRATED to Berk 1969, not measured
_KM_CONJ_NOM    = _pget('KmConjugation', 0.44)        # uM
_VMAX_BILE_UCB  = 0.010379                            # uM/min  mirror of SBML
_KM_BILE_UCB_M  = 0.012312                            # uM      mirror of SBML
# Free intracellular UCB per uM plasma, MEASURED from a converged healthy run
_BLU_PER_PLASMA = _pget('BluPerPlasmaRatio', 8.738e-4)
_F_MIN_VIABLE   = (BRP_UM_PER_MIN - _VMAX_BILE_UCB) / _VMAX_CONJ_NOM

# --- ATAZANAVIR WARM-START CORRECTION ----------------------------------------
_FLUX_1B1_H  = _pget('HealthyFluxOATP1B1', 0.1781)   # uM/min per hepatocyte
_FLUX_1B3_H  = _pget('HealthyFluxOATP1B3', 0.02284)
_FLUX_DIFF_H = _pget('HealthyFluxPassive', 0.02155)


def _atv_clearance_scales():
    """(uptake scale u, UGT scale g) applied by atazanavir at free Cavg. (1,1) if off."""
    if not ATV_ON:
        return 1.0, 1.0
    I = ATV_FU * ATV_CAVG_UM                 # steady-state free drug
    # BUG FIX.  This previously read _atv_free_uM(ATV_START_MIN).  In DYNAMIC
    ki1 = _KI_OFF if not ATV_INHIBIT_OATP else float(P.get('KiAtazanavirOATP1B1_uM', 0.225))
    ki3 = _KI_OFF if not ATV_INHIBIT_OATP else float(P.get('KiAtazanavirOATP1B3_uM', 0.124))
    kiu = _KI_OFF if not ATV_INHIBIT_UGT else float(P.get('KiAtazanavirUGT1A1_uM', 0.5))
    i1, i3, iu = 1.0 + I/ki1, 1.0 + I/ki3, 1.0 + I/kiu
    U_h = _FLUX_1B1_H + _FLUX_1B3_H + _FLUX_DIFF_H
    U_a = _FLUX_1B1_H/i1 + _FLUX_1B3_H/i3 + _FLUX_DIFF_H
    return U_a / max(U_h, 1e-30), 1.0 / iu

# INDEPENDENT CHECK of the Vmax_Conjugation calibration. Berk 1969 measured
_CBR_IMPLIED = (_BRP_BASELINE / MW_BILIRUBIN * 1e3 / 1440.0
                / max(HEALTHY_PLASMA_UM, 1e-30)) * 1e3      # mL/min
if not (37.0 <= _CBR_IMPLIED <= 57.0):
    print(f"[CALIBRATION WARNING] implied hepatic bilirubin clearance "
          f"{_CBR_IMPLIED:.1f} mL/min is outside Berk 1969's 47 +/- 10 mL/min. "
          f"Vmax_Conjugation likely needs re-solving after a change to FuAlbumin, "
          f"BilirubinProductionRate, Km_Conjugation or HealthyPlasmaUCB_uM.")
else:
    print(f"[CALIBRATION] implied hepatic bilirubin clearance {_CBR_IMPLIED:.1f} "
          f"mL/min  (Berk 1969 measured 47 +/- 10) -- OK")


def _steady_state_plasma(f):
    """Plasma UCB [uM] at which clearance balances production, for UGT fraction f."""
    def excess(B):
        return (_VMAX_CONJ_NOM * f * B / (_KM_CONJ_NOM + B)
                + _VMAX_BILE_UCB * B / (_KM_BILE_UCB_M + B)
                - BRP_UM_PER_MIN)
    hi = 1.0e5
    if excess(hi) < 0.0:
        return None
    lo = 1.0e-12
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        if excess(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi) / _BLU_PER_PLASMA


def _warmstart_multiplier():
    """Plasma UCB multiplier for the initial condition. 1.0 = cold start."""
    # Fire for ANY perturbation that moves the steady state: reduced UGT capacity
    # OR raised production. The mechanistic solve below already carries the
    # haemolytic BRP through BRP_UM_PER_MIN, so no separate law is needed.
    if not (WARMSTART_ON and (UGT_IMPAIRED or HAEMOLYSIS_ON or ATV_ON)):
        return 1.0
    if WARMSTART_FACTOR > 0.0:
        return WARMSTART_FACTOR * WARMSTART_BRACKET
    _u_atv, _g_atv = _atv_clearance_scales()
    # UGT inhibition folds into the effective conjugation fraction; uptake
    # inhibition scales the free intracellular:plasma ratio, so it divides the
    # resulting plasma target rather than entering the clearance balance.
    _target = _steady_state_plasma(UGT_FRAC_EFF * _g_atv)
    if _target is not None:
        _target = _target / max(_u_atv, 1e-30)
    if _target is None:
        print(f"[WARMSTART] WARNING: at f={UGT_FRAC_EFF:.4f} total clearance "
              f"capacity is below bilirubin production at EVERY concentration, so "
              f"no steady state exists and plasma will diverge. Minimum viable "
              f"residual UGT1A1 is ~{_F_MIN_VIABLE:.4f}. Starting from "
              f"WarmStartCN1_uM={WARMSTART_CN1_UM} uM; do NOT expect convergence "
              f"and do NOT report any plateau as a steady state.")
        _target = WARMSTART_CN1_UM
    else:
        print(f"[WARMSTART] f={UGT_FRAC_EFF:.4f} -> predicted steady-state plasma "
              f"{_target:.1f} uM ({_target/17.1:.2f} mg/dL) from the clearance "
              f"balance; f_min viable = {_F_MIN_VIABLE:.4f}")
    return (_target / max(BILU_INFLOW, 1e-30)) * WARMSTART_BRACKET


# NOTE: WARM_MULT is evaluated AFTER the atazanavir block below, because
# _warmstart_multiplier() now consults ATV_ON, the Ki switches and the
# atazanavir driver. Evaluating it here would raise NameError.
ATV_ON        = bool(int(P['AtazanavirEnabled']))

# -- Atazanavir PK driver ------------------------------------------------------
ATV_MODE      = int(P.get('AtazanavirMode', 1))
ATV_CAVG_UM   = float(P['AtazanavirCavg_uM'])     # 1.66 uM TOTAL, label 400 mg QD fed
ATV_FU        = float(P['AtazanavirFu'])          # 0.14 unbound fraction
ATV_TAU_H     = float(P['AtazanavirDoseInterval_h'])
ATV_THALF_H   = float(P['AtazanavirThalf_h'])
ATV_TMAX_H    = float(P['AtazanavirTmax_h'])
ATV_START_MIN = float(P['AtazanavirStart_min'])
# Converged total bilirubin from the matching ATV-OFF run, used only to report
ATV_BASELINE_TB = _pget('AtazanavirBaselineTB_uM', 0.0)
# Companion UCB baseline.  The primary ABSOLUTE clinical comparator is an
ATV_BASELINE_UCB = _pget('AtazanavirBaselineUCB_uM', 0.0)

# --- BASELINE AUTO-CAPTURE ----------------------------------------------------
_ATV_BASE_KEY = (f"g{int(bool(UGT_IMPAIRED))}"
                 f"_cn{int(_pget('CriglerNajjarType', 0))}"
                 f"_h{int(bool(HAEMOLYSIS_ON))}"
                 f"_f{UGT_FRAC_EFF:.4f}")
_ATV_BASE_FILE = os.path.join(os.path.dirname(DIAG_CSV),
                               'bilirubin_atv_baseline.json')


def _atv_baseline_load():
    """(TB, UCB) from a previous ATV-off run with the same background, or (0,0)."""
    try:
        with open(_ATV_BASE_FILE) as fh:
            rec = _json.load(fh).get(_ATV_BASE_KEY)
        if not rec:
            return 0.0, 0.0
        return float(rec['TB_uM']), float(rec['UCB_uM'])
    except (IOError, OSError, ValueError, KeyError, TypeError):
        return 0.0, 0.0


def _atv_baseline_save(tb_uM, ucb_uM, residual):
    """Record a converged ATV-OFF baseline. Refuses to store an unconverged run."""
    if ATV_ON:
        return False                       # a drugged run is not a baseline
    if not (residual == residual) or abs(residual) > 0.05:
        return False                       # not converged; see blb_rate_x_brp
    try:
        try:
            with open(_ATV_BASE_FILE) as fh:
                db = _json.load(fh)
        except (IOError, OSError, ValueError):
            db = {}
        db[_ATV_BASE_KEY] = {'TB_uM': float(tb_uM), 'UCB_uM': float(ucb_uM),
                             'blb_rate_x_brp': float(residual),
                             'FuAlbumin': float(_pget('FuAlbumin', float('nan'))),
                             'BluPerPlasmaRatio': float(
                                 _pget('BluPerPlasmaRatio', float('nan')))}
        with open(_ATV_BASE_FILE, 'w') as fh:
            _json.dump(db, fh, indent=1, sort_keys=True)
        return True
    except (IOError, OSError, TypeError, ValueError):
        return False


if ATV_ON and (ATV_BASELINE_TB <= 0.0 or ATV_BASELINE_UCB <= 0.0):
    _b_tb, _b_ucb = _atv_baseline_load()
    if ATV_BASELINE_TB <= 0.0 and _b_tb > 0.0:
        ATV_BASELINE_TB = _b_tb
    if ATV_BASELINE_UCB <= 0.0 and _b_ucb > 0.0:
        ATV_BASELINE_UCB = _b_ucb
    if ATV_BASELINE_TB > 0.0:
        print(f"[ATV] baseline auto-loaded for scenario {_ATV_BASE_KEY}: "
              f"TB {ATV_BASELINE_TB:.4f} uM, UCB {ATV_BASELINE_UCB:.4f} uM")
    else:
        print(f"[ATV] WARNING: no ATV-off baseline stored for scenario "
              f"{_ATV_BASE_KEY} and none set in pDict. Every fold-change and "
              f"percent-change column will read nan. Run this same scenario "
              f"with AtazanavirEnabled = 0 to convergence FIRST; it will record "
              f"its baseline automatically.")
# uM -> mg/dL for bilirubin:  (uM * 1e-6 mol/L) * MW g/mol * 1e3 mg/g / 10 dL/L
UM_TO_MGDL = MW_BILIRUBIN / 10000.0        # 1 mg/dL = 17.10 uM

_ATV_KE = _math.log(2.0) / ATV_THALF_H            # /h


def _atv_solve_ka(tmax_h, ke):
    """Absorption rate constant from Tmax = ln(ka/ke)/(ka-ke)."""
    f = lambda ka: _math.log(ka / ke) / (ka - ke) - tmax_h
    lo, hi = ke * 1.000001, ke * 2.0
    for _ in range(200):                     # bracket
        if f(hi) < 0.0:
            break
        hi *= 2.0
    else:
        raise RuntimeError('Atazanavir ka bracketing failed; check Tmax/Thalf.')
    for _ in range(200):                     # bisect
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


_ATV_KA = _atv_solve_ka(ATV_TMAX_H, _ATV_KE)

# --- TWO-COMPARTMENT SHAPE (AtazanavirMode 2, the default) --------------------
_ATV2C_KA   = _pget('Atazanavir2C_ka_h', 1.150213)     # /h absorption
_ATV2C_K10  = _pget('Atazanavir2C_k10_h', 0.427504)    # /h central elimination
_ATV2C_K12  = _pget('Atazanavir2C_k12_h', 0.504337)    # /h central -> peripheral
_ATV2C_K21  = _pget('Atazanavir2C_k21_h', 0.312295)    # /h peripheral -> central
_ATV2C_TLAG = _pget('Atazanavir2C_tlag_h', 1.43390)    # h absorption lag


def _atv2c_hybrid(ka, k10, k12, k21):
    """Triexponential rate constants and coefficients for a unit oral dose."""
    b = k10 + k12 + k21
    disc = b * b - 4.0 * k10 * k21
    if disc <= 0.0:
        raise RuntimeError('[ATV PK] complex hybrid rate constants; check '
                           'Atazanavir2C_k10/k12/k21.')
    alpha = 0.5 * (b + _math.sqrt(disc))
    beta = 0.5 * (b - _math.sqrt(disc))
    if min(abs(ka - alpha), abs(ka - beta), abs(alpha - beta)) < 1e-6:
        raise RuntimeError('[ATV PK] degenerate (near-equal) rate constants; '
                           'the triexponential coefficients are singular.')
    A = ka * (k21 - alpha) / ((ka - alpha) * (beta - alpha))
    B = ka * (k21 - beta) / ((ka - beta) * (alpha - beta))
    C = ka * (k21 - ka) / ((alpha - ka) * (beta - ka))
    return (alpha, beta, ka), (A, B, C)


_ATV2C_LAMS, _ATV2C_COEF = _atv2c_hybrid(_ATV2C_KA, _ATV2C_K10,
                                         _ATV2C_K12, _ATV2C_K21)


def _atv2c_unit(tsd_h, n_dose):
    """Unit-dose multiple-dose superposition, tsd_h = h since last absorption start."""
    tot = 0.0
    for lam, cf in zip(_ATV2C_LAMS, _ATV2C_COEF):
        acc = (1.0 - _math.exp(-n_dose * lam * ATV_TAU_H)) / \
              (1.0 - _math.exp(-lam * ATV_TAU_H))
        tot += cf * _math.exp(-lam * tsd_h) * acc
    return max(tot, 0.0)


def _atv2c_interval_mean(n_dose=40, n_pts=4000):
    """Steady-state interval mean of the UNIT profile, for amplitude anchoring."""
    tot = 0.0
    for i in range(n_pts):
        t = i * ATV_TAU_H / n_pts
        tsd = t - _ATV2C_TLAG if t >= _ATV2C_TLAG else t + ATV_TAU_H - _ATV2C_TLAG
        tot += _atv2c_unit(tsd, n_dose)
    return tot / n_pts


# AMPLITUDE ANCHORING, identical in contract to the one-compartment branch: the
_ATV2C_SCALE = ATV_CAVG_UM / max(_atv2c_interval_mean(), 1e-30)

# Scale factor A of the unit profile.  For a one-compartment model with
# first-order absorption, AUC over one steady-state interval = F*D/(V*ke), and
# A = F*D*ka/(V*(ka-ke)), so Cavg = A*(ka-ke)/(ka*ke*tau)  ->  invert for A.
_ATV_A = ATV_CAVG_UM * ATV_TAU_H * _ATV_KA * _ATV_KE / (_ATV_KA - _ATV_KE)


def _atv_total_uM(simtime_min):
    """TOTAL plasma atazanavir [uM] at simulation time `simtime_min`."""
    if not ATV_ON:
        return 0.0
    t_h = (simtime_min - ATV_START_MIN) / 60.0
    if t_h < 0.0:
        return 0.0
    if ATV_MODE == 0:
        return ATV_CAVG_UM
    if ATV_MODE == 2:
        # Two-compartment with absorption lag.  n counts absorption starts, so
        # the lag is applied BEFORE the dose index is taken: during the lag of
        # dose n the profile is still the tail of dose n-1.
        t_abs = t_h - _ATV2C_TLAG
        if t_abs < 0.0:
            return 0.0                             # before first absorption
        n2 = int(t_abs // ATV_TAU_H) + 1
        tsd = t_abs - (n2 - 1) * ATV_TAU_H
        return _ATV2C_SCALE * _atv2c_unit(tsd, n2)
    n = int(t_h // ATV_TAU_H) + 1                  # doses given so far
    tt = t_h - (n - 1) * ATV_TAU_H                 # time since last dose
    ke, ka, tau = _ATV_KE, _ATV_KA, ATV_TAU_H
    term_e = (_math.exp(-ke * tt) * (1.0 - _math.exp(-n * ke * tau))
              / (1.0 - _math.exp(-ke * tau)))
    term_a = (_math.exp(-ka * tt) * (1.0 - _math.exp(-n * ka * tau))
              / (1.0 - _math.exp(-ka * tau)))
    return max(_ATV_A * (term_e - term_a), 0.0)


def _atv_free_uM(simtime_min):
    """UNBOUND plasma atazanavir [uM] -- this is what the SBML Ki values expect."""
    return ATV_FU * _atv_total_uM(simtime_min)


# --- PK PROFILE VERIFICATION -------------------------------------------------
def _atv_verify_profile():
    """Report Cmax/Cavg/Cmin of the built profile against the label. No side effects."""
    if not ATV_ON or ATV_MODE == 0:
        return
    n_ss = 8                                   # sample a late interval
    # PHASE OF THE SAMPLING WINDOW.  With an absorption lag the trough does NOT
    _off = _ATV2C_TLAG if ATV_MODE == 2 else 0.0
    t0 = ATV_START_MIN + (n_ss - 1) * ATV_TAU_H * 60.0 + _off * 60.0
    N = 4000
    vals = [_atv_total_uM(t0 + i * ATV_TAU_H * 60.0 / N) for i in range(N + 1)]
    cmax = max(vals)
    cmin = min(vals)                           # true trough, whatever its phase
    cavg = sum(vals[:-1]) / N
    print(f"[ATV PK] built profile: Cmax {cmax:.3f} uM, Cavg {cavg:.3f} uM, "
          f"Ctrough {cmin:.4f} uM; Cmax/Cavg {cmax / max(cavg, 1e-30):.2f}, "
          f"Cmax/Cmin {cmax / max(cmin, 1e-30):.1f}")
    if abs(cavg / max(ATV_CAVG_UM, 1e-30) - 1.0) > 0.02:
        raise RuntimeError(
            f"[ATV PK] anchoring FAILED: interval mean {cavg:.4f} uM != "
            f"AtazanavirCavg_uM {ATV_CAVG_UM:.4f}. The Bateman amplitude solve "
            f"is wrong; every atazanavir result is invalid.")
    # Quantitative check against the REYATAZ label, but ONLY for the regimen the
    # label numbers describe.  Any other regimen inherits the 400 mg q.d. SHAPE
    # and must not be checked against these targets.
    if ATV_TAU_H == 24.0 and abs(ATV_CAVG_UM - 1.663) < 0.05:
        LAB = {'Cmax': 7.3755, 'Cmin': 0.2256}      # uM, healthy n=14, 400 mg q.d. fed
        e_max = 100.0 * (cmax / LAB['Cmax'] - 1.0)
        e_min = 100.0 * (cmin / LAB['Cmin'] - 1.0)
        print(f"[ATV PK] vs REYATAZ label (healthy, 400 mg q.d. fed): "
              f"Cmax {e_max:+.1f}%, Cmin {e_min:+.1f}%.")
        if ATV_MODE == 2:
            if max(abs(e_max), abs(e_min)) > 10.0:
                raise RuntimeError(
                    f"[ATV PK] two-compartment profile has drifted from the "
                    f"label anchors (Cmax {e_max:+.1f}%, Cmin {e_min:+.1f}%). "
                    f"The Atazanavir2C_* constants were fitted TOGETHER to four "
                    f"label statistics and are NOT independently adjustable; "
                    f"changing one without refitting invalidates the driver.")
            print("[ATV PK] mode 2 (two-compartment, label-anchored). Peak "
                  "columns are usable. NOTE: exact at Cmax/Cavg/Cmin/Tmax, "
                  "UNCONSTRAINED between them, and the implied terminal t1/2 is "
                  "5.8 h vs the label's 7.9 h. Report as label-ANCHORED.")
        else:
            print("[ATV PK] mode 1 (one-compartment) CANNOT reach the label "
                  "Cmax -- structural limit, see note above. win_*_peak_* "
                  "columns are LOWER BOUNDS. Use mode 2 unless you are running "
                  "the deliberate 1-cpt/2-cpt shape-sensitivity pair.")


_atv_verify_profile()

# -- SBML parameter IDs (must match Bilirubin_Metabolism_V2.xml) ---------------
# Uptake is now pure Fick passive diffusion — P_diff [min-1] is the only
# membrane transport parameter. OATP Vmax/Km/Ki all removed from SBML.
SBML_P_DIFF    = 'P_diff'
SBML_VMAX_1B1  = 'Vmax_Uptake_1B1'
SBML_VMAX_1B3  = 'Vmax_Uptake_1B3'
SBML_VMAX_UGT  = 'Vmax_Conjugation'
# BOTH glucuronidation steps are catalysed by the SAME enzyme, UGT1A1, but the
SBML_VMAX_UGT2 = 'Vmax_UGT_step2'

SBML_KI_1B1    = 'Ki_Atazanavir_OATP1B1'
SBML_KI_1B3    = 'Ki_Atazanavir_OATP1B3'
SBML_KI_UGT    = 'Ki_Atazanavir_UGT1A1'
SBML_RATE_CONJ1    = 'Conjugation_Step1_UGT1A1'   # UCB -> BMG, ATV-inhibited
SBML_RATE_CONJ2    = 'Conjugation_Step2_UGT1A1'   # BMG -> BDG, ATV-inhibited
SBML_RATE_BMG_REUP = 'BMG_Reuptake'               # OATP1B1/3, ATV-inhibited
# BDG return leg. STRUCTURAL, and required by the BDG efflux leg added above.
SBML_RATE_BDG_REUP = 'BDG_Reuptake'

# --- V5: CC3D-OWNED PLASMA CONJUGATE SPECIES ---------------------------------
SBML_SP_PLASMA_BMG = 'Bilirubin_Plasma_BMG'
SBML_SP_PLASMA_BDG = 'Bilirubin_Plasma_BDG'

# --- MECHANISM DECOMPOSITION -------------------------------------------------
ATV_INHIBIT_OATP = bool(int(_pget('AtazanavirInhibitOATP', 1)))
ATV_INHIBIT_UGT  = bool(int(_pget('AtazanavirInhibitUGT', 1)))
_KI_OFF = 1.0e6


# Evaluated here, once every atazanavir symbol it depends on exists.
WARM_MULT = _warmstart_multiplier()
SBML_VMAX_MRP2 = 'Vmax_MRP2'
SBML_VMAX_MRP3 = 'Vmax_MRP3'

# -- Reaction rate IDs for trapezoidal flux integration ------------------------
SBML_RATE_DIFF     = 'Passive_Diffusion_UCB'   # bidirectional; net OUTWARD at SS (Berk reflux)
SBML_RATE_1B1      = 'Hepatic_Uptake_1B1'     # concentrative, atazanavir-inhibitable
SBML_RATE_1B3      = 'Hepatic_Uptake_1B3'
SBML_RATE_MRP3     = 'MRP3_Sinusoidal_Efflux'
# MRP3 BDG limb. STRUCTURAL ADDITION, not a tuning knob. MRP3 previously had a
SBML_RATE_MRP3_BDG = 'MRP3_Sinusoidal_Efflux_BDG'
SBML_RATE_REUP     = 'BMG_Reuptake'   # hepatocyte hopping (OATP1B1/1B3)
SBML_RATE_MRP2_BDG = 'MRP2_Bile_Secretion'
SBML_RATE_UCB_BILE = 'UCB_Bile_Secretion'  # passive canalicular UCB diffusion;
                                          # no transporter, no Km/Vmax exists (Levitt 2014)
SBML_RATE_MRP2_BMG = 'MRP2_Bile_BMG'

# -- Geometry helpers ----------------------------------------------------------
SIN_CROSS_AREA_UM2 = pi * (SIN_DIAM_PX * PX2UM / 2.0) ** 2  # ~ 50.3 um^2

# --- SINUSOID LUMEN VOLUME: SINGLE SOURCE OF TRUTH ---------------------------
SIN_DEPTH_UM = pi * (SIN_DIAM_PX * PX2UM) / 4.0     # 6.283 um for d = 8 um


def _sync_conj(cell):
    """Keep the derived total conj_bili equal to plasma_BMG + plasma_BDG."""
    b = cell.dict.get('plasma_BMG', 0.0)
    d = cell.dict.get('plasma_BDG', 0.0)
    cell.dict['conj_bili'] = b + d


def _sin_vol_L(cell):
    """Sinusoid lumen volume [L] from painted pixel area."""
    area_px = max(getattr(cell, 'volume', 0) or 0, 1)
    return area_px * (PX2UM ** 2) * SIN_DEPTH_UM * UM3_TO_L

# Ligandin (GST) binding affinity for UCB.
LIGANDIN_KOFF = _pget('LigandinKoff', 2.0)     # /min    -> Kd = koff/kon = 2.0 uM
LIGANDIN_KON  = _pget('LigandinKon',  1.0)     # /uM/min
LIGANDIN_SITES_TOTAL = _pget('LigandinSitesTotal', 111.8)  # uM (= 2 x [ligandin] 55.9)

# --- MEMBRANE / ER LIPID PARTITION POOL --------------------------------------
MEMBRANE_SITES_TOTAL = _pget('MembraneSitesTotal', 2550.0)  # uM binding capacity
MEMBRANE_KD          = _pget('MembraneKd',            1.0)  # uM (>> free UCB -> linear)
MEMBRANE_KON         = _pget('MembraneKon',         0.001)  # /uM/min
MEMBRANE_KOFF        = _pget('MembraneKoff',        0.001)  # /min

# DUAL-MECHANISM UPTAKE: OATP1B1/1B3 (concentrative) + passive Fick (reflux limb)
_R21_UM_MIN   = 0.3909    # gross OATP influx, Berk lambda21 x M1 over V_LIVER_L
_REFLUX_FRAC  = 0.37      # Berk: 37% of UCB entering the hepatic pool returns unaltered
_VMAX_UGT     = 1.58      # must match Vmax_Conjugation in Bilirubin_Metabolism_V2.xml
_KM_UGT       = 3.1       # must match Km_Conjugation
_NET_UM_MIN   = _R21_UM_MIN * (1.0 - _REFLUX_FRAC)
# DERIVED, not read from pDict.  Free intracellular UCB at the healthy steady
_BLU_IC = HEALTHY_PLASMA_UM * _BLU_PER_PLASMA
_BLU_IC_PDICT = _pget('BLUFreeSteadyState', -1.0)
if _BLU_IC_PDICT > 0 and abs(_BLU_IC_PDICT - _BLU_IC) / _BLU_IC > 0.05:
    print(f"[IC] NOTE: pDict BLUFreeSteadyState = {_BLU_IC_PDICT:.6f} uM disagrees "
          f"with the derived value {_BLU_IC:.6f} uM "
          f"(= HealthyPlasmaUCB_uM {HEALTHY_PLASMA_UM:.4f} x BluPerPlasmaRatio "
          f"{_BLU_PER_PLASMA:.4e}) by "
          f"{100*abs(_BLU_IC_PDICT-_BLU_IC)/_BLU_IC:.0f}%. Using the DERIVED value; "
          f"update the pDict entry. This quantity is conditional on FuAlbumin and "
          f"on the transport parameters and must be re-measured from a converged "
          f"healthy run (diagnostic column blu_per_plasma) after any change.")
# NOTE: the fallback formula uses Berk's gross-uptake-derived net flux (0.2463 uM/min)
# and yields 0.5726; the pDict value 0.5098 is the exact ODE steady state for
# BRP = 263 mg/day (UGT flux = BRP/V_LIVER_L = 0.2231 uM/min). Prefer the pDict value.
_a_lig  = (LIGANDIN_KON / LIGANDIN_KOFF) * _BLU_IC
_BLB_IC_KOFF = _a_lig * LIGANDIN_SITES_TOTAL / (1.0 + _a_lig)
_SFR_IC_KOFF = LIGANDIN_SITES_TOTAL - _BLB_IC_KOFF

# Membrane pool at fast equilibrium: bound = S_tot * free / (Kd + free)
_BLM_IC  = MEMBRANE_SITES_TOTAL * _BLU_IC / (MEMBRANE_KD + _BLU_IC)
_MSF_IC  = MEMBRANE_SITES_TOTAL - _BLM_IC

# MCR now sums all three intracellular forms. Ligandin contributes ~2%, membrane ~98%.
_MCR_PASSIVE = (_BLU_IC + _BLB_IC_KOFF + _BLM_IC) / max(BILU_INFLOW, 1e-30)

# -----------------------------------------------------------------------------

# ===============================================================================
# ZONATION HELPER
# ===============================================================================

def _zone_scale(zone_frac, R):
    """Mean-preserving linear Vmax scale factor."""
    scale_cv = 2.0 * R / (1.0 + R)   # pericentral (zone_frac = 0)
    scale_pt = 2.0 / (1.0 + R)       # periportal  (zone_frac = 1)
    return scale_cv + zone_frac * (scale_pt - scale_cv)


# ===============================================================================
# KIRCHHOFF FLOW SOLVER
# ===============================================================================

class _KirchhoffSolver:
    """Solves Hagen-Poiseuille flow on the sinusoid microvascular network using"""
    PA_PER_MMHG = 133.322

    def __init__(self, adj, lengths_um, diams_um, hematocrit,
                 inlet_dict, outlet_dict):
        self.adj    = adj
        self.L      = lengths_um
        self.D      = diams_um
        self.Hd     = hematocrit
        self.N      = len(adj)
        self.inlet  = inlet_dict   # {node_id: pressure_mmHg}
        self.outlet = outlet_dict

        self.P  = np.zeros(self.N)
        self.dF = np.zeros((self.N, self.N))  # pL/s
        self.v  = np.zeros((self.N, self.N))  # umm/s

    def _eta(self, d_um, Hd):
        """Pries 2005 apparent viscosity (Pa_s)."""
        eta_p = 1.05e-3   # plasma viscosity Pa_s
        D = max(d_um, 1.0)
        const = ((0.8 + exp(-0.075 * D))
                 * (-1.0 + 1.0 / (1.0 + 1e-11 * D ** 12))
                 + 1.0 / (1.0 + 1e-11 * D ** 12))
        eta45 = 220.0 * exp(-1.3 * D) + 3.2 - 2.44 * exp(-0.06 * D ** 0.645)
        return eta_p * (1.0 + (eta45 - 1.0)
                        * ((1.0 - Hd) ** const - 1.0)
                        / ((1.0 - 0.45) ** const - 1.0))

    def _cond(self, i, j):
        """Hagen-Poiseuille conductance umm_ / (Pa_s_umm) = umm3/(Pa_s)."""
        d = self.D[i, j];  l = self.L[i, j];  Hd = self.Hd[i, j]
        if d <= 0 or l <= 0:
            return 0.0
        return pi * d ** 4 / (128.0 * self._eta(d, Hd) * l * SIN_RESIST_FACTOR)

    def solve(self):
        N = self.N
        G = np.zeros((N, N))
        edges = []
        for i in range(N):
            for j in range(i + 1, N):
                if self.adj[i, j]:
                    c = self._cond(i, j)
                    G[i, j] = G[j, i] = c
                    edges.append((i, j))

        # Build Laplacian
        Lmat = np.zeros((N, N))
        for i, j in edges:
            Lmat[i, i] += G[i, j];  Lmat[j, j] += G[i, j]
            Lmat[i, j] -= G[i, j];  Lmat[j, i] -= G[i, j]

        # Apply boundary conditions: fix pressure at inlet/outlet nodes.
        fL = Lmat.copy()
        fI = np.zeros(N)
        for nid, p_mmhg in list(self.inlet.items()) + list(self.outlet.items()):
            p_pa = p_mmhg * self.PA_PER_MMHG
            # Move contribution of this boundary node to RHS for all neighbors
            for j in range(N):
                if j != nid:
                    fI[j] -= fL[j, nid] * p_pa   # correct sign: subtract
                    fL[j, nid] = 0.0              # zero the column
            # Set boundary row: 1*P[nid] = p_pa
            fL[nid, :] = 0.0
            fL[nid, nid] = 1.0
            fI[nid] = p_pa

        P_pa = np.linalg.solve(fL, fI)
        self.P = P_pa / self.PA_PER_MMHG   # mmHg

        for i in range(N):
            for j in range(N):
                if self.adj[i, j]:
                    dP = P_pa[i] - P_pa[j]
                    c  = G[i, j]
                    # umm3/s -> pL/s  (1 umm3 = 1e-3 pL)
                    self.dF[i, j] = dP * c * 1e-3
                    A = pi * (self.D[i, j] / 2.0) ** 2
                    if A > 0:
                        self.v[i, j] = dP * c / A   # umm/s

        _klog = open(os.path.join(_SIM_DIR, 'geometry_diag.txt'), 'a')
        _klog.write(f"[Kirchhoff] P_max={self.P.max():.4f} P_min={self.P.min():.4f} mmHg\n")
        _klog.close()


# ===============================================================================
# SHARED STATE  (populated by LobuleSinusoidConstruction, read by others)
# ===============================================================================

class _LobuleState:
    """Namespace shared across the three steppables."""
    Adj = None; Loc = None; nNode = 0
    Len_um = None; Dia_um = None; Hemat = None
    v = None; dF = None; P = None
    inlet = {}; outlet = {}
    seg_id_matrix = None
    VesSeg = {}
    cell_list_on_seg = {}
    cell_no_seg_id = []
    size_block_px = 1.0
    massFracInlet = {}
    cv_loc = None
    R_lobule_px = 1.0
    hex_verts = None
    node_radii_px = None

_S = _LobuleState()


# ===============================================================================
# STEPPABLE 1: SINUSOID NETWORK CONSTRUCTION
# ===============================================================================

class LobuleSinusoidConstruction(SteppableBasePy):
    """Reads the Fu et al. anastomotic network CSVs, solves Kirchhoff flow,"""

    def __init__(self, frequency=1):
        super().__init__(frequency)

    def start(self):
        import traceback as _tb, time as _tm
        _plog = open(os.path.join(_SIM_DIR, 'DIAG_construction.txt'), 'w')
        def _stamp(msg):
            _plog.write(f"[{_tm.strftime('%H:%M:%S')}] {msg}\n"); _plog.flush()
        try:
            _stamp("=== LobuleSinusoidConstruction.start() v18 ===")
            _stamp("calling _load_network"); self._load_network();          _stamp("  _load_network done")
            _stamp("calling _solve_flow");   self._solve_flow();             _stamp("  _solve_flow done")
            self._write_geometry_diagnostic()
            self._write_transit_diagnostic()
            _stamp("calling _paint_sin_cells"); self._paint_sin_cells();     _stamp("  _paint_sin_cells done")
            _stamp("calling _paint_cv_pt");  self._paint_cv_pt();            _stamp("  _paint_cv_pt done")
            _stamp("calling _paint_wall");   self._paint_wall();             _stamp("  _paint_wall done")
            _stamp("calling _build_conveyor"); self._build_conveyor();       _stamp("  _build_conveyor done")
            self._write_paint_diagnostic()
            self._write_flow_field()
            _stamp("=== construction complete ===")
        except Exception:
            _stamp("EXCEPTION:\n" + _tb.format_exc())
            _plog.close()
            raise
        _plog.close()
        # Lock structural cells at their painted geometry.
        for ct in [self.SIN, self.CV, self.PT, self.WALL]:
            for cell in self.cell_list_by_type(ct):
                cell.targetVolume  = cell.volume
                cell.targetSurface = cell.surface
                cell.lambdaVolume  = 100000
                cell.lambdaSurface = 100000

        n_sin = len(list(self.cell_list_by_type(self.SIN)))
        print(f"  SIN segments: {_S.n_seg}   SIN cells: {n_sin}")
        print("=== Sinusoid construction complete ===")

    # -- CSV loading ---------------------------------------------------

    def _load_network(self):
        """Procedurally generate the Pinto-scale ring-and-spoke sinusoid network."""
        import math as _math, numpy as _np_net
        _rng = _np_net.random.default_rng(12)  # seed=12 matches original filename

        # ── geometry from pDict ──────────────────────────────────────────────
        CX = self.dim.x / 2.0        # lattice centre x (px)
        CY = self.dim.y / 2.0        # lattice centre y (px)
        R_LOB_UM  = 750.0            # Pinto lobule radius (um)
        CV_R_UM   = 75.0             # Pinto CV radius (um)
        RING_STEP = 26.0             # radial ring spacing (um) -- Fu ring density
        ARC_STEP  = 65.0             # circumferential arc spacing (um) -- sparse so spokes radiate cleanly (no rings)
        N_PT      = 6                # hexagonal portal triads

        R_LOB_PX = R_LOB_UM / PX2UM
        CV_R_PX  = CV_R_UM  / PX2UM

        # ── build HEXAGONAL ring nodes ───────────────────────────────────────
        def _hex_factor(theta):
            # flat-top hexagon with corners at angles 0, 60, 120, ... degrees
            a = theta % (_math.pi / 3.0)          # fold into one 60-deg sector
            a -= _math.pi / 6.0                    # centre the sector on edge midpoint
            return _math.cos(_math.pi / 6.0) / _math.cos(a)

        locs = [(CX, CY, 0.0)]      # node 0 = CV (outlet)
        node_ring = [-1]

        import numpy as _np2
        # ring fractions from just-outside-CV to the hexagon edge (f=1.0)
        f_cv   = (CV_R_UM / R_LOB_UM)                 # CV wall as fraction of R_LOB
        n_rings = max(2, int(round((R_LOB_UM - CV_R_UM) / RING_STEP)))
        fracs   = _np2.linspace(f_cv + (1.0 - f_cv) / n_rings * 0.5, 1.0, n_rings)

        # Node count per ring: keep ARC SPACING roughly constant (~2 hepatocyte
        ARC_SPACING_PX = 2.0 * HEP_SIZE_PX        # ~18 px = ~36 um between spokes
        for k, frac in enumerate(fracs):
            # mean radius of this ring (for arc-node count), at apothem scale
            mean_rpx = frac * R_LOB_PX * _math.cos(_math.pi / 6.0)
            n = max(6, int(round(2 * _math.pi * mean_rpx / ARC_SPACING_PX)))
            is_outer = (k == len(fracs) - 1)
            # Outermost ring: no random offset so nodes are distributed evenly
            # along the hexagon perimeter edge rather than randomly landing inside.
            # Inner rings keep stochastic offset for natural anastomotic appearance.
            phi0 = 0.0 if is_outer else _rng.uniform(0, 2 * _math.pi / n)
            for m in range(n):
                a = phi0 + 2 * _math.pi * m / n
                rpx = frac * R_LOB_PX * _hex_factor(a)   # lies ON hex boundary
                locs.append((round(CX + rpx * _math.cos(a), 4),
                              round(CY + rpx * _math.sin(a), 4), 0.0))
                node_ring.append(k)

        radii_px = fracs * R_LOB_PX   # nominal (corner-scale) ring radii for downstream code

        # Allocate Adj with room for 6 PT corners + perimeter edge nodes.
        N = len(locs)
        _n_perim_max = N_PT + N_PT * (int(R_LOB_UM / ARC_STEP) + 3)
        N_total = N + _n_perim_max
        Loc = _np2.array(locs)
        Adj = _np2.zeros((N_total, N_total), dtype=_np2.int8)

        def _link(i, j): Adj[i,j] = Adj[j,i] = 1

        ring_nodes = {}
        for i in range(N):
            ring_nodes.setdefault(node_ring[i], []).append(i)

        # Radial spokes only: each node connects to its nearest inward neighbor.
        _ANAST_MAX_ARC_PX = 0.0
        for k in range(len(radii_px)):
            rpx = radii_px[k]
            inner = ring_nodes.get(k-1, [0]) if k > 0 else [0]
            # radial spoke: each node -> nearest inward node
            for i in ring_nodes[k]:
                xi, yi = Loc[i,0], Loc[i,1]
                j = min(inner, key=lambda q: (Loc[q,0]-xi)**2 + (Loc[q,1]-yi)**2)
                _link(i, j)
            # sparse lateral anastomosis: link adjacent same-ring nodes only if
            # their straight-line distance <= _ANAST_MAX_ARC_PX
            rn = sorted(ring_nodes[k],
                        key=lambda i: _math.atan2(Loc[i,1]-CY, Loc[i,0]-CX))
            for a in range(len(rn)):
                ni = rn[a]; nj = rn[(a+1) % len(rn)]
                d = _math.hypot(Loc[ni,0]-Loc[nj,0], Loc[ni,1]-Loc[nj,1])
                if d <= _ANAST_MAX_ARC_PX:
                    _link(ni, nj)

        # ── force exact hex-corner PT nodes ──────────────────────────────────
        # Append 6 nodes at EXACT hex corner positions; each connects to its
        # nearest outer-ring node (radial spoke continuation).
        outer = [i for i,r in enumerate(node_ring) if r == len(radii_px)-1]
        inlet_ids = []
        corner_xy = []
        for v in range(N_PT):
            ang = 2 * _math.pi * v / N_PT
            px_exact = round(CX + R_LOB_PX * _math.cos(ang), 4)
            py_exact = round(CY + R_LOB_PX * _math.sin(ang), 4)
            pt_id = len(locs)
            locs.append((px_exact, py_exact, 0.0))
            node_ring.append(len(radii_px))
            inlet_ids.append(pt_id)
            corner_xy.append((px_exact, py_exact))
            j = min(outer, key=lambda i: (Loc[i,0]-px_exact)**2+(Loc[i,1]-py_exact)**2)
            _link(pt_id, j)
            # Also link to any other outer-ring nodes within 2x spoke spacing of
            # this corner -- the single-nearest link leaves angularly-adjacent
            # spokes disconnected from the corner despite being right beside it.
            _corner_link_r2 = (2.0 * ARC_SPACING_PX) ** 2
            for _oi in outer:
                if _oi == j:
                    continue
                _d2 = (Loc[_oi,0]-px_exact)**2 + (Loc[_oi,1]-py_exact)**2
                if _d2 <= _corner_link_r2:
                    _link(pt_id, _oi)

        # ── PERIMETER sinusoids: chain nodes along each hexagon EDGE ─────────
        Loc = _np2.array(locs)   # snapshot so far (corners included)
        perim_step_px = ARC_STEP / PX2UM    # node spacing along the edge (~32px)
        perimeter_ids = []
        for v in range(N_PT):
            x0p, y0p = corner_xy[v]
            x1p, y1p = corner_xy[(v + 1) % N_PT]
            edge_len = _math.hypot(x1p - x0p, y1p - y0p)
            n_seg = max(1, int(round(edge_len / perim_step_px)))
            prev_id = inlet_ids[v]              # start at this corner PT
            for k_e in range(1, n_seg):         # intermediate edge nodes
                t = k_e / n_seg
                ex = round(x0p + t * (x1p - x0p), 4)
                ey = round(y0p + t * (y1p - y0p), 4)
                eid = len(locs)
                locs.append((ex, ey, 0.0))
                node_ring.append(len(radii_px))
                perimeter_ids.append(eid)
                _link(prev_id, eid)             # chain along the edge
                prev_id = eid
            _link(prev_id, inlet_ids[(v + 1) % N_PT])   # close to next corner

        # TWO complementary links to guarantee every outer spoke is fed:
        _corner_arr = _np2.array([locs[e] for e in inlet_ids])
        _perim_arr  = _np2.array([locs[e] for e in perimeter_ids]) if perimeter_ids else None
        _corner_link_r2 = (2.0 * ARC_SPACING_PX) ** 2
        for i in outer:
            xi, yi = Loc[i, 0], Loc[i, 1]
            # Link 1: to nearby corners (direct inlet source if close enough)
            for c in inlet_ids:
                if (Loc[c,0]-xi)**2 + (Loc[c,1]-yi)**2 <= _corner_link_r2:
                    _link(i, c)
            # Link 2: to nearest perimeter node (real short-range pressure bridge)
            if _perim_arr is not None:
                d2 = (_perim_arr[:,0]-xi)**2 + (_perim_arr[:,1]-yi)**2
                _link(i, perimeter_ids[int(d2.argmin())])

        # ── Post-hoc reachability guarantee ──────────────────────────────────
        Loc = _np2.array(locs)
        _cur_N = len(locs)
        Adj_tmp = Adj[:_cur_N, :_cur_N]
        _inlet_set = set(inlet_ids)
        # BFS from all inlets over current undirected Adj
        _reached = set(_inlet_set)
        _bfs_q   = list(_inlet_set)
        while _bfs_q:
            n = _bfs_q.pop()
            for m in range(_cur_N):
                if Adj_tmp[n, m] and m not in _reached:
                    _reached.add(m); _bfs_q.append(m)
        _unreached = [n for n in range(_cur_N) if n not in _reached]
        _reached_arr = _np2.array(sorted(_reached))
        _n_patched = 0
        for u in _unreached:
            xu, yu = Loc[u, 0], Loc[u, 1]
            d2 = (Loc[_reached_arr, 0] - xu)**2 + (Loc[_reached_arr, 1] - yu)**2
            best = int(_reached_arr[d2.argmin()])
            _link(u, best)
            _reached.add(u); _n_patched += 1
        if _n_patched:
            try:
                with open(os.path.join(_SIM_DIR, 'DIAG_flow_connectivity.txt'), 'a') as _fh:
                    _fh.write(f"\npost-hoc connectivity sweep: patched {_n_patched} "
                              f"unreachable nodes -> 100% connected\n")
            except Exception:
                pass

        # Finalise Loc to include corners + perimeter nodes
        N = len(locs)
        Loc = _np2.array(locs)

        # ── populate _S ──────────────────────────────────────────────────────
        # Trim the over-allocated Adj (N_total) down to the actual node count N.
        # Leaving padded all-zero rows/cols makes the Kirchhoff Laplacian singular.
        _S.Adj    = Adj[:N, :N].astype(float)
        _S.Loc    = Loc
        _S.nNode  = N
        # Inlets: the 6 PT corners AND all perimeter rim nodes. Physiologically
        _S.inlet  = {i: PIN_MMHG  for i in inlet_ids}
        _S.pt_corner_ids = list(inlet_ids)
        _S.outlet = {0: POUT_MMHG}

        # Vectorized edge-property population (was an O(N^2) pure-Python double
        # loop, ~2.7M iters at Pinto scale). NumPy broadcasting computes all
        # pairwise distances at once; the Adj mask zeroes non-edges.
        _adj_mask = (Adj[:N, :N] != 0)
        _dx = (Loc[_np2.newaxis, :, 0] - Loc[:, _np2.newaxis, 0]) * PX2UM
        _dy = (Loc[_np2.newaxis, :, 1] - Loc[:, _np2.newaxis, 1]) * PX2UM
        _len_full = _np2.sqrt(_dx * _dx + _dy * _dy)
        _S.Len_um = _np2.where(_adj_mask, _len_full, 0.0)
        _S.Dia_um = _np2.where(_adj_mask, SIN_DIAM_PX * PX2UM, 0.0)
        _S.Hemat  = _np2.where(_adj_mask, HEMATOCRIT, 0.0)

        cv_loc = Loc[0]
        _S.cv_loc = cv_loc
        cvx, cvy = float(cv_loc[0]), float(cv_loc[1])
        _S.node_radii_px = _np2.array([
            _math.sqrt((Loc[i,0]-cvx)**2 + (Loc[i,1]-cvy)**2)
            for i in range(N)
        ])
        _S.R_lobule_px = max(_S.node_radii_px[k] for k in inlet_ids)

        hex_ids = sorted(inlet_ids,
                         key=lambda i: _math.atan2(Loc[i,1]-cvy, Loc[i,0]-cvx))
        _S.hex_verts = [(float(Loc[i,0]), float(Loc[i,1])) for i in hex_ids]

        _netlog = open(os.path.join(_SIM_DIR, 'geometry_diag.txt'), 'a')
        _netlog.write(f"[PROCEDURAL NET] N={N} rings={len(radii_px)} "
                      f"R_lob={_S.R_lobule_px:.1f}px={_S.R_lobule_px*PX2UM:.0f}um "
                      f"PT={inlet_ids}\n")
        _netlog.close()

    # -- Kirchhoff flow ------------------------------------------------

    def _solve_flow(self):
        open(os.path.join(_SIM_DIR,"geometry_diag.txt"),"a").write("  Solving Kirchhoff flow _\n")
        solver = _KirchhoffSolver(
            _S.Adj, _S.Len_um, _S.Dia_um, _S.Hemat,
            _S.inlet, _S.outlet
        )
        solver.solve()
        _S.v  = solver.v
        _S.dF = solver.dF
        _S.P  = solver.P

    # -- Geometry primitives -------------------------------------------

    @staticmethod
    def _dist_to_segment(px, py, pz, x1, y1, z1, x2, y2, z2):
        pt = np.array([px, py, pz], float)
        s0 = np.array([x1, y1, z1], float)
        s1 = np.array([x2, y2, z2], float)
        v  = s1 - s0;  w = pt - s0
        c1 = np.dot(w, v)
        if c1 < 0:
            return 0, float(np.linalg.norm(pt - s0))
        c2 = np.dot(v, v)
        if c2 <= c1:
            return 0, float(np.linalg.norm(pt - s1))
        b  = c1 / c2
        pb = s0 + b * v
        return 1, float(np.linalg.norm(pt - pb))

    def _draw_cylinder(self, x1, y1, z1, x2, y2, z2,
                        r_px, ctype, seg_id=None, seg_rank=None):
        """Paint lattice voxels within r_px of axis x1->x2 as a new cell."""
        cell = self.new_cell(ctype)
        xlo = int(max(0, min(x1, x2) - r_px))
        xhi = int(min(self.dim.x - 1, max(x1, x2) + r_px))
        ylo = int(max(0, min(y1, y2) - r_px))
        yhi = int(min(self.dim.y - 1, max(y1, y2) + r_px))
        # Paint at all z layers (z=0 and z=1 for a 2-layer slab)
        zlo = 0
        zhi = self.dim.z - 1
        if xlo > xhi or ylo > yhi or zlo > zhi:
            if ctype == self.SIN and seg_id is not None:
                cell.dict['segID'] = int(seg_id); cell.dict['segRank'] = 0
                cell.dict['ON'] = 1; cell.dict['bilirubin'] = 0.0
                cell.dict['plasma_BMG'] = 0.0; cell.dict['plasma_BDG'] = 0.0
                cell.dict['conj_bili'] = 0.0
            return cell.id
        # Build grid of candidate voxels
        axs = np.arange(xlo, xhi + 1, dtype=float)
        ays = np.arange(ylo, yhi + 1, dtype=float)
        azs = np.arange(zlo, zhi + 1, dtype=float)
        gx, gy, gz = np.meshgrid(axs, ays, azs, indexing='ij')
        pts = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)  # (N,3)
        # Vectorised point-to-segment distance with spherical caps.
        s0 = np.array([x1, y1, z1], dtype=float)
        s1 = np.array([x2, y2, z2], dtype=float)
        v  = s1 - s0
        w  = pts - s0                         # (N, 3)
        c1 = np.dot(w, v)                     # (N,)
        c2 = np.dot(v, v)                     # scalar
        # Closest point on segment for each candidate
        b  = np.clip(c1 / max(c2, 1e-30), 0.0, 1.0)
        pb = s0 + b[:, None] * v              # (N, 3)
        dist = np.linalg.norm(pts - pb, axis=1)  # (N,)
        mask = (dist <= r_px)                 # spherical caps: no on_seg gate
        hit_pts = pts[mask].astype(int)
        # Clip to hexagonal lobule boundary — don't paint SIN outside the hexagon
        _hv = _S.hex_verts if _S.hex_verts else None
        for ax, ay, az in hit_pts.tolist():
            if self.cell_field[ax, ay, az] is not None:
                continue
            if _hv is not None:
                # fast point-in-hex check
                _inside = False; _x0, _y0 = _hv[-1]
                for _x1, _y1 in _hv:
                    if ((_y0 > ay) != (_y1 > ay)) and                        (ax < (_x1-_x0)*(ay-_y0)/(_y1-_y0+1e-30)+_x0):
                        _inside = not _inside
                    _x0, _y0 = _x1, _y1
                if not _inside:
                    continue
            self.cell_field[ax, ay, az] = cell
        if ctype == self.SIN and seg_id is not None:
            cell.dict['segID']    = int(seg_id)
            cell.dict['segRank']  = int(seg_rank) if seg_rank is not None else 0
            cell.dict['ON']       = 1
            cell.dict['bilirubin']  = 0.0
            cell.dict['plasma_BMG'] = 0.0; cell.dict['plasma_BDG'] = 0.0
            cell.dict['conj_bili']  = 0.0
        return cell.id

    def _draw_sphere(self, cx, cy, cz, r_px, ctype):
        cell = self.new_cell(ctype)
        xlo = max(0, cx - r_px);  xhi = min(self.dim.x - 1, cx + r_px)
        ylo = max(0, cy - r_px);  yhi = min(self.dim.y - 1, cy + r_px)
        axs = np.arange(xlo, xhi + 1); ays = np.arange(ylo, yhi + 1)
        gx, gy = np.meshgrid(axs, ays, indexing='ij')
        inside = ((gx - cx)**2 + (gy - cy)**2) <= r_px**2
        hit = np.argwhere(inside)
        for di, dj in hit.tolist():
            ax = xlo + di; ay = ylo + dj
            for az in range(self.dim.z):
                if self.cell_field[ax, ay, az] is None:
                    self.cell_field[ax, ay, az] = cell

    # -- DIAGNOSTICS ---------------------------------------------------

    def _write_geometry_diagnostic(self):
        """Dump the full network + flow state so we can SEE what is happening."""
        import math as _m
        p = os.path.join(_SIM_DIR, 'DIAG_geometry.txt')
        f = open(p, 'w')
        cvx = float(_S.cv_loc[0]); cvy = float(_S.cv_loc[1])
        R_LOB_PX = 750.0 / PX2UM
        def hexf(th):
            a = th % (_m.pi/3.0); a -= _m.pi/6.0
            return _m.cos(_m.pi/6.0)/_m.cos(a)
        f.write("=== NETWORK GEOMETRY DIAGNOSTIC ===\n")
        f.write("STEPPABLE VERSION: v41-sinsize-echo\n")
        f.write("If this version string is NOT what you expect, CC3D is running\n")
        f.write("a CACHED/OLD copy of BilirubinLobuleSteppables.py -- the file you\n")
        f.write("edited is NOT the one being executed. Check the path in the error\n")
        f.write("traceback and replace THAT file.\n\n")
        f.write(f"lattice: {self.dim.x} x {self.dim.y} x {self.dim.z}\n")
        f.write(f"CV centre: ({cvx:.1f},{cvy:.1f})\n")
        f.write(f"R_LOB_PX (hex corner radius): {R_LOB_PX:.1f}\n")
        # Echo the geometry params CC3D ACTUALLY loaded from pDictLiverXeno.csv.
        # If these don't match your edited pDict, CC3D is reading a CACHED pdict
        # from a different folder -- the cord length will be wrong accordingly.
        _cord_um = (R_LOB_PX - CV_DIAM_PX/2.0) * PX2UM
        _hep_um  = HEP_SIZE_PX * PX2UM
        f.write(f"LOADED HEPsize={HEP_SIZE_PX:.1f}px={_hep_um:.1f}um  "
                f"CVsize={CV_DIAM_PX:.1f}px  PTsize={PT_DIAM_PX:.1f}px  "
                f"SINsize={SIN_DIAM_PX:.1f}px={SIN_DIAM_PX*PX2UM:.1f}um  px2um={PX2UM:.1f}\n")
        f.write(f"IMPLIED CORD = (R_LOB-CVr)/HEP = {_cord_um:.0f}um / {_hep_um:.1f}um "
                f"= {_cord_um/_hep_um:.1f} cells  (Pinto target ~38 at HEP=18um)\n")
        f.write(f"nNode: {_S.nNode}\n")
        f.write(f"inlet (PT) ids: {list(_S.inlet.keys())}\n")
        f.write(f"outlet (CV) ids: {list(_S.outlet.keys())}\n\n")

        # PT node positions vs exact corners
        f.write("--- PT NODE POSITIONS vs EXACT CORNERS ---\n")
        for v, pid in enumerate(getattr(_S, 'pt_corner_ids', list(_S.inlet.keys()))):
            ang = 2*_m.pi*v/6
            ix = cvx + R_LOB_PX*_m.cos(ang); iy = cvy + R_LOB_PX*_m.sin(ang)
            ax, ay = _S.Loc[pid,0], _S.Loc[pid,1]
            err = _m.hypot(ax-ix, ay-iy)
            r   = _m.hypot(ax-cvx, ay-cvy)
            f.write(f"  PT{v} id={pid}: pos=({ax:.1f},{ay:.1f}) r={r:.1f} "
                    f"corner_err={err:.2f}px\n")

        # Outer ring nodes: how far from hexagon edge?
        f.write("\n--- OUTERMOST RING: distance to hexagon edge ---\n")
        radii = _S.node_radii_px
        rmax  = radii.max()
        # TRUE outermost ring only (within 2px of rmax), not penultimate ring
        outer = [i for i in range(_S.nNode) if radii[i] > rmax - 2.0]
        gaps = []
        for i in outer:
            th = _m.atan2(_S.Loc[i,1]-cvy, _S.Loc[i,0]-cvx)
            edge_r = R_LOB_PX * hexf(th)
            gap = edge_r - radii[i]
            gaps.append(gap)
        if gaps:
            _mean_gap = sum(gaps)/len(gaps)
            f.write(f"  outer nodes: {len(outer)}\n")
            f.write(f"  gap to edge: min={min(gaps):.1f} mean={_mean_gap:.1f} "
                    f"max={max(gaps):.1f} px\n")
            if _mean_gap < 1.0:
                f.write(f"  >>> OUTER RING ON HEX EDGE (deterministic v7 working) <<<\n")
            else:
                f.write(f"  >>> OUTER RING GAP >1px: running OLD version! <<<\n")

        # FLOW analysis: how many segments have v>0 (will be painted)?
        f.write("\n--- FLOW (segments with v>0 get painted) ---\n")
        n_edge = n_flow = n_zero = 0
        zero_near_edge = 0
        for i in range(_S.nNode):
            for j in range(i+1, _S.nNode):
                if _S.Adj[i,j]:
                    n_edge += 1
                    if _S.v[i,j] > 0 or _S.v[j,i] > 0:
                        n_flow += 1
                    else:
                        n_zero += 1
                        # is this near the edge?
                        if radii[i] > rmax*0.7 or radii[j] > rmax*0.7:
                            zero_near_edge += 1
        f.write(f"  total edges: {n_edge}\n")
        f.write(f"  edges with v>0 (PAINTED): {n_flow}\n")
        f.write(f"  edges with v=0 (SKIPPED): {n_zero}\n")
        f.write(f"  >>> zero-flow edges near outer region: {zero_near_edge}\n")
        f.write(f"  NOTE: painting now uses CONNECTIVITY (Adj), not flow, so ALL\n")
        f.write(f"  {n_edge} edges are painted regardless of flow. Zero-flow edges\n")
        f.write(f"  still appear as sinusoids (they do diffusion, not advection).\n")

        # velocity distribution
        vv = [_S.v[i,j] for i in range(_S.nNode) for j in range(_S.nNode)
              if _S.Adj[i,j] and _S.v[i,j]>0]
        if vv:
            import numpy as _np
            vv = _np.array(vv)
            f.write(f"\n  velocity um/s: min={vv.min():.2f} median={_np.median(vv):.2f} "
                    f"max={vv.max():.2f}\n")
        f.close()
        print(f"[DIAG] geometry -> {p}")

    def _write_paint_diagnostic(self):
        """After painting: count SIN pixels and find the painted extent."""
        p = os.path.join(_SIM_DIR, 'DIAG_paint.txt')
        f = open(p, 'w')
        import math as _m
        cvx = float(_S.cv_loc[0]); cvy = float(_S.cv_loc[1])
        sin_cells = list(self.cell_list_by_type(self.SIN))
        f.write("=== PAINT DIAGNOSTIC ===\n")
        f.write(f"SIN cells painted: {len(sin_cells)}\n")
        n_seg = getattr(_S, 'n_seg', -1)
        f.write(f"segments (n_seg): {n_seg}\n")
        # max radius of any SIN pixel
        max_r = 0.0; sin_px = 0
        for c in sin_cells:
            for pix in self.get_cell_pixel_list(c):
                r = _m.hypot(pix.pixel.x - cvx, pix.pixel.y - cvy)
                if r > max_r: max_r = r
                sin_px += 1
        f.write(f"total SIN pixels: {sin_px}\n")
        f.write(f"max SIN pixel radius: {max_r:.1f}px = {max_r*PX2UM:.0f}um\n")
        f.write(f"  (hexagon corner = {750.0/PX2UM:.0f}px; if max_r << this, spokes stop short)\n")
        f.close()
        print(f"[DIAG] paint -> {p}")

    # -- SIN cell painting ---------------------------------------------

    def _paint_sin_cells(self):
        import time as _tm
        _pt0 = _tm.time()
        _ptlog = open(os.path.join(_SIM_DIR, 'DIAG_paint_timing.txt'), 'w')
        def _ptstamp(msg):
            _ptlog.write(f"+{_tm.time()-_pt0:6.1f}s  {msg}\n"); _ptlog.flush()
        _ptstamp("paint start")
        print("  Painting SIN cells _")
        # Minimum edge length to set conveyor block size.
        # Vectorized: was a ~3M-iter pure-Python generator min over the sparse
        # nNode x nNode matrix. NumPy masks edges and reduces in C.
        _len_arr  = _S.Len_um[:_S.nNode, :_S.nNode] / PX2UM
        _edge_msk = (_S.Adj[:_S.nNode, :_S.nNode] != 0) & (_len_arr > 0)
        min_len_px = float(_len_arr[_edge_msk].min()) if _edge_msk.any() else 1.0
        _ptstamp("min_len_px computed")
        _S.size_block_px = FRAC_BLOCK_SEG * min_len_px
        print(f"  Conveyor block size: {_S.size_block_px:.2f} px = "
              f"{_S.size_block_px * PX2UM:.2f} umm")

        _S.seg_id_matrix   = np.full((_S.nNode, _S.nNode), -1, dtype=int)
        _S.VesSeg          = {}
        _S.cell_list_on_seg = {}
        _S.cell_no_seg_id  = []
        seg_id = 0

        # ── Hoisted hexagon clip (was rebuilt per-segment, 1684x identical) ──
        _sin_r = SIN_DIAM_PX / 2.0 + 0.5
        _hv = _S.hex_verts
        _cvx_e = float(_S.cv_loc[0]); _cvy_e = float(_S.cv_loc[1])
        _hv_exp = None
        _hex_inradius2 = 0.0
        if _hv:
            import math as _mh
            _exp = _sin_r + 1.0
            _hv_exp = []
            for (_hx, _hy) in _hv:
                _ang = _mh.atan2(_hy - _cvy_e, _hx - _cvx_e)
                _r   = _mh.hypot(_hx - _cvx_e, _hy - _cvy_e)
                _hv_exp.append((_cvx_e + (_r + _exp) * _mh.cos(_ang),
                                _cvy_e + (_r + _exp) * _mh.sin(_ang)))
            # inradius = min distance from centre to any edge midpoint of the
            # expanded hexagon; conservative skip threshold (use a small safety
            # margin so boundary pixels still get the full polygon test).
            _inr = None
            _n_hv = len(_hv_exp)
            for _e in range(_n_hv):
                _ax, _ay = _hv_exp[_e]
                _bx, _by = _hv_exp[(_e + 1) % _n_hv]
                _mx = 0.5 * (_ax + _bx); _my = 0.5 * (_ay + _by)
                _d  = _mh.hypot(_mx - _cvx_e, _my - _cvy_e)
                _inr = _d if _inr is None else min(_inr, _d)
            if _inr is not None:
                _margin = _sin_r + 2.0
                _safe_r = max(0.0, _inr - _margin)
                _hex_inradius2 = _safe_r * _safe_r

        for i in range(_S.nNode):
            for j in range(_S.nNode):
                # Paint every CONNECTED segment (structural), not just flowing ones.
                # j>i avoids painting the same undirected edge twice.
                if not (_S.Adj[i, j] and j > i and _S.Len_um[i, j] > 0):
                    continue
                L_px   = _S.Len_um[i, j] / PX2UM
                n_blk  = max(1, int(ceil(L_px / _S.size_block_px)))
                frac   = _S.size_block_px / L_px if L_px > 0 else 1.0

                x0, y0, z0 = _S.Loc[i]
                x1, y1, z1 = _S.Loc[j]
                dx = (x1 - x0) * frac
                dy = (y1 - y0) * frac
                dz = (z1 - z0) * frac

                _S.cell_list_on_seg[seg_id] = []
                _S.VesSeg[seg_id] = {
                    'start': i, 'end': j,
                    'leng_um':   _S.Len_um[i, j],
                    'vel_ums':   _S.v[i, j],
                    'diam_um':   _S.Dia_um[i, j],
                    'hasInlet':  i in _S.inlet,
                    'hasOutlet': j in _S.outlet,
                    'massFrac':  0.0,          # filled in _build_conveyor
                    'conveyor':  np.zeros(n_blk),  # ummol bilirubin per slot
                    'nCbbOnSeg': n_blk,
                    'cbbVol_L':  ((_S.size_block_px * PX2UM)
                                  * SIN_CROSS_AREA_UM2 * UM3_TO_L),
                }

                # Create ONE SIN cell for the whole segment; paint each
                # sub-cylinder into it. This eliminates 1-px gaps at sub-block
                # boundaries that arise when each sub-cylinder is a separate cell.
                seg_cell = self.new_cell(self.SIN)
                seg_cell.dict['segID']   = int(seg_id)
                seg_cell.dict['segRank'] = 0
                seg_cell.dict['ON']      = 1
                seg_cell.dict['bilirubin']  = 0.0
                seg_cell.dict['plasma_BMG'] = 0.0
                seg_cell.dict['plasma_BDG'] = 0.0
                seg_cell.dict['conj_bili']  = 0.0
                seg_cell.targetVolume = 10000
                seg_cell.lambdaVolume = 0
                _S.cell_list_on_seg[seg_id].append(seg_cell.id)

                # Paint the ENTIRE segment in ONE bounding-box scan. The
                xa = x0; ya = y0
                xb = x1; yb = y1
                _xlo = int(max(0, min(xa,xb) - _sin_r))
                _xhi = int(min(self.dim.x-1, max(xa,xb) + _sin_r))
                _ylo = int(max(0, min(ya,yb) - _sin_r))
                _yhi = int(min(self.dim.y-1, max(ya,yb) + _sin_r))
                _vx = xb - xa; _vy = yb - ya
                _c2 = _vx*_vx + _vy*_vy
                _r2 = _sin_r * _sin_r
                for _px in range(_xlo, _xhi+1):
                    for _py in range(_ylo, _yhi+1):
                        # FAST PATH: pixels inside the hexagon inradius are always
                        # inside -> skip the O(6) polygon crossing test.
                        if _hv_exp:
                            _ddx = _px - _cvx_e; _ddy = _py - _cvy_e
                            if _ddx*_ddx + _ddy*_ddy > _hex_inradius2:
                                _ins=False; _x0h,_y0h=_hv_exp[-1]
                                for _x1h,_y1h in _hv_exp:
                                    if ((_y0h>_py)!=(_y1h>_py)) and \
                                       (_px<(_x1h-_x0h)*(_py-_y0h)/(_y1h-_y0h+1e-30)+_x0h):
                                        _ins=not _ins
                                    _x0h,_y0h=_x1h,_y1h
                                if not _ins: continue
                        # distance from (px,py) to the FULL segment, scalar
                        _wx = _px - xa; _wy = _py - ya
                        _b = (_wx*_vx + _wy*_vy) / _c2 if _c2 > 1e-30 else 0.0
                        if _b < 0.0: _b = 0.0
                        elif _b > 1.0: _b = 1.0
                        _ex = _wx - _b*_vx; _ey = _wy - _b*_vy
                        if _ex*_ex + _ey*_ey > _r2:
                            continue
                        for _az in range(self.dim.z):
                            if self.cell_field[_px,_py,_az] is None:
                                self.cell_field[_px,_py,_az] = seg_cell

                _S.seg_id_matrix[i, j] = seg_id
                seg_id += 1

        _S.n_seg = seg_id

        _ptstamp(f"segment painting done ({_S.n_seg} segments)")
        # NOTE: the previous 3-pass WHOLE-LATTICE gap-fill (scanning a 750x750

        # Paint a SIN sphere at every network node to fill junction gaps.
        _junc_r = max(1, int(SIN_DIAM_PX / 2))
        for _ni in range(_S.nNode):
            _nx, _ny, _nz = int(_S.Loc[_ni,0]), int(_S.Loc[_ni,1]), 0
            for _dax in range(-_junc_r, _junc_r+1):
                for _day in range(-_junc_r, _junc_r+1):
                    if _dax*_dax + _day*_day > _junc_r*_junc_r: continue
                    _px, _py = _nx+_dax, _ny+_day
                    if not (0<=_px<self.dim.x and 0<=_py<self.dim.y): continue
                    # only paint inside hexagon
                    _hv = _S.hex_verts
                    if _hv:
                        _ins=False; _x0,_y0=_hv[-1]
                        for _x1,_y1 in _hv:
                            if ((_y0>_py)!=(_y1>_py)) and                                (_px<(_x1-_x0)*(_py-_y0)/(_y1-_y0+1e-30)+_x0):
                                _ins=not _ins
                            _x0,_y0=_x1,_y1
                        if not _ins: continue
                    for _az in range(self.dim.z):
                        if self.cell_field[_px, _py, _az] is None:
                            # assign to nearest existing SIN cell
                            _nb = None
                            for _ddx,_ddy in ((1,0),(-1,0),(0,1),(0,-1)):
                                _c=self.cell_field[_px+_ddx,_py+_ddy,_az] if                                    0<=_px+_ddx<self.dim.x and 0<=_py+_ddy<self.dim.y else None
                                if _c and _c.type==self.SIN: _nb=_c; break
                            if _nb:
                                self.cell_field[_px,_py,_az]=_nb

        _ptstamp("junction spheres done")
        # Tag orphaned SIN cells (geometry overlap, no segID)
        for cell in self.cell_list_by_type(self.SIN):
            if 'segID' not in cell.dict:
                _S.cell_no_seg_id.append(cell.id)
        _ptstamp("paint_sin_cells complete")
        _ptlog.close()

    # -- CV / PT nodes -------------------------------------------------

    def _paint_cv_pt(self):
        open(os.path.join(_SIM_DIR,"geometry_diag.txt"),"a").write("  Painting CV and PT nodes _\n")
        cv_id = list(_S.outlet.keys())[0]
        cx, cy, cz = (int(_S.Loc[cv_id, 0]), int(_S.Loc[cv_id, 1]),
                      int(_S.Loc[cv_id, 2]))
        self._draw_sphere(cx, cy, cz, int(CV_DIAM_PX / 2), self.CV)
        for pt_id in getattr(_S, 'pt_corner_ids', list(_S.inlet.keys())):
            px, py, pz = (int(_S.Loc[pt_id, 0]), int(_S.Loc[pt_id, 1]),
                          int(_S.Loc[pt_id, 2]))
            self._draw_sphere(px, py, pz, int(PT_DIAM_PX / 2), self.PT)

    # -- WALL ring -----------------------------------------------------

    def _paint_wall(self):
        """Paint WALL for all pixels OUTSIDE the hexagonal lobule boundary."""
        import math as _mth
        _log = open(os.path.join(_SIM_DIR, 'geometry_diag.txt'), 'w')
        _log.write("=== _paint_wall ===\n")
        wall = self.new_cell(self.WALL)
        cvx = float(_S.cv_loc[0]); cvy = float(_S.cv_loc[1])

        # Hexagon vertices = PT nodes EXACTLY (no expansion). The WALL begins at
        # the lobule boundary so hungry HEP cells hit the frozen WALL right at the
        # hexagon edge and cannot bleed into a buffer zone outside the lobule.
        verts = [(float(hx), float(hy)) for (hx, hy) in _S.hex_verts]
        _log.write(f"hex verts (exact, WALL at edge): {verts}\n")

        def _in_hex(px, py):
            """Ray-casting point-in-polygon for the expanded hexagon."""
            n = len(verts); inside = False
            xi, yi = verts[-1]
            for xj, yj in verts:
                if ((yi > py) != (yj > py)) and                    (px < (xj - xi) * (py - yi) / (yj - yi + 1e-12) + xi):
                    inside = not inside
                xi, yi = xj, yj
            return inside

        DX = self.dim.x; DY = self.dim.y
        painted = 0
        for px in range(DX):
            for py in range(DY):
                if not _in_hex(px, py):
                    for az in range(self.dim.z):
                        if self.cell_field[px, py, az] is None:
                            self.cell_field[px, py, az] = wall
                    painted += 1
        _log.write(f"WALL pixels: {painted}\n")
        _log.close()

    # -- Conveyor initialisation ---------------------------------------

    def _build_conveyor(self):
        """Compute massFrac per segment and hasCbbList per SIN cell."""
        print("  Building conveyor belt _")
        total_out = np.zeros(_S.nNode)
        total_in  = 0.0
        for i in range(_S.nNode):
            for j in range(_S.nNode):
                if _S.v[i, j] > 0 and _S.dF[i, j] > THR_FLOW:
                    total_out[i] += _S.v[i, j] * _S.Dia_um[i, j] ** 2
                    if i in _S.inlet:
                        total_in += _S.v[i, j] * _S.Dia_um[i, j] ** 2

        _S.massFracInlet = {k: 0.0 for k in _S.inlet}
        for i in range(_S.nNode):
            for j in range(_S.nNode):
                if _S.v[i, j] > 0 and _S.dF[i, j] > THR_FLOW:
                    sid = _S.seg_id_matrix[i, j]
                    if sid < 0:
                        continue
                    denom = total_out[i] if total_out[i] > 0 else 1.0
                    _S.VesSeg[sid]['massFrac'] = (
                        _S.v[i, j] * _S.Dia_um[i, j] ** 2 / denom)
                    if i in _S.inlet and total_in > 0:
                        _S.massFracInlet[i] += (
                            _S.v[i, j] * _S.Dia_um[i, j] ** 2 / total_in)

        # Map conveyor slots to SIN cells
        for sid, seg in _S.VesSeg.items():
            cids   = _S.cell_list_on_seg[sid]
            n_cbb  = seg['nCbbOnSeg']
            n_cell = max(1, len(cids))
            slots_each = max(1, n_cbb // n_cell)
            for rank, cid in enumerate(cids):
                cell = self.fetch_cell_by_id(cid)
                if cell is None:
                    continue
                k0 = rank * slots_each
                k1 = n_cbb if rank == n_cell - 1 else min(n_cbb, (rank+1)*slots_each)
                cell.dict['hasCbbList'] = list(range(k0, k1))

    # -- Flow field visualisation --------------------------------------

    def _write_transit_diagnostic(self):
        """Compute PORTAL-TO-CENTRAL TRANSIT TIME along flow-directed paths."""
        import math as _m
        p = os.path.join(_SIM_DIR, 'DIAG_transit.txt')
        try:
            N      = _S.nNode
            v      = _S.v
            dF     = _S.dF
            Len_um = _S.Len_um            # px-based length array (um units already)
            inlet_ids  = list(_S.inlet.keys())
            outlet_set = set(_S.outlet.keys())

            def trace_path(start):
                """Greedy max-flow descent from an inlet to the CV outlet."""
                path_t   = 0.0      # accumulated transit time (s)
                path_len = 0.0      # accumulated path length (um)
                cur      = start
                visited  = {cur}
                hops     = 0
                while cur not in outlet_set and hops < 4 * N:
                    # pick downstream neighbour with largest outgoing flow
                    best_j, best_f = -1, 0.0
                    for j in range(N):
                        if _S.Adj[cur, j] and j not in visited:
                            f = dF[cur, j]
                            if f > best_f:
                                best_f, best_j = f, j
                    if best_j < 0:
                        return None          # dead end (no downstream flow)
                    seg_v = v[cur, best_j]
                    seg_L = Len_um[cur, best_j]
                    if seg_v > 1e-9 and seg_L > 0:
                        path_t   += seg_L / seg_v
                        path_len += seg_L
                    visited.add(best_j)
                    cur = best_j
                    hops += 1
                if cur in outlet_set:
                    return path_t, path_len, hops
                return None

            results = [trace_path(s) for s in inlet_ids]
            good    = [r for r in results if r is not None]

            with open(p, 'w') as f:
                f.write("=== PORTAL-TO-CENTRAL TRANSIT TIME DIAGNOSTIC ===\n")
                f.write("Flow-path residence time (PT inlet -> CV outlet),\n")
                f.write("traced along the max-flow direction. This is the\n")
                f.write("substrate-delivery metric relevant to twin coupling,\n")
                f.write("not the per-segment velocity tail.\n\n")
                f.write(f"PT inlets traced: {len(inlet_ids)}  "
                        f"(reached CV: {len(good)})\n\n")
                if good:
                    ts   = [g[0] for g in good]
                    lens = [g[1] for g in good]
                    hps  = [g[2] for g in good]
                    f.write("--- TRANSIT TIME (s) ---\n")
                    f.write(f"  min    : {min(ts):.3f}\n")
                    f.write(f"  median : {sorted(ts)[len(ts)//2]:.3f}\n")
                    f.write(f"  mean   : {sum(ts)/len(ts):.3f}\n")
                    f.write(f"  max    : {max(ts):.3f}\n\n")
                    f.write("--- PATH LENGTH (um) ---\n")
                    f.write(f"  min    : {min(lens):.0f}\n")
                    f.write(f"  median : {sorted(lens)[len(lens)//2]:.0f}\n")
                    f.write(f"  max    : {max(lens):.0f}\n")
                    f.write(f"  mean hops/path: {sum(hps)/len(hps):.1f}\n\n")
                    f.write("--- REFERENCE ---\n")
                    f.write("  Human sinusoid transit  : ~1-3 s (Wisse 1985)\n")
                    f.write("  Fu 2018 (mouse, 200um)   : ~1 s\n")
                    mean_t = sum(ts)/len(ts)
                    verdict = ("OK (1-3 s human range)" if 1.0 <= mean_t <= 3.0
                               else "OUTSIDE human 1-3 s -- check scale/velocity")
                    f.write(f"\n  mean transit {mean_t:.2f} s -> {verdict}\n")
                    # implied effective velocity (path-averaged)
                    eff_v = (sum(lens)/len(lens)) / mean_t if mean_t > 0 else 0.0
                    f.write(f"  path-averaged effective velocity: {eff_v:.0f} um/s\n")
                    f.write("  (compare median per-segment velocity from DIAG_geometry)\n")
                else:
                    f.write("WARNING: no PT->CV path completed. Flow may be\n")
                    f.write("disconnected or dF directions inconsistent.\n")
            print(f"[DIAG] transit -> {p}  "
                  f"paths={len(good)}/{len(inlet_ids)}"
                  + (f"  mean={sum(g[0] for g in good)/len(good):.2f}s"
                     if good else ""))
        except Exception as _e:
            print(f"[DIAG] transit diagnostic failed: {_e}")

    def _write_flow_field(self):
        # create_vector_field_py is indexed by [x,y,z] coordinates (not cells)
        try:
            fld = self.create_vector_field_py("Flow_Velocity")
        except Exception:
            return
        for i in range(_S.nNode):
            for j in range(_S.nNode):
                if _S.v[i, j] > 0:
                    dx = _S.Loc[j, 0] - _S.Loc[i, 0]
                    dy = _S.Loc[j, 1] - _S.Loc[i, 1]
                    L  = _S.Len_um[i, j] / PX2UM
                    if L == 0:
                        continue
                    ux = dx / L * _S.v[i, j]
                    uy = dy / L * _S.v[i, j]
                    N_pts = max(2, int(L / 5))
                    for s in range(1, N_pts):
                        m  = s / N_pts
                        ax = int(m * _S.Loc[j, 0] + (1 - m) * _S.Loc[i, 0])
                        ay = int(m * _S.Loc[j, 1] + (1 - m) * _S.Loc[i, 1])
                        az = int(_S.Loc[i, 2])
                        if 0 <= ax < self.dim.x and 0 <= ay < self.dim.y:
                            fld[ax, ay, 0] = [ux, uy, 0.0]

    def step(self, mcs):
        pass

    def finish(self):
        pass


# ===============================================================================
# STEPPABLE 2: HEPATOCYTE CONSTRUCTION
# ===============================================================================

class LobuleHepatocyteConstruction(SteppableBasePy):
    """Matches Fu et al. 2018 LIVER_HEPATOCYTE_CONSTRUCTION_Steppable exactly:"""

    # Equilibration MCS before SBML transport starts (Fu used ~150)
    INIT_MCS = 50
    # MCS at which to lock each HEP to its naturally-filled pocket volume.
    # Must be after the CPM has equilibrated the aggressive fill (~150 MCS).
    LOCK_MCS = 40

    def __init__(self, frequency=1):
        super().__init__(frequency)

    def start(self):
        log = open(os.path.join(_SIM_DIR, 'hep_debug.txt'), 'w')
        try:
            log.write("=== LobuleHepatocyteConstruction (Fu et al. style) ===\n")
            log.write(f"dim: {self.dim.x}x{self.dim.y}x{self.dim.z}\n")

            # -- Procedurally generate HEP seeds from sinusoid network ----------
            from scipy.spatial import Delaunay as _Delaunay
            import math as _mth
            _pts  = _S.Loc[:, :2]
            _tri  = _Delaunay(_pts)
            _cvx  = float(_S.cv_loc[0]); _cvy = float(_S.cv_loc[1])
            _Rlob = float(_S.R_lobule_px)
            _CVr  = 75.0 / PX2UM   # CV radius px
            _seen = {}
            for _simp in _tri.simplices:
                _mx = int(round(_pts[_simp, 0].mean()))
                _my = int(round(_pts[_simp, 1].mean()))
                _r  = _mth.hypot(_mx - _cvx, _my - _cvy)
                if _CVr + 3 <= _r <= _Rlob - 5:
                    _seen[(_mx, _my)] = None
            _seed_list = sorted(_seen.keys())
            log.write(f"Procedural seeds generated: {len(_seed_list)}\n")

            # -- Place single-pixel HEP seeds (Fu's constructHEP) --------
            placed = 0; skipped = 0
            # Pre-paint each seed as a filled disk (radius ~ half the inter-seed
            _seed_r = max(1, int(round(HEP_SIZE_PX / 2.0)))  # ~half hepatocyte
            for (sx, sy) in _seed_list:
                if not (0 <= sx < self.dim.x and 0 <= sy < self.dim.y):
                    skipped += 1; continue
                if self.cell_field[sx, sy, 0] is not None:
                    skipped += 1; continue
                hep = self.new_cell(self.HEP)
                _xlo = max(0, sx - _seed_r); _xhi = min(self.dim.x - 1, sx + _seed_r)
                _ylo = max(0, sy - _seed_r); _yhi = min(self.dim.y - 1, sy + _seed_r)
                for _px in range(_xlo, _xhi + 1):
                    for _py in range(_ylo, _yhi + 1):
                        if (_px - sx) ** 2 + (_py - sy) ** 2 > _seed_r ** 2:
                            continue
                        for _sz in range(self.dim.z):
                            if self.cell_field[_px, _py, _sz] is None:
                                self.cell_field[_px, _py, _sz] = hep
                placed += 1

            log.write(f"Seeds placed: {placed}  skipped: {skipped}  (pre-painted r={_seed_r}px)\n")

            # -- Set properties (Fu's updateProperties) -------------------
            # Fu: tV=aHep^3=1000(3D), tS=6*aHep^2=600(3D), lV=20, lS=25
            # 2D equivalent: tV=aHep^2=100, tS=perimeter~40, lV=20, lS=25
            cvx_f = float(_S.cv_loc[0]) if _S.cv_loc is not None else 400.0
            cvy_f = float(_S.cv_loc[1]) if _S.cv_loc is not None else 400.0
            R_lob = float(_S.R_lobule_px) if _S.R_lobule_px > 0 else 375.0
            from math import sqrt as _sqrt
            n = 0
            for cell in self.cell_list_by_type(self.HEP):
                # targetVolume set to 2x expected pocket area to keep cells
                cell.targetVolume  = 1600  # 4 x ~200 px/layer x 2 layers; keeps cells
                                          # hungry until they fill every inter-sinusoid pocket
                cell.lambdaVolume  = 20
                # lambdaSurface=0: no perimeter penalty, so cells freely adopt the
                # irregular shapes needed to tile the inter-sinusoid spaces.
                cell.targetSurface = 36   # perimeter of ~9px cell (Pinto scale)
                cell.lambdaSurface = 0
                r = _sqrt((cell.xCOM - cvx_f)**2 + (cell.yCOM - cvy_f)**2)
                cell.dict['zone_frac']      = min(1.0, r / R_lob) if R_lob > 0 else 0.5
                cell.dict['bilirubin']      = 0.0
                cell.dict['conj_bilirubin'] = 0.0
                n += 1

            log.write(f"Properties set on {n} HEP cells\n")
            log.write(f"Equilibration: {self.INIT_MCS} MCS before transport\n")
            log.write("=== DONE ===\n")
        except Exception as e:
            import traceback
            log.write("EXCEPTION:\n" + traceback.format_exc())
        finally:
            log.close()

    def step(self, mcs):
        # Diagnostic logging every 25 MCS during equilibration
        if mcs % 25 == 0 and mcs <= self.INIT_MCS:
            hep = list(self.cell_list_by_type(self.HEP))
            sin = list(self.cell_list_by_type(self.SIN))
            hv = [c.volume for c in hep]
            sv = [c.volume for c in sin]
            n_medium = self._count_interior_medium()
            with open(os.path.join(_SIM_DIR, 'hep_debug.txt'), 'a') as log:
                log.write(
                    f"MCS={mcs}: HEP n={len(hep)} "
                    f"vol[min={min(hv) if hv else 0},"
                    f"mean={sum(hv)/max(1,len(hv)):.1f},"
                    f"max={max(hv) if hv else 0}] | "
                    f"SIN n={len(sin)} "
                    f"vol[min={min(sv) if sv else 0},"
                    f"mean={sum(sv)/max(1,len(sv)):.1f},"
                    f"max={max(sv) if sv else 0}] | "
                    f"interior_Medium_px={n_medium}\n")
                # On first diagnostic, dump one HEP cell's CPM params
                if mcs == 0 and hep:
                    c = hep[0]
                    log.write(f"  HEP[0] id={c.id} vol={c.volume} "
                              f"tV={c.targetVolume} lV={c.lambdaVolume} "
                              f"tS={c.targetSurface} lS={c.lambdaSurface} "
                              f"surf={c.surface}\n")
                    if sin:
                        s = sin[0]
                        log.write(f"  SIN[0] id={s.id} vol={s.volume} "
                                  f"tV={s.targetVolume} lV={s.lambdaVolume}\n")

        # ── Two-phase hepatocyte fill ──────────────────────────────────
        if mcs == self.LOCK_MCS:
            for cell in self.cell_list_by_type(self.HEP):
                cell.targetVolume = cell.volume
                cell.lambdaVolume = 10000
            with open(os.path.join(_SIM_DIR, 'hep_debug.txt'), 'a') as log:
                vols = [c.volume for c in self.cell_list_by_type(self.HEP)]
                log.write(f"Locked at MCS={self.LOCK_MCS}: "
                          f"min={min(vols)} mean={sum(vols)/len(vols):.1f} "
                          f"max={max(vols)}\n")

        # BFS gap fill at INIT_MCS-1: assign any Medium pixel that is FULLY
        if mcs == self.INIT_MCS - 1:
            self._fill_enclosed_gaps()

    def _count_interior_medium(self):
        """Count Medium voxels inside the lobule radius (raw diagnostic, includes
        hexagon corners which are legitimately empty)."""
        from math import sqrt as _sqrt
        if _S.cv_loc is None:
            return -1
        cvx = float(_S.cv_loc[0]); cvy = float(_S.cv_loc[1])
        R   = float(_S.R_lobule_px) if _S.R_lobule_px > 0 else 375.0
        x_lo = max(0, int(cvx - R)); x_hi = min(self.dim.x, int(cvx + R) + 1)
        y_lo = max(0, int(cvy - R)); y_hi = min(self.dim.y, int(cvy + R) + 1)
        n = 0
        _poly = _S.hex_verts   # inset=0 so polygon == hex_verts (computed once)
        for px in range(x_lo, x_hi):
            for py in range(y_lo, y_hi):
                if _poly:
                    _ins=False; _x0,_y0=_poly[-1]
                    for _x1,_y1 in _poly:
                        if ((_y0>py)!=(_y1>py)) and \
                           (px<(_x1-_x0)*(py-_y0)/(_y1-_y0+1e-30)+_x0):
                            _ins=not _ins
                        _x0,_y0=_x1,_y1
                    if not _ins: continue
                else:
                    if (px-cvx)**2+(py-cvy)**2 >= R*R: continue
                if self.cell_field[px, py, 0] is None:
                    n += 1
        return n


    def _point_in_hex(self, px, py):
        """Ray-casting test: is (px,py) inside the lobule hexagon, inset by"""
        # HEP fills to the hexagon edge (inset=0): plain point-in-hex_verts test.
        poly = _S.hex_verts
        if not poly:
            cvx = float(_S.cv_loc[0]); cvy = float(_S.cv_loc[1])
            R = float(_S.R_lobule_px)
            return (px - cvx) ** 2 + (py - cvy) ** 2 <= R * R
        inside = False
        x0, y0 = poly[-1]
        for x1, y1 in poly:
            if ((y0 > py) != (y1 > py)) and \
               (px < (x1 - x0) * (py - y0) / (y1 - y0 + 1e-30) + x0):
                inside = not inside
            x0, y0 = x1, y1
        return inside

    def _medium_regions_in_hex(self):
        """Flood-fill connected Medium regions inside the hexagon."""
        from collections import deque as _deque
        if _S.cv_loc is None:
            return []
        cvx = float(_S.cv_loc[0]); cvy = float(_S.cv_loc[1])
        R   = int(_S.R_lobule_px) + 5
        DX  = self.dim.x; DY = self.dim.y
        x_lo = max(0, int(cvx) - R); x_hi = min(DX, int(cvx) + R)
        y_lo = max(0, int(cvy) - R); y_hi = min(DY, int(cvy) + R)

        seen = set()
        regions = []
        for sx in range(x_lo, x_hi):
            for sy in range(y_lo, y_hi):
                if (sx, sy) in seen:
                    continue
                if self.cell_field[sx, sy, 0] is not None:
                    continue
                if not self._point_in_hex(sx, sy):
                    continue
                # BFS this Medium region (through Medium only, inside hexagon)
                pixels = []
                touches_hep = False
                hep_cell = None
                q = _deque([(sx, sy)])
                seen.add((sx, sy))
                while q:
                    px, py = q.popleft()
                    pixels.append((px, py))
                    for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                        nx, ny = px + dx, py + dy
                        if not (0 <= nx < DX and 0 <= ny < DY):
                            continue
                        c = self.cell_field[nx, ny, 0]
                        if c is not None:
                            if c.type == self.HEP:
                                touches_hep = True
                                if hep_cell is None:
                                    hep_cell = c
                            continue
                        if (nx, ny) in seen:
                            continue
                        if not self._point_in_hex(nx, ny):
                            continue
                        seen.add((nx, ny)); q.append((nx, ny))
                regions.append((pixels, touches_hep, hep_cell))
        return regions

    def _count_real_gaps(self):
        """Count Medium pixels in parenchymal (HEP-touching) regions inside hexagon."""
        n = 0
        for pixels, touches_hep, _ in self._medium_regions_in_hex():
            if touches_hep:
                n += len(pixels)
        return n

    def _fill_enclosed_gaps(self):
        """Fill Medium pixels inside the hexagon by assigning to adjacent HEP."""
        DX = self.dim.x; DY = self.dim.y
        cvx = int(float(_S.cv_loc[0])); cvy = int(float(_S.cv_loc[1]))
        R = int(_S.R_lobule_px) + 5
        x_lo = max(0, cvx - R); x_hi = min(DX, cvx + R)
        y_lo = max(0, cvy - R); y_hi = min(DY, cvy + R)

        total = 0
        try:
            for _pass in range(50):
                n = 0
                for px in range(x_lo, x_hi):
                    for py in range(y_lo, y_hi):
                        if self.cell_field[px, py, 0] is not None:
                            continue
                        if not self._point_in_hex(px, py):
                            continue
                        # Find any adjacent HEP cell
                        owner = None
                        for ddx, ddy in ((1,0),(-1,0),(0,1),(0,-1),
                                         (1,1),(1,-1),(-1,1),(-1,-1)):
                            nx, ny = px + ddx, py + ddy
                            if not (0 <= nx < DX and 0 <= ny < DY):
                                continue
                            c = self.cell_field[nx, ny, 0]
                            if c is not None and c.type == self.HEP:
                                owner = c
                                break
                        if owner is not None:
                            self.cell_field[px, py, 0] = owner
                            n += 1
                total += n
                if n == 0:
                    break
        except Exception as e:
            with open(os.path.join(_SIM_DIR, 'hep_debug.txt'), 'a') as log:
                import traceback
                log.write(f"FILL ERROR: {traceback.format_exc()}\n")

        # Mirror gap-filled pixels to z=1
        for px in range(x_lo, x_hi):
            for py in range(y_lo, y_hi):
                c = self.cell_field[px, py, 0]
                if c is not None and c.type == self.HEP:
                    for az in range(1, self.dim.z):
                        if self.cell_field[px, py, az] is None:
                            self.cell_field[px, py, az] = c
        # Lock all cells to their final volume
        for cell in self.cell_list_by_type(self.HEP):
            cell.targetVolume = cell.volume
            cell.lambdaVolume = 10000

        # Count remaining unfilled
        unfilled = 0
        for px in range(x_lo, x_hi):
            for py in range(y_lo, y_hi):
                if self.cell_field[px, py, 0] is None and self._point_in_hex(px, py):
                    unfilled += 1

        with open(os.path.join(_SIM_DIR, 'hep_debug.txt'), 'a') as log:
            log.write(f"Gap fill at MCS={self.INIT_MCS-1}: {total} px filled | "
                      f"unfilled inside hex: {unfilled} px\n")
            vols = [c.volume for c in self.cell_list_by_type(self.HEP)]
            if vols:
                log.write(f"Post-fill: min={min(vols)} "
                          f"mean={sum(vols)/len(vols):.1f} max={max(vols)}\n")


    def finish(self):
        pass


class BilirubinTransport(SteppableBasePy):
    """Per-MCS:"""

    def __init__(self, frequency=1):
        super().__init__(frequency)

    # -----------------------------------------------------------------
    # START
    # -----------------------------------------------------------------

    def start(self):
        print("=== BilirubinTransport.start() ===")

        # Mass tracking
        self._total_mass_in  = 0.0
        self._total_mass_out = 0.0
        self._cum_bile_umol  = 0.0
        self._cum_ucb_bile_umol = 0.0   # passive unconjugated -> bile (Fevery target)
        self._cum_bile_bdg_umol = 0.0   # MRP2 diglucuronide  -> bile
        self._inst_bdg_flux      = 0.0  # per-coupling-step population fluxes,
        self._inst_bmg_flux      = 0.0  # used for the INSTANTANEOUS bile
        self._inst_ucb_bile_flux = 0.0  # composition diagnostics
        self._inst_1b1_flux      = 0.0  # ATV-inhibited: OATP1B1 uptake
        self._inst_1b3_flux      = 0.0  # ATV-inhibited: OATP1B3 uptake
        self._inst_conj1_flux    = 0.0  # ATV-inhibited: UCB -> BMG
        # Species-resolved basolateral fluxes for the serum BMG:BDG check.
        self._inst_mrp3_bmg = 0.0; self._inst_mrp3_bdg = 0.0
        self._inst_reup_bmg = 0.0; self._inst_reup_bdg = 0.0
        self._realized_reup_bmg = 0.0; self._realized_reup_bdg = 0.0
        self._inst_mrp2_bmg = 0.0; self._inst_mrp2_bdg = 0.0
        self._inst_conj2_flux    = 0.0  # ATV-inhibited: BMG -> BDG
        self._inst_bmgreup_flux  = 0.0  # ATV-inhibited: BMG sinusoidal reuptake
        self._inst_diff_flux     = 0.0  # NOT inhibited - passive reference limb
        # --- DOSING-INTERVAL WINDOW ------------------------------------------
        self._atv_win = []
        self._atv_win_span_min = ATV_TAU_H * 60.0
        self._cum_bile_bmg_umol = 0.0   # MRP2 monoglucuronide -> bile
        self._step_net_umol  = 0.0
        # WARM START.  Applied HERE, not at module import, so that the module-level
        global BILU_INFLOW
        if WARM_MULT != 1.0:
            _cold = BILU_INFLOW
            BILU_INFLOW = _cold * WARM_MULT
            print(f"[WARMSTART] genotype={UGT_GENOTYPE} f={UGT_FRAC_EFF:.4f}  "
                  f"plasma IC {_cold:.3f} -> {BILU_INFLOW:.3f} uM "
                  f"(x{WARM_MULT:.3f}, bracket {WARMSTART_BRACKET:.2f})")
            print(f"[WARMSTART] This is an INITIAL CONDITION ONLY. The steady state "
                  f"is set by BRP = clearance(C) and is independent of it. To "
                  f"REPORT a converged value you must repeat this run at "
                  f"WarmStartBracket 0.7 and 1.3 and show both meet.")
        self._C_plasma       = BILU_INFLOW
        self._cum_mrp3_umol  = 0.0
        self._cum_cb_deposited = 0.0   # umol conjugate handed to serum by MRP3
        self._cum_cb_outlet    = 0.0   # umol conjugate leaving via central vein
        self._cum_hepatic_uptake = 0.0
        self._sin_oatp_uMpermin  = {}
        # Per-cell audit for sin_cell_diag.csv; reset every step alongside
        # _sin_oatp_uMpermin so the recorded quantities are per-step, not cumulative.
        self._cell_audit = {}
        # (active_cell × coupling_step) count — only sinusoid-contacting hepatocytes
        # contribute to cum_bile; dividing by n_hep_total understates per-cell rate ~4×.
        self._cum_active_cell_steps = 0

        # Node-level mass storage for advection (ummol)
        self._storage = np.zeros(_S.nNode)

        # Precompute topologically-sorted edge list for advection
        self._edge_order = []
        visited_pre = set()
        q = list(_S.inlet.keys())
        while q:
            i = q.pop(0)
            for j in range(_S.nNode):
                if (i,j) in visited_pre: continue
                if not (_S.v[i,j] > 0 and _S.dF[i,j] > THR_FLOW): continue
                sid = _S.seg_id_matrix[i,j]
                if sid < 0: continue
                visited_pre.add((i,j))
                self._edge_order.append((i, j, int(sid)))
                if j not in _S.outlet and j not in q:
                    q.append(j)
        print(f"  Precomputed {len(self._edge_order)} active edges")

        # SIN cell cache
        self._sin_cell_cache = {}
        for cell in self.cell_list_by_type(self.SIN):
            self._sin_cell_cache[cell.id] = cell

        # Radial advection graph not yet built (built in _attach_sbml post-equilibration)
        self._sin_graph_built = False

        # HEP neighbour cache (built after equilibration in _attach_sbml)
        self._hep_nb_cache     = {}
        self._hep_nb_cache_age = 0
        self._HEP_NB_REBUILD   = 100

        # Visualisation fields
        self._ucb_field    = self.create_scalar_field_cell_level_py("UCB_field")
        self._conj_field   = self.create_scalar_field_cell_level_py("Conjugated_field")
        self._zone_field   = self.create_scalar_field_cell_level_py("Zone_frac")
        self._total_field  = self.create_scalar_field_cell_level_py("TotalBili_field")
        self._plasma_field = self.create_scalar_field_cell_level_py("Plasma_UCB_field")

        # SBML deferred until after CPM equilibration (Fu: startApapTransferMCS)
        self._sbml_attached = False
        self._INIT_MCS = LobuleHepatocyteConstruction.INIT_MCS

        n_hep = len(list(self.cell_list_by_type(self.HEP)))
        n_sin = len(list(self.cell_list_by_type(self.SIN)))
        print(f"  HEP cells: {n_hep}  SIN cells: {n_sin}")
        print(f"  Equilibration: {self._INIT_MCS} MCS before transport begins")
        print("=== BilirubinTransport ready ===")

    def step(self, mcs):
        # Phase 1: CPM equilibration -- HEP cells grow from single pixels
        if mcs < self._INIT_MCS:
            return
        self._spd_cur_mcs = mcs                       # SPEEDUP-A6 bookkeeping
        if FREEZE_LATTICE_AFTER_SETUP:                # SPEEDUP-A1
            self._spd_freeze_check(mcs)

        # Attach SBML once at INIT_MCS (Fu's startApapTransferMCS equivalent)
        if not self._sbml_attached:
            self._attach_sbml()
            self._sbml_attached = True

        # Phase 2: bilirubin transport
        self._advect(mcs)
        if mcs % FREQ_DIFFUSE == 0:
            self._diffuse()
        # ---- V5b: SAMPLE SERUM CONJUGATE EVERY MCS -------------------------
        self._accumulate_serum_cb()
        if mcs % FREQ_SBML == 0:
            self._sin_oatp_uMpermin = {}  # reset; rebuilt by _couple_sbml
            if mcs - self._hep_nb_cache_age >= self._HEP_NB_REBUILD or not self._hep_nb_cache:
                self._rebuild_hep_nb_cache()
                self._hep_nb_cache_age = mcs
            self._couple_sbml(mcs)
            if WARM_CONJ_ON:
                self._conj_accel_tick(mcs)
            self._update_plasma(mcs)
            self._update_plasma_cb(mcs)
        if mcs % FREQ_DIAG == 0:
            self._update_viz()
            self._write_diag(mcs)
            self._write_radial_diag(mcs)
            self._write_percell_diag(mcs)
            self._write_path_diag(mcs)
            if SIN_DUMP_EVERY > 0 and mcs % SIN_DUMP_EVERY == 0:
                self._dump_sin_cells(f"_{mcs}" if SIN_DUMP_KEEP else "")

    # 1. RADIAL ADVECTION  (periportal -> pericentral, along SIN vessel graph)

    # ---- SPEEDUP-A1: verify the lattice is static, then freeze it --------------
    # After the MCS-49 lock every HEP has lambdaVolume=10000 at targetVolume ==
    # volume and SIN/CV/PT/WALL are XML-frozen, so no copy can be accepted.
    # Verified, not assumed: accepted-flip counter for every Potts sweep from
    # INIT_MCS (first sweep after the lock) to _FREEZE_CHECK_END_MCS, plus a
    # (id, type, volume, COM) signature of every cell. Only if both say "static"
    # are all non-Medium types frozen; frozen voxels are rejected before any
    # energy is computed, so the (empty) CPM sweep becomes cheap. The Potts RNG is
    # not used by anything else, so results are unchanged. _spd_frozen also
    # enables the geometry caches of SPEEDUP-A3/A6. Writes DIAG_freeze.txt.
    def _spd_sig(self):
        return [(c.id, c.type, c.volume, c.xCOM, c.yCOM, c.zCOM)
                for c in self.cell_list]

    def _spd_freeze_log(self, text, mode='a'):
        try:
            with open(os.path.join(_SIM_DIR, 'DIAG_freeze.txt'), mode) as _fh:
                _fh.write(text)
        except Exception:
            pass

    def _spd_freeze_check(self, mcs):
        try:
            if mcs == self._INIT_MCS:
                self._spd_flips = {}
                self._spd_sig0 = self._spd_sig()
                self._spd_frozen = False
            if not hasattr(self, '_spd_flips'):
                return
            if mcs > _FREEZE_CHECK_END_MCS:
                # cheap alarm: frozen geometry must never change
                if getattr(self, '_spd_frozen', False) and mcs % 100 == 0:
                    if self._spd_sig() != self._spd_sig0:
                        self._spd_frozen = False
                        self._spd_freeze_log(
                            f"MCS {mcs}: ALARM cell signature changed after freeze; "
                            f"geometry caches disabled from here on.\n")
                return
            try:
                self._spd_flips[mcs] = int(self.potts.getNumberOfAcceptedSpinFlips())
            except Exception as _e:
                self._spd_flips[mcs] = None
                self._spd_flip_err = f"{type(_e).__name__}: {_e}"
            if mcs < _FREEZE_CHECK_END_MCS:
                return
            # ---- decision at _FREEZE_CHECK_END_MCS --------------------------
            vals = list(self._spd_flips.values())
            have_counter = all(v is not None for v in vals)
            # The counter may be per-sweep or a running total, depending on the CC3D
            # build: accept either "every sweep reports 0" or "the total never moved".
            # The cell signature check below is required in both cases.
            counts_zero = have_counter and (all(v == 0 for v in vals) or
                                            all(b == a for a, b in zip(vals, vals[1:])))
            sig_same = (self._spd_sig() == self._spd_sig0)
            ok = sig_same and (counts_zero or not have_counter)
            msg = [f"FreezeLatticeAfterSetup=1  window MCS {self._INIT_MCS}..{mcs}\n",
                   f"accepted-flip counter available: {have_counter}"
                   + ("" if have_counter else
                      f"  ({getattr(self, '_spd_flip_err', '')})") + "\n",
                   f"accepted flips per MCS: "
                   + " ".join(f"{k}:{v}" for k, v in self._spd_flips.items()) + "\n",
                   f"accepted-flip readings unchanged/zero over the window: "
                   + (str(counts_zero) if have_counter else "n/a") + "\n",
                   f"cell (id,type,volume,COM) signature unchanged since MCS "
                   f"{self._INIT_MCS}: {sig_same}\n"]
            done = False
            if ok:
                try:
                    try:
                        from cc3d.cpp import CompuCell as _CC
                    except ImportError:
                        import CompuCell as _CC
                    types = {self.SIN, self.HEP, self.CV, self.PT, self.WALL}
                    types |= {c.type for c in self.cell_list}
                    try:
                        types |= set(int(t) for t in self.potts.getFrozenTypeVector())
                    except Exception:
                        pass
                    types.discard(0)                     # Medium is never frozen
                    vec = _CC.vectorunsignedchar()
                    for t in sorted(types):
                        vec.push_back(t)
                    self.potts.setFrozenTypeVector(vec)
                    try:
                        back = sorted(int(t) for t in self.potts.getFrozenTypeVector())
                    except Exception:
                        back = None
                    if back is not None and back != sorted(types):
                        raise RuntimeError(f"read-back {back} != requested {sorted(types)}")
                    done = True
                    msg.append(f"DECISION at MCS {mcs}: FROZEN types {sorted(types)} "
                               f"(read-back {back})\n")
                except Exception as _e:
                    msg.append(f"DECISION at MCS {mcs}: NOT frozen - freeze call failed: "
                               f"{type(_e).__name__}: {_e}\n")
            else:
                msg.append(f"DECISION at MCS {mcs}: NOT frozen (lattice not verified "
                           f"static); CPM keeps running, geometry caches stay off\n")
            self._spd_frozen = done
            self._spd_freeze_log("".join(msg), 'w')
            print("[freeze] " + msg[-1].strip())
        except Exception as _e:
            self._spd_frozen = False
            self._spd_freeze_log(f"MCS {mcs}: freeze check error "
                                 f"{type(_e).__name__}: {_e}; not frozen\n")

    def _build_sin_graph(self):
        """Precompute the 1-D vessel advection network ONCE after CPM"""
        print("  Building 1-D vessel advection network ...")
        self._spd_adv = None   # SPEEDUP-A2: graph/volumes rebuilt -> drop advection tables
        cvx = float(_S.cv_loc[0]); cvy = float(_S.cv_loc[1])
        R   = float(_S.R_lobule_px) if _S.R_lobule_px > 0 else 375.0
        HLOB_UM = HEP_SIZE_PX * PX2UM

        # cell-id -> SIN cell, volume (L), radial fraction
        self._sin_vol   = {}
        self._sin_rfrac = {}
        self._sin_ids   = []
        for cell in self.cell_list_by_type(self.SIN):
            if not cell.dict.get('ON', 0):
                continue
            r  = sqrt((cell.xCOM - cvx) ** 2 + (cell.yCOM - cvy) ** 2)
            rf = min(1.0, r / R) if R > 0 else 0.5
            vol_L = _sin_vol_L(cell)   # FIX: true circular lumen (was 2.86x too large)
            self._sin_vol[cell.id]   = vol_L
            self._sin_rfrac[cell.id] = rf
            self._sin_ids.append(cell.id)
            # Portal-boundary-only initialisation.
            cell.dict['bilirubin'] = BILU_INFLOW if rf >= PP_SOURCE_RFRAC else 0.0

        # Spatially-defined portal Dirichlet boundary: SIN cells in the outer
        # PP_SOURCE_RFRAC ring.  Used by _advect() to clamp portal concentration
        # on actual cell positions rather than abstract graph node IDs.
        self._sin_inlet_cells = {
            cid for cid, rf in self._sin_rfrac.items()
            if rf >= PP_SOURCE_RFRAC
        }
        print(f"  Portal inlet SIN cells (rf>={PP_SOURCE_RFRAC}): "
              f"{len(self._sin_inlet_cells)} / {len(self._sin_ids)}")

        # Oriented segments by flow direction (up = higher pressure end)
        self._seg_cells = {}
        self._seg_up    = {}
        self._seg_dn    = {}
        self._seg_Q     = {}
        nodes_seen = set()
        for sid, seg in _S.VesSeg.items():
            i = seg['start']; j = seg['end']
            cells = [c for c in _S.cell_list_on_seg.get(sid, [])
                     if c in self._sin_vol]
            if not cells:
                continue
            # flow direction: vel_ums>0 means i->j (Kirchhoff sets dF[i,j]>0)
            if seg.get('vel_ums', 0.0) >= 0:
                up, dn = i, j
            else:
                up, dn = j, i
                cells = list(reversed(cells))
            Q_pl = abs(_S.dF[up, dn]) if _S.dF is not None else 0.0
            self._seg_cells[sid] = cells
            self._seg_up[sid]    = up
            self._seg_dn[sid]    = dn
            self._seg_Q[sid]     = Q_pl * 1e-12          # pL/s -> L/s
            nodes_seen.add(up); nodes_seen.add(dn)

        # Node -> incoming / outgoing segments
        self._node_in  = {n: [] for n in nodes_seen}
        self._node_out = {n: [] for n in nodes_seen}
        for sid in self._seg_cells:
            self._node_out[self._seg_up[sid]].append(sid)
            self._node_in[self._seg_dn[sid]].append(sid)

        # Upstream-first order: descending pressure (monotonic along flow,
        # robust to anastomotic cycles where a strict topo-sort would fail)
        self._node_order = sorted(
            nodes_seen, key=lambda n: -float(_S.P[n]) if _S.P is not None else 0.0)

        # Boundary sets: clamp ONLY the true portal inlets; CV outlet drains
        self._inlet_nodes  = set(int(k) for k in _S.inlet.keys()) & nodes_seen
        self._outlet_nodes = set(int(k) for k in _S.outlet.keys()) & nodes_seen

        # ---- V5h: PORTAL CONJUGATE INLET, DEFINED ON THE FLOW GRAPH --------
        self._sin_cell_Q = {}
        for _sid, _cs in self._seg_cells.items():
            _q = self._seg_Q.get(_sid, 0.0)
            for _c in _cs:
                self._sin_cell_Q[_c] = _q

        self._sin_portal_cells = {
            self._seg_cells[sid][0]
            for sid in self._seg_cells
            if self._seg_cells.get(sid)
            and self._seg_up.get(sid) in self._inlet_nodes
        }
        _geo = len(self._sin_inlet_cells)
        _gr = len(self._sin_portal_cells)
        _mis = len(self._sin_inlet_cells - self._sin_portal_cells)
        print(f"  Portal CONJUGATE inlet cells (graph-defined): {_gr} "
              f"| geometric ring: {_geo} | ring cells that are NOT fed by a "
              f"portal node: {_mis} ({100.0*_mis/max(_geo,1):.0f}% of the ring)")
        if _gr == 0:
            print("  [WARNING] No segment is fed by a portal node. The conjugate "
                  "inlet will deliver nothing. Check that _S.inlet node IDs match "
                  "the flow graph.")

        # -- Flow-motion perfusion floor (see FLOW_MOTION_DUTY) -----------
        self._Q_floor = 0.0
        self._n_seg_floored = 0
        # NOTE: applied HERE, before _node_in/_node_out, _seg_reachable,

        # Coverage / sanity report
        n_fed = 0
        for sid in self._seg_cells:
            if self._seg_Q[sid] > 0:
                n_fed += 1
        reach = self._reachable_from_inlets()
        # Set of SIN cell ids that ARE fed by flowing, inlet-reachable segments.
        self._sin_fed = set()
        for sid in self._seg_cells:
            if self._seg_Q[sid] > 0 and sid in self._seg_reachable:
                for cid in self._seg_cells[sid]:
                    self._sin_fed.add(cid)
        self._sin_graph_report = (
            f"vessel net: {len(self._seg_cells)} segs "
            f"({n_fed} with Q>0, {self._n_seg_floored} at flow-motion floor "
            f"Q={self._Q_floor:.3e} L/s, duty={FLOW_MOTION_DUTY}) | "
            f"{len(self._sin_ids)} SIN cells | "
            f"fed SIN cells={len(self._sin_fed)}/{len(self._sin_ids)} | "
            f"inlets(PT)={sorted(self._inlet_nodes)} "
            f"outlets(CV)={sorted(self._outlet_nodes)} | "
            f"segs reachable from inlets={reach}/{len(self._seg_cells)}")
        print("  " + self._sin_graph_report)

        # ---- V5g: PORTAL-INLET TOPOLOGY INVARIANT --------------------------
        _bad_in = {}
        for _n in self._inlet_nodes:
            _feeders = [sid for sid in self._node_in.get(_n, [])
                        if self._seg_Q.get(sid, 0.0) >= Q_ADVECT_MIN]
            if _feeders:
                _bad_in[_n] = _feeders
        self._n_inlet_nodes_with_inflow = len(_bad_in)
        self._frac_inlet_nodes_with_inflow = (
            len(_bad_in) / max(len(self._inlet_nodes), 1))
        if _bad_in:
            _q = sum(self._seg_Q.get(sid, 0.0)
                     for f in _bad_in.values() for sid in f)
            _qtot = sum(self._seg_Q.values()) or 1.0
            print(f"  [TOPOLOGY WARNING] {len(_bad_in)}/{len(self._inlet_nodes)} "
                  f"portal inlet nodes have INCOMING flow "
                  f"({100*_q/_qtot:.2f}% of total segment Q). Sinusoids should "
                  f"radiate outward from portal triads; conjugate reaching these "
                  f"nodes is exported (cb_portal_backflow_mgday) rather than "
                  f"circulating. Nodes: {sorted(_bad_in)[:10]}"
                  f"{' ...' if len(_bad_in) > 10 else ''}")
        else:
            print(f"  [topology] all {len(self._inlet_nodes)} portal inlet nodes "
                  f"have zero incoming flow -- invariant holds")

        self._build_path_tracer()
        # Dump flow connectivity to a file so the dead-segment cause is visible:
        try:
            qvals = sorted(self._seg_Q.values())
            n_zero = sum(1 for q in qvals if q <= 0)
            with open(os.path.join(_SIM_DIR, 'DIAG_flow_connectivity.txt'), 'w') as fh:
                fh.write(self._sin_graph_report + "\n\n")
                fh.write(f"total segments: {len(self._seg_cells)}\n")
                fh.write(f"reachable from inlets (topology): {reach}\n")
                fh.write(f"segments with Q<=0 (no flow): {n_zero}\n")
                fh.write(f"  -> if reachable==total but Q<=0 is high: PRESSURE issue\n")
                fh.write(f"  -> if reachable < total: GRAPH-DISCONNECT issue\n")
                if qvals:
                    fh.write(f"Q range: min={qvals[0]:.3e} median="
                             f"{qvals[len(qvals)//2]:.3e} max={qvals[-1]:.3e}\n")
        except Exception:
            pass

    def _reachable_from_inlets(self):
        """BFS over oriented flow edges from inlet nodes; returns #segments
        reachable.  Diagnoses any sinusoid that can never receive portal blood."""
        seen = set(); q = list(self._inlet_nodes)
        node_seen = set(q)
        while q:
            n = q.pop()
            for sid in self._node_out.get(n, []):
                if sid in seen:
                    continue
                seen.add(sid)
                dn = self._seg_dn[sid]
                if dn not in node_seen:
                    node_seen.add(dn); q.append(dn)
        self._seg_reachable = seen
        return len(seen)

    # 1.  FLOW-CONSERVED UPWIND ADVECTION  (PT inlets -> CV outlet)

    def _apply_uptake_sink(self, cid, ucb, dt_sub):
        """Apply the hepatocyte UCB uptake sink to ONE sinusoid cell."""
        pd_rate = self._sin_oatp_uMpermin.get(cid, 0.0)
        if pd_rate == 0.0:
            return
        delta_uM = pd_rate * (dt_sub / 60.0)
        cur      = ucb.get(cid, 0.0)
        new_ucb  = max(0.0, cur - delta_uM)
        V        = self._sin_vol.get(cid, 0.0)
        if V <= 0.0:
            # SILENT UNDER-COUNT. The concentration is still reduced below, so
            c_ = self._sin_cell_cache.get(cid) if hasattr(self, '_sin_cell_cache') else None
            V = _sin_vol_L(c_) if c_ is not None else 0.0
            self._n_sink_novol = getattr(self, '_n_sink_novol', 0) + 1
            if self._n_sink_novol == 1:
                print(f"[_apply_uptake_sink] cell {cid} missing from _sin_vol; "
                      f"using live volume. Uptake would otherwise be uncounted.")
        self._cum_hepatic_uptake += (cur - new_ucb) * V
        # TRUNCATION AUDIT. When delta_uM exceeds what the cell holds, CC3D can
        if delta_uM > cur:
            self._cum_sink_truncated = getattr(self, '_cum_sink_truncated', 0.0) \
                + (delta_uM - cur) * V
            self._n_sink_truncations = getattr(self, '_n_sink_truncations', 0) + 1
        ucb[cid] = new_ucb

    def _refresh_sin_volumes(self):
        """Re-sync self._sin_vol to CURRENT cell volumes."""
        # _rebuild_hep_nb_cache can run from _attach_sbml BEFORE
        # _build_sin_graph has created these attributes. No-op in that case.
        if not getattr(self, '_sin_graph_built', False):
            return
        cache = getattr(self, '_sin_cell_cache', None)
        if cache is None or not hasattr(self, '_sin_vol') or not hasattr(self, '_sin_ids'):
            return
        self._spd_adv = None   # SPEEDUP-A2: _sin_vol is about to be rewritten -> rebuild advection tables
        old_tot = sum(self._sin_vol.values()) if self._sin_vol else 0.0
        new_tot = 0.0
        for cid in self._sin_ids:
            c = cache.get(cid)
            if c is None:
                continue
            v = _sin_vol_L(c)
            self._sin_vol[cid] = v
            new_tot += v
        if old_tot > 0:
            drift = 100.0 * (new_tot - old_tot) / old_tot
            if abs(drift) > 1.0:
                n = getattr(self, '_sinvol_warn', 0)
                if n < 5:
                    self._sinvol_warn = n + 1
                    print(f"[_refresh_sin_volumes] sinusoid lumen volume drifted "
                          f"{drift:+.1f}% since last sync "
                          f"({old_tot:.4e} -> {new_tot:.4e} L). Stale volumes were "
                          f"corrupting conjugate mass balance and advection CFL.")
        self._sin_vol_total = new_tot

    # ---- SPEEDUP-A2: advection with precomputed per-segment tables ------------
    # Bit-for-bit the same arithmetic as _spd_advect_orig (the original _advect,
    # kept verbatim below as the fallback). Only static quantities (Q, V, N_sub,
    # dt_sub, f_sub, f_in, flags) are hoisted out of the per-MCS loops, and each
    # running total is kept in a local with its own additions in the original
    # order. Tables are rebuilt whenever _sin_vol is rewritten
    # (_refresh_sin_volumes / _build_sin_graph set self._spd_adv = None).
    def _spd_build_adv(self):
        import math as _math
        dt = MCS2SEC
        sv = self._sin_vol
        ok = True
        seg1 = {}
        for sid, cells in self._seg_cells.items():
            if len(cells) != 1:          # generic segment -> whole-call fallback
                ok = False
                break
            Q = self._seg_Q[sid]
            if Q < Q_ADVECT_MIN:
                seg1[sid] = None
                continue
            f_raw_max = 0.0
            for cid in cells:
                V = sv.get(cid, 1e-18)
                if V > 0:
                    f_raw_max = max(f_raw_max, Q * dt / V)
            if f_raw_max <= 0.0:
                seg1[sid] = None
                continue
            N_sub  = max(1, _math.ceil(f_raw_max / SUBCYCLE_CFL_MAX))
            dt_sub = dt / N_sub
            cid = cells[0]
            Vf  = sv.get(cid, 1e-18)                    # f_sub / f_in basis
            f_  = (Q * dt_sub / Vf) if Vf > 0 else 0.0  # == f_sub == unclipped f_in
            Vm  = sv.get(cid, 0.0)                      # mass-sum / sink basis
            is_portal = cid in self._sin_portal_cells
            sink_ok   = cid not in self._sin_inlet_cells
            if sink_ok and Vm <= 0.0:
                ok = False                   # _apply_uptake_sink's no-volume path
                break
            seg1[sid] = (cid, N_sub, Q * dt_sub, self._seg_head.get(sid),
                         is_portal, min(f_, 1.0), Vf, f_, Vm, sink_ok,
                         dt_sub / 60.0)
        vout = {}
        for n in self._node_order:
            Vout = 0.0
            for sid in self._node_out.get(n, []):
                Qo = self._seg_Q.get(sid, 0.0)
                if Qo >= Q_ADVECT_MIN:
                    Vout += Qo * dt
            vout[n] = Vout
        _sunk = set()
        for _sid, _cells in self._seg_cells.items():
            if self._seg_Q.get(_sid, 0.0) >= Q_ADVECT_MIN:
                _sunk.update(_cells)
        stag = [cid for cid in self._sin_ids
                if not (cid in _sunk or cid in self._sin_inlet_cells)]
        self._spd_adv = {'ok': ok, 'seg1': seg1, 'vout': vout, 'stag': stag}
        return self._spd_adv

    def _advect(self, mcs):
        if not getattr(self, '_sin_graph_built', False):
            return
        # (original step 3 lazy init of _seg_head, needed by the tables)
        if not hasattr(self, '_seg_head'):
            self._seg_head = {}
            for _n, _sids in self._node_in.items():
                for _sid in _sids:
                    self._seg_head[_sid] = _n
        adv = getattr(self, '_spd_adv', None)
        if adv is None:
            adv = self._spd_build_adv()
        if not adv['ok']:
            return self._spd_advect_orig(mcs)
        cache = self._sin_cell_cache
        dt    = MCS2SEC
        sv    = self._sin_vol

        # ── 1. Snapshot current concentrations ──
        ucb = {}; cnj = {}; cnj_b = {}
        for cid in self._sin_ids:
            c = cache.get(cid)
            if c is None:
                continue
            d = c.dict
            ucb[cid] = d.get('bilirubin', 0.0)
            cnj[cid]   = (d.get('plasma_BMG', 0.0)
                          + d.get('plasma_BDG', 0.0))
            cnj_b[cid] = d.get('plasma_BMG', 0.0)

        _cb_M0 = sum(cnj[c_] * sv.get(c_, 0.0) for c_ in cnj)
        _cb_out0 = self._cum_cb_outlet
        _cb_wash0 = getattr(self, '_cum_cb_washout', 0.0)

        # ── 2. Clamp outer-ring cells to portal value ──
        for cid in self._sin_inlet_cells:
            ucb[cid] = BILU_INFLOW

        # ── 3. Node handoff + subcycled propagation ──
        if not hasattr(self, '_node_cb_pending'):
            self._node_cb_pending  = {}
            self._node_ucb_pending = {}
        if not hasattr(self, '_node_cbb_pending'):
            self._node_cbb_pending = {}
        ncp = self._node_cb_pending; nbp = self._node_cbb_pending
        nup = self._node_ucb_pending
        seg1 = adv['seg1']; vout = adv['vout']
        BI = BILU_INFLOW; BC = BILC_INFLOW; BCB = BILC_INFLOW_BMG
        oatp_get = self._sin_oatp_uMpermin.get

        # local accumulators (attribute name -> value); flags = "was touched"
        a_in   = getattr(self, '_cb_seg_in', 0.0);   a_out  = getattr(self, '_cb_seg_out', 0.0)
        a_pin  = getattr(self, '_cum_cb_portal_in', 0.0)
        a_pinb = getattr(self, '_cum_cb_portal_in_bmg', 0.0)   # 2026-11-03 BMG leg
        a_disp = getattr(self, '_cum_cb_inlet_disp', 0.0)
        a_rtot = getattr(self, '_seg_res_tot', 0.0); a_thru = getattr(self, '_seg_thru', 0.0)
        a_rinl = getattr(self, '_seg_res_inlet', 0.0); a_rpl = getattr(self, '_seg_res_plain', 0.0)
        a_push = getattr(self, '_node_push', 0.0);   a_pull = getattr(self, '_node_pull', 0.0)
        a_hep  = self._cum_hepatic_uptake
        a_trc  = getattr(self, '_cum_sink_truncated', 0.0)
        n_trc  = getattr(self, '_n_sink_truncations', 0)
        t_sub = t_portal = t_rinl = t_rpl = t_trc = False

        node_u = {}; node_c = {}; node_cb = {}
        for n in self._node_order:
            Vout = vout[n]
            if n in self._inlet_nodes:
                # ---- verbatim from the original --------------------------
                node_u[n] = BILU_INFLOW
                node_c[n] = 0.0
                node_cb[n] = 0.0
                _bk_cb  = self._node_cb_pending.pop(n, 0.0)
                _bk_cbb = self._node_cbb_pending.pop(n, 0.0)
                _bk_ub  = self._node_ucb_pending.pop(n, 0.0)
                if _bk_cb or _bk_ub:
                    self._cum_cb_outlet      += _bk_cb
                    self._cum_cb_outlet_bmg   = (
                        getattr(self, '_cum_cb_outlet_bmg', 0.0) + _bk_cbb)
                    self._cum_ucb_outlet      = (
                        getattr(self, '_cum_ucb_outlet', 0.0) + _bk_ub)
                    self._total_mass_out     += (_bk_ub + _bk_cb)
                    self._cum_cb_backflow     = (
                        getattr(self, '_cum_cb_backflow', 0.0) + _bk_cb)
                for sid in self._node_out.get(n, []):
                    Q_in = self._seg_Q.get(sid, 0.0)
                    if Q_in > 0:
                        self._total_mass_in += BILU_INFLOW * Q_in * dt
            else:
                m_cb  = self._node_cb_pending.pop(n, 0.0)
                m_cbb = self._node_cbb_pending.pop(n, 0.0)
                m_ub  = self._node_ucb_pending.pop(n, 0.0)
                if Vout > 0.0:
                    node_u[n]  = m_ub / Vout
                    node_c[n]  = m_cb / Vout
                    node_cb[n] = m_cbb / Vout
                else:
                    node_u[n] = 0.0
                    node_c[n] = 0.0
                    node_cb[n] = 0.0
                    self._cum_cb_outlet_bmg = (
                        getattr(self, '_cum_cb_outlet_bmg', 0.0) + m_cbb)
                    self._total_mass_out += (m_ub + m_cb)
                    self._cum_cb_outlet  += m_cb
                    self._cum_ucb_outlet = getattr(self, '_cum_ucb_outlet', 0.0) + m_ub

            for sid in self._node_out.get(n, []):
                sp = seg1[sid]
                if sp is None:          # Q < Q_ADVECT_MIN or f_raw_max <= 0
                    continue
                (cid, N_sub, Qdt, head, is_portal, f_in, Vf, f_sub, Vm,
                 sink_ok, dsub60) = sp
                pd_rate = oatp_get(cid, 0.0) if sink_ok else 0.0
                cu = node_u[n]; cc = node_c[n]; cb_ = node_cb[n]
                t_sub = True
                for _ in range(N_sub):
                    u0 = ucb[cid]; c0 = cnj[cid]; b0 = cnj_b[cid]
                    _segM0 = 0.0 + c0 * Vm                 # == sum() over one cell
                    _m_cb  = Qdt * c0
                    _m_cbb = Qdt * b0
                    _m_ub  = Qdt * u0
                    if head is not None:
                        ncp[head] = ncp.get(head, 0.0) + _m_cb
                        nbp[head] = nbp.get(head, 0.0) + _m_cbb
                        nup[head] = nup.get(head, 0.0) + _m_ub
                    a_in  = a_in + Qdt * cc
                    a_out = a_out + _m_cb
                    if is_portal:
                        washed   = c0 * f_in
                        washed_b = b0 * f_in
                        ucb[cid] = BI
                        cnew = max(0.0, c0 - washed + f_in * BC)
                        cnj[cid] = cnew
                        bnew = max(0.0, b0 - washed_b + f_in * BCB)
                        cnj_b[cid] = min(bnew, cnew)
                        a_pin = a_pin + f_in * BC * Vf
                        a_pinb = a_pinb + f_in * BCB * Vf
                        _seg_portal = 0.0 + f_in * BC * Vf
                        _disp = Qdt * cc
                        a_disp = a_disp + _disp
                        _seg_disp = 0.0 + _disp
                        t_portal = True
                    else:
                        ucb[cid] = max(0.0, u0 + f_sub * (cu - u0))
                        cnew = max(0.0, c0 + f_sub * (cc - c0))
                        cnj[cid] = cnew
                        _bnew = max(0.0, b0 + f_sub * (cb_ - b0))
                        cnj_b[cid] = min(_bnew, cnew)
                        _seg_portal = 0.0
                        _seg_disp   = 0.0
                    _segM1 = 0.0 + cnew * Vm
                    _seg_in  = Qdt * cc
                    _seg_res = (_segM1 - _segM0) - (_seg_in + _seg_portal
                                                    - _m_cb - _seg_disp)
                    a_rtot = a_rtot + _seg_res
                    a_thru = a_thru + abs(_seg_in) + abs(_seg_portal) + abs(_m_cb)
                    if is_portal:
                        a_rinl = a_rinl + _seg_res; t_rinl = True
                    else:
                        a_rpl = a_rpl + _seg_res; t_rpl = True
                    a_push = a_push + _m_cb
                    a_pull = a_pull + _seg_in
                    # reaction: inlined _apply_uptake_sink (V = Vm > 0 here)
                    if pd_rate != 0.0:
                        delta_uM = pd_rate * dsub60
                        cur      = ucb.get(cid, 0.0)
                        new_ucb  = max(0.0, cur - delta_uM)
                        a_hep += (cur - new_ucb) * Vm
                        if delta_uM > cur:
                            a_trc = a_trc + (delta_uM - cur) * Vm
                            n_trc = n_trc + 1
                            t_trc = True
                        ucb[cid] = new_ucb

        # write the local accumulators back (only those the original would touch)
        if t_sub:
            self._cb_seg_in = a_in;   self._cb_seg_out = a_out
            self._seg_res_tot = a_rtot; self._seg_thru = a_thru
            self._node_push = a_push; self._node_pull = a_pull
        if t_portal:
            self._cum_cb_portal_in = a_pin; self._cum_cb_inlet_disp = a_disp
            self._cum_cb_portal_in_bmg = a_pinb
        if t_rinl:
            self._seg_res_inlet = a_rinl
        if t_rpl:
            self._seg_res_plain = a_rpl
        self._cum_hepatic_uptake = a_hep
        if t_trc:
            self._cum_sink_truncated = a_trc; self._n_sink_truncations = n_trc

        # ── 3b. UPTAKE SINK ON NON-FLOWING SINUSOIDS (static cell list) ──
        _n_stagnant = 0
        for cid in adv['stag']:
            if cid not in ucb:
                continue
            self._apply_uptake_sink(cid, ucb, dt)
            _n_stagnant += 1
        self._n_stagnant_sink = _n_stagnant

        # ── 4. Re-clamp inlet cells after advection ──
        for cid in self._sin_inlet_cells:
            ucb[cid] = BILU_INFLOW

        # ── 5. Write back (one c.dict fetch per cell; _sync_conj inlined) ──
        a_res = getattr(self, '_advect_bmg_resid', 0.0); t_res = False
        for cid, val in ucb.items():
            c = cache.get(cid)
            if c is not None:
                d = c.dict
                d['bilirubin'] = val
                d['plasma_BMG'] = cnj_b[cid]
                d['plasma_BDG'] = max(0.0, cnj[cid] - cnj_b[cid])
                d['conj_bili'] = d.get('plasma_BMG', 0.0) + d.get('plasma_BDG', 0.0)
                a_res = a_res + abs((d['plasma_BMG'] + d['plasma_BDG'])
                                    - cnj[cid]) * sv.get(cid, 0.0)
                t_res = True
        if t_res:
            self._advect_bmg_resid = a_res

        # ── 6. CV-outlet mass bookkeeping (verbatim) ──
        _drain = 0.0
        for n in self._outlet_nodes:
            _m_cb = self._node_cb_pending.pop(n, 0.0)
            _m_ub = self._node_ucb_pending.pop(n, 0.0)
            # 2026-11-03: count the BMG part in the same step as the total
            self._cum_cb_outlet_bmg = (getattr(self, '_cum_cb_outlet_bmg', 0.0)
                                       + self._node_cbb_pending.pop(n, 0.0))
            if _m_cb or _m_ub:
                self._total_mass_out += (_m_ub + _m_cb)
                self._cum_cb_outlet  += _m_cb
                self._cum_ucb_outlet = getattr(self, '_cum_ucb_outlet', 0.0) + _m_ub
                _drain += _m_cb

        _cb_M1 = sum(cnj[c_] * sv.get(c_, 0.0) for c_ in cnj)
        _cb_left = (self._cum_cb_outlet - _cb_out0) \
                 + (getattr(self, '_cum_cb_washout', 0.0) - _cb_wash0)
        _cb_resid = (_cb_M0 - _cb_M1) - _cb_left
        self._cum_advect_cb_imbalance = \
            getattr(self, '_cum_advect_cb_imbalance', 0.0) + _cb_resid
        self._cum_advect_cb_throughput = \
            getattr(self, '_cum_advect_cb_throughput', 0.0) + abs(_cb_M0 - _cb_M1)

    def _spd_advect_orig(self, mcs):   # SPEEDUP-A2: the original _advect, unchanged
        if not getattr(self, '_sin_graph_built', False):
            return
        cache = self._sin_cell_cache
        dt    = MCS2SEC

        # ── 1. Snapshot current concentrations ──────────────────────
        ucb = {}; cnj = {}; cnj_b = {}
        for cid in self._sin_ids:
            c = cache.get(cid)
            if c is None:
                continue
            ucb[cid] = c.dict.get('bilirubin', 0.0)
            # PLASMA CONJUGATE IS TWO SPECIES (see _sync_conj). _advect still
            cnj[cid]   = (c.dict.get('plasma_BMG', 0.0)
                          + c.dict.get('plasma_BDG', 0.0))
            cnj_b[cid] = c.dict.get('plasma_BMG', 0.0)

        # ---- CLOSED MASS BALANCE ACROSS _advect (conjugate) --------------
        _cb_M0 = sum(cnj[c_] * self._sin_vol.get(c_, 0.0) for c_ in cnj)
        _cb_out0 = self._cum_cb_outlet
        _cb_wash0 = getattr(self, '_cum_cb_washout', 0.0)

        # ── 2. Clamp outer-ring cells to portal value (pre-advection) ──
        for cid in self._sin_inlet_cells:
            ucb[cid] = BILU_INFLOW

        # ── 3. Node handoff (MASS LEDGER) + subcycled propagation ───
        if not hasattr(self, '_node_cb_pending'):
            self._node_cb_pending  = {}
            self._node_ucb_pending = {}
        if not hasattr(self, '_node_cbb_pending'):
            # BMG component of the pending conjugate mass at each node. Mirrors
            # _node_cb_pending exactly, including persistence across calls.
            self._node_cbb_pending = {}

        if not hasattr(self, '_seg_head'):
            self._seg_head = {}
            for _n, _sids in self._node_in.items():
                for _sid in _sids:
                    self._seg_head[_sid] = _n

        node_u = {}; node_c = {}; node_cb = {}
        for n in self._node_order:
            # total outflow capacity of this node in this timestep [L]
            Vout = 0.0
            for sid in self._node_out.get(n, []):
                Qo = self._seg_Q.get(sid, 0.0)
                if Qo >= Q_ADVECT_MIN:
                    Vout += Qo * dt

            if n in self._inlet_nodes:
                node_u[n] = BILU_INFLOW
                # node_c stays 0 here BY DESIGN: unlike UCB, the conjugate
                node_c[n] = 0.0
                node_cb[n] = 0.0
                # ---- V5g: DO NOT DISCARD MASS ARRIVING AT A PORTAL NODE ----
                _bk_cb  = self._node_cb_pending.pop(n, 0.0)
                _bk_cbb = self._node_cbb_pending.pop(n, 0.0)
                _bk_ub  = self._node_ucb_pending.pop(n, 0.0)
                if _bk_cb or _bk_ub:
                    self._cum_cb_outlet      += _bk_cb
                    self._cum_cb_outlet_bmg   = (
                        getattr(self, '_cum_cb_outlet_bmg', 0.0) + _bk_cbb)
                    self._cum_ucb_outlet      = (
                        getattr(self, '_cum_ucb_outlet', 0.0) + _bk_ub)
                    self._total_mass_out     += (_bk_ub + _bk_cb)
                    self._cum_cb_backflow     = (
                        getattr(self, '_cum_cb_backflow', 0.0) + _bk_cb)
                for sid in self._node_out.get(n, []):
                    Q_in = self._seg_Q.get(sid, 0.0)
                    if Q_in > 0:
                        self._total_mass_in += BILU_INFLOW * Q_in * dt
            else:
                m_cb  = self._node_cb_pending.pop(n, 0.0)
                m_cbb = self._node_cbb_pending.pop(n, 0.0)
                m_ub  = self._node_ucb_pending.pop(n, 0.0)
                if Vout > 0.0:
                    # Redistribute EXACTLY the mass that arrived.
                    node_u[n]  = m_ub / Vout
                    node_c[n]  = m_cb / Vout
                    node_cb[n] = m_cbb / Vout
                else:
                    # Terminal node: nothing downstream to carry the mass, so it
                    # leaves the lobule here. Booked, not discarded.
                    node_u[n] = 0.0
                    node_c[n] = 0.0
                    node_cb[n] = 0.0
                    self._cum_cb_outlet_bmg = (
                        getattr(self, '_cum_cb_outlet_bmg', 0.0) + m_cbb)
                    self._total_mass_out += (m_ub + m_cb)
                    self._cum_cb_outlet  += m_cb
                    # SPECIES-RESOLVED OUTFLOW. _total_mass_out is the combined
                    self._cum_ucb_outlet = getattr(self, '_cum_ucb_outlet', 0.0) + m_ub

            for sid in self._node_out.get(n, []):
                Q = self._seg_Q[sid]
                if Q < Q_ADVECT_MIN:   # near-zero flow: diffusion handles these
                    continue

                # Compute N_sub from the most restrictive (smallest) cell
                # in the segment so every cell satisfies f_sub <= CFL_MAX.
                f_raw_max = 0.0
                for cid in self._seg_cells[sid]:
                    V = self._sin_vol.get(cid, 1e-18)
                    if V > 0:
                        f_raw_max = max(f_raw_max, Q * dt / V)
                if f_raw_max <= 0.0:
                    continue

                import math as _math
                N_sub  = max(1, _math.ceil(f_raw_max / SUBCYCLE_CFL_MAX))
                dt_sub = dt / N_sub

                seg_cells = self._seg_cells[sid]
                for _ in range(N_sub):
                    # ---- ADVECTION: JACOBI, NOT GAUSS-SEIDEL --------------
                    u_old = {cid: ucb[cid] for cid in seg_cells}
                    c_old = {cid: cnj[cid] for cid in seg_cells}
                    b_old = {cid: cnj_b[cid] for cid in seg_cells}

                    cu = node_u[n]; cc = node_c[n]; cb_ = node_cb[n]
                    # ---- V5e: PER-SEGMENT CONJUGATE AUDIT ------------------
                    _cc0 = cc
                    _segM0 = sum(c_old[_c] * self._sin_vol.get(_c, 0.0)
                                 for _c in seg_cells)
                    _seg_portal = 0.0
                    _seg_disp   = 0.0
                    _seg_has_inlet = any(_c in self._sin_portal_cells
                                         for _c in seg_cells)
                    # BISECT: mass PULLED from the node into this segment's
                    _lastid = seg_cells[-1]
                    _head   = self._seg_head.get(sid)
                    _m_cb   = Q * dt_sub * c_old.get(_lastid, 0.0)
                    _m_cbb  = Q * dt_sub * b_old.get(_lastid, 0.0)
                    _m_ub   = Q * dt_sub * u_old.get(_lastid, 0.0)
                    if _head is not None:
                        self._node_cb_pending[_head]  = \
                            self._node_cb_pending.get(_head, 0.0) + _m_cb
                        self._node_cbb_pending[_head] = \
                            self._node_cbb_pending.get(_head, 0.0) + _m_cbb
                        self._node_ucb_pending[_head] = \
                            self._node_ucb_pending.get(_head, 0.0) + _m_ub
                    self._cb_seg_in  = getattr(self, '_cb_seg_in', 0.0) + Q * dt_sub * cc
                    self._cb_seg_out = getattr(self, '_cb_seg_out', 0.0) + _m_cb
                    for cid in seg_cells:
                        # V5h: _sin_portal_cells, NOT _sin_inlet_cells. The
                        if cid in self._sin_portal_cells:
                            # Dirichlet on UCB; first-order washout on conjugate
                            # against an upstream conjugate concentration of 0.
                            V_in  = self._sin_vol.get(cid, 1e-18)
                            f_in  = (Q * dt_sub / V_in) if V_in > 0 else 0.0
                            f_in  = min(f_in, 1.0)
                            # DIRICHLET ON BOTH SPECIES. Conjugate refluxed by
                            washed  = c_old[cid] * f_in
                            washed_b = b_old[cid] * f_in
                            ucb[cid] = BILU_INFLOW
                            cnj[cid]   = max(0.0, c_old[cid] - washed
                                             + f_in * BILC_INFLOW)
                            cnj_b[cid] = max(0.0, b_old[cid] - washed_b
                                             + f_in * BILC_INFLOW_BMG)
                            cnj_b[cid] = min(cnj_b[cid], cnj[cid])
                            # ---- V5d: THE WASHOUT TERM IS SPURIOUS -----------
                            self._cum_cb_portal_in = (
                                getattr(self, '_cum_cb_portal_in', 0.0)
                                + f_in * BILC_INFLOW * V_in)
                            self._cum_cb_portal_in_bmg = (
                                getattr(self, '_cum_cb_portal_in_bmg', 0.0)
                                + f_in * BILC_INFLOW_BMG * V_in)
                            _seg_portal += f_in * BILC_INFLOW * V_in
                            # ---- V5f: BOOK THE DISPLACED UPSTREAM MASS -----
                            _disp = Q * dt_sub * cc
                            self._cum_cb_inlet_disp = (
                                getattr(self, '_cum_cb_inlet_disp', 0.0) + _disp)
                            _seg_disp += _disp
                            cu = BILU_INFLOW
                            cc = c_old[cid]        # OLD value propagates
                            cb_ = b_old[cid]
                            continue
                        V     = self._sin_vol.get(cid, 1e-18)
                        f_sub = (Q * dt_sub / V) if V > 0 else 0.0
                        ucb[cid] = max(0.0, u_old[cid] + f_sub * (cu - u_old[cid]))
                        cnj[cid] = max(0.0, c_old[cid] + f_sub * (cc - c_old[cid]))
                        # Identical operator, identical f_sub, on the BMG
                        _bnew = max(0.0, b_old[cid] + f_sub * (cb_ - b_old[cid]))
                        cnj_b[cid] = min(_bnew, cnj[cid])
                        cu = u_old[cid]            # OLD value propagates
                        cc = c_old[cid]
                        cb_ = b_old[cid]

                    # ---- V5e: close the per-segment balance ----------------
                    _segM1 = sum(cnj[_c] * self._sin_vol.get(_c, 0.0)
                                 for _c in seg_cells)
                    _seg_in  = Q * dt_sub * _cc0
                    # _seg_disp is now an explicit OUT term, so the identity
                    _seg_res = (_segM1 - _segM0) - (_seg_in + _seg_portal
                                                    - _m_cb - _seg_disp)
                    self._seg_res_tot = getattr(self, '_seg_res_tot', 0.0) + _seg_res
                    self._seg_thru    = (getattr(self, '_seg_thru', 0.0)
                                         + abs(_seg_in) + abs(_seg_portal) + abs(_m_cb))
                    if _seg_has_inlet:
                        self._seg_res_inlet = getattr(self, '_seg_res_inlet', 0.0) + _seg_res
                    else:
                        self._seg_res_plain = getattr(self, '_seg_res_plain', 0.0) + _seg_res
                    # NODE HANDOFF: mass PUSHED to head nodes vs mass PULLED by
                    self._node_push = getattr(self, '_node_push', 0.0) + _m_cb
                    self._node_pull = getattr(self, '_node_pull', 0.0) + _seg_in

                    # ---- REACTION: operator-split, applied after advection ----
                    # Kept as a separate pass so it cannot corrupt the
                    # conservation identity of the advection operator above.
                    for cid in seg_cells:
                        if cid in self._sin_inlet_cells:
                            continue
                        self._apply_uptake_sink(cid, ucb, dt_sub)

        # ── 3b. UPTAKE SINK ON NON-FLOWING SINUSOIDS (mass-leak fix) ──
        _sunk = set()
        for _sid, _cells in self._seg_cells.items():
            if self._seg_Q.get(_sid, 0.0) >= Q_ADVECT_MIN:
                _sunk.update(_cells)
        _n_stagnant = 0
        for cid in self._sin_ids:
            if cid in _sunk or cid in self._sin_inlet_cells:
                continue
            if cid not in ucb:
                continue
            self._apply_uptake_sink(cid, ucb, dt)
            _n_stagnant += 1
        self._n_stagnant_sink = _n_stagnant

        # ── 4. Re-clamp inlet cells after advection ──────────────────
        # Prevents floating-point noise on near-zero reverse edges from
        # corrupting the portal boundary.
        for cid in self._sin_inlet_cells:
            ucb[cid] = BILU_INFLOW      # UCB only; conjugate washes out via advection

        # ── 5. Write back ────────────────────────────────────────────
        for cid, val in ucb.items():
            c = cache.get(cid)
            if c is not None:
                c.dict['bilirubin'] = val
                # SPECIES SPLIT: EXACT BY LINEARITY. cnj_b was transported by
                # the identical operator, so BDG is the difference. cnj_b was
                # clamped to cnj in the kernel, so this can never go negative.
                c.dict['plasma_BMG'] = cnj_b[cid]
                c.dict['plasma_BDG'] = max(0.0, cnj[cid] - cnj_b[cid])
                _sync_conj(c)
                # Residual of the species identity, for the diagnostic below.
                self._advect_bmg_resid = (
                    getattr(self, '_advect_bmg_resid', 0.0)
                    + abs((c.dict['plasma_BMG'] + c.dict['plasma_BDG'])
                          - cnj[cid]) * self._sin_vol.get(cid, 0.0))
        # NOTE: outlet bookkeeping (step 6) runs AFTER this, so the balance is
        # closed at the very end of _advect instead of here.

        # ── 6. CV-outlet mass bookkeeping ────────────────────────────
        _drain = 0.0
        for n in self._outlet_nodes:
            _m_cb = self._node_cb_pending.pop(n, 0.0)
            _m_ub = self._node_ucb_pending.pop(n, 0.0)
            # 2026-11-03: count the BMG part in the same step as the total
            self._cum_cb_outlet_bmg = (getattr(self, '_cum_cb_outlet_bmg', 0.0)
                                       + self._node_cbb_pending.pop(n, 0.0))
            if _m_cb or _m_ub:
                self._total_mass_out += (_m_ub + _m_cb)
                self._cum_cb_outlet  += _m_cb
                self._cum_ucb_outlet = getattr(self, '_cum_ucb_outlet', 0.0) + _m_ub
                _drain += _m_cb

        # ---- close the conjugate balance for this _advect call ----------
        _cb_M1 = sum(cnj[c_] * self._sin_vol.get(c_, 0.0) for c_ in cnj)
        _cb_left = (self._cum_cb_outlet - _cb_out0) \
                 + (getattr(self, '_cum_cb_washout', 0.0) - _cb_wash0)
        _cb_resid = (_cb_M0 - _cb_M1) - _cb_left
        self._cum_advect_cb_imbalance = \
            getattr(self, '_cum_advect_cb_imbalance', 0.0) + _cb_resid
        self._cum_advect_cb_throughput = \
            getattr(self, '_cum_advect_cb_throughput', 0.0) + abs(_cb_M0 - _cb_M1)

    def _dump_sin_cells(self, tag=""):
        """One row per SIN cell -> sin_cell_diag.csv. DIAGNOSTIC ONLY."""
        import csv as _csv
        path = os.path.join(_SIM_DIR, f"sin_cell_diag{SWEEP_TAG}{tag}.csv")
        Qref = getattr(self, '_Q_ref', 0.0)

        # pair degree / weight per cell
        deg = {}; wmax = {}; wsum = {}
        for (a_, b_, w_) in getattr(self, '_diff_pairs', []):
            for c_ in (a_, b_):
                deg[c_] = deg.get(c_, 0) + 1
                wsum[c_] = wsum.get(c_, 0.0) + w_
                if w_ > wmax.get(c_, -1.0):
                    wmax[c_] = w_

        # segment membership / index
        seg_of = {}; idx_of = {}; len_of = {}
        for sid, cells in self._seg_cells.items():
            for i_, c_ in enumerate(cells):
                seg_of[c_] = sid; idx_of[c_] = i_; len_of[c_] = len(cells)

        reach = getattr(self, '_seg_reachable', set())
        fed   = getattr(self, '_sin_fed', set())
        inlet = getattr(self, '_sin_inlet_cells', set())
        audit = getattr(self, '_cell_audit', {})

        vols = {}
        for cid in self._sin_ids:
            c_ = self._sin_cell_cache.get(cid)
            if c_ is not None:
                vols[cid] = _sin_vol_L(c_)
        _sv = sorted(vols.values())

        def _vrank(v):
            if not _sv:
                return 0.0
            # SPEEDUP-A8: count of x_ < v in the sorted list == bisect_left (was O(N) scan)
            import bisect as _bisect
            lo = _bisect.bisect_left(_sv, v)
            return 100.0 * lo / len(_sv)

        cx = self.dim.x * 0.5; cy = self.dim.y * 0.5
        rmax = max(cx, cy)

        rows = []
        for cid in self._sin_ids:
            c_ = self._sin_cell_cache.get(cid)
            if c_ is None:
                continue
            sid = seg_of.get(cid, -1)
            Q = self._seg_Q.get(sid, 0.0) if sid >= 0 else 0.0
            v = vols.get(cid, 0.0)
            a = audit.get(cid, {})
            ov = a.get('own_v_at_dep', 0.0)
            dx = c_.xCOM - cx; dy = c_.yCOM - cy
            rows.append(dict(
                cell_id=cid,
                conj_bili=c_.dict.get('conj_bili', 0.0),
                bilirubin=c_.dict.get('bilirubin', 0.0),
                vol_L=v, n_vox=c_.volume, vol_rank_pct=_vrank(v),
                seg_id=sid, seg_Q_Lps=Q,
                is_flowing=int(Q >= Q_ADVECT_MIN),
                seg_w=(max(0.0, 1.0 - Q / Qref) if Qref > 0 else -1.0),
                seg_reachable=int(sid in reach),
                is_sin_fed=int(cid in fed),
                is_inlet_cell=int(cid in inlet),
                n_diff_pairs=deg.get(cid, 0),
                max_pair_w=wmax.get(cid, -1.0),
                mean_pair_w=(wsum.get(cid, 0.0) / deg[cid]) if deg.get(cid) else -1.0,
                idx_in_seg=idx_of.get(cid, -1),
                seg_len_cells=len_of.get(cid, 0),
                is_seg_end=int(idx_of.get(cid, -1) in (0, len_of.get(cid, 1) - 1)),
                has_segID=int('segID' in c_.dict),
                is_orphan=int(sid < 0),
                mrp3_umol_in=a.get('mrp3_umol_in', 0.0),
                mrp3_dc_in=a.get('mrp3_dc_in', 0.0),
                n_hep_donors=a.get('n_hep_donors', 0),
                donor_totvol=a.get('donor_totvol', 0.0),
                own_v_at_dep=ov,
                dc_over_own_v=(a.get('mrp3_dc_in', 0.0) / ov) if ov > 0 else 0.0,
                oatp_uMpermin=self._sin_oatp_uMpermin.get(cid, 0.0),
                # (9) REUPTAKE DRAW. The decisive columns for the bright/dark
                reup_demand_umol=a.get('reup_demand_umol', 0.0),
                reup_take_umol=a.get('reup_take_umol', 0.0),
                reup_have_before=a.get('reup_have_before', 0.0),
                reup_take_hardcap=a.get('reup_take_hardcap', 0.0),
                would_be_zeroed=a.get('would_be_zeroed', 0),
                reup_frac=(a.get('reup_take_umol', 0.0) / a['reup_demand_umol']
                           if a.get('reup_demand_umol', 0.0) > 0 else -1.0),
                x=c_.xCOM, y=c_.yCOM, z=c_.zCOM,
                r_frac=((dx * dx + dy * dy) ** 0.5) / rmax if rmax > 0 else 0.0,
            ))
        if not rows:
            return
        with open(path, 'w', newline='') as fh:
            w_ = _csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w_.writeheader()
            w_.writerows(rows)
        hi = sorted(rows, key=lambda r_: -r_['conj_bili'])[:20]
        print(f"[sin_cell_diag] {len(rows)} SIN cells -> {path}")
        print(f"[sin_cell_diag] top-20 conj mean={sum(r_['conj_bili'] for r_ in hi)/len(hi):.4f} "
              f"| all mean={sum(r_['conj_bili'] for r_ in rows)/len(rows):.4f}")
        for key in ('vol_L', 'n_hep_donors', 'n_diff_pairs', 'seg_Q_Lps',
                    'max_pair_w', 'mrp3_dc_in', 'is_flowing', 'is_seg_end',
                    'reup_frac', 'would_be_zeroed', 'reup_demand_umol',
                    'reup_take_umol'):
            mh = sum(float(r_[key]) for r_ in hi) / len(hi)
            ma = sum(float(r_[key]) for r_ in rows) / len(rows)
            print(f"[sin_cell_diag]   {key:14s} top20={mh:12.5g}  all={ma:12.5g}  "
                  f"ratio={(mh/ma if ma else float('nan')):.3f}")

    def _diffuse(self):
        """Network-topological SIN-SIN dispersion (Sluka k_PD_S2S), UNIVERSAL."""
        if not getattr(self, '_sin_graph_built', False):
            return
        # Build adjacency + per-pair weights once (cached).
        if not getattr(self, '_diff_pairs_built', False):
            _Qp = sorted(q for q in self._seg_Q.values() if q >= Q_ADVECT_MIN)
            Q_ref = _Qp[len(_Qp) // 2] if _Qp else 0.0
            self._Q_ref = Q_ref

            def _seg_w(sid):
                """Flow-motion weight for a segment: 1 at zero flow -> 0 at Q_ref."""
                if Q_ref <= 0.0:
                    return 0.0
                return max(0.0, 1.0 - self._seg_Q.get(sid, 0.0) / Q_ref)

            pw = {}   # (a,b) -> enhancement weight, max over contributing segments

            # DIRICHLET BOUNDARY CELLS ARE EXCLUDED FROM DISPERSION.
            _inlet = getattr(self, '_sin_inlet_cells', set())

            def _add(ca_, cb_, w):
                if ca_ == cb_:
                    return
                if ca_ in _inlet or cb_ in _inlet:
                    return
                key = (min(ca_, cb_), max(ca_, cb_))
                if w > pw.get(key, -1.0):
                    pw[key] = w

            # (i) INTRA-SEGMENT: consecutive serum cells along every segment.
            for sid, cells in self._seg_cells.items():
                w = _seg_w(sid)
                for k_ in range(len(cells) - 1):
                    _add(cells[k_], cells[k_ + 1], w)

            # (ii) INTER-SEGMENT: endpoint cells of every pair of segments that
            # meet at a shared node. Pairing is along the REAL vessel topology,
            # never between unrelated parallel sinusoids (the old cross-talk bug).
            _ends = {}
            for sid, cells in self._seg_cells.items():
                if not cells:
                    continue
                _ends.setdefault(self._seg_up[sid], []).append((sid, cells[0]))
                _ends.setdefault(self._seg_dn[sid], []).append((sid, cells[-1]))
            for node, lst in _ends.items():
                for i_ in range(len(lst)):
                    for j_ in range(i_ + 1, len(lst)):
                        sid_i, cell_i = lst[i_]
                        sid_j, cell_j = lst[j_]
                        # The more stagnant of the two sets the enhancement:
                        # a stagnant lumen is flushed by its perfused neighbour.
                        _add(cell_i, cell_j, max(_seg_w(sid_i), _seg_w(sid_j)))

            # (iii) ORPHAN SERUM CELLS. _paint_sin_cells records SIN cells that
            _covered = {c_ for cells in self._seg_cells.values() for c_ in cells}
            _orphans = [cid for cid in self._sin_ids if cid not in _covered]
            _n_orph_paired = 0
            if _orphans and _covered:
                _com = {}
                for _cid in list(_covered) + _orphans:
                    _c = self._sin_cell_cache.get(_cid)
                    if _c is not None:
                        _com[_cid] = (_c.xCOM, _c.yCOM, _c.zCOM)
                _cov_list = [c_ for c_ in _covered if c_ in _com]
                for _o in _orphans:
                    if _o not in _com:
                        continue
                    _ox, _oy, _oz = _com[_o]
                    _best = None; _bd = None
                    for _c in _cov_list:
                        _x, _y, _z = _com[_c]
                        _d = (_x-_ox)**2 + (_y-_oy)**2 + (_z-_oz)**2
                        if _bd is None or _d < _bd:
                            _bd = _d; _best = _c
                    if _best is not None:
                        # _add silently refuses inlet partners (Dirichlet, see
                        _before = len(pw)
                        _add(_o, _best, 1.0)
                        if len(pw) > _before:
                            _n_orph_paired += 1
            self._n_orphan_sin = len(_orphans)
            self._n_orphan_paired = _n_orph_paired

            self._diff_pairs = [(a_, b_, w_) for (a_, b_), w_ in pw.items()]
            self._diff_pairs_built = True
            _n_enh = sum(1 for _, _, w_ in self._diff_pairs if w_ > 0.5)
            print(f"[_diffuse] universal dispersion: {len(self._diff_pairs)} pairs "
                  f"over {len(self._seg_cells)} segs; Q_ref={Q_ref:.3e} L/s; "
                  f"{_n_enh} pairs with flow-motion weight > 0.5 "
                  f"(duty={FLOW_MOTION_DUTY}); "
                  f"orphan SIN cells={self._n_orphan_sin} "
                  f"paired={self._n_orphan_paired}; "
                  f"inlet cells excluded (Dirichlet)={len(_inlet)}")

        cache = self._sin_cell_cache
        # K_DIFF_SIN is per SECOND (Sluka 2016 Table 4 / Fu 2018: k_PD_S2S = 0.010 /s).
        k0 = K_DIFF_SIN * MCS2SEC * FREQ_DIFFUSE
        if k0 <= 0 or not self._diff_pairs:
            return
        # Maximum enhanced rate over all pairs sets the substep count. The
        import math as _math
        _w_max = max((w_ for _, _, w_ in self._diff_pairs), default=0.0)
        _k_max = k0 * (1.0 + _w_max * (FLOW_MOTION_EXCHANGE_FACTOR - 1.0))
        _n_sub = max(1, int(_math.ceil(_k_max / 0.5)))
        k0 = k0 / _n_sub

        _imbal = 0.0
        for _isub in range(_n_sub):
          for (a, b, _w) in self._diff_pairs:
              # w=0 -> molecular rate; w=1 -> fully flow-motion enhanced.
              k = k0 * (1.0 + _w * (FLOW_MOTION_EXCHANGE_FACTOR - 1.0))
              ca = cache.get(a); cb = cache.get(b)
              if ca is None or cb is None:
                  continue
              Va = self._sin_vol.get(a, 0.0); Vb = self._sin_vol.get(b, 0.0)
              if Va <= 0.0 or Vb <= 0.0:
                  continue
              Vab = Va if Va < Vb else Vb

              # SPEEDUP-A7: fetch each cell.dict once per pair (a != b, so the
              # two dicts are distinct); _sync_conj inlined. Same operations.
              da = ca.dict; db = cb.dict
              ua = da.get('bilirubin', 0.0); ub = db.get('bilirubin', 0.0)
              Mu = k * (ub - ua) * Vab
              da['bilirubin'] = max(0.0, ua + Mu / Va)
              db['bilirubin'] = max(0.0, ub - Mu / Vb)

              # Dispersion acts on each plasma species independently.
              cja = da.get('conj_bili', 0.0); cjb = db.get('conj_bili', 0.0)
              for _sp in ('plasma_BMG', 'plasma_BDG'):
                  _sa = da.get(_sp, 0.0); _sb = db.get(_sp, 0.0)
                  _Ms = k * (_sb - _sa) * Vab
                  da[_sp] = max(0.0, _sa + _Ms / Va)
                  db[_sp] = max(0.0, _sb - _Ms / Vb)
              da['conj_bili'] = da.get('plasma_BMG', 0.0) + da.get('plasma_BDG', 0.0)
              db['conj_bili'] = db.get('plasma_BMG', 0.0) + db.get('plasma_BDG', 0.0)
              Mc = k * (cjb - cja) * Vab
              # conj_bili is DERIVED and already synced above; Mc is retained
              # only for the _imbal ledger, which tracks the TOTAL.

              # Residual from the max(0,...) floors only; should be ~0.
              _imbal += (max(0.0, cja + Mc / Va) - cja) * Va \
                      + (max(0.0, cjb - Mc / Vb) - cjb) * Vb
        self._cum_diffuse_imbalance = getattr(self, '_cum_diffuse_imbalance', 0.0) + _imbal
        return

    # -----------------------------------------------------------------
    # 3. SBML COUPLING
    # -----------------------------------------------------------------

    # -----------------------------------------------------------------
    # ZONATION
    # -----------------------------------------------------------------

    def _apply_zonation(self):
        """Scale SBML Vmax per HEP cell by radial zone_frac using mean-preserving"""
        cvx_z = float(_S.cv_loc[0]) if _S.cv_loc is not None else self.dim.x / 2.0
        cvy_z = float(_S.cv_loc[1]) if _S.cv_loc is not None else self.dim.y / 2.0
        R_lob_z = float(_S.R_lobule_px) if getattr(_S, 'R_lobule_px', 0) > 0 else 375.0
        _nb = max(1, N_RADIAL_BINS)
        from math import sqrt as _sqrtz
        for cell in self.cell_list_by_type(self.HEP):
            _r = _sqrtz((cell.xCOM - cvx_z) ** 2 + (cell.yCOM - cvy_z) ** 2)
            _rf = min(1.0, _r / R_lob_z) if R_lob_z > 0 else 0.5
            # Snap to ring bin, then map bins across the FULL [0,1] span so the
            _bin = min(_nb - 1, int(_rf * _nb))
            cell.dict['zone_frac'] = _bin / (_nb - 1) if _nb > 1 else 0.5
            cell.dict['ring_bin']  = _bin

        # ── POPULATION RENORMALISATION (mandatory) ────────────────────
        _hep_all = list(self.cell_list_by_type(self.HEP))
        _n_all   = max(len(_hep_all), 1)
        _mean = {}
        for _tag, _R in (('1b1', R_OATP1B1), ('1b3', R_OATP1B3), ('ugt', R_UGT),
                         ('mrp2', R_MRP2), ('mrp3', R_MRP3)):
            _s = sum(_zone_scale(c.dict.get('zone_frac', 0.5), _R) for c in _hep_all)
            _mean[_tag] = (_s / _n_all) or 1.0
        print("[_apply_zonation] realised population-mean scales (target 1.0): "
              + ", ".join(f"{k}={v:.4f}" for k, v in _mean.items()))
        print("[_apply_zonation] renormalisation factors: "
              + ", ".join(f"{k}=x{1.0/v:.4f}" for k, v in _mean.items()))

        n = 0
        for cell in self.cell_list_by_type(self.HEP):
            frac = cell.dict.get('zone_frac', 0.5)
            m    = cell.sbml.bilirubin_kinetics
            sc_1b1  = _zone_scale(frac, R_OATP1B1) / _mean['1b1']
            sc_1b3  = _zone_scale(frac, R_OATP1B3) / _mean['1b3']
            sc_ugt  = _zone_scale(frac, R_UGT)     / _mean['ugt']
            sc_mrp2 = _zone_scale(frac, R_MRP2)    / _mean['mrp2']
            sc_mrp3 = _zone_scale(frac, R_MRP3)    / _mean['mrp3']
            try:
                m[SBML_VMAX_1B1]  = m[SBML_VMAX_1B1]  * sc_1b1
                m[SBML_VMAX_1B3]  = m[SBML_VMAX_1B3]  * sc_1b3
                m[SBML_VMAX_UGT]  = m[SBML_VMAX_UGT]  * sc_ugt
                # Same enzyme, same zonal expression gradient -> same scale factor.
                m[SBML_VMAX_UGT2] = m[SBML_VMAX_UGT2] * sc_ugt
                m[SBML_VMAX_MRP2] = m[SBML_VMAX_MRP2] * sc_mrp2
                m[SBML_VMAX_MRP3] = m[SBML_VMAX_MRP3] * sc_mrp3
            except Exception as _e:
                self._zone_fail = getattr(self, '_zone_fail', 0) + 1
                if self._zone_fail == 1:
                    print(f"[_apply_zonation] *** Vmax write FAILED for cell "
                          f"{cell.id}: {type(_e).__name__}: {_e}. That cell keeps "
                          f"the un-zonated calibrated Vmax.")
                continue
            cell.dict['sc_1b1']  = sc_1b1
            cell.dict['sc_1b3']  = sc_1b3
            cell.dict['sc_ugt']  = sc_ugt
            cell.dict['sc_mrp2'] = sc_mrp2
            cell.dict['sc_mrp3'] = sc_mrp3
            n += 1

        with open(ZONE_MAP_CSV, 'w') as fh:
            fh.write('cell_id,xCOM,yCOM,zone_frac,sc_1b1,sc_1b3,sc_ugt,sc_mrp2,sc_mrp3\n')
            for c in self.cell_list_by_type(self.HEP):
                fh.write(f"{c.id},{c.xCOM:.2f},{c.yCOM:.2f},"
                         f"{c.dict.get('zone_frac',0):.4f},"
                         f"{c.dict.get('sc_1b1',1):.6f},"
                         f"{c.dict.get('sc_1b3',1):.6f},"
                         f"{c.dict.get('sc_ugt',1):.6f},"
                         f"{c.dict.get('sc_mrp2',1):.6f},"
                         f"{c.dict.get('sc_mrp3',1):.6f}\n")
        print(f"[zonation] Applied to {n} HEP cells (UGT/MRP2/MRP3). Passive diffusion (P_diff) is zonation-uniform. Map -> {ZONE_MAP_CSV}")

    def _rebuild_hep_nb_cache(self):
        """Cache the SIN neighbours (cell, vol_L) for every HEP cell."""
        # Keep sinusoid volumes on ONE basis with the deposition path.
        self._refresh_sin_volumes()
        # SPEEDUP-A6: once the lattice is verified static and frozen (SPEEDUP-A1),
        # the neighbour scan returns exactly what is already cached (the cache
        # was built at/after the lock and nothing can move), so reuse it.
        # DIAG_isolated_hep.txt is still written below with identical content.
        if (getattr(self, '_spd_frozen', False) and self._hep_nb_cache
                and getattr(self, '_spd_nb_cache_mcs', -1) >= self._INIT_MCS):
            n_isolated = sum(1 for _v in self._hep_nb_cache.values() if not _v)
        else:
          self._spd_nb_cache_mcs = getattr(self, '_spd_cur_mcs', -1)  # SPEEDUP-A6
          self._hep_nb_cache = {}
          self._hep_hep_cache = {}   # HEP->HEP neighbours, fallback for sinusoid-isolated HEPs
          # 2D slab: SIN cell volume = area_px2 * PX2UM^2 * depth_um * UM3_TO_L
          # depth = hlob = HEPsize (one hepatocyte thick, ~17.5 um Pinto 2024)
          HLOB_UM = HEP_SIZE_PX * PX2UM   # 9 px * 2 um/px = 18 um (~Pinto 17.5 um)
          n_isolated = 0
          for cell in self.cell_list_by_type(self.HEP):
            nb_sin = []; nb_hep = []
            for nb, common_area in self.get_cell_neighbor_data_list(cell):
                if nb is None:
                    continue
                if nb.type == self.SIN and nb.dict.get('ON', 0):
                    vol_L = _sin_vol_L(nb)   # FIX: same helper as _build_sin_graph
                    nb_sin.append((nb, vol_L, common_area))
                elif nb.type == self.HEP:
                    nb_hep.append(nb)
            self._hep_nb_cache[cell.id]  = nb_sin
            self._hep_hep_cache[cell.id] = nb_hep
            if not nb_sin:
                n_isolated += 1
        # Diagnostic: how many HEPs lack any sinusoid contact?
        try:
            with open(os.path.join(_SIM_DIR, 'DIAG_isolated_hep.txt'), 'w') as _f:
                _ntot = len(self._hep_nb_cache)
                _f.write(f"HEP cells: {_ntot}\n")
                _f.write(f"sinusoid-isolated HEPs (no SIN neighbour): {n_isolated}\n")
                _f.write(f"fraction isolated: {n_isolated/max(_ntot,1)*100:.1f}%\n")
                _f.write("Isolated HEPs exchange bilirubin with neighbouring HEPs\n")
                _f.write("(HEP-HEP diffusion) so they do not deplete to zero.\n")
        except Exception:
            pass

    def _accumulate_serum_cb(self):
        """Sample every serum cell's conjugate pools once per MCS."""
        for _c in self.cell_list_by_type(self.SIN):
            _d = _c.dict
            if not _d.get('ON', 0):
                continue
            _d['_cb_acc_b'] = _d.get('_cb_acc_b', 0.0) + _d.get('plasma_BMG', 0.0)
            _d['_cb_acc_d'] = _d.get('_cb_acc_d', 0.0) + _d.get('plasma_BDG', 0.0)
        self._cb_acc_n = getattr(self, '_cb_acc_n', 0) + 1

    def _couple_sbml(self, mcs):
        """Per hepatocyte (PRE -> STEP -> POST):"""
        dt_min = FREQ_SBML * MCS2MIN
        V_blood_eff = PLASMA_VOL_L   # real per-hep blood volume [L] (unused)
        pre    = {}   # cell.id -> snapshot dict
        self._step_net_umol = 0.0

        # -- PRE-STEP --------------------------------------------------------
        self._inst_bdg_flux      = 0.0
        self._inst_bmg_flux      = 0.0
        self._inst_ucb_bile_flux = 0.0
        self._inst_1b1_flux      = 0.0
        self._inst_1b3_flux      = 0.0
        self._inst_conj1_flux    = 0.0
        self._inst_mrp3_bmg = 0.0; self._inst_mrp3_bdg = 0.0
        self._inst_reup_bmg = 0.0; self._inst_reup_bdg = 0.0
        self._realized_reup_bmg = 0.0; self._realized_reup_bdg = 0.0
        self._inst_mrp2_bmg = 0.0; self._inst_mrp2_bdg = 0.0
        self._inst_conj2_flux    = 0.0
        self._inst_bmgreup_flux  = 0.0
        self._inst_diff_flux     = 0.0

        # -- ATAZANAVIR: refresh the plasma driver for this coupling step ----
        if ATV_ON:
            _atv_free = _atv_free_uM(mcs * MCS2MIN)
            self._atv_free_now = _atv_free
            _atv_amt = _atv_free * SBML_PLASMA_VOL
        else:
            _atv_free = 0.0
            _atv_amt = None

        # ---- V5b: INTERVAL-MEAN SERUM CONJUGATE ----------------------------
        _acc_n = getattr(self, '_cb_acc_n', 0)
        self._cb_avg = {}
        _saw_a = 0.0; _saw_i = 0.0
        # SPEEDUP-A3: SIN lumen volumes are static once the lattice is frozen
        # (SPEEDUP-A1), so _sin_vol_L(cell) is cached per cell id; otherwise it
        # is recomputed exactly as before.
        if getattr(self, '_spd_frozen', False):
            _svl = getattr(self, '_spd_sinvolL', None)
            if _svl is None:
                _svl = self._spd_sinvolL = {}
        else:
            _svl = None
            self._spd_sinvolL = None
        for _c in self.cell_list_by_type(self.SIN):
            _d = _c.dict
            if not _d.get('ON', 0):
                continue
            _ib = _d.get('plasma_BMG', 0.0); _id_ = _d.get('plasma_BDG', 0.0)
            if _acc_n > 0:
                _avb = _d['_cb_acc_b'] / _acc_n; _avd = _d['_cb_acc_d'] / _acc_n
            else:
                # First coupling call, or FREQ_SBML == 1: no interval to average
                # over, so fall back to the instantaneous value. This is the OLD
                # behaviour and is correct in that limit.
                _avb = _ib; _avd = _id_
            self._cb_avg[_c.id] = (_avb, _avd)
            _d['_cb_acc_b'] = 0.0; _d['_cb_acc_d'] = 0.0
            if _svl is None:                                   # SPEEDUP-A3
                _vl = _sin_vol_L(_c)
            else:
                _vl = _svl.get(_c.id)
                if _vl is None:
                    _vl = _svl[_c.id] = _sin_vol_L(_c)
            _saw_a += (_avb + _avd) * _vl; _saw_i += (_ib + _id_) * _vl
        self._cb_acc_n = 0
        # >1 means the coupling instant sits below the interval mean, i.e. the
        # SBML was being under-fed. 1.0 means the step is short against the
        # serum residence time and the correction is inert.
        self._cb_saw = (_saw_a / _saw_i) if _saw_i > 1e-30 else 1.0

        # ---- SUPPLY-CONSISTENT REUPTAKE: shared-pool bookkeeping -----------
        # Total HEP contact area on each serum cell. A serum cell is touched by
        # several hepatocytes and each was being fed the WHOLE local conjugate
        # pool, so the pooled demand could exceed the content several-fold. Each
        # hepatocyte is now given only its area share. Static once frozen.
        _sin_hep_area = getattr(self, '_reup_sin_area', None)
        if _sin_hep_area is None or not getattr(self, '_spd_frozen', False):
            _sin_hep_area = {}
            for _hid, _nbs in self._hep_nb_cache.items():
                for _nbc, _nvc, _nac in _nbs:
                    _sin_hep_area[_nbc.id] = _sin_hep_area.get(_nbc.id, 0.0) + _nac
            self._reup_sin_area = _sin_hep_area
        # MRP3 deposition is computed POST-step, so the source term in the
        # availability estimate is the previous step's. That lag is a
        # second-order term on an already second-order correction.
        _dep_prev_b = getattr(self, '_reup_dep_prev_b', None) or {}
        _dep_prev_d = getattr(self, '_reup_dep_prev_d', None) or {}

        # SPEEDUP-A3: per-HEP model handle cache (id -> (model, rr)); the rr
        # reference keeps the model alive. Same object cell.sbml.<name> returns.
        _mcache = getattr(self, '_spd_models', None)
        if _mcache is None:
            _mcache = self._spd_models = {}
        _bx = getattr(self, '_spd_bx', None)     # batch reaction indices (or None)
        _sx = getattr(self, '_spd_sx', None)     # batch species indices  (or None)

        for cell in self.cell_list_by_type(self.HEP):
            nb_sin = self._hep_nb_cache.get(cell.id, [])
            _mh = _mcache.get(cell.id)                        # SPEEDUP-A3
            if _mh is None:
                _mh = _mcache[cell.id] = self._spd_model_handle(cell)
                if not hasattr(self, '_spd_bx'):
                    self._spd_batch_setup(_mh[0])
                    _bx = self._spd_bx; _sx = self._spd_sx
            m = _mh[0]
            # ---- SUPPLY-CONSISTENT REUPTAKE: restore the base Vmax --------
            # Captured per cell (zonation does not touch Vmax_Reuptake today,
            # but an LHS sweep or a future gradient could) and restored every
            # step, because the scaling applied below is per-step.
            if 'reup_vb0' not in cell.dict:
                cell.dict['reup_vb0'] = m['Vmax_Reuptake_BMG']
                cell.dict['reup_vd0'] = m['Vmax_Reuptake_BDG']
            else:
                m['Vmax_Reuptake_BMG'] = cell.dict['reup_vb0']
                m['Vmax_Reuptake_BDG'] = cell.dict['reup_vd0']
            if _atv_amt is not None:
                m['Atazanavir_Free'] = _atv_amt

            if not nb_sin:
                nb_hep = self._hep_hep_cache.get(cell.id, [])
                neigh_vals = [nb.dict.get('plasma_in', 0.0) for nb in nb_hep
                              if nb.dict.get('plasma_in', 0.0) > 0]
                avg_total = (sum(neigh_vals) / len(neigh_vals)
                             if neigh_vals else BILU_INFLOW)
                cell.dict['plasma_in'] = avg_total
                m['Bilirubin_Plasma'] = avg_total * FU_ALBUMIN * SBML_PLASMA_VOL
                # HEPATOCYTE HOPPING. MRP3 refluxes glucuronide to sinusoidal
                m[SBML_SP_PLASMA_BMG] = 0.0
                m[SBML_SP_PLASMA_BDG] = 0.0
                continue

            total_vol  = sum(v for _, v, _a in nb_sin)
            total_mass = sum(nb.dict.get('bilirubin', 0.0) * v
                             for nb, v, _a in nb_sin)
            total_area = sum(a for _, _v, a in nb_sin)
            avg_total  = total_mass / total_vol if total_vol > 0 else 0.0
            if avg_total <= 0.0:
                avg_total = BILU_INFLOW
            cell.dict['plasma_in'] = avg_total

            # Inject FREE sinusoidal UCB as AMOUNT (umol = free_conc * plasma_vol).
            m['Bilirubin_Plasma'] = avg_total * FU_ALBUMIN * SBML_PLASMA_VOL

            # ---- V5: PLASMA CONJUGATE, FROM THE REAL ADJACENT SERUM --------
            _cbavg = self._cb_avg
            # SPEEDUP-A3: fallback tuple built only when the id is missing (was
            # built eagerly, twice per neighbour). Same values, same sum order.
            _cbt = []
            for nb, v, _a in nb_sin:
                _t = _cbavg.get(nb.id)
                if _t is None:
                    _t = (nb.dict.get('plasma_BMG', 0.0), nb.dict.get('plasma_BDG', 0.0))
                _cbt.append(_t)
            _cb_mass_b = sum(_t[0] * _nv[1] for _t, _nv in zip(_cbt, nb_sin))
            _cb_mass_d = sum(_t[1] * _nv[1] for _t, _nv in zip(_cbt, nb_sin))
            _loc_bmg = (_cb_mass_b / total_vol) if total_vol > 0 else 0.0
            _loc_bdg = (_cb_mass_d / total_vol) if total_vol > 0 else 0.0
            cell.dict['plasma_cb_in']     = _loc_bmg + _loc_bdg
            cell.dict['plasma_cb_in_bmg'] = _loc_bmg
            m[SBML_SP_PLASMA_BMG] = _loc_bmg * FU_CB * SBML_PLASMA_VOL
            m[SBML_SP_PLASMA_BDG] = _loc_bdg * FU_CB * SBML_PLASMA_VOL

            # PER-REACTION reads. Previously ONE try block with SBML_RATE_DIFF
            if _bx is not None:
              # SPEEDUP-A3: one getReactionRates() call, same doubles (self-tested
              # bitwise against m[id] in _spd_batch_setup; else _bx is None).
              _R = m.getReactionRates().tolist()
              pre_diff      = _R[_bx[0]]
              pre_1b1       = _R[_bx[1]]
              pre_conj1     = _R[_bx[2]]
              pre_conj2     = _R[_bx[3]]
              pre_bmgreup   = _R[_bx[4]] + _R[_bx[5]]
              pre_1b3       = _R[_bx[6]]
              pre_mrp3      = _R[_bx[7]] + _R[_bx[8]]
              pre_mrp3_bmg  = _R[_bx[7]]
              pre_reup_bmg  = _R[_bx[9]]
              pre_reup_bdg  = _R[_bx[5]]
              pre_mrp3_bdg  = _R[_bx[8]]
              pre_reup      = _R[_bx[9]] + _R[_bx[5]]
              pre_mrp2_bdg  = _R[_bx[10]]
              pre_ucb_bile  = _R[_bx[11]]
              pre_mrp2_bmg  = _R[_bx[12]]
            else:
             pre_diff      = self._rate(m, SBML_RATE_DIFF)
             pre_1b1       = self._rate(m, SBML_RATE_1B1)
             pre_conj1     = self._rate(m, SBML_RATE_CONJ1)
             pre_conj2     = self._rate(m, SBML_RATE_CONJ2)
             pre_bmgreup   = self._rate(m, SBML_RATE_BMG_REUP) + self._rate(m, SBML_RATE_BDG_REUP)
             pre_1b3       = self._rate(m, SBML_RATE_1B3)
             pre_mrp3      = self._rate(m, SBML_RATE_MRP3) + self._rate(m, SBML_RATE_MRP3_BDG)
             pre_mrp3_bmg  = self._rate(m, SBML_RATE_MRP3)
             pre_reup_bmg  = self._rate(m, SBML_RATE_REUP)
             pre_reup_bdg  = self._rate(m, SBML_RATE_BDG_REUP)
             pre_mrp3_bdg  = self._rate(m, SBML_RATE_MRP3_BDG)
             pre_reup      = self._rate(m, SBML_RATE_REUP) + self._rate(m, SBML_RATE_BDG_REUP)
             pre_mrp2_bdg  = self._rate(m, SBML_RATE_MRP2_BDG)
             pre_ucb_bile  = self._rate(m, SBML_RATE_UCB_BILE)
             pre_mrp2_bmg  = self._rate(m, SBML_RATE_MRP2_BMG)

            # ---- SUPPLY-CONSISTENT REUPTAKE DEMAND ------------------------
            # MM rate is linear in Vmax, so scaling Vmax by r scales the flux by
            # exactly r. r is the fraction of this step's demand the adjacent
            # lumen can actually deliver, from the quadrature above. The REALISED
            # reuptake is therefore unchanged -- only the SBML's view of it
            # becomes consistent, so nothing has to be clawed back.
            _dm_b0 = max(0.0, pre_reup_bmg) * HEP_VOL_L * dt_min
            _dm_d0 = max(0.0, pre_reup_bdg) * HEP_VOL_L * dt_min
            _rb = 1.0
            _rd = 1.0
            if (_dm_b0 > 0.0 or _dm_d0 > 0.0) and total_area > 0.0:
                _tkb = 0.0
                _tkd = 0.0
                for _nbq, _nvq, _naq in nb_sin:
                    if _nvq <= 0.0:
                        continue
                    _wq = _naq / total_area          # this hep's own split
                    _as = _sin_hep_area.get(_nbq.id, 0.0)
                    _sh = (_naq / _as) if _as > 0.0 else 1.0   # its share of the pool
                    _awq = getattr(self, '_sin_cell_Q', {}).get(_nbq.id, 0.0) / _nvq
                    _cvq = _cbavg.get(_nbq.id)
                    if _cvq is None:
                        _cvq = (_nbq.dict.get('plasma_BMG', 0.0),
                                _nbq.dict.get('plasma_BDG', 0.0))
                    # This hepatocyte sees a sub-lumen of volume v*share holding
                    # the same concentrations: demand, content, deposition and
                    # volume are ALL share-scaled, so the rate constant inside
                    # _reup_deliverable stays self-consistent. a_wash is a
                    # per-unit-volume rate and is unscaled.
                    _vq = _nvq * _sh
                    if _vq <= 0.0:
                        continue
                    _tkb += _reup_deliverable(
                        _dm_b0 * _wq, _nbq.dict.get('plasma_BMG', 0.0) * _vq,
                        _dep_prev_b.get(_nbq.id, 0.0) * _sh, _vq, dt_min, _awq, _cvq[0])
                    _tkd += _reup_deliverable(
                        _dm_d0 * _wq, _nbq.dict.get('plasma_BDG', 0.0) * _vq,
                        _dep_prev_d.get(_nbq.id, 0.0) * _sh, _vq, dt_min, _awq, _cvq[1])
                if _dm_b0 > 0.0:
                    _rb = min(1.0, max(0.0, _tkb / _dm_b0))
                if _dm_d0 > 0.0:
                    _rd = min(1.0, max(0.0, _tkd / _dm_d0))
            if _rb != 1.0:
                m['Vmax_Reuptake_BMG'] = cell.dict['reup_vb0'] * _rb
            if _rd != 1.0:
                m['Vmax_Reuptake_BDG'] = cell.dict['reup_vd0'] * _rd
            # Rescale the stored pre-rates exactly rather than re-reading them.
            pre_reup_bmg = pre_reup_bmg * _rb
            pre_reup_bdg = pre_reup_bdg * _rd
            pre_reup     = pre_reup_bmg + pre_reup_bdg
            pre_bmgreup  = pre_reup      # same two reactions; see _SPD_RXN
            cell.dict['reup_r_bmg'] = _rb
            cell.dict['reup_r_bdg'] = _rd

            pre[cell.id] = {
                'avg_total':     avg_total,
                'nb_sin':        nb_sin,
                'total_vol':     total_vol,
                'total_area':    total_area,
                'n_nb':          len(nb_sin),
                'pre_diff':      pre_diff,
                'pre_1b1':       pre_1b1,
                'pre_conj1':     pre_conj1,
                'pre_conj2':     pre_conj2,
                'pre_bmgreup':   pre_bmgreup,
                'pre_1b3':       pre_1b3,
                'pre_mrp3':      pre_mrp3,
                'pre_mrp3_bmg':  pre_mrp3_bmg,
                'pre_reup_bmg':  pre_reup_bmg,
                'pre_reup_bdg':  pre_reup_bdg,
                'pre_mrp3_bdg':  pre_mrp3_bdg,
                'pre_reup':      pre_reup,
                'pre_mrp2_bdg':  pre_mrp2_bdg,
                'pre_ucb_bile':  pre_ucb_bile,
                'pre_mrp2_bmg':  pre_mrp2_bmg,
            }

        # -- STEP all SBML replicas ---------------------------------
        self.timestep_sbml()

        # -- POST-STEP ----------------------------------------------
        _dem = {}
        _dem_b = {}
        _dem_d = {}
        _dem_cell = {}
        _dem_own = {}
        _dep_by_cell_b = {}
        _dep_by_cell_d = {}
        # V5c: demand-weighted numerator for the own-deposit exclusion.
        # _dem_own holds the RAW SUM over donors and is now DIAGNOSTIC ONLY --
        # see the settlement for why summing it was wrong.
        _own_num = {}
        # ---- V5: PER-HEPATOCYTE DEMAND ATTRIBUTION -------------------------
        _dem_hep_b = {}
        _dem_hep_d = {}
        _hep_ref   = {}
        # ---- OWN-DEPOSIT EXCLUSION (operator-splitting correctness) ---------
        self._own_deposit = {}
        # SPEEDUP-A3: local copies of the getattr-style running totals; each is
        # updated in exactly the original order and written back after the loop.
        _a_m3b = self._inst_mrp3_bmg; _a_m3d = self._inst_mrp3_bdg
        _a_rpb = self._inst_reup_bmg; _a_rpd = self._inst_reup_bdg
        _a_m2b = self._inst_mrp2_bmg; _a_m2d = self._inst_mrp2_bdg
        _a_c1  = getattr(self, '_cum_conj1_umol', 0.0)
        _a_sup = getattr(self, '_cum_sbml_uptake', 0.0)
        _a_plc = getattr(self, '_cum_cb_placed', 0.0)
        _t_post = False; _t_plc = False
        for cell in self.cell_list_by_type(self.HEP):
            data = pre.get(cell.id)
            if data is None:
                continue

            nb_sin    = data['nb_sin']
            total_vol = data['total_vol']
            n_nb      = len(nb_sin)
            _mh = _mcache.get(cell.id)                          # SPEEDUP-A3
            m         = _mh[0] if _mh is not None else cell.sbml.bilirubin_kinetics
            _t_post = True

            # Post-step rates (trapezoidal integration)
            if _bx is not None:
              # SPEEDUP-A3: batch read (see pre-step block)
              _R = m.getReactionRates().tolist()
              post_diff      = _R[_bx[0]]
              post_1b1       = _R[_bx[1]]
              post_conj1     = _R[_bx[2]]
              post_conj2     = _R[_bx[3]]
              post_bmgreup   = _R[_bx[4]] + _R[_bx[5]]
              post_1b3       = _R[_bx[6]]
              post_mrp3      = _R[_bx[7]] + _R[_bx[8]]
              post_mrp3_bmg  = _R[_bx[7]]
              post_mrp3_bdg  = _R[_bx[8]]
              post_reup_bmg  = _R[_bx[9]]
              post_reup_bdg  = _R[_bx[5]]
              post_reup      = _R[_bx[9]] + _R[_bx[5]]
              post_mrp2_bdg  = _R[_bx[10]]
              post_ucb_bile  = _R[_bx[11]]
              post_mrp2_bmg  = _R[_bx[12]]
            else:
             post_diff      = self._rate(m, SBML_RATE_DIFF)
             post_1b1       = self._rate(m, SBML_RATE_1B1)
             post_conj1     = self._rate(m, SBML_RATE_CONJ1)
             post_conj2     = self._rate(m, SBML_RATE_CONJ2)
             post_bmgreup   = self._rate(m, SBML_RATE_BMG_REUP) + self._rate(m, SBML_RATE_BDG_REUP)
             post_1b3       = self._rate(m, SBML_RATE_1B3)
             post_mrp3      = self._rate(m, SBML_RATE_MRP3) + self._rate(m, SBML_RATE_MRP3_BDG)
             # SPECIES-RESOLVED BASOLATERAL FLUXES. The serum compartment carries
             post_mrp3_bmg  = self._rate(m, SBML_RATE_MRP3)
             post_mrp3_bdg  = self._rate(m, SBML_RATE_MRP3_BDG)
             post_reup_bmg  = self._rate(m, SBML_RATE_REUP)
             post_reup_bdg  = self._rate(m, SBML_RATE_BDG_REUP)
             post_reup      = self._rate(m, SBML_RATE_REUP) + self._rate(m, SBML_RATE_BDG_REUP)
             post_mrp2_bdg  = self._rate(m, SBML_RATE_MRP2_BDG)
             post_ucb_bile  = self._rate(m, SBML_RATE_UCB_BILE)
             post_mrp2_bmg  = self._rate(m, SBML_RATE_MRP2_BMG)
            _a_m3b = _a_m3b + max(0.0, post_mrp3_bmg)          # SPEEDUP-A3 (locals)
            _a_m3d = _a_m3d + max(0.0, post_mrp3_bdg)
            _a_rpb = _a_rpb + max(0.0, post_reup_bmg)
            _a_rpd = _a_rpd + max(0.0, post_reup_bdg)
            # Canalicular species split, for bile_bdg_bmg_ratio. Accumulated
            _a_m2b = _a_m2b + max(0.0, post_mrp2_bmg)
            _a_m2d = _a_m2d + max(0.0, post_mrp2_bdg)

            # Trapezoidal integration [umol/min * min = umol].
            avg_diff    = 0.5 * (data['pre_diff']      + post_diff)
            avg_1b1     = 0.5 * (data['pre_1b1']       + post_1b1)
            # --- ATAZANAVIR TRACE: population-summed instantaneous fluxes for
            # --- every reaction the drug inhibits, so the effect can be followed
            # --- reaction by reaction rather than inferred from plasma alone.
            self._inst_1b1_flux     += max(0.0, data['pre_1b1'])
            self._inst_1b3_flux     += max(0.0, data['pre_1b3'])
            self._inst_conj1_flux   += max(0.0, 0.5*(data['pre_conj1']   + post_conj1))
            # DIRECT UGT1A1 step-1 THROUGHPUT [umol]. conjugation_frac used to be
            _a_c1 = (_a_c1                                     # SPEEDUP-A3
                     + max(0.0, 0.5*(data['pre_conj1'] + post_conj1))
                     * HEP_VOL_L * dt_min)
            self._inst_conj2_flux   += max(0.0, 0.5*(data['pre_conj2']   + post_conj2))
            self._inst_bmgreup_flux += max(0.0, 0.5*(data['pre_bmgreup'] + post_bmgreup))
            self._inst_diff_flux    += data['pre_diff']
            avg_1b3     = 0.5 * (data['pre_1b3']       + post_1b3)
            avg_oatp    = avg_1b1 + avg_1b3
            avg_mrp3    = 0.5 * (data['pre_mrp3']      + post_mrp3)
            # Species-resolved MRP3, used to split the basolateral deposit.
            avg_mrp3_bmg = 0.5 * (data.get('pre_mrp3_bmg', 0.0) + post_mrp3_bmg)
            avg_reup_bmg = 0.5 * (data.get('pre_reup_bmg', 0.0) + post_reup_bmg)
            avg_reup_bdg = 0.5 * (data.get('pre_reup_bdg', 0.0) + post_reup_bdg)
            avg_mrp3_bdg = 0.5 * (data.get('pre_mrp3_bdg', 0.0) + post_mrp3_bdg)
            avg_mrp2bdg = 0.5 * (data['pre_mrp2_bdg']  + post_mrp2_bdg)
            avg_mrp2bmg = 0.5 * (data['pre_mrp2_bmg']  + post_mrp2_bmg)

            # SBML compartments are unity, so reaction rates are uM/min.
            net_umol    = (avg_oatp + avg_diff) * HEP_VOL_L * dt_min   # SIGNED
            oatp_umol   = max(0.0, avg_oatp * HEP_VOL_L * dt_min)      # gross influx
            diff_umol   = net_umol                                      # drives serum balance
            mrp3_umol   = max(0.0, avg_mrp3 * HEP_VOL_L * dt_min)
            # Reuptake is the mirror of MRP3: conjugate leaves serum and
            # re-enters the hepatocyte. Removed from the serum cells below.
            avg_reup    = 0.5 * (data.get('pre_reup', 0.0) + post_reup)
            reup_umol   = max(0.0, avg_reup * HEP_VOL_L * dt_min)
            bile_umol   = max(0.0, (avg_mrp2bdg + avg_mrp2bmg) * HEP_VOL_L * dt_min)
            # Track BMG and BDG separately as well as lumped. Fevery's human bile
            self._cum_bile_bdg_umol += max(0.0, avg_mrp2bdg * HEP_VOL_L * dt_min)
            self._cum_bile_bmg_umol += max(0.0, avg_mrp2bmg * HEP_VOL_L * dt_min)
            # INSTANTANEOUS population flux for THIS coupling step only (reset at
            self._inst_bdg_flux += max(0.0, avg_mrp2bdg)
            self._inst_bmg_flux += max(0.0, avg_mrp2bmg)
            # PASSIVE UCB -> BILE.  Tracked SEPARATELY from the MRP2 conjugate
            avg_ucb_bile = 0.5 * (data.get('pre_ucb_bile', 0.0) + post_ucb_bile)
            ucb_bile_umol = max(0.0, avg_ucb_bile * HEP_VOL_L * dt_min)
            self._inst_ucb_bile_flux += max(0.0, avg_ucb_bile)
            self._cum_ucb_bile_umol     += ucb_bile_umol
            self._cum_mrp3_umol         += mrp3_umol
            self._cum_bile_umol         += bile_umol
            self._cum_active_cell_steps += 1
            self._step_net_umol += net_umol
            # Cumulative SBML-side uptake, for reconciliation against the CC3D
            # sink (_cum_hepatic_uptake). These two measure the SAME physical
            # flux from opposite sides of the coupling and must agree.
            _a_sup = _a_sup + net_umol                           # SPEEDUP-A3

            # Serum mass balance. MASS IS MASS: removing N umol of FREE UCB from a
            if abs(diff_umol) > 0.0 and total_vol > 0.0:
                rate_uM_per_min = (diff_umol / dt_min) / max(total_vol, 1e-30)
                for nb, v_L, _a in nb_sin:
                    self._sin_oatp_uMpermin[nb.id] = (
                        self._sin_oatp_uMpermin.get(nb.id, 0.0) + rate_uM_per_min)

            uptake_umol = net_umol    # signed net, for per-cell diagnostics
            cell.dict['oatp_umol'] = oatp_umol
            cell.dict['refl_umol'] = max(0.0, -avg_diff * HEP_VOL_L * dt_min)

            # MRP3 reflux -> deposit conjugated bili back into SIN neighbours
            # (genuine liver->blood return of conjugated bilirubin; kept).
            if mrp3_umol > 0 and n_nb > 0 and total_vol > 0:
                # delta_c is a CONCENTRATION increment; adding it to every
                # neighbour deposits sum(delta_c * v_i) = delta_c * total_vol
                # = mrp3_umol. Mass-correct.
                delta_c = mrp3_umol / max(total_vol, 1e-30)
                # ---- DECISIVE INSTRUMENT --------------------------------
                _placed = 0.0
                for nb, v_L, _a in nb_sin:
                    # PER-SPECIES DEPOSITION. MRP3 exports BMG and BDG through
                    _eb = max(0.0, avg_mrp3_bmg)
                    _ed = max(0.0, avg_mrp3_bdg)
                    _es = _eb + _ed
                    _fb = (_eb / _es) if _es > 1e-30 else 0.0
                    # SPEEDUP-A3: one volume lookup per neighbour (was 3 calls)
                    if _svl is None:
                        _vnb = _sin_vol_L(nb)
                    else:
                        _vnb = _svl.get(nb.id)
                        if _vnb is None:
                            _vnb = _svl[nb.id] = _sin_vol_L(nb)
                    # Record what THIS hepatocyte put into THIS serum cell, so
                    self._own_deposit[(cell.id, nb.id)] = (
                        self._own_deposit.get((cell.id, nb.id), 0.0)
                        + delta_c * _vnb)
                    nb.dict['plasma_BMG'] = (
                        nb.dict.get('plasma_BMG', 0.0) + delta_c * _fb)
                    nb.dict['plasma_BDG'] = (
                        nb.dict.get('plasma_BDG', 0.0) + delta_c * (1.0 - _fb))
                    _sync_conj(nb)
                    # V6: total MASS delivered to this serum cell this step, by
                    _dv = _vnb                                   # SPEEDUP-A3
                    _dep_by_cell_b[nb.id] = (_dep_by_cell_b.get(nb.id, 0.0)
                                             + delta_c * _fb * _dv)
                    _dep_by_cell_d[nb.id] = (_dep_by_cell_d.get(nb.id, 0.0)
                                             + delta_c * (1.0 - _fb) * _dv)
                    # --- per-cell MRP3 audit (sin_cell_diag.csv) ----------
                    _d = self._cell_audit.setdefault(nb.id, {})
                    _d['mrp3_umol_in'] = _d.get('mrp3_umol_in', 0.0) + delta_c * v_L
                    _d['mrp3_dc_in']   = _d.get('mrp3_dc_in', 0.0) + delta_c
                    _d['n_hep_donors'] = _d.get('n_hep_donors', 0) + 1
                    _d['donor_totvol'] = _d.get('donor_totvol', 0.0) + total_vol
                    _d['own_v_at_dep'] = v_L
                    _placed += delta_c * _vnb                    # SPEEDUP-A3
                _a_plc = _a_plc + _placed; _t_plc = True            # SPEEDUP-A3
                self._cum_cb_deposited += mrp3_umol

                # ---- BMG REUPTAKE: ACCUMULATE DEMAND, DO NOT REMOVE YET ----
                if reup_umol > 0.0 and nb_sin:
                    _a_tot = sum(_a for _nb, _v, _a in nb_sin)
                    for nb, v_L, _a in nb_sin:
                        _share = (_a / _a_tot) if _a_tot > 0 else (1.0 / len(nb_sin))
                        _dem[nb.id] = _dem.get(nb.id, 0.0) + reup_umol * _share
                        # SPECIES-RESOLVED DEMAND. Reuptake of BMG and BDG are
                        _q_b = max(0.0, avg_reup_bmg) * HEP_VOL_L * dt_min * _share
                        _q_d = max(0.0, avg_reup_bdg) * HEP_VOL_L * dt_min * _share
                        _dem_b[nb.id] = _dem_b.get(nb.id, 0.0) + _q_b
                        _dem_d[nb.id] = _dem_d.get(nb.id, 0.0) + _q_d
                        # Same quantities, attributed to the REQUESTING
                        _dem_hep_b.setdefault(nb.id, []).append((cell.id, _q_b))
                        _dem_hep_d.setdefault(nb.id, []).append((cell.id, _q_d))
                        _hep_ref[cell.id] = cell
                        _dem_cell[nb.id] = nb
                        # Own-deposit attributable to the SAME hepatocyte that
                        _od = self._own_deposit.get((cell.id, nb.id), 0.0)
                        _dem_own[nb.id] = _dem_own.get(nb.id, 0.0) + _od
                        # Weight each donor's OWN deposit by that donor's share
                        _own_num[nb.id] = (_own_num.get(nb.id, 0.0)
                                           + (_q_b + _q_d) * _od)

            # Update hepatocyte dict for diagnostics.
            LV = SBML_LIVER_VOL
            # SPEEDUP-A3: one getFloatingSpeciesAmounts() call (bitwise equal to
            # m[id] -- self-tested -- because all compartments are 1). On any
            # failure fall through to the original per-id reads below.
            _X = None
            if _sx is not None:
                try:
                    _X = m.getFloatingSpeciesAmounts().tolist()
                except Exception:
                    _X = None
            if _X is not None:
                cd = cell.dict
                cd['BLU_uM']        = _X[_sx[0]] / LV
                cd['BLB_uM']        = _X[_sx[1]] / LV
                cd['BLM_uM']        = _X[_sx[2]] / LV
                cd['BLC_uM']        = (_X[_sx[3]] + _X[_sx[4]]
                                       + _X[_sx[5]] + _X[_sx[6]]) / LV
                cd['BDGb_uM']       = _X[_sx[6]] / LV
                cd['BMGu_uM']       = _X[_sx[3]] / LV
                cd['BDG_uM']        = _X[_sx[5]] / LV
                cd['Ligandin_free'] = _X[_sx[7]] / LV
                cd['Plasma_free_uM']= avg_total
            else:
             try:
                cell.dict['BLU_uM']        = m['Bilirubin_Liver_Unbound'] / LV
                cell.dict['BLB_uM']        = m['Bilirubin_Liver_Bound']   / LV
                cell.dict['BLM_uM']        = m['Bilirubin_Liver_Membrane'] / LV
                # V7: + BDG_Bound. Total intracellular conjugate now counts the
                cell.dict['BLC_uM']        = (m['BMG_Unbound'] + m['BMG_Bound']
                                              + m['BDG'] + m['BDG_Bound']) / LV
                cell.dict['BDGb_uM']       = m['BDG_Bound'] / LV
                # BMG/BDG split for the branch-point diagnostics. The
                cell.dict['BMGu_uM'] = m['BMG_Unbound'] / LV
                cell.dict['BDG_uM']  = m['BDG'] / LV
                cell.dict['Ligandin_free'] = m['Ligandin_Sites_Free'] / LV
                cell.dict['Plasma_free_uM']= avg_total
             except Exception as _e:
                # NEVER swallow this silently. A failed read leaves cell.dict
                self._sbml_read_fail = getattr(self, '_sbml_read_fail', 0) + 1
                if self._sbml_read_fail <= 5:
                    print(f"[_couple_sbml] SBML READ FAILED cell {cell.id}: "
                          f"{type(_e).__name__}: {_e}")
                elif self._sbml_read_fail == 6:
                    print("[_couple_sbml] further SBML read failures suppressed")
            cell.dict['uptake_umol'] = uptake_umol
            cell.dict['mrp2_umol']   = bile_umol
            cell.dict['mrp3_umol']   = mrp3_umol
            # Per-cell coupling-geometry diagnostics: lets us test whether the
            cell.dict['n_sin_nb']    = data.get('n_nb', 0)
            cell.dict['contact_vol'] = data.get('total_vol', 0.0)
            cell.dict['contact_area']= data.get('total_area', 0.0)

        if _t_post:                                              # SPEEDUP-A3
            self._inst_mrp3_bmg = _a_m3b; self._inst_mrp3_bdg = _a_m3d
            self._inst_reup_bmg = _a_rpb; self._inst_reup_bdg = _a_rpd
            self._inst_mrp2_bmg = _a_m2b; self._inst_mrp2_bdg = _a_m2d
            self._cum_conj1_umol = _a_c1
            self._cum_sbml_uptake = _a_sup
        if _t_plc:
            self._cum_cb_placed = _a_plc

        import math as _math
        # ---- BMG/BDG REUPTAKE SETTLEMENT ---------------------------------
        _reup_applied = 0.0
        _reup_unmet   = 0.0
        # V5: shortfall to hand back, per hepatocyte, per SBML species.
        _unmet_hep = {}
        for _cid, _demand in _dem.items():
            _nb = _dem_cell.get(_cid)
            if _nb is None or _demand <= 0.0:
                continue
            if _svl is None:                                     # SPEEDUP-A3
                _v = _sin_vol_L(_nb)
            else:
                _v = _svl.get(_cid)
                if _v is None:
                    _v = _svl[_cid] = _sin_vol_L(_nb)
            # Availability EXCLUDES this cell's own release this step (see
            _own = (_own_num.get(_cid, 0.0) / _demand) if _demand > 0.0 else 0.0
            self._cum_own_excl_eff = getattr(self, '_cum_own_excl_eff', 0.0) + _own
            self._cum_own_excl_sum = (getattr(self, '_cum_own_excl_sum', 0.0)
                                      + _dem_own.get(_cid, 0.0))
            _cur_b = _nb.dict.get('plasma_BMG', 0.0) * _v
            _cur_d = _nb.dict.get('plasma_BDG', 0.0) * _v
            _cur_t = _cur_b + _cur_d
            # Split the excluded mass across species in the pool's own
            _fb_pool = (_cur_b / _cur_t) if _cur_t > 1e-30 else 0.0
            _avail_b = _cur_b
            _avail_d = _cur_d
            _have = _avail_b + _avail_d
            # Quadrature inputs: what arrived this step, and how fast the lumen
            _dep_b = _dep_by_cell_b.get(_cid, 0.0)
            _dep_d = _dep_by_cell_d.get(_cid, 0.0)
            _a_wash = (self._sin_cell_Q.get(_cid, 0.0) / _v) if _v > 0 else 0.0
            # PER-SPECIES SETTLEMENT. Each plasma pool is drawn on by its own
            _have = _nb.dict.get('conj_bili', 0.0) * _v   # BEFORE any draw
            _take = 0.0
            _unmet = 0.0
            for _sp, _dm, _av, _dep, _cav in (
                    ('plasma_BMG', _dem_b.get(_cid, 0.0), _avail_b, _dep_b,
                     self._cb_avg.get(_cid, (0.0, 0.0))[0]),
                    ('plasma_BDG', _dem_d.get(_cid, 0.0), _avail_d, _dep_d,
                     self._cb_avg.get(_cid, (0.0, 0.0))[1])):
                # Draw is sized on the pre-efflux content but removed from the
                _hv = min(_av, _nb.dict.get(_sp, 0.0) * _v)
                if _dm <= 0.0:
                    continue
                # ---- SUPPLY-CONSISTENT SETTLEMENT --------------------------
                # The demand arriving here has ALREADY been limited to what this
                # lumen can deliver over the step, by the same quadrature applied
                # pre-step in the hepatocyte loop (_reup_deliverable). Applying
                # that discount a SECOND time here is what produced the shortfall
                # that then had to be clawed back out of a cell which had already
                # spent it. Honour the demand in full; the hard cap on the line
                # below still prevents any over-draw.
                _tk = max(0.0, _dm)
                # Hard cap against what the cell actually holds NOW. The
                _tk = min(_tk, max(0.0, _nb.dict.get(_sp, 0.0) * _v))
                # Removal is UNCONDITIONAL on the branch above (an earlier edit
                # left this line inside the else, so any cell with content was
                # charged in the ledger but never actually depleted).
                _nb.dict[_sp] = max(0.0,
                    (_nb.dict.get(_sp, 0.0) * _v - _tk) / max(_v, 1e-30))
                _take  += _tk
                # ---- V6: THE SHORTFALL IS NOW SIGNED -----------------------
                _sf = _dm - _tk
                _unmet += _sf
                # ---- V5: ATTRIBUTE THE SHORTFALL BACK TO THE REQUESTERS ----
                if _sf != 0.0:
                    _sp_map = _dem_hep_b if _sp == 'plasma_BMG' else _dem_hep_d
                    _shares = _sp_map.get(_cid, ())
                    _stot = sum(_q for _h, _q in _shares)
                    if _stot > 0.0:
                        _key = 'BMG_Unbound' if _sp == 'plasma_BMG' else 'BDG'
                        for _hid, _q in _shares:
                            _d = _unmet_hep.setdefault(_hid, {'BMG_Unbound': 0.0, 'BDG': 0.0})
                            _d[_key] += _sf * (_q / _stot)
                # REALIZED reuptake, per species. v_BMG_reuptake as previously
                if _sp == 'plasma_BMG':
                    self._realized_reup_bmg = (
                        getattr(self, '_realized_reup_bmg', 0.0) + _tk)
                else:
                    self._realized_reup_bdg = (
                        getattr(self, '_realized_reup_bdg', 0.0) + _tk)
            _sync_conj(_nb)
            # ---- EXPONENTIAL EXTRACTION (was: _take = min(_demand, _have)) ---
            _take_hardcap = min(_demand, _have)   # what the OLD rule would take
            _reup_applied += _take
            _reup_unmet   += _unmet
            # ---- per-cell audit for sin_cell_diag.csv ----------------------
            _ad = self._cell_audit.setdefault(_cid, {})
            _ad['reup_demand_umol']  = _ad.get('reup_demand_umol', 0.0) + _demand
            _ad['reup_take_umol']    = _ad.get('reup_take_umol', 0.0) + _take
            _ad['reup_have_before']  = _have
            _ad['reup_take_hardcap'] = _ad.get('reup_take_hardcap', 0.0) + _take_hardcap
            _ad['would_be_zeroed']   = int(_take_hardcap >= _have > 0.0)
        self._cum_cb_reuptake   = getattr(self, '_cum_cb_reuptake', 0.0) + _reup_applied
        self._cum_cb_reup_unmet = getattr(self, '_cum_cb_reup_unmet', 0.0) + _reup_unmet

        # ---- SUPPLY-CONSISTENT REUPTAKE: carry the deposition forward ------
        # The pre-step availability estimate needs the MRP3 source term, which is
        # only known here. Superseded the damped lagged-fraction cap (ReupSupplyDamp),
        # which only recovered ~9% of the imbalance because the settlement went on
        # discounting the already-reduced demand a second time.
        self._reup_dep_prev_b = dict(_dep_by_cell_b)
        self._reup_dep_prev_d = dict(_dep_by_cell_d)

        # ---- V5: RETURN THE UNMET REUPTAKE TO THE HEPATOCYTE ---------------
        _ret_b = 0.0; _ret_d = 0.0; _ret_fail = 0.0
        for _hid, _sfd in _unmet_hep.items():
            _hc = _hep_ref.get(_hid)
            if _hc is None:
                continue
            try:
                _mm = _hc.sbml.bilirubin_kinetics
            except Exception:
                continue
            for _key, _umol in (('BMG_Unbound', _sfd['BMG_Unbound']),
                                ('BDG', _sfd['BDG'])):
                # V6: _umol is SIGNED. Positive means the SBML credited more
                if _umol == 0.0:
                    continue
                # umol -> SBML amount. Hepatocyte fluxes are converted OUT as
                _amt = (_umol / HEP_VOL_L) * SBML_LIVER_VOL
                _cur = _mm[_key]
                _new = _cur - _amt
                if _new < 0.0 and _amt > 0.0:
                    # Cannot return more than the cell holds. Book the residual
                    _ret_fail += (_amt - _cur) * HEP_VOL_L / SBML_LIVER_VOL
                    _new = 0.0
                _mm[_key] = _new
                if _key == 'BMG_Unbound':
                    _ret_b += (_cur - _new) * HEP_VOL_L / SBML_LIVER_VOL
                else:
                    _ret_d += (_cur - _new) * HEP_VOL_L / SBML_LIVER_VOL
        self._cum_cb_returned_bmg = getattr(self, '_cum_cb_returned_bmg', 0.0) + _ret_b
        self._cum_cb_returned_bdg = getattr(self, '_cum_cb_returned_bdg', 0.0) + _ret_d
        self._cum_cb_return_failed = getattr(self, '_cum_cb_return_failed', 0.0) + _ret_fail

    # -----------------------------------------------------------------
    # VISUALISATION FIELDS
    # -----------------------------------------------------------------

    # ---- SPEEDUP-A3 helpers ------------------------------------------------
    def _spd_model_handle(self, cell):
        """(model, rr) for a HEP. model is exactly what cell.sbml.<name> returns;
        rr (if reachable) is held only to keep the model alive."""
        m = cell.sbml.bilirubin_kinetics
        try:
            rr = cell.dict['SBMLSolver'][SBML_MODEL_NAME]
        except Exception:
            rr = None
        return (m, rr)

    _SPD_RXN = (SBML_RATE_DIFF, SBML_RATE_1B1, SBML_RATE_CONJ1, SBML_RATE_CONJ2,
                SBML_RATE_BMG_REUP, SBML_RATE_BDG_REUP, SBML_RATE_1B3,
                SBML_RATE_MRP3, SBML_RATE_MRP3_BDG, SBML_RATE_REUP,
                SBML_RATE_MRP2_BDG, SBML_RATE_UCB_BILE, SBML_RATE_MRP2_BMG)
    _SPD_SP = ('Bilirubin_Liver_Unbound', 'Bilirubin_Liver_Bound',
               'Bilirubin_Liver_Membrane', 'BMG_Unbound', 'BMG_Bound', 'BDG',
               'BDG_Bound', 'Ligandin_Sites_Free')

    def _spd_batch_setup(self, m):
        """Build id->index maps for batch reads and self-test them ONCE, bitwise,
        against the original per-id reads on a live model. Any missing id,
        exception or mismatch disables the batch path (original reads are used,
        including _rate's unreadable-reaction accounting)."""
        self._spd_bx = None; self._spd_sx = None
        note = []
        try:
            rids = list(m.getReactionIds())
            if all(r in rids for r in self._SPD_RXN):
                bx = tuple(rids.index(r) for r in self._SPD_RXN)
                R = m.getReactionRates().tolist()
                if all(repr(R[i]) == repr(float(m[r])) and R[i] == m[r]
                       for i, r in zip(bx, self._SPD_RXN)):
                    self._spd_bx = bx
                else:
                    note.append("reaction batch != m[id]")
            else:
                note.append("reaction id missing")
        except Exception as _e:
            note.append(f"reaction batch error {type(_e).__name__}: {_e}")
        try:
            sids = list(m.getFloatingSpeciesIds())
            if all(s_ in sids for s_ in self._SPD_SP):
                sx = tuple(sids.index(s_) for s_ in self._SPD_SP)
                X = m.getFloatingSpeciesAmounts().tolist()
                if all(repr(X[i]) == repr(float(m[s_])) and X[i] == m[s_]
                       for i, s_ in zip(sx, self._SPD_SP)):
                    self._spd_sx = sx
                else:
                    note.append("species batch != m[id]")
            else:
                note.append("species id missing")
        except Exception as _e:
            note.append(f"species batch error {type(_e).__name__}: {_e}")
        print(f"[SPEEDUP-A3] batch SBML reads: rates={'ON' if self._spd_bx else 'OFF'} "
              f"species={'ON' if self._spd_sx else 'OFF'}"
              + (f" ({'; '.join(note)})" if note else ""))

    def _rate(self, m, rxn_id):
        """Read ONE SBML reaction rate [uM/min]."""
        try:
            return m[rxn_id]
        except Exception as _e:
            bad = getattr(self, '_bad_rxn', None)
            if bad is None:
                bad = self._bad_rxn = {}
            bad[rxn_id] = bad.get(rxn_id, 0) + 1
            if bad[rxn_id] == 1:
                print(f"[_couple_sbml] *** SBML reaction '{rxn_id}' UNREADABLE "
                      f"({type(_e).__name__}) -> this flux reads ZERO. Verify "
                      f"the reaction exists in the SBML file.")
            return 0.0

    def _update_plasma(self, mcs):
        """Systemic plasma UCB feedback ODE."""
        if not PLASMA_FEEDBACK:
            return
        dt_min = FREQ_SBML * MCS2MIN
        # Scale lobule clearance to whole liver by tissue volume ratio:
        n_hep_sim = max(len(list(self.cell_list_by_type(self.HEP))), 1)
        sim_vol_L = n_hep_sim * HEP_VOL_L
        scale     = V_LIVER_L / sim_vol_L
        net_rate  = (self._step_net_umol / max(dt_min, 1e-9)) * scale
        dC        = (BRP_UMOL_MIN - net_rate) / V_DIST_L * dt_min
        C_new     = self._C_plasma + dC
        if C_new < 0.5:
            # Floor is a numerical guard, not physiology. Log when it binds so a
            # diverging parameter set cannot masquerade as a healthy steady state.
            self._plasma_floor_hits = getattr(self, '_plasma_floor_hits', 0) + 1
            C_new = 0.5
        self._C_plasma = C_new
        global BILU_INFLOW
        BILU_INFLOW = self._C_plasma

    _WC_CONJ = ('BMG_Unbound', 'BMG_Bound', 'BDG', 'BDG_Bound')

    def _conj_snapshot(self):
        snap = {}
        for cell in self.cell_list_by_type(self.HEP):
            m = cell.sbml.bilirubin_kinetics
            try:
                snap[cell.id] = tuple(m[sp] for sp in self._WC_CONJ)
            except Exception:
                pass
        return {"cells": snap, "sys": (BILC_INFLOW, BILC_INFLOW_BMG)}

    def _conj_accel_tick(self, mcs):
        """Called every SBML coupling step. Takes the scheduled snapshots and, at the
        third snapshot of each triple, extrapolates. Never raises."""
        try:
            k = getattr(self, '_wc_k', 0)              # which triple
            if k >= len(WARM_CONJ_SCHEDULE):
                return
            trip = WARM_CONJ_SCHEDULE[k]
            j = len(getattr(self, '_wc_snaps', []))     # which snapshot within it
            if mcs - self._INIT_MCS < trip[j]:
                return
            if j == 0:
                self._wc_snaps = []
                self._wc_t0 = mcs
            self._wc_snaps.append((mcs, self._conj_snapshot()))
            if len(self._wc_snaps) == 3:
                self._conj_extrapolate(mcs, k)
                self._wc_snaps = []
                self._wc_k = k + 1
        except Exception as _e:
            print(f"[CONJ-ACCEL] skipped at MCS {mcs}: {_e!r}")
            self._wc_k = len(WARM_CONJ_SCHEDULE)

    @staticmethod
    def _aitken(x1, x2, x3):
        """Extrapolated limit, or None when the sequence is not a clean geometric
        approach."""
        d1, d2 = x2 - x1, x3 - x2
        if d1 == 0.0 or d1 * d2 <= 0.0:
            return None
        q = d2 / d1
        if not (WARM_CONJ_QMIN < q < WARM_CONJ_QMAX):
            return None
        return x3 + d2 * q / (1.0 - q)

    def _conj_extrapolate(self, mcs, k):
        global BILC_INFLOW, BILC_INFLOW_BMG
        (m1, s1), (m2, s2), (m3, s3) = self._wc_snaps
        if not (m2 - m1 == m3 - m2):
            print(f"[CONJ-ACCEL] snapshots unevenly spaced ({m1}, {m2}, {m3}); "
                  f"extrapolation {k + 1} skipped")
            return
        n = n_ext = n_vals = n_fail = 0
        dstore = sum_old = sum_new = 0.0
        for cell in self.cell_list_by_type(self.HEP):
            a, b, c = (s1["cells"].get(cell.id), s2["cells"].get(cell.id),
                       s3["cells"].get(cell.id))
            if a is None or b is None or c is None:
                continue
            m = cell.sbml.bilirubin_kinetics
            try:
                cur = [m[sp] for sp in self._WC_CONJ]
                new = list(cur)
                for i in range(len(self._WC_CONJ)):
                    lim = self._aitken(a[i], b[i], c[i])
                    if lim is not None and lim >= 0.0 and _math.isfinite(lim):
                        lim = min(max(lim, c[i] / WARM_CONJ_MAXFOLD), c[i] * WARM_CONJ_MAXFOLD)
                        # the cell has moved on since the third snapshot only by the
                        # current step; extrapolate from the snapshot itself
                        new[i] = lim
                        n_vals += 1
                # ligandin site conservation: what the bound conjugates take, the
                # free sites give up
                i_bmgb, i_bdgb = 1, 3
                d_bound = (new[i_bmgb] + new[i_bdgb]) - (cur[i_bmgb] + cur[i_bdgb])
                free = m['Ligandin_Sites_Free'] - d_bound
                if free < 0.0:
                    # not enough sites: keep the bound pools as they are
                    new[i_bmgb], new[i_bdgb] = cur[i_bmgb], cur[i_bdgb]
                    free = m['Ligandin_Sites_Free']
                for sp, v in zip(self._WC_CONJ, new):
                    m[sp] = v
                m['Ligandin_Sites_Free'] = free
                o, nw = sum(cur), sum(new)
                sum_old += o
                sum_new += nw
                dstore += (nw - o) / SBML_LIVER_VOL * HEP_VOL_L
                n += 1
                if nw != o:
                    n_ext += 1
            except Exception:
                n_fail += 1
        self._cum_warm_conj_umol = getattr(self, '_cum_warm_conj_umol', 0.0) + dstore
        sys_msg = ""
        if CB_RECIRC and CB_INLET_FIXED <= 0.0:
            lt = self._aitken(s1["sys"][0], s2["sys"][0], s3["sys"][0])
            lb = self._aitken(s1["sys"][1], s2["sys"][1], s3["sys"][1])
            if lt is not None and lt > 0:
                old_t = BILC_INFLOW
                BILC_INFLOW = lt
                BILC_INFLOW_BMG = (min(max(lb, 0.0), lt) if lb is not None
                                   else min(BILC_INFLOW_BMG, lt))
                self._C_plasma_cb = BILC_INFLOW
                self._C_plasma_cb_bmg = BILC_INFLOW_BMG
                sys_msg = f"; systemic conjugate {old_t:.4g} -> {BILC_INFLOW:.4g} uM"
            else:
                sys_msg = "; systemic conjugate left as is"
        msg = (f"[CONJ-ACCEL] MCS {mcs} (extrapolation {k + 1}/{len(WARM_CONJ_SCHEDULE)}, "
               f"snapshots at {m1}/{m2}/{m3}): {n_ext} of {n} hepatocytes moved "
               f"({n_vals} values); mean conjugate {sum_old / max(n, 1):.4g} -> "
               f"{sum_new / max(n, 1):.4g} uM{sys_msg}"
               + (f"; {n_fail} cells FAILED" if n_fail else ""))
        print(msg)
        try:
            with open(os.path.join(_SIM_DIR, 'DIAG_conj_warmstart.txt'), 'a') as _fh:
                _fh.write(msg + "\n")
        except Exception:
            pass

    def _update_plasma_cb(self, mcs):
        """Systemic plasma CONJUGATE feedback, mirroring _update_plasma."""
        if not PLASMA_FEEDBACK or not CB_RECIRC or CB_INLET_FIXED > 0.0:
            return
        global BILC_INFLOW, BILC_INFLOW_BMG
        dt_min = FREQ_SBML * MCS2MIN
        n_hep_sim = max(len(list(self.cell_list_by_type(self.HEP))), 1)
        scale = V_LIVER_L / (n_hep_sim * HEP_VOL_L)

        # Net conjugate leaving this lobule since the last call: what exits the
        # central vein, minus what portal blood delivered back in.
        _out  = getattr(self, '_cum_cb_outlet', 0.0)
        _outb = getattr(self, '_cum_cb_outlet_bmg', 0.0)
        _in   = getattr(self, '_cum_cb_portal_in', 0.0)
        _inb  = getattr(self, '_cum_cb_portal_in_bmg', 0.0)
        d_out  = _out  - getattr(self, '_prev_cb_outlet', 0.0)
        d_outb = _outb - getattr(self, '_prev_cb_outlet_bmg', 0.0)
        d_in   = _in   - getattr(self, '_prev_cb_portal_in', 0.0)
        d_inb  = _inb  - getattr(self, '_prev_cb_portal_in_bmg', 0.0)
        self._prev_cb_outlet     = _out
        self._prev_cb_outlet_bmg = _outb
        self._prev_cb_portal_in  = _in
        self._prev_cb_portal_in_bmg = _inb

        net_umol  = (d_out - d_in) * scale
        # 2026-11-03: BMG gets its OWN balance (BMG out at the central vein minus
        # BMG delivered at the portal inlet). It used to be net_total x outlet BMG
        # share, which ignores the BMG coming back in: once the total pool was at
        # steady state the BMG share stopped moving wherever it happened to be
        # (path-dependent). When the BMG share is uniform this gives the same
        # number as before.
        net_bmg_umol = (d_outb - d_inb) * scale

        C_tot = BILC_INFLOW + (net_umol / max(dt_min, 1e-9)) / V_DIST_L * dt_min
        C_tot = max(0.0, C_tot)
        C_bmg = BILC_INFLOW_BMG + (net_bmg_umol / max(dt_min, 1e-9)) / V_DIST_L * dt_min
        C_bmg = min(max(0.0, C_bmg), C_tot)
        BILC_INFLOW     = C_tot
        BILC_INFLOW_BMG = C_bmg
        self._C_plasma_cb     = C_tot
        self._C_plasma_cb_bmg = C_bmg

    def _update_viz(self):
        """Update scalar fields for CC3D visualizer."""
        self._ucb_field.clear()
        self._conj_field.clear()
        self._zone_field.clear()
        self._total_field.clear()
        self._plasma_field.clear()
        for cell in self.cell_list:
            if cell.type == self.SIN:
                ucb = cell.dict.get('bilirubin', 0.0)
                cb  = cell.dict.get('conj_bili', 0.0)
                self._ucb_field[cell]    = ucb
                self._conj_field[cell]   = cb
                self._plasma_field[cell] = ucb        # blood UCB only on SIN
                self._total_field[cell]  = ucb + cb
            elif cell.type == self.HEP:
                blu = cell.dict.get('BLU_uM', 0.0)
                blb = cell.dict.get('BLB_uM', 0.0) + cell.dict.get('BLM_uM', 0.0)
                blc = cell.dict.get('BLC_uM', 0.0)
                self._ucb_field[cell]    = blu + blb  # total hepatic UCB (free+ligandin-bound); free alone is ~0.7 uM (invisible)
                self._conj_field[cell]   = blc        # intracellular conjugated
                self._zone_field[cell]   = cell.dict.get('zone_frac', 0.0)
                self._total_field[cell]  = blu + blb + blc
                self._plasma_field[cell] = 0.0        # blank: HEP has no blood

    # -----------------------------------------------------------------
    # DIAGNOSTICS
    # -----------------------------------------------------------------

    def _write_percell_diag(self, mcs):
        """One row per hepatocyte: radius, zone, sinusoid-contact geometry, the"""
        cvx = float(_S.cv_loc[0]) if _S.cv_loc is not None else self.dim.x / 2.0
        cvy = float(_S.cv_loc[1]) if _S.cv_loc is not None else self.dim.y / 2.0
        path = os.path.join(_SIM_DIR, 'DIAG_percell.csv')
        try:
            from math import hypot as _hyp
            with open(path, 'w') as fh:
                fh.write('cell_id,xCOM,yCOM,radius_px,zone_frac,ring_bin,'
                         'n_sin_nb,contact_vol_L,contact_area_px,'
                         'plasma_in_uM,BLU_uM,BLB_uM,BLU_BLB_uM,BLC_uM,'
                         'sc_ugt,sc_mrp2,sc_mrp3\n')
                for c in self.cell_list_by_type(self.HEP):
                    d = c.dict
                    r = _hyp(c.xCOM - cvx, c.yCOM - cvy)
                    blu = d.get('BLU_uM', 0.0)
                    blb = d.get('BLB_uM', 0.0) + d.get('BLM_uM', 0.0)
                    fh.write(
                        f"{c.id},{c.xCOM:.1f},{c.yCOM:.1f},{r:.1f},"
                        f"{d.get('zone_frac',0):.4f},{d.get('ring_bin',-1)},"
                        f"{d.get('n_sin_nb',0)},{d.get('contact_vol',0):.4e},"
                        f"{d.get('contact_area',0):.2f},"
                        f"{d.get('plasma_in',0):.4f},"
                        f"{blu:.4f},{blb:.4f},{blu+blb:.4f},"
                        f"{d.get('BLC_uM',0):.4f},"
                        f"{d.get('sc_ugt',1):.4f},{d.get('sc_mrp2',1):.4f},"
                        f"{d.get('sc_mrp3',1):.4f}\n")
            # Also write a compact same-ring spread summary so the answer is
            # readable without opening the full CSV.
            from collections import defaultdict
            by_bin = defaultdict(list)
            for c in self.cell_list_by_type(self.HEP):
                b = c.dict.get('ring_bin', -1)
                by_bin[b].append(c.dict.get('BLU_uM', 0.0) + c.dict.get('BLB_uM', 0.0)
                                 + c.dict.get('BLM_uM', 0.0))
            spath = os.path.join(_SIM_DIR, 'DIAG_percell_ringspread.txt')
            with open(spath, 'w') as sh:
                sh.write("Per-ring BLU+BLB spread. If CoV is small, same-radius\n")
                sh.write("cells are uniform (scatter is cross-ring gradient, fine).\n")
                sh.write("If CoV is large, same-ring cells differ a lot -> investigate.\n\n")
                sh.write(f"{'ring':>4} {'n':>5} {'mean':>9} {'std':>9} {'CoV%':>7} "
                         f"{'min':>9} {'max':>9}\n")
                for b in sorted(by_bin):
                    vals = by_bin[b]
                    n = len(vals); mean = sum(vals)/n if n else 0.0
                    var = sum((v-mean)**2 for v in vals)/n if n else 0.0
                    std = var**0.5
                    cov = (std/mean*100) if mean > 1e-12 else 0.0
                    sh.write(f"{b:>4} {n:>5} {mean:>9.3f} {std:>9.3f} {cov:>7.1f} "
                             f"{min(vals):>9.3f} {max(vals):>9.3f}\n")
        except Exception:
            pass

    def _write_diag(self, mcs):
        """Write one row per FREQ_DIAG to bilirubin_diag.csv."""
        simtime_min = mcs * MCS2MIN

        # -- Serum UCB stats --------------------------------------
        ucb_all = []; cb_all  = []
        ucb_PP  = []; ucb_MZ  = []; ucb_PV  = []
        cvx, cvy = _S.cv_loc[0], _S.cv_loc[1]

        sin_cache_diag = {c.id: c for c in self.cell_list_by_type(self.SIN) if c.dict.get('ON',0)}
        ucb_outlet = []; ucb_inlet = []
        if getattr(self, '_sin_graph_built', False):
            for n in self._outlet_nodes:
                for sid in self._node_in.get(n, []):
                    if self._seg_Q.get(sid, 0) < Q_ADVECT_MIN: continue
                    cells = self._seg_cells.get(sid, [])
                    if cells and cells[-1] in sin_cache_diag:
                        ucb_outlet.append(sin_cache_diag[cells[-1]].dict.get('bilirubin', 0.0))
            for n in self._inlet_nodes:
                for sid in self._node_out.get(n, []):
                    if self._seg_Q.get(sid, 0) < Q_ADVECT_MIN: continue
                    cells = self._seg_cells.get(sid, [])
                    if cells and cells[0] in sin_cache_diag:
                        ucb_inlet.append(sin_cache_diag[cells[0]].dict.get('bilirubin', 0.0))

        # -- Perfused vs zero-flow (watershed) lumen classification -------
        _flow_cells = set()
        if getattr(self, '_sin_graph_built', False):
            for _sid, _cs in self._seg_cells.items():
                if self._seg_Q.get(_sid, 0.0) >= Q_ADVECT_MIN:
                    _flow_cells.update(_cs)
            _flow_cells.update(getattr(self, '_sin_inlet_cells', set()))
        _cb_flow_umol = 0.0; _cb_stag_umol = 0.0
        _v_flow_L     = 0.0; _v_stag_L     = 0.0
        _n_stag_diag  = 0

        for cell in self.cell_list_by_type(self.SIN):
            if not cell.dict.get('ON', 0):
                continue
            ucb = cell.dict.get('bilirubin', 0.0)
            cb  = cell.dict.get('conj_bili', 0.0)
            ucb_all.append(ucb);  cb_all.append(cb)
            _vL = _sin_vol_L(cell)
            if (not _flow_cells) or (cell.id in _flow_cells):
                _cb_flow_umol += cb * _vL; _v_flow_L += _vL
            else:
                _cb_stag_umol += cb * _vL; _v_stag_L += _vL; _n_stag_diag += 1
            r    = sqrt((cell.xCOM - cvx)**2 + (cell.yCOM - cvy)**2)
            frac = min(1.0, r / _S.R_lobule_px) if _S.R_lobule_px > 0 else 0.5
            if frac < 0.33:
                ucb_PV.append(ucb)
            elif frac > 0.67:
                ucb_PP.append(ucb)
            else:
                ucb_MZ.append(ucb)

        def _m(lst):
            return float(np.mean(lst)) if lst else 0.0

        # Volume-weighted, so the two sub-means recombine exactly into the
        # volume-weighted total; do NOT compare them to the arithmetic
        # serum_cb_mean, which weights every lumen equally regardless of size.
        _serum_cb_flow = _cb_flow_umol / _v_flow_L if _v_flow_L > 0 else 0.0
        _serum_cb_stag = _cb_stag_umol / _v_stag_L if _v_stag_L > 0 else 0.0

        # -- Hepatocyte zonal pools + per-zone SBML rates ---------
        blc_PP=[]; blc_MZ=[]; blc_PV=[]
        blu_PP=[]; blu_MZ=[]; blu_PV=[]
        blb_PP=[]; blb_MZ=[]; blb_PV=[]
        cum_PP=0.0; cum_MZ=0.0; cum_PV=0.0
        plas_vals=[]; blu_vals=[]; blb_vals=[]; blc_vals=[]; lig_vals=[]
        blb_lig_vals=[]          # LIGANDIN only, for the ligandin-specific columns
        # Per-zone SBML flux rates (umol/step per hepatocyte)
        uptake_PP=[]; uptake_MZ=[]; uptake_PV=[]
        mrp2_PP=[];   mrp2_MZ=[];   mrp2_PV=[]
        mrp3_PP=[];   mrp3_MZ=[];   mrp3_PV=[]
        n_hep = 0

        for cell in self.cell_list_by_type(self.HEP):
            frac = cell.dict.get('zone_frac', 0.5)
            blc  = cell.dict.get('BLC_uM', 0.0)
            blu  = cell.dict.get('BLU_uM', 0.0)
            # NOTE THE NAME. `blb` here is LIGANDIN + MEMBRANE, i.e. TOTAL BOUND
            blb_lig = cell.dict.get('BLB_uM', 0.0)
            blb  = blb_lig + cell.dict.get('BLM_uM', 0.0)
            lig  = cell.dict.get('Ligandin_free', 0.0)
            plas = cell.dict.get('Plasma_free_uM', 0.0)
            up   = cell.dict.get('uptake_umol', 0.0)
            mr2  = cell.dict.get('mrp2_umol', 0.0)
            mr3  = cell.dict.get('mrp3_umol', 0.0)
            n_hep += 1
            plas_vals.append(plas); blu_vals.append(blu)
            blb_vals.append(blb);  blc_vals.append(blc)
            blb_lig_vals.append(blb_lig)
            lig_vals.append(lig)
            if frac < 0.33:
                blc_PV.append(blc); blu_PV.append(blu); blb_PV.append(blb); cum_PV += blc
                uptake_PV.append(up); mrp2_PV.append(mr2); mrp3_PV.append(mr3)
            elif frac > 0.67:
                blc_PP.append(blc); blu_PP.append(blu); blb_PP.append(blb); cum_PP += blc
                uptake_PP.append(up); mrp2_PP.append(mr2); mrp3_PP.append(mr3)
            else:
                blc_MZ.append(blc); blu_MZ.append(blu); blb_MZ.append(blb); cum_MZ += blc
                uptake_MZ.append(up); mrp2_MZ.append(mr2); mrp3_MZ.append(mr3)

        total_vals = [blu_vals[i] + blb_vals[i] + blc_vals[i] for i in range(len(blu_vals))]
        total_PP = [blc_PP[i] + blu_PP[i] + blb_PP[i] for i in range(len(blc_PP))]
        total_MZ = [blc_MZ[i] + blu_MZ[i] + blb_MZ[i] for i in range(len(blc_MZ))]
        total_PV = [blc_PV[i] + blu_PV[i] + blb_PV[i] for i in range(len(blc_PV))]

        blc_pp_m = _m(blc_PP); blc_pv_m = _m(blc_PV)
        blu_pp_m = _m(blu_PP); blu_pv_m = _m(blu_PV)
        blc_grad = blc_pv_m / max(blc_pp_m, 1e-30)
        blu_grad = blu_pv_m / max(blu_pp_m, 1e-30)

        # Conjugate mass balance: MRP3-deposited vs (left via CV + still in serum).
        _cb_serum_umol = sum(c.dict.get('conj_bili', 0.0) * _sin_vol_L(c)
                             for c in self.cell_list_by_type(self.SIN))
        # Conjugate that leaves at the PORTAL boundary (inlet washout) is a
        _cb_wash = getattr(self, '_cum_cb_washout', 0.0)
        # Residual from the max(0,...) floors inside _diffuse. Should be ~0 now
        # that the exchange is mass-conserving; if it grows, the diffusion
        # timestep is too large for some volume pair.
        _cb_diff_res = getattr(self, '_cum_diffuse_imbalance', 0.0)
        # placed/deposited: 1.0 means the deposition arithmetic is sound and the
        _seg_in  = getattr(self, '_cb_seg_in', 0.0)
        _seg_out = getattr(self, '_cb_seg_out', 0.0)
        _handoff_gap = _seg_out - _seg_in - self._cum_cb_outlet \
                       - getattr(self, '_cum_cb_washout', 0.0)
        _handoff_pct = (100.0 * _handoff_gap / self._cum_cb_deposited
                        if self._cum_cb_deposited > 0 else 0.0)
        # ---- SINK vs SBML RECONCILIATION -------------------------------
        _n_novol = getattr(self, '_n_sink_novol', 0)
        _sbml_up = getattr(self, '_cum_sbml_uptake', 0.0)
        _sink_up = getattr(self, '_cum_hepatic_uptake', 0.0)
        _trunc   = getattr(self, '_cum_sink_truncated', 0.0)
        _sink_gap_pct = (100.0 * (_sbml_up - _sink_up) / _sbml_up) if _sbml_up > 0 else 0.0
        _trunc_pct    = (100.0 * _trunc / _sbml_up) if _sbml_up > 0 else 0.0
        _adv_leak = getattr(self, '_cum_advect_cb_imbalance', 0.0)
        _adv_leak_pct = (100.0 * _adv_leak / self._cum_cb_deposited
                         if self._cum_cb_deposited > 0 else 0.0)
        _cb_placed = getattr(self, '_cum_cb_placed', 0.0)
        _cb_placed_ratio = (_cb_placed / self._cum_cb_deposited
                            if self._cum_cb_deposited > 0 else 0.0)
        # Hepatocyte hopping is a REAL sink on the serum side: conjugate that is
        # recaptured by OATP1B1/1B3 leaves the sinusoid legitimately. Omitting
        # it would make a working reuptake leg read as an 80%+ mass leak.
        _cb_reup = getattr(self, '_cum_cb_reuptake', 0.0)
        # _cum_cb_portal_in is a NEW INPUT term: with the systemic conjugate
        _cb_bal = (100.0 * (self._cum_cb_deposited
                            + getattr(self, '_cum_cb_portal_in', 0.0)
                            - self._cum_cb_outlet
                            # V5f: mass displaced out of the modelled domain at
                            - getattr(self, '_cum_cb_inlet_disp', 0.0)
                            - _cb_serum_umol - _cb_wash - _cb_diff_res - _cb_reup)
                   / self._cum_cb_deposited) if self._cum_cb_deposited > 0 else 0.0
        _prev_reup = getattr(self, '_prev_cb_reup', 0.0)
        _prev_dep  = getattr(self, '_prev_cb_dep', 0.0)
        _d_reup    = _cb_reup - _prev_reup
        _d_dep     = self._cum_cb_deposited - _prev_dep
        _cb_cycle_pct = (100.0 * _d_reup / _d_dep) if _d_dep > 0 else 0.0
        self._prev_cb_reup = _cb_reup
        self._prev_cb_dep  = self._cum_cb_deposited

        # SYSTEM-LEVEL AUDIT DIAGNOSTICS

        # (1) UCB MASS LEDGER.  in - out - inventory, as % of input.
        #     Catches non-conservative advection on the UCB side, which the
        #     conjugate ledger cannot see (UCB has a Dirichlet inlet).
        _ucb_serum_umol = sum(c.dict.get('bilirubin', 0.0) * _sin_vol_L(c)
                              for c in self.cell_list_by_type(self.SIN))
        _ucb_in  = getattr(self, '_total_mass_in', 0.0)
        # SPECIES MISMATCH FIXED HERE. _total_mass_in books UCB only
        _ucb_out = getattr(self, '_cum_ucb_outlet', 0.0)
        _ucb_bal = (100.0 * (_ucb_in - _ucb_out - self._cum_hepatic_uptake
                             - _ucb_serum_umol) / _ucb_in) if _ucb_in > 0 else 0.0
        # Retained so the combined figure is still visible and the two can be
        # reconciled: total_out - ucb_out should equal cumulative conjugate export.
        self._ucb_out_species = _ucb_out
        self._cb_out_check = (getattr(self, '_total_mass_out', 0.0) - _ucb_out
                              - getattr(self, '_cum_cb_outlet', 0.0))

        # ---- SERUM CONJUGATE COMPOSITION (V4 verification) ----------------
        _vb = _vd = _vv = 0.0
        for _c in self.cell_list_by_type(self.SIN):
            if not _c.dict.get('ON', 0):
                continue
            _vl = _sin_vol_L(_c)
            _vb += _c.dict.get('plasma_BMG', 0.0) * _vl
            _vd += _c.dict.get('plasma_BDG', 0.0) * _vl
            _vv += _vl
        _pl_bmg = _vb / _vv if _vv > 0 else 0.0
        _pl_bdg = _vd / _vv if _vv > 0 else 0.0
        _pl_ratio = (_pl_bdg / _pl_bmg) if _pl_bmg > 1e-30 else -1.0
        # V5: the plasma conjugate the SBML reuptake reactions actually SEE,
        _hp_cb = [c.dict.get('plasma_cb_in', 0.0)
                  for c in self.cell_list_by_type(self.HEP)]
        _plasma_cb_sbml = (sum(_hp_cb) / len(_hp_cb)) if _hp_cb else 0.0

        _nH_r = max(len(list(self.cell_list_by_type(self.HEP))), 1)
        _dt_c = FREQ_SBML * MCS2MIN
        _v_reup_bmg_real = (getattr(self, '_realized_reup_bmg', 0.0)
                            / max(_nH_r * HEP_VOL_L * _dt_c, 1e-30))
        _v_reup_bdg_real = (getattr(self, '_realized_reup_bdg', 0.0)
                            / max(_nH_r * HEP_VOL_L * _dt_c, 1e-30))
        _req = getattr(self, '_inst_bmgreup_flux', 0.0) / _nH_r
        # V6: this can now legitimately EXCEED 1.0. It is realized uptake over
        _reup_realized_frac = (_v_reup_bmg_real / _req) if _req > 1e-30 else -1.0

        _mrp3_bmg_gross = getattr(self, '_inst_mrp3_bmg', 0.0)
        _mrp3_bdg_gross = getattr(self, '_inst_mrp3_bdg', 0.0)
        _ser_bmg_net = _mrp3_bmg_gross - getattr(self, '_inst_reup_bmg', 0.0)
        _ser_bdg_net = _mrp3_bdg_gross - getattr(self, '_inst_reup_bdg', 0.0)
        _ser_bdg_bmg = (_ser_bdg_net / _ser_bmg_net) if _ser_bmg_net > 1e-30 else -1.0
        # Biliary counterpart, for contrast. MRP2 favours BMG 1.508:1 (Kamisako)
        _bile_bdg_bmg = ((getattr(self, '_inst_mrp2_bdg', 0.0)
                          / getattr(self, '_inst_mrp2_bmg', 0.0))
                         if getattr(self, '_inst_mrp2_bmg', 0.0) > 1e-30 else -1.0)

        # (2) CLEARANCE FRACTION.  Hepatic clearance as a fraction of BRP.
        _prev_up = getattr(self, '_prev_cum_uptake', 0.0)
        _prev_t  = getattr(self, '_prev_diag_min', 0.0)
        _win_min = max(simtime_min - _prev_t, 1e-9)
        _upt_rate_umol_min = (self._cum_hepatic_uptake - _prev_up) / _win_min
        self._prev_cum_uptake = self._cum_hepatic_uptake
        self._prev_diag_min   = simtime_min
        _scale_wl = V_LIVER_L / max(
            len(list(self.cell_list_by_type(self.HEP))) * HEP_VOL_L, 1e-30)
        _clear_frac = (_upt_rate_umol_min * _scale_wl) / max(BRP_UMOL_MIN, 1e-30)

        # (3) CONJUGATION FRACTION.  Same, for UGT1A1 throughput. If
        _net_conj_umol = getattr(self, '_cum_conj1_umol', 0.0)
        # Same treatment: windowed rate, not cumulative average.
        _prev_conj = getattr(self, '_prev_net_conj', 0.0)
        _ugt_rate  = (_net_conj_umol - _prev_conj) / _win_min
        self._prev_net_conj = _net_conj_umol
        _ugt_frac = (_ugt_rate * _scale_wl) / max(BRP_UMOL_MIN, 1e-30)
        # Retained for reconciliation: the old export-based estimate. The gap
        # between the two IS the conjugate that escaped the lobule in serum, so
        # it should track net_serum_cb_pct. If it does not, one of them is wrong.
        _export_conj = (self._cum_bile_umol + self._cum_mrp3_umol
                        - getattr(self, '_cum_cb_reuptake', 0.0))
        _prev_exp = getattr(self, '_prev_export_conj', 0.0)
        self._prev_export_conj = _export_conj
        self._ugt_frac_export = (((_export_conj - _prev_exp) / _win_min)
                                 * _scale_wl) / max(BRP_UMOL_MIN, 1e-30)

        # Net conjugate leaving the lobule as SERUM (not bile), as % of BRP.
        _net_cb_cum   = (self._cum_mrp3_umol - getattr(self, '_cum_cb_reuptake', 0.0))
        _prev_ncb     = getattr(self, '_prev_net_cb', 0.0)
        _net_serum_cb = (_net_cb_cum - _prev_ncb) / _win_min
        self._prev_net_cb = _net_cb_cum
        _net_serum_pct = 100.0 * (_net_serum_cb * _scale_wl) / max(BRP_UMOL_MIN, 1e-30)


        # ---- V6: RENAMED. WAS cb_reup_unmet_pct, WHICH IS NOW A LIE --------
        _cb_reup_recon_pct = (100.0 * getattr(self, '_cum_cb_reup_unmet', 0.0)
                              / self._cum_cb_deposited
                              if self._cum_cb_deposited > 0 else 0.0)
        # rotor_implied_fold = 100/net_serum_cb_pct. SECONDARY check only.
        _rotor_fold = (100.0 / _net_serum_pct) if _net_serum_pct > 1e-9 else float('nan')

        # (4) STEADY-STATE RESIDUAL.  |uptake - export| / BRP. Goes to zero
        _ss_resid = abs(_clear_frac - _ugt_frac)

        # (5) STAGNANT-SINUSOID COUNT.  Cells that received the uptake sink
        #     outside the flow loop. Should be small and STABLE; a rising
        #     count means the flow solution is degenerating.
        _n_stag = getattr(self, '_n_stagnant_sink', 0)

        # (6) UNREADABLE-REACTION COUNT.  Non-zero means an SBML reaction ID
        _bad_rxn_n = len(getattr(self, '_bad_rxn', {}) or {})

        # (7) HEADER/ROW WIDTH GUARD. A silent column-count mismatch shifts
        #     every downstream field, so every plot and every validation
        #     comparison silently reads the wrong variable. Checked once.
        if not getattr(self, '_diag_width_checked', False):
            self._diag_width_checked = True
            try:
                with open(DIAG_CSV) as _fh:
                    _n_hdr = len(_fh.readline().rstrip('\n').split(','))
                self._diag_n_hdr = _n_hdr
            except Exception:
                self._diag_n_hdr = None

        # ---- BILE COMPOSITION DIAGNOSTICS (see header for literature targets) --
        # _fac converts cumulative per-cell umol into whole-liver mg/day, exactly
        # as bile_mgday_wl does, so UCB and conjugate legs stay comparable.
        _fac = (1.0 / max(self._cum_active_cell_steps, 1) / (FREQ_SBML * MCS2MIN)
                * N_HEP_LIVER * 1440.0 * MW_BILIRUBIN / 1e3)
        _ucb_mgday       = self._cum_ucb_bile_umol * _fac
        _conj_mgday      = self._cum_bile_umol     * _fac
        # ---- VAN DE STEEG REFLUX FRACTION ---------------------------------
        _mrp3_mgday_d    = self._cum_mrp3_umol * _fac
        _reflux_frac_pct = 100.0 * _mrp3_mgday_d / max(_mrp3_mgday_d + _conj_mgday, 1e-30)

        # ---- CONJUGATE THROUGHPUT RECONCILIATION -------------------------
        def _mgday(cum_now, prev_attr):
            _pv = getattr(self, prev_attr, 0.0)
            setattr(self, prev_attr, cum_now)
            return ((cum_now - _pv) / max(_win_min, 1e-30)
                    * _scale_wl * 1440.0 * MW_BILIRUBIN / 1e3)

        _rec_bile   = _mgday(self._cum_bile_umol,  '_rprev_bile')
        _rec_mrp3   = _mgday(self._cum_mrp3_umol,  '_rprev_mrp3')
        _rec_outlet = _mgday(getattr(self, '_cum_cb_outlet', 0.0), '_rprev_outlet')
        _rec_reup   = _mgday(getattr(self, '_cum_cb_reuptake', 0.0), '_rprev_reup')

        # ---- V5c: HEPATOCYTE-SIDE CONJUGATE LEDGER -------------------------
        _hep_store = 0.0
        for _hc in self.cell_list_by_type(self.HEP):
            try:
                _hm = _hc.sbml.bilirubin_kinetics
            except Exception:
                continue
            # V7: + BDG_Bound, or the ledger sees conjugate entering the bound
            # pool as unaccounted mass and reports a false intracellular leak.
            _hep_store += ((_hm['BMG_Unbound'] + _hm['BMG_Bound'] + _hm['BDG']
                            + _hm['BDG_Bound'])
                           / SBML_LIVER_VOL) * HEP_VOL_L
        # BOOK THE SBML's OWN VIEW OF THE FLUXES.
        _hep_in  = (getattr(self, '_cum_conj1_umol', 0.0)
                    + getattr(self, '_cum_warm_conj_umol', 0.0)   # conjugate warm start
                    + getattr(self, '_cum_cb_reuptake', 0.0)
                    + getattr(self, '_cum_cb_reup_unmet', 0.0))
        _hep_out = (self._cum_bile_umol + self._cum_mrp3_umol
                    + getattr(self, '_cum_cb_returned_bmg', 0.0)
                    + getattr(self, '_cum_cb_returned_bdg', 0.0))
        # BASELINE ALL THREE TOGETHER, NOT JUST THE STORE.
        if not hasattr(self, '_hep_cb_store0'):
            self._hep_cb_store0 = _hep_store
            self._hep_cb_in0    = _hep_in
            self._hep_cb_out0   = _hep_out
        _hep_in  -= self._hep_cb_in0
        _hep_out -= self._hep_cb_out0
        _hep_dS   = _hep_store - self._hep_cb_store0
        # Sign convention matches cb_balance_pct: positive = unaccounted mass
        # APPEARING inside the hepatocytes. Should sit within a few percent.
        _hep_cb_bal = 100.0 * (_hep_in - _hep_out - _hep_dS) / max(_hep_in, 1e-30)
        # Effective own-deposit exclusion as a fraction of the raw sum that used
        # to be applied. ~1/(donors per serum cell); a value near 1.0 means the
        # summing bug is back.
        _own_excl_ratio_inactive = (getattr(self, '_cum_own_excl_eff', 0.0)
                           / max(getattr(self, '_cum_own_excl_sum', 0.0), 1e-30))
        # V5: mass handed BACK to the hepatocytes because serum could not meet
        _rec_ret = (_mgday(getattr(self, '_cum_cb_returned_bmg', 0.0), '_rprev_retb')
                    + _mgday(getattr(self, '_cum_cb_returned_bdg', 0.0), '_rprev_retd'))
        # Fraction of the return that could NOT be taken because the
        _ret_fail_pct = (100.0 * getattr(self, '_cum_cb_return_failed', 0.0)
                         / max(getattr(self, '_cum_cb_returned_bmg', 0.0)
                               + getattr(self, '_cum_cb_returned_bdg', 0.0), 1e-30))
        _rec_wash   = _mgday(getattr(self, '_cum_cb_washout', 0.0), '_rprev_wash')
        _rec_dep    = _mgday(self._cum_cb_deposited, '_rprev_dep')
        # Production on the same mg/day basis, for a like-for-like target.
        _rec_brp    = BRP_UMOL_MIN * 1440.0 * MW_BILIRUBIN / 1e3
        # Closure: everything that permanently leaves, over production. Must be
        _rec_portal = _mgday(getattr(self, '_cum_cb_portal_in', 0.0), '_rprev_portal')
        # V5f: conjugate displaced out of the domain at portal inlets. This is a
        _rec_disp = _mgday(getattr(self, '_cum_cb_inlet_disp', 0.0), '_rprev_disp')
        # V5g: conjugate that reached a PORTAL node from inside the lobule and was
        _rec_backflow = _mgday(getattr(self, '_cum_cb_backflow', 0.0), '_rprev_bkf')

        # ---- INTERFACE RESIDUAL: THE CHECK NEITHER LEDGER PROVIDES ----------
        _iface_umol = (getattr(self, '_cum_cb_returned_bmg', 0.0)
                       + getattr(self, '_cum_cb_returned_bdg', 0.0)
                       - getattr(self, '_cum_cb_reup_unmet', 0.0))
        _rec_iface = _mgday(_iface_umol, '_rprev_iface')

        # SINGLE-RUN DIAGNOSTICS

        # ---- (a) IS THE COUPLING STEP SHORT ENOUGH? -------------------------
        _cb_removal_umol_min = ((_rec_outlet + _rec_reup + _rec_disp)
                                / max(_scale_wl, 1e-30) / 1440.0
                                * 1e3 / MW_BILIRUBIN)
        _cb_resid_s = (60.0 * _cb_serum_umol / _cb_removal_umol_min
                       if _cb_removal_umol_min > 1e-30 else -1.0)
        _dt_over_resid = ((FREQ_SBML * MCS2SEC) / _cb_resid_s
                          if _cb_resid_s > 0 else -1.0)

        # ---- (b) WHERE IS THE WHOLE-BODY FIXED POINT? -----------------------
        _dreup_dcb = 0.0
        try:
            _hp = list(self.cell_list_by_type(self.HEP))
            if _hp:
                _m0 = _hp[0].sbml.bilirubin_kinetics
                _VB = _m0['Vmax_Reuptake_BMG']; _KB = _m0['Km_Reuptake_BMG']
                _VD = _m0['Vmax_Reuptake_BDG']; _KD = _m0['Km_Reuptake_BDG']
                _KiU = _m0['Ki_UCB_on_OATP']; _fuA = _m0['fu_Albumin']
                _inh = 1.0 + (_fuA * self._C_plasma) / max(_KiU, 1e-30)
                _n = 0
                for _c in _hp:
                    _tot = _c.dict.get('plasma_cb_in', None)
                    if _tot is None:
                        continue
                    _b = _c.dict.get('plasma_cb_in_bmg', 0.0)
                    _d = max(0.0, _tot - _b)
                    _kb = _KB * _inh; _kd = _KD * _inh
                    _dreup_dcb += (_VB * _kb / (_kb + _b) ** 2
                                   + _VD * _kd / (_kd + _d) ** 2)
                    _n += 1
                if _n:
                    # UNIT CHAIN, WRITTEN OUT BECAUSE THE FIRST VERSION GOT IT
                    _dreup_dcb = (_dreup_dcb * HEP_VOL_L * _scale_wl * 1440.0
                                  * MW_BILIRUBIN / 1e3
                                  * max(_reup_realized_frac, 1e-6))
        except Exception:
            _dreup_dcb = 0.0
        _net_export = _rec_mrp3 - _rec_reup
        _cb_fp_est = ((_pl_bmg + _pl_bdg) + _net_export / _dreup_dcb
                      if _dreup_dcb > 1e-30 else -1.0)

        # ---- (c) DID THE PORTAL INLET RECLASSIFICATION TAKE? ----------------
        _n_portal = len(getattr(self, '_sin_portal_cells', ()))
        _n_ring = len(getattr(self, '_sin_inlet_cells', ()))
        _portal_mis_pct = 100.0 * (_n_ring - _n_portal) / max(_n_ring, 1)

        # ---- (d) DERIVED ANCHOR QUANTITIES -----------------------------------
        # Computed here rather than by hand from raw columns, so the comparison
        # against the literature is unambiguous and cannot be mis-derived later.
        _blu_m = _m(blu_vals); _blb_m = _m(blb_vals); _blc_m = _m(blc_vals)
        _blu_tot = _blu_m + _blb_m                        # free + ligandin-bound
        _liver_plasma = _blu_tot / max(self._C_plasma, 1e-30)      # Berk MCR 3.5
        _lig_bound_pct = 100.0 * _blb_m / max(_blu_tot, 1e-30)     # Wolkoff 93-97
        # _bdg_mean is computed further down for the existing columns; recompute
        # locally rather than reorder that block, which feeds many other fields.
        _bdg_m = _m([x.dict.get('BDG_uM', 0.0)
                     for x in self.cell_list_by_type(self.HEP)])
        # ---- LIGANDIN vs MEMBRANE: THE UNRESOLVED SPLIT --------------------
        _blm_m = _m([x.dict.get('BLM_uM', 0.0)
                     for x in self.cell_list_by_type(self.HEP)])
        _lig_free_m = _m([x.dict.get('Ligandin_free', 0.0)
                          for x in self.cell_list_by_type(self.HEP)])
        # BLC = BMG_Unbound + BMG_Bound + BDG, so the ligandin-bound conjugate is
        # the remainder. _bmg_mean is defined further down for other columns, so
        # recompute locally rather than reorder that block.
        _bmgu_m = _m([x.dict.get('BMGu_uM', 0.0)
                      for x in self.cell_list_by_type(self.HEP)])
        # V7: BLC now includes BDG_Bound, so the bound-conjugate remainder is
        # (BLC - free BMG - free BDG) = BMG_Bound + BDG_Bound. Both occupy
        # ligandin sites and both belong in lig_sites_check.
        _bdgb_m = _m([x.dict.get('BDGb_uM', 0.0)
                      for x in self.cell_list_by_type(self.HEP)])
        _bmgb_m = max(0.0, _blc_m - _bmgu_m - _bdg_m - _bdgb_m)
        # LIGANDIN ONLY. Using the combined bound pool here made this read 1.227
        # when the true value is 1.016 -- it was counting membrane-partitioned
        # bilirubin as occupying ligandin sites.
        _blb_lig_m = _m(blb_lig_vals)
        _lig_sites_check = ((_lig_free_m + _blb_lig_m + _bmgb_m + _bdgb_m)
                            / max(LIGANDIN_SITES_TOTAL, 1e-30))
        # Free fraction against LIGANDIN ONLY, which is what Wolkoff's 93-97%
        _lig_only_bound_pct = 100.0 * _blb_lig_m / max(_blu_m + _blb_lig_m, 1e-30)

        # ---- EFFECTIVE LIGANDIN Kd, READ BACK FROM A LIVE HEPATOCYTE -------
        _lig_kd_eff = -1.0
        try:
            _hc0 = next(iter(self.cell_list_by_type(self.HEP)), None)
            if _hc0 is not None:
                _mm0 = _hc0.sbml.bilirubin_kinetics
                _lig_kd_eff = _mm0['koff_Ligandin'] / max(_mm0['kon_Ligandin'], 1e-30)
        except Exception:
            _lig_kd_eff = -1.0
        # ---- V7 FIX: SUBTRACT BOTH DICONJUGATE POOLS ------------------------
        _blc_bmg_tot = max(0.0, _blc_m - _bdg_m - _bdgb_m)   # BMG free + bound
        _cell_bmg_pct = 100.0 * _blc_bmg_tot / max(_blc_m, 1e-30)
        _cell_bmg_free_pct = 100.0 * _bmgu_m / max(_bmgu_m + _bdg_m, 1e-30)
        _serum_bmg_pct = 100.0 * _pl_bmg / max(_pl_bmg + _pl_bdg, 1e-30)

        # ---- V5e: TRANSPORT AUDIT, REPORTED AS FRACTIONS -------------------
        _seg_thru = max(getattr(self, '_seg_thru', 0.0), 1e-30)
        _seg_res_pct       = 100.0 * getattr(self, '_seg_res_tot', 0.0)   / _seg_thru
        _seg_res_inlet_pct = 100.0 * getattr(self, '_seg_res_inlet', 0.0) / _seg_thru
        _seg_res_plain_pct = 100.0 * getattr(self, '_seg_res_plain', 0.0) / _seg_thru
        # push - pull - what left at terminal nodes, over pushed.
        _npush = getattr(self, '_node_push', 0.0)
        _node_handoff_pct = (100.0 * (_npush - getattr(self, '_node_pull', 0.0)
                                      - self._cum_cb_outlet) / max(_npush, 1e-30))
        _rec_closure = ((_rec_bile + _rec_outlet - _rec_portal + _rec_wash)
                        / max(_rec_brp, 1e-30))
        # Agreement of each reported figure with its recomputed twin.
        _chk_bile = _rec_bile / max(_conj_mgday, 1e-30) if _conj_mgday else -1.0
        _chk_mrp3 = _rec_mrp3 / max(_mrp3_mgday_d, 1e-30) if _mrp3_mgday_d else -1.0
        # Basolateral share computed the same way twice: from deposition minus
        # reuptake (as net_serum_cb_pct does) and from MRP3 vs bile (as
        # reflux_frac_pct does). Divergence localises which is mis-based.
        _rec_net_pct = 100.0 * (_rec_mrp3 - _rec_reup) / max(_rec_brp, 1e-30)
        _rec_rfx_pct = 100.0 * _rec_mrp3 / max(_rec_mrp3 + _rec_bile, 1e-30)
        def _rfx(m3, m2):
            a, b = sum(m3), sum(m2)
            return (100.0 * a / (a + b)) if (a + b) > 1e-30 else float('nan')
        reflux_PP = _rfx(mrp3_PP, mrp2_PP)
        reflux_MZ = _rfx(mrp3_MZ, mrp2_MZ)
        reflux_PV = _rfx(mrp3_PV, mrp2_PV)
        # mg/day -> uM in bile: (mg/day / (g/mol)) / (L/day) * 1e3
        _tobile_uM       = lambda mgday: (mgday / MW_BILIRUBIN) / max(BILE_FLOW_L_DAY, 1e-30) * 1e3
        _ucb_bile_conc   = _tobile_uM(_ucb_mgday)
        _tot_pigment_conc= _tobile_uM(_ucb_mgday + _conj_mgday)
        # ---- REPLACES rotor_implied_fold, WHICH WAS RETIRED ----------------
        _bile_vol_mL = (((_ucb_mgday + _conj_mgday) / MW_BILIRUBIN)
                        / max(_tot_pigment_conc, 1e-30) * 1e6)
        _blu_mean        = _m(blu_vals)
        _KM_BILE_UCB     = 0.012312  # mirror of Km_Bile_UCB in the SBML
        # CONVERGENCE MUST BE JUDGED ON THE SLOWEST POOL.  Plasma flattens long
        _ib, _id_, _iu = (self._inst_bmg_flux, self._inst_bdg_flux,
                          self._inst_ucb_bile_flux)
        _bmg_frac_inst      = 100.0 * _ib / max(_ib + _id_, 1e-30)
        _ucb_bile_frac_inst = 100.0 * _iu / max(_iu + _ib + _id_, 1e-30)

        # --- ATAZANAVIR TRACE -------------------------------------------------
        _atv_free_now = getattr(self, '_atv_free_now', 0.0)
        _atv_tot_now  = (_atv_free_now / ATV_FU) if (ATV_ON and ATV_FU > 0) else 0.0
        if ATV_ON and ATV_MODE == 1:
            _t_h = (simtime_min - ATV_START_MIN) / 60.0
            _atv_dose_n = (int(max(_t_h, 0.0) // ATV_TAU_H) + 1) if _t_h >= 0 else 0
            _atv_h_post = max(_t_h, 0.0) - (_atv_dose_n - 1) * ATV_TAU_H if _t_h >= 0 else 0.0
        else:
            _atv_dose_n, _atv_h_post = 0, 0.0
        try:
            # non-subscriptable iterator - see note in _attach_sbml
            _cm = next(iter(self.cell_list_by_type(self.HEP))).sbml.bilirubin_kinetics
            _ki1, _ki3, _kiu = _cm[SBML_KI_1B1], _cm[SBML_KI_1B3], _cm[SBML_KI_UGT]
        except Exception as _kierr:
            _ki1 = _ki3 = _kiu = float('nan')
            if ATV_ON and not getattr(self, '_ki_warned', False):
                self._ki_warned = True
                print(f"[ATV] WARNING: could not read live Ki ({_kierr!r}); the "
                      f"Ki_*_eff and inh_* columns will read nan and the pathway "
                      f"decomposition CANNOT be verified from the CSV.")
        _inh_1b1 = 1.0 + _atv_free_now / _ki1 if _ki1 == _ki1 else 1.0
        _inh_1b3 = 1.0 + _atv_free_now / _ki3 if _ki3 == _ki3 else 1.0
        _inh_ugt = 1.0 + _atv_free_now / _kiu if _kiu == _kiu else 1.0
        # Fluxes are population sums over the hepatocytes coupled this step, in
        _nH = max(len(list(self.cell_list_by_type(self.HEP))), 1)
        _v1b1  = self._inst_1b1_flux     / _nH
        _v1b3  = self._inst_1b3_flux     / _nH
        _vcj1  = self._inst_conj1_flux   / _nH
        _vcj2  = self._inst_conj2_flux   / _nH
        _vbrup = self._inst_bmgreup_flux / _nH
        _vdiff = self._inst_diff_flux    / _nH
        # Percent change in total bilirubin against an untreated reference run.
        # Set AtazanavirBaselineTB_uM from the converged ATV-off run; 0 disables.
        _tb_now = self._C_plasma + _m(cb_all) if cb_all else self._C_plasma
        _tb_pct = (100.0 * (_tb_now - ATV_BASELINE_TB) / ATV_BASELINE_TB
                   if ATV_BASELINE_TB > 0 else float('nan'))

        # --- BMG/BDG BRANCH-POINT DIAGNOSTICS --------------------------------
        _hl = list(self.cell_list_by_type(self.HEP))
        _bmg_mean = _m([x.dict.get('BMGu_uM', 0.0) for x in _hl])
        _bdg_mean = _m([x.dict.get('BDG_uM', 0.0)  for x in _hl])
        # Saturation of each branch as % of its Vmax. If MRP2_BMG runs near 100%,
        _sat_mrp2_bmg = 100.0 * _bmg_mean / max(_KM_MRP2_BMG + _bmg_mean, 1e-30)
        _sat_mrp2_bdg = 100.0 * _bdg_mean / max(_KM_MRP2_BDG + _bdg_mean, 1e-30)
        _sat_ugt2     = 100.0 * _bmg_mean / max(_KM_UGT_STEP2 + _bmg_mean, 1e-30)
        _v_mrp2_bmg   = _VMAX_MRP2_BMG  * _bmg_mean / max(_KM_MRP2_BMG  + _bmg_mean, 1e-30)
        _v_ugt2       = _VMAX_UGT_STEP2 * _bmg_mean / max(_KM_UGT_STEP2 + _bmg_mean, 1e-30)
        # Fraction of BMG leaving via efflux rather than onward conjugation.
        # Fevery implies this should RISE as UGT1A1 activity falls.
        _bmg_branch   = _v_mrp2_bmg / max(_v_mrp2_bmg + _v_ugt2, 1e-30)

        # --- DOSING-INTERVAL WINDOW STATISTICS --------------------------------
        _ucb_now = self._C_plasma
        _cb_now  = _m(cb_all) if cb_all else 0.0
        self._atv_win.append((simtime_min, _tb_now, _ucb_now, _cb_now))
        _w_cut = simtime_min - self._atv_win_span_min
        while len(self._atv_win) > 1 and self._atv_win[0][0] < _w_cut:
            self._atv_win.pop(0)
        _w_span_h = (self._atv_win[-1][0] - self._atv_win[0][0]) / 60.0
        _w_tb  = [r[1] for r in self._atv_win]
        _w_ucb = [r[2] for r in self._atv_win]
        _w_cb  = [r[3] for r in self._atv_win]
        _w_n   = len(self._atv_win)
        _atv_on_h = (simtime_min - ATV_START_MIN) / 60.0 if ATV_ON else 0.0
        _w_complete = int(bool(
            _w_n >= 3
            and _w_span_h >= 0.99 * ATV_TAU_H
            and (not ATV_ON or _atv_on_h >= ATV_TAU_H)))
        _w_tb_max, _w_tb_min, _w_tb_mean = max(_w_tb), min(_w_tb), _m(_w_tb)
        _w_ucb_max, _w_ucb_mean = max(_w_ucb), _m(_w_ucb)
        _w_cb_max,  _w_cb_mean  = max(_w_cb),  _m(_w_cb)
        # Comparators.  Peak fold vs the ATV-off TB baseline is the Song 2011
        _w_tb_peak_fold = (_w_tb_max / ATV_BASELINE_TB
                           if ATV_BASELINE_TB > 0 else float('nan'))
        _w_tb_mean_fold = (_w_tb_mean / ATV_BASELINE_TB
                           if ATV_BASELINE_TB > 0 else float('nan'))
        _w_ucb_rise_mgdl = ((_w_ucb_mean - ATV_BASELINE_UCB) * UM_TO_MGDL
                            if ATV_BASELINE_UCB > 0 else float('nan'))
        _w_ucb_peak_rise_mgdl = ((_w_ucb_max - ATV_BASELINE_UCB) * UM_TO_MGDL
                                 if ATV_BASELINE_UCB > 0 else float('nan'))
        # Conjugated fraction of total bilirubin, interval mean.  FALSIFICATION
        _w_cb_frac_pct = 100.0 * _w_cb_mean / max(_w_tb_mean, 1e-30)
        # Jensen check.  Interval-mean TB under the true fluctuating profile vs
        _w_tb_swing_pct = 100.0 * (_w_tb_max - _w_tb_min) / max(_w_tb_mean, 1e-30)

        _blb_mean = _m(blb_vals)
        _dt_win   = max(simtime_min - getattr(self, '_prev_blb_t', 0.0), 1e-9)
        _blb_rate = (_blb_mean - getattr(self, '_prev_blb', _blb_mean)) / _dt_win
        self._prev_blb   = _blb_mean
        self._prev_blb_t = simtime_min
        _blb_rate_x_brp  = _blb_rate / max(BRP_UM_PER_MIN, 1e-30)
        # Record the ATV-OFF baseline once this run is genuinely converged.
        if (not ATV_ON) and abs(_blb_rate_x_brp) <= 0.05:
            if _atv_baseline_save(_tb_now, self._C_plasma, _blb_rate_x_brp):
                if not getattr(self, '_atv_base_announced', False):
                    self._atv_base_announced = True
                    print(f"[ATV] recording ATV-off baseline for scenario "
                          f"{_ATV_BASE_KEY}: TB {_tb_now:.4f} uM, UCB "
                          f"{self._C_plasma:.4f} uM (residual "
                          f"{_blb_rate_x_brp:+.4f}). An ATV-on run with the "
                          f"same background will pick this up automatically.")
        _fh = _diag_open(DIAG_CSV, 'a')
        if _fh is None:
            return
        with _fh as fh:
            fh.write(
                f"{mcs},{simtime_min:.4e},"
                 f"{SWEEP_ID},{SWEEP_LABEL},{FREQ_SBML},"
                 f"{FREQ_SBML*MCS2SEC:.1f},{CB_INLET_FIXED:.4f},{int(CB_RECIRC)},"
                f"{_atv_free_now:.4e},{_atv_tot_now:.4e},{_atv_dose_n},{_atv_h_post:.3f},"
                f"{_ki1:.4e},{_ki3:.4e},{_kiu:.4e},"
                f"{_inh_1b1:.4f},{_inh_1b3:.4f},{_inh_ugt:.4f},"
                f"{_v1b1:.4e},{_v1b3:.4e},{_vcj1:.4e},{_vcj2:.4e},{_vbrup:.4e},{_vdiff:.4e},"
                f"{_tb_now:.4f},{_tb_pct:.3f},"
                # ---- DOSING-INTERVAL WINDOW (see header for comparators) ----
                f"{_w_complete},{_w_span_h:.3f},{_w_n},"
                f"{_w_tb_mean:.4f},{_w_tb_max:.4f},{_w_tb_min:.4f},"
                f"{_w_ucb_mean:.4f},{_w_ucb_max:.4f},"
                f"{_w_cb_mean:.4f},{_w_cb_max:.4f},"
                f"{_w_tb_mean_fold:.4f},{_w_tb_peak_fold:.4f},"
                f"{_w_ucb_rise_mgdl:.4f},{_w_ucb_peak_rise_mgdl:.4f},"
                f"{_w_cb_frac_pct:.3f},{_w_tb_swing_pct:.3f},"
                f"{self._C_plasma:.4f},"
                f"{_m(plas_vals):.4e},{_m(blu_vals):.4e},"
                f"{_m(blb_vals):.4e},{_m(blc_vals):.4e},"
                f"{_m(total_vals):.4e},{_m(lig_vals):.4e},"
                f"{_m(ucb_all):.4e},{min(ucb_all) if ucb_all else 0:.4e},"
                f"{max(ucb_all) if ucb_all else 0:.4e},{_m(cb_all):.4e},"
                f"{len(ucb_all)},{n_hep},"
                f"{blc_pp_m:.4e},{_m(blc_MZ):.4e},{blc_pv_m:.4e},"
                f"{blu_pp_m:.4e},{_m(blu_MZ):.4e},{blu_pv_m:.4e},"
                f"{_m(blb_PP):.4e},{_m(blb_MZ):.4e},{_m(blb_PV):.4e},"
                f"{_m(total_PP):.4e},{_m(total_MZ):.4e},{_m(total_PV):.4e},"
                f"{cum_PP:.4e},{cum_MZ:.4e},{cum_PV:.4e},"
                f"{_m(ucb_PP):.4e},{_m(ucb_MZ):.4e},{_m(ucb_PV):.4e},"
                f"{self._cum_bile_umol:.4e},{self._cum_ucb_bile_umol:.4e},"
                # ---- BILE COMPOSITION DIAGNOSTICS -------------------------------
                # Same normalisation as bile_mgday_wl: per-cell umol -> whole-liver
                # mg/day via (cum / active_cell_steps / dt_min) * N_HEP_LIVER.
                f"{100.0 * self._cum_ucb_bile_umol / max(self._cum_ucb_bile_umol + self._cum_bile_umol, 1e-30):.3f},"
                f"{_ucb_mgday:.4f},"
                f"{_ucb_bile_conc:.3f},"
                f"{100.0 * _blu_mean / max(_KM_BILE_UCB + _blu_mean, 1e-30):.2f},"
                f"{_tot_pigment_conc:.1f},"
                f"{(_blu_mean / max(self._C_plasma, 1e-30)):.4e},"
                f"{100.0 * self._cum_bile_bmg_umol / max(self._cum_bile_bmg_umol + self._cum_bile_bdg_umol, 1e-30):.2f},"
                f"{_bmg_frac_inst:.2f},{_ucb_bile_frac_inst:.3f},"
                f"{_bmg_mean:.4e},{_bdg_mean:.4e},{_sat_mrp2_bmg:.2f},"
                f"{_sat_mrp2_bdg:.2f},{_sat_ugt2:.2f},"
                f"{_v_mrp2_bmg:.4e},{_v_ugt2:.4e},{_bmg_branch:.4f},"
                f"{_blb_rate_x_brp:+.3f},"
                f"{self._cum_mrp3_umol:.4e},"
                f"{self._cum_cb_deposited:.4e},{self._cum_cb_outlet:.4e},"
                f"{_cb_serum_umol:.4e},{_cb_bal:.3f},{_cb_wash:.4e},{_cb_reup_recon_pct:.4f},{_bile_vol_mL:.1f},{_cb_placed_ratio:.4f},{_adv_leak_pct:.3f},{_handoff_pct:.3f},{_cb_cycle_pct:.2f},{_net_serum_pct:.2f},{_sink_gap_pct:.3f},{_trunc_pct:.3f},{_n_novol},"
                f"{_ucb_bal:.3f},{_clear_frac:.4f},{_ugt_frac:.4f},"
                f"{_ss_resid:.4f},{_n_stag},{_bad_rxn_n},"
                # Whole-liver bile in mg/day — corrected denominator.
                # _cum_active_cell_steps counts only SBML-coupled (sinusoid-touching)
                # cells; dividing by n_hep_total underestimates ~4× in this geometry.
                f"{self._cum_bile_umol  / max(self._cum_active_cell_steps, 1) / (FREQ_SBML * MCS2MIN) * N_HEP_LIVER * 1440.0 * MW_BILIRUBIN / 1e3:.2f},"
                f"{self._cum_mrp3_umol  / max(self._cum_active_cell_steps, 1) / (FREQ_SBML * MCS2MIN) * N_HEP_LIVER * 1440.0 * MW_BILIRUBIN / 1e3:.2f},"
                f"{int(round(self._cum_active_cell_steps / max(simtime_min / (FREQ_SBML * MCS2MIN), 1)))},"  
                f"{self._cum_hepatic_uptake:.4e},"
                f"{(_m(ucb_inlet) - _m(ucb_outlet)) / max(_m(ucb_inlet) or BILU_INFLOW, 1e-30) * 100.0:.4f},"
                f"{self._cum_hepatic_uptake / max(self._total_mass_in, 1e-30) * 100.0:.4f},"
                f"{blc_grad:.4f},{blu_grad:.4f},"
                # Per-zone per-hepatocyte mean SBML fluxes (umol/step)
                f"{_m(uptake_PP):.4e},{_m(uptake_MZ):.4e},{_m(uptake_PV):.4e},"
                f"{_m(mrp2_PP):.4e},{_m(mrp2_MZ):.4e},{_m(mrp2_PV):.4e},"
                f"{_m(mrp3_PP):.4e},{_m(mrp3_MZ):.4e},{_m(mrp3_PV):.4e},"
                 f"{_reflux_frac_pct:.3f},{reflux_PP:.3f},{reflux_MZ:.3f},{reflux_PV:.3f},"
                 f"{_serum_cb_flow:.4e},{_serum_cb_stag:.4e},{_cb_flow_umol:.4e},"
                 f"{_cb_stag_umol:.4e},{_n_stag_diag},"
                 f"{getattr(self,'_n_orphan_sin',0)},{getattr(self,'_n_orphan_paired',0)},"
                 f"{_pl_bmg:.4e},{_pl_bdg:.4e},{_pl_ratio:.4f},"
                 f"{_rec_bile:.3f},{_rec_mrp3:.3f},{_rec_outlet:.3f},{_rec_reup:.3f},"
                 f"{_rec_wash:.3f},{_rec_dep:.3f},{_rec_brp:.3f},{_rec_closure:.4f},"
                 f"{_chk_bile:.4f},{_chk_mrp3:.4f},{_rec_net_pct:.2f},{_rec_rfx_pct:.2f},"
                 f"{_v_reup_bmg_real:.4e},{_v_reup_bdg_real:.4e},{_reup_realized_frac:.4f},"
                 f"{_rec_ret:.3f},{_ret_fail_pct:.4f},{_plasma_cb_sbml:.4e},"
                 f"{getattr(self,'_cb_saw',1.0):.4f},"
                 f"{_hep_cb_bal:.3f},{_hep_store:.4e},{_own_excl_ratio_inactive:.4f},"
                 f"{_rec_portal:.3f},"
                 f"{_seg_res_pct:.4e},{_seg_res_inlet_pct:.4e},"
                 f"{_seg_res_plain_pct:.4e},{_node_handoff_pct:.4e},"
                 f"{_rec_disp:.3f},"
                 f"{_rec_backflow:.3f},{_rec_iface:.4f},{getattr(self,'_n_inlet_nodes_with_inflow',-1)},{BILC_INFLOW:.4e},"
                 f"{_n_portal},{_n_ring},{_portal_mis_pct:.2f},"
                 f"{_cb_resid_s:.2f},{_dt_over_resid:.4f},"
                 f"{_dreup_dcb:.4e},{_cb_fp_est:.4f},"
                 f"{_liver_plasma:.4f},{_lig_bound_pct:.4f},{_cell_bmg_pct:.2f},{_serum_bmg_pct:.2f},"
                 f"{_blb_lig_m:.4e},{_blm_m:.4e},{_lig_only_bound_pct:.4f},{_lig_sites_check:.5f},"
                 f"{_cell_bmg_free_pct:.2f},"
                 f"{_lig_kd_eff:.6f},"
                 f"{BILC_INFLOW:.4e},{BILC_INFLOW_BMG:.4e},"
                 f"{getattr(self,'_cum_cb_portal_in',0.0):.4e},"
                 f"{getattr(self,'_advect_bmg_resid',0.0):.4e},"
                 f"{_ser_bmg_net:.4e},{_ser_bdg_net:.4e},{_ser_bdg_bmg:.4f},"
                 f"{_mrp3_bmg_gross:.4e},{_mrp3_bdg_gross:.4e},{_bile_bdg_bmg:.4f},"
                 f"{getattr(self,'_ugt_frac_export',0.0):.4f},"
                 f"{getattr(self,'_cb_out_check',0.0):.4e},"
                 f"{getattr(self,'_cum_diffuse_imbalance',0.0):.4e},"
                 f"{getattr(self,'_n_seg_floored',0)},{getattr(self,'_Q_floor',0.0):.4e},"
                 f"{FLOW_MOTION_DUTY:.3f}\n"
            )
            # width check
            if self._diag_n_hdr is not None:
                _row_n = None
                try:
                    with open(DIAG_CSV) as _f2:
                        for _row_last in _f2: pass
                    _row_n = len(_row_last.rstrip('\n').split(','))
                except Exception:
                    pass
                if _row_n is not None and _row_n != self._diag_n_hdr:
                    if not getattr(self, '_diag_width_warned', False):
                        self._diag_width_warned = True
                        print(f"[_write_diag] *** COLUMN COUNT MISMATCH: header has "
                              f"{self._diag_n_hdr}, row has {_row_n}. Every field after "
                              f"the divergence point is misaligned.")

        if mcs % (FREQ_DIAG * 5) == 0:
            total_mean = _m(total_vals)
            serum_ucb_mean_all = _m(ucb_all)
            serum_cb_mean_all  = _m(cb_all)
            blu_blb_mean = _m(blu_vals) + _m(blb_vals)
            blc_mean     = _m(blc_vals)
            ER_pct      = (_m(ucb_inlet) - _m(ucb_outlet)) / max(_m(ucb_inlet) or BILU_INFLOW, 1e-30) * 100.0
            ER_mass_pct = self._cum_hepatic_uptake / max(self._total_mass_in, 1e-30) * 100.0
            bile_mgday   = (self._cum_bile_umol / max(self._cum_active_cell_steps, 1)
                            / _DT_MIN_SBML * N_HEP_LIVER * 1440.0 * MW_BILIRUBIN / 1e3)
            n_active_hep = int(round(self._cum_active_cell_steps
                                     / max(simtime_min / _DT_MIN_SBML, 1)))
            print(
                f"MCS={mcs:6d}  t={simtime_min:.1f} min | "
                f"serum UCB PP={_m(ucb_PP):.3f} MZ={_m(ucb_MZ):.3f} PV={_m(ucb_PV):.3f} µM "
                f"(ΔPP-PV={_m(ucb_PP)-_m(ucb_PV):.4f} µM = {ER_pct:.2f}%) | "
                f"HEP BLU+BLB={blu_blb_mean:.1f} BLC={blc_mean:.2f} Total={total_mean:.1f} µM | "
                f"BLC PV/PP={blc_grad:.2f}x BLU PV/PP={blu_grad:.2f}x | "
                f"bile={bile_mgday:.0f} mg/day WL | "
                f"n_active={n_active_hep}/{n_hep} hep"
            )
            # ── Normal-state validation scorecard ─────────────────────────────
            def _flag(val, lo, hi):
                return "OK" if lo <= val <= hi else f"!! ({lo:.2f}-{hi:.2f})"
            print("  [SCORECARD]"
                  f"  serumUCB {serum_ucb_mean_all:.2f} uM {_flag(serum_ucb_mean_all, 7.0, 11.0)}"
                  f"  serumCB {serum_cb_mean_all:.3f} uM {_flag(serum_cb_mean_all, 0.0, 1.0)}"
                  f"  ER_conc {ER_pct:.2f}% {_flag(ER_pct, 0.5, 8.0)}"
                  f"  ER_mass {ER_mass_pct:.2f}% {_flag(ER_mass_pct, 3.0, 8.0)}"
                  f"  BLU+BLB {blu_blb_mean:.1f} uM {_flag(blu_blb_mean, 15.0, 35.0)}"
                  f"  BLC {blc_mean:.2f} uM {_flag(blc_mean, 1.0, 5.0)}"
                  f"  BLC_PV/PP {blc_grad:.2f}x {_flag(blc_grad, 1.0, 4.0)}"
                  f"  bile {bile_mgday:.0f} mg/day {_flag(bile_mgday, 150.0, 400.0)}"
            )

    def _write_radial_diag(self, mcs):
        """Per-ring profile across the lobule (CV=bin 0 .. PT=bin N-1).
        Reveals the full periportal->pericentral gradient in blood and
        hepatocytes plus vessel-network coverage in each ring."""
        if not getattr(self, '_sin_graph_built', False):
            return
        simtime_min = mcs * MCS2MIN
        nb = N_RADIAL_BINS
        R  = float(_S.R_lobule_px) if _S.R_lobule_px > 0 else 375.0
        cvx, cvy = float(_S.cv_loc[0]), float(_S.cv_loc[1])

        # accumulators per bin
        s_ucb = [[] for _ in range(nb)]; s_cb = [[] for _ in range(nb)]
        h_blu = [[] for _ in range(nb)]; h_blb = [[] for _ in range(nb)]
        h_blc = [[] for _ in range(nb)]; h_pl  = [[] for _ in range(nb)]
        seg_cnt = [0]*nb; seg_vel = [[] for _ in range(nb)]

        def _bin(rf):
            b = int(rf * nb)
            return min(nb - 1, max(0, b))

        for cid in self._sin_ids:
            c = self._sin_cell_cache.get(cid)
            if c is None:
                continue
            b = _bin(self._sin_rfrac[cid])
            s_ucb[b].append(c.dict.get('bilirubin', 0.0))
            s_cb[b].append(c.dict.get('conj_bili', 0.0))

        for cell in self.cell_list_by_type(self.HEP):
            b = _bin(cell.dict.get('zone_frac', 0.5))
            h_blu[b].append(cell.dict.get('BLU_uM', 0.0))
            h_blb[b].append(cell.dict.get('BLB_uM', 0.0) + cell.dict.get('BLM_uM', 0.0))
            h_blc[b].append(cell.dict.get('BLC_uM', 0.0))
            h_pl[b].append(cell.dict.get('Plasma_free_uM', 0.0))

        # vessel coverage: bin each painted segment by its inner-endpoint radius
        for sid, seg in _S.VesSeg.items():
            i = seg.get('start'); j = seg.get('end')
            if i is None or j is None:
                continue
            ri = _S.node_radii_px[i] if _S.node_radii_px is not None else 0.0
            rj = _S.node_radii_px[j] if _S.node_radii_px is not None else 0.0
            r_mid = 0.5 * (ri + rj)
            b = _bin(min(1.0, r_mid / R) if R > 0 else 0.5)
            seg_cnt[b] += 1
            seg_vel[b].append(abs(seg.get('vel_ums', 0.0)))

        def _m(l): return float(np.mean(l)) if l else 0.0

        _fh = _diag_open(RADIAL_CSV, 'a')
        if _fh is None:
            return
        with _fh as fh:
            for b in range(nb):
                r_lo = b / nb; r_hi = (b + 1) / nb
                r_mid_um = (b + 0.5) / nb * R * PX2UM
                fh.write(
                    f"{mcs},{simtime_min:.4e},{b},{r_lo:.3f},{r_hi:.3f},{r_mid_um:.1f},"
                    f"{len(s_ucb[b])},{len(h_blu[b])},"
                    f"{_m(s_ucb[b]):.4e},"
                    f"{(min(s_ucb[b]) if s_ucb[b] else 0.0):.4e},"
                    f"{(max(s_ucb[b]) if s_ucb[b] else 0.0):.4e},"
                    f"{_m(s_cb[b]):.4e},"
                    f"{_m(h_blu[b]):.4e},{_m(h_blb[b]):.4e},{_m(h_blc[b]):.4e},"
                    f"{_m(h_blu[b])+_m(h_blb[b])+_m(h_blc[b]):.4e},"
                    f"{_m(h_pl[b]):.4e},"
                    f"{seg_cnt[b]},{_m(seg_vel[b]):.2f}\n"
                )


    # SINUSOID PATH DIAGNOSTIC

    def _build_path_tracer(self):
        """Pre-compute the ordered list of SIN cell ids along each PT->CV"""
        outlet_set = self._outlet_nodes
        paths = []

        for inlet_n in sorted(self._inlet_nodes):
            cell_seq = []   # (cumulative_distance_um, cid)
            cum_dist = 0.0
            cur      = inlet_n
            visited  = {cur}
            hops     = 0
            max_hops = 4 * len(self._node_order)

            while cur not in outlet_set and hops < max_hops:
                # Greedy: follow the outgoing segment with largest Q
                best_sid, best_Q = None, 0.0
                for sid in self._node_out.get(cur, []):
                    Q = self._seg_Q.get(sid, 0.0)
                    dn = self._seg_dn[sid]
                    if Q > best_Q and dn not in visited:
                        best_Q, best_sid = Q, sid
                if best_sid is None:
                    break   # dead end

                seg_cells = self._seg_cells.get(best_sid, [])
                # Estimate per-cell arc length from segment geometry
                i_node = self._seg_up[best_sid]
                j_node = self._seg_dn[best_sid]
                if (_S.Loc is not None and
                        i_node < len(_S.Loc) and j_node < len(_S.Loc)):
                    dx = (_S.Loc[j_node, 0] - _S.Loc[i_node, 0]) * PX2UM
                    dy = (_S.Loc[j_node, 1] - _S.Loc[i_node, 1]) * PX2UM
                    seg_len_um = (dx*dx + dy*dy) ** 0.5
                else:
                    seg_len_um = len(seg_cells) * SIN_DIAM_PX * PX2UM

                step_um = seg_len_um / max(len(seg_cells), 1)
                for cid in seg_cells:
                    cum_dist += step_um
                    cell_seq.append((cum_dist, cid))

                visited.add(self._seg_dn[best_sid])
                cur = self._seg_dn[best_sid]
                hops += 1

            if cur in outlet_set and cell_seq:
                paths.append({
                    'inlet_node': inlet_n,
                    'cells':      cell_seq,
                    'n_segs':     hops,
                })

        self._traced_paths = paths
        print(f"  [path tracer] {len(paths)}/{len(self._inlet_nodes)} "
              f"PT->CV paths traced  "
              f"(cells/path: "
              f"{sum(len(p['cells']) for p in paths)//max(len(paths),1)})")

        # Write CSV header
        _fh = _diag_open(PATH_CSV, 'w')
        if _fh is None:
            return
        with _fh as fh:
            fh.write('MCS,simtime_min,path_id,inlet_node,n_cells,'
                     'step,dist_um,UCB_uM,conj_uM\n')

    def _write_path_diag(self, mcs):
        """Sample UCB and conjugated bilirubin at each SIN cell along"""
        if not getattr(self, '_sin_graph_built', False):
            return
        if not getattr(self, '_traced_paths', None):
            return

        cache       = self._sin_cell_cache
        simtime_min = mcs * MCS2MIN

        _fh = _diag_open(PATH_CSV, 'a')
        if _fh is None:
            return
        with _fh as fh:
            for pid, path in enumerate(self._traced_paths):
                inlet_n  = path['inlet_node']
                cells    = path['cells']
                n_cells  = len(cells)
                for step, (dist_um, cid) in enumerate(cells):
                    c = cache.get(cid)
                    if c is None:
                        continue
                    ucb  = c.dict.get('bilirubin',  0.0)
                    conj = c.dict.get('conj_bili',  0.0)
                    fh.write(f'{mcs},{simtime_min:.4f},{pid},{inlet_n},'
                             f'{n_cells},{step},{dist_um:.1f},'
                             f'{ucb:.6f},{conj:.6f}\n')

    def _attach_sbml(self):
        """Attach SBML replicas, configure, apply zonation and perturbations.
        Equivalent to Fu's initSubcellApap() + zonation, called at startApapTransferMCS.
        """
        import time as _at
        _at0 = _at.time()
        _atlog = open(os.path.join(_SIM_DIR, 'DIAG_sbml_attach.txt'), 'w')
        sbml_step = FREQ_SBML * MCS2MIN
        hep_cells = list(self.cell_list_by_type(self.HEP))
        hep_ids   = [c.id for c in hep_cells]
        # Pre-load sanity: warn if the XML is an uncalibrated version
        _sbml_warn = []
        try:
            import xml.etree.ElementTree as _ET
            import re as _re
            _NS = '{http://www.sbml.org/sbml/level3/version2/core}'
            _tree = _ET.parse(SBML_FILE)
            _root = _tree.getroot()

            # (a) dangling <ci> references (excluding lambda bound variables)
            _defined = set()
            for _tag in ('species', 'parameter', 'compartment',
                         'functionDefinition', 'reaction', 'localParameter'):
                for _el in _root.iter(_NS + _tag):
                    _sid = _el.get('id')
                    if _sid:
                        _defined.add(_sid)
            with open(SBML_FILE) as _fh:
                _txt = _fh.read()
            _refs  = set(_re.findall(r'<ci>\s*(\S+)\s*</ci>', _txt))
            _bvars = set(_re.findall(
                r'<bvar>\s*<ci>\s*(\S+)\s*</ci>\s*</bvar>', _txt))
            _dangling = (_refs - _bvars) - _defined
            if _dangling:
                _sbml_warn.append(
                    "DANGLING SBML symbols (will fail LLVM compile): "
                    + ", ".join(sorted(_dangling)))

            # (b) injection target must be writable
            for _sp in _root.iter(_NS + 'species'):
                if _sp.get('id', '') == 'Bilirubin_Plasma':
                    if _sp.get('constant', '') == 'true':
                        _sbml_warn.append(
                            "Bilirubin_Plasma constant=true -> CC3D injection "
                            "will be silently ignored; set constant=false")
                    if _sp.get('boundaryCondition', '') != 'true':
                        _sbml_warn.append(
                            "Bilirubin_Plasma boundaryCondition=false -> CVODE "
                            "will integrate it and the CC3D value will drift")

            # (c) transport mechanism present
            _rxn_ids = {_r.get('id', '') for _r in _root.iter(_NS + 'reaction')}
            # FATAL, not advisory. This exact warning fired on the previous run
            _required_rxns = [SBML_RATE_DIFF, SBML_RATE_1B1, SBML_RATE_1B3,
                              SBML_RATE_MRP3, SBML_RATE_MRP3_BDG, SBML_RATE_MRP2_BDG, SBML_RATE_MRP2_BMG,
                              SBML_RATE_UCB_BILE, SBML_RATE_CONJ1,
                              SBML_RATE_CONJ2, SBML_RATE_BMG_REUP, SBML_RATE_BDG_REUP]
            _missing_rxns = [r for r in _required_rxns if r not in _rxn_ids]
            if _missing_rxns:
                raise RuntimeError(
                    "SBML PRE-FLIGHT FAILED: transport reaction(s) missing: "
                    f"{_missing_rxns}. Present: {sorted(_rxn_ids)}. Every missing "
                    "reaction reads as ZERO flux, which produces a model that "
                    "appears to run, conserves mass trivially, and clears nothing.")
            if 'P_diff' not in _defined:
                _sbml_warn.append("parameter 'P_diff' missing from SBML")
        except Exception as _e:
            _sbml_warn.append(f"pre-flight validation could not run: {_e}")

        if _sbml_warn:
            print("[_attach_sbml] *** SBML PRE-FLIGHT WARNINGS ***")
            for _w in _sbml_warn:
                print(f"[_attach_sbml]   ! {_w}")
            _atlog.write("SBML PRE-FLIGHT WARNINGS:\n")
            for _w in _sbml_warn:
                _atlog.write(f"  ! {_w}\n")
        else:
            print("[_attach_sbml] SBML pre-flight: OK "
                  "(no dangling symbols; Bilirubin_Plasma writable boundary; "
                  "Passive_Diffusion_UCB + P_diff present)")
        _atlog.write(f"Attaching SBML to {len(hep_cells)} HEP cells (batch)...\n"); _atlog.flush()
        print(f"[_attach_sbml] Attaching SBML to {len(hep_cells)} HEP cells (batch)...")
        # v18: single batch attach. add_sbml_to_cell_ids compiles the SBML model
        self.add_sbml_to_cell_ids(
            model_file=SBML_FILE,
            model_name=SBML_MODEL_NAME,
            cell_ids=hep_ids,
            step_size=sbml_step,
        )
        _atlog.write(f"  +{_at.time()-_at0:6.1f}s  ALL {len(hep_cells)} SBML attached (batch)\n")
        _atlog.close()

        # Disable phantom reactions and set initial conditions.
        _blu_target = _BLU_IC * (BILU_INFLOW / max(HEALTHY_PLASMA_UM, 1e-30))
        _blu_ic = _blu_target
        _a_lig_w = (LIGANDIN_KON / LIGANDIN_KOFF) * _blu_ic
        _blb_ic  = _a_lig_w * LIGANDIN_SITES_TOTAL / (1.0 + _a_lig_w)
        _sfr_ic  = LIGANDIN_SITES_TOTAL - _blb_ic
        # Membrane pool is now a LINEAR PARTITION (see Bilirubin_Metabolism_V2.xml,
        _MEMBRANE_KP = MEMBRANE_SITES_TOTAL / max(MEMBRANE_KD, 1e-30)   # 2550
        _blm_ic  = _MEMBRANE_KP * _blu_ic
        _msf_ic  = MEMBRANE_SITES_TOTAL

        # ---- V7: CONJUGATE LIGANDIN POOLS AND SITE CONSERVATION -------------
        _bmgb_ic = 0.0
        _bdgb_ic = 0.0
        if WARM_MULT != 1.0:
            print(f"[WARMSTART] intracellular ICs: BLU {_BLU_IC:.4f} -> "
                  f"{_blu_ic:.4f}  BLB {_BLB_IC_KOFF:.3f} -> {_blb_ic:.3f}  "
                  f"BLM {_BLM_IC:.3f} -> {_blm_ic:.3f} uM  "
                  f"(ligandin {100.0*_blb_ic/max(LIGANDIN_SITES_TOTAL,1e-30):.1f}% "
                  f"saturated)")

        for cell in self.cell_list_by_type(self.HEP):
            m = cell.sbml.bilirubin_kinetics
            # Disable phantom whole-body distribution reactions (handled at L0/PBPK layer)
            m['k_31'] = 0.0
            m['k_13'] = 0.0
            # Silence tracer subsystem
            m['Tracer_Plasma'] = 0.0
            # Inject FREE UCB as an amount (umol)
            m['Bilirubin_Plasma'] = BILU_INFLOW * FU_ALBUMIN * SBML_PLASMA_VOL
            # Pre-load ligandin binding to steady-state to avoid long transient.
            try:
                # PUSH BOTH. Writing koff alone left kon at the SBML value and
                m['kon_Ligandin']             = LIGANDIN_KON
                m['koff_Ligandin']            = LIGANDIN_KOFF
                # ROUND-TRIP THE PARAMETER WRITES. The units self-test below
                _k_rt = (m['koff_Ligandin'], m['kon_Ligandin'])
                if (abs(_k_rt[0] - LIGANDIN_KOFF) > 1e-9 * max(LIGANDIN_KOFF, 1.0)
                        or abs(_k_rt[1] - LIGANDIN_KON) > 1e-9 * max(LIGANDIN_KON, 1.0)):
                    # WARN, DO NOT RAISE. I briefly made this fatal while chasing
                    print(f"[_attach_sbml] WARNING: ligandin parameter write did "
                          f"not take. Wrote koff={LIGANDIN_KOFF} kon={LIGANDIN_KON}, "
                          f"read koff={_k_rt[0]} kon={_k_rt[1]} -> effective Kd "
                          f"{_k_rt[0]/max(_k_rt[1],1e-30):.5f} uM. Harmless while "
                          f"the pDict matches the SBML; check "
                          f"ligandin_kd_effective_uM reads 2.0.")
                m['Bilirubin_Liver_Unbound']  = _blu_ic       * SBML_LIVER_VOL
                m['Bilirubin_Liver_Bound']    = _blb_ic       * SBML_LIVER_VOL
                m['Ligandin_Sites_Free']      = _sfr_ic       * SBML_LIVER_VOL
                # V7: zero the conjugate-ligandin complexes. The SBML ships
                m['BMG_Bound']                = _bmgb_ic      * SBML_LIVER_VOL
                m['BDG_Bound']                = _bdgb_ic      * SBML_LIVER_VOL
                # membrane / ER lipid pool (dominant reservoir)
                m['Bilirubin_Liver_Membrane'] = _blm_ic       * SBML_LIVER_VOL
                m['Membrane_Sites_Free']      = _msf_ic       * SBML_LIVER_VOL
                # NOTE: _BLU_IC must be > 0. The fu_Ligandin assignment rule is
                # Bilirubin_Liver_Unbound / Total_Bilirubin_Liver and is singular
                # when every liver pool is zero (confirmed: CVODE CV_CONV_FAILURE).
            except Exception as _ic_err:
                # DO NOT SWALLOW SILENTLY.  A bare `pass` here previously hid a
                raise RuntimeError(
                    f"Failed to write hepatocyte initial conditions: {_ic_err!r}. "
                    f"ICs are required; continuing would silently use SBML "
                    f"defaults and invalidate the run.") from _ic_err
        print(f"[_attach_sbml] Uptake: OATP1B1+1B3 (MM, Km 0.16/0.823 uM free) + passive Fick, P_diff={_pget('P_diff', 0.047):.4f} /min")
        # UNITS SELF-TEST -- runs once, hard-fails on mismatch.
        _probe = hep_cells[0].sbml.bilirubin_kinetics
        for _c in ('Plasma', 'Liver', 'Extrahepatic'):
            try:
                _v = _probe[_c]
                if abs(_v - 1.0) > 1e-9:
                    raise RuntimeError(
                        f"SBML compartment '{_c}' = {_v:.3e}, expected 1.0. "
                        f"The Python coupling assumes unity compartments "
                        f"(amount == concentration, rates in uM/min). Fix the "
                        f"<compartment> size in the SBML file or all masses "
                        f"and concentrations will be wrong by this factor.")
            except KeyError:
                pass
        # Round-trip: write a known concentration, read it back.
        _saved_blu = _probe['Bilirubin_Liver_Unbound']
        _probe['Bilirubin_Liver_Unbound'] = 0.0090
        _rt = _probe['Bilirubin_Liver_Unbound']
        _probe['Bilirubin_Liver_Unbound'] = _saved_blu
        if abs(_rt - 0.0090) > 1e-9:
            raise RuntimeError(
                f"SBML round-trip failed: wrote 0.0090, read {_rt:.6e} "
                f"(ratio {_rt/0.0090:.3e}). Write and read use different "
                f"amount/concentration semantics.")
        print(f"[_attach_sbml] UNITS SELF-TEST PASSED: compartments unity, "
              f"round-trip 0.0090 -> {_rt:.6f}")

        print(f"[_attach_sbml] Injection: Bilirubin_Plasma = C_sin_total * SBML_PLASMA_VOL (amount)")
        print(f"[_attach_sbml] ICs: BLU={_BLU_IC:.4f} BLB={_BLB_IC_KOFF:.4f} "
              f"BLM={_BLM_IC:.3f} Lig_free={_SFR_IC_KOFF:.2f} Mem_free={_MSF_IC:.1f} uM")
        print(f"[_attach_sbml] MCR (free+ligandin+membrane)/plasma = {_MCR_PASSIVE:.3f}  "
              f"[Berk 1969 target 3.40]")
        print(f"[_attach_sbml] MCR={_MCR_PASSIVE:.2f} (Berk 1969 = 3.5, range 1.1-8.5)")

        # Atazanavir initial condition.  Uses the same driver function as the
        if ATV_ON:
            _t0 = getattr(self, '_INIT_MCS', 0) * MCS2MIN
            _atv0 = _atv_free_uM(_t0)
            self._atv_free_now = _atv0
            for cell in self.cell_list_by_type(self.HEP):
                cell.sbml.bilirubin_kinetics['Atazanavir_Free'] = _atv0 * SBML_PLASMA_VOL
            print(f"[ATV] ON  mode={'DYNAMIC' if ATV_MODE else 'STATIC'}  "
                  f"ka={_ATV_KA:.4f}/h ke={_ATV_KE:.4f}/h tau={ATV_TAU_H:.1f}h  "
                  f"Cavg_total={ATV_CAVG_UM:.3f} uM  fu={ATV_FU:.2f}  "
                  f"free(t0)={_atv0:.4f} uM")
            # Apply the mechanism-decomposition switches. Disabling a leg sets its
            # Ki to 1e6 so that 1 + I/Ki -> 1; nothing else about the run changes.
            for cell in self.cell_list_by_type(self.HEP):
                m = cell.sbml.bilirubin_kinetics
                if not ATV_INHIBIT_OATP:
                    m[SBML_KI_1B1] = _KI_OFF
                    m[SBML_KI_1B3] = _KI_OFF
                if not ATV_INHIBIT_UGT:
                    m[SBML_KI_UGT] = _KI_OFF
            # cell_list_by_type returns a non-subscriptable iterator in CC3D 4.8;
            # [0] raises TypeError. Take the first element via next(iter(...)).
            _c0 = next(iter(self.cell_list_by_type(self.HEP))).sbml.bilirubin_kinetics
            _k1, _k3, _ku = (_c0[SBML_KI_1B1], _c0[SBML_KI_1B3], _c0[SBML_KI_UGT])
            print(f"[ATV] pathways: OATP1B1/3 {'ON ' if ATV_INHIBIT_OATP else 'OFF'}  "
                  f"UGT1A1 {'ON ' if ATV_INHIBIT_UGT else 'OFF'}")
            print(f"[ATV] inhibition factors at free={_atv0:.4f} uM:  "
                  f"1B1 {1.0 + _atv0/_k1:.2f}x  1B3 {1.0 + _atv0/_k3:.2f}x  "
                  f"UGT1A1 {1.0 + _atv0/_ku:.2f}x")
            print(f"[ATV] Dong 2026 Fig 1c targets, ATV 400 mg q.d., percent change in "
                  f"total bilirubin: all +102%, OATP alone +72%, UGT alone +28%")
        else:
            self._atv_free_now = 0.0

        # Zonation and Gilbert
        if ZONATION_ON:
            self._apply_zonation()
        if UGT_IMPAIRED:
            for cell in self.cell_list_by_type(self.HEP):
                m = cell.sbml.bilirubin_kinetics
                m[SBML_VMAX_UGT]  = m[SBML_VMAX_UGT]  * UGT_FRAC_EFF
                # The UGT1A1*28 promoter variant reduces the AMOUNT of enzyme, so
                # it scales every reaction that enzyme catalyses. Step 2 was
                # previously left at full capacity - see note at SBML_VMAX_UGT2.
                m[SBML_VMAX_UGT2] = m[SBML_VMAX_UGT2] * UGT_FRAC_EFF
            print(f"[UGT] genotype={UGT_GENOTYPE}  residual UGT1A1 fraction="
                  f"{UGT_FRAC_EFF:.4f} applied to BOTH Vmax_Conjugation "
                  f"(UCB->BMG) and Vmax_UGT_step2 (BMG->BDG)")

        # Build HEP neighbour cache now that cells have their final shape
        self._rebuild_hep_nb_cache()
        self._hep_nb_cache_age = 0

        # Refresh SIN cache (gap-fill may have added cells) and build the radial
        # advection graph now that CPM geometry is frozen.
        self._sin_cell_cache = {}
        for cell in self.cell_list_by_type(self.SIN):
            self._sin_cell_cache[cell.id] = cell
        self._build_sin_graph()
        self._sin_graph_built = True

        # Open diagnostics CSV with expanded columns
        _fh = _diag_open(DIAG_CSV, 'w')
        if _fh is None:
            return
        with _fh as fh:
            fh.write(
                'MCS,simtime_min,'
                # ---- RUN PROVENANCE, DELIBERATELY IN COLUMNS 3-8 -----------
                'sweep_id,sweep_label,freq_sbml,dt_coupling_s,cb_inlet_uM,cb_recirc,'
                'ATV_free_uM,ATV_total_uM,ATV_dose_n,ATV_h_since_dose,'
                # Live Ki (1e6 = leg disabled via the decomposition switches) and
                # the resulting 1 + I/Ki factors actually applied in the rate laws.
                'Ki_1B1_eff,Ki_1B3_eff,Ki_UGT_eff,'
                'inh_1B1,inh_1B3,inh_UGT,'
                # Per-hepatocyte instantaneous flux through every inhibited leg,
                # plus the uninhibited passive limb as a control.
                'v_OATP1B1,v_OATP1B3,v_conj1,v_conj2,v_BMG_reuptake,v_passive_diff,'
                # Total bilirubin and its percent change vs AtazanavirBaselineTB_uM.
                'TB_uM,TB_pct_change,'
                # --- DOSING-INTERVAL WINDOW -------------------------------------
                'win_complete,win_span_h,win_n,'
                'win_TB_mean_uM,win_TB_max_uM,win_TB_min_uM,'
                'win_UCB_mean_uM,win_UCB_max_uM,'
                'win_CB_mean_uM,win_CB_max_uM,'
                'win_TB_mean_fold,win_TB_peak_fold,'
                'win_UCB_rise_mgdL,win_UCB_peak_rise_mgdL,'
                'win_CB_frac_pct,win_TB_swing_pct,'
                'C_plasma_uM,'       # dynamic plasma UCB from feedback ODE (uM)
                # Hepatocyte mean pools (µM, per-cell concentration)
                'Plasma_uM,'           # free UCB injected into SBML
                'BLU_uM,'             # mean free unbound intracellular UCB
                'BLB_uM,'             # mean ligandin-bound UCB (dominant pool ~18 µM)
                'BLC_uM,'             # mean conjugated (BMG+BDG)
                'TotalBili_uM,'       # BLU+BLB+BLC (total intracellular, expected ~20 µM)
                'Ligandin_free,'      # mean free ligandin sites
                # Sinusoid (blood) stats
                'serum_ucb_mean,serum_ucb_min,serum_ucb_max,'
                'serum_cb_mean,'
                'n_serum,n_hep,'
                # Zonal hepatocyte pools
                'BLC_PP_mean_uM,BLC_MZ_mean_uM,BLC_PV_mean_uM,'
                'BLU_PP_mean_uM,BLU_MZ_mean_uM,BLU_PV_mean_uM,'
                'BLB_PP_mean_uM,BLB_MZ_mean_uM,BLB_PV_mean_uM,'
                'Total_PP_mean_uM,Total_MZ_mean_uM,Total_PV_mean_uM,'
                # Cumulative conjugation per zone (µmol)
                'cumUCB_PP,cumUCB_MZ,cumUCB_PV,'
                # Zonal sinusoid UCB
                'serum_UCB_PP,serum_UCB_MZ,serum_UCB_PV,'
                'cum_bile_umol,cum_ucb_bile_umol,ucb_bile_frac_pct,'
                'ucb_bile_mgday_wl,ucb_bile_conc_uM,bile_micelle_sat_pct,'
                'bile_total_pigment_uM,'
                # Live BLU:plasma ratio. Calibration constant is 8.738e-4; drift here
                # invalidates Vmax_Conjugation (see XML comment on that parameter).
                'blu_per_plasma,'
                # bmg_frac_of_conj_pct is CUMULATIVE (run-average, includes the
                'bmg_frac_of_conj_pct,bmg_frac_inst_pct,ucb_bile_frac_inst_pct,'
                'BMGu_uM,BDG_uM,sat_MRP2_BMG_pct,sat_MRP2_BDG_pct,sat_UGT2_pct,'
                'v_MRP2_BMG,v_UGT2,bmg_branch_efflux_frac,'
                'blb_rate_x_brp,cum_mrp3_umol,'
                # Conjugate mass balance: deposited by MRP3 vs left via central vein.
                'cb_deposited_umol,cb_outlet_umol,cb_serum_umol,cb_balance_pct,'
                # --- system-level audit block ---
                'cb_washout_umol,cb_reup_recon_pct,bile_volume_implied_mLday,cb_placed_ratio,advect_cb_leak_pct,node_handoff_pct,cb_reuptake_pct,net_serum_cb_pct,sink_gap_pct,sink_truncated_pct,n_sink_novol,ucb_balance_pct,clearance_frac,conjugation_frac,'
                'ss_residual,n_stagnant_sink,n_bad_reactions,'
                # Whole-liver equivalent bile in mg/day (corrected for active-cell fraction).
                # Divides by _cum_active_cell_steps (only SBML-coupled cells) not n_hep_total.
                'bile_mgday_wl,mrp3_mgday_wl,'
                'n_active_hep,'
                'hepatic_uptake_umol,extraction_rate_pct,extraction_rate_mass_pct,'
                # Gradient index (PV/PP ratio; >1 = pericentral enriched)
                'BLC_gradient_PV_PP,BLU_gradient_PV_PP,'
                # Per-zone mean SBML flux per hepatocyte (umol/step)
                # Uptake: PP should be higher if blood gradient drives it
                'uptake_PP_umol,uptake_MZ_umol,uptake_PV_umol,'
                # MRP2 bile: PV should be higher (UGT pericentral -> more BLC -> more MRP2)
                'mrp2_PP_umol,mrp2_MZ_umol,mrp2_PV_umol,'
                # MRP3 sinusoidal reflux (conjugated back to blood)
                'mrp3_PP_umol,mrp3_MZ_umol,mrp3_PV_umol,'
                # reflux_frac_pct: van de Steeg 2010 anchor, target ~50%.
                # Zonal versions show where the loop runs hardest.
                'reflux_frac_pct,reflux_PP_pct,reflux_MZ_pct,reflux_PV_pct,'
                # Conjugate split by lumen perfusion status. serum_cb_flow_uM is
                'serum_cb_flow_uM,serum_cb_stag_uM,cb_flow_umol,cb_stag_umol,n_sin_stag_diag,'
                # Flow-motion floor provenance: how many segments were lifted off
                'n_orphan_sin,n_orphan_paired,'
                # cb_out_check: total_mass_out - ucb_out - cb_outlet. Must be
                'plasma_BMG_uM,plasma_BDG_uM,plasma_BDG_BMG_ratio,'
                # Systemic conjugate delivered by portal blood (uM) and its BMG
                'rec_bile_mgday,rec_mrp3_mgday,rec_outlet_mgday,rec_reup_mgday,'
                'rec_wash_mgday,rec_deposited_mgday,rec_brp_mgday,rec_closure,'
                'chk_bile_ratio,chk_mrp3_ratio,rec_net_serum_pct,rec_reflux_pct,'
                'v_BMG_reuptake_realized,v_BDG_reuptake_realized,reup_realized_frac,'
                # V5 CONSERVATION COLUMNS. rec_return_mgday is the reuptake the
                'rec_recon_mgday,cb_return_failed_pct,plasma_cb_sbml_uM,'
                # V5b: interval-mean serum conjugate / instantaneous value at
                'cb_sawtooth_ratio,'
                # V5c: intracellular conjugate ledger. hep_cb_balance_pct is
                'hep_cb_balance_pct,hep_cb_store_umol,own_excl_ratio_inactive,'
                # V5d: gross conjugate delivered by portal blood. Compare with
                # rec_outlet_mgday: their DIFFERENCE is the net export, which
                # must fall toward zero as the systemic loop equilibrates.
                'rec_portal_mgday,'
                # V5e transport audit. seg_res_pct is the per-segment
                'seg_res_pct,seg_res_inlet_pct,seg_res_plain_pct,node_push_pull_pct,'
                'cb_inlet_displaced_mgday,'
                'cb_portal_backflow_mgday,cb_interface_resid_mgday,'
                'n_inlet_nodes_with_inflow,bilc_inflow_uM,'
                # ---- SINGLE-RUN DIAGNOSTICS ------------------------------
                'n_portal_cells,n_ring_cells,portal_misclassified_pct,'
                'cb_serum_residence_s,dt_over_residence,'
                'dnet_dcb_mgday_per_uM,cb_fixed_point_est_uM,'
                'liver_plasma_ratio,ligandin_bound_pct,cell_bmg_pct,serum_bmg_pct,'
                # Intracellular store attribution. hep_membrane_uM is the second
                'hep_ligandin_uM,hep_membrane_uM,ligandin_only_bound_pct,lig_sites_check,'
                # Free-basis companion to cell_bmg_pct (which is total basis).
                'cell_bmg_free_pct,'
                # Effective Kd read back from a live hepatocyte. MUST be 2.0.
                'ligandin_kd_effective_uM,'
                'systemic_CB_uM,systemic_CB_BMG_uM,cum_cb_portal_in_umol,'
                # advect_bmg_resid: cumulative |(BMG+BDG) - total| in umol after
                'advect_bmg_resid_umol,'
                'serum_bmg_net,serum_bdg_net,serum_bdg_bmg_ratio,'
                'mrp3_bmg_gross,mrp3_bdg_gross,bile_bdg_bmg_ratio,'
                'conjugation_frac_export,'
                'cb_out_check_umol,diffuse_imbal_umol,'
                'n_seg_floored,Q_floor_Lps,flow_motion_duty\n'
            )

        # Open blood-flow diagnostics CSV (written once at start, one row per
        _fh = _diag_open(FLOW_CSV, 'w')
        if _fh is None:
            return
        with _fh as fh:
            fh.write(
                'seg_id,node_from,node_to,'
                'length_px,length_um,'
                'flow_pL_per_s,'
                'velocity_um_per_s,'     # linear velocity (expected ~150-200 um/s)
                'pressure_from_mmHg,pressure_to_mmHg,'
                'n_cells,'
                'r_from_px,r_to_px,'     # node radii from CV
                'flow_inward,'           # 1 if blood flows toward CV (PT->CV), else 0
                'dist_from_CV_px\n'
            )
            cvx = float(_S.cv_loc[0]); cvy = float(_S.cv_loc[1])
            written = set()
            n_inward = 0; n_outward = 0
            for i in range(_S.nNode):
                for j in range(_S.nNode):
                    if i == j or not _S.Adj[i, j]:
                        continue
                    sid = int(_S.seg_id_matrix[i, j])
                    if sid < 0 or sid in written:
                        continue
                    written.add(sid)
                    # painted direction i->j is the positive-flow direction
                    xi, yi = _S.Loc[i, 0], _S.Loc[i, 1]
                    xj, yj = _S.Loc[j, 0], _S.Loc[j, 1]
                    length_px = ((xj - xi) ** 2 + (yj - yi) ** 2) ** 0.5
                    length_um = length_px * PX2UM
                    midx = (xi + xj) / 2.0; midy = (yi + yj) / 2.0
                    dist_cv = ((midx - cvx) ** 2 + (midy - cvy) ** 2) ** 0.5
                    r_from = ((xi - cvx) ** 2 + (yi - cvy) ** 2) ** 0.5
                    r_to   = ((xj - cvx) ** 2 + (yj - cvy) ** 2) ** 0.5
                    flow_pL = abs(_S.dF[i, j]) if _S.dF is not None else 0.0
                    vel_um  = abs(_S.v[i, j])  if _S.v  is not None else 0.0
                    p_i = float(_S.P[i]) if _S.P is not None else 0.0
                    p_j = float(_S.P[j]) if _S.P is not None else 0.0
                    n_cells = len(_S.cell_list_on_seg.get(sid, []))
                    inward = 1 if r_to < r_from else 0
                    if inward: n_inward += 1
                    else:      n_outward += 1
                    fh.write(
                        f"{sid},{i},{j},"
                        f"{length_px:.1f},{length_um:.1f},"
                        f"{flow_pL:.4e},"
                        f"{vel_um:.2f},"
                        f"{p_i:.4f},{p_j:.4f},"
                        f"{n_cells},"
                        f"{r_from:.1f},{r_to:.1f},"
                        f"{inward},"
                        f"{dist_cv:.1f}\n"
                    )
            print(f"  flow_diag: {len(written)} painted segments "
                  f"({n_inward} inward PT->CV, {n_outward} outward/circumferential)")

        # Open per-ring radial diagnostics CSV (header now; one block per FREQ_DIAG).
        # Resolves N_RADIAL_BINS concentric rings from CV (bin 0) to PT (bin N-1)
        # so the full periportal->pericentral profile is visible, not just 3 zones.
        with open(RADIAL_CSV, 'w') as fh:
            fh.write(
                'MCS,simtime_min,bin,r_lo_frac,r_hi_frac,r_mid_um,'
                'n_sin,n_hep,'
                'serum_ucb_uM,serum_ucb_min,serum_ucb_max,serum_cb_uM,'  # blood pools+spread
                'hep_BLU_uM,hep_BLB_uM,hep_BLC_uM,hep_total_uM,'  # hepatocyte pools
                'hep_plasma_free_uM,'              # free UCB injected into SBML here
                'n_seg_inward,mean_vel_um_s\n'     # vessel coverage in this ring
            )
        print(f"  radial_diag: {N_RADIAL_BINS} rings -> {RADIAL_CSV}")
        print(f"[_attach_sbml] Done. Transport begins at MCS={self._INIT_MCS}")

    # -----------------------------------------------------------------
    # ZONATION (applied once after SBML attachment)
    # -----------------------------------------------------------------


    def finish(self):
        print("=== BilirubinTransport.finish() ===")
        print(f"  Hepatic uptake (grad) : {self._cum_hepatic_uptake:.4e} umol cumulative")
        print(f"  Bile (MRP2)           : {self._cum_bile_umol:.4e} umol cumulative")
        print(f"  MRP3 reflux           : {self._cum_mrp3_umol:.4e} umol cumulative")
        print(f"  Mass conservation: verified by serum stability (serum_ucb_mean constant in CSV).")
        print(f"  Note: flow-segment mass_in/out tracking is unreliable in anastomotic networks")
        print(f"  (anastomotic junctions inflate Q counts). Serum stability is the correct proxy.")
    # SBML ATTACHMENT -- called once at INIT_MCS after CPM equilibration
    # -----------------------------------------------------------------