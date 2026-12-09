"""
Shared configuration for the CC3D lobule LHS study.
EDIT THIS FILE ONLY - the other three scripts read everything from here.
"""
import os

# --- paths -------------------------------------------------------------------
# PROJECT_DIR: the folder that CONTAINS your .cc3d file and the Simulation folder.
PROJECT_DIR = r"C:\CompuCell3D\Library\Bilirubin Lobule - Pinto"
CC3D_FILE   = "BilirubinLobule.cc3d"          # name of the .cc3d inside PROJECT_DIR
SIM_SUBDIR  = "Simulation"                     # folder holding the steppables + pDict + XML
RUNSCRIPT   = r"C:\CompuCell3D\runScript.bat"  # .sh on Linux/macOS
RUNS_ROOT   = r"C:\CC3D_LHS_runs"              # where per-run copies are written (keep SHORT)

# Run length: CC3D's run script has no MCS flag. It uses <Steps> in the
# project's XML (e.g. Simulation\BilirubinLobule.xml). Edit it there.
CC3D_XML    = "BilirubinLobule.xml"   # the XML holding <Steps>; read per run
TIMEOUT_MIN = 240        # minimum timeout in minutes (SWEEP-PLAN: the real limit now
                         # scales with each run's length, see TIMEOUT_S_PER_MCS). A run that
                         # times out or stops before <Steps> is now FAILED, not
                         # scored (AUDIT-2026-10-26). Set this ~1.5x the measured
                         # wall time of one full-length run.

# Per-sample warm start (lhs_warmstart.py). Starts each run at its own predicted
# steady state so the slow plasma/reservoir mode (tau ~10,600 MCS healthy,
# ~35,500 MCS Gilbert) does not leave runs short of steady state.
WARMSTART = True

# --- swept parameters --------------------------------------------------------
# Parameters, their provenance class and their widths now live in lhs_priors.py.
# Width is set by HOW the value was obtained, not chosen by hand. Edit that file.

LINK_MRP2  = False               # hold Vmax_MRP2_BMG/Vmax_MRP2 at Kamisako 1.508
MRP2_RATIO = 1.4186 / 0.9407

# pDict mirror rows that must track their XML twin (steppable line ~225).
# Every entry: XML parameter -> pDict row the steppable reads as its copy.
# Checked against BilirubinLobuleSteppables.py:
#   VmaxUGTstep2 / KmUGTstep2  line ~225  saturation diagnostics
#   VmaxConjugation            line  374  warm-start plasma solve + f_min check
#   P_diff                     line 4958  startup report
# NOT mirrored (cannot be): HealthyFluxOATP1B1 / 1B3 / Passive (lines 385-387)
# are steady-state FLUXES, not parameters. They feed only the atazanavir
# warm-start multiplier (lines 400-401), i.e. initial conditions, never the
# dynamics - so a stale value costs warm-up time, not correctness.
PDICT_MIRRORS = {"Vmax_UGT_step2":   "VmaxUGTstep2",
                 "Km_UGT_step2":     "KmUGTstep2",
                 "Vmax_Conjugation": "VmaxConjugation",
                 "P_diff":           "P_diff"}

# --- arms --------------------------------------------------------------------
# Each arm = a set of pDictBilirubin.csv overrides defining the genotype/condition.
ARMS = {
    "healthy":    {"GilbertsEnabled": 0, "CriglerNajjarType": 0, "HemolysisEnabled": 0},
    "gilbert":    {"GilbertsEnabled": 1, "CriglerNajjarType": 0, "HemolysisEnabled": 0},
    "haemolysis": {"GilbertsEnabled": 0, "CriglerNajjarType": 0, "HemolysisEnabled": 1},
    "cn2":        {"GilbertsEnabled": 0, "CriglerNajjarType": 2, "HemolysisEnabled": 0},
}
ARMS_TO_RUN = ["healthy", "gilbert"]     # start here; add the others once these pass

# --- validation targets ------------------------------------------------------
# (arm, diag_column, low, high, label). Columns must exist in bilirubin_diag.csv.
# Scored on the mean of the last AVG_ROWS rows.
AVG_ROWS = 10    # SWEEP-PLAN: 2,000-MCS windows, so a 10,000-MCS run has three
                 # clean windows (MCS 4,000-10,000) after the start-up adjustment
# AUDIT-2026-10-26: bile composition is scored on the INSTANTANEOUS columns.
# bmg_frac_of_conj_pct / ucb_bile_frac_pct are cumulative from MCS 0, so they
# carry the start-up transient and depend on run length and initial condition
# (Gilbert at 20,000 MCS: cumulative 40.3% vs instantaneous 39.3%). The
# validated values (healthy 16.45%, Gilbert 38.97%) are the instantaneous ones.
TARGETS = [
    ("healthy", "serum_ucb_mean",          5.1,  8.5,  "Healthy serum UCB (Berk 1969)"),
    ("healthy", "bmg_frac_inst_pct",      12.0, 20.0,  "Healthy bile BMG% (Fevery 1983)"),
    ("healthy", "ucb_bile_frac_inst_pct",  0.2,  3.0,  "Healthy bile UCB% (Fevery 1983)"),
    ("healthy", "systemic_CB_uM",          0.0,  1.0,  "Healthy systemic CB (Muraca)"),
    ("gilbert", "serum_ucb_mean",         17.0, 42.0,  "Gilbert serum UCB"),
    ("gilbert", "bmg_frac_inst_pct",      30.0, 48.0,  "Gilbert bile BMG% (Fevery 1983)"),
]
# Recorded for every run but NOT scored (no reliable human comparator).
DIAGNOSTIC_ONLY = ["cell_bmg_pct", "serum_bmg_pct", "bile_bdg_bmg_ratio",
                   "clearance_frac", "conjugation_frac", "ucb_balance_pct",
                   "cb_balance_pct", "hep_cb_balance_pct", "ss_residual",
                   "n_bad_reactions", "BLC_PP_mean_uM", "BLC_PV_mean_uM",
                   "BLU_PP_mean_uM", "BLU_PV_mean_uM", "BLC_MZ_mean_uM",
                   "BLC_gradient_PV_PP", "BLU_gradient_PV_PP",
                   "serum_UCB_PP", "serum_UCB_MZ", "serum_UCB_PV",
                   "bmg_frac_of_conj_pct", "ucb_bile_frac_pct", "C_plasma_uM"]

# A run is DISCARDED (not counted as a failure of the parameters) if these fail.
VALIDITY = {"max_abs_balance_pct": 5.0,   # mass ledgers must close to this %
            # AMENDMENT (2026-12-09). max_abs_balance_pct normalises the ledger
            # residual by GROSS conjugate throughput, which the MRP3-efflux ->
            # reuptake futile cycle inflates. The same residual is then a much
            # larger error on NET clearance, by 1/(1 - reflux_frac); measured
            # across 45 batch-1 runs that amplification spans 1.4x to 19.5x
            # (r = +0.986 between gross balance and net closure error).
            #
            # Threshold set to 0.80, NOT a tighter value, deliberately. Observed
            # rec_closure over 45 completed runs: min 0.254, p10 0.805,
            # median 0.968, max 0.985. Failure counts by threshold:
            #     0.80 ->  3/45 (6.7%)   0.90 -> 7/45 (15.6%)   0.95 -> 11/45 (24.4%)
            # Two of the three failures at 0.80 (healthy_0021, gilbert_0021)
            # ALREADY breach the pre-registered max_abs_balance_pct of 5, so this
            # adds exactly ONE new exclusion (gilbert_0041, net budget 29% off).
            #
            # It is kept loose on purpose. Exclusions rank monotonically by
            # reflux_frac, which is driven by the MRP3 parameters, so a tight
            # gate would remove high-MRP3-turnover runs preferentially and bias
            # the PRCC sensitivity results against that very parameter. The same
            # caution applies to max_abs_balance_pct itself (rho +0.84 with MRP3
            # turnover). rec_closure should additionally be REPORTED and the
            # analysis repeated with and without low-closure runs, rather than
            # relied on as a silent filter.
            "min_rec_closure": 0.80,      # net clearance budget must close to this
            "max_bad_reactions": 0,
            "require_rows": 50}           # diag file must have at least this many rows

# Steady-state check (AUDIT-2026-10-26). From the last three AVG_ROWS-row
# windows, the analysis projects how much further each scored output will move
# before steady state (geometric extrapolation). More than this (%) marks the
# run "not settled". Not settled runs are still analysed but counted and
# reported; if more than 10% of runs are, lengthen <Steps>.
SETTLE_MAX_DRIFT_PCT = 2.0

# --- design ------------------------------------------------------------------
N_SAMPLES = 120
SEED      = 20260920


# =============================================================================
# SWEEP PLAN - PRE-REGISTERED SETTINGS (2026-11)
# Fixed before the pilot starts. Bilirubin Studio's "Sweep plan" page records a
# dated snapshot of this block when you press "Fix settings"; any later change
# is listed there as a deviation, which the paper must report.
# =============================================================================
N_BATCHES_MAX   = 2                    # design = nested batches; batch 2 only if
N_PER_BATCH     = N_SAMPLES // N_BATCHES_MAX   # the stop rule fails after batch 1
DUMMY_PARAMETER = "Dummy_NoEffect"     # in lhs_priors.py; applied to nothing

RANDOM_SEED_CPM = 12345                # <RandomSeed> in every sweep run (CPM)
PILOT_PER_ARM   = 6                    # pilot = random batch-1 samples, run long
PILOT_SEED      = 20261103
PILOT_STEPS     = {"healthy": 20000, "gilbert": 40000}
STEPS           = 15000                # main runs; set by the pilot decision rule
REPLICATE_SEEDS = [101, 202, 303, 404, 505]   # baseline runs, one per seed and arm
REPLICATE_ID0   = 9001                 # run_ids 9001.. in lhs_design.csv; they run at
                                       # max(STEPS, PILOT_LONGER_STEPS) alongside the pilot and
                                       # are scored on their first STEPS MCS

# per-run timeout = max(TIMEOUT_MIN, steps x TIMEOUT_S_PER_MCS / 60 + setup)
TIMEOUT_S_PER_MCS = 3.0                # ~1.5x the ~2 s/MCS seen with 4 runs at once
TIMEOUT_SETUP_MIN = 30

# scoring and settling
SCORE = "auto"                         # "projected" = steady state from an exponential
                                       # fit to the last three AVG_ROWS windows; "last" =
                                       # last-window mean; "auto" = whichever has the
                                       # smaller largest error in the pilot (both reported)
TAU_RANGE = {"healthy": (5000, 21000),      # slow plasma/reservoir mode, MCS:
             "gilbert": (17500, 70000),     # 0.5-2 x measured (10,600 / 35,200);
             "haemolysis": (5000, 21000),   # bounds the exponential fit used for
             "cn2": (17500, 140000)}        # the projected steady state
UNSETTLED_PAUSE_PCT = 10.0             # pause and investigate above this share per arm

# pilot decision rule (largest error of the 10,000-MCS projection vs the long run)
PILOT_ACCEPT_PCT = 0.5                 # below -> STEPS 10000
PILOT_LONGER_PCT = 2.0                 # 0.5-2 -> STEPS 15000; above -> fix warm start
PILOT_LONGER_STEPS = 15000

# statistics
FDR_Q          = 0.05                  # Benjamini-Hochberg over all output x parameter tests
BOOTSTRAP_N    = 1000
BOOTSTRAP_SEED = 20261104
DUMMY_PCTL     = 95                    # influential = q < FDR_Q and |PRCC| above this
                                       # percentile of the dummy's bootstrap |PRCC|
STOP_CLASS_STABLE_FRAC = 0.90          # stop rule part 1
STOP_CI_HALFWIDTH      = 0.15          # stop rule part 2, for |PRCC| >= STOP_PRCC_MIN
STOP_PRCC_MIN          = 0.30

# outputs the stop rule and the paper's figures use (scored targets are added)
ZONAL_OUTPUTS = ["BLC_gradient_PV_PP", "BLU_gradient_PV_PP", "BLC_PP_mean_uM",
                 "BLC_PV_mean_uM", "serum_UCB_PP", "serum_UCB_PV", "cell_bmg_pct"]
