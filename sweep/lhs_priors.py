"""
Per-parameter uncertainty priors for the CC3D lobule LHS study.

WIDTH IS SET BY PROVENANCE, NOT BY GUESSWORK.
Each entry declares HOW the value was obtained; that determines the
distribution. Do not hand-tune widths -- change the class, and justify it.

  dist "normal"   : measured, with a reported SD. Give sd (absolute, same
                    units as value) or cv (relative, sd/value). Truncated at
                    +/- TRUNC_SD to keep samples physical.
  dist "lognormal": measured or identified on a ratio scale, or fitted.
                    Give gsd = geometric SD (a "x/ ratio"): ~68% of samples
                    fall in [value/gsd, value*gsd].
  dist "loguniform": no distributional information at all -- only a plausible
                    range. Give fold: samples uniform in log over
                    [value/fold, value*fold]. This is the HONEST choice for
                    "assumed" parameters; do not dress an assumption up as a
                    normal distribution.
  dist "fixed"    : not swept.

CLASS -> DEFAULT WIDTH (use these unless the source gives you better):
  measured_tight   normal,      cv 0.10   - direct human measurement, SD reported
  measured_broad   normal,      cv 0.25   - human measurement, SD inferred or
                                            pooled across subjects
  measured_animal  lognormal,   gsd 2.0   - rodent/vesicle data extrapolated to human
  identified       lognormal,   gsd 1.6   - constrained indirectly by a fitted
                                            target (~ "x/ 2 at 2 SD")
  fitted           loguniform,  fold 5    - calibrated inside this model; the
                                            data do not pin it down
  assumed          loguniform,  fold 10   - no source; placeholder value
  design           fixed                  - a modelling choice, not an
                                            uncertain quantity

INFLUENCE MULTIPLIER
Width is (provenance width) ^ influence. Influence is NOT a licence to widen a
well-measured parameter; it lets you NARROW a poorly-known one that provably
does not matter, so the sample budget goes where it counts.
  influence 1.0  default
  influence 0.5  screening showed |PRCC| < 0.2 on every scored output
  influence 0.0  provably irrelevant -> effectively fixed
Set these from the SCREENING RUN (see lhs_screen.py), never from intuition.
"""

TRUNC_SD = 2.0      # truncate "normal" priors at +/- this many SD

# name, where, value, class, width-spec, influence, note
PRIORS = [
    # ---- L1 kinetics: the branch point -------------------------------------
    ("Vmax_UGT_step2",    "xml", 29.6188, "fitted",         {"fold": 3.0},  1.0,
     "calibrated in-model; Blanckaert/Gordon literature regime failed V10"),
    ("Km_UGT_step2",      "xml",  2.7,    "identified",     {"gsd": 1.6},   1.0,
     "same enzyme as step 1; constrained by bile composition only"),
    ("Vmax_MRP2",         "xml",  0.9407, "identified",     {"gsd": 1.6},   1.0,
     "BDG canalicular; absolute scale fitted, ratio to BMG leg measured"),
    ("Km_MRP2",           "xml",  0.9,    "measured_animal",{"gsd": 2.0},   1.0,
     "vesicle data"),
    ("Vmax_MRP2_BMG",     "xml",  1.4186, "identified",     {"gsd": 1.6},   1.0,
     "Kamisako ratio 1.508 to Vmax_MRP2 -- see LINK_MRP2"),
    ("Km_MRP2_BMG",       "xml",  0.7,    "measured_animal",{"gsd": 2.0},   1.0,
     "vesicle data"),
    ("koff_BDG",          "xml", 10.0,    "assumed",        {"fold": 5.0},  1.0,
     "sets BDG cytosolic residence; Wolkoff Kd 10 uM is the only anchor"),
    ("koff_BMG",          "xml",  3.0,    "assumed",        {"fold": 5.0},  1.0,
     "as koff_BDG, for the mono pool"),

    # ---- L1: sinusoidal efflux / return ------------------------------------
    ("Vmax_MRP3",         "xml", 18.5428, "fitted",         {"fold": 5.0},  1.0,
     "Lee 2004 reports NO kinetics; inferred from ~50% reflux fraction"),
    ("Km_MRP3",           "xml",  5.0,    "assumed",        {"fold": 5.0},  1.0,
     "no human value"),
    ("Vmax_MRP3_BDG",     "xml",  0.185,  "assumed",        {"fold": 10.0}, 1.0,
     "selectivity vs the BMG leg is the least constrained quantity here"),
    ("Km_MRP3_BDG",       "xml",  0.2,    "assumed",        {"fold": 5.0},  1.0, ""),
    ("Vmax_Reuptake_BMG", "xml", 18.848249,"identified",    {"gsd": 1.6},   1.0,
     "OATP-mediated hepatocyte hopping"),

    # ---- L1: uptake --------------------------------------------------------
    ("P_diff",            "xml", 17.7994, "measured_broad", {"cv": 0.25},   1.0,
     "van de Steeg 2012 passive fraction; Rotor constraint"),
    ("Vmax_Uptake_1B1",   "xml", 25.4294, "identified",     {"gsd": 1.6},   1.0,
     "Berk 1969 lambda21 partition"),
    ("Vmax_Uptake_1B3",   "xml", 15.3765, "identified",     {"gsd": 1.6},   1.0,
     "Berk 1969 lambda21 partition"),
    ("Vmax_Conjugation",  "xml", 16.5468, "fitted",         {"fold": 2.0},  0.0,
     "FIXED: this IS the healthy plasma calibration (screen PRCC 0.999). "
     "Sweeping it re-opens the calibration and buries every other effect. "
     "Set influence 1.0 only to deliberately re-derive the calibration."),
    # AUDIT-2026-10-26: was ("Ka_Ligandin", "xml", ...). Ka_Ligandin appears in
    # no SBML reaction, rule or assignment, so sweeping it changed nothing. UCB-
    # ligandin binding is Ligandin_Binding/Unbinding (kon/koff_Ligandin), and the
    # steppable overwrites both from pDict LigandinKon/LigandinKoff at attach.
    # With LigandinKon = 1, Kd = LigandinKoff.
    ("LigandinKoff",    "pdict",  2.0,    "measured_animal",{"gsd": 2.0},   1.0,
     "Wolkoff 1978, rat; Kd = koff/kon with LigandinKon 1.0 /uM/min"),

    # ---- L2 zonation -------------------------------------------------------
    ("UGT1A1FoldPVPP",  "pdict",  3.0,    "measured_broad", {"cv": 0.25},   1.0,
     "QTAP zonation 2.3-3.2x"),
    ("OATP1B3FoldPVPP", "pdict",  2.0,    "measured_animal",{"gsd": 1.5},   1.0,
     "Koenig 2000"),
    ("MRP3FoldPVPP",    "pdict",  1.0,    "assumed",        {"fold": 3.0},  1.0,
     "held uniform at baseline; literature suggests a gradient exists"),
    ("MRP2FoldPVPP",    "pdict",  1.0,    "assumed",        {"fold": 2.0},  0.0,
     "off by default; enable if canalicular zonation is in scope"),

    # ---- dummy (SWEEP-PLAN 2026-11) ------------------------------------------
    # Sampled like every other parameter but applied to nothing ("where" = none),
    # so its PRCC is pure sampling noise. A real parameter only counts as
    # influential if it clearly beats the dummy (Marino et al. 2008).
    ("Dummy_NoEffect",  "none",   1.0,    "assumed",        {"fold": 10.0}, 1.0,
     "not applied to the model; noise reference for PRCC significance"),

    # ---- fixed by design / calibration -------------------------------------
    ("FuAlbumin",       "pdict",  0.0011, "measured_tight", {"cv": 0.10},   0.0,
     "Weisiger 2001. NOTE the 0.0011 vs 0.0015 discrepancy is unresolved; "
     "resolve it before enabling, or the sweep hides the inconsistency"),
    ("GilbertsUGTFraction","pdict",0.30,  "measured_broad", {"cv": 0.20},   0.0,
     "genotype definition, not an uncertain kinetic quantity"),
]

# Classes whose width you may NOT silently widen: a measured value with a
# reported SD is evidence, and inflating it to make a fit work is p-hacking.
PROTECTED = {"measured_tight", "measured_broad"}
