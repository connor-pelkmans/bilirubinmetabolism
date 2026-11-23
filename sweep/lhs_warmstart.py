"""
Per-sample warm start for the CC3D lobule LHS sweep.

WHY
The slowest mode in the lobule model is the whole-body plasma pool coupled to
the hepatocyte membrane reservoir. Its time constant is ~10,600 MCS (healthy)
and ~35,500 MCS (Gilbert), measured from the 9-9 and 9-11 validation runs.
A 20,000-MCS run started from the default initial condition therefore does not
reach steady state: the baseline Gilbert run reads serum UCB 16.8 uM at 20,000
MCS against a steady state of ~19.6 uM (target >= 17). Every sample moves the
steady state, so a fixed initial condition cannot be right for all of them.

WHAT
Before each run, solve the single-cell SBML (the exact patched copy CC3D will
load) for the plasma UCB at which hepatic clearance balances production, for
that sample's parameters and that arm's genotype/production. Start CC3D there:
  BilirubinInflowConc  <- predicted plasma steady state x CC3D_RATIO[arm]
  BluPerPlasmaRatio    <- scaled by this sample's intracellular:plasma ratio
  WarmStartEnabled     <- 0   (the steppable's own nominal-parameter warm start
                               would otherwise override the per-sample value)
This changes INITIAL CONDITIONS ONLY. Steady states are set by the kinetics,
not by where the run starts; the analysis still checks that each run settled.

CC3D_RATIO corrects for the single-cell model sitting a few % below the full
lobule (sinusoidal gradient, zonation). Measured at baseline parameters:
  healthy     CC3D 6.870 / single-cell 6.492 = 1.058   (9-9 run, fitted SS)
  gilbert     CC3D 19.92 / single-cell 19.51 = 1.021   (9-11 run, fitted SS)
  haemolysis  CC3D 23.47 / single-cell 22.21 = 1.057   (9-21 run, fitted SS)
  cn2         not measured; 1.04 (mean of the above)

BLU_RATIO_CORR (SWEEP-PLAN 2026-11) corrects the predicted BluPerPlasmaRatio the
same way. Checked against converged baseline CC3D runs (2026-10/11):
  healthy  predicted 8.695e-4 vs CC3D 8.745e-4  ->  x 1.0058
  gilbert  predicted 9.81e-4  vs CC3D 1.012e-3  ->  x 1.0316
  haemolysis uses the healthy factor (normal UGT); cn2 the Gilbert factor
  (reduced UGT) - neither measured.

Command line (validation runs started from Studio's Regular runs):
  python lhs_warmstart.py --arm cn2 [--set Name=Value ...] [--json]
prints the warm-start pDict overrides for the project's own files.
"""
import os
import numpy as np

MW_BILIRUBIN = 584.66      # g/mol
V_LIVER_L = 1.4            # L, same as the steppable (Berk 1969)

CC3D_RATIO = {"healthy": 1.058, "gilbert": 1.021, "haemolysis": 1.057, "cn2": 1.04}
BLU_RATIO_CORR = {"healthy": 1.0058, "gilbert": 1.0316, "haemolysis": 1.0058, "cn2": 1.0316}
BLU_PER_PLASMA_CC3D = 8.695e-4   # pDict BluPerPlasmaRatio, measured from a converged
                                 # healthy CC3D run at baseline parameters


def read_pdict(path):
    out = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split(",")
            if len(parts) < 2 or parts[0].strip() == "Name":
                continue
            try:
                out[parts[0].strip()] = float(parts[1])
            except ValueError:
                pass
    return out


def arm_physiology(P):
    """(UGT fraction, production multiplier) exactly as the steppable derives them."""
    cn = int(P.get("CriglerNajjarType", 0))
    if cn == 1:
        frac = P.get("CN1UGTFraction", 0.03)
    elif cn == 2:
        frac = P.get("CN2UGTFraction", 0.05)
    elif int(P.get("GilbertsEnabled", 0)):
        frac = P.get("GilbertsUGTFraction", 0.30)
    else:
        frac = 1.0
    if int(P.get("HemolysisEnabled", 0)):
        ne = P.get("NonErythroidBRPfraction", 0.2128)
        mult = ne + (1.0 - ne) * P.get("HemolysisFold", 10.0)
    else:
        mult = 1.0
    return frac, mult


class SingleCell:
    def __init__(self, sbml_path, P):
        import roadrunner
        try:
            roadrunner.Logger.setLevel(roadrunner.Logger.LOG_ERROR)
        except Exception:
            pass
        self.r = roadrunner.RoadRunner(sbml_path)
        self.P = P
        self.frac, self.mult = arm_physiology(P)
        self.fu = P["FuAlbumin"]
        self.brp = (P.get("BilirubinProductionRate", 263.0) * self.mult
                    / MW_BILIRUBIN / V_LIVER_L * 1e3 / 1440.0)      # uM/min per L liver

    def _clearance(self, c_total, t_end=200000.0):
        r = self.r
        r.resetToOrigin()
        # Same parameter writes the steppable makes at attach time.
        r["k_31"] = 0.0
        r["k_13"] = 0.0
        r["kon_Ligandin"] = self.P.get("LigandinKon", 1.0)
        r["koff_Ligandin"] = self.P.get("LigandinKoff", 2.0)
        r["Vmax_Conjugation"] = r["Vmax_Conjugation"] * self.frac
        r["Vmax_UGT_step2"] = r["Vmax_UGT_step2"] * self.frac
        r["Bilirubin_Plasma"] = c_total * self.fu
        r["Bilirubin_Plasma_BMG"] = 0.0
        r["Bilirubin_Plasma_BDG"] = 0.0
        r.simulate(0, t_end, 401)
        g = r.getValue
        cl = (g("MRP2_Bile_BMG") + g("MRP2_Bile_Secretion") + g("UCB_Bile_Secretion")
              + g("MRP3_Sinusoidal_Efflux") + g("MRP3_Sinusoidal_Efflux_BDG")
              - g("BMG_Reuptake") - g("BDG_Reuptake"))
        return cl, g("Bilirubin_Liver_Unbound")

    def steady_state(self, lo=0.5, hi=3000.0):
        """Plasma total UCB [uM] where clearance = production, and free BLU there."""
        cl_hi, _ = self._clearance(hi)
        if not np.isfinite(cl_hi) or cl_hi < self.brp:
            return None, None
        for _ in range(60):
            mid = np.sqrt(lo * hi)
            cl, _ = self._clearance(mid)
            if not np.isfinite(cl):
                return None, None
            if cl < self.brp:
                lo = mid
            else:
                hi = mid
            if hi / lo < 1.0005:
                break
        c = np.sqrt(lo * hi)
        _, blu = self._clearance(c)
        return float(c), float(blu)


def baseline_ratio(project_sim_dir):
    """Free BLU per plasma for the ORIGINAL project files, healthy arm."""
    P = read_pdict(os.path.join(project_sim_dir, "pDictBilirubin.csv"))
    for k in ("GilbertsEnabled", "CriglerNajjarType", "HemolysisEnabled"):
        P[k] = 0
    sc = SingleCell(os.path.join(project_sim_dir, "Bilirubin_Metabolism_V2.xml"), P)
    c, blu = sc.steady_state()
    if c is None:
        raise RuntimeError("baseline single-cell steady state not found")
    return blu / c


def predict(run_sim_dir, arm, base_ratio, pdict_override=None):
    """Warm-start pDict overrides for a PATCHED run copy. Returns (overrides, info).
    pdict_override: extra pDict values to assume (used by the command line)."""
    P = read_pdict(os.path.join(run_sim_dir, "pDictBilirubin.csv"))
    P.update(pdict_override or {})
    sc = SingleCell(os.path.join(run_sim_dir, "Bilirubin_Metabolism_V2.xml"), P)
    c, blu = sc.steady_state()
    if c is None:
        return None, {"ok": False,
                      "why": "no steady state: clearance below production at every "
                             "plasma concentration (run will diverge)"}
    ratio = CC3D_RATIO.get(arm, 1.04)
    c_ic = c * ratio
    corr = BLU_RATIO_CORR.get(arm, 1.0)
    blu_per_plasma = BLU_PER_PLASMA_CC3D * (blu / c) / base_ratio * corr
    ov = {"BilirubinInflowConc": c_ic,
          "BluPerPlasmaRatio": blu_per_plasma,
          "WarmStartEnabled": 0,
          # conjugate acceleration in the steppables (added 2026-11-03 after the
          # pilot showed hepatocyte conjugate pools filling with tau 3-6k MCS)
          "WarmStartConjugates": 1}
    return ov, {"ok": True, "single_cell_plasma_uM": c, "cc3d_ratio": ratio,
                "plasma_ic_uM": c_ic, "blu_per_plasma": blu_per_plasma,
                "blu_ratio_corr": corr,
                "ugt_fraction": sc.frac, "production_multiplier": sc.mult}


ARM_FLAGS = {
    "healthy":    {"GilbertsEnabled": 0, "CriglerNajjarType": 0, "HemolysisEnabled": 0},
    "gilbert":    {"GilbertsEnabled": 1, "CriglerNajjarType": 0, "HemolysisEnabled": 0},
    "haemolysis": {"GilbertsEnabled": 0, "CriglerNajjarType": 0, "HemolysisEnabled": 1},
    "cn2":        {"GilbertsEnabled": 0, "CriglerNajjarType": 2, "HemolysisEnabled": 0},
}


def main(argv=None):
    import argparse, json, sys
    ap = argparse.ArgumentParser(description="warm-start overrides for one arm")
    ap.add_argument("--arm", required=True, choices=sorted(ARM_FLAGS))
    ap.add_argument("--sim", default=os.path.dirname(os.path.abspath(__file__)),
                    help="folder holding pDictBilirubin.csv and the SBML")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="assume this pDict value (repeatable)")
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)
    extra = dict(ARM_FLAGS[a.arm])
    for kv in a.set:
        k, _, v = kv.partition("=")
        extra[k.strip()] = float(v)
    base = baseline_ratio(a.sim)
    ov, info = predict(a.sim, a.arm, base, extra)
    if a.json:
        print(json.dumps({"overrides": ov, "info": info, "arm_flags": ARM_FLAGS[a.arm]}))
    elif ov is None:
        print("no steady state:", info["why"]); sys.exit(1)
    else:
        print(f"{a.arm}: single-cell plasma {info['single_cell_plasma_uM']:.4g} uM -> "
              f"start CC3D at {ov['BilirubinInflowConc']:.4g} uM, "
              f"BluPerPlasmaRatio {ov['BluPerPlasmaRatio']:.4g}")
        for k, v in {**ARM_FLAGS[a.arm], **ov}.items():
            print(f"  {k},{v}")
    return 0 if ov is not None else 1


if __name__ == "__main__":
    raise SystemExit(main())
