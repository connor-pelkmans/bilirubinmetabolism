"""
Stage 1 - cheap influence screen on the SINGLE-CELL SBML model.

Runs the same PRIORS through libRoadRunner (seconds per sample, not hours),
measures |PRCC| of every parameter on every scored output, and writes
influence_suggested.json. Paste those numbers into the influence column of
lhs_priors.py before launching the expensive CC3D sweep.

This is what makes "vary the uncertain ones more" defensible: the narrowing of
a parameter is EARNED by evidence that it does not matter, not assumed.

  python lhs_screen.py --sbml "path/to/Bilirubin_Metabolism_V2.xml" -n 500
"""
import argparse, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lhs_priors as PR, lhs_sampling as S

THRESH_IRRELEVANT = 0.10    # |PRCC| below this on every output -> influence 0.0
THRESH_WEAK       = 0.20    # below this -> influence 0.5

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sbml", default=None,
                    help="default: the XML inside PROJECT_DIR from lhs_config.py")
    ap.add_argument("-n", type=int, default=500)
    ap.add_argument("--seed", type=int, default=99)
    a = ap.parse_args()
    if a.sbml is None:
        import lhs_config as C
        a.sbml = os.path.join(C.PROJECT_DIR, C.SIM_SUBDIR, "Bilirubin_Metabolism_V2.xml")
    if not os.path.isfile(a.sbml):
        sys.exit(f"SBML not found: {a.sbml}\nCheck PROJECT_DIR / SIM_SUBDIR in lhs_config.py")
    print(f"SBML: {a.sbml}")
    try:
        import roadrunner
    except ImportError:
        sys.exit("libroadrunner needed: python -m pip install libroadrunner")
    from scipy.stats import rankdata
    from scipy.stats import t as t_dist

    r = roadrunner.RoadRunner(a.sbml)
    known = set(r.model.getGlobalParameterIds())
    priors = [e for e in PR.PRIORS if e[1] == "xml" and e[0] in known]
    skipped = [e[0] for e in PR.PRIORS if e[1] == "xml" and e[0] not in known]
    if skipped:
        print(f"not in SBML, skipped: {', '.join(skipped)}")
    print(f"screening {len(priors)} L1 parameters, {a.n} samples")
    print("NOTE: L2/pdict parameters (zonation) cannot be screened here -- "
          "leave their influence at 1.0.\n")

    names, cols, _u, _meta = S.build(a.n, a.seed, priors=priors)
    X = np.column_stack([cols[n] for n in names])

    BRP = 263.0 / 584.66 / 1.4 * 1e3 / 1440.0
    FU = 0.0011
    def steady(p, frac, plasma):
        r.resetToOrigin()
        for k, v in p.items(): r[k] = v
        r["Vmax_Conjugation"] *= frac; r["Vmax_UGT_step2"] *= frac
        r["Bilirubin_Plasma"] = plasma * FU
        r["Bilirubin_Plasma_BMG"] = 0.0; r["Bilirubin_Plasma_BDG"] = 0.0
        try: r.simulate(0, 200000, 4001)
        except Exception: return None
        g = r.getValue
        f = {k: g(k) for k in ("MRP2_Bile_BMG", "MRP2_Bile_Secretion",
                               "UCB_Bile_Secretion", "MRP3_Sinusoidal_Efflux",
                               "MRP3_Sinusoidal_Efflux_BDG", "BMG_Reuptake",
                               "BDG_Reuptake")}
        if not all(np.isfinite(v) for v in f.values()): return None
        f["_cl"] = (f["MRP2_Bile_BMG"] + f["MRP2_Bile_Secretion"] +
                    f["UCB_Bile_Secretion"] + f["MRP3_Sinusoidal_Efflux"] +
                    f["MRP3_Sinusoidal_Efflux_BDG"] - f["BMG_Reuptake"] -
                    f["BDG_Reuptake"])
        f["_bmg"] = r.BMG_Unbound + r.BMG_Bound; f["_bdg"] = r.BDG + r.BDG_Bound
        return f

    def solve(p, frac, lo=0.5, hi=3000.0):
        f = steady(p, frac, hi)
        if f is None or f["_cl"] < BRP: return None, None
        for _ in range(40):
            mid = np.sqrt(lo * hi)
            f = steady(p, frac, mid)
            if f is None: return None, None
            if f["_cl"] < BRP: lo = mid
            else: hi = mid
            if hi / lo < 1.0005: break
        return np.sqrt(lo * hi), f

    rows = []
    for i in range(a.n):
        p = {n: X[i, j] for j, n in enumerate(names)}
        rec = {}
        for arm, frac in (("H", 1.0), ("G", 0.30)):
            pl, f = solve(p, frac)
            if f is None: rec = None; break
            bile = f["MRP2_Bile_BMG"] + f["MRP2_Bile_Secretion"] + f["UCB_Bile_Secretion"]
            m3 = f["MRP3_Sinusoidal_Efflux"] + f["MRP3_Sinusoidal_Efflux_BDG"]
            rec[f"{arm}_plasma"] = pl
            rec[f"{arm}_bileBMG"] = 100 * f["MRP2_Bile_BMG"] / max(bile, 1e-30)
            rec[f"{arm}_bileUCB"] = 100 * f["UCB_Bile_Secretion"] / max(bile, 1e-30)
            rec[f"{arm}_sinus"] = 100 * m3 / max(m3 + bile, 1e-30)
            rec[f"{arm}_cellBMG"] = 100 * f["_bmg"] / max(f["_bmg"] + f["_bdg"], 1e-30)
        rows.append(rec)
        if (i + 1) % 50 == 0: print(f"  {i+1}/{a.n}")

    keep = [i for i, r_ in enumerate(rows) if r_ is not None]
    print(f"\n{len(keep)}/{a.n} converged")
    if len(keep) < 30: sys.exit("too few converged to screen")
    Xg = X[keep]
    outs = sorted(rows[keep[0]].keys())

    def prcc(Xm, y):
        R = np.column_stack([rankdata(c) for c in Xm.T]); ry = rankdata(y)
        n, k = R.shape; res = []
        for j in range(k):
            Z = np.column_stack([np.ones(n), np.delete(R, j, axis=1)])
            rx = R[:, j] - Z @ np.linalg.lstsq(Z, R[:, j], rcond=None)[0]
            ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
            res.append(0.0 if np.std(rx) == 0 else abs(np.corrcoef(rx, ey)[0, 1]))
        return res

    peak = {n: 0.0 for n in names}
    for o in outs:
        y = np.array([rows[i][o] for i in keep])
        for n, v in zip(names, prcc(Xg, y)):
            peak[n] = max(peak[n], 0.0 if np.isnan(v) else v)

    print(f"\n{'parameter':22s} max|PRCC|  suggested influence")
    sug = {}
    for n in sorted(peak, key=lambda k: -peak[k]):
        v = peak[n]
        inf = 0.0 if v < THRESH_IRRELEVANT else (0.5 if v < THRESH_WEAK else 1.0)
        sug[n] = inf
        flag = ""
        cls = next(e[3] for e in PR.PRIORS if e[0] == n)
        if inf < 1.0 and cls in PR.PROTECTED:
            inf = 1.0; sug[n] = 1.0
            flag = "  (protected class: kept at 1.0)"
        print(f"{n:22s} {v:8.3f}   {inf:.1f}{flag}")

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "influence_suggested.json"), "w") as fh:
        json.dump({"max_abs_prcc": peak, "suggested_influence": sug,
                   "n_converged": len(keep), "outputs": outs,
                   "thresholds": {"irrelevant": THRESH_IRRELEVANT,
                                  "weak": THRESH_WEAK}}, fh, indent=2)
    print("\nwrote influence_suggested.json")
    print("Paste these into the influence column of lhs_priors.py, then re-run "
          "lhs_cc3d_design.py.")

if __name__ == "__main__":
    main()
