"""
Single-cell LHS screen of the bile mono/di branch point.
Bilirubin_Metabolism_V2.xml driven standalone in libRoadRunner.

Question: is the bile monoconjugate fraction reachable at all within
literature-plausible parameter space, or is the inversion structural?
"""
import argparse, csv, json, os, sys, subprocess, importlib

# --- dependency bootstrap ----------------------------------------------------
# 1. If THIS interpreter has roadrunner, use it.
# 2. Otherwise look for CompuCell3D's own Python (which bundles roadrunner) and
#    re-launch this script under it, so no manual path-typing is needed.
# 3. Never pip-install libroadrunner INTO a CompuCell3D Python: a second copy
#    over CC3D's bundled one can break lobule simulations. Only a standalone,
#    non-CC3D Python gets an automatic install.
import glob

_CC3D_ROOTS = [r"C:\CompuCell3D", os.path.expanduser(r"~\CompuCell3D")]

def _is_cc3d_python(exe):
    p = exe.replace("/", "\\").lower()
    return "compucell3d" in p and "compucell3dv3" not in p

def _has_roadrunner(exe):
    try:
        return subprocess.run([exe, "-c", "import roadrunner"],
                              capture_output=True, timeout=120).returncode == 0
    except Exception:
        return False

def _find_cc3d_python():
    cands = []
    for root in _CC3D_ROOTS:
        mf = os.path.join(root, "miniforge3")
        cands += glob.glob(os.path.join(mf, "envs", "*", "python.exe"))  # cc3d env first
        cands.append(os.path.join(mf, "python.exe"))
    for exe in cands:
        if os.path.isfile(exe) and os.path.normcase(exe) != os.path.normcase(sys.executable):
            if _has_roadrunner(exe):
                return exe
    return None

def _bootstrap():
    try:
        import roadrunner  # noqa: F401
        return
    except ImportError:
        pass
    if os.environ.get("MONODI_RELAUNCHED") != "1":
        exe = _find_cc3d_python()
        if exe:
            print(f"[setup] roadrunner not in {sys.executable}\n"
                  f"[setup] re-launching under CompuCell3D's Python: {exe}", flush=True)
            env = dict(os.environ, MONODI_RELAUNCHED="1")
            sys.exit(subprocess.call([exe, "-u", os.path.abspath(__file__), *sys.argv[1:]],
                                     env=env))
    if _is_cc3d_python(sys.executable):
        sys.exit("[setup] This is a CompuCell3D Python but roadrunner is missing.\n"
                 "        Refusing to pip-install over CC3D's environment.\n"
                 "        Run with the python.exe inside ...\\miniforge3\\envs\\<name>\\ instead.")
    print(f"[setup] no CompuCell3D Python found; installing libroadrunner into "
          f"{sys.executable}", flush=True)
    subprocess.check_call([sys.executable, "-m", "pip", "install", "libroadrunner"])

def _ensure(module, pip_name):
    try:
        return importlib.import_module(module)
    except ImportError:
        if _is_cc3d_python(sys.executable):
            sys.exit(f"[setup] '{module}' missing from CompuCell3D's Python; "
                     f"not modifying CC3D's environment. Install it manually if intended.")
        subprocess.check_call([sys.executable, "-m", "pip", "install", pip_name])
        importlib.invalidate_caches()
        return importlib.import_module(module)

if sys.version_info < (3, 7):
    sys.exit(f"[setup] Python {sys.version.split()[0]} is too old; need 3.7+.")
_bootstrap()
_ensure("numpy", "numpy")
_ensure("scipy", "scipy")

import numpy as np, roadrunner
try:
    from scipy.stats import qmc              # needs scipy >= 1.7
except ImportError:
    sys.exit("[setup] scipy in this Python is too old for Latin Hypercube (needs >= 1.7).")
from scipy.stats import rankdata, t as t_dist

# --- SBML location -----------------------------------------------------------
# Resolved relative to THIS FILE, not the current working directory, so the
# script runs correctly from any folder. Falls back to common CC3D layouts.
_HERE = os.path.dirname(os.path.abspath(__file__))
_SBML_NAME = "Bilirubin_Metabolism_V2.xml"
_CANDIDATES = [
    os.path.join(_HERE, _SBML_NAME),
    os.path.join(_HERE, "Resources", _SBML_NAME),
    os.path.join(_HERE, "..", _SBML_NAME),
    os.path.join(_HERE, "..", "Resources", _SBML_NAME),
]
SBML = next((p for p in _CANDIDATES if os.path.isfile(p)), None)
if SBML is None:
    sys.exit(f"[setup] Could not find {_SBML_NAME}. Looked in:\n  "
             + "\n  ".join(os.path.normpath(p) for p in _CANDIDATES)
             + "\nCopy the XML next to this script or edit _CANDIDATES.")
SBML = os.path.normpath(SBML)

# --- mirrors of BilirubinLobuleSteppables.py constants ----------------------
MW          = 584.66      # g/mol
V_LIVER_L   = 1.4         # L
BRP_MG_DAY  = 263.0       # Berk 1969
BRP_UM_MIN  = BRP_MG_DAY / MW / V_LIVER_L * 1e3 / 1440.0   # 0.2231 uM/min
FU_ALBUMIN  = 0.0011      # Weisiger 2001 (workbook value)
GILBERT_F   = 0.30        # residual UGT1A1 fraction
FU_CB       = 0.007       # FuConjugated, mirror of steppable line 138

# Sinusoidal conjugate the hepatocyte SEES, per arm: (total CB uM, BMG % of CB).
# Read these from a converged CC3D run's diag file: serum_cb_mean and
# serum_bmg_pct (LOBULAR sinusoid - the correct compartment for reuptake,
# NOT systemic_CB_uM). (0, 0) reproduces the old open-loop harness.
CB_CLAMP = {"healthy": (0.0, 0.0), "gilbert": (0.0, 0.0)}

# --- swept parameters: (name, baseline, width, tier) ------------------------
# width w means the sample is drawn log-uniformly on [base/w, base*w].
SWEEP = [
    ("Vmax_MRP3",        18.5428,  5.0, "A"),
    ("Km_MRP3",           5.0,     5.0, "A"),
    ("Vmax_UGT_step2",   29.6188,  2.0, "I"),
    ("Km_UGT_step2",      2.7,     2.0, "I"),
    ("Vmax_MRP2",         0.9407,  2.0, "I"),   # BDG canalicular; competitor
    ("Km_MRP2",           0.9,     2.0, "I"),
    ("Vmax_MRP2_BMG",     1.4186,  2.0, "I"),   # BMG canalicular; competitor
    ("Km_MRP2_BMG",       0.7,     2.0, "I"),
    ("Vmax_Reuptake_BMG",18.848249,2.0, "I"),
    ("P_diff",           17.7994,  1.35,"M"),   # ~+/-1 SD, van de Steeg
]
# Kamisako 1999 measured only the MRP2 BMG:BDG Vmax RATIO (1.508) in one
# vesicle prep. --link-mrp2 preserves that ratio instead of sweeping it.
MRP2_RATIO = 1.4186 / 0.9407

TARGETS = {   # Fevery 1983, all-conjugates denominator (see validation notes)
    "healthy": (13.0, 20.0),
    "gilbert": (30.0, 48.0),
}

# ---------------------------------------------------------------------------
def load():
    r = roadrunner.RoadRunner(SBML)
    r.integrator.absolute_tolerance = 1e-12
    r.integrator.relative_tolerance = 1e-10
    r.integrator.setValue("stiff", True)
    return r

_CB_ACTIVE = (0.0, 0.0)

def configure(r, params, ugt_frac, plasma_total_uM):
    """Reset to initial state, apply a parameter set and clamp the boundaries."""
    r.resetToOrigin()
    for k, v in params.items():
        r[k] = v
    # Genotype scales BOTH conjugation steps (mirrors steppable line ~5033).
    r["Vmax_Conjugation"] = r["Vmax_Conjugation"] * ugt_frac
    r["Vmax_UGT_step2"]   = r["Vmax_UGT_step2"]   * ugt_frac
    # fu_Albumin is 1.0 in the XML: the albumin correction is applied here,
    # at the boundary, exactly as CC3D does it.
    r["Bilirubin_Plasma"] = plasma_total_uM * FU_ALBUMIN
    # Plasma conjugate clamped at the lobular serum level CC3D would supply
    # (steppable line ~3320: m[...] = loc_conc * FU_CB * SBML_PLASMA_VOL).
    cb_tot, bmg_pct = _CB_ACTIVE
    r["Bilirubin_Plasma_BMG"] = cb_tot * bmg_pct / 100.0 * FU_CB
    r["Bilirubin_Plasma_BDG"] = cb_tot * (1 - bmg_pct / 100.0) * FU_CB
    r["Atazanavir_Free"]      = 0.0

# ---------------------------------------------------------------------------
# Steady state + plasma solve (return EVERYTHING, including why a sample failed)
# ---------------------------------------------------------------------------
_PROBE = ("MRP2_Bile_BMG", "MRP2_Bile_Secretion", "UCB_Bile_Secretion",
          "MRP3_Sinusoidal_Efflux", "MRP3_Sinusoidal_Efflux_BDG",
          "Hepatic_Uptake_1B1", "Hepatic_Uptake_1B3", "Passive_Diffusion_UCB",
          "Conjugation_Step1_UGT1A1", "Conjugation_Step2_UGT1A1",
          "BMG_Reuptake", "BDG_Reuptake")

def to_steady_state(r, t_end=200000.0, n=4001, tol=2e-5):
    """Integrate to steady state. Returns (state_dict, fail_reason)."""
    rxn = list(r.model.getReactionIds())
    try:
        r.simulate(0, t_end, n)
    except Exception as e:
        return None, f"integrator:{type(e).__name__}"
    a = dict(zip(rxn, r.getReactionRates()))
    try:
        r.simulate(0, t_end * 0.25, 1001)            # extra quarter-span
    except Exception as e:
        return None, f"integrator_ext:{type(e).__name__}"
    b = dict(zip(rxn, r.getReactionRates()))
    # Convergence is judged on the NET clearance/branch-point fluxes only.
    # Fast binding/unbinding pairs (e.g. BDG_Ligandin_*) carry ~1000x larger
    # gross exchange fluxes that creep slowly without affecting net transport;
    # including them rejected ~75% of valid samples in testing.
    probe = [k for k in _PROBE if k in b]
    scale = max(abs(b[k]) for k in probe) + 1e-12
    drift = max(abs(b[k] - a[k]) for k in probe) / scale
    if not all(np.isfinite(v) for v in b.values()):
        return None, "nonfinite"
    out = {f"J_{k}": v for k, v in b.items()}          # every reaction flux
    for sid in r.model.getFloatingSpeciesIds():        # every species
        out[f"S_{sid}"] = r[sid]
    out["ss_drift_rel"] = drift
    if drift > tol:
        return out, f"not_steady(drift={drift:.2e})"
    return out, None

def net_hepatic_clearance(f):
    """Bile export + net sinusoidal efflux, uM/min per L liver. = BRP at SS."""
    bile = f["J_MRP2_Bile_BMG"] + f["J_MRP2_Bile_Secretion"] + f["J_UCB_Bile_Secretion"]
    mrp3 = (f["J_MRP3_Sinusoidal_Efflux"] + f["J_MRP3_Sinusoidal_Efflux_BDG"]
            - f["J_BMG_Reuptake"] - f["J_BDG_Reuptake"])
    return bile + mrp3

def solve_plasma(r, params, ugt_frac, lo=0.5, hi=3000.0, iters=45):
    """Bisect plasma total UCB so hepatic clearance balances production.
    Returns (plasma, flux_dict, info_dict)."""
    info = {"n_bisect": 0, "fail": None}
    def excess(p):
        configure(r, params, ugt_frac, p)
        f, why = to_steady_state(r)
        if why is not None:
            return None, why
        return (net_hepatic_clearance(f) - BRP_UM_MIN, f), None
    e_hi, why = excess(hi)
    if e_hi is None:
        info["fail"] = f"at_ceiling:{why}"; return None, None, info
    if e_hi[0] < 0:
        info["fail"] = f"cannot_clear_BRP_even_at_{hi}uM"; return None, None, info
    e_lo, why = excess(lo)
    if e_lo is None:
        info["fail"] = f"at_floor:{why}"; return None, None, info
    if e_lo[0] > 0:
        info["fail"] = f"overclears_at_{lo}uM"; return None, None, info
    flux, last_ex = None, None
    for i in range(iters):
        mid = np.sqrt(lo * hi)
        e, why = excess(mid)
        info["n_bisect"] = i + 1
        if e is None:
            info["fail"] = f"bisect:{why}"; return None, None, info
        if e[0] < 0: lo = mid
        else:        hi = mid
        flux, last_ex = e[1], e[0]
        if hi / lo < 1.0001:
            break
    info["clearance_residual"] = last_ex
    info["clearance_residual_rel"] = last_ex / BRP_UM_MIN
    return np.sqrt(lo * hi), flux, info

def bile_mono_pct(f):
    bmg, bdg = f["J_MRP2_Bile_BMG"], f["J_MRP2_Bile_Secretion"]
    return 100.0 * bmg / max(bmg + bdg, 1e-30)

def derived(f, p, ugt_frac):
    """Interpretable quantities built from the raw fluxes."""
    J = lambda k: f[f"J_{k}"]
    d = {}
    d["mono_pct"] = bile_mono_pct(f)
    bile_conj = J("MRP2_Bile_BMG") + J("MRP2_Bile_Secretion")
    bile_all  = bile_conj + J("UCB_Bile_Secretion")
    d["mono_pct_all_pigment"] = 100 * J("MRP2_Bile_BMG") / max(bile_all, 1e-30)
    d["ucb_bile_pct"]         = 100 * J("UCB_Bile_Secretion") / max(bile_all, 1e-30)
    d["bile_total_flux"]      = bile_all
    d["mrp3_total_flux"]      = J("MRP3_Sinusoidal_Efflux") + J("MRP3_Sinusoidal_Efflux_BDG")
    d["sinusoidal_export_pct"]= 100 * d["mrp3_total_flux"] / max(d["mrp3_total_flux"] + bile_all, 1e-30)
    # fate of each BMG molecule formed: onward to BDG, to bile, or to blood
    out_bmg = J("Conjugation_Step2_UGT1A1") + J("MRP2_Bile_BMG") + J("MRP3_Sinusoidal_Efflux")
    d["BMG_fate_UGT2_pct"] = 100 * J("Conjugation_Step2_UGT1A1") / max(out_bmg, 1e-30)
    d["BMG_fate_MRP2_pct"] = 100 * J("MRP2_Bile_BMG")            / max(out_bmg, 1e-30)
    d["BMG_fate_MRP3_pct"] = 100 * J("MRP3_Sinusoidal_Efflux")   / max(out_bmg, 1e-30)
    # uptake route split
    up = J("Hepatic_Uptake_1B1") + J("Hepatic_Uptake_1B3") + J("Passive_Diffusion_UCB")
    d["uptake_1B1_pct"]    = 100 * J("Hepatic_Uptake_1B1")    / max(up, 1e-30)
    d["uptake_1B3_pct"]    = 100 * J("Hepatic_Uptake_1B3")    / max(up, 1e-30)
    d["uptake_passive_pct"]= 100 * J("Passive_Diffusion_UCB") / max(up, 1e-30)
    # enzyme/transporter saturation (% of Vmax), using the sample's own Km
    bmg = f["S_BMG_Unbound"]; bdg = f["S_BDG"]
    d["sat_UGT2_pct"]     = 100 * bmg / (p["Km_UGT_step2"] + bmg)
    d["sat_MRP2_BMG_pct"] = 100 * bmg / (p["Km_MRP2_BMG"]  + bmg)
    d["sat_MRP2_BDG_pct"] = 100 * bdg / (p["Km_MRP2"]      + bdg)
    d["sat_MRP3_pct"]     = 100 * bmg / (p["Km_MRP3"]      + bmg)
    # the competition that sets mono/di, as first-order rate constants at SS
    d["k_UGT2_eff"]     = ugt_frac * p["Vmax_UGT_step2"] / (p["Km_UGT_step2"] + bmg)
    d["k_MRP2BMG_eff"]  = p["Vmax_MRP2_BMG"] / (p["Km_MRP2_BMG"] + bmg)
    d["k_ratio_MRP2_over_UGT2"] = d["k_MRP2BMG_eff"] / max(d["k_UGT2_eff"], 1e-30)
    d["conj_step1_flux"] = J("Conjugation_Step1_UGT1A1")
    return d

# ---------------------------------------------------------------------------
def build_design(n, seed, link_mrp2):
    names = [s[0] for s in SWEEP]
    if link_mrp2:
        names = [n_ for n_ in names if n_ != "Vmax_MRP2_BMG"]
    idx = {s[0]: s for s in SWEEP}
    lo = np.array([np.log10(idx[n_][1] / idx[n_][2]) for n_ in names])
    hi = np.array([np.log10(idx[n_][1] * idx[n_][2]) for n_ in names])
    u  = qmc.LatinHypercube(d=len(names), optimization="random-cd",
                            seed=seed).random(n)
    return names, 10 ** qmc.scale(u, lo, hi), u

def prcc(X, y):
    R  = np.column_stack([rankdata(c) for c in X.T])
    ry = rankdata(y)
    n, k = R.shape
    out = []
    for j in range(k):
        Z = np.column_stack([np.ones(n), np.delete(R, j, axis=1)])
        rx  = R[:, j] - Z @ np.linalg.lstsq(Z, R[:, j], rcond=None)[0]
        e_y = ry     - Z @ np.linalg.lstsq(Z, ry,       rcond=None)[0]
        if np.std(rx) == 0 or np.std(e_y) == 0:
            out.append((float("nan"), float("nan"))); continue
        rr  = np.corrcoef(rx, e_y)[0, 1]
        dof = n - 2 - (k - 1)
        ts  = rr * np.sqrt(dof / max(1 - rr**2, 1e-30))
        out.append((rr, 2 * t_dist.sf(abs(ts), dof)))
    return out

def run_arms(r, p):
    rec = {}
    ok = True
    global _CB_ACTIVE
    for arm, frac in (("healthy", 1.0), ("gilbert", GILBERT_F)):
        _CB_ACTIVE = CB_CLAMP[arm]
        rec[f"{arm}_cb_clamp_uM"]      = CB_CLAMP[arm][0]
        rec[f"{arm}_cb_clamp_bmg_pct"] = CB_CLAMP[arm][1]
        plasma, f, info = solve_plasma(r, p, frac)
        rec[f"{arm}_n_bisect"] = info["n_bisect"]
        rec[f"{arm}_fail"]     = info["fail"] or ""
        if f is None:
            ok = False; continue
        rec[f"{arm}_plasma_uM"]     = plasma
        rec[f"{arm}_plasma_free_uM"]= plasma * FU_ALBUMIN
        rec[f"{arm}_clear_resid_rel"] = info["clearance_residual_rel"]
        for k, v in derived(f, p, frac).items():
            rec[f"{arm}_{k}"] = v
        for k, v in f.items():
            rec[f"{arm}_{k}"] = v
    rec["converged"] = int(ok)
    if ok:
        rec["mono_shift"] = rec["gilbert_mono_pct"] - rec["healthy_mono_pct"]
        rec["mono_shift_ratio"] = rec["gilbert_mono_pct"] / max(rec["healthy_mono_pct"], 1e-30)
        rec["plasma_fold_gilbert"] = rec["gilbert_plasma_uM"] / rec["healthy_plasma_uM"]
    return rec

class Tee:
    def __init__(self, path): self.f = open(path, "w", encoding="utf-8"); self.o = sys.stdout
    def write(self, s): self.o.write(s); self.f.write(s); self.f.flush()
    def flush(self): self.o.flush(); self.f.flush()

def main():
    import hashlib, platform, datetime, scipy
    ap = argparse.ArgumentParser()
    ap.add_argument("-n", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20260918)
    ap.add_argument("--link-mrp2", action="store_true",
                    help="hold Vmax_MRP2_BMG/Vmax_MRP2 at Kamisako's 1.508")
    ap.add_argument("--fu", type=float, default=None,
                    help="override FuAlbumin (default 0.0011; steppable uses 0.0015)")
    ap.add_argument("--tag", default="", help="label added to the output folder name")
    ap.add_argument("--cb-healthy", default=None, metavar="CB_uM,BMG_pct",
                    help="lobular serum conjugate from a healthy CC3D run: "
                         "serum_cb_mean,serum_bmg_pct  e.g. 0.35,22")
    ap.add_argument("--cb-gilbert", default=None, metavar="CB_uM,BMG_pct",
                    help="same, from a Gilbert's CC3D run")
    a = ap.parse_args()
    for arm, val in (("healthy", a.cb_healthy), ("gilbert", a.cb_gilbert)):
        if val:
            t, pct = (float(x) for x in val.split(","))
            if not (t >= 0 and 0 <= pct <= 100):
                sys.exit(f"--cb-{arm}: need CB_uM>=0 and 0<=BMG_pct<=100")
            CB_CLAMP[arm] = (t, pct)
    closed = any(v[0] > 0 for v in CB_CLAMP.values())
    if closed:
        tag_cb = "_cbclamp"
    else:
        tag_cb = ""

    global FU_ALBUMIN
    if a.fu is not None:
        FU_ALBUMIN = a.fu

    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    tag = ("_" + a.tag) if a.tag else ""
    tag += "_linkMRP2" if a.link_mrp2 else ""
    tag += tag_cb
    outdir = os.path.join(_HERE, f"monodi_results_{stamp}{tag}")
    os.makedirs(outdir, exist_ok=True)
    sys.stdout = Tee(os.path.join(outdir, "log.txt"))

    names, design, unit = build_design(a.n, a.seed, a.link_mrp2)
    r = load()
    sbml_bytes = open(SBML, "rb").read()
    print(f"Python: {sys.executable}\nSBML: {SBML}\nOutput: {outdir}")
    print(f"Conjugate clamp: healthy {CB_CLAMP['healthy']}  gilbert {CB_CLAMP['gilbert']}"
          f"  {'(OPEN LOOP)' if not closed else ''}")
    print(f"BRP = {BRP_UM_MIN:.4f} uM/min | FU_ALBUMIN = {FU_ALBUMIN} | "
          f"{a.n} samples | {len(names)} params")
    print(f"params: {', '.join(names)}\n")

    # ---- run_info.json: everything needed to reproduce / audit ------------
    info = {
        "timestamp": stamp, "argv": sys.argv, "seed": a.seed, "n": a.n,
        "link_mrp2": a.link_mrp2, "mrp2_ratio_if_linked": MRP2_RATIO,
        "python": sys.version, "executable": sys.executable,
        "platform": platform.platform(),
        "roadrunner": roadrunner.__version__, "numpy": np.__version__,
        "scipy": scipy.__version__,
        "sbml_path": SBML, "sbml_sha256": hashlib.sha256(sbml_bytes).hexdigest(),
        "constants": {"BRP_mg_day": BRP_MG_DAY, "BRP_uM_min": BRP_UM_MIN,
                      "V_liver_L": V_LIVER_L, "MW": MW, "FU_ALBUMIN": FU_ALBUMIN,
                      "GILBERT_F": GILBERT_F},
        "targets": TARGETS,
        "sweep": [{"name": s[0], "baseline": s[1], "fold": s[2], "tier": s[3],
                   "lo": s[1]/s[2], "hi": s[1]*s[2], "swept": s[0] in names,
                   "sampling": "log-uniform"} for s in SWEEP],
        "integrator": {"abs_tol": 1e-12, "rel_tol": 1e-10, "t_end_min": 200000,
                       "ss_drift_tol": 2e-5, "bisection": "geometric, 0.5-3000 uM"},
        "cb_clamp": {k: {"total_uM": v[0], "bmg_pct": v[1]} for k, v in CB_CLAMP.items()},
        "FU_CB": FU_CB,
        "loop_mode": ("semi-closed: plasma conjugate clamped at CC3D lobular serum level"
                      if closed else "open: plasma BMG/BDG = 0, reuptake inactive"),
        "sbml_global_parameters": {pid: r[pid] for pid in r.model.getGlobalParameterIds()},
        "sbml_reactions": list(r.model.getReactionIds()),
        "sbml_species": list(r.model.getFloatingSpeciesIds()),
    }
    with open(os.path.join(outdir, "run_info.json"), "w") as fh:
        json.dump(info, fh, indent=2, default=str)

    # ---- baseline (unperturbed) reference ---------------------------------
    base_p = {s[0]: s[1] for s in SWEEP}
    base = run_arms(r, base_p)
    with open(os.path.join(outdir, "baseline.json"), "w") as fh:
        json.dump(base, fh, indent=2, default=float)
    if base["converged"]:
        print(f"BASELINE  healthy plasma {base['healthy_plasma_uM']:.3f} uM, "
              f"mono {base['healthy_mono_pct']:.2f}% | Gilbert plasma "
              f"{base['gilbert_plasma_uM']:.3f} uM, mono {base['gilbert_mono_pct']:.2f}%\n")
    else:
        print(f"BASELINE FAILED: {base.get('healthy_fail')} {base.get('gilbert_fail')}\n")

    # ---- sweep -------------------------------------------------------------
    rows = []
    for i, vec in enumerate(design):
        p = dict(base_p); p.update(dict(zip(names, vec)))
        if a.link_mrp2:
            p["Vmax_MRP2_BMG"] = p["Vmax_MRP2"] * MRP2_RATIO
        rec = {"run_id": i}
        for k in sorted(p):
            rec[k] = p[k]
            rec[f"fold_{k}"] = p[k] / base_p[k]          # multiple of baseline
        for j, n_ in enumerate(names):
            rec[f"lhs_u_{n_}"] = unit[i, j]               # raw [0,1] LHS coordinate
        rec["ratio_MRP2BMG_over_MRP2BDG"] = p["Vmax_MRP2_BMG"] / p["Vmax_MRP2"]
        rec.update(run_arms(r, p))
        h = rec.get("healthy_mono_pct"); g = rec.get("gilbert_mono_pct")
        hp = rec.get("healthy_plasma_uM")
        rec["hit_healthy"] = int(h is not None and TARGETS["healthy"][0] <= h <= TARGETS["healthy"][1])
        rec["hit_gilbert"] = int(g is not None and TARGETS["gilbert"][0] <= g <= TARGETS["gilbert"][1])
        rec["hit_plasma"]  = int(hp is not None and 5.1 <= hp <= 8.5)
        rec["hit_joint"]   = rec["hit_healthy"] * rec["hit_gilbert"] * rec["hit_plasma"]
        rows.append(rec)
        if (i + 1) % 20 == 0:
            print(f"  {i+1}/{a.n} done")

    cols = []
    for row in rows:
        for k in row:
            if k not in cols: cols.append(k)
    with open(os.path.join(outdir, "samples.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)

    # ---- analysis ----------------------------------------------------------
    good = [r_ for r_ in rows if r_["converged"]]
    fails = {}
    for r_ in rows:
        if not r_["converged"]:
            key = r_.get("healthy_fail") or r_.get("gilbert_fail") or "unknown"
            key = key.split("(")[0]
            fails[key] = fails.get(key, 0) + 1
    print(f"\n{len(good)}/{len(rows)} samples converged")
    for k, v in sorted(fails.items(), key=lambda x: -x[1]):
        print(f"   fail: {k}  x{v}")
    print()
    summary = {"n_total": len(rows), "n_converged": len(good), "failures": fails,
               "baseline": {k: base.get(k) for k in
                            ("healthy_plasma_uM", "healthy_mono_pct",
                             "gilbert_plasma_uM", "gilbert_mono_pct", "mono_shift")}}
    if not good:
        print("No converged samples - widen bounds or check the SBML.")
        json.dump(summary, open(os.path.join(outdir, "summary.json"), "w"), indent=2)
        return

    X = np.array([[g[n_] for n_ in names] for g in good])
    outputs = ["healthy_mono_pct", "gilbert_mono_pct", "mono_shift",
               "healthy_plasma_uM", "gilbert_plasma_uM", "plasma_fold_gilbert",
               "healthy_BMG_fate_MRP3_pct", "healthy_sinusoidal_export_pct",
               "healthy_k_ratio_MRP2_over_UGT2"]
    prcc_rows, stats = [], {}
    for out in outputs:
        y = np.array([g[out] for g in good])
        stats[out] = {"min": float(y.min()), "p05": float(np.percentile(y, 5)),
                      "median": float(np.median(y)), "p95": float(np.percentile(y, 95)),
                      "max": float(y.max())}
        for n_, (rr, pv) in zip(names, prcc(X, y)):
            prcc_rows.append({"output": out, "parameter": n_, "prcc": rr, "p_value": pv})
    with open(os.path.join(outdir, "prcc.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["output", "parameter", "prcc", "p_value"])
        w.writeheader(); w.writerows(prcc_rows)

    for arm in ("healthy", "gilbert"):
        y = np.array([g[f"{arm}_mono_pct"] for g in good])
        lo_t, hi_t = TARGETS[arm]
        hit = int(np.sum((y >= lo_t) & (y <= hi_t)))
        print(f"== {arm}: bile mono% (target {lo_t}-{hi_t}) ==")
        print(f"   range {y.min():.2f} - {y.max():.2f} | median {np.median(y):.2f} | in target: {hit}/{len(y)}")
        for row in [x for x in prcc_rows if x["output"] == f"{arm}_mono_pct"]:
            star = "*" if row["p_value"] < 0.05 else " "
            print(f"     {star} {row['parameter']:20s} PRCC={row['prcc']:+.3f}  p={row['p_value']:.2g}")
        print()

    joint = [g for g in good if g["hit_joint"]]
    print(f"== JOINT feasibility (both arms + healthy plasma 5.1-8.5 uM) ==")
    print(f"   {len(joint)}/{len(good)} samples satisfy every constraint")
    feas = {}
    if joint:
        print("   feasible ranges (baseline in brackets):")
        for n_ in names:
            col = np.array([g[n_] for g in joint])
            feas[n_] = {"min": float(col.min()), "median": float(np.median(col)),
                        "max": float(col.max()), "baseline": base_p[n_]}
            print(f"     {n_:20s} {col.min():9.3f} - {col.max():9.3f}   [{base_p[n_]:.3f}]")
        rat = np.array([g["ratio_MRP2BMG_over_MRP2BDG"] for g in joint])
        print(f"   MRP2 BMG:BDG Vmax ratio in feasible set: median {np.median(rat):.3f} "
              f"(Kamisako 1.508)")
    print()
    shift = np.array([g["mono_shift"] for g in good])
    print(f"== mono% shift healthy->Gilbert == range {shift.min():+.2f} - {shift.max():+.2f}"
          f" | positive in {int(np.sum(shift > 0))}/{len(shift)}")

    summary.update({"output_stats": stats, "n_joint_feasible": len(joint),
                    "joint_feasible_ranges": feas,
                    "hits": {"healthy": int(sum(g["hit_healthy"] for g in good)),
                             "gilbert": int(sum(g["hit_gilbert"] for g in good))}})
    with open(os.path.join(outdir, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2, default=float)
    print(f"\nAll outputs in: {outdir}")
    print("  samples.csv  run_info.json  baseline.json  prcc.csv  summary.json  log.txt")

if __name__ == "__main__":
    main()
