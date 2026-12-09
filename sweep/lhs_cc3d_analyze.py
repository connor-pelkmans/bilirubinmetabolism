"""
Step 3 - score the sweep and compute sensitivities.

  python lhs_cc3d_analyze.py                 # everything run so far (all batches)
  python lhs_cc3d_analyze.py --batches 1     # batch 1 only (stop-rule check)
  python lhs_cc3d_analyze.py --pilot-only    # pilot report only

Writes (next to this file):
  cc3d_lhs_results.csv     one row per design sample: values, scores, status
  cc3d_lhs_prcc.csv        output x parameter: PRCC, p, BH q, bootstrap 95% CI,
                           dummy threshold, influential, classification stability,
                           PRCC from the last-window score (robustness)
  cc3d_lhs_pilot.csv       pilot: 10,000-MCS projection vs long run, per output
  cc3d_lhs_replicates.csv  seed-replicate noise floor per output
  cc3d_lhs_priors.csv      prior table for the supplement
  cc3d_lhs_summary.json    short summary (older Studio versions read this)
  cc3d_lhs_plan.json       everything the Studio "Sweep plan" page shows
  analysis_log.txt         this script's printout

SWEEP-PLAN (2026-11) - what is computed, all fixed in lhs_config.py beforehand:
  * Every run is scored on its first STEPS MCS (pilot runs are cut there too, so
    they count as ordinary samples). Score = steady state projected from the last
    three AVG_ROWS-row windows (bounded exponential fit; see project()); the plain
    last-window mean is reported alongside and its PRCCs compared.
  * PRCC per arm from that arm's valid runs. p-values from the t statistic,
    Benjamini-Hochberg q over every real output x parameter test, 95% bootstrap
    intervals (BOOTSTRAP_N resamples), and a per-output threshold = the
    DUMMY_PCTL-th percentile of the dummy's bootstrap |PRCC|. Influential =
    q < FDR_Q and |PRCC| above that threshold.
  * Stop rule (after batch 1), for every scored and zonal output: every
    parameter keeps its classification (-, 0, +) in >= STOP_CLASS_STABLE_FRAC of
    bootstrap resamples, and every |PRCC| >= STOP_PRCC_MIN has a 95% interval
    half-width <= STOP_CI_HALFWIDTH.
"""
import os as _os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    _os.environ.setdefault(_v, "1")   # tiny matrices: many BLAS threads only slow them down
import argparse, csv, datetime, hashlib, json, os, sys
import numpy as np
from scipy.stats import rankdata, t as t_dist
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lhs_config as C
if os.environ.get("LHS_RUNS_ROOT"):
    C.RUNS_ROOT = os.environ["LHS_RUNS_ROOT"]
import lhs_cc3d_run as R
import lhs_sampling as S

HERE = os.path.dirname(os.path.abspath(__file__))
INF = float("inf")


def cfg(name, default):
    return getattr(C, name, default)


def _META():
    return json.load(open(os.path.join(HERE, "lhs_design_info.json")))["priors"]


class Tee:
    def __init__(s, p): s.f = open(p, "w", encoding="utf-8"); s.o = sys.stdout
    def write(s, t): s.o.write(t); s.f.write(t); s.f.flush()
    def flush(s): s.o.flush(); s.f.flush()


def fnum(v):
    """JSON-safe float (NaN/inf -> None)."""
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return v if np.isfinite(v) else None


# --- reading runs ---------------------------------------------------------------
def load_diag(path):
    """bilirubin_diag.csv -> {column: float array} (NaN where not a number)."""
    try:
        with open(path, newline="") as fh:
            rows = list(csv.DictReader(fh))
    except OSError:
        return None
    if not rows:
        return None
    out = {}
    for k in rows[0]:
        a = np.full(len(rows), np.nan)
        for i, r in enumerate(rows):
            try:
                a[i] = float(r[k])
            except (TypeError, ValueError):
                pass
        out[k] = a
    return out if "MCS" in out else None


def truncate(d, steps):
    """Rows a run of `steps` MCS would have written: CC3D runs MCS 0..steps-1, so a
    long run cut here is row-for-row identical to a short run of that length."""
    keep = d["MCS"] < steps - 1e-9
    return {k: v[keep] for k, v in d.items()}


def n_rows(d):
    return len(d["MCS"])


def tail_mean(d, n):
    out = {}
    for k, a in d.items():
        t = a[-n:]
        t = t[np.isfinite(t)]
        if len(t):
            out[k] = float(np.mean(t))
    return out


def project(a, n, t=None, tau_range=None):
    """(projected steady state, last-window mean, % still to move).

    Fits y = SS + A*exp(-(t - t_end)/tau) by least squares to the last three
    n-row windows, with tau limited to the arm's slow-mode range (TAU_RANGE in
    lhs_config.py: 0.5-2x the measured plasma/reservoir time constant). If the
    exponential term is not distinguishable from noise (|A| < 2 SE), the score
    is the last-window mean and the remaining move is taken as 2 SE.
    A free three-window geometric extrapolation was tried first and rejected
    because it amplifies row-to-row noise when the ratio of successive changes
    is close to 1 (slow modes, tau >> window).
    """
    a = np.asarray(a, float)
    if len(a) == 0:
        return float("nan"), float("nan"), INF
    last = float(np.nanmean(a[-n:]))
    if len(a) < 3 * n:
        return last, last, INF
    y = a[-3 * n:]
    tt = (np.asarray(t, float)[-3 * n:] if t is not None
          else np.arange(3 * n, dtype=float))
    ok = np.isfinite(y) & np.isfinite(tt)
    y, tt = y[ok], tt[ok]
    if len(y) < max(6, 2 * n):
        return last, last, INF
    scale = max(abs(last), 1e-12)
    if np.ptp(y) <= 1e-12 * scale:
        return last, last, 0.0
    t_end = tt.max()
    lo, hi = tau_range or (1000.0, 200000.0)
    taus = np.geomspace(lo, hi, 160)
    E = np.exp(-(tt[:, None] - t_end) / taus[None, :])          # rows x taus
    m = float(len(y))
    ybar = float(np.mean(y))
    y = y - ybar                     # centred: avoids cancellation in the SSE
    Se, See = E.sum(0), (E * E).sum(0)
    Sy, Sey, Syy = y.sum(), (E * y[:, None]).sum(0), float((y * y).sum())
    det = m * See - Se * Se
    good = det > 1e-12 * m * See
    if not np.any(good):
        return last, last, INF
    A_all = np.where(good, (m * Sey - Se * Sy) / np.where(good, det, 1), 0.0)
    ss_all = (Sy - A_all * Se) / m
    sse_all = np.where(good, Syy - ss_all * Sy - A_all * Sey, np.inf)
    k = int(np.argmin(sse_all))
    ss, A = float(ss_all[k]) + ybar, float(A_all[k])
    s2 = max(float(sse_all[k]), 0.0) / max(len(y) - 3, 1)
    se_A = float(np.sqrt(s2 * m / det[k]))
    if not np.isfinite(ss) or abs(A) < 2 * se_A:
        rem = 2 * se_A if np.isfinite(se_A) else INF
        return last, last, 100.0 * rem / scale
    return float(ss), last, 100.0 * abs(A) / scale


_MSHA = {}
def _model_sha():
    """Hash of the current model code; None if the project folder is unreachable
    (then the check is skipped rather than marking everything stale)."""
    if "v" not in _MSHA:
        try:
            _MSHA["v"] = R.model_sha()
        except OSError:
            _MSHA["v"] = None
    return _MSHA["v"]

def run_info(run_dir):
    try:
        with open(os.path.join(run_dir, "run_info.json")) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def valid(acc, nrows, need=None):
    need = C.VALIDITY["require_rows"] if need is None else need
    if nrows < need:
        return f"only {nrows} rows"
    if acc.get("n_bad_reactions", 0) > C.VALIDITY["max_bad_reactions"]:
        return f"n_bad_reactions={acc['n_bad_reactions']:.0f}"
    lim = C.VALIDITY["max_abs_balance_pct"]
    for k in ("ucb_balance_pct", "cb_balance_pct", "hep_cb_balance_pct"):
        if k in acc and abs(acc[k]) > lim:
            return f"{k}={acc[k]:.2f}% (>{lim}%)"
    # AMENDMENT 5: net-normalised closure. The checks above divide the ledger
    # residual by gross throughput; rec_closure divides the net clearance budget
    # by bilirubin production, so it catches a run whose futile cycle is large
    # enough to mask the residual. See VALIDITY in lhs_config.py.
    rc_lim = C.VALIDITY.get("min_rec_closure")
    if rc_lim is not None and "rec_closure" in acc:
        rc = acc["rec_closure"]
        if np.isfinite(rc) and rc < rc_lim:
            return f"rec_closure={rc:.3f} (<{rc_lim})"
    return None


def scored_cols(arm):
    return [t[1] for t in C.TARGETS if t[0] == arm]


def evaluate(rid, arm, row, cols_wanted, score_steps, tag=""):
    """Score one run on its first score_steps MCS. Returns a dict."""
    pre = f"_{tag}_" if tag else ""
    run_dir = os.path.join(C.RUNS_ROOT, f"{pre}{arm}_{rid:04d}")
    ev = {"dir": run_dir, "status": "missing", "kind": "missing"}
    f = os.path.join(run_dir, "bilirubin_diag.csv")
    if not os.path.isfile(f):
        failed = [x for x in _listdir(C.RUNS_ROOT)
                  if x.startswith(f"{pre}{arm}_{rid:04d}_FAILED_")]
        if failed:
            ev.update(status=f"failed ({len(failed)}x), not yet rerun", kind="failed")
        return ev
    info = run_info(run_dir)
    if info is None:
        ev.update(status="no run_info.json (older run script)", kind="incomplete")
        return ev
    if not info.get("complete"):
        kind = "timeout" if info.get("rc") == "timeout" else "incomplete"
        ev.update(status=f"{kind}: reached MCS {info.get('last_mcs')} of {info.get('steps')}",
                  kind=kind)
        return ev
    want = R.row_steps(row, arm)
    if want and info.get("steps") is not None and int(info["steps"]) != int(want):
        ev.update(status=f"run length {info['steps']} MCS, design now wants {want}"
                         " (rerun needed)", kind="stale")
        return ev
    cur = _model_sha()
    if cur and info.get("model_sha") != cur:
        ev.update(status=f"ran older model code ({info.get('model_sha') or 'unstamped'},"
                         f" now {cur}) (rerun needed)", kind="stale")
        return ev
    seed = R.row_seed(row)
    if "cpm_seed" in info and info.get("cpm_seed") != seed:
        ev.update(status=f"CPM seed {info.get('cpm_seed')}, design wants {seed}"
                         " (rerun needed)", kind="stale")
        return ev
    d = load_diag(f)
    if d is None:
        ev.update(status="empty diag file", kind="invalid")
        return ev
    full_last = float(np.nanmax(d["MCS"]))
    if score_steps:
        d = truncate(d, score_steps)
        fd = float(info.get("freq_diag") or 200)
        if n_rows(d) == 0 or np.nanmax(d["MCS"]) < score_steps - fd:
            ev.update(status=f"diag ends at MCS {full_last:.0f}, scoring needs {score_steps}",
                      kind="incomplete")
            return ev
    acc = tail_mean(d, C.AVG_ROWS)
    fd = float(info.get("freq_diag") or 200)
    run_len = score_steps or int(info.get("steps") or 0)
    need = min(C.VALIDITY["require_rows"], int((run_len - 1) // fd)) if run_len else None
    why = valid(acc, n_rows(d), need)
    ev.update(info=info, n_rows=n_rows(d), last_mcs=full_last, acc=acc)
    vals, proj, last, drift = {}, {}, {}, {}
    for c in cols_wanted:
        if c not in d:
            continue
        p, l, dr = project(d[c], C.AVG_ROWS, d["MCS"], cfg("TAU_RANGE", {}).get(arm))
        vals[c] = p if SCORE_USED[0] == "projected" else l
        proj[c], last[c], drift[c] = p, l, dr
    ev.update(vals=vals, proj=proj, last=last, drift=drift)
    sc = [drift[c] for c in scored_cols(arm) if c in drift]
    ev["max_drift"] = max(sc) if sc else 0.0
    ev["settled"] = ev["max_drift"] <= C.SETTLE_MAX_DRIFT_PCT
    if why:
        ev.update(status=why, kind="invalid")
    else:
        ev.update(status="ok", kind="ok")
    return ev


SCORE_USED = ["projected"]     # set in main(): SCORE, or the pilot's choice if "auto"


def _listdir(p):
    try:
        return os.listdir(p)
    except OSError:
        return []


# --- statistics -------------------------------------------------------------------
def prcc_ranked(RX, ry):
    """PRCC of each column of RX (already ranked) with ry (ranked), from the inverse
    correlation matrix: identical to correlating the residuals of linear
    regressions (with intercept) of x_j and y on the other ranked inputs."""
    M = np.column_stack([RX, ry])
    sd = M.std(axis=0)
    k = RX.shape[1]
    if np.any(sd == 0):
        out = np.full(k, np.nan)
        ok = sd[:k] > 0
        if sd[k] == 0 or ok.sum() == 0:
            return out
        out[ok] = prcc_ranked(RX[:, ok], ry)
        return out
    Cm = S.corr(M)
    P, piv = S.gj_inv(Cm)
    if P is None or piv < 1e-9:
        return _prcc_resid(RX, ry)       # (near-)exact dependence: inverse unreliable
    den = np.sqrt(np.abs(P[:k, :k].diagonal() * P[k, k]))
    r = -P[:k, k] / np.where(den > 0, den, np.nan)
    return np.clip(r, -1.0, 1.0)


def _prcc_resid(RX, ry):
    """PRCC by residual regression (slow path, numerically safe)."""
    n, k = RX.shape
    out = np.full(k, np.nan)
    for j in range(k):
        Z = np.column_stack([np.ones(n), np.delete(RX, j, axis=1)])
        rx = S.lsq_resid(Z, RX[:, j])
        ey = S.lsq_resid(Z, ry)
        sx, sy = np.sqrt((rx * rx).sum()), np.sqrt((ey * ey).sum())
        if sx > 1e-9 * np.sqrt(n) and sy > 1e-9 * np.sqrt(n):
            out[j] = float(np.clip((rx * ey).sum() / (sx * sy), -1, 1))
        elif sx > 1e-9 * np.sqrt(n):
            out[j] = 0.0                  # y fully explained by the others
    return out


def pvals(r, n, k):
    dof = n - 2 - (k - 1)
    if dof <= 0:
        return np.full_like(r, np.nan)
    ts = r * np.sqrt(dof / np.maximum(1 - r * r, 1e-30))
    return 2 * t_dist.sf(np.abs(ts), dof)


def bh(p):
    """Benjamini-Hochberg q-values and the largest p-value that passes at FDR_Q."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q, 0.0
    ps = p[ok]
    order = np.argsort(ps)
    ranked = ps[order] * m / np.arange(1, m + 1)
    qs = np.minimum.accumulate(ranked[::-1])[::-1]
    qq = np.empty(m); qq[order] = np.minimum(qs, 1.0)
    q[ok] = qq
    passing = ps[order][ps[order] <= np.arange(1, m + 1) / m * cfg("FDR_Q", 0.05)]
    return q, float(passing.max()) if len(passing) else 0.0


def _r2(X, y):
    """R^2 of an OLS fit of y on X (X includes the intercept column)."""
    res = S.lsq_resid(X, y)
    ss = float(((y - y.mean()) ** 2).sum())
    return 1.0 - float((res * res).sum()) / ss if ss > 0 else float("nan")


def _pcorr(a, y, Z):
    """Partial correlation of a and y given the columns of Z (intercept added)."""
    Z = np.column_stack([np.ones(len(a))] + ([Z] if Z.size else []))
    ra, ry = S.lsq_resid(Z, a), S.lsq_resid(Z, y)
    den = np.sqrt((ra * ra).sum() * (ry * ry).sum())
    return float((ra * ry).sum() / den) if den > 0 else float("nan")


def interactions(X, y, names, real_idx, r, top_k=5):
    """POST-HOC (not pre-registered) interaction checks for one output, on ranks.
    1. Interaction regression: rank(y) on the ranks of ALL parameters (main effects),
       then adding the pairwise products of the top_k parameters' centred ranks.
       Reports the gain in R^2, its F-test p-value, and the single pair that adds most.
    2. Split-sample PRCC: for each ordered pair (a, b) of top parameters, a's partial
       rank correlation with y (controlling for the other top parameters) in the runs
       with b below its median vs above. A large, significant difference means a's
       effect depends on b, i.e. an interaction PRCC cannot represent."""
    n = len(y)
    R = rankdata(X, axis=0); ry = rankdata(y)
    top = [j for j in sorted(real_idx, key=lambda j: -abs(r[j]) if np.isfinite(r[j]) else 0)
           ][:top_k]
    Rc = (R - R.mean(0)) / R.std(0)
    base = np.column_stack([np.ones(n), Rc])
    pairs = [(a, b) for i, a in enumerate(top) for b in top[i + 1:]]
    prods = np.column_stack([Rc[:, a] * Rc[:, b] for a, b in pairs]) if pairs else np.empty((n, 0))
    r2_main = _r2(base, ry)
    out = {"top": [names[j] for j in top], "n": n, "r2_main": r2_main}
    p_full = base.shape[1] + prods.shape[1]
    if pairs and n > p_full + 2:
        r2_full = _r2(np.column_stack([base, prods]), ry)
        q, df2 = prods.shape[1], n - p_full
        F = ((r2_full - r2_main) / q) / max((1 - r2_full) / df2, 1e-30)
        from scipy.stats import f as f_dist
        out.update(r2_full=r2_full, delta_r2=r2_full - r2_main, F=F,
                   p_value=float(f_dist.sf(F, q, df2)))
        best = max(((_r2(np.column_stack([base, prods[:, k:k + 1]]), ry) - r2_main, k)
                    for k in range(len(pairs))), default=None)
        if best:
            out["top_pair"] = f"{names[pairs[best[1]][0]]} x {names[pairs[best[1]][1]]}"
            out["top_pair_delta_r2"] = best[0]
    splits = []
    for a in top:
        for b in top:
            if a == b:
                continue
            others = [c for c in top if c not in (a,)]
            lo = R[:, b] <= np.median(R[:, b]); hi = ~lo
            res = []
            for m in (lo, hi):
                Z = R[m][:, [c for c in others]]
                res.append((_pcorr(R[m, a], ry[m], Z - Z.mean(0)), int(m.sum())))
            (p_lo, n_lo), (p_hi, n_hi) = res
            if not (np.isfinite(p_lo) and np.isfinite(p_hi)):
                continue
            c = len(others)
            se = np.sqrt(1.0 / max(n_lo - 3 - c, 1) + 1.0 / max(n_hi - 3 - c, 1))
            z = (np.arctanh(np.clip(p_hi, -0.999999, 0.999999))
                 - np.arctanh(np.clip(p_lo, -0.999999, 0.999999))) / se
            from scipy.stats import norm as _norm
            pz = float(2 * _norm.sf(abs(z)))
            splits.append({"param": names[a], "by": names[b], "prcc_low": p_lo,
                           "prcc_high": p_hi, "diff": p_hi - p_lo, "p_value": pz,
                           "flag": False})
    # Bonferroni over this output's ordered pairs (20 for top 5), so chance flags stay rare
    m = max(len(splits), 1)
    for x in splits:
        x["p_adj"] = min(1.0, x["p_value"] * m)
        x["flag"] = bool(abs(x["diff"]) >= INTER_DIFF and x["p_adj"] < INTER_P)
    out["splits"] = splits
    out["flagged_splits"] = [x for x in splits if x["flag"]]
    out["flag"] = bool(out["flagged_splits"] or
                       (out.get("delta_r2", 0) >= INTER_DR2 and out.get("p_value", 1) < INTER_P))
    return out


INTER_DR2 = 0.05     # post-hoc flags: R^2 gain from all top-5 pairwise products
INTER_DIFF = 0.30    # split-sample PRCC difference
INTER_P = 0.05      # after Bonferroni within the output (split test) / F-test p


def monotone(x, y, sign, bins=5):
    """Binned medians of y over x-quantile bins; True if they move with the PRCC
    sign with at most one reversal."""
    if len(x) < 2 * bins:
        return None
    edges = np.quantile(x, np.linspace(0, 1, bins + 1))
    idx = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, bins - 1)
    med = [np.median(y[idx == b]) for b in range(bins) if np.any(idx == b)]
    steps = np.sign(np.diff(med)) * (1 if sign >= 0 else -1)
    return bool(np.sum(steps < 0) <= 1)


def pctl(a, q):
    a = np.asarray([v for v in a if v is not None and np.isfinite(v)], float)
    return float(np.percentile(a, q)) if len(a) else None


# --- main -------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--batches", default=None,
                    help="comma list of design batches to analyse (default: all)")
    ap.add_argument("--pilot-only", action="store_true")
    ap.add_argument("--no-bootstrap", action="store_true", help="quick look only")
    a = ap.parse_args(argv)
    sys.stdout = Tee(os.path.join(HERE, "analysis_log.txt"))
    t_start = datetime.datetime.now()
    print(f"analysis {t_start:%Y-%m-%d %H:%M}   runs: {C.RUNS_ROOT}")

    with open(os.path.join(HERE, "lhs_design.csv")) as fh:
        design = {int(r["run_id"]): r for r in csv.DictReader(fh)}
    first = next(iter(design.values()))
    meta = _META()
    names = [n for n in meta if n in first]
    dummy = cfg("DUMMY_PARAMETER", None)
    if dummy not in names:
        dummy = None
    real = [n for n in names if n != dummy]
    arms = list(C.ARMS_TO_RUN)
    zonal = [z for z in cfg("ZONAL_OUTPUTS", []) ]
    cols_wanted = sorted({t[1] for t in C.TARGETS} | set(C.DIAGNOSTIC_ONLY) | set(zonal))
    steps = int(cfg("STEPS", 0)) or None
    has_role = "role" in first

    def role(r): return (r.get("role") or "lhs") if has_role else "lhs"
    def is_pilot(r): return str(r.get("pilot", "0")).strip() in ("1", "1.0", "True", "true")
    def batch(r):
        try: return int(float(r.get("batch") or 1))
        except ValueError: return 1

    all_lhs = {rid: r for rid, r in design.items() if role(r) == "lhs"}
    batches_present = sorted({batch(r) for r in all_lhs.values()})
    if a.batches:
        sel = {int(x) for x in a.batches.split(",") if x.strip()}
        lhs = {rid: r for rid, r in all_lhs.items() if batch(r) in sel}
    else:
        sel = set(batches_present)
        lhs = all_lhs
    reps = {rid: r for rid, r in design.items() if role(r) == "replicate"}
    plan = {"generated": t_start.isoformat(timespec="seconds"),
            "runs_root": C.RUNS_ROOT, "batches": sorted(sel),
            "batches_in_design": batches_present, "steps": steps,
            "arms": arms}

    # ---------------- pilot ----------------
    pilot_rows, pilot = [], {"expected": 0, "done": 0, "per_arm": {}}
    p_steps = cfg("PILOT_STEPS", {})
    longer = int(cfg("PILOT_LONGER_STEPS", 15000))
    for arm in arms:
        ids = sorted(rid for rid, r in all_lhs.items() if is_pilot(r))
        pa = {"ids": ids, "done": [], "pending": []}
        pilot["expected"] += len(ids)
        for rid in ids:
            row = design[rid]
            ev_full = evaluate(rid, arm, row, cols_wanted, None)
            if ev_full["kind"] != "ok":
                pa["pending"].append({"run_id": rid, "status": ev_full["status"]})
                continue
            ev_s = evaluate(rid, arm, row, cols_wanted, steps)
            ev_l = evaluate(rid, arm, row, cols_wanted, longer) if longer else None
            if ev_s["kind"] != "ok":
                pa["pending"].append({"run_id": rid, "status": "short: " + ev_s["status"]})
                continue
            pa["done"].append(rid); pilot["done"] += 1
            for c in scored_cols(arm) + [z for z in zonal if z not in scored_cols(arm)]:
                if c not in ev_full.get("proj", {}) or c not in ev_s.get("proj", {}):
                    continue
                ref = ev_full["proj"][c]
                sc = max(abs(ref), 1e-12)
                lok = ev_l is not None and ev_l.get("kind") == "ok" and c in ev_l["proj"]
                pilot_rows.append({
                    "arm": arm, "run_id": rid, "output": c,
                    "decides": int(c in scored_cols(arm)),
                    "long_steps": ev_full["info"].get("steps"),
                    "long_run_ss": ref, "long_run_drift_pct": ev_full["drift"].get(c),
                    f"proj_{steps}": ev_s["proj"][c], f"last_{steps}": ev_s["last"][c],
                    "err_proj_pct": 100 * abs(ev_s["proj"][c] - ref) / sc,
                    "err_last_pct": 100 * abs(ev_s["last"][c] - ref) / sc,
                    f"err_proj_{longer}_pct": (100 * abs(ev_l["proj"][c] - ref) / sc
                                               if lok else None),
                    f"err_last_{longer}_pct": (100 * abs(ev_l["last"][c] - ref) / sc
                                               if lok else None)})
        pilot["per_arm"][arm] = pa
    dec_rows = [r for r in pilot_rows if r["decides"]]
    def worst_of(key, arm=None):
        v = [r[key] for r in dec_rows if r.get(key) is not None and (arm is None or r["arm"] == arm)]
        return max(v) if v else None
    final = pilot["expected"] > 0 and pilot["done"] == pilot["expected"]
    pilot["final"] = final
    want = cfg("SCORE", "projected")
    e_p, e_l = worst_of("err_proj_pct"), worst_of("err_last_pct")
    if want == "auto":
        if final and e_p is not None and e_l is not None:
            chosen = "projected" if e_p <= e_l else "last"
            why = (f"pilot: largest error {e_p:.2f}% projected vs {e_l:.2f}% last window")
        else:
            chosen, why = "projected", "provisional until the pilot is complete"
    else:
        chosen, why = ("last" if want == "last" else "projected"), "set in lhs_config.py"
    SCORE_USED[0] = chosen
    pilot["score"] = chosen; pilot["score_why"] = why
    plan["score"] = chosen; plan["score_why"] = why
    kk = "err_proj_pct" if chosen == "projected" else "err_last_pct"
    kl = f"err_{'proj' if chosen == 'projected' else 'last'}_{longer}_pct"
    for arm, pa in pilot["per_arm"].items():
        pa["max_err_pct"] = worst_of(kk, arm)
        pa["max_err_proj_pct"] = worst_of("err_proj_pct", arm)
        pa["max_err_last_pct"] = worst_of("err_last_pct", arm)
        pa["max_err_longer_pct"] = worst_of(kl, arm)
        pa["max_long_run_drift_pct"] = worst_of("long_run_drift_pct", arm)
    acc_pct = cfg("PILOT_ACCEPT_PCT", 0.5); lon_pct = cfg("PILOT_LONGER_PCT", 2.0)
    if not pilot["expected"]:
        pilot["decision"] = "none"; pilot["decision_text"] = "no pilot samples in the design"
    else:
        worst = worst_of(kk)
        pilot["max_err_pct"] = worst
        pilot["max_err_longer_pct"] = worst_of(kl)
        lbl = "projected" if chosen == "projected" else "last-window"
        if worst is None:
            dcs, txt = "pending", "no pilot run finished yet"
        elif worst < acc_pct:
            dcs, txt = "accept", (f"largest error {worst:.2f}% ({lbl} score) < {acc_pct}%: "
                                  f"run the main sweep at {steps} MCS")
        elif worst <= lon_pct:
            wl = pilot["max_err_longer_pct"]
            dcs, txt = "longer", (f"largest error {worst:.2f}% ({lbl} score) is {acc_pct}-"
                                  f"{lon_pct}%: run the main sweep at {longer} MCS"
                                  + (f" (error there {wl:.2f}%)" if wl is not None else "")
                                  + f", or {steps} with the error reported as a stated limit")
        else:
            bad = sorted({(r["arm"], r["run_id"]) for r in dec_rows if r[kk] > lon_pct})
            dcs, txt = "fix", (f"largest error {worst:.2f}% ({lbl} score) > {lon_pct}%: stop and "
                               f"fix the warm start for "
                               + ", ".join(f"{a_} {i}" for a_, i in bad))
            pilot["missed"] = [{"arm": a_, "run_id": i} for a_, i in bad]
        pilot["decision"] = dcs
        pilot["decision_text"] = (txt if final or dcs == "pending" else
                                  f"PROVISIONAL ({pilot['done']}/{pilot['expected']} done): " + txt)
    plan["pilot"] = pilot
    _write_csv("cc3d_lhs_pilot.csv", pilot_rows)
    print(f"\n=== pilot ({pilot['done']}/{pilot['expected']} runs finished) ===")
    for arm, pa in pilot["per_arm"].items():
        print(f"  {arm}: done {pa['done'] or '-'}; pending {len(pa['pending'])}; "
              f"largest error {_f(pa['max_err_proj_pct'])}% (projected) / "
              f"{_f(pa['max_err_last_pct'])}% (last window); chosen score at {longer} MCS "
              f"{_f(pa['max_err_longer_pct'])}%")
    print(f"  score: {chosen} ({why})")
    print("  decision: " + pilot["decision_text"])
    if a.pilot_only:
        _finish(plan)
        return

    # ---------------- replicates ----------------
    rep_rows, rep = [], {"per_arm": {}}
    for arm in arms:
        evs = {rid: evaluate(rid, arm, r, cols_wanted, steps) for rid, r in reps.items()}
        ok = {rid: e for rid, e in evs.items() if e["kind"] == "ok"}
        rep["per_arm"][arm] = {"expected": len(reps), "done": len(ok),
                               "status": {str(k): v["status"] for k, v in evs.items()}}
        if len(ok) < 2:
            continue
        for c in scored_cols(arm) + [z for z in zonal if z not in scored_cols(arm)]:
            v = [e["vals"][c] for e in ok.values() if c in e["vals"]]
            if len(v) < 2:
                continue
            m, s = float(np.mean(v)), float(np.std(v, ddof=1))
            rep_rows.append({"arm": arm, "output": c, "n": len(v), "mean": m, "sd": s,
                             "cv_pct": 100 * s / abs(m) if m else None,
                             "min": min(v), "max": max(v)})
    plan["replicates"] = rep

    # ---------------- sweep runs ----------------
    recs, acct = {}, {arm: {} for arm in arms}
    evals = {}
    for rid, drow in lhs.items():
        rec = {"run_id": rid, "batch": batch(drow), "pilot": int(is_pilot(drow))}
        rec.update({n: float(drow[n]) for n in names})
        both = True
        for arm in arms:
            ev = evaluate(rid, arm, drow, cols_wanted, steps)
            evals[(rid, arm)] = ev
            k = ev["kind"]
            if k == "ok" and not ev["settled"]:
                k = "ok_unsettled"
            acct[arm][k] = acct[arm].get(k, 0) + 1
            rec[f"{arm}_status"] = ev["status"]
            if ev["kind"] != "ok":
                both = False
                continue
            rec[f"{arm}_n_rows"] = ev["n_rows"]
            rec[f"{arm}_max_drift_pct"] = ev["max_drift"]
            rec[f"{arm}_settled"] = int(ev["settled"])
            for c in cols_wanted:
                if c in ev["vals"]:
                    rec[f"{arm}_{c}"] = ev["vals"][c]
                    rec[f"{arm}_{c}__proj"] = ev["proj"][c]
                    rec[f"{arm}_{c}__last"] = ev["last"][c]
                    rec[f"{arm}_{c}__drift_pct"] = ev["drift"][c]
        rec["usable"] = int(both)
        recs[rid] = rec

    for rec in recs.values():
        nhit = 0
        for arm, col, lo, hi, label in C.TARGETS:
            v = rec.get(f"{arm}_{col}")
            h = int(v is not None and lo <= v <= hi)
            rec[f"hit::{arm}::{col}"] = h if v is not None else ""
            nhit += h
        rec["n_hit"] = nhit
        rec["hit_all"] = int(rec["usable"] and nhit == len(C.TARGETS))
    out = [recs[k] for k in sorted(recs)]
    _write_csv("cc3d_lhs_results.csv", out)

    # run accounting
    pause = cfg("UNSETTLED_PAUSE_PCT", 10.0)
    plan["accounting"] = {}
    print(f"\n=== run accounting (batches {','.join(map(str, sorted(sel)))}; "
          f"{len(lhs)} samples per arm, scored at {steps} MCS) ===")
    for arm in arms:
        c_ = acct[arm]
        n_fin = sum(v for k, v in c_.items() if k not in ("missing",))
        bad = c_.get("ok_unsettled", 0) + c_.get("invalid", 0)
        share = 100.0 * bad / n_fin if n_fin else 0.0
        plan["accounting"][arm] = {"counts": c_, "finished": n_fin,
                                   "unsettled_or_invalid_pct": share,
                                   "pause": bool(n_fin >= 5 and share > pause)}
        print(f"  {arm:8s} " + ", ".join(f"{k} {v}" for k, v in sorted(c_.items()))
              + (f"   <-- {share:.0f}% unsettled/invalid: PAUSE and investigate"
                 if plan["accounting"][arm]["pause"] else ""))

    usable = {arm: [r for r in out if r.get(f"{arm}_status") == "ok"] for arm in arms}
    good = [r for r in out if r["usable"]]

    # ---------------- PRCC ----------------
    outputs = {arm: [c for c in scored_cols(arm)] +
                    [c for c in list(C.DIAGNOSTIC_ONLY) + zonal if c not in scored_cols(arm)]
               for arm in arms}
    for arm in arms:
        seen = set(); outputs[arm] = [c for c in outputs[arm] if not (c in seen or seen.add(c))]
    stop_outputs = {f"{arm}_{c}" for arm in arms
                    for c in scored_cols(arm) + [z for z in zonal]}
    B = 0 if a.no_bootstrap else int(cfg("BOOTSTRAP_N", 1000))
    k = len(names); jd = names.index(dummy) if dummy else None
    res = []            # one dict per output: arrays over names
    for ai, arm in enumerate(arms):
        rows = usable[arm]
        n = len(rows)
        if n < max(k + 3, 10):
            print(f"\n{arm}: {n} valid runs - too few for PRCC with {k} parameters "
                  f"(need at least {max(k + 3, 10)})")
            continue
        X = np.array([[r[nm] for nm in names] for r in rows])
        RX = rankdata(X, axis=0)
        outs = []
        for c in outputs[arm]:
            key = f"{arm}_{c}"
            y = np.array([r.get(key, np.nan) for r in rows], float)
            alt = "__last" if SCORE_USED[0] == "projected" else "__proj"
            yl = np.array([r.get(key + alt, np.nan) for r in rows], float)
            if not np.all(np.isfinite(y)) or len(set(np.round(y, 12))) < 3:
                continue
            outs.append((key, c, y, yl))
        if not outs:
            continue
        Y = np.column_stack([o[2] for o in outs])
        for (key, c, y, yl) in outs:
            r_ = prcc_ranked(RX, rankdata(y))
            r_last = (prcc_ranked(RX, rankdata(yl)) if np.all(np.isfinite(yl))
                      else np.full(k, np.nan))
            res.append({"arm": arm, "output": key, "col": c, "n": n, "r": r_,
                        "p": pvals(r_, n, k), "r_last": r_last,
                        "p_last": pvals(r_last, n, k), "x": X, "y": y,
                        "stop": key in stop_outputs})
        if B:
            rng = np.random.default_rng(int(cfg("BOOTSTRAP_SEED", 1)) + 7919 * ai)
            boots = np.full((B, len(outs), k), np.nan)
            for b in range(B):
                idx = rng.integers(0, n, n)
                RXb = rankdata(X[idx], axis=0)
                RYb = rankdata(Y[idx], axis=0)
                for o in range(len(outs)):
                    boots[b, o] = prcc_ranked(RXb, RYb[:, o])
            base = len(res) - len(outs)
            for o in range(len(outs)):
                res[base + o]["boot"] = boots[:, o, :]

    # BH over every real output x parameter test
    jr = [i for i, nm in enumerate(names) if nm != dummy]
    allp = np.concatenate([e["p"][jr] for e in res]) if res else np.array([])
    q_all, p_cut = bh(allp)
    allp_l = np.concatenate([e["p_last"][jr] for e in res]) if res else np.array([])
    q_all_l, p_cut_l = bh(allp_l)
    pos = 0
    prcc_rows, stop_fail, stab_all = [], [], []
    pctl_d = cfg("DUMMY_PCTL", 95)
    stable_frac = cfg("STOP_CLASS_STABLE_FRAC", 0.90)
    hw_max = cfg("STOP_CI_HALFWIDTH", 0.15); r_min = cfg("STOP_PRCC_MIN", 0.30)
    FQ = cfg("FDR_Q", 0.05)
    for e in res:
        q = np.full(k, np.nan); q[jr] = q_all[pos:pos + len(jr)]
        ql = np.full(k, np.nan); ql[jr] = q_all_l[pos:pos + len(jr)]
        pos += len(jr)
        boot = e.get("boot")
        if boot is not None:
            lo = np.nanpercentile(boot, 2.5, axis=0); hi = np.nanpercentile(boot, 97.5, axis=0)
            thr = (float(np.nanpercentile(np.abs(boot[:, jd]), pctl_d)) if jd is not None
                   else 0.0)
            pb = pvals(boot, e["n"], k)
            cls_b = np.sign(boot) * ((np.abs(boot) > thr) & (pb <= p_cut))
        else:
            lo = hi = np.full(k, np.nan)
            thr = abs(float(e["r"][jd])) if jd is not None else 0.0
            cls_b = None
        infl = (q < FQ) & (np.abs(e["r"]) > thr)
        cls = np.sign(e["r"]) * infl
        stab = (np.mean(cls_b == cls, axis=0) if cls_b is not None else np.full(k, np.nan))
        infl_l = (ql < FQ) & (np.abs(e["r_last"]) > thr)
        e.update(q=q, lo=lo, hi=hi, thr=thr, infl=infl, cls=cls, stab=stab, infl_l=infl_l)
        for j, nm in enumerate(names):
            is_d = nm == dummy
            row = {"output": e["output"], "parameter": nm, "prcc": fnum(e["r"][j]),
                   "p_value": fnum(e["p"][j]), "q_value": fnum(q[j]),
                   "ci_lo": fnum(lo[j]), "ci_hi": fnum(hi[j]),
                   "dummy_threshold": fnum(thr),
                   "influential": "" if is_d else int(bool(infl[j])),
                   "stability": fnum(stab[j]),
                   "prcc_alt_score": fnum(e["r_last"][j]),
                   "influential_alt_score": "" if is_d else int(bool(infl_l[j])),
                   "n": e["n"], "is_dummy": int(is_d)}
            prcc_rows.append(row)
            if is_d or not e["stop"] or boot is None:
                continue
            stab_all.append(stab[j])
            if stab[j] < stable_frac:
                stop_fail.append({"output": e["output"], "parameter": nm, "test": "stability",
                                  "value": fnum(stab[j])})
            if abs(e["r"][j]) >= r_min and (hi[j] - lo[j]) / 2 > hw_max:
                stop_fail.append({"output": e["output"], "parameter": nm, "test": "ci",
                                  "value": fnum((hi[j] - lo[j]) / 2)})
    _write_csv("cc3d_lhs_prcc.csv", prcc_rows,
               first=["output", "parameter", "prcc", "p_value"])

    # stop rule
    n_stop_out = len({e["output"] for e in res if e["stop"]})
    have_boot = any(e.get("boot") is not None for e in res)
    stop = {"evaluated": bool(have_boot and n_stop_out),
            "batches": sorted(sel), "n_outputs": n_stop_out,
            "n_failures": len(stop_fail), "failures": stop_fail[:200],
            "min_stability": fnum(min(stab_all)) if stab_all else None,
            "met": bool(have_boot and n_stop_out and not stop_fail
                        and n_stop_out == len(stop_outputs))}
    if have_boot and n_stop_out < len(stop_outputs):
        stop["note"] = (f"only {n_stop_out} of {len(stop_outputs)} stop-rule outputs could "
                        f"be analysed (too few valid runs or a missing column)")
    plan["stop_rule"] = stop

    # robustness: projected vs last-window
    pairs = [(e, j) for e in res for j in jr]
    agree = sum(bool(e["infl"][j]) == bool(e["infl_l"][j]) for e, j in pairs)
    dmax = max((abs(e["r"][j] - e["r_last"][j]) for e, j in pairs
                if np.isfinite(e["r_last"][j])), default=None)
    plan["robustness"] = {"pairs": len(pairs), "same_classification": agree,
                          "score": SCORE_USED[0],
                          "alt_score": "last" if SCORE_USED[0] == "projected" else "projected",
                          "share_same": fnum(agree / len(pairs)) if pairs else None,
                          "max_abs_prcc_difference": fnum(dmax)}

    # top-3 scatter data with monotonicity
    scatter = []
    for e in res:
        if not e["stop"]:
            continue
        order = sorted(jr, key=lambda j: -abs(e["r"][j]) if np.isfinite(e["r"][j]) else 0)[:3]
        RXe = rankdata(e["x"], axis=0); rye = rankdata(e["y"])
        for j in order:
            x = e["x"][:, j]
            Z = np.column_stack([np.ones(len(rye)), np.delete(RXe, j, axis=1)])
            rx = S.lsq_resid(Z, RXe[:, j])
            ey = S.lsq_resid(Z, rye)
            scatter.append({"output": e["output"], "parameter": names[j],
                            "prcc": fnum(e["r"][j]), "influential": bool(e["infl"][j]),
                            "monotone": (monotone(rx, ey, e["r"][j]) if e["infl"][j]
                                         else None),
                            "x": [fnum(v) for v in x], "y": [fnum(v) for v in e["y"]]})
    plan["scatter"] = scatter
    nonmono = [f"{s['output']} ~ {s['parameter']}" for s in scatter if s["monotone"] is False]
    plan["non_monotone"] = nonmono

    # POST-HOC interaction checks (added 2026-11-03, after pre-registration; they do
    # not change any pre-registered result above)
    inter, inter_rows = [], []
    for e in res:
        if not e["stop"]:
            continue
        try:
            it = interactions(e["x"], e["y"], names, jr, e["r"])
        except Exception as ex:                      # never let the extra check
            print(f"interaction check failed for {e['output']}: {ex}")   # break the run
            continue
        it["output"] = e["output"]
        inter.append(it)
        inter_rows.append({"output": e["output"], "n": it["n"], "top": " ".join(it["top"]),
                           "r2_main": it.get("r2_main"), "r2_with_pairs": it.get("r2_full"),
                           "delta_r2": it.get("delta_r2"), "F_p_value": it.get("p_value"),
                           "top_pair": it.get("top_pair"),
                           "top_pair_delta_r2": it.get("top_pair_delta_r2"),
                           "flagged_splits": "; ".join(
                               f"{x['param']} by {x['by']}: {x['prcc_low']:+.2f} -> {x['prcc_high']:+.2f}"
                               for x in it["flagged_splits"]),
                           "flag": int(it["flag"])})
    plan["interactions"] = {"post_hoc": True, "thresholds": {"delta_r2": INTER_DR2,
                                                            "split_diff": INTER_DIFF, "p": INTER_P},
                            "outputs": [{k: v for k, v in it.items() if k != "splits"}
                                        for it in inter]}
    _write_csv("cc3d_lhs_interactions.csv", inter_rows)

    # heatmap data
    plan["prcc"] = {"parameters": [n_ for n_ in names],
                    "dummy": dummy,
                    "outputs": [{"output": e["output"], "n": e["n"], "stop": e["stop"],
                                 "dummy_threshold": fnum(e["thr"]),
                                 "prcc": [fnum(v) for v in e["r"]],
                                 "lo": [fnum(v) for v in e["lo"]],
                                 "hi": [fnum(v) for v in e["hi"]],
                                 "q": [fnum(v) for v in e["q"]],
                                 "influential": [bool(v) for v in e["infl"]],
                                 "stability": [fnum(v) for v in e["stab"]]} for e in res]}

    # uncertainty: pass rate + prediction bands
    cum = list(good)
    print("\n=== targets (projected steady state) ===")
    print(f"{'target':40s} {'range':>22s}  in-target")
    for arm, col, lo_, hi_, label in C.TARGETS:
        vals = [r[f"{arm}_{col}"] for r in usable[arm] if f"{arm}_{col}" in r]
        if not vals:
            print(f"{label:40s} {'COLUMN NOT FOUND':>22s}"); continue
        n_ = sum(lo_ <= v <= hi_ for v in vals)
        print(f"{label:40s} {min(vals):9.3g}-{max(vals):<9.3g}  {n_:3d}/{len(vals)}"
              f"   [{lo_}-{hi_}]")
    print("\ncumulative feasibility (both arms valid):")
    for arm, col, lo_, hi_, label in C.TARGETS:
        cum = [r for r in cum if r.get(f"hit::{arm}::{col}") == 1]
        print(f"  +{label:45s} -> {len(cum)}")
    passing = [r for r in good if r["hit_all"]]
    bands = {}
    for arm in arms:
        for c in scored_cols(arm) + zonal:
            key = f"{arm}_{c}"
            v_all = [r[key] for r in usable[arm] if key in r]
            v_ok = [r[key] for r in passing if key in r]
            if v_all:
                bands[key] = {"all": [pctl(v_all, 2.5), pctl(v_all, 50), pctl(v_all, 97.5)],
                              "passing": ([pctl(v_ok, 2.5), pctl(v_ok, 50), pctl(v_ok, 97.5)]
                                          if v_ok else None)}
    plan["uncertainty"] = {"n_both_valid": len(good), "n_pass_all": len(passing),
                           "pass_rate": fnum(len(passing) / len(good)) if good else None,
                           "bands": bands,
                           "targets": [{"arm": t[0], "col": t[1], "lo": t[2], "hi": t[3],
                                        "label": t[4]} for t in C.TARGETS]}

    # spatial claim + structural limit
    spatial, structural = {}, {}
    for arm in arms:
        rows = [r for r in usable[arm] if f"{arm}_BLC_PV_mean_uM" in r
                and f"{arm}_BLC_PP_mean_uM" in r]
        if rows:
            hit = sum(r[f"{arm}_BLC_PV_mean_uM"] > r[f"{arm}_BLC_PP_mean_uM"] for r in rows)
            g = [r.get(f"{arm}_BLC_gradient_PV_PP") for r in rows]
            spatial[arm] = {"n": len(rows), "pv_gt_pp": hit, "share": hit / len(rows),
                            "gradient_min": pctl(g, 0), "gradient_p5": pctl(g, 5),
                            "gradient_median": pctl(g, 50), "gradient_p95": pctl(g, 95),
                            "gradient_max": pctl(g, 100)}
        cb = [(r.get(f"{arm}_cell_bmg_pct"), r["run_id"]) for r in usable[arm]
              if r.get(f"{arm}_cell_bmg_pct") is not None]
        if cb:
            mx = max(cb)
            structural[arm] = {"max_cell_bmg_pct": mx[0], "run_id": mx[1], "n": len(cb),
                               "target_pct": 90.0, "reached": bool(mx[0] >= 90.0)}
    plan["spatial"] = spatial
    plan["structural"] = structural

    # replicate noise vs sweep spread
    for rr in rep_rows:
        key = f"{rr['arm']}_{rr['output']}"
        v = [r[key] for r in usable.get(rr["arm"], []) if key in r]
        sd_s = float(np.std(v, ddof=1)) if len(v) > 2 else None
        rr["sweep_sd"] = sd_s
        rr["noise_share_pct"] = 100 * rr["sd"] / sd_s if sd_s else None
    rep["rows"] = rep_rows
    _write_csv("cc3d_lhs_replicates.csv", rep_rows)

    # prior table
    pri = []
    for nm, m in meta.items():
        rng_ = [float(np.min([float(design[i][nm]) for i in all_lhs])),
                float(np.max([float(design[i][nm]) for i in all_lhs]))] if nm in first else None
        pri.append({"parameter": nm, "baseline": m.get("baseline"), "where": m.get("where"),
                    "distribution": m.get("dist"), "width": json.dumps(m.get("width")),
                    "sampled_min": rng_[0] if rng_ else "", "sampled_max": rng_[1] if rng_ else "",
                    "swept": int(nm in first)})
    _write_csv("cc3d_lhs_priors.csv", pri)

    # printout
    for e in res:
        if not e["stop"]:
            continue
        print(f"\nPRCC -> {e['output']}   (n={e['n']}, dummy threshold "
              f"{e['thr']:.3f}{', no bootstrap' if e.get('boot') is None else ''})")
        for j in sorted(jr, key=lambda j: -abs(e["r"][j]) if np.isfinite(e["r"][j]) else 0)[:5]:
            star = "*" if e["infl"][j] else " "
            ci = (f"[{e['lo'][j]:+.2f},{e['hi'][j]:+.2f}]" if np.isfinite(e["lo"][j]) else "")
            print(f"   {star} {names[j]:22s} {e['r'][j]:+.3f} {ci:16s} q={e['q'][j]:.2g}"
                  f"  stable {e['stab'][j]:.2f}" if np.isfinite(e["stab"][j]) else
                  f"   {star} {names[j]:22s} {e['r'][j]:+.3f} q={e['q'][j]:.2g}")
    print("\n=== stop rule ===")
    if not stop["evaluated"]:
        print("  not evaluated (no bootstrap or too few runs)")
    else:
        print(f"  {'MET - the sweep can stop' if stop['met'] else 'NOT met'}: "
              f"{stop['n_failures']} failing output x parameter checks over "
              f"{stop['n_outputs']} outputs; lowest stability {_f(stop['min_stability'])}")
        for f_ in stop_fail[:10]:
            print(f"    {f_['output']} ~ {f_['parameter']}: {f_['test']} {_f(f_['value'])}")
        if stop.get("note"):
            print("  " + stop["note"])
    rb = plan["robustness"]
    if rb["pairs"]:
        print(f"\nrobustness: {rb['same_classification']}/{rb['pairs']} classifications "
              f"identical with the {rb['alt_score']} score; largest PRCC change "
              f"{_f(rb['max_abs_prcc_difference'])}")
    if nonmono:
        print("not monotone (check the scatter plot before trusting the PRCC): "
              + "; ".join(nonmono[:10]))
    for arm, s in spatial.items():
        print(f"spatial ({arm}): pericentral > periportal conjugate in {s['pv_gt_pp']}/{s['n']}"
              f" samples; PV/PP gradient {_f(s['gradient_min'])}-{_f(s['gradient_max'])}")
    for arm, s in structural.items():
        print(f"structural ({arm}): highest hepatocyte BMG share {s['max_cell_bmg_pct']:.1f}%"
              f" (run {s['run_id']}; measured > 90%)")
    if inter:
        nflag = sum(it["flag"] for it in inter)
        print(f"\ninteraction checks (POST-HOC, not pre-registered): {nflag}/{len(inter)} "
              f"outputs flagged")
        for it in inter:
            line = (f"  {it['output']:30s} R2 main {_f(it.get('r2_main'))} -> with top-5 pairs "
                    f"{_f(it.get('r2_full'))}  (p={_f(it.get('p_value'))})")
            if it.get("top_pair"):
                line += f"  biggest pair {it['top_pair']} +{_f(it.get('top_pair_delta_r2'))}"
            print(line + ("   <-- FLAG" if it["flag"] else ""))
            for x in it["flagged_splits"][:3]:
                print(f"      {x['param']} effect {x['prcc_low']:+.2f} when {x['by']} low vs "
                      f"{x['prcc_high']:+.2f} when high (p={x['p_value']:.2g})")
    if rep_rows:
        print("\nseed-replicate noise (SD across seeds / SD across the sweep):")
        for rr in rep_rows:
            print(f"  {rr['arm']:8s} {rr['output']:26s} sd {rr['sd']:.4g}  cv {_f(rr['cv_pct'])}%"
                  f"  noise share {_f(rr['noise_share_pct'])}%")

    summary = {"n_total": len(out), "n_usable": len(good),
               "not_settled": {arm: acct[arm].get("ok_unsettled", 0) for arm in arms},
               "n_feasible_all_targets": len(cum),
               "discarded": {arm: acct[arm].get("invalid", 0) for arm in arms},
               "feasible_ranges": {
                   n_: {"min": float(min(r[n_] for r in cum)),
                        "max": float(max(r[n_] for r in cum))} for n_ in names} if cum else {},
               "stop_rule_met": stop["met"], "pilot_decision": pilot.get("decision")}
    with open(os.path.join(HERE, "cc3d_lhs_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"\n{len(cum)} parameter sets satisfy ALL targets")
    _finish(plan)


def _f(v, fmt="{:.3g}"):
    return "-" if v is None or (isinstance(v, float) and not np.isfinite(v)) else fmt.format(v)


def _write_csv(name, rows, first=None):
    cols = list(first or [])
    for r in rows:
        for k_ in r:
            if k_ not in cols:
                cols.append(k_)
    with open(os.path.join(HERE, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols or ["empty"])
        w.writeheader()
        for r in rows:
            w.writerow({k_: ("" if v is None else v) for k_, v in r.items()})


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (float, np.floating)):
        return fnum(o)
    return o


def _finish(plan):
    with open(os.path.join(HERE, "cc3d_lhs_plan.json"), "w") as fh:
        json.dump(_clean(plan), fh)
    print("\nwrote cc3d_lhs_results.csv, cc3d_lhs_prcc.csv, cc3d_lhs_pilot.csv, "
          "cc3d_lhs_replicates.csv, cc3d_lhs_priors.csv, cc3d_lhs_interactions.csv, "
          "cc3d_lhs_summary.json, cc3d_lhs_plan.json")


if __name__ == "__main__":
    main()
