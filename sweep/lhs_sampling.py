"""
Turn the PRIORS table into an LHS design.

Every parameter is sampled on the SAME [0,1] Latin hypercube, then pushed
through its own inverse CDF. That keeps the stratification guarantee while
letting each parameter carry a different distribution and width.
"""
import numpy as np
from scipy.stats import norm, qmc
import lhs_priors as PR

CLASS_DEFAULTS = {
    "measured_tight":  ("normal",     {"cv": 0.10}),
    "measured_broad":  ("normal",     {"cv": 0.25}),
    "measured_animal": ("lognormal",  {"gsd": 2.0}),
    "identified":      ("lognormal",  {"gsd": 1.6}),
    "fitted":          ("loguniform", {"fold": 5.0}),
    "assumed":         ("loguniform", {"fold": 10.0}),
    "design":          ("fixed",      {}),
}

def resolve(entry):
    """(name, where, value, dist, width, influence) with influence applied."""
    name, where, value, cls, spec, infl, _note = entry
    if cls not in CLASS_DEFAULTS:
        raise ValueError(f"{name}: unknown class '{cls}'")
    dist, default = CLASS_DEFAULTS[cls]
    w = dict(default); w.update(spec)
    if infl <= 0:
        return name, where, value, "fixed", {}, 0.0

    # Influence scales the width on its natural (multiplicative) scale.
    if dist == "normal":
        sd = w["sd"] if "sd" in w else w["cv"] * abs(value)
        sd *= infl
        w = {"sd": sd}
    elif dist == "lognormal":
        w = {"gsd": w["gsd"] ** infl}
    elif dist == "loguniform":
        w = {"fold": w["fold"] ** infl}
    return name, where, value, dist, w, infl

def invcdf(u, value, dist, w):
    """Map u in (0,1) to a parameter value."""
    if dist == "fixed":
        return np.full_like(u, value, dtype=float)
    if dist == "normal":
        lo, hi = norm.cdf(-PR.TRUNC_SD), norm.cdf(PR.TRUNC_SD)   # truncate
        z = norm.ppf(lo + u * (hi - lo))
        x = value + z * w["sd"]
        if (x <= 0).any():
            raise ValueError("normal prior went non-positive; use lognormal")
        return x
    if dist == "lognormal":
        lo, hi = norm.cdf(-PR.TRUNC_SD), norm.cdf(PR.TRUNC_SD)
        z = norm.ppf(lo + u * (hi - lo))
        return value * np.exp(z * np.log(w["gsd"]))
    if dist == "loguniform":
        f = np.log(w["fold"])
        return value * np.exp((2 * u - 1) * f)
    raise ValueError(dist)

def build(n, seed, priors=None, link_mrp2=False, mrp2_ratio=1.508):
    priors = priors or PR.PRIORS
    resolved = [resolve(e) for e in priors]
    active = [r for r in resolved if r[3] != "fixed"]
    if link_mrp2:
        active = [r for r in active if r[0] != "Vmax_MRP2_BMG"]
    names = [r[0] for r in active]
    u = qmc.LatinHypercube(d=len(names), optimization="random-cd",
                           seed=seed).random(n)
    cols = {}
    for j, (name, where, value, dist, w, infl) in enumerate(active):
        cols[name] = invcdf(u[:, j], value, dist, w)
    if link_mrp2:
        cols["Vmax_MRP2_BMG"] = cols["Vmax_MRP2"] * mrp2_ratio
    meta = {r[0]: {"where": r[1], "baseline": r[2], "dist": r[3],
                   "width": r[4], "influence": r[5]} for r in resolved}
    return names, cols, u, meta

def describe(priors=None):
    """Printable table of the effective sampling range of every parameter."""
    priors = priors or PR.PRIORS
    out = []
    for e in priors:
        name, where, value, cls, spec, infl, note = e
        _, _, _, dist, w, _ = resolve(e)
        if dist == "fixed":
            rng = "FIXED"
        else:
            u = np.array([0.001, 0.999])
            lo, hi = invcdf(u, value, dist, w)
            rng = f"{lo:.4g} - {hi:.4g}"
        out.append((name, cls, dist, value, rng, infl, note))
    return out


# =============================================================================
# SWEEP-PLAN (2026-11): nested ("sliced") Latin hypercube
# =============================================================================
def _sliced_unit(n_per, n_batches, d, rng):
    """Unit-cube design of n_batches x n_per points in d dimensions such that
    EACH batch is a Latin hypercube of n_per points and ALL batches together are
    a Latin hypercube of n_batches * n_per points (Qian 2012, sliced LHS).
    Construction: per dimension, the N = n_batches*n_per fine strata are grouped
    in n_per coarse strata of n_batches; each batch takes one fine stratum from
    every coarse stratum (which one is random), so it covers every coarse stratum
    once, and the batches between them use every fine stratum once."""
    N = n_per * n_batches
    U = np.empty((n_batches, n_per, d))
    for j in range(d):
        assign = np.array([rng.permutation(n_batches) for _ in range(n_per)])
        for b in range(n_batches):
            m = np.argmax(assign == b, axis=1)          # fine slot used by batch b
            fine = np.arange(n_per) * n_batches + m       # one per coarse stratum
            U[b, :, j] = (fine[rng.permutation(n_per)] + rng.random(n_per)) / N
    return U


# --- linear algebra without BLAS/LAPACK -----------------------------------------
# On the lab PC, numpy's BLAS library crashes the CompuCell3D Python (exit 0xC06D007F,
# a missing DLL entry point) the first time a matrix product runs. Everything the sweep
# needs is small (at most 22 x 22), so these use elementwise numpy only.
def corr(M):
    """Pearson correlation matrix of the columns of M (np.corrcoef without BLAS)."""
    M = np.asarray(M, float)
    Z = M - M.mean(0)
    sd = np.sqrt((Z * Z).mean(0))
    Z = Z / np.where(sd > 0, sd, 1.0)
    C = np.einsum("ij,ik->jk", Z, Z, optimize=False) / M.shape[0]
    C[:, sd == 0] = np.nan; C[sd == 0, :] = np.nan
    return C


def gj_inv(A):
    """Inverse by Gauss-Jordan with partial pivoting. Returns (inverse, smallest
    pivot relative to the largest), or (None, 0.0) if singular."""
    A = np.array(A, float)
    n = A.shape[0]
    M = np.concatenate([A, np.eye(n)], axis=1)
    big = np.abs(A).max() or 1.0
    smallest = np.inf
    for c in range(n):
        r = c + int(np.argmax(np.abs(M[c:, c])))
        piv = M[r, c]
        smallest = min(smallest, abs(piv) / big)
        if abs(piv) <= 1e-14 * big:
            return None, 0.0
        if r != c:
            M[[c, r]] = M[[r, c]]
        M[c] /= M[c, c]
        f = M[:, c].copy(); f[c] = 0.0
        M -= f[:, None] * M[c][None, :]
    return M[:, n:], float(smallest)


def lsq_resid(Z, y):
    """Residual of the least-squares fit of y on the columns of Z (normal equations)."""
    G = np.einsum("ij,ik->jk", Z, Z, optimize=False)
    b = np.einsum("ij,i->j", Z, y, optimize=False)
    Gi, _ = gj_inv(G)
    if Gi is None:
        return np.full_like(y, np.nan)
    coef = np.einsum("jk,k->j", Gi, b, optimize=False)
    return y - np.einsum("ij,j->i", Z, coef, optimize=False)


def _ranks(X):
    """Column ranks (1..n). LHS columns have no ties, so this equals rankdata."""
    return np.argsort(np.argsort(X, axis=0), axis=0).astype(float) + 1.0


def _max_abs_rank_corr(X):
    C = corr(_ranks(X))
    np.fill_diagonal(C, 0.0)
    return float(np.max(np.abs(C)))


def _decorrelate(U, rng, iters=20000, report=None):
    """Swap two points' values of one parameter within one batch when that lowers
    the worst correlation. A swap keeps every batch's and the union's set of
    values per parameter unchanged, so both Latin hypercube properties hold.
    Because a swap leaves each column's mean and SD unchanged, only one row of
    each correlation matrix changes, and it is updated in place (fast)."""
    nb, n, d = U.shape
    U = U.copy()
    def zs(M):
        return (M - M.mean(0)) / M.std(0)
    Zb = [zs(U[b]) for b in range(nb)]
    uni = U.reshape(-1, d)
    mu, sd = uni.mean(0), uni.std(0)
    Zu = [(U[b] - mu) / sd for b in range(nb)]          # union-standardised, per batch
    N = nb * n
    gram = lambda Z: np.einsum("ij,ik->jk", Z, Z, optimize=False)
    Cb = [np.abs(gram(Z) / n) for Z in Zb]
    Cu_raw = sum(gram(Z) for Z in Zu) / N
    for C in Cb:
        np.fill_diagonal(C, 0.0)
    Cu = np.abs(Cu_raw); np.fill_diagonal(Cu, 0.0)
    score = max([Cu.max()] + [C.max() for C in Cb])
    for it in range(iters):
        if report and it and it % 10000 == 0:
            report(it, score)
        b = int(rng.integers(nb))
        j = int(np.unravel_index(np.argmax(np.maximum(Cb[b], Cu)), (d, d))[rng.integers(2)])
        i1, i2 = rng.choice(n, 2, replace=False)
        zb, zu = Zb[b], Zu[b]
        db = (zb[i2, j] - zb[i1, j]) * (zb[i1] - zb[i2]) / n
        du = (zu[i2, j] - zu[i1, j]) * (zu[i1] - zu[i2]) / N
        # signed rows: recover from current signed values
        sb = np.einsum("i,ik->k", zb[:, j], zb, optimize=False) / n
        su = Cu_raw[j]
        nb_row = np.abs(sb + db); nu_row = np.abs(su + du)
        nb_row[j] = 0.0; nu_row[j] = 0.0
        Cb_new = Cb[b].copy(); Cb_new[j, :] = nb_row; Cb_new[:, j] = nb_row
        Cu_new = Cu.copy(); Cu_new[j, :] = nu_row; Cu_new[:, j] = nu_row
        new = max([Cu_new.max(), Cb_new.max()] + [Cb[k].max() for k in range(nb) if k != b])
        if new < score:
            score = new
            for Z in (zb, zu, U[b]):
                Z[i1, j], Z[i2, j] = Z[i2, j], Z[i1, j]
            Cb[b] = Cb_new; Cu = Cu_new
            row = su + du
            Cu_raw[j, :] = row; Cu_raw[:, j] = row; Cu_raw[j, j] = 1.0
    return U, float(score)


def build_sliced(n_per, n_batches, seed, priors=None, link_mrp2=False,
                 mrp2_ratio=1.508, candidates=300, verbose=False):
    """Like build(), but nested batches. Of `candidates` random sliced designs,
    keeps the one whose worst rank correlation between two parameters (in any
    batch alone or all batches together) is smallest - spurious correlation
    between inputs is what biases PRCC. Deterministic for a given seed.
    Returns (names, cols, u, meta, batch, worst_corr); rows are batch 1 first."""
    priors = priors or PR.PRIORS
    resolved = [resolve(e) for e in priors]
    active = [r for r in resolved if r[3] != "fixed"]
    if link_mrp2:
        active = [r for r in active if r[0] != "Vmax_MRP2_BMG"]
    names = [r[0] for r in active]
    d = len(names)
    rng = np.random.default_rng(seed)
    say = print if verbose else (lambda *a, **k: None)
    best, best_score = None, np.inf
    say(f"choosing the best of {candidates} random nested designs ...", flush=True)
    import time as _t
    t0 = _t.time()
    for k in range(max(1, int(candidates))):
        if verbose and k and k % 50 == 0:
            say(f"  {k}/{candidates} designs checked ({_t.time() - t0:.0f} s)", flush=True)
        U = _sliced_unit(n_per, n_batches, d, rng)
        score = max([_max_abs_rank_corr(U.reshape(-1, d))] +
                    [_max_abs_rank_corr(U[b]) for b in range(n_batches)])
        if score < best_score:
            best, best_score = U, score
    say(f"  best worst-pair rank correlation {best_score:.3f}; reducing it by swaps ...", flush=True)
    best, _ = _decorrelate(best, rng, iters=60000, report=(lambda it, sc: say(
        f"  swap {it}: worst correlation {sc:.3f}", flush=True)) if verbose else None)
    u_all = best.reshape(-1, d)
    best_score = max([_max_abs_rank_corr(u_all)] +
                     [_max_abs_rank_corr(best[b]) for b in range(n_batches)])
    say(f"  done: worst rank correlation {best_score:.3f}", flush=True)
    u = best.reshape(-1, d)
    batch = np.repeat(np.arange(1, n_batches + 1), n_per)
    cols = {}
    for j, (name, where, value, dist, w, infl) in enumerate(active):
        cols[name] = invcdf(u[:, j], value, dist, w)
    if link_mrp2:
        cols["Vmax_MRP2_BMG"] = cols["Vmax_MRP2"] * mrp2_ratio
    meta = {r[0]: {"where": r[1], "baseline": r[2], "dist": r[3],
                   "width": r[4], "influence": r[5]} for r in resolved}
    return names, cols, u, meta, batch, best_score
