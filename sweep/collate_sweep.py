import sys
#!/usr/bin/env python3
"""Collate a bilirubin sweep into one table, and APPLY THE ACCEPTANCE TESTS.

Usage:
    python collate_sweep.py [sim_dir]

Reads every bilirubin_diag_SNN.csv in sim_dir, takes the LAST row of each (the
converged state), and prints three things:

  1. STEP-SIZE CONVERGENCE   scenarios with bilc_inflow_uM == 0 and cb_recirc == 0
  2. BOUNDARY INTEGRITY      scenarios with bilc_inflow_uM > 0
  3. TRANSFER FUNCTION       outlet and bile against inlet, plus the offline
                             whole-body fixed point solved from that curve

WHY THE LAST ROW. Every quantity of interest here is a converged steady-state
value, and the early rows are contaminated by startup: the first sample of this
model has shown bile at 336 mg/day against a converged 158. Averaging over the
run would silently mix the two. If a scenario has NOT converged the flag column
says so, computed from the drift over the final quarter of the run rather than
assumed.

WHY THE ACCEPTANCE TESTS LIVE HERE. A sweep that prints numbers invites reading
whichever number supports the hypothesis you already hold. This project has had
four separate cases of two errors cancelling to produce a clean-looking value, so
the pass/fail thresholds are stated in code, in advance, and applied uniformly.
"""
import csv
import glob
import os
import sys

MW = 584.66          # bilirubin IXa, g/mol
BRP_DEFAULT = 263.0  # Berk 1969 production, mg/day

# Acceptance thresholds, fixed in advance.
TOL_CB_BALANCE = 2.0      # % — serum conjugate ledger
TOL_SEG_RES    = 1e-6     # % — transport residual, should be machine precision
TOL_BACKFLOW   = 1.0      # mg/day — conjugate exported through a portal node
# mg/day — conjugate destroyed at inlet cells because fresh portal blood
# overwrites mass already in transit. ADDED AFTER THE FIRST REAL SWEEP, where
# every scenario passed while this term reached 532 mg/day at a 0.30 uM inlet --
# twice total bilirubin production. The ledgers read 0.000 throughout because the
# mass is correctly BOOKED as leaving; correct accounting of a physically wrong
# event still passes a conservation test. Threshold set at 5% of production: a
# portal inlet that destroys a measurable fraction of what it delivers is not a
# working boundary, whatever the books say.
TOL_DISPLACED  = 0.05 * 263.0
TOL_CONVERGED  = 0.5      # % drift over the final quarter of the run
# % — INTRACELLULAR conjugate ledger. Added because it was NOT gated: it sat at
# 3.94% for several sessions while every gated ledger read clean, since the
# serum-side balance does not see the hepatocyte pools at all. That is exactly
# the blind spot an acceptance test exists to cover.
TOL_HEP_BALANCE = 2.0
TOL_STEP_MOVE  = 2.0      # % change between successive step sizes


# ---------------------------------------------------------------------------
# PHYSIOLOGICAL ANCHOR GATE
# ---------------------------------------------------------------------------
# The ledger checks above prove the model conserves mass. They say nothing about
# whether it still reproduces the literature. Those are different failures and
# only the first was being policed.
#
# This matters most for PERTURBATION runs, where some anchors are SUPPOSED to
# move: Gilbert's should raise plasma unconjugated bilirubin, and that is the
# result, not a regression. What must not move is everything else. Listing the
# anchors explicitly means a perturbation run reports which ones shifted, so an
# intended effect can be told apart from collateral damage without reading 208
# columns by eye.
#
# Each entry: column, low, high, source, and whether a perturbation is expected
# to move it. Bounds are the cited ranges, widened only where the source itself
# is imprecise.
ANCHORS = [
    ('Plasma_uM',            4.1,   9.5,  'Berk 1969, 6.77 +/- 2.7 uM',        True),
    ('rec_bile_mgday',     236.7, 289.3,  'Berk 1969, 263 mg/day +/-10%',      True),
    ('serum_cb_mean',        0.0,   1.0,  'Dekker 2018, < 1 uM',               True),
    ('extraction_rate_pct',  4.3,   6.5,  'Berk 1969, 5.4% per pass +/-20%',   False),
    ('liver_plasma_ratio',   1.1,   8.5,  'Berk 1969, MCR 3.5 (range)',        False),
    ('reflux_frac_pct',     40.0,  60.0,  'van de Steeg 2010, ~50%',           False),
    ('ucb_bile_frac_pct',    0.2,   2.8,  'Fevery 1983, 1.5 +/- 1.3%',         True),
    ('sat_UGT2_pct',         0.0,  20.0,  'Zhou 2010, first-order in vivo',    True),
]


def anchors(r):
    """Return (in_range, out_of_range) anchor reports."""
    ok, bad = [], []
    for col, lo, hi, src, perturbable in ANCHORS:
        v = r.get(col)
        if v is None or v != v:
            continue
        tag = ' [perturbation may move this]' if perturbable else ''
        line = f"{col} = {v:.4g} (target {lo}-{hi}, {src}){tag}"
        (ok if lo <= v <= hi else bad).append(line)
    return ok, bad


def load(path):
    with open(path, newline='') as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        return None
    last = rows[-1]

    def f(k, d=float('nan')):
        try:
            return float(last[k])
        except (KeyError, TypeError, ValueError):
            return d

    # Convergence from the drift over the final quarter, not assumed.
    q = rows[max(0, int(len(rows) * 0.75)):]
    drift = 0.0
    if len(q) > 1:
        for k in ('rec_bile_mgday', 'rec_reup_mgday'):
            try:
                a, b = float(q[0][k]), float(q[-1][k])
                if abs(b) > 1e-12:
                    drift = max(drift, abs(100.0 * (b - a) / b))
            except (KeyError, TypeError, ValueError):
                pass
    return dict(
        file=os.path.basename(path), n=len(rows), t=f('simtime_min'),
        sweep=int(f('sweep_id', -1)), freq=int(f('freq_sbml', -1)),
        label=last.get('sweep_label', '?'),
        recirc=int(f('cb_recirc', 0)),
        # cb_inlet_uM is the provenance column; bilc_inflow_uM is the older name
        # and is kept as a fallback so files from either build still collate.
        inlet=f('cb_inlet_uM', f('bilc_inflow_uM', 0.0)),
        bile=f('rec_bile_mgday'), outlet=f('rec_outlet_mgday'),
        portal=f('rec_portal_mgday', 0.0), reup=f('rec_reup_mgday'),
        mrp3=f('rec_mrp3_mgday'), closure=f('rec_closure'),
        cb_bal=f('cb_balance_pct'), ucb_bal=f('ucb_balance_pct'),
        hep_bal=f('hep_cb_balance_pct'), saw=f('cb_sawtooth_ratio', 1.0),
        seg=f('seg_res_pct', 0.0), seg_in=f('seg_res_inlet_pct', 0.0),
        seg_pl=f('seg_res_plain_pct', 0.0),
        # V6 renamed to node_push_pull_pct: a DIFFERENT pre-existing column was
        # already called node_handoff_pct, and a duplicated header name silently
        # shifts every column read by name after it. Fallback keeps older files
        # readable.
        node=f('node_push_pull_pct', f('node_handoff_pct', 0.0)),
        backflow=f('cb_portal_backflow_mgday', 0.0),
        disp=f('cb_inlet_displaced_mgday', 0.0),
        serum_cb=f('serum_cb_mean'), ucb=f('Plasma_uM'),
        # every anchor column, for the gate
        **{c: f(c) for c, _lo, _hi, _s, _p in ANCHORS},
        brp=f('rec_brp_mgday', BRP_DEFAULT), drift=drift,
    )


def integrity(r):
    """Pass/fail on the ledgers alone — independent of any physiological target."""
    fails = []
    if abs(r['cb_bal']) > TOL_CB_BALANCE:
        fails.append(f"cb_balance {r['cb_bal']:+.2f}%")
    if abs(r['seg']) > TOL_SEG_RES:
        fails.append(f"seg_res {r['seg']:.1e}%")
    if abs(r['node']) > TOL_SEG_RES:
        fails.append(f"node_handoff {r['node']:.1e}%")
    if abs(r['backflow']) > TOL_BACKFLOW:
        fails.append(f"backflow {r['backflow']:.2f} mg/day")
    if abs(r['disp']) > TOL_DISPLACED:
        fails.append(f"inlet displacement {r['disp']:.0f} mg/day "
                     f"({100*r['disp']/263.0:.0f}% of production)")
    if abs(r['hep_bal']) > TOL_HEP_BALANCE:
        fails.append(f"intracellular balance {r['hep_bal']:+.2f}%")
    if r['drift'] > TOL_CONVERGED:
        fails.append(f"not converged ({r['drift']:.2f}% drift)")
    return fails


def main(sim_dir='.'):
    paths = sorted(glob.glob(os.path.join(sim_dir, 'bilirubin_diag_S*.csv')))
    if not paths:
        print(f"No bilirubin_diag_S*.csv in {sim_dir!r}.")
        print("Set SweepID in pDictBilirubin.csv and run one scenario per invocation.")
        return 1
    runs = [x for x in (load(p) for p in paths) if x]
    runs.sort(key=lambda r: r['sweep'])

    print(f"\n{len(runs)} scenario(s) from {sim_dir!r}\n")
    hdr = (f"{'scen':>4} {'label':>20} {'inlet':>6} {'t_min':>7} "
           f"{'bile':>8} {'outlet':>8} {'reup':>8} {'closure':>8} "
           f"{'cb_bal':>8} {'hep_bal':>8} {'saw':>6}")
    print(hdr)
    print('-' * len(hdr))
    for r in runs:
        print(f"{r['sweep']:>4} {r['label']:>20} {r['inlet']:>6.3f} "
              f"{r['t']:>7.1f} {r['bile']:>8.1f} {r['outlet']:>8.1f} {r['reup']:>8.1f} "
              f"{r['closure']:>8.4f} {r['cb_bal']:>8.3f} {r['hep_bal']:>8.3f} {r['saw']:>6.3f}")

    print("\nPHYSIOLOGICAL ANCHORS (independent of the ledgers)")
    for r in runs:
        ok, bad = anchors(r)
        lab = f"scen {r['sweep']}" if r['sweep'] >= 0 else 'run'
        if not bad:
            print(f"  {lab}: all {len(ok)} anchors in range")
        else:
            print(f"  {lab}: {len(ok)} in range, {len(bad)} OUT:")
            for b in bad:
                print(f"      {b}")

    print("\nLEDGER INTEGRITY (independent of any physiological target)")
    all_ok = True
    for r in runs:
        f = integrity(r)
        all_ok &= not f
        print(f"  scen {r['sweep']}: {'PASS' if not f else 'FAIL -> ' + '; '.join(f)}")

    # ---- 1. step-size convergence -------------------------------------------
    step = sorted([r for r in runs if r['inlet'] == 0.0 and not r['recirc']],
                  key=lambda r: -r['freq'])
    if len(step) >= 2:
        print("\nSTEP-SIZE CONVERGENCE  (change vs the next-larger step)")
        print(f"  {'dt_s':>5} {'bile':>8} {'d%':>7} {'reup':>8} {'d%':>7} "
              f"{'hep_bal':>8} {'d(pp)':>7} {'saw':>6}")
        prev = None
        for r in step:
            if prev is None:
                print(f"  {r['freq']:>5} {r['bile']:>8.1f} {'--':>7} {r['reup']:>8.1f} "
                      f"{'--':>7} {r['hep_bal']:>8.3f} {'--':>7} {r['saw']:>6.3f}")
            else:
                db = 100.0 * (r['bile'] - prev['bile']) / max(abs(prev['bile']), 1e-12)
                dr = 100.0 * (r['reup'] - prev['reup']) / max(abs(prev['reup']), 1e-12)
                dh = r['hep_bal'] - prev['hep_bal']
                print(f"  {r['freq']:>5} {r['bile']:>8.1f} {db:>+7.2f} {r['reup']:>8.1f} "
                      f"{dr:>+7.2f} {r['hep_bal']:>8.3f} {dh:>+7.3f} {r['saw']:>6.3f}")
            prev = r
        fin = step[-1]
        pen = step[-2]
        moved = max(abs(100.0 * (fin['bile'] - pen['bile']) / max(abs(pen['bile']), 1e-12)),
                    abs(100.0 * (fin['reup'] - pen['reup']) / max(abs(pen['reup']), 1e-12)))
        if moved <= TOL_STEP_MOVE:
            print(f"  -> CONVERGED: {moved:.2f}% between the two smallest steps "
                  f"(<= {TOL_STEP_MOVE}%). Use dt = {pen['freq']} s.")
            if abs(fin['hep_bal']) > TOL_CB_BALANCE:
                print(f"  -> BUT hep_cb_balance_pct is still {fin['hep_bal']:+.2f}% at the "
                      f"smallest step, so the intracellular imbalance is NOT "
                      f"discretisation error. It needs its own diagnosis.")
        else:
            print(f"  -> NOT CONVERGED: {moved:.2f}% between the two smallest steps. "
                  f"Nothing physiological is interpretable yet; go smaller.")

    # ---- 2. boundary integrity at non-zero inlet ----------------------------
    bnd = sorted([r for r in runs if r['inlet'] > 0.0 and not r['recirc']],
                 key=lambda r: r['inlet'])
    if bnd:
        print("\nBOUNDARY INTEGRITY AT NON-ZERO INLET  (the test never previously run)")
        print(f"  {'inlet':>6} {'cb_bal':>8} {'seg_in':>11} {'seg_pl':>11} "
              f"{'node':>11} {'backflow':>9} {'disp':>7}  verdict")
        for r in bnd:
            f = integrity(r)
            print(f"  {r['inlet']:>6.3f} {r['cb_bal']:>8.3f} {r['seg_in']:>11.2e} "
                  f"{r['seg_pl']:>11.2e} {r['node']:>11.2e} {r['backflow']:>9.3f} "
                  f"{r['disp']:>7.2f}  {'PASS' if not f else 'FAIL'}")
        if all(not integrity(r) for r in bnd):
            print("  -> boundary holds across the range. Recirculation may be enabled.")
        else:
            print("  -> boundary FAILS at one or more inlet values. Do NOT enable "
                  "recirculation; a boundary that only balances at zero is untested.")

    # ---- 3. transfer function + offline whole-body fixed point ---------------
    tf = [r for r in runs if not r['recirc']]
    tf = sorted({r['inlet']: r for r in tf}.values(), key=lambda r: r['inlet'])
    if len(tf) >= 3:
        print("\nLOBULE TRANSFER FUNCTION")
        print(f"  {'inlet':>6} {'outlet':>8} {'bile':>8} {'net_export':>11} {'serum_cb':>9}")
        for r in tf:
            print(f"  {r['inlet']:>6.3f} {r['outlet']:>8.1f} {r['bile']:>8.1f} "
                  f"{r['outlet'] - r['portal']:>11.1f} {r['serum_cb']:>9.4f}")
        # Whole-body steady state with no renal sink: net export must be zero.
        # Solve by linear interpolation on the net-export curve. Done OFFLINE so
        # the boundary is never self-referential inside the simulation.
        xs = [r['inlet'] for r in tf]
        ys = [r['outlet'] - r['portal'] for r in tf]
        root = None
        for i in range(len(xs) - 1):
            if (ys[i] > 0) != (ys[i + 1] > 0) and ys[i] != ys[i + 1]:
                root = xs[i] - ys[i] * (xs[i + 1] - xs[i]) / (ys[i + 1] - ys[i])
                break
        bad = [r for r in tf if abs(r['disp']) > TOL_DISPLACED]
        if bad:
            print("\n  TRANSFER FUNCTION NOT USABLE: inlet displacement exceeds "
                  f"{TOL_DISPLACED:.0f} mg/day in {len(bad)} of {len(tf)} scenarios "
                  "(up to "
                  f"{max(abs(r['disp']) for r in bad):.0f}). Conjugate delivered at "
                  "the portal inlet is destroyed before it can be transported, so "
                  "outlet and bile do not reflect the imposed inlet. Fix the inlet "
                  "topology and re-run before reading any fixed point below.")
        print("\n  WHOLE-BODY FIXED POINT (net export = 0, no renal sink)")
        if root is None:
            lo, hi = min(ys), max(ys)
            print(f"    net export does not cross zero over the swept range "
                  f"({lo:+.1f} to {hi:+.1f} mg/day).")
            print(f"    Extend the inlet range; the fixed point lies outside it.")
        else:
            bile = None
            for i in range(len(xs) - 1):
                if xs[i] <= root <= xs[i + 1]:
                    w = (root - xs[i]) / (xs[i + 1] - xs[i])
                    bile = tf[i]['bile'] * (1 - w) + tf[i + 1]['bile'] * w
                    break
            print(f"    predicted plasma conjugate = {root:.4f} uM   "
                  f"(measured human 0.22)")
            if bile is not None:
                print(f"    predicted bile at that point = {bile:.1f} mg/day   "
                      f"(Berk 1969: {tf[0]['brp']:.0f})")
            print("    This is the INTERSECTION of the lobule curve with the systemic")
            print("    mass balance, not a value the model asserted about itself, and")
            print("    not something any parameter was tuned to reproduce.")

    print(f"\nOVERALL: {'all ledgers pass' if all_ok else 'one or more ledgers FAIL — see above'}\n")
    return 0 if all_ok else 2


if __name__ == '__main__':
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else '.'))
