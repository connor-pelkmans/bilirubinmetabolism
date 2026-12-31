"""Compare the cap-ON and cap-OFF runs of the reuptake-cap pilot.

  python compare_cap_pilot.py [--root E:\\CC3D_cap_pilot] [--window 5]

Reads bilirubin_diag.csv from each pair, takes the mean of the last --window
diagnostic rows (default 5 = the last 1,000 MCS at FreqDiagnostics 200), and
applies the criteria written in README.md BEFORE the runs were made.
Writes cap_pilot_comparison.csv next to the runs. Verdicts:
  PASS   meets the criterion
  REVIEW between the noise bar and the break bar; look at the traces
  FAIL   breaks the criterion
"""
import csv, os, sys

PAIRS = [("healthy", 21), ("healthy", 10), ("gilbert", 41)]
NOISE = 0.6      # percent: seed noise (batch 1 replicates, sweep-scale scoring)
BREAK = 5.0      # percent: the failed Dec 8 variant moved these by 50-300%

PHYSICS = ["serum_ucb_mean", "bmg_frac_inst_pct", "systemic_CB_uM",
           "cell_bmg_pct", "v_BMG_reuptake_realized"]
LEDGER = "hep_cb_balance_pct"
CLOSURE = "rec_closure"
SHOW = PHYSICS + [LEDGER, CLOSURE, "reup_realized_frac", "cb_return_failed_pct",
                  "reflux_frac_pct", "serum_bmg_pct"]


def args():
    a = sys.argv[1:]
    def take(f, d):
        if f in a:
            i = a.index(f); v = a[i + 1]; del a[i:i + 2]; return v
        return d
    return take("--root", r"E:\CC3D_cap_pilot"), int(take("--window", "5"))


def load(path, window):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    rows = rows[-window:]
    out = {}
    for k in rows[0]:
        try:
            out[k] = sum(float(r[k]) for r in rows) / len(rows)
        except (ValueError, TypeError):
            pass
    return out, len(rows)


def rel(a, b):
    return 100.0 * (a - b) / abs(b) if b else float("nan")


def main():
    root, window = args()
    table, verdicts = [], []
    for arm, rid in PAIRS:
        off_p = os.path.join(root, f"_capoff_{arm}_{rid:04d}", "bilirubin_diag.csv")
        on_p = os.path.join(root, f"_capon_{arm}_{rid:04d}", "bilirubin_diag.csv")
        if not (os.path.isfile(off_p) and os.path.isfile(on_p)):
            print(f"[{arm} {rid}] missing run(s): "
                  f"off={'ok' if os.path.isfile(off_p) else 'MISSING'} "
                  f"on={'ok' if os.path.isfile(on_p) else 'MISSING'}")
            continue
        off, n1 = load(off_p, window)
        on, n2 = load(on_p, window)
        print(f"\n=== {arm} design point {rid}  (last {n1}/{n2} rows) ===")
        print(f"{'column':26s}{'cap OFF':>14s}{'cap ON':>14s}{'change %':>11s}")
        for k in SHOW:
            if k in off and k in on:
                print(f"{k:26s}{off[k]:14.4g}{on[k]:14.4g}{rel(on[k], off[k]):11.2f}")
                table.append([arm, rid, k, off[k], on[k], rel(on[k], off[k])])
        # 1. ledger closes
        if LEDGER in on:
            v = "PASS" if abs(on[LEDGER]) < 0.1 else (
                "REVIEW" if abs(on[LEDGER]) < 1.0 else "FAIL")
            verdicts.append((arm, rid, f"{LEDGER} |on| < 0.1%", v,
                             f"off {off.get(LEDGER, float('nan')):.3f} -> on {on[LEDGER]:.3f}"))
        # 2. net clearance budget
        if CLOSURE in on:
            v = "PASS" if on[CLOSURE] >= 0.80 and on[CLOSURE] >= off.get(CLOSURE, 0) else "FAIL"
            verdicts.append((arm, rid, f"{CLOSURE} >= 0.80 and not worse", v,
                             f"off {off.get(CLOSURE, float('nan')):.3f} -> on {on[CLOSURE]:.3f}"))
        # 3. physics did not move
        for k in PHYSICS:
            if k in off and k in on:
                d = abs(rel(on[k], off[k]))
                v = "PASS" if d <= NOISE else ("REVIEW" if d <= BREAK else "FAIL")
                verdicts.append((arm, rid, f"{k} change <= {NOISE}%", v, f"{d:.2f}%"))
    print("\n=== verdicts ===")
    for arm, rid, crit, v, note in verdicts:
        print(f"{arm:8s}{rid:>4d}  {v:7s}{crit:45s}{note}")
    out = os.path.join(root, "cap_pilot_comparison.csv")
    if table:
        with open(out, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["arm", "run_id", "column", "cap_off", "cap_on", "change_pct"])
            w.writerows(table)
        print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
