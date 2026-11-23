"""Step 1 - build the LHS design. Run once; writes lhs_design.csv next to this file.

SWEEP-PLAN (2026-11): the design is a nested ("sliced") Latin hypercube of
N_BATCHES_MAX batches of N_PER_BATCH samples (each batch alone and all batches
together are Latin hypercubes), so the sweep can stop after batch 1 if the
pre-registered stop rule is met. Extra columns:
  role      lhs | replicate
  batch     1, 2, ... for lhs rows; 0 for replicates
  pilot     1 = run long first to measure the accuracy of short runs (random,
            PILOT_SEED, chosen from batch 1 before any result exists)
  cpm_seed  <RandomSeed> for the CPM in that run
Replicate rows (run_id REPLICATE_ID0..) hold every parameter at baseline and
differ only in cpm_seed: they measure geometry noise.
"""
import os as _os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    _os.environ.setdefault(_v, "1")   # tiny matrices: many BLAS threads only slow them down
import csv, datetime, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lhs_config as C
import lhs_sampling as S
import lhs_priors as PR

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    import faulthandler, time as _t
    # if anything stalls, print where (every 45 s) instead of sitting silent
    faulthandler.dump_traceback_later(45, repeat=True, file=sys.stdout)
    # numpy's BLAS crashes this Python on some PCs; test it in a separate process
    import subprocess
    chk = subprocess.run([sys.executable, "-c", "import numpy as np; "
                          "np.corrcoef(np.random.rand(120, 21), rowvar=False); print('ok')"],
                         capture_output=True, text=True, timeout=300)
    print(f"numpy {np.__version__}; matrix library "
          + ("works" if chk.returncode == 0 else
             f"CRASHES (exit {chk.returncode & 0xFFFFFFFF:#x}) - the sweep scripts avoid it"),
          flush=True)
    print("building the nested Latin hypercube design ...", flush=True)
    n_b = int(getattr(C, "N_BATCHES_MAX", 1))
    n_per = int(getattr(C, "N_PER_BATCH", C.N_SAMPLES))
    if n_per * n_b != C.N_SAMPLES:
        sys.exit(f"N_SAMPLES ({C.N_SAMPLES}) must equal N_PER_BATCH x N_BATCHES_MAX "
                 f"({n_per} x {n_b})")
    names, cols, u, meta, batch, worst = S.build_sliced(
        n_per, n_b, C.SEED, link_mrp2=C.LINK_MRP2, mrp2_ratio=C.MRP2_RATIO, verbose=True)
    out_names = list(cols)
    base = {k: v["baseline"] for k, v in meta.items()}
    seed_cpm = int(getattr(C, "RANDOM_SEED_CPM", 0)) or ""

    rng = np.random.default_rng(int(getattr(C, "PILOT_SEED", 0)))
    b1 = [i for i in range(C.N_SAMPLES) if batch[i] == 1]
    n_pilot = min(int(getattr(C, "PILOT_PER_ARM", 0)), len(b1))
    pilot = set(int(x) for x in rng.choice(b1, n_pilot, replace=False)) if n_pilot else set()

    rows = []
    for i in range(C.N_SAMPLES):
        p = {n: float(cols[n][i]) for n in out_names}
        row = {"run_id": i, "role": "lhs", "batch": int(batch[i]),
               "pilot": int(i in pilot), "cpm_seed": seed_cpm}
        for k in sorted(p):
            row[k] = p[k]
            row[f"fold_{k}"] = p[k] / base[k]
        for j, n in enumerate(names):
            row[f"u_{n}"] = float(u[i, j])
        rows.append(row)
    rep_ids = []
    for k, sd in enumerate(getattr(C, "REPLICATE_SEEDS", [])):
        rid = int(getattr(C, "REPLICATE_ID0", 9001)) + k
        rep_ids.append(rid)
        row = {"run_id": rid, "role": "replicate", "batch": 0, "pilot": 0, "cpm_seed": int(sd)}
        for kname in sorted(out_names):
            row[kname] = float(base[kname])
            row[f"fold_{kname}"] = 1.0
        for n in names:
            row[f"u_{n}"] = ""
        rows.append(row)

    fieldnames = list(rows[0])
    with open(os.path.join(HERE, "lhs_design.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames); w.writeheader(); w.writerows(rows)
    info = {"n": C.N_SAMPLES, "seed": C.SEED, "link_mrp2": C.LINK_MRP2,
            "arms": C.ARMS_TO_RUN, "swept": out_names, "priors": meta,
            "trunc_sd": PR.TRUNC_SD,
            "plan": {"n_per_batch": n_per, "n_batches": n_b,
                     "worst_input_rank_corr": round(worst, 4),
                     "pilot_ids": sorted(pilot), "replicate_ids": rep_ids,
                     "cpm_seed": seed_cpm,
                     "dummy": getattr(C, "DUMMY_PARAMETER", None),
                     "built": datetime.datetime.now().isoformat(timespec="seconds")}}
    with open(os.path.join(HERE, "lhs_design_info.json"), "w") as fh:
        json.dump(info, fh, indent=2, default=float)

    print(f"{C.N_SAMPLES} samples x {len(out_names)} parameters, "
          f"{n_b} nested batches of {n_per}")
    print(f"worst rank correlation between two inputs: {worst:.3f}")
    print(f"pilot samples (batch 1, seed {getattr(C, 'PILOT_SEED', '-')}): "
          f"{', '.join(map(str, sorted(pilot))) or 'none'}")
    print(f"seed replicates: run_ids {', '.join(map(str, rep_ids)) or 'none'}")
    print(f"arms: {', '.join(C.ARMS_TO_RUN)}  ->  "
          f"{C.N_SAMPLES * len(C.ARMS_TO_RUN)} LHS runs + "
          f"{len(rep_ids) * len(C.ARMS_TO_RUN)} replicate runs\n")
    print(f"{'parameter':22s} {'class':16s} {'dist':11s} {'sampled range':>24s} infl")
    for n, cls, dist, val, rng_, infl, _note in S.describe():
        if n not in cols and dist != "fixed":
            continue
        if dist == "fixed":
            print(f"{n:22s} {cls:16s} {'FIXED':11s} {str(val):>24s}  -")
        else:
            a = cols[n]
            print(f"{n:22s} {cls:16s} {dist:11s} "
                  f"{a.min():10.4g} - {a.max():<10.4g} {infl:.1f}")
    print("\nwrote lhs_design.csv, lhs_design_info.json")


if __name__ == "__main__":
    main()
