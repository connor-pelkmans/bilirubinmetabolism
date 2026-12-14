"""Coupling-step convergence study (2026-12-14).

Runs selected design points with a different SBML coupling interval
(FreqSBML) WITHOUT touching any pre-registered file. lhs_cc3d_run.py already
copies the project into a per-run work folder and patches pDictBilirubin.csv
there; this wrapper only adds FreqSBML to that copy. The master folder, the
model hash and every sweep result are left exactly as they are.

Usage (one design point, one step size):
  python -u lhs_convergence.py --freq 1 --only 10 --arms healthy --steps 6000 --tag conv1

Output goes to C:\\CC3D_LHS_runs\\_<tag>_<arm>_<id>, separate from the sweep.
"""
import ctypes, json, os, sys

import lhs_cc3d_run as R
import lhs_config as C


def _take(argv, flag):
    if flag not in argv:
        sys.exit(f"{flag} N is required")
    i = argv.index(flag)
    v = argv[i + 1]
    del argv[i:i + 2]
    return v


FREQ = int(_take(sys.argv, "--freq"))
if FREQ < 1:
    sys.exit("--freq must be >= 1")

# C: has under 1% free (3.67 GB of 475 GB on 2026-12-14) while E: (DATA) is
# nearly empty, so this study writes its work copies and outputs to E:.
# In memory only: lhs_config.py and the production RUNS_ROOT are untouched.
C.RUNS_ROOT = r"E:\CC3D_convergence"

# A smaller coupling step means more SBML solves per MCS. The pre-registered
# time limit assumes FreqSBML=5, so scale it here (in memory only) or the
# 1-second runs would be killed as timeouts.
C.TIMEOUT_S_PER_MCS = C.TIMEOUT_S_PER_MCS * max(1.0, 5.0 / FREQ) * 1.5

# Keep Windows from sleeping while this process (and the CC3D run it waits on)
# is alive. Released automatically when the process exits.
try:
    ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)
except Exception:
    pass

_prepare = R.prepare


def prepare(run_dir, params, arm, steps=None, seed=None):
    xml_ov, pdict_ov = _prepare(run_dir, params, arm, steps, seed)
    sim = os.path.join(run_dir, C.SIM_SUBDIR)
    R.patch_pdict(os.path.join(sim, "pDictBilirubin.csv"), {"FreqSBML": FREQ})
    p = os.path.join(run_dir, "_lhs_applied.json")
    with open(p) as fh:
        d = json.load(fh)
    d["pdict"]["FreqSBML"] = FREQ
    d["convergence_study"] = {"FreqSBML": FREQ, "dt_coupling_s": FREQ * 1.0}
    with open(p, "w") as fh:
        json.dump(d, fh, indent=2)
    pdict_ov["FreqSBML"] = FREQ
    print(f"[convergence] FreqSBML={FREQ} patched into work copy only", flush=True)
    return xml_ov, pdict_ov


R.prepare = prepare

if __name__ == "__main__":
    R.main()
