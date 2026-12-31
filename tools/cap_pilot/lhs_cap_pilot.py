"""Reuptake-cap pilot (set up 2026-12-31).

Runs ONE design point / arm with the damped reuptake cap either ON
(ReupSupplyDamp = 0.2) or OFF (ReupSupplyDamp = 0), using the SAME current
steppables in both cases, so the pair differs only in the cap.

No pre-registered file is touched. lhs_cc3d_run.py already copies the project
into a per-run work folder; this wrapper only (a) drops the repo's current
steppables into that COPY and (b) sets ReupSupplyDamp in the copy's pDict.
The master Simulation folder, the sweep model hash (e699cee1168d) and every
sweep result stay exactly as they are.

Why the cap-OFF run uses the new code: with ReupSupplyDamp = 0 the per-cell
fraction stays at 1.0 and the added lines are inert, so it is a same-code,
same-seed, same-length control. Do not compare the cap-ON run against the old
15,000-MCS batch 1 numbers: different run length.

Usage (copy this file next to lhs_cc3d_run.py, or run it from tools/cap_pilot
with lhs_*.py on the path):
  python -u lhs_cap_pilot.py --cap on  --only 21 --arms healthy --steps 3000
  python -u lhs_cap_pilot.py --cap off --only 21 --arms healthy --steps 3000

Optional: --steppables PATH (default: ..\\..\\model\\BilirubinLobuleSteppables.py
relative to this file), --root PATH (default E:\\CC3D_cap_pilot).
Output: <root>\\_capon_<arm>_<id>  and  <root>\\_capoff_<arm>_<id>.
"""
import ctypes, hashlib, json, os, shutil, sys

import lhs_cc3d_run as R
import lhs_config as C

HERE = os.path.dirname(os.path.abspath(__file__))
EXPECTED_SHA = "3288c3dadb2a"      # repo HEAD steppables at set-up time


def _take(argv, flag, default=None):
    if flag not in argv:
        if default is None:
            sys.exit(f"{flag} is required")
        return default
    i = argv.index(flag)
    v = argv[i + 1]
    del argv[i:i + 2]
    return v


CAP = _take(sys.argv, "--cap")
if CAP not in ("on", "off"):
    sys.exit("--cap must be 'on' or 'off'")
STEPPABLES = os.path.abspath(_take(
    sys.argv, "--steppables",
    os.path.join(HERE, "..", "..", "model", "BilirubinLobuleSteppables.py")))
ROOT = _take(sys.argv, "--root", r"E:\CC3D_cap_pilot")
DAMP = 0.2 if CAP == "on" else 0.0

if not os.path.isfile(STEPPABLES):
    sys.exit(f"steppables not found: {STEPPABLES}")
with open(STEPPABLES, "rb") as fh:
    _data = fh.read()
SHA = hashlib.sha256(_data).hexdigest()[:12]
if b"REUP_DAMP" not in _data:
    sys.exit("these steppables have no REUP_DAMP, so there is no cap to switch")
if SHA != EXPECTED_SHA:
    print(f"[cap pilot] WARNING: steppables hash {SHA} is not the expected "
          f"{EXPECTED_SHA}; the result describes THESE steppables.", flush=True)

# In memory only; the production RUNS_ROOT in lhs_config.py is untouched.
# E: is used because C: was under 1% free on 14 Dec.
C.RUNS_ROOT = ROOT

# Keep Windows awake while this process (and the CC3D run it waits on) is alive.
try:
    ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)
except Exception:
    pass

_prepare = R.prepare


def prepare(run_dir, params, arm, steps=None, seed=None):
    xml_ov, pdict_ov = _prepare(run_dir, params, arm, steps, seed)
    sim = os.path.join(run_dir, C.SIM_SUBDIR)
    shutil.copy2(STEPPABLES, os.path.join(sim, "BilirubinLobuleSteppables.py"))
    R.patch_pdict(os.path.join(sim, "pDictBilirubin.csv"), {"ReupSupplyDamp": DAMP})
    p = os.path.join(run_dir, "_lhs_applied.json")
    with open(p) as fh:
        d = json.load(fh)
    d["pdict"]["ReupSupplyDamp"] = DAMP
    d["model_sha"] = R.model_sha(sim)
    d["cap_pilot"] = {"cap": CAP, "ReupSupplyDamp": DAMP,
                      "steppables": STEPPABLES, "steppables_sha": SHA}
    with open(p, "w") as fh:
        json.dump(d, fh, indent=2)
    pdict_ov["ReupSupplyDamp"] = DAMP
    print(f"[cap pilot] cap {CAP.upper()}  ReupSupplyDamp={DAMP}  steppables {SHA} "
          f"copied into the work copy only", flush=True)
    return xml_ov, pdict_ov


R.prepare = prepare

if __name__ == "__main__":
    R.main()
