"""
Step 2 - execute the sweep.

For each (sample, arm) this makes a FULL COPY of the CC3D project in its own
folder, patches Bilirubin_Metabolism_V2.xml and pDictBilirubin.csv inside the
copy, and runs CC3D headless there. Your original project is never touched and
no steppable code is modified.

  python lhs_cc3d_run.py                 # run everything not yet done
  python lhs_cc3d_run.py --dry-run       # patch run 0 only, don't launch CC3D
  python lhs_cc3d_run.py --only 0,1,2    # selected run_ids
  python lhs_cc3d_run.py --arms healthy
  python lhs_cc3d_run.py --keep-all      # keep every output file, not just diagnostics
  python lhs_cc3d_run.py --only 0 --arms healthy --steps 400 --tag smoke
                                         # smoke test: short run into _smoke_<arm>_<id>

SWEEP-PLAN (2026-11): run length, CPM seed and timeout now come from the design
row: pilot rows run PILOT_STEPS[arm], every other row runs STEPS, and each row's
cpm_seed is written to <RandomSeed>. The timeout scales with the run length.
Parameters whose "where" is "none" (the dummy) are recorded but applied to nothing.
"""
import argparse, csv, json, os, re, shutil, subprocess, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lhs_config as C
import lhs_sampling as S

# AUDIT-2026-10-26: what changed in this file and why
#  1. A run that hits TIMEOUT_MIN, or ends before the <Steps> in the CC3D XML,
#     is now a FAILED run. Previously any run with >= 50 diag rows was kept,
#     so a timed-out run was scored at whatever MCS it had reached.
#  2. Per-sample warm start (lhs_warmstart.py): each run starts at its own
#     predicted steady state instead of the nominal one. See that file.
#  3. "already done" now checks the finished run used THIS design's values, so
#     results from an older design are never silently reused.
#  4. Old result files (dated run folders, *_diag variants, Dymola) are no longer
#     copied into every run. CC3D copies the run folder again into cc3d_output,
#     so this was ~2 x 40 MB per run.
#  5. run_info.json records rc, wall time, steps, last MCS and the warm start.

HERE   = os.path.dirname(os.path.abspath(__file__))

def _META():
    """name -> prior metadata, from the design actually generated."""
    return json.load(open(os.path.join(HERE, "lhs_design_info.json")))["priors"]
DESIGN = os.path.join(HERE, "lhs_design.csv")
KEEP   = ["bilirubin_diag.csv", "lobule_radial_diag.csv", "zonation_map.csv",
          "flow_diag.csv", "geometry_diag.txt"]

# --- robust delete (clears read-only/hidden flags Windows puts on lock files)
import stat
def _rm_readonly(func, path, _exc):
    try:
        os.chmod(path, stat.S_IWRITE)
        func(path)
    except OSError:
        pass

def rmtree(path):
    if os.path.exists(path):
        shutil.rmtree(path, onerror=_rm_readonly)

# --- patching ----------------------------------------------------------------
def patch_xml(path, overrides):
    """Set <parameter id="X" ... value="Y"/>. Fails loudly if an id is absent."""
    with open(path, "r", encoding="utf-8") as fh:
        txt = fh.read()
    for pid, val in overrides.items():
        pat = re.compile(r'(<parameter\b[^>]*\bid="' + re.escape(pid) + r'"[^>]*?\bvalue=")'
                         r'([^"]*)(")')
        txt, n = pat.subn(lambda m: m.group(1) + repr(float(val)) + m.group(3), txt, count=1)
        if n != 1:
            raise RuntimeError(f"SBML parameter id '{pid}' not found (or not unique) "
                               f"in {os.path.basename(path)}")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(txt)

def patch_pdict(path, overrides):
    """Rewrite Name,Value rows. Appends a row if the key is absent."""
    with open(path, "r", encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    seen, out = set(), []
    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            out.append(line); continue
        parts = line.split(",")
        key = parts[0].strip()
        if key in overrides:
            parts[1] = repr(float(overrides[key]))
            seen.add(key)
            out.append(",".join(parts))
        else:
            out.append(line)
    for k, v in overrides.items():
        if k not in seen:
            out.append(f"{k},{float(v)!r},,LHS,injected by lhs_cc3d_run.py,")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")

def set_run_xml(path, steps, seed):
    """Write <Steps> and (if seed) <RandomSeed> into the CC3D XML of a run copy."""
    with open(path, encoding="utf-8", newline="") as fh:
        x = fh.read()
    x, n = re.subn(r"<Steps>\s*\d+\s*</Steps>", f"<Steps>{int(steps)}</Steps>", x, count=1)
    if n != 1:
        raise RuntimeError(f"no <Steps> in {os.path.basename(path)}")
    x = re.sub(r"[ \t]*<RandomSeed>\s*\d+\s*</RandomSeed>[ \t]*\r?\n?", "", x)
    if seed not in (None, "", 0):
        x, n = re.subn(r"(<Potts>[ \t]*\r?\n)",
                       lambda m: m.group(1) + f"      <RandomSeed>{int(seed)}</RandomSeed>"
                       + ("\r\n" if m.group(1).endswith("\r\n") else "\n"),
                       x, count=1)
        if n != 1:
            raise RuntimeError(f"no <Potts> section in {os.path.basename(path)}")
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write(x)

def read_seed(sim_dir):
    path = os.path.join(sim_dir, getattr(C, "CC3D_XML", "BilirubinLobule.xml"))
    with open(path, encoding="utf-8") as fh:
        m = re.search(r"<RandomSeed>\s*(\d+)\s*</RandomSeed>", fh.read())
    return int(m.group(1)) if m else None

def row_seed(row):
    v = str(row.get("cpm_seed", "") or "").strip()
    return int(float(v)) if v else None

def row_steps(row, arm, override=None):
    """Run length for a design row: --steps, else PILOT_STEPS for pilot rows, else STEPS."""
    if override:
        return int(override)
    if str(row.get("pilot", "0")).strip() in ("1", "1.0", "True", "true"):
        ps = getattr(C, "PILOT_STEPS", {})
        if arm in ps:
            return int(ps[arm])
    steps = int(getattr(C, "STEPS", 0)) or None   # None = keep the project's <Steps>
    if steps and (row.get("role") or "lhs") == "replicate":
        # Replicates run alongside the pilot, before it decides the run length, so they
        # run at the longer candidate length and are scored on their first STEPS MCS
        # (exactly like the pilot runs). Then they are valid whatever the pilot decides.
        steps = max(steps, int(getattr(C, "PILOT_LONGER_STEPS", 0) or 0))
    return steps

def timeout_s(steps):
    """Per-run limit: the larger of TIMEOUT_MIN and steps x TIMEOUT_S_PER_MCS + setup."""
    t = C.TIMEOUT_MIN * 60
    if steps and getattr(C, "TIMEOUT_S_PER_MCS", 0):
        t = max(t, steps * C.TIMEOUT_S_PER_MCS + getattr(C, "TIMEOUT_SETUP_MIN", 30) * 60)
    return t

def prepare(run_dir, params, arm, steps=None, seed=None):
    """Copy the project and patch the copy. Returns (xml_ov, pdict_ov)."""
    rmtree(run_dir)
    if os.path.exists(run_dir):
        raise RuntimeError(f"could not clear old work folder {run_dir} - "
                           f"close any program using files in it")
    # Skip the LHS tooling, earlier results and any run folders, so copies
    # never contain copies. CC3D only needs the model files.
    skip = shutil.ignore_patterns(
        "lhs_*.py", "lhs.bat", "lhs_design*.csv", "lhs_design_info.json",
        "influence_suggested.json", "cc3d_lhs_*", "analysis_log.txt",
        "monodi_results_*", "monodi_screen*", "__pycache__",
        # previous CC3D OUTPUTS - a stale copy would be mistaken for this run's
        *KEEP, "DIAG_sinusoid_paths.csv",
        # Office lock files (~$...) are hidden/read-only and block deletion;
        # documents and media are never needed by CC3D.
        "~$*", "*.docx", "*.doc", "*.pptx", "*.ppt", "*.xlsx", "*.xls",
        "*.pdf", "*.png", "*.jpg", "*.mp4", "*.zip",
        # Sweep Studio app + its build files (STUDIO-PATCH) - never needed by CC3D
        "*.exe", "Sweep Studio", "Studio", "*.backup.*",
        # AUDIT-2026-10-26: earlier results and exports - never read by CC3D
        "bilirubin_diag*", "bilirubin_dia *", "flow_diag*", "lobule_radial_diag*",
        "sin_cell_diag*", "DIAG_percell*", "zonation_map*", "HANDOFF_*",
        "Dymola", "9-*-2026 *", "Hemolysis *", "~WRL*", "*.mat", "*.mo",
        "run_info.json", "_lhs_applied.json",
        os.path.basename(os.path.normpath(C.RUNS_ROOT)))
    shutil.copytree(C.PROJECT_DIR, run_dir, ignore=skip)
    sim = os.path.join(run_dir, C.SIM_SUBDIR)
    where = {k: v["where"] for k, v in _META().items()}

    xml_ov, pdict_ov, unapplied = {}, {}, {}
    for k, v in params.items():
        if where.get(k) == "none":          # the dummy: sampled, applied to nothing
            unapplied[k] = v; continue
        (xml_ov if where[k] == "xml" else pdict_ov)[k] = v
    for xml_name, pdict_name in C.PDICT_MIRRORS.items():
        if xml_name in xml_ov:
            pdict_ov[pdict_name] = xml_ov[xml_name]
    pdict_ov.update(C.ARMS[arm])

    patch_xml(os.path.join(sim, "Bilirubin_Metabolism_V2.xml"), xml_ov)
    patch_pdict(os.path.join(sim, "pDictBilirubin.csv"), pdict_ov)
    cc3d_xml = os.path.join(sim, getattr(C, "CC3D_XML", "BilirubinLobule.xml"))
    if steps is None:
        steps = read_steps(sim)
    set_run_xml(cc3d_xml, steps, seed)

    # AUDIT-2026-10-26: per-sample warm start, solved on the PATCHED copy.
    ws_info = {"ok": False, "why": "WARMSTART off in lhs_config.py"}
    if getattr(C, "WARMSTART", False):
        import lhs_warmstart as W
        ws_ov, ws_info = W.predict(sim, arm, _base_ratio())
        if ws_ov is None:
            raise RuntimeError(f"warm start: {ws_info['why']}")
        patch_pdict(os.path.join(sim, "pDictBilirubin.csv"), ws_ov)
        pdict_ov.update(ws_ov)
    with open(os.path.join(run_dir, "_lhs_applied.json"), "w") as fh:
        json.dump({"arm": arm, "xml": xml_ov, "pdict": pdict_ov,
                   "unapplied": unapplied, "steps": int(steps), "cpm_seed": seed,
                   "model_sha": model_sha(sim), "warmstart": ws_info}, fh, indent=2)
    return xml_ov, pdict_ov

# 2026-11-03: every run is stamped with a short hash of the model code it ran
# (the steppables). A finished run with a missing or different stamp is stale and
# is rerun, so a fix to the model never mixes with results from the old code.
MODEL_FILES = ("BilirubinLobuleSteppables.py",)

def model_sha(sim_dir=None):
    import hashlib
    sim_dir = sim_dir or os.path.join(C.PROJECT_DIR, C.SIM_SUBDIR)
    h = hashlib.sha256()
    for f in MODEL_FILES:
        with open(os.path.join(sim_dir, f), "rb") as fh:
            h.update(fh.read())
    return h.hexdigest()[:12]

_BASE = {}
def _base_ratio():
    """Baseline single-cell BLU:plasma ratio from the ORIGINAL project files."""
    if "r" not in _BASE:
        import lhs_warmstart as W
        _BASE["r"] = W.baseline_ratio(os.path.join(C.PROJECT_DIR, C.SIM_SUBDIR))
    return _BASE["r"]

def read_steps(sim_dir):
    """<Steps> from the CC3D XML in a run copy (the run length CC3D will use)."""
    path = os.path.join(sim_dir, getattr(C, "CC3D_XML", "BilirubinLobule.xml"))
    with open(path, encoding="utf-8") as fh:
        m = re.search(r"<Steps>\s*(\d+)\s*</Steps>", fh.read())
    if not m:
        raise RuntimeError(f"no <Steps> in {path}")
    return int(m.group(1))

def freq_diag(sim_dir):
    """FreqDiagnostics (MCS between diag rows) from the run copy's pDict."""
    with open(os.path.join(sim_dir, "pDictBilirubin.csv"), encoding="utf-8") as fh:
        for line in fh:
            p = line.split(",")
            if p[0].strip() == "FreqDiagnostics":
                return int(float(p[1]))
    return 200

def last_mcs(path):
    """MCS of the last row of a diag CSV, or None."""
    try:
        with open(path, newline="") as fh:
            rows = list(csv.reader(fh))
        i = rows[0].index("MCS")
        return int(float(rows[-1][i])) if len(rows) > 1 else None
    except (OSError, ValueError, IndexError):
        return None

def same_design(out_dir, params, arm, steps=None, seed=None):
    """True if the finished run in out_dir used exactly these sampled values
    (and, when given, this run length and CPM seed)."""
    try:
        with open(os.path.join(out_dir, "_lhs_applied.json")) as fh:
            ap = json.load(fh)
    except (OSError, ValueError):
        return False
    used = dict(ap.get("xml", {})); used.update(ap.get("pdict", {}))
    used.update(ap.get("unapplied", {}))
    if ap.get("arm") != arm:
        return False
    if steps is not None and ap.get("steps") != int(steps):
        return False
    if seed is not None and ap.get("cpm_seed") != seed:
        return False
    if ap.get("model_sha") != model_sha():
        return False
    for k, v in params.items():
        if k not in used or abs(float(used[k]) - v) > 1e-9 * max(1.0, abs(v)):
            return False
    return True

# --- execution ---------------------------------------------------------------
def launch(run_dir, out_dir, limit_s=None):
    # Flags match CC3D 4.x run_script.py:  -i INPUT  -o OUTPUT_DIR  -f FREQ
    # (--noOutput / --maxMCS do NOT exist; the run length comes from the
    #  <Steps> element in the project's XML.) -f 0 = no lattice snapshots.
    cmd = [C.RUNSCRIPT, "-i", os.path.join(run_dir, C.CC3D_FILE),
           "-o", os.path.join(out_dir, "cc3d_output"), "-f", "0"]
    t0 = time.time()
    with open(os.path.join(out_dir, "cc3d_stdout.txt"), "w", encoding="utf-8",
              errors="replace") as log:
        try:
            # When output is redirected to a file, Windows Python defaults to
            # cp1252, which cannot encode characters like the Greek delta the
            # steppable prints -> UnicodeEncodeError kills the run. Forcing
            # UTF-8 fixes this without touching the steppable. (The GUI is
            # unaffected because its console already handles Unicode.)
            env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONUTF8="1")
            p = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, env=env)
            rc = p.wait(timeout=limit_s or C.TIMEOUT_MIN * 60)
        except subprocess.TimeoutExpired:
            # STUDIO-PATCH (2026-10-20): end CC3D as well. subprocess.run's
            # timeout only kills runScript.bat; the CC3D python it started kept
            # running in the background (seen on the 2026-09-22 test run).
            _kill_tree(p)
            rc = "timeout"
    return rc, time.time() - t0

def _kill_tree(p):
    """Kill a process and every process it started."""
    if os.name == "nt":
        subprocess.run(["taskkill", "/PID", str(p.pid), "/T", "/F"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    else:
        p.kill()
    try:
        p.wait(timeout=60)
    except Exception:
        pass

def collect(run_dir, out_dir, keep_all, t_start):
    """Copy outputs CC3D wrote DURING this run. Anything older is stale."""
    sim = os.path.join(run_dir, C.SIM_SUBDIR)
    got, stale = [], []
    for name in (os.listdir(sim) if keep_all else KEEP):
        src = os.path.join(sim, name)
        if not os.path.isfile(src):
            continue
        if os.path.getmtime(src) < t_start - 2:
            stale.append(name); continue
        shutil.copy2(src, os.path.join(out_dir, name)); got.append(name)
    return got, stale

def diag_rows(path):
    try:
        with open(path) as fh:
            return max(sum(1 for _ in fh) - 1, 0)
    except OSError:
        return 0

def tail(path, n=25):
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            return "".join(fh.readlines()[-n:])
    except OSError:
        return "(no cc3d_stdout.txt)"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--only", default=None)
    ap.add_argument("--arms", default=None)
    ap.add_argument("--keep-all", action="store_true")
    ap.add_argument("--steps", type=int, default=None,
                    help="override the run length (smoke tests)")
    ap.add_argument("--tag", default="",
                    help="prefix for output folders, e.g. smoke -> _smoke_<arm>_<id>")
    a = ap.parse_args()
    if a.tag and not re.fullmatch(r"[A-Za-z0-9]+", a.tag):
        sys.exit("--tag must be letters/digits only")

    if not os.path.isfile(DESIGN):
        sys.exit("lhs_design.csv missing - run lhs_cc3d_design.py first.")
    for path, what in ((C.PROJECT_DIR, "PROJECT_DIR"), (C.RUNSCRIPT, "RUNSCRIPT")):
        if not os.path.exists(path):
            sys.exit(f"{what} does not exist: {path}")
    if not os.path.isfile(os.path.join(C.PROJECT_DIR, C.CC3D_FILE)):
        cands = [f for f in os.listdir(C.PROJECT_DIR) if f.lower().endswith(".cc3d")]
        sys.exit(f"{C.CC3D_FILE} not found in {C.PROJECT_DIR}"
                 + (f"\n.cc3d files there: {', '.join(cands)} -> set CC3D_FILE"
                    if cands else "\nNo .cc3d file there - check PROJECT_DIR"))
    proj = os.path.normcase(os.path.abspath(C.PROJECT_DIR))
    runs = os.path.normcase(os.path.abspath(C.RUNS_ROOT))
    if runs == proj or runs.startswith(proj + os.sep):
        sys.exit(f"RUNS_ROOT is inside PROJECT_DIR:\n  {C.RUNS_ROOT}\n"
                 f"Every run copies the project, so copies would nest without "
                 f"limit. Set RUNS_ROOT outside it, e.g. C:\\CC3D_LHS_runs")

    with open(DESIGN) as fh:
        rows = list(csv.DictReader(fh))
    names = [n for n in _META() if n in rows[0]]
    by_id = {int(r["run_id"]): r for r in rows}
    only = {int(x) for x in a.only.split(",")} if a.only else None
    arms = a.arms.split(",") if a.arms else C.ARMS_TO_RUN
    for arm in arms:
        if arm not in C.ARMS:
            sys.exit(f"unknown arm '{arm}'; known: {', '.join(C.ARMS)}")

    os.makedirs(C.RUNS_ROOT, exist_ok=True)
    todo = [(int(r["run_id"]), arm) for r in rows for arm in arms
            if only is None or int(r["run_id"]) in only]
    print(f"{len(todo)} runs queued -> {C.RUNS_ROOT}\n")

    for rid, arm in todo:
        row = by_id[rid]
        params = {n: float(row[n]) for n in names}
        steps = row_steps(row, arm, a.steps)
        seed = row_seed(row)
        pre = f"_{a.tag}_" if a.tag else ""
        out_dir = os.path.join(C.RUNS_ROOT, f"{pre}{arm}_{rid:04d}")
        if a.tag:
            rmtree(out_dir)            # tagged runs (smoke tests) are always fresh
        if os.path.isfile(os.path.join(out_dir, "bilirubin_diag.csv")):
            if same_design(out_dir, params, arm, steps, seed):
                print(f"[{arm} {rid}] already done, skipping"); continue
            # AUDIT-2026-10-26: never reuse a result from a different design.
            stale = out_dir + f"_STALE_{int(time.time())}"
            os.replace(out_dir, stale)
            print(f"[{arm} {rid}] previous result used a different design or older "
                  f"model code - moved to {os.path.basename(stale)}, re-running")
        work = os.path.join(C.RUNS_ROOT, f"_work_{pre.strip('_') + '_' if pre else ''}{arm}_{rid:04d}")
        os.makedirs(out_dir, exist_ok=True)
        try:
            prepare(work, params, arm, steps, seed)
        except Exception as e:
            print(f"[{arm} {rid}] PATCH FAILED: {e}")
            with open(os.path.join(out_dir, "_error.txt"), "w") as fh:
                fh.write(str(e))
            continue
        if a.dry_run:
            print(f"[{arm} {rid}] patched at {work} (dry run, CC3D not launched)")
            print(open(os.path.join(work, "_lhs_applied.json")).read())
            return
        steps = read_steps(os.path.join(work, C.SIM_SUBDIR))
        limit = timeout_s(steps)
        print(f"[{arm} {rid}] starting: {steps} MCS, CPM seed "
              f"{seed if seed is not None else 'random'}, time limit {limit/60:.0f} min",
              flush=True)
        t_start = time.time()
        rc, secs = launch(work, out_dir, limit)
        got, stale = collect(work, out_dir, a.keep_all, t_start)
        shutil.copy2(os.path.join(work, "_lhs_applied.json"), out_dir)
        diag = os.path.join(out_dir, "bilirubin_diag.csv")
        nrows = diag_rows(diag)
        mcs_end = last_mcs(diag)
        # AUDIT-2026-10-26: complete = not timed out AND reached <Steps>
        # (the last diag row is written at most one FreqDiagnostics before the end).
        complete = (rc != "timeout" and mcs_end is not None
                    and mcs_end >= steps - freq_diag(os.path.join(work, C.SIM_SUBDIR)))
        with open(os.path.join(out_dir, "run_info.json"), "w") as fh:
            json.dump({"arm": arm, "run_id": rid, "rc": rc, "wall_min": secs / 60,
                       "steps": steps, "last_mcs": mcs_end, "diag_rows": nrows,
                       "complete": complete, "cpm_seed": seed,
                       "model_sha": model_sha(os.path.join(work, C.SIM_SUBDIR)),
                       "role": row.get("role", "lhs"), "batch": row.get("batch", ""),
                       "pilot": row.get("pilot", "0"), "tag": a.tag,
                       "timeout_min": limit / 60,
                       "freq_diag": freq_diag(os.path.join(work, C.SIM_SUBDIR)),
                       "mcs_per_hour": (mcs_end or 0) / max(secs / 3600, 1e-9)},
                      fh, indent=2)
        # short smoke tests cannot have require_rows rows; ask for what fits
        # CC3D runs MCS 0 .. steps-1, so the last diag row is the last multiple of
        # FreqDiagnostics BELOW steps: 10,000 MCS -> rows 200..9,800 = 49 rows
        need_rows = min(C.VALIDITY["require_rows"],
                        max(1, (steps - 1) // freq_diag(os.path.join(work, C.SIM_SUBDIR))))
        ok = ("bilirubin_diag.csv" in got and nrows >= need_rows and complete)
        if ok:
            rmtree(work)
            print(f"[{arm} {rid}] rc={rc} {secs/60:.1f} min OK "
                  f"({nrows} diag rows to MCS {mcs_end}, {len(got)} files)")
        else:
            # Leave the work folder in place for inspection; remove the
            # partial output so a restart retries this run.
            why = ("no diag file written" if "bilirubin_diag.csv" not in got
                   else f"TIMED OUT at {limit/60:.0f} min (reached MCS {mcs_end} of {steps})"
                   if rc == "timeout"
                   else f"ended at MCS {mcs_end} of {steps}" if not complete
                   else f"only {nrows} diag rows")
            print(f"[{arm} {rid}] rc={rc} {secs/60:.1f} min FAILED: {why}"
                  + (f" (ignored stale: {', '.join(stale)})" if stale else ""))
            print(f"    work folder kept: {work}")
            print("    ---- last lines of cc3d_stdout.txt ----")
            print("    " + tail(os.path.join(out_dir, "cc3d_stdout.txt")).replace("\n", "\n    "))
            os.replace(out_dir, out_dir + f"_FAILED_{int(time.time())}")
            if only is not None and len(todo) <= 2:
                return

if __name__ == "__main__":
    main()
