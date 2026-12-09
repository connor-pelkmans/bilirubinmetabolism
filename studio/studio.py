#!/usr/bin/env python3
"""
Bilirubin Studio
================
One app for the CC3D bilirubin lobule project:
  * Runs        single CC3D runs (any condition, run length, parameter
                overrides) executed in a private copy of the project
  * Lobule      CC3D-Player-style view of the cell lattice, coloured by cell
                type or by per-cell bilirubin, with a time slider
  * Charts      any run's diagnostics against the target bands
  * Sweep       the LHS uncertainty sweep (lhs_*.py), several runs at once
  * Pipeline    screen -> design -> test -> analyse
  * Targets & priors, Results, Settings & tools

Architecture: a small local web server (127.0.0.1 only, token-protected)
serves a single-page interface that opens in its own app window using the
Edge engine built into Windows. All model work is done by CompuCell3D's own
Python, exactly as before. Runs log to files, so they survive the window -
or the app - closing.

Standard library + numpy.
"""
import ast
import fnmatch
import base64
import collections
import csv
import datetime as dt
import glob
import json
import math
import os
import re
import runpy
import secrets
import shutil
import signal
import struct
import subprocess
import sys
import threading
import time
import traceback
import urllib.parse
import urllib.request
import zlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

try:
    import numpy as np
    HAVE_NP = True
except Exception:                                   # pragma: no cover
    np = None
    HAVE_NP = False

APP_NAME = "Bilirubin Studio"
APP_VERSION = "2.9"
IS_WIN = os.name == "nt"
NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0)


# ==========================================================================
# small utilities
# ==========================================================================
def app_dir():
    if getattr(sys, "frozen", False):
        return os.path.dirname(os.path.abspath(sys.executable))
    return os.path.dirname(os.path.abspath(__file__))


def settings_file():
    base = os.environ.get("APPDATA") or os.path.join(os.path.expanduser("~"), ".config")
    d = os.path.join(base, "BilirubinStudio")
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, "settings.json")


def load_settings():
    try:
        with open(settings_file(), encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return {}


def save_settings(s):
    try:
        with open(settings_file(), "w", encoding="utf-8") as fh:
            json.dump(s, fh, indent=2)
    except Exception:
        pass


def fmt_dur(sec):
    if sec is None or not math.isfinite(sec):
        return "–"
    sec = int(sec)
    if sec < 60:
        return f"{sec}s"
    m, s = divmod(sec, 60)
    if m < 60:
        return f"{m}m {s:02d}s"
    h, m = divmod(m, 60)
    if h < 48:
        return f"{h}h {m:02d}m"
    d, h = divmod(h, 24)
    return f"{d}d {h}h"


def fmt_num(v, digits=3):
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "–"
    a = abs(v)
    if a != 0 and (a < 1e-3 or a >= 1e5):
        return f"{v:.{digits - 1}e}"
    return f"{v:.{digits}g}"


def short_path(p, n=70):
    p = str(p or "")
    if len(p) <= n:
        return p
    keep = n - 3
    return p[:keep // 3] + "…" + p[-(keep - keep // 3):]


def fmt_when(ts):
    if not ts:
        return "–"
    return dt.datetime.fromtimestamp(ts).strftime("%b %d, %H:%M")


def mtime(path):
    try:
        return os.path.getmtime(path)
    except OSError:
        return None


def open_path(path):
    try:
        if IS_WIN:
            os.startfile(path)                       # noqa: E1101
        elif sys.platform == "darwin":
            subprocess.Popen(["open", path])
        else:
            subprocess.Popen(["xdg-open", path])
    except Exception as e:
        return str(e)
    return None


def rmtree(path):
    def _onerr(func, p, _exc):
        try:
            os.chmod(p, 0o666)
            func(p)
        except OSError:
            pass
    if os.path.exists(path):
        shutil.rmtree(path, onerror=_onerr)


def parse_id_spec(spec, valid_ids):
    """'all' | '0-9, 15, 20-22' -> sorted list of ids present in the design."""
    spec = (spec or "").strip().lower()
    valid = set(valid_ids)
    if spec in ("", "all", "*"):
        return sorted(valid)
    out = set()
    for part in spec.replace(";", ",").split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            out.update(range(int(a), int(b) + 1))
        else:
            out.add(int(part))
    return sorted(out & valid)


def backup_name(path):
    """lhs_config.py -> lhs_config.backup.py (keeps lhs_* names so the run
    script's copy filter skips it)."""
    stem, ext = os.path.splitext(path)
    return f"{stem}.backup{ext}"


def read_steps(xml):
    try:
        with open(xml, encoding="utf-8", errors="replace") as fh:
            m = re.search(r"<Steps>\s*(\d+)\s*</Steps>", fh.read())
        return int(m.group(1)) if m else None
    except (OSError, TypeError):
        return None


def write_steps(xml, n, backup=True):
    with open(xml, encoding="utf-8") as fh:
        txt = fh.read()
    new = re.sub(r"<Steps>\s*\d+\s*</Steps>", f"<Steps>{int(n)}</Steps>", txt, count=1)
    if backup:
        shutil.copy2(xml, backup_name(xml))
    with open(xml, "w", encoding="utf-8") as fh:
        fh.write(new)


def keep_awake(on):
    """Stop Windows sleeping while runs are active (screen may still turn off)."""
    if not IS_WIN:
        return
    try:
        import ctypes
        ES_CONTINUOUS, ES_SYSTEM_REQUIRED = 0x80000000, 0x00000001
        ctypes.windll.kernel32.SetThreadExecutionState(
            ES_CONTINUOUS | (ES_SYSTEM_REQUIRED if on else 0))
    except Exception:
        pass


# ==========================================================================
# process control
# ==========================================================================
def child_env():
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONUTF8"] = "1"
    env["PYTHONUNBUFFERED"] = "1"
    return env


def kill_tree(pid):
    """End a process AND everything it started (CC3D included)."""
    if pid is None:
        return
    if IS_WIN:
        subprocess.run(["taskkill", "/PID", str(pid), "/T", "/F"],
                       stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, creationflags=NO_WINDOW)
    else:
        try:
            os.killpg(os.getpgid(pid), signal.SIGTERM)
            time.sleep(0.5)
            os.killpg(os.getpgid(pid), signal.SIGKILL)
        except Exception:
            try:
                os.kill(pid, signal.SIGKILL)
            except Exception:
                pass


class Job:
    """A child process whose output goes straight to a log file, so it keeps
    running safely even if the app is closed."""

    def __init__(self, cmd, cwd, logpath, label=""):
        self.cmd, self.cwd, self.logpath, self.label = cmd, cwd, logpath, label
        self.proc = None
        self.rc = None
        self.t0 = None
        self.t1 = None
        self.stopped = False

    def start(self):
        os.makedirs(os.path.dirname(self.logpath), exist_ok=True)
        fh = open(self.logpath, "w", encoding="utf-8", errors="replace")
        fh.write(f"# {self.label}\n# started {dt.datetime.now():%Y-%m-%d %H:%M:%S}\n"
                 f"# cwd {self.cwd}\n# cmd {' '.join(self.cmd)}\n\n")
        fh.flush()
        kw = dict(cwd=self.cwd, stdout=fh, stderr=subprocess.STDOUT,
                  stdin=subprocess.DEVNULL, env=child_env())
        if IS_WIN:
            kw["creationflags"] = NO_WINDOW | subprocess.CREATE_NEW_PROCESS_GROUP
        else:
            kw["start_new_session"] = True
        self.t0 = time.time()
        try:
            self.proc = subprocess.Popen(self.cmd, **kw)
        finally:
            fh.close()
        return self

    @property
    def running(self):
        if self.proc is None:
            return False
        if self.proc.poll() is None:
            return True
        if self.rc is None:
            self.rc = self.proc.returncode
            self.t1 = time.time()
        return False

    def stop(self):
        if self.proc is not None and self.proc.poll() is None:
            self.stopped = True
            kill_tree(self.proc.pid)


class LogTail:
    """Incrementally read a growing text file."""

    def __init__(self, path):
        self.path, self.pos = path, 0

    def read_new(self):
        try:
            with open(self.path, "r", encoding="utf-8", errors="replace") as fh:
                fh.seek(self.pos)
                s = fh.read()
                self.pos = fh.tell()
                return s
        except OSError:
            return ""


# ==========================================================================
# diagnostics files
# ==========================================================================
class Diag:
    TIME_COLS = ("simtime_min", "sim_time_min", "time_min")

    def __init__(self, header, cols):
        self.header = header
        self.cols = cols
        self.n = len(cols[header[0]]) if header else 0
        self.tcol = next((c for c in self.TIME_COLS if c in cols), None)

    def t(self):
        if self.tcol:
            return self.cols[self.tcol]
        return list(range(self.n))

    def last(self, col):
        for v in reversed(self.cols.get(col, [])):
            if math.isfinite(v):
                return v
        return None

    def tail_mean(self, col, n):
        vals = [v for v in self.cols.get(col, [])[-n:] if math.isfinite(v)]
        return sum(vals) / len(vals) if vals else None

    def numeric_columns(self):
        out = []
        for h in self.header:
            if any(math.isfinite(v) for v in self.cols[h][:50]):
                out.append(h)
        return out


def read_diag(path):
    try:
        with open(path, newline="", encoding="utf-8", errors="replace") as fh:
            rd = csv.reader(fh)
            header = next(rd, None)
            if not header:
                return None
            header = [h.strip() for h in header]
            cols = [[] for _ in header]
            nh = len(header)
            for row in rd:
                if not row:
                    continue
                if len(row) < nh:           # half-written last line
                    continue
                for i in range(nh):
                    try:
                        cols[i].append(float(row[i]))
                    except ValueError:
                        cols[i].append(float("nan"))
        return Diag(header, dict(zip(header, cols)))
    except OSError:
        return None


class DiagCache:
    def __init__(self):
        self._c = {}
        self._lock = threading.Lock()

    def get(self, path):
        if not path:
            return None
        try:
            st = os.stat(path)
        except OSError:
            return None
        key = (st.st_mtime_ns, st.st_size)
        with self._lock:
            hit = self._c.get(path)
            if hit and hit[0] == key:
                return hit[1]
        d = read_diag(path)
        with self._lock:
            self._c[path] = (key, d)
        return d


def read_header(path):
    try:
        with open(path, newline="", encoding="utf-8", errors="replace") as fh:
            return [h.strip() for h in next(csv.reader(fh), [])]
    except OSError:
        return []


def plateau(t, y, tol=0.01):
    """Settling diagnostics for one output.
    final      last finite value
    drift      slope over the last 25% of the run, % of final per simulated hour
    settle_t   earliest time after which the output stays within tol of final
    """
    pts = [(a, b) for a, b in zip(t, y) if math.isfinite(a) and math.isfinite(b)]
    if len(pts) < 6:
        return None
    ts, ys = zip(*pts)
    final = ys[-1]
    t0 = ts[-1] - 0.25 * (ts[-1] - ts[0])
    sel = [(a, b) for a, b in pts if a >= t0]
    if len(sel) < 3:
        sel = pts[-3:]
    n = len(sel)
    mx = sum(a for a, _ in sel) / n
    my = sum(b for _, b in sel) / n
    sxx = sum((a - mx) ** 2 for a, _ in sel)
    slope = (sum((a - mx) * (b - my) for a, b in sel) / sxx) if sxx > 0 else 0.0
    ref = abs(final) if abs(final) > 1e-12 else max(abs(my), 1e-12)
    drift = slope * 60.0 / ref * 100.0
    band = tol * ref
    i = len(ys) - 1
    while i > 0 and abs(ys[i - 1] - final) <= band:
        i -= 1
    return {"final": final, "drift_pct_per_h": drift, "settle_t": ts[i],
            "settle_idx_frac": i / max(len(ys) - 1, 1), "t_end": ts[-1]}


# ==========================================================================
# project = the Simulation folder and its lhs_* files
# ==========================================================================
CONFIG_FILE = "lhs_config.py"
PRIORS_FILE = "lhs_priors.py"
DESIGN_FILE = "lhs_design.csv"
DESIGN_INFO = "lhs_design_info.json"
INFLUENCE_FILE = "influence_suggested.json"
SUMMARY_FILE = "cc3d_lhs_summary.json"
RESULTS_FILE = "cc3d_lhs_results.csv"
PRCC_FILE = "cc3d_lhs_prcc.csv"
REPORT_FILE = "analysis_log.txt"
STUDIO_MARK = "STUDIO-PATCH"


def _src_offset(text, lineno, col_bytes):
    lines = text.splitlines(keepends=True)
    off = sum(len(l) for l in lines[:lineno - 1])
    line = lines[lineno - 1] if lineno - 1 < len(lines) else ""
    return off + len(line.encode("utf-8")[:col_bytes].decode("utf-8", errors="ignore"))


def _write_with_backup(path, new_text):
    ast.parse(new_text)                        # never write broken Python
    shutil.copy2(path, backup_name(path))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(new_text)


def replace_assignment(path, name, new_src):
    """Replace the right-hand side of a top-level `NAME = ...` (any length),
    leaving every comment and other line untouched."""
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    for node in ast.parse(text).body:
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id == name):
            v = node.value
            s = _src_offset(text, v.lineno, v.col_offset)
            e = _src_offset(text, v.end_lineno, v.end_col_offset)
            _write_with_backup(path, text[:s] + new_src + text[e:])
            return
    raise KeyError(f"{name} not found in {os.path.basename(path)}")


def set_prior_influences(path, new_infl):
    """Edit only the influence number (6th field) of chosen PRIORS entries."""
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    edits = []
    for node in ast.parse(text).body:
        if (isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id == "PRIORS" and isinstance(node.value, ast.List)):
            for tup in node.value.elts:
                if not isinstance(tup, ast.Tuple) or len(tup.elts) < 6:
                    continue
                name = getattr(tup.elts[0], "value", None)
                if name in new_infl:
                    f = tup.elts[5]
                    edits.append((_src_offset(text, f.lineno, f.col_offset),
                                  _src_offset(text, f.end_lineno, f.end_col_offset),
                                  repr(float(new_infl[name]))))
    for s, e, rep in sorted(edits, reverse=True):
        text = text[:s] + rep + text[e:]
    _write_with_backup(path, text)
    return len(edits)


def format_targets(rows):
    out = ["["]
    for arm, col, lo, hi, label in rows:
        out.append(f"    ({arm!r}, {col!r}, {float(lo)!r}, {float(hi)!r}, {label!r}),")
    out.append("]")
    return "\n".join(out)


class Project:
    def __init__(self, sim_dir):
        self.sim_dir = os.path.abspath(sim_dir)
        self.cfg = {}
        self.priors = []
        self.protected = set()
        self.error = None
        self.reload()

    def p(self, *a):
        return os.path.join(self.sim_dir, *a)

    def reload(self):
        self.error = None
        try:
            ns = runpy.run_path(self.p(CONFIG_FILE))
            self.cfg = {k: v for k, v in ns.items() if k.isupper()}
        except Exception as e:
            self.cfg = {}
            self.error = f"{CONFIG_FILE}: {e}"
        try:
            ns = runpy.run_path(self.p(PRIORS_FILE))
            self.priors = list(ns.get("PRIORS", []))
            self.protected = set(ns.get("PROTECTED", ()))
        except Exception as e:
            self.priors = []
            self.error = (self.error or "") + f"  {PRIORS_FILE}: {e}"

    # ---- config accessors ------------------------------------------------
    def get(self, k, default=None):
        return self.cfg.get(k, default)

    @property
    def runs_root(self):
        return self.get("RUNS_ROOT", "")

    @property
    def project_dir(self):
        return self.get("PROJECT_DIR", "")

    @property
    def sim_subdir(self):
        return self.get("SIM_SUBDIR", "Simulation")

    @property
    def arms(self):
        return self.get("ARMS", {})

    @property
    def targets(self):
        return list(self.get("TARGETS", []))

    def targets_for(self, arm):
        return [t for t in self.targets if t[0] == arm]

    @property
    def validity(self):
        return self.get("VALIDITY", {"max_abs_balance_pct": 5.0,
                                      "max_bad_reactions": 0, "require_rows": 50})

    # ---- files -------------------------------------------------------------
    def design_ids(self):
        ids = []
        try:
            with open(self.p(DESIGN_FILE), newline="") as fh:
                for r in csv.DictReader(fh):
                    ids.append(int(r["run_id"]))
        except (OSError, KeyError, ValueError):
            pass
        return ids

    def design_rows(self):
        try:
            with open(self.p(DESIGN_FILE), newline="") as fh:
                return {int(r["run_id"]): r for r in csv.DictReader(fh)}
        except (OSError, KeyError, ValueError):
            return {}

    def design_info(self):
        try:
            with open(self.p(DESIGN_INFO), encoding="utf-8") as fh:
                return json.load(fh)
        except Exception:
            return {}

    def json_file(self, name):
        try:
            with open(self.p(name), encoding="utf-8") as fh:
                return json.load(fh)
        except Exception:
            return None

    def reference_diags(self):
        """bilirubin_diag*.csv in the Simulation folder and one level down."""
        out = []
        for pat in ("bilirubin_diag*.csv", "*/bilirubin_diag*.csv"):
            out.extend(glob.glob(self.p(pat)))
        return sorted(set(out), key=lambda f: -(mtime(f) or 0))

    def diag_columns(self):
        for f in self.reference_diags():
            h = read_header(f)
            if h:
                return h
        return []

    def cc3d_xml(self):
        """The CC3D XML that holds <Steps> (run length)."""
        cands = [self.p("BilirubinLobule.xml")] + glob.glob(self.p("*.xml"))
        for f in cands:
            try:
                with open(f, encoding="utf-8", errors="replace") as fh:
                    if "<Steps>" in fh.read():
                        return f
            except OSError:
                pass
        return None

    def run_script_patched(self):
        try:
            with open(self.p("lhs_cc3d_run.py"), encoding="utf-8") as fh:
                return STUDIO_MARK in fh.read()
        except OSError:
            return False


# ==========================================================================
# run scanning / scoring
# ==========================================================================
class RunInfo:
    __slots__ = ("arm", "rid", "status", "rows", "simmin", "elapsed", "speed",
                 "scores", "hits", "ntarget", "valid_msg", "diag_path",
                 "folder", "log_path", "start", "end", "mcs", "pct", "remaining")

    def __init__(self, arm, rid):
        self.arm, self.rid = arm, rid
        self.status = "pending"
        self.rows = 0
        self.simmin = None
        self.elapsed = None
        self.speed = None
        self.scores = []
        self.hits = 0
        self.ntarget = 0
        self.valid_msg = None
        self.diag_path = None
        self.folder = None
        self.log_path = None
        self.start = None
        self.end = None
        self.mcs = None
        self.pct = None
        self.remaining = None

    @property
    def key(self):
        return (self.arm, self.rid)

    @property
    def name(self):
        return f"{self.arm}_{self.rid:04d}"


def validity_check(diag, validity):
    if diag is None:
        return "no diagnostics"
    if diag.n < validity.get("require_rows", 50):
        return f"only {diag.n} rows (<{validity.get('require_rows', 50)})"
    nb = diag.last("n_bad_reactions")
    if nb is not None and nb > validity.get("max_bad_reactions", 0):
        return f"n_bad_reactions={nb:.0f}"
    lim = validity.get("max_abs_balance_pct", 5.0)
    for k in ("ucb_balance_pct", "cb_balance_pct", "hep_cb_balance_pct"):
        v = diag.last(k)
        if v is not None and abs(v) > lim:
            return f"{k}={v:.2f}% (>{lim}%)"
    return None


def score_diag(proj, arm, diag):
    """[(label, col, value, lo, hi, hit)] for this arm's targets."""
    out = []
    n = proj.get("AVG_ROWS", 20)
    for a, col, lo, hi, label in proj.targets_for(arm):
        v = diag.tail_mean(col, n) if diag else None
        out.append((label, col, v, lo, hi, v is not None and lo <= v <= hi))
    return out


def scan_runs(proj, arms, ids, active_keys, cache, logs_dir, steps=None):
    root = proj.runs_root
    try:
        entries = set(os.listdir(root))
    except OSError:
        entries = set()
    failed = collections.defaultdict(list)
    rx = re.compile(r"^(.+)_(\d{4})_FAILED_(\d+)$")
    for e in entries:
        m = rx.match(e)
        if m:
            failed[(m.group(1), int(m.group(2)))].append(e)
    now = time.time()
    sub = proj.sim_subdir
    xml = proj.cc3d_xml()
    xml_name = os.path.basename(xml) if xml else None
    out = []
    for arm in arms:
        for rid in ids:
            ri = RunInfo(arm, rid)
            name, work = ri.name, f"_work_{ri.name}"
            out_dir, work_dir = os.path.join(root, name), os.path.join(root, work)
            out_diag = os.path.join(out_dir, "bilirubin_diag.csv")
            work_diag = os.path.join(work_dir, sub, "bilirubin_diag.csv")
            stdout = os.path.join(out_dir, "cc3d_stdout.txt")
            studio_log = os.path.join(logs_dir, f"{name}.log") if logs_dir else None
            ri.log_path = studio_log if studio_log and os.path.isfile(studio_log) else (
                stdout if os.path.isfile(stdout) else None)
            has_out = name in entries
            has_work = work in entries
            t_std, t_wd = mtime(stdout), mtime(work_diag)
            recent = has_work and ((t_std and now - t_std < 900) or
                                   (t_wd and now - t_wd < 1800))
            if ri.key in active_keys or recent:
                ri.status = "running"
                ri.diag_path = work_diag if os.path.isfile(work_diag) else None
                ri.folder = work_dir
                ri.start = mtime(os.path.join(out_dir, "_lhs_applied.json")) or \
                    mtime(os.path.join(work_dir, "_lhs_applied.json"))
                ri.end = now
            elif has_out and os.path.isfile(out_diag):
                ri.status = "done"
                ri.diag_path = out_diag
                ri.folder = out_dir
                ri.start = mtime(os.path.join(out_dir, "_lhs_applied.json"))
                ri.end = mtime(out_diag)
            elif failed.get(ri.key):
                ri.status = "failed"
                f = sorted(failed[ri.key])[-1]
                ri.folder = os.path.join(root, f)
                fd = os.path.join(ri.folder, "bilirubin_diag.csv")
                ri.diag_path = fd if os.path.isfile(fd) else None
                if not ri.log_path:
                    lp = os.path.join(ri.folder, "cc3d_stdout.txt")
                    ri.log_path = lp if os.path.isfile(lp) else None
            elif has_out and os.path.isfile(os.path.join(out_dir, "_error.txt")):
                ri.status = "error"
                ri.folder = out_dir
                ri.log_path = os.path.join(out_dir, "_error.txt")
            elif has_work or has_out:
                ri.status = "stopped"
                ri.folder = work_dir if has_work else out_dir
                ri.diag_path = work_diag if os.path.isfile(work_diag) else None
            d = cache.get(ri.diag_path) if ri.diag_path else None
            if d is not None and d.n:
                ri.rows = d.n
                ri.simmin = d.last(d.tcol) if d.tcol else None
                ri.mcs = d.last("MCS")
                ri.scores = score_diag(proj, arm, d)
                ri.ntarget = len(ri.scores)
                ri.hits = sum(1 for s in ri.scores if s[5])
                ri.valid_msg = validity_check(d, proj.validity)
            if ri.start and ri.end and ri.end > ri.start:
                ri.elapsed = ri.end - ri.start
                if ri.simmin:
                    ri.speed = ri.simmin / (ri.elapsed / 3600.0)
            if ri.status == "done" and ri.valid_msg and "rows" in ri.valid_msg:
                # a run the run script marked complete (it reached its own <Steps>) is
                # not short: pilot / smoke runs differ in length from the project XML
                try:
                    with open(os.path.join(ri.folder, "run_info.json"), encoding="utf-8") as fh:
                        _inf = json.load(fh)
                except (OSError, ValueError):
                    _inf = {}
                if _inf.get("complete"):
                    ri.valid_msg = validity_check(d, dict(proj.validity, require_rows=1))
                else:
                    ri.status = "short"
            if ri.status in ("done", "short"):
                ri.pct = 1.0
            elif steps and ri.mcs:
                own = None
                if ri.status == "running" and xml_name:
                    own = read_steps(os.path.join(work_dir, sub, xml_name))
                ri.pct = max(0.0, min(1.0, ri.mcs / (own or steps)))
                if ri.status == "running" and ri.elapsed and ri.pct > 0.01:
                    ri.remaining = ri.elapsed * (1 - ri.pct) / ri.pct
            out.append(ri)
    return out


# ==========================================================================
# sweep runner
# ==========================================================================
class SweepRunner:
    def __init__(self, app):
        self.app = app
        self.queue = collections.deque()
        self.active = {}
        self.finished = []
        self.paused = False
        self.workers = 2

    # The queue is saved to disk so a Studio restart (e.g. to load an update) does
    # not silently drop queued runs. Runs already going are separate processes and
    # keep running either way.
    @staticmethod
    def _qfile():
        return os.path.join(os.path.dirname(settings_file()), "sweep_queue.json")

    def persist(self):
        try:
            tmp = self._qfile() + ".tmp"
            with open(tmp, "w", encoding="utf-8") as fh:
                # 2026-11-06: running runs are saved too. Closing Studio stops the
                # CC3D runs it started, so on restart they go back to the FRONT of
                # the queue instead of being lost. (Finished runs are skipped by
                # the run script, so a stale entry costs nothing.)
                json.dump({"queue": [list(k) for k in self.queue],
                           "active": [list(k) for k in list(self.active)
                                      + list(getattr(self, "_resume", {}) or {})
                                      if k not in getattr(self, "_user_stopped", set())],
                           "paused": self.paused, "saved": time.time()}, fh)
            os.replace(tmp, self._qfile())
        except Exception:
            pass

    def restore(self):
        try:
            with open(self._qfile(), encoding="utf-8") as fh:
                d = json.load(fh)
        except (OSError, ValueError):
            return 0
        # Runs that were going when Studio last closed: do NOT start them again
        # straight away - if Studio was only closed (not the PC restarted) they may
        # still be running on their own. tick() requeues each one at the FRONT
        # once its files have been quiet for 10 minutes, and drops it if it
        # finished in the meantime.
        self._resume = {}
        for a, i in d.get("active", []):
            self._resume[(str(a), int(i))] = time.time()
        keys = [(str(a), int(i)) for a, i in d.get("queue", [])]
        self.paused = bool(d.get("paused", False))
        n = len(self._resume)
        for k in keys:
            if k not in self.queue:
                self.queue.append(k)
                n += 1
        return n

    RESUME_QUIET_S = 600

    def _check_resume(self):
        """Requeue runs that were going at the last close, once it is clear they
        are no longer running (their output files have been quiet 10 min)."""
        res = getattr(self, "_resume", None)
        proj = self.app.proj
        if not res or not proj:
            return False
        root = proj.runs_root
        now = time.time()
        changed = False
        for k in list(res):
            arm, rid = k
            out = os.path.join(root, f"{arm}_{rid:04d}")
            if os.path.isfile(os.path.join(out, "bilirubin_diag.csv")):
                del res[k]; continue                      # finished on its own
            if k in self.active or k in self.queue:
                del res[k]; continue
            files = [os.path.join(out, "cc3d_stdout.txt"),
                     os.path.join(root, f"_work_{arm}_{rid:04d}", proj.sim_subdir,
                                  "bilirubin_diag.csv"),
                     os.path.join(self.app.logs_dir(), f"{arm}_{rid:04d}.log")]
            last = max([os.path.getmtime(f) for f in files if os.path.isfile(f)] or [0])
            if now - last >= self.RESUME_QUIET_S and now - res[k] >= 5:
                self.queue.appendleft(k)
                del res[k]
                changed = True
                try:
                    self.app.toast(f"Restarting {arm} {rid}: it was stopped when "
                                   "Studio or the PC last closed", "warn")
                except Exception:
                    pass
        return changed

    def enqueue(self, keys):
        self._user_stopped = getattr(self, "_user_stopped", set()) - set(keys)
        n = 0
        for k in keys:
            if k not in self.queue and k not in self.active:
                self.queue.append(k)
                n += 1
        self.persist()
        return n

    def tick(self):
        changed = self._check_resume()
        for k, job in list(self.active.items()):
            if not job.running:
                del self.active[k]
                self.finished.append((k, job.rc, job.stopped))
                changed = True
        if changed:
            self.persist()
        proj = self.app.proj
        while (proj and not self.paused and self.queue
               and len(self.active) < max(1, self.workers)):
            k = self.queue.popleft()
            self._start(k)
            self.persist()

    def _start(self, k):
        arm, rid = k
        proj = self.app.proj
        log = os.path.join(self.app.logs_dir(), f"{arm}_{rid:04d}.log")
        cmd = [self.app.python_exe(), "-u", "lhs_cc3d_run.py",
               "--only", str(rid), "--arms", arm]
        try:
            self.active[k] = Job(cmd, proj.sim_dir, log,
                                 label=f"sweep run {arm} {rid}").start()
        except Exception as e:
            self.app.toast(f"Could not start {arm} {rid}: {e}", "bad")

    def stop_all(self):
        self.queue.clear()
        self._user_stopped = getattr(self, "_user_stopped", set()) | set(self.active)
        self.persist()
        for job in self.active.values():
            job.stop()

    def stop(self, k):
        if k in self.queue:
            self.queue.remove(k)
            self.persist()
        if k in self.active:
            self._user_stopped = getattr(self, "_user_stopped", set()) | {k}
            self.persist()
            self.active[k].stop()

    @property
    def busy(self):
        return bool(self.queue or self.active)



def detect_python():
    env = os.environ.get("BSS_PYTHON")
    if env and os.path.isfile(env):
        return env
    if IS_WIN:
        cands = [r"C:\CompuCell3D\miniforge3\envs\cc3d_env\python.exe",
                 r"C:\CompuCell3D\miniforge3\python.exe",
                 os.path.expandvars(r"%USERPROFILE%\CompuCell3D\miniforge3\envs\cc3d_env\python.exe")]
        cands += sorted(glob.glob(r"C:\CompuCell3D\miniforge3\envs\*\python.exe"))
        for c in cands:
            if os.path.isfile(c):
                return c
        return None
    if not getattr(sys, "frozen", False):
        return sys.executable
    return shutil.which("python3")


def archive_runs(proj):
    root = proj.runs_root
    if not os.path.isdir(root):
        return 0
    stamp = dt.datetime.now().strftime("%Y%m%d_%H%M")
    dest = os.path.join(root, f"_archive_{stamp}")
    rx = re.compile(r"^(_work_)?.+_\d{4}(_FAILED_\d+)?$")
    n = 0
    for e in os.listdir(root):
        if e.startswith("_archive_") or e == "_studio_logs" or not rx.match(e):
            continue
        os.makedirs(dest, exist_ok=True)
        try:
            shutil.move(os.path.join(root, e), os.path.join(dest, e))
            n += 1
        except Exception:
            pass
    if n:
        for f in (DESIGN_FILE, DESIGN_INFO, CONFIG_FILE, PRIORS_FILE):
            try:
                shutil.copy2(proj.p(f), os.path.join(dest, f))
            except OSError:
                pass
    return n


def list_cc3d_processes():
    pat = re.compile(r"cc3d|compucell|lhs_cc3d_run|CC3D_LHS_runs|_work_", re.I)
    me = os.getpid()
    out = []
    if IS_WIN:
        ps = ("Get-CimInstance Win32_Process | Where-Object { $_.CommandLine -and "
              "($_.CommandLine -match 'cc3d|compucell|lhs_cc3d_run|_work_') } | "
              "Select-Object ProcessId,ParentProcessId,Name,"
              "@{n='Started';e={if($_.CreationDate){$_.CreationDate.ToString('MMM dd HH:mm')}}},"
              "CommandLine | ConvertTo-Json -Compress")
        try:
            r = subprocess.run(["powershell", "-NoProfile", "-Command", ps], capture_output=True,
                               text=True, timeout=60, stdin=subprocess.DEVNULL,
                               creationflags=NO_WINDOW)
            data = json.loads(r.stdout or "[]")
            if isinstance(data, dict):
                data = [data]
            for d in data:
                pid = int(d.get("ProcessId", 0))
                if pid == me or "Get-CimInstance" in (d.get("CommandLine") or ""):
                    continue
                out.append({"pid": pid, "ppid": int(d.get("ParentProcessId") or 0),
                            "name": d.get("Name", ""), "started": d.get("Started") or "",
                            "cmd": d.get("CommandLine") or ""})
        except Exception as e:
            out.append({"pid": 0, "name": "error", "cmd": str(e)})
    else:
        try:
            r = subprocess.run(["ps", "-eo", "pid=,ppid=,lstart=,args="], capture_output=True,
                               text=True, timeout=30)
            for line in r.stdout.splitlines():
                parts = line.split(None, 7)
                if len(parts) < 8:
                    continue
                pid, ppid = int(parts[0]), int(parts[1])
                cmd = parts[7]
                if pid == me or not pat.search(cmd) or "ps -eo" in cmd:
                    continue
                out.append({"pid": pid, "ppid": ppid, "name": os.path.basename(cmd.split()[0]),
                            "started": " ".join(parts[3:6]), "cmd": cmd})
        except Exception as e:
            out.append({"pid": 0, "name": "error", "cmd": str(e)})
    return out




# ==========================================================================
# CC3D-side snapshot recorder (copied into each run's private project copy)
# ==========================================================================
SNAPSHOT_SRC = r'''"""
studio_snapshot.py - written by Bilirubin Studio into a RUN COPY only.
Saves the cell lattice (z=0 slice: which cell owns each pixel) and per-cell
values (SBML species + numeric cell.dict entries) every N MCS, so Studio can
show the lobule like CC3D Player. Never raises: a failure only disables it.
"""
import os, json, time
import numpy as np
from cc3d.core.PySteppables import SteppableBasePy

_OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "studio_snapshots")


class StudioSnapshot(SteppableBasePy):
    def __init__(self, frequency=1, every=600, lattice_every=5):
        # called every MCS (cheap) so the FIRST snapshot is taken as soon as the
        # lobule is built, then every `every` MCS
        SteppableBasePy.__init__(self, frequency)
        self.every = max(1, int(every))
        self.n = 0
        self.lattice_every = max(1, int(lattice_every))
        self.ok = True
        self.last_lattice_cells = None
        self._lat = None            # last lattice image and the geometry it was drawn from
        self._lat_sig = None

    def start(self):
        try:
            os.makedirs(_OUT, exist_ok=True)
        except Exception as e:
            print("[studio] snapshots disabled:", e)
            self.ok = False

    def _values(self, cell):
        vals = {}
        try:
            for k, v in cell.dict.items():
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    vals["cell:" + str(k)] = float(v)
        except Exception:
            pass
        sb = getattr(cell, "sbml", None)
        if sb is not None:
            names = ["bilirubin_kinetics"]
            try:
                names += [n for n in dir(sb) if not n.startswith("_") and n not in names]
            except Exception:
                pass
            for n in names:
                try:
                    m = getattr(sb, n)
                    model = m.model
                except Exception:
                    continue
                try:
                    ids = model.getFloatingSpeciesIds()
                    conc = model.getFloatingSpeciesConcentrations()
                    for i, s in enumerate(ids):
                        vals["sbml:" + s] = float(conc[i])
                except Exception:
                    pass
        return vals

    def _snap(self, mcs):
        t0 = time.time()
        cells = list(self.cell_list)
        ids = np.array([c.id for c in cells], dtype=np.int32)
        types = np.array([c.type for c in cells], dtype=np.int16)
        rows = [self._values(c) for c in cells]
        names = sorted({k for r in rows for k in r})
        vals = np.full((len(cells), len(names)), np.nan, dtype=np.float32)
        col = {n: j for j, n in enumerate(names)}
        for i, r in enumerate(rows):
            for k, v in r.items():
                vals[i, col[k]] = v
        out = {"ids": ids, "types": types, "values": vals,
               "names": np.array(json.dumps(names)), "mcs": np.array(int(mcs))}
        # Redraw the lattice (walks ~1M pixels, ~45 s) whenever any cell's size or
        # position changed since the last drawing - e.g. after the hepatocytes grow
        # in during setup - and every lattice_every-th snapshot while cells can still
        # move. Once every cell type is frozen and nothing changed, the picture
        # cannot have changed, so the last drawing is reused (identical array).
        sig = [(c.id, c.type, c.volume, c.xCOM, c.yCOM, c.zCOM) for c in cells]
        frozen = False
        try:
            fz = set(int(t) for t in self.potts.getFrozenTypeVector())
            frozen = bool(fz) and all(int(c.type) in fz for c in cells)
        except Exception:
            frozen = False
        changed = self._lat_sig is None or sig != self._lat_sig
        need_lat = (changed or self.n % self.lattice_every == 0
                    or self.last_lattice_cells != len(cells))
        reused = False
        if need_lat:
            if frozen and self._lat is not None and not changed:
                lat = self._lat
                reused = True
            else:
                lat = np.zeros((self.dim.y, self.dim.x), dtype=np.int32)
                for c in cells:
                    for ptd in self.get_cell_pixel_list(c):
                        p = ptd.pixel
                        if p.z == 0:
                            lat[p.y, p.x] = c.id
                self._lat, self._lat_sig = lat, sig
            out["lattice"] = lat
            self.last_lattice_cells = len(cells)
        tmp = os.path.join(_OUT, "snap_%07d.tmp.npz" % mcs)
        np.savez_compressed(tmp, **out)
        os.replace(tmp, os.path.join(_OUT, "snap_%07d.npz" % mcs))
        self.n += 1
        print("[studio] snapshot MCS %d (%d cells%s) in %.1fs"
              % (mcs, len(cells), (", lattice (reused, lattice frozen)" if reused else ", lattice")
                 if need_lat else "", time.time() - t0))

    def step(self, mcs):
        if not self.ok or mcs == 0 or (self.n and mcs % self.every):
            return
        try:
            self._snap(mcs)
        except Exception as e:
            print("[studio] snapshot failed at MCS %d: %s" % (mcs, e))

    def finish(self):
        pass
'''

SNAPSHOT_HOOK = '''
# --- added by Bilirubin Studio (run copy only) -----------------------------
try:
    from studio_snapshot import StudioSnapshot
    CompuCellSetup.register_steppable(steppable=StudioSnapshot(frequency=1, every={freq}))
    print("[studio] lattice snapshots every {freq} MCS")
except Exception as _e:
    print("[studio] snapshots disabled:", _e)
# ---------------------------------------------------------------------------
'''

PROFILE_HOOK = r'''
# --- added by Bilirubin Studio (run copy only): where does the time go? ------
# CC3D exec()s this script with separate globals and locals, so everything
# lives inside one function: nested functions can then see its names.
def _st_install():
    try:
        import time as _st_t, json as _st_j
        import BilirubinLobuleSteppables as _st_m
        _st_cls = getattr(_st_m, "BilirubinTransport", None)
        if _st_cls is not None:
            _st_p = {}
            def _st_wrap(_name, _fn):
                def _w(self, *a, **k):
                    _t0 = _st_t.perf_counter()
                    try:
                        return _fn(self, *a, **k)
                    finally:
                        _d = _st_p.setdefault(_name, [0.0, 0])
                        _d[0] += _st_t.perf_counter() - _t0
                        _d[1] += 1
                return _w
            for _n in ("_advect", "_diffuse", "_accumulate_serum_cb", "_couple_sbml", "timestep_sbml",
                       "_update_plasma", "_update_plasma_cb", "_rebuild_hep_nb_cache", "_update_viz",
                       "_write_diag", "_write_radial_diag", "_write_percell_diag", "_write_path_diag",
                       "_dump_sin_cells", "_attach_sbml", "_refresh_sin_volumes"):
                if hasattr(_st_cls, _n):
                    setattr(_st_cls, _n, _st_wrap(_n, getattr(_st_cls, _n)))
            _st_step = _st_cls.step
            _st_last = {"t": None, "mcs": None, "wall": 0.0, "n": 0}
            def _st_step_w(self, mcs):
                _now = _st_t.perf_counter()
                if _st_last["t"] is not None:
                    _st_last["wall"] += _now - _st_last["t"]
                    _st_last["n"] += 1
                _st_last["t"] = _now
                _t0 = _st_t.perf_counter()
                try:
                    return _st_step(self, mcs)
                finally:
                    _d = _st_p.setdefault("step (all of BilirubinTransport)", [0.0, 0])
                    _d[0] += _st_t.perf_counter() - _t0
                    _d[1] += 1
                    if mcs and mcs % 200 == 0 and _st_last["n"]:
                        print("[studio-prof] " + _st_j.dumps({"mcs": mcs, "n_mcs": _st_last["n"],
                              "wall": round(_st_last["wall"], 3),
                              "parts": {k: [round(v[0], 3), v[1]] for k, v in _st_p.items()}}), flush=True)
            _st_cls.step = _st_step_w
            print("[studio] timing recorder on", flush=True)
    except Exception as _e:
        print("[studio] timing recorder off:", _e)
_st_install()
# ---------------------------------------------------------------------------
'''

RUN_META = "studio_run.json"
KEY_RESULT_COLS = ["TB_uM", "serum_ucb_mean", "serum_cb_mean", "win_CB_frac_pct", "BLU_uM", "BLC_uM"]
BACKUP_DIR = "_studio_backups"       # parameter-file backups made by the Parameters page
OUTPUT_PATTERNS = ["*diag*.csv", "*diag*.txt", "DIAG_*", "zonation_map*.csv", "hep_debug.txt",
                   "studio_snapshots", "cc3d_output", "cc3d_stdout.txt", RUN_META]
COPY_IGNORE = ["lhs_*.py", "lhs.bat", "lhs_design*.csv", "lhs_design_info.json",
               "influence_suggested.json", "cc3d_lhs_*", "analysis_log.txt",
               "monodi_results_*", "monodi_screen*", "__pycache__", "files", "files.zip",
               "~$*", "~WRL*", "*.docx", "*.doc", "*.pptx", "*.ppt", "*.xlsx", "*.xls",
               "*.pdf", "*.png", "*.jpg", "*.mp4", "*.zip", "*.exe", "*.md",
               "Studio", "Sweep Studio", "Dymola", "*.backup.*", ".git", BACKUP_DIR] + OUTPUT_PATTERNS
DATED_DIR = re.compile(r"\d{1,2}-\d{1,2}-\d{4}")


def _copy_ignore(extra_dirs=()):
    base = shutil.ignore_patterns(*COPY_IGNORE)
    extra = set(extra_dirs)

    def ign(d, names):
        out = set(base(d, names))
        for n in names:
            full = os.path.join(d, n)
            if n in extra or (os.path.isdir(full) and DATED_DIR.search(n)):
                out.add(n)
        return out
    return ign


# ==========================================================================
# parameter files
# ==========================================================================
def parse_pdict(path):
    """[{name, value, units, desc, group}] from pDictBilirubin.csv."""
    out, group = [], ""
    try:
        with open(path, newline="", encoding="utf-8", errors="replace") as fh:
            for row in csv.reader(fh):
                if not row or not row[0].strip():
                    continue
                k = row[0].strip()
                if k.startswith("#"):
                    group = k.lstrip("#").strip()
                    continue
                if k == "Name":
                    continue
                out.append({"name": k, "value": row[1].strip() if len(row) > 1 else "",
                            "units": row[2].strip() if len(row) > 2 else "",
                            "desc": row[3].strip() if len(row) > 3 else "", "group": group})
    except OSError:
        pass
    return out


def parse_sbml_params(path):
    out = []
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            txt = fh.read()
    except OSError:
        return out
    for m in re.finditer(r"<parameter\b([^>]*)/?>", txt):
        attrs = dict(re.findall(r'(\w+)="([^"]*)"', m.group(1)))
        if "id" in attrs and "value" in attrs:
            out.append({"name": attrs["id"], "value": attrs["value"],
                        "label": attrs.get("name", attrs["id"])})
    return out


def patch_pdict_file(path, overrides):
    with open(path, "r", encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    seen, out = set(), []
    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            out.append(line)
            continue
        parts = line.split(",")
        key = parts[0].strip()
        if key in overrides and len(parts) > 1:
            parts[1] = repr(float(overrides[key]))
            seen.add(key)
            out.append(",".join(parts))
        else:
            out.append(line)
    for k, v in overrides.items():
        if k not in seen:
            out.append(f"{k},{float(v)!r},,Studio,added by Bilirubin Studio,")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


def patch_sbml_file(path, overrides):
    with open(path, "r", encoding="utf-8") as fh:
        txt = fh.read()
    for pid, val in overrides.items():
        pat = re.compile(r'(<parameter\b[^>]*\bid="' + re.escape(pid) + r'"[^>]*?\bvalue=")([^"]*)(")')
        txt, n = pat.subn(lambda m: m.group(1) + repr(float(val)) + m.group(3), txt, count=1)
        if n != 1:
            raise RuntimeError(f"SBML parameter '{pid}' not found")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(txt)


def cc3d_lattice_info(xml):
    """(nx, ny, {type_id: name}) from the CC3D XML."""
    nx = ny = 0
    types = {0: "Medium"}
    try:
        with open(xml, encoding="utf-8", errors="replace") as fh:
            txt = fh.read()
        m = re.search(r'<Dimensions\s+x="(\d+)"\s+y="(\d+)"', txt)
        if m:
            nx, ny = int(m.group(1)), int(m.group(2))
        for tm in re.finditer(r'<CellType\s+TypeId="(\d+)"\s+TypeName="([^"]+)"', txt):
            types[int(tm.group(1))] = tm.group(2)
    except (OSError, TypeError):
        pass
    return nx, ny, types


def find_main_script(sim_dir):
    for f in sorted(glob.glob(os.path.join(sim_dir, "*.py"))):
        try:
            with open(f, encoding="utf-8", errors="replace") as fh:
                if "CompuCellSetup.run()" in fh.read():
                    return f
        except OSError:
            pass
    return None


def slugify(s, n=40):
    s = re.sub(r"[^A-Za-z0-9._-]+", "-", (s or "").strip()).strip("-")
    return (s or "run")[:n]


def tail_text(path, nbytes=4000):
    try:
        with open(path, "rb") as fh:
            fh.seek(0, 2)
            size = fh.tell()
            fh.seek(max(0, size - nbytes))
            return fh.read().decode("utf-8", errors="replace")
    except OSError:
        return ""


def player_script(runscript):
    if not runscript:
        return None
    d = os.path.dirname(runscript)
    for n in ("compucell3d.bat", "compucell3d.command", "compucell3d.sh"):
        p = os.path.join(d, n)
        if os.path.isfile(p):
            return p
    return None


def launch_detached(cmd, cwd=None):
    kw = dict(cwd=cwd, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
              stderr=subprocess.DEVNULL, env=child_env())
    if IS_WIN:
        kw["creationflags"] = 0x00000008 | subprocess.CREATE_NEW_PROCESS_GROUP  # DETACHED
    else:
        kw["start_new_session"] = True
    return subprocess.Popen(cmd, **kw)


# ==========================================================================
# images
# ==========================================================================
def png_bytes(rgb):
    """RGB or RGBA uint8 array -> PNG bytes (no PIL needed)."""
    h, w, c = rgb.shape
    raw = np.concatenate([np.zeros((h, 1), np.uint8), rgb.reshape(h, w * c)], axis=1).tobytes()

    def chunk(tag, data):
        return (struct.pack(">I", len(data)) + tag + data +
                struct.pack(">I", zlib.crc32(tag + data) & 0xffffffff))
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 6 if c == 4 else 2, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(raw, 6)) + chunk(b"IEND", b""))


def _hex(h):
    h = h.lstrip("#")
    return [int(h[i:i + 2], 16) for i in (0, 2, 4)]


SEQ_RAMP = [_hex(c) for c in ("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#2a78d6",
                              "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b")]
TYPE_COLORS = {"Medium": "#f7f7f5", "SIN": "#e8746f", "HEP": "#8fbcef", "CV": "#2b3a55",
               "PT": "#eda100", "WALL": "#9a9890"}
FALLBACK_TYPES = ["#1baf7a", "#e87ba4", "#6250d6", "#008300", "#eb6834"]


def ramp(frac):
    """frac in [0,1] (numpy array) -> RGB uint8 via the sequential blue ramp."""
    f = np.clip(frac, 0, 1) * (len(SEQ_RAMP) - 1)
    i0 = np.floor(f).astype(int)
    i1 = np.minimum(i0 + 1, len(SEQ_RAMP) - 1)
    t = (f - i0)[..., None]
    R = np.array(SEQ_RAMP, dtype=np.float32)
    return (R[i0] * (1 - t) + R[i1] * t).astype(np.uint8)


def type_palette(type_names):
    pal = {}
    k = 0
    for tid, name in type_names.items():
        if name in TYPE_COLORS:
            pal[tid] = TYPE_COLORS[name]
        else:
            pal[tid] = FALLBACK_TYPES[k % len(FALLBACK_TYPES)]
            k += 1
    return pal


# ==========================================================================
# regular runs
# ==========================================================================
class RegularRuns:
    def __init__(self, studio):
        self.s = studio
        self.jobs = {}          # run_id -> Job
        self.preparing = {}     # run_id -> message
        self.lock = threading.RLock()

    @property
    def home(self):
        h = self.s.settings.get("runs_home")
        if h:
            return h
        rr = self.s.proj.runs_root if self.s.proj else ""
        if rr:
            return os.path.join(os.path.dirname(os.path.normpath(rr)) or rr, "CC3D_Studio_runs")
        return os.path.join(os.path.expanduser("~"), "CC3D_Studio_runs")

    def run_dir(self, rid):
        return os.path.join(self.home, rid)

    def proj_dir(self, rid):
        """The run's private project copy. CC3D refuses an output folder inside the
        folder holding the .cc3d file, so the copy lives in <run>/project and CC3D
        writes to <run>/cc3d_output. (Runs made by v2.0 have no 'project' folder.)"""
        p = os.path.join(self.run_dir(rid), "project")
        return p if os.path.isdir(p) or not os.path.isdir(self.run_dir(rid)) else self.run_dir(rid)

    def sim_dir(self, rid):
        return os.path.join(self.proj_dir(rid), self.s.proj.sim_subdir if self.s.proj else "Simulation")

    def meta(self, rid):
        try:
            with open(os.path.join(self.run_dir(rid), RUN_META), encoding="utf-8") as fh:
                return json.load(fh)
        except Exception:
            return None

    def save_meta(self, rid, m):
        p = os.path.join(self.run_dir(rid), RUN_META)
        tmp = p + ".tmp"
        with open(tmp, "w", encoding="utf-8") as fh:
            json.dump(m, fh, indent=2)
        os.replace(tmp, p)

    def ids(self):
        try:
            return sorted((d for d in os.listdir(self.home)
                           if os.path.isfile(os.path.join(self.home, d, RUN_META))), reverse=True)
        except OSError:
            return []

    # ---- start ------------------------------------------------------------
    def start(self, spec):
        p = self.s.proj
        if not p:
            raise RuntimeError("No Simulation folder loaded")
        runscript = p.get("RUNSCRIPT", "")
        if not os.path.isfile(runscript):
            raise RuntimeError(f"CC3D run script not found: {runscript}")
        if not os.path.isfile(os.path.join(p.project_dir, p.get("CC3D_FILE", ""))):
            raise RuntimeError("The .cc3d project file was not found (check Settings)")
        name = (spec.get("name") or "").strip() or spec.get("arm", "run")
        rid = f"{dt.datetime.now():%Y%m%d-%H%M%S}_{slugify(name)}"
        os.makedirs(self.run_dir(rid), exist_ok=True)
        arm = spec.get("arm") or ""
        arm_flags = dict(p.arms.get(arm, {})) if arm in p.arms else {}
        m = {"id": rid, "name": name, "arm": arm, "arm_flags": arm_flags,
             "pdict": {k: float(v) for k, v in (spec.get("pdict") or {}).items()},
             "sbml": {k: float(v) for k, v in (spec.get("sbml") or {}).items()},
             "steps": int(spec.get("steps") or 0) or None,
             "snapshot_every": int(spec.get("snapshot_every") or 0),
             "notes": spec.get("notes", ""), "created": time.time(), "started": None,
             "ended": None, "rc": None, "stopped": False, "error": None,
             "source": p.project_dir, "app_version": APP_VERSION}
        self.save_meta(rid, m)
        with self.lock:
            self.preparing[rid] = "copying project"
        threading.Thread(target=self._prepare_and_launch, args=(rid,), daemon=True).start()
        self.s.log_event(f"Run '{name}' created ({arm or 'project defaults'}"
                         + (f", {m['steps']} MCS" if m["steps"] else "") + ")", "run")
        return rid

    def _prepare_and_launch(self, rid):
        p = self.s.proj
        m = self.meta(rid)
        rd = self.run_dir(rid)
        try:
            src = p.project_dir
            # copy the project (model inputs only - no old outputs, documents or
            # earlier run folders) next to the run's metadata
            pd_root = os.path.join(rd, "project")
            shutil.copytree(src, pd_root, dirs_exist_ok=True, ignore=_copy_ignore(
                extra_dirs={os.path.basename(os.path.normpath(self.home)),
                            os.path.basename(os.path.normpath(p.runs_root or "")) or "-"}))
            sim = os.path.join(pd_root, p.sim_subdir)
            with self.lock:
                self.preparing[rid] = "applying settings"
            pd = dict(m["arm_flags"])
            pd.update(m["pdict"])
            if pd:
                patch_pdict_file(os.path.join(sim, "pDictBilirubin.csv"), pd)
            if m["sbml"]:
                patch_sbml_file(os.path.join(sim, "Bilirubin_Metabolism_V2.xml"), m["sbml"])
            xml_name = os.path.basename(p.cc3d_xml() or "BilirubinLobule.xml")
            xml = os.path.join(sim, xml_name)
            if m["steps"]:
                write_steps(xml, m["steps"], backup=False)
            else:
                m["steps"] = read_steps(xml)
            main_p = find_main_script(sim)
            if main_p:
                with open(main_p, encoding="utf-8") as fh:
                    code = fh.read()
                if "studio-prof" not in code and "CompuCellSetup.run()" in code:
                    code = code.replace("CompuCellSetup.run()", PROFILE_HOOK + "\nCompuCellSetup.run()", 1)
                    with open(main_p, "w", encoding="utf-8") as fh:
                        fh.write(code)
            if m["snapshot_every"] > 0:
                main = find_main_script(sim)
                if main:
                    with open(os.path.join(sim, "studio_snapshot.py"), "w", encoding="utf-8") as fh:
                        fh.write(SNAPSHOT_SRC)
                    with open(main, encoding="utf-8") as fh:
                        code = fh.read()
                    hook = SNAPSHOT_HOOK.replace("{freq}", str(m["snapshot_every"]))
                    code = code.replace("CompuCellSetup.run()", hook + "\nCompuCellSetup.run()", 1)
                    with open(main, "w", encoding="utf-8") as fh:
                        fh.write(code)
                else:
                    m["error"] = "snapshots off: main script not found"
            cmd = [p.get("RUNSCRIPT"), "-i", os.path.join(pd_root, p.get("CC3D_FILE")),
                   "-o", os.path.join(rd, "cc3d_output"), "-f", "0"]
            job = Job(cmd, rd, os.path.join(rd, "cc3d_stdout.txt"), label=f"run {m['name']}").start()
            m["started"] = time.time()
            m["pid"] = job.proc.pid if job.proc else None
            self.save_meta(rid, m)
            with self.lock:
                self.jobs[rid] = job
                self.preparing.pop(rid, None)
            self.s.log_event(f"Run '{m['name']}' started", "run")
        except Exception as e:
            m["error"] = f"could not start: {e}"
            m["ended"] = time.time()
            self.save_meta(rid, m)
            with self.lock:
                self.preparing.pop(rid, None)
            self.s.log_event(f"Run '{m['name']}' could not start: {e}", "bad")
            self.s.notice(f"Run could not start: {e}", "bad")

    # ---- supervise ----------------------------------------------------------
    def tick(self):
        with self.lock:
            done = [(rid, j) for rid, j in self.jobs.items() if not j.running]
            for rid, _ in done:
                self.jobs.pop(rid, None)
        for rid, job in done:
            m = self.meta(rid) or {}
            m["ended"] = time.time()
            m["rc"] = job.rc
            m["stopped"] = m.get("stopped") or job.stopped
            self.save_meta(rid, m)
            st = self.status(rid, m)
            kind = {"done": "good", "stopped": "warn"}.get(st["status"], "bad")
            msg = f"Run '{m.get('name')}' {st['status_text']}"
            if st.get("error") and st["status"] == "failed":
                msg += f": {st['error']}"
            if st.get("hits") is not None and st.get("ntarget"):
                msg += f" · {st['hits']}/{st['ntarget']} targets"
            self.s.log_event(msg + f" after {fmt_dur(st.get('elapsed'))}", kind)
            self.s.notice(msg, kind, notify=True)

    def busy(self):
        with self.lock:
            return bool(self.jobs or self.preparing)

    def stop(self, rid):
        with self.lock:
            job = self.jobs.get(rid)
        m = self.meta(rid)
        if m:
            m["stopped"] = True
            self.save_meta(rid, m)
        if job:
            job.stop()
            return True
        pid = (m or {}).get("pid")
        if pid:                      # started before the app was restarted
            kill_tree(pid)
            return True
        return False

    def delete(self, rid):
        with self.lock:
            if rid in self.jobs or rid in self.preparing:
                raise RuntimeError("Stop the run first")
        rmtree(self.run_dir(rid))

    # ---- status --------------------------------------------------------------
    def diag_path(self, rid):
        return os.path.join(self.sim_dir(rid), "bilirubin_diag.csv")

    def status(self, rid, m=None):
        m = m or self.meta(rid) or {}
        rd = self.run_dir(rid)
        stdout = os.path.join(rd, "cc3d_stdout.txt")
        now = time.time()
        with self.lock:
            prep = self.preparing.get(rid)
            active = rid in self.jobs
        tail = tail_text(stdout, 6000)
        finished_ok = "SIMULATION FINISHED" in tail
        d = self.s.cache.get(self.diag_path(rid))
        cc3d_error = None
        if "Traceback (most recent call last)" in tail and not (d is not None and d.n):
            errs = [ln.strip() for ln in tail.splitlines()
                    if re.match(r"^\s*\w+(Error|Exception)\b", ln)]
            cc3d_error = errs[-1] if errs else "CompuCell3D stopped with an error (see the log)"
        if prep:
            status, text = "preparing", prep
        elif m.get("imported"):
            status, text = "done", "imported"
        elif active:
            status, text = "running", "running"
        elif m.get("error") and not m.get("started"):
            status, text = "failed", "could not start"
        elif cc3d_error:
            status, text = "failed", "CC3D error"
        elif finished_ok:
            status, text = "done", "finished"
        elif m.get("stopped"):
            status, text = "stopped", "stopped"
        elif m.get("ended"):
            status, text = "failed", f"failed (exit {m.get('rc')})"
        elif (mtime(stdout) or 0) > now - 900:
            status, text = "running", "running"
        else:
            status, text = "stopped", "interrupted"
        out = {"id": rid, "name": m.get("name", rid), "arm": m.get("arm", ""),
               "status": status, "status_text": text, "created": m.get("created"),
               "started": m.get("started"), "ended": m.get("ended"), "steps": m.get("steps"),
               "snapshot_every": m.get("snapshot_every"), "notes": m.get("notes", ""),
               "pdict": m.get("pdict", {}), "sbml": m.get("sbml", {}),
               "error": cc3d_error or m.get("error"), "rows": 0, "simmin": None, "mcs": None, "pct": None,
               "elapsed": None, "remaining": None, "speed": None, "scores": [], "hits": None,
               "ntarget": None, "valid": None,
               "starred": bool(m.get("starred")), "tags": m.get("tags", []),
               "imported": bool(m.get("imported")), "source_path": m.get("source_path"),
               "slimmed": m.get("slimmed"), "key": {},
               "snapshots": len(glob.glob(os.path.join(self.sim_dir(rid), "studio_snapshots", "snap_*.npz")))}
        if m.get("started"):
            end = m.get("ended") if status not in ("running",) else now
            if status == "done" and not m.get("ended"):
                end = mtime(stdout)
            out["elapsed"] = (end or now) - m["started"]
        if d is not None and d.n:
            out["rows"] = d.n
            out["simmin"] = d.last(d.tcol) if d.tcol else None
            out["mcs"] = d.last("MCS")
            if self.s.proj and m.get("arm"):
                sc = score_diag(self.s.proj, m["arm"], d)
                out["scores"] = [{"label": a, "col": b, "value": c, "lo": lo, "hi": hi, "hit": h}
                                 for a, b, c, lo, hi, h in sc]
                out["hits"] = sum(1 for s in sc if s[5])
                out["ntarget"] = len(sc)
            n_avg = self.s.proj.get("AVG_ROWS", 20) if self.s.proj else 20
            out["key"] = {c: d.tail_mean(c, n_avg) for c in KEY_RESULT_COLS if c in d.cols}
            val = validity_check(d, dict(self.s.proj.validity, require_rows=1)) if self.s.proj else None
            out["valid"] = val
        prof = None
        for ln in reversed(tail.splitlines()):
            if ln.startswith("[studio-prof] "):
                try:
                    prof = json.loads(ln[14:])
                except ValueError:
                    pass
                break
        out["prof"] = prof
        if status == "running" and not out["rows"]:
            out["status_text"] = "setting up"
            lines = [ln.strip() for ln in tail.splitlines() if ln.strip() and not ln.startswith("C:\\")
                     and "UserWarning" not in ln and "warnings.warn" not in ln]
            out["phase"] = lines[-1][:140] if lines else "starting CompuCell3D"
        if status == "done":
            out["pct"] = 1.0
        elif out["mcs"] and m.get("steps"):
            out["pct"] = max(0.0, min(1.0, out["mcs"] / m["steps"]))
            if status == "running" and out["elapsed"] and out["pct"] > 0.01:
                out["remaining"] = out["elapsed"] * (1 - out["pct"]) / out["pct"]
        if out["simmin"] and out["elapsed"]:
            out["speed"] = out["simmin"] / (out["elapsed"] / 3600.0)
        return out

    def all_status(self):
        return [self.status(r) for r in self.ids()]


# ==========================================================================
# lattice viewer
# ==========================================================================
class LatticeStore:
    def __init__(self, studio):
        self.s = studio
        self._cache = collections.OrderedDict()

    def _load(self, path):
        key = (path, mtime(path))
        if key in self._cache:
            self._cache.move_to_end(key)
            return self._cache[key]
        z = np.load(path, allow_pickle=False)
        d = {k: z[k] for k in z.files}
        d["names"] = json.loads(str(d["names"]))
        self._cache[key] = d
        while len(self._cache) > 12:
            self._cache.popitem(last=False)
        return d

    def sources(self):
        """Things that can be shown: runs with snapshots, and end-state maps."""
        out = []
        rr = self.s.regular
        for st in rr.all_status():
            snaps = self.snap_files(st["id"])
            if snaps or (st["status"] in ("running", "preparing", "queued") and st.get("snapshot_every")):
                out.append({"key": f"snap:{st['id']}", "label": f"{st['name']}",
                            "kind": "snapshots", "status": st["status"], "n": len(snaps),
                            "every": st.get("snapshot_every"), "mcs": st.get("mcs")})
            elif st["status"] in ("running", "preparing"):
                out.append({"key": f"nosnap:{st['id']}", "label": f"{st['name']}",
                            "kind": "nosnap", "status": st["status"], "n": 0})
            if os.path.isfile(self._percell(st["id"])):
                out.append({"key": f"end:{st['id']}", "label": f"{st['name']} - end state",
                            "kind": "end", "status": st["status"]})
        if self.s.proj and os.path.isfile(self.s.proj.p("DIAG_percell.csv")):
            out.append({"key": "end:__project__", "label": "Latest output in the Simulation folder",
                        "kind": "end", "status": "done"})
        out.sort(key=lambda x: x["status"] not in ("running", "preparing"))   # running first
        return out

    def snap_files(self, rid):
        return sorted(glob.glob(os.path.join(self.s.regular.sim_dir(rid), "studio_snapshots",
                                             "snap_*.npz")))

    def _percell(self, rid):
        if rid == "__project__":
            return self.s.proj.p("DIAG_percell.csv")
        return os.path.join(self.s.regular.sim_dir(rid), "DIAG_percell.csv")

    def _sincell(self, rid):
        if rid == "__project__":
            return self.s.proj.p("sin_cell_diag.csv")
        return os.path.join(self.s.regular.sim_dir(rid), "sin_cell_diag.csv")

    def info(self, key):
        kind, rid = key.split(":", 1)
        nx, ny, types = cc3d_lattice_info(self.s.proj.cc3d_xml())
        pal = type_palette(types)
        legend_types = [{"id": k, "name": v, "color": pal[k]} for k, v in sorted(types.items())]
        if kind in ("snap", "nosnap") and not (kind == "snap" and self.snap_files(rid)):
            st = self.s.regular.status(rid)
            last = [ln for ln in tail_text(os.path.join(self.s.regular.run_dir(rid), "cc3d_stdout.txt"),
                                           3000).splitlines() if ln.strip()]
            if kind == "nosnap" or not self.snap_files(rid):
                return {"kind": kind, "waiting": True, "steps": [], "fields": [], "nx": nx, "ny": ny,
                        "types": legend_types, "run_status": st.get("status"), "mcs": st.get("mcs"),
                        "every": st.get("snapshot_every"), "last_line": last[-1][:200] if last else ""}
        if kind == "snap":
            files = self.snap_files(rid)
            steps = [int(re.search(r"snap_(\d+)\.npz", f).group(1)) for f in files]
            names = self._load(files[-1])["names"] if files else []
            fields = [{"key": n, "label": n.split(":", 1)[1], "group":
                       "Per-cell model species" if n.startswith("sbml:") else "Cell properties"}
                      for n in names]
            return {"kind": kind, "steps": steps, "fields": fields, "nx": nx, "ny": ny,
                    "types": legend_types, "mcs_per_min": 60}
        hep = read_diag(self._percell(rid))
        sin = read_diag(self._sincell(rid))
        fields = []
        skip = {"cell_id", "xCOM", "yCOM", "x", "y", "z"}
        if hep:
            fields += [{"key": f"hep:{c}", "label": c, "group": "Hepatocytes (end of run)"}
                       for c in hep.header if c not in skip]
        if sin:
            fields += [{"key": f"sin:{c}", "label": c, "group": "Sinusoid cells (end of run)"}
                       for c in sin.header if c not in skip]
        return {"kind": kind, "steps": [], "fields": fields, "nx": nx, "ny": ny,
                "types": legend_types}

    # ---- rendering -----------------------------------------------------------
    def render(self, key, mcs=None, field="type", log=False, borders=True):
        kind, rid = key.split(":", 1)
        nx, ny, types = cc3d_lattice_info(self.s.proj.cc3d_xml())
        pal = {k: np.array(_hex(v), np.uint8) for k, v in type_palette(types).items()}
        if kind == "snap":
            return self._render_snap(rid, mcs, field, log, borders, pal, types)
        return self._render_end(rid, field, log, pal, types, nx, ny)

    def _pick_snap(self, rid, mcs):
        files = self.snap_files(rid)
        if not files:
            raise RuntimeError("no snapshots yet")
        steps = [int(re.search(r"snap_(\d+)\.npz", f).group(1)) for f in files]
        if mcs is None:
            i = len(files) - 1
        else:
            i = min(range(len(steps)), key=lambda k: abs(steps[k] - mcs))
        lat_i = i
        while lat_i >= 0 and "lattice" not in self._load(files[lat_i]):
            lat_i -= 1
        if lat_i < 0:
            lat_i = next((k for k in range(len(files)) if "lattice" in self._load(files[k])), None)
            if lat_i is None:
                raise RuntimeError("no lattice saved yet")
        return files, steps, i, lat_i

    def _render_snap(self, rid, mcs, field, log, borders, pal, types):
        files, steps, i, lat_i = self._pick_snap(rid, mcs)
        snap = self._load(files[i])
        lat = self._load(files[lat_i])["lattice"]
        ids, ctypes = snap["ids"], snap["types"]
        order = np.argsort(ids)
        sid = ids[order]
        pos = np.searchsorted(sid, lat)
        pos = np.clip(pos, 0, len(sid) - 1)
        valid = (lat > 0) & (sid[pos] == lat)
        idx = np.where(valid, order[pos], -1)
        ptype = np.where(valid, ctypes[np.maximum(idx, 0)], 0)
        img = np.zeros(lat.shape + (3,), np.uint8)
        for tid, col in pal.items():
            img[ptype == tid] = col
        legend = {"mode": "type"}
        if field and field != "type" and field in snap["names"]:
            j = snap["names"].index(field)
            v = snap["values"][:, j].astype(np.float64)
            legend = self._apply_values(img, valid, idx, v, log, field)
        if borders:
            self._borders(img, lat)
        alpha = np.where(lat > 0, 255, 0).astype(np.uint8)[..., None]     # Medium transparent
        img = np.concatenate([img, alpha], axis=2)[::-1]                   # y up, like CC3D Player
        return {"png": png_bytes(np.ascontiguousarray(img)), "mcs": steps[i], "index": i,
                "lattice_mcs": steps[lat_i], "legend": legend}

    def _apply_values(self, img, valid, idx, v, log, field):
        fin = np.isfinite(v)
        if log:
            fin &= v > 0
        if not fin.any():
            return {"mode": "value", "field": field, "min": None, "max": None, "empty": True}
        vv = np.log10(v[fin]) if log else v[fin]
        lo, hi = float(np.percentile(vv, 1)), float(np.percentile(vv, 99))
        if hi <= lo:
            hi = lo + (abs(lo) * 1e-6 or 1e-9)
        cellv = np.full(v.shape, np.nan)
        cellv[fin] = vv
        pix = np.where(valid, cellv[np.maximum(idx, 0)], np.nan)
        has = np.isfinite(pix)
        img[has] = ramp((pix[has] - lo) / (hi - lo))
        # cells without this value: fade their type colour
        nov = valid & ~has
        img[nov] = (img[nov].astype(np.float32) * 0.35 + 0.65 * 240).astype(np.uint8)
        return {"mode": "value", "field": field, "min": (10 ** lo) if log else lo,
                "max": (10 ** hi) if log else hi, "log": bool(log), "n": int(fin.sum()),
                "ramp": ["#%02x%02x%02x" % tuple(c) for c in SEQ_RAMP]}

    @staticmethod
    def _borders(img, lat):
        edge = np.zeros(lat.shape, bool)
        edge[:, :-1] |= lat[:, :-1] != lat[:, 1:]
        edge[:-1, :] |= lat[:-1, :] != lat[1:, :]
        img[edge] = (img[edge].astype(np.float32) * 0.45).astype(np.uint8)

    def _render_end(self, rid, field, log, pal, types, nx, ny):
        hep = read_diag(self._percell(rid))
        sin = read_diag(self._sincell(rid))
        nx, ny = nx or 800, ny or 800
        img = np.zeros((ny, nx, 3), np.uint8)
        img[:] = pal.get(0, np.array([247, 247, 245], np.uint8))
        name_to_id = {v: k for k, v in types.items()}
        pts = []
        for d, tname, xs, ys, pref in ((sin, "SIN", "x", "y", "sin:"),
                                       (hep, "HEP", "xCOM", "yCOM", "hep:")):
            if d is None or xs not in d.cols:
                continue
            col = pal.get(name_to_id.get(tname, -1), np.array([150, 150, 150], np.uint8))
            vals = None
            if field.startswith(pref) and field[len(pref):] in d.cols:
                vals = np.array(d.cols[field[len(pref):]], float)
            pts.append((np.array(d.cols[xs], float), np.array(d.cols[ys], float), col, vals,
                        4 if tname == "SIN" else 6))
        allv = np.concatenate([p[3] for p in pts if p[3] is not None]) if any(
            p[3] is not None for p in pts) else None
        legend = {"mode": "type"}
        lo = hi = None
        if allv is not None:
            fin = np.isfinite(allv) & ((allv > 0) if log else True)
            if fin.any():
                vv = np.log10(allv[fin]) if log else allv[fin]
                lo, hi = float(np.percentile(vv, 1)), float(np.percentile(vv, 99))
                hi = hi if hi > lo else lo + 1e-9
                legend = {"mode": "value", "field": field, "min": (10 ** lo) if log else lo,
                          "max": (10 ** hi) if log else hi, "log": bool(log), "n": int(fin.sum()),
                          "ramp": ["#%02x%02x%02x" % tuple(c) for c in SEQ_RAMP]}
        for xs, ys, col, vals, r in pts:
            yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
            disk = (xx ** 2 + yy ** 2) <= r * r
            ox, oy = xx[disk], yy[disk]
            for k in range(len(xs)):
                if not (math.isfinite(xs[k]) and math.isfinite(ys[k])):
                    continue
                px_ = (int(round(xs[k])) + ox).clip(0, nx - 1)
                py_ = (int(round(ys[k])) + oy).clip(0, ny - 1)
                c = col
                if vals is not None and lo is not None:
                    v = vals[k]
                    if math.isfinite(v) and (v > 0 or not log):
                        vv = math.log10(v) if log else v
                        c = ramp(np.array([(vv - lo) / (hi - lo)]))[0]
                    else:
                        c = (col.astype(np.float32) * 0.35 + 0.65 * 240).astype(np.uint8)
                img[py_, px_] = c
        bg = pal.get(0, np.array([247, 247, 245], np.uint8))
        alpha = np.where(np.all(img == bg, axis=2), 0, 255).astype(np.uint8)[..., None]
        img = np.concatenate([img, alpha], axis=2)[::-1]
        legend["approx"] = True
        return {"png": png_bytes(np.ascontiguousarray(img)), "mcs": None, "index": 0,
                "legend": legend}

    def cell_at(self, key, mcs, x, y):
        kind, rid = key.split(":", 1)
        if kind != "snap":
            return self._cell_end(rid, x, y)
        files, steps, i, lat_i = self._pick_snap(rid, mcs)
        lat = self._load(files[lat_i])["lattice"]
        ny = lat.shape[0]
        yy = ny - 1 - int(y)
        xx = int(x)
        if not (0 <= xx < lat.shape[1] and 0 <= yy < ny):
            return None
        cid = int(lat[yy, xx])
        _, _, types = cc3d_lattice_info(self.s.proj.cc3d_xml())
        if cid == 0:
            return {"id": 0, "type": types.get(0, "Medium"), "x": xx, "y": yy, "values": {}}
        snap = self._load(files[i])
        hit = np.nonzero(snap["ids"] == cid)[0]
        if not len(hit):
            return {"id": cid, "type": "?", "x": xx, "y": yy, "values": {}}
        k = hit[0]
        vals = {n: float(snap["values"][k, j]) for j, n in enumerate(snap["names"])
                if np.isfinite(snap["values"][k, j])}
        return {"id": cid, "type": types.get(int(snap["types"][k]), str(snap["types"][k])),
                "x": xx, "y": yy, "values": vals}

    def _cell_end(self, rid, x, y):
        best = None
        ny = cc3d_lattice_info(self.s.proj.cc3d_xml())[1] or 800
        yy = ny - 1 - y
        for d, xs, ys, tname in ((read_diag(self._percell(rid)), "xCOM", "yCOM", "HEP"),
                                 (read_diag(self._sincell(rid)), "x", "y", "SIN")):
            if d is None or xs not in d.cols:
                continue
            for k, (a, b) in enumerate(zip(d.cols[xs], d.cols[ys])):
                dist = (a - x) ** 2 + (b - yy) ** 2
                if best is None or dist < best[0]:
                    best = (dist, d, k, tname)
        if not best or best[0] > 100:
            return None
        _, d, k, tname = best
        vals = {c: d.cols[c][k] for c in d.header if math.isfinite(d.cols[c][k])}
        return {"id": int(vals.get("cell_id", -1)), "type": tname, "x": int(x), "y": int(yy),
                "values": vals}


# ==========================================================================
# the studio (shared state + supervisor)
# ==========================================================================
class Studio:
    def __init__(self):
        self.settings = load_settings()
        self.lock = threading.RLock()
        self.proj = None
        self.cache = DiagCache()
        self.runner = SweepRunner(self)
        self.runner.workers = int(self.settings.get("workers", 2))
        _nq = self.runner.restore()
        if _nq:
            print(f"restored {_nq} queued sweep run(s) from before the restart")
        self.regular = RegularRuns(self)
        self.zotero = ZoteroSync(self)
        self.drive = DriveSync(self)
        self.port = None
        self.lattice = LatticeStore(self)
        self.pipe_job = None
        self.pipe_key = None
        self.pipe_handled = True
        self.runs = []
        self._prev_status = None
        self.activity = self._load_activity()
        self.notices = []
        self._notice_id = 0
        self.last_ping = time.time()
        self.window_seen = False
        self.started = time.time()
        self.stop_flag = threading.Event()
        self._awake = False
        self.steps = None
        self.py_check = {}
        sd = self._initial_sim_dir()
        if sd:
            self.open_project(sd)

    # ---- basics ----------------------------------------------------------------
    def _initial_sim_dir(self):
        for d in (self.settings.get("sim_dir"), app_dir(), os.path.dirname(app_dir()),
                  os.path.dirname(os.path.dirname(app_dir())), os.getcwd()):
            if d and os.path.isfile(os.path.join(d, CONFIG_FILE)):
                return d
        return None

    def open_project(self, sim_dir):
        self.proj = Project(sim_dir)
        self.settings["sim_dir"] = self.proj.sim_dir
        save_settings(self.settings)
        self._prev_status = None
        self.scan()

    def python_exe(self):
        p = self.settings.get("python")
        if p and os.path.isfile(p):
            return p
        return detect_python() or p or "python"

    def logs_dir(self):
        root = self.proj.runs_root if self.proj else ""
        return os.path.join(root, "_studio_logs") if root else os.path.join(
            os.path.dirname(settings_file()), "logs")

    def toast(self, msg, kind="info"):
        self.notice(msg, kind)

    def notice(self, msg, kind="info", notify=False):
        with self.lock:
            self._notice_id += 1
            self.notices.append({"id": self._notice_id, "msg": msg, "kind": kind,
                                 "notify": bool(notify and self.settings.get("notify", True))})
            self.notices = self.notices[-50:]

    # ---- activity ----------------------------------------------------------
    def _activity_file(self):
        return os.path.join(os.path.dirname(settings_file()), "activity.jsonl")

    def _load_activity(self):
        out = []
        try:
            with open(self._activity_file(), encoding="utf-8") as fh:
                for line in fh:
                    try:
                        out.append(json.loads(line))
                    except ValueError:
                        pass
        except OSError:
            pass
        return out[-400:]

    def log_event(self, msg, kind="info"):
        ev = {"t": time.time(), "kind": kind, "msg": msg}
        with self.lock:
            self.activity.append(ev)
            self.activity = self.activity[-400:]
        try:
            with open(self._activity_file(), "a", encoding="utf-8") as fh:
                fh.write(json.dumps(ev) + "\n")
        except OSError:
            pass

    # ---- scanning / supervisor ---------------------------------------------------
    def sweep_arms(self):
        if not self.proj:
            return []
        arms = [a for a in self.settings.get("arms") or [] if a in self.proj.arms]
        return arms or [a for a in self.proj.get("ARMS_TO_RUN", []) if a in self.proj.arms]

    def scan(self):
        p = self.proj
        if not p:
            self.runs = []
            return
        steps = read_steps(p.cc3d_xml())
        self.steps = steps
        try:
            runs = scan_runs(p, self.sweep_arms(), p.design_ids(), set(self.runner.active),
                             self.cache, self.logs_dir(), steps)
        except Exception:
            traceback.print_exc()
            runs = []
        self.runs = runs
        self._note_transitions()

    def _note_transitions(self):
        cur = {r.key: r for r in self.runs}
        if self._prev_status is None:
            self._prev_status = {k: r.status for k, r in cur.items()}
            return
        finished = 0
        for k, r in cur.items():
            old = self._prev_status.get(k)
            if old is None or old == r.status:
                continue
            if r.status == "running":
                self.log_event(f"Sweep: {r.arm} sample {r.rid} started", "run")
            elif old == "running":
                if r.status == "done":
                    misses = [s[0] for s in r.scores if not s[5]]
                    kind = "good" if not misses and not r.valid_msg else "warn"
                    msg = (f"Sweep: {r.arm} sample {r.rid} finished in {fmt_dur(r.elapsed)} · "
                           f"{r.hits}/{r.ntarget} targets"
                           + (f" (missed: {', '.join(misses)})" if misses else ""))
                else:
                    kind = "bad" if r.status in ("failed", "error") else "warn"
                    msg = f"Sweep: {r.arm} sample {r.rid} {r.status}" + (
                        f" · {r.valid_msg}" if r.valid_msg else "")
                self.log_event(msg, kind)
                finished += 1
        self._prev_status = {k: r.status for k, r in cur.items()}
        if finished:
            self.notice(f"{finished} sweep run(s) finished", "good", notify=True)
            if not self.runner.busy and not any(r.status == "running" for r in self.runs):
                self.log_event("All queued sweep runs finished. Next: Analyse.", "good")

    def busy(self):
        return (self.runner.busy or self.regular.busy()
                or bool(self.pipe_job and self.pipe_job.running))

    def supervise(self):
        last_scan = 0
        while not self.stop_flag.is_set():
            try:
                with self.lock:
                    self.runner.tick()
                    fin = list(self.runner.finished)
                    self.runner.finished.clear()
                for k, rc, stopped in fin:
                    if stopped:
                        self.log_event(f"Sweep: {k[0]} sample {k[1]} stopped", "warn")
                self.regular.tick()
                self._check_pipeline()
                dymola_auto(self)
                try:
                    self.drive.tick()
                except Exception:
                    traceback.print_exc()
                busy = self.busy()
                want = busy and self.settings.get("keep_awake", True)
                if want != self._awake:
                    keep_awake(want)
                    self._awake = want
                interval = 4 if busy else 10
                if fin or time.time() - last_scan > interval:
                    self.scan()
                    last_scan = time.time()
                # Quit only when the Studio window is really gone and nothing is running.
                # A quiet window is NOT enough: Edge pauses minimised/background app
                # windows, so missing check-ins alone used to shut Studio down under you.
                quiet = time.time() - self.last_ping
                if (self.window_seen and quiet > 180 and not busy and not self.drive.busy()
                        and not os.environ.get("BSS_STAY")):
                    if time.time() - getattr(self, "_win_check", 0) > 60:
                        self._win_check = time.time()
                        alive = studio_window_alive()
                        if alive is False or (alive is None and quiet > 24 * 3600):
                            self.stop_flag.set()
            except Exception:
                traceback.print_exc()
            self.stop_flag.wait(1.0)
        keep_awake(False)

    # ---- pipeline ------------------------------------------------------------------
    PIPE_LABEL = {"screen": "Influence screen", "design": "Build sample design",
                  "dryrun": "Dry run", "one": "Sweep test run (sample 0)",
                  "analyze": "Analysis", "smoke": "Smoke test (sweep plan)",
                  "analyze_pilot": "Pilot analysis", "analyze_b1": "Stop-rule check (batch 1)"}

    def run_pipeline(self, key, opts):
        p = self.proj
        if not p:
            raise RuntimeError("No Simulation folder loaded")
        if self.pipe_job and self.pipe_job.running:
            raise RuntimeError("A pipeline step is already running")
        py = self.python_exe()
        if not os.path.isfile(py):
            raise RuntimeError("CompuCell3D's python.exe was not found (Settings)")
        if key == "screen":
            cmd = [py, "-u", "lhs_screen.py", "--sbml", p.p("Bilirubin_Metabolism_V2.xml"),
                   "-n", str(int(opts.get("n", 500)))]
        elif key == "design":
            if self.runner.busy:
                raise RuntimeError("Stop the sweep before rebuilding the design")
            if opts.get("archive"):
                n = archive_runs(p)
                self.log_event(f"Archived {n} sweep run folder(s) before rebuilding the design")
            cmd = [py, "-u", "lhs_cc3d_design.py"]
        elif key == "dryrun":
            cmd = [py, "-u", "lhs_cc3d_run.py", "--dry-run"]
        elif key == "one":
            arm0 = (p.get("ARMS_TO_RUN") or ["healthy"])[0]
            self.clear_sweep_outputs(arm0, 0)
            cmd = [py, "-u", "lhs_cc3d_run.py", "--only", "0", "--arms", arm0]
        elif key == "analyze":
            cmd = [py, "-u", "lhs_cc3d_analyze.py"]
        elif key == "analyze_pilot":
            cmd = [py, "-u", "lhs_cc3d_analyze.py", "--pilot-only"]
        elif key == "analyze_b1":
            cmd = [py, "-u", "lhs_cc3d_analyze.py", "--batches", "1"]
        elif key == "smoke":
            arms = [a for a in (opts.get("arms") or p.get("ARMS_TO_RUN") or []) if a in p.arms]
            cmd = [py, "-u", "lhs_cc3d_run.py", "--only", str(int(opts.get("rid", 0))),
                   "--arms", ",".join(arms), "--steps", str(int(opts.get("steps", 1200))),
                   "--tag", "smoke"]
        else:
            raise RuntimeError(f"unknown step {key}")
        log = os.path.join(self.logs_dir(), f"pipeline_{key}_{dt.datetime.now():%Y%m%d_%H%M%S}.log")
        self.pipe_job = Job(cmd, p.sim_dir, log, label=self.PIPE_LABEL[key]).start()
        self.pipe_key = key
        self.pipe_handled = False
        self.log_event(f"{self.PIPE_LABEL[key]} started", "run")

    def _check_pipeline(self):
        j = self.pipe_job
        if j and not j.running and not self.pipe_handled:
            self.pipe_handled = True
            ok = j.rc == 0 and not j.stopped
            msg = "stopped" if j.stopped else ("finished" if ok else f"failed (exit {j.rc})")
            self.log_event(f"{j.label} {msg} after {fmt_dur((j.t1 or time.time()) - j.t0)}",
                           "good" if ok else ("warn" if j.stopped else "bad"))
            self.notice(f"{j.label} {msg}", "good" if ok else "bad", notify=True)
            if self.proj:
                self.proj.reload()
                try:
                    plan_on_pipeline_done(self, self.pipe_key, ok)
                except Exception:
                    traceback.print_exc()

    def clear_sweep_outputs(self, arm, rid):
        root = self.proj.runs_root
        name = f"{arm}_{rid:04d}"
        try:
            ents = os.listdir(root)
        except OSError:
            ents = []
        for d in [name, f"_work_{name}"] + [e for e in ents if e.startswith(name + "_FAILED_")]:
            rmtree(os.path.join(root, d))

    # ---- next step ----------------------------------------------------------------
    def next_step(self):
        p = self.proj
        if not p:
            return ("Choose your Simulation folder", "Point Studio at the folder that holds "
                    "lhs_config.py.", "Open settings", "goto:settings")
        if p.error:
            return ("Fix lhs_config.py / lhs_priors.py", p.error, "Open settings", "goto:settings")
        if not os.path.isfile(self.python_exe()):
            return ("Find CompuCell3D's Python", "Studio runs everything with CompuCell3D's "
                    "python.exe and could not find it.", "Open settings", "goto:settings")
        reg = [r for r in self.regular.all_status() if r["status"] in ("running", "preparing")]
        if self.busy() or reg or any(r.status == "running" for r in self.runs):
            n = len(reg) + sum(1 for r in self.runs if r.status == "running")
            rem = [r["remaining"] for r in reg if r.get("remaining")] + \
                  [r.remaining for r in self.runs if r.status == "running" and r.remaining]
            return ("Runs in progress", f"{n} run(s) going"
                    + (f"; the next should finish in about {fmt_dur(min(rem))}" if rem else "")
                    + ". You can close this window - runs keep going, and Studio picks them up "
                      "again when reopened.", "Watch runs",
                    "goto:runs" if reg else "goto:sweep")
        if any(r.status == "stopped" for r in self.runs):
            n = sum(1 for r in self.runs if r.status == "stopped")
            return ("Clean up interrupted sweep runs", f"{n} sweep run(s) were interrupted and "
                    "left work folders behind.", "Clean up", "action:clean")
        cols = set(p.diag_columns())
        missing = [c for _, c, *_ in p.targets if cols and c not in cols]
        if missing:
            return ("Fix target columns", "Not in bilirubin_diag.csv, so they can never pass: "
                    + ", ".join(missing), "Open targets", "goto:targets")
        if not self.regular.ids():
            return ("Try a quick run", "Start a short run (about 20 simulated minutes) on the "
                    "Runs page to see the lobule and the outputs in Studio.", "New run",
                    "goto:runs")
        inf = p.json_file(INFLUENCE_FILE)
        if not inf:
            return ("Run the influence screen", "A few-minute single-cell screen that shows "
                    "which parameters barely matter, so the sweep spends its runs where they "
                    "count.", "Open pipeline", "goto:pipeline")
        cur = {e[0]: e[5] for e in p.priors}
        cls = {e[0]: e[3] for e in p.priors}
        pending = [k for k, v in inf.get("suggested_influence", {}).items()
                   if k in cur and abs(cur[k] - v) > 1e-9
                   and not (v < cur[k] and cls.get(k) in p.protected)]
        if pending:
            return ("Review the screen's suggestions", f"{len(pending)} parameter(s) could be "
                    "narrowed: " + ", ".join(pending[:6]) + ("…" if len(pending) > 6 else ""),
                    "Review priors", "goto:targets")
        d_t = mtime(p.p(DESIGN_FILE))
        info = p.design_info()
        src_t = max(mtime(p.p(PRIORS_FILE)) or 0, mtime(p.p(CONFIG_FILE)) or 0)
        if not d_t or info.get("n") != p.get("N_SAMPLES") or info.get("seed") != p.get("SEED") \
                or src_t > d_t + 2:
            return ("Rebuild the sample design", "Priors or settings changed since the design "
                    "was built.", "Open pipeline", "goto:pipeline")
        left = [r for r in self.runs if r.status in ("pending", "failed", "stopped", "short", "error")]
        if left:
            return ("Run the sweep", f"{len(left)} of {len(self.runs)} sweep runs still to do.",
                    "Open sweep", "goto:sweep")
        last_done = max((r.end or 0 for r in self.runs if r.status == "done"), default=0)
        if last_done > (mtime(p.p(SUMMARY_FILE)) or 0):
            return ("Analyse the sweep", "Runs have finished since the last analysis.",
                    "Open pipeline", "goto:pipeline")
        return ("Review the results", "Every sweep run is finished and analysed.",
                "Open results", "goto:results")

    # ---- health ----------------------------------------------------------------
    def health(self):
        rows = []
        p = self.proj
        if not p:
            return [{"kind": "bad", "name": "Simulation folder", "detail": "not set"}]
        rows.append({"kind": "bad" if p.error else "good", "name": "lhs_config.py / lhs_priors.py",
                     "detail": p.error or "loaded"})
        py = self.python_exe()
        extra = self.py_check.get(py, "")
        rows.append({"kind": "good" if os.path.isfile(py) and "roadrunner" in extra else
                     ("warn" if os.path.isfile(py) else "bad"), "name": "CompuCell3D Python",
                     "detail": (py + (" · " + extra if extra else " · not tested yet"))
                     if os.path.isfile(py) else "not found"})
        cc3d = os.path.join(p.project_dir, p.get("CC3D_FILE", "")) if p.project_dir else ""
        rows.append({"kind": "good" if os.path.isfile(cc3d) else "bad", "name": "Project .cc3d",
                     "detail": cc3d or "PROJECT_DIR not set"})
        rs = p.get("RUNSCRIPT", "")
        rows.append({"kind": "good" if os.path.isfile(rs) else "bad", "name": "CC3D run script",
                     "detail": rs or "not set"})
        rr = p.runs_root
        pdir = p.project_dir
        inside = bool(rr and pdir and os.path.normcase(os.path.abspath(rr)).startswith(
            os.path.normcase(os.path.abspath(pdir)) + os.sep))
        rows.append({"kind": "bad" if inside or not rr else "good", "name": "Sweep runs folder",
                     "detail": rr + (" - inside the project folder!" if inside else "")})
        rows.append({"kind": "good" if p.run_script_patched() else "warn",
                     "name": "Timeout fix", "detail": "present" if p.run_script_patched()
                     else "missing in lhs_cc3d_run.py"})
        cols = set(p.diag_columns())
        missing = [c for _, c, *_ in p.targets if cols and c not in cols]
        rows.append({"kind": "bad" if missing else "good", "name": "Target columns",
                     "detail": ("missing: " + ", ".join(missing)) if missing else
                     f"{len(p.targets)} targets, all found"})
        return rows

    # ---- state for the UI ---------------------------------------------------------
    def state(self, since=0):
        p = self.proj
        c = collections.Counter(r.status for r in self.runs)
        med = None
        el = sorted(r.elapsed for r in self.runs if r.status == "done" and r.elapsed)
        if el:
            med = el[len(el) // 2]
        title, text, btn, action = self.next_step()
        regs = self.regular.all_status()
        spd = sorted([r.speed for r in self.runs if r.speed and r.status in ("done", "running", "short")]
                     + [r["speed"] for r in regs if r.get("speed")])
        with self.lock:
            notices = [n for n in self.notices if n["id"] > since]
            q = len(self.runner.queue)
            act = len(self.runner.active)
        eta = None
        if med and (q or act):
            eta = med * math.ceil((q + act) / max(1, self.runner.workers))
        by_rid = collections.defaultdict(dict)
        for r in self.runs:
            if r.status == "done" and not r.valid_msg:
                by_rid[r.rid][r.arm] = r
        arms = self.sweep_arms()
        complete = [d for d in by_rid.values() if arms and all(a in d for a in arms)]
        feas = sum(1 for d in complete if all(d[a].hits == d[a].ntarget for a in arms))
        pj = self.pipe_job
        return {
            "app": {"name": APP_NAME, "version": APP_VERSION, "pid": os.getpid(),
                    "update": bool(SRC_MTIME and (mtime(my_source()) or 0) > SRC_MTIME + 1),
                    "external": bool(globals().get("EXTERNAL_SOURCE"))},
            "project": {"sim_dir": p.sim_dir if p else None, "runs_root": p.runs_root if p else None,
                        "runs_home": self.regular.home, "error": p.error if p else None,
                        "arms": list(p.arms) if p else [], "steps": self.steps},
            "python": {"path": self.python_exe(), "ok": os.path.isfile(self.python_exe())},
            "next": {"title": title, "text": text, "button": btn, "action": action},
            "sweep": {"total": len(self.runs), "counts": dict(c), "queued": q, "active": act,
                      "paused": self.runner.paused, "workers": self.runner.workers,
                      "median": med, "eta": eta, "feasible": feas, "complete": len(complete),
                      "arms": arms},
            "regular": {"running": sum(1 for r in regs if r["status"] in ("running", "preparing")),
                        "total": len(regs),
                        "active": [r for r in regs if r["status"] in ("running", "preparing")]},
            "speed": spd[len(spd) // 2] if spd else None,
            "pipeline": {"key": self.pipe_key, "running": bool(pj and pj.running),
                         "label": pj.label if pj else None,
                         "elapsed": (time.time() - pj.t0) if pj and pj.running else None},
            "busy": self.busy(),
            "settings": {k: self.settings.get(k) for k in ("keep_awake", "notify", "workers")},
            "notices": notices,
            "activity": list(reversed(self.activity[-120:])),
        }


# ==========================================================================
# HTTP API
# ==========================================================================
STUDIO = None


def _persistent_token():
    """Same token across restarts, so an open window keeps working if Studio restarts."""
    p = os.path.join(os.path.dirname(settings_file()), "token")
    try:
        with open(p, encoding="utf-8") as fh:
            tok = fh.read().strip()
        if len(tok) >= 16:
            return tok
    except OSError:
        pass
    tok = secrets.token_urlsafe(16)
    try:
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "w", encoding="utf-8") as fh:
            fh.write(tok)
    except OSError:
        pass
    return tok


TOKEN = _persistent_token()
PREFERRED_PORT = 47821


class StudioHTTPServer(ThreadingHTTPServer):
    allow_reuse_address = not IS_WIN      # on Windows reuse would let two servers share the port
    daemon_threads = True


def my_source():
    return globals().get("EXTERNAL_SOURCE") or os.path.abspath(globals().get("__file__") or sys.argv[0])


SRC_MTIME = None


def relaunch_self(wait_pid=None):
    env = child_env()
    env.pop("BSS_NO_EXTERNAL", None)          # the new process must load the newest studio.py
    if wait_pid:
        env["BSS_WAIT_PID"] = str(wait_pid)
    cmd = [sys.executable] if getattr(sys, "frozen", False) else [sys.executable, my_source()]
    kw = dict(stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env,
              cwd=os.path.dirname(my_source()))
    if IS_WIN:
        kw["creationflags"] = 0x00000008 | subprocess.CREATE_NEW_PROCESS_GROUP
    else:
        kw["start_new_session"] = True
    subprocess.Popen(cmd, **kw)


def _wait_for_exit(pid, timeout=40):
    t0 = time.time()
    while time.time() - t0 < timeout:
        try:
            with urllib.request.urlopen(f"http://127.0.0.1:{PREFERRED_PORT}/api/ping", timeout=1) as r:
                if json.loads(r.read().decode()).get("pid") != pid:
                    return
        except Exception:
            return
        time.sleep(0.5)


def studio_window_alive():
    """True/False: is a browser window using Studio's private profile still running?
    None when it can't be told (then Studio stays up)."""
    if os.environ.get("BSS_NO_WINDOW"):
        return None
    prof = os.path.join(os.path.dirname(settings_file()), "window")
    if not IS_WIN:
        try:
            r = subprocess.run(["ps", "-eo", "args="], capture_output=True, text=True, timeout=20)
            return prof in r.stdout
        except Exception:
            return None
    ps = ("Get-CimInstance Win32_Process -Filter \"Name='msedge.exe' or Name='chrome.exe'\" | "
          "Select-Object -ExpandProperty CommandLine")
    try:
        r = subprocess.run(["powershell", "-NoProfile", "-Command", ps], capture_output=True, text=True,
                           timeout=60, stdin=subprocess.DEVNULL, creationflags=NO_WINDOW)
        if r.returncode != 0:
            return None
        return prof.lower() in (r.stdout or "").lower()
    except Exception:
        return None


def _num(v):
    if v is None:
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def sweep_rows(s):
    p = s.proj
    queued = set(s.runner.queue)
    out = []
    for r in s.runs:
        st = "queued" if (r.key in queued and r.status == "pending") else r.status
        out.append({"key": r.name, "arm": r.arm, "rid": r.rid, "status": st,
                    "pct": r.pct, "remaining": r.remaining, "rows": r.rows,
                    "simmin": _num(r.simmin), "elapsed": r.elapsed, "speed": _num(r.speed),
                    "hits": r.hits, "ntarget": r.ntarget, "valid": r.valid_msg,
                    "scores": {s_[1]: {"v": _num(s_[2]), "hit": s_[5]} for s_ in r.scores}})
    cover = []
    done = [r for r in s.runs if r.status == "done" and not r.valid_msg]
    for arm, col, lo, hi, label in (p.targets if p else []):
        vals = [x[2] for r in done if r.arm == arm for x in r.scores if x[1] == col and x[2] is not None]
        cover.append({"label": label, "arm": arm, "col": col, "lo": lo, "hi": hi,
                      "n": len(vals), "hit": sum(1 for v in vals if lo <= v <= hi),
                      "min": min(vals) if vals else None, "max": max(vals) if vals else None})
    tcols = []
    for a, c, *_ in (p.targets if p else []):
        if c not in tcols:
            tcols.append(c)
    return {"rows": out, "coverage": cover, "target_cols": tcols}


def plot_sources(s):
    out = []
    for r in s.regular.all_status():
        dp = s.regular.diag_path(r["id"])
        if os.path.isfile(dp):
            out.append({"key": f"run:{r['id']}", "label": r["name"], "group": "Runs",
                        "status": r["status"], "arm": r["arm"]})
    for r in s.runs:
        if r.diag_path and os.path.isfile(r.diag_path):
            out.append({"key": f"sweep:{r.name}", "label": f"Sweep {r.arm} #{r.rid}",
                        "group": "Sweep", "status": r.status, "arm": r.arm})
    if s.proj:
        for f in s.proj.reference_diags():
            rel = os.path.relpath(f, s.proj.sim_dir)
            low = rel.lower()
            arm = next((a for a, h in (("gilbert", "gilbert"), ("haemolysis", "hemo"),
                                       ("cn2", "crigler"), ("cn2", "cn2"), ("healthy", "health"))
                        if h in low and a in s.proj.arms), "")
            out.append({"key": f"file:{rel}", "label": rel, "group": "Files in Simulation folder",
                        "status": "file", "arm": arm})
    return out


def source_path(s, key):
    kind, rest = key.split(":", 1)
    if kind == "run":
        return s.regular.diag_path(rest)
    if kind == "sweep":
        for r in s.runs:
            if r.name == rest:
                return r.diag_path
        return None
    if kind == "file":
        p = os.path.normpath(os.path.join(s.proj.sim_dir, rest))
        if not p.startswith(os.path.normpath(s.proj.sim_dir)):
            return None
        return p
    return None


def downsample(t, ys, n=1500):
    if len(t) <= n:
        return t, ys
    step = len(t) / n
    idx = sorted({int(i * step) for i in range(n)} | {len(t) - 1})
    return [t[i] for i in idx], {k: [v[i] for i in idx] for k, v in ys.items()}


class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def log_message(self, *a):
        pass

    # ---- plumbing ----------------------------------------------------------------
    def _send(self, code, body, ctype="application/json"):
        if isinstance(body, (dict, list)):
            body = json.dumps(body, default=_json_default).encode("utf-8")
        elif isinstance(body, str):
            body = body.encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _body(self):
        n = int(self.headers.get("Content-Length") or 0)
        if not n:
            return {}
        return json.loads(self.rfile.read(n).decode("utf-8") or "{}")

    def do_GET(self):
        u = urllib.parse.urlparse(self.path)
        q = {k: v[-1] for k, v in urllib.parse.parse_qs(u.query).items()}
        if u.path in ("/", "/index.html"):
            html = UI_HTML.replace("__TOKEN__", TOKEN)
            return self._send(200, html, "text/html; charset=utf-8")
        if u.path == "/api/bye":                    # window closing
            if q.get("t") == TOKEN:
                STUDIO.last_ping = min(STUDIO.last_ping, time.time() - 170)
            return self._send(200, {"ok": True})
        if u.path == "/api/ping":
            STUDIO.last_ping = time.time()
            STUDIO.window_seen = True
            return self._send(200, {"ok": True, "app": APP_NAME, "pid": os.getpid(),
                                    "version": APP_VERSION, "src": my_source(), "src_mtime": SRC_MTIME})
        if u.path == "/oauth/drive":                # Google sign-in comes back here
            return self._send(200, drive_oauth_page(q), "text/html; charset=utf-8")
        if not u.path.startswith("/api/"):
            return self._send(404, {"error": "not found"})
        if self.headers.get("X-Studio-Token") != TOKEN:
            return self._send(403, {"error": "bad token"})
        self._dispatch("GET", u.path[5:], q, {})

    def do_POST(self):
        u = urllib.parse.urlparse(self.path)
        if u.path == "/api/bye":                      # navigator.sendBeacon on window close
            q = {k: v[-1] for k, v in urllib.parse.parse_qs(u.query).items()}
            if q.get("t") == TOKEN:
                STUDIO.last_ping = min(STUDIO.last_ping, time.time() - 170)
            self._body()
            return self._send(200, {"ok": True})
        if self.headers.get("X-Studio-Token") != TOKEN or not u.path.startswith("/api/"):
            return self._send(403, {"error": "bad token"})
        try:
            body = self._body()
        except ValueError:
            return self._send(400, {"error": "bad json"})
        self._dispatch("POST", u.path[5:], {}, body)

    def _dispatch(self, method, route, q, body):
        fn = ROUTES.get((method, route))
        if not fn:
            return self._send(404, {"error": f"no route {method} {route}"})
        try:
            res = fn(STUDIO, q, body)
            if isinstance(res, tuple) and len(res) == 2 and isinstance(res[1], str):
                return self._send(200, res[0], res[1])
            return self._send(200, res if res is not None else {"ok": True})
        except Exception as e:
            traceback.print_exc()
            return self._send(400, {"error": str(e)})


def _json_default(o):
    if HAVE_NP and isinstance(o, (np.integer,)):
        return int(o)
    if HAVE_NP and isinstance(o, (np.floating,)):
        return float(o) if math.isfinite(float(o)) else None
    if isinstance(o, float) and not math.isfinite(o):
        return None
    if isinstance(o, (set, tuple)):
        return list(o)
    return str(o)


def _clean(o):
    """Replace NaN/inf (invalid JSON) with None, recursively."""
    if isinstance(o, float):
        return o if math.isfinite(o) else None
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    return o


ROUTES = {}


def route(method, path):
    def deco(fn):
        ROUTES[(method, path)] = lambda s, q, b: _clean(fn(s, q, b))
        return fn
    return deco


@route("GET", "state")
def api_state(s, q, b):
    s.last_ping = time.time()
    s.window_seen = True
    return s.state(int(q.get("since", 0)))


@route("GET", "health")
def api_health(s, q, b):
    return {"rows": s.health()}


@route("POST", "settings/options")
def api_options(s, q, b):
    for k in ("keep_awake", "notify"):
        if k in b:
            s.settings[k] = bool(b[k])
    save_settings(s.settings)


@route("POST", "activity/clear")
def api_activity_clear(s, q, b):
    s.activity = []
    try:
        os.remove(s._activity_file())
    except OSError:
        pass


# ---- regular runs ---------------------------------------------------------------
@route("GET", "runs")
def api_runs(s, q, b):
    return {"runs": s.regular.all_status(), "home": s.regular.home,
            "player": bool(s.proj and player_script(s.proj.get("RUNSCRIPT")))}


@route("GET", "runs/form")
def api_runs_form(s, q, b):
    p = s.proj
    if not p:
        return {}
    pd = parse_pdict(p.p("pDictBilirubin.csv"))
    sb = parse_sbml_params(p.p("Bilirubin_Metabolism_V2.xml"))
    return {"arms": [{"key": k, "flags": v} for k, v in p.arms.items()],
            "pdict": pd, "sbml": sb, "steps": read_steps(p.cc3d_xml()),
            "presets": s.settings.get("presets", {}),
            "targets": [list(t) for t in p.targets], "cores": os.cpu_count() or 1,
            "active": sum(1 for r in s.regular.all_status() if r["status"] in ("running", "preparing"))
            + sum(1 for r in s.runs if r.status == "running")}


@route("POST", "runs/start")
def api_runs_start(s, q, b):
    rid = s.regular.start(b)
    return {"id": rid}


@route("POST", "runs/stop")
def api_runs_stop(s, q, b):
    s.regular.stop(b["id"])
    s.log_event(f"Run {b['id']} stopped by you", "warn")


@route("POST", "runs/delete")
def api_runs_delete(s, q, b):
    for rid in b.get("ids", []):
        s.regular.delete(rid)
    s.log_event(f"Deleted {len(b.get('ids', []))} run(s)", "info")


@route("POST", "runs/notes")
def api_runs_notes(s, q, b):
    m = s.regular.meta(b["id"])
    if m:
        m["notes"] = b.get("notes", "")
        if b.get("name"):
            m["name"] = b["name"]
        s.regular.save_meta(b["id"], m)


@route("POST", "runs/preset")
def api_runs_preset(s, q, b):
    pr = s.settings.setdefault("presets", {})
    if b.get("delete"):
        pr.pop(b["name"], None)
    else:
        pr[b["name"]] = b["spec"]
    save_settings(s.settings)
    return {"presets": pr}


@route("POST", "runs/player")
def api_runs_player(s, q, b):
    p = s.proj
    pl = player_script(p.get("RUNSCRIPT"))
    if not pl:
        raise RuntimeError("CC3D Player (compucell3d.bat) not found next to the run script")
    if b.get("id"):
        cc3d = os.path.join(s.regular.proj_dir(b["id"]), p.get("CC3D_FILE"))
    else:
        cc3d = os.path.join(p.project_dir, p.get("CC3D_FILE"))
    launch_detached([pl, "-i", cc3d], cwd=os.path.dirname(pl))
    s.log_event(f"Opened {os.path.basename(cc3d)} in CC3D Player", "info")


@route("GET", "runs/log")
def api_runs_log(s, q, b):
    if q.get("id"):
        path = os.path.join(s.regular.run_dir(q["id"]), "cc3d_stdout.txt")
    elif q.get("sweep"):
        path = None
        for r in s.runs:
            if r.name == q["sweep"]:
                path = r.log_path
                if r.folder and os.path.isfile(os.path.join(r.folder, "cc3d_stdout.txt")):
                    path = path or os.path.join(r.folder, "cc3d_stdout.txt")
        if not path:
            path = os.path.join(s.proj.runs_root, q["sweep"], "cc3d_stdout.txt")
    elif q.get("pipeline") and s.pipe_job:
        path = s.pipe_job.logpath
    else:
        return {"text": "", "pos": 0, "size": 0}
    pos = int(q.get("pos", -1))
    try:
        size = os.path.getsize(path)
    except OSError:
        return {"text": "", "pos": 0, "size": 0, "missing": True}
    if pos < 0:
        pos = max(0, size - 200_000)
    if pos > size:
        pos = 0
    with open(path, "rb") as fh:
        fh.seek(pos)
        data = fh.read(400_000)
    return {"text": data.decode("utf-8", errors="replace"), "pos": pos + len(data), "size": size,
            "path": path}


# ---- lattice ----------------------------------------------------------------------
@route("GET", "lattice/sources")
def api_lat_sources(s, q, b):
    if not HAVE_NP:
        raise RuntimeError("numpy is not available in this build")
    return {"sources": s.lattice.sources()}


@route("GET", "lattice/info")
def api_lat_info(s, q, b):
    return s.lattice.info(q["key"])


@route("GET", "lattice/image")
def api_lat_image(s, q, b):
    r = s.lattice.render(q["key"], int(q["mcs"]) if q.get("mcs") not in (None, "", "null") else None,
                         q.get("field", "type"), q.get("log") == "1", q.get("borders", "1") == "1")
    return {"img": "data:image/png;base64," + base64.b64encode(r["png"]).decode("ascii"),
            "mcs": r.get("mcs"), "lattice_mcs": r.get("lattice_mcs"), "legend": r["legend"]}


@route("GET", "lattice/cell")
def api_lat_cell(s, q, b):
    return {"cell": s.lattice.cell_at(q["key"], int(q["mcs"]) if q.get("mcs") not in (None, "", "null")
                                      else None, float(q["x"]), float(q["y"]))}


# ---- charts --------------------------------------------------------------------------
@route("GET", "plot/sources")
def api_plot_sources(s, q, b):
    p = s.proj
    return {"sources": plot_sources(s),
            "targets": [list(t) for t in (p.targets if p else [])],
            "arms": list(p.arms) if p else []}


@route("GET", "plot/columns")
def api_plot_columns(s, q, b):
    path = source_path(s, q["key"])
    d = s.cache.get(path)
    if not d:
        return {"columns": []}
    return {"columns": d.numeric_columns(), "rows": d.n}


@route("GET", "plot/data")
def api_plot_data(s, q, b):
    cols = [c for c in q.get("cols", "").split(",") if c]
    tol = float(q.get("tol", 1)) / 100.0
    out = []
    for key in [k for k in q.get("keys", "").split("|") if k]:
        path = source_path(s, key)
        d = s.cache.get(path)
        if not d:
            continue
        t = d.t()
        ys = {c: d.cols[c] for c in cols if c in d.cols}
        settle = {}
        for c, y in ys.items():
            pl = plateau(t, y, tol)
            if pl:
                mcs_at = None
                if "MCS" in d.cols:
                    try:
                        i = next(i for i, v in enumerate(t) if v >= pl["settle_t"])
                        mcs_at = d.cols["MCS"][i]
                    except StopIteration:
                        pass
                pl["mcs_at"] = mcs_at
                settle[c] = pl
        tt, yy = downsample(list(t), ys)
        out.append({"key": key, "t": tt, "cols": yy, "settle": settle, "tcol": d.tcol})
    return {"series": out}


# ---- live diagnostics -------------------------------------------------------------------
LIVE_GROUPS = [
    ("Time & coupling", r"^(MCS|simtime_min|sim_time_min|time_min|sweep_.*|freq_.*|dt_.*|n_serum|n_hep)$"),
    ("Windowed (scored)", r"^win_"),
    ("Zonation", r"(_PP|_MZ|_PV)(_|$)"),
    ("Bile", r"(bile|bmg_|bdg_|micelle|pigment)"),
    ("Serum / plasma", r"^(TB_|serum_|C_plasma|Plasma|cb_inlet|cb_recirc|UCB_|CB_)"),
    ("Hepatocyte", r"^(BLU|BLB|BLC|BMG|BDG|TotalBili|Ligandin|hep_)"),
    ("Fluxes", r"^v_"),
    ("Atazanavir", r"^(ATV|Ki_|inh_)"),
]


def _live_group(col):
    g = GLOSSARY.get(col, {}).get("group") if "GLOSSARY" in globals() else None
    if g:
        return g
    for g, rx in LIVE_GROUPS:
        if re.search(rx, col, re.I):
            return g
    return "Other"


def _spark(vals, n=60):
    vals = [v for v in vals if math.isfinite(v)]
    if len(vals) <= n:
        return vals
    step = len(vals) / n
    return [vals[int(i * step)] for i in range(n - 1)] + [vals[-1]]


def live_target(s, key):
    """(diag path, folder holding the run's output files, status dict, arm, log path)"""
    kind, rest = key.split(":", 1)
    if kind == "run":
        st = s.regular.status(rest)
        return (s.regular.diag_path(rest), s.regular.sim_dir(rest), st, st.get("arm", ""),
                os.path.join(s.regular.run_dir(rest), "cc3d_stdout.txt"))
    if kind == "sweep":
        for r in s.runs:
            if r.name == rest:
                folder = os.path.dirname(r.diag_path) if r.diag_path else None
                st = {"name": f"Sweep {r.arm} #{r.rid}", "status": r.status, "arm": r.arm,
                      "pct": getattr(r, "pct", None), "mcs": None, "simmin": None}
                log = r.log_path or (os.path.join(r.folder, "cc3d_stdout.txt") if r.folder else None)
                return r.diag_path, folder, st, r.arm, log
        return None, None, {}, "", None
    path = source_path(s, key)
    return path, os.path.dirname(path) if path else None, {"status": "file"}, "", None


@route("GET", "live/sources")
def api_live_sources(s, q, b):
    out = []
    for r in s.regular.all_status():
        out.append({"key": f"run:{r['id']}", "label": r["name"], "group": "Runs",
                    "status": r["status"], "arm": r["arm"], "started": r.get("started")})
    for r in s.runs:
        if r.status in ("running", "done", "failed", "timeout") and (r.status == "running" or (
                r.diag_path and os.path.isfile(r.diag_path))):
            out.append({"key": f"sweep:{r.name}", "label": f"Sweep {r.arm} #{r.rid}",
                        "group": "Sweep", "status": r.status, "arm": r.arm})
    if s.proj:
        for f in s.proj.reference_diags():
            rel = os.path.relpath(f, s.proj.sim_dir)
            out.append({"key": f"file:{rel}", "label": rel, "group": "Files in Simulation folder",
                        "status": "file", "arm": ""})
    return {"sources": out}


@route("GET", "live")
def api_live(s, q, b):
    key = q.get("key", "")
    if not key:
        return {"missing": True}
    diag, folder, st, arm, log = live_target(s, key)
    files = []
    if folder and os.path.isdir(folder):
        for f in sorted(os.listdir(folder)):
            if f.lower().endswith(".csv") and "diag" in f.lower() and f != "DIAG_percell.csv":
                files.append(f)
    fname = q.get("file") or (os.path.basename(diag) if diag else "")
    path = os.path.join(folder, os.path.basename(fname)) if folder and fname else diag
    d = s.cache.get(path) if path else None
    out = {"key": key, "status": st, "arm": arm, "files": files,
           "file": os.path.basename(path) if path else "", "rows": 0, "columns": [],
           "targets": [], "age": None, "log": []}
    if log and os.path.isfile(log):
        out["log"] = [ln for ln in tail_text(log, 12000).splitlines()
                      if ln.strip() and not ln.startswith("[studio-prof]")][-14:]
    if path and os.path.isfile(path):
        out["age"] = time.time() - os.path.getmtime(path)
    if not d or not d.n:
        return out
    out["rows"] = d.n
    out["tcol"] = d.tcol
    t = d.t()
    out["t_last"] = t[-1] if t else None
    out["t_spark"] = _spark(list(t))
    cols = []
    for c in d.header:
        ys = d.cols.get(c, [])
        fin = [v for v in ys if math.isfinite(v)]
        if not fin:
            continue
        last = d.last(c)
        prev = None
        for v in reversed(ys[:-1]):
            if math.isfinite(v):
                prev = v
                break
        cols.append({"name": c, "group": _live_group(c), "last": last, "prev": prev,
                     "first": fin[0], "min": min(fin), "max": max(fin),
                     "const": max(fin) == min(fin), "spark": _spark(ys)})
    out["columns"] = cols
    if s.proj and arm and os.path.basename(path).startswith("bilirubin_diag"):
        for label, col, v, lo, hi, hit in score_diag(s.proj, arm, d):
            out["targets"].append({"label": label, "col": col, "value": v, "lo": lo, "hi": hi,
                                   "hit": hit, "last": d.last(col)})
        out["avg_rows"] = s.proj.get("AVG_ROWS", 20)
    return out


@route("GET", "live/series")
def api_live_series(s, q, b):
    diag, folder, st, arm, log = live_target(s, q.get("key", ""))
    fname = q.get("file")
    path = os.path.join(folder, os.path.basename(fname)) if folder and fname else diag
    d = s.cache.get(path) if path else None
    if not d:
        return {"t": [], "y": []}
    col = q.get("col")
    tt, yy = downsample(list(d.t()), {col: d.cols.get(col, [])})
    return {"t": tt, "y": yy[col], "tcol": d.tcol}


# ---- sweep ------------------------------------------------------------------------------
@route("GET", "sweep")
def api_sweep(s, q, b):
    d = sweep_rows(s)
    d["arms_all"] = list(s.proj.arms) if s.proj else []
    d["arms"] = s.sweep_arms()
    d["ids_spec"] = s.settings.get("ids", "all")
    d["workers"] = s.runner.workers
    d["cores"] = os.cpu_count()
    d["paused"] = s.runner.paused
    d["patched"] = s.proj.run_script_patched() if s.proj else False
    return d


@route("POST", "sweep/arms")
def api_sweep_arms(s, q, b):
    s.settings["arms"] = b.get("arms", [])
    save_settings(s.settings)
    s._prev_status = None
    s.scan()


@route("POST", "sweep/start")
def api_sweep_start(s, q, b):
    p = s.proj
    ids = parse_id_spec(b.get("ids", "all"), p.design_ids())
    s.settings["ids"] = b.get("ids", "all")
    s.runner.workers = max(1, int(b.get("workers", s.runner.workers)))
    s.settings["workers"] = s.runner.workers
    save_settings(s.settings)
    arms = s.sweep_arms()
    status = {r.key: r.status for r in s.runs}
    todo = [(a, i) for i in ids for a in arms if status.get((a, i), "pending") == "pending"]
    redo = [(a, i) for i in ids for a in arms
            if status.get((a, i)) in ("failed", "stopped", "short", "error")]
    if b.get("redo"):
        for a, i in redo:
            s.clear_sweep_outputs(a, i)
        todo += redo
    with s.lock:
        s.runner.paused = False
        n = s.runner.enqueue(todo)
    if n:
        s.log_event(f"Sweep started: {n} run(s), {s.runner.workers} at a time ({', '.join(arms)})", "run")
    return {"queued": n, "redo_available": len(redo) if not b.get("redo") else 0}


@route("POST", "sweep/preview")
def api_sweep_preview(s, q, b):
    p = s.proj
    ids = parse_id_spec(b.get("ids", "all"), p.design_ids())
    arms = s.sweep_arms()
    status = {r.key: r.status for r in s.runs}
    todo = sum(1 for i in ids for a in arms if status.get((a, i), "pending") == "pending")
    redo = sum(1 for i in ids for a in arms if status.get((a, i)) in ("failed", "stopped", "short", "error"))
    el = sorted(r.elapsed for r in s.runs if r.status == "done" and r.elapsed)
    med = el[len(el) // 2] if el else None
    w = max(1, int(b.get("workers", s.runner.workers)))
    return {"todo": todo, "redo": redo, "median": med,
            "estimate": med * math.ceil((todo + redo) / w) if med else None}


@route("POST", "sweep/workers")
def api_sweep_workers(s, q, b):
    s.runner.workers = max(1, int(b.get("workers", 1)))
    s.settings["workers"] = s.runner.workers
    save_settings(s.settings)


@route("POST", "sweep/pause")
def api_sweep_pause(s, q, b):
    s.runner.paused = bool(b.get("paused", True))
    s.runner.persist()


@route("POST", "sweep/stop")
def api_sweep_stop(s, q, b):
    with s.lock:
        s.runner.stop_all()
    s.log_event("Sweep stopped by you", "warn")


@route("POST", "sweep/runs")
def api_sweep_runs(s, q, b):
    """action on selected runs: rerun | stop | delete"""
    keys = []
    for name in b.get("keys", []):
        m = re.match(r"^(.+)_(\d{4})$", name)
        if m:
            keys.append((m.group(1), int(m.group(2))))
    act = b.get("action")
    st = {r.key: r.status for r in s.runs}
    if act == "rerun":
        for k in keys:
            if st.get(k) not in ("running",) and st.get(k) not in ("pending", None):
                s.clear_sweep_outputs(*k)
        with s.lock:
            n = s.runner.enqueue([k for k in keys if st.get(k) != "running"])
        return {"queued": n}
    if act == "stop":
        with s.lock:
            for k in keys:
                s.runner.stop(k)
    if act == "delete":
        for k in keys:
            if st.get(k) != "running":
                s.clear_sweep_outputs(*k)
    s.scan()


@route("GET", "sweep/params")
def api_sweep_params(s, q, b):
    rid = int(q["rid"])
    row = s.proj.design_rows().get(rid, {})
    info = s.proj.design_info()
    names = info.get("swept") or []
    out = []
    for n in names:
        try:
            out.append({"name": n, "value": float(row[n]), "fold": float(row.get(f"fold_{n}", "nan"))})
        except (KeyError, ValueError):
            pass
    return {"params": out}


# ---- pipeline ------------------------------------------------------------------------
@route("GET", "pipeline")
def api_pipeline(s, q, b):
    p = s.proj
    out = {"steps": {}}
    if not p:
        return out
    inf = p.json_file(INFLUENCE_FILE)
    cur = {e[0]: e[5] for e in p.priors}
    cls = {e[0]: e[3] for e in p.priors}
    if inf:
        sug = {k: v for k, v in inf.get("suggested_influence", {}).items()
               if k in cur and not (v < cur[k] and cls.get(k) in p.protected)}
        applied = all(abs(cur[k] - v) < 1e-9 for k, v in sug.items())
        out["steps"]["screen"] = {"done": True, "when": mtime(p.p(INFLUENCE_FILE)),
                                  "text": f"{inf.get('n_converged', '?')} converged · "
                                          f"{sum(1 for v in sug.values() if v < 1)} could be narrowed · "
                                          + ("applied" if applied else "not applied yet"),
                                  "kind": "good" if applied else "warn"}
    d_t = mtime(p.p(DESIGN_FILE))
    if d_t:
        info = p.design_info()
        src_t = max(mtime(p.p(PRIORS_FILE)) or 0, mtime(p.p(CONFIG_FILE)) or 0)
        stale = info.get("n") != p.get("N_SAMPLES") or info.get("seed") != p.get("SEED") or src_t > d_t + 2
        out["steps"]["design"] = {"done": True, "when": d_t, "kind": "warn" if stale else "good",
                                  "text": f"{len(p.design_ids())} samples × {len(info.get('swept', []))} "
                                          "parameters" + (" · out of date" if stale else "")}
    arm0 = (p.get("ARMS_TO_RUN") or ["healthy"])[0]
    r0 = next((r for r in s.runs if r.rid == 0 and r.arm == arm0), None)
    if r0 and r0.status != "pending":
        out["steps"]["one"] = {"done": r0.status in ("done", "short"), "kind":
                               {"done": "good", "running": "run"}.get(r0.status, "warn"),
                               "text": f"{r0.status} · {r0.simmin or 0:.0f} sim-min in {fmt_dur(r0.elapsed)}"
                                       + (f" · {r0.valid_msg}" if r0.valid_msg else "")}
    summ = p.json_file(SUMMARY_FILE)
    if summ:
        out["steps"]["analyze"] = {"done": True, "when": mtime(p.p(SUMMARY_FILE)), "kind": "good",
                                   "text": f"{summ.get('n_usable')}/{summ.get('n_total')} usable · "
                                           f"{summ.get('n_feasible_all_targets')} pass every target"}
    try:
        olds = [e for e in os.listdir(p.runs_root) if re.match(r"^(_work_)?.+_\d{4}(_FAILED_\d+)?$", e)]
    except OSError:
        olds = []
    out["old_runs"] = len(olds)
    out["running"] = bool(s.pipe_job and s.pipe_job.running)
    out["key"] = s.pipe_key
    out["label"] = s.pipe_job.label if s.pipe_job else None
    return out


@route("POST", "pipeline/run")
def api_pipeline_run(s, q, b):
    s.run_pipeline(b["step"], b)


@route("POST", "pipeline/stop")
def api_pipeline_stop(s, q, b):
    if s.pipe_job and s.pipe_job.running:
        s.pipe_job.stop()


# ---- targets, settings, priors -------------------------------------------------------------
@route("GET", "targets")
def api_targets(s, q, b):
    p = s.proj
    cols = p.diag_columns()
    inf = p.json_file(INFLUENCE_FILE) or {}
    pri = []
    for e in p.priors:
        name, where, val, cls, spec, infl, note = (list(e) + [""] * 7)[:7]
        pri.append({"name": name, "where": where, "value": val, "cls": cls,
                    "protected": cls in p.protected, "width": spec, "influence": infl,
                    "suggested": inf.get("suggested_influence", {}).get(name),
                    "prcc": inf.get("max_abs_prcc", {}).get(name), "note": note})
    return {"targets": [list(t) for t in p.targets], "columns": cols, "arms": list(p.arms),
            "settings": {k: p.get(k) for k in ("N_SAMPLES", "SEED", "AVG_ROWS", "TIMEOUT_MIN")},
            "priors": pri}


@route("POST", "targets")
def api_targets_save(s, q, b):
    rows = []
    for r in b["targets"]:
        arm, col, lo, hi, label = r
        lo, hi = float(lo), float(hi)
        if lo > hi:
            lo, hi = hi, lo
        rows.append((arm, col, lo, hi, label or col))
    replace_assignment(s.proj.p(CONFIG_FILE), "TARGETS", format_targets(rows))
    s.proj.reload()
    s.log_event(f"Targets saved ({len(rows)})", "info")


@route("POST", "settings/run")
def api_settings_run(s, q, b):
    for k in ("N_SAMPLES", "SEED", "AVG_ROWS", "TIMEOUT_MIN"):
        if k in b and str(b[k]).strip() != "" and str(s.proj.get(k)) != str(b[k]):
            replace_assignment(s.proj.p(CONFIG_FILE), k, repr(int(float(b[k]))))
    s.proj.reload()
    s.log_event("Run settings saved", "info")


@route("POST", "priors")
def api_priors_save(s, q, b):
    if s.runner.busy:
        raise RuntimeError("Stop the sweep first - changing priors mid-sweep mixes designs")
    p = s.proj
    cls = {e[0]: e[3] for e in p.priors}
    cur = {e[0]: e[5] for e in p.priors}
    infl = {}
    for k, v in b.get("influence", {}).items():
        v = float(v)
        if v < cur.get(k, 1.0) and cls.get(k) in p.protected:
            continue
        infl[k] = v
    n = set_prior_influences(p.p(PRIORS_FILE), infl) if infl else 0
    p.reload()
    s.log_event(f"Prior influences saved ({n}) - rebuild the design", "info")
    return {"saved": n}


# ---- results --------------------------------------------------------------------------------
@route("GET", "results")
def api_results(s, q, b):
    p = s.proj
    out = {"summary": p.json_file(SUMMARY_FILE), "when": mtime(p.p(SUMMARY_FILE))}
    try:
        with open(p.p(REPORT_FILE), encoding="utf-8", errors="replace") as fh:
            out["report"] = fh.read()
    except OSError:
        out["report"] = ""
    try:
        with open(p.p(PRCC_FILE), newline="") as fh:
            out["prcc"] = [{"output": r["output"], "parameter": r["parameter"],
                            "prcc": _num(r["prcc"]), "p": _num(r["p_value"])} for r in csv.DictReader(fh)]
    except OSError:
        out["prcc"] = []
    rows = []
    try:
        with open(p.p(RESULTS_FILE), newline="") as fh:
            rows = list(csv.DictReader(fh))
    except OSError:
        pass
    info = p.design_info()
    params = info.get("swept", [])
    outs = [k for k in (rows[0] if rows else {}) if any(k.startswith(f"{a}_") for a in p.arms)
            and not k.endswith(("_status", "_n_rows", "_max_drift_pct", "_settled"))
            and "__" not in k]
    out["params"] = params
    out["outputs"] = outs
    out["rows"] = [{"usable": r.get("usable") == "1", "hit_all": r.get("hit_all") == "1",
                    "x": {k: _num(r.get(k)) for k in params}, "y": {k: _num(r.get(k)) for k in outs}}
                   for r in rows]
    out["baseline"] = {k: v.get("baseline") for k, v in info.get("priors", {}).items()}
    out["target_keys"] = {f"{a}_{c}": [lo, hi, lbl] for a, c, lo, hi, lbl in p.targets}
    design = p.design_rows()
    fr = (out["summary"] or {}).get("feasible_ranges", {})
    ranges = []
    for n in params:
        vals = [float(r[n]) for r in design.values() if r.get(n) not in (None, "")]
        if vals:
            f = fr.get(n)
            shrink = None
            smin, smax = min(vals), max(vals)
            if f and smin > 0 and f["min"] > 0 and smax > smin:
                shrink = (math.log(f["max"] / f["min"]) / math.log(smax / smin)) if f["max"] > f["min"] else 0
            ranges.append({"name": n, "smin": smin, "smax": smax, "fmin": f and f["min"],
                           "fmax": f and f["max"], "shrink": shrink})
    out["ranges"] = ranges
    return out


# ---- settings & tools ---------------------------------------------------------------------------
@route("GET", "settings")
def api_settings(s, q, b):
    p = s.proj
    return {"sim_dir": p.sim_dir if p else "", "python": s.python_exe(),
            "runs_home": s.regular.home,
            "paths": {k: (p.get(k, "") if p else "") for k in ("PROJECT_DIR", "CC3D_FILE", "RUNSCRIPT", "RUNS_ROOT")},
            "steps": read_steps(p.cc3d_xml()) if p else None,
            "xml": os.path.basename(p.cc3d_xml() or "") if p else "",
            "py_check": s.py_check.get(s.python_exe(), ""),
            "settings_dir": os.path.dirname(settings_file())}


@route("POST", "settings/app")
def api_settings_app(s, q, b):
    if b.get("python"):
        s.settings["python"] = b["python"]
    if "runs_home" in b:
        s.settings["runs_home"] = b["runs_home"] or None
    save_settings(s.settings)
    sd = b.get("sim_dir")
    if sd and (not s.proj or os.path.abspath(sd) != s.proj.sim_dir):
        if not os.path.isfile(os.path.join(sd, CONFIG_FILE)):
            raise RuntimeError(f"{CONFIG_FILE} is not in that folder")
        s.open_project(sd)


@route("POST", "settings/paths")
def api_settings_paths(s, q, b):
    if s.runner.busy:
        raise RuntimeError("Stop the sweep before changing paths")
    for k in ("PROJECT_DIR", "CC3D_FILE", "RUNSCRIPT", "RUNS_ROOT"):
        val = (b.get(k) or "").strip()
        if val and val != str(s.proj.get(k, "")):
            src = ('r"' + val + '"') if ("\\" in val and not val.endswith("\\") and '"' not in val) else repr(val)
            replace_assignment(s.proj.p(CONFIG_FILE), k, src)
    s.proj.reload()


@route("POST", "settings/steps")
def api_settings_steps(s, q, b):
    n = int(float(b["steps"]))
    if n <= 0:
        raise RuntimeError("Steps must be positive")
    write_steps(s.proj.cc3d_xml(), n, backup=True)
    s.log_event(f"Project run length set to {n} MCS", "info")


@route("POST", "settings/test_python")
def api_test_python(s, q, b):
    py = s.python_exe()
    code = ("import sys;print('Python',sys.version.split()[0]);"
            "import numpy,scipy;print('numpy',numpy.__version__,'scipy',scipy.__version__);"
            "import roadrunner;print('roadrunner',roadrunner.__version__)")
    r = subprocess.run([py, "-c", code], capture_output=True, text=True, timeout=90,
                       stdin=subprocess.DEVNULL, creationflags=NO_WINDOW, env=child_env())
    out = (r.stdout + r.stderr).strip().replace("\n", " · ")[-300:]
    s.py_check[py] = out
    return {"result": out, "ok": "roadrunner" in out}


@route("POST", "settings/detect_python")
def api_detect_python(s, q, b):
    return {"python": detect_python()}


@route("GET", "tools/processes")
def api_processes(s, q, b):
    procs = list_cc3d_processes()
    mine = {j.proc.pid for j in s.runner.active.values() if j.proc}
    mine |= {j.proc.pid for j in s.regular.jobs.values() if j.proc}
    if s.pipe_job and s.pipe_job.proc and s.pipe_job.running:
        mine.add(s.pipe_job.proc.pid)
    for p_ in procs:
        p_["mine"] = p_["pid"] in mine or p_.get("ppid") in mine
    return {"processes": procs}


@route("POST", "tools/kill")
def api_kill(s, q, b):
    for pid in b.get("pids", []):
        kill_tree(int(pid))
    s.log_event(f"Killed {len(b.get('pids', []))} process tree(s)", "warn")


@route("POST", "tools/clean")
def api_clean(s, q, b):
    p = s.proj
    active = {f"_work_{a}_{r:04d}" for a, r in s.runner.active}
    running = {f"_work_{r.name}" for r in s.runs if r.status == "running"}
    try:
        ents = os.listdir(p.runs_root)
    except OSError:
        ents = []
    works = [e for e in ents if e.startswith("_work_") and e not in active | running]
    fails = [e for e in ents if "_FAILED_" in e] if b.get("failed") else []
    if b.get("dry"):
        return {"work": len(works), "failed": len([e for e in ents if "_FAILED_" in e])}
    for e in works + fails:
        rmtree(os.path.join(p.runs_root, e))
    s.log_event(f"Cleaned up {len(works) + len(fails)} folder(s)", "info")
    s.scan()
    return {"removed": len(works) + len(fails)}


@route("POST", "tools/archive")
def api_archive(s, q, b):
    if s.runner.busy:
        raise RuntimeError("Stop the sweep first")
    n = archive_runs(s.proj)
    s.log_event(f"Archived {n} sweep run folder(s)", "info")
    s.scan()
    return {"archived": n}


@route("GET", "tools/disk")
def api_disk(s, q, b):
    out = {}
    for label, root in (("sweep", s.proj.runs_root), ("runs", s.regular.home)):
        tot = 0
        if root and os.path.isdir(root):
            for dp, _dn, fn in os.walk(root):
                for f in fn:
                    try:
                        tot += os.path.getsize(os.path.join(dp, f))
                    except OSError:
                        pass
        try:
            free = shutil.disk_usage(root).free if root and os.path.isdir(root) else None
        except OSError:
            free = None
        out[label] = {"bytes": tot, "free": free, "path": root}
    return out


@route("POST", "tools/open")
def api_open(s, q, b):
    what = b.get("what")
    p = s.proj
    paths = {"sim": p.sim_dir if p else None, "sweep_runs": p.runs_root if p else None,
             "runs_home": s.regular.home, "logs": s.logs_dir(),
             "settings": os.path.dirname(settings_file()),
             "results_csv": p.p(RESULTS_FILE) if p else None,
             "priors": p.p(PRIORS_FILE) if p else None, "config": p.p(CONFIG_FILE) if p else None}
    if what == "run" and b.get("id"):
        path = s.regular.run_dir(b["id"])
    elif what == "sweep_run":
        path = os.path.join(p.runs_root, b.get("key", ""))
        if not os.path.isdir(path):
            path = os.path.join(p.runs_root, "_work_" + b.get("key", ""))
    else:
        path = paths.get(what)
    if not path:
        raise RuntimeError("nothing to open")
    if what in ("runs_home", "logs") and not os.path.exists(path):
        os.makedirs(path, exist_ok=True)
    err = open_path(path)
    if err:
        raise RuntimeError(err)


@route("POST", "restart")
def api_restart(s, q, b):
    """Restart Studio on the newest studio.py. Runs keep going; the window reconnects."""
    if b.get("spawn", True):
        relaunch_self(wait_pid=os.getpid())
    s.log_event("Studio restarted to load an update", "info")
    threading.Timer(0.5, s.stop_flag.set).start()


@route("POST", "quit")
def api_quit(s, q, b):
    if b.get("stop_runs"):
        with s.lock:
            s.runner.stop_all()
        for rid in list(s.regular.jobs):
            s.regular.stop(rid)
        if s.pipe_job and s.pipe_job.running:
            s.pipe_job.stop()
    s.stop_flag.set()


# ==========================================================================
# parameters page: every model parameter, editable in place
# ==========================================================================
def _is_num(s):
    try:
        return math.isfinite(float(s))
    except (TypeError, ValueError):
        return False


def _fmt_like(orig, new):
    """Write a number the way the file already writes it (ints stay ints)."""
    v = float(new)
    o = str(orig).strip()
    if re.fullmatch(r"[+-]?\d+", o) and v.is_integer():
        return str(int(v))
    s = repr(v)
    return s[:-2] if s.endswith(".0") and "e" not in o.lower() and "." not in o else s


# A tiny XML scanner (standard library 're' only). The .exe bundles only the
# modules the version it was BUILT from used, and xml.* was not among them, so
# the Parameters page must not import xml.etree / xml.parsers.
_XML_TOK = re.compile(
    rb'<!--.*?-->|<\?.*?\?>|<!\[CDATA\[.*?\]\]>|<!DOCTYPE[^>]*>'
    rb'|</\s*([\w:.\-]+)\s*>'
    rb'|<\s*([\w:.\-]+)((?:\s+[\w:.\-]+\s*=\s*(?:"[^"]*"|\'[^\']*\'))*)\s*(/?)>', re.S)
_XML_ATTR = re.compile(rb'([\w:.\-]+)\s*=\s*("([^"]*)"|\'([^\']*)\')')


def _xml_scan(data):
    """Parse bytes into nodes: {tag, attrs{name: (value, start, end)}, children,
    text_span (start, end) for leaf text, path}. Comments count as children so
    indices match the file order."""
    root = None
    stack = []
    last_end = 0
    for m in _XML_TOK.finditer(data):
        tok = m.group(0)
        if stack and m.start() > last_end:
            cur = stack[-1]
            if cur.get("_open_text") is None:
                cur["_open_text"] = (last_end, m.start())
        if tok.startswith(b"<!--"):
            if stack:
                stack[-1]["children"].append(None)        # comment placeholder
        elif tok.startswith(b"<?") or tok.startswith(b"<!"):
            pass
        elif m.group(1):                                  # end tag
            node = stack.pop()
            node["text_span"] = node.pop("_open_text", None) if not any(
                c for c in node["children"] if c) else None
        else:                                             # start tag
            attrs = {}
            for a in _XML_ATTR.finditer(m.group(3) or b""):
                val = a.group(3) if a.group(3) is not None else a.group(4)
                g = 3 if a.group(3) is not None else 4
                attrs[a.group(1).decode()] = (val.decode("utf-8", "replace"),
                                              m.start(3) + a.start(g), m.start(3) + a.end(g))
            node = {"tag": m.group(2).decode(), "attrs": attrs, "children": [], "text_span": None,
                    "_open_text": None}
            if stack:
                stack[-1]["children"].append(node)
            elif root is None:
                root = node
            if m.group(4) != b"/":
                stack.append(node)
            else:
                node.pop("_open_text", None)
        last_end = m.end()
    return root


def _cc3d_label(node):
    bits = [node["tag"]]
    for a in ("Name", "TypeName", "Type1", "Type2", "CellType", "Type", "id", "Id"):
        if a in node["attrs"] and not _is_num(node["attrs"][a][0]):
            bits.append(node["attrs"][a][0])
    return " ".join(bits)


def _cc3d_values(data):
    """[(key, label, group, value, (start, end))] for every numeric value."""
    root = _xml_scan(data)
    out = []
    if not root:
        return out

    def walk(node, path, group):
        label = _cc3d_label(node)
        ts = node.get("text_span")
        if ts:
            seg = data[ts[0]:ts[1]]
            mm = re.search(rb"\S+", seg)
            if mm and _is_num(mm.group(0).decode()) and len(seg.strip().split()) == 1:
                out.append(("/".join(map(str, path)) + "#text", label, group, mm.group(0).decode(),
                            (ts[0] + mm.start(), ts[0] + mm.end())))
        for a, (v, s, e) in node["attrs"].items():
            if _is_num(v) and a not in ("TypeId", "Revision"):
                out.append(("/".join(map(str, path)) + "@" + a, f"{label} · {a}", group, v, (s, e)))
        for i, c in enumerate(node["children"]):
            if c:
                walk(c, path + [i], group or _cc3d_label(c))
    for i, c in enumerate(root["children"]):
        if c:
            walk(c, [i], _cc3d_label(c))
    return out


def cc3d_xml_params(path):
    """Numeric values in the CC3D XML: element text and attributes."""
    try:
        with open(path, "rb") as fh:
            data = fh.read()
        vals = _cc3d_values(data)
    except Exception as e:
        return [], str(e)
    return [{"key": k, "name": lab, "value": v, "group": g, "units": "", "desc": ""}
            for k, lab, g, v, _span in vals], None


def cc3d_xml_save(path, edits):
    """Change only the characters of each edited value; every other byte of the
    file (spacing, comments, attribute layout) stays exactly as it was."""
    with open(path, "rb") as fh:
        data = fh.read()
    spans = {k: (v, span) for k, _l, _g, v, span in _cc3d_values(data)}
    patches = []
    for key, val in edits.items():
        if key not in spans:
            raise RuntimeError(f"CC3D value {key} not found (the XML changed?)")
        old, (a, b_) = spans[key]
        patches.append((a, b_, _fmt_like(old, val).encode()))
    for a, b_, rep in sorted(patches, reverse=True):
        data = data[:a] + rep + data[b_:]
    with open(path, "wb") as fh:
        fh.write(data)


def sbml_entities(path):
    """species (initial values) and compartments (sizes) from the SBML."""
    out = []
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            txt = fh.read()
    except OSError:
        return out
    for m in re.finditer(r"<species\b([^>]*)/?>", txt):
        a = dict(re.findall(r'(\w+)="([^"]*)"', m.group(1)))
        for att in ("initialConcentration", "initialAmount"):
            if att in a:
                out.append({"key": f"species:{a['id']}:{att}", "name": a["id"], "value": a[att],
                            "group": f"Species in {a.get('compartment', '?')}",
                            "units": att.replace("initial", "initial "), "desc": a.get("name", "")})
    for m in re.finditer(r"<compartment\b([^>]*)/?>", txt):
        a = dict(re.findall(r'(\w+)="([^"]*)"', m.group(1)))
        if "size" in a:
            out.append({"key": f"compartment:{a['id']}:size", "name": a["id"], "value": a["size"],
                        "group": "Compartments", "units": "size", "desc": a.get("name", "")})
    return out


def sbml_entities_save(path, edits):
    with open(path, encoding="utf-8") as fh:
        txt = fh.read()
    for key, val in edits.items():
        kind, eid, att = key.split(":")
        pat = re.compile(r'(<' + kind + r'\b[^>]*\bid="' + re.escape(eid) + r'"[^>]*?\b' + att + r'=")([^"]*)(")')
        txt, n = pat.subn(lambda m: m.group(1) + _fmt_like(m.group(2), val) + m.group(3), txt, count=1)
        if n != 1:
            raise RuntimeError(f"{kind} {eid} not found in the SBML")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(txt)


def sbml_params_save(path, edits):
    with open(path, encoding="utf-8") as fh:
        txt = fh.read()
    for pid, val in edits.items():
        pat = re.compile(r'(<parameter\b[^>]*\bid="' + re.escape(pid) + r'"[^>]*?\bvalue=")([^"]*)(")')
        txt, n = pat.subn(lambda m: m.group(1) + _fmt_like(m.group(2), val) + m.group(3), txt, count=1)
        if n != 1:
            raise RuntimeError(f"SBML parameter {pid} not found")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(txt)


def pdict_save(path, edits):
    with open(path, encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    seen = set()
    for i, line in enumerate(lines):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = next(csv.reader([line]))
        if parts and parts[0].strip() in edits and len(parts) > 1:
            k = parts[0].strip()
            raw = line.split(",")
            raw[1] = _fmt_like(parts[1], edits[k])
            lines[i] = ",".join(raw)
            seen.add(k)
    missing = set(edits) - seen
    if missing:
        raise RuntimeError("not in pDictBilirubin.csv: " + ", ".join(sorted(missing)))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


def param_files(proj):
    return {"pdict": proj.p("pDictBilirubin.csv"), "sbml": proj.p("Bilirubin_Metabolism_V2.xml"),
            "cc3d": proj.cc3d_xml() or proj.p("BilirubinLobule.xml")}


def backup_param_file(proj, path):
    d = proj.p(BACKUP_DIR)
    os.makedirs(d, exist_ok=True)
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    name = os.path.basename(path)
    dst = os.path.join(d, f"{stamp}__{name}")
    shutil.copy2(path, dst)
    return dst


@route("GET", "params")
def api_params(s, q, b):
    p = s.proj
    f = param_files(p)
    pri = {e[0]: e[2] for e in p.priors}
    errors = {}

    def safe(name, fn, *a):
        try:
            return fn(*a)
        except Exception as e:                      # one bad file must not blank the page
            errors[name] = f"{type(e).__name__}: {e}"
            return []
    pd = safe("pdict", parse_pdict, f["pdict"])
    for x in pd:
        x["key"] = x["name"]
    sb = safe("sbml", parse_sbml_params, f["sbml"])
    for x in sb:
        x.update({"key": x["name"], "group": "Kinetic parameters", "units": "",
                  "desc": x.get("label") if x.get("label") != x["name"] else ""})
    ents = safe("species", sbml_entities, f["sbml"])
    cc, err = safe("cc3d", cc3d_xml_params, f["cc3d"]) or ([], errors.get("cc3d"))
    # where each parameter is referenced in the steppable code (helps judge impact)
    try:
        with open(p.p("BilirubinLobuleSteppables.py"), encoding="utf-8", errors="replace") as fh:
            code = fh.read()
    except OSError:
        code = ""
    for x in pd:
        x["in_code"] = f"'{x['name']}'" in code or f'"{x["name"]}"' in code
    return {"pdict": pd, "sbml": sb, "species": ents, "cc3d": cc, "cc3d_error": err, "errors": errors,
            "swept": pri, "files": {k: os.path.basename(v) for k, v in f.items()},
            "busy": s.runner.busy, "regular_busy": s.regular.busy()}


@route("POST", "params/save")
def api_params_save(s, q, b):
    p = s.proj
    f = param_files(p)
    groups = collections.defaultdict(dict)
    for c in b.get("changes", []):
        if not _is_num(c["value"]):
            raise RuntimeError(f"{c['name']}: '{c['value']}' is not a number")
        groups[c["src"]][c["key"]] = c["value"]
    done = []
    for src, edits in groups.items():
        path = f["cc3d" if src == "cc3d" else ("pdict" if src == "pdict" else "sbml")]
        bk = backup_param_file(p, path)
        try:
            if src == "pdict":
                pdict_save(path, edits)
            elif src == "sbml":
                sbml_params_save(path, edits)
            elif src == "species":
                sbml_entities_save(path, edits)
            elif src == "cc3d":
                cc3d_xml_save(path, edits)
        except Exception:
            shutil.copy2(bk, path)          # never leave a half-written file
            raise
        done.append(f"{os.path.basename(path)} ({len(edits)})")
    names = ", ".join(f"{c['name']} {c.get('old', '?')}→{c['value']}" for c in b.get("changes", [])[:8])
    more = len(b.get("changes", [])) - 8
    s.log_event(f"Parameters changed in {', '.join(done)}: {names}" + (f" +{more} more" if more > 0 else ""),
                "warn")
    p.reload()
    return {"saved": sum(len(e) for e in groups.values()), "files": done}


@route("GET", "params/backups")
def api_params_backups(s, q, b):
    d = s.proj.p(BACKUP_DIR)
    out = []
    try:
        for n in sorted(os.listdir(d), reverse=True):
            if "__" in n:
                stamp, name = n.split("__", 1)
                out.append({"file": n, "name": name, "when": mtime(os.path.join(d, n)), "stamp": stamp})
    except OSError:
        pass
    return {"backups": out[:200]}


@route("POST", "params/restore")
def api_params_restore(s, q, b):
    p = s.proj
    src = os.path.join(p.p(BACKUP_DIR), os.path.basename(b["file"]))
    name = b["file"].split("__", 1)[1]
    dst = p.p(name)
    if name == os.path.basename(p.cc3d_xml() or ""):
        dst = p.cc3d_xml()
    if not os.path.isfile(src) or not os.path.isfile(dst):
        raise RuntimeError("backup or target file not found")
    backup_param_file(p, dst)
    shutil.copy2(src, dst)
    s.log_event(f"Restored {name} from the backup of {b['file'].split('__')[0]}", "warn")
    p.reload()


# ==========================================================================
# window, single instance, main
# ==========================================================================
def server_file():
    return os.path.join(os.path.dirname(settings_file()), "server.json")


def existing_server():
    try:
        with open(server_file(), encoding="utf-8") as fh:
            info = json.load(fh)
        with urllib.request.urlopen(f"http://127.0.0.1:{info['port']}/api/ping", timeout=2) as r:
            if json.loads(r.read().decode()).get("app") == APP_NAME:
                return info
    except Exception:
        pass
    return None


def find_browser():
    cands = []
    if IS_WIN:
        for env in ("ProgramFiles(x86)", "ProgramFiles", "LOCALAPPDATA"):
            base = os.environ.get(env)
            if base:
                cands.append(os.path.join(base, "Microsoft", "Edge", "Application", "msedge.exe"))
        for env in ("ProgramFiles", "ProgramFiles(x86)", "LOCALAPPDATA"):
            base = os.environ.get(env)
            if base:
                cands.append(os.path.join(base, "Google", "Chrome", "Application", "chrome.exe"))
    else:
        for n in ("microsoft-edge", "google-chrome", "chromium", "chromium-browser"):
            w = shutil.which(n)
            if w:
                cands.append(w)
    return next((c for c in cands if c and os.path.isfile(c)), None)


def open_window(url):
    if os.environ.get("BSS_NO_WINDOW"):
        return
    br = find_browser()
    if br:
        prof = os.path.join(os.path.dirname(settings_file()), "window")
        try:
            launch_detached([br, f"--app={url}", f"--user-data-dir={prof}",
                             "--window-size=1500,960", "--no-first-run",
                             "--no-default-browser-check",
                             # keep the window talking to Studio when minimised or behind others
                             "--disable-background-timer-throttling",
                             "--disable-backgrounding-occluded-windows",
                             "--disable-renderer-backgrounding",
                             "--disable-features=Translate,CalculateNativeWinOcclusion,"
                             "IntensiveWakeUpThrottling,msSleepingTabs,msEdgeSleepingTabs"])
            return
        except Exception:
            pass
    import webbrowser
    webbrowser.open(url)


def main():
    global STUDIO
    if sys.stdout is None or sys.stderr is None:      # windowed .exe: no console
        try:
            f = open(os.path.join(os.path.dirname(settings_file()), "studio_errors.log"),
                     "a", encoding="utf-8", buffering=1)
            sys.stdout = sys.stdout or f
            sys.stderr = sys.stderr or f
        except Exception:
            pass
    global SRC_MTIME
    SRC_MTIME = mtime(my_source())
    if os.environ.get("BSS_WAIT_PID"):
        _wait_for_exit(int(os.environ["BSS_WAIT_PID"]))
        time.sleep(0.5)
    info = existing_server()
    if info and not os.environ.get("BSS_NEW_SERVER"):
        # an older Studio is still running (runs keep it alive): swap it for the new code
        try:
            with urllib.request.urlopen(f"http://127.0.0.1:{info['port']}/api/ping", timeout=2) as r:
                ping = json.loads(r.read().decode())
            old = ping.get("src_mtime")
            if old is None or (SRC_MTIME and SRC_MTIME > old + 1):
                req = urllib.request.Request(f"http://127.0.0.1:{info['port']}/api/restart",
                                             data=json.dumps({"spawn": False}).encode(), method="POST",
                                             headers={"X-Studio-Token": TOKEN, "Content-Type": "application/json"})
                try:
                    urllib.request.urlopen(req, timeout=5).read()
                    _wait_for_exit(ping.get("pid"))
                    time.sleep(0.5)
                    info = None
                except Exception:
                    pass        # old server without a restart route or another token: just open it
        except Exception:
            pass
    if info and not os.environ.get("BSS_NEW_SERVER"):
        open_window(f"http://127.0.0.1:{info['port']}/")
        return
    STUDIO = Studio()
    port = int(os.environ.get("BSS_PORT", "0"))
    httpd = None
    if not port:
        try:          # a fixed port lets an open window find Studio again after a restart
            httpd = StudioHTTPServer(("127.0.0.1", PREFERRED_PORT), Handler)
        except OSError:
            httpd = None
    if httpd is None:
        httpd = StudioHTTPServer(("127.0.0.1", port), Handler)
    httpd.daemon_threads = True
    port = httpd.server_address[1]
    STUDIO.port = port
    with open(server_file(), "w", encoding="utf-8") as fh:
        json.dump({"port": port, "pid": os.getpid(), "started": time.time()}, fh)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{port}/"
    print(f"{APP_NAME} {APP_VERSION} at {url}", flush=True)
    open_window(url)
    try:
        STUDIO.supervise()
    except KeyboardInterrupt:
        pass
    finally:
        httpd.shutdown()
        try:
            os.remove(server_file())
        except OSError:
            pass


def _run_external_copy():
    """In the .exe: run Studio\\studio.py next to it if present (update = file swap)."""
    if not getattr(sys, "frozen", False) or os.environ.get("BSS_NO_EXTERNAL"):
        return False
    os.environ["BSS_NO_EXTERNAL"] = "1"
    for cand in (os.path.join(app_dir(), "Studio", "studio.py"),
                 os.path.join(app_dir(), "studio.py")):
        if not os.path.isfile(cand):
            continue
        try:
            with open(cand, encoding="utf-8") as fh:
                code = compile(fh.read(), cand, "exec")
            ns = {"__name__": "studio_external", "__file__": cand}
            exec(code, ns)
            ns["EXTERNAL_SOURCE"] = cand
            ns["main"]()
            return True
        except SystemExit:
            return True
        except Exception:
            try:
                with open(os.path.join(os.path.dirname(settings_file()), "studio_errors.log"),
                          "a", encoding="utf-8") as fh:
                    fh.write(f"\n--- external copy {cand} failed, using built-in\n"
                             f"{traceback.format_exc()}")
            except Exception:
                pass
            return False
    return False

# Plain-English names for every model, output and setting name (built from the code,
# the SBML and pDict). Shown as 'Plain name (code_name)' throughout the app.
GLOSSARY = {'ATV_dose_n': {'desc': 'Index of the current dose; only computed in one-compartment mode (AtazanavirMode '
                        '1), otherwise 0.',
                'group': 'Atazanavir',
                'name': 'Atazanavir dose number',
                'unit': 'count'},
 'ATV_free_uM': {'desc': 'Free atazanavir concentration driving OATP1B1/1B3 and UGT1A1 inhibition at this '
                         'time.',
                 'group': 'Atazanavir',
                 'name': 'Unbound plasma atazanavir',
                 'unit': 'µM'},
 'ATV_h_since_dose': {'desc': 'Hours since the current dose; only computed in AtazanavirMode 1, otherwise 0.',
                      'group': 'Atazanavir',
                      'name': 'Time since last atazanavir dose',
                      'unit': 'h'},
 'ATV_total_uM': {'desc': 'Free atazanavir divided by its unbound fraction (AtazanavirFu).',
                  'group': 'Atazanavir',
                  'name': 'Total plasma atazanavir',
                  'unit': 'µM'},
 'Albumin': {'desc': 'Plasma albumin (639 µM); reference value, not used by reactions.',
             'group': 'SBML parameter',
             'name': 'Plasma albumin concentration',
             'unit': 'µM'},
 'Atazanavir2C_k10_h': {'desc': 'Two-compartment PK shape: central elimination.',
                        'group': 'Model settings',
                        'name': 'Atazanavir elimination rate',
                        'unit': '1/h'},
 'Atazanavir2C_k12_h': {'desc': 'Two-compartment PK shape.',
                        'group': 'Model settings',
                        'name': 'Atazanavir central to peripheral rate',
                        'unit': '1/h'},
 'Atazanavir2C_k21_h': {'desc': 'Two-compartment PK shape.',
                        'group': 'Model settings',
                        'name': 'Atazanavir peripheral to central rate',
                        'unit': '1/h'},
 'Atazanavir2C_ka_h': {'desc': 'Two-compartment PK shape: first-order absorption.',
                       'group': 'Model settings',
                       'name': 'Atazanavir absorption rate',
                       'unit': '1/h'},
 'Atazanavir2C_tlag_h': {'desc': 'Two-compartment PK shape: lag time.',
                         'group': 'Model settings',
                         'name': 'Atazanavir absorption lag',
                         'unit': 'h'},
 'AtazanavirBaselineTB_uM': {'desc': 'TB from the matching drug-off run; 0 disables TB comparisons.',
                             'group': 'Model settings',
                             'name': 'Atazanavir-off baseline total bilirubin',
                             'unit': 'µM'},
 'AtazanavirBaselineUCB_uM': {'desc': 'Plasma UCB from the matching drug-off run.',
                              'group': 'Model settings',
                              'name': 'Atazanavir-off baseline plasma UCB',
                              'unit': 'µM'},
 'AtazanavirCavg_uM': {'desc': 'Steady-state Cavg = AUC/tau (1172 ng/mL = 1.66 µM).',
                       'group': 'Model settings',
                       'name': 'Atazanavir average total plasma level',
                       'unit': 'µM'},
 'AtazanavirDoseInterval_h': {'desc': 'Dosing interval tau; also the scoring window length.',
                              'group': 'Model settings',
                              'name': 'Atazanavir dosing interval',
                              'unit': 'h'},
 'AtazanavirEnabled': {'desc': '0 = no drug.',
                       'group': 'Model settings',
                       'name': 'Atazanavir on',
                       'unit': '0/1'},
 'AtazanavirFu': {'desc': '~86% protein bound, so 0.14.',
                  'group': 'Model settings',
                  'name': 'Atazanavir unbound fraction',
                  'unit': 'fraction'},
 'AtazanavirInhibitOATP': {'desc': '1 = inhibits OATP1B1/1B3 uptake and conjugate reuptake.',
                           'group': 'Model settings',
                           'name': 'Atazanavir inhibits OATP',
                           'unit': '0/1'},
 'AtazanavirInhibitUGT': {'desc': '1 = inhibits both UGT1A1 steps.',
                          'group': 'Model settings',
                          'name': 'Atazanavir inhibits UGT1A1',
                          'unit': '0/1'},
 'AtazanavirMode': {'desc': '0 = static, 1 = one-compartment, 2 = two-compartment dosing profile.',
                    'group': 'Model settings',
                    'name': 'Atazanavir PK mode',
                    'unit': ''},
 'AtazanavirPreAccumulated': {'desc': '1 = drug profile starts already accumulated.',
                              'group': 'Model settings',
                              'name': 'Start atazanavir at steady state',
                              'unit': '0/1'},
 'AtazanavirPreAccumulatedN': {'desc': 'Dose index used when starting at steady state.',
                               'group': 'Model settings',
                               'name': 'Pre-accumulated dose index',
                               'unit': 'count'},
 'AtazanavirStart_min': {'desc': 'Simulation time of the first dose.',
                         'group': 'Model settings',
                         'name': 'First atazanavir dose time',
                         'unit': 'min'},
 'AtazanavirThalf_h': {'desc': 'Terminal half-life (~7 h, 400 mg QD fed).',
                       'group': 'Model settings',
                       'name': 'Atazanavir half-life',
                       'unit': 'h'},
 'AtazanavirTmax_h': {'desc': 'Label Tmax ~2.5 h.',
                      'group': 'Model settings',
                      'name': 'Atazanavir time to peak',
                      'unit': 'h'},
 'Atazanavir_Free': {'desc': 'Unbound atazanavir driving competitive inhibition; set by CC3D each step.',
                     'group': 'SBML species',
                     'name': 'Free plasma atazanavir',
                     'unit': 'µM'},
 'Atazanavir_Total': {'desc': 'Total atazanavir; not used by reactions.',
                      'group': 'SBML species',
                      'name': 'Total plasma atazanavir',
                      'unit': 'µM'},
 'BDG': {'desc': 'Unbound bilirubin diglucuronide in the hepatocyte.',
         'group': 'SBML species',
         'name': 'Free BDG in hepatocyte',
         'unit': 'µM'},
 'BDG_Bound': {'desc': 'BDG bound to ligandin (Kd 10 µM, Wolkoff 1978).',
               'group': 'SBML species',
               'name': 'Ligandin-bound BDG',
               'unit': 'µM'},
 'BDG_Ligandin_Binding': {'desc': 'Free BDG binding to ligandin sites.',
                          'group': 'SBML reaction',
                          'name': 'BDG binding to ligandin',
                          'unit': 'µM/min'},
 'BDG_Ligandin_Unbinding': {'desc': 'Ligandin-bound BDG dissociating.',
                            'group': 'SBML reaction',
                            'name': 'BDG release from ligandin',
                            'unit': 'µM/min'},
 'BDG_Reuptake': {'desc': 'OATP-mediated BDG uptake from plasma; inhibited by UCB and atazanavir.',
                  'group': 'SBML reaction',
                  'name': 'BDG reuptake from blood',
                  'unit': 'µM/min'},
 'BDG_uM': {'desc': 'Unbound bilirubin diglucuronide (SBML BDG); diag reports the mean.',
            'group': 'Hepatocyte',
            'name': 'Free BDG in hepatocyte',
            'unit': 'µM'},
 'BDGb_uM': {'desc': 'SBML BDG_Bound per hepatocyte.',
             'group': 'Hepatocyte',
             'name': 'Ligandin-bound BDG in hepatocyte',
             'unit': 'µM'},
 'BLB_MZ_mean_uM': {'desc': 'Mean ligandin + membrane-bound UCB over mid-zone hepatocytes (0.33-0.67).',
                    'group': 'Zonation',
                    'name': 'Hepatocyte bound UCB, mid-zone',
                    'unit': 'µM'},
 'BLB_PP_mean_uM': {'desc': 'Mean ligandin + membrane-bound UCB over periportal hepatocytes (zone_frac > '
                            '0.67).',
                    'group': 'Zonation',
                    'name': 'Hepatocyte bound UCB, periportal',
                    'unit': 'µM'},
 'BLB_PV_mean_uM': {'desc': 'Mean ligandin + membrane-bound UCB over pericentral hepatocytes (zone_frac < '
                            '0.33).',
                    'group': 'Zonation',
                    'name': 'Hepatocyte bound UCB, pericentral',
                    'unit': 'µM'},
 'BLB_uM': {'desc': 'In outputs = ligandin-bound + membrane-bound UCB; the cell.dict key itself holds '
                    'ligandin-bound only.',
            'group': 'Hepatocyte',
            'name': 'Bound UCB in hepatocyte (ligandin + membrane)',
            'unit': 'µM'},
 'BLC_MZ_mean_uM': {'desc': 'Mean BLC over mid-zone hepatocytes (0.33-0.67).',
                    'group': 'Zonation',
                    'name': 'Hepatocyte conjugated bilirubin, mid-zone',
                    'unit': 'µM'},
 'BLC_PP_mean_uM': {'desc': 'Mean BLC over periportal hepatocytes (zone_frac > 0.67).',
                    'group': 'Zonation',
                    'name': 'Hepatocyte conjugated bilirubin, periportal',
                    'unit': 'µM'},
 'BLC_PV_mean_uM': {'desc': 'Mean BLC over pericentral hepatocytes (zone_frac < 0.33).',
                    'group': 'Zonation',
                    'name': 'Hepatocyte conjugated bilirubin, pericentral',
                    'unit': 'µM'},
 'BLC_gradient_PV_PP': {'desc': 'Mean pericentral BLC / mean periportal BLC; > 1 = pericentral enriched.',
                        'group': 'Zonation',
                        'name': 'Conjugate zonal gradient (PV/PP)',
                        'unit': 'ratio'},
 'BLC_uM': {'desc': 'Free + ligandin-bound BMG and BDG (BMG_Unbound + BMG_Bound + BDG + BDG_Bound).',
            'group': 'Hepatocyte',
            'name': 'Conjugated bilirubin in hepatocyte',
            'unit': 'µM'},
 'BLM_uM': {'desc': 'SBML Bilirubin_Liver_Membrane per hepatocyte.',
            'group': 'Hepatocyte',
            'name': 'Membrane-bound UCB in hepatocyte',
            'unit': 'µM'},
 'BLUFreeSteadyState': {'desc': 'Normal free cytosolic UCB at steady state.',
                        'group': 'Model settings',
                        'name': 'Healthy free cell UCB',
                        'unit': 'µM'},
 'BLU_BLB_uM': {'desc': 'Free + bound (ligandin + membrane) UCB in this hepatocyte.',
                'group': 'Hepatocyte',
                'name': 'Unconjugated bilirubin in hepatocyte',
                'unit': 'µM'},
 'BLU_MZ_mean_uM': {'desc': 'Mean free UCB over mid-zone hepatocytes (0.33-0.67).',
                    'group': 'Zonation',
                    'name': 'Hepatocyte free UCB, mid-zone',
                    'unit': 'µM'},
 'BLU_PP_mean_uM': {'desc': 'Mean free UCB over periportal hepatocytes (zone_frac > 0.67).',
                    'group': 'Zonation',
                    'name': 'Hepatocyte free UCB, periportal',
                    'unit': 'µM'},
 'BLU_PV_mean_uM': {'desc': 'Mean free UCB over pericentral hepatocytes (zone_frac < 0.33).',
                    'group': 'Zonation',
                    'name': 'Hepatocyte free UCB, pericentral',
                    'unit': 'µM'},
 'BLU_gradient_PV_PP': {'desc': 'Mean pericentral free UCB / mean periportal free UCB.',
                        'group': 'Zonation',
                        'name': 'Free UCB zonal gradient (PV/PP)',
                        'unit': 'ratio'},
 'BLU_uM': {'desc': 'Unbound cytosolic UCB (SBML Bilirubin_Liver_Unbound); diag file reports the hepatocyte '
                    'mean.',
            'group': 'Hepatocyte',
            'name': 'Free UCB in hepatocyte',
            'unit': 'µM'},
 'BMG_Bound': {'desc': 'BMG bound to ligandin (Kd 3 µM, Wolkoff 1978).',
               'group': 'SBML species',
               'name': 'Ligandin-bound BMG',
               'unit': 'µM'},
 'BMG_Ligandin_Binding': {'desc': 'Free BMG binding to ligandin sites.',
                          'group': 'SBML reaction',
                          'name': 'BMG binding to ligandin',
                          'unit': 'µM/min'},
 'BMG_Ligandin_Unbinding': {'desc': 'Ligandin-bound BMG dissociating.',
                            'group': 'SBML reaction',
                            'name': 'BMG release from ligandin',
                            'unit': 'µM/min'},
 'BMG_Reuptake': {'desc': 'OATP-mediated BMG uptake from plasma; inhibited by UCB and atazanavir.',
                  'group': 'SBML reaction',
                  'name': 'BMG reuptake from blood',
                  'unit': 'µM/min'},
 'BMG_Unbound': {'desc': 'Unbound bilirubin monoglucuronide in the hepatocyte.',
                 'group': 'SBML species',
                 'name': 'Free BMG in hepatocyte',
                 'unit': 'µM'},
 'BMGu_uM': {'desc': 'Unbound bilirubin monoglucuronide (SBML BMG_Unbound); diag reports the mean.',
             'group': 'Hepatocyte',
             'name': 'Free BMG in hepatocyte',
             'unit': 'µM'},
 'BilirubinInflowConc': {'desc': 'Normal portal/plasma UCB; ODE steady state for 263 mg/day production.',
                         'group': 'Model settings',
                         'name': 'Baseline plasma UCB',
                         'unit': 'µM'},
 'BilirubinProductionRate': {'desc': 'Berk 1969 mean BRP (3.8 mg/kg/day x 70 kg).',
                             'group': 'Model settings',
                             'name': 'Bilirubin production rate',
                             'unit': 'mg/day'},
 'Bilirubin_Bile_Conjugated': {'desc': 'BMG + BDG secreted to bile by MRP2 (sink; placed in Plasma '
                                       'compartment in the file).',
                               'group': 'SBML species',
                               'name': 'Conjugated bilirubin in bile',
                               'unit': 'µM'},
 'Bilirubin_Bile_Unconjugated': {'desc': 'UCB secreted to bile (cumulative sink).',
                                 'group': 'SBML species',
                                 'name': 'UCB in bile',
                                 'unit': 'µM'},
 'Bilirubin_Extrahepatic': {'desc': 'UCB in the extrahepatic distribution pool (Berk 1969).',
                            'group': 'SBML species',
                            'name': 'Extrahepatic UCB',
                            'unit': 'µM'},
 'Bilirubin_Liver': {'check': True,
                     'desc': 'Old lumped hepatocyte pool; not used by any reaction.',
                     'group': 'SBML species',
                     'name': 'Lumped liver bilirubin (legacy)',
                     'unit': 'µM'},
 'Bilirubin_Liver_Bound': {'desc': 'UCB bound to ligandin (GST) in the hepatocyte (BLB).',
                           'group': 'SBML species',
                           'name': 'Ligandin-bound UCB',
                           'unit': 'µM'},
 'Bilirubin_Liver_Membrane': {'desc': 'UCB partitioned into intracellular membranes (BLM).',
                              'group': 'SBML species',
                              'name': 'Membrane-bound UCB',
                              'unit': 'µM'},
 'Bilirubin_Liver_Unbound': {'desc': 'Unbound cytosolic UCB (BLU); substrate for UGT1A1.',
                             'group': 'SBML species',
                             'name': 'Free UCB in hepatocyte',
                             'unit': 'µM'},
 'Bilirubin_Plasma': {'desc': 'Free plasma UCB set by CC3D from adjacent serum (total x FuAlbumin) each '
                              'coupling step.',
                      'group': 'SBML species',
                      'name': 'Plasma UCB (free, SBML input)',
                      'unit': 'µM'},
 'Bilirubin_Plasma_BDG': {'desc': 'Free plasma BDG set by CC3D from adjacent serum (total x FuConjugated).',
                          'group': 'SBML species',
                          'name': 'Plasma BDG (free, SBML input)',
                          'unit': 'µM'},
 'Bilirubin_Plasma_BMG': {'desc': 'Free plasma BMG set by CC3D from adjacent serum (total x FuConjugated).',
                          'group': 'SBML species',
                          'name': 'Plasma BMG (free, SBML input)',
                          'unit': 'µM'},
 'Bilirubin_Plasma_Conjugated': {'check': True,
                                 'desc': 'Old lumped plasma conjugate pool; reactions now use the BMG and '
                                         'BDG species.',
                                 'group': 'SBML species',
                                 'name': 'Plasma conjugate, lumped (legacy)',
                                 'unit': 'µM'},
 'BluPerPlasmaRatio': {'desc': 'Measured from a converged healthy run (BLU / plasma UCB).',
                       'group': 'Model settings',
                       'name': 'Free cell UCB per plasma UCB',
                       'unit': 'ratio'},
 'CBInletBMGFraction': {'desc': 'BMG fraction of CBInletFixed.',
                        'group': 'Model settings',
                        'name': 'BMG share of fixed portal conjugate',
                        'unit': 'fraction'},
 'CBInletFixed': {'desc': 'Holds portal conjugate constant and disables the systemic loop when > 0.',
                  'group': 'Model settings',
                  'name': 'Fixed portal conjugate',
                  'unit': 'µM'},
 'CBRecirculation': {'desc': '1 = conjugate leaving the lobule returns via the systemic pool.',
                     'group': 'Model settings',
                     'name': 'Conjugate recirculation on',
                     'unit': '0/1'},
 'CN1UGTFraction': {'desc': 'Residual UGT1A1 activity in CN type I.',
                    'group': 'Model settings',
                    'name': 'Crigler-Najjar I residual UGT1A1',
                    'unit': 'fraction'},
 'CN2UGTFraction': {'desc': 'Residual UGT1A1 activity in CN type II (literature 5-10%).',
                    'group': 'Model settings',
                    'name': 'Crigler-Najjar II residual UGT1A1',
                    'unit': 'fraction'},
 'CV': {'desc': 'Frozen central vein; outlet of sinusoidal blood.',
        'group': 'Cell type',
        'name': 'Central vein',
        'unit': ''},
 'CVsize': {'desc': '75 px = 150 µm (Pinto 2024 Table 1).',
            'group': 'Model settings',
            'name': 'Central vein diameter',
            'unit': 'px'},
 'C_plasma_uM': {'desc': 'Whole-body plasma UCB from the production-clearance feedback ODE; also the portal '
                         'inlet value.',
                 'group': 'Serum / plasma',
                 'name': 'Systemic plasma UCB',
                 'unit': 'µM'},
 'Compartment_3': {'desc': 'COPASI initial-value copy of the Plasma compartment size.',
                   'group': 'SBML parameter',
                   'name': 'Initial plasma volume',
                   'unit': 'L'},
 'Compartment_4': {'desc': 'COPASI initial-value copy of the Liver compartment size.',
                   'group': 'SBML parameter',
                   'name': 'Initial liver volume',
                   'unit': 'L'},
 'Compartment_5': {'desc': 'COPASI initial-value copy of the Extrahepatic compartment size.',
                   'group': 'SBML parameter',
                   'name': 'Initial extrahepatic volume',
                   'unit': 'L'},
 'Conjugated_Tracer_Percentage': {'desc': 'Conjugated tracer as % of initial plasma dose.',
                                  'group': 'SBML parameter',
                                  'name': 'Tracer converted to conjugate',
                                  'unit': '%'},
 'Conjugation_Step1_UGT1A1': {'desc': 'Glucuronidation of free UCB to BMG; inhibited by atazanavir.',
                              'group': 'SBML reaction',
                              'name': 'UGT1A1 step 1: UCB to BMG',
                              'unit': 'µM/min'},
 'Conjugation_Step2_UGT1A1': {'desc': 'Second glucuronidation, BMG to BDG; inhibited by atazanavir.',
                              'group': 'SBML reaction',
                              'name': 'UGT1A1 step 2: BMG to BDG',
                              'unit': 'µM/min'},
 'CriglerNajjarType': {'desc': '0 = off, 1 = CN-I, 2 = CN-II.',
                       'group': 'Model settings',
                       'name': 'Crigler-Najjar type',
                       'unit': ''},
 'Distribution_Forward': {'desc': 'UCB moves from plasma to the extrahepatic pool (k_31).',
                          'group': 'SBML reaction',
                          'name': 'Plasma to extrahepatic distribution',
                          'unit': 'µM/min'},
 'Endogenous_Production': {'desc': 'Constant UCB input to plasma; rate 0 here, production is in the CC3D '
                                   'plasma ODE.',
                           'group': 'SBML reaction',
                           'name': 'Endogenous bilirubin production',
                           'unit': 'µM/min'},
 'Extrahepatic': {'desc': 'SBML compartment (size 1) for the extrahepatic distribution pool (Berk 1969).',
                  'group': 'SBML parameter',
                  'name': 'Extrahepatic compartment',
                  'unit': 'L'},
 'Extrahepatic_Backward': {'desc': 'UCB return from extrahepatic pool; local rate k = 0, so inactive.',
                           'group': 'SBML reaction',
                           'name': 'Extrahepatic to plasma return',
                           'unit': 'µM/min'},
 'Extrahepatic_Tracer_Percentage': {'desc': 'Extrahepatic tracer as % of initial plasma dose.',
                                    'group': 'SBML parameter',
                                    'name': 'Tracer in extrahepatic pool',
                                    'unit': '%'},
 'FlowMotionDuty': {'desc': 'Weight of flow-motion enhancement of sinusoidal dispersion.',
                    'group': 'Model settings',
                    'name': 'Flow-motion duty weight',
                    'unit': 'fraction'},
 'FreqDiagnostics': {'desc': 'MCS between diagnostic CSV rows.',
                     'group': 'Model settings',
                     'name': 'Diagnostic write interval',
                     'unit': 'MCS'},
 'FreqSBML': {'desc': 'MCS between hepatocyte SBML updates.',
              'group': 'Model settings',
              'name': 'SBML coupling interval',
              'unit': 'MCS'},
 'FuAlbumin': {'desc': 'Free (non-albumin-bound) share of plasma UCB, applied at the CC3D-SBML boundary.',
               'group': 'Model settings',
               'name': 'Plasma UCB unbound fraction',
               'unit': 'fraction'},
 'FuConjugated': {'desc': 'Free (non-albumin-bound) share of plasma conjugated bilirubin.',
                  'group': 'Model settings',
                  'name': 'Plasma conjugate unbound fraction',
                  'unit': 'fraction'},
 'GilbertsEnabled': {'desc': '1 = UGT1A1 Vmax x GilbertsUGTFraction.',
                     'group': 'Model settings',
                     'name': 'Gilbert syndrome on',
                     'unit': '0/1'},
 'GilbertsUGTFraction': {'desc': 'UGT1A1*28/*28 residual activity relative to wild type.',
                         'group': 'Model settings',
                         'name': 'Gilbert residual UGT1A1 activity',
                         'unit': 'fraction'},
 'HEP': {'desc': 'Liver cell; each runs its own copy of the SBML bilirubin model.',
         'group': 'Cell type',
         'name': 'Hepatocyte',
         'unit': ''},
 'HEPsize': {'desc': '9 px = 18 µm (Pinto 2024 ~17.5 µm).',
             'group': 'Model settings',
             'name': 'Hepatocyte diameter',
             'unit': 'px'},
 'HealthyFluxOATP1B1': {'desc': 'Per-hepatocyte OATP1B1 flux at the converged healthy steady state.',
                        'group': 'Model settings',
                        'name': 'Healthy OATP1B1 flux',
                        'unit': 'µM/min'},
 'HealthyFluxOATP1B3': {'desc': 'Per-hepatocyte OATP1B3 flux at the converged healthy steady state.',
                        'group': 'Model settings',
                        'name': 'Healthy OATP1B3 flux',
                        'unit': 'µM/min'},
 'HealthyFluxPassive': {'desc': 'Per-hepatocyte passive diffusion flux at the healthy steady state.',
                        'group': 'Model settings',
                        'name': 'Healthy passive UCB flux',
                        'unit': 'µM/min'},
 'HealthyPlasmaUCB_uM': {'desc': 'Population-mean steady-state plasma UCB (Berk 1969, 0.4 mg/dL).',
                         'group': 'Model settings',
                         'name': 'Healthy plasma UCB',
                         'unit': 'µM'},
 'Hematocrit': {'desc': 'Used in the Pries 2005 blood viscosity model.',
                'group': 'Model settings',
                'name': 'Systemic hematocrit',
                'unit': 'fraction'},
 'HemolysisEnabled': {'desc': '1 = increased red cell destruction raises bilirubin production.',
                      'group': 'Model settings',
                      'name': 'Haemolysis scenario on',
                      'unit': '0/1'},
 'HemolysisFold': {'desc': 'Fold increase in red cell destruction.',
                   'group': 'Model settings',
                   'name': 'Haemolysis fold increase',
                   'unit': 'ratio'},
 'Hepatic_Uptake_1B1': {'desc': 'Free plasma UCB into hepatocyte via OATP1B1; competitively inhibited by '
                                'atazanavir.',
                        'group': 'SBML reaction',
                        'name': 'OATP1B1 UCB uptake',
                        'unit': 'µM/min'},
 'Hepatic_Uptake_1B3': {'desc': 'Free plasma UCB into hepatocyte via OATP1B3; inhibited by atazanavir.',
                        'group': 'SBML reaction',
                        'name': 'OATP1B3 UCB uptake',
                        'unit': 'µM/min'},
 'Initial_Tracer_Concentration': {'desc': 'Starting tracer concentration for the Berk 1969 tracer study.',
                                  'group': 'SBML parameter',
                                  'name': 'Initial tracer concentration',
                                  'unit': 'µM'},
 'KDiffusionSIN': {'desc': 'Passive serum dispersion rate constant (Sluka 2016 k_PD_S2S).',
                   'group': 'Model settings',
                   'name': 'Sinusoid-to-sinusoid dispersion rate',
                   'unit': '1/s'},
 'Ka_Albumin': {'check': True,
                'desc': 'Albumin-UCB association constant (legacy, not used by reactions).',
                'group': 'SBML parameter',
                'name': 'Albumin association constant',
                'unit': 'L/µmol'},
 'Ka_Ligandin': {'check': True,
                 'desc': 'Ligandin-UCB association constant (legacy, superseded by kon/koff).',
                 'group': 'SBML parameter',
                 'name': 'Ligandin association constant',
                 'unit': 'L/µmol'},
 'KdBDGLigandin': {'desc': 'Wolkoff 1978 Table IV (rat GST-B).',
                   'group': 'Model settings',
                   'name': 'BDG-ligandin Kd',
                   'unit': 'µM'},
 'KdBMGLigandin': {'desc': 'Wolkoff 1978 Table IV (rat GST-B).',
                   'group': 'Model settings',
                   'name': 'BMG-ligandin Kd',
                   'unit': 'µM'},
 'Kd_Membrane': {'desc': 'Dissociation constant for UCB partitioning into membranes.',
                 'group': 'SBML parameter',
                 'name': 'Membrane partition Kd',
                 'unit': 'µM'},
 'KiAtazanavirOATP1B1_uM': {'desc': 'Documentation copy of the SBML value; not read by the code.',
                            'group': 'Model settings',
                            'name': 'Atazanavir Ki for OATP1B1 (mirror)',
                            'unit': 'µM'},
 'KiAtazanavirOATP1B3_uM': {'desc': 'Documentation copy of the SBML value; not read by the code.',
                            'group': 'Model settings',
                            'name': 'Atazanavir Ki for OATP1B3 (mirror)',
                            'unit': 'µM'},
 'KiAtazanavirUGT1A1_uM': {'desc': 'Documentation copy of the SBML value; not read by the code.',
                           'group': 'Model settings',
                           'name': 'Atazanavir Ki for UGT1A1 (mirror)',
                           'unit': 'µM'},
 'Ki_1B1_eff': {'desc': 'Ki read from a live hepatocyte SBML; 1e6 means this inhibition leg was switched '
                        'off.',
                'group': 'Atazanavir',
                'name': 'Atazanavir Ki for OATP1B1 (live)',
                'unit': 'µM'},
 'Ki_1B3_eff': {'desc': 'Ki read from a live hepatocyte SBML; 1e6 means this inhibition leg was switched '
                        'off.',
                'group': 'Atazanavir',
                'name': 'Atazanavir Ki for OATP1B3 (live)',
                'unit': 'µM'},
 'Ki_Atazanavir_OATP1B1': {'desc': 'Competitive inhibition constant; also used for conjugate reuptake.',
                           'group': 'SBML parameter',
                           'name': 'Atazanavir Ki for OATP1B1',
                           'unit': 'µM'},
 'Ki_Atazanavir_OATP1B3': {'desc': 'Competitive inhibition constant of atazanavir on OATP1B3.',
                           'group': 'SBML parameter',
                           'name': 'Atazanavir Ki for OATP1B3',
                           'unit': 'µM'},
 'Ki_Atazanavir_UGT1A1': {'desc': 'Competitive inhibition constant on both UGT1A1 steps.',
                          'group': 'SBML parameter',
                          'name': 'Atazanavir Ki for UGT1A1',
                          'unit': 'µM'},
 'Ki_UCB_on_OATP': {'desc': 'Ki of free plasma UCB competing with BMG/BDG for OATP reuptake.',
                    'group': 'SBML parameter',
                    'name': 'UCB inhibition constant on conjugate reuptake',
                    'unit': 'µM'},
 'Ki_UGT_eff': {'desc': 'Ki read from a live hepatocyte SBML; 1e6 means this inhibition leg was switched '
                        'off.',
                'group': 'Atazanavir',
                'name': 'Atazanavir Ki for UGT1A1 (live)',
                'unit': 'µM'},
 'KmConjugation': {'desc': 'Copy of SBML Km_Conjugation used by the warm-start solve.',
                   'group': 'Model settings',
                   'name': 'UGT1A1 step 1 Km (mirror)',
                   'unit': 'µM'},
 'KmUGTstep2': {'desc': 'Km for BMG to BDG.',
                'group': 'Model settings',
                'name': 'UGT1A1 step 2 Km',
                'unit': 'µM'},
 'Km_Bile_UCB': {'desc': 'Half-saturation constant for UCB secretion into bile.',
                 'group': 'SBML parameter',
                 'name': 'UCB canalicular secretion Km',
                 'unit': 'µM'},
 'Km_Conjugation': {'desc': 'Michaelis constant of UGT1A1 for free UCB.',
                    'group': 'SBML parameter',
                    'name': 'UGT1A1 step 1 Km',
                    'unit': 'µM'},
 'Km_MRP2': {'desc': 'Michaelis constant for MRP2 BDG secretion (Kamisako 1999).',
             'group': 'SBML parameter',
             'name': 'MRP2 Km for BDG',
             'unit': 'µM'},
 'Km_MRP2_BMG': {'desc': 'Michaelis constant for MRP2 BMG secretion (Kamisako 1999).',
                 'group': 'SBML parameter',
                 'name': 'MRP2 Km for BMG',
                 'unit': 'µM'},
 'Km_MRP3': {'desc': 'Michaelis constant for MRP3 BMG efflux.',
             'group': 'SBML parameter',
             'name': 'MRP3 Km for BMG',
             'unit': 'µM'},
 'Km_MRP3_BDG': {'desc': 'Michaelis constant for MRP3 BDG efflux.',
                 'group': 'SBML parameter',
                 'name': 'MRP3 Km for BDG',
                 'unit': 'µM'},
 'Km_Reuptake_BDG': {'desc': 'Michaelis constant for OATP-mediated BDG reuptake from plasma.',
                     'group': 'SBML parameter',
                     'name': 'BDG reuptake Km',
                     'unit': 'µM'},
 'Km_Reuptake_BMG': {'desc': 'Michaelis constant for OATP-mediated BMG reuptake from plasma.',
                     'group': 'SBML parameter',
                     'name': 'BMG reuptake Km',
                     'unit': 'µM'},
 'Km_UGT_step2': {'desc': 'Michaelis constant for BMG to BDG (2.7 µM).',
                  'group': 'SBML parameter',
                  'name': 'UGT1A1 step 2 Km',
                  'unit': 'µM'},
 'Km_Uptake_1B1': {'desc': 'Michaelis constant of OATP1B1 for free plasma UCB.',
                   'group': 'SBML parameter',
                   'name': 'OATP1B1 Km for UCB',
                   'unit': 'µM'},
 'Km_Uptake_1B3': {'desc': 'Michaelis constant of OATP1B3 for free plasma UCB.',
                   'group': 'SBML parameter',
                   'name': 'OATP1B3 Km for UCB',
                   'unit': 'µM'},
 'LTR_Con_Sec': {'check': True,
                 'desc': 'Unused COPASI parameter (value 0); not referenced by any reaction.',
                 'group': 'SBML parameter',
                 'name': 'Tracer conjugation/secretion placeholder',
                 'unit': '1/min'},
 'LTR_Efflux': {'check': True,
                'desc': 'Unused COPASI parameter (value 0); not referenced by any reaction.',
                'group': 'SBML parameter',
                'name': 'Tracer efflux rate placeholder',
                'unit': '1/min'},
 'LTR_Uptake': {'check': True,
                'desc': 'Unused COPASI parameter (value 0); not referenced by any reaction.',
                'group': 'SBML parameter',
                'name': 'Tracer uptake rate placeholder',
                'unit': '1/min'},
 'Ligandin': {'desc': 'Ligandin (GST) protein concentration, 55.9 µM.',
              'group': 'SBML parameter',
              'name': 'Hepatocyte ligandin concentration',
              'unit': 'µM'},
 'LigandinKoff': {'desc': 'Kd = koff/kon = 2.0 µM.',
                  'group': 'Model settings',
                  'name': 'Ligandin unbinding rate',
                  'unit': '1/min'},
 'LigandinKon': {'desc': 'UCB-ligandin association rate.',
                 'group': 'Model settings',
                 'name': 'Ligandin binding rate',
                 'unit': '1/(µM·min)'},
 'LigandinSitesTotal': {'desc': '2 x ligandin protein (55.9 µM).',
                        'group': 'Model settings',
                        'name': 'Total ligandin binding sites',
                        'unit': 'µM'},
 'Ligandin_Binding': {'desc': 'Free UCB binding to free ligandin sites.',
                      'group': 'SBML reaction',
                      'name': 'UCB binding to ligandin',
                      'unit': 'µM/min'},
 'Ligandin_Sites_Free': {'desc': 'Unoccupied ligandin sites (2 per ligandin molecule).',
                         'group': 'SBML species',
                         'name': 'Free ligandin binding sites',
                         'unit': 'µM'},
 'Ligandin_Unbinding': {'desc': 'Ligandin-bound UCB dissociating.',
                        'group': 'SBML reaction',
                        'name': 'UCB release from ligandin',
                        'unit': 'µM/min'},
 'Ligandin_free': {'desc': 'Unoccupied ligandin (GST) sites, SBML Ligandin_Sites_Free.',
                   'group': 'Hepatocyte',
                   'name': 'Free ligandin binding sites',
                   'unit': 'µM'},
 'Liver': {'desc': 'SBML compartment (size 1) for intracellular species; CC3D uses 3.4e-12 L.',
           'group': 'SBML parameter',
           'name': 'Liver (hepatocyte) compartment',
           'unit': 'L'},
 'Liver_Tracer_Percentage': {'desc': 'Liver tracer amount as % of initial plasma dose.',
                             'group': 'SBML parameter',
                             'name': 'Tracer in liver',
                             'unit': '%'},
 'MCS': {'desc': 'Simulation step number; 1 MCS = 1 s of model time.',
         'group': 'Time & bookkeeping',
         'name': 'Monte Carlo step',
         'unit': 'count'},
 'MRP2FoldPVPP': {'desc': '1 = uniform (Hartauer 2024).',
                  'group': 'Model settings',
                  'name': 'MRP2 pericentral/periportal fold',
                  'unit': 'ratio'},
 'MRP2_Bile_BMG': {'desc': 'Canalicular export of free BMG into bile.',
                   'group': 'SBML reaction',
                   'name': 'MRP2 BMG secretion to bile',
                   'unit': 'µM/min'},
 'MRP2_Bile_Secretion': {'desc': 'Canalicular export of free BDG into bile.',
                         'group': 'SBML reaction',
                         'name': 'MRP2 BDG secretion to bile',
                         'unit': 'µM/min'},
 'MRP3FoldPVPP': {'desc': '1 = uniform at baseline; inducible in cholestasis.',
                  'group': 'Model settings',
                  'name': 'MRP3 pericentral/periportal fold',
                  'unit': 'ratio'},
 'MRP3_Sinusoidal_Efflux': {'desc': 'Basolateral efflux of free BMG back to plasma.',
                            'group': 'SBML reaction',
                            'name': 'MRP3 BMG efflux to blood',
                            'unit': 'µM/min'},
 'MRP3_Sinusoidal_Efflux_BDG': {'desc': 'Basolateral efflux of free BDG back to plasma (SBML name says BMG; '
                                        'species is BDG).',
                                'group': 'SBML reaction',
                                'name': 'MRP3 BDG efflux to blood',
                                'unit': 'µM/min'},
 'Medium': {'desc': 'CompuCell3D background; unoccupied lattice.',
            'group': 'Cell type',
            'name': 'Medium (empty space)',
            'unit': ''},
 'MembraneKd': {'desc': 'Dissociation constant for UCB membrane partitioning.',
                'group': 'Model settings',
                'name': 'Membrane partition Kd',
                'unit': 'µM'},
 'MembraneKoff': {'desc': 'Kd = koff/kon = 1.0 µM.',
                  'group': 'Model settings',
                  'name': 'Membrane partition off-rate',
                  'unit': '1/min'},
 'MembraneKon': {'desc': 'Membrane binding rate constant.',
                 'group': 'Model settings',
                 'name': 'Membrane partition on-rate',
                 'unit': '1/(µM·min)'},
 'MembraneSitesTotal': {'desc': 'Intracellular membrane/ER lipid binding capacity.',
                        'group': 'Model settings',
                        'name': 'Membrane UCB binding capacity',
                        'unit': 'µM'},
 'Membrane_Partition': {'desc': 'Free UCB partitioning into intracellular membranes.',
                        'group': 'SBML reaction',
                        'name': 'UCB into membranes',
                        'unit': 'µM/min'},
 'Membrane_Release': {'desc': 'UCB returning from membranes to the free cytosolic pool.',
                      'group': 'SBML reaction',
                      'name': 'UCB release from membranes',
                      'unit': 'µM/min'},
 'Membrane_Sites_Free': {'desc': 'Unoccupied membrane/ER lipid binding capacity for UCB.',
                         'group': 'SBML species',
                         'name': 'Free membrane binding sites',
                         'unit': 'µM'},
 'Membrane_Sites_Total': {'desc': 'Membrane/ER lipid binding capacity for UCB.',
                          'group': 'SBML parameter',
                          'name': 'Total membrane binding capacity',
                          'unit': 'µM'},
 'Metabolite_20': {'desc': 'COPASI initial-value copy of Tracer_Plasma.',
                   'group': 'SBML parameter',
                   'name': 'Initial plasma tracer',
                   'unit': 'µM'},
 'ModelValue_36': {'desc': 'COPASI initial-value copy of Vmax_Conjugation (used by tracer rules).',
                   'group': 'SBML parameter',
                   'name': 'Initial UGT1A1 step 1 Vmax',
                   'unit': 'µM/min'},
 'ModelValue_37': {'desc': 'COPASI initial-value copy of Km_Conjugation.',
                   'group': 'SBML parameter',
                   'name': 'Initial UGT1A1 step 1 Km',
                   'unit': 'µM'},
 'ModelValue_43': {'desc': 'COPASI initial-value copy of Km_Uptake_1B1.',
                   'group': 'SBML parameter',
                   'name': 'Initial OATP1B1 Km',
                   'unit': 'µM'},
 'ModelValue_44': {'desc': 'COPASI initial-value copy of Vmax_Uptake_1B1.',
                   'group': 'SBML parameter',
                   'name': 'Initial OATP1B1 Vmax',
                   'unit': 'µM/min'},
 'ModelValue_50': {'desc': 'COPASI initial-value copy of Km_Uptake_1B3.',
                   'group': 'SBML parameter',
                   'name': 'Initial OATP1B3 Km',
                   'unit': 'µM'},
 'ModelValue_51': {'desc': 'COPASI initial-value copy of Vmax_Uptake_1B3.',
                   'group': 'SBML parameter',
                   'name': 'Initial OATP1B3 Vmax',
                   'unit': 'µM/min'},
 'NLobules': {'desc': 'Adult human liver lobule count (Teutsch 1999).',
              'group': 'Model settings',
              'name': 'Lobules in liver',
              'unit': 'count'},
 'NonErythroidBRPfraction': {'desc': 'Bilirubin production that does not scale with haemolysis (Berlin & '
                                     'Berk).',
                             'group': 'Model settings',
                             'name': 'Non-erythroid share of production',
                             'unit': 'fraction'},
 'OATP1B1FoldPVPP': {'desc': '1 = uniform (Koenig 2000 human IHC).',
                     'group': 'Model settings',
                     'name': 'OATP1B1 pericentral/periportal fold',
                     'unit': 'ratio'},
 'OATP1B3FoldPVPP': {'desc': '2 = pericentral enriched (Koenig 2000 human IHC).',
                     'group': 'Model settings',
                     'name': 'OATP1B3 pericentral/periportal fold',
                     'unit': 'ratio'},
 'OATPReversible': {'desc': '1 = OATP1B1/1B3 use a reversible facilitative rate law.',
                    'group': 'Model settings',
                    'name': 'Reversible OATP rate law',
                    'unit': '0/1'},
 'ON': {'desc': 'Flag set to 1 on painted sinusoid cells that take part in transport.',
        'group': 'Flow & geometry',
        'name': 'Sinusoid cell active',
        'unit': '0/1'},
 'PT': {'desc': 'Frozen portal triad; inlet of sinusoidal blood.',
        'group': 'Cell type',
        'name': 'Portal triad',
        'unit': ''},
 'PTsize': {'desc': '25 px = 50 µm (Pinto 2024 Table 1).',
            'group': 'Model settings',
            'name': 'Portal triad diameter',
            'unit': 'px'},
 'P_diff': {'desc': 'First-order rate for passive UCB diffusion between plasma (free) and cytosol.',
            'group': 'SBML parameter',
            'name': 'Passive UCB permeability rate constant',
            'unit': '1/min'},
 'PassiveUptakeFraction': {'desc': 'Fraction of hepatic UCB uptake by passive (non-OATP) permeation.',
                           'group': 'Model settings',
                           'name': 'Passive share of UCB uptake',
                           'unit': 'fraction'},
 'Passive_Diffusion_UCB': {'desc': 'Bidirectional passive diffusion: P_diff x (free plasma UCB - free cell '
                                   'UCB).',
                           'group': 'SBML reaction',
                           'name': 'Passive UCB diffusion',
                           'unit': 'µM/min'},
 'PinmmHg': {'desc': '6.0 mmHg = 800 Pa (Pinto 2024 Table 1).',
             'group': 'Model settings',
             'name': 'Portal inlet pressure',
             'unit': 'mmHg'},
 'Plasma': {'desc': 'SBML compartment (size 1) for plasma species; CC3D uses 6.8e-12 L per hepatocyte.',
            'group': 'SBML parameter',
            'name': 'Plasma compartment',
            'unit': 'L'},
 'PlasmaDistributionVol': {'desc': 'Berk 1969 initial distribution volume (46 mL/kg x 70 kg).',
                           'group': 'Model settings',
                           'name': 'Plasma distribution volume',
                           'unit': 'L'},
 'PlasmaFeedback': {'desc': '1 = plasma UCB follows a production-clearance ODE; 0 = fixed boundary.',
                    'group': 'Model settings',
                    'name': 'Dynamic plasma UCB',
                    'unit': '0/1'},
 'Plasma_Tracer_Percentage': {'desc': 'Plasma tracer as % of the initial dose (assignment rule).',
                              'group': 'SBML parameter',
                              'name': 'Tracer remaining in plasma',
                              'unit': '%'},
 'Plasma_free_uM': {'desc': 'Despite the name, total (not free) adjacent serum UCB; x FuAlbumin is the free '
                            'value given to SBML.',
                    'group': 'Hepatocyte',
                    'name': 'Serum UCB next to hepatocyte',
                    'unit': 'µM'},
 'Plasma_uM': {'desc': 'Mean over hepatocytes of the volume-weighted total UCB in adjacent sinusoids; x '
                       'FuAlbumin gives the free UCB fed to SBML.',
               'group': 'Hepatocyte',
               'name': 'Serum UCB next to hepatocytes (mean)',
               'unit': 'µM'},
 'PoutmmHg': {'desc': '3.75 mmHg = 500 Pa (Pinto 2024 Table 1).',
              'group': 'Model settings',
              'name': 'Central vein outlet pressure',
              'unit': 'mmHg'},
 'Q_floor_Lps': {'check': True,
                 'desc': 'Minimum segment flow used by the floor; not applied in this version, so 0.',
                 'group': 'Flow & geometry',
                 'name': 'Flow-motion floor flow',
                 'unit': 'L/s'},
 'SBMLLiverVol': {'desc': 'Must match the SBML Liver compartment usage.',
                  'group': 'Model settings',
                  'name': 'SBML hepatocyte volume',
                  'unit': 'L'},
 'SBMLPlasmaVol': {'desc': 'Must match the SBML Plasma compartment usage.',
                   'group': 'Model settings',
                   'name': 'SBML plasma volume per hepatocyte',
                   'unit': 'L'},
 'SIN': {'desc': 'Frozen blood/serum segment of a sinusoid; carries UCB and conjugate.',
         'group': 'Cell type',
         'name': 'Sinusoid serum cell',
         'unit': ''},
 'SINsize': {'desc': 'Sinusoid lumen diameter, 4 px = 8 µm (Fu 2018).',
             'group': 'Model settings',
             'name': 'Sinusoid diameter',
             'unit': 'px'},
 'SinusoidResistanceFactor': {'desc': 'Uniform multiplier on sinusoid hydraulic resistance in the flow '
                                      'solve.',
                              'group': 'Model settings',
                              'name': 'Sinusoid resistance multiplier',
                              'unit': 'ratio'},
 'Sweep0_CBInletFixed': {'desc': 'CBInletFixed used when SweepID = 0.',
                         'group': 'Model settings',
                         'name': 'Sweep 0: fixed portal conjugate',
                         'unit': 'µM'},
 'Sweep0_CBRecirc': {'desc': 'CBRecirculation used when SweepID = 0.',
                     'group': 'Model settings',
                     'name': 'Sweep 0: conjugate recirculation',
                     'unit': '0/1'},
 'Sweep0_FreqSBML': {'desc': 'FreqSBML used when SweepID = 0.',
                     'group': 'Model settings',
                     'name': 'Sweep 0: SBML coupling interval',
                     'unit': 'MCS'},
 'Sweep1_CBInletFixed': {'desc': 'CBInletFixed used when SweepID = 1.',
                         'group': 'Model settings',
                         'name': 'Sweep 1: fixed portal conjugate',
                         'unit': 'µM'},
 'Sweep1_CBRecirc': {'desc': 'CBRecirculation used when SweepID = 1.',
                     'group': 'Model settings',
                     'name': 'Sweep 1: conjugate recirculation',
                     'unit': '0/1'},
 'Sweep1_FreqSBML': {'desc': 'FreqSBML used when SweepID = 1.',
                     'group': 'Model settings',
                     'name': 'Sweep 1: SBML coupling interval',
                     'unit': 'MCS'},
 'Sweep2_CBInletFixed': {'desc': 'CBInletFixed used when SweepID = 2.',
                         'group': 'Model settings',
                         'name': 'Sweep 2: fixed portal conjugate',
                         'unit': 'µM'},
 'Sweep2_CBRecirc': {'desc': 'CBRecirculation used when SweepID = 2.',
                     'group': 'Model settings',
                     'name': 'Sweep 2: conjugate recirculation',
                     'unit': '0/1'},
 'Sweep2_FreqSBML': {'desc': 'FreqSBML used when SweepID = 2.',
                     'group': 'Model settings',
                     'name': 'Sweep 2: SBML coupling interval',
                     'unit': 'MCS'},
 'Sweep3_CBInletFixed': {'desc': 'CBInletFixed used when SweepID = 3.',
                         'group': 'Model settings',
                         'name': 'Sweep 3: fixed portal conjugate',
                         'unit': 'µM'},
 'Sweep3_CBRecirc': {'desc': 'CBRecirculation used when SweepID = 3.',
                     'group': 'Model settings',
                     'name': 'Sweep 3: conjugate recirculation',
                     'unit': '0/1'},
 'Sweep3_FreqSBML': {'desc': 'FreqSBML used when SweepID = 3.',
                     'group': 'Model settings',
                     'name': 'Sweep 3: SBML coupling interval',
                     'unit': 'MCS'},
 'Sweep4_CBInletFixed': {'desc': 'CBInletFixed used when SweepID = 4.',
                         'group': 'Model settings',
                         'name': 'Sweep 4: fixed portal conjugate',
                         'unit': 'µM'},
 'Sweep4_CBRecirc': {'desc': 'CBRecirculation used when SweepID = 4.',
                     'group': 'Model settings',
                     'name': 'Sweep 4: conjugate recirculation',
                     'unit': '0/1'},
 'Sweep4_FreqSBML': {'desc': 'FreqSBML used when SweepID = 4.',
                     'group': 'Model settings',
                     'name': 'Sweep 4: SBML coupling interval',
                     'unit': 'MCS'},
 'Sweep5_CBInletFixed': {'desc': 'CBInletFixed used when SweepID = 5.',
                         'group': 'Model settings',
                         'name': 'Sweep 5: fixed portal conjugate',
                         'unit': 'µM'},
 'Sweep5_CBRecirc': {'desc': 'CBRecirculation used when SweepID = 5.',
                     'group': 'Model settings',
                     'name': 'Sweep 5: conjugate recirculation',
                     'unit': '0/1'},
 'Sweep5_FreqSBML': {'desc': 'FreqSBML used when SweepID = 5.',
                     'group': 'Model settings',
                     'name': 'Sweep 5: SBML coupling interval',
                     'unit': 'MCS'},
 'Sweep6_CBInletFixed': {'desc': 'CBInletFixed used when SweepID = 6.',
                         'group': 'Model settings',
                         'name': 'Sweep 6: fixed portal conjugate',
                         'unit': 'µM'},
 'Sweep6_CBRecirc': {'desc': 'CBRecirculation used when SweepID = 6.',
                     'group': 'Model settings',
                     'name': 'Sweep 6: conjugate recirculation',
                     'unit': '0/1'},
 'Sweep6_FreqSBML': {'desc': 'FreqSBML used when SweepID = 6.',
                     'group': 'Model settings',
                     'name': 'Sweep 6: SBML coupling interval',
                     'unit': 'MCS'},
 'Sweep7_CBInletFixed': {'desc': 'CBInletFixed used when SweepID = 7.',
                         'group': 'Model settings',
                         'name': 'Sweep 7: fixed portal conjugate',
                         'unit': 'µM'},
 'Sweep7_CBRecirc': {'desc': 'CBRecirculation used when SweepID = 7.',
                     'group': 'Model settings',
                     'name': 'Sweep 7: conjugate recirculation',
                     'unit': '0/1'},
 'Sweep7_FreqSBML': {'desc': 'FreqSBML used when SweepID = 7.',
                     'group': 'Model settings',
                     'name': 'Sweep 7: SBML coupling interval',
                     'unit': 'MCS'},
 'SweepID': {'desc': '-1 = off; otherwise selects a SweepN_ scenario.',
             'group': 'Model settings',
             'name': 'Active sweep scenario',
             'unit': ''},
 'TB_pct_change': {'desc': 'Percent change of TB from AtazanavirBaselineTB_uM (atazanavir-off run); '
                           'blank/nan if no baseline set.',
                   'group': 'Atazanavir',
                   'name': 'Change in total bilirubin vs baseline',
                   'unit': '%'},
 'TB_uM': {'desc': 'Systemic plasma UCB plus mean sinusoidal serum CB.',
           'group': 'Serum / plasma',
           'name': 'Total serum bilirubin',
           'unit': 'µM'},
 'TotalBili_uM': {'desc': 'Mean of free UCB + bound UCB (ligandin + membrane) + conjugates.',
                  'group': 'Hepatocyte',
                  'name': 'Total bilirubin in hepatocyte (mean)',
                  'unit': 'µM'},
 'Total_BMG': {'desc': 'BMG_Unbound + BMG_Bound (assignment rule).',
               'group': 'SBML parameter',
               'name': 'Total BMG in hepatocyte',
               'unit': 'µM'},
 'Total_Bilirubin_Liver': {'desc': 'Free + ligandin-bound + membrane UCB (assignment rule).',
                           'group': 'SBML parameter',
                           'name': 'Total UCB in hepatocyte',
                           'unit': 'µM'},
 'Total_MZ_mean_uM': {'desc': 'Mean free + bound UCB + conjugates over mid-zone hepatocytes (0.33-0.67).',
                      'group': 'Zonation',
                      'name': 'Hepatocyte total bilirubin, mid-zone',
                      'unit': 'µM'},
 'Total_PP_mean_uM': {'desc': 'Mean free + bound UCB + conjugates over periportal hepatocytes (zone_frac > '
                              '0.67).',
                      'group': 'Zonation',
                      'name': 'Hepatocyte total bilirubin, periportal',
                      'unit': 'µM'},
 'Total_PV_mean_uM': {'desc': 'Mean free + bound UCB + conjugates over pericentral hepatocytes (zone_frac < '
                              '0.33).',
                      'group': 'Zonation',
                      'name': 'Hepatocyte total bilirubin, pericentral',
                      'unit': 'µM'},
 'Total_Sites_Ligandin': {'desc': '2 x Ligandin (assignment rule).',
                          'group': 'SBML parameter',
                          'name': 'Total ligandin binding sites',
                          'unit': 'µM'},
 'Total_Vmax_Uptake': {'check': True,
                       'desc': 'Unused legacy lumped uptake capacity.',
                       'group': 'SBML parameter',
                       'name': 'Total uptake Vmax (legacy)',
                       'unit': ''},
 'Tracer_Conjugated': {'desc': 'Tracer converted to conjugate in the liver.',
                       'group': 'SBML species',
                       'name': 'Conjugated tracer',
                       'unit': 'µM'},
 'Tracer_Conjugation': {'desc': 'Tracer conjugated in the liver.',
                        'group': 'SBML reaction',
                        'name': 'Tracer conjugation',
                        'unit': 'µM/min'},
 'Tracer_Dist_Backwards': {'desc': 'Tracer return from the extrahepatic pool (k_13).',
                           'group': 'SBML reaction',
                           'name': 'Tracer extrahepatic to plasma',
                           'unit': 'µM/min'},
 'Tracer_Dist_Forward': {'desc': 'Tracer distribution to the extrahepatic pool (k_31).',
                         'group': 'SBML reaction',
                         'name': 'Tracer plasma to extrahepatic',
                         'unit': 'µM/min'},
 'Tracer_Efflux': {'desc': 'Tracer returning from liver to plasma (k_12).',
                   'group': 'SBML reaction',
                   'name': 'Tracer efflux from liver',
                   'unit': 'µM/min'},
 'Tracer_Extrahepatic': {'desc': 'Radiolabelled bilirubin tracer outside liver and plasma.',
                         'group': 'SBML species',
                         'name': 'Tracer in extrahepatic pool',
                         'unit': 'µM'},
 'Tracer_Liver': {'desc': 'Radiolabelled bilirubin tracer in liver (Berk 1969 kinetics module).',
                  'group': 'SBML species',
                  'name': 'Tracer in liver',
                  'unit': 'µM'},
 'Tracer_Plasma': {'desc': 'Radiolabelled bilirubin tracer in plasma.',
                   'group': 'SBML species',
                   'name': 'Tracer in plasma',
                   'unit': 'µM'},
 'Tracer_Uptake': {'desc': 'Berk 1969 tracer moving from plasma to liver.',
                   'group': 'SBML reaction',
                   'name': 'Tracer uptake into liver',
                   'unit': 'µM/min'},
 'UCB_Bile_Secretion': {'desc': 'Saturable passive secretion of free UCB into bile.',
                        'group': 'SBML reaction',
                        'name': 'UCB secretion to bile',
                        'unit': 'µM/min'},
 'UGT1A1FoldPVPP': {'desc': 'UGT1A1 Vmax PV:PP ratio (Liver_Zona QTAP 2.3-3.2x; Ghosh 2026).',
                    'group': 'Model settings',
                    'name': 'UGT1A1 pericentral/periportal fold',
                    'unit': 'ratio'},
 'VmaxConjugation': {'desc': 'Copy of SBML Vmax_Conjugation used by the warm-start solve.',
                     'group': 'Model settings',
                     'name': 'UGT1A1 step 1 Vmax (mirror)',
                     'unit': 'µM/min'},
 'VmaxUGTstep2': {'desc': 'Vmax for BMG to BDG.',
                  'group': 'Model settings',
                  'name': 'UGT1A1 step 2 Vmax',
                  'unit': 'µM/min'},
 'Vmax_Bile_UCB': {'desc': 'Maximal rate of passive UCB secretion into bile.',
                   'group': 'SBML parameter',
                   'name': 'UCB canalicular secretion Vmax',
                   'unit': 'µM/min'},
 'Vmax_Conjugation': {'desc': 'Maximal UGT1A1 rate for UCB to BMG; scaled by zonation and genotype.',
                      'group': 'SBML parameter',
                      'name': 'UGT1A1 step 1 Vmax (UCB to BMG)',
                      'unit': 'µM/min'},
 'Vmax_Efflux_OATP': {'check': True,
                      'desc': 'Reverse OATP efflux capacity; not used by current reactions.',
                      'group': 'SBML parameter',
                      'name': 'OATP efflux Vmax (legacy)',
                      'unit': 'µM/min'},
 'Vmax_MRP2': {'desc': 'Maximal MRP2 BDG secretion into bile; scaled by zonation.',
               'group': 'SBML parameter',
               'name': 'MRP2 Vmax for BDG',
               'unit': 'µM/min'},
 'Vmax_MRP2_BMG': {'desc': 'Maximal MRP2 BMG secretion rate (1.508 x BDG Vmax).',
                   'group': 'SBML parameter',
                   'name': 'MRP2 Vmax for BMG',
                   'unit': 'µM/min'},
 'Vmax_MRP3': {'desc': 'Maximal MRP3 sinusoidal efflux of BMG; scaled by zonation.',
               'group': 'SBML parameter',
               'name': 'MRP3 Vmax for BMG',
               'unit': 'µM/min'},
 'Vmax_MRP3_BDG': {'desc': 'Maximal MRP3 sinusoidal efflux of BDG.',
                   'group': 'SBML parameter',
                   'name': 'MRP3 Vmax for BDG',
                   'unit': 'µM/min'},
 'Vmax_Reuptake_BDG': {'desc': 'Maximal OATP-mediated BDG reuptake from plasma.',
                       'group': 'SBML parameter',
                       'name': 'BDG reuptake Vmax',
                       'unit': 'µM/min'},
 'Vmax_Reuptake_BMG': {'desc': 'Maximal OATP-mediated BMG reuptake from plasma.',
                       'group': 'SBML parameter',
                       'name': 'BMG reuptake Vmax',
                       'unit': 'µM/min'},
 'Vmax_UGT_step2': {'desc': 'Maximal BMG to BDG glucuronidation; scaled with step 1 by zonation and '
                            'genotype.',
                    'group': 'SBML parameter',
                    'name': 'UGT1A1 step 2 Vmax (BMG to BDG)',
                    'unit': 'µM/min'},
 'Vmax_Uptake_1B1': {'desc': 'Maximal OATP1B1 UCB uptake rate; scaled by zonation.',
                     'group': 'SBML parameter',
                     'name': 'OATP1B1 Vmax',
                     'unit': 'µM/min'},
 'Vmax_Uptake_1B3': {'desc': 'Maximal OATP1B3 UCB uptake rate; scaled by zonation.',
                     'group': 'SBML parameter',
                     'name': 'OATP1B3 Vmax',
                     'unit': 'µM/min'},
 'WALL': {'desc': 'Frozen outer ring beyond the portal triads.',
          'group': 'Cell type',
          'name': 'Lobule boundary wall',
          'unit': ''},
 'WallThickness': {'desc': 'Width of the WALL ring beyond the portal triads.',
                   'group': 'Model settings',
                   'name': 'Outer wall thickness',
                   'unit': 'px'},
 'WarmStartBracket': {'desc': 'Multiplies the warm-start initial condition (repeat at 0.7 and 1.3 to '
                              'bracket).',
                      'group': 'Model settings',
                      'name': 'Warm start bracket multiplier',
                      'unit': 'ratio'},
 'WarmStartCN1_uM': {'desc': 'Plasma UCB initial condition used only for CN-I.',
                     'group': 'Model settings',
                     'name': 'Crigler-Najjar I initial plasma UCB',
                     'unit': 'µM'},
 'WarmStartEnabled': {'desc': '1 = start plasma and hepatocyte pools near the expected steady state.',
                      'group': 'Model settings',
                      'name': 'Warm start on',
                      'unit': '0/1'},
 'WarmStartFactor': {'desc': 'Manual override for the plasma initial-condition multiplier; 0 = automatic.',
                     'group': 'Model settings',
                     'name': 'Warm start override multiplier',
                     'unit': 'ratio'},
 'ZonationEnabled': {'desc': '1 = apply per-cell zonal Vmax gradients.',
                     'group': 'Model settings',
                     'name': 'Zonation on',
                     'unit': '0/1'},
 '_cb_acc_b': {'desc': 'Internal per-MCS accumulator of plasma_BMG used to form the interval mean; reset '
                       'each coupling.',
               'group': 'Mass balance & checks',
               'name': 'Serum BMG running sum',
               'unit': 'µM'},
 '_cb_acc_d': {'desc': 'Internal per-MCS accumulator of plasma_BDG used to form the interval mean; reset '
                       'each coupling.',
               'group': 'Mass balance & checks',
               'name': 'Serum BDG running sum',
               'unit': 'µM'},
 'advect_bmg_resid_umol': {'desc': 'Cumulative |(BMG + BDG) - total conjugate| after advection; should be '
                                   '~0.',
                           'group': 'Mass balance & checks',
                           'name': 'Advection BMG/BDG split residual',
                           'unit': 'µmol'},
 'advect_cb_leak_pct': {'desc': 'Cumulative conjugate imbalance across the advection step / deposited x 100.',
                        'group': 'Mass balance & checks',
                        'name': 'Advection conjugate leak',
                        'unit': '%'},
 'bilc_inflow_uM': {'desc': 'Conjugate concentration entering at portal inlets (systemic CB pool or fixed '
                            'value).',
                    'group': 'Serum / plasma',
                    'name': 'Portal inlet conjugated bilirubin',
                    'unit': 'µM'},
 'bile_bdg_bmg_ratio': {'desc': 'MRP2 BDG / BMG secretion rate at the last step; -1 if BMG ~0.',
                        'group': 'Bile',
                        'name': 'Bile BDG to BMG ratio',
                        'unit': 'ratio'},
 'bile_mgday_wl': {'desc': 'Run-average MRP2 conjugate secretion per active hepatocyte x 1.5e11 hepatocytes.',
                   'group': 'Bile',
                   'name': 'Conjugate bile output, whole liver',
                   'unit': 'mg/day'},
 'bile_micelle_sat_pct': {'desc': 'Mean free UCB / (Km_Bile_UCB + free UCB) x 100; how close UCB secretion '
                                  'is to its Vmax.',
                          'group': 'Bile',
                          'name': 'Canalicular UCB secretion saturation',
                          'unit': '%'},
 'bile_total_pigment_uM': {'desc': 'Run-average UCB + conjugate bile output divided by assumed bile flow '
                                   '(0.6 L/day).',
                           'group': 'Bile',
                           'name': 'Total bilirubin pigment in bile',
                           'unit': 'µM'},
 'bile_volume_implied_mLday': {'check': True,
                               'desc': 'Pigment output / pigment concentration; by construction equals the '
                                       'assumed bile flow (600 mL/day).',
                               'group': 'Bile',
                               'name': 'Implied bile volume',
                               'unit': 'mL/day'},
 'bilirubin': {'desc': 'Total (albumin-bound + free) UCB in a sinusoid cell; set to 0 and unused on '
                       'hepatocytes.',
               'group': 'Serum / plasma',
               'name': 'Serum unconjugated bilirubin',
               'unit': 'µM'},
 'bin': {'desc': 'Ring number, 0 = central vein to N-1 = portal edge.',
         'group': 'Zonation',
         'name': 'Radial ring index',
         'unit': 'count'},
 'blb_rate_x_brp': {'desc': 'Rate of change of mean bound UCB divided by production rate; near 0 means '
                            'steady state.',
                    'group': 'Mass balance & checks',
                    'name': 'Bound UCB drift relative to production',
                    'unit': 'ratio'},
 'blu_per_plasma': {'desc': 'Mean hepatocyte free UCB / systemic plasma UCB; calibration constant ~8.7e-4.',
                    'group': 'Hepatocyte',
                    'name': 'Free cell UCB to plasma UCB ratio',
                    'unit': 'ratio'},
 'bmg_branch_efflux_frac': {'desc': 'v_MRP2_BMG / (v_MRP2_BMG + v_UGT2); expected to rise as UGT1A1 activity '
                                    'falls.',
                            'group': 'Transport & reaction rates',
                            'name': 'Fraction of BMG secreted vs conjugated',
                            'unit': 'fraction'},
 'bmg_frac_inst_pct': {'desc': 'Instantaneous MRP2 BMG / (BMG + BDG) bile flux at the last coupling step x '
                               '100.',
                       'group': 'Bile',
                       'name': 'BMG share of biliary conjugate (current)',
                       'unit': '%'},
 'bmg_frac_of_conj_pct': {'desc': 'Cumulative MRP2 BMG / (BMG + BDG) secreted to bile x 100.',
                          'group': 'Bile',
                          'name': 'BMG share of biliary conjugate (cumulative)',
                          'unit': '%'},
 'cb_balance_pct': {'desc': '(deposited + portal in - out - displaced - in serum - washout - reuptake) / '
                            'deposited x 100; ~0 is good.',
                    'group': 'Mass balance & checks',
                    'name': 'Serum conjugate mass balance error',
                    'unit': '%'},
 'cb_deposited_umol': {'desc': 'MRP3 conjugate placed into sinusoid cells since start.',
                       'group': 'Mass balance & checks',
                       'name': 'Cumulative conjugate deposited in serum',
                       'unit': 'µmol'},
 'cb_fixed_point_est_uM': {'desc': 'Projected serum conjugate where net MRP3 export equals reuptake; -1 if '
                                   'not computable.',
                           'group': 'Serum / plasma',
                           'name': 'Estimated steady-state serum CB',
                           'unit': 'µM'},
 'cb_flow_umol': {'desc': 'Conjugate mass in sinusoid cells on flowing segments.',
                  'group': 'Serum / plasma',
                  'name': 'Conjugate in perfused sinusoids',
                  'unit': 'µmol'},
 'cb_inlet_displaced_mgday': {'desc': 'Upstream conjugate displaced out of the domain by the portal inlet '
                                      'boundary (recent rate).',
                              'group': 'Mass balance & checks',
                              'name': 'Conjugate displaced at portal inlets',
                              'unit': 'mg/day'},
 'cb_inlet_uM': {'desc': 'CBInletFixed: CB concentration held constant at portal inlets; 0 = systemic loop '
                         'decides.',
                 'group': 'Serum / plasma',
                 'name': 'Fixed portal conjugated bilirubin',
                 'unit': 'µM'},
 'cb_interface_resid_mgday': {'desc': '(returned BMG + BDG - unmet reuptake) as recent mg/day; should be ~0.',
                              'group': 'Mass balance & checks',
                              'name': 'Reuptake return interface residual',
                              'unit': 'mg/day'},
 'cb_out_check_umol': {'desc': 'Total mass out - UCB out - conjugate out; should be 0.',
                       'group': 'Mass balance & checks',
                       'name': 'Outflow species bookkeeping check',
                       'unit': 'µmol'},
 'cb_outlet_umol': {'desc': 'Conjugate carried out at central vein and terminal/portal nodes since start.',
                    'group': 'Mass balance & checks',
                    'name': 'Cumulative conjugate leaving lobule',
                    'unit': 'µmol'},
 'cb_placed_ratio': {'desc': 'Mass actually added to sinusoid cells / MRP3 mass booked; 1.0 means deposition '
                             'is exact.',
                     'group': 'Mass balance & checks',
                     'name': 'Conjugate placed vs deposited',
                     'unit': 'ratio'},
 'cb_portal_backflow_mgday': {'desc': 'Conjugate arriving back at portal nodes and exported (recent rate).',
                              'group': 'Mass balance & checks',
                              'name': 'Conjugate reaching portal nodes from inside',
                              'unit': 'mg/day'},
 'cb_recirc': {'desc': '1 = conjugated bilirubin leaving the lobule returns via a systemic plasma pool.',
               'group': 'Serum / plasma',
               'name': 'Conjugate recirculation on',
               'unit': '0/1'},
 'cb_return_failed_pct': {'desc': 'Share of the return that could not be removed because the hepatocyte pool '
                                  'was too small.',
                          'group': 'Mass balance & checks',
                          'name': 'Failed conjugate return',
                          'unit': '%'},
 'cb_reup_recon_pct': {'desc': 'Cumulative signed reuptake shortfall (SBML demand - realized) / deposited '
                               'conjugate x 100.',
                       'group': 'Mass balance & checks',
                       'name': 'Unmet reuptake as % of deposit',
                       'unit': '%'},
 'cb_reuptake_pct': {'desc': 'Conjugate recaptured by OATP reuptake / conjugate deposited by MRP3, since the '
                             'last diag row.',
                     'group': 'Transport & reaction rates',
                     'name': 'Conjugate reuptake as % of deposit',
                     'unit': '%'},
 'cb_sawtooth_ratio': {'desc': 'Interval-mean / instantaneous serum conjugate at coupling; 1 = coupling step '
                               'short enough.',
                       'group': 'Mass balance & checks',
                       'name': 'Serum CB interval-mean vs instant',
                       'unit': 'ratio'},
 'cb_serum_residence_s': {'desc': 'Conjugate in serum / removal rate (outlet + reuptake + displacement); -1 '
                                  'if no removal.',
                          'group': 'Serum / plasma',
                          'name': 'Serum conjugate residence time',
                          'unit': 's'},
 'cb_serum_umol': {'desc': 'Sum of CB concentration x volume over all sinusoid cells.',
                   'group': 'Mass balance & checks',
                   'name': 'Conjugate currently in serum',
                   'unit': 'µmol'},
 'cb_stag_umol': {'desc': 'Conjugate mass in sinusoid cells with no meaningful flow.',
                  'group': 'Serum / plasma',
                  'name': 'Conjugate in non-perfused sinusoids',
                  'unit': 'µmol'},
 'cb_washout_umol': {'check': True,
                     'desc': 'Legacy term; no code path increments it in this version, so it stays 0.',
                     'group': 'Mass balance & checks',
                     'name': 'Cumulative portal conjugate washout',
                     'unit': 'µmol'},
 'cell_bmg_free_pct': {'desc': 'Free BMG / (free BMG + free BDG) x 100.',
                       'group': 'Hepatocyte',
                       'name': 'BMG share of free hepatocyte conjugate',
                       'unit': '%'},
 'cell_bmg_pct': {'desc': '(free + bound BMG) / total intracellular conjugate x 100.',
                  'group': 'Hepatocyte',
                  'name': 'BMG share of hepatocyte conjugate',
                  'unit': '%'},
 'cell_id': {'desc': 'CompuCell3D cell identifier.',
             'group': 'Time & bookkeeping',
             'name': 'Cell ID',
             'unit': ''},
 'chk_bile_ratio': {'desc': 'Recent bile mg/day / run-average bile mg/day; 1 when both bases agree.',
                    'group': 'Mass balance & checks',
                    'name': 'Bile output check ratio',
                    'unit': 'ratio'},
 'chk_mrp3_ratio': {'desc': 'Recent MRP3 mg/day / run-average MRP3 mg/day; 1 when both bases agree.',
                    'group': 'Mass balance & checks',
                    'name': 'MRP3 output check ratio',
                    'unit': 'ratio'},
 'clearance_frac': {'desc': 'Whole-liver-scaled UCB uptake rate since last row / bilirubin production rate; '
                            '1 at steady state.',
                    'group': 'Mass balance & checks',
                    'name': 'Hepatic UCB clearance vs production',
                    'unit': 'fraction'},
 'conj_bili': {'desc': 'Total BMG + BDG in a sinusoid cell (kept equal to plasma_BMG + plasma_BDG).',
               'group': 'Serum / plasma',
               'name': 'Serum conjugated bilirubin',
               'unit': 'µM'},
 'conj_bilirubin': {'check': True,
                    'desc': 'Legacy key set to 0 on hepatocytes at construction and never updated.',
                    'group': 'Hepatocyte',
                    'name': 'Hepatocyte conjugate placeholder',
                    'unit': 'µM'},
 'conjugation_frac': {'desc': 'Whole-liver-scaled UGT1A1 step 1 rate since last row / bilirubin production '
                              'rate.',
                      'group': 'Mass balance & checks',
                      'name': 'UGT1A1 conjugation vs production',
                      'unit': 'fraction'},
 'conjugation_frac_export': {'desc': '(bile + MRP3 - reuptake) rate since last row, whole-liver, / '
                                     'production; legacy twin of conjugation_frac.',
                             'group': 'Mass balance & checks',
                             'name': 'Conjugation vs production (export-based)',
                             'unit': 'fraction'},
 'contact_area': {'desc': 'Shared boundary with adjacent sinusoid cells (written as contact_area_px).',
                  'group': 'Hepatocyte',
                  'name': 'Sinusoid contact area',
                  'unit': 'px'},
 'contact_area_px': {'desc': 'Shared boundary with adjacent sinusoid cells (lattice faces).',
                     'group': 'Hepatocyte',
                     'name': 'Sinusoid contact area',
                     'unit': 'px'},
 'contact_vol': {'desc': 'Summed lumen volume of touching sinusoid cells (written as contact_vol_L).',
                 'group': 'Hepatocyte',
                 'name': 'Volume of adjacent sinusoids',
                 'unit': 'L'},
 'contact_vol_L': {'desc': 'Summed lumen volume of sinusoid cells touching this hepatocyte.',
                   'group': 'Hepatocyte',
                   'name': 'Volume of adjacent sinusoids',
                   'unit': 'L'},
 'cumUCB_MZ': {'check': True,
               'desc': 'Despite the name: sum of BLC concentrations over mid-zone hepatocytes, not '
                       'cumulative UCB.',
               'group': 'Zonation',
               'name': 'Summed hepatocyte conjugate, mid-zone',
               'unit': 'µM'},
 'cumUCB_PP': {'check': True,
               'desc': 'Despite the name: sum of BLC concentrations over periportal hepatocytes, not '
                       'cumulative UCB.',
               'group': 'Zonation',
               'name': 'Summed hepatocyte conjugate, periportal',
               'unit': 'µM'},
 'cumUCB_PV': {'check': True,
               'desc': 'Despite the name: sum of BLC concentrations over pericentral hepatocytes, not '
                       'cumulative UCB.',
               'group': 'Zonation',
               'name': 'Summed hepatocyte conjugate, pericentral',
               'unit': 'µM'},
 'cum_bile_umol': {'desc': 'Lobule total BMG + BDG exported by MRP2 since transport began.',
                   'group': 'Bile',
                   'name': 'Cumulative conjugate secreted to bile',
                   'unit': 'µmol'},
 'cum_cb_portal_in_umol': {'desc': 'Systemic conjugate added at portal inlet cells since start.',
                           'group': 'Mass balance & checks',
                           'name': 'Cumulative portal conjugate input',
                           'unit': 'µmol'},
 'cum_mrp3_umol': {'desc': 'Lobule total conjugate pumped back to sinusoids by MRP3 since transport began.',
                   'group': 'Transport & reaction rates',
                   'name': 'Cumulative MRP3 efflux to blood',
                   'unit': 'µmol'},
 'cum_ucb_bile_umol': {'desc': 'Lobule total unconjugated bilirubin passed into bile (UCB_Bile_Secretion).',
                       'group': 'Bile',
                       'name': 'Cumulative UCB secreted to bile',
                       'unit': 'µmol'},
 'dc_over_own_v': {'check': True,
                   'desc': 'mrp3_dc_in / own_v_at_dep; diagnostic for small-volume hot spots.',
                   'group': 'Mass balance & checks',
                   'name': 'MRP3 concentration added per volume',
                   'unit': 'µM/L'},
 'diffuse_imbal_umol': {'desc': 'Cumulative mass created/lost by non-negativity floors in sinusoid '
                                'dispersion; should be ~0.',
                        'group': 'Mass balance & checks',
                        'name': 'Dispersion conjugate residual',
                        'unit': 'µmol'},
 'dist_from_CV_px': {'desc': 'Distance of the segment midpoint from the central vein.',
                     'group': 'Flow & geometry',
                     'name': 'Segment midpoint distance from central vein',
                     'unit': 'px'},
 'dnet_dcb_mgday_per_uM': {'desc': 'Derivative of whole-liver conjugate reuptake with respect to serum CB.',
                           'group': 'Mass balance & checks',
                           'name': 'Reuptake sensitivity to serum CB',
                           'unit': 'mg/day/µM'},
 'donor_totvol': {'check': True,
                  'desc': 'Summed sinusoid contact volume of the donating hepatocytes (cumulative audit).',
                  'group': 'Mass balance & checks',
                  'name': 'Donor contact volume sum',
                  'unit': 'L'},
 'dt_coupling_s': {'desc': 'Coupling interval in seconds (freq_sbml x 1 s per MCS).',
                   'group': 'Time & bookkeeping',
                   'name': 'SBML coupling time step',
                   'unit': 's'},
 'dt_over_residence': {'desc': 'SBML coupling step / cb_serum_residence_s; should be well below 1.',
                       'group': 'Mass balance & checks',
                       'name': 'Coupling step vs conjugate residence',
                       'unit': 'ratio'},
 'extraction_rate_mass_pct': {'desc': 'Cumulative hepatic UCB uptake / cumulative UCB entering at portal '
                                      'inlets x 100.',
                              'group': 'Transport & reaction rates',
                              'name': 'Single-pass UCB extraction (mass)',
                              'unit': '%'},
 'extraction_rate_pct': {'desc': '(mean portal inlet serum UCB - mean central outlet UCB) / inlet x 100.',
                         'group': 'Transport & reaction rates',
                         'name': 'Single-pass UCB extraction (concentration)',
                         'unit': '%'},
 'flow_inward': {'desc': '1 if the end node is closer to the central vein than the start node.',
                 'group': 'Flow & geometry',
                 'name': 'Segment points toward central vein',
                 'unit': '0/1'},
 'flow_motion_duty': {'desc': 'FlowMotionDuty setting echoed into the output.',
                      'group': 'Flow & geometry',
                      'name': 'Flow-motion duty weight',
                      'unit': 'fraction'},
 'flow_pL_per_s': {'desc': 'Absolute volumetric flow from the Kirchhoff network solve.',
                   'group': 'Flow & geometry',
                   'name': 'Segment blood flow',
                   'unit': 'pL/s'},
 'fracBlockSeg': {'desc': 'Conveyor block size as a fraction of the shortest segment.',
                  'group': 'Model settings',
                  'name': 'Conveyor block size',
                  'unit': 'fraction'},
 'freq_sbml': {'desc': 'Number of MCS between hepatocyte SBML updates (FreqSBML).',
               'group': 'Time & bookkeeping',
               'name': 'SBML coupling interval',
               'unit': 'MCS'},
 'fu_Albumin': {'desc': 'Set to 1 because CC3D already applies the albumin free fraction before injecting '
                        'plasma UCB.',
                'group': 'SBML parameter',
                'name': 'Free fraction multiplier in SBML',
                'unit': 'fraction'},
 'fu_BMG': {'desc': 'BMG_Unbound / (BMG_Unbound + BMG_Bound) (assignment rule).',
            'group': 'SBML parameter',
            'name': 'Free fraction of hepatocyte BMG',
            'unit': 'fraction'},
 'fu_Ligandin': {'desc': 'Free UCB / total hepatocyte UCB (assignment rule).',
                 'group': 'SBML parameter',
                 'name': 'Free fraction of hepatocyte UCB',
                 'unit': 'fraction'},
 'hasCbbList': {'desc': 'List of conveyor-belt advection block indices assigned to this sinusoid cell.',
                'group': 'Flow & geometry',
                'name': 'Conveyor block slots',
                'unit': ''},
 'has_segID': {'desc': '1 if the cell carries a segID in its dictionary.',
               'group': 'Flow & geometry',
               'name': 'Has segment tag',
               'unit': '0/1'},
 'hep_BLB_uM': {'desc': 'Mean ligandin + membrane-bound UCB over hepatocytes in this ring.',
                'group': 'Zonation',
                'name': 'Ring mean hepatocyte bound UCB',
                'unit': 'µM'},
 'hep_BLC_uM': {'desc': 'Mean conjugated bilirubin over hepatocytes in this ring.',
                'group': 'Zonation',
                'name': 'Ring mean hepatocyte conjugate',
                'unit': 'µM'},
 'hep_BLU_uM': {'desc': 'Mean free UCB over hepatocytes in this ring.',
                'group': 'Zonation',
                'name': 'Ring mean hepatocyte free UCB',
                'unit': 'µM'},
 'hep_cb_balance_pct': {'desc': '(conjugate in - out - change in store) / in x 100 for the intracellular '
                                'conjugate pool.',
                        'group': 'Mass balance & checks',
                        'name': 'Hepatocyte conjugate mass balance error',
                        'unit': '%'},
 'hep_cb_store_umol': {'desc': 'Sum of free + bound BMG and BDG over all hepatocytes.',
                       'group': 'Hepatocyte',
                       'name': 'Conjugate stored in hepatocytes',
                       'unit': 'µmol'},
 'hep_ligandin_uM': {'desc': 'Mean UCB bound to ligandin only (SBML Bilirubin_Liver_Bound).',
                     'group': 'Hepatocyte',
                     'name': 'Ligandin-bound UCB in hepatocyte',
                     'unit': 'µM'},
 'hep_membrane_uM': {'desc': 'Mean UCB partitioned into intracellular membranes (SBML '
                             'Bilirubin_Liver_Membrane).',
                     'group': 'Hepatocyte',
                     'name': 'Membrane-bound UCB in hepatocyte',
                     'unit': 'µM'},
 'hep_plasma_free_uM': {'desc': 'Mean adjacent total serum UCB (Plasma_free_uM) over hepatocytes in the '
                                'ring.',
                        'group': 'Zonation',
                        'name': 'Ring mean serum UCB next to hepatocytes',
                        'unit': 'µM'},
 'hep_total_uM': {'desc': 'Sum of the ring means of free UCB, bound UCB and conjugate.',
                  'group': 'Zonation',
                  'name': 'Ring mean hepatocyte total bilirubin',
                  'unit': 'µM'},
 'hepatic_uptake_umol': {'desc': 'UCB removed from sinusoid serum by the hepatocyte uptake sink since start.',
                         'group': 'Transport & reaction rates',
                         'name': 'Cumulative hepatic UCB uptake',
                         'unit': 'µmol'},
 'idx_in_seg': {'desc': 'Index of the cell along its segment in the flow direction (0 = upstream).',
                'group': 'Flow & geometry',
                'name': 'Position in segment',
                'unit': 'count'},
 'inh_1B1': {'desc': '1 + free atazanavir / Ki; factor by which the OATP1B1 Km is raised.',
             'group': 'Atazanavir',
             'name': 'OATP1B1 inhibition factor',
             'unit': 'ratio'},
 'inh_1B3': {'desc': '1 + free atazanavir / Ki; factor by which the OATP1B3 Km is raised.',
             'group': 'Atazanavir',
             'name': 'OATP1B3 inhibition factor',
             'unit': 'ratio'},
 'inh_UGT': {'desc': '1 + free atazanavir / Ki; factor by which the UGT1A1 Km is raised.',
             'group': 'Atazanavir',
             'name': 'UGT1A1 inhibition factor',
             'unit': 'ratio'},
 'is_flowing': {'desc': '1 if segment flow is above the advection threshold (5e-13 L/s).',
                'group': 'Flow & geometry',
                'name': 'On a flowing segment',
                'unit': '0/1'},
 'is_inlet_cell': {'desc': '1 if the cell is in the outer ring clamped to portal UCB.',
                   'group': 'Flow & geometry',
                   'name': 'Portal inlet ring cell',
                   'unit': '0/1'},
 'is_orphan': {'desc': '1 if the cell is not on any vessel segment.',
               'group': 'Flow & geometry',
               'name': 'Orphan sinusoid cell',
               'unit': '0/1'},
 'is_seg_end': {'desc': '1 if the cell is the first or last cell on its segment.',
                'group': 'Flow & geometry',
                'name': 'Segment end cell',
                'unit': '0/1'},
 'is_sin_fed': {'desc': '1 if the cell lies on a flowing, inlet-reachable segment.',
                'group': 'Flow & geometry',
                'name': 'Fed by flowing portal path',
                'unit': '0/1'},
 'k': {'check': True,
       'desc': 'Local parameter of Extrahepatic_Backward; value 0, so that reaction is inactive.',
       'group': 'SBML parameter',
       'name': 'Extrahepatic return rate (local)',
       'unit': '1/min'},
 'k_02': {'desc': 'Berk 1969 irreversible removal from liver; not used by current reactions.',
          'group': 'SBML parameter',
          'name': 'Liver elimination rate constant',
          'unit': '1/min'},
 'k_12': {'desc': 'Berk 1969 transfer rate from liver back to plasma (tracer efflux).',
          'group': 'SBML parameter',
          'name': 'Liver to plasma rate constant',
          'unit': '1/min'},
 'k_13': {'desc': 'Berk 1969 transfer rate from the extrahepatic pool back to plasma (tracer).',
          'group': 'SBML parameter',
          'name': 'Extrahepatic to plasma rate constant',
          'unit': '1/min'},
 'k_21': {'desc': 'Berk 1969 transfer rate from plasma to liver; not used by current reactions.',
          'group': 'SBML parameter',
          'name': 'Plasma to liver rate constant',
          'unit': '1/min'},
 'k_31': {'desc': 'Berk 1969 transfer rate from plasma to the extrahepatic pool.',
          'group': 'SBML parameter',
          'name': 'Plasma to extrahepatic rate constant',
          'unit': '1/min'},
 'k_Tracer_Conjugation': {'desc': 'Effective tracer conjugation from UGT1A1 Vmax/Km and free fraction '
                                  '(assignment rule).',
                          'group': 'SBML parameter',
                          'name': 'Tracer conjugation rate constant',
                          'unit': '1/min'},
 'k_Tracer_Uptake': {'desc': 'Effective tracer uptake from OATP Vmax/Km at current plasma UCB (assignment '
                             'rule).',
                     'group': 'SBML parameter',
                     'name': 'Tracer uptake rate constant',
                     'unit': '1/min'},
 'koff_BDG': {'desc': 'BDG release from ligandin; Kd 10 µM.',
              'group': 'SBML parameter',
              'name': 'BDG ligandin unbinding rate',
              'unit': '1/min'},
 'koff_BMG': {'desc': 'BMG release from ligandin; Kd 3 µM.',
              'group': 'SBML parameter',
              'name': 'BMG ligandin unbinding rate',
              'unit': '1/min'},
 'koff_Ligandin': {'desc': 'UCB release from ligandin; Kd = koff/kon = 2 µM.',
                   'group': 'SBML parameter',
                   'name': 'Ligandin unbinding rate',
                   'unit': '1/min'},
 'koff_Membrane': {'desc': 'Rate constant for UCB release from the membrane pool.',
                   'group': 'SBML parameter',
                   'name': 'Membrane partition off-rate',
                   'unit': '1/min'},
 'kon_BDG': {'desc': 'BDG binding to free ligandin sites.',
             'group': 'SBML parameter',
             'name': 'BDG ligandin binding rate',
             'unit': '1/(µM·min)'},
 'kon_BMG': {'desc': 'BMG binding to free ligandin sites.',
             'group': 'SBML parameter',
             'name': 'BMG ligandin binding rate',
             'unit': '1/(µM·min)'},
 'kon_Ligandin': {'desc': 'UCB binding to free ligandin sites.',
                  'group': 'SBML parameter',
                  'name': 'Ligandin binding rate',
                  'unit': '1/(µM·min)'},
 'kon_Membrane': {'check': True,
                  'desc': 'Rate constant for free UCB moving into the membrane pool (value 3967).',
                  'group': 'SBML parameter',
                  'name': 'Membrane partition on-rate',
                  'unit': '1/min'},
 'length_px': {'desc': 'Straight-line length between the two nodes.',
               'group': 'Flow & geometry',
               'name': 'Segment length',
               'unit': 'px'},
 'length_um': {'desc': 'Segment length x 2 µm per px.',
               'group': 'Flow & geometry',
               'name': 'Segment length',
               'unit': 'µm'},
 'lig_sites_check': {'desc': '(free sites + bound UCB + bound BMG + bound BDG) / total sites; should be 1.0.',
                     'group': 'Mass balance & checks',
                     'name': 'Ligandin site conservation check',
                     'unit': 'ratio'},
 'ligandin_bound_pct': {'desc': 'Bound (ligandin + membrane) / (free + bound) UCB x 100 (Wolkoff 93-97%).',
                        'group': 'Hepatocyte',
                        'name': 'Bound share of hepatocyte UCB',
                        'unit': '%'},
 'ligandin_kd_effective_uM': {'desc': 'koff_Ligandin / kon_Ligandin read from a live hepatocyte; should '
                                      'equal 2.0.',
                              'group': 'Mass balance & checks',
                              'name': 'Effective ligandin Kd',
                              'unit': 'µM'},
 'ligandin_only_bound_pct': {'desc': 'Ligandin-bound / (free + ligandin-bound) UCB x 100, excluding membrane '
                                     'pool.',
                             'group': 'Hepatocyte',
                             'name': 'Ligandin-bound share of UCB',
                             'unit': '%'},
 'liver_plasma_ratio': {'desc': '(mean free + bound UCB in hepatocytes) / plasma UCB (Berk 1969 ~3.5).',
                        'group': 'Hepatocyte',
                        'name': 'Liver to plasma UCB ratio',
                        'unit': 'ratio'},
 'max_pair_w': {'desc': 'Largest flow-motion weight among its dispersion pairs; -1 if none.',
                'group': 'Flow & geometry',
                'name': 'Maximum dispersion pair weight',
                'unit': 'fraction'},
 'mcs2sec': {'desc': '1 MCS = 1 s.',
             'group': 'Model settings',
             'name': 'Seconds per Monte Carlo step',
             'unit': 's/MCS'},
 'mean_pair_w': {'desc': 'Mean flow-motion weight of its dispersion pairs; -1 if none.',
                 'group': 'Flow & geometry',
                 'name': 'Mean dispersion pair weight',
                 'unit': 'fraction'},
 'mean_vel_um_s': {'desc': 'Mean absolute segment velocity for segments in this ring.',
                   'group': 'Flow & geometry',
                   'name': 'Ring mean blood velocity',
                   'unit': 'µm/s'},
 'mrp2_MZ_umol': {'desc': 'Mean BMG + BDG secreted to bile per mid-zone hepatocyte over the last SBML step.',
                  'group': 'Zonation',
                  'name': 'MRP2 bile export per hepatocyte, mid-zone',
                  'unit': 'µmol'},
 'mrp2_PP_umol': {'desc': 'Mean BMG + BDG secreted to bile per periportal hepatocyte over the last SBML '
                          'step.',
                  'group': 'Zonation',
                  'name': 'MRP2 bile export per hepatocyte, periportal',
                  'unit': 'µmol'},
 'mrp2_PV_umol': {'desc': 'Mean BMG + BDG secreted to bile per pericentral hepatocyte over the last SBML '
                          'step.',
                  'group': 'Zonation',
                  'name': 'MRP2 bile export per hepatocyte, pericentral',
                  'unit': 'µmol'},
 'mrp2_umol': {'desc': 'BMG + BDG secreted to bile by this hepatocyte in the last SBML step.',
               'group': 'Transport & reaction rates',
               'name': 'MRP2 bile export per step',
               'unit': 'µmol'},
 'mrp3_MZ_umol': {'desc': 'Mean conjugate effluxed to sinusoid per mid-zone hepatocyte over the last SBML '
                          'step.',
                  'group': 'Zonation',
                  'name': 'MRP3 efflux to blood per hepatocyte, mid-zone',
                  'unit': 'µmol'},
 'mrp3_PP_umol': {'desc': 'Mean conjugate effluxed to sinusoid per periportal hepatocyte over the last SBML '
                          'step.',
                  'group': 'Zonation',
                  'name': 'MRP3 efflux to blood per hepatocyte, periportal',
                  'unit': 'µmol'},
 'mrp3_PV_umol': {'desc': 'Mean conjugate effluxed to sinusoid per pericentral hepatocyte over the last SBML '
                          'step.',
                  'group': 'Zonation',
                  'name': 'MRP3 efflux to blood per hepatocyte, pericentral',
                  'unit': 'µmol'},
 'mrp3_bdg_gross': {'desc': 'Sum over hepatocytes of the MRP3 BDG efflux rate at the last step.',
                    'group': 'Transport & reaction rates',
                    'name': 'MRP3 BDG efflux (population)',
                    'unit': 'µM/min'},
 'mrp3_bmg_gross': {'desc': 'Sum over hepatocytes of the MRP3 BMG efflux rate at the last step.',
                    'group': 'Transport & reaction rates',
                    'name': 'MRP3 BMG efflux (population)',
                    'unit': 'µM/min'},
 'mrp3_dc_in': {'check': True,
                'desc': 'Summed concentration increments from MRP3 deposits into this cell (cumulative '
                        'audit).',
                'group': 'Mass balance & checks',
                'name': 'Concentration added by MRP3',
                'unit': 'µM'},
 'mrp3_mgday_wl': {'desc': 'Run-average MRP3 conjugate efflux scaled to whole liver.',
                   'group': 'Transport & reaction rates',
                   'name': 'MRP3 efflux to blood, whole liver',
                   'unit': 'mg/day'},
 'mrp3_umol': {'desc': 'Conjugate effluxed to blood by this hepatocyte in the last SBML step.',
               'group': 'Transport & reaction rates',
               'name': 'MRP3 efflux per step',
               'unit': 'µmol'},
 'mrp3_umol_in': {'check': True,
                  'desc': 'MRP3 conjugate deposited into this sinusoid cell; audit is cumulative since '
                          'transport start.',
                  'group': 'Mass balance & checks',
                  'name': 'Conjugate received from MRP3',
                  'unit': 'µmol'},
 'n_active_hep': {'desc': 'Average number of sinusoid-touching hepatocytes whose SBML was coupled per step.',
                  'group': 'Hepatocyte',
                  'name': 'Hepatocytes coupled to SBML',
                  'unit': 'count'},
 'n_bad_reactions': {'desc': 'Number of SBML reaction IDs whose rate could not be read; should be 0.',
                     'group': 'Mass balance & checks',
                     'name': 'Unreadable SBML reactions',
                     'unit': 'count'},
 'n_cells': {'desc': 'Number of sinusoid cells painted on this segment.',
             'group': 'Flow & geometry',
             'name': 'Sinusoid cells on segment',
             'unit': 'count'},
 'n_diff_pairs': {'desc': 'Number of neighbouring sinusoid cells this cell exchanges with by dispersion.',
                  'group': 'Flow & geometry',
                  'name': 'Dispersion partners',
                  'unit': 'count'},
 'n_hep': {'desc': 'Number of hepatocyte cells (lobule total; in radial diag, the count in that ring).',
           'group': 'Flow & geometry',
           'name': 'Hepatocytes',
           'unit': 'count'},
 'n_hep_donors': {'check': True,
                  'desc': 'Number of hepatocyte deposit events into this cell (cumulative over coupling '
                          'steps).',
                  'group': 'Mass balance & checks',
                  'name': 'MRP3 donor events',
                  'unit': 'count'},
 'n_inlet_nodes_with_inflow': {'desc': 'Portal inlet nodes that receive flow (a topology error); -1 if not '
                                       'computed.',
                               'group': 'Flow & geometry',
                               'name': 'Portal nodes with incoming flow',
                               'unit': 'count'},
 'n_orphan_paired': {'desc': 'Orphan cells paired with their nearest segment cell for dispersion.',
                     'group': 'Flow & geometry',
                     'name': 'Orphan sinusoid cells linked for mixing',
                     'unit': 'count'},
 'n_orphan_sin': {'desc': 'Sinusoid cells not assigned to any vessel segment.',
                  'group': 'Flow & geometry',
                  'name': 'Orphan sinusoid cells',
                  'unit': 'count'},
 'n_portal_cells': {'desc': 'First sinusoid cell of each segment fed by a portal node.',
                    'group': 'Flow & geometry',
                    'name': 'Graph-defined portal inlet cells',
                    'unit': 'count'},
 'n_ring_cells': {'desc': 'Sinusoid cells in the outer ring (r >= PPsourceRfrac) clamped to portal UCB.',
                  'group': 'Flow & geometry',
                  'name': 'Geometric portal ring cells',
                  'unit': 'count'},
 'n_seg_floored': {'check': True,
                   'desc': 'Segments lifted to a minimum flow; the floor is not applied in this version, so '
                           '0.',
                   'group': 'Flow & geometry',
                   'name': 'Segments at flow-motion floor',
                   'unit': 'count'},
 'n_seg_inward': {'check': True,
                  'desc': 'Despite the name, counts all painted segments whose mid-radius lies in the ring.',
                  'group': 'Flow & geometry',
                  'name': 'Vessel segments in ring',
                  'unit': 'count'},
 'n_serum': {'desc': 'Number of sinusoid (SIN) cells flagged ON.',
             'group': 'Flow & geometry',
             'name': 'Active sinusoid cells',
             'unit': 'count'},
 'n_sin': {'desc': 'Number of sinusoid cells whose radius falls in this ring.',
           'group': 'Flow & geometry',
           'name': 'Sinusoid cells in ring',
           'unit': 'count'},
 'n_sin_nb': {'desc': 'Number of active sinusoid cells touching this hepatocyte.',
              'group': 'Hepatocyte',
              'name': 'Adjacent sinusoid cells',
              'unit': 'count'},
 'n_sin_stag_diag': {'desc': 'Active sinusoid cells not on any flowing segment.',
                     'group': 'Flow & geometry',
                     'name': 'Non-perfused sinusoid cells',
                     'unit': 'count'},
 'n_sink_novol': {'desc': 'Times the uptake sink hit a sinusoid cell with no cached volume.',
                  'group': 'Mass balance & checks',
                  'name': 'Uptake events with missing volume',
                  'unit': 'count'},
 'n_stagnant_sink': {'desc': 'Sinusoid cells outside flowing segments that received the uptake sink last '
                             'MCS.',
                     'group': 'Flow & geometry',
                     'name': 'Non-flowing sinusoid cells with uptake',
                     'unit': 'count'},
 'n_vox': {'desc': 'Number of lattice voxels in the cell.',
           'group': 'Flow & geometry',
           'name': 'Sinusoid cell size',
           'unit': 'px'},
 'net_serum_cb_pct': {'desc': '(MRP3 efflux - reuptake), scaled to whole liver, as % of bilirubin '
                              'production, since last row.',
                      'group': 'Transport & reaction rates',
                      'name': 'Net conjugate export to blood vs production',
                      'unit': '%'},
 'node_from': {'desc': 'Network node index at the segment start (painted direction).',
               'group': 'Flow & geometry',
               'name': 'Upstream node',
               'unit': ''},
 'node_handoff_pct': {'desc': '(segment outflow - segment inflow - outlet - washout) / deposited x 100.',
                      'group': 'Mass balance & checks',
                      'name': 'Node handoff conjugate gap',
                      'unit': '%'},
 'node_push_pull_pct': {'desc': '(mass pushed to nodes - mass pulled from nodes - outlet) / pushed x 100.',
                        'group': 'Mass balance & checks',
                        'name': 'Node push-pull conjugate gap',
                        'unit': '%'},
 'node_to': {'desc': 'Network node index at the segment end.',
             'group': 'Flow & geometry',
             'name': 'Downstream node',
             'unit': ''},
 'oatp_uMpermin': {'desc': 'Net hepatocyte UCB uptake (OATP + passive) imposed on this serum cell in the '
                           'last coupling step.',
                   'group': 'Transport & reaction rates',
                   'name': 'Uptake sink rate on this sinusoid',
                   'unit': 'µM/min'},
 'oatp_umol': {'desc': 'Gross OATP1B1 + OATP1B3 UCB influx into this hepatocyte in the last SBML step.',
               'group': 'Transport & reaction rates',
               'name': 'OATP uptake per step',
               'unit': 'µmol'},
 'own_excl_ratio_inactive': {'check': True,
                             'desc': 'Demand-weighted own-deposit / raw summed own-deposit; legacy check, '
                                     'not used in calculations.',
                             'group': 'Mass balance & checks',
                             'name': 'Own-deposit exclusion ratio (inactive)',
                             'unit': 'ratio'},
 'own_v_at_dep': {'desc': "This cell's lumen volume when it last received an MRP3 deposit.",
                  'group': 'Mass balance & checks',
                  'name': 'Cell volume at last deposit',
                  'unit': 'L'},
 'plasma_BDG': {'desc': 'Total bilirubin diglucuronide in a sinusoid cell.',
                'group': 'Serum / plasma',
                'name': 'Serum BDG in sinusoid cell',
                'unit': 'µM'},
 'plasma_BDG_BMG_ratio': {'desc': 'plasma_BDG_uM / plasma_BMG_uM; -1 if BMG is ~0.',
                          'group': 'Serum / plasma',
                          'name': 'Serum BDG to BMG ratio',
                          'unit': 'ratio'},
 'plasma_BDG_uM': {'desc': 'Volume-weighted mean bilirubin diglucuronide over active sinusoid cells.',
                   'group': 'Serum / plasma',
                   'name': 'Mean serum BDG',
                   'unit': 'µM'},
 'plasma_BMG': {'desc': 'Total bilirubin monoglucuronide in a sinusoid cell.',
                'group': 'Serum / plasma',
                'name': 'Serum BMG in sinusoid cell',
                'unit': 'µM'},
 'plasma_BMG_uM': {'desc': 'Volume-weighted mean bilirubin monoglucuronide over active sinusoid cells.',
                   'group': 'Serum / plasma',
                   'name': 'Mean serum BMG',
                   'unit': 'µM'},
 'plasma_cb_in': {'desc': 'Volume-weighted interval-mean BMG + BDG in adjacent sinusoids, input to SBML '
                          'reuptake.',
                  'group': 'Hepatocyte',
                  'name': 'Serum CB next to hepatocyte',
                  'unit': 'µM'},
 'plasma_cb_in_bmg': {'desc': 'BMG part of plasma_cb_in.',
                      'group': 'Hepatocyte',
                      'name': 'Serum BMG next to hepatocyte',
                      'unit': 'µM'},
 'plasma_cb_sbml_uM': {'desc': 'Mean over hepatocytes of the adjacent serum conjugate passed to SBML '
                               'reuptake.',
                       'group': 'Serum / plasma',
                       'name': 'Serum CB seen by hepatocytes',
                       'unit': 'µM'},
 'plasma_in': {'desc': 'Volume-weighted total UCB in adjacent sinusoids (written as plasma_in_uM).',
               'group': 'Hepatocyte',
               'name': 'Serum UCB next to hepatocyte',
               'unit': 'µM'},
 'plasma_in_uM': {'desc': "Volume-weighted total UCB in adjacent sinusoids, used as this cell's plasma "
                          'input.',
                  'group': 'Hepatocyte',
                  'name': 'Serum UCB next to hepatocyte',
                  'unit': 'µM'},
 'portal_misclassified_pct': {'desc': '(ring cells - portal cells) / ring cells x 100.',
                              'group': 'Flow & geometry',
                              'name': 'Portal ring cells not portal-fed',
                              'unit': '%'},
 'pressure_from_mmHg': {'desc': 'Solved node pressure at segment start.',
                        'group': 'Flow & geometry',
                        'name': 'Pressure at upstream node',
                        'unit': 'mmHg'},
 'pressure_to_mmHg': {'desc': 'Solved node pressure at segment end.',
                      'group': 'Flow & geometry',
                      'name': 'Pressure at downstream node',
                      'unit': 'mmHg'},
 'px2um': {'desc': 'Size of one lattice pixel (2 µm; Pinto 2024 human scale).',
           'group': 'Model settings',
           'name': 'Lattice voxel size',
           'unit': 'µm/px'},
 'r_frac': {'desc': 'Distance from the lattice centre / half the lattice width.',
            'group': 'Flow & geometry',
            'name': 'Radial position from lattice centre',
            'unit': 'fraction'},
 'r_from_px': {'desc': 'Radius of the start node from the central vein.',
               'group': 'Flow & geometry',
               'name': 'Upstream node distance from central vein',
               'unit': 'px'},
 'r_hi_frac': {'desc': 'Outer edge of the ring as a fraction of lobule radius.',
               'group': 'Zonation',
               'name': 'Ring outer radius',
               'unit': 'fraction'},
 'r_lo_frac': {'desc': 'Inner edge of the ring as a fraction of lobule radius.',
               'group': 'Zonation',
               'name': 'Ring inner radius',
               'unit': 'fraction'},
 'r_mid_um': {'desc': 'Mid-ring distance from the central vein.',
              'group': 'Zonation',
              'name': 'Ring mid radius',
              'unit': 'µm'},
 'r_to_px': {'desc': 'Radius of the end node from the central vein.',
             'group': 'Flow & geometry',
             'name': 'Downstream node distance from central vein',
             'unit': 'px'},
 'radius_px': {'desc': 'Distance of the hepatocyte centre from the central vein centre.',
               'group': 'Flow & geometry',
               'name': 'Distance from central vein',
               'unit': 'px'},
 'rec_bile_mgday': {'desc': 'Whole-liver MRP2 output from the change since the previous diag row.',
                    'group': 'Mass balance & checks',
                    'name': 'Bile conjugate output (recent)',
                    'unit': 'mg/day'},
 'rec_brp_mgday': {'desc': 'Bilirubin production (BRP) on the same mg/day basis as the rec_ columns.',
                   'group': 'Mass balance & checks',
                   'name': 'Bilirubin production rate',
                   'unit': 'mg/day'},
 'rec_closure': {'desc': '(bile + outlet - portal in + washout) / production; 1.0 at steady state.',
                 'group': 'Mass balance & checks',
                 'name': 'Conjugate output closure vs production',
                 'unit': 'ratio'},
 'rec_deposited_mgday': {'desc': 'Whole-liver-scaled MRP3 deposition since the previous diag row.',
                         'group': 'Mass balance & checks',
                         'name': 'Conjugate deposited in serum (recent)',
                         'unit': 'mg/day'},
 'rec_mrp3_mgday': {'desc': 'Whole-liver MRP3 conjugate efflux since the previous diag row.',
                    'group': 'Mass balance & checks',
                    'name': 'MRP3 efflux (recent)',
                    'unit': 'mg/day'},
 'rec_net_serum_pct': {'desc': '(rec_mrp3 - rec_reup) / rec_brp x 100; twin of net_serum_cb_pct.',
                       'group': 'Mass balance & checks',
                       'name': 'Net conjugate export vs production (recent)',
                       'unit': '%'},
 'rec_outlet_mgday': {'desc': 'Whole-liver-scaled conjugate outflow since the previous diag row.',
                      'group': 'Mass balance & checks',
                      'name': 'Conjugate leaving lobule (recent)',
                      'unit': 'mg/day'},
 'rec_portal_mgday': {'desc': 'Whole-liver-scaled systemic conjugate entering at portal inlets since '
                              'previous row.',
                      'group': 'Mass balance & checks',
                      'name': 'Conjugate delivered by portal blood (recent)',
                      'unit': 'mg/day'},
 'rec_recon_mgday': {'desc': 'Conjugate handed back to hepatocytes because serum could not supply the SBML '
                             'reuptake.',
                     'group': 'Mass balance & checks',
                     'name': 'Unmet reuptake returned to cells',
                     'unit': 'mg/day'},
 'rec_reflux_pct': {'desc': 'rec_mrp3 / (rec_mrp3 + rec_bile) x 100; twin of reflux_frac_pct.',
                    'group': 'Mass balance & checks',
                    'name': 'MRP3 share of export (recent)',
                    'unit': '%'},
 'rec_reup_mgday': {'desc': 'Whole-liver-scaled realized conjugate reuptake since the previous diag row.',
                    'group': 'Mass balance & checks',
                    'name': 'Conjugate reuptake (recent)',
                    'unit': 'mg/day'},
 'rec_wash_mgday': {'check': True,
                    'desc': 'Rate of cb_washout_umol; always 0 in this version because washout is never '
                            'booked.',
                    'group': 'Mass balance & checks',
                    'name': 'Portal conjugate washout (recent)',
                    'unit': 'mg/day'},
 'refl_umol': {'desc': 'UCB leaving this hepatocyte by reverse passive diffusion in the last SBML step.',
               'group': 'Transport & reaction rates',
               'name': 'Passive UCB efflux per step',
               'unit': 'µmol'},
 'reflux_MZ_pct': {'desc': 'MRP3 / (MRP3 + MRP2) for mid-zone hepatocytes in the last SBML step.',
                   'group': 'Zonation',
                   'name': 'MRP3 share of conjugate export, mid-zone',
                   'unit': '%'},
 'reflux_PP_pct': {'desc': 'MRP3 / (MRP3 + MRP2) for periportal hepatocytes in the last SBML step.',
                   'group': 'Zonation',
                   'name': 'MRP3 share of conjugate export, periportal',
                   'unit': '%'},
 'reflux_PV_pct': {'desc': 'MRP3 / (MRP3 + MRP2) for pericentral hepatocytes in the last SBML step.',
                   'group': 'Zonation',
                   'name': 'MRP3 share of conjugate export, pericentral',
                   'unit': '%'},
 'reflux_frac_pct': {'desc': 'Cumulative MRP3 / (MRP3 + MRP2) export x 100 (van de Steeg 2010 anchor ~50%).',
                     'group': 'Transport & reaction rates',
                     'name': 'MRP3 share of conjugate export',
                     'unit': '%'},
 'reup_demand_umol': {'desc': 'SBML reuptake demand drawn on this sinusoid cell (cumulative audit).',
                      'group': 'Mass balance & checks',
                      'name': 'Conjugate reuptake requested',
                      'unit': 'µmol'},
 'reup_frac': {'desc': 'reup_take_umol / reup_demand_umol; -1 if no demand.',
               'group': 'Mass balance & checks',
               'name': 'Reuptake fulfilled fraction',
               'unit': 'fraction'},
 'reup_have_before': {'desc': 'Conjugate mass in the cell just before the last reuptake draw.',
                      'group': 'Mass balance & checks',
                      'name': 'Conjugate available before reuptake',
                      'unit': 'µmol'},
 'reup_realized_frac': {'desc': 'Realized BMG reuptake / SBML-requested BMG + BDG reuptake; may exceed 1; -1 '
                                'if no demand.',
                        'group': 'Transport & reaction rates',
                        'name': 'Realized vs requested reuptake',
                        'unit': 'ratio'},
 'reup_take_hardcap': {'desc': 'What the retired min(demand, available) rule would have taken (cumulative '
                               'audit).',
                       'group': 'Mass balance & checks',
                       'name': 'Reuptake under old hard-cap rule',
                       'unit': 'µmol'},
 'reup_take_umol': {'desc': 'Conjugate actually removed from this cell for reuptake (cumulative audit).',
                    'group': 'Mass balance & checks',
                    'name': 'Conjugate reuptake taken',
                    'unit': 'µmol'},
 'ring_bin': {'desc': 'Ring number from central vein (0) to portal edge (NradialBins - 1).',
              'group': 'Zonation',
              'name': 'Radial ring index',
              'unit': 'count'},
 'sat_MRP2_BDG_pct': {'desc': 'Mean free BDG / (Km 0.9 µM + BDG) x 100.',
                      'group': 'Transport & reaction rates',
                      'name': 'MRP2 saturation by BDG',
                      'unit': '%'},
 'sat_MRP2_BMG_pct': {'desc': 'Mean free BMG / (Km 0.7 µM + BMG) x 100.',
                      'group': 'Transport & reaction rates',
                      'name': 'MRP2 saturation by BMG',
                      'unit': '%'},
 'sat_UGT2_pct': {'desc': 'Mean free BMG / (Km_UGT_step2 + BMG) x 100.',
                  'group': 'Transport & reaction rates',
                  'name': 'UGT1A1 step 2 saturation',
                  'unit': '%'},
 'sc_1b1': {'desc': "Multiplier on this cell's OATP1B1 Vmax; population mean renormalised to 1.",
            'group': 'Zonation',
            'name': 'OATP1B1 zonation scale factor',
            'unit': 'ratio'},
 'sc_1b3': {'desc': "Multiplier on this cell's OATP1B3 Vmax; population mean renormalised to 1.",
            'group': 'Zonation',
            'name': 'OATP1B3 zonation scale factor',
            'unit': 'ratio'},
 'sc_mrp2': {'desc': "Multiplier on this cell's MRP2 Vmax; population mean renormalised to 1.",
             'group': 'Zonation',
             'name': 'MRP2 zonation scale factor',
             'unit': 'ratio'},
 'sc_mrp3': {'desc': "Multiplier on this cell's MRP3 Vmax; population mean renormalised to 1.",
             'group': 'Zonation',
             'name': 'MRP3 zonation scale factor',
             'unit': 'ratio'},
 'sc_ugt': {'desc': 'Multiplier on both UGT1A1 Vmax values (step 1 and 2); population mean 1.',
            'group': 'Zonation',
            'name': 'UGT1A1 zonation scale factor',
            'unit': 'ratio'},
 'segID': {'desc': 'Segment index stored on a sinusoid cell (seg_id in outputs).',
           'group': 'Flow & geometry',
           'name': 'Vessel segment ID',
           'unit': ''},
 'segRank': {'desc': 'Order of the painted sinusoid cell along its segment.',
             'group': 'Flow & geometry',
             'name': 'Rank along segment',
             'unit': 'count'},
 'seg_Q_Lps': {'desc': "Volumetric flow in this cell's segment.",
               'group': 'Flow & geometry',
               'name': 'Segment blood flow',
               'unit': 'L/s'},
 'seg_id': {'desc': 'Index of the sinusoid network segment; -1 = not on a segment.',
            'group': 'Flow & geometry',
            'name': 'Vessel segment ID',
            'unit': ''},
 'seg_len_cells': {'desc': "Number of sinusoid cells on this cell's segment.",
                   'group': 'Flow & geometry',
                   'name': 'Segment length in cells',
                   'unit': 'count'},
 'seg_reachable': {'desc': '1 if the segment can be reached by flow from a portal inlet.',
                   'group': 'Flow & geometry',
                   'name': 'Segment reachable from portal',
                   'unit': '0/1'},
 'seg_res_inlet_pct': {'desc': 'Residual for segments that contain portal inlet cells / throughput x 100.',
                       'group': 'Mass balance & checks',
                       'name': 'Segment advection residual, inlet segments',
                       'unit': '%'},
 'seg_res_pct': {'desc': 'Cumulative per-segment conjugate advection residual / throughput x 100.',
                 'group': 'Mass balance & checks',
                 'name': 'Segment advection residual, all',
                 'unit': '%'},
 'seg_res_plain_pct': {'desc': 'Residual for segments without portal inlet cells / throughput x 100.',
                       'group': 'Mass balance & checks',
                       'name': 'Segment advection residual, other segments',
                       'unit': '%'},
 'seg_w': {'desc': '1 - Q / median Q (floored at 0); higher = more stagnant, more enhanced dispersion.',
           'group': 'Flow & geometry',
           'name': 'Flow-motion mixing weight',
           'unit': 'fraction'},
 'serum_UCB_MZ': {'desc': 'Mean serum UCB in sinusoid cells whose radius fraction is in the mid-zone band.',
                  'group': 'Zonation',
                  'name': 'Sinusoidal serum UCB, mid-zone',
                  'unit': 'µM'},
 'serum_UCB_PP': {'desc': 'Mean serum UCB in sinusoid cells whose radius fraction is in the periportal band.',
                  'group': 'Zonation',
                  'name': 'Sinusoidal serum UCB, periportal',
                  'unit': 'µM'},
 'serum_UCB_PV': {'desc': 'Mean serum UCB in sinusoid cells whose radius fraction is in the pericentral '
                          'band.',
                  'group': 'Zonation',
                  'name': 'Sinusoidal serum UCB, pericentral',
                  'unit': 'µM'},
 'serum_bdg_bmg_ratio': {'desc': 'serum_bdg_net / serum_bmg_net; -1 if BMG net is ~0.',
                         'group': 'Transport & reaction rates',
                         'name': 'Net serum BDG to BMG input ratio',
                         'unit': 'ratio'},
 'serum_bdg_net': {'desc': 'Population-summed MRP3 BDG efflux minus BDG reuptake rate at the last step.',
                   'group': 'Transport & reaction rates',
                   'name': 'Net BDG into serum',
                   'unit': 'µM/min'},
 'serum_bmg_net': {'desc': 'Population-summed MRP3 BMG efflux minus BMG reuptake rate at the last step.',
                   'group': 'Transport & reaction rates',
                   'name': 'Net BMG into serum',
                   'unit': 'µM/min'},
 'serum_bmg_pct': {'desc': 'Serum BMG / (BMG + BDG) x 100.',
                   'group': 'Serum / plasma',
                   'name': 'BMG share of serum conjugate',
                   'unit': '%'},
 'serum_cb_flow_uM': {'desc': 'Volume-weighted mean conjugate in sinusoid cells on flowing segments.',
                      'group': 'Serum / plasma',
                      'name': 'Serum CB in perfused sinusoids',
                      'unit': 'µM'},
 'serum_cb_mean': {'desc': 'Arithmetic mean of conjugated bilirubin (BMG + BDG) over active sinusoid cells.',
                   'group': 'Serum / plasma',
                   'name': 'Mean sinusoidal serum CB',
                   'unit': 'µM'},
 'serum_cb_stag_uM': {'desc': 'Volume-weighted mean conjugate in sinusoid cells with no meaningful flow.',
                      'group': 'Serum / plasma',
                      'name': 'Serum CB in non-perfused sinusoids',
                      'unit': 'µM'},
 'serum_cb_uM': {'desc': 'Mean conjugated bilirubin over sinusoid cells in this ring.',
                 'group': 'Serum / plasma',
                 'name': 'Ring mean serum CB',
                 'unit': 'µM'},
 'serum_ucb_max': {'desc': 'Highest UCB among sinusoid cells (lobule-wide in bilirubin_diag; within the ring '
                           'in radial diag).',
                   'group': 'Serum / plasma',
                   'name': 'Maximum sinusoidal serum UCB',
                   'unit': 'µM'},
 'serum_ucb_mean': {'desc': 'Arithmetic mean of total UCB over active sinusoid cells.',
                    'group': 'Serum / plasma',
                    'name': 'Mean sinusoidal serum UCB',
                    'unit': 'µM'},
 'serum_ucb_min': {'desc': 'Lowest UCB among sinusoid cells (lobule-wide in bilirubin_diag; within the ring '
                           'in radial diag).',
                   'group': 'Serum / plasma',
                   'name': 'Minimum sinusoidal serum UCB',
                   'unit': 'µM'},
 'serum_ucb_uM': {'desc': 'Mean UCB over sinusoid cells in this ring.',
                  'group': 'Serum / plasma',
                  'name': 'Ring mean serum UCB',
                  'unit': 'µM'},
 'simtime_min': {'desc': 'Model time elapsed (MCS x 1/60).',
                 'group': 'Time & bookkeeping',
                 'name': 'Simulation time',
                 'unit': 'min'},
 'sink_gap_pct': {'desc': '(SBML uptake - UCB removed from serum) / SBML uptake x 100; should be ~0.',
                  'group': 'Mass balance & checks',
                  'name': 'Uptake mismatch, SBML vs serum sink',
                  'unit': '%'},
 'sink_truncated_pct': {'desc': 'Uptake that could not be removed because the serum cell held too little / '
                                'SBML uptake x 100.',
                        'group': 'Mass balance & checks',
                        'name': 'Uptake truncated by empty serum',
                        'unit': '%'},
 'ss_residual': {'desc': '|clearance_frac - conjugation_frac|; goes to 0 at steady state.',
                 'group': 'Mass balance & checks',
                 'name': 'Steady-state residual',
                 'unit': 'fraction'},
 'sweep_id': {'desc': 'SweepID from settings; -1 means no parameter sweep was active.',
              'group': 'Time & bookkeeping',
              'name': 'Sweep scenario number',
              'unit': ''},
 'sweep_label': {'desc': 'Text tag describing the run (step size, portal conjugate boundary or '
                         'recirculation).',
                 'group': 'Time & bookkeeping',
                 'name': 'Sweep scenario label',
                 'unit': ''},
 'systemic_CB_BMG_uM': {'desc': 'BMG part of the systemic conjugate delivered to portal inlets.',
                        'group': 'Serum / plasma',
                        'name': 'Systemic plasma BMG',
                        'unit': 'µM'},
 'systemic_CB_uM': {'desc': 'Systemic CB delivered to portal inlets (same value as bilc_inflow_uM).',
                    'group': 'Serum / plasma',
                    'name': 'Systemic plasma conjugated bilirubin',
                    'unit': 'µM'},
 'thrTurnOffVessel': {'desc': 'Segments with flow below this are ignored.',
                      'group': 'Model settings',
                      'name': 'Minimum vessel flow',
                      'unit': 'pL/s'},
 'ucb_balance_pct': {'desc': '(UCB in - UCB out - hepatic uptake - UCB in serum) / UCB in x 100.',
                     'group': 'Mass balance & checks',
                     'name': 'Serum UCB mass balance error',
                     'unit': '%'},
 'ucb_bile_conc_uM': {'desc': 'Whole-liver UCB bile output divided by assumed bile flow (0.6 L/day).',
                      'group': 'Bile',
                      'name': 'UCB concentration in bile',
                      'unit': 'µM'},
 'ucb_bile_frac_inst_pct': {'desc': 'Instantaneous UCB / (UCB + BMG + BDG) bile flux at the last coupling '
                                    'step x 100.',
                            'group': 'Bile',
                            'name': 'UCB share of bile pigment (current)',
                            'unit': '%'},
 'ucb_bile_frac_pct': {'desc': 'Cumulative UCB / (UCB + conjugate) secreted to bile x 100 (Fevery target '
                               '~1%).',
                       'group': 'Bile',
                       'name': 'UCB share of bile pigment',
                       'unit': '%'},
 'ucb_bile_mgday_wl': {'desc': 'Run-average UCB bile secretion scaled to whole liver.',
                       'group': 'Bile',
                       'name': 'UCB bile output, whole liver',
                       'unit': 'mg/day'},
 'uptake_MZ_umol': {'desc': 'Mean signed OATP + passive uptake per mid-zone hepatocyte over the last SBML '
                            'step.',
                    'group': 'Zonation',
                    'name': 'Net UCB uptake per hepatocyte, mid-zone',
                    'unit': 'µmol'},
 'uptake_PP_umol': {'desc': 'Mean signed OATP + passive uptake per periportal hepatocyte over the last SBML '
                            'step.',
                    'group': 'Zonation',
                    'name': 'Net UCB uptake per hepatocyte, periportal',
                    'unit': 'µmol'},
 'uptake_PV_umol': {'desc': 'Mean signed OATP + passive uptake per pericentral hepatocyte over the last SBML '
                            'step.',
                    'group': 'Zonation',
                    'name': 'Net UCB uptake per hepatocyte, pericentral',
                    'unit': 'µmol'},
 'uptake_umol': {'desc': 'Signed OATP + passive UCB uptake by this hepatocyte in the last SBML step.',
                 'group': 'Transport & reaction rates',
                 'name': 'Net UCB uptake per step',
                 'unit': 'µmol'},
 'v': {'desc': 'Local parameter of Endogenous_Production; value 0, production is handled by the CC3D plasma '
               'ODE.',
       'group': 'SBML parameter',
       'name': 'Endogenous production rate (local)',
       'unit': 'µM/min'},
 'v_BDG_reuptake_realized': {'desc': 'BDG actually removed from serum per hepatocyte per minute, after '
                                     'supply limits.',
                             'group': 'Transport & reaction rates',
                             'name': 'Realized BDG reuptake per hepatocyte',
                             'unit': 'µM/min'},
 'v_BMG_reuptake': {'desc': 'Mean per-hepatocyte BMG_Reuptake + BDG_Reuptake rate, before limiting by serum '
                            'supply.',
                    'group': 'Transport & reaction rates',
                    'name': 'Conjugate reuptake rate requested by SBML',
                    'unit': 'µM/min'},
 'v_BMG_reuptake_realized': {'desc': 'BMG actually removed from serum per hepatocyte per minute, after '
                                     'supply limits.',
                             'group': 'Transport & reaction rates',
                             'name': 'Realized BMG reuptake per hepatocyte',
                             'unit': 'µM/min'},
 'v_MRP2_BMG': {'desc': 'Michaelis-Menten rate computed from mean free BMG with the MRP2 BMG Vmax/Km '
                        'constants.',
                'group': 'Transport & reaction rates',
                'name': 'MRP2 BMG secretion rate (from means)',
                'unit': 'µM/min'},
 'v_OATP1B1': {'desc': 'Mean SBML Hepatic_Uptake_1B1 rate over hepatocytes at the start of the coupling '
                       'step.',
               'group': 'Transport & reaction rates',
               'name': 'OATP1B1 uptake rate per hepatocyte',
               'unit': 'µM/min'},
 'v_OATP1B3': {'desc': 'Mean SBML Hepatic_Uptake_1B3 rate over hepatocytes at the start of the coupling '
                       'step.',
               'group': 'Transport & reaction rates',
               'name': 'OATP1B3 uptake rate per hepatocyte',
               'unit': 'µM/min'},
 'v_UGT2': {'desc': 'Michaelis-Menten BMG to BDG rate computed from mean free BMG.',
            'group': 'Transport & reaction rates',
            'name': 'UGT1A1 step 2 rate (from means)',
            'unit': 'µM/min'},
 'v_conj1': {'desc': 'Mean per-hepatocyte Conjugation_Step1_UGT1A1 rate (trapezoidal average over the step).',
             'group': 'Transport & reaction rates',
             'name': 'UGT1A1 step 1 rate (UCB to BMG)',
             'unit': 'µM/min'},
 'v_conj2': {'desc': 'Mean per-hepatocyte Conjugation_Step2_UGT1A1 rate (trapezoidal average over the step).',
             'group': 'Transport & reaction rates',
             'name': 'UGT1A1 step 2 rate (BMG to BDG)',
             'unit': 'µM/min'},
 'v_passive_diff': {'desc': 'Mean Passive_Diffusion_UCB rate; not inhibited by atazanavir; negative means '
                            'net efflux.',
                    'group': 'Transport & reaction rates',
                    'name': 'Passive UCB diffusion rate per hepatocyte',
                    'unit': 'µM/min'},
 'velocity_um_per_s': {'desc': 'Absolute linear velocity (expected ~150-200 µm/s).',
                       'group': 'Flow & geometry',
                       'name': 'Segment blood velocity',
                       'unit': 'µm/s'},
 'vol_L': {'desc': 'Painted pixel area x (2 µm)^2 x effective depth.',
           'group': 'Flow & geometry',
           'name': 'Sinusoid cell lumen volume',
           'unit': 'L'},
 'vol_rank_pct': {'desc': 'Percent of sinusoid cells with a smaller lumen volume.',
                  'group': 'Flow & geometry',
                  'name': 'Volume percentile',
                  'unit': '%'},
 'win_CB_frac_pct': {'desc': 'Window mean CB / window mean TB x 100.',
                     'group': 'Scoring window',
                     'name': 'Window conjugated fraction of TB',
                     'unit': '%'},
 'win_CB_max_uM': {'desc': 'Maximum sinusoidal serum conjugated bilirubin over the last dosing interval.',
                   'group': 'Scoring window',
                   'name': 'Window peak serum CB',
                   'unit': 'µM'},
 'win_CB_mean_uM': {'desc': 'Mean sinusoidal serum conjugated bilirubin over the last dosing interval.',
                    'group': 'Scoring window',
                    'name': 'Window mean serum CB',
                    'unit': 'µM'},
 'win_TB_max_uM': {'desc': 'Maximum TB over the last dosing interval.',
                   'group': 'Scoring window',
                   'name': 'Window peak total bilirubin',
                   'unit': 'µM'},
 'win_TB_mean_fold': {'desc': 'Window mean TB / AtazanavirBaselineTB_uM; nan if no baseline set.',
                      'group': 'Scoring window',
                      'name': 'Window mean TB fold vs baseline',
                      'unit': 'ratio'},
 'win_TB_mean_uM': {'desc': 'Mean of TB over the last dosing interval (window length = '
                            'AtazanavirDoseInterval_h).',
                    'group': 'Scoring window',
                    'name': 'Window mean total bilirubin',
                    'unit': 'µM'},
 'win_TB_min_uM': {'desc': 'Minimum TB over the last dosing interval.',
                   'group': 'Scoring window',
                   'name': 'Window trough total bilirubin',
                   'unit': 'µM'},
 'win_TB_peak_fold': {'desc': 'Window peak TB / AtazanavirBaselineTB_uM (Song 2011 comparator); nan if no '
                              'baseline set.',
                      'group': 'Scoring window',
                      'name': 'Window peak TB fold vs baseline',
                      'unit': 'ratio'},
 'win_TB_swing_pct': {'desc': '(max - min) / mean of TB over the window x 100.',
                      'group': 'Scoring window',
                      'name': 'Window TB peak-to-trough swing',
                      'unit': '%'},
 'win_UCB_max_uM': {'desc': 'Maximum systemic plasma UCB over the last dosing interval.',
                    'group': 'Scoring window',
                    'name': 'Window peak plasma UCB',
                    'unit': 'µM'},
 'win_UCB_mean_uM': {'desc': 'Mean systemic plasma UCB over the last dosing interval.',
                     'group': 'Scoring window',
                     'name': 'Window mean plasma UCB',
                     'unit': 'µM'},
 'win_UCB_peak_rise_mgdL': {'desc': '(Window peak UCB - AtazanavirBaselineUCB_uM) converted to mg/dL.',
                            'group': 'Scoring window',
                            'name': 'Window peak UCB rise vs baseline',
                            'unit': 'mg/dL'},
 'win_UCB_rise_mgdL': {'desc': '(Window mean UCB - AtazanavirBaselineUCB_uM) converted to mg/dL.',
                       'group': 'Scoring window',
                       'name': 'Window mean UCB rise vs baseline',
                       'unit': 'mg/dL'},
 'win_complete': {'desc': '1 when the window spans a full dosing interval with at least 3 samples (and a '
                          'full interval of drug).',
                  'group': 'Scoring window',
                  'name': 'Scoring window complete',
                  'unit': '0/1'},
 'win_n': {'desc': 'Number of diagnostic rows inside the window.',
           'group': 'Scoring window',
           'name': 'Samples in scoring window',
           'unit': 'count'},
 'win_span_h': {'desc': 'Time covered by the samples currently in the dosing-interval window.',
                'group': 'Scoring window',
                'name': 'Scoring window length',
                'unit': 'h'},
 'would_be_zeroed': {'desc': '1 if the old hard-cap rule would have fully emptied this cell at the last '
                             'draw.',
                     'group': 'Mass balance & checks',
                     'name': 'Old rule would empty cell',
                     'unit': '0/1'},
 'x': {'desc': 'Centre-of-mass x coordinate of the sinusoid cell.',
       'group': 'Flow & geometry',
       'name': 'Cell centre x',
       'unit': 'px'},
 'xCOM': {'desc': 'Centre-of-mass x coordinate on the lattice (1 px = 2 µm).',
          'group': 'Flow & geometry',
          'name': 'Cell centre x',
          'unit': 'px'},
 'y': {'desc': 'Centre-of-mass y coordinate of the sinusoid cell.',
       'group': 'Flow & geometry',
       'name': 'Cell centre y',
       'unit': 'px'},
 'yCOM': {'desc': 'Centre-of-mass y coordinate on the lattice (1 px = 2 µm).',
          'group': 'Flow & geometry',
          'name': 'Cell centre y',
          'unit': 'px'},
 'z': {'desc': 'Centre-of-mass z coordinate of the sinusoid cell.',
       'group': 'Flow & geometry',
       'name': 'Cell centre z',
       'unit': 'px'},
 'zone_frac': {'desc': 'Radial position snapped to ring bins; PV zone < 0.33, PP zone > 0.67.',
               'group': 'Zonation',
               'name': 'Lobular position (0 = central vein, 1 = portal)',
               'unit': 'fraction'}}


@route("GET", "labels")
def api_labels(s, q, b):
    return GLOSSARY


# =========================================================================================
# Run library: stars, tags, importing old results, slimming, and comparing runs
# =========================================================================================
SLIM_KEEP = ["*diag*.csv", "*diag*.txt", "DIAG_*", "zonation_map*.csv", "hep_debug.txt",
             "pDict*.csv", "*.xml", "*.py", "*.cc3d", "*.json", "studio_snapshots"]
PARAM_FILES = ("pDictBilirubin.csv", "Bilirubin_Metabolism_V2.xml")


def dir_size(path):
    total = 0
    for root, _dirs, files in os.walk(path):
        for f in files:
            try:
                total += os.path.getsize(os.path.join(root, f))
            except OSError:
                pass
    return total


def _keep(name, keep_snaps):
    if name == "studio_snapshots":
        return keep_snaps
    return any(fnmatch.fnmatch(name, pat) for pat in SLIM_KEEP)


@route("POST", "runs/star")
def api_runs_star(s, q, b):
    m = s.regular.meta(b["id"])
    if m:
        m["starred"] = bool(b.get("on", not m.get("starred")))
        s.regular.save_meta(b["id"], m)
    return {"starred": bool(m and m.get("starred"))}


@route("POST", "runs/tags")
def api_runs_tags(s, q, b):
    tags = sorted({t.strip() for t in b.get("tags", []) if t.strip()})
    for rid in b.get("ids", [b.get("id")]):
        m = s.regular.meta(rid)
        if m:
            if b.get("mode") == "add":
                m["tags"] = sorted(set(m.get("tags", [])) | set(tags))
            else:
                m["tags"] = tags
            s.regular.save_meta(rid, m)


@route("GET", "runs/sizes")
def api_runs_sizes(s, q, b):
    out = {}
    for rid in s.regular.ids():
        out[rid] = dir_size(s.regular.run_dir(rid))
    return {"sizes": out}


@route("POST", "runs/slim")
def api_runs_slim(s, q, b):
    keep_snaps = not b.get("drop_snapshots")
    freed = 0
    done = 0
    for rid in b.get("ids", []):
        if s.regular.busy() and rid in s.regular.jobs:
            continue
        rd = s.regular.run_dir(rid)
        before = dir_size(rd)
        out_copy = os.path.join(rd, "cc3d_output")
        if os.path.isdir(out_copy):
            rmtree(out_copy)
        pd = s.regular.proj_dir(rid)
        for root, dirs, files in os.walk(pd, topdown=True):
            for d in list(dirs):
                if not _keep(d, keep_snaps) and not d.lower().startswith("simulation"):
                    rmtree(os.path.join(root, d))
                    dirs.remove(d)
            for f in files:
                if not _keep(f, keep_snaps):
                    try:
                        os.remove(os.path.join(root, f))
                    except OSError:
                        pass
        m = s.regular.meta(rid) or {}
        m["slimmed"] = time.time()
        s.regular.save_meta(rid, m)
        freed += max(0, before - dir_size(rd))
        done += 1
    s.log_event(f"Slimmed {done} run(s), freed {freed / 1e6:.0f} MB", "info")
    return {"freed": freed, "done": done}


def _find_diag(path):
    if os.path.isfile(path):
        return path
    cands = []
    for pat in ("bilirubin_diag*.csv", "*/bilirubin_diag*.csv", "*/*/bilirubin_diag*.csv"):
        cands += glob.glob(os.path.join(path, pat))
    cands = [c for c in cands if "_studio_backups" not in c]
    return max(cands, key=lambda f: mtime(f) or 0) if cands else None


@route("POST", "runs/import")
def api_runs_import(s, q, b):
    src = os.path.abspath((b.get("path") or "").strip().strip('"'))
    if not os.path.exists(src):
        raise RuntimeError(f"Not found: {src}")
    diag = _find_diag(src)
    if not diag:
        raise RuntimeError("No bilirubin_diag*.csv found there (looked two folders deep)")
    name = (b.get("name") or "").strip() or os.path.basename(os.path.dirname(diag) if os.path.isfile(src) else src)
    rid = time.strftime("%Y%m%d-%H%M%S", time.localtime()) + "_" + slugify(name)
    rd = s.regular.run_dir(rid)
    sim = os.path.join(rd, "project", s.proj.sim_subdir if s.proj else "Simulation")
    os.makedirs(sim, exist_ok=True)
    folder = os.path.dirname(diag)
    copied = []
    for f in os.listdir(folder):
        fp = os.path.join(folder, f)
        if fp == diag:
            continue
        if os.path.isfile(fp) and (fnmatch.fnmatch(f, "*diag*.csv") or fnmatch.fnmatch(f, "DIAG_*")
                                   or fnmatch.fnmatch(f, "zonation_map*.csv") or f in PARAM_FILES
                                   or f.lower().endswith(".xml")) and os.path.getsize(fp) < 60e6:
            if fnmatch.fnmatch(f, "bilirubin_diag*.csv"):
                continue                       # only the chosen one becomes bilirubin_diag.csv
            shutil.copy2(fp, os.path.join(sim, f))
            copied.append(f)
        elif os.path.isdir(fp) and f == "studio_snapshots":
            shutil.copytree(fp, os.path.join(sim, f))
            copied.append(f + "/")
    shutil.copy2(diag, os.path.join(sim, "bilirubin_diag.csv"))
    arm = b.get("arm") or ""
    if not arm and s.proj:
        low = (name + " " + diag).lower()
        arm = next((a for a, h in (("gilbert", "gilbert"), ("haemolysis", "hemo"), ("haemolysis", "haemo"),
                                   ("cn2", "crigler"), ("cn2", "cn2"), ("healthy", "health"), ("healthy", "normal"))
                    if h in low and a in s.proj.arms), "")
    m = {"id": rid, "name": name, "arm": arm, "imported": True, "source_path": diag,
         "created": mtime(diag), "started": None, "ended": mtime(diag), "notes": b.get("notes", ""),
         "pdict": {}, "sbml": {}, "steps": None, "snapshot_every": 0, "tags": ["imported"],
         "copied": copied, "app_version": APP_VERSION}
    s.regular.save_meta(rid, m)
    s.log_event(f"Imported '{name}' from {short_path(diag)}", "good")
    return {"id": rid, "arm": arm, "copied": len(copied) + 1}


# ---- compare ------------------------------------------------------------------------------
def source_info(s, key):
    """(label, arm, status, diag path, folder with the run's parameter files or None, extra)"""
    kind, rest = key.split(":", 1)
    if kind == "run":
        st = s.regular.status(rest)
        m = s.regular.meta(rest) or {}
        over = dict(m.get("pdict", {}))
        over.update(m.get("sbml", {}))
        return {"label": st["name"], "arm": st["arm"], "status": st["status"], "created": st["created"],
                "diag": s.regular.diag_path(rest), "pdir": s.regular.sim_dir(rest), "steps": st.get("steps"),
                "overrides": over, "notes": st.get("notes", ""), "kind": "Run",
                "imported": st.get("imported")}
    if kind == "sweep":
        for r in s.runs:
            if r.name == rest:
                folder = os.path.dirname(r.diag_path) if r.diag_path else None
                over = {}
                for cand in (os.path.join(os.path.dirname(folder or ""), "_lhs_applied.json"),
                             os.path.join(folder or "", "_lhs_applied.json")):
                    if os.path.isfile(cand):
                        try:
                            with open(cand, encoding="utf-8") as fh:
                                aj = json.load(fh)
                            for k, v in aj.items():
                                if isinstance(v, (int, float)) and not isinstance(v, bool):
                                    over[k] = v
                                elif isinstance(v, dict):
                                    over.update({kk: vv for kk, vv in v.items()
                                                 if isinstance(vv, (int, float)) and not isinstance(vv, bool)})
                        except Exception:
                            pass
                        break
                return {"label": f"Sweep {r.arm} #{r.rid}", "arm": r.arm, "status": r.status,
                        "created": mtime(r.diag_path) if r.diag_path else None, "diag": r.diag_path,
                        "pdir": folder, "steps": None, "overrides": over, "notes": "", "kind": "Sweep run"}
        raise RuntimeError(f"sweep run {rest} not found")
    path = source_path(s, key)
    folder = os.path.dirname(path) if path else None
    return {"label": os.path.relpath(path, s.proj.sim_dir) if path else key, "arm": "", "status": "file",
            "created": mtime(path), "diag": path,
            "pdir": folder if folder and os.path.isfile(os.path.join(folder, "pDictBilirubin.csv")) else None,
            "steps": None, "overrides": {}, "notes": "", "kind": "File"}


def _param_values(s, pdir):
    """{(source, name): value-string} for every parameter in a run's copy of the files."""
    out = {}
    if not pdir or not os.path.isdir(pdir):
        return None
    pf = os.path.join(pdir, "pDictBilirubin.csv")
    sb = os.path.join(pdir, "Bilirubin_Metabolism_V2.xml")
    if not os.path.isfile(pf) and not os.path.isfile(sb):
        return None
    for x in parse_pdict(pf):
        out[("Model settings", x["name"])] = x["value"]
    for x in parse_sbml_params(sb):
        out[("SBML kinetics", x["name"])] = x["value"]
    xml = os.path.join(pdir, os.path.basename(s.proj.cc3d_xml())) if s.proj and s.proj.cc3d_xml() else None
    if xml and os.path.isfile(xml):
        vals, _err = cc3d_xml_params(xml)
        for x in vals:
            out[("CC3D simulation", f"{x['group']} › {x['name']}" if x["group"] != x["name"] else x["name"])] = x["value"]
    return out


def _same(a, b):
    if a == b:
        return True
    try:
        fa, fb = float(a), float(b)
        return fa == fb or abs(fa - fb) <= 1e-12 * max(abs(fa), abs(fb))
    except (TypeError, ValueError):
        return False


@route("POST", "compare")
def api_compare(s, q, b):
    keys = [k for k in b.get("keys", []) if k][:8]
    if not keys:
        return {"runs": []}
    runs = [source_info(s, k) for k in keys]
    n_avg = s.proj.get("AVG_ROWS", 20) if s.proj else 20
    diags = [s.cache.get(r["diag"]) if r["diag"] else None for r in runs]
    # parameters: show only the ones that differ
    pvals = [_param_values(s, r["pdir"]) for r in runs]
    names = []
    seen = set()
    for pv in pvals:
        for k in (pv or {}):
            if k not in seen:
                seen.add(k)
                names.append(k)
    params = []
    for k in names:
        vals = [None if pv is None else pv.get(k) for pv in pvals]
        present = [v for v, pv in zip(vals, pvals) if pv is not None]
        if len(present) > 1 and all(_same(present[0], v) for v in present[1:]):
            continue
        if len(present) <= 1 and len(runs) > 1:
            continue
        params.append({"src": k[0], "name": k[1], "values": vals})
    # settings Studio applied (condition, overrides, length)
    over_names = sorted({n for r in runs for n in r["overrides"]})
    settings = [{"name": "Condition", "values": [r["arm"] or "project defaults" for r in runs]},
                {"name": "Run length (MCS)", "values": [r["steps"] for r in runs]}]
    for n in over_names:
        settings.append({"name": n, "code": n, "values": [r["overrides"].get(n) for r in runs]})
    # outputs
    cols, cseen = [], set()
    for d in diags:
        for c in (d.numeric_columns() if d else []):
            if c not in cseen:
                cseen.add(c)
                cols.append(c)
    outputs = []
    for c in cols:
        vals = [d.tail_mean(c, n_avg) if d and c in d.cols else None for d in diags]
        last = [d.last(c) if d and c in d.cols else None for d in diags]
        if all(v is None for v in vals):
            continue
        outputs.append({"col": c, "group": GLOSSARY.get(c, {}).get("group", "Other"),
                        "values": vals, "last": last})
    tg = {}
    for arm, col, lo, hi, label in (s.proj.targets if s.proj else []):
        tg.setdefault(col, []).append({"arm": arm, "lo": lo, "hi": hi, "label": label})
    for r, d in zip(runs, diags):
        r["rows"] = d.n if d else 0
        r["simmin"] = d.last(d.tcol) if d and d.tcol else None
        sc = score_diag(s.proj, r["arm"], d) if s.proj and r["arm"] and d else []
        r["hits"] = sum(1 for x in sc if x[5])
        r["ntarget"] = len(sc)
        r["has_params"] = r["pdir"] is not None and _param_values(s, r["pdir"]) is not None
        r.pop("pdir", None)
    return {"runs": runs, "keys": keys, "params": params, "settings": settings,
            "outputs": outputs, "targets": tg, "avg_rows": n_avg}


# =========================================================================================
# Dymola / Modelica export
#   SBML (the L1 hepatocyte model) -> Modelica, plus a well-mixed whole-body model that
#   closes the loop the way the CC3D steppables do, plus scenario models and .mos scripts.
#   Standard library only (no xml.*): the frozen .exe does not bundle it.
# =========================================================================================
import datetime  # (os, re, json, time, glob come from the modules above)

MO_RESERVED = set("""algorithm and annotation block break class connect connector constant
constrainedby der discrete each else elseif elsewhen encapsulated end enumeration equation
expandable extends external false final flow for function if import impure in initial inner
input loop model not operator or outer output package parameter partial protected public pure
record redeclare replaceable return stream then true type when while within time""".split())

_TOK = re.compile(r'<!--.*?-->|<\?.*?\?>|<!\[CDATA\[(.*?)\]\]>|<!DOCTYPE[^>]*>'
                  r'|</\s*([\w:.\-]+)\s*>'
                  r'|<\s*([\w:.\-]+)((?:\s+[\w:.\-]+\s*=\s*(?:"[^"]*"|\'[^\']*\'))*)\s*(/?)>', re.S)
_ATTR = re.compile(r'([\w:.\-]+)\s*=\s*(?:"([^"]*)"|\'([^\']*)\')')
_ENT = {"&lt;": "<", "&gt;": ">", "&amp;": "&", "&quot;": '"', "&apos;": "'"}


def _unent(s):
    return re.sub(r"&(lt|gt|amp|quot|apos);", lambda m: _ENT[m.group(0)], s)


class XNode:
    __slots__ = ("tag", "attrs", "children", "text")

    def __init__(self, tag, attrs):
        self.tag, self.attrs, self.children, self.text = tag, attrs, [], ""

    def get(self, k, d=None):
        return self.attrs.get(k, d)

    def find(self, tag):
        for c in self.children:
            if c.tag == tag:
                return c
        return None

    def findall(self, tag):
        return [c for c in self.children if c.tag == tag]

    def iter(self, tag=None):
        if tag is None or self.tag == tag:
            yield self
        for c in self.children:
            yield from c.iter(tag)


def xml_tree(text):
    """Small XML parser: namespaces prefixes dropped, text kept per element."""
    root, stack, last = None, [], 0
    for m in _TOK.finditer(text):
        if stack and m.start() > last:
            stack[-1].text += _unent(text[last:m.start()])
        last = m.end()
        tok = m.group(0)
        if m.group(1) is not None:
            if stack:
                stack[-1].text += m.group(1)
        elif tok.startswith("<!") or tok.startswith("<?"):
            continue
        elif m.group(2):
            if stack:
                stack.pop()
        else:
            tag = m.group(3).split(":")[-1]
            attrs = {}
            for a in _ATTR.finditer(m.group(4) or ""):
                attrs[a.group(1).split(":")[-1] if ":" in a.group(1) and not a.group(1).startswith("xmlns")
                      else a.group(1)] = _unent(a.group(2) if a.group(2) is not None else a.group(3))
            n = XNode(tag, attrs)
            if stack:
                stack[-1].children.append(n)
            elif root is None:
                root = n
            if m.group(5) != "/":
                stack.append(n)
    return root


# ---- MathML -> Modelica ------------------------------------------------------------------
class MathError(Exception):
    pass


def _mo_num(s):
    s = s.strip()
    v = float(s)
    if v == int(v) and abs(v) < 1e15 and "e" not in s.lower() and "." not in s:
        return f"{int(v)}"
    r = repr(v)
    return r if ("e" in r or "." in r) else r + ".0"


class MathConv:
    def __init__(self, name_of, funcs):
        self.name_of = name_of          # sbml id -> modelica name
        self.funcs = funcs              # function ids -> modelica function path

    def __call__(self, node, bound=None):
        return self.expr(node, bound or {})

    def expr(self, n, b):
        t = n.tag
        if t == "math":
            kids = n.children
            if len(kids) != 1:
                raise MathError("math must have one child")
            return self.expr(kids[0], b)
        if t == "ci":
            k = n.text.strip()
            if k in b:
                return b[k]
            return self.name_of(k)
        if t == "cn":
            typ = n.get("type", "real")
            if typ == "e-notation":
                parts = [p for p in re.split(r"\s+", n.text.strip()) if p]
                if len(parts) != 2:
                    raise MathError("bad e-notation")
                return _mo_num(f"{parts[0]}e{parts[1]}")
            if typ == "rational":
                parts = [p for p in re.split(r"\s+", n.text.strip()) if p]
                return f"({_mo_num(parts[0])}/{_mo_num(parts[1])})"
            return _mo_num(n.text)
        if t == "csymbol":
            url = n.get("definitionURL", "")
            if url.endswith("time"):
                return "time"
            if url.endswith("avogadro"):
                return "6.02214076e23"
            raise MathError(f"csymbol {url} not supported")
        if t in ("exponentiale",):
            return "Modelica.Constants.e"
        if t == "pi":
            return "Modelica.Constants.pi"
        if t == "true":
            return "true"
        if t == "false":
            return "false"
        if t == "infinity":
            return "Modelica.Constants.inf"
        if t == "piecewise":
            pieces = n.findall("piece")
            other = n.find("otherwise")
            s = ""
            for p in pieces:
                v, c = p.children
                s += f"if {self.expr(c, b)} then {self.expr(v, b)} else"
                s += " "
            s += self.expr(other.children[0], b) if other is not None else "0"
            return "(" + s + ")"
        if t == "apply":
            return self.apply(n, b)
        raise MathError(f"MathML <{t}> not supported")

    def apply(self, n, b):
        op, *args = n.children
        o = op.tag
        a = [self.expr(x, b) for x in args if x.tag not in ("degree", "logbase")]
        P = lambda s: f"({s})"
        if o == "ci":
            fid = op.text.strip()
            if fid not in self.funcs:
                raise MathError(f"unknown function {fid}")
            return f"{self.funcs[fid]}({', '.join(a)})"
        if o == "plus":
            return P(" + ".join(a)) if a else "0"
        if o == "times":
            return P(" * ".join(a)) if a else "1"
        if o == "minus":
            return P(f"-{a[0]}") if len(a) == 1 else P(f"{a[0]} - {a[1]}")
        if o == "divide":
            return P(f"{a[0]} / {a[1]}")
        if o == "power":
            return P(f"{a[0]} ^ {a[1]}")
        if o == "root":
            deg = n.find("degree")
            d = self.expr(deg.children[0], b) if deg is not None else "2"
            return P(f"{a[0]} ^ (1 / {d})")
        unary = {"exp": "exp", "ln": "log", "abs": "abs", "floor": "floor", "ceiling": "ceil",
                 "sin": "sin", "cos": "cos", "tan": "tan", "arcsin": "asin", "arccos": "acos",
                 "arctan": "atan", "sinh": "sinh", "cosh": "cosh", "tanh": "tanh"}
        if o in unary:
            return f"{unary[o]}({a[0]})"
        if o == "log":
            lb = n.find("logbase")
            if lb is None:
                return f"log10({a[0]})"
            return P(f"log({a[0]}) / log({self.expr(lb.children[0], b)})")
        if o == "factorial":
            raise MathError("factorial not supported")
        rel = {"eq": "==", "neq": "<>", "gt": ">", "lt": "<", "geq": ">=", "leq": "<="}
        if o in rel:
            if len(a) != 2:
                return P(" and ".join(f"{a[i]} {rel[o]} {a[i + 1]}" for i in range(len(a) - 1)))
            return P(f"{a[0]} {rel[o]} {a[1]}")
        if o in ("and", "or"):
            return P(f" {o} ".join(a))
        if o == "not":
            return P(f"not {a[0]}")
        if o == "xor":
            return P(f"({a[0]} or {a[1]}) and not ({a[0]} and {a[1]})")
        if o in ("max", "min"):
            s = a[0]
            for x in a[1:]:
                s = f"{o}({s}, {x})"
            return s
        raise MathError(f"MathML operator <{o}> not supported")


# ---- SBML model reader ---------------------------------------------------------------------
def _f(x, d=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def _mo_str(s):
    return (s or "").replace("\\", "\\\\").replace('"', "'").replace("\n", " ").strip()


class SBMLModel:
    def __init__(self, path):
        self.path = path
        with open(path, encoding="utf-8", errors="replace") as fh:
            root = xml_tree(fh.read())
        if root is None or root.tag != "sbml":
            raise RuntimeError("not an SBML file")
        m = root.find("model")
        self.id = m.get("id", "model")
        self.name = m.get("name", self.id)
        self.time_units = m.get("timeUnits", "")
        lst = lambda tag: (m.find(tag).children if m.find(tag) is not None else [])
        self.funcs = [f for f in lst("listOfFunctionDefinitions") if f.tag == "functionDefinition"]
        self.comps = [c for c in lst("listOfCompartments") if c.tag == "compartment"]
        self.species = [s for s in lst("listOfSpecies") if s.tag == "species"]
        self.params = [p for p in lst("listOfParameters") if p.tag == "parameter"]
        self.inits = [i for i in lst("listOfInitialAssignments") if i.tag == "initialAssignment"]
        self.rules = [r for r in lst("listOfRules") if r.tag in ("assignmentRule", "rateRule", "algebraicRule")]
        self.rxns = [r for r in lst("listOfReactions") if r.tag == "reaction"]
        self.events = [e for e in lst("listOfEvents") if e.tag == "event"]
        if self.events:
            raise RuntimeError(f"{len(self.events)} SBML event(s): events are not translated")
        if any(r.tag == "algebraicRule" for r in self.rules):
            raise RuntimeError("algebraic rules are not translated")


def sbml_to_modelica(path, model_name="Hepatocyte", fn_pkg="Functions"):
    """Translate one SBML model. Returns (functions_mo, model_mo, info)."""
    S = SBMLModel(path)
    names = {}

    def mo(i):
        if i in names:
            return names[i]
        n = re.sub(r"\W", "_", i)
        if n[0].isdigit():
            n = "_" + n
        if n in MO_RESERVED:
            n += "_"
        names[i] = n
        return n

    funcs = {f.get("id"): f"{fn_pkg}.{mo(f.get('id'))}" for f in S.funcs}
    conv = MathConv(lambda i: mo(i), funcs)
    rule_of = {r.get("variable"): r for r in S.rules}
    init_of = {i.get("symbol"): i for i in S.inits}
    comp_of = {c.get("id"): c for c in S.comps}

    # ---- functions
    fl = []
    for f in S.funcs:
        lam = f.find("math").find("lambda")
        bvars = [bv.find("ci").text.strip() for bv in lam.findall("bvar")]
        body = [c for c in lam.children if c.tag != "bvar"][0]
        bound = {v: f"x_{re.sub(r'\W', '_', v)}" for v in bvars}
        expr = conv(body, bound)
        fl.append(f'  function {mo(f.get("id"))} "{_mo_str(f.get("name") or f.get("id"))}"')
        for v in bvars:
            fl.append(f"    input Real {bound[v]};")
        fl.append("    output Real y;")
        fl.append("  algorithm")
        fl.append(f"    y := {expr};")
        fl.append("    annotation(Inline=true);")
        fl.append(f"  end {mo(f.get('id'))};")
        fl.append("")

    # ---- declarations
    dec, eqs, ieqs = [], [], []
    info = {"species": [], "boundary": [], "parameters": [], "rules": [], "reactions": [],
            "functions": len(S.funcs), "model": S.name}

    def init_expr(sid):
        return conv(init_of[sid].find("math")) if sid in init_of else None

    dynamic = ({s.get("id") for s in S.species} | {p.get("id") for p in S.params if p.get("constant") == "false"}
               | {c.get("id") for c in S.comps if c.get("constant") == "false"})

    def init_is_dynamic(sid, seen=None):
        """True when an initial assignment reads a state (needs fixed=false + initial equation)."""
        seen = seen or set()
        if sid not in init_of or sid in seen:
            return False
        seen.add(sid)
        for ci in init_of[sid].iter("ci"):
            k = ci.text.strip()
            if k in dynamic or init_is_dynamic(k, seen):
                return True
        return False

    def param_with_init(pid, cmt):
        if init_is_dynamic(pid):
            dec.append(f"  parameter Real {mo(pid)}(fixed = false){cmt};")
            ieqs.append(f"  {mo(pid)} = {init_expr(pid)};")
        else:
            dec.append(f"  parameter Real {mo(pid)} = {init_expr(pid)}{cmt};")

    dec.append("  // ---- compartments")
    for c in S.comps:
        cid = c.get("id")
        size = _f(c.get("size"), 1.0)
        if cid in rule_of:
            dec.append(f'  Real {mo(cid)} "{_mo_str(c.get("name"))}";')
            eqs.append(f"  {mo(cid)} = {conv(rule_of[cid].find('math'))};")
        elif cid in init_of:
            param_with_init(cid, f' "{_mo_str(c.get("name"))}"')
        else:
            dec.append(f'  parameter Real {mo(cid)} = {_mo_num(repr(size))} "{_mo_str(c.get("name"))}";')

    dec.append("  // ---- parameters")
    for p in S.params:
        pid = p.get("id")
        val = _f(p.get("value"), 0.0)
        label = _mo_str(p.get("name") if p.get("name") not in (None, pid) else "")
        cmt = f' "{label}"' if label else ""
        if pid in rule_of:
            r = rule_of[pid]
            if r.tag == "assignmentRule":
                dec.append(f"  Real {mo(pid)}{cmt};")
                eqs.append(f"  {mo(pid)} = {conv(r.find('math'))};")
                info["rules"].append(pid)
            else:
                dec.append(f"  Real {mo(pid)}(start = {_mo_num(repr(val))}, fixed = true){cmt};")
                eqs.append(f"  der({mo(pid)}) = {conv(r.find('math'))};")
        elif pid in init_of:
            param_with_init(pid, cmt)
        else:
            dec.append(f"  parameter Real {mo(pid)} = {_mo_num(repr(val))}{cmt};")
            info["parameters"].append(pid)

    # ---- reactions: local parameters and rates
    rate_terms = {}            # species id -> [(stoich, rate name)]
    dec.append("  // ---- reaction local parameters")
    for r in S.rxns:
        kl = r.find("kineticLaw")
        if kl is None:
            raise RuntimeError(f"reaction {r.get('id')} has no kinetic law")
        locs = []
        for tag in ("listOfLocalParameters", "listOfParameters"):
            lp = kl.find(tag)
            if lp is not None:
                locs += lp.children
        for lpn in locs:
            lid = lpn.get("id")
            names_key = f"{r.get('id')}::{lid}"
            names[names_key] = f"{mo(r.get('id'))}_{re.sub(r'\W', '_', lid)}"
            dec.append(f"  parameter Real {names[names_key]} = {_mo_num(repr(_f(lpn.get('value'), 0.0)))};")
    dec.append("  // ---- reaction rates (amount / time)")
    for r in S.rxns:
        rid = r.get("id")
        kl = r.find("kineticLaw")
        locs = {}
        for tag in ("listOfLocalParameters", "listOfParameters"):
            lp = kl.find(tag)
            if lp is not None:
                for lpn in lp.children:
                    locs[lpn.get("id")] = names[f"{rid}::{lpn.get('id')}"]
        expr = conv(kl.find("math"), locs)
        dec.append(f'  Real {mo(rid)} "{_mo_str(r.get("name") or rid)}";')
        eqs.append(f"  {mo(rid)} = {expr};")
        info["reactions"].append(rid)
        for tag, sign in (("listOfReactants", -1), ("listOfProducts", 1)):
            l = r.find(tag)
            if l is None:
                continue
            for sr in l.children:
                if sr.get("stoichiometry") is None and sr.find("stoichiometryMath") is not None:
                    raise RuntimeError("stoichiometryMath not supported")
                st = _f(sr.get("stoichiometry"), 1.0) * sign
                rate_terms.setdefault(sr.get("species"), []).append((st, mo(rid)))

    dec.append("  // ---- species (concentrations)")
    for s in S.species:
        sid = s.get("id")
        comp = s.get("compartment")
        conc = _f(s.get("initialConcentration"))
        if conc is None:
            amt = _f(s.get("initialAmount"), 0.0)
            conc = amt / (_f(comp_of[comp].get("size"), 1.0) or 1.0)
        only_sub = s.get("hasOnlySubstanceUnits") == "true"
        boundary = s.get("boundaryCondition") == "true"
        name = mo(sid)
        cmt = f' "{_mo_str(s.get("name") or sid)} [{comp}]"'
        terms = rate_terms.get(sid, [])
        net = " + ".join(f"{'' if st == 1 else ('-' if st == -1 else _mo_num(repr(st)) + '*')}{rn}"
                         for st, rn in terms).replace("+ -", "- ") or "0"
        divisor = "" if only_sub else f" / {mo(comp)}"
        if boundary:
            # set from outside (CC3D writes it every coupling step): an input with a default
            default = init_expr(sid) or _mo_num(repr(conc))
            dec.append(f"  input Real {name} = {default}{cmt};")
            dec.append(f'  Real J_{name} "net rate the reactions would change {sid} at (concentration/time)";')
            eqs.append(f"  J_{name} = ({net}){divisor};")
            info["boundary"].append(sid)
        elif sid in rule_of:
            dec.append(f"  Real {name}{cmt};")
            eqs.append(f"  {name} = {conv(rule_of[sid].find('math'))};")
        else:
            if sid in init_of:
                dec.append(f"  Real {name}{cmt};")
                ieqs.append(f"  {name} = {init_expr(sid)};")
            else:
                dec.append(f"  Real {name}(start = {_mo_num(repr(conc))}, fixed = true){cmt};")
            eqs.append(f"  der({name}) = ({net}){divisor};")
            info["species"].append(sid)
    out = [f'model {model_name} "{_mo_str(S.name)} - translated from SBML ({os.path.basename(path)})"',
           f'  // Time unit: the SBML model\'s "{S.time_units or "time"}" (minutes for this model: rates are uM/min).',
           "  // Boundary species are inputs with defaults: modify them, e.g. hep(Bilirubin_Plasma = ...).",
           "  // J_<boundary species> is the rate the reactions change that species at; CC3D uses it",
           "  // to move bilirubin between the serum and the hepatocyte."]
    out += dec
    if ieqs:
        out += ["initial equation"] + ieqs
    out += ["equation"] + eqs + [f"end {model_name};"]
    return "\n".join(fl), "\n".join("  " + l if l else l for l in out), info


# ---- the whole package ---------------------------------------------------------------------
def _pd(pdict, k, d):
    try:
        return float(pdict.get(k, d))
    except (TypeError, ValueError):
        return float(d)


def build_modelica_package(sbml_path, pdict, out_dir, pkg="BilirubinLobuleModel", source_note=""):
    """Write <pkg>/package.mo (single file), simulate .mos scripts and a README. Returns info."""
    fn_mo, hep_mo, info = sbml_to_modelica(sbml_path, "Hepatocyte", f"{pkg}.Functions")
    P = lambda k, d: _pd(pdict, k, d)
    gil = P("GilbertsUGTFraction", 0.30)
    cn2 = P("CN2UGTFraction", 0.05)
    cn1 = P("CN1UGTFraction", 0.0)
    brp = P("BilirubinProductionRate", 263.0)
    nonery = P("NonErythroidBRPfraction", 0.2128)
    hfold = P("HemolysisFold", 10.0)
    fu_alb = P("FuAlbumin", 0.0011)
    fu_cb = P("FuConjugated", 0.007)
    vdist = P("PlasmaDistributionVol", 3.22)
    c0 = P("HealthyPlasmaUCB_uM", 6.8048)
    vmax_c = None
    vmax_2 = None
    for p in SBMLModel(sbml_path).params:
        if p.get("id") == "Vmax_Conjugation":
            vmax_c = _f(p.get("value"))
        if p.get("id") == "Vmax_UGT_step2":
            vmax_2 = _f(p.get("value"))
    stamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    has = set(info["boundary"])
    mods = []
    if "Bilirubin_Plasma" in has:
        mods.append("Bilirubin_Plasma = C_UCB * FuAlbumin")
    if "Bilirubin_Plasma_BMG" in has:
        mods.append("Bilirubin_Plasma_BMG = C_BMG * FuConjugated")
    if "Bilirubin_Plasma_BDG" in has:
        mods.append("Bilirubin_Plasma_BDG = C_BDG * FuConjugated")
    if "Atazanavir_Free" in has:
        mods.append("Atazanavir_Free = Atazanavir_Free_uM")
    if vmax_c is not None:
        mods.append("Vmax_Conjugation = Vmax_Conjugation_WT * UGT_fraction")
    if vmax_2 is not None:
        mods.append("Vmax_UGT_step2 = Vmax_UGT_step2_WT * UGT_fraction")
    J = lambda s: f"hep.J_{s}" if s in has else "0"
    whole = f'''  model WholeBody "Well-mixed liver + plasma: one average hepatocyte scaled to the whole liver"
    // NOT the CC3D lobule. It closes the loop the CC3D steppables close (production into
    // plasma, albumin binding, uptake/efflux through the SBML hepatocyte, whole-liver
    // scaling) but with no sinusoids, no zonation gradient and no flow: every hepatocyte
    // sees the same plasma. Use it for fast checks, steady states and genotype/drug
    // comparisons; it is not calibrated against the CC3D runs.
    parameter Real BRP_mg_day = {brp!r} "Bilirubin production, mg/day (Berk 1969)";
    parameter Boolean Haemolysis = false "Raise red-cell destruction (erythroid share only)";
    parameter Real HaemolysisFold = {hfold!r} "x red-cell destruction when Haemolysis";
    parameter Real NonErythroidFraction = {nonery!r} "Share of BRP not from red cells (held fixed)";
    parameter Real UGT_fraction = 1.0 "Residual UGT1A1 activity: 1 wild type, {gil:g} Gilbert's, {cn2:g} CN-II";
    parameter Real FuAlbumin = {fu_alb!r} "Free fraction of plasma UCB (pDict FuAlbumin)";
    parameter Real FuConjugated = {fu_cb!r} "Free fraction of plasma conjugates (pDict FuConjugated)";
    parameter Real V_dist_L = {vdist!r} "Plasma distribution volume, L";
    parameter Real V_liver_L = 1.4 "Liver volume, L (same value the steppables use)";
    parameter Real MW = 584.66 "Bilirubin IXa, g/mol";
    parameter Real Atazanavir_Free_uM = 0 "Free plasma atazanavir, uM (constant)";
    parameter Real Vmax_Conjugation_WT = {vmax_c if vmax_c is not None else 0!r} "From the SBML";
    parameter Real Vmax_UGT_step2_WT = {vmax_2 if vmax_2 is not None else 0!r} "From the SBML";
    parameter Real C_UCB0 = {c0!r} "Initial plasma UCB, uM";
    final parameter Real BRP_umol_min = BRP_mg_day * (if Haemolysis then NonErythroidFraction
        + (1 - NonErythroidFraction) * HaemolysisFold else 1) * 1e3 / MW / 1440;
    Hepatocyte hep({", ".join(mods)});
    Real C_UCB(start = C_UCB0, fixed = true) "Plasma unconjugated bilirubin (total), uM";
    Real C_BMG(start = 0, fixed = true) "Plasma bilirubin monoglucuronide, uM";
    Real C_BDG(start = 0, fixed = true) "Plasma bilirubin diglucuronide, uM";
    Real TB_uM = C_UCB + C_BMG + C_BDG "Serum total bilirubin, uM";
    Real TB_mgdL = TB_uM / 17.1 "Serum total bilirubin, mg/dL";
    Real CB_frac_pct = 100 * (C_BMG + C_BDG) / max(TB_uM, 1e-12) "Conjugated share of TB, %";
    Real hepatic_uptake_umol_min = -V_liver_L * {J("Bilirubin_Plasma")} "Net UCB uptake, whole liver";
    Real clearance_mL_min = 1e3 * hepatic_uptake_umol_min / max(C_UCB, 1e-12);
  equation
    V_dist_L * der(C_UCB) = BRP_umol_min + V_liver_L * {J("Bilirubin_Plasma")};
    V_dist_L * der(C_BMG) = V_liver_L * {J("Bilirubin_Plasma_BMG")};
    V_dist_L * der(C_BDG) = V_liver_L * {J("Bilirubin_Plasma_BDG")};
    annotation(experiment(StopTime = 4320, Interval = 5, Tolerance = 1e-8),
      Documentation(info = "<html><p>Time in minutes. StopTime 4320 = 3 days, long enough to settle.</p></html>"));
  end WholeBody;
'''
    D = 1440   # minutes per day
    scen = [("Healthy", "", "Wild-type UGT1A1, normal production", 3 * D),
            ("Gilbert", f"UGT_fraction = {gil!r}", "Gilbert's syndrome (UGT1A1*28): residual UGT1A1 from pDict GilbertsUGTFraction", 7 * D),
            ("CriglerNajjarII", f"UGT_fraction = {cn2!r}", "Crigler-Najjar II: pDict CN2UGTFraction (settles over weeks)", 60 * D),
            ("Haemolysis", "Haemolysis = true", "Haemolysis: red-cell destruction x HemolysisFold", 3 * D),
            ("Atazanavir", "Atazanavir_Free_uM = 0.5", "Atazanavir: constant free plasma drug 0.5 uM (edit to taste)", 7 * D)]
    if cn1 > 0:
        scen.append(("CriglerNajjarI", f"UGT_fraction = {cn1!r}", "Crigler-Najjar I (may never settle)", 60 * D))
    scen_mo = "  package Scenarios \"Ready-to-run conditions (simulate any of these)\"\n"
    for n, mod, doc, stop in scen:
        scen_mo += (f'    model {n} "{doc}"\n      extends {pkg}.WholeBody({mod});\n'
                    f"      annotation(experiment(StopTime = {stop}, Interval = {max(5, stop // 1000)}, Tolerance = 1e-8));\n"
                    f"    end {n};\n")
    scen_mo += "  end Scenarios;\n"
    hep_test = '''  model HepatocyteTest "The SBML hepatocyte alone with plasma held fixed - compare with COPASI/libRoadRunner"
    Hepatocyte hep;
    annotation(experiment(StopTime = 120, Interval = 0.5, Tolerance = 1e-8));
  end HepatocyteTest;
'''
    text = (f'package {pkg} "Bilirubin clearance model - generated by Bilirubin Studio {stamp}"\n'
            f"  // Source: {source_note or sbml_path}\n"
            f"  // Regenerate from Bilirubin Studio (Dymola page) after changing the SBML or pDict.\n"
            f"  package Functions \"SBML function definitions\"\n{fn_mo}\n  end Functions;\n\n"
            f"{hep_mo}\n\n{hep_test}\n{whole}\n{scen_mo}"
            f'  // Uses no Modelica Standard Library classes, so no uses(Modelica) annotation: it loads without MSL\n'
            f'  // (e.g. on 3DEXPERIENCE Behavior Modeling when the MSL content library is not installed).\n'
            f'  annotation(version="{stamp}");\n'
            f"end {pkg};\n")
    os.makedirs(out_dir, exist_ok=True)
    mo_path = os.path.join(out_dir, f"{pkg}.mo")
    with open(mo_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    mos = ["// Run in Dymola: File > Run Script..., or drag this file onto Dymola.",
           f'cd("{out_dir.replace(chr(92), "/")}");',
           f'openModel("{pkg}.mo");']
    for n, _m, _d, stop in scen:
        mos.append(f'simulateModel("{pkg}.Scenarios.{n}", stopTime={stop}, outputInterval={max(5, stop // 1000)}, '
                   f'tolerance=1e-8, method="dassl", resultFile="{n}");')
    mos.append(f'simulateModel("{pkg}.HepatocyteTest", stopTime=120, outputInterval=0.5, '
               f'tolerance=1e-8, method="dassl", resultFile="HepatocyteTest");')
    mos.append('createPlot(id=1, position={20, 20, 900, 500}, y={"TB_uM", "C_UCB", "C_BMG", "C_BDG"}, '
               'filename="Healthy.mat", grid=true);')
    with open(os.path.join(out_dir, "RunAll.mos"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(mos) + "\n")
    info.update({"mo": mo_path, "pkg": pkg, "stamp": stamp,
                 "scenarios": [{"name": s[0], "doc": s[2], "stop_days": s[3] / D} for s in scen],
                 "sbml": sbml_path, "gilbert": gil, "cn2": cn2})
    return info


# ---- reference values (libRoadRunner, when the chosen Python has it) ------------------------
ROADRUNNER_REF = r'''
import json, sys
import roadrunner
r = roadrunner.RoadRunner(sys.argv[1])
r.integrator.absolute_tolerance = 1e-12
r.integrator.relative_tolerance = 1e-10
res = r.simulate(0, 120, 241)
cols = [c.strip("[]") for c in res.colnames]
out = {c: [float(res[-1, i])] for i, c in enumerate(cols)}
out["_t60"] = {c: float(res[120, i]) for i, c in enumerate(cols)}
print(json.dumps(out))
'''


# ---- Studio integration ----------------------------------------------------------------
DYM_META = "studio_export.json"
DYM_DEFAULT_PKG = "BilirubinLobuleModel"


def dym_settings(s):
    d = s.settings.setdefault("dymola", {})
    p = s.proj
    if not d.get("out_dir") and p:
        d["out_dir"] = os.path.join(os.path.dirname(p.sim_dir), "Dymola")
    # Default package name. "BilirubinLobule" (the old default) clashes on 3DEXPERIENCE with
    # documents of that name, so old settings are moved to the new name once.
    if d.get("pkg") in (None, "", "BilirubinLobule") and not d.get("pkg_chosen"):
        d["pkg"] = DYM_DEFAULT_PKG
    d.setdefault("auto", False)
    return d


def dym_sources(s):
    p = s.proj
    return {"sbml": p.p("Bilirubin_Metabolism_V2.xml"), "pdict": p.p("pDictBilirubin.csv")}


def dym_meta(s):
    d = dym_settings(s)
    try:
        with open(os.path.join(d["out_dir"], DYM_META), encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return None


def dym_outdated(s, meta=None):
    meta = meta or dym_meta(s)
    if not meta:
        return ["never built"]
    why = []
    for k, path in dym_sources(s).items():
        if mtime(path) and mtime(path) > meta.get("built", 0) + 1:
            why.append(os.path.basename(path) + " changed")
    if not os.path.isfile(meta.get("mo", "")):
        why.append("the .mo file is missing")
    return why


def find_dymola():
    """Newest Dymola.exe under Program Files (None when not installed)."""
    cands = []
    for root in (os.environ.get("ProgramFiles", r"C:\Program Files"),
                 os.environ.get("ProgramFiles(x86)", r"C:\Program Files (x86)")):
        for d in glob.glob(os.path.join(root, "Dymola*")):
            for sub in ("bin64", "bin"):
                exe = os.path.join(d, sub, "Dymola.exe")
                if os.path.isfile(exe):
                    cands.append(exe)
    return sorted(cands)[-1] if cands else None


def dym_build(s, reason="by you"):
    d = dym_settings(s)
    src = dym_sources(s)
    pdict = {x["name"]: x["value"] for x in parse_pdict(src["pdict"])}
    info = build_modelica_package(src["sbml"], pdict, d["out_dir"], d["pkg"],
                                  source_note=f"{src['sbml']} + {os.path.basename(src['pdict'])}")
    info["built"] = time.time()
    info["reason"] = reason
    info["reference"] = dym_reference(s, src["sbml"], d["out_dir"])
    with open(os.path.join(d["out_dir"], DYM_META), "w", encoding="utf-8") as fh:
        json.dump(info, fh, indent=1)
    with open(os.path.join(d["out_dir"], "README.txt"), "w", encoding="utf-8") as fh:
        fh.write(DYM_README.format(pkg=d["pkg"], stamp=info["stamp"]))
    s.log_event(f"Dymola package {'updated' if reason != 'by you' else 'built'} ({reason})", "good")
    return info


def dym_reference(s, sbml, out_dir):
    """libRoadRunner values for HepatocyteTest at t = 120 min, written as CSV, so the
    Dymola result can be checked against the simulator CC3D itself uses."""
    py = s.python_exe()
    if not py or not os.path.isfile(py) and py != "python":
        return {"ok": False, "msg": "no Python set (Settings)"}
    script = os.path.join(out_dir, "_reference.py")
    with open(script, "w", encoding="utf-8") as fh:
        fh.write(ROADRUNNER_REF)
    try:
        cp = subprocess.run([py, script, sbml], capture_output=True, text=True, timeout=120,
                            env=child_env(), creationflags=0x08000000 if IS_WIN else 0)
    except Exception as e:
        return {"ok": False, "msg": str(e)}
    finally:
        try:
            os.remove(script)
        except OSError:
            pass
    if cp.returncode != 0:
        last = (cp.stderr or cp.stdout).strip().splitlines()
        return {"ok": False, "msg": last[-1] if last else f"exit {cp.returncode}"}
    try:
        data = json.loads(cp.stdout.strip().splitlines()[-1])
    except Exception:
        return {"ok": False, "msg": "could not read libRoadRunner output"}
    rows = {k: v[0] for k, v in data.items() if not k.startswith("_") and k != "time"}
    path = os.path.join(out_dir, "HepatocyteTest_reference_t120.csv")
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("variable,libroadrunner_value_at_t120\n")
        for k, v in rows.items():
            fh.write(f"hep.{k},{v!r}\n")
    return {"ok": True, "csv": path, "values": rows}


def dymola_auto(s):
    """Called by the supervisor: rebuild when the model files change (if switched on)."""
    d = dym_settings(s)
    if not d.get("auto") or not s.proj:
        return
    now = time.time()
    if now - getattr(s, "_dym_check", 0) < 10:
        return
    s._dym_check = now
    meta = dym_meta(s)
    if meta and dym_outdated(s, meta):
        try:
            dym_build(s, "model files changed")
        except Exception as e:
            s.log_event(f"Dymola auto-update failed: {e}", "bad")


DYM_README = """{pkg} - Modelica export of the bilirubin model ({stamp})

{pkg}.mo           the whole package (open it in Dymola: File > Open)
RunAll.mos         simulates every scenario and the hepatocyte test (File > Run Script)
HepatocyteTest_reference_t120.csv
                   libRoadRunner values at t = 120 min for the hepatocyte test, to check
                   the translation in Dymola

Inside the package
  Functions        the SBML rate laws
  Hepatocyte       the SBML model, translated exactly (species as concentrations, time in min)
  HepatocyteTest   the hepatocyte with plasma held at the SBML values
  WholeBody        plasma + one average hepatocyte scaled to the whole liver, closing the
                   loop the CC3D steppables close. No sinusoids, flow or zonation gradient,
                   and not calibrated against CC3D runs.
  Scenarios        Healthy, Gilbert, CriglerNajjarII, Haemolysis, Atazanavir (+ CN-I)

Regenerate from Bilirubin Studio (Dymola page) whenever the SBML or pDict changes;
do not edit the .mo by hand, it is overwritten.
"""


@route("GET", "dymola")
def api_dymola(s, q, b):
    d = dym_settings(s)
    meta = dym_meta(s)
    src = dym_sources(s)
    return {"settings": d, "meta": meta, "outdated": dym_outdated(s, meta) if s.proj else [],
            "dymola": find_dymola(), "python": s.python_exe(),
            "sources": {k: {"path": v, "mtime": mtime(v)} for k, v in src.items()}}


@route("POST", "dymola/settings")
def api_dymola_settings(s, q, b):
    d = dym_settings(s)
    if "out_dir" in b and b["out_dir"].strip():
        d["out_dir"] = os.path.abspath(b["out_dir"].strip())
    if "pkg" in b:
        pkg = re.sub(r"\W", "_", b["pkg"].strip()) or DYM_DEFAULT_PKG
        d["pkg"] = ("_" + pkg) if pkg[0].isdigit() else pkg
        d["pkg_chosen"] = True
    if "auto" in b:
        d["auto"] = bool(b["auto"])
    save_settings(s.settings)
    return d


@route("POST", "dymola/build")
def api_dymola_build(s, q, b):
    return dym_build(s)


@route("GET", "dymola/source")
def api_dymola_source(s, q, b):
    meta = dym_meta(s)
    if not meta or not os.path.isfile(meta.get("mo", "")):
        return {"text": ""}
    with open(meta["mo"], encoding="utf-8") as fh:
        return {"text": fh.read()}


@route("POST", "dymola/open")
def api_dymola_open(s, q, b):
    d = dym_settings(s)
    meta = dym_meta(s)
    what = b.get("what")
    if what == "folder":
        os.makedirs(d["out_dir"], exist_ok=True)
        err = open_path(d["out_dir"])
    else:
        if not meta:
            raise RuntimeError("Build the package first")
        exe = find_dymola()
        target = os.path.join(d["out_dir"], "RunAll.mos") if what == "run" else meta["mo"]
        if exe:
            launch_detached([exe, target], cwd=d["out_dir"])
            err = None
        else:
            err = open_path(target)      # whatever is registered for .mo / .mos
    if err:
        raise RuntimeError(err)


# =========================================================================================
# Zotero: find where parameter values came from
#   1. Sync: read the user's Zotero library (local API of the running desktop app, or the
#      Zotero web API with a key) including the full text Zotero has indexed.
#   2. Match: for every parameter, look for (a) references cited next to it in pDict / the
#      SBML / the steppable code, matched to library items by author + year, and (b) the
#      parameter's value written in a paper's text near words that describe it.
#   3. Confirm: the user confirms or rejects suggestions; confirmed sources are saved in the
#      project (parameter_sources.json) and can be exported as a provenance table.
# =========================================================================================
ZOT_LOCAL = "http://127.0.0.1:23119/api/users/0"
ZOT_WEB = "https://api.zotero.org/users/{uid}"
SOURCES_FILE = "parameter_sources.json"
ZOT_STOP = set("""the and for with from into per of in on at to by as or a an is be are was were this that these
those its it not no than then over under rate value values model models total free fraction factor max min
mean maximum minimum constant enabled enable on off number count fold scale scaling parameter parameters
step steps time used use using default set based each all both one two three per cent percent uM um mM
mg day days min mins minute minutes hour hours sec second seconds l ml px dimensionless ratio true false
sbml pdict cc3d""".split())
_CITE = re.compile(r"\b([A-Z][a-zA-ZÀ-ſ'\-]{1,})(?:\s+et\s+al\.?|\s*(?:&|and)\s+[A-Z][a-zA-ZÀ-ſ'\-]+)?"
                   r",?\s*\(?((?:19|20)\d{2})[a-z]?\)?")
_NOT_AUTHOR = set("""Table Fig Figure Eq Equation Version Section Appendix Supplement Page Chapter Run Model
Ref The This From With Human Rat Mouse Healthy Gilbert Gilberts Crigler Najjar Type Range Mean Normal
January February March April May June July August September October November December Day Week""".split())
# numbers as printed in papers: 0.16, 1,200, 6.8, 1.1 x 10-3, 1.1×10^-3, 1.1e-3, 0·16
_NUM = re.compile(r"(?<![\w.,])(\d{1,3}(?:,\d{3})+|\d+(?:[.·]\d+)?)"
                  r"(?:\s*(?:[x×]\s*10\s*\^?\s*([\-−–]?\s*\d+)|[eE]([\-+]?\d+)))?(?![\d])")


def _sig_figs(s):
    s = s.replace(",", "").replace("·", ".").lstrip("0")
    if "." in s:
        a, b = s.split(".", 1)
        digits = (a + b).lstrip("0") if not a else a + b
        return len(digits)
    return len(s.rstrip("0")) or 1


def _norm_text(t):
    return (t.replace("−", "-").replace("–", "-").replace(" ", " ")
            .replace(" ", " ").replace(" ", " "))


def zot_settings(s):
    z = s.settings.setdefault("zotero", {})
    z.setdefault("mode", "local")
    z.setdefault("data_dir", os.path.join(os.path.expanduser("~"), "Zotero"))
    return z


def zot_dir():
    d = os.path.join(os.path.dirname(settings_file()), "zotero")
    os.makedirs(os.path.join(d, "text"), exist_ok=True)
    return d


class ZotUnreachable(RuntimeError):
    pass


_NOPROXY = None


def _open(req, timeout):
    """urlopen without system proxies (a proxy must never see 127.0.0.1 requests)."""
    global _NOPROXY
    if _NOPROXY is None:
        _NOPROXY = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    return _NOPROXY.open(req, timeout=timeout)


def _zot_get(z, path, raw=False):
    try:
        return _zot_get_raw(z, path, raw)
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None, None
        if e.code == 403 and z.get("mode") != "web":
            raise ZotUnreachable("Zotero is running but its connection for other apps is off")
        raise RuntimeError(f"Zotero answered {e.code} for {path}")


def _zot_get_raw(z, path, raw=False):
    if z.get("mode") == "web":
        if not z.get("user_id") or not z.get("api_key"):
            raise RuntimeError("Web mode needs your Zotero user ID and an API key (zotero.org/settings/keys)")
        urls = [ZOT_WEB.format(uid=z["user_id"]) + path]
        headers = {"Zotero-API-Key": z["api_key"], "Zotero-API-Version": "3"}
    else:
        urls = [ZOT_LOCAL + path, ZOT_LOCAL.replace("127.0.0.1", "localhost") + path]
        headers = {"Zotero-API-Version": "3"}
    last = None
    for url in urls:
        try:
            with (_open(urllib.request.Request(url, headers=headers), 60) if z.get("mode") != "web"
                  else urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=60)) as r:
                data = r.read()
                total = r.headers.get("Total-Results")
            break
        except urllib.error.HTTPError:
            raise
        except (urllib.error.URLError, OSError) as e:
            last = e
            continue
    else:
        if z.get("mode") != "web":
            raise ZotUnreachable("Zotero's connection for other apps isn't answering")
        raise RuntimeError(f"Can't reach zotero.org: {getattr(last, 'reason', last)}")
    if raw:
        return data, total
    return json.loads(data.decode("utf-8", "replace")), total



# ---- reading Zotero's own database (works with Zotero closed, or with its API off) ----
ZOT_DB_SCRIPT = r"""
import json, sqlite3, sys

def read_db(path):
    con = sqlite3.connect(path)
    cur = con.cursor()
    tables = {r[0] for r in cur.execute("SELECT name FROM sqlite_master WHERE type IN ('table','view')")}
    ft = "fieldsCombined" if "fieldsCombined" in tables else "fields"
    tt = "itemTypesCombined" if "itemTypesCombined" in tables else "itemTypes"
    deleted = set()
    if "deletedItems" in tables:
        deleted = {r[0] for r in cur.execute("SELECT itemID FROM deletedItems")}
    types = dict(cur.execute("SELECT itemTypeID, typeName FROM " + tt))
    items, keys = {}, {}
    for iid, tid, key in cur.execute("SELECT itemID, itemTypeID, key FROM items"):
        if iid in deleted:
            continue
        keys[iid] = key
        items[iid] = {"key": key, "itemType": types.get(tid, ""), "creators": []}
    for iid, fname, val in cur.execute(
            "SELECT d.itemID, f.fieldName, v.value FROM itemData d JOIN " + ft + " f ON f.fieldID = d.fieldID "
            "JOIN itemDataValues v ON v.valueID = d.valueID"):
        if iid in items:
            items[iid][fname] = val
    for iid, first, last, ctype in cur.execute(
            "SELECT ic.itemID, c.firstName, c.lastName, ct.creatorType FROM itemCreators ic "
            "JOIN creators c ON c.creatorID = ic.creatorID JOIN creatorTypes ct ON ct.creatorTypeID = ic.creatorTypeID "
            "ORDER BY ic.itemID, ic.orderIndex"):
        if iid in items:
            items[iid]["creators"].append({"firstName": first or "", "lastName": last or "", "creatorType": ctype})
    for iid, parent, ctype in cur.execute("SELECT itemID, parentItemID, contentType FROM itemAttachments"):
        if iid in items:
            items[iid]["contentType"] = ctype
            if parent in keys:
                items[iid]["parentItem"] = keys[parent]
    if "itemNotes" in tables:
        for iid, parent, note in cur.execute("SELECT itemID, parentItemID, note FROM itemNotes"):
            if iid in items:
                items[iid]["note"] = note or ""
                if parent in keys:
                    items[iid]["parentItem"] = keys[parent]
    con.close()
    return [{"key": d["key"], "library": {"type": "user"}, "data": d} for d in items.values()]

if __name__ == "__main__":
    sys.stdout.write(json.dumps(read_db(sys.argv[1])))
"""


def zot_db_path(z):
    p = os.path.join(z.get("data_dir") or "", "zotero.sqlite")
    return p if os.path.isfile(p) else None


def zot_db_items(s, z):
    """Read the library from a COPY of zotero.sqlite (Zotero keeps the live file locked)."""
    src = zot_db_path(z)
    if not src:
        raise RuntimeError(f"Zotero's database (zotero.sqlite) wasn't found in {z.get('data_dir') or '(no folder set)'}. "
                           "Set the Zotero data folder in Zotero settings…: Zotero shows it under "
                           "Settings > Advanced > Files and Folders.")
    tmp = os.path.join(zot_dir(), "zotero_copy.sqlite")
    shutil.copy2(src, tmp)
    for ext in ("-wal", "-journal"):
        if os.path.isfile(src + ext):
            shutil.copy2(src + ext, tmp + ext)
    try:
        __import__("sqlite3")      # present when Studio runs with a full Python
        ns = {"__name__": "zotdb"}
        exec(ZOT_DB_SCRIPT, ns)
        return ns["read_db"](tmp)
    except ImportError:
        pass
    py = s.python_exe()
    script = os.path.join(zot_dir(), "_read_zotero.py")
    with open(script, "w", encoding="utf-8") as fh:
        fh.write(ZOT_DB_SCRIPT)
    r = subprocess.run([py, script, tmp], capture_output=True, text=True, timeout=300,
                       stdin=subprocess.DEVNULL, env=child_env(), creationflags=NO_WINDOW)
    if r.returncode != 0:
        last = (r.stderr or "").strip().splitlines()
        raise RuntimeError("Couldn't read Zotero's database: " + (last[-1] if last else f"exit {r.returncode}"))
    return json.loads(r.stdout)


def zot_running():
    if not IS_WIN:
        return None
    try:
        r = subprocess.run(["tasklist", "/FI", "IMAGENAME eq zotero.exe", "/NH"], capture_output=True,
                           text=True, timeout=20, creationflags=NO_WINDOW)
        return "zotero.exe" in (r.stdout or "").lower()
    except Exception:
        return None


def zot_fetch_items(s, z, progress=None):
    """(raw items, how). Local mode: Zotero's API if it answers, else its database file."""
    if z.get("mode") == "web":
        how = "zotero.org"
    else:
        how = "the Zotero app"
    try:
        raw, start = [], 0
        while True:
            data, total = _zot_get(z, f"/items?format=json&limit=100&start={start}")
            data = data or []
            raw += data
            if progress:
                progress(f"Reading library… {len(raw)}" + (f" of {total}" if total else ""))
            if len(data) < 100:
                break
            start += 100
        if raw or z.get("mode") == "web" or not zot_db_path(z):
            return raw, how
    except ZotUnreachable:
        pass
    if progress:
        progress("Reading Zotero's database…")
    return zot_db_items(s, z), "Zotero's database file"


def _strip_html(h):
    return re.sub(r"\s+", " ", _unent(re.sub(r"<[^>]+>", " ", h or ""))).strip()


def _year(date):
    m = re.search(r"(1[89]\d{2}|20\d{2})", date or "")
    return m.group(1) if m else ""


def _cite_label(it):
    names = [c.get("lastName") or c.get("name") or "" for c in it.get("creators", [])
             if c.get("creatorType") in ("author", "editor", None)] or \
            [c.get("lastName") or c.get("name") or "" for c in it.get("creators", [])]
    names = [n for n in names if n]
    if not names:
        a = (it.get("title") or "Untitled")[:30]
    elif len(names) == 1:
        a = names[0]
    elif len(names) == 2:
        a = f"{names[0]} & {names[1]}"
    else:
        a = f"{names[0]} et al."
    return f"{a} {it.get('year') or 'n.d.'}"


class ZoteroSync:
    def __init__(self, studio):
        self.s = studio
        self.state = {"running": False, "msg": "", "done": 0, "total": 0, "error": None}
        self.lib = None          # {"items": {key: {...}}, "synced": t}
        self._index = None       # built lazily for matching
        self.lock = threading.Lock()

    # ---- library on disk -------------------------------------------------------------
    def load(self):
        if self.lib is None:
            try:
                with open(os.path.join(zot_dir(), "library.json"), encoding="utf-8") as fh:
                    self.lib = json.load(fh)
            except Exception:
                self.lib = {"items": {}, "synced": None}
        return self.lib

    def text(self, key):
        try:
            with open(os.path.join(zot_dir(), "text", key + ".txt"), encoding="utf-8") as fh:
                return fh.read()
        except OSError:
            return ""

    # ---- sync --------------------------------------------------------------------------
    def start(self):
        with self.lock:
            if self.state["running"]:
                return
            self.state = {"running": True, "msg": "Connecting to Zotero…", "done": 0, "total": 0, "error": None}
        threading.Thread(target=self._sync, daemon=True).start()

    def _sync(self):
        z = dict(zot_settings(self.s))
        try:
            raw, how = zot_fetch_items(self.s, z, lambda m: self.state.update(msg=m))
            z["_via_db"] = how.startswith("Zotero's database")
            items, children = {}, collections.defaultdict(list)
            for r in raw:
                d = r.get("data", r)
                t = d.get("itemType")
                if t in ("attachment", "note", "annotation"):
                    if d.get("parentItem"):
                        children[d["parentItem"]].append(d)
                        continue
                    if t != "attachment":
                        continue
                items[d["key"]] = {
                    "key": d["key"], "type": t, "title": d.get("title", ""),
                    "creators": [{"lastName": c.get("lastName") or c.get("name", ""),
                                  "firstName": c.get("firstName", ""), "creatorType": c.get("creatorType")}
                                 for c in d.get("creators", [])],
                    "year": _year(d.get("date")), "journal": d.get("publicationTitle") or d.get("bookTitle", ""),
                    "doi": d.get("DOI", ""), "url": d.get("url", ""), "abstract": d.get("abstractNote", ""),
                    "contentType": d.get("contentType"), "library": r.get("library", {}).get("type", "user")}
            for it in items.values():
                it["cite"] = _cite_label(it)
            self.state["total"] = len(items)
            tdir = os.path.join(zot_dir(), "text")
            for n, (key, it) in enumerate(items.items()):
                self.state.update(msg=f"Reading full text… {it['cite']}", done=n)
                parts = [it["title"], it["abstract"]]
                atts = list(children.get(key, []))
                if it["type"] == "attachment":
                    atts.append({"key": key, "itemType": "attachment", "contentType": it.get("contentType")})
                ft_chars = 0
                for c in atts:
                    if c.get("itemType") == "note":
                        parts.append(_strip_html(c.get("note")))
                        continue
                    if c.get("itemType") != "attachment":
                        continue
                    txt = self._fulltext(z, c["key"])
                    if txt:
                        parts.append(txt)
                        ft_chars += len(txt)
                it["fulltext_chars"] = ft_chars
                it["has_fulltext"] = ft_chars > 200
                with open(os.path.join(tdir, key + ".txt"), "w", encoding="utf-8") as fh:
                    fh.write(_norm_text("\n\n".join(p for p in parts if p)))
            lib = {"items": items, "synced": time.time(), "mode": z.get("mode"), "via": how}
            with open(os.path.join(zot_dir(), "library.json"), "w", encoding="utf-8") as fh:
                json.dump(lib, fh)
            self.lib, self._index = lib, None
            nft = sum(1 for i in items.values() if i["has_fulltext"])
            self.state.update(running=False, msg=f"{len(items)} references, {nft} with full text (read from {how})",
                              done=len(items))
            self.s.log_event(f"Zotero synced: {len(items)} references ({nft} with full text)", "good")
        except Exception as e:
            self.state.update(running=False, error=str(e), msg="")
            self.s.log_event(f"Zotero sync failed: {e}", "bad")

    def _fulltext(self, z, att_key):
        if z.get("_via_db"):
            return self._ftcache(z, att_key)
        try:
            data, _ = _zot_get(z, f"/items/{att_key}/fulltext")
            if data and data.get("content"):
                return data["content"]
        except Exception:
            pass
        return self._ftcache(z, att_key)

    def _ftcache(self, z, att_key):
        # Zotero's own text cache next to the attachment (desktop data folder)
        for name in (".zotero-ft-cache",):
            p = os.path.join(z.get("data_dir") or "", "storage", att_key, name)
            if os.path.isfile(p):
                try:
                    with open(p, encoding="utf-8", errors="replace") as fh:
                        return fh.read()
                except OSError:
                    pass
        return ""

    # ---- matching index ----------------------------------------------------------------
    def index(self):
        if self._index is not None:
            return self._index
        lib = self.load()
        texts, nums, by_author = {}, collections.defaultdict(list), collections.defaultdict(list)
        doc_freq = collections.Counter()
        for key, it in lib["items"].items():
            t = self.text(key)
            texts[key] = t
            low = t.lower()
            doc_freq.update(set(re.findall(r"[a-z][a-z0-9]{2,}", low)))
            for m in _NUM.finditer(t):
                tok = m.group(1)
                try:
                    v = float(tok.replace(",", "").replace("·", "."))
                except ValueError:
                    continue
                exp = m.group(2) or m.group(3)
                if exp:
                    try:
                        v *= 10 ** int(re.sub(r"[\s−–]", lambda x: "-" if x.group(0) in "−–" else "", exp))
                    except ValueError:
                        continue
                n = _sig_figs(tok)
                if v == 0 or n < 2:
                    continue
                nums[(n, f"{v:.{n}g}")].append((key, m.start(), m.end()))
            for c in it.get("creators", []):
                ln = _fold(c.get("lastName", ""))
                if ln:
                    by_author[(ln, it.get("year", ""))].append(key)
            fa = it.get("creators") and _fold(it["creators"][0].get("lastName", ""))
            if fa:
                by_author[("__first__" + fa, it.get("year", ""))].append(key)
        self._index = {"texts": texts, "nums": nums, "by_author": by_author, "df": doc_freq,
                       "n": max(1, len(lib["items"]))}
        return self._index


_FOLD = str.maketrans("àáâãäåçèéêëìíîïñòóôõöøùúûüýÿšžłńćśźż", "aaaaaaceeeeiiiinoooooouuuuyyszlncszz")


def _fold(s):
    return (s or "").lower().translate(_FOLD).replace("ß", "ss")


def _keywords(name, label, desc):
    words = re.findall(r"[A-Za-z][A-Za-z0-9]+", re.sub(r"([a-z])([A-Z])", r"\1 \2", name.replace("_", " ")))
    words += re.findall(r"[A-Za-z][A-Za-z0-9\-]+", label or "")
    out = []
    for w in words:
        lw = w.lower().strip("-")
        if len(lw) < 3 and not re.search(r"\d", lw):
            continue
        if lw in ZOT_STOP:
            continue
        if lw not in out:
            out.append(lw)
    return out[:12]


def _variants(v):
    """(sigfigs, key, how) for the ways a paper might print this value."""
    out = []
    if v == 0 or not math.isfinite(v):
        return out
    for n in (2, 3, 4, 5, 6):
        out.append((n, f"{v:.{n}g}", ""))
    if 0 < abs(v) < 1:
        p = v * 100
        for n in (2, 3, 4):
            out.append((n, f"{p:.{n}g}", "as %"))
    return out


def _code_context(code_text, name):
    """Lines of the steppable code that mention the parameter, plus the comment lines around
    the place its value is read - that is where most citations live."""
    if not code_text:
        return ""
    lines = code_text.splitlines()
    out = []
    for i, ln in enumerate(lines):
        if f"'{name}'" in ln or f'"{name}"' in ln or re.search(rf"\b{re.escape(name)}\b", ln):
            out.extend(lines[max(0, i - 2): i + 4])
            if len(out) > 60:
                break
    return "\n".join(out)


def find_sources(s, params, code_text, sbml_notes):
    """params: [{key, src, name, value, units, desc}] -> {key: [candidate, ...]}"""
    zs = s.zotero
    ix = zs.index()
    lib = zs.load()["items"]
    out = {}
    for p in params:
        try:
            v = float(p["value"])
        except (TypeError, ValueError):
            continue
        g = GLOSSARY.get(p["name"], {})
        label = g.get("name", "")
        ctx_text = " ".join([p.get("desc") or "", g.get("desc", ""), sbml_notes.get(p["name"], ""),
                             _code_context(code_text, p["name"])])
        cands = {}

        def add(key, score, ev):
            c = cands.setdefault(key, {"key": key, "score": 0.0, "evidence": []})
            c["score"] += score
            if len(c["evidence"]) < 4:
                c["evidence"].append(ev)

        # (a) references cited next to the parameter
        cited, missing = set(), []
        for m in _CITE.finditer(ctx_text):
            au, yr = m.group(1), m.group(2)
            if au in _NOT_AUTHOR:
                continue
            fa = _fold(au)
            hits = ix["by_author"].get(("__first__" + fa, yr)) or ix["by_author"].get((fa, yr)) or []
            label_c = f"{au} {yr}"
            if not hits and label_c not in missing:
                missing.append(label_c)
            for k in hits[:3]:
                if k in cited:
                    continue
                cited.add(k)
                where = ("its description" if m.group(0) in (p.get("desc") or "") + g.get("desc", "")
                         else "the code or SBML notes next to it")
                add(k, 60.0, {"type": "cited", "text": f"“{m.group(0).strip().rstrip(')').strip()}” is cited in {where}"})
        # (b) the value printed in the paper near words that describe the parameter
        kws = _keywords(p["name"], label, p.get("desc"))
        best_val = {}
        for n, key, how in _variants(v):
            for item, a, b in ix["nums"].get((n, key), [])[:400]:
                t = ix["texts"][item]
                win = t[max(0, a - 260): b + 260].lower()
                found = [k for k in kws if k in win]
                spec = [k for k in found if (ix["df"].get(k, 0) / ix["n"] < 0.25 if ix["n"] >= 20 else len(k) >= 6)
                        or re.search(r"\d", k)]
                if n <= 2 and not found:
                    continue
                score = (3.0 if n >= 3 else 1.6) * (1 + 1.6 * len(spec) + 0.5 * (len(found) - len(spec)))
                if how:
                    score *= 0.6
                if item in cited:
                    score *= 1.5
                if score > best_val.get(item, (0,))[0]:
                    snip = t[max(0, a - 160): b + 160].replace("\n", " ")
                    best_val[item] = (score, {"type": "value", "text": f"value {t[a:b]}{' (' + how + ')' if how else ''} found"
                                              + (f" near “{'”, “'.join(found[:4])}”" if found else ""),
                                              "snippet": snip, "hit": t[a:b]})
        for item, (score, ev) in best_val.items():
            add(item, score, ev)
        ranked = sorted(cands.values(), key=lambda c: -c["score"])[:6]
        for c in ranked:
            it = lib.get(c["key"], {})
            c.update({"cite": it.get("cite", c["key"]), "title": it.get("title", ""), "doi": it.get("doi", ""),
                      "journal": it.get("journal", ""), "has_fulltext": it.get("has_fulltext", False),
                      "score": round(c["score"], 1),
                      "confidence": "high" if c["score"] >= 60 else "medium" if c["score"] >= 4 else "low"})
        if ranked or missing:
            out[p["key"]] = ranked
            if missing:
                out.setdefault("__missing__", {})[p["key"]] = missing
    return out


def _sources_path(s):
    return s.proj.p(SOURCES_FILE)


def load_sources(s):
    try:
        with open(_sources_path(s), encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return {}


def save_sources(s, data):
    tmp = _sources_path(s) + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=1, ensure_ascii=False)
    os.replace(tmp, _sources_path(s))


def _sbml_notes(path):
    """{parameter id: text of its notes/annotation} from the SBML (citations often live there)."""
    out = {}
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            txt = fh.read()
    except OSError:
        return out
    for m in re.finditer(r"<parameter\b[^>]*\bid=\"([^\"]+)\"[^>]*?(?:/>|>(.*?)</parameter>)", txt, re.S):
        if m.group(2):
            out[m.group(1)] = _strip_html(m.group(2))
    # XML comments just before a parameter often hold the citation too
    for m in re.finditer(r"<!--(.*?)-->\s*<parameter\b[^>]*\bid=\"([^\"]+)\"", txt, re.S):
        out[m.group(2)] = (out.get(m.group(2), "") + " " + m.group(1)).strip()
    return out


def _all_params(s):
    p = s.proj
    out = []
    for x in parse_pdict(p.p("pDictBilirubin.csv")):
        out.append({"key": "pdict|" + x["name"], "src": "pdict", "name": x["name"], "value": x["value"],
                    "units": x.get("units", ""), "desc": x.get("desc", "")})
    for x in parse_sbml_params(p.p("Bilirubin_Metabolism_V2.xml")):
        out.append({"key": "sbml|" + x["name"], "src": "sbml", "name": x["name"], "value": x["value"],
                    "units": "", "desc": x.get("label") if x.get("label") != x["name"] else ""})
    return out


# ---- routes ---------------------------------------------------------------------------
@route("GET", "zotero")
def api_zotero(s, q, b):
    z = zot_settings(s)
    lib = s.zotero.load()
    items = lib.get("items", {})
    return {"settings": {k: (v if k != "api_key" else ("•" * 8 if v else "")) for k, v in z.items()},
            "state": s.zotero.state, "synced": lib.get("synced"), "n_items": len(items),
            "n_fulltext": sum(1 for i in items.values() if i.get("has_fulltext")),
            "data_dir_ok": os.path.isdir(os.path.join(z.get("data_dir") or "", "storage"))}


@route("POST", "zotero/settings")
def api_zotero_settings(s, q, b):
    z = zot_settings(s)
    for k in ("mode", "user_id", "data_dir"):
        if k in b:
            z[k] = (b[k] or "").strip()
    if b.get("api_key") and "•" not in b["api_key"]:
        z["api_key"] = b["api_key"].strip()
    save_settings(s.settings)


@route("POST", "zotero/test")
def api_zotero_test(s, q, b):
    z = zot_settings(s)
    api_err = None
    try:
        data, total = _zot_get(z, "/items/top?format=json&limit=1")
        if data is not None:
            return {"ok": True, "via": "zotero.org" if z.get("mode") == "web" else "the Zotero app",
                    "total": total, "first": (data[0]["data"].get("title") if data else None)}
        api_err = "the Zotero app answered but has no local API (Zotero 7 or newer is needed for it)"
    except ZotUnreachable as e:
        api_err = str(e)
    if z.get("mode") == "web":
        raise RuntimeError(api_err)
    if zot_db_path(z):
        raw = zot_db_items(s, z)
        top = [r for r in raw if not r["data"].get("parentItem") and r["data"].get("itemType") not in ("attachment", "note", "annotation")]
        return {"ok": True, "via": "Zotero's database file", "total": len(top),
                "first": top[0]["data"].get("title") if top else None, "note": api_err}
    run = zot_running()
    hint = ("Zotero is running, so turn on Settings > Advanced > 'Allow other applications on this computer "
            "to communicate with Zotero', or set the data folder below." if run else
            "Open Zotero (7 or newer), or set the Zotero data folder below so Studio can read the library directly.")
    raise RuntimeError(f"Couldn't reach Zotero ({api_err}) and zotero.sqlite isn't in the data folder. {hint}")


@route("POST", "zotero/sync")
def api_zotero_sync(s, q, b):
    s.zotero.start()


@route("GET", "zotero/matches")
def api_zotero_matches(s, q, b):
    if not s.zotero.load().get("items"):
        return {"matches": {}, "sources": load_sources(s), "empty": True}
    try:
        with open(s.proj.p("BilirubinLobuleSteppables.py"), encoding="utf-8", errors="replace") as fh:
            code = fh.read()
    except OSError:
        code = ""
    params = _all_params(s)
    key = (s.zotero.load().get("synced"), mtime(s.proj.p("pDictBilirubin.csv")),
           mtime(s.proj.p("Bilirubin_Metabolism_V2.xml")), mtime(s.proj.p("BilirubinLobuleSteppables.py")))
    cache = getattr(s, "_zot_match_cache", None)
    if not cache or cache[0] != key:
        m = find_sources(s, params, code, _sbml_notes(s.proj.p("Bilirubin_Metabolism_V2.xml")))
        s._zot_match_cache = (key, m)
    src = load_sources(s)
    m = {}
    missing = s._zot_match_cache[1].get("__missing__", {})
    for k, cands in s._zot_match_cache[1].items():
        if k == "__missing__":
            continue
        rej = set(src.get(k, {}).get("rejected", []))
        m[k] = [c for c in cands if c["key"] not in rej]
    return {"matches": m, "missing": missing, "sources": src, "n_params": len(params)}


@route("POST", "zotero/confirm")
def api_zotero_confirm(s, q, b):
    """b: {param, item, action: confirm|reject|clear, note}"""
    src = load_sources(s)
    e = src.setdefault(b["param"], {})
    act = b.get("action")
    if act == "confirm":
        it = s.zotero.load()["items"].get(b["item"], {})
        e.update({"item": b["item"], "cite": it.get("cite", b.get("cite", "")), "title": it.get("title", ""),
                  "doi": it.get("doi", ""), "journal": it.get("journal", ""), "note": b.get("note", e.get("note", "")),
                  "confirmed": time.time()})
    elif act == "reject":
        e.setdefault("rejected", [])
        if b["item"] not in e["rejected"]:
            e["rejected"].append(b["item"])
        if e.get("item") == b["item"]:
            for k in ("item", "cite", "title", "doi", "journal", "confirmed"):
                e.pop(k, None)
    elif act == "clear":
        for k in ("item", "cite", "title", "doi", "journal", "confirmed"):
            e.pop(k, None)
    elif act == "note":
        e["note"] = b.get("note", "")
    save_sources(s, src)
    return e


@route("POST", "zotero/open")
def api_zotero_open(s, q, b):
    err = open_path(f"zotero://select/library/items/{b['item']}")
    if err:
        raise RuntimeError(err)


@route("GET", "zotero/provenance")
def api_zotero_provenance(s, q, b):
    """Rows for a provenance table: every parameter, its value and confirmed / suggested source."""
    src = load_sources(s)
    m = getattr(s, "_zot_match_cache", (None, {}))[1]
    miss = m.get("__missing__", {})
    rows = []
    for p in _all_params(s):
        e = src.get(p["key"], {})
        best = (m.get(p["key"]) or [{}])[0]
        rows.append({"file": "pDict" if p["src"] == "pdict" else "SBML", "code": p["name"],
                     "name": GLOSSARY.get(p["name"], {}).get("name", ""), "value": p["value"],
                     "units": p["units"] or GLOSSARY.get(p["name"], {}).get("unit", ""),
                     "confirmed_source": e.get("cite", ""), "doi": e.get("doi", ""), "title": e.get("title", ""),
                     "note": e.get("note", ""),
                     "suggested_source": "" if e.get("cite") else best.get("cite", ""),
                     "suggestion_confidence": "" if e.get("cite") else best.get("confidence", ""),
                     "cited_not_in_zotero": "; ".join(miss.get(p["key"], []))})
    return {"rows": rows}


# =========================================================================================
# Google Drive auto-save
#   Copies each regular run's results and simulation files to a Google Drive folder:
#   while a run is going (every few minutes), once more when it ends, and on demand.
#   Two ways to reach Drive:
#     * "folder": a folder inside Google Drive for desktop (e.g. G:\My Drive\...). Studio
#       copies files there and the Drive app uploads them. No sign-in, works offline.
#     * "google": direct upload through the Drive API with the user's own OAuth client
#       (Desktop app). Scope drive.file: Studio can only see the files it creates.
#   Only files that changed since the last save are copied/uploaded.
# =========================================================================================
DRIVE_SCOPE = "https://www.googleapis.com/auth/drive.file"
DRIVE_AUTH_URL = "https://accounts.google.com/o/oauth2/v2/auth"
DRIVE_TOKEN_URL = "https://oauth2.googleapis.com/token"
DRIVE_API = "https://www.googleapis.com/drive/v3"
DRIVE_UPLOAD = "https://www.googleapis.com/upload/drive/v3"
DRIVE_FOLDER_MIME = "application/vnd.google-apps.folder"
# results + the files that define the run (same idea as "Slim down" keeps)
DRIVE_KEEP = ["*diag*.csv", "*diag*.txt", "DIAG_*", "zonation_map*.csv", "hep_debug.txt",
              "pDict*.csv", "*.xml", "*.py", "*.cc3d", "*.json"]
DRIVE_SKIP_DIRS = {"__pycache__", "cc3d_output", "screenshot_data", "_studio_backups"}
DRIVE_MODEL_PATS = ["*.py", "*.xml", "pDict*.csv", "parameter_sources.json", "*.cc3d"]


def drive_settings(s):
    d = s.settings.setdefault("drive", {})
    d.setdefault("enabled", False)
    d.setdefault("mode", "folder")
    d.setdefault("folder", "")
    d.setdefault("interval_min", 10)
    d.setdefault("snapshots", False)
    d.setdefault("inputs", False)
    d.setdefault("model", True)
    d.setdefault("root_name", "Bilirubin Studio")
    return d


def drive_detect_folders():
    """Where Google Drive for desktop puts 'My Drive' on this computer."""
    out = []
    if IS_WIN:
        for L in "DEFGHIJKLMNOPQRSTUVWXYZ":
            for sub in ("My Drive", "Mi unidad", "Meine Ablage", "Mon Drive"):
                p = f"{L}:\\{sub}"
                try:
                    if os.path.isdir(p):
                        out.append(p)
                except OSError:
                    pass
    home = os.path.expanduser("~")
    for p in [os.path.join(home, "Google Drive", "My Drive"), os.path.join(home, "Google Drive"),
              os.path.join(home, "My Drive")] + glob.glob(os.path.join(
                  home, "Library", "CloudStorage", "GoogleDrive-*", "My Drive")):
        if os.path.isdir(p) and p not in out:
            out.append(p)
    return out


def _drive_state_path():
    return os.path.join(os.path.dirname(settings_file()), "drive_state.json")


class DriveError(RuntimeError):
    pass


class DriveSync:
    def __init__(self, studio):
        self.s = studio
        self.lock = threading.RLock()
        self.queue = []                 # [(kind, id, final)]
        self.working = None             # text shown while busy
        self.current = None             # key of the job being done
        self._next_tick = 0
        self.thread = None
        self.last_error = None
        self.last_ok = None             # (time, text)
        self._fail_until = {}           # key -> time before which we don't retry
        self._next_model_check = 0
        self._oauth = {}                # state -> {verifier, redirect}
        self.state = self._load_state()

    # ---- persistent state (what has been saved where) -------------------------------
    def _load_state(self):
        try:
            with open(_drive_state_path(), encoding="utf-8") as fh:
                st = json.load(fh)
        except Exception:
            st = {}
        st.setdefault("runs", {})
        st.setdefault("ids", {})
        return st

    def _save_state(self):
        p = _drive_state_path()
        tmp = p + ".tmp"
        try:
            with self.lock:
                data = json.dumps(self.state)
            with open(tmp, "w", encoding="utf-8") as fh:
                fh.write(data)
            os.replace(tmp, p)
        except OSError:
            pass

    def target_key(self):
        """Saved-file records belong to one destination; changing it starts afresh."""
        d = drive_settings(self.s)
        if d["mode"] == "google":
            return "google:" + (d.get("root_id") or "")
        return "folder:" + os.path.normcase(os.path.abspath(d.get("folder") or "."))

    def _rec(self, key):
        with self.lock:
            tk = self.target_key()
            if self.state.get("target") != tk:
                self.state = {"target": tk, "runs": {}, "ids": {}}
            return self.state["runs"].setdefault(key, {"files": {}})

    # ---- configuration ---------------------------------------------------------------
    def ready(self):
        d = drive_settings(self.s)
        if d["mode"] == "google":
            return bool((d.get("token") or {}).get("refresh_token") and d.get("root_id"))
        f = d.get("folder")
        return bool(f) and (os.path.isdir(f) or os.path.isdir(os.path.dirname(os.path.normpath(f))))

    def describe(self):
        d = drive_settings(self.s)
        if d["mode"] == "google":
            return f"Google Drive folder '{d.get('root_name')}'" + (
                f" ({d.get('email')})" if d.get("email") else "")
        return d.get("folder") or "?"

    def link(self):
        d = drive_settings(self.s)
        if d["mode"] == "google" and d.get("root_id"):
            return f"https://drive.google.com/drive/folders/{d['root_id']}"
        return None

    # ---- scheduling (called from the supervisor loop every second) -------------------
    def tick(self):
        d = drive_settings(self.s)
        if not d.get("enabled") or not self.ready():
            return
        now = time.time()
        if now < self._next_tick:
            return
        self._next_tick = now + 15
        interval = max(1.0, float(d.get("interval_min") or 10)) * 60
        since = d.get("since") or 0
        reg = self.s.regular
        with reg.lock:
            active = set(reg.jobs) | set(reg.preparing)
        for rid in reg.ids():
            if self._fail_until.get(rid, 0) > now:
                continue
            m = reg.meta(rid) or {}
            if m.get("imported") or rid in reg.preparing or not m.get("started"):
                continue
            rec = self.state["runs"].get(rid) if self.state.get("target") == self.target_key() else None
            if (m.get("created") or 0) < since and not rec:
                continue        # older runs only once you've saved them ("Save all existing runs")
            running, end_sig = self._run_state(rid, m, active, now)
            if running:
                if not rec or now - rec.get("last", 0) > interval:
                    self.enqueue("run", rid, False)
            elif not rec or rec.get("final") != end_sig:
                self.enqueue("run", rid, True)
        if d.get("model") and now > self._next_model_check and self.s.proj:
            self._next_model_check = now + 60
            if self._fail_until.get("_model", 0) <= now:
                self.enqueue("model", "_model", False)
        self._kick()

    def _run_state(self, rid, m, active, now):
        """(still running?, signature of the finished run). Runs started before Studio was
        restarted aren't in jobs, so fall back to the log: recently written and not finished."""
        stdout = os.path.join(self.s.regular.run_dir(rid), "cc3d_stdout.txt")
        mt = mtime(stdout) or 0
        if rid in active:
            return True, None
        if m.get("ended"):
            return False, m["ended"]
        if not m.get("stopped") and mt > now - 900 and "SIMULATION FINISHED" not in tail_text(stdout, 3000):
            return True, None
        return False, int(mt)

    def enqueue(self, kind, key, final):
        with self.lock:
            for i, (k, kk, f) in enumerate(self.queue):
                if kk == key:
                    if final and not f:
                        self.queue[i] = (k, kk, True)
                    return
            if self.current == key:
                if final:
                    self.queue.append((kind, key, final))
                return
            self.queue.append((kind, key, final))

    def _kick(self):
        with self.lock:
            if self.thread and self.thread.is_alive():
                return
            if not self.queue:
                return
            self.thread = threading.Thread(target=self._worker, daemon=True)
            self.thread.start()

    def busy(self):
        with self.lock:
            return bool(self.queue) or bool(self.thread and self.thread.is_alive())

    def _worker(self):
        while True:
            with self.lock:
                if not self.queue:
                    self.working = None
                    return
                kind, key, final = self.queue.pop(0)
                self.current = key
                self.working = key
            try:
                if kind == "model":
                    n, nb = self.sync_model()
                    if n:
                        self.last_ok = (time.time(), f"model files ({n} changed)")
                else:
                    n, nb, total = self.sync_run(key, final)
                    m = self.s.regular.meta(key) or {}
                    if final:
                        self.s.log_event(f"Saved run '{m.get('name', key)}' to Google Drive "
                                         f"({total} files, {n} updated)", "good")
                    self.last_ok = (time.time(), f"run '{m.get('name', key)}'" + (" (final)" if final else ""))
                self.last_error = None
                self._fail_until.pop(key, None)
            except Exception as e:
                msg = str(e) or e.__class__.__name__
                first = self.last_error != msg
                self.last_error = msg
                self._fail_until[key] = time.time() + 300
                if first:
                    self.s.log_event(f"Google Drive save failed: {msg}", "bad")
                    self.s.notice(f"Google Drive save failed: {msg}", "bad")
            finally:
                self.current = None
                self._save_state()

    # ---- what to save -------------------------------------------------------------------
    def _run_files(self, rid):
        d = drive_settings(self.s)
        rd = self.s.regular.run_dir(rid)
        out = []
        for f in ("studio_run.json", "cc3d_stdout.txt"):
            p = os.path.join(rd, f)
            if os.path.isfile(p):
                out.append((f, p))
        pd = os.path.join(rd, "project")
        if not os.path.isdir(pd):
            return out
        for root, dirs, files in os.walk(pd):
            dirs[:] = [x for x in dirs if x not in DRIVE_SKIP_DIRS
                       and (d.get("inputs") or not x.lower().startswith("csv_"))
                       and (x != "studio_snapshots" or d.get("snapshots"))]
            in_snaps = os.path.basename(root) == "studio_snapshots"
            for f in files:
                if f.startswith((".~lock", "~$")) or f.endswith((".tmp", ".pyc")) or f == "_settings.sqlite":
                    continue
                if in_snaps or d.get("inputs") or any(fnmatch.fnmatch(f, pat) for pat in DRIVE_KEEP):
                    p = os.path.join(root, f)
                    out.append((os.path.relpath(p, rd).replace(os.sep, "/"), p))
        return out

    def _model_files(self):
        p = self.s.proj
        out = []
        for root, pats in ((p.sim_dir, DRIVE_MODEL_PATS), (p.project_dir, ["*.cc3d"])):
            try:
                names = sorted(os.listdir(root))
            except OSError:
                continue
            for f in names:
                fp = os.path.join(root, f)
                if os.path.isfile(fp) and any(fnmatch.fnmatch(f, pat) for pat in pats) \
                        and "before_" not in f and ".backup" not in f:
                    rel = (f if root == p.project_dir else os.path.basename(p.sim_dir) + "/" + f)
                    out.append((rel, fp))
        return out

    @staticmethod
    def _sig(path):
        try:
            st = os.stat(path)
            return [st.st_size, int(st.st_mtime)]
        except OSError:
            return None

    # ---- folder names ----------------------------------------------------------------
    @staticmethod
    def _safe_name(text):
        """A folder name Windows and Google Drive both accept."""
        t = str(text).replace(":", " -")
        t = re.sub(r"[\\/]+", "-", t)
        t = re.sub(r'[*?"<>|\x00-\x1f]+', "", t).strip().rstrip(". ")
        return re.sub(r"\s+", " ", t)[:120] or "run"

    def run_folder(self, rid):
        """Each run's own folder: '<date> <time> <run name>', e.g.
        '2026-11-02 12-07 Gilbert's Steady State 2'. Chosen the first time the run is
        saved and kept, so renaming a run later never splits it over two folders."""
        rec = self._rec(rid)
        if rec.get("folder"):
            return rec["folder"]
        if rec.get("files"):                 # saved by an earlier version under its id
            rec["folder"] = rid
            return rid
        m = self.s.regular.meta(rid) or {}
        when = m.get("created") or m.get("started")
        stamp = dt.datetime.fromtimestamp(when).strftime("%Y-%m-%d %H-%M") if when else rid[:13]
        base = self._safe_name(f"{stamp} {m.get('name') or rid}")
        with self.lock:
            used = {v.get("folder") for k, v in self.state.get("runs", {}).items() if k != rid}
        name, i = base, 2
        while name in used:
            name, i = f"{base} ({i})", i + 1
        rec["folder"] = name
        return name

    def folder_of(self, rid):
        rec = self.state.get("runs", {}).get(rid) if self.state.get("target") == self.target_key() else None
        return (rec or {}).get("folder") or rid

    # ---- the two kinds of job --------------------------------------------------------
    def sync_run(self, rid, final=False):
        files = self._run_files(rid)
        rec = self._rec(rid)
        n, nb = self._push(self.run_folder(rid), files, rec["files"])
        rec["last"] = time.time()
        if final:
            m = self.s.regular.meta(rid) or {}
            rec["final"] = self._run_state(rid, m, set(), time.time())[1]
        return n, nb, len(files)

    def sync_model(self):
        rec = self._rec("_model")
        n, nb = self._push("_Current model", self._model_files(), rec["files"])
        rec["last"] = time.time()
        return n, nb

    def _push(self, top, files, done):
        d = drive_settings(self.s)
        n = nb = 0
        for rel, src in files:
            sig = self._sig(src)
            if not sig or done.get(rel) == sig:
                continue
            with self.lock:
                self.working = f"{top}: {rel}"
            if d["mode"] == "google":
                self._api_put(f"{top}/{rel}", src)
            else:
                self._copy(os.path.join(d["folder"], top, *rel.split("/")), src)
            done[rel] = sig
            n += 1
            nb += sig[0]
        return n, nb

    @staticmethod
    def _copy(dst, src):
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        tmp = dst + ".studio-tmp"
        shutil.copyfile(src, tmp)
        try:
            shutil.copystat(src, tmp)
        except OSError:
            pass
        os.replace(tmp, dst)

    # ---- Google Drive API (stdlib only) ------------------------------------------------
    def _http(self, method, url, data=None, headers=None, auth=True, want="json"):
        h = dict(headers or {})
        if auth:
            h["Authorization"] = "Bearer " + self._access_token()
        for attempt in range(4):
            req = urllib.request.Request(url, data=data, method=method, headers=h)
            try:
                with urllib.request.urlopen(req, timeout=120) as r:
                    if want == "location":
                        return r.headers.get("Location")
                    body = r.read()
                    return json.loads(body.decode("utf-8")) if body else {}
            except urllib.error.HTTPError as e:
                msg = e.reason
                try:
                    detail = json.loads(e.read().decode("utf-8"))
                    err = detail.get("error")
                    if isinstance(err, dict):
                        msg = err.get("message") or msg
                    elif err:
                        msg = f"{err}: {detail.get('error_description', '')}".rstrip(": ")
                except Exception:
                    pass
                if e.code == 401 and auth and attempt == 0:
                    drive_settings(self.s).get("token", {}).pop("access_token", None)
                    h["Authorization"] = "Bearer " + self._access_token()
                    continue
                if e.code in (429, 500, 502, 503, 504) and attempt < 3:
                    time.sleep(2 ** attempt * 2)
                    continue
                raise DriveError(f"Google Drive: {msg} (HTTP {e.code})")
            except urllib.error.URLError as e:
                if attempt < 3:
                    time.sleep(2 ** attempt * 2)
                    continue
                raise DriveError(f"can't reach Google ({e.reason}); will retry")

    def _access_token(self):
        d = drive_settings(self.s)
        tok = d.get("token") or {}
        if tok.get("access_token") and tok.get("expiry", 0) > time.time() + 60:
            return tok["access_token"]
        if not tok.get("refresh_token"):
            raise DriveError("not signed in to Google: open Google Drive settings and connect")
        body = urllib.parse.urlencode({"client_id": d.get("client_id", ""),
                                       "client_secret": d.get("client_secret", ""),
                                       "refresh_token": tok["refresh_token"],
                                       "grant_type": "refresh_token"}).encode()
        try:
            r = self._http("POST", DRIVE_TOKEN_URL, body,
                           {"Content-Type": "application/x-www-form-urlencoded"}, auth=False)
        except DriveError as e:
            if "invalid_grant" in str(e) or "expired" in str(e).lower() or "revoked" in str(e):
                raise DriveError("Google sign-in expired or was revoked: reconnect in Google Drive settings")
            raise
        tok["access_token"] = r["access_token"]
        tok["expiry"] = time.time() + float(r.get("expires_in", 3600))
        d["token"] = tok
        save_settings(self.s.settings)
        return tok["access_token"]

    @staticmethod
    def _q(s):
        return s.replace("\\", "\\\\").replace("'", "\\'")

    def _folder_id(self, path):
        """Drive folder id for 'a/b/c' under the root folder, creating folders as needed."""
        d = drive_settings(self.s)
        ids = self.state.setdefault("ids", {})
        parent = d["root_id"]
        cur = ""
        for part in [x for x in path.split("/") if x]:
            cur = f"{cur}/{part}" if cur else part
            fid = ids.get("d:" + cur)
            if not fid:
                q = (f"name = '{self._q(part)}' and '{parent}' in parents and "
                     f"mimeType = '{DRIVE_FOLDER_MIME}' and trashed = false")
                r = self._http("GET", f"{DRIVE_API}/files?" + urllib.parse.urlencode(
                    {"q": q, "fields": "files(id)", "spaces": "drive"}))
                if r.get("files"):
                    fid = r["files"][0]["id"]
                else:
                    meta = json.dumps({"name": part, "mimeType": DRIVE_FOLDER_MIME,
                                       "parents": [parent]}).encode()
                    fid = self._http("POST", f"{DRIVE_API}/files?fields=id", meta,
                                     {"Content-Type": "application/json"})["id"]
                ids["d:" + cur] = fid
            parent = fid
        return parent

    def _api_put(self, relpath, src):
        ids = self.state.setdefault("ids", {})
        folder, name = relpath.rsplit("/", 1)
        with open(src, "rb") as fh:
            data = fh.read()
        fid = ids.get("f:" + relpath)
        if not fid:
            parent = self._folder_id(folder)
            q = f"name = '{self._q(name)}' and '{parent}' in parents and trashed = false"
            r = self._http("GET", f"{DRIVE_API}/files?" + urllib.parse.urlencode(
                {"q": q, "fields": "files(id)", "spaces": "drive"}))
            fid = r["files"][0]["id"] if r.get("files") else None
        hdr = {"Content-Type": "application/json; charset=UTF-8",
               "X-Upload-Content-Type": "application/octet-stream",
               "X-Upload-Content-Length": str(len(data))}
        if fid:
            loc = self._http("PATCH", f"{DRIVE_UPLOAD}/files/{fid}?uploadType=resumable&fields=id",
                             b"{}", hdr, want="location")
        else:
            meta = json.dumps({"name": name, "parents": [self._folder_id(folder)]}).encode()
            loc = self._http("POST", f"{DRIVE_UPLOAD}/files?uploadType=resumable&fields=id",
                             meta, hdr, want="location")
        if not loc:
            raise DriveError("Google Drive didn't accept the upload")
        r = self._http("PUT", loc, data, {"Content-Type": "application/octet-stream"})
        ids["f:" + relpath] = r.get("id") or fid

    # ---- Google sign-in (OAuth for installed apps, loopback + PKCE) -------------------
    def oauth_start(self, port):
        import hashlib
        d = drive_settings(self.s)
        if not d.get("client_id") or not d.get("client_secret"):
            raise DriveError("paste the OAuth client ID and secret first")
        verifier = secrets.token_urlsafe(64)
        challenge = base64.urlsafe_b64encode(hashlib.sha256(verifier.encode()).digest()).decode().rstrip("=")
        state = secrets.token_urlsafe(24)
        redirect = f"http://127.0.0.1:{port}/oauth/drive"
        self._oauth = {state: {"verifier": verifier, "redirect": redirect, "t": time.time()}}
        return DRIVE_AUTH_URL + "?" + urllib.parse.urlencode({
            "client_id": d["client_id"], "redirect_uri": redirect, "response_type": "code",
            "scope": DRIVE_SCOPE, "code_challenge": challenge, "code_challenge_method": "S256",
            "state": state, "access_type": "offline", "prompt": "consent"})

    def oauth_finish(self, q):
        st = self._oauth.pop(q.get("state", ""), None)
        if not st or time.time() - st["t"] > 900:
            raise DriveError("this sign-in link has expired: start again from Studio")
        if q.get("error"):
            raise DriveError(f"Google sign-in was cancelled ({q['error']})")
        d = drive_settings(self.s)
        body = urllib.parse.urlencode({
            "code": q.get("code", ""), "client_id": d["client_id"], "client_secret": d["client_secret"],
            "redirect_uri": st["redirect"], "grant_type": "authorization_code",
            "code_verifier": st["verifier"]}).encode()
        r = self._http("POST", DRIVE_TOKEN_URL, body,
                       {"Content-Type": "application/x-www-form-urlencoded"}, auth=False)
        if not r.get("refresh_token"):
            raise DriveError("Google didn't return a refresh token; remove Studio's access at "
                             "myaccount.google.com/permissions and connect again")
        d["token"] = {"refresh_token": r["refresh_token"], "access_token": r["access_token"],
                      "expiry": time.time() + float(r.get("expires_in", 3600))}
        try:
            about = self._http("GET", f"{DRIVE_API}/about?fields=user")
            d["email"] = (about.get("user") or {}).get("emailAddress", "")
        except DriveError:
            d["email"] = ""
        self._ensure_root()
        if not d.get("since"):
            d["since"] = time.time()
        save_settings(self.s.settings)
        self.s.log_event(f"Connected Google Drive ({d.get('email') or 'account'})", "good")

    def _ensure_root(self):
        d = drive_settings(self.s)
        name = (d.get("root_name") or "Bilirubin Studio").strip()
        if d.get("root_id") and d.get("root_for") == name:
            try:
                r = self._http("GET", f"{DRIVE_API}/files/{d['root_id']}?fields=id,trashed")
                if not r.get("trashed"):
                    return d["root_id"]
            except DriveError:
                pass
        q = (f"name = '{self._q(name)}' and 'root' in parents and mimeType = '{DRIVE_FOLDER_MIME}' "
             f"and trashed = false")
        r = self._http("GET", f"{DRIVE_API}/files?" + urllib.parse.urlencode(
            {"q": q, "fields": "files(id)", "spaces": "drive"}))
        if r.get("files"):
            fid = r["files"][0]["id"]
        else:
            fid = self._http("POST", f"{DRIVE_API}/files?fields=id",
                             json.dumps({"name": name, "mimeType": DRIVE_FOLDER_MIME}).encode(),
                             {"Content-Type": "application/json"})["id"]
        d["root_id"], d["root_for"] = fid, name
        save_settings(self.s.settings)
        return fid

    def status(self, detect=False):
        d = drive_settings(self.s)
        runs = {}
        if self.state.get("target") == self.target_key():
            runs = {k: {"last": v.get("last"), "final": bool(v.get("final")), "files": len(v.get("files", {})),
                        "folder": v.get("folder") or k}
                    for k, v in self.state.get("runs", {}).items()}
        pub = {k: v for k, v in d.items() if k not in ("token", "client_secret")}
        pub["has_secret"] = bool(d.get("client_secret"))
        pub["connected"] = bool((d.get("token") or {}).get("refresh_token"))
        with self.lock:
            q = len(self.queue)
            working = self.working
        return {"settings": pub, "ready": self.ready(), "describe": self.describe(), "link": self.link(),
                "detected": drive_detect_folders() if detect else [], "working": working, "queued": q,
                "last_ok": self.last_ok, "last_error": self.last_error, "runs": runs}


@route("GET", "drive")
def api_drive(s, q, b):
    return s.drive.status(detect=bool(q.get("detect")))


@route("POST", "drive/settings")
def api_drive_settings(s, q, b):
    d = drive_settings(s)
    for k in ("enabled", "snapshots", "inputs", "model"):
        if k in b:
            d[k] = bool(b[k])
    if "mode" in b and b["mode"] in ("folder", "google"):
        d["mode"] = b["mode"]
    if "folder" in b:
        d["folder"] = (b["folder"] or "").strip().strip('"')
    if "interval_min" in b:
        d["interval_min"] = max(1, min(240, int(float(b["interval_min"] or 10))))
    if "root_name" in b:
        d["root_name"] = (b["root_name"] or "").strip() or "Bilirubin Studio"
    for k in ("client_id", "client_secret"):
        if b.get(k):
            d[k] = b[k].strip()
    if b.get("client_json"):
        try:
            cj = json.loads(b["client_json"])
            cj = cj.get("installed") or cj.get("web") or cj
            d["client_id"], d["client_secret"] = cj["client_id"], cj["client_secret"]
        except Exception:
            raise DriveError("that isn't the OAuth client JSON downloaded from Google Cloud")
    if d["mode"] == "folder" and d["folder"]:
        if not os.path.isdir(d["folder"]):
            try:
                os.makedirs(d["folder"], exist_ok=True)
            except OSError as e:
                raise DriveError(f"can't create {d['folder']}: {e}")
    if d.get("enabled") and not d.get("since"):
        d["since"] = time.time()
    save_settings(s.settings)
    if d["mode"] == "google" and d.get("root_id") and d.get("root_for") != d["root_name"] \
            and (d.get("token") or {}).get("refresh_token"):
        s.drive._ensure_root()
    return s.drive.status()


@route("POST", "drive/test")
def api_drive_test(s, q, b):
    d = drive_settings(s)
    if d["mode"] == "folder":
        f = d.get("folder")
        if not f or not os.path.isdir(f):
            raise DriveError("choose a folder first")
        probe = os.path.join(f, ".studio-write-test")
        with open(probe, "w") as fh:
            fh.write("ok")
        os.remove(probe)
        inside = any(os.path.normcase(f).startswith(os.path.normcase(x)) for x in drive_detect_folders())
        return {"ok": True, "text": "Studio can write there" + (
            " and it is inside Google Drive" if inside else
            ". It doesn't look like a Google Drive for desktop folder, so check that Drive syncs it")}
    s.drive._ensure_root()
    about = s.drive._http("GET", f"{DRIVE_API}/about?fields=user")
    return {"ok": True, "text": f"Connected as {(about.get('user') or {}).get('emailAddress', '?')}; "
                                f"saving into '{d.get('root_name')}'"}


@route("POST", "drive/browse")
def api_drive_browse(s, q, b):
    if not IS_WIN:
        raise DriveError("folder picker is only available on Windows: paste the path")
    start = (b.get("start") or "").replace("'", "''")
    ps = ("Add-Type -AssemblyName System.Windows.Forms;"
          "$o=New-Object System.Windows.Forms.Form -Property @{TopMost=$true;ShowInTaskbar=$false};"
          "$f=New-Object System.Windows.Forms.FolderBrowserDialog;"
          "$f.Description='Folder for Bilirubin Studio results';$f.ShowNewFolderButton=$true;"
          f"if('{start}' -ne '' -and (Test-Path -LiteralPath '{start}')){{$f.SelectedPath='{start}'}};"
          "if($f.ShowDialog($o) -eq 'OK'){[Console]::Out.Write($f.SelectedPath)}")
    r = subprocess.run(["powershell", "-NoProfile", "-STA", "-Command", ps], capture_output=True,
                       text=True, timeout=900, creationflags=NO_WINDOW)
    return {"path": (r.stdout or "").strip()}


@route("POST", "drive/connect")
def api_drive_connect(s, q, b):
    url = s.drive.oauth_start(getattr(s, "port", None) or PREFERRED_PORT)
    import webbrowser
    webbrowser.open(url)
    return {"url": url}


@route("POST", "drive/disconnect")
def api_drive_disconnect(s, q, b):
    d = drive_settings(s)
    tok = (d.get("token") or {}).get("refresh_token")
    d.pop("token", None)
    d.pop("email", None)
    d["enabled"] = False if d["mode"] == "google" else d["enabled"]
    save_settings(s.settings)
    if tok:
        try:
            urllib.request.urlopen(urllib.request.Request(
                "https://oauth2.googleapis.com/revoke?" + urllib.parse.urlencode({"token": tok}),
                data=b"", method="POST"), timeout=10).read()
        except Exception:
            pass
    s.log_event("Disconnected Google Drive", "info")
    return s.drive.status()


@route("POST", "drive/sync")
def api_drive_sync(s, q, b):
    if not s.drive.ready():
        raise DriveError("set up Google Drive first")
    ids = b.get("ids") or []
    if b.get("all"):
        ids = [r for r in s.regular.ids() if not (s.regular.meta(r) or {}).get("imported")]
    if not ids and not b.get("model_only"):
        with s.regular.lock:
            active = set(s.regular.jobs)
        ids = [r for r in s.regular.ids() if r in active] or s.regular.ids()[:1]
    with s.regular.lock:
        active = set(s.regular.jobs) | set(s.regular.preparing)
    now = time.time()
    for rid in ids:
        running = s.drive._run_state(rid, s.regular.meta(rid) or {}, active, now)[0]
        s.drive.enqueue("run", rid, not running)
    if drive_settings(s).get("model"):
        s.drive.enqueue("model", "_model", False)
    s.drive._kick()
    return {"queued": len(ids)}


@route("POST", "drive/open")
def api_drive_open(s, q, b):
    d = drive_settings(s)
    rid = b.get("id")
    if d["mode"] == "google":
        url = s.drive.link()
        if rid:
            fid = s.drive.state.get("ids", {}).get("d:" + s.drive.folder_of(rid))
            if fid:
                url = f"https://drive.google.com/drive/folders/{fid}"
        if not url:
            raise DriveError("nothing saved yet")
        import webbrowser
        webbrowser.open(url)
    else:
        p = os.path.join(d["folder"], s.drive.folder_of(rid)) if rid else d["folder"]
        open_path(p if os.path.isdir(p) else d["folder"])
    return {"ok": True}


def drive_oauth_page(q):
    """GET /oauth/drive: Google sends the browser back here after sign-in."""
    try:
        STUDIO.drive.oauth_finish(q)
        title, text = "Google Drive connected", "You can close this tab and go back to Bilirubin Studio."
    except Exception as e:
        title, text = "Couldn't connect Google Drive", str(e)
    return (f"<!doctype html><meta charset=utf-8><title>{title}</title><body style='font:16px system-ui;"
            f"margin:15vh auto;max-width:520px;padding:0 16px'><h2>{html_escape(title)}</h2>"
            f"<p>{html_escape(text)}</p></body>")


def html_escape(t):
    return (str(t).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))



# ==========================================================================
# SWEEP PLAN (2026-11): the pre-registered CC3D sensitivity sweep, phase by phase
# ==========================================================================
import hashlib
import zipfile

PLAN_STATE = "lhs_plan_state.json"
PLAN_JSON = "cc3d_lhs_plan.json"
SMOKE_STEPS = 1200
# settings frozen by the pre-registration; any later change shows as a deviation
PREREG_KEYS = ["ARMS_TO_RUN", "N_SAMPLES", "SEED", "N_PER_BATCH", "N_BATCHES_MAX",
               "DUMMY_PARAMETER", "RANDOM_SEED_CPM", "PILOT_PER_ARM", "PILOT_SEED",
               "PILOT_STEPS", "STEPS", "REPLICATE_SEEDS", "REPLICATE_ID0", "AVG_ROWS",
               "SCORE", "TAU_RANGE", "SETTLE_MAX_DRIFT_PCT", "UNSETTLED_PAUSE_PCT",
               "PILOT_ACCEPT_PCT", "PILOT_LONGER_PCT", "PILOT_LONGER_STEPS", "FDR_Q",
               "BOOTSTRAP_N", "BOOTSTRAP_SEED", "DUMMY_PCTL", "STOP_CLASS_STABLE_FRAC",
               "STOP_CI_HALFWIDTH", "STOP_PRCC_MIN", "TARGETS", "ZONAL_OUTPUTS",
               "VALIDITY", "WARMSTART", "LINK_MRP2", "ARMS"]
# files whose content is frozen too (lhs_config.py is checked value by value instead,
# because the pilot decision may legitimately change STEPS in it)
PREREG_FILES = ["lhs_priors.py", "lhs_sampling.py", "lhs_cc3d_design.py", "lhs_cc3d_run.py",
                "lhs_cc3d_analyze.py", "lhs_warmstart.py", "lhs_design.csv",
                "pDictBilirubin.csv", "Bilirubin_Metabolism_V2.xml", "BilirubinLobule.xml",
                "BilirubinLobuleSteppables.py", "BilirubinLobule.py"]
PLAN_SCRIPTS = ["lhs_config.py", "lhs_priors.py", "lhs_sampling.py", "lhs_cc3d_design.py",
                "lhs_cc3d_run.py", "lhs_cc3d_analyze.py", "lhs_warmstart.py", "lhs_screen.py",
                "lhs.bat"]


def _sha(path):
    h = hashlib.sha256()
    try:
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
    except OSError:
        return None
    return h.hexdigest()


def _jsonable(v):
    """Config value -> plain JSON (tuples become lists) for snapshot comparison."""
    try:
        return json.loads(json.dumps(v, default=str))
    except (TypeError, ValueError):
        return repr(v)


def plan_state(p):
    try:
        with open(p.p(PLAN_STATE), encoding="utf-8") as fh:
            st = json.load(fh)
    except (OSError, ValueError):
        st = {}
    st.setdefault("decisions", {})
    st.setdefault("amendments", [])
    st.setdefault("log", [])
    return st


def save_plan_state(p, st):
    tmp = p.p(PLAN_STATE + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(st, fh, indent=2)
    os.replace(tmp, p.p(PLAN_STATE))


def _plan_log(st, msg):
    st["log"].append({"t": time.time(), "msg": msg})
    st["log"] = st["log"][-200:]


def read_pdict(path):
    out = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.strip().split(",")
            if len(parts) < 2 or not parts[0] or parts[0].startswith("#"):
                continue
            try:
                out[parts[0].strip()] = float(parts[1])
            except ValueError:
                pass
    return out


def set_prior_value(path, name, value):
    """Edit only the baseline value (3rd field) of one PRIORS entry."""
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    for node in ast.parse(text).body:
        if (isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id == "PRIORS" and isinstance(node.value, ast.List)):
            for tup in node.value.elts:
                if (isinstance(tup, ast.Tuple) and len(tup.elts) >= 3
                        and getattr(tup.elts[0], "value", None) == name):
                    f = tup.elts[2]
                    a = _src_offset(text, f.lineno, f.col_offset)
                    e = _src_offset(text, f.end_lineno, f.end_col_offset)
                    _write_with_backup(path, text[:a] + repr(float(value)) + text[e:])
                    return True
    return False


def _is1(v):
    return str(v or "").strip() in ("1", "1.0", "True", "true")


def plan_design(p):
    """Design rows grouped by role. None if the design predates the sweep plan."""
    rows = p.design_rows()
    if not rows:
        return None
    first = next(iter(rows.values()))
    if "role" not in first or "batch" not in first or "pilot" not in first:
        return {"legacy": True, "rows": rows}
    lhs = {i: r for i, r in rows.items() if (r.get("role") or "lhs") == "lhs"}
    def b(r):
        try:
            return int(float(r.get("batch") or 0))
        except ValueError:
            return 0
    return {"legacy": False, "rows": rows,
            "pilot": sorted(i for i, r in lhs.items() if _is1(r.get("pilot"))),
            "replicates": sorted(i for i, r in rows.items() if r.get("role") == "replicate"),
            "batch1": sorted(i for i, r in lhs.items() if b(r) == 1 and not _is1(r.get("pilot"))),
            "batch2": sorted(i for i, r in lhs.items() if b(r) == 2 and not _is1(r.get("pilot"))),
            "batches": sorted({b(r) for r in lhs.values()})}


def expected_steps(p, row, arm):
    """Run length the run script will use for this design row (mirrors row_steps)."""
    if _is1(row.get("pilot")):
        ps = p.get("PILOT_STEPS") or {}
        if arm in ps:
            return int(ps[arm])
    steps = int(p.get("STEPS") or 0) or None
    if steps and (row.get("role") or "lhs") == "replicate":
        steps = max(steps, int(p.get("PILOT_LONGER_STEPS") or 0))
    return steps


def _run_meta(p, arm, rid, tag=""):
    pre = f"_{tag}_" if tag else ""
    d = os.path.join(p.runs_root, f"{pre}{arm}_{rid:04d}")
    out = {"dir": d}
    for name, key in (("run_info.json", "info"), ("_lhs_applied.json", "applied")):
        try:
            with open(os.path.join(d, name), encoding="utf-8") as fh:
                out[key] = json.load(fh)
        except (OSError, ValueError):
            out[key] = None
    return out


_MSHA_CACHE = {}
def model_sha(p):
    """Short SHA-256 of the project's steppables, matching lhs_cc3d_run.model_sha.
    Cached on the file's mtime and size; None if unreadable (check skipped)."""
    f = os.path.join(p.project_dir, p.sim_subdir, "BilirubinLobuleSteppables.py")
    try:
        st = os.stat(f)
    except OSError:
        return None
    key = (f, st.st_mtime, st.st_size)
    if key not in _MSHA_CACHE:
        with open(f, "rb") as fh:
            _MSHA_CACHE.clear()
            _MSHA_CACHE[key] = hashlib.sha256(fh.read()).hexdigest()[:12]
    return _MSHA_CACHE[key]


def plan_runs(s, ids):
    """{(arm, rid): status} for the plan's arms, with 'stale' for finished runs whose
    length or CPM seed no longer matches the design, and 'queued' for queued runs."""
    p = s.proj
    arms = [a for a in (p.get("ARMS_TO_RUN") or []) if a in p.arms]
    if not ids or not arms:
        return {}, arms
    runs = scan_runs(p, arms, ids, set(s.runner.active), s.cache, s.logs_dir(),
                     read_steps(p.cc3d_xml()))
    rows = p.design_rows()
    queued = set(s.runner.queue)
    msha = model_sha(p)
    out = {}
    for r in runs:
        st = r.status
        if st == "pending" and r.key in queued:
            st = "queued"
        if st in ("done", "short"):
            m = _run_meta(p, r.arm, r.rid)
            info = m["info"] or {}
            row = rows.get(r.rid, {})
            want = expected_steps(p, row, r.arm)
            seed = str(row.get("cpm_seed") or "").strip()
            seed = int(float(seed)) if seed else None
            if not info:
                st = "stale"
            elif msha and info.get("model_sha") != msha:
                st = "stale"          # ran older model code (2026-11-03 conjugate fix)
            elif want and info.get("steps") != want:
                st = "stale"
            elif "cpm_seed" in info and info.get("cpm_seed") != seed:
                st = "stale"
            elif not info.get("complete"):
                st = "failed"
        out[r.key] = st
    return out, arms


def _count(status, keys):
    c = collections.Counter(status.get(k, "pending") for k in keys)
    return dict(c)


def _group(status, ids, arms):
    keys = [(a, i) for i in ids for a in arms]
    c = _count(status, keys)
    done = c.get("done", 0) + c.get("short", 0)
    return {"total": len(keys), "done": done, "counts": c,
            "running": c.get("running", 0), "queued": c.get("queued", 0),
            "failed": c.get("failed", 0) + c.get("error", 0) + c.get("stopped", 0),
            "stale": c.get("stale", 0),
            "todo": [list(k) for k in keys if status.get(k, "pending") not in
                     ("done", "short", "running", "queued")],
            "complete": bool(keys) and done == len(keys)}


def smoke_report(s):
    """Check the smoke-test runs (_smoke_<arm>_<id>): mechanics only."""
    p = s.proj
    st = plan_state(p)
    sm = st.get("smoke") or {}
    rid = sm.get("rid")
    arms = [a for a in (p.get("ARMS_TO_RUN") or []) if a in p.arms]
    if rid is None:
        return {"ran": False, "ok": False, "arms": {}}
    rep = {"ran": True, "rid": rid, "arms": {}, "ok": True, "started": sm.get("started")}
    want_seed = int(p.get("RANDOM_SEED_CPM") or 0) or None
    dummy = p.get("DUMMY_PARAMETER")
    need_cols = sorted({t[1] for t in p.targets} | set(p.get("ZONAL_OUTPUTS") or []))
    for arm in arms:
        m = _run_meta(p, arm, rid, "smoke")
        checks = []
        info, ap = m["info"], m["applied"]
        if info and (mtime(os.path.join(m["dir"], "run_info.json")) or 0) < (sm.get("started") or 0) - 5:
            info, ap = None, None          # left over from an earlier smoke test
        if not info:
            ents = _safe_listdir(p.runs_root)
            failed = [e for e in ents if e.startswith(f"_smoke_{arm}_{rid:04d}_FAILED_")
                      and (mtime(os.path.join(p.runs_root, e)) or 0) >= (sm.get("started") or 0) - 5]
            busy = bool(s.pipe_job and s.pipe_job.running and s.pipe_key == "smoke")
            if failed:
                checks.append(("finished", False, "failed - see the pipeline output"))
            elif f"_work_smoke_{arm}_{rid:04d}" in ents and busy:
                rep["arms"][arm] = {"ok": False, "state": "running", "checks": [
                    {"name": "running", "ok": True, "text": _smoke_progress(p, arm, rid)}]}
                rep["ok"] = False
                continue
            elif busy:
                rep["arms"][arm] = {"ok": False, "state": "waiting", "checks": [
                    {"name": "waiting for the other arm to finish", "ok": True, "text": ""}]}
                rep["ok"] = False
                continue
            else:
                checks.append(("finished", False, "not run yet"))
        else:
            checks.append(("finished", bool(info.get("complete")),
                           f"reached MCS {info.get('last_mcs')} of {info.get('steps')}"))
            checks.append(("run length written", info.get("steps") == sm.get("steps", SMOKE_STEPS),
                           f"{info.get('steps')} MCS"))
            checks.append(("CPM seed written", info.get("cpm_seed") == want_seed,
                           f"seed {info.get('cpm_seed')}"))
        if ap:
            ws = ap.get("warmstart") or {}
            checks.append(("warm start", bool(ws.get("ok")),
                           (f"plasma {ws.get('plasma_ic_uM'):.4g} uM, ratio {ws.get('blu_per_plasma'):.4g}"
                            if ws.get("ok") else ws.get("why", "off"))))
            if dummy:
                checks.append(("dummy applied to nothing", dummy in (ap.get("unapplied") or {})
                               and dummy not in (ap.get("xml") or {})
                               and dummy not in (ap.get("pdict") or {}), ""))
        diag = os.path.join(m["dir"], "bilirubin_diag.csv")
        if info and os.path.isfile(diag):
            d = s.cache.get(diag)
            if d is not None and d.n:
                miss = [c for c in need_cols if c not in d.cols]
                checks.append(("outputs recorded", not miss,
                               ("missing: " + ", ".join(miss)) if miss else f"{len(need_cols)} columns"))
                bad = validity_check(d, dict(p.validity, require_rows=1))
                checks.append(("mass balance", not bad, bad or "ledgers close"))
                ucb = d.cols.get("serum_ucb_mean") or []
                if len(ucb) >= 2 and ucb[0]:
                    ch = 100 * (ucb[-1] - ucb[0]) / ucb[0]
                    checks.append(("serum UCB start → end", True, f"{ucb[0]:.4g} → {ucb[-1]:.4g} uM "
                                                               f"({ch:+.2f}%)"))
        ok = all(c[1] for c in checks) and len(checks) >= 5
        rep["arms"][arm] = {"ok": ok, "state": "passed" if ok else "failed", "checks": [{"name": n, "ok": bool(o), "text": t}
                                                  for n, o, t in checks]}
        rep["ok"] = rep["ok"] and ok
    return rep


def _smoke_progress(p, arm, rid):
    f = os.path.join(p.runs_root, f"_work_smoke_{arm}_{rid:04d}", p.sim_subdir,
                     "bilirubin_diag.csv")
    try:
        with open(f, encoding="utf-8", errors="replace") as fh:
            last = fh.read().strip().splitlines()[-1]
        mcs = int(float(last.split(",")[0]))
        return f"MCS {mcs}"
    except Exception:
        return "setting up (copy, warm start, CC3D start-up)"


def _safe_listdir(d):
    try:
        return os.listdir(d)
    except OSError:
        return []


def prereg_snapshot(p, st):
    snap = {"date": dt.datetime.now().isoformat(timespec="seconds"),
            "settings": {k: _jsonable(p.get(k)) for k in PREREG_KEYS if p.get(k) is not None},
            "hashes": {f: _sha(p.p(f)) for f in PREREG_FILES if os.path.isfile(p.p(f))},
            "decisions": dict(st.get("decisions") or {}),
            "app_version": APP_VERSION}
    info = p.design_info()
    snap["design_plan"] = info.get("plan")
    return snap


def deviations(p, st):
    """Differences between the current set-up and the pre-registration."""
    snap = st.get("prereg")
    if not snap:
        return []
    allowed = {a["key"]: a["to"] for a in st.get("amendments", []) if a.get("kind") != "file"}
    file_ok = {(a["key"], a["to"]) for a in st.get("amendments", []) if a.get("kind") == "file"}
    out = []
    for k, v0 in snap["settings"].items():
        cur = _jsonable(p.get(k))
        if k in allowed and cur == _jsonable(allowed[k]):
            continue
        if cur != v0:
            out.append({"what": k, "kind": "setting", "was": v0, "now": cur})
    for f, h0 in snap.get("hashes", {}).items():
        h = _sha(p.p(f))
        if h != h0 and (f, h) not in file_ok:
            out.append({"what": f, "kind": "file", "was": (h0 or "")[:12],
                        "now": (h or "missing")[:12]})
    return out


def plan_status(s):
    p = s.proj
    if not p:
        return {"ok": False, "why": "No Simulation folder loaded"}
    st = plan_state(p)
    dz = plan_design(p)
    res = {"ok": True, "state": {k: st.get(k) for k in ("decisions", "prereg", "amendments",
                                                         "pilot_applied", "smoke", "validation",
                                                         "packages", "stop_checked")},
           "log": st["log"][-30:], "workers": s.runner.workers, "cores": os.cpu_count(),
           "paused": s.runner.paused, "busy_pipeline": bool(s.pipe_job and s.pipe_job.running),
           "pipe_key": s.pipe_key if (s.pipe_job and s.pipe_job.running) else None,
           "settings": {k: _jsonable(p.get(k)) for k in PREREG_KEYS if p.get(k) is not None}}
    missing = [k for k in ("N_PER_BATCH", "PILOT_STEPS", "STEPS", "REPLICATE_SEEDS")
               if p.get(k) is None]
    res["scripts_ready"] = not missing
    res["scripts_missing"] = missing
    # Phase 0 ------------------------------------------------------------------
    dec = st["decisions"]
    pd_vals = {}
    try:
        pd_vals = read_pdict(p.p("pDictBilirubin.csv"))
    except Exception:
        pass
    fu_now = pd_vals.get("FuAlbumin")
    res["pdict"] = {"FuAlbumin": fu_now, "HemolysisEnabled": pd_vals.get("HemolysisEnabled"),
                    "BLUFreeSteadyState": pd_vals.get("BLUFreeSteadyState")}
    fu_ok = (dec.get("fu_albumin") is not None and fu_now is not None
             and abs(float(dec["fu_albumin"]) - float(fu_now)) < 1e-12)
    ata = dec.get("atazanavir")
    dec_done = (ata in ("no", "yes") and (ata == "no" or dec.get("ceiling_done"))
                and dec.get("fu_albumin") is not None and fu_ok)
    d_t = mtime(p.p(DESIGN_FILE))
    info = p.design_info()
    src_t = max(mtime(p.p(PRIORS_FILE)) or 0, mtime(p.p(CONFIG_FILE)) or 0,
                mtime(p.p("lhs_sampling.py")) or 0, mtime(p.p("lhs_cc3d_design.py")) or 0)
    design_ok = bool(dz and not dz.get("legacy"))
    design_stale = bool(design_ok and (info.get("n") != p.get("N_SAMPLES")
                                       or info.get("seed") != p.get("SEED")
                                       or (not st.get("prereg") and src_t > (d_t or 0) + 2)))
    sm = smoke_report(s)
    dev = deviations(p, st)
    res["phase0"] = {"decisions_done": bool(dec_done), "fu_matches_pdict": fu_ok,
                     "design_built": design_ok, "design_legacy": bool(dz and dz.get("legacy")),
                     "design_stale": design_stale, "design_when": d_t,
                     "design_plan": info.get("plan"),
                     "smoke": sm, "prereg": bool(st.get("prereg")), "deviations": dev,
                     "hemolysis_off": pd_vals.get("HemolysisEnabled") in (0, 0.0)}
    # runs ---------------------------------------------------------------------
    groups = {}
    if design_ok:
        ids = sorted(dz["rows"])
        status, arms = plan_runs(s, ids)
        for g in ("pilot", "replicates", "batch1", "batch2"):
            groups[g] = _group(status, dz[g], arms)
        res["arms"] = arms
        res["ids"] = {g: dz[g] for g in ("pilot", "replicates", "batch1", "batch2")}
        res["runs"] = {f"{a}_{i:04d}": v for (a, i), v in status.items()}
    res["groups"] = groups
    # analysis -----------------------------------------------------------------
    pj = p.json_file(PLAN_JSON)
    res["analysis"] = pj
    res["analysis_when"] = mtime(p.p(PLAN_JSON))
    res["next"] = _plan_next(s, res, st)
    return res


def _plan_next(s, r, st):
    """(key, title, text) of the next thing to do."""
    p0 = r.get("phase0") or {}
    g = r.get("groups") or {}
    a = r.get("analysis") or {}
    if not r.get("scripts_ready"):
        return ("scripts", "Install the sweep-plan scripts",
                "lhs_config.py has no sweep-plan settings (" + ", ".join(r["scripts_missing"])
                + "). Install the updated lhs_*.py files first.")
    if not p0.get("decisions_done"):
        return ("decide", "Make the two Phase 0 decisions",
                "Atazanavir scope and the FuAlbumin value must be settled before the design "
                "is frozen.")
    if not p0.get("design_built") or p0.get("design_stale"):
        return ("design", "Build the nested design",
                "Two batches of 60 per arm, 6 pilot samples per arm and 5 seed replicates.")
    if not p0["smoke"].get("ok"):
        return ("smoke", "Run the smoke test",
                f"Sample 0 for {SMOKE_STEPS} MCS in both arms (about an hour): checks warm "
                "start, seed, run length, outputs and mass balance before weeks of runs.")
    if not p0.get("prereg"):
        return ("prereg", "Pre-register the settings",
                "Freezes the settings and file checksums with today's date. Any later change "
                "is reported as a deviation.")
    pil, rep = g.get("pilot", {}), g.get("replicates", {})
    if not pil.get("complete"):
        if pil.get("running") or pil.get("queued"):
            return ("wait_pilot", "Pilot running",
                    f"{pil.get('done', 0)}/{pil.get('total', 0)} pilot runs finished.")
        return ("start_pilot", "Start the pilot",
                "12 long runs (Gilbert's first), then the 10 seed replicates as slots free up.")
    pa = a.get("pilot") or {}
    if not pa.get("final") or (r.get("analysis_when") or 0) < _latest_finish(s, "pilot", r):
        return ("analyze_pilot", "Analyse the pilot",
                "Measures how far a short run's score is from the long run's steady state.")
    if not st.get("pilot_applied"):
        if pa.get("decision") == "fix":
            return ("fix", "Pilot failed the accuracy check",
                    pa.get("decision_text", "") + ". Do not start the main sweep.")
        return ("apply_steps", "Apply the pilot decision", pa.get("decision_text", ""))
    b1 = g.get("batch1", {})
    if not b1.get("complete"):
        if b1.get("running") or b1.get("queued"):
            return ("wait_b1", "Batch 1 running", f"{b1.get('done', 0)}/{b1.get('total', 0)} "
                    "runs finished.")
        return ("start_b1", "Start batch 1", f"{len(b1.get('todo', []))} runs to go.")
    if not rep.get("complete") and not (rep.get("running") or rep.get("queued")):
        return ("start_reps", "Finish the seed replicates", f"{len(rep.get('todo', []))} to go.")
    sr = a.get("stop_rule") or {}
    b2 = g.get("batch2", {})
    if sr.get("batches") != [1] and not b2.get("done") and not st.get("stop_checked"):
        return ("check_stop", "Check the stop rule",
                "Batch-1 analysis with 1,000 bootstrap resamples (a few minutes).")
    if st.get("stop_checked") and not st["stop_checked"].get("met") and not b2.get("complete"):
        if b2.get("running") or b2.get("queued"):
            return ("wait_b2", "Batch 2 running", f"{b2.get('done', 0)}/{b2.get('total', 0)} "
                    "runs finished.")
        return ("start_b2", "Start batch 2", "The stop rule was not met after batch 1.")
    if not rep.get("complete"):
        return ("wait_reps", "Seed replicates running", f"{rep.get('done', 0)}/{rep.get('total', 0)}")
    final_b = sorted(a.get("batches") or [])
    want_b = [1] if (st.get("stop_checked") or {}).get("met") else [1, 2]
    if final_b != want_b or (r.get("analysis_when") or 0) < _latest_finish(s, None, r):
        return ("analyze_all", "Run the final analysis",
                "PRCC with intervals, dummy threshold and FDR; pass rate; spatial claim; "
                "structural limit; replicate noise; pilot report.")
    if not (st.get("validation") or {}).get("started"):
        return ("validation", "Start the validation runs",
                "Haemolysis and CN-II (bracketed ±5%) at baseline on the current code.")
    pk = st.get("packages") or []
    if not pk or pk[-1].get("t", 0) < (r.get("analysis_when") or 0):
        return ("package", "Build the reproducibility package",
                "Design, seeds, settings, checksums and every run's results in one zip.")
    return ("done", "Sweep plan complete",
            "Results are in the Simulation folder and the reproducibility package. Fit the "
            "validation runs' steady states on the Runs page.")


def _latest_finish(s, group, r):
    """Newest finish time (mtime of the diag file) among the group's runs."""
    p = s.proj
    ids = (r.get("ids") or {})
    arms = r.get("arms") or []
    sel = ids.get(group, []) if group else sorted({i for v in ids.values() for i in v})
    t = 0
    for a in arms:
        for i in sel:
            t = max(t, mtime(os.path.join(p.runs_root, f"{a}_{i:04d}", "bilirubin_diag.csv")) or 0)
    return t


def _enqueue_plan(s, keys, label):
    p = s.proj
    status, _ = plan_runs(s, sorted({k[1] for k in keys}))
    todo = []
    for k in keys:
        stt = status.get(k, "pending")
        if stt in ("running", "queued", "done", "short"):
            continue
        if stt in ("failed", "stopped", "error", "stale"):
            s.clear_sweep_outputs(*k)
        todo.append(k)
    arms = list(dict.fromkeys(a for a, _ in keys))
    s.settings["arms"] = sorted(set(s.settings.get("arms") or []) | set(arms)) or arms
    save_settings(s.settings)
    with s.lock:
        s.runner.paused = False
        n = s.runner.enqueue(todo)
    s._prev_status = None
    s.scan()
    if n:
        s.log_event(f"Sweep plan: {label} - {n} run(s) queued, {s.runner.workers} at a time", "run")
    return n


def _need(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def plan_action(s, b):
    p = s.proj
    _need(p, "No Simulation folder loaded")
    act = b.get("act")
    st = plan_state(p)
    r = plan_status(s)
    p0 = r.get("phase0") or {}
    dz = plan_design(p)
    arms = r.get("arms") or [a for a in (p.get("ARMS_TO_RUN") or []) if a in p.arms]
    force = bool(b.get("force"))
    if "workers" in b:
        s.runner.workers = max(1, int(b["workers"]))
        s.settings["workers"] = s.runner.workers
        save_settings(s.settings)

    if act == "decide":
        d = st["decisions"]
        if "atazanavir" in b:
            _need(b["atazanavir"] in ("yes", "no", None), "atazanavir: yes or no")
            d["atazanavir"] = b["atazanavir"]
        if "ceiling_done" in b:
            d["ceiling_done"] = bool(b["ceiling_done"])
            d["ceiling_note"] = (b.get("ceiling_note") or "").strip()
        if "fu_albumin" in b:
            v = float(b["fu_albumin"])
            _need(0 < v < 0.1, "FuAlbumin must be a fraction, e.g. 0.0011")
            d["fu_albumin"] = v
            d["fu_source"] = (b.get("fu_source") or "").strip()
        if st.get("prereg"):
            _plan_log(st, "Decision changed AFTER pre-registration: " + json.dumps(
                {k: d.get(k) for k in ("atazanavir", "fu_albumin")}))
        else:
            _plan_log(st, "Decisions: atazanavir " + str(d.get("atazanavir"))
                      + f", FuAlbumin {d.get('fu_albumin')}")
        save_plan_state(p, st)
        return {"ok": True}

    if act == "set_fu":
        v = float(st["decisions"].get("fu_albumin") or 0)
        _need(v > 0, "Choose the FuAlbumin value first")
        _need(not s.runner.busy, "Stop the sweep first")
        shutil.copy2(p.p("pDictBilirubin.csv"), backup_name(p.p("pDictBilirubin.csv")))
        patch_pdict_file(p.p("pDictBilirubin.csv"), {"FuAlbumin": v})
        set_prior_value(p.p(PRIORS_FILE), "FuAlbumin", v)
        p.reload()
        _plan_log(st, f"FuAlbumin set to {v} in pDictBilirubin.csv and lhs_priors.py")
        save_plan_state(p, st)
        s.log_event(f"FuAlbumin set to {v} in pDictBilirubin.csv (backup kept)", "info")
        return {"ok": True}

    if act == "design":
        _need(r.get("scripts_ready"), "Install the sweep-plan scripts first")
        _need(force or not st.get("prereg"), "The settings are pre-registered. Rebuilding the "
              "design now is a deviation - confirm to continue.")
        if st.get("prereg"):
            _plan_log(st, "DEVIATION: design rebuilt after pre-registration")
            save_plan_state(p, st)
        s.run_pipeline("design", {"archive": bool(b.get("archive"))})
        return {"ok": True, "pipeline": True}

    if act == "smoke":
        _need(p0.get("design_built"), "Build the design first")
        _need(not s.runner.busy, "Stop the sweep before the smoke test")
        rid = int(b.get("rid", 0))
        steps = int(b.get("steps") or SMOKE_STEPS)
        st["smoke"] = {"rid": rid, "steps": steps, "started": time.time()}
        save_plan_state(p, st)
        s.run_pipeline("smoke", {"rid": rid, "steps": steps, "arms": arms})
        return {"ok": True, "pipeline": True}

    if act == "prereg":
        _need(p0.get("decisions_done"), "Make the Phase 0 decisions first")
        _need(p0.get("design_built") and not p0.get("design_stale"), "Build the design first")
        _need(force or p0["smoke"].get("ok"), "The smoke test has not passed - confirm to "
              "pre-register anyway")
        _need(not st.get("prereg") or force, "Already pre-registered")
        st["prereg"] = prereg_snapshot(p, st)
        st["amendments"] = []
        _plan_log(st, "Settings pre-registered" + (" (smoke test not passed)"
                                                   if not p0["smoke"].get("ok") else ""))
        save_plan_state(p, st)
        s.log_event("Sweep plan: settings pre-registered", "good")
        return {"ok": True}

    if act in ("start_pilot", "start_reps", "start_b1", "start_b2"):
        _need(dz and not dz.get("legacy"), "Build the sweep-plan design first")
        _need(st.get("prereg") or force, "Pre-register the settings first")
        if act == "start_pilot":
            # Gilbert's first: they are the longest runs
            order = sorted(arms, key=lambda a: 0 if a == "gilbert" else 1)
            keys = [(a, i) for a in order for i in dz["pilot"]]
            if b.get("with_replicates", True):
                keys += [(a, i) for i in dz["replicates"] for a in order]
            n = _enqueue_plan(s, keys, "pilot" + (" + seed replicates"
                                                  if b.get("with_replicates", True) else ""))
        elif act == "start_reps":
            n = _enqueue_plan(s, [(a, i) for i in dz["replicates"] for a in arms],
                              "seed replicates")
        elif act == "start_b1":
            _need(st.get("pilot_applied") or force, "Apply the pilot decision first")
            n = _enqueue_plan(s, [(a, i) for i in dz["batch1"] for a in arms], "batch 1")
        else:
            _need((st.get("stop_checked") and not st["stop_checked"].get("met")) or force,
                  "Batch 2 runs only if the stop rule is not met after batch 1")
            n = _enqueue_plan(s, [(a, i) for i in dz["batch2"] for a in arms], "batch 2")
        return {"ok": True, "queued": n}

    if act == "analyze_pilot":
        s.run_pipeline("analyze_pilot", {})
        return {"ok": True, "pipeline": True}

    if act == "apply_steps":
        pa = (r.get("analysis") or {}).get("pilot") or {}
        _need(pa.get("final"), "The pilot is not complete and analysed yet")
        dcs = pa.get("decision")
        _need(dcs in ("accept", "longer"), "The pilot decision is '" + str(dcs)
              + "': the warm start must be fixed before the main sweep")
        b1 = (r.get("groups") or {}).get("batch1", {})
        started = b1.get("done", 0) + b1.get("running", 0) + b1.get("stale", 0)
        choice = b.get("choice") or ("accept" if dcs == "accept" else None)
        _need(choice in ("accept", "longer", "keep"), "Choose 15,000 MCS or keep 10,000")
        old = int(p.get("STEPS") or 0)
        new = old
        if choice == "longer":
            new = int(p.get("PILOT_LONGER_STEPS") or 15000)
        if new != old:
            _need(not started or force, f"{started} batch-1 run(s) already use {old} MCS; "
                  "they would be rerun. Confirm to continue.")
            replace_assignment(p.p(CONFIG_FILE), "STEPS", repr(new))
            p.reload()
            st["amendments"].append({"key": "STEPS", "from": old, "to": new,
                                     "reason": "pilot decision rule (pre-registered)",
                                     "date": dt.datetime.now().isoformat(timespec="seconds")})
        st["pilot_applied"] = {"decision": dcs, "choice": choice, "steps": new,
                               "score": pa.get("score"), "max_err_pct": pa.get("max_err_pct"),
                               "limit_note": (f"{old}-MCS runs carry up to "
                                              f"{pa.get('max_err_pct'):.2f}% settling error "
                                              "(stated limit)") if choice == "keep" else None,
                               "date": dt.datetime.now().isoformat(timespec="seconds")}
        _plan_log(st, f"Pilot decision applied: {choice}, main runs at {new} MCS, "
                      f"score '{pa.get('score')}'")
        save_plan_state(p, st)
        s.log_event(f"Sweep plan: main runs set to {new} MCS (pilot decision)", "good")
        return {"ok": True, "steps": new}

    if act == "check_stop":
        st["stop_pending"] = True
        save_plan_state(p, st)
        s.run_pipeline("analyze_b1", {})
        return {"ok": True, "pipeline": True}

    if act == "analyze_all":
        s.run_pipeline("analyze", {})
        return {"ok": True, "pipeline": True}

    if act == "validation":
        return plan_validation(s, st, b)

    if act == "package":
        path = build_repro_package(s, st)
        st.setdefault("packages", []).append({"path": path, "t": time.time()})
        _plan_log(st, "Reproducibility package: " + os.path.basename(path))
        save_plan_state(p, st)
        return {"ok": True, "path": path}

    if act == "amend":
        _need(st.get("prereg"), "Nothing is pre-registered")
        what = b.get("what") or ""
        reason = (b.get("reason") or "").strip()
        _need(len(reason) >= 10, "Give a reason (it goes in the paper's deviations list)")
        _need(what in (st["prereg"].get("hashes") or {}), "Only a changed file can be recorded")
        old = st["prereg"]["hashes"][what]
        new = _sha(p.p(what))
        st["amendments"].append({"key": what, "kind": "file", "from": (old or "")[:12] and old,
                                 "to": new, "reason": reason,
                                 "date": dt.datetime.now().isoformat(timespec="seconds")})
        _plan_log(st, f"Amendment recorded: {what} changed - {reason}")
        save_plan_state(p, st)
        return {"ok": True}

    if act == "note":
        _plan_log(st, (b.get("text") or "").strip()[:500])
        save_plan_state(p, st)
        return {"ok": True}

    if act == "unregister":
        _need(force, "Confirm to remove the pre-registration")
        st["prereg"] = None
        st["amendments"] = []
        _plan_log(st, "Pre-registration removed")
        save_plan_state(p, st)
        return {"ok": True}

    raise RuntimeError(f"unknown action {act}")


def plan_on_pipeline_done(s, key, ok):
    """Called when a pipeline step ends: record the stop-rule result."""
    p = s.proj
    if not p:
        return
    st = plan_state(p)
    if key == "analyze_b1" and ok:
        pj = p.json_file(PLAN_JSON) or {}
        sr = pj.get("stop_rule") or {}
        if sr.get("evaluated"):
            st["stop_checked"] = {"met": bool(sr.get("met")), "n_failures": sr.get("n_failures"),
                                  "t": time.time()}
            _plan_log(st, "Stop rule after batch 1: " + ("MET - sweep stops at 60 per arm"
                                                         if sr.get("met") else
                                                         f"not met ({sr.get('n_failures')} "
                                                         "failing checks) - run batch 2"))
        else:
            _plan_log(st, "Stop rule could not be evaluated (too few valid runs?)")
        st.pop("stop_pending", None)
        save_plan_state(p, st)
    elif key == "smoke":
        rep = smoke_report(s)
        _plan_log(st, "Smoke test " + ("passed" if rep.get("ok") else "did NOT pass"))
        save_plan_state(p, st)


def plan_validation(s, st, b):
    p = s.proj
    which = b.get("which") or ["haemolysis", "cn2"]
    steps = {"haemolysis": int(b.get("steps_haemolysis") or 25000),
             "cn2": int(b.get("steps_cn2") or 40000)}
    py = s.python_exe()
    started = []
    for arm in which:
        _need(arm in p.arms, f"arm {arm} is not in ARMS in lhs_config.py")
        r = subprocess.run([py, "-u", "lhs_warmstart.py", "--arm", arm, "--json"],
                           cwd=p.sim_dir, capture_output=True, text=True, timeout=600,
                           stdin=subprocess.DEVNULL, creationflags=NO_WINDOW, env=child_env())
        line = next((l for l in reversed(r.stdout.splitlines()) if l.startswith("{")), None)
        _need(r.returncode == 0 and line, f"warm start for {arm} failed: "
              + (r.stderr or r.stdout)[-400:])
        ws = json.loads(line)
        ov = ws["overrides"]
        variants = ([("", 1.0)] if arm != "cn2"
                    else [(" high start (+5%)", 1.05), (" low start (-5%)", 0.95)])
        for suf, f in variants:
            pd = dict(ov)
            pd["BilirubinInflowConc"] = ov["BilirubinInflowConc"] * f
            name = f"Validation {'Haemolysis' if arm == 'haemolysis' else 'CN-II'}{suf}"
            rid = s.regular.start({"name": name, "arm": arm, "pdict": pd, "steps": steps[arm],
                                   "notes": "Sweep plan phase 5. Warm start from lhs_warmstart.py"
                                            + (f"; plasma start x{f}" if f != 1 else "")})
            started.append({"id": rid, "name": name, "arm": arm, "steps": steps[arm],
                            "plasma_ic": pd["BilirubinInflowConc"],
                            "blu_per_plasma": pd.get("BluPerPlasmaRatio")})
    st["validation"] = {"started": time.time(), "runs": started}
    _plan_log(st, "Validation runs started: " + ", ".join(x["name"] for x in started))
    save_plan_state(p, st)
    return {"ok": True, "runs": started}


def build_repro_package(s, st):
    p = s.proj
    stamp = dt.datetime.now().strftime("%Y-%m-%d_%H%M")
    path = p.p(f"Sweep_reproducibility_{stamp}.zip")
    manifest = {"created": dt.datetime.now().isoformat(timespec="seconds"),
                "app_version": APP_VERSION, "files": {}, "runs": {}}
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        names = (PLAN_SCRIPTS + [DESIGN_FILE, DESIGN_INFO, PLAN_STATE, PLAN_JSON, SUMMARY_FILE,
                                 RESULTS_FILE, PRCC_FILE, REPORT_FILE, "cc3d_lhs_pilot.csv",
                                 "cc3d_lhs_replicates.csv", "cc3d_lhs_priors.csv"]
                 + [f for f in PREREG_FILES if f not in PLAN_SCRIPTS])
        for f in dict.fromkeys(names):
            fp = p.p(f)
            if os.path.isfile(fp):
                z.write(fp, f"settings_and_results/{f}")
                manifest["files"][f] = _sha(fp)
        dz = plan_design(p) or {}
        ids = sorted((dz.get("rows") or {}))
        arms = [a for a in (p.get("ARMS_TO_RUN") or []) if a in p.arms]
        for a in arms:
            for i in ids:
                d = os.path.join(p.runs_root, f"{a}_{i:04d}")
                if not os.path.isdir(d):
                    continue
                for f in ("run_info.json", "_lhs_applied.json", "bilirubin_diag.csv",
                          "lobule_radial_diag.csv", "zonation_map.csv", "geometry_diag.txt"):
                    fp = os.path.join(d, f)
                    if os.path.isfile(fp):
                        z.write(fp, f"runs/{a}_{i:04d}/{f}")
                manifest["runs"][f"{a}_{i:04d}"] = _sha(os.path.join(d, "bilirubin_diag.csv"))
        z.writestr("MANIFEST.json", json.dumps(manifest, indent=2))
        z.writestr("README.txt", REPRO_README.format(date=manifest["created"],
                                                     prereg=(st.get("prereg") or {}).get("date",
                                                                                         "not pre-registered")))
    s.log_event(f"Reproducibility package written: {os.path.basename(path)}", "good")
    return path


REPRO_README = """CC3D bilirubin lobule - sensitivity sweep reproducibility package
Created {date}. Settings pre-registered {prereg}.

settings_and_results/
  lhs_config.py, lhs_priors.py      every setting and prior (the pre-registered block is
                                    at the end of lhs_config.py)
  lhs_design.csv                    the nested Latin hypercube: run_id, role (lhs/replicate),
                                    batch, pilot flag, CPM seed and every sampled value
  lhs_design_info.json              priors as used, seeds, pilot and replicate ids
  lhs_plan_state.json               decisions, pre-registration snapshot (settings + SHA-256
                                    of every model and script file), amendments, log
  cc3d_lhs_*.csv / *.json           analysis outputs (see lhs_cc3d_analyze.py)
  model and script files            exactly as used; SHA-256 in MANIFEST.json
runs/<arm>_<id>/                    per-run results: run_info.json (length, seed, completion),
                                    _lhs_applied.json (every value patched into that run),
                                    bilirubin_diag.csv and the zonal outputs

To reproduce: put the model files in a CompuCell3D project, set the paths at the top of
lhs_config.py, and run  python lhs_cc3d_run.py --only <id> --arms <arm>  for any run, then
python lhs_cc3d_analyze.py.
"""


@route("GET", "plan")
def api_plan(s, q, b):
    return plan_status(s)


@route("POST", "plan/action")
def api_plan_action(s, q, b):
    out = plan_action(s, b)
    return out


UI_HTML = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Bilirubin Studio</title>
<style>
:root{
  --page:#f4f5f7; --surface:#ffffff; --surface-2:#f9fafb; --chart:#fcfcfb;
  --ink:#0b0b0b; --ink-2:#52514e; --muted:#898781; --line:#e6e8ec; --line-2:#d9dce2;
  --grid:#e1e0d9; --axis:#c3c2b7;
  --accent:#2a78d6; --accent-ink:#1c5cab; --accent-soft:#e8f0fb;
  --good:#0ca30c; --good-ink:#006300; --good-soft:#e6f5e6;
  --warn:#fab219; --warn-ink:#8a5a00; --warn-soft:#fdf3dc;
  --bad:#d03b3b; --bad-ink:#b02a2a; --bad-soft:#fbe7e7;
  --run:#2a78d6; --run-soft:#e8f0fb;
  --s1:#2a78d6; --s2:#eb6834; --s3:#1baf7a; --s4:#eda100;
  --div-lo:#2a78d6; --div-mid:#f0efec; --div-hi:#e34948;
  --side:#111a2e; --side-ink:#c9d2e3; --side-muted:#7f8aa3; --side-active:#1e2b48;
  --shadow:0 1px 2px rgba(16,24,40,.05),0 1px 3px rgba(16,24,40,.06);
  --shadow-lg:0 12px 32px rgba(16,24,40,.16);
  --radius:12px; --radius-sm:8px;
  color-scheme: light;
}
@media (prefers-color-scheme: dark){
  :root:not([data-theme="light"]){
    --page:#0f1115; --surface:#171a21; --surface-2:#1c2029; --chart:#1a1a19;
    --ink:#f0efec; --ink-2:#c3c2b7; --muted:#8c8a84; --line:#262a33; --line-2:#323744;
    --grid:#2c2c2a; --axis:#383835;
    --accent:#3987e5; --accent-ink:#8ab8f2; --accent-soft:#1b2a40;
    --good-ink:#5fd35f; --good-soft:#15291a; --warn-ink:#f5c45c; --warn-soft:#2c2414;
    --bad-ink:#f08080; --bad-soft:#2e1818; --run-soft:#1b2a40;
    --s1:#3987e5; --s2:#d95926; --s3:#199e70; --s4:#c98500;
    --div-lo:#3987e5; --div-mid:#383835; --div-hi:#e66767;
    --side:#0b0e14; --side-active:#1a2236;
    --shadow:0 1px 2px rgba(0,0,0,.3); --shadow-lg:0 12px 32px rgba(0,0,0,.5);
    color-scheme: dark;
  }
}
:root[data-theme="dark"]{
  --page:#0f1115; --surface:#171a21; --surface-2:#1c2029; --chart:#1a1a19;
  --ink:#f0efec; --ink-2:#c3c2b7; --muted:#8c8a84; --line:#262a33; --line-2:#323744;
  --grid:#2c2c2a; --axis:#383835;
  --accent:#3987e5; --accent-ink:#8ab8f2; --accent-soft:#1b2a40;
  --good-ink:#5fd35f; --good-soft:#15291a; --warn-ink:#f5c45c; --warn-soft:#2c2414;
  --bad-ink:#f08080; --bad-soft:#2e1818; --run-soft:#1b2a40;
  --s1:#3987e5; --s2:#d95926; --s3:#199e70; --s4:#c98500;
  --div-lo:#3987e5; --div-mid:#383835; --div-hi:#e66767;
  --side:#0b0e14; --side-active:#1a2236;
  --shadow:0 1px 2px rgba(0,0,0,.3); --shadow-lg:0 12px 32px rgba(0,0,0,.5);
  color-scheme: dark;
}
*{box-sizing:border-box}
html,body{height:100%;margin:0}
body{background:var(--page);color:var(--ink);font:14px/1.45 "Segoe UI Variable Text","Segoe UI",system-ui,-apple-system,sans-serif;-webkit-font-smoothing:antialiased;overflow:hidden}
button,input,select,textarea{font:inherit;color:inherit}
.app{display:grid;grid-template-columns:232px 1fr;height:100vh}
/* sidebar */
.side{background:var(--side);color:var(--side-ink);display:flex;flex-direction:column;padding:18px 12px 12px}
.brand{display:flex;align-items:center;gap:10px;padding:2px 8px 18px}
.brand-logo{width:30px;height:30px;border-radius:9px;background:linear-gradient(135deg,#3987e5,#1baf7a);display:grid;place-items:center;color:#fff;font-weight:700;font-size:15px}
.brand-name{font-weight:650;font-size:15px;color:#fff;letter-spacing:.1px}
.brand-sub{font-size:11px;color:var(--side-muted)}
.nav{display:flex;flex-direction:column;gap:2px;flex:1;overflow:auto}
.nav-sec{font-size:10.5px;letter-spacing:.08em;text-transform:uppercase;color:var(--side-muted);padding:14px 10px 6px}
.nav a{display:flex;align-items:center;gap:11px;padding:8px 10px;border-radius:8px;color:var(--side-ink);text-decoration:none;font-size:13.5px;cursor:pointer;user-select:none}
.nav a svg{width:18px;height:18px;flex:none;opacity:.85}
.nav a:hover{background:rgba(255,255,255,.05)}
.nav a.active{background:var(--side-active);color:#fff}
.nav a.active svg{opacity:1;color:#8ab8f2}
.nav .badge{margin-left:auto;background:#2a78d6;color:#fff;border-radius:999px;font-size:11px;padding:0 7px;line-height:18px;font-weight:600}
.side-foot{border-top:1px solid rgba(255,255,255,.07);padding:10px 6px 0;display:flex;align-items:center;gap:8px;font-size:12px;color:var(--side-muted)}
.side-foot .dot{width:8px;height:8px;border-radius:50%;background:#5c667c;flex:none}
.side-foot .dot.on{background:#1baf7a;box-shadow:0 0 0 3px rgba(27,175,122,.18)}
.icon-btn{background:none;border:0;color:var(--side-muted);cursor:pointer;padding:6px;border-radius:6px;margin-left:auto}
.icon-btn:hover{background:rgba(255,255,255,.06);color:#fff}
/* main */
.main{display:flex;flex-direction:column;min-width:0;height:100vh}
.top{display:flex;align-items:center;gap:16px;padding:18px 28px 14px;border-bottom:1px solid var(--line);background:var(--surface)}
.top h1{font-size:19px;margin:0;font-weight:650;letter-spacing:-.1px}
.top .sub{color:var(--muted);font-size:12.5px;margin-top:1px}
.top .actions{margin-left:auto;display:flex;gap:8px;align-items:center}
.content{flex:1;overflow:auto;padding:22px 28px 40px}
.page{display:none;max-width:1500px}
.page.active{display:block}
/* building blocks */
.grid{display:grid;gap:16px}
.card{background:var(--surface);border:1px solid var(--line);border-radius:var(--radius);box-shadow:var(--shadow)}
.card-h{display:flex;align-items:center;gap:10px;padding:14px 18px 0}
.card-h h3{font-size:14px;margin:0;font-weight:620}
.card-h .hint{color:var(--muted);font-size:12.5px}
.card-h .right{margin-left:auto;display:flex;gap:8px;align-items:center}
.card-b{padding:14px 18px 18px}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:14px}
.tile{background:var(--surface);border:1px solid var(--line);border-radius:var(--radius);padding:14px 16px;box-shadow:var(--shadow)}
.tile .lbl{color:var(--ink-2);font-size:12.5px}
.tile .val{font-size:26px;font-weight:650;letter-spacing:-.4px;margin-top:2px}
.tile .spk{display:block;margin-top:6px;width:100%;height:30px}
.lv-tile{cursor:pointer;position:relative}
.lv-tile .x{position:absolute;right:10px;top:8px;opacity:0;border:0;background:none;color:var(--muted);cursor:pointer;font-size:15px}
.lv-tile:hover .x{opacity:1}
.lv-up{color:var(--warn-ink)} .lv-down{color:var(--accent-ink)} .lv-flat{color:var(--muted)}
.lv-star{cursor:pointer;color:var(--line-2);font-size:15px;border:0;background:none;padding:0}
.lv-star.on{color:#e0a100}
.tbl tr.lv-grp td{background:var(--surface-2);font-weight:620;color:var(--ink-2);font-size:12px;padding:6px 12px}
.tbl tr.lv-row{cursor:pointer}
.tbl tr.lv-row.focus td{background:var(--accent-soft)}
@keyframes lvflash{from{background:var(--accent-soft)}to{background:transparent}}
.tbl td.flash{animation:lvflash 1.6s ease-out}
.lv-band{position:relative;height:8px;border-radius:4px;background:var(--surface-2);min-width:120px}
.lv-band .b{position:absolute;top:0;bottom:0;background:var(--good-soft);border-left:2px solid var(--good);border-right:2px solid var(--good)}
.lv-band .v{position:absolute;top:-3px;width:3px;height:14px;border-radius:2px;background:var(--ink)}
.mo-src{background:var(--surface-2);border:1px solid var(--line);border-radius:10px;max-height:520px;overflow:auto;font:12px/1.55 "Cascadia Mono",Consolas,"DejaVu Sans Mono",monospace;padding:10px 0;white-space:pre;tab-size:2}
.mo-src .ln{display:inline-block;width:48px;text-align:right;padding-right:12px;color:var(--muted);user-select:none}
.mo-src .kw{color:var(--accent-ink);font-weight:600} .mo-src .cm{color:var(--muted);font-style:italic} .mo-src .st{color:var(--good-ink)}
.mo-src mark{background:var(--warn-soft);color:inherit;border-radius:3px}
.star{border:0;background:none;cursor:pointer;font-size:16px;color:var(--line-2);padding:0 2px;line-height:1}
.star.on{color:#e0a100}
.tag{display:inline-block;background:var(--surface-2);border:1px solid var(--line);border-radius:999px;padding:0 8px;font-size:11.5px;color:var(--ink-2);margin:2px 4px 0 0}
.kr{font-size:12px;line-height:1.5;white-space:nowrap} .kr b{font-variant-numeric:tabular-nums}
.cmp-runs{display:grid;grid-template-columns:repeat(auto-fill,minmax(210px,1fr));gap:12px}
.cmp-run{background:var(--surface);border:1px solid var(--line);border-radius:var(--radius);padding:12px 14px;box-shadow:var(--shadow);position:relative;min-width:0}
.cmp-run.base{border-color:var(--accent);box-shadow:0 0 0 2px var(--accent-soft)}
.cmp-run .n{font-weight:650;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}
.cmp-run .sw{display:inline-block;width:10px;height:10px;border-radius:3px;margin-right:6px;vertical-align:-1px}
td.diff{background:var(--warn-soft)!important}
.dpill{display:inline-block;border-radius:6px;padding:0 6px;font-size:11.5px;font-weight:600;margin-left:6px}
.dpill.up{background:var(--bad-soft);color:var(--bad-ink)} .dpill.dn{background:var(--run-soft);color:var(--accent-ink)} .dpill.eq{color:var(--muted)}
@keyframes spin{to{transform:rotate(360deg)}}
.spinner{display:inline-block;width:13px;height:13px;border:2px solid var(--line-2);border-top-color:var(--accent);border-radius:50%;animation:spin .8s linear infinite}
.zbar{display:flex;align-items:center;gap:10px;flex-wrap:wrap;margin-top:10px;padding:8px 12px;border:1px solid var(--line);border-radius:10px;background:var(--surface-2);font-size:12.5px}
.zbar .zlogo{font-weight:800;color:#cc2936;letter-spacing:-.3px}
.src{display:inline-flex;align-items:center;gap:5px;border-radius:999px;padding:2px 9px;font-size:12px;font-weight:600;cursor:pointer;border:1px solid transparent;white-space:nowrap;max-width:220px;overflow:hidden;text-overflow:ellipsis;background:none;font-family:inherit}
.src.ok{background:var(--good-soft);color:var(--good-ink)}
.src.high{background:var(--run-soft);color:var(--accent-ink)}
.src.medium{background:var(--surface-2);color:var(--ink-2);border-color:var(--line-2)}
.src.low{color:var(--muted);border-color:var(--line);border-style:dashed}
.src.miss{background:var(--warn-soft);color:var(--warn-ink)}
.src.none{color:var(--muted);font-weight:500}
.cand{border:1px solid var(--line);border-radius:10px;padding:12px 14px;margin-top:10px}
.cand.conf{border-color:var(--good);box-shadow:0 0 0 2px var(--good-soft)}
.cand .ev{font-size:12.5px;color:var(--ink-2);margin-top:6px}
.cand .snip{font:12px/1.5 "Cascadia Mono",Consolas,monospace;background:var(--surface-2);border-radius:6px;padding:6px 8px;margin-top:4px;color:var(--ink-2);white-space:normal}
.cand .snip mark{background:var(--warn-soft);color:var(--ink);font-weight:700;border-radius:3px;padding:0 2px}
.tile .foot{color:var(--muted);font-size:12px;margin-top:2px;min-height:17px}
.muted{color:var(--muted)} .ink2{color:var(--ink-2)} .small{font-size:12.5px}
.row{display:flex;gap:10px;align-items:center;flex-wrap:wrap}
.spacer{flex:1}
.btn{display:inline-flex;align-items:center;gap:7px;border:1px solid var(--line-2);background:var(--surface);color:var(--ink);padding:7px 13px;border-radius:8px;cursor:pointer;font-weight:550;font-size:13px;white-space:nowrap;transition:background .12s,border-color .12s,box-shadow .12s}
.btn:hover{background:var(--surface-2);border-color:var(--axis)}
.btn:active{transform:translateY(.5px)}
.btn:disabled{opacity:.5;cursor:not-allowed}
.btn.primary{background:var(--accent);border-color:var(--accent);color:#fff}
.btn.primary:hover{background:var(--accent-ink);border-color:var(--accent-ink)}
.btn.danger{color:var(--bad-ink)}
.btn.danger:hover{background:var(--bad-soft);border-color:var(--bad)}
.btn.ghost{border-color:transparent;background:transparent}
.btn.ghost:hover{background:var(--surface-2)}
.btn.sm{padding:4px 9px;font-size:12.5px}
.btn svg{width:15px;height:15px}
input[type=text],input[type=number],select,textarea{background:var(--surface);border:1px solid var(--line-2);border-radius:8px;padding:7px 10px;outline:none;min-width:0}
input:focus,select:focus,textarea:focus{border-color:var(--accent);box-shadow:0 0 0 3px var(--accent-soft)}
textarea{resize:vertical;width:100%}
label.f{display:flex;flex-direction:column;gap:5px;font-size:12.5px;color:var(--ink-2);font-weight:550}
.switch{white-space:nowrap;position:relative;display:inline-flex;align-items:center;gap:10px;cursor:pointer;font-size:13.5px}
.switch input{appearance:none;width:34px;height:20px;background:var(--line-2);border-radius:999px;position:relative;cursor:pointer;transition:background .15s;flex:none;margin:0}
.switch input::after{content:"";position:absolute;top:2px;left:2px;width:16px;height:16px;border-radius:50%;background:#fff;box-shadow:0 1px 2px rgba(0,0,0,.25);transition:left .15s}
.switch input:checked{background:var(--accent)}
.switch input:checked::after{left:16px}
.seg{display:inline-flex;background:var(--surface-2);border:1px solid var(--line);border-radius:9px;padding:3px;gap:2px}
.seg button{white-space:nowrap;border:0;background:transparent;padding:5px 11px;border-radius:7px;cursor:pointer;font-size:12.5px;color:var(--ink-2);font-weight:550}
.seg button.on{background:var(--surface);color:var(--ink);box-shadow:var(--shadow)}
.pill{display:inline-flex;align-items:center;gap:6px;border-radius:999px;padding:2px 9px 2px 8px;font-size:12px;font-weight:600;white-space:nowrap}
.pill::before{content:"";width:7px;height:7px;border-radius:50%;background:currentColor}
.pill.good{background:var(--good-soft);color:var(--good-ink)}
.pill.warn{background:var(--warn-soft);color:var(--warn-ink)}
.pill.bad{background:var(--bad-soft);color:var(--bad-ink)}
.pill.run{background:var(--run-soft);color:var(--accent-ink)}
.pill.run::before{animation:pulse 1.4s infinite}
.pill.muted{background:var(--surface-2);color:var(--muted)}
@keyframes pulse{0%{opacity:1}50%{opacity:.25}100%{opacity:1}}
.bar{height:6px;background:var(--surface-2);border-radius:999px;overflow:hidden;border:1px solid var(--line)}
.bar>i{display:block;height:100%;background:var(--accent);border-radius:999px;transition:width .4s}
.bar.good>i{background:var(--good)}
.prog{display:flex;align-items:center;gap:8px;min-width:150px}
.prog .bar{flex:1}
.prog span{font-variant-numeric:tabular-nums;font-size:12px;color:var(--ink-2);min-width:34px;text-align:right}
/* tables */
.tbl-wrap{overflow:auto;border-top:1px solid var(--line)}
table.tbl{width:100%;border-collapse:separate;border-spacing:0;font-size:13px}
.tbl th{position:sticky;top:0;background:var(--surface);z-index:1;text-align:left;font-weight:600;color:var(--ink-2);font-size:12px;padding:9px 12px;border-bottom:1px solid var(--line);white-space:nowrap;cursor:default}
.tbl th.sort{cursor:pointer}
.tbl th.sort:hover{color:var(--ink)}
.tbl td{padding:8px 12px;border-bottom:1px solid var(--line);white-space:nowrap;font-variant-numeric:tabular-nums}
.tbl tr:hover td{background:var(--surface-2)}
.tbl tr.sel td{background:var(--accent-soft)}
.tbl td.num{text-align:right}
.tbl .name{font-weight:580}
.tbl .sub{color:var(--muted);font-size:12px;white-space:normal;max-width:360px}
.chk{width:15px;height:15px;accent-color:var(--accent);cursor:pointer}
.ok{color:var(--good-ink)} .no{color:var(--bad-ink)}
.v{display:inline-flex;align-items:center;gap:5px}
.v i{font-style:normal;font-weight:700;font-size:11px}
.empty{padding:38px 20px;text-align:center;color:var(--muted)}
.empty b{display:block;color:var(--ink-2);font-size:14px;margin-bottom:4px}
/* next step */
.hero{display:flex;gap:18px;align-items:center;padding:20px 22px;border-left:4px solid var(--accent)}
.hero .eyebrow{font-size:11px;letter-spacing:.09em;text-transform:uppercase;color:var(--accent-ink);font-weight:700}
.hero h2{margin:2px 0 4px;font-size:20px;letter-spacing:-.2px}
.hero p{margin:0;color:var(--ink-2);max-width:760px}
.checklist{display:flex;gap:18px;margin-top:12px;flex-wrap:wrap;font-size:12.5px}
.checklist span{display:inline-flex;gap:6px;align-items:center;color:var(--muted)}
.checklist span.done{color:var(--good-ink);font-weight:600}
/* activity */
.feed{max-height:420px;overflow:auto}
.feed-item{display:flex;gap:12px;padding:10px 18px;border-top:1px solid var(--line);align-items:flex-start}
.feed-item .ic{width:22px;height:22px;border-radius:50%;display:grid;place-items:center;flex:none;font-size:12px;font-weight:700;margin-top:1px}
.ic.good{background:var(--good-soft);color:var(--good-ink)} .ic.bad{background:var(--bad-soft);color:var(--bad-ink)}
.ic.warn{background:var(--warn-soft);color:var(--warn-ink)} .ic.run{background:var(--run-soft);color:var(--accent-ink)}
.ic.info{background:var(--surface-2);color:var(--muted)}
.feed-item .when{margin-left:auto;color:var(--muted);font-size:12px;white-space:nowrap}
/* console */
.console{background:#0e1320;color:#cfd8e8;font:12px/1.55 "Cascadia Mono",Consolas,"DejaVu Sans Mono",monospace;padding:14px 16px;border-radius:10px;overflow:auto;white-space:pre-wrap;word-break:break-word;height:100%;min-height:200px}
.console .e{color:#ff9a8f} .console .o{color:#9be59b} .console .h{color:#8fb8ff}
/* steps */
.step{display:flex;gap:14px;padding:14px 16px;border-top:1px solid var(--line);align-items:flex-start}
.step:first-child{border-top:0}
.step .n{width:26px;height:26px;border-radius:8px;display:grid;place-items:center;background:var(--accent-soft);color:var(--accent-ink);font-weight:700;font-size:13px;flex:none}
.step .n.done{background:var(--good-soft);color:var(--good-ink)}
.step .n.warn{background:var(--warn-soft);color:var(--warn-ink)}
.step h4{margin:0;font-size:14px}
.step p{margin:2px 0 0;color:var(--ink-2);font-size:12.5px}
.step .st{font-size:12px;margin-top:5px}
.step .act{margin-left:auto;display:flex;gap:6px;align-items:center;flex:none}
/* lobule */
.lob{display:grid;grid-template-columns:300px minmax(0,1fr);gap:16px;height:calc(100vh - 140px)}
.lob .panel{overflow:auto}
.stage{position:relative;overflow:hidden;background:var(--chart);border-radius:var(--radius);border:1px solid var(--line);cursor:grab}
.stage.drag{cursor:grabbing}
.stage img{position:absolute;left:0;top:0;transform-origin:0 0;image-rendering:pixelated;user-select:none;-webkit-user-drag:none}
.stage .hud{position:absolute;left:12px;bottom:12px;display:flex;gap:6px}
.stage .info{position:absolute;right:12px;top:12px;background:var(--surface);border:1px solid var(--line);border-radius:10px;box-shadow:var(--shadow-lg);padding:10px 12px;font-size:12px;width:min(440px,60%);max-height:70%;overflow:auto;display:none}
.stage .info .kv{grid-template-columns:minmax(0,1fr) auto}
.legend-ramp{height:10px;border-radius:999px;margin:6px 0 4px}
.swatch{display:inline-block;width:12px;height:12px;border-radius:3px;margin-right:7px;vertical-align:-2px;border:1px solid rgba(0,0,0,.12)}
input[type=range]{width:100%;accent-color:var(--accent)}
/* charts */
.chart{position:relative}
.chart svg{display:block;width:100%;overflow:visible}
.chart .t{font-size:12.5px;font-weight:620;margin:0 0 4px 2px;display:flex;gap:8px;align-items:center}
.tip{position:fixed;pointer-events:none;background:var(--surface);color:var(--ink);border:1px solid var(--line);border-radius:8px;box-shadow:var(--shadow-lg);padding:8px 10px;font-size:12px;z-index:50;display:none;min-width:120px}
.tip .k{color:var(--muted)}
.tip .r{display:flex;gap:8px;align-items:center;justify-content:space-between}
.tip .sw{width:9px;height:9px;border-radius:2px;display:inline-block;margin-right:6px}
.legend{display:flex;gap:14px;flex-wrap:wrap;font-size:12.5px;color:var(--ink-2)}
.legend span{display:inline-flex;align-items:center;gap:6px}
.legend i{width:14px;height:3px;border-radius:2px;display:inline-block}
.charts-grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(380px,100%),1fr));gap:16px}
/* list picker */
.picker{max-height:300px;overflow:auto;border:1px solid var(--line);border-radius:9px;background:var(--surface)}
.picker .grp{font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--muted);padding:9px 10px 4px;font-weight:650}
.picker label{display:flex;align-items:center;gap:8px;padding:5px 10px;cursor:pointer;font-size:13px}
.picker label:hover{background:var(--surface-2)}
.picker label .x{margin-left:auto}
/* modal, toast, drawer */
.overlay{position:fixed;inset:0;background:rgba(10,14,22,.45);display:none;align-items:center;justify-content:center;z-index:40;backdrop-filter:blur(2px)}
.overlay.on{display:flex}
.modal{background:var(--surface);border-radius:14px;box-shadow:var(--shadow-lg);width:min(860px,94vw);max-height:90vh;display:flex;flex-direction:column;border:1px solid var(--line)}
.modal.sm{width:min(480px,94vw)}
.modal-h{padding:18px 22px 6px;display:flex;align-items:center}
.modal-h h3{margin:0;font-size:17px}
.modal-b{padding:10px 22px;overflow:auto}
.modal-f{padding:14px 22px 18px;display:flex;gap:8px;justify-content:flex-end;border-top:1px solid var(--line)}
.toasts{position:fixed;right:20px;bottom:20px;display:flex;flex-direction:column;gap:8px;z-index:60}
.toast{background:var(--surface);border:1px solid var(--line);border-left:4px solid var(--accent);border-radius:10px;box-shadow:var(--shadow-lg);padding:10px 14px;min-width:260px;max-width:420px;font-size:13px;animation:tin .2s ease-out}
.toast.good{border-left-color:var(--good)} .toast.bad{border-left-color:var(--bad)} .toast.warn{border-left-color:var(--warn)}
@keyframes tin{from{transform:translateY(8px);opacity:0}to{transform:none;opacity:1}}
.drawer{position:fixed;top:0;right:0;bottom:0;width:min(900px,92vw);background:var(--surface);box-shadow:var(--shadow-lg);z-index:45;transform:translateX(100%);transition:transform .2s;display:flex;flex-direction:column;border-left:1px solid var(--line)}
.drawer.on{transform:none}
.drawer-h{padding:16px 20px;display:flex;align-items:center;gap:10px;border-bottom:1px solid var(--line)}
.drawer-b{flex:1;padding:14px 20px;overflow:hidden;display:flex;flex-direction:column}
.menu{position:fixed;background:var(--surface);border:1px solid var(--line);border-radius:10px;box-shadow:var(--shadow-lg);padding:5px;z-index:55;min-width:190px;display:none}
.menu button{display:flex;width:100%;text-align:left;border:0;background:none;padding:7px 10px;border-radius:7px;cursor:pointer;font-size:13px;gap:8px;align-items:center}
.menu button:hover{background:var(--surface-2)}
.menu hr{border:0;border-top:1px solid var(--line);margin:4px 0}
.menu .danger{color:var(--bad-ink)}
.disconnected{position:fixed;inset:0;background:rgba(10,14,22,.65);display:none;align-items:center;justify-content:center;z-index:100;color:#fff;text-align:center}
.disconnected.on{display:flex}
.ov-cols{display:grid;grid-template-columns:minmax(0,2fr) minmax(0,1fr);gap:16px}
.cols-2{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:16px}
.cols-side{display:grid;grid-template-columns:minmax(0,1fr) 320px;gap:16px;align-items:start}
.grid>*,.cols-2>*,.cols-side>*,.ov-cols>*,.lob>*{min-width:0}
.kv{display:grid;grid-template-columns:auto minmax(0,1fr);gap:4px 14px;font-size:12.5px}
.kv .code{word-break:break-all}
.kv div:nth-child(odd){color:var(--muted)}
.health{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:8px 24px}
.health div{display:flex;gap:8px;font-size:13px;align-items:baseline;min-width:0}
.health .d{color:var(--muted);font-size:12px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap}
.cov{padding:10px 0;border-top:1px solid var(--line)}
.cov:first-child{border-top:0}
.cname{font-family:"Cascadia Mono",Consolas,monospace;font-size:11px;color:var(--muted);font-weight:400;white-space:nowrap}
.code{font-family:"Cascadia Mono",Consolas,monospace;font-size:12px}
.kbd{border:1px solid var(--line-2);border-bottom-width:2px;border-radius:5px;padding:0 5px;font-size:11.5px;color:var(--ink-2)}
@media (max-width:1180px){.ov-cols,.cols-side{grid-template-columns:1fr}.cols-2{grid-template-columns:1fr}}
</style>
</head>
<body>
<div class="app">
  <aside class="side">
    <div class="brand"><div class="brand-logo">B</div><div><div class="brand-name">Bilirubin Studio</div><div class="brand-sub">CC3D lobule model</div></div></div>
    <nav class="nav" id="nav"></nav>
    <div class="side-foot"><span class="dot" id="busyDot"></span><span id="busyText">Idle</span>
      <button class="icon-btn" id="themeBtn" title="Light / dark theme"><svg viewBox="0 0 24 24" width="17" height="17" fill="none" stroke="currentColor" stroke-width="2"><path d="M21 12.8A9 9 0 1 1 11.2 3a7 7 0 0 0 9.8 9.8z"/></svg></button></div>
  </aside>
  <main class="main">
    <header class="top"><div><h1 id="pageTitle">Overview</h1><div class="sub" id="pageSub"></div></div><div class="actions" id="topActions"></div></header>
    <div class="content" id="content">

<!-- ================= OVERVIEW ================= -->
<section class="page" id="p-overview">
  <div class="grid">
    <div class="card hero" id="ovNext"></div>
    <div class="tiles" id="ovTiles"></div>
    <div class="ov-cols">
      <div class="grid">
        <div class="card"><div class="card-h"><h3>Now running</h3><span class="hint" id="ovRunHint"></span></div><div class="card-b" id="ovRunning"></div></div>
        <div class="card"><div class="card-h"><h3>Activity</h3><span class="hint">newest first - including while you were away</span><div class="right"><button class="btn sm ghost" data-act="clear-activity">Clear</button></div></div><div class="feed" id="ovFeed" style="margin-top:10px"></div></div>
      </div>
      <div class="grid" style="align-content:start">
        <div class="card"><div class="card-h"><h3>While runs are active</h3></div><div class="card-b grid" style="gap:12px">
          <label class="switch"><input type="checkbox" id="optAwake"> Keep this computer awake</label>
          <div class="muted small" style="margin-top:-6px">Stops Windows sleeping during long CC3D runs (the screen can still turn off).</div>
          <label class="switch"><input type="checkbox" id="optNotify"> Notify me when runs finish</label>
          <div class="muted small" style="margin-top:-6px">Desktop notification and a short sound.</div>
        </div></div>
        <div class="card"><div class="card-h"><h3>Project</h3></div><div class="card-b kv" id="ovProject"></div></div>
        <div class="card"><div class="card-h"><h3>Shortcuts</h3></div><div class="card-b small ink2" style="line-height:2">
          <span class="kbd">Ctrl</span> + <span class="kbd">1</span>…<span class="kbd">9</span> switch pages<br>
          <span class="kbd">N</span> new run (on Runs)<br>Closing the window never stops runs.</div></div>
      </div>
    </div>
  </div>
</section>

<!-- ================= RUNS ================= -->
<section class="page" id="p-runs">
  <div class="card">
    <div class="card-h" style="flex-wrap:wrap;row-gap:10px"><h3>Runs</h3><span class="hint" id="runsHint"></span>
      <div class="seg" id="runsFilter" style="margin-left:8px"></div>
      <div class="right" style="flex-wrap:wrap"><input type="text" id="runsFind" placeholder="Search names, notes, tags" style="width:210px">
        <button class="btn sm primary" id="runsCmp" disabled title="Compare the selected runs side by side">Compare</button>
        <button class="btn sm" id="runsTag" disabled>Tag…</button>
        <button class="btn sm" id="runsSlim" disabled title="Delete the bulky copies of the inputs but keep every result">Slim down…</button>
        <button class="btn sm" data-act="runs-delete-sel" id="runsDelSel" disabled>Delete</button></div></div>
    <div class="tbl-wrap" style="margin-top:12px"><table class="tbl" id="runsTbl"></table></div>
  </div>
</section>

<!-- ================= PARAMETERS ================= -->
<section class="page" id="p-live">
  <div class="grid">
    <div class="card"><div class="card-b row" style="gap:14px">
      <label class="f" style="min-width:260px;flex:1;max-width:420px">Run<select id="lvSrc"></select></label>
      <label class="f" style="min-width:200px">Diagnostics file<select id="lvFile"></select></label>
      <div class="grid" style="gap:4px;align-content:end"><span class="small muted">Status</span><div class="row" id="lvStatus" style="min-height:24px"></div></div>
      <span class="spacer" style="flex:1"></span>
      <label class="switch"><input type="checkbox" id="lvAuto" checked> Live (every 3 s)</label>
      <button class="btn" id="lvCharts" title="Open these outputs on the Charts page">Open in Charts</button>
      <button class="btn" id="lvLog">Full log</button>
    </div></div>
    <div id="lvWait"></div>
    <div class="tiles" id="lvTiles"></div>
    <div class="card" id="lvFocusCard" style="display:none"><div class="card-h"><h3 id="lvFocusT"></h3><span class="hint" id="lvFocusH"></span><div class="right"><button class="btn sm ghost" id="lvFocusPin">Pin</button><button class="btn sm ghost" id="lvFocusX">Close</button></div></div><div class="card-b"><div id="lvFocus"></div></div></div>
    <div class="card" id="lvTgCard" style="display:none"><div class="card-h"><h3>Target checks</h3><span class="hint" id="lvTgHint"></span></div><div class="tbl-wrap" style="margin-top:10px"><table class="tbl" id="lvTg"></table></div></div>
    <div class="card"><div class="card-h"><h3>All outputs</h3><span class="hint" id="lvCount"></span><div class="right">
      <input type="text" id="lvFind" placeholder="Search outputs" style="width:200px">
      <select id="lvGroup"></select>
      <label class="switch small"><input type="checkbox" id="lvHideConst" checked> Hide constant</label></div></div>
      <div class="tbl-wrap" style="margin-top:10px;max-height:70vh"><table class="tbl" id="lvTbl"></table></div></div>
    <div class="card" id="lvProfCard" style="display:none"><div class="card-h"><h3>Where the time goes</h3><span class="hint" id="lvProfHint"></span></div><div class="card-b" id="lvProf"></div></div>
    <div class="card"><div class="card-h"><h3>CC3D output</h3><span class="hint">last lines of the log</span></div><div class="card-b"><div class="console" id="lvCon" style="min-height:120px;max-height:260px"></div></div></div>
  </div>
</section>

<section class="page" id="p-compare">
  <div class="cols-side" style="grid-template-columns:290px minmax(0,1fr)">
    <div class="grid" style="align-content:start">
      <div class="card"><div class="card-h"><h3>Runs to compare</h3><span class="hint">up to 8</span></div><div class="card-b"><input type="text" id="cmpFind" placeholder="Filter (name, condition, tag)" style="width:100%;margin-bottom:8px"><label class="switch small" style="margin-bottom:8px"><input type="checkbox" id="cmpStarred"> starred only</label><div class="picker" id="cmpSrc" style="max-height:62vh"></div></div></div>
    </div>
    <div class="grid" style="align-content:start" id="cmpMain">
      <div class="cmp-runs" id="cmpRuns"></div>
      <div class="card"><div class="card-h"><h3>What was different</h3><span class="hint" id="cmpDiffHint"></span></div><div class="tbl-wrap" style="margin-top:10px;max-height:46vh"><table class="tbl" id="cmpDiff"></table></div></div>
      <div class="card"><div class="card-h" style="flex-wrap:wrap;row-gap:8px"><h3>What came out different</h3><span class="hint" id="cmpOutHint"></span>
        <div class="right" style="flex-wrap:wrap"><div class="seg" id="cmpSet"></div><input type="text" id="cmpOutFind" placeholder="Search outputs" style="width:170px">
          <label class="f small" style="flex-direction:row;align-items:center;gap:6px">Hide changes under<input type="number" id="cmpMin" value="0" min="0" step="1" style="width:64px">%</label>
          <button class="btn sm" id="cmpCharts">Overlay in Charts</button><button class="btn sm" id="cmpCsv">Export CSV</button></div></div>
        <div class="tbl-wrap" style="margin-top:10px;max-height:70vh"><table class="tbl" id="cmpOut"></table></div></div>
    </div>
  </div>
</section>

<section class="page" id="p-dymola">
  <div class="grid">
    <div class="card hero" id="dyHero"></div>
    <div class="tiles" id="dyTiles"></div>
    <div class="cols-side" style="grid-template-columns:minmax(0,1fr) 380px">
      <div class="grid" style="align-content:start">
        <div class="card"><div class="card-h"><h3>What's in the package</h3><span class="hint">simulate any model; the scenarios are ready to run</span></div><div class="tbl-wrap" style="margin-top:10px"><table class="tbl" id="dyModels"></table></div></div>
        <div class="card"><div class="card-h"><h3>Checking the translation</h3></div><div class="card-b" id="dyCheck"></div></div>
        <div class="card"><div class="card-h"><h3>Source</h3><span class="hint" id="dySrcHint"></span><div class="right"><input type="text" id="dyFind" placeholder="Find in source" style="width:200px"><button class="btn sm" id="dyCopy">Copy</button></div></div><div class="card-b"><div class="mo-src" id="dySrc"></div></div></div>
      </div>
      <div class="grid" style="align-content:start">
        <div class="card"><div class="card-h"><h3>Export settings</h3></div><div class="card-b grid" style="gap:12px">
          <label class="f">Output folder<input type="text" id="dyOut"></label>
          <label class="f">Package name<input type="text" id="dyPkg"></label>
          <label class="switch"><input type="checkbox" id="dyAuto"> Update automatically when the model changes</label>
          <div class="muted small" style="margin-top:-6px">Rebuilds within ~10 s of a save to the SBML or pDict (including saves from the Parameters page), so the Dymola files always match the current model.</div>
          <div class="row"><button class="btn" id="dySave">Save settings</button></div>
        </div></div>
        <div class="card"><div class="card-h"><h3>How it maps to CC3D</h3></div><div class="card-b small ink2" style="line-height:1.6">
          <b>Hepatocyte</b> is the SBML model itself: the same model CC3D runs in every hepatocyte, translated line for line (rate laws become Modelica functions, species become concentrations, time in minutes).<br><br>
          <b>WholeBody</b> closes the loop the way the steppables do: bilirubin production into plasma, albumin-free fraction (<span class="code">FuAlbumin</span>) seen by the transporters, conjugates back to plasma (<span class="code">FuConjugated</span>), and one average hepatocyte scaled to the whole liver (1.4 L). Genotypes scale <span class="code">Vmax_Conjugation</span> and <span class="code">Vmax_UGT_step2</span> exactly as the steppables do.<br><br>
          It has <b>no sinusoids, flow or zonation gradient</b>, so it predicts whole-body levels quickly but not the lobular distribution, and it is not calibrated against the CC3D runs.
        </div></div>
      </div>
    </div>
  </div>
</section>

<section class="page" id="p-params">
  <div class="card">
    <div class="card-h"><div class="seg" id="pmTabs"></div><div class="right"><input type="text" id="pmFind" placeholder="Search name, group or description" style="width:260px"><label class="switch small"><input type="checkbox" id="pmChanged"> Changed</label><button class="btn sm" data-act="pm-backups">Backups…</button></div></div>
    <div class="card-b" style="padding-bottom:0"><div class="small ink2" id="pmInfo"></div>
      <div class="zbar" id="pmZot"></div></div>
    <div class="tbl-wrap" style="margin-top:12px;max-height:calc(100vh - 330px)"><table class="tbl" id="pmTbl"></table></div>
    <div id="pmBar" style="display:none;padding:12px 18px;border-top:1px solid var(--line);background:var(--warn-soft)" class="row"><b id="pmCount"></b><span class="small ink2" id="pmBarNote"></span><span class="spacer"></span><button class="btn sm" data-act="pm-discard">Discard</button><button class="btn sm" data-act="pm-try" title="Start a run with these values without changing the project">Try in a new run…</button><button class="btn sm primary" data-act="pm-save">Save to project</button></div>
  </div>
</section>

<!-- ================= LOBULE ================= -->
<section class="page" id="p-lobule">
  <div class="lob">
    <div class="card panel"><div class="card-b grid" style="gap:14px">
      <label class="f">Show<select id="lobSrc"></select></label>
      <label class="f">Colour by<select id="lobField"></select></label>
      <div class="row"><label class="switch"><input type="checkbox" id="lobLog"> Log scale</label><label class="switch"><input type="checkbox" id="lobBorders" checked> Cell outlines</label></div>
      <div id="lobTime"><div class="row small"><b id="lobMcs">–</b><span class="muted" id="lobMin"></span><span class="spacer"></span><button class="btn sm" id="lobPlay">▶ Play</button></div>
        <input type="range" id="lobSlider" min="0" max="0" value="0"></div>
      <div id="lobLegend"></div>
      <div class="muted small" id="lobNote"></div>
    </div></div>
    <div class="stage" id="lobStage"><img id="lobImg" alt="">
      <div class="hud"><button class="btn sm" id="lobFit">Fit</button><button class="btn sm" id="lobZoomIn">+</button><button class="btn sm" id="lobZoomOut">−</button><button class="btn sm" id="lobSave">Save PNG</button></div>
      <div class="info" id="lobInfo"></div>
      <div class="empty" id="lobEmpty" style="position:absolute;inset:0;display:none;align-items:center;justify-content:center;flex-direction:column"></div>
    </div>
  </div>
</section>

<!-- ================= CHARTS ================= -->
<section class="page" id="p-charts">
  <div class="cols-side" style="grid-template-columns:300px minmax(0,1fr)">
    <div class="grid" style="align-content:start">
      <div class="card"><div class="card-h"><h3>Runs to compare</h3><span class="hint">up to 4</span></div><div class="card-b"><input type="text" id="chSrcFind" placeholder="Filter" style="width:100%;margin-bottom:8px"><div class="picker" id="chSrc"></div></div></div>
      <div class="card"><div class="card-h"><h3>Outputs</h3><div class="right"><button class="btn sm ghost" id="chTargetsOnly">Targets</button></div></div><div class="card-b"><input type="text" id="chColFind" placeholder="Filter columns" style="width:100%;margin-bottom:8px"><div class="picker" id="chCols" style="max-height:260px"></div></div></div>
      <div class="card"><div class="card-b grid" style="gap:10px">
        <label class="f">Target bands for<select id="chArm"></select></label>
        <label class="f">Settled = within (% of final)<input type="number" id="chTol" value="1" step="0.5" min="0.1"></label>
        <label class="switch"><input type="checkbox" id="chAuto" checked> Refresh while running</label>
      </div></div>
    </div>
    <div class="grid" style="align-content:start">
      <div class="card"><div class="card-b"><div class="legend" id="chLegend"></div></div></div>
      <div class="charts-grid" id="chGrid"></div>
      <div class="card"><div class="card-h"><h3>Settling check</h3><span class="hint">use it to choose run length: the run only needs to last until every scored output has settled</span></div><div class="tbl-wrap" style="margin-top:10px"><table class="tbl" id="chSettle"></table></div></div>
    </div>
  </div>
</section>

<!-- ================= SWEEP PLAN ================= -->
<section class="page" id="p-plan">
  <div class="grid">
    <div class="card hero" id="pnNext"></div>
    <div class="tiles" id="pnTiles"></div>
    <div class="cols-side" style="grid-template-columns:minmax(0,1fr) 340px">
      <div class="card" id="pnPhases" style="padding:0"></div>
      <div class="grid" style="align-content:start">
        <div class="card"><div class="card-h"><h3>Pre-registration</h3></div><div class="card-b" id="pnPrereg"></div></div>
        <div class="card"><div class="card-h"><h3>Runs at once</h3></div><div class="card-b grid" style="gap:8px">
          <div class="row"><input type="number" id="pnWorkers" min="1" max="16" style="width:80px"><button class="btn sm" data-act="pn-workers">Set</button><span class="small muted" id="pnCores"></span></div>
          <div class="small muted">Plan: 4 at once. Check memory per run in the pilot: 5.5 GB or less → 5; 5.5–7 GB → 4; over 7 GB → 3.</div></div></div>
        <div class="card"><div class="card-h"><h3>Plan log</h3></div><div class="feed" id="pnLog" style="max-height:340px;margin-top:8px"></div></div>
      </div>
    </div>
  </div>
</section>

<!-- ================= SWEEP ================= -->
<section class="page" id="p-sweep">
  <div class="grid">
    <div class="card"><div class="card-b row" style="gap:18px">
      <div><div class="small ink2" style="font-weight:600;margin-bottom:5px">Arms</div><div class="seg" id="swArms"></div></div>
      <label class="f">Samples<input type="text" id="swIds" style="width:130px" placeholder="all  or  0-9, 15"></label>
      <label class="f">At once<input type="number" id="swWorkers" min="1" style="width:80px"></label>
      <div class="small muted" id="swPreview" style="max-width:260px"></div>
      <div class="spacer"></div>
      <div class="row" style="flex-wrap:nowrap"><button class="btn primary" data-act="sw-start">▶ Start</button>
      <button class="btn" data-act="sw-pause" id="swPauseBtn">Pause queue</button>
      <button class="btn danger" data-act="sw-stop">■ Stop all</button></div>
    </div>
    <div style="padding:0 18px 16px"><div class="bar good" style="height:8px"><i id="swBar" style="width:0"></i></div><div class="small ink2" id="swSummary" style="margin-top:8px"></div></div></div>
    <div class="cols-side">
      <div class="card">
        <div class="card-h"><div class="seg" id="swFilter"></div><div class="right"><input type="text" id="swFind" placeholder="Find samples (e.g. 0-9)" style="width:170px"><button class="btn sm" data-act="sw-bulk" id="swBulk" disabled>Actions ▾</button><button class="btn sm" data-act="sw-export">Export CSV</button></div></div>
        <div class="tbl-wrap" style="margin-top:12px;max-height:calc(100vh - 330px)"><table class="tbl" id="swTbl"></table></div>
      </div>
      <div class="card"><div class="card-h"><h3>Target coverage</h3></div><div class="card-b" id="swCover"></div></div>
    </div>
  </div>
</section>

<!-- ================= PIPELINE ================= -->
<section class="page" id="p-pipeline">
  <div class="cols-2" style="grid-template-columns:minmax(380px,520px) minmax(0,1fr)">
    <div class="card" id="plSteps"></div>
    <div class="card" style="display:flex;flex-direction:column;height:calc(100vh - 140px)">
      <div class="card-h"><h3 id="plTitle">Output</h3><div class="right"><button class="btn sm danger" data-act="pl-stop" id="plStop" disabled>■ Stop</button></div></div>
      <div class="card-b" style="flex:1;min-height:0"><div class="console" id="plConsole">Pick a step on the left. Its output appears here live.</div></div>
    </div>
  </div>
</section>

<!-- ================= TARGETS ================= -->
<section class="page" id="p-targets">
  <div class="grid">
    <div class="cols-side">
      <div class="card"><div class="card-h"><h3>Validation targets</h3><span class="hint">TARGETS in lhs_config.py · every pass/fail verdict comes from these bands</span>
        <div class="right"><span class="small" id="tgDirty"></span><button class="btn sm" data-act="tg-add">+ Add</button><button class="btn sm" data-act="tg-revert">Revert</button><button class="btn sm primary" data-act="tg-save">Save</button></div></div>
        <div class="tbl-wrap" style="margin-top:12px"><table class="tbl" id="tgTbl"></table></div></div>
      <div class="card"><div class="card-h"><h3>Sweep settings</h3></div><div class="card-b grid" style="gap:12px" id="tgSettings"></div></div>
    </div>
    <div class="card"><div class="card-h"><h3>Parameter priors</h3><span class="hint">lhs_priors.py · width comes from provenance; influence may only narrow parameters the screen shows don't matter</span>
      <div class="right"><span class="small" id="prDirty"></span><button class="btn sm" data-act="pr-apply">Apply screen suggestions</button><button class="btn sm" data-act="pr-revert">Revert</button><button class="btn sm primary" data-act="pr-save">Save</button></div></div>
      <div class="tbl-wrap" style="margin-top:12px"><table class="tbl" id="prTbl"></table></div></div>
  </div>
</section>

<!-- ================= RESULTS ================= -->
<section class="page" id="p-results">
  <div class="grid">
    <div class="tiles" id="rsTiles"></div>
    <div class="card"><div class="card-h"><div class="seg" id="rsTabs"></div><div class="right"><button class="btn sm" data-act="rs-open-csv">Open results CSV</button><button class="btn sm primary" data-act="rs-analyse">Run analysis</button></div></div>
      <div class="card-b" id="rsBody"></div></div>
  </div>
</section>

<!-- ================= SETTINGS ================= -->
<section class="page" id="p-settings">
  <div class="grid">
    <div class="card"><div class="card-h"><h3>Readiness</h3><div class="right"><button class="btn sm" data-act="st-recheck">Re-check</button></div></div><div class="card-b health" id="stHealth"></div></div>
    <div class="cols-2">
      <div class="card"><div class="card-h"><h3>Studio</h3></div><div class="card-b grid" style="gap:12px">
        <label class="f">Simulation folder (holds lhs_config.py)<input type="text" id="stSim"></label>
        <label class="f">CompuCell3D python.exe<input type="text" id="stPy"></label>
        <div class="row"><button class="btn sm" data-act="st-detect">Detect</button><button class="btn sm" data-act="st-test">Test Python</button><span class="small muted" id="stPyRes"></span></div>
        <label class="f">Folder for regular runs<input type="text" id="stHome"></label>
        <div class="row"><span class="spacer"></span><button class="btn primary sm" data-act="st-save-app">Save</button></div>
      </div></div>
      <div class="card"><div class="card-h"><h3>Study paths</h3><span class="hint">lhs_config.py</span></div><div class="card-b grid" style="gap:12px">
        <label class="f">Project folder<input type="text" id="stPROJECT_DIR"></label>
        <label class="f">.cc3d file name<input type="text" id="stCC3D_FILE"></label>
        <label class="f">CC3D run script<input type="text" id="stRUNSCRIPT"></label>
        <label class="f">Sweep runs folder (short, outside the project)<input type="text" id="stRUNS_ROOT"></label>
        <div class="row"><span class="spacer"></span><button class="btn primary sm" data-act="st-save-paths">Save to lhs_config.py</button></div>
      </div></div>
    </div>
    <div class="cols-2">
      <div class="card"><div class="card-h"><h3>Project run length</h3></div><div class="card-b grid" style="gap:10px">
        <div class="small ink2" id="stStepsInfo"></div>
        <div class="row"><input type="number" id="stSteps" style="width:140px"><span class="small muted">MCS · 60 MCS = 1 simulated minute</span><span class="spacer"></span><button class="btn sm primary" data-act="st-save-steps">Save</button></div>
        <div class="small muted">Used by sweep runs and CC3D Player. Regular runs set their own length and never change this file.</div>
      </div></div>
      <div class="card"><div class="card-h"><h3>Zotero</h3></div><div class="card-b grid" style="gap:10px"><div class="small ink2">Links parameters to the papers they came from, using your Zotero library. Sources are shown and confirmed on the Parameters page.</div><div class="row"><button class="btn sm" data-act="zot-settings">Zotero settings…</button><button class="btn sm" data-act="zot-sync">Sync now</button></div></div></div>
      <div class="card"><div class="card-h"><h3>Google Drive auto-save</h3><span class="hint" id="drHint"></span></div><div class="card-b grid" style="gap:10px"><div class="small ink2" id="drInfo">Saves each run's results and simulation files to a Google Drive folder while it runs and when it finishes.</div><div class="row"><button class="btn sm" data-act="drive-settings" id="drSetBtn">Set up…</button><button class="btn sm" data-act="drive-sync" id="drSyncBtn">Save now</button><button class="btn sm ghost" data-act="drive-open" id="drOpenBtn">Open in Drive</button></div></div></div>
      <div class="card"><div class="card-h"><h3>Housekeeping</h3></div><div class="card-b grid" style="gap:10px">
        <div class="small ink2" id="stDisk">–</div>
        <div class="row"><button class="btn sm" data-act="st-disk">Measure disk use</button><button class="btn sm" data-act="st-clean">Clean up work folders</button><button class="btn sm" data-act="st-archive">Archive sweep results</button></div>
        <div class="row"><button class="btn sm ghost" data-open="sim">Simulation folder</button><button class="btn sm ghost" data-open="runs_home">Runs folder</button><button class="btn sm ghost" data-open="sweep_runs">Sweep runs folder</button><button class="btn sm ghost" data-open="logs">Logs</button></div>
      </div></div>
    </div>
    <div class="card"><div class="card-h"><h3>CompuCell3D processes on this computer</h3><span class="hint">includes runs left over after a crash; your own CC3D Player window shows here too</span><div class="right"><button class="btn sm" data-act="st-procs">Find</button><button class="btn sm danger" data-act="st-kill" id="stKill" disabled>Kill selected</button></div></div>
      <div class="tbl-wrap" style="margin-top:12px"><table class="tbl" id="stProcs"><tr><td class="muted">Press Find.</td></tr></table></div></div>
    <div class="card"><div class="card-b row"><div class="small muted" id="stAbout"></div><span class="spacer"></span><button class="btn sm danger" data-act="quit">Quit Studio</button></div></div>
  </div>
</section>

    </div>
  </main>
</div>

<div class="overlay" id="overlay"><div class="modal" id="modal"></div></div>
<div class="drawer" id="drawer"><div class="drawer-h"><h3 id="drawerTitle" style="margin:0;font-size:15px"></h3><span class="small muted" id="drawerSub"></span><span class="spacer"></span><button class="btn sm" id="drawerClose">Close</button></div><div class="drawer-b"><div class="console" id="drawerLog"></div></div></div>
<div class="menu" id="menu"></div>
<div class="tip" id="tip"></div>
<div class="toasts" id="toasts"></div>
<div id="updBar" style="display:none;position:fixed;left:50%;transform:translateX(-50%);top:10px;z-index:60;background:var(--surface);border:1px solid var(--accent);box-shadow:var(--shadow-lg);border-radius:12px;padding:10px 14px;align-items:center;gap:12px;font-size:13px"><b>Studio has been updated.</b><span class="ink2">Restart to use the new version; runs keep going.</span><button class="btn sm primary" id="updGo">Restart Studio</button></div>
<div class="disconnected" id="disc"><div><div style="font-size:20px;font-weight:650;margin-bottom:6px"><span class="spinner" style="vertical-align:-1px;margin-right:8px"></span>Reconnecting to Studio…</div><div style="opacity:.8" id="discMsg">Runs that were going are still going. This clears by itself.</div></div></div>

<script>
"use strict";
const TOKEN = "__TOKEN__";
const $ = (s, el = document) => el.querySelector(s);
const $$ = (s, el = document) => [...el.querySelectorAll(s)];
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
const css = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();

async function api(path, body) {
  const opt = {headers: {"X-Studio-Token": TOKEN}};
  if (body !== undefined) { opt.method = "POST"; opt.body = JSON.stringify(body); opt.headers["Content-Type"] = "application/json"; }
  let r;
  try { r = await fetch("/api/" + path, opt); } catch (e) { connLost(); throw e; }
  const j = await r.json().catch(() => ({}));
  if (!r.ok) throw new Error(j.error || r.statusText);
  return j;
}
function apiQ(path, q) { return api(path + "?" + new URLSearchParams(q)); }

/* ---------- formatting ---------- */
function fmt(v, d = 3) {
  if (v === null || v === undefined || !isFinite(v)) return "–";
  const a = Math.abs(v);
  if (a !== 0 && (a < 1e-3 || a >= 1e5)) return v.toExponential(d - 1);
  return Number(v.toPrecision(d)).toString();
}
function dur(s) {
  if (s === null || s === undefined || !isFinite(s)) return "–";
  s = Math.round(s);
  if (s < 60) return s + "s";
  let m = Math.floor(s / 60); if (m < 60) return m + "m " + String(s % 60).padStart(2, "0") + "s";
  let h = Math.floor(m / 60); m = m % 60; if (h < 48) return h + "h " + String(m).padStart(2, "0") + "m";
  return Math.floor(h / 24) + "d " + (h % 24) + "h";
}
function ago(t) {
  const s = Date.now() / 1000 - t;
  if (s < 60) return "just now"; if (s < 3600) return Math.floor(s / 60) + " min ago";
  if (s < 86400) return Math.floor(s / 3600) + " h ago";
  return new Date(t * 1000).toLocaleDateString(undefined, {month: "short", day: "numeric"}) + " " + new Date(t * 1000).toLocaleTimeString([], {hour: "2-digit", minute: "2-digit"});
}
function when(t) { return t ? new Date(t * 1000).toLocaleString(undefined, {month: "short", day: "numeric", hour: "2-digit", minute: "2-digit"}) : "–"; }
const STATUS = {running:["run","Running"], preparing:["run","Preparing"], queued:["run","Queued"], done:["good","Done"],
  failed:["bad","Failed"], error:["bad","Patch error"], stopped:["warn","Stopped"], short:["warn","Too short"], pending:["muted","Not started"]};
function pill(st, text) { const [k, l] = STATUS[st] || ["muted", st]; return `<span class="pill ${k}">${esc(text || l)}</span>`; }
function prog(pct, extra) {
  if (pct === null || pct === undefined) return '<span class="muted">–</span>';
  const p = Math.round(pct * 100);
  return `<div class="prog"><div class="bar ${p >= 100 ? "good" : ""}"><i style="width:${p}%"></i></div><span>${p}%</span></div>` + (extra ? `<div class="small muted">${esc(extra)}</div>` : "");
}

/* ---------- toasts, menus, modals, drawer ---------- */
function toast(msg, kind = "info", ms = 5000) {
  const t = document.createElement("div"); t.className = "toast " + kind; t.textContent = msg;
  $("#toasts").appendChild(t); setTimeout(() => t.remove(), ms);
}
async function guard(fn, okMsg) { try { const r = await fn(); if (okMsg) toast(okMsg, "good"); return r; } catch (e) { toast(e.message, "bad", 8000); } }
function menu(x, y, items) {
  const m = $("#menu"); m.innerHTML = "";
  for (const it of items) {
    if (it === "-") { m.appendChild(document.createElement("hr")); continue; }
    const b = document.createElement("button"); b.textContent = it.label; if (it.danger) b.className = "danger";
    b.onclick = () => { hideMenu(); it.fn(); }; m.appendChild(b);
  }
  m.style.display = "block";
  const r = m.getBoundingClientRect();
  m.style.left = Math.min(x, innerWidth - r.width - 8) + "px"; m.style.top = Math.min(y, innerHeight - r.height - 8) + "px";
}
function hideMenu() { $("#menu").style.display = "none"; }
document.addEventListener("click", e => { if (!e.target.closest("#menu") && !e.target.closest("[data-menu]")) hideMenu(); });
function modal(html, cls = "") { const m = $("#modal"); m.className = "modal " + cls; m.innerHTML = html; $("#overlay").classList.add("on"); return m; }
function closeModal() { $("#overlay").classList.remove("on"); }
$("#overlay").addEventListener("mousedown", e => { if (e.target.id === "overlay") closeModal(); });
function confirmBox(title, text, okLabel = "OK", danger = false) {
  return new Promise(res => {
    const m = modal(`<div class="modal-h"><h3>${esc(title)}</h3></div><div class="modal-b"><p class="ink2" style="margin:4px 0 8px;white-space:pre-line">${esc(text)}</p></div>
      <div class="modal-f"><button class="btn" id="cfNo">Cancel</button><button class="btn ${danger ? "danger" : "primary"}" id="cfOk">${esc(okLabel)}</button></div>`, "sm");
    $("#cfNo", m).onclick = () => { closeModal(); res(false); };
    $("#cfOk", m).onclick = () => { closeModal(); res(true); };
  });
}
let drawerTimer = null, drawerPos = -1, drawerQ = null;
function openLog(title, q) {
  drawerQ = q; drawerPos = -1; $("#drawerTitle").textContent = title; $("#drawerLog").innerHTML = "";
  $("#drawer").classList.add("on"); pollDrawer(); clearInterval(drawerTimer); drawerTimer = setInterval(pollDrawer, 2000);
}
async function pollDrawer() {
  if (!drawerQ) return;
  const r = await apiQ("runs/log", Object.assign({pos: drawerPos}, drawerQ)).catch(() => null);
  if (!r) return;
  $("#drawerSub").textContent = r.path || (r.missing ? "no log yet" : "");
  if (r.text) appendConsole($("#drawerLog"), r.text);
  drawerPos = r.pos;
}
$("#drawerClose").onclick = () => { $("#drawer").classList.remove("on"); clearInterval(drawerTimer); drawerQ = null; };
function appendConsole(el, text) {
  const atEnd = el.scrollTop + el.clientHeight >= el.scrollHeight - 30;
  const frag = document.createDocumentFragment();
  for (const line of text.split(/(?<=\n)/)) {
    const s = document.createElement("span"); const low = line.toLowerCase();
    if (/traceback|error|failed|exception/.test(low)) s.className = "e";
    else if (/^#|^===|^\[studio\]/.test(line)) s.className = "h";
    else if (/ ok\b|wrote |simulation finished|finished/.test(low)) s.className = "o";
    s.textContent = line; frag.appendChild(s);
  }
  el.appendChild(frag);
  while (el.childNodes.length > 8000) el.removeChild(el.firstChild);
  if (atEnd) el.scrollTop = el.scrollHeight;
}

/* ---------- charts (SVG) ---------- */
/* ---------- plain-English names: "Free UCB in hepatocyte (BLU_uM)" ---------- */
let LBL = {};
function lk(code) { code = String(code ?? ""); if (LBL[code]) return LBL[code]; const i = code.lastIndexOf(":"); return i >= 0 ? LBL[code.slice(i + 1)] : null; }
function cn(code) { code = String(code ?? ""); const i = code.lastIndexOf(":"); return i >= 0 && LBL[code.slice(i + 1)] ? code.slice(i + 1) : code; }
function pn(code) { const g = lk(code); return g ? g.name : cn(code); }
function unitOf(code) { const g = lk(code); return g && g.unit && !["ratio", "fraction", "count", "0/1"].includes(g.unit) ? g.unit : ""; }
function nameText(code) { const g = lk(code); return g ? `${g.name} (${cn(code)})` : cn(code); }
function nameHtml(code, withUnit = false) {
  const g = lk(code), c = cn(code);
  if (!g) return `<span class="code">${esc(c)}</span>`;
  return `<span title="${esc((g.desc || "") + (g.check ? " (internal check value)" : ""))}">${esc(g.name)}</span>${withUnit && g.unit ? ` <span class="muted small">${esc(g.unit)}</span>` : ""} <span class="cname">(${esc(c)})</span>`;
}
api("labels").then(r => { LBL = r || {}; if (typeof go === "function" && page) (LOADERS[page] || (() => {}))(); }).catch(() => {});

function niceTicks(lo, hi, n = 5) {
  if (!isFinite(lo) || !isFinite(hi)) return [];
  if (hi === lo) { hi = lo + 1; }
  const span = hi - lo, step0 = span / n, mag = Math.pow(10, Math.floor(Math.log10(step0)));
  const step = [1, 2, 2.5, 5, 10].map(m => m * mag).find(s => span / s <= n) || 10 * mag;
  const out = []; for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(+v.toPrecision(12));
  return out;
}
const SVGNS = "http://www.w3.org/2000/svg";
function el(tag, attrs, parent) { const e = document.createElementNS(SVGNS, tag); for (const k in attrs) e.setAttribute(k, attrs[k]); if (parent) parent.appendChild(e); return e; }
function showTip(x, y, html) { const t = $("#tip"); t.innerHTML = html; t.style.display = "block"; const r = t.getBoundingClientRect(); t.style.left = Math.min(x + 14, innerWidth - r.width - 8) + "px"; t.style.top = Math.min(y + 14, innerHeight - r.height - 8) + "px"; }
function hideTip() { $("#tip").style.display = "none"; }
function axisText(g, x, y, txt, anchor = "middle") { const t = el("text", {x, y, "text-anchor": anchor, "font-size": 11, fill: css("--muted")}, g); t.textContent = txt; return t; }

function lineChart(box, o) {
  box.innerHTML = ""; const W = Math.max(280, box.clientWidth), H = o.height || 230, m = {l: 54, r: 12, t: 8, b: 30};
  const svg = el("svg", {viewBox: `0 0 ${W} ${H}`, height: H}, box);
  let xs = [], ys = [];
  for (const s of o.series) for (let i = 0; i < s.t.length; i++) if (isFinite(s.y[i]) && s.y[i] !== null) { xs.push(s.t[i]); ys.push(s.y[i]); }
  if (!xs.length) { axisText(svg, W / 2, H / 2, "no data"); return; }
  let x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  if (o.band) { y0 = Math.min(y0, o.band[0]); y1 = Math.max(y1, o.band[1]); }
  if (y1 === y0) { y1 += Math.abs(y1) * 0.05 || 1; y0 -= Math.abs(y0) * 0.05 || 1; }
  const pad = (y1 - y0) * 0.06; y0 -= pad; y1 += pad; if (x1 === x0) x1 = x0 + 1;
  const X = v => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r), Y = v => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
  const g = el("g", {}, svg);
  for (const v of niceTicks(y0, y1, 5)) { el("line", {x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), stroke: css("--grid"), "stroke-width": 1}, g); axisText(g, m.l - 8, Y(v) + 4, fmt(v), "end"); }
  for (const v of niceTicks(x0, x1, 6)) axisText(g, X(v), H - m.b + 16, fmt(v));
  el("line", {x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, stroke: css("--axis")}, g);
  if (o.xlabel) axisText(g, W - m.r, H - 2, o.xlabel, "end");
  if (o.band) {
    const r = el("rect", {x: m.l, width: W - m.l - m.r, y: Y(o.band[1]), height: Math.max(1, Y(o.band[0]) - Y(o.band[1])), fill: css("--good"), opacity: 0.11}, g);
    const tt = el("title", {}, r); tt.textContent = `target ${o.band[0]}–${o.band[1]}`;
  }
  for (const mk of o.markers || []) if (isFinite(mk.x)) el("line", {x1: X(mk.x), x2: X(mk.x), y1: m.t, y2: H - m.b, stroke: mk.color, "stroke-dasharray": "3 3", "stroke-width": 1.2}, g);
  for (const s of o.series) {
    let d = "", pen = false;
    for (let i = 0; i < s.t.length; i++) { const v = s.y[i]; if (v === null || !isFinite(v)) { pen = false; continue; } d += (pen ? "L" : "M") + X(s.t[i]).toFixed(1) + " " + Y(v).toFixed(1); pen = true; }
    el("path", {d, fill: "none", stroke: s.color, "stroke-width": 2, "stroke-linejoin": "round", "stroke-dasharray": s.dash ? "5 4" : ""}, g);
  }
  // hover
  const cross = el("line", {y1: m.t, y2: H - m.b, stroke: css("--axis"), "stroke-width": 1, visibility: "hidden"}, svg);
  const dots = o.series.map(s => el("circle", {r: 4, fill: s.color, stroke: css("--surface"), "stroke-width": 2, visibility: "hidden"}, svg));
  const hit = el("rect", {x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: "transparent"}, svg);
  hit.addEventListener("mousemove", ev => {
    const pt = svg.getBoundingClientRect(), sx = (ev.clientX - pt.left) * (W / pt.width), xv = x0 + (sx - m.l) / (W - m.l - m.r) * (x1 - x0);
    let rows = [];
    o.series.forEach((s, k) => {
      let best = -1, bd = Infinity; for (let i = 0; i < s.t.length; i++) { const dd = Math.abs(s.t[i] - xv); if (dd < bd && s.y[i] !== null && isFinite(s.y[i])) { bd = dd; best = i; } }
      if (best < 0) { dots[k].setAttribute("visibility", "hidden"); return; }
      dots[k].setAttribute("cx", X(s.t[best])); dots[k].setAttribute("cy", Y(s.y[best])); dots[k].setAttribute("visibility", "visible");
      rows.push(`<div class="r"><span><span class="sw" style="background:${s.color}"></span>${esc(s.name)}</span><b>${fmt(s.y[best], 4)}</b></div>`);
    });
    cross.setAttribute("x1", X(xv)); cross.setAttribute("x2", X(xv)); cross.setAttribute("visibility", "visible");
    showTip(ev.clientX, ev.clientY, `<div class="k">${esc(o.xlabel || "x")} ${fmt(xv, 4)}</div>` + rows.join("") + (o.band ? `<div class="k" style="margin-top:4px">target ${o.band[0]}–${o.band[1]}</div>` : ""));
  });
  hit.addEventListener("mouseleave", () => { hideTip(); cross.setAttribute("visibility", "hidden"); dots.forEach(d => d.setAttribute("visibility", "hidden")); });
}

function scatterChart(box, o) {
  box.innerHTML = ""; const W = Math.max(300, box.clientWidth), H = o.height || 380, m = {l: 58, r: 16, t: 10, b: 40};
  const svg = el("svg", {viewBox: `0 0 ${W} ${H}`, height: H}, box);
  const pts = o.points.filter(p => isFinite(p.x) && isFinite(p.y) && (!o.xlog || p.x > 0));
  if (!pts.length) { axisText(svg, W / 2, H / 2, "no results yet - run the analysis"); return; }
  const tx = v => o.xlog ? Math.log10(v) : v;
  let x0 = Math.min(...pts.map(p => tx(p.x))), x1 = Math.max(...pts.map(p => tx(p.x)));
  let y0 = Math.min(...pts.map(p => p.y)), y1 = Math.max(...pts.map(p => p.y));
  if (o.band) { y0 = Math.min(y0, o.band[0]); y1 = Math.max(y1, o.band[1]); }
  const px = (x1 - x0) * 0.05 || 1, py = (y1 - y0) * 0.06 || 1; x0 -= px; x1 += px; y0 -= py; y1 += py;
  const X = v => m.l + (tx(v) - x0) / (x1 - x0) * (W - m.l - m.r), Y = v => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
  for (const v of niceTicks(y0, y1, 6)) { el("line", {x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), stroke: css("--grid")}, svg); axisText(svg, m.l - 8, Y(v) + 4, fmt(v), "end"); }
  const xt = o.xlog ? niceTicks(x0, x1, 6).map(v => Math.pow(10, v)) : niceTicks(x0, x1, 6);
  for (const v of xt) axisText(svg, X(v), H - m.b + 16, fmt(v));
  el("line", {x1: m.l, x2: W - m.r, y1: H - m.b, y2: H - m.b, stroke: css("--axis")}, svg);
  axisText(svg, (W + m.l) / 2, H - 4, o.xlabel + (o.xlog ? " (log scale)" : ""));
  const yl = axisText(svg, 14, (H - m.b + m.t) / 2, o.ylabel); yl.setAttribute("transform", `rotate(-90 14 ${(H - m.b + m.t) / 2})`);
  if (o.band) el("rect", {x: m.l, width: W - m.l - m.r, y: Y(o.band[1]), height: Math.max(1, Y(o.band[0]) - Y(o.band[1])), fill: css("--good"), opacity: 0.11}, svg);
  if (o.baseline && (!o.xlog || o.baseline > 0)) el("line", {x1: X(o.baseline), x2: X(o.baseline), y1: m.t, y2: H - m.b, stroke: css("--s2"), "stroke-dasharray": "3 3"}, svg);
  for (const p of pts.sort((a, b) => a.on - b.on)) {
    const c = el("circle", {cx: X(p.x), cy: Y(p.y), r: 5, fill: p.on ? css("--s1") : css("--muted"), "fill-opacity": p.on ? 1 : .55, stroke: css("--chart"), "stroke-width": 2}, svg);
    c.addEventListener("mousemove", ev => showTip(ev.clientX, ev.clientY, `<div><b>${p.on ? "passes every target" : "fails ≥1 target"}</b></div><div class="r"><span class="k">${esc(o.xlabel)}</span><b>${fmt(p.x, 4)}</b></div><div class="r"><span class="k">${esc(o.ylabel)}</span><b>${fmt(p.y, 4)}</b></div>`));
    c.addEventListener("mouseleave", hideTip);
  }
}

function mix(a, b, t) { const pa = a.match(/\w\w/g).map(h => parseInt(h, 16)), pb = b.match(/\w\w/g).map(h => parseInt(h, 16)); return "#" + pa.map((v, i) => Math.round(v + (pb[i] - v) * t).toString(16).padStart(2, "0")).join(""); }
function divColor(v) { const lo = css("--div-lo"), mid = css("--div-mid"), hi = css("--div-hi"); if (!isFinite(v)) return css("--surface-2"); v = Math.max(-1, Math.min(1, v)); return v < 0 ? mix(mid, lo, -v) : mix(mid, hi, v); }
function heatmap(box, rows, cols, M, P) {
  box.innerHTML = ""; if (!rows.length) { box.innerHTML = '<div class="empty"><b>No sensitivity results yet</b>Run the analysis once sweep runs have finished.</div>'; return; }
  const cw = Math.max(34, Math.min(60, (box.clientWidth - 230) / cols.length)), ch = 34, L = 230, T = 8, B = 120;
  const W = L + cw * cols.length + 10, H = T + ch * rows.length + B;
  const svg = el("svg", {viewBox: `0 0 ${W} ${H}`, height: H, style: `max-width:${W}px`}, box);
  const short = s => { s = pn(s); return s.length > 34 ? s.slice(0, 33) + "…" : s; };
  rows.forEach((r, i) => { const t = axisText(svg, L - 8, T + ch * i + ch / 2 + 4, short(r), "end"); t.setAttribute("fill", css("--ink-2")); const tt = el("title", {}, t); tt.textContent = nameText(r); });
  cols.forEach((c, j) => { const x = L + cw * j + cw / 2, y = T + ch * rows.length + 10; const t = axisText(svg, x, y, short(c), "end"); t.setAttribute("transform", `rotate(-55 ${x} ${y})`); const tt = el("title", {}, t); tt.textContent = nameText(c); });
  rows.forEach((r, i) => cols.forEach((c, j) => {
    const v = M[i][j], rect = el("rect", {x: L + cw * j + 1, y: T + ch * i + 1, width: cw - 2, height: ch - 2, rx: 4, fill: divColor(v)}, svg);
    if (isFinite(v) && Math.abs(v) >= 0.3) { const t = el("text", {x: L + cw * j + cw / 2, y: T + ch * i + ch / 2 + 4, "text-anchor": "middle", "font-size": 10.5, fill: css("--ink"), "font-weight": P[i][j] < 0.05 ? 700 : 400}, svg); t.textContent = (v > 0 ? "+" : "") + v.toFixed(2); t.style.pointerEvents = "none"; }
    rect.addEventListener("mousemove", ev => showTip(ev.clientX, ev.clientY, `<div><b>${esc(nameText(c))}</b> → ${esc(nameText(r))}</div><div class="r"><span class="k">PRCC</span><b>${isFinite(v) ? v.toFixed(3) : "–"}</b></div><div class="r"><span class="k">p</span><b>${fmt(P[i][j], 2)}</b></div>`));
    rect.addEventListener("mouseleave", hideTip);
  }));
}

/* ---------- navigation ---------- */
const ICONS = {
  overview: '<path d="M3 13h8V3H3zM13 21h8V11h-8zM3 21h8v-6H3zM13 3v6h8V3z"/>',
  runs: '<polygon points="6 4 20 12 6 20 6 4"/>',
  params: '<line x1="4" y1="21" x2="4" y2="14"/><line x1="4" y1="10" x2="4" y2="3"/><line x1="12" y1="21" x2="12" y2="12"/><line x1="12" y1="8" x2="12" y2="3"/><line x1="20" y1="21" x2="20" y2="16"/><line x1="20" y1="12" x2="20" y2="3"/><line x1="1" y1="14" x2="7" y2="14"/><line x1="9" y1="8" x2="15" y2="8"/><line x1="17" y1="16" x2="23" y2="16"/>',
  lobule: '<polygon points="12 2 21 7 21 17 12 22 3 17 3 7 12 2"/><circle cx="12" cy="12" r="3"/>',
  live: '<path d="M22 12h-4l-3 9L9 3l-3 9H2"/>',
  compare: '<rect x="3" y="4" width="7" height="16" rx="1.5"/><rect x="14" y="4" width="7" height="16" rx="1.5"/><path d="M10 9h4M10 15h4"/>',
  dymola: '<path d="M21 16V8a2 2 0 0 0-1-1.73l-7-4a2 2 0 0 0-2 0l-7 4A2 2 0 0 0 3 8v8a2 2 0 0 0 1 1.73l7 4a2 2 0 0 0 2 0l7-4A2 2 0 0 0 21 16z"/><path d="M3.3 7L12 12l8.7-5M12 22V12"/>',
  charts: '<path d="M3 3v18h18"/><path d="M7 15l4-4 3 3 5-6"/>',
  plan: '<path d="M9 5H7a2 2 0 0 0-2 2v12a2 2 0 0 0 2 2h10a2 2 0 0 0 2-2V7a2 2 0 0 0-2-2h-2"/><rect x="9" y="3" width="6" height="4" rx="1"/><path d="M9 12l2 2 4-4"/><path d="M9 17h6"/>',
  sweep: '<rect x="3" y="3" width="7" height="7" rx="1"/><rect x="14" y="3" width="7" height="7" rx="1"/><rect x="3" y="14" width="7" height="7" rx="1"/><rect x="14" y="14" width="7" height="7" rx="1"/>',
  pipeline: '<circle cx="5" cy="6" r="2"/><circle cx="12" cy="12" r="2"/><circle cx="19" cy="18" r="2"/><path d="M6.5 7.5l4 3M13.5 13.5l4 3"/>',
  targets: '<circle cx="12" cy="12" r="9"/><circle cx="12" cy="12" r="5"/><circle cx="12" cy="12" r="1"/>',
  results: '<path d="M4 20V10M10 20V4M16 20v-7M22 20H2"/>',
  settings: '<circle cx="12" cy="12" r="3"/><path d="M19.4 15a1.7 1.7 0 0 0 .3 1.8l.1.1a2 2 0 1 1-2.8 2.8l-.1-.1a1.7 1.7 0 0 0-1.8-.3 1.7 1.7 0 0 0-1 1.5V21a2 2 0 1 1-4 0v-.1a1.7 1.7 0 0 0-1.1-1.5 1.7 1.7 0 0 0-1.8.3l-.1.1a2 2 0 1 1-2.8-2.8l.1-.1a1.7 1.7 0 0 0 .3-1.8 1.7 1.7 0 0 0-1.5-1H3a2 2 0 1 1 0-4h.1a1.7 1.7 0 0 0 1.5-1.1 1.7 1.7 0 0 0-.3-1.8l-.1-.1a2 2 0 1 1 2.8-2.8l.1.1a1.7 1.7 0 0 0 1.8.3H9a1.7 1.7 0 0 0 1-1.5V3a2 2 0 1 1 4 0v.1a1.7 1.7 0 0 0 1 1.5 1.7 1.7 0 0 0 1.8-.3l.1-.1a2 2 0 1 1 2.8 2.8l-.1.1a1.7 1.7 0 0 0-.3 1.8V9a1.7 1.7 0 0 0 1.5 1H21a2 2 0 1 1 0 4h-.1a1.7 1.7 0 0 0-1.5 1z"/>'};
const PAGES = [
  ["overview", "Overview", "What's happening and what to do next", null],
  ["runs", "Runs", "Single CC3D runs in a private copy of the project - your files never change", "Model"],
  ["live", "Live diagnostics", "Every diagnostics output of a run as it is written - values, trends and target checks", null],
  ["params", "Parameters", "Every value the simulation uses - pDict, SBML and CC3D - editable here", null],
  ["lobule", "Lobule viewer", "The cell lattice, like CC3D Player - colour by cell type or per-cell values", null],
  ["charts", "Charts", "Any run's diagnostics against the target bands", null],
  ["compare", "Compare runs", "Side by side: what was different between runs, and what came out different", null],
  ["dymola", "Dymola export", "Turn the current model into a Modelica package Dymola can open and run", null],
  ["plan", "Sweep plan", "The pre-registered sensitivity sweep, phase by phase", "Uncertainty study"],
  ["sweep", "Sweep", "The LHS uncertainty sweep - several CC3D runs at once", null],
  ["pipeline", "Pipeline", "Screen → design → test → analyse", null],
  ["targets", "Targets & priors", "What counts as a pass, and how widely each parameter is sampled", null],
  ["results", "Results", "Sweep analysis: coverage, sensitivity, constrained parameters", null],
  ["settings", "Settings & tools", "Paths, Python, housekeeping and processes", "Studio"]];
let page = localStorage.getItem("page") || "overview";
function buildNav() {
  const nav = $("#nav"); nav.innerHTML = "";
  for (const [id, label, , sec] of PAGES) {
    if (sec) { const s = document.createElement("div"); s.className = "nav-sec"; s.textContent = sec; nav.appendChild(s); }
    const a = document.createElement("a"); a.dataset.page = id;
    a.innerHTML = `<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round">${ICONS[id]}</svg><span>${label}</span><span class="badge" style="display:none"></span>`;
    a.onclick = () => go(id); nav.appendChild(a);
  }
}
function go(id) {
  if (!PAGES.find(p => p[0] === id)) id = "overview";
  page = id; try { localStorage.setItem("page", id); } catch (e) {}
  $$(".page").forEach(p => p.classList.toggle("active", p.id === "p-" + id));
  $$("#nav a").forEach(a => a.classList.toggle("active", a.dataset.page === id));
  const P = PAGES.find(p => p[0] === id); $("#pageTitle").textContent = P[1]; $("#pageSub").textContent = P[2];
  renderTopActions(); hideTip(); (LOADERS[id] || (() => {}))();
}
function renderTopActions() {
  const a = $("#topActions"); a.innerHTML = "";
  if (page === "runs") a.innerHTML = `<button class="btn" data-act="runs-import" title="Add results from an older run folder or a bilirubin_diag CSV so you can compare them here">Import results…</button><button class="btn" data-act="runs-export" title="Download the runs table with key results as CSV">Export table</button><button class="btn" data-act="player-project" title="Open the project itself in CompuCell3D Player">Open project in CC3D Player</button><button class="btn" data-open="runs_home">Runs folder</button><button class="btn primary" data-act="new-run">+ New run</button>`;
  if (page === "overview") a.innerHTML = `<button class="btn" data-act="goto-runs-new">+ New run</button>`;
}
document.addEventListener("keydown", e => {
  if ((e.ctrlKey || e.metaKey) && /^[1-9]$/.test(e.key)) { const p = PAGES[+e.key - 1]; if (p) { e.preventDefault(); go(p[0]); } }
  if (e.key === "Escape") { closeModal(); hideMenu(); }
  if (e.key.toLowerCase() === "n" && page === "runs" && !/INPUT|TEXTAREA|SELECT/.test(document.activeElement.tagName) && !$("#overlay").classList.contains("on")) newRunForm();
});

/* ---------- theme ---------- */
function applyTheme(t) { if (t) document.documentElement.setAttribute("data-theme", t); else document.documentElement.removeAttribute("data-theme"); }
try { applyTheme(localStorage.getItem("theme")); } catch (e) {}
$("#themeBtn").onclick = () => {
  const dark = matchMedia("(prefers-color-scheme: dark)").matches;
  const cur = document.documentElement.getAttribute("data-theme") || (dark ? "dark" : "light");
  const nxt = cur === "dark" ? "light" : "dark"; applyTheme(nxt); try { localStorage.setItem("theme", nxt); } catch (e) {}
  (LOADERS[page] || (() => {}))();
};

/* ---------- global state polling ---------- */
let ST = null, noticeSince = 0, firstState = true, failCount = 0;
let lostSince = 0;
function connLost() {
  failCount++;
  if (failCount > 3) {
    if (!lostSince) lostSince = Date.now();
    $("#disc").classList.add("on");
    if (Date.now() - lostSince > 30000) $("#discMsg").textContent = "Still trying. If Studio itself was closed, open Bilirubin Studio again: this window reconnects to it automatically.";
  }
}
document.addEventListener("visibilitychange", () => { if (!document.hidden) pollState(); });
addEventListener("focus", () => pollState());
async function pollState() {
  try {
    const s = await apiQ("state", {since: noticeSince});
    if (lostSince && ST && s.app && ST.app && s.app.pid !== ST.app.pid) { location.reload(); return; }   // Studio restarted
    failCount = 0; lostSince = 0; $("#disc").classList.remove("on");
    ST = s;
    for (const n of s.notices) {
      noticeSince = Math.max(noticeSince, n.id);
      if (firstState) continue;
      toast(n.msg, n.kind);
      if (n.notify) notifyDesktop(n.msg);
    }
    firstState = false;
    renderChrome();
    if (page === "overview") renderOverview();
  } catch (e) { connLost(); }
}
function notifyDesktop(msg) {
  try { if ("Notification" in window && Notification.permission === "granted") new Notification("Bilirubin Studio", {body: msg}); } catch (e) {}
  try { const a = new AudioContext(), o = a.createOscillator(), g = a.createGain(); o.frequency.value = 880; g.gain.value = 0.06; o.connect(g); g.connect(a.destination); o.start(); o.stop(a.currentTime + 0.18); } catch (e) {}
}
function renderChrome() {
  const ub = $("#updBar"); if (ub) ub.style.display = ST && ST.app && ST.app.update ? "flex" : "none";
  const s = ST; if (!s) return;
  const nr = s.regular.running, ns = s.sweep.counts.running || 0, total = nr + ns + (s.pipeline.running ? 1 : 0);
  $("#busyDot").classList.toggle("on", total > 0);
  $("#busyText").textContent = total ? `${total} running` : "Idle";
  const setBadge = (id, n) => { const b = $(`#nav a[data-page=${id}] .badge`); if (b) { b.style.display = n ? "" : "none"; b.textContent = n; } };
  setBadge("runs", nr); setBadge("sweep", ns + (s.sweep.queued || 0)); setBadge("pipeline", s.pipeline.running ? 1 : 0);
  document.title = total ? `(${total}) Bilirubin Studio` : "Bilirubin Studio";
}

/* ---------- actions (delegated) ---------- */
document.addEventListener("click", e => {
  const o = e.target.closest("[data-open]");
  if (o) { guard(() => api("tools/open", {what: o.dataset.open})); return; }
  const b = e.target.closest("[data-act]"); if (!b) return;
  const fn = ACTIONS[b.dataset.act]; if (fn) fn(b, e);
});
const ACTIONS = {
  "clear-activity": () => guard(() => api("activity/clear", {})).then(pollState),
  "new-run": () => newRunForm(),
  "goto-runs-new": () => { go("runs"); newRunForm(); },
  "player-project": () => guard(() => api("runs/player", {}), "Opening CC3D Player…"),
  "next": () => doNext(),
};
function doNext() {
  const a = ST && ST.next.action; if (!a) return;
  if (a.startsWith("goto:")) go(a.slice(5));
  else if (a === "action:clean") ACTIONS["st-clean"]();
}

/* ================= OVERVIEW ================= */
function renderOverview() {
  const s = ST; if (!s) return;
  const p = s.project, sw = s.sweep, c = sw.counts;
  $("#ovNext").innerHTML = `<div style="flex:1"><div class="eyebrow">Next step</div><h2>${esc(s.next.title)}</h2><p>${esc(s.next.text)}</p></div><button class="btn primary" data-act="next">${esc(s.next.button)} →</button>`;
  const doneN = c.done || 0, tot = sw.total || 0;
  const tiles = [
    ["Runs going now", (s.regular.running + (c.running || 0)), s.pipeline.running ? `+ ${s.pipeline.label}` : (sw.queued ? `${sw.queued} sweep runs queued` : "")],
    ["Sweep progress", tot ? `${doneN}/${tot}` : "–", tot ? `<div class="bar good" style="margin-top:6px"><i style="width:${tot ? 100 * doneN / tot : 0}%"></i></div>` : "build the design first"],
    ["Pass every target", sw.complete ? sw.feasible : "–", sw.complete ? `of ${sw.complete} complete sweep samples` : "no complete samples yet"],
    ["Sweep finishes", sw.eta ? dur(sw.eta) : "–", sw.eta ? new Date(Date.now() + sw.eta * 1000).toLocaleString(undefined, {weekday: "short", hour: "2-digit", minute: "2-digit"}) : (sw.median ? "median run " + dur(sw.median) : "after the first finished run")],
    ["Simulation speed", s.speed ? Math.round(s.speed) : "–", "simulated minutes per real hour"]];
  $("#ovTiles").innerHTML = tiles.map(([l, v, f]) => `<div class="tile"><div class="lbl">${l}</div><div class="val">${v}</div><div class="foot">${typeof f === "string" && f.startsWith("<") ? f : esc(f)}</div></div>`).join("");
  // running
  const items = [];
  for (const r of s.regular.active) items.push(`<div class="row" style="padding:8px 0;border-top:1px solid var(--line)"><div style="min-width:220px"><div class="name" style="font-weight:600">${esc(r.name)}</div><div class="small muted">Run · ${esc(r.arm || "project defaults")} · ${r.simmin ? fmt(r.simmin) + " sim-min" : esc(r.status_text)}</div></div><div style="flex:1">${prog(r.pct, r.remaining ? dur(r.remaining) + " left" : "")}</div><button class="btn sm" onclick="LV.key='run:${esc(r.id)}';LV.file='';LV.prev={};go('live')">Live</button><button class="btn sm" onclick="LOB.want='${r.snapshots || r.snapshot_every ? "snap" : "nosnap"}:${esc(r.id)}';LOB.picked=true;go('lobule')">Lobule</button><button class="btn sm" onclick="openLog('${esc(r.name)}',{id:'${esc(r.id)}'})">Log</button></div>`);
  if (s.pipeline.running) items.push(`<div class="row" style="padding:8px 0;border-top:1px solid var(--line)"><div style="flex:1"><div style="font-weight:600">${esc(s.pipeline.label)}</div><div class="small muted">Pipeline step · ${dur(s.pipeline.elapsed)}</div></div><button class="btn sm" onclick="go('pipeline')">Open</button></div>`);
  if (c.running || sw.queued) items.push(`<div class="row" style="padding:8px 0;border-top:1px solid var(--line)"><div style="flex:1"><div style="font-weight:600">Sweep</div><div class="small muted">${c.running || 0} running · ${sw.queued} queued · ${sw.workers} at a time${sw.paused ? " · paused" : ""}</div></div><button class="btn sm" onclick="go('sweep')">Open</button></div>`);
  $("#ovRunning").innerHTML = items.length ? items.join("").replace('border-top:1px solid var(--line)', '') : `<div class="muted">Nothing running. <a href="#" onclick="go('runs');newRunForm();return false">Start a run</a> or a sweep.</div>`;
  $("#ovRunHint").textContent = items.length ? "keeps going if you close this window" : "";
  const ic = {good: "✓", bad: "✕", warn: "!", run: "●", info: "·"};
  $("#ovFeed").innerHTML = s.activity.length ? s.activity.slice(0, 80).map(a => `<div class="feed-item"><span class="ic ${a.kind}">${ic[a.kind] || "·"}</span><div>${esc(a.msg)}</div><span class="when" title="${when(a.t)}">${ago(a.t)}</span></div>`).join("") : `<div class="empty">Nothing yet.</div>`;
  $("#ovProject").innerHTML = `<div>Simulation</div><div class="code" title="${esc(p.sim_dir)}">${esc(p.sim_dir || "not set")}</div><div>Regular runs</div><div class="code">${esc(p.runs_home)}</div><div>Sweep runs</div><div class="code">${esc(p.runs_root || "–")}</div><div>Run length</div><div>${p.steps ? p.steps.toLocaleString() + " MCS (" + fmt(p.steps / 60) + " sim-min)" : "–"}</div><div>Python</div><div class="${s.python.ok ? "ok" : "no"}">${s.python.ok ? "found" : "not found"}</div><div>Version</div><div>${esc(s.app.version)}${s.app.external ? " · loaded from Studio\\studio.py" : ""}</div>`;
  $("#optAwake").checked = s.settings.keep_awake !== false; $("#optNotify").checked = s.settings.notify !== false;
}
$("#optAwake").onchange = e => api("settings/options", {keep_awake: e.target.checked});
$("#optNotify").onchange = e => { api("settings/options", {notify: e.target.checked}); if (e.target.checked && "Notification" in window && Notification.permission === "default") Notification.requestPermission(); };

/* ================= RUNS ================= */
let RUNS = [], runsSel = new Set(), FORM = null;
async function loadRuns() {
  const r = await api("runs").catch(() => null); if (!r) return;
  RUNS = r.runs; window.HAS_PLAYER = r.player; renderRuns();
  if (!DRV || Date.now() - (DRV._t || 0) > 20000) loadDrive();
}
function renderRuns() {
  const f = ($("#runsFind").value || "").toLowerCase();
  const RF = {all: () => true, star: r => r.starred, done: r => r.status === "done", bad: r => ["failed", "stopped"].includes(r.status), imported: r => r.imported};
  $("#runsFilter").innerHTML = [["all", "All"], ["star", "★ Starred"], ["done", "Finished"], ["bad", "Failed / stopped"], ["imported", "Imported"]].map(([k, l]) => `<button data-f="${k}" class="${runsFilt === k ? "on" : ""}">${l} <span class="muted">${RUNS.filter(RF[k]).length}</span></button>`).join("");
  const rows = RUNS.filter(RF[runsFilt] || RF.all).filter(r => !f || (r.name + " " + r.arm + " " + r.notes + " " + (r.tags || []).join(" ")).toLowerCase().includes(f));
  $("#runsHint").textContent = `${RUNS.length} run(s) · ${RUNS.filter(r => r.status === "running" || r.status === "preparing").length} going`;
  if (!RUNS.length) { $("#runsTbl").innerHTML = `<tr><td><div class="empty"><b>No runs yet</b>Start one with <b>+ New run</b>. A quick 1,200-MCS test takes about 20 minutes and shows you everything Studio can do.</div></td></tr>`; return; }
  let h = `<tr><th style="width:30px"><input type="checkbox" class="chk" id="runsAll" ${rows.length && rows.every(r => runsSel.has(r.id)) ? "checked" : ""}></th><th style="width:24px"></th><th>Run</th><th>Condition</th><th>Status</th><th>Progress</th><th title="Mean of the last rows, the way targets are scored">Key results</th><th>Targets</th><th class="num">Sim time</th><th class="num">Elapsed</th><th class="num">Snapshots</th><th>Started</th><th></th></tr>`;
  for (const r of rows) {
    const tg = r.ntarget ? `<span class="v">${r.scores.map(s => `<span title="${esc(s.label)}: ${fmt(s.value)} (target ${s.lo}–${s.hi})" class="${s.hit ? "ok" : "no"}">${s.hit ? "●" : "○"}</span>`).join("")}</span> <span class="small ink2">${r.hits}/${r.ntarget}</span>` : '<span class="muted">–</span>';
    const extra = r.status === "running" && r.remaining ? dur(r.remaining) + " left" : r.phase ? "setting up: " + r.phase.slice(0, 60) : (r.error || "");
    const K = r.key || {}, kr = Object.keys(K).length ? `<div class="kr">${[["TB_uM", "Total bilirubin", "µM"], ["serum_ucb_mean", "Serum UCB", "µM"], ["win_CB_frac_pct", "Conjugated share", "%"]].filter(([c]) => K[c] !== undefined && K[c] !== null).map(([c, l, u]) => `<div title="${esc(nameText(c))}">${l} <b>${fmt(K[c], 3)}</b> <span class="muted">${u}</span></div>`).join("")}</div>` : '<span class="muted">–</span>';
    h += `<tr class="${runsSel.has(r.id) ? "sel" : ""}" data-id="${esc(r.id)}"><td><input type="checkbox" class="chk" data-sel="${esc(r.id)}" ${runsSel.has(r.id) ? "checked" : ""}></td>
      <td><button class="star ${r.starred ? "on" : ""}" data-star="${esc(r.id)}" title="${r.starred ? "Unstar" : "Star: keep and find it easily"}">${r.starred ? "★" : "☆"}</button></td>
      <td><div class="name">${esc(r.name)}${r.slimmed ? ' <span class="pill muted" title="Bulky input copies deleted; every result kept">slimmed</span>' : ""}</div>${r.notes ? `<div class="sub">${esc(r.notes)}</div>` : ""}${(Object.keys(r.pdict).length + Object.keys(r.sbml).length) ? `<div class="sub">${Object.entries(Object.assign({}, r.pdict, r.sbml)).map(([k, v]) => `<span title="${esc(nameText(k))}">${esc(pn(k))} = ${fmt(v)}</span>`).join(", ")}</div>` : ""}${(r.tags || []).length ? `<div>${r.tags.map(x => `<span class="tag">${esc(x)}</span>`).join("")}</div>` : ""}</td>
      <td>${esc(r.arm || "project defaults")}<div class="sub">${r.steps ? r.steps.toLocaleString() + " MCS" : ""}</div></td>
      <td>${pill(r.status, r.status_text)}</td><td>${r.phase && !r.pct ? `<div class="small muted" style="max-width:240px;white-space:normal" title="${esc(r.phase)}">Building the lobule (5-10 min before progress shows): ${esc(r.phase.slice(0, 70))}</div>` : prog(r.pct, extra)}</td><td>${kr}</td><td>${tg}</td>
      <td class="num">${r.simmin ? fmt(r.simmin) + " min" : "–"}</td><td class="num">${dur(r.elapsed)}</td><td class="num">${r.snapshots || (r.snapshot_every ? "0" : '<span class="muted">off</span>')}</td>
      <td class="small ink2">${when(r.created)}</td><td><button class="btn sm ghost" data-menu="run" data-id="${esc(r.id)}">•••</button></td></tr>`;
  }
  $("#runsTbl").innerHTML = h;
  $("#runsDelSel").disabled = !runsSel.size; $("#runsTag").disabled = !runsSel.size; $("#runsSlim").disabled = !runsSel.size;
  $("#runsCmp").disabled = runsSel.size < 2; $("#runsCmp").textContent = runsSel.size >= 2 ? `Compare ${runsSel.size}` : "Compare";
}
let runsFilt = "all";
$("#runsFilter").onclick = e => { const b = e.target.closest("button"); if (!b) return; runsFilt = b.dataset.f; renderRuns(); };
$("#runsCmp").onclick = () => { CMP.keys = [...runsSel].map(id => "run:" + id).slice(0, 8); CMP.base = 0; go("compare"); };
$("#runsTag").onclick = () => tagRuns([...runsSel]);
$("#runsSlim").onclick = () => slimRuns([...runsSel]);
function tagRuns(ids) {
  const all = [...new Set(RUNS.flatMap(r => r.tags || []))].sort();
  const cur = ids.length === 1 ? ((RUNS.find(r => r.id === ids[0]) || {}).tags || []) : [];
  const m = modal(`<div class="modal-h"><h3>Tags</h3></div><div class="modal-b grid" style="gap:12px"><p class="ink2" style="margin:0">${ids.length === 1 ? "Comma-separated tags for this run." : `Tags to add to ${ids.length} runs.`} Search finds runs by tag.</p>
    <input type="text" id="tgIn" value="${esc(cur.join(", "))}" placeholder="e.g. baseline, thesis, check later">
    ${all.length ? `<div>${all.map(x => `<button class="tag" style="cursor:pointer" data-t="${esc(x)}">${esc(x)}</button>`).join("")}</div>` : ""}</div>
    <div class="modal-f"><button class="btn" onclick="closeModal()">Cancel</button><button class="btn primary" id="tgOk">Save</button></div>`, "sm");
  m.onclick = e => { const b = e.target.closest("[data-t]"); if (!b) return; const i = $("#tgIn", m); const v = i.value.split(",").map(s => s.trim()).filter(Boolean); if (!v.includes(b.dataset.t)) v.push(b.dataset.t); i.value = v.join(", "); };
  $("#tgOk", m).onclick = async () => { const tags = $("#tgIn", m).value.split(",").map(s => s.trim()).filter(Boolean); closeModal(); await guard(() => api("runs/tags", {ids, tags, mode: ids.length === 1 ? "set" : "add"}), "Saved"); loadRuns(); };
}
async function slimRuns(ids) {
  ids = ids.filter(id => { const r = RUNS.find(x => x.id === id); return r && r.status !== "running" && r.status !== "preparing"; });
  if (!ids.length) return toast("Running runs can't be slimmed", "warn");
  const sz = await api("runs/sizes").catch(() => ({sizes: {}})); const tot = ids.reduce((a, id) => a + (sz.sizes[id] || 0), 0);
  const m = modal(`<div class="modal-h"><h3>Slim down ${ids.length} run(s)</h3></div><div class="modal-b grid" style="gap:10px"><p class="ink2" style="margin:0">They take <b>${(tot / 1e6).toFixed(0)} MB</b> now. This deletes the bulky copies of the inputs (network CSVs, CC3D's own output copy) and keeps <b>every result</b>: diagnostics, per-cell files, the run's parameter files and the log. Charts, Live diagnostics and Compare keep working; the run can no longer be opened in CC3D Player (use Run again instead).</p>
    <label class="switch"><input type="checkbox" id="slSnap"> also delete lattice snapshots (the Lobule viewer then shows the end-state map)</label></div>
    <div class="modal-f"><button class="btn" onclick="closeModal()">Cancel</button><button class="btn primary" id="slGo">Slim down</button></div>`, "sm");
  $("#slGo", m).onclick = async () => { const drop = $("#slSnap", m).checked; closeModal(); const r = await guard(() => api("runs/slim", {ids, drop_snapshots: drop})); if (r) toast(`Freed ${(r.freed / 1e6).toFixed(0)} MB`, "good"); loadRuns(); };
}
ACTIONS["runs-import"] = () => {
  const arms = (ST && ST.project && ST.project.arms) || [];
  const m = modal(`<div class="modal-h"><h3>Import results</h3></div><div class="modal-b grid" style="gap:12px">
    <p class="ink2" style="margin:0">Add an older run so you can chart, inspect and compare it with Studio runs: paste the path of its folder (Studio finds the newest <span class="code">bilirubin_diag*.csv</span> up to two folders down) or of the CSV itself. The files are copied; the original is not touched.</p>
    <label class="f">Folder or CSV path<input type="text" id="imPath" placeholder="C:\\CompuCell3D\\Library\\Bilirubin Lobule - Pinto\\Simulation\\9-9-2026 Healthy Run"></label>
    <label class="f">Name<input type="text" id="imName" placeholder="defaults to the folder name"></label>
    <label class="f">Condition (for target checks)<select id="imArm"><option value="">Guess from the name</option>${arms.map(a => `<option>${esc(a)}</option>`).join("")}</select></label>
    <label class="f">Notes<input type="text" id="imNotes"></label></div>
    <div class="modal-f"><button class="btn" onclick="closeModal()">Cancel</button><button class="btn primary" id="imGo">Import</button></div>`, "sm");
  $("#imGo", m).onclick = async () => { const b = {path: $("#imPath", m).value, name: $("#imName", m).value, arm: $("#imArm", m).value, notes: $("#imNotes", m).value};
    const r = await guard(() => api("runs/import", b)); if (r) { closeModal(); toast(`Imported (${r.copied} file(s))${r.arm ? " as " + r.arm : ""}`, "good"); loadRuns(); } };
};
ACTIONS["runs-export"] = () => {
  const cols = ["TB_uM", "serum_ucb_mean", "serum_cb_mean", "win_CB_frac_pct", "BLU_uM", "BLC_uM"];
  const head = ["run", "id", "condition", "status", "started", "sim_min", "targets_hit", "targets_total", "starred", "tags", "notes", "overrides", ...cols.map(c => `${pn(c)} (${c})`)];
  const q = v => { v = v === null || v === undefined ? "" : String(v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; };
  const lines = [head.map(q).join(",")].concat(RUNS.map(r => [r.name, r.id, r.arm, r.status, r.started ? new Date(r.started * 1000).toISOString() : "", r.simmin, r.hits, r.ntarget, r.starred ? 1 : 0, (r.tags || []).join("; "), r.notes,
    Object.entries(Object.assign({}, r.pdict, r.sbml)).map(([k, v]) => k + "=" + v).join("; "), ...cols.map(c => (r.key || {})[c])].map(q).join(",")));
  downloadText("studio_runs.csv", lines.join("\n"));
};
function downloadText(name, text, type = "text/csv") { const a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([text], {type})); a.download = name; document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 1000); }
$("#runsFind").oninput = renderRuns;
$("#runsTbl").addEventListener("change", e => {
  if (e.target.id === "runsAll") { const f = ($("#runsFind").value || "").toLowerCase(); $$("#runsTbl [data-sel]").forEach(i => e.target.checked ? runsSel.add(i.dataset.sel) : runsSel.delete(i.dataset.sel)); renderRuns(); }
  else if (e.target.dataset.sel) { e.target.checked ? runsSel.add(e.target.dataset.sel) : runsSel.delete(e.target.dataset.sel); renderRuns(); }
});
$("#runsTbl").addEventListener("click", async e => {
  const st = e.target.closest("[data-star]");
  if (st) { const r = RUNS.find(x => x.id === st.dataset.star); r.starred = !r.starred; renderRuns(); await api("runs/star", {id: r.id, on: r.starred}).catch(() => {}); return; }
  const b = e.target.closest("[data-menu=run]"); if (!b) return;
  const r = RUNS.find(x => x.id === b.dataset.id); const rc = b.getBoundingClientRect();
  menu(rc.left - 150, rc.bottom + 4, [
    {label: "Live diagnostics", fn: () => { LV.key = `run:${r.id}`; LV.file = ""; LV.prev = {}; go("live"); }},
    {label: "Charts", fn: () => { CH.sel = [`run:${r.id}`]; CH.arm = r.arm; go("charts"); }},
    {label: "Compare with…", fn: () => { CMP.keys = [`run:${r.id}`]; CMP.base = 0; CMP.pick = true; go("compare"); }},
    {label: "Lobule viewer", fn: () => { const live = r.status === "running" || r.status === "preparing"; LOB.want = r.snapshots || (live && r.snapshot_every) ? `snap:${r.id}` : live ? `nosnap:${r.id}` : `end:${r.id}`; LOB.picked = true; go("lobule"); }},
    {label: "Live log", fn: () => openLog(r.name, {id: r.id})},
    {label: "Open folder", fn: () => guard(() => api("tools/open", {what: "run", id: r.id}))},
    {label: "Open in CC3D Player", fn: () => guard(() => api("runs/player", {id: r.id}), "Opening CC3D Player…")},
    ...(DRV && DRV.ready && !r.imported ? [{label: "Save to Google Drive now", fn: () => guard(() => api("drive/sync", {ids: [r.id]}), "Saving to Google Drive…").then(loadDrive)},
      ...(DRV.runs[r.id] ? [{label: "Open in Google Drive", fn: () => guard(() => api("drive/open", {id: r.id}))}] : [])] : []),
    "-",
    {label: "Run again with same settings…", fn: () => newRunForm(r)},
    {label: "Rename / notes…", fn: () => editRun(r)},
    {label: r.starred ? "Unstar" : "Star", fn: async () => { await api("runs/star", {id: r.id, on: !r.starred}); loadRuns(); }},
    {label: "Tags…", fn: () => tagRuns([r.id])},
    ...(r.status !== "running" && r.status !== "preparing" && !r.slimmed && !r.imported ? [{label: "Slim down…", fn: () => slimRuns([r.id])}] : []),
    ...(r.status === "running" || r.status === "preparing" ? [{label: "Stop", danger: true, fn: async () => { if (await confirmBox("Stop run?", `Stop "${r.name}"? CompuCell3D will be ended.`, "Stop", true)) guard(() => api("runs/stop", {id: r.id}), "Stopped").then(loadRuns); }}] :
      [{label: "Delete…", danger: true, fn: async () => { if (await confirmBox("Delete run?", `Delete "${r.name}" and all its files?`, "Delete", true)) guard(() => api("runs/delete", {ids: [r.id]}), "Deleted").then(loadRuns); }}])]);
});
$("#runsDelSel").onclick = async () => {
  const ids = [...runsSel].filter(id => { const r = RUNS.find(x => x.id === id); return r && r.status !== "running" && r.status !== "preparing"; });
  if (!ids.length) return;
  if (await confirmBox("Delete runs?", `Delete ${ids.length} run(s) and all their files?`, "Delete", true)) { await guard(() => api("runs/delete", {ids}), "Deleted"); runsSel.clear(); loadRuns(); }
};
function editRun(r) {
  const m = modal(`<div class="modal-h"><h3>Rename / notes</h3></div><div class="modal-b grid" style="gap:12px"><label class="f">Name<input type="text" id="erName" value="${esc(r.name)}"></label><label class="f">Notes<textarea id="erNotes" rows="4">${esc(r.notes)}</textarea></label></div><div class="modal-f"><button class="btn" onclick="closeModal()">Cancel</button><button class="btn primary" id="erOk">Save</button></div>`, "sm");
  $("#erOk", m).onclick = async () => { await guard(() => api("runs/notes", {id: r.id, name: $("#erName").value, notes: $("#erNotes").value})); closeModal(); loadRuns(); };
}
const LENGTHS = [["quick", "Quick test", 1200], ["hour", "1 sim-hour", 3600], ["six", "6 sim-hours", 21600], ["full", "Project length", null], ["custom", "Custom", null]];
async function newRunForm(from) {
  const F = await api("runs/form").catch(e => { toast(e.message, "bad"); return null; }); if (!F) return;
  FORM = F; const speed = ST && ST.speed;
  const params = [...F.pdict.map(p => ({key: "pdict:" + p.name, name: p.name, value: p.value, file: "pDict", group: p.group, desc: (p.units ? p.units + " · " : "") + p.desc})),
                  ...F.sbml.map(p => ({key: "sbml:" + p.name, name: p.name, value: p.value, file: "SBML", group: "SBML kinetics", desc: ""}))];
  window.PARAMS = params;
  const presets = Object.keys(F.presets || {});
  const m = modal(`<div class="modal-h"><h3>${from ? "Run again" : "New run"}</h3><span class="spacer"></span>
      ${presets.length ? `<select id="nrPreset"><option value="">Load preset…</option>${presets.map(p => `<option>${esc(p)}</option>`).join("")}</select>` : ""}</div>
    <div class="modal-b grid" style="gap:16px">
      <div class="cols-2" style="gap:14px"><label class="f">Name<input type="text" id="nrName" placeholder="e.g. Gilbert - MRP3 x2"></label>
        <label class="f">Condition<select id="nrArm"><option value="">Project defaults (pDict as it is)</option>${F.arms.map(a => `<option value="${esc(a.key)}">${esc(a.key)} - ${esc(Object.entries(a.flags).map(([k, v]) => k + "=" + v).join(", "))}</option>`).join("")}</select></label></div>
      <div><div class="small ink2" style="font-weight:600;margin-bottom:6px">Run length</div><div class="row"><div class="seg" id="nrLen">${LENGTHS.map(([k, l, v]) => `<button data-k="${k}">${l}${v ? ` · ${v.toLocaleString()}` : (k === "full" && F.steps ? ` · ${F.steps.toLocaleString()}` : "")}</button>`).join("")}</div>
        <input type="number" id="nrSteps" style="width:130px" min="60"><span class="small muted" id="nrEst"></span></div></div>
      <div class="row"><label class="switch"><input type="checkbox" id="nrSnap" checked> Save lattice snapshots for the Lobule viewer</label><span class="small muted">every</span><input type="number" id="nrSnapN" value="600" min="100" step="100" style="width:90px"><span class="small muted">MCS (600 = every 10 sim-min, ~1 MB each)</span></div>
      <div><div class="row" style="margin-bottom:6px"><div class="small ink2" style="font-weight:600">Parameter overrides</div><span class="small muted">applied to this run's copy only</span><span class="spacer"></span><button class="btn sm" id="nrAdd">+ Add override</button></div>
        <table class="tbl" id="nrOv"></table><datalist id="nrParams">${params.map(p => `<option value="${esc(p.name)}">${esc(pn(p.name))} · ${esc(p.file)} · now ${esc(p.value)}</option>`).join("")}</datalist></div>
      <label class="f">Notes<textarea id="nrNotes" rows="2" placeholder="What is this run for?"></textarea></label>
      ${F.active ? `<div class="small" style="padding:8px 12px;border-radius:8px;background:${F.active + 1 > Math.max(1, F.cores - 1) ? "var(--warn-soft);color:var(--warn-ink)" : "var(--surface-2);color:var(--ink-2)"}">${F.active} CompuCell3D run${F.active === 1 ? " is" : "s are"} already going; this computer has ${F.cores} cores. Each run uses about one core${F.active + 1 > Math.max(1, F.cores - 1) ? ", so this one will slow the others down. Consider waiting." : ", so this one should not slow the others much."} A new run spends its first 5-10 minutes building the lobule before progress appears.</div>` : `<div class="small muted">A new run spends its first 5-10 minutes building the lobule (cells, sinusoid network, flow, SBML) before progress appears.</div>`}
    </div>
    <div class="modal-f"><button class="btn ghost" id="nrSavePreset">Save as preset…</button><span class="spacer"></span><button class="btn" onclick="closeModal()">Cancel</button><button class="btn primary" id="nrGo">▶ Start run</button></div>`);
  const ov = [];
  const drawOv = () => {
    $("#nrOv", m).innerHTML = ov.length ? `<tr><th>Parameter</th><th>File</th><th class="num">Current</th><th>New value</th><th class="num">×</th><th></th></tr>` + ov.map((o, i) => {
      const p = params.find(x => x.name === o.name); const cur = p ? parseFloat(p.value) : NaN, nv = parseFloat(o.value);
      return `<tr><td><input type="text" list="nrParams" data-i="${i}" data-f="name" value="${esc(o.name)}" style="width:230px"></td><td class="small muted">${p ? p.file : '<span class="no">unknown</span>'}</td><td class="num">${p ? esc(p.value) : "–"}</td>
        <td><input type="number" step="any" data-i="${i}" data-f="value" value="${esc(o.value)}" style="width:130px"></td><td class="num small ink2">${isFinite(cur) && isFinite(nv) && cur ? "×" + fmt(nv / cur) : ""}</td><td><button class="btn sm ghost" data-rm="${i}">✕</button></td></tr>`;
    }).join("") : `<tr><td class="muted small" style="border:0;padding-left:0">No overrides - the run uses the project's values${$("#nrArm", m).value ? " plus the condition's flags" : ""}.</td></tr>`;
  };
  $("#nrOv", m).addEventListener("input", e => { const i = e.target.dataset.i; if (i === undefined) return; ov[i][e.target.dataset.f] = e.target.value; if (e.target.dataset.f === "name") { const p = params.find(x => x.name === e.target.value); if (p && !ov[i].value) ov[i].value = p.value; drawOv(); e.target.blur(); } });
  $("#nrOv", m).addEventListener("change", e => { if (e.target.dataset.f === "value") drawOv(); });
  $("#nrOv", m).addEventListener("click", e => { const r = e.target.closest("[data-rm]"); if (r) { ov.splice(+r.dataset.rm, 1); drawOv(); } });
  $("#nrAdd", m).onclick = () => { ov.push({name: "", value: ""}); drawOv(); const ins = $$("#nrOv input[data-f=name]", m); ins[ins.length - 1].focus(); };
  let lenK = "quick";
  const setLen = (k, v) => { lenK = k; $$("#nrLen button", m).forEach(b => b.classList.toggle("on", b.dataset.k === k));
    const L = LENGTHS.find(x => x[0] === k); const steps = k === "custom" ? (v || +$("#nrSteps", m).value || 1200) : (k === "full" ? F.steps : L[2]);
    $("#nrSteps", m).value = steps; $("#nrSteps", m).disabled = k !== "custom"; est(); };
  const est = () => { const st = +$("#nrSteps", m).value; const simmin = st / 60; $("#nrEst", m).textContent = `= ${fmt(simmin)} simulated min` + (speed ? ` · about ${dur(simmin / speed * 3600)} on this computer` : ""); };
  $("#nrLen", m).onclick = e => { const b = e.target.closest("button"); if (b) setLen(b.dataset.k); };
  $("#nrSteps", m).oninput = est;
  $("#nrArm", m).onchange = drawOv;
  const load = spec => {
    $("#nrName", m).value = spec.name || ""; $("#nrArm", m).value = spec.arm || ""; $("#nrNotes", m).value = spec.notes || "";
    ov.length = 0; for (const [k, v] of Object.entries(spec.pdict || {})) ov.push({name: k, value: v}); for (const [k, v] of Object.entries(spec.sbml || {})) ov.push({name: k, value: v});
    const st = spec.steps; const L = LENGTHS.find(x => x[2] === st); if (L) setLen(L[0]); else if (st && st === F.steps) setLen("full"); else if (st) setLen("custom", st); else setLen("quick");
    $("#nrSnap", m).checked = (spec.snapshot_every ?? 600) > 0; $("#nrSnapN", m).value = spec.snapshot_every || 600; drawOv();
  };
  const collect = () => {
    const pdict = {}, sbml = {}; let bad = null;
    for (const o of ov) { if (!o.name) continue; const p = params.find(x => x.name === o.name); if (!p) { bad = `Unknown parameter "${o.name}"`; break; } const v = parseFloat(o.value); if (!isFinite(v)) { bad = `"${o.name}" needs a number`; break; } (p.file === "SBML" ? sbml : pdict)[o.name] = v; }
    return {bad, spec: {name: $("#nrName", m).value.trim(), arm: $("#nrArm", m).value, steps: +$("#nrSteps", m).value, snapshot_every: $("#nrSnap", m).checked ? +$("#nrSnapN", m).value : 0, pdict, sbml, notes: $("#nrNotes", m).value}};
  };
  if (from) load(Object.assign({}, from, {name: from.name + " (again)"})); else { setLen("quick"); drawOv(); }
  const pr = $("#nrPreset", m); if (pr) pr.onchange = () => { if (pr.value) load(F.presets[pr.value]); };
  $("#nrSavePreset", m).onclick = async () => { const {bad, spec} = collect(); if (bad) return toast(bad, "bad"); const name = prompt("Preset name", spec.name || spec.arm || "My preset"); if (!name) return; await guard(() => api("runs/preset", {name, spec}), "Preset saved"); };
  $("#nrGo", m).onclick = async () => {
    const {bad, spec} = collect(); if (bad) return toast(bad, "bad");
    if (!spec.steps || spec.steps < 60) return toast("Run length must be at least 60 MCS", "bad");
    $("#nrGo", m).disabled = true;
    const r = await guard(() => api("runs/start", spec)); $("#nrGo", m).disabled = false;
    if (r) { closeModal(); toast("Run starting - copying the project…", "good"); if (page !== "runs") go("runs"); setTimeout(loadRuns, 600); }
  };
}

/* ================= PARAMETERS ================= */
const PM = {data: null, tab: "pdict", edits: {}};
const PM_TABS = [["pdict", "Model settings", "pDictBilirubin.csv - read by the CC3D steppables"], ["sbml", "SBML kinetics", "parameters in Bilirubin_Metabolism_V2.xml"],
  ["species", "SBML species & compartments", "initial values and compartment sizes in the SBML"], ["cc3d", "CC3D simulation", "every numeric value in the CC3D XML (Potts, contact energies, plugins…)"]];
async function loadParams() {
  loadZot();
  const r = await api("params").catch(e => { toast(e.message, "bad"); return null; }); if (!r) return; PM.data = r;
  for (const [k, v] of Object.entries(r.errors || {})) toast(`Couldn't read ${k}: ${v}`, "bad", 12000);
  $("#pmTabs").innerHTML = PM_TABS.map(([k, l]) => `<button data-t="${k}" class="${PM.tab === k ? "on" : ""}">${l} <span class="muted">${r[k].length}</span></button>`).join("");
  renderParams();
}
$("#pmTabs").onclick = e => { const b = e.target.closest("button"); if (!b) return; PM.tab = b.dataset.t; $$("#pmTabs button").forEach(x => x.classList.toggle("on", x === b)); renderParams(); };
$("#pmFind").oninput = () => renderParams(); $("#pmChanged").onchange = () => renderParams();
function pmKey(src, key) { return src + "|" + key; }
function renderParams() {
  const r = PM.data; if (!r) return;
  const tab = PM_TABS.find(t => t[0] === PM.tab), rows = r[PM.tab];
  const fileOf = {pdict: r.files.pdict, sbml: r.files.sbml, species: r.files.sbml, cc3d: r.files.cc3d}[PM.tab];
  $("#pmInfo").innerHTML = `<b>${esc(fileOf)}</b> · ${esc(tab[2])}. Saving changes this project file, so every new run and sweep run uses it; each save keeps a backup. To test a value without changing the project, use <b>Try in a new run</b>.` +
    (r.busy || r.regular_busy ? ` <span class="pill warn">runs are going - they already have their own copy and won't change</span>` : "") + (PM.tab === "cc3d" && r.cc3d_error ? ` <span class="no">${esc(r.cc3d_error)}</span>` : "");
  const f = ($("#pmFind").value || "").toLowerCase(), changedOnly = $("#pmChanged").checked;
  const withSrc = PM.tab === "pdict" || PM.tab === "sbml";
  let h = `<tr><th>Name</th><th style="width:190px">Value</th><th>Units</th>${withSrc ? '<th title="Where the value came from: confirmed, or suggested from your Zotero library">Source</th>' : ""}<th>Description</th><th></th></tr>`, g = null, n = 0;
  for (const x of rows) {
    const k = pmKey(PM.tab, x.key), ed = PM.edits[k];
    if (changedOnly && !ed) continue;
    if (withSrc && ZOT.filter !== "all" && zotState(PM.tab + "|" + x.key) !== ZOT.filter) continue;
    if (f && !(nameText(x.name) + " " + (x.group || "") + " " + (x.desc || "") + " " + (x.units || "")).toLowerCase().includes(f)) continue;
    if (x.group !== g) { g = x.group; h += `<tr><td colspan="${withSrc ? 6 : 5}" style="background:var(--surface-2);font-weight:650;font-size:12px;color:var(--ink-2);padding-top:10px">${esc(g || "General")}</td></tr>`; }
    const swept = r.swept[x.name] !== undefined && (PM.tab === "sbml" || PM.tab === "pdict");
    const badges = (swept ? `<span class="pill run" title="Sampled in the sweep (lhs_priors.py baseline ${esc(r.swept[x.name])})">swept</span> ` : "") + (PM.tab === "pdict" && x.in_code === false ? `<span class="pill muted" title="Not referenced by name in BilirubinLobuleSteppables.py">unused?</span>` : "");
    h += `<tr class="${ed ? "sel" : ""}"><td style="white-space:normal;min-width:230px">${lk(x.name) ? `<b>${esc(pn(x.name))}</b><div class="cname">${esc(x.name)}</div>` : `<b class="code">${esc(x.name)}</b>`}</td><td><input type="text" data-k="${esc(k)}" data-src="${PM.tab}" data-key="${esc(x.key)}" data-name="${esc(x.name)}" data-orig="${esc(x.value)}" value="${esc(ed ? ed.value : x.value)}" style="width:130px;font-variant-numeric:tabular-nums;${ed ? "border-color:var(--warn);background:var(--warn-soft)" : ""}">${ed ? ` <span class="small muted" title="saved value">was ${esc(x.value)}</span>` : ""}</td>
      <td class="small ink2">${esc(x.units || (lk(x.name) || {}).unit || "")}</td>${withSrc ? `<td>${srcChip(PM.tab + "|" + x.key)}</td>` : ""}<td class="sub" style="white-space:normal;min-width:280px;max-width:640px">${esc(x.desc || (lk(x.name) || {}).desc || "")}</td><td>${badges}</td></tr>`;
    n++;
  }
  $("#pmTbl").innerHTML = n ? h : `<tr><td><div class="empty"><b>No matches</b></div></td></tr>`;
  drawZotBar();
  const cnt = Object.keys(PM.edits).length;
  $("#pmBar").style.display = cnt ? "flex" : "none";
  $("#pmCount").textContent = `${cnt} unsaved change${cnt === 1 ? "" : "s"}`;
  const tabs = new Set(Object.values(PM.edits).map(e => e.src));
  $("#pmBarNote").textContent = tabs.size > 1 || !tabs.has(PM.tab) ? `across ${[...tabs].map(t => PM_TABS.find(x => x[0] === t)[1]).join(", ")}` : "";
}
$("#pmTbl").addEventListener("change", e => {
  const i = e.target; if (!i.dataset.k) return;
  const v = i.value.trim();
  if (v === i.dataset.orig || v === "") { delete PM.edits[i.dataset.k]; renderParams(); return; }
  if (!isFinite(parseFloat(v)) || !/^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/.test(v)) { toast(`"${v}" is not a number`, "bad"); i.value = i.dataset.orig; return; }
  PM.edits[i.dataset.k] = {src: i.dataset.src, key: i.dataset.key, name: i.dataset.name, value: v, old: i.dataset.orig};
  renderParams();
});
$("#pmTbl").addEventListener("keydown", e => { if (e.key === "Enter" && e.target.dataset.k) e.target.blur(); });
ACTIONS["pm-discard"] = () => { PM.edits = {}; renderParams(); };
ACTIONS["pm-save"] = async () => {
  const ch = Object.values(PM.edits);
  const list = ch.slice(0, 12).map(c => `• ${c.name}: ${c.old} → ${c.value}`).join("\n") + (ch.length > 12 ? `\n… and ${ch.length - 12} more` : "");
  if (!await confirmBox("Save to the project?", `${list}\n\nThese become the project's values for every new run and sweep run. A backup of each file is kept (Backups…).`, "Save")) return;
  const r = await guard(() => api("params/save", {changes: ch}));
  if (r) { toast(`Saved ${r.saved} value(s) - ${r.files.join(", ")}`, "good"); PM.edits = {}; loadParams(); }
};
ACTIONS["pm-try"] = () => {
  const ch = Object.values(PM.edits), pdict = {}, sbml = {}, skipped = [];
  for (const c of ch) { if (c.src === "pdict") pdict[c.key] = +c.value; else if (c.src === "sbml") sbml[c.key] = +c.value; else skipped.push(c.name); }
  if (skipped.length) toast(`Species, compartment and CC3D XML values can't be run as overrides yet (${skipped.slice(0, 3).join(", ")}${skipped.length > 3 ? "…" : ""}) - save them to the project instead.`, "warn", 9000);
  if (!Object.keys(pdict).length && !Object.keys(sbml).length) return;
  go("runs"); newRunForm({name: "Parameter test", arm: "", pdict, sbml, steps: 1200, snapshot_every: 600, notes: ch.filter(c => c.src === "pdict" || c.src === "sbml").map(c => `${c.name} ${c.old}→${c.value}`).join(", ")});
};
ACTIONS["pm-backups"] = async () => {
  const r = await api("params/backups").catch(() => null); if (!r) return;
  const m = modal(`<div class="modal-h"><h3>Parameter-file backups</h3></div><div class="modal-b">${r.backups.length ? `<p class="small ink2" style="margin-top:0">One is made every time you save on this page. Restoring also backs up the current file first.</p><table class="tbl"><tr><th>File</th><th>Saved</th><th></th></tr>${r.backups.map(x => `<tr><td>${esc(x.name)}</td><td class="small ink2">${when(x.when)}</td><td style="text-align:right"><button class="btn sm" data-restore="${esc(x.file)}">Restore</button></td></tr>`).join("")}</table>` : '<div class="empty"><b>No backups yet</b>They appear after your first save.</div>'}</div><div class="modal-f"><button class="btn" onclick="closeModal()">Close</button></div>`);
  m.onclick = async e => { const b = e.target.closest("[data-restore]"); if (!b) return; if (!await confirmBox("Restore backup?", `Put ${b.dataset.restore.split("__")[1]} back to how it was at ${b.dataset.restore.split("__")[0]}?`, "Restore")) return; await guard(() => api("params/restore", {file: b.dataset.restore}), "Restored"); loadParams(); };
};

/* ================= LOBULE ================= */
const LOB = {src: null, info: null, idx: 0, field: "type", playing: null, scale: 1, tx: 0, ty: 0, want: null, imgW: 0, imgH: 0, lastLoad: 0, seen: new Set(), picked: false};
async function loadLobule(force) {
  const r = await api("lattice/sources").catch(e => { lobEmpty("Lattice view unavailable", e.message); return null; }); if (!r) return;
  const sel = $("#lobSrc");
  // a run that just started takes over the view, unless you picked something yourself
  const fresh = r.sources.find(s => s.status === "running" && !LOB.seen.has(s.key));
  r.sources.forEach(s => LOB.seen.add(s.key));
  const cur = LOB.want || (fresh && !LOB.picked ? fresh.key : null) || sel.value || (r.sources[0] && r.sources[0].key);
  sel.innerHTML = r.sources.map(s => `<option value="${esc(s.key)}">${esc(s.label)}${s.kind === "snapshots" ? ` · ${s.n ? s.n + " snapshots" : "waiting for first snapshot"}` : s.kind === "nosnap" ? " · no snapshots" : ""}${s.status === "running" ? " · running" : ""}</option>`).join("");
  if (!r.sources.length) { lobEmpty("Nothing to show yet", "Start a run with “Save lattice snapshots” switched on (Runs → + New run). Snapshots appear here while it runs."); return; }
  sel.value = r.sources.find(s => s.key === cur) ? cur : r.sources[0].key; LOB.want = null;
  if (force || sel.value !== LOB.src) await setLobSource(sel.value); else await refreshLobInfo();
}
function lobEmpty(title, text) { const e = $("#lobEmpty"); e.style.display = "flex"; e.innerHTML = `<b>${esc(title)}</b><div style="max-width:420px">${esc(text)}</div>`; $("#lobImg").style.display = "none"; }
async function setLobSource(key) {
  LOB.src = key; LOB.info = await apiQ("lattice/info", {key}).catch(e => { toast(e.message, "bad"); return null; }); if (!LOB.info) return;
  if (LOB.info.waiting) { lobWaiting(LOB.info); return; }
  const fsel = $("#lobField");
  const ranked = LOB.info.fields.map(f => [f, lobRank(f.key)]).sort((x, y) => x[1][0] - y[1][0] || x[1][1] - y[1][1]);
  let h = `<option value="type">Cell type</option>`, g = null;
  for (const [f, [gi]] of ranked) {
    if (gi !== g) { if (g !== null) h += "</optgroup>"; g = gi; h += `<optgroup label="${esc(LOB_TIERS[gi][0])}">`; }
    h += `<option value="${esc(f.key)}">${esc(nameText(f.key))}</option>`;
  }
  fsel.innerHTML = h + (g !== null ? "</optgroup>" : "");
  const pref = ["sbml:Bilirubin_Liver_Unbound", "hep:BLU_uM"]; fsel.value = LOB.field && [...fsel.options].some(o => o.value === LOB.field) ? LOB.field : "type";
  const n = LOB.info.steps.length; $("#lobTime").style.display = n ? "" : "none";
  $("#lobSlider").max = Math.max(0, n - 1); LOB.idx = Math.max(0, n - 1); $("#lobSlider").value = LOB.idx;
  $("#lobNote").textContent = LOB.info.kind === "end" ? "End-of-run map from the per-cell output files: each cell is drawn as a dot at its centre. For the exact lattice over time, start a run with snapshots on." : "";
  LOB.fitted = false; await drawLob();
}
function lobWaiting(i) {
  $("#lobTime").style.display = "none"; $("#lobNote").textContent = ""; $("#lobLegend").innerHTML = "";
  const where = i.mcs ? `CC3D is at MCS ${Math.round(i.mcs).toLocaleString()}.` : "CC3D is still building the lobule (cells, sinusoid network, flow solve, SBML attach) - this takes a few minutes.";
  if (i.kind === "nosnap") lobEmpty("This run isn't saving snapshots", `It was started with “Save lattice snapshots” off, so there is no live lattice to show. ${where} Its end-state map appears here when it finishes; Live diagnostics shows its numbers now.`);
  else lobEmpty("Waiting for the first snapshot", `${where} The first snapshot is saved on the first step after setup${i.every ? `, then every ${i.every.toLocaleString()} MCS` : ""}; this view updates by itself.${i.last_line ? "\n\nLatest CC3D output: " + i.last_line : ""}`);
  $("#lobEmpty div").style.whiteSpace = "pre-wrap";
}
async function refreshLobInfo() {
  if (!LOB.src || !/^(snap|nosnap):/.test(LOB.src)) return;
  const info = await apiQ("lattice/info", {key: LOB.src}).catch(() => null); if (!info) return;
  if (info.waiting) { LOB.info = info; lobWaiting(info); return; }
  if (LOB.info && LOB.info.waiting) { await setLobSource(LOB.src); return; }
  const atEnd = LOB.idx >= LOB.info.steps.length - 1; LOB.info = info;
  $("#lobSlider").max = Math.max(0, info.steps.length - 1);
  if (atEnd && !LOB.playing) { LOB.idx = info.steps.length - 1; $("#lobSlider").value = LOB.idx; drawLob(); }
}
let lobBusy = false;
async function drawLob() {
  if (!LOB.info || lobBusy) return; lobBusy = true;
  const mcs = LOB.info.steps.length ? LOB.info.steps[LOB.idx] : "";
  const r = await apiQ("lattice/image", {key: LOB.src, mcs, field: $("#lobField").value, log: $("#lobLog").checked ? 1 : 0, borders: $("#lobBorders").checked ? 1 : 0}).catch(e => { toast(e.message, "bad"); return null; });
  lobBusy = false; if (!r) return;
  $("#lobEmpty").style.display = "none";
  const img = $("#lobImg"); img.style.display = "";
  await new Promise(res => { img.onload = res; img.src = r.img; });
  LOB.imgW = img.naturalWidth; LOB.imgH = img.naturalHeight;
  if (!LOB.fitted) { fitLob(); LOB.fitted = true; }
  if (r.mcs !== null && r.mcs !== undefined) { $("#lobMcs").textContent = `MCS ${r.mcs.toLocaleString()}`; $("#lobMin").textContent = `· ${fmt(r.mcs / 60)} sim-min`; }
  const lg = r.legend;
  if (lg.mode === "value" && lg.min !== null) $("#lobLegend").innerHTML = `<div class="small ink2" style="font-weight:600">${nameHtml(lg.field)}${unitOf(lg.field) ? `, ${esc(unitOf(lg.field))}` : ""}${lg.log ? " (log)" : ""}</div><div class="legend-ramp" style="background:linear-gradient(90deg,${lg.ramp.join(",")})"></div><div class="row small muted"><span>${fmt(lg.min)}</span><span class="spacer"></span><span>${fmt(lg.max)}</span></div><div class="small muted">${lg.n} cells have this value; others are faded. Colours span the 1st–99th percentile.</div>`;
  else $("#lobLegend").innerHTML = `<div class="small ink2" style="font-weight:600;margin-bottom:6px">Cell types</div>` + LOB.info.types.map(t => `<div class="small" style="margin:3px 0"><span class="swatch" style="background:${t.color}"></span>${nameHtml(t.name)}</div>`).join("");
}
function applyLobT() { $("#lobImg").style.transform = `translate(${LOB.tx}px,${LOB.ty}px) scale(${LOB.scale})`; }
function fitLob() { const st = $("#lobStage"), w = st.clientWidth, h = st.clientHeight; if (!LOB.imgW) return; LOB.scale = Math.min(w / LOB.imgW, h / LOB.imgH) * 0.96; LOB.tx = (w - LOB.imgW * LOB.scale) / 2; LOB.ty = (h - LOB.imgH * LOB.scale) / 2; applyLobT(); }
function zoomLob(f, cx, cy) { const st = $("#lobStage").getBoundingClientRect(); cx = cx ?? st.width / 2; cy = cy ?? st.height / 2; const ns = Math.max(0.2, Math.min(40, LOB.scale * f)); LOB.tx = cx - (cx - LOB.tx) * ns / LOB.scale; LOB.ty = cy - (cy - LOB.ty) * ns / LOB.scale; LOB.scale = ns; applyLobT(); }
$("#lobFit").onclick = fitLob; $("#lobZoomIn").onclick = () => zoomLob(1.4); $("#lobZoomOut").onclick = () => zoomLob(1 / 1.4);
$("#lobSave").onclick = () => { const a = document.createElement("a"); a.href = $("#lobImg").src; a.download = "lobule.png"; a.click(); };
$("#lobStage").addEventListener("wheel", e => { e.preventDefault(); const r = $("#lobStage").getBoundingClientRect(); zoomLob(e.deltaY < 0 ? 1.15 : 1 / 1.15, e.clientX - r.left, e.clientY - r.top); }, {passive: false});
let drag = null;
$("#lobStage").addEventListener("mousedown", e => { if (e.target.closest(".hud,.info")) return; drag = {x: e.clientX, y: e.clientY, tx: LOB.tx, ty: LOB.ty, moved: false}; $("#lobStage").classList.add("drag"); });
addEventListener("mousemove", e => { if (!drag) return; const dx = e.clientX - drag.x, dy = e.clientY - drag.y; if (Math.abs(dx) + Math.abs(dy) > 3) drag.moved = true; LOB.tx = drag.tx + dx; LOB.ty = drag.ty + dy; applyLobT(); });
addEventListener("mouseup", async e => {
  if (!drag) return; const moved = drag.moved; drag = null; $("#lobStage").classList.remove("drag");
  if (moved || !LOB.info || e.target.closest(".hud,.info")) return;
  const r = $("#lobStage").getBoundingClientRect(), x = (e.clientX - r.left - LOB.tx) / LOB.scale, y = (e.clientY - r.top - LOB.ty) / LOB.scale;
  if (x < 0 || y < 0 || x >= LOB.imgW || y >= LOB.imgH) { $("#lobInfo").style.display = "none"; return; }
  const c = await apiQ("lattice/cell", {key: LOB.src, mcs: LOB.info.steps.length ? LOB.info.steps[LOB.idx] : "", x: Math.floor(x), y: Math.floor(y)}).catch(() => null);
  const box = $("#lobInfo");
  if (!c || !c.cell) { box.style.display = "none"; return; }
  const cell = c.cell, vals = Object.entries(cell.values);
  box.innerHTML = `<div class="row"><b>${nameHtml(cell.type)}</b><span class="muted">cell ${cell.id}</span><span class="spacer"></span><button class="btn sm ghost" onclick="this.closest('.info').style.display='none'">✕</button></div><div class="small muted">pixel ${cell.x}, ${cell.y}</div>` +
    (vals.length ? `<div class="kv" style="margin-top:8px">${vals.map(([k, v]) => `<div>${nameHtml(k)}</div><div style="text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap">${fmt(v, 4)}${unitOf(k) ? ` <span class="muted small">${esc(unitOf(k))}</span>` : ""}</div>`).join("")}</div>` : "");
  box.style.display = "block";
});
$("#lobSrc").onchange = e => { LOB.picked = true; setLobSource(e.target.value); };
$("#lobField").onchange = e => { LOB.field = e.target.value; drawLob(); };
$("#lobLog").onchange = drawLob; $("#lobBorders").onchange = drawLob;
$("#lobSlider").oninput = e => { LOB.idx = +e.target.value; const m = LOB.info.steps[LOB.idx]; $("#lobMcs").textContent = `MCS ${m.toLocaleString()}`; };
$("#lobSlider").onchange = drawLob;
$("#lobPlay").onclick = () => {
  if (LOB.playing) { clearInterval(LOB.playing); LOB.playing = null; $("#lobPlay").textContent = "▶ Play"; return; }
  if (LOB.idx >= LOB.info.steps.length - 1) LOB.idx = 0;
  $("#lobPlay").textContent = "❚❚ Pause";
  LOB.playing = setInterval(async () => { if (lobBusy) return; if (LOB.idx >= LOB.info.steps.length - 1) { $("#lobPlay").click(); return; } LOB.idx++; $("#lobSlider").value = LOB.idx; await drawLob(); }, 450);
};
addEventListener("resize", () => { if (page === "lobule" && LOB.imgW) fitLob(); });


/* ================= LIVE DIAGNOSTICS ================= */
const LV = {key: null, file: "", data: null, sources: [], focus: null, prev: {}, group: "", pins: null};
const LV_DEFAULT_PINS = ["TB_uM", "serum_ucb_mean", "serum_cb_mean", "win_CB_frac_pct", "BLU_uM", "BLC_uM", "cum_bile_umol", "ucb_bile_frac_pct"];
try { LV.pins = JSON.parse(localStorage.getItem("livePins") || "null"); } catch (e) {}
function lvSavePins() { try { localStorage.setItem("livePins", JSON.stringify(LV.pins)); } catch (e) {} }
function sparkSvg(vals, cls = "spk", color) {
  if (!vals || vals.length < 2) return `<svg class="${cls}"></svg>`;
  const W = 120, H = 28; let lo = Math.min(...vals), hi = Math.max(...vals); if (hi === lo) { hi += 1; lo -= 1; }
  const pts = vals.map((v, i) => `${(i / (vals.length - 1) * W).toFixed(1)},${(H - 2 - (v - lo) / (hi - lo) * (H - 4)).toFixed(1)}`).join(" ");
  return `<svg class="${cls}" viewBox="0 0 ${W} ${H}" preserveAspectRatio="none"><polyline points="${pts}" fill="none" stroke="${color || css("--accent")}" stroke-width="1.6" vector-effect="non-scaling-stroke" stroke-linejoin="round"/></svg>`;
}
function lvDelta(c) {
  if (c.prev === null || c.prev === undefined || c.last === null) return `<span class="lv-flat">–</span>`;
  const d = c.last - c.prev; if (d === 0) return `<span class="lv-flat">0</span>`;
  const pct = c.prev !== 0 ? d / Math.abs(c.prev) * 100 : null;
  return `<span class="${d > 0 ? "lv-up" : "lv-down"}">${d > 0 ? "▲" : "▼"} ${fmt(Math.abs(d), 3)}${pct !== null ? ` <span class="small">(${pct >= 0 ? "+" : ""}${pct.toFixed(Math.abs(pct) < 1 ? 2 : 1)}%)</span>` : ""}</span>`;
}
async function loadLive(force) {
  const s = await api("live/sources").catch(() => null); if (!s) return;
  LV.sources = s.sources;
  if (!LV.key || !s.sources.some(x => x.key === LV.key)) {
    const pick = s.sources.find(x => x.status === "running") || s.sources.find(x => x.group === "Runs") || s.sources[0];
    LV.key = pick ? pick.key : null; LV.file = "";
  }
  const sel = $("#lvSrc"); let h = "", g = null;
  const order = [...s.sources].sort((a, b) => (b.status === "running") - (a.status === "running"));
  for (const x of order) {
    const grp = x.status === "running" ? "Running now" : x.group;
    if (grp !== g) { if (g !== null) h += "</optgroup>"; g = grp; h += `<optgroup label="${esc(g)}">`; }
    h += `<option value="${esc(x.key)}" ${x.key === LV.key ? "selected" : ""}>${esc(x.label)}${x.arm ? " · " + esc(x.arm) : ""}${x.status && x.status !== "file" && x.status !== "running" ? " (" + esc(x.status) + ")" : ""}</option>`;
  }
  if (document.activeElement !== sel) sel.innerHTML = h + (g !== null ? "</optgroup>" : "") || "<option>No runs yet</option>";
  await refreshLive(force);
}
async function refreshLive(force) {
  if (!LV.key) { $("#lvWait").innerHTML = `<div class="card empty"><b>No runs yet</b>Start a run on the Runs page; its diagnostics appear here as CC3D writes them.</div>`; return; }
  const r = await apiQ("live", {key: LV.key, file: LV.file}).catch(() => null); if (!r || page !== "live") return;
  LV.data = r; LV.file = r.file;
  $("#lvFile").innerHTML = (r.files.length ? r.files : [r.file]).filter(Boolean).map(f => `<option ${f === r.file ? "selected" : ""}>${esc(f)}</option>`).join("") || "<option>–</option>";
  const st = r.status || {};
  const bits = [];
  if (st.status && st.status !== "file") bits.push(pill(st.status, st.status_text));
  if (r.rows) bits.push(`<span class="small ink2">${r.rows.toLocaleString()} rows</span>`);
  if (r.t_last !== undefined && r.t_last !== null) bits.push(`<span class="small ink2">${r.tcol ? fmt(r.t_last, 4) + " sim-min" : "row " + r.rows}</span>`);
  if (st.status === "running" && st.pct !== null && st.pct !== undefined) bits.push(`<span class="small ink2">${Math.round(st.pct * 100)}%${st.remaining ? " · " + dur(st.remaining) + " left" : ""}</span>`);
  if (r.age !== null) bits.push(`<span class="small ${r.age > 120 && st.status === "running" ? "lv-up" : "muted"}">updated ${dur(Math.max(0, Math.round(r.age)))} ago</span>`);
  $("#lvStatus").innerHTML = bits.join('<span class="muted">·</span>');
  $("#lvCon").innerHTML = ""; appendConsole($("#lvCon"), r.log.join("\n") + "\n"); $("#lvCon").scrollTop = 1e9;
  drawProf(st.prof);
  if (!r.rows) {
    const running = st.status === "running";
    $("#lvWait").innerHTML = `<div class="card empty"><b>${running ? "Waiting for the first diagnostics row" : "No diagnostics in this file yet"}</b>${running ? "CC3D first builds the lobule (cells, sinusoid network, flow solve). That can take several minutes before the first row is written. The log below shows what it is doing." : "Pick another run or file above."}</div>`;
    ["#lvTiles", "#lvTbl", "#lvTg"].forEach(s => $(s).innerHTML = ""); $("#lvTgCard").style.display = "none"; $("#lvCount").textContent = ""; return;
  }
  $("#lvWait").innerHTML = "";
  const byName = Object.fromEntries(r.columns.map(c => [c.name, c]));
  if (!LV.pins) LV.pins = LV_DEFAULT_PINS.filter(n => byName[n]).slice(0, 6);
  // tiles
  $("#lvTiles").innerHTML = LV.pins.filter(n => byName[n]).map(n => { const c = byName[n];
    return `<div class="tile lv-tile" data-col="${esc(n)}"><button class="x" data-unpin="${esc(n)}" title="Unpin">×</button><div class="lbl">${nameHtml(n)}</div><div class="val">${fmt(c.last, 4)}${unitOf(n) ? `<span class="small muted" style="font-weight:500;margin-left:5px">${esc(unitOf(n))}</span>` : ""}</div><div class="foot">${lvDelta(c)}</div>${sparkSvg(c.spark)}</div>`; }).join("");
  // targets
  if (r.targets && r.targets.length) {
    $("#lvTgCard").style.display = "";
    const live = (r.status || {}).status === "running";
    $("#lvTgHint").innerHTML = `${r.targets.filter(t => t.hit).length} / ${r.targets.length} in range for ${esc(r.arm)} · the score is the mean of the last ${r.avg_rows} rows (${fmt(r.avg_rows * 200 / 60)} sim-min), the same rule the sweep uses, so it lags the latest value${live ? " · <b>run still going: these are not final verdicts</b>" : ""} · bar: <b>|</b> score, <span style="display:inline-block;width:8px;height:8px;border:2px solid var(--accent);border-radius:50%;vertical-align:-1px"></span> latest`;
    $("#lvTg").innerHTML = `<tr><th>Target</th><th>Output</th><th class="num" title="Value in the most recent diagnostics row">Latest row</th><th class="num" title="Mean of the last ${r.avg_rows} rows: what the target check uses">Score (avg of last ${r.avg_rows})</th><th>Target range</th><th style="width:220px"></th><th>Now</th></tr>` + r.targets.map(t => {
      let bar = "";
      if (t.value !== null) { const span = (t.hi - t.lo) || Math.abs(t.hi) || 1, L = t.last ?? t.value, lo = Math.min(t.lo - span * 0.6, t.value, L), hi = Math.max(t.hi + span * 0.6, t.value, L), P = v => ((v - lo) / (hi - lo) * 100).toFixed(1);
        bar = `<div class="lv-band"><div class="b" style="left:${P(t.lo)}%;width:${(P(t.hi) - P(t.lo)).toFixed(1)}%"></div><div class="v" style="left:calc(${P(t.value)}% - 1px)" title="score ${fmt(t.value, 4)}"></div><div style="position:absolute;top:-2px;left:calc(${P(L)}% - 6px);width:8px;height:8px;border:2px solid var(--accent);border-radius:50%;background:var(--surface)" title="latest ${fmt(L, 4)}"></div></div>`; }
      const lastIn = t.last !== null && t.last >= t.lo && t.last <= t.hi;
      const verdict = t.value === null ? '<span class="pill muted">no data</span>'
        : t.hit ? `<span class="pill good">in range${live ? " so far" : ""}</span>`
        : live && lastIn ? '<span class="pill warn" title="The latest value is already in range; the score is an average that still includes earlier rows">score catching up</span>'
        : `<span class="pill ${live ? "warn" : "bad"}">${t.value < t.lo ? "below" : "above"} range${live ? " so far" : ""}</span>`;
      return `<tr class="lv-row" data-col="${esc(t.col)}"><td class="name">${esc(t.label)}</td><td class="small">${nameHtml(t.col)}</td><td class="num">${fmt(t.last, 4)}</td><td class="num"><b>${fmt(t.value, 4)}</b></td><td>${fmt(t.lo)} – ${fmt(t.hi)}</td><td>${bar}</td><td>${verdict}</td></tr>`; }).join("");
  } else $("#lvTgCard").style.display = "none";
  // table
  const groups = [...new Set(r.columns.map(c => c.group))];
  const gsel = $("#lvGroup"); if (document.activeElement !== gsel) gsel.innerHTML = `<option value="">All groups</option>` + groups.map(g => `<option ${g === LV.group ? "selected" : ""}>${esc(g)}</option>`).join("");
  drawLiveTable();
  if (LV.focus && byName[LV.focus]) drawLiveFocus(); else if (LV.focus) { LV.focus = null; $("#lvFocusCard").style.display = "none"; }
}
function drawLiveTable() {
  const r = LV.data; if (!r || !r.columns) return;
  const f = ($("#lvFind").value || "").toLowerCase(), hideC = $("#lvHideConst").checked;
  const tcols = new Set((r.targets || []).map(t => t.col));
  const cols = r.columns.filter(c => (!f || nameText(c.name).toLowerCase().includes(f)) && (!LV.group || c.group === LV.group) && (!hideC || !c.const || tcols.has(c.name)));
  const order = [...new Set(r.columns.map(c => c.group))];
  cols.sort((a, b) => order.indexOf(a.group) - order.indexOf(b.group));
  let h = `<tr><th style="width:28px"></th><th>Output</th><th class="num">Latest</th><th>Change since last row</th><th class="num">Since start</th><th class="num">Min</th><th class="num">Max</th><th>Trend</th></tr>`, g = null;
  for (const c of cols) {
    if (c.group !== g) { g = c.group; h += `<tr class="lv-grp"><td colspan="8">${esc(g)}</td></tr>`; }
    const changed = LV.prev[c.name] !== undefined && LV.prev[c.name] !== c.last;
    const since = c.first !== 0 && c.last !== null ? (c.last - c.first) / Math.abs(c.first) * 100 : null;
    h += `<tr class="lv-row ${LV.focus === c.name ? "focus" : ""}" data-col="${esc(c.name)}"><td><button class="lv-star ${LV.pins.includes(c.name) ? "on" : ""}" data-pin="${esc(c.name)}" title="Pin to the top">★</button></td>
      <td class="name" style="white-space:normal;min-width:240px">${nameHtml(c.name)}${tcols.has(c.name) ? ' <span class="pill good" style="padding:0 7px;font-size:11px">target</span>' : ""}</td>
      <td class="num ${changed ? "flash" : ""}"><b>${fmt(c.last, 5)}</b>${unitOf(c.name) ? ` <span class="muted small">${esc(unitOf(c.name))}</span>` : ""}</td><td>${lvDelta(c)}</td>
      <td class="num">${since === null ? "–" : (since >= 0 ? "+" : "") + since.toFixed(1) + "%"}</td><td class="num muted">${fmt(c.min, 4)}</td><td class="num muted">${fmt(c.max, 4)}</td>
      <td>${sparkSvg(c.spark, "", css("--accent"))}</td></tr>`;
  }
  $("#lvTbl").innerHTML = h; $$("#lvTbl svg").forEach(s => { s.style.width = "120px"; s.style.height = "26px"; });
  $("#lvCount").textContent = `${cols.length} of ${r.columns.length} outputs`;
  LV.prev = Object.fromEntries(r.columns.map(c => [c.name, c.last]));
}
async function drawLiveFocus() {
  const c = LV.focus; if (!c) return; $("#lvFocusCard").style.display = "";
  const r = await apiQ("live/series", {key: LV.key, file: LV.file, col: c}).catch(() => null); if (!r) return;
  const t = (LV.data.targets || []).find(x => x.col === c);
  $("#lvFocusT").innerHTML = nameHtml(c, true); $("#lvFocusH").textContent = t ? `target ${fmt(t.lo)}–${fmt(t.hi)} (${t.label})` : "";
  $("#lvFocusPin").textContent = LV.pins.includes(c) ? "Unpin" : "Pin";
  lineChart($("#lvFocus"), {series: [{name: c, color: css("--s1"), t: r.t, y: r.y}], band: t ? [t.lo, t.hi] : null, xlabel: r.tcol ? "simulated min" : "row", height: 260});
}
function lvTogglePin(n) { LV.pins = LV.pins.includes(n) ? LV.pins.filter(x => x !== n) : [...LV.pins, n]; lvSavePins(); refreshLive(); }
$("#p-live").addEventListener("click", e => {
  const pin = e.target.closest("[data-pin]"), un = e.target.closest("[data-unpin]");
  if (pin) { e.stopPropagation(); return lvTogglePin(pin.dataset.pin); }
  if (un) { e.stopPropagation(); return lvTogglePin(un.dataset.unpin); }
  const row = e.target.closest("[data-col]");
  if (row) { LV.focus = row.dataset.col; $$("#lvTbl tr.focus").forEach(x => x.classList.remove("focus")); drawLiveFocus(); $("#lvFocusCard").scrollIntoView({behavior: "smooth", block: "nearest"}); }
});
$("#lvSrc").onchange = e => { LV.key = e.target.value; LV.file = ""; LV.prev = {}; LV.focus = null; $("#lvFocusCard").style.display = "none"; refreshLive(); };
$("#lvFile").onchange = e => { LV.file = e.target.value; LV.prev = {}; LV.focus = null; $("#lvFocusCard").style.display = "none"; refreshLive(); };
$("#lvFind").oninput = drawLiveTable; $("#lvHideConst").onchange = drawLiveTable;
$("#lvGroup").onchange = e => { LV.group = e.target.value; drawLiveTable(); };
$("#lvFocusX").onclick = () => { LV.focus = null; $("#lvFocusCard").style.display = "none"; drawLiveTable(); };
$("#lvFocusPin").onclick = () => { if (LV.focus) lvTogglePin(LV.focus); };
$("#lvLog").onclick = () => { if (!LV.key) return; const [k, v] = LV.key.split(/:(.*)/s); if (k === "run") openLog("CC3D log", {id: v}); else if (k === "sweep") openLog("CC3D log", {sweep: v}); else toast("Files have no log", "info"); };
$("#lvCharts").onclick = () => { if (!LV.key || LV.file && !LV.file.startsWith("bilirubin_diag")) return toast("Charts shows bilirubin_diag files", "info");
  CH.sel = [LV.key]; const s = LV.sources.find(x => x.key === LV.key); CH.arm = s && s.arm || CH.arm;
  CH.cols = [...new Set([...(LV.focus ? [LV.focus] : []), ...LV.pins])].slice(0, 8); go("charts"); };




const PROF_NAMES = {"_couple_sbml": "SBML coupling (all hepatocytes)", "timestep_sbml": "  of which: solving the SBML models",
  "_advect": "Blood flow along sinusoids", "_diffuse": "Serum diffusion between sinusoid cells", "_accumulate_serum_cb": "Serum conjugate sampling",
  "_update_plasma": "Plasma update", "_update_plasma_cb": "Plasma conjugate update", "_rebuild_hep_nb_cache": "Neighbour cache rebuild",
  "_update_viz": "Visualisation fields", "_write_diag": "Writing bilirubin_diag", "_write_radial_diag": "Writing radial diagnostics",
  "_write_percell_diag": "Writing per-cell diagnostics", "_write_path_diag": "Writing path diagnostics", "_dump_sin_cells": "Writing sinusoid cell dump",
  "_attach_sbml": "Attaching SBML (once)", "_refresh_sin_volumes": "Sinusoid volume refresh"};
function drawProf(p) {
  const card = $("#lvProfCard"); if (!p || !p.n_mcs) { card.style.display = "none"; return; } card.style.display = "";
  const spm = p.wall / p.n_mcs, parts = p.parts, step = (parts["step (all of BilirubinTransport)"] || [0])[0];
  const rows = Object.entries(parts).filter(([k]) => k !== "step (all of BilirubinTransport)" && k !== "_attach_sbml").map(([k, v]) => [PROF_NAMES[k] || k, v[0] / p.n_mcs, k === "timestep_sbml"]);
  rows.push(["CompuCell3D itself (cell lattice, other steppables)", Math.max(0, (p.wall - step) / p.n_mcs), false]);
  const sub = rows.filter(r => r[2]); rows.splice(0, rows.length, ...rows.filter(r => !r[2]).sort((a, b) => b[1] - a[1]));
  const ci = rows.findIndex(r => r[0] === PROF_NAMES._couple_sbml); if (sub.length) rows.splice(ci >= 0 ? ci + 1 : rows.length, 0, ...sub);
  const mx = Math.max(...rows.map(r => r[1]), 1e-9);
  $("#lvProfHint").textContent = `${spm.toFixed(2)} s of computer time per MCS (= 1 simulated second) · ${(60 / spm).toFixed(1)} simulated minutes per hour · measured over the last ${p.n_mcs.toLocaleString()} MCS`;
  $("#lvProf").innerHTML = rows.filter(r => r[1] > spm * 0.005).map(([n, v, sub]) => `<div class="row" style="gap:10px;margin:4px 0"><div style="width:330px;${sub ? "padding-left:18px;color:var(--muted)" : ""}" class="small">${esc(n.trim())}</div>
    <div style="flex:1;height:10px;background:var(--surface-2);border-radius:5px"><div style="width:${(v / mx * 100).toFixed(1)}%;height:100%;border-radius:5px;background:${sub ? "var(--s2)" : "var(--accent)"}"></div></div>
    <div class="small" style="width:150px;text-align:right;font-variant-numeric:tabular-nums">${v.toFixed(3)} s/MCS · ${Math.round(v / spm * 100)}%</div></div>`).join("");
}

/* ================= COMPARE ================= */
const CMP = {keys: [], base: 0, data: null, set: "targets", sources: [], pick: false};
const CMP_COLORS = ["--s1", "--s2", "--s3", "--s4", "--accent", "--good", "--warn", "--bad"];
async function loadCompare() {
  const [s, rr] = await Promise.all([api("plot/sources").catch(() => null), api("runs").catch(() => null)]); if (!s) return;
  const meta = {}; for (const r of (rr ? rr.runs : [])) meta["run:" + r.id] = r;
  CMP.sources = s.sources.map(x => Object.assign({}, x, {starred: (meta[x.key] || {}).starred, tags: (meta[x.key] || {}).tags || [], created: (meta[x.key] || {}).created}));
  CMP.keys = CMP.keys.filter(k => CMP.sources.some(x => x.key === k));
  if (!CMP.keys.length) { const fin = CMP.sources.filter(x => x.group === "Runs" && x.status === "done").slice(0, 2).map(x => x.key); CMP.keys = fin; }
  drawCmpSrc(); await drawCompare();
  if (CMP.pick) { CMP.pick = false; toast("Tick the runs to compare it with", "info"); }
}
function drawCmpSrc() {
  const f = ($("#cmpFind").value || "").toLowerCase(), so = $("#cmpStarred").checked; let h = "", g = null;
  for (const s of CMP.sources) {
    if (so && !s.starred) continue;
    if (f && !(s.label + " " + (s.arm || "") + " " + s.tags.join(" ")).toLowerCase().includes(f)) continue;
    if (s.group !== g) { g = s.group; h += `<div class="grp">${esc(g)}</div>`; }
    const i = CMP.keys.indexOf(s.key);
    h += `<label><input type="checkbox" class="chk" data-k="${esc(s.key)}" ${i >= 0 ? "checked" : ""}><span>${s.starred ? '<span style="color:#e0a100">★</span> ' : ""}${esc(s.label)}${s.arm ? ` <span class="muted small">${esc(s.arm)}</span>` : ""}</span><span class="x">${i >= 0 ? `<span class="swatch" style="background:${css(CMP_COLORS[i])}"></span>` : (s.status === "running" ? pill("running") : "")}</span></label>`;
  }
  $("#cmpSrc").innerHTML = h || '<div class="empty">No runs with results yet.</div>';
}
$("#cmpSrc").addEventListener("change", e => {
  const k = e.target.dataset.k; if (!k) return;
  if (e.target.checked) { if (CMP.keys.length >= 8) { e.target.checked = false; return toast("Up to 8 runs", "warn"); } CMP.keys.push(k); }
  else { const i = CMP.keys.indexOf(k); CMP.keys.splice(i, 1); if (CMP.base >= CMP.keys.length || CMP.base === i) CMP.base = 0; }
  drawCmpSrc(); drawCompare();
});
$("#cmpFind").oninput = drawCmpSrc; $("#cmpStarred").onchange = drawCmpSrc;
async function drawCompare() {
  if (CMP.keys.length < 1) { $("#cmpRuns").innerHTML = `<div class="card empty" style="grid-column:1/-1"><b>Pick runs on the left</b>Tick two or more: Studio runs, sweep runs, imported results or CSVs in the Simulation folder. The first one is the baseline; click another run's card to make it the baseline.</div>`; ["#cmpDiff", "#cmpOut"].forEach(s => $(s).innerHTML = ""); return; }
  const r = await api("compare", {keys: CMP.keys}).catch(e => { toast(e.message, "bad"); return null; }); if (!r) return;
  CMP.data = r; if (CMP.base >= r.runs.length) CMP.base = 0;
  $("#cmpRuns").innerHTML = r.runs.map((x, i) => `<div class="cmp-run ${i === CMP.base ? "base" : ""}" data-base="${i}" style="cursor:pointer" title="Click to make this the baseline">
    <div class="n"><span class="sw" style="background:${css(CMP_COLORS[i])}"></span>${esc(x.label)}</div>
    <div class="small ink2">${esc(x.kind)} · ${esc(x.arm || "project defaults")}${x.imported ? " · imported" : ""}</div>
    <div class="row small" style="margin-top:6px;gap:6px">${pill(x.status === "file" ? "done" : x.status, x.status === "file" ? "file" : null)}${x.ntarget ? `<span class="${x.hits === x.ntarget ? "ok" : "no"}" style="font-weight:600">${x.hits}/${x.ntarget} targets</span>` : ""}</div>
    <div class="small muted" style="margin-top:4px">${x.simmin ? fmt(x.simmin) + " sim-min · " : ""}${x.rows} rows${x.created ? " · " + when(x.created) : ""}</div>
    ${i === CMP.base ? '<div class="small" style="color:var(--accent-ink);font-weight:650;margin-top:4px">Baseline</div>' : ""}</div>`).join("");
  drawCmpDiff(); drawCmpOut();
}
$("#cmpRuns").onclick = e => { const c = e.target.closest("[data-base]"); if (!c) return; CMP.base = +c.dataset.base; drawCompare(); };
function cmpHead(first) { const r = CMP.data; return `<tr><th>${first}</th>${r.runs.map((x, i) => `<th class="num" style="max-width:180px;white-space:normal"><span class="sw" style="display:inline-block;width:9px;height:9px;border-radius:2px;background:${css(CMP_COLORS[i])};margin-right:5px"></span>${esc(x.label)}${i === CMP.base ? ' <span class="muted">(baseline)</span>' : ""}</th>`).join("")}</tr>`; }
function drawCmpDiff() {
  const r = CMP.data, B = CMP.base;
  const cell = (vals, i) => { const v = vals[i], b = vals[B]; const d = i !== B && v !== null && v !== undefined && String(v) !== String(b); return `<td class="num ${d ? "diff" : ""}">${v === null || v === undefined ? '<span class="muted">–</span>' : esc(typeof v === "number" ? fmt(v, 5) : v)}</td>`; };
  let h = cmpHead("Setting"), n = 0;
  const sets = r.settings.filter(x => x.values.some(v => v !== null && v !== undefined && String(v) !== String(x.values[B])) || x.name === "Condition");
  if (sets.length) { h += `<tr class="lv-grp"><td colspan="${r.runs.length + 1}">Set when the run was started</td></tr>`; for (const x of sets) { h += `<tr><td style="white-space:normal">${x.code ? nameHtml(x.code) : esc(x.name)}</td>${r.runs.map((_, i) => cell(x.values, i)).join("")}</tr>`; n++; } }
  let g = null;
  for (const x of r.params) {
    if (x.src !== g) { g = x.src; h += `<tr class="lv-grp"><td colspan="${r.runs.length + 1}">${esc(g)} (from each run's own copy of the files)</td></tr>`; }
    h += `<tr><td style="white-space:normal;min-width:240px">${lk(x.name) ? nameHtml(x.name) : esc(x.name)}</td>${r.runs.map((_, i) => cell(x.values, i)).join("")}</tr>`; n++;
  }
  const noP = r.runs.filter(x => !x.has_params).map(x => x.label);
  $("#cmpDiffHint").textContent = (r.params.length ? `${r.params.length} parameter value(s) differ` : "No parameter differences between the runs' files") + (noP.length ? ` · no parameter files for: ${noP.join(", ")}` : "") + " · highlighted = differs from the baseline";
  $("#cmpDiff").innerHTML = n ? h : `<tr><td><div class="empty"><b>Same settings</b>These runs used identical parameters.</div></td></tr>`;
}
function cmpRows() {
  const r = CMP.data, f = ($("#cmpOutFind").value || "").toLowerCase(), minp = +$("#cmpMin").value || 0, B = CMP.base;
  const tcols = new Set(Object.keys(r.targets));
  const key = new Set(["TB_uM", "serum_ucb_mean", "serum_cb_mean", "win_CB_frac_pct", "win_TB_mean_uM", "BLU_uM", "BLB_uM", "BLC_uM", "TotalBili_uM", "hepatic_uptake_umol", "clearance_frac", "conjugation_frac", "bmg_frac_of_conj_pct", "ucb_bile_frac_pct", "BLC_PP_mean_uM", "BLC_PV_mean_uM", "BLU_PP_mean_uM", "BLU_PV_mean_uM", "plasma_BMG_uM", "plasma_BDG_uM", ...LV_DEFAULT_PINS, ...((LV.pins) || [])]);
  return r.outputs.filter(o => {
    if (CMP.set === "targets" && !tcols.has(o.col)) return false;
    if (CMP.set === "key" && !key.has(o.col) && !tcols.has(o.col)) return false;
    if (f && !nameText(o.col).toLowerCase().includes(f)) return false;
    if (minp > 0) { const b = o.values[B]; if (b === null || b === undefined) return false; if (!o.values.some((v, i) => i !== B && v !== null && Math.abs(v - b) / Math.max(Math.abs(b), 1e-12) * 100 >= minp)) return false; }
    return true; });
}
function drawCmpOut() {
  const r = CMP.data, B = CMP.base;
  $("#cmpSet").innerHTML = [["targets", "Target outputs"], ["key", "Key outputs"], ["all", "All outputs"]].map(([k, l]) => `<button data-s="${k}" class="${CMP.set === k ? "on" : ""}">${l}</button>`).join("");
  const rows = cmpRows();
  $("#cmpOutHint").textContent = `${rows.length} of ${r.outputs.length} · mean of the last ${r.avg_rows} rows (how targets are scored) · Δ vs baseline`;
  let h = cmpHead("Output") .replace("<th>Output</th>", "<th>Output</th><th>Target</th>"), g = null;
  for (const o of rows) {
    if (CMP.set === "all" && o.group !== g) { g = o.group; h += `<tr class="lv-grp"><td colspan="${r.runs.length + 2}">${esc(g)}</td></tr>`; }
    const b = o.values[B];
    const tgs = r.targets[o.col] || [];
    const tgText = tgs.map(t => `<div class="small" title="${esc(t.label)}">${esc(t.arm)}: ${fmt(t.lo)}–${fmt(t.hi)}</div>`).join("");
    h += `<tr><td style="white-space:normal;min-width:240px">${nameHtml(o.col, true)}</td><td>${tgText || '<span class="muted">–</span>'}</td>` + o.values.map((v, i) => {
      if (v === null || v === undefined) return `<td class="num"><span class="muted">–</span></td>`;
      const run = r.runs[i], t = tgs.find(x => x.arm === run.arm);
      const ok = t ? (v >= t.lo && v <= t.hi) : null;
      let dp = "";
      if (i !== B && b !== null && b !== undefined) { const pct = (v - b) / Math.max(Math.abs(b), 1e-12) * 100; const cls = Math.abs(pct) < 0.5 ? "eq" : pct > 0 ? "up" : "dn"; dp = `<span class="dpill ${cls}">${Math.abs(pct) < 0.05 ? "=" : (pct > 0 ? "+" : "") + (Math.abs(pct) >= 100 ? pct.toFixed(0) : pct.toFixed(1)) + "%"}</span>`; }
      return `<td class="num">${ok === null ? "" : `<span class="${ok ? "ok" : "no"}" title="${ok ? "in" : "outside"} the ${esc(run.arm)} target">${ok ? "●" : "○"}</span> `}<b>${fmt(v, 4)}</b>${dp}</td>`; }).join("") + "</tr>";
  }
  $("#cmpOut").innerHTML = rows.length ? h : `<tr><td><div class="empty"><b>Nothing to show</b>${CMP.set === "targets" ? "No target outputs in these files. Try Key outputs or All outputs." : "Loosen the search or the % filter."}</div></td></tr>`;
}
$("#cmpSet").onclick = e => { const b = e.target.closest("button"); if (!b) return; CMP.set = b.dataset.s; drawCmpOut(); };
$("#cmpOutFind").oninput = () => drawCmpOut(); $("#cmpMin").oninput = () => drawCmpOut();
$("#cmpCharts").onclick = () => { if (!CMP.data) return; const rows = cmpRows(); CH.sel = CMP.keys.slice(0, 4); CH.arm = CMP.data.runs[CMP.base].arm || CH.arm; CH.cols = rows.map(o => o.col).slice(0, 8); if (CMP.keys.length > 4) toast("Charts overlays the first 4 runs", "info"); go("charts"); };
$("#cmpCsv").onclick = () => {
  const r = CMP.data; if (!r) return; const q = v => { v = v === null || v === undefined ? "" : String(v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; };
  const L = [["section", "name", "code", ...r.runs.map(x => x.label)].map(q).join(",")];
  for (const x of r.settings) L.push(["setting", x.name, x.code || "", ...x.values].map(q).join(","));
  for (const x of r.params) L.push(["parameter: " + x.src, pn(x.name), x.name, ...x.values].map(q).join(","));
  for (const o of r.outputs) L.push(["output (mean of last " + r.avg_rows + " rows)", pn(o.col), o.col, ...o.values].map(q).join(","));
  downloadText("run_comparison.csv", L.join("\n"));
};


/* ================= ZOTERO SOURCES ================= */
const ZOT = {info: null, m: null, filter: "all", timer: null};
async function loadZot(rematch = true) {
  const i = await api("zotero").catch(() => null); if (!i) return;
  const was = ZOT.info && ZOT.info.state.running; ZOT.info = i;
  if (was && !i.state.running) { if (i.state.error) toast("Zotero: " + i.state.error, "bad", 15000); else toast("Zotero: " + i.state.msg, "good", 8000); }
  if (i.state.running) { clearTimeout(ZOT.timer); ZOT.timer = setTimeout(() => loadZot(false), 1200); }
  else if (rematch || !ZOT.m) { ZOT.m = i.n_items ? await api("zotero/matches").catch(() => null) : null; }
  if (page === "params") { if (PM.data) renderParams(); else drawZotBar(); }
}
function zotState(key) {
  const m = ZOT.m; if (!m) return "none";
  if ((m.sources[key] || {}).item) return "confirmed";
  if ((m.matches[key] || []).length) return "suggested";
  if ((m.missing[key] || []).length) return "missing";
  return "none";
}
function srcChip(key) {
  const m = ZOT.m; if (!m) return '<span class="src none">–</span>';
  const s = m.sources[key] || {}, c = m.matches[key] || [], miss = m.missing[key] || [];
  if (s.item) return `<button class="src ok" data-srckey="${esc(key)}" title="Confirmed source${s.note ? ": " + esc(s.note) : ""}">✓ ${esc(s.cite)}</button>`;
  if (c.length) return `<button class="src ${c[0].confidence}" data-srckey="${esc(key)}" title="${c[0].confidence} confidence suggestion - click to check and confirm">${esc(c[0].cite)}${c[0].confidence === "high" ? "" : "?"}${c.length > 1 ? ` <span class="muted">+${c.length - 1}</span>` : ""}</button>`;
  if (miss.length) return `<button class="src miss" data-srckey="${esc(key)}" title="Cited in the model, but not found in your Zotero library">${esc(miss[0])} · not in Zotero</button>`;
  return `<button class="src none" data-srckey="${esc(key)}">–</button>`;
}
function drawZotBar() {
  const b = $("#pmZot"); if (!b) return; const i = ZOT.info;
  if (PM.tab !== "pdict" && PM.tab !== "sbml") { b.style.display = "none"; return; } b.style.display = "";
  if (!i) { b.innerHTML = ""; return; }
  const st = i.state;
  if (st.running) { b.innerHTML = `<span class="zlogo">Z</span><span class="spinner"></span><span>${esc(st.msg)}</span>${st.total ? `<span class="muted">${st.done}/${st.total}</span>` : ""}`; return; }
  if (!i.n_items) { b.innerHTML = `<span class="zlogo">Z</span><span><b>Find where each value came from.</b> Connect your Zotero library: Studio matches the references cited in pDict, the SBML and the code to your library, and looks for each value in the papers' full text.</span>${st.error ? `<span class="no">${esc(st.error)}</span>` : ""}<span class="spacer"></span><button class="btn sm primary" data-act="zot-settings">Connect Zotero…</button>`; return; }
  const m = ZOT.m || {matches: {}, sources: {}, missing: {}}, rows = PM.data ? PM.data[PM.tab] : [];
  const cnt = {all: rows.length, confirmed: 0, suggested: 0, missing: 0, none: 0};
  for (const x of rows) cnt[zotState(PM.tab + "|" + x.key)]++;
  b.innerHTML = `<span class="zlogo">Z</span><span>${i.n_items} references, ${i.n_fulltext} with full text · synced ${i.synced ? ago(i.synced) : "never"}</span>${st.error ? `<span class="no" title="${esc(st.error)}">last sync failed</span>` : ""}
    <div class="seg" id="zFilt">${[["all", "All"], ["confirmed", "✓ Confirmed"], ["suggested", "Suggested"], ["missing", "Cited, not in Zotero"], ["none", "No source"]].map(([k, l]) => `<button data-f="${k}" class="${ZOT.filter === k ? "on" : ""}">${l} <span class="muted">${cnt[k]}</span></button>`).join("")}</div>
    <span class="spacer"></span><button class="btn sm" data-act="zot-sync">Sync now</button><button class="btn sm" data-act="zot-export" title="Every parameter, its value and source, for a methods table">Export sources</button><button class="btn sm ghost" data-act="zot-settings">Zotero settings…</button>`;
  $("#zFilt").onclick = e => { const x = e.target.closest("button"); if (!x) return; ZOT.filter = x.dataset.f; renderParams(); };
}
ACTIONS["zot-sync"] = async () => { const r = await guard(() => api("zotero/sync", {})); if (r !== undefined) toast("Reading your Zotero library…", "info"); if (ZOT.info) ZOT.info.state.running = true; drawZotBar(); loadZot(false); };
ACTIONS["zot-export"] = async () => {
  const r = await guard(() => api("zotero/provenance")); if (!r) return;
  const cols = ["file", "code", "name", "value", "units", "confirmed_source", "doi", "title", "note", "suggested_source", "suggestion_confidence", "cited_not_in_zotero"];
  const q = v => { v = v === null || v === undefined ? "" : String(v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; };
  downloadText("parameter_sources.csv", [cols.join(",")].concat(r.rows.map(x => cols.map(c => q(x[c])).join(","))).join("\n"));
};
ACTIONS["zot-settings"] = async () => {
  const i = ZOT.info || await api("zotero"); const s = i.settings;
  const m = modal(`<div class="modal-h"><h3>Connect Zotero</h3></div><div class="modal-b grid" style="gap:12px">
    <div class="seg" id="zMode"><button data-m="local" class="${s.mode !== "web" ? "on" : ""}">On this computer (recommended)</button><button data-m="web" class="${s.mode === "web" ? "on" : ""}">zotero.org (web)</button></div>
    <div id="zLocal" class="small ink2" style="line-height:1.6">Studio reads your library straight from your Zotero data folder, so it works even when Zotero is closed. If Zotero 7 is open with <b>Settings → Advanced → “Allow other applications on this computer to communicate with Zotero”</b> ticked, it uses that connection instead. Nothing leaves your computer.
      <label class="f" style="margin-top:8px">Zotero data folder (holds zotero.sqlite and the indexed full text)<input type="text" id="zDir" value="${esc(s.data_dir || "")}"></label>
      <div class="small muted">Zotero → Settings → Advanced → Files and Folders shows it. ${i.data_dir_ok ? '<span class="ok">✓ found</span>' : '<span class="no">not found yet</span>'}</div></div>
    <div id="zWeb" class="grid" style="gap:10px"><div class="small ink2">Uses the copy of your library synced to zotero.org. Create a read-only key at zotero.org/settings/keys (tick “Allow library access”); the user ID is shown on the same page.</div>
      <label class="f">User ID<input type="text" id="zUid" value="${esc(s.user_id || "")}"></label><label class="f">API key<input type="text" id="zKey" value="${esc(s.api_key || "")}" placeholder="paste the key"></label></div>
    <div class="small" id="zTest"></div>
    <div class="small muted">Studio only reads your library. Matches are suggestions: confirm each source yourself; confirmed sources are saved in <span class="code">Simulation\\parameter_sources.json</span>.</div></div>
    <div class="modal-f"><button class="btn" onclick="closeModal()">Cancel</button><button class="btn" id="zTestBtn">Test connection</button><button class="btn primary" id="zGo">Save and sync</button></div>`);
  let mode = s.mode === "web" ? "web" : "local";
  const show = () => { $("#zLocal", m).style.display = mode === "local" ? "" : "none"; $("#zWeb", m).style.display = mode === "web" ? "" : "none"; $$("#zMode button", m).forEach(x => x.classList.toggle("on", x.dataset.m === mode)); };
  $("#zMode", m).onclick = e => { const x = e.target.closest("button"); if (x) { mode = x.dataset.m; show(); } }; show();
  const save = () => api("zotero/settings", {mode, data_dir: $("#zDir", m).value, user_id: $("#zUid", m).value, api_key: $("#zKey", m).value});
  $("#zTestBtn", m).onclick = async () => { $("#zTest", m).textContent = "Testing…"; try { await save(); const r = await api("zotero/test", {}); $("#zTest", m).innerHTML = `<span class="ok">✓ Connected through ${esc(r.via)}: ${esc(r.total ?? "?")} references${r.first ? ` (e.g. “${esc(r.first)}”)` : ""}</span>`; } catch (e) { $("#zTest", m).innerHTML = `<span class="no">${esc(e.message)}</span>`; } };
  $("#zGo", m).onclick = async () => { try { await save(); closeModal(); await api("zotero/sync", {}); toast("Reading your Zotero library…", "info"); loadZot(false); } catch (e) { $("#zTest", m).innerHTML = `<span class="no">${esc(e.message)}</span>`; } };
};
$("#pmTbl").addEventListener("click", e => { const b = e.target.closest("[data-srckey]"); if (b) srcModal(b.dataset.srckey); });
function hlSnip(snip, hit) { const s = esc(snip), h = esc(hit || ""); return h ? s.replace(h, `<mark>${h}</mark>`) : s; }
function srcModal(key) {
  const z = ZOT.m || {matches: {}, sources: {}, missing: {}}, [src, name] = key.split("|"); const row = (PM.data[src] || []).find(x => x.key === name) || {name, value: "?"};
  const s = z.sources[key] || {}, cands = z.matches[key] || [], miss = z.missing[key] || [];
  const m = modal(`<div class="modal-h"><h3>Source of ${esc(pn(name))} <span class="cname">(${esc(name)})</span></h3></div><div class="modal-b" style="max-height:70vh;overflow:auto">
    <div class="row small ink2"><span>Value <b>${esc(row.value)}</b> ${esc(row.units || unitOf(name))}</span><span class="muted">·</span><span>${esc(src === "pdict" ? "pDictBilirubin.csv" : "SBML")}</span></div>
    ${row.desc ? `<div class="small muted" style="margin-top:4px">${esc(row.desc)}</div>` : ""}
    ${miss.length ? `<div class="small" style="margin-top:10px;color:var(--warn-ink)">Cited in the model but not found in your Zotero library: <b>${miss.map(esc).join(", ")}</b>. Add it to Zotero and sync to link it.</div>` : ""}
    ${cands.length ? "" : `<div class="empty" style="margin-top:10px"><b>No suggestions</b>Nothing in your library cites this or prints this value near words that describe it. ${ZOT.info && !ZOT.info.n_fulltext ? "None of your references has indexed full text yet: in Zotero, right-click a PDF → Reindex Item." : ""}</div>`}
    ${cands.map(c => `<div class="cand ${s.item === c.key ? "conf" : ""}"><div class="row"><b>${esc(c.cite)}</b><span class="pill ${c.confidence === "high" ? "good" : c.confidence === "medium" ? "run" : "muted"}">${c.confidence}</span>${s.item === c.key ? '<span class="pill good">confirmed</span>' : ""}<span class="spacer"></span>
      ${s.item === c.key ? `<button class="btn sm" data-z="clear" data-i="${esc(c.key)}">Unconfirm</button>` : `<button class="btn sm primary" data-z="confirm" data-i="${esc(c.key)}">This is the source</button><button class="btn sm ghost" data-z="reject" data-i="${esc(c.key)}">Not this one</button>`}
      <button class="btn sm ghost" data-z="open" data-i="${esc(c.key)}">Open in Zotero</button></div>
      <div class="small ink2">${esc(c.title)}${c.journal ? " · <i>" + esc(c.journal) + "</i>" : ""}${c.doi ? ` · <a href="https://doi.org/${esc(c.doi)}" target="_blank">doi:${esc(c.doi)}</a>` : ""}${c.has_fulltext ? "" : ' · <span class="muted">no full text indexed</span>'}</div>
      ${c.evidence.map(ev => `<div class="ev">${ev.type === "cited" ? "📎" : "🔎"} ${esc(ev.text)}${ev.snippet ? `<div class="snip">…${hlSnip(ev.snippet, ev.hit)}…</div>` : ""}</div>`).join("")}</div>`).join("")}
    <label class="f" style="margin-top:14px">Note (e.g. table/page, or how the value was derived)<textarea id="zNote" rows="2">${esc(s.note || "")}</textarea></label></div>
    <div class="modal-f"><span class="small muted" style="margin-right:auto">Suggestions are found automatically: check the paper before confirming.</span><button class="btn" id="zNoteSave">Save note</button><button class="btn primary" onclick="closeModal()">Done</button></div>`);
  m.onclick = async e => { const b = e.target.closest("[data-z]"); if (!b) return; const act = b.dataset.z;
    if (act === "open") return guard(() => api("zotero/open", {item: b.dataset.i}));
    await guard(() => api("zotero/confirm", {param: key, item: b.dataset.i, action: act, note: $("#zNote", m).value}), act === "confirm" ? "Source confirmed" : null);
    ZOT.m = await api("zotero/matches"); renderParams(); srcModal(key); };
  $("#zNoteSave", m).onclick = async () => { await guard(() => api("zotero/confirm", {param: key, action: "note", note: $("#zNote", m).value}), "Note saved"); ZOT.m = await api("zotero/matches"); renderParams(); };
}

/* ================= DYMOLA ================= */
let DY = null, dySrc = "";
async function loadDymola() {
  const r = await api("dymola").catch(e => { toast(e.message, "bad"); return null; }); if (!r) return; DY = r;
  const m = r.meta, out = r.outdated || [];
  const fresh = m && !out.length;
  if (document.activeElement !== $("#dyOut")) $("#dyOut").value = r.settings.out_dir || "";
  if (document.activeElement !== $("#dyPkg")) $("#dyPkg").value = r.settings.pkg || "";
  $("#dyAuto").checked = !!r.settings.auto;
  $("#dyHero").innerHTML = `<div style="flex:1;min-width:0"><div class="eyebrow">Modelica package</div>
    <h2>${!m ? "Not built yet" : fresh ? "Up to date with the current model" : "Out of date"}</h2>
    <p>${!m ? "Build it from the current SBML and pDict. It writes one .mo file Dymola can open, a script that runs every scenario, and reference values to check the translation." : `Built ${esc(when(m.built))}${m.reason && m.reason !== "by you" ? " automatically (" + esc(m.reason) + ")" : ""} · <span class="code">${esc(m.mo)}</span>${out.length ? `<br><span style="color:var(--warn-ink)">${esc(out.join(", "))} since then.</span>` : ""}`}</p>
    <p class="small muted" style="margin-top:6px">${r.dymola ? `Dymola found: <span class="code">${esc(r.dymola)}</span>` : "Dymola wasn't found in Program Files, so “Open in Dymola” uses whatever program Windows has for .mo files."}</p></div>
    <div class="row" style="justify-content:flex-end;max-width:420px">
      <button class="btn ${fresh ? "" : "primary"}" id="dyBuild">${m ? "Update package" : "Build package"}</button>
      ${m ? `<button class="btn ${fresh ? "primary" : ""}" data-dy="model">Open in Dymola</button><button class="btn" data-dy="run" title="Opens Dymola and runs RunAll.mos: every scenario plus the hepatocyte test">Run all scenarios in Dymola</button>` : ""}
      <button class="btn" data-dy="folder">Open folder</button></div>`;
  $("#dyBuild").onclick = dyBuild;
  if (!m) { $("#dyTiles").innerHTML = ""; $("#dyModels").innerHTML = `<tr><td><div class="empty"><b>Nothing built yet</b>Click Build package.</div></td></tr>`; $("#dyCheck").innerHTML = ""; $("#dySrc").innerHTML = ""; return; }
  const tiles = [["Species (states)", m.species.length, "from the SBML"], ["Reactions", m.reactions.length, "rate laws kept exactly"], ["Rate-law functions", m.functions, "SBML function definitions"],
    ["Boundary inputs", m.boundary.length, m.boundary.join(", ")], ["Parameters", m.parameters.length + m.rules.length, `${m.parameters.length} constants · ${m.rules.length} assignment rules`]];
  $("#dyTiles").innerHTML = tiles.map(([l, v, f]) => `<div class="tile"><div class="lbl">${l}</div><div class="val">${v}</div><div class="foot" title="${esc(f)}" style="white-space:nowrap;overflow:hidden;text-overflow:ellipsis">${esc(f)}</div></div>`).join("");
  const P = m.pkg;
  const rows = [[`${P}.Hepatocyte`, "The SBML hepatocyte model (exact translation). Boundary species are inputs with defaults.", "–"],
    [`${P}.HepatocyteTest`, "The hepatocyte alone with plasma held at the SBML values: compare with the reference values below.", "120 min"],
    [`${P}.WholeBody`, "Plasma + one average hepatocyte scaled to the whole liver. Parameters: UGT_fraction, Haemolysis, Atazanavir_Free_uM, FuAlbumin…", "3 days"],
    ...m.scenarios.map(s => [`${P}.Scenarios.${s.name}`, s.doc, s.stop_days + " days"])];
  $("#dyModels").innerHTML = `<tr><th>Model</th><th>What it is</th><th>Default run</th></tr>` + rows.map(([n, d, t]) => `<tr><td class="code" style="font-size:12.5px">${esc(n)}</td><td class="sub" style="max-width:520px">${esc(d)}</td><td>${esc(t)}</td></tr>`).join("");
  const ref = m.reference || {};
  $("#dyCheck").innerHTML = ref.ok ? `<p class="ink2" style="margin-top:0">libRoadRunner (the SBML solver CC3D uses) values at t = 120 min are in <span class="code">${esc(ref.csv.split(/[\\/]/).pop())}</span>. Simulate <b>${esc(P)}.HepatocyteTest</b> in Dymola: each value should match to ~6 significant figures. The translation was checked this way while this export was built for Studio: all 18 species matched to within 3 × 10⁻⁹.</p>
    <details><summary class="small" style="cursor:pointer">Reference values (${Object.keys(ref.values).length})</summary><div class="kv code" style="margin-top:8px">${Object.entries(ref.values).map(([k, v]) => `<div>hep.${esc(k)}</div><div style="text-align:right">${fmt(v, 7)}</div>`).join("")}</div></details>`
    : `<p class="ink2" style="margin:0">No reference values this time: ${esc(ref.msg || "not run")}. They need a Python with libRoadRunner (CompuCell3D's own Python has it; set it in Settings), then Update package.</p>`;
  if (!dySrc || DY._srcBuilt !== m.built) { const s = await api("dymola/source").catch(() => ({text: ""})); dySrc = s.text; DY._srcBuilt = m.built; drawDySrc(); }
}
function drawDySrc() {
  const f = $("#dyFind").value.trim(), lines = dySrc.split("\n");
  $("#dySrcHint").textContent = `${lines.length.toLocaleString()} lines`;
  const KW = /\b(package|model|function|end|equation|algorithm|initial|parameter|input|output|Real|Boolean|extends|annotation|der|if|then|else|final|within|import)\b/g;
  const hl = s => { let x = esc(s); const ci = x.indexOf("//");
    let code = ci >= 0 ? x.slice(0, ci) : x, cm = ci >= 0 ? `<span class="cm">${x.slice(ci)}</span>` : "";
    code = code.replace(/(&quot;.*?&quot;|"[^"]*")/g, '<span class="st">$1</span>').replace(KW, '<span class="kw">$1</span>');
    if (f) { const re = new RegExp(f.replace(/[.*+?^${}()|[\]\\]/g, "\\$&"), "gi"); code = code.replace(/(^|>)([^<]*)/g, (m0, a, b) => a + b.replace(re, x2 => `<mark>${x2}</mark>`)); }
    return code + cm; };
  $("#dySrc").innerHTML = lines.map((l, i) => `<div data-l="${i}"><span class="ln">${i + 1}</span>${hl(l)}</div>`).join("");
  if (f) { const hit = $("#dySrc mark"); if (hit) hit.scrollIntoView({block: "center"}); }
}
async function dyBuild() {
  const b = $("#dyBuild"); b.disabled = true; b.textContent = "Building…";
  const r = await guard(() => api("dymola/build", {}));
  if (r) toast(`Package written: ${r.species.length} species, ${r.reactions.length} reactions, ${r.scenarios.length} scenarios${r.reference && r.reference.ok ? " · reference values saved" : ""}`, "good");
  dySrc = ""; loadDymola();
}
$("#p-dymola").addEventListener("click", async e => { const b = e.target.closest("[data-dy]"); if (!b) return; await guard(() => api("dymola/open", {what: b.dataset.dy}), b.dataset.dy === "folder" ? null : "Opening Dymola…"); });
$("#dySave").onclick = async () => { await guard(() => api("dymola/settings", {out_dir: $("#dyOut").value, pkg: $("#dyPkg").value, auto: $("#dyAuto").checked}), "Saved"); dySrc = ""; loadDymola(); };
$("#dyAuto").onchange = async () => { await guard(() => api("dymola/settings", {auto: $("#dyAuto").checked}), $("#dyAuto").checked ? "Will update automatically" : "Automatic updates off"); };
$("#dyFind").oninput = () => drawDySrc();
$("#dyCopy").onclick = async () => { try { await navigator.clipboard.writeText(dySrc); toast("Copied", "good"); } catch (e) { toast("Couldn't copy: " + e.message, "bad"); } };


/* lobule colour-by list: most relevant first, grouped by what the value tells you */
const LOB_TIERS = [
  ["Bilirubin in hepatocytes", ["BLU_uM", "Bilirubin_Liver_Unbound", "BLC_uM", "BLB_uM", "Bilirubin_Liver_Bound", "BLM_uM", "Bilirubin_Liver_Membrane",
    "BMGu_uM", "BMG_Unbound", "BDG_uM", "BDG", "BMG_Bound", "BDGb_uM", "BDG_Bound", "BLU_BLB_uM", "TotalBili_uM", "Total_Bilirubin_Liver"]],
  ["Bilirubin in the blood (sinusoids)", ["bilirubin", "conj_bili", "Plasma_free_uM", "plasma_in_uM", "plasma_in", "plasma_cb_in", "plasma_cb_in_bmg",
    "plasma_BMG", "plasma_BDG", "Bilirubin_Plasma", "Bilirubin_Plasma_BMG", "Bilirubin_Plasma_BDG"]],
  ["Transport and conjugation", ["uptake_umol", "oatp_umol", "oatp_uMpermin", "mrp2_umol", "mrp3_umol", "refl_umol", "Bilirubin_Bile_Conjugated",
    "Bilirubin_Bile_Unconjugated", "mrp3_umol_in", "reup_take_umol", "reup_demand_umol", "reup_frac"]],
  ["Binding capacity", ["Ligandin_free", "Ligandin_Sites_Free", "Membrane_Sites_Free"]],
  ["Zonation", ["zone_frac", "sc_ugt", "sc_1b1", "sc_1b3", "sc_mrp2", "sc_mrp3", "ring_bin", "r_frac"]],
  ["Blood flow and geometry", ["seg_Q_Lps", "is_flowing", "is_sin_fed", "is_inlet_cell", "contact_area", "contact_area_px", "contact_vol", "contact_vol_L",
    "n_sin_nb", "vol_L", "n_vox", "radius_px", "segID", "seg_id", "segRank"]],
  ["Other", []],
  ["Atazanavir and tracer", []],
  ["Internal bookkeeping", ["ON", "_cb_acc_b", "_cb_acc_d", "conj_bilirubin", "hasCbbList", "cell_id"]]];
function lobRank(key) {
  const c = String(key).split(":").pop();
  for (let i = 0; i < LOB_TIERS.length; i++) { const j = LOB_TIERS[i][1].indexOf(c); if (j >= 0) return [i, j]; }
  const g = lk(c) || {};
  if (/^(Tracer|Atazanavir|ATV)/i.test(c)) return [7, 0];
  if (g.check) return [8, 99];
  if (g.group === "Hepatocyte") return [0, 50];
  if (g.group === "Serum / plasma") return [1, 50];
  if (g.group === "Transport & reaction rates" || g.group === "Bile") return [2, 50];
  if (g.group === "Zonation") return [4, 50];
  if (g.group === "Flow & geometry") return [5, 50];
  if (g.group === "Mass balance & checks" || g.group === "Time & bookkeeping") return [8, 50];
  return [6, 0];
}

/* ================= CHARTS ================= */
const CH = {sources: [], sel: [], cols: null, arm: null, targets: [], colsAll: []};
const SERIES_VARS = ["--s1", "--s2", "--s3", "--s4"];
async function loadCharts() {
  const r = await api("plot/sources").catch(() => null); if (!r) return;
  CH.sources = r.sources; CH.targets = r.targets;
  if (!CH.sel.length) { const first = r.sources.find(s => s.group === "Runs") || r.sources.find(s => s.status === "done") || r.sources[0]; if (first) { CH.sel = [first.key]; CH.arm = CH.arm || first.arm; } }
  CH.sel = CH.sel.filter(k => r.sources.some(s => s.key === k));
  $("#chArm").innerHTML = `<option value="">(none)</option>` + r.arms.map(a => `<option ${a === CH.arm ? "selected" : ""}>${esc(a)}</option>`).join("");
  drawChSources(); await loadChCols(); drawCharts();
}
function drawChSources() {
  const f = ($("#chSrcFind").value || "").toLowerCase(); let h = "", g = null;
  for (const s of CH.sources) {
    if (f && !s.label.toLowerCase().includes(f)) continue;
    if (s.group !== g) { g = s.group; h += `<div class="grp">${esc(g)}</div>`; }
    const i = CH.sel.indexOf(s.key);
    h += `<label><input type="checkbox" class="chk" data-k="${esc(s.key)}" ${i >= 0 ? "checked" : ""}><span>${esc(s.label)}</span><span class="x">${i >= 0 ? `<span class="swatch" style="background:${css(SERIES_VARS[i])}"></span>` : (s.status === "running" ? pill("running") : "")}</span></label>`;
  }
  $("#chSrc").innerHTML = h || '<div class="empty">No runs with diagnostics yet.</div>';
}
$("#chSrc").addEventListener("change", e => {
  const k = e.target.dataset.k; if (!k) return;
  if (e.target.checked) { if (CH.sel.length >= 4) { e.target.checked = false; return toast("Compare up to 4 runs at once", "warn"); } CH.sel.push(k); const s = CH.sources.find(x => x.key === k); if (s && s.arm && !CH.arm) { CH.arm = s.arm; $("#chArm").value = s.arm; } }
  else CH.sel = CH.sel.filter(x => x !== k);
  drawChSources(); loadChCols().then(drawCharts);
});
$("#chSrcFind").oninput = drawChSources;
async function loadChCols() {
  if (!CH.sel.length) { CH.colsAll = []; drawChCols(); return; }
  const r = await apiQ("plot/columns", {key: CH.sel[0]}).catch(() => ({columns: []}));
  CH.colsAll = r.columns;
  const tcols = [...new Set(CH.targets.filter(t => !CH.arm || t[0] === CH.arm).map(t => t[1]))];
  if (!CH.cols) CH.cols = tcols.filter(c => CH.colsAll.includes(c)).slice(0, 6);
  drawChCols();
}
function drawChCols() {
  const f = ($("#chColFind").value || "").toLowerCase();
  const tcols = new Set(CH.targets.map(t => t[1]));
  const cols = [...CH.colsAll].sort((a, b) => (tcols.has(b) - tcols.has(a)));
  $("#chCols").innerHTML = cols.filter(c => !f || nameText(c).toLowerCase().includes(f)).map(c => `<label><input type="checkbox" class="chk" data-c="${esc(c)}" ${CH.cols && CH.cols.includes(c) ? "checked" : ""}><span>${nameHtml(c)}</span>${tcols.has(c) ? '<span class="x pill good" style="padding:0 7px;font-size:11px">target</span>' : ""}</label>`).join("") || '<div class="empty">–</div>';
}
$("#chCols").addEventListener("change", e => { const c = e.target.dataset.c; if (!c) return; CH.cols = CH.cols || []; if (e.target.checked) { if (CH.cols.length >= 8) { e.target.checked = false; return toast("Up to 8 outputs", "warn"); } CH.cols.push(c); } else CH.cols = CH.cols.filter(x => x !== c); drawCharts(); });
$("#chColFind").oninput = drawChCols;
$("#chTargetsOnly").onclick = () => { CH.cols = [...new Set(CH.targets.filter(t => !CH.arm || t[0] === CH.arm).map(t => t[1]))].filter(c => CH.colsAll.includes(c)); drawChCols(); drawCharts(); };
$("#chArm").onchange = e => { CH.arm = e.target.value; drawCharts(); };
$("#chTol").onchange = () => drawCharts();
let chData = null;
async function drawCharts() {
  const grid = $("#chGrid");
  if (!CH.sel.length || !CH.cols || !CH.cols.length) { grid.innerHTML = `<div class="card empty" style="grid-column:1/-1"><b>Pick runs and outputs on the left</b>Target outputs are marked; the green band is the target range.</div>`; $("#chLegend").innerHTML = ""; $("#chSettle").innerHTML = ""; return; }
  const r = await apiQ("plot/data", {keys: CH.sel.join("|"), cols: CH.cols.join(","), tol: $("#chTol").value}).catch(e => { toast(e.message, "bad"); return null; }); if (!r) return;
  chData = r;
  const label = k => (CH.sources.find(s => s.key === k) || {label: k}).label;
  $("#chLegend").innerHTML = CH.sel.map((k, i) => `<span><i style="background:${css(SERIES_VARS[i])}"></i>${esc(label(k))}</span>`).join("") + (CH.arm ? `<span><i style="background:${css("--good")};opacity:.35;height:10px"></i>target band (${esc(CH.arm)})</span>` : "") + `<span><i style="background:${css("--s2")};height:2px;border-top:1px dashed"></i>settled</span>`;
  grid.innerHTML = "";
  const bands = {}; for (const t of CH.targets) if (t[0] === CH.arm) bands[t[1]] = [t[2], t[3], t[4]];
  for (const c of CH.cols) {
    const card = document.createElement("div"); card.className = "card"; card.innerHTML = `<div class="card-b"><div class="chart"><div class="t"><span>${nameHtml(c, true)}</span>${bands[c] ? `<span class="small muted" style="font-weight:400">${esc(bands[c][2])}</span>` : ""}</div><div class="cbox"></div></div></div>`;
    grid.appendChild(card);
    const series = r.series.map((s, i) => ({name: label(s.key), color: css(SERIES_VARS[CH.sel.indexOf(s.key)] || "--s1"), t: s.t, y: s.cols[c] || []}));
    const st = r.series[0] && r.series[0].settle[c];
    const box = $(".cbox", card);
    const draw = () => lineChart(box, {series, band: bands[c] ? [bands[c][0], bands[c][1]] : null, xlabel: "simulated min", markers: st && st.settle_t < st.t_end ? [{x: st.settle_t, color: css("--s2")}] : []});
    draw(); new ResizeObserver(() => draw()).observe(box);
  }
  let h = `<tr><th>Run</th><th>Output</th><th class="num">Final</th><th>Target</th><th class="num">Drift %/sim-h</th><th class="num">Settled at</th><th class="num">≈ MCS</th><th>Verdict</th></tr>`;
  const tol = +$("#chTol").value;
  for (const s of r.series) for (const c of CH.cols) {
    const p = s.settle[c]; if (!p) continue; const b = bands[c];
    const settled = Math.abs(p.drift_pct_per_h) < tol && p.settle_idx_frac < 0.9, inb = b ? (p.final >= b[0] && p.final <= b[1]) : null;
    h += `<tr><td>${esc(label(s.key))}</td><td style="white-space:normal">${nameHtml(c)}</td><td class="num">${fmt(p.final, 4)}</td><td>${b ? b[0] + "–" + b[1] : "–"}</td><td class="num">${(p.drift_pct_per_h >= 0 ? "+" : "") + p.drift_pct_per_h.toFixed(3)}</td><td class="num">${fmt(p.settle_t, 4)} / ${fmt(p.t_end, 4)} min</td><td class="num">${p.mcs_at ? Math.round(p.mcs_at).toLocaleString() : "–"}</td>
      <td>${settled ? '<span class="pill good">settled</span>' : '<span class="pill warn">still moving</span>'} ${inb === null ? "" : inb ? '<span class="pill good">in target</span>' : '<span class="pill bad">outside target</span>'}</td></tr>`;
  }
  $("#chSettle").innerHTML = h;
}

/* ================= SWEEP ================= */
let SW = null, swSel = new Set(), swFilter = "all", swSort = {k: "rid", d: 1};
const SW_FILTERS = [["all", "All"], ["running", "Running"], ["done", "Done"], ["bad", "Failed / stopped"], ["pending", "Not started"], ["pass", "Passing"]];
async function loadSweep() {
  const r = await api("sweep").catch(() => null); if (!r) return; SW = r;
  $("#swArms").innerHTML = r.arms_all.map(a => `<button data-arm="${esc(a)}" class="${r.arms.includes(a) ? "on" : ""}">${esc(a)}</button>`).join("");
  if (document.activeElement !== $("#swIds")) $("#swIds").value = r.ids_spec;
  if (document.activeElement !== $("#swWorkers")) $("#swWorkers").value = r.workers;
  $("#swWorkers").max = r.cores || 64;
  $("#swPauseBtn").textContent = r.paused ? "Resume queue" : "Pause queue";
  $("#swFilter").innerHTML = SW_FILTERS.map(([k, l]) => `<button data-f="${k}" class="${swFilter === k ? "on" : ""}">${l}</button>`).join("");
  renderSweep(); swPreview();
}
function swRows() {
  const f = $("#swFind").value.trim(); let ids = null;
  if (f) { ids = new Set(); for (const part of f.split(/[,;]/)) { const m = part.trim().match(/^(\d+)\s*-\s*(\d+)$/); if (m) for (let i = +m[1]; i <= +m[2]; i++) ids.add(i); else if (/^\d+$/.test(part.trim())) ids.add(+part.trim()); } }
  let rows = SW.rows.filter(r => {
    if (ids && !ids.has(r.rid)) return false;
    if (swFilter === "running") return r.status === "running";
    if (swFilter === "done") return r.status === "done";
    if (swFilter === "bad") return ["failed", "stopped", "short", "error"].includes(r.status);
    if (swFilter === "pending") return r.status === "pending" || r.status === "queued";
    if (swFilter === "pass") return r.status === "done" && r.ntarget && r.hits === r.ntarget && !r.valid;
    return true;
  });
  const k = swSort.k, d = swSort.d;
  rows.sort((a, b) => { const va = k.startsWith("t:") ? (a.scores[k.slice(2)] || {}).v : a[k], vb = k.startsWith("t:") ? (b.scores[k.slice(2)] || {}).v : b[k]; if (va === vb) return a.rid - b.rid; if (va === null || va === undefined) return 1; if (vb === null || vb === undefined) return -1; return (va > vb ? 1 : -1) * d; });
  return rows;
}
function renderSweep() {
  if (!SW) return;
  const c = {}; for (const r of SW.rows) c[r.status] = (c[r.status] || 0) + 1;
  const n = SW.rows.length, done = c.done || 0;
  $("#swBar").style.width = (n ? 100 * done / n : 0) + "%";
  const s = ST ? ST.sweep : {};
  $("#swSummary").innerHTML = `<b>${done}/${n}</b> done · ${c.running || 0} running · ${c.queued || 0} queued · ${(c.failed || 0) + (c.error || 0)} failed · ${(c.stopped || 0) + (c.short || 0)} stopped/short · ${c.pending || 0} not started` + (s.median ? ` · median run ${dur(s.median)}` : "") + (s.eta ? ` · <b>finishes in about ${dur(s.eta)}</b>` : "");
  const rows = swRows();
  const th = (k, l, cls = "") => `<th class="sort ${cls}" data-sort="${k}">${l}${swSort.k === k ? (swSort.d > 0 ? " ↑" : " ↓") : ""}</th>`;
  let h = `<tr><th style="width:30px"><input type="checkbox" class="chk" id="swAll"></th>${th("rid", "Sample")}${th("arm", "Arm")}${th("status", "Status")}${th("pct", "Progress")}${th("hits", "Targets")}` + SW.target_cols.map(c => th("t:" + c, `<span style="white-space:normal;display:inline-block;max-width:150px;text-align:right">${esc(pn(c))} <span class="cname">(${esc(cn(c))})</span></span>`, "num")).join("") + `${th("simmin", "Sim min", "num")}${th("elapsed", "Elapsed", "num")}${th("speed", "Sim-min/h", "num")}<th>Note</th><th></th></tr>`;
  const MAX = 400;
  for (const r of rows.slice(0, MAX)) {
    const tv = SW.target_cols.map(c => { const s = r.scores[c]; return `<td class="num">${s && s.v !== null ? `<span class="v ${s.hit ? "ok" : "no"}"><i>${s.hit ? "✓" : "✕"}</i>${fmt(s.v)}</span>` : ""}</td>`; }).join("");
    const pass = r.status === "done" && r.ntarget && r.hits === r.ntarget && !r.valid;
    h += `<tr class="${swSel.has(r.key) ? "sel" : ""}" data-key="${r.key}"><td><input type="checkbox" class="chk" data-sel="${r.key}" ${swSel.has(r.key) ? "checked" : ""}></td><td><b>${r.rid}</b></td><td>${esc(r.arm)}</td><td>${pill(r.status)}</td>
      <td>${r.status === "pending" || r.status === "queued" ? '<span class="muted">–</span>' : prog(r.pct, r.status === "running" && r.remaining ? dur(r.remaining) + " left" : "")}</td>
      <td>${r.ntarget && r.rows ? `<span class="${pass ? "ok" : "ink2"}" style="font-weight:600">${r.hits}/${r.ntarget}</span>` : '<span class="muted">–</span>'}</td>${tv}
      <td class="num">${r.simmin ? fmt(r.simmin) : "–"}</td><td class="num">${dur(r.elapsed)}</td><td class="num">${r.speed ? Math.round(r.speed) : "–"}</td><td class="small ${r.valid ? "no" : "muted"}">${esc(r.valid || "")}</td><td><button class="btn sm ghost" data-menu="sw" data-key="${r.key}">•••</button></td></tr>`;
  }
  if (rows.length > MAX) h += `<tr><td colspan="99" class="muted small">Showing ${MAX} of ${rows.length} - use Find or a filter.</td></tr>`;
  $("#swTbl").innerHTML = rows.length ? h : `<tr><td><div class="empty"><b>No runs here</b>${SW.rows.length ? "Change the filter." : "Build the sample design on the Pipeline page first."}</div></td></tr>`;
  $("#swBulk").disabled = !swSel.size; $("#swBulk").textContent = swSel.size ? `${swSel.size} selected ▾` : "Actions ▾";
  $("#swCover").innerHTML = SW.coverage.length ? SW.coverage.map(t => `<div class="cov"><div class="small" style="font-weight:600">${esc(t.label)}</div><div class="bar good" style="margin:6px 0 4px"><i style="width:${t.n ? 100 * t.hit / t.n : 0}%"></i></div><div class="small muted">${t.hit}/${t.n} in [${t.lo}, ${t.hi}]${t.n ? ` · model ${fmt(t.min)}–${fmt(t.max)}` : ""}</div></div>`).join("") + (ST ? `<div class="cov"><b>${ST.sweep.feasible}</b> of ${ST.sweep.complete} complete samples pass every target in every arm</div>` : "") : '<div class="muted">No targets defined.</div>';
}
$("#swArms").onclick = async e => { const b = e.target.closest("button"); if (!b) return; b.classList.toggle("on"); const arms = $$("#swArms button.on").map(x => x.dataset.arm); await api("sweep/arms", {arms}); loadSweep(); };
$("#swFilter").onclick = e => { const b = e.target.closest("button"); if (!b) return; swFilter = b.dataset.f; $$("#swFilter button").forEach(x => x.classList.toggle("on", x === b)); renderSweep(); };
$("#swFind").oninput = renderSweep;
$("#swTbl").addEventListener("click", e => {
  const s = e.target.closest("th[data-sort]"); if (s) { const k = s.dataset.sort; swSort = {k, d: swSort.k === k ? -swSort.d : 1}; renderSweep(); return; }
  const b = e.target.closest("[data-menu=sw]"); if (b) { const rc = b.getBoundingClientRect(); swMenu([b.dataset.key], rc.left - 150, rc.bottom + 4); }
});
$("#swTbl").addEventListener("change", e => {
  if (e.target.id === "swAll") { swRows().forEach(r => e.target.checked ? swSel.add(r.key) : swSel.delete(r.key)); renderSweep(); }
  else if (e.target.dataset.sel) { e.target.checked ? swSel.add(e.target.dataset.sel) : swSel.delete(e.target.dataset.sel); renderSweep(); }
});
$("#swTbl").addEventListener("dblclick", e => { const tr = e.target.closest("tr[data-key]"); if (tr) { CH.sel = [`sweep:${tr.dataset.key}`]; CH.arm = tr.dataset.key.replace(/_\d{4}$/, ""); go("charts"); } });
function swMenu(keys, x, y) {
  const one = keys.length === 1 ? SW.rows.find(r => r.key === keys[0]) : null;
  const act = (a, msg) => guard(() => api("sweep/runs", {keys, action: a}), msg).then(() => { swSel.clear(); loadSweep(); });
  menu(x, y, [
    ...(one ? [{label: "Live diagnostics", fn: () => { LV.key = `sweep:${one.key}`; LV.file = ""; LV.prev = {}; go("live"); }}, {label: "Charts", fn: () => { CH.sel = [`sweep:${one.key}`]; CH.arm = one.arm; go("charts"); }},
      {label: "Live log", fn: () => openLog(`Sweep ${one.arm} #${one.rid}`, {sweep: one.key})},
      {label: "Parameters", fn: () => swParams(one)},
      {label: "Open folder", fn: () => guard(() => api("tools/open", {what: "sweep_run", key: one.key}))}, "-"] : []),
    {label: keys.length > 1 ? `Queue / re-run ${keys.length} runs` : "Queue / re-run", fn: async () => { if (await confirmBox("Re-run?", "Existing output of finished or failed runs will be deleted first.", "Re-run")) act("rerun", "Queued"); }},
    {label: "Stop", fn: () => act("stop", "Stopping")},
    {label: "Delete output", danger: true, fn: async () => { if (await confirmBox("Delete output?", `Delete the output of ${keys.length} run(s)?`, "Delete", true)) act("delete", "Deleted"); }}]);
}
ACTIONS["sw-bulk"] = b => { const rc = b.getBoundingClientRect(); swMenu([...swSel], rc.left, rc.bottom + 4); };
async function swParams(r) {
  const p = await apiQ("sweep/params", {rid: r.rid}).catch(() => null); if (!p) return;
  modal(`<div class="modal-h"><h3>Sample ${r.rid} · ${esc(r.arm)}</h3></div><div class="modal-b"><table class="tbl"><tr><th>Parameter</th><th class="num">Value</th><th class="num">× baseline</th><th style="width:40%"></th></tr>${p.params.map(x => { const lf = Math.log2(x.fold); const w = Math.min(50, Math.abs(lf) / 3.32 * 50); return `<tr><td>${esc(x.name)}</td><td class="num">${fmt(x.value, 4)}</td><td class="num">${fmt(x.fold, 3)}</td><td><div style="position:relative;height:8px;background:var(--surface-2);border-radius:4px"><div style="position:absolute;left:50%;top:-2px;bottom:-2px;width:1px;background:var(--axis)"></div><div style="position:absolute;top:0;bottom:0;border-radius:4px;background:${lf >= 0 ? css("--div-hi") : css("--div-lo")};${lf >= 0 ? "left:50%" : "right:50%"};width:${w}%"></div></div></td></tr>`; }).join("")}</table>
    ${Object.keys(r.scores).length ? `<h4 style="margin:16px 0 6px">Targets</h4><div class="kv">${Object.entries(r.scores).map(([k, s]) => `<div>${esc(k)}</div><div class="${s.hit ? "ok" : "no"}">${s.hit ? "✓" : "✕"} ${fmt(s.v, 4)}</div>`).join("")}</div>` : ""}</div><div class="modal-f"><button class="btn" onclick="closeModal()">Close</button></div>`);
}
async function swPreview() {
  const r = await api("sweep/preview", {ids: $("#swIds").value, workers: +$("#swWorkers").value}).catch(() => null);
  $("#swPreview").innerHTML = r ? `${r.todo} run(s) to do${r.redo ? ` · ${r.redo} failed/stopped can be re-run` : ""}${r.estimate ? ` · about <b>${dur(r.estimate)}</b> at ${$("#swWorkers").value} at a time` : ""}` : "";
}
$("#swIds").oninput = swPreview; $("#swWorkers").oninput = () => { swPreview(); };
$("#swWorkers").onchange = () => api("sweep/workers", {workers: +$("#swWorkers").value});
ACTIONS["sw-start"] = async () => {
  const pv = await api("sweep/preview", {ids: $("#swIds").value, workers: +$("#swWorkers").value}).catch(e => { toast(e.message, "bad"); return null; }); if (!pv) return;
  if (!SW.patched && !await confirmBox("Timeout fix missing", "lhs_cc3d_run.py doesn't have the timeout fix, so a timed-out run can keep CC3D running. Start anyway?", "Start anyway")) return;
  let redo = false;
  if (pv.redo) redo = await confirmBox("Re-run failed ones too?", `${pv.redo} selected run(s) failed, stopped or were too short. Clear and re-run them as well?`, "Yes, include them");
  const n = pv.todo + (redo ? pv.redo : 0); if (!n) return toast("Nothing to run - every selected run is done or running.", "info");
  if (!await confirmBox("Start sweep", `Queue ${n} run(s), ${$("#swWorkers").value} at a time.` + (pv.estimate ? `\nAt the median run time so far, about ${dur(pv.estimate)}.` : ""), "Start")) return;
  const r = await guard(() => api("sweep/start", {ids: $("#swIds").value, workers: +$("#swWorkers").value, redo})); if (r) toast(`Queued ${r.queued} run(s)`, "good"); loadSweep();
};
ACTIONS["sw-pause"] = async () => { await api("sweep/pause", {paused: !SW.paused}); loadSweep(); };
ACTIONS["sw-stop"] = async () => { if (await confirmBox("Stop the sweep?", "Stop every running sweep run (CompuCell3D included) and clear the queue?", "Stop all", true)) { await guard(() => api("sweep/stop", {}), "Sweep stopped"); loadSweep(); } };
ACTIONS["sw-export"] = () => {
  const cols = ["rid", "arm", "status", "pct", "hits", "ntarget", "simmin", "elapsed", "speed", ...SW.target_cols, "valid"];
  const lines = [cols.join(",")].concat(SW.rows.map(r => cols.map(c => { const v = SW.target_cols.includes(c) ? (r.scores[c] || {}).v : r[c]; return v === null || v === undefined ? "" : `"${String(v).replace(/"/g, '""')}"`; }).join(",")));
  const a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([lines.join("\n")], {type: "text/csv"})); a.download = "sweep_status.csv"; a.click();
};

/* ================= PIPELINE ================= */
const PL_STEPS = [["screen", "Influence screen", "Fast single-cell SBML screen (libRoadRunner, a few minutes). Shows which parameters barely move any output, so their ranges can be narrowed with evidence."],
  ["design", "Build sample design", "Writes lhs_design.csv from the priors and settings. Rebuild whenever priors, influences or N_SAMPLES change."],
  ["dryrun", "Dry run", "Copies the project for sample 0 and patches it without starting CC3D - check the printed overrides."],
  ["one", "Sweep test run", "One real sweep run (sample 0). For quick checks, a short run on the Runs page is faster."],
  ["sweep", "Full sweep", "All samples × arms, several at once, from the Sweep page."],
  ["analyze", "Analyse", "Scores every finished run against the targets, computes PRCC sensitivities and the parameter sets that pass everything."]];
let PL = null, plPos = -1, plKey = null;
async function loadPipeline() {
  const r = await api("pipeline").catch(() => null); if (!r) return; PL = r;
  $("#plSteps").innerHTML = PL_STEPS.map(([k, t, d], i) => {
    const s = r.steps[k] || {}; const st = s.text ? `<div class="st ${s.kind === "good" ? "ok" : s.kind === "warn" ? "" : ""}" style="color:var(--${s.kind === "good" ? "good-ink" : s.kind === "warn" ? "warn-ink" : "muted"})">${s.kind === "good" ? "✓" : "!"} ${esc(s.text)}${s.when ? ` · ${when(s.when)}` : ""}</div>` : `<div class="st muted">Not run yet</div>`;
    const btn = k === "sweep" ? `<button class="btn sm" onclick="go('sweep')">Open sweep →</button>` : `${k === "screen" ? `<input type="number" id="plN" value="500" min="50" step="50" style="width:78px" title="samples">` : ""}<button class="btn sm primary" data-act="pl-run" data-step="${k}" ${r.running ? "disabled" : ""}>Run</button>`;
    return `<div class="step"><div class="n ${s.kind === "good" ? "done" : s.kind === "warn" ? "warn" : ""}">${i + 1}</div><div style="flex:1"><h4>${t}</h4><p>${d}</p>${st}</div><div class="act">${btn}</div></div>`;
  }).join("");
  $("#plStop").disabled = !r.running;
  if (r.label) $("#plTitle").textContent = "Output - " + r.label;
  if (plKey !== r.key) { plKey = r.key; plPos = -1; }
  pollPlConsole();
}
async function pollPlConsole() {
  const r = await apiQ("runs/log", {pipeline: 1, pos: plPos}).catch(() => null); if (!r || !r.text) return;
  if (plPos < 0) $("#plConsole").innerHTML = "";
  appendConsole($("#plConsole"), r.text); plPos = r.pos;
}
ACTIONS["pl-run"] = async b => {
  const step = b.dataset.step, body = {step};
  if (step === "screen") body.n = +($("#plN").value || 500);
  if (step === "design" && PL.old_runs) {
    const m = modal(`<div class="modal-h"><h3>Rebuild the design</h3></div><div class="modal-b"><p class="ink2">The sweep runs folder holds ${PL.old_runs} run folder(s) made with the current design. After a rebuild their sample numbers would point at different parameter values, and they'd be skipped as already done.</p></div><div class="modal-f"><button class="btn" onclick="closeModal()">Cancel</button><button class="btn" id="dzKeep">Rebuild, keep them</button><button class="btn primary" id="dzArch">Archive them, then rebuild</button></div>`, "sm");
    const ans = await new Promise(res => { $("#dzKeep", m).onclick = () => res("keep"); $("#dzArch", m).onclick = () => res("archive"); $("#overlay").addEventListener("mousedown", () => res(null), {once: true}); });
    closeModal(); if (!ans) return; body.archive = ans === "archive";
  }
  if (step === "one" && !await confirmBox("Sweep test run", "This deletes any existing output of sweep sample 0 and runs it at full length. For a quick check, a short run on the Runs page is faster. Continue?", "Run")) return;
  const r = await guard(() => api("pipeline/run", body)); if (r) { plPos = -1; $("#plConsole").innerHTML = ""; toast("Started", "good"); loadPipeline(); }
};
ACTIONS["pl-stop"] = () => guard(() => api("pipeline/stop", {}), "Stopping…");

/* ================= TARGETS & PRIORS ================= */
let TG = null, tgEdit = [], prEdit = {};
async function loadTargets() {
  const r = await api("targets").catch(e => { toast(e.message, "bad"); return null; }); if (!r) return; TG = r;
  tgEdit = r.targets.map(t => t.slice()); prEdit = {}; renderTargets(); renderPriors();
  $("#tgSettings").innerHTML = [["N_SAMPLES", "Samples in the design", "rebuild the design after changing"], ["SEED", "Random seed", "rebuild the design after changing"], ["AVG_ROWS", "Rows averaged for scoring", "mean of the last N diagnostic rows"], ["TIMEOUT_MIN", "Timeout per sweep run (min)", "the run is ended after this"]].map(([k, l, h]) =>
    `<label class="f">${l}<input type="number" data-set="${k}" value="${esc(r.settings[k])}"><span class="muted" style="font-weight:400">${h}</span></label>`).join("") + `<div class="row"><span class="spacer"></span><button class="btn sm primary" data-act="tg-save-settings">Save settings</button></div>`;
}
function renderTargets() {
  const cols = new Set(TG.columns);
  $("#tgTbl").innerHTML = `<tr><th>Arm</th><th>Diagnostic column</th><th>Low</th><th>High</th><th>Label (source)</th><th></th></tr>` + tgEdit.map((t, i) =>
    `<tr><td><select data-i="${i}" data-f="0">${TG.arms.map(a => `<option ${a === t[0] ? "selected" : ""}>${esc(a)}</option>`).join("")}</select></td>
     <td><input type="text" list="tgCols" data-i="${i}" data-f="1" value="${esc(t[1])}" style="width:220px;${TG.columns.length && !cols.has(t[1]) ? "border-color:var(--bad)" : ""}">${TG.columns.length && !cols.has(t[1]) ? '<div class="small no">not in bilirubin_diag.csv</div>' : ""}</td>
     <td><input type="number" step="any" data-i="${i}" data-f="2" value="${t[2]}" style="width:90px"></td><td><input type="number" step="any" data-i="${i}" data-f="3" value="${t[3]}" style="width:90px"></td>
     <td><input type="text" data-i="${i}" data-f="4" value="${esc(t[4])}" style="width:100%;min-width:220px"></td><td><button class="btn sm ghost" data-tgdel="${i}">✕</button></td></tr>`).join("") +
    `<datalist id="tgCols">${TG.columns.map(c => `<option value="${esc(c)}">${esc(pn(c))}</option>`).join("")}</datalist>`;
}
const tgDirty = () => { $("#tgDirty").innerHTML = '<span class="pill warn">unsaved</span>'; };
$("#tgTbl").addEventListener("input", e => { const i = e.target.dataset.i; if (i === undefined) return; const f = +e.target.dataset.f; tgEdit[i][f] = f === 2 || f === 3 ? e.target.value : e.target.value; tgDirty(); });
$("#tgTbl").addEventListener("change", e => { if (e.target.dataset.f === "1") renderTargets(); });
$("#tgTbl").addEventListener("click", e => { const d = e.target.closest("[data-tgdel]"); if (d) { tgEdit.splice(+d.dataset.tgdel, 1); renderTargets(); tgDirty(); } });
ACTIONS["tg-add"] = () => { tgEdit.push([TG.arms[0] || "healthy", "", 0, 1, ""]); renderTargets(); tgDirty(); };
ACTIONS["tg-revert"] = () => { tgEdit = TG.targets.map(t => t.slice()); renderTargets(); $("#tgDirty").innerHTML = ""; };
ACTIONS["tg-save"] = async () => {
  for (const t of tgEdit) if (!t[1] || !isFinite(parseFloat(t[2])) || !isFinite(parseFloat(t[3]))) return toast("Every target needs a column and numeric low/high", "bad");
  const r = await guard(() => api("targets", {targets: tgEdit.map(t => [t[0], t[1], +t[2], +t[3], t[4]])}), "Targets saved (backup: lhs_config.backup.py)"); if (r) { $("#tgDirty").innerHTML = ""; loadTargets(); }
};
ACTIONS["tg-save-settings"] = async () => { const b = {}; $$("[data-set]").forEach(i => b[i.dataset.set] = i.value); await guard(() => api("settings/run", b), "Settings saved"); loadTargets(); };
function renderPriors() {
  $("#prTbl").innerHTML = `<tr><th>Parameter</th><th>File</th><th class="num">Baseline</th><th>Class</th><th>Width</th><th>Influence</th><th>Screen suggests</th><th class="num">max |PRCC|</th><th>Note</th></tr>` + TG.priors.map(p => {
    const cur = p.name in prEdit ? prEdit[p.name] : p.influence;
    const opts = [1, 0.5, 0].map(v => `<option value="${v}" ${cur === v ? "selected" : ""} ${p.protected && v < p.influence ? "disabled" : ""}>${v === 1 ? "1 · full" : v === 0.5 ? "0.5 · narrowed" : "0 · fixed"}</option>`).join("");
    const diff = p.suggested !== null && p.suggested !== undefined && Math.abs(p.suggested - cur) > 1e-9 && !(p.protected && p.suggested < p.influence);
    return `<tr class="${p.name in prEdit ? "sel" : ""}"><td><b>${esc(p.name)}</b></td><td class="small muted">${esc(p.where)}</td><td class="num">${fmt(p.value, 5)}</td><td>${esc(p.cls)}${p.protected ? ' <span class="pill muted" title="measured: cannot be narrowed">protected</span>' : ""}</td>
      <td class="small ink2">${esc(Object.entries(p.width || {}).map(([k, v]) => k + " " + v).join(", "))}</td><td><select data-pr="${esc(p.name)}">${opts}</select></td>
      <td>${p.suggested === null || p.suggested === undefined ? '<span class="muted">–</span>' : `<span class="${diff ? "pill warn" : "ink2"}">${p.suggested}</span>`}</td><td class="num">${p.prcc === null || p.prcc === undefined ? "–" : p.prcc.toFixed(3)}</td><td class="sub" style="white-space:normal;min-width:260px">${esc(p.note)}</td></tr>`;
  }).join("");
  const n = Object.keys(prEdit).length; $("#prDirty").innerHTML = n ? `<span class="pill warn">${n} unsaved</span>` : "";
}
$("#prTbl").addEventListener("change", e => { const n = e.target.dataset.pr; if (!n) return; const p = TG.priors.find(x => x.name === n); const v = +e.target.value; if (v === p.influence) delete prEdit[n]; else prEdit[n] = v; renderPriors(); });
ACTIONS["pr-apply"] = () => { let n = 0; for (const p of TG.priors) { if (p.suggested === null || p.suggested === undefined) continue; if (p.protected && p.suggested < p.influence) continue; if (Math.abs(p.suggested - p.influence) > 1e-9) { prEdit[p.name] = p.suggested; n++; } } renderPriors(); toast(n ? `${n} change(s) from the screen - review, then Save` : (TG.priors.some(p => p.suggested !== null && p.suggested !== undefined) ? "Priors already match the screen" : "Run the influence screen first"), n ? "info" : "warn"); };
ACTIONS["pr-revert"] = () => { prEdit = {}; renderPriors(); };
ACTIONS["pr-save"] = async () => { if (!Object.keys(prEdit).length) return; const r = await guard(() => api("priors", {influence: prEdit})); if (r) { toast(`Saved ${r.saved} influence value(s). Rebuild the design next.`, "good"); loadTargets(); } };

/* ================= RESULTS ================= */
let RS = null, rsTab = "report";
const RS_TABS = [["report", "Report"], ["heat", "Sensitivity"], ["explore", "Explorer"], ["ranges", "Constrained parameters"]];
async function loadResults() {
  const r = await api("results").catch(() => null); if (!r) return; RS = r;
  const s = r.summary || {};
  $("#rsTiles").innerHTML = [["Runs scored", s.n_total ?? "–", ""], ["Usable", s.n_usable ?? "–", "mass ledgers closed"], ["Pass every target", s.n_feasible_all_targets ?? "–", "parameter sets"], ["Analysis run", r.when ? when(r.when) : "–", r.when ? ago(r.when) : "not yet"]].map(([l, v, f]) => `<div class="tile"><div class="lbl">${l}</div><div class="val" style="font-size:${String(v).length > 8 ? 19 : 26}px">${esc(v)}</div><div class="foot">${esc(f)}</div></div>`).join("");
  $("#rsTabs").innerHTML = RS_TABS.map(([k, l]) => `<button data-t="${k}" class="${rsTab === k ? "on" : ""}">${l}</button>`).join("");
  renderResults();
}
$("#rsTabs").onclick = e => { const b = e.target.closest("button"); if (!b) return; rsTab = b.dataset.t; $$("#rsTabs button").forEach(x => x.classList.toggle("on", x === b)); renderResults(); };
function renderResults() {
  const b = $("#rsBody"), r = RS; if (!r) return;
  if (rsTab === "report") { b.innerHTML = r.report ? `<div class="console" style="max-height:calc(100vh - 330px)"></div>` : `<div class="empty"><b>No analysis yet</b>Run it once sweep runs have finished (Pipeline → Analyse, or the button above).</div>`; if (r.report) appendConsole($(".console", b), r.report); return; }
  if (rsTab === "heat") {
    b.innerHTML = `<div class="row small" style="margin-bottom:10px"><label class="switch"><input type="checkbox" id="rsAll"> include diagnostic-only outputs</label><span class="muted">Partial rank correlation; bold = p &lt; 0.05. Blue = output falls as the parameter rises; red = rises.</span></div><div id="rsHeat" style="overflow:auto"></div>`;
    const draw = () => { const all = $("#rsAll").checked; const tk = new Set(Object.keys(r.target_keys)); const outs = [...new Set(r.prcc.map(x => x.output))].filter(o => all || tk.has(o)); const pars = [...new Set(r.prcc.map(x => x.parameter))];
      const M = outs.map(() => pars.map(() => NaN)), P = outs.map(() => pars.map(() => 1)); for (const x of r.prcc) { const i = outs.indexOf(x.output), j = pars.indexOf(x.parameter); if (i >= 0 && j >= 0) { M[i][j] = x.prcc ?? NaN; P[i][j] = x.p ?? 1; } } heatmap($("#rsHeat"), outs, pars, M, P); };
    $("#rsAll").onchange = draw; draw(); return;
  }
  if (rsTab === "explore") {
    b.innerHTML = `<div class="row" style="margin-bottom:10px"><label class="f">Parameter<select id="exX">${r.params.map(p => `<option value="${esc(p)}">${esc(nameText(p))}</option>`).join("")}</select></label><label class="f">Output<select id="exY">${r.outputs.map(o => `<option value="${esc(o)}">${esc(nameText(o))}</option>`).join("")}</select></label><label class="switch" style="margin-top:18px"><input type="checkbox" id="exLog" checked> log x</label><span class="spacer"></span><div class="legend" style="margin-top:18px"><span><i style="background:${css("--s1")};height:9px;width:9px;border-radius:50%"></i>passes every target</span><span><i style="background:${css("--muted")};height:9px;width:9px;border-radius:50%"></i>fails ≥1</span><span><i style="background:${css("--s2")}"></i>baseline</span></div></div><div id="exChart"></div>`;
    const tk = Object.keys(r.target_keys).find(k => r.outputs.includes(k)); if (tk) $("#exY").value = tk;
    const draw = () => { const x = $("#exX").value, y = $("#exY").value; const band = r.target_keys[y];
      scatterChart($("#exChart"), {points: r.rows.filter(p => p.usable).map(p => ({x: p.x[x], y: p.y[y], on: p.hit_all})), xlabel: nameText(x), ylabel: nameText(y), xlog: $("#exLog").checked, band: band ? [band[0], band[1]] : null, baseline: r.baseline[x], height: 420}); };
    ["exX", "exY", "exLog"].forEach(id => $("#" + id).onchange = draw); draw(); return;
  }
  b.innerHTML = r.ranges.length ? `<p class="small ink2" style="margin-top:0">Range of each parameter across the samples that pass every target, against its sampled range. A range that shrinks a lot means the data pin that parameter down; one that doesn't means they don't.</p><table class="tbl"><tr><th>Parameter</th><th class="num">Sampled</th><th class="num">Passing</th><th style="width:38%">Passing range within sampled range (log)</th><th>Verdict</th></tr>` + r.ranges.map(x => {
    const L = v => Math.log(v / x.smin) / Math.log(x.smax / x.smin) * 100; const ok = x.fmin && x.smin > 0;
    return `<tr><td>${nameHtml(x.name)}</td><td class="num">${fmt(x.smin)}–${fmt(x.smax)}</td><td class="num">${x.fmin ? fmt(x.fmin) + "–" + fmt(x.fmax) : "–"}</td><td><div style="position:relative;height:10px;background:var(--surface-2);border-radius:5px;border:1px solid var(--line)">${ok ? `<div style="position:absolute;top:-1px;bottom:-1px;left:${L(x.fmin)}%;width:${Math.max(1, L(x.fmax) - L(x.fmin))}%;background:var(--accent);border-radius:5px"></div>` : ""}</div></td>
      <td>${x.shrink === null || x.shrink === undefined ? '<span class="muted">–</span>' : x.shrink < 0.5 ? '<span class="pill good">constrained</span>' : '<span class="pill muted">not constrained</span>'}</td></tr>`; }).join("") + `</table>` : `<div class="empty"><b>Nothing yet</b>Needs an analysis with at least one passing parameter set.</div>`;
}
ACTIONS["rs-analyse"] = async () => { const r = await guard(() => api("pipeline/run", {step: "analyze"})); if (r) { toast("Analysis started - see Pipeline", "good"); } };
ACTIONS["rs-open-csv"] = () => guard(() => api("tools/open", {what: "results_csv"}));

/* ================= SETTINGS ================= */
async function loadSettings() {
  const [r, h] = await Promise.all([api("settings").catch(() => null), api("health").catch(() => ({rows: []}))]); if (!r) return;
  $("#stSim").value = r.sim_dir; $("#stPy").value = r.python; $("#stHome").value = r.runs_home; $("#stPyRes").textContent = r.py_check;
  for (const k of ["PROJECT_DIR", "CC3D_FILE", "RUNSCRIPT", "RUNS_ROOT"]) $("#st" + k).value = r.paths[k] || "";
  $("#stSteps").value = r.steps || ""; $("#stStepsInfo").innerHTML = `<b>${esc(r.xml)}</b> currently runs <b>${r.steps ? r.steps.toLocaleString() : "?"}</b> MCS = ${r.steps ? fmt(r.steps / 60) : "?"} simulated minutes.`;
  $("#stHealth").innerHTML = h.rows.map(x => `<div><span class="${x.kind === "good" ? "ok" : x.kind === "bad" ? "no" : ""}" style="${x.kind === "warn" ? "color:var(--warn-ink)" : ""};font-weight:700">${x.kind === "good" ? "✓" : x.kind === "bad" ? "✕" : "!"}</span><b style="white-space:nowrap">${esc(x.name)}</b><span class="d" title="${esc(x.detail)}">${esc(x.detail)}</span></div>`).join("");
  loadDrive();
  $("#stAbout").innerHTML = ST ? `Bilirubin Studio ${esc(ST.app.version)}${ST.app.external ? " · running Studio\\studio.py from your folder" : ""} · settings in <span class="code">${esc(r.settings_dir)}</span>` : "";
}
ACTIONS["st-recheck"] = () => loadSettings();

/* ---------- Google Drive auto-save ---------- */
let DRV = null;
async function loadDrive() {
  const r = await api("drive").catch(() => null); if (!r) return; DRV = r; r._t = Date.now(); const d = r.settings;
  const info = $("#drInfo"); if (!info) return;
  const last = r.last_ok ? `Last saved ${ago(r.last_ok[0])}: ${esc(r.last_ok[1])}.` : "";
  const err = r.last_error ? ` <span class="no">${esc(r.last_error)}</span>` : "";
  const work = r.working ? ` <span class="pill run">saving ${esc(r.working)}${r.queued ? ` · ${r.queued} queued` : ""}</span>` : "";
  if (!r.ready) info.innerHTML = `Saves each run's results and simulation files to a Google Drive folder while it runs and when it finishes. <b>Not set up yet.</b>${err}`;
  else info.innerHTML = `${d.enabled ? '<span class="ok">✓ On</span>' : '<span class="muted">Paused</span>'} · saving to <span class="code">${esc(r.describe)}</span>, every ${d.enabled ? esc(d.interval_min) + " min while a run is going and when it ends" : "time you press Save now"}. ${last}${err}${work}`;
  $("#drHint").textContent = r.ready ? (d.mode === "google" ? "direct upload" : "Drive for desktop") : "";
  $("#drSetBtn").textContent = r.ready ? "Settings…" : "Set up…"; $("#drSyncBtn").disabled = !r.ready; $("#drOpenBtn").disabled = !r.ready;
}
ACTIONS["drive-sync"] = async () => { await guard(() => api("drive/sync", {}), "Saving the latest run to Google Drive…"); loadDrive(); setTimeout(loadDrive, 4000); };
ACTIONS["drive-open"] = () => guard(() => api("drive/open", {}));
ACTIONS["drive-settings"] = async () => {
  const r = await api("drive?detect=1"); DRV = r; const d = r.settings;
  let mode = d.mode === "google" ? "google" : "folder";
  const m = modal(`<div class="modal-h"><h3>Google Drive auto-save</h3></div><div class="modal-b grid" style="gap:12px;max-height:72vh;overflow:auto">
    <div class="seg" id="drMode"><button data-m="folder">Google Drive for desktop (recommended)</button><button data-m="google">Google account (direct upload)</button></div>
    <div id="drFolder" class="grid" style="gap:8px"><div class="small ink2" style="line-height:1.6">Pick a folder inside your Google Drive. Studio copies the files there and the Google Drive app uploads them, so nothing needs signing in and saving keeps working offline. Needs <b>Google Drive for desktop</b> (drive.google.com/download) signed in on this computer.</div>
      ${r.detected.length ? `<div class="row small">Found on this computer: ${r.detected.map(p => `<button class="btn sm ghost" data-drpick="${esc(p)}">${esc(p)}</button>`).join("")}</div>` : '<div class="small" style="color:var(--warn-ink)">Google Drive for desktop wasn\'t found (no “My Drive” folder). Install it, or use “Google account”.</div>'}
      <label class="f">Folder<div class="row" style="gap:6px;flex-wrap:nowrap"><input type="text" id="drPath" style="flex:1" value="${esc(d.folder || "")}" placeholder="e.g. G:\\My Drive\\Bilirubin Studio"><button class="btn sm" id="drBrowse">Browse…</button></div></label></div>
    <div id="drGoogle" class="grid" style="gap:8px"><div class="small ink2" style="line-height:1.6">Studio uploads straight to Google Drive using your own Google Cloud OAuth client. It can only see the files it creates.<br>
      Once: <a href="https://console.cloud.google.com/apis/library/drive.googleapis.com" target="_blank">enable the Google Drive API</a> → <a href="https://console.cloud.google.com/auth/clients" target="_blank">create an OAuth client</a> of type <b>Desktop app</b> → download its JSON and paste it below. On the OAuth consent screen, set the app to <b>In production</b>, otherwise Google signs you out every 7 days.</div>
      <label class="f">OAuth client JSON (or fill in ID and secret)<textarea id="drJson" rows="2" placeholder='{"installed":{"client_id":"…","client_secret":"…"}}'></textarea></label>
      <div class="row" style="gap:8px"><label class="f" style="flex:1">Client ID<input type="text" id="drCid" value="${esc(d.client_id || "")}"></label><label class="f" style="flex:1">Client secret<input type="text" id="drSec" autocomplete="off" placeholder="${d.has_secret ? "saved (paste to change)" : ""}"></label></div>
      <label class="f">Folder in My Drive<input type="text" id="drRoot" value="${esc(d.root_name || "Bilirubin Studio")}"></label>
      <div class="row small">${d.connected ? `<span class="ok">✓ Signed in${d.email ? " as " + esc(d.email) : ""}</span><button class="btn sm ghost" id="drDisc">Disconnect</button>` : '<span class="muted">Not signed in.</span>'}<button class="btn sm ${d.connected ? "" : "primary"}" id="drConn">${d.connected ? "Sign in again" : "Sign in with Google…"}</button></div></div>
    <div class="grid" style="gap:6px;border-top:1px solid var(--line);padding-top:10px">
      <label class="switch"><input type="checkbox" id="drOn" ${d.enabled ? "checked" : ""}> Save automatically</label>
      <div class="row small">While a run is going, update its files every <input type="number" id="drInt" min="1" max="240" value="${esc(d.interval_min || 10)}" style="width:70px"> min. Every run is saved again when it ends.</div>
      <label class="switch small"><input type="checkbox" id="drModel" ${d.model ? "checked" : ""}> Also keep a copy of the current model files (Simulation folder: code, XML, pDict, SBML) in “_Current model”</label>
      <label class="switch small"><input type="checkbox" id="drSnaps" ${d.snapshots ? "checked" : ""}> Include lobule snapshots (about 25 MB per long run)</label>
      <label class="switch small"><input type="checkbox" id="drInputs" ${d.inputs ? "checked" : ""}> Include the large network/geometry input files (about 15 MB per run)</label>
      <div class="small muted">Each run goes in its own folder named with its date, time and name (e.g. <span class="code">2026-11-02 12-07 Gilbert\'s Steady State 2</span>) with its diagnostics, per-cell files, log, run settings and the exact model files it ran with. Only changed files are copied. Runs from before you turn this on aren't copied unless you press “Save all existing runs”.</div></div>
    <div class="small" id="drTest"></div></div>
    <div class="modal-f"><button class="btn ghost" id="drAll" style="margin-right:auto">Save all existing runs</button><button class="btn" onclick="closeModal()">Cancel</button><button class="btn" id="drTestBtn">Test</button><button class="btn primary" id="drSave">Save</button></div>`);
  const show = () => { $("#drFolder", m).style.display = mode === "folder" ? "" : "none"; $("#drGoogle", m).style.display = mode === "google" ? "" : "none"; $$("#drMode button", m).forEach(x => x.classList.toggle("on", x.dataset.m === mode)); };
  $("#drMode", m).onclick = e => { const x = e.target.closest("button"); if (x) { mode = x.dataset.m; show(); } }; show();
  m.addEventListener("click", e => { const b = e.target.closest("[data-drpick]"); if (b) $("#drPath", m).value = b.dataset.drpick.replace(/\\?$/, "\\") + "Bilirubin Studio"; });
  $("#drBrowse", m).onclick = async () => { const x = await guard(() => api("drive/browse", {start: $("#drPath", m).value})); if (x && x.path) $("#drPath", m).value = x.path; };
  const body = () => ({mode, folder: $("#drPath", m).value, client_json: $("#drJson", m).value.trim(), client_id: $("#drCid", m).value, client_secret: $("#drSec", m).value,
    root_name: $("#drRoot", m).value, enabled: $("#drOn", m).checked, interval_min: $("#drInt", m).value, model: $("#drModel", m).checked, snapshots: $("#drSnaps", m).checked, inputs: $("#drInputs", m).checked});
  const save = async () => { DRV = await api("drive/settings", body()); return DRV; };
  const say = (h) => { $("#drTest", m).innerHTML = h; };
  $("#drTestBtn", m).onclick = async () => { say("Testing…"); try { await save(); const x = await api("drive/test", {}); say(`<span class="ok">✓ ${esc(x.text)}</span>`); } catch (e) { say(`<span class="no">${esc(e.message)}</span>`); } };
  $("#drSave", m).onclick = async () => { try { const x = await save(); if (!x.ready) { say(`<span class="no">${mode === "google" ? "Sign in with Google first." : "Choose a folder first."}</span>`); return; } closeModal(); toast("Google Drive settings saved", "good"); loadDrive(); } catch (e) { say(`<span class="no">${esc(e.message)}</span>`); } };
  $("#drAll", m).onclick = async () => { try { const x = await save(); if (!x.ready) { say('<span class="no">Finish setting up first.</span>'); return; } const q = await api("drive/sync", {all: true}); closeModal(); toast(`Saving ${q.queued} run(s) to Google Drive…`, "info"); loadDrive(); } catch (e) { say(`<span class="no">${esc(e.message)}</span>`); } };
  $("#drConn", m).onclick = async () => { try { await save(); await api("drive/connect", {}); say("A Google sign-in page opened in your browser. Allow access, then come back here."); const t0 = Date.now();
    const poll = setInterval(async () => { const x = await api("drive").catch(() => null); if (x && x.settings.connected && x.ready) { clearInterval(poll); DRV = x; closeModal(); toast("Google Drive connected", "good"); ACTIONS["drive-settings"](); } if (Date.now() - t0 > 600000) clearInterval(poll); }, 2000); } catch (e) { say(`<span class="no">${esc(e.message)}</span>`); } };
  const dc = $("#drDisc", m); if (dc) dc.onclick = async () => { DRV = await guard(() => api("drive/disconnect", {}), "Disconnected"); closeModal(); loadDrive(); };
};
ACTIONS["st-detect"] = async () => { const r = await guard(() => api("settings/detect_python", {})); if (r && r.python) { $("#stPy").value = r.python; toast("Found CompuCell3D's Python", "good"); } else if (r) toast("Not found automatically - paste the path to python.exe in CompuCell3D\\miniforge3\\envs\\cc3d_env", "warn"); };
ACTIONS["st-test"] = async () => { $("#stPyRes").textContent = "Testing…"; const r = await guard(() => api("settings/test_python", {})); if (r) { $("#stPyRes").innerHTML = `<span class="${r.ok ? "ok" : "no"}">${esc(r.result)}</span>`; } };
ACTIONS["st-save-app"] = async () => { await guard(() => api("settings/app", {sim_dir: $("#stSim").value, python: $("#stPy").value, runs_home: $("#stHome").value}), "Saved"); loadSettings(); pollState(); };
ACTIONS["st-save-paths"] = async () => { const b = {}; for (const k of ["PROJECT_DIR", "CC3D_FILE", "RUNSCRIPT", "RUNS_ROOT"]) b[k] = $("#st" + k).value; await guard(() => api("settings/paths", b), "Saved to lhs_config.py"); loadSettings(); };
ACTIONS["st-save-steps"] = async () => { if (await confirmBox("Change project run length?", `Set <Steps> in the project's CC3D XML to ${(+$("#stSteps").value).toLocaleString()} MCS? A backup is kept. Sweep runs started after this use the new length.`, "Save")) { await guard(() => api("settings/steps", {steps: +$("#stSteps").value}), "Saved"); loadSettings(); } };
ACTIONS["st-disk"] = async () => { $("#stDisk").textContent = "Measuring…"; const r = await guard(() => api("tools/disk")); if (r) $("#stDisk").innerHTML = ["runs", "sweep"].map(k => `${k === "runs" ? "Regular runs" : "Sweep runs"}: <b>${(r[k].bytes / 1e9).toFixed(2)} GB</b>` + (r[k].free ? ` · ${(r[k].free / 1e9).toFixed(0)} GB free` : "")).join("<br>"); };
ACTIONS["st-clean"] = async () => { const d = await guard(() => api("tools/clean", {dry: true})); if (!d) return; if (!d.work && !d.failed) return toast("Nothing to clean", "info");
  const m = modal(`<div class="modal-h"><h3>Clean up</h3></div><div class="modal-b"><p class="ink2">${d.work} leftover work folder(s) from interrupted sweep runs${d.failed ? ` and ${d.failed} failed-run folder(s)` : ""}. Finished results are not touched.</p>${d.failed ? `<label class="switch"><input type="checkbox" id="clF"> also delete failed-run folders</label>` : ""}</div><div class="modal-f"><button class="btn" onclick="closeModal()">Cancel</button><button class="btn danger" id="clGo">Delete</button></div>`, "sm");
  $("#clGo", m).onclick = async () => { const f = $("#clF", m); closeModal(); const r = await guard(() => api("tools/clean", {failed: f ? f.checked : false})); if (r) toast(`Removed ${r.removed} folder(s)`, "good"); pollState(); }; };
ACTIONS["st-archive"] = async () => { if (await confirmBox("Archive sweep results?", "Move every sweep run folder into a new _archive_<date> folder (with a copy of the design)?", "Archive")) { const r = await guard(() => api("tools/archive", {})); if (r) toast(`Archived ${r.archived} folder(s)`, "good"); } };
let PROCS = [];
ACTIONS["st-procs"] = async () => { $("#stProcs").innerHTML = '<tr><td class="muted">Searching…</td></tr>'; const r = await guard(() => api("tools/processes")); if (!r) return; PROCS = r.processes;
  $("#stProcs").innerHTML = PROCS.length ? `<tr><th style="width:30px"></th><th>PID</th><th>Name</th><th>Started</th><th>Owner</th><th>Command line</th></tr>` + PROCS.map(p => `<tr><td><input type="checkbox" class="chk" data-pid="${p.pid}"></td><td>${p.pid}</td><td>${esc(p.name)}</td><td>${esc(p.started || "")}</td><td>${p.mine ? '<span class="pill run">this app</span>' : (p.cmd.includes("_work_") ? '<span class="pill warn">sweep copy</span>' : "")}</td><td class="small code" style="white-space:normal;max-width:700px">${esc(p.cmd)}</td></tr>`).join("") : '<tr><td><div class="empty"><b>None found</b>No CompuCell3D processes are running.</div></td></tr>';
  $("#stKill").disabled = true; };
$("#stProcs").addEventListener("change", () => { $("#stKill").disabled = !$$("#stProcs [data-pid]:checked").length; });
ACTIONS["st-kill"] = async () => { const pids = $$("#stProcs [data-pid]:checked").map(i => +i.dataset.pid); if (await confirmBox("Kill processes?", `Kill ${pids.length} process(es) and everything they started?`, "Kill", true)) { await guard(() => api("tools/kill", {pids}), "Killed"); setTimeout(ACTIONS["st-procs"], 1500); } };
ACTIONS["quit"] = async () => {
  const busy = ST && ST.busy;
  const m = modal(`<div class="modal-h"><h3>Quit Studio</h3></div><div class="modal-b"><p class="ink2">${busy ? "Runs are going. Leave them running (they keep going without Studio; queued sweep runs won't start) or stop everything?" : "Close Studio?"}</p></div><div class="modal-f"><button class="btn" onclick="closeModal()">Cancel</button>${busy ? '<button class="btn danger" id="qStop">Stop everything and quit</button>' : ""}<button class="btn primary" id="qGo">${busy ? "Leave runs going and quit" : "Quit"}</button></div>`, "sm");
  const q = async stop => { closeModal(); await api("quit", {stop_runs: stop}).catch(() => {}); setTimeout(() => window.close(), 300); };
  $("#qGo", m).onclick = () => q(false); const s = $("#qStop", m); if (s) s.onclick = () => q(true);
};

/* ---------- loaders & polling ---------- */
/* ================= SWEEP PLAN ================= */
let PN = null, pnOpen = {}, pnTimer = null;
const PN_PHASES = [
  ["p0", "Phase 0 · Before any run", "Decisions, design, smoke test, pre-registration"],
  ["p1", "Phase 1 · Pilot", "12 samples run long to measure how accurate shorter runs are"],
  ["p2", "Phase 2 · Seed replicates", "Baseline runs with 5 different CPM seeds: the geometry noise floor"],
  ["p3", "Phase 3 · Main sweep", "Batch 1 (60 per arm), stop-rule check, batch 2 only if needed"],
  ["p4", "Phase 4 · Analysis", "PRCC with intervals, dummy threshold and FDR; uncertainty; spatial claim"],
  ["p5", "Phase 5 · Validation and package", "Haemolysis and CN-II on the current code; reproducibility zip"]];
const PN_BTN = {decide: "Go to decisions", design: "Build design", smoke: "Run smoke test", prereg: "Pre-register",
  start_pilot: "Start pilot", analyze_pilot: "Analyse pilot", apply_steps: "Apply decision", start_b1: "Start batch 1",
  check_stop: "Check stop rule", start_b2: "Start batch 2", start_reps: "Start replicates", analyze_all: "Run final analysis",
  validation: "Start validation runs", package: "Build package", wait_pilot: "Watch runs", wait_b1: "Watch runs",
  wait_b2: "Watch runs", wait_reps: "Watch runs"};
async function loadPlan(quiet) {
  const r = await api("plan").catch(e => { if (!quiet) toast(e.message, "bad"); return null; });
  if (!r) return; PN = r;
  if (!r.ok) { $("#pnNext").innerHTML = `<div><div class="eyebrow">Sweep plan</div><h2>${esc(r.why)}</h2></div>`; return; }
  renderPlan(quiet);
  clearInterval(pnTimer); pnTimer = setInterval(() => { if (page === "plan" && !document.hidden) loadPlan(true); else clearInterval(pnTimer); }, 6000);
}
function pnPill(kind, text) { return `<span class="pill ${kind}">${esc(text)}</span>`; }
function pnPct(v, d = 2) { return v === null || v === undefined ? "–" : fmt(v, 3) + "%"; }
function pnGroupBar(g) {
  if (!g || !g.total) return '<span class="muted small">no runs in this group</span>';
  const c = g.counts || {}, bits = [];
  if (g.running) bits.push(`${g.running} running`); if (g.queued) bits.push(`${g.queued} queued`);
  if (g.failed) bits.push(`<span class="no">${g.failed} failed/stopped</span>`); if (g.stale) bits.push(`<span class="no">${g.stale} need rerun (old length/seed)</span>`);
  return `<div class="row" style="gap:12px;flex-wrap:nowrap"><div class="bar good" style="flex:1;min-width:120px"><i style="width:${100 * g.done / g.total}%"></i></div><b class="small">${g.done}/${g.total}</b></div><div class="small muted" style="margin-top:4px">${bits.join(" · ") || (g.complete ? "all finished" : "not started")}</div>`;
}
function phaseState(id) {
  const r = PN, p0 = r.phase0 || {}, g = r.groups || {}, a = r.analysis || {}, st = r.state || {};
  const pa = a.pilot || {};
  if (id === "p0") return p0.prereg ? (p0.deviations && p0.deviations.length ? ["warn", "deviations"] : ["good", "done"]) : ["run", "to do"];
  if (id === "p1") return st.pilot_applied ? ["good", "done"] : pa.decision === "fix" ? ["bad", "failed"] : (g.pilot && (g.pilot.running || g.pilot.queued)) ? ["run", "running"] : (g.pilot && g.pilot.complete) ? ["warn", "decide"] : ["muted", "waiting"];
  if (id === "p2") return g.replicates && g.replicates.complete ? ["good", "done"] : (g.replicates && (g.replicates.running || g.replicates.queued)) ? ["run", "running"] : ["muted", "waiting"];
  if (id === "p3") { const sc = st.stop_checked; const b1 = g.batch1 || {}, b2 = g.batch2 || {};
    if (sc && sc.met) return ["good", "stopped after batch 1"]; if (b2.complete) return ["good", "both batches done"];
    if (b1.running || b1.queued || b2.running || b2.queued) return ["run", "running"]; return ["muted", "waiting"]; }
  if (id === "p4") return ["validation", "package", "done"].includes(r.next[0]) ? ["good", "done"] : r.pipe_key === "analyze" ? ["run", "running"] : ["muted", "waiting"];
  if (id === "p5") return (st.packages || []).length ? ["good", "packaged"] : (st.validation && st.validation.started) ? ["run", "validation started"] : ["muted", "waiting"];
}
function renderPlan(quiet) {
  const r = PN, [nk, nt, nx] = r.next, p0 = r.phase0 || {}, g = r.groups || {}, a = r.analysis || {}, st = r.state || {};
  const btn = PN_BTN[nk] ? `<button class="btn primary" data-act="pn-next" ${r.busy_pipeline && !nk.startsWith("wait") ? "disabled title='a pipeline step is running'" : ""}>${esc(PN_BTN[nk])} →</button>` : "";
  $("#pnNext").innerHTML = `<div style="flex:1"><div class="eyebrow">Sweep plan · next</div><h2>${esc(nt)}</h2><p>${esc(nx)}</p>${r.busy_pipeline ? `<p class="small" style="margin-top:6px"><span class="pill run">${esc(r.pipe_key || "pipeline")} running</span> <a href="#" onclick="go('pipeline');return false">see output</a></p>` : ""}</div>${btn}`;
  const pa = a.pilot || {}, sr = a.stop_rule || {}, un = a.uncertainty || {};
  const tot = Object.values(g).reduce((s, x) => s + (x.total || 0), 0), done = Object.values(g).reduce((s, x) => s + (x.done || 0), 0);
  $("#pnTiles").innerHTML = [
    ["Runs finished", tot ? `${done}/${tot}` : "–", tot ? `<div class="bar good" style="margin-top:6px"><i style="width:${100 * done / tot}%"></i></div>` : "build the design first"],
    ["Pilot error (worst)", pa.max_err_pct === undefined || pa.max_err_pct === null ? "–" : fmt(pa.max_err_pct, 3) + "%", pa.score ? `score: ${esc(pa.score)}` : "after the pilot"],
    ["Main run length", (r.settings.STEPS || 0).toLocaleString() + " MCS", st.pilot_applied ? "set by the pilot" : "until the pilot decides"],
    ["Stop rule", st.stop_checked ? (st.stop_checked.met ? "met" : "not met") : "–", st.stop_checked ? (st.stop_checked.met ? "60 per arm is enough" : `${st.stop_checked.n_failures} failing checks → batch 2`) : "after batch 1"],
    ["Pass every target", un.pass_rate === undefined || un.pass_rate === null ? "–" : Math.round(100 * un.pass_rate) + "%", un.n_both_valid ? `${un.n_pass_all} of ${un.n_both_valid} samples` : ""]]
    .map(([l, v, f]) => `<div class="tile"><div class="lbl">${l}</div><div class="val">${v}</div><div class="foot">${f}</div></div>`).join("");
  const focused = document.activeElement && $("#pnPhases").contains(document.activeElement) && /INPUT|SELECT|TEXTAREA/.test(document.activeElement.tagName);
  if (!(quiet && focused)) {
    $("#pnPhases").innerHTML = PN_PHASES.map(([id, t, d], i) => {
      const [k, l] = phaseState(id); const open = pnOpen[id] ?? (k !== "good" && k !== "muted") ?? false;
      return `<div class="step" style="flex-direction:column;align-items:stretch;gap:0"><div class="row" style="cursor:pointer;flex-wrap:nowrap" data-act="pn-toggle" data-id="${id}"><div class="n ${k === "good" ? "done" : k === "warn" || k === "bad" ? "warn" : ""}">${i}</div><div style="flex:1"><h4>${t}</h4><p>${d}</p></div>${pnPill(k, l)}<span class="muted" style="width:16px;text-align:center">${open ? "▾" : "▸"}</span></div>${open ? `<div style="margin:12px 0 2px 40px">${PN_BODY[id]()}</div>` : ""}</div>`;
    }).join("");
  }
  // pre-registration panel
  const pr = st.prereg;
  const dev = p0.deviations || [];
  $("#pnPrereg").innerHTML = pr ? `<div class="small">Frozen <b>${esc(pr.date.replace("T", " "))}</b> (Studio ${esc(pr.app_version || "")})</div>
     <div class="small muted" style="margin-top:4px">${Object.keys(pr.settings || {}).length} settings · ${Object.keys(pr.hashes || {}).length} file checksums</div>
     ${(st.amendments || []).map(x => `<div class="small" style="margin-top:6px"><span class="pill good">amendment</span> ${esc(x.key)}${x.kind === "file" ? " changed" : ` ${esc(String(x.from))} → ${esc(String(x.to))}`}: ${esc(x.reason)}</div>`).join("")}
     ${dev.length ? `<div style="margin-top:10px"><span class="pill bad">${dev.length} deviation${dev.length > 1 ? "s" : ""}</span><div class="small" style="margin-top:6px">${dev.map(d => `<div>• <b>${esc(d.what)}</b> ${d.kind === "file" ? `changed since pre-registration <button class="btn sm" data-act="pn-amend" data-what="${esc(d.what)}">Record as amendment…</button>` : `was ${esc(JSON.stringify(d.was))}, now ${esc(JSON.stringify(d.now))}`}</div>`).join("")}</div><div class="small muted" style="margin-top:6px">Report these in the paper, or undo them.</div></div>` : `<div style="margin-top:10px"><span class="pill good">no deviations</span></div>`}
     <div style="margin-top:10px"><button class="btn sm ghost" data-act="pn-unreg">Remove pre-registration…</button></div>`
    : `<div class="small muted">Not yet. Pre-registering freezes ${Object.keys(r.settings || {}).length} settings and the checksum of every model and script file with today's date, so any later change shows here as a deviation.</div>`;
  $("#pnLog").innerHTML = (r.log || []).slice().reverse().map(x => `<div class="feed-item"><div class="small">${esc(x.msg)}</div><span class="when" title="${when(x.t)}">${ago(x.t)}</span></div>`).join("") || `<div class="empty small muted" style="padding:10px 18px">Nothing yet.</div>`;
  if (document.activeElement !== $("#pnWorkers")) $("#pnWorkers").value = r.workers;
  $("#pnCores").textContent = `${r.cores} cores`;
}
function pnCheck(ok, text, sub) { return `<div class="row" style="gap:8px;align-items:baseline;flex-wrap:nowrap;margin:3px 0"><span class="${ok ? "ok" : "no"}" style="width:14px">${ok ? "✓" : "✕"}</span><div><div class="small">${text}</div>${sub ? `<div class="small muted">${sub}</div>` : ""}</div></div>`; }
const PN_BODY = {
  p0() {
    const r = PN, p0 = r.phase0, d = (r.state.decisions || {}), sm = p0.smoke || {}, dp = p0.design_plan || {};
    const fu = d.fu_albumin, fuNow = r.pdict.FuAlbumin;
    let h = `<div class="small" style="font-weight:650;margin-bottom:4px">1. Your decisions</div>
      <div class="row" style="gap:16px;align-items:flex-end">
        <label class="f">Atazanavir in paper 1?<select id="pnAta"><option value="">choose…</option><option value="no" ${d.atazanavir === "no" ? "selected" : ""}>No</option><option value="yes" ${d.atazanavir === "yes" ? "selected" : ""}>Yes</option></select></label>
        ${d.atazanavir === "yes" ? `<label class="switch small"><input type="checkbox" id="pnCeil" ${d.ceiling_done ? "checked" : ""}> Ceiling test done and uptake split OK</label>` : ""}
        <label class="f">FuAlbumin<select id="pnFu"><option value="">choose…</option>${["0.0011", "0.0015"].map(v => `<option ${fu !== undefined && fu !== null && Math.abs(fu - v) < 1e-12 ? "selected" : ""}>${v}</option>`).join("")}${fu && ![0.0011, 0.0015].some(v => Math.abs(v - fu) < 1e-12) ? `<option selected>${fu}</option>` : ""}</select></label>
        <label class="f" style="flex:1;min-width:200px">Source for the FuAlbumin value<input type="text" id="pnFuSrc" value="${esc(d.fu_source || "")}" placeholder="e.g. Weisiger 2001, Table 2"></label>
        <button class="btn sm primary" data-act="pn-decide">Save decisions</button></div>
      ${d.atazanavir === "yes" && !d.ceiling_done ? `<div class="small no" style="margin-top:6px">Run the atazanavir ceiling test (single-cell, about an hour) before freezing the design: if complete OATP blocking cannot reach ~9×, the uptake split must change first.</div>` : ""}
      <div class="small ${p0.fu_matches_pdict ? "muted" : "no"}" style="margin-top:6px">pDictBilirubin.csv has FuAlbumin = ${fuNow ?? "–"}${fu && !p0.fu_matches_pdict ? ` · differs from your decision <button class="btn sm" data-act="pn-setfu">Set ${fu} in pDict and priors</button>` : ""}</div>
      <div class="small muted" style="margin-top:2px">HemolysisEnabled in the project = ${r.pdict.HemolysisEnabled ?? "–"}${p0.hemolysis_off ? "" : ' <span class="no">(should be 0: direct CC3D Player runs would simulate haemolysis)</span>'} · BLUFreeSteadyState = ${r.pdict.BLUFreeSteadyState ?? "–"}</div>`;
    h += `<div class="small" style="font-weight:650;margin:14px 0 4px">2. Nested design</div>`;
    if (p0.design_built) h += pnCheck(!p0.design_stale, `${(r.ids.batch1.length + r.ids.batch2.length + r.ids.pilot.length)} samples in ${dp.n_batches} batches of ${dp.n_per_batch} · pilot ${r.ids.pilot.join(", ")} · replicates ${r.ids.replicates.join(", ")}`, `worst rank correlation between inputs ${fmt(dp.worst_input_rank_corr, 2)} · built ${when(p0.design_when)}${p0.design_stale ? " · <b>out of date</b>: settings or priors changed after it was built" : ""}`);
    else h += pnCheck(false, p0.design_legacy ? "The current design is the old single-batch one" : "Not built yet");
    h += `<div class="row" style="margin-top:6px"><button class="btn sm" data-act="pn-act" data-a="design">${p0.design_built ? "Rebuild" : "Build"} design</button></div>`;
    h += `<div class="small" style="font-weight:650;margin:14px 0 4px">3. Smoke test <span class="muted" style="font-weight:400">· sample ${sm.rid ?? 0} for ${(r.state.smoke || {}).steps || 1200} MCS in both arms, about an hour</span></div>`;
    if (sm.ran) h += `<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:4px 24px">` + Object.entries(sm.arms || {}).map(([arm, x]) => `<div><div class="small" style="margin:4px 0"><b>${esc(arm)}</b> ${x.state === "running" ? pnPill("run", "running") : x.state === "waiting" ? pnPill("muted", "waiting") : x.ok ? pnPill("good", "passed") : pnPill("bad", "not passed")}</div>` + x.checks.map(c => (x.state === "running" || x.state === "waiting") ? `<div class="small muted" style="margin:3px 0 3px 22px">${esc(c.name)}${c.text ? " · " + esc(c.text) : ""}</div>` : pnCheck(c.ok, esc(c.name) + (c.text ? ` <span class="muted">· ${esc(c.text)}</span>` : ""))).join("") + `</div>`).join("") + `</div>`;
    else h += `<div class="small muted">Not run yet. It runs the real chain (copy, patch, warm start, seed, CC3D, outputs) so a mistake costs an hour, not weeks.</div>`;
    h += `<div class="row" style="margin-top:6px"><button class="btn sm" data-act="pn-act" data-a="smoke" ${p0.design_built ? "" : "disabled"}>${sm.ran ? "Run again" : "Run smoke test"}</button></div>`;
    h += `<div class="small" style="font-weight:650;margin:14px 0 4px">4. Pre-register</div>` + (p0.prereg ? pnCheck(true, "Settings frozen " + esc(r.state.prereg.date.replace("T", " "))) : `<div class="row"><button class="btn sm primary" data-act="pn-act" data-a="prereg" ${p0.decisions_done && p0.design_built ? "" : "disabled"}>Pre-register settings</button><span class="small muted">needs the decisions and the design${sm.ok ? "" : "; the smoke test should pass first"}</span></div>`);
    return h;
  },
  p1() {
    const r = PN, g = r.groups.pilot, pa = (r.analysis || {}).pilot || {}, st = r.state;
    let h = pnGroupBar(g) + `<div class="row" style="margin-top:8px"><button class="btn sm primary" data-act="pn-act" data-a="start_pilot" ${r.phase0.prereg && g && !g.complete ? "" : "disabled"}>Start pilot + replicates</button><button class="btn sm" data-act="pn-act" data-a="analyze_pilot" ${g && g.done ? "" : "disabled"}>Analyse pilot</button><span class="small muted">${(r.settings.PILOT_STEPS || {}).healthy?.toLocaleString?.() || ""} MCS healthy, ${(r.settings.PILOT_STEPS || {}).gilbert?.toLocaleString?.() || ""} MCS Gilbert's</span></div>`;
    if (pa.per_arm && Object.keys(pa.per_arm).length) {
      h += `<div class="tbl-wrap" style="margin-top:10px"><table class="tbl" style=""><tr><th>Arm</th><th>Finished</th><th class="num">Largest error, projected</th><th class="num">Largest error, last window</th><th class="num">Chosen score at ${(r.settings.PILOT_LONGER_STEPS || 15000).toLocaleString()} MCS</th><th class="num">Long run still moving</th></tr>` +
        Object.entries(pa.per_arm).map(([arm, x]) => `<tr><td>${esc(arm)}</td><td>${x.done.length}/${x.ids.length}</td><td class="num">${pnPct(x.max_err_proj_pct)}</td><td class="num">${pnPct(x.max_err_last_pct)}</td><td class="num">${pnPct(x.max_err_longer_pct)}</td><td class="num">${pnPct(x.max_long_run_drift_pct)}</td></tr>`).join("") + `</table></div>`;
      h += `<div class="small" style="margin-top:8px">Score: <b>${esc(pa.score || "–")}</b> <span class="muted">(${esc(pa.score_why || "")})</span></div>`;
      const dk = {accept: "good", longer: "warn", fix: "bad", pending: "muted"}[pa.decision] || "muted";
      h += `<div class="small" style="margin-top:6px">${pnPill(dk, "decision")} ${esc(pa.decision_text || "")}</div>`;
      if (st.pilot_applied) h += pnCheck(true, `Applied: main runs at ${st.pilot_applied.steps.toLocaleString()} MCS, score '${esc(st.pilot_applied.score)}'`, st.pilot_applied.limit_note ? esc(st.pilot_applied.limit_note) : "");
      else if (pa.final && pa.decision === "accept") h += `<div class="row" style="margin-top:8px"><button class="btn sm primary" data-act="pn-apply" data-c="accept">Accept: main sweep at ${(r.settings.STEPS || 0).toLocaleString()} MCS</button></div>`;
      else if (pa.final && pa.decision === "longer") h += `<div class="row" style="margin-top:8px"><button class="btn sm primary" data-act="pn-apply" data-c="longer">Run the main sweep at ${(r.settings.PILOT_LONGER_STEPS || 15000).toLocaleString()} MCS</button><button class="btn sm" data-act="pn-apply" data-c="keep">Keep ${(r.settings.STEPS || 0).toLocaleString()}, report the error as a limit</button></div>`;
      else if (pa.decision === "fix") h += `<div class="small no" style="margin-top:6px">Do not start the main sweep. The warm start misses for: ${(pa.missed || []).map(m => esc(m.arm + " " + m.run_id)).join(", ")}. Send the pilot report (cc3d_lhs_pilot.csv) to Claude.</div>`;
    } else h += `<div class="small muted" style="margin-top:8px">The pilot report appears here after "Analyse pilot". Rule (pre-registered): largest error under ${r.settings.PILOT_ACCEPT_PCT}% → ${(r.settings.STEPS || 0).toLocaleString()} MCS; ${r.settings.PILOT_ACCEPT_PCT}–${r.settings.PILOT_LONGER_PCT}% → ${(r.settings.PILOT_LONGER_STEPS || 0).toLocaleString()} MCS (or keep and report); over ${r.settings.PILOT_LONGER_PCT}% → stop and fix the warm start.</div>`;
    return h;
  },
  p2() {
    const r = PN, g = r.groups.replicates, rep = (r.analysis || {}).replicates || {};
    let h = pnGroupBar(g) + `<div class="row" style="margin-top:8px"><button class="btn sm" data-act="pn-act" data-a="start_reps" ${r.phase0.prereg && g && !g.complete ? "" : "disabled"}>Start replicates now</button><span class="small muted">they also start automatically after the pilot runs</span></div>`;
    const rows = rep.rows || [];
    if (rows.length) h += `<div class="tbl-wrap" style="margin-top:10px"><table class="tbl" style=""><tr><th>Arm</th><th>Output</th><th class="num">SD across seeds</th><th class="num">CV</th><th class="num">Share of sweep spread</th></tr>` + rows.map(x => `<tr><td>${esc(x.arm)}</td><td>${nameHtml(x.output)}</td><td class="num">${fmt(x.sd, 3)}</td><td class="num">${pnPct(x.cv_pct)}</td><td class="num ${x.noise_share_pct > 20 ? "no" : ""}">${pnPct(x.noise_share_pct)}</td></tr>`).join("") + `</table></div><div class="small muted" style="margin-top:4px">Share of sweep spread = SD across seeds ÷ SD across the sweep. Small means parameter effects dominate geometry noise.</div>`;
    return h;
  },
  p3() {
    const r = PN, g = r.groups, sr = (r.analysis || {}).stop_rule || {}, st = r.state, acc = (r.analysis || {}).accounting || {};
    let h = `<div class="small" style="font-weight:650;margin-bottom:4px">Batch 1</div>` + pnGroupBar(g.batch1) + `<div class="row" style="margin-top:8px"><button class="btn sm primary" data-act="pn-act" data-a="start_b1" ${st.pilot_applied && g.batch1 && !g.batch1.complete ? "" : "disabled"}>Start batch 1</button><button class="btn sm" data-act="pn-act" data-a="check_stop" ${g.batch1 && g.batch1.complete ? "" : "disabled"}>Check stop rule</button><button class="btn sm ghost" onclick="go('sweep')">Sweep page →</button></div>`;
    for (const [arm, x] of Object.entries(acc)) if (x.pause) h += `<div class="small no" style="margin-top:6px">${esc(arm)}: ${fmt(x.unsettled_or_invalid_pct, 2)}% of finished runs are unsettled or invalid (over ${r.settings.UNSETTLED_PAUSE_PCT}%): pause the queue and investigate.</div>`;
    if (st.stop_checked) h += `<div style="margin-top:8px">${st.stop_checked.met ? pnPill("good", "stop rule met") : pnPill("warn", "stop rule not met")} <span class="small">${st.stop_checked.met ? "The sweep stops at 60 samples per arm." : `${st.stop_checked.n_failures} failing checks: run batch 2 and report all 120 per arm.`}</span></div>`;
    if (sr.evaluated && sr.failures && sr.failures.length && JSON.stringify(sr.batches) === "[1]") h += `<details style="margin-top:6px"><summary class="small">Failing checks (${sr.n_failures})</summary><div class="small" style="max-height:200px;overflow:auto">${sr.failures.map(f => `<div>${esc(f.output)} ~ ${esc(f.parameter)}: ${f.test === "ci" ? "95% interval ±" + fmt(f.value, 2) : "classification stable in " + Math.round(100 * f.value) + "% of resamples"}</div>`).join("")}</div></details>`;
    h += `<div class="small" style="font-weight:650;margin:14px 0 4px">Batch 2 <span class="muted" style="font-weight:400">· only if the stop rule is not met</span></div>` + pnGroupBar(g.batch2) + `<div class="row" style="margin-top:8px"><button class="btn sm" data-act="pn-act" data-a="start_b2" ${st.stop_checked && !st.stop_checked.met && g.batch2 && !g.batch2.complete ? "" : "disabled"}>Start batch 2</button></div>`;
    return h;
  },
  p4() {
    const r = PN, a = r.analysis || {};
    let h = `<div class="row"><button class="btn sm primary" data-act="pn-act" data-a="analyze_all">Run final analysis</button><span class="small muted">${r.analysis_when ? "last analysis " + when(r.analysis_when) + " · batches " + esc((a.batches || []).join(", ")) : "not run yet"}</span><button class="btn sm ghost" onclick="go('results')">Results page →</button></div>`;
    if (!a.prcc) return h;
    const acc = a.accounting || {};
    h += `<div class="tbl-wrap" style="margin-top:10px"><table class="tbl" style=""><tr><th>Arm</th><th>Run accounting</th></tr>` + Object.entries(acc).map(([arm, x]) => `<tr><td>${esc(arm)}</td><td class="small">${Object.entries(x.counts).map(([k, v]) => `${esc(k.replace("ok_unsettled", "valid, not settled").replace(/^ok$/, "valid"))} ${v}`).join(" · ")}</td></tr>`).join("") + `</table></div>`;
    const sp = a.spatial || {}, stc = a.structural || {}, rb = a.robustness || {}, un = a.uncertainty || {};
    h += `<div class="small" style="margin-top:10px;line-height:1.7">` +
      Object.entries(sp).map(([arm, x]) => `<div><b>Spatial claim (${esc(arm)}):</b> pericentral &gt; periportal conjugate in ${x.pv_gt_pp}/${x.n} samples (${Math.round(100 * x.share)}%); PV/PP gradient ${fmt(x.gradient_min, 3)}–${fmt(x.gradient_max, 3)}, median ${fmt(x.gradient_median, 3)}</div>`).join("") +
      Object.entries(stc).map(([arm, x]) => `<div><b>Structural limit (${esc(arm)}):</b> highest hepatocyte BMG share ${fmt(x.max_cell_bmg_pct, 3)}% (sample ${x.run_id}); measured &gt; 90% ${x.reached ? '<span class="no">reached by some sample</span>' : "→ no parameter set reaches it"}</div>`).join("") +
      (rb.pairs ? `<div><b>Scoring robustness:</b> ${rb.same_classification}/${rb.pairs} classifications identical with the ${esc(rb.alt_score)} score; largest PRCC change ${fmt(rb.max_abs_prcc_difference, 2)}</div>` : "") +
      (un.n_both_valid ? `<div><b>Pass every target:</b> ${un.n_pass_all}/${un.n_both_valid} samples</div>` : "") +
      (a.interactions && a.interactions.outputs.length ? `<div><b>Interaction check</b> <span class="muted">(post-hoc, not pre-registered)</span>: ${a.interactions.outputs.filter(o => o.flag).length}/${a.interactions.outputs.length} outputs flagged${a.interactions.outputs.filter(o => o.flag).map(o => `<div class="no" style="margin-left:12px">${esc(o.output)}: ${o.flagged_splits && o.flagged_splits.length ? esc(o.flagged_splits.slice(0, 2).map(x => `${x.param} effect ${x.prcc_low.toFixed(2)} when ${x.by} low vs ${x.prcc_high.toFixed(2)} when high`).join("; ")) : `pairwise terms add R² ${fmt(o.delta_r2, 2)} (biggest: ${esc(o.top_pair || "")})`}</div>`).join("")}</div>` : "") +
      ((a.non_monotone || []).length ? `<div class="no"><b>Not monotone</b> (check the scatter before trusting PRCC): ${esc(a.non_monotone.join("; "))}</div>` : "") + `</div>`;
    h += pnHeatmap(a.prcc);
    return h;
  },
  p5() {
    const r = PN, st = r.state, v = st.validation;
    let h = `<div class="row" style="align-items:flex-end"><label class="f">Haemolysis length (MCS)<input type="number" id="pnVH" value="25000" style="width:110px"></label><label class="f">CN-II length (MCS)<input type="number" id="pnVC" value="40000" style="width:110px"></label><button class="btn sm primary" data-act="pn-valid">Start validation runs</button></div><div class="small muted" style="margin-top:4px">Each starts at its own predicted steady state (lhs_warmstart.py). CN-II runs twice, starting 5% above and 5% below the prediction; report where both converge. They appear on the Runs page.</div>`;
    if (v && v.runs) h += `<div class="tbl-wrap" style="margin-top:10px"><table class="tbl" style=""><tr><th>Run</th><th class="num">Plasma start (µM)</th><th class="num">Length</th></tr>` + v.runs.map(x => `<tr><td>${esc(x.name)}</td><td class="num">${fmt(x.plasma_ic, 4)}</td><td class="num">${x.steps.toLocaleString()}</td></tr>`).join("") + `</table></div>`;
    h += `<div class="row" style="margin-top:14px"><button class="btn sm primary" data-act="pn-act" data-a="package">Build reproducibility package</button><button class="btn sm ghost" data-open="sim">Open Simulation folder</button></div>`;
    h += (st.packages || []).map(x => `<div class="small muted" style="margin-top:4px">${esc(x.path)} · ${when(x.t)}</div>`).join("");
    return h;
  }};
function pnHeatmap(pr) {
  const outs = (pr.outputs || []).filter(o => o.stop); if (!outs.length) return "";
  const P = pr.parameters, di = P.indexOf(pr.dummy);
  const order = P.map((_, j) => j).filter(j => j !== di).sort((x, y) => Math.max(...outs.map(o => Math.abs(o.prcc[y] || 0))) - Math.max(...outs.map(o => Math.abs(o.prcc[x] || 0))));
  if (di >= 0) order.push(di);
  const cell = (o, j) => {
    const v = o.prcc[j]; if (v === null || v === undefined) return `<td></td>`;
    const al = Math.min(1, Math.abs(v)) * 0.85, col = v >= 0 ? `hsla(212,75%,52%,${al})` : `hsla(22,85%,55%,${al})`;
    const tip = `${o.output} ~ ${P[j]}: PRCC ${v.toFixed(3)}, 95% CI ${fmt(o.lo[j], 2)} to ${fmt(o.hi[j], 2)}, q=${fmt(o.q[j], 2)}, stable ${o.stability[j] === null ? "–" : Math.round(100 * o.stability[j]) + "%"}; dummy threshold ${fmt(o.dummy_threshold, 2)}`;
    return `<td title="${esc(tip)}" style="background:${col};text-align:center;font-size:11px;padding:3px 2px;${o.influential[j] ? "font-weight:800;outline:2px solid var(--ink);outline-offset:-2px" : "color:var(--ink-2)"}">${v >= 0 ? "+" : "−"}${Math.abs(v) >= 0.995 ? "1" : Math.abs(v).toFixed(2).slice(1)}</td>`;
  };
  return `<div class="small" style="font-weight:650;margin:14px 0 4px">PRCC, scored and zonal outputs × parameters</div><div class="small muted" style="margin-bottom:6px">Outlined = influential (q &lt; ${PN.settings.FDR_Q} and above the dummy threshold). Hover for the interval, q and stability. Blue positive, orange negative. Last column is the dummy.</div>
    <div class="tbl-wrap"><table class="tbl" style="font-size:11.5px"><tr><th>Output</th>${order.map(j => `<th style="writing-mode:vertical-rl;transform:rotate(180deg);font-weight:600;padding:4px 2px;${j === di ? "color:var(--muted)" : ""}">${esc(P[j])}</th>`).join("")}<th class="num">dummy thr.</th></tr>` +
    outs.map(o => `<tr><td style="white-space:nowrap">${esc(o.output)} <span class="muted">n=${o.n}</span></td>${order.map(j => cell(o, j)).join("")}<td class="num">${fmt(o.dummy_threshold, 2)}</td></tr>`).join("") + `</table></div>`;
}
ACTIONS["pn-toggle"] = b => { const id = b.dataset.id; const [k] = phaseState(id); pnOpen[id] = !(pnOpen[id] ?? (k !== "good" && k !== "muted")); renderPlan(); };
ACTIONS["pn-workers"] = async () => { const w = +$("#pnWorkers").value; if (!(w >= 1)) return; await guard(() => api("sweep/workers", {workers: w}), `${w} at once`); loadPlan(true); };
const PN_CONFIRM = {
  design: ["Build the nested design", "Writes lhs_design.csv (2 batches × 60, pilot and replicate rows). Sweep run folders made with an older design are archived first, so their sample numbers can't be confused with the new ones.", "Build"],
  smoke: ["Smoke test", "Runs sample 0 for 1,200 MCS in both arms, one after the other (about an hour on the PC), in folders named _smoke_… that never count toward the sweep.", "Start"],
  prereg: ["Pre-register the settings", "Freezes every sweep setting and the checksum of every model and script file with today's date. Later changes are allowed but are listed as deviations for the paper.", "Pre-register"],
  start_pilot: ["Start the pilot", "Queues the 12 pilot runs (Gilbert's first, they are longest) and then the 10 seed-replicate runs. They run on the Sweep page's queue.", "Start"],
  start_b1: ["Start batch 1", "Queues every batch-1 run not already finished (both arms).", "Start"],
  start_b2: ["Start batch 2", "Queues the 120 batch-2 runs. The stop rule was not met, so this is the pre-registered next step.", "Start"],
  check_stop: ["Check the stop rule", "Analyses batch 1 only, with 1,000 bootstrap resamples. Takes a few minutes.", "Run"],
  analyze_all: ["Final analysis", "Analyses every batch that has run, with bootstrap intervals, the dummy threshold and FDR.", "Run"],
  analyze_pilot: null, start_reps: null, package: null};
ACTIONS["pn-act"] = async b => {
  const a = b.dataset.a, c = PN_CONFIRM[a]; const body = {act: a, workers: +$("#pnWorkers").value || undefined};
  if (a === "design") body.archive = true;
  if (c && !await confirmBox(c[0], c[1], c[2])) return;
  let r = await api("plan/action", body).catch(e => e);
  if (r instanceof Error) {
    if (/confirm/i.test(r.message) && await confirmBox("Are you sure?", r.message, "Continue anyway", true)) r = await guard(() => api("plan/action", Object.assign(body, {force: true})));
    else return toast(r.message, "bad", 9000);
  }
  if (r) { toast(r.queued !== undefined ? `${r.queued} run(s) queued` : r.path ? "Package written: " + r.path : r.pipeline ? "Started - output on the Pipeline page" : "Done", "good"); loadPlan(true); }
};
ACTIONS["pn-next"] = () => {
  const k = PN.next[0];
  if (k === "decide") { pnOpen.p0 = true; renderPlan(); $("#pnAta") && $("#pnAta").focus(); return; }
  if (k.startsWith("wait")) return go("sweep");
  if (k === "apply_steps") { pnOpen.p1 = true; renderPlan(); return; }
  if (k === "validation") { pnOpen.p5 = true; renderPlan(); return; }
  const b = document.createElement("button"); b.dataset.a = k; ACTIONS["pn-act"](b);
};
ACTIONS["pn-decide"] = async () => {
  const body = {act: "decide", atazanavir: $("#pnAta").value || null, fu_source: $("#pnFuSrc").value};
  if ($("#pnFu").value) body.fu_albumin = +$("#pnFu").value;
  if ($("#pnCeil")) body.ceiling_done = $("#pnCeil").checked;
  if (await guard(() => api("plan/action", body), "Decisions saved")) loadPlan(true);
};
ACTIONS["pn-setfu"] = async () => { if (await confirmBox("Set FuAlbumin", "Writes your FuAlbumin value into pDictBilirubin.csv and lhs_priors.py (backups kept). Rebuild the design afterwards.", "Set")) { if (await guard(() => api("plan/action", {act: "set_fu"}), "FuAlbumin set")) loadPlan(true); } };
ACTIONS["pn-apply"] = async b => {
  const c = b.dataset.c, txt = {accept: "Main runs stay at the current length.", longer: "Sets STEPS in lhs_config.py to the longer length (recorded as a pre-registered amendment). Pilot runs already cover it.", keep: "Keeps the current length; the pilot error is recorded as a stated limit for the paper."}[c];
  if (!await confirmBox("Apply the pilot decision", txt, "Apply")) return;
  let r = await api("plan/action", {act: "apply_steps", choice: c}).catch(e => e);
  if (r instanceof Error) { if (/confirm/i.test(r.message) && await confirmBox("Are you sure?", r.message, "Continue anyway", true)) r = await guard(() => api("plan/action", {act: "apply_steps", choice: c, force: true})); else return toast(r.message, "bad", 9000); }
  if (r) { toast(`Main runs: ${r.steps.toLocaleString()} MCS`, "good"); loadPlan(true); }
};
ACTIONS["pn-valid"] = async () => {
  if (!await confirmBox("Validation runs", "Starts 3 runs on the Runs page: haemolysis, and CN-II from +5% and −5% of its predicted steady state. Each needs a few seconds to compute its warm start first.", "Start")) return;
  toast("Computing warm starts…");
  const r = await guard(() => api("plan/action", {act: "validation", steps_haemolysis: +$("#pnVH").value, steps_cn2: +$("#pnVC").value}));
  if (r) { toast(`${r.runs.length} validation runs started`, "good"); loadPlan(true); }
};
ACTIONS["pn-amend"] = async b => {
  const what = b.dataset.what;
  const m = modal(`<div class="modal-h"><h3>Record an amendment</h3></div><div class="modal-b"><p class="ink2 small">${esc(what)} changed after the settings were pre-registered. Recording it accepts this version and lists it, with your reason, as an amendment for the paper.</p><label class="f">Reason<textarea id="amWhy" rows="3" style="width:100%"></textarea></label></div><div class="modal-f"><button class="btn" onclick="closeModal()">Cancel</button><button class="btn primary" id="amOk">Record</button></div>`, "sm");
  $("#amOk", m).onclick = async () => { const reason = $("#amWhy", m).value; if (await guard(() => api("plan/action", {act: "amend", what, reason}), "Amendment recorded")) { closeModal(); loadPlan(true); } };
};
ACTIONS["pn-unreg"] = async () => { if (await confirmBox("Remove pre-registration", "Deletes the frozen snapshot. Only do this if nothing has been run under it - otherwise keep it and report deviations.", "Remove", true)) { if (await guard(() => api("plan/action", {act: "unregister", force: true}), "Removed")) loadPlan(true); } };

const LOADERS = {plan: () => loadPlan(false), overview: renderOverview, runs: loadRuns, live: () => loadLive(true), compare: loadCompare, dymola: loadDymola, params: loadParams, lobule: () => loadLobule(false), charts: loadCharts, sweep: loadSweep, pipeline: loadPipeline, targets: loadTargets, results: loadResults, settings: loadSettings};
const LIVE = {runs: [loadRuns, 3000], dymola: [() => { if (!$("#dyBuild") || !$("#dyBuild").disabled) loadDymola(); }, 8000], live: [() => { if ($("#lvAuto").checked) loadLive(); }, 3000], sweep: [loadSweep, 4000], pipeline: [() => { loadPipeline(); }, 1500], lobule: [() => loadLobule(false), 5000],
  charts: [() => { if ($("#chAuto").checked && CH.sel.some(k => { const s = CH.sources.find(x => x.key === k); return s && s.status === "running"; })) drawCharts(); }, 15000]};
const lastLive = {};
setInterval(() => { const l = LIVE[page]; if (!l) return; const now = Date.now(); if (!lastLive[page] || now - lastLive[page] >= l[1]) { lastLive[page] = now; l[0](); } }, 500);
setInterval(pollState, 2000);
$("#updGo").onclick = async () => { $("#updGo").disabled = true; $("#updGo").textContent = "Restarting…"; await api("restart", {}).catch(() => {}); };
addEventListener("pagehide", () => { try { navigator.sendBeacon("/api/bye?t=" + TOKEN); } catch (e) {} });
buildNav(); pollState().then(() => go(page));
</script>
</body>
</html>
"""


if __name__ == "__main__":
    if not _run_external_copy():
        main()
