"""Keep each Studio sweep run on its own group of CPU cores.

Runs alongside Bilirubin Studio and changes nothing in the sweep itself (no pre-registered file is
touched, and pinning has no effect on results - only on which cores the runs use). Every 20 s it:
  1. finds every sweep run (python ... lhs_cc3d_run.py --only N --arms ARM) and its child processes
     (runScript.bat and the CompuCell3D python that does the work),
  2. gives each run its own slot - a block of whole physical cores, taken from the fastest core type
     (performance cores on a hybrid Intel CPU), so no two runs share a core,
  3. sets the CPU affinity of the run and all its children to that slot, and raises them to
     Windows "High" priority (not Realtime, which can starve Windows itself).
Slots are released when a run ends and reused by the next run Studio starts.
Log: cpu_pinner_log.txt next to this file.  Stop: close the window (runs keep going, just unpinned
for new ones).
"""
import ctypes, datetime as dt, os, re, sys, time
import psutil

N_SLOTS = 4                     # Studio runs 4 at a time
POLL_S = 20
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = os.path.join(HERE, "cpu_pinner_log.txt")


def log(msg):
    line = f"{dt.datetime.now():%Y-%m-%d %H:%M:%S}  {msg}"
    print(line, flush=True)
    try:
        with open(LOG, "a", encoding="utf-8") as fh:
            fh.write(line + "\n")
    except OSError:
        pass


def topology():
    """[(logical_cpu, core_id, efficiency_class)] for processor group 0."""
    try:
        k32 = ctypes.WinDLL("kernel32", use_last_error=True)
        f = k32.GetSystemCpuSetInformation
        f.argtypes = [ctypes.c_void_p, ctypes.c_ulong, ctypes.POINTER(ctypes.c_ulong), ctypes.c_void_p, ctypes.c_ulong]
        f.restype = ctypes.c_int
        n = ctypes.c_ulong(0)
        f(None, 0, ctypes.byref(n), None, 0)
        buf = ctypes.create_string_buffer(n.value)
        if not f(buf, n, ctypes.byref(n), None, 0):
            raise OSError(ctypes.get_last_error())
        raw = buf.raw[:n.value]; off = 0; out = []
        while off + 20 <= len(raw):
            size = int.from_bytes(raw[off:off + 4], "little")
            typ = int.from_bytes(raw[off + 4:off + 8], "little")
            if size == 0:
                break
            if typ == 0:
                group = int.from_bytes(raw[off + 12:off + 14], "little")
                lp, core, eff = raw[off + 14], raw[off + 15], raw[off + 18]
                if group == 0:
                    out.append((lp, core, eff))
            off += size
        if out:
            return out, "Windows CPU-set information"
    except Exception as e:
        log(f"CPU-set query failed ({e}); falling back to psutil counts")
    nl = psutil.cpu_count(logical=True) or 1
    npc = psutil.cpu_count(logical=False) or nl
    per = max(1, nl // npc)
    return [(i, i // per, 0) for i in range(nl)], "psutil counts (core types unknown)"


def make_slots(topo):
    fast = max(e for _, _, e in topo)
    cores = sorted({c for _, c, e in topo if e == fast})
    per = max(1, len(cores) // N_SLOTS)
    slots = []
    for i in range(N_SLOTS):
        cs = cores[i * per:(i + 1) * per] if len(cores) >= N_SLOTS else [cores[i % len(cores)]]
        slots.append(sorted(lp for lp, c, e in topo if c in cs))
    return slots, fast, cores


RUN_RE = re.compile(r"lhs_cc3d_run\.py")
def sweep_runs():
    """{wrapper_pid: (label, psutil.Process)} for every running sweep run."""
    out = {}
    for p in psutil.process_iter(["pid", "name", "cmdline"]):
        try:
            cl = p.info["cmdline"] or []
            s = " ".join(cl)
            if "python" in (p.info["name"] or "").lower() and RUN_RE.search(s) and "cpu_pinner" not in s:
                only = re.search(r"--only\s+(\S+)", s); arm = re.search(r"--arms\s+(\S+)", s)
                tag = re.search(r"--tag\s+(\S+)", s)
                label = f"{arm.group(1) if arm else '?'} {only.group(1) if only else '?'}" + (f" ({tag.group(1)})" if tag else "")
                out[p.pid] = (label, p)
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
    # a wrapper's own python children are part of the same run, not a separate one
    for pid in list(out):
        try:
            par = out[pid][1].parent()
            if par is not None and par.pid in out:
                del out[pid]
        except (psutil.NoSuchProcess, psutil.AccessDenied, KeyError):
            pass
    return out


HIGH = getattr(psutil, "HIGH_PRIORITY_CLASS", None)   # Windows "High" (not Realtime)


def pin_tree(proc, cpus):
    """Pin the run and its children to cpus and raise them to High priority. Returns (pinned, raised)."""
    n = m = 0
    for q in [proc] + proc.children(recursive=True):
        try:
            if sorted(q.cpu_affinity()) != cpus:
                q.cpu_affinity(cpus); n += 1
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
        try:
            if HIGH is not None and q.nice() != HIGH:
                q.nice(HIGH); m += 1
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
    return n, m


def main():
    me = os.getpid()
    for p in psutil.process_iter(["pid", "cmdline"]):
        try:
            if p.pid != me and "cpu_pinner.py" in " ".join(p.info["cmdline"] or []) and "python" in (p.name() or "").lower():
                print("Another CPU pinner is already running - nothing to do."); time.sleep(5); return
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
    topo, src = topology()
    slots, fast, cores = make_slots(topo)
    classes = sorted({e for _, _, e in topo})
    log(f"started. {len(topo)} logical CPUs, {len({c for _, c, _ in topo})} physical cores, core types {classes} ({src}).")
    log(f"using the fastest core type ({fast}): {len(cores)} cores -> {N_SLOTS} slots: " +
        "; ".join(f"slot {i + 1} = CPUs {s}" for i, s in enumerate(slots)))
    assigned = {}                                 # wrapper pid -> slot index
    while True:
        try:
            runs = sweep_runs()
            for pid in [p for p in assigned if p not in runs]:
                log(f"slot {assigned[pid] + 1} free (run ended, pid {pid})"); del assigned[pid]
            for pid, (label, proc) in sorted(runs.items()):
                if pid not in assigned:
                    free = [i for i in range(N_SLOTS) if i not in assigned.values()]
                    if not free:
                        continue
                    assigned[pid] = free[0]
                    log(f"{label}: slot {free[0] + 1} (CPUs {slots[free[0]]})")
                n, m = pin_tree(proc, slots[assigned[pid]])
                if n:
                    log(f"{label}: pinned {n} process(es) to slot {assigned[pid] + 1}")
                if m:
                    log(f"{label}: set {m} process(es) to High priority")
        except Exception as e:
            log(f"error: {e!r}")
        time.sleep(POLL_S)


if __name__ == "__main__":
    main()
