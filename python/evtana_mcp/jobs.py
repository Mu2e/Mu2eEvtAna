"""Histogram jobs: request planning, on-disk state and the job manager (the engine under the Mu2eBO kit tools).

State: `<state dir>/jobs/<handle>/{job.json, job.log, cmd.sh, rc}`. Disk is the source of truth, so `status`, `results`
and `cancel` work after a server restart: a job whose process group is gone and that left no `rc` file is `failed`.
The handle is the submitted name. Resubmitting a name with the same arguments returns the same handle; with different
arguments it is refused.
"""
import glob
import hashlib
import json
import math
import os
import re
import shlex
import threading
import time
from urllib.parse import unquote, urlparse

from . import launcher
from .config import check_output_path

POLL_MS = 2000
DEFAULT_TIMEOUT_S = 3600.0
DEFAULT_MAX_ENTRIES = 100000
STATES = ("working", "completed", "failed", "cancelled")

#: analyzer function -> (class, takes a JSON selection file). Kept equal to scripts/functions.C by a test.
ANALYZERS = {
    "mu2e_ana": {"class": "Mu2eEvtAna::Mu2eEvtAna", "selections": False,
                 "description": "base event, track, calorimeter and CRV histograms"},
    "cnv_ana": {"class": "Mu2eEvtAna::ConvAna", "selections": True,
                "description": "conversion electron/positron selections (Run 1A); books the JSON selection sets"},
    "rmc_ana": {"class": "Mu2eEvtAna::RMCAna", "selections": False, "description": "RMC selections"},
    "run1b_ana": {"class": "Mu2eEvtAna::Run1BAna", "selections": False,
                  "description": "Run 1B (field-off) calorimeter selections: RMC, RPC, CE, protons"},
}

PARAMS = {
    "analyzer": "analyzer function, one of list_analyzers (default cnv_ana)",
    "selections": "JSON selection-set file path, or an inline selection object (cnv_ana only)",
    "mode": "histogramming mode, used in the output name (default 1)",
    "threads": "threads of the job = cores reserved from the server budget (default 1)",
    "max_entries": f"entries to process (default {DEFAULT_MAX_ENTRIES}; give -1 or 0 explicitly for all)",
    "name_tag": "output name tag (default: the handle with unsafe characters replaced by _)",
    "out_dir": "output directory, required: new or empty, inside MU2EEVTANA_WORK_ROOT if that is set",
    "timeout_s": f"kill the job after this many seconds (default {int(DEFAULT_TIMEOUT_S)})",
    "file_list": "input: a file list (one ntuple path or root:// URL per line)",
    "dataset": "input: a dataset key known to the package's scripts/datasets.C",
    "livetime_required": "true for a cosmic sample: norm_ok then also requires the Norm live_ok flag (default false)",
}
METRICS = ("nseen", "naccept", "norm_ok")


class RequestError(ValueError):
    """The submit/check request is not acceptable (message names the parameter)."""


def local_path(uri):
    """A FileRef uri as the string the macro reads: file:// -> its path; root:// (and other URLs) unchanged."""
    if uri.startswith("file://"):
        return unquote(urlparse(uri).path)
    return uri


def input_paths(files, inputs):
    out = []
    for ref in list(files or []) + list(inputs or []):
        if not isinstance(ref, dict) or not isinstance(ref.get("uri"), str) or not ref["uri"]:
            raise RequestError(f"files/inputs entries must be FileRefs with a uri, got {ref!r}")
        out.append(local_path(ref["uri"]))
    return out


def safe_tag(text):
    return re.sub(r"[^A-Za-z0-9_-]", "_", text).strip("_") or "job"


def _int(params, key, default, minimum=None):
    v = params.get(key, default)
    if isinstance(v, bool) or not (isinstance(v, int) or (isinstance(v, float) and v == int(v))):
        raise RequestError(f"{key} must be an integer, got {v!r}")
    v = int(v)
    if minimum is not None and v < minimum:
        raise RequestError(f"{key} must be at least {minimum}, got {v}")
    return v


def plan_request(name, params, files, inputs, cfg):
    """Validate a submit/check request and return the plan (a JSON-able dict). Raises RequestError."""
    if not isinstance(name, str) or not name.strip():
        raise RequestError("name must be a non-empty string")
    p = dict(params or {})
    unknown = sorted(set(p) - set(PARAMS))
    if unknown:
        raise RequestError(f"unknown parameter(s) {unknown}; allowed: {sorted(PARAMS)}")
    analyzer = p.get("analyzer", "cnv_ana")
    if analyzer not in ANALYZERS:
        raise RequestError(f"unknown analyzer {analyzer!r}; available: {sorted(ANALYZERS)}")
    selections = p.get("selections")
    if selections is not None:
        if not isinstance(selections, (str, dict)) or selections == "":
            raise RequestError("selections must be a file path or an inline object")
        if not ANALYZERS[analyzer]["selections"]:
            takers = sorted(k for k, v in ANALYZERS.items() if v["selections"])
            raise RequestError(f"analyzer {analyzer!r} takes no selection file (only {takers})")
    mode = _int(p, "mode", 1)
    threads = _int(p, "threads", 1, 1)
    if threads > cfg.max_cores:
        raise RequestError(f"threads={threads} exceeds the server core budget MU2EEVTANA_MAX_CORES={cfg.max_cores}")
    max_entries = _int(p, "max_entries", DEFAULT_MAX_ENTRIES)
    if max_entries <= 0:
        max_entries = -1                                       # all entries, only because it was asked for explicitly
    timeout_s = p.get("timeout_s", DEFAULT_TIMEOUT_S)
    if isinstance(timeout_s, bool) or not isinstance(timeout_s, (int, float)) or not (timeout_s > 0 and math.isfinite(timeout_s)):
        raise RequestError(f"timeout_s must be a positive number, got {timeout_s!r}")
    tag = p.get("name_tag", "") or safe_tag(name)
    if not isinstance(tag, str) or not re.fullmatch(r"[A-Za-z0-9_.-]+", tag):
        raise RequestError(f"name_tag must use only letters, digits, '_', '-' and '.', got {tag!r}")
    live = p.get("livetime_required", False)
    if not isinstance(live, bool):
        raise RequestError("livetime_required must be true or false")
    if "out_dir" not in p:
        raise RequestError("params['out_dir'] is required")
    try:
        out_dir = check_output_path(p["out_dir"], cfg.work_root, "out_dir")
    except ValueError as e:
        raise RequestError(str(e)) from None
    refs = input_paths(files, inputs)
    given = [k for k, v in (("file_list", p.get("file_list")), ("dataset", p.get("dataset")), ("files", refs)) if v]
    if len(given) != 1:
        raise RequestError("give exactly one input: params file_list, params dataset, or files/inputs FileRefs "
                           f"(got {given or 'none'})")
    inp = {"kind": given[0]}
    if given[0] == "files":
        inp["paths"] = refs
    else:
        value = p[given[0]]
        if not isinstance(value, str):
            raise RequestError(f"{given[0]} must be a string")
        inp["value"] = os.path.abspath(os.path.expanduser(value)) if given[0] == "file_list" else value
    plan = {"analyzer": analyzer, "mode": mode, "threads": threads, "max_entries": max_entries, "name_tag": tag,
            "out_dir": out_dir, "timeout_s": float(timeout_s), "input": inp, "livetime_required": live,
            "selections": None}
    if isinstance(selections, str):
        plan["selections"] = {"path": os.path.abspath(os.path.expanduser(selections))}
    elif isinstance(selections, dict):
        plan["selections"] = {"inline": selections}
    # argument strings must be representable in the macro call; fail now, not in the queue
    try:
        macro_args(plan, "/x", "/y", "/z")
    except launcher.LaunchError as e:
        raise RequestError(str(e)) from None
    return plan


def macro_args(plan, list_file, selections_file, macro):
    """The macro call string of make_histograms.C for `plan` (paths already resolved by the caller)."""
    inp = plan["input"]
    dataset = list_file if inp["kind"] == "files" else inp["value"]
    args = [1, dataset, plan["mode"], plan["analyzer"], plan["threads"], plan["max_entries"], plan["name_tag"], "",
            selections_file or ""]
    return launcher.macro_call(macro, args, "make_histograms")


def output_files(plan):
    """Histogram files of the job: `<out_dir>/*.<tag>.m<mode>.root` (top level only)."""
    pat = os.path.join(glob.escape(plan["out_dir"]), f"*.{glob.escape(plan['name_tag'])}.m{plan['mode']}.root")
    return sorted(glob.glob(pat))


# --- state on disk -------------------------------------------------------------------------------------------------

def safe_id(handle):
    safe = re.sub(r"[^A-Za-z0-9_.=+-]", "_", handle).lstrip(".") or "job"
    if safe != handle or len(safe) > 100:
        safe = safe[:80] + "-" + hashlib.sha1(handle.encode()).hexdigest()[:10]
    return safe


def _write_json(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f"{path}.tmp{os.getpid()}"
    with open(tmp, "w") as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def _read_json(path):
    with open(path) as f:
        return json.load(f)


class JobManager:
    def __init__(self, cfg, budget):
        self.cfg, self.budget = cfg, budget
        self._lock = threading.Lock()
        self._procs = {}
        self._launchers = set()
        self._unstarted = set()       # handles whose process has not been started yet (queued or being prepared)

    def settle(self, timeout=15.0):
        """Wait (bounded) until every queued job has started its process; used when the server's input ends, so a job
        submitted just before a clean exit is not left in the queue. Running jobs are not waited for."""
        end = time.time() + timeout
        while time.time() < end:
            with self._lock:
                if not self._unstarted:
                    return True
            time.sleep(0.05)
        return False

    # paths
    def job_dir(self, handle):
        return os.path.join(self.cfg.state_dir, "jobs", safe_id(handle))

    def _file(self, handle, name):
        return os.path.join(self.job_dir(handle), name)

    def load(self, handle):
        path = self._file(handle, "job.json")
        if not os.path.isfile(path):
            raise RequestError(f"no job {handle!r}")
        return _read_json(path)

    def save(self, job):
        _write_json(self._file(job["name"], "job.json"), job)

    # submit
    def submit(self, name, params, files=None, inputs=None):
        files, inputs, params = list(files or []), list(inputs or []), dict(params or {})
        request = {"name": name, "params": params, "files": files, "inputs": inputs}
        path = self._file(name, "job.json")
        if os.path.isfile(path):
            old = _read_json(path)
            if {k: old.get(k) for k in request} != request:
                raise RequestError(f"{name!r} was already submitted with different params, files or inputs")
            return {"handle": name}
        plan = plan_request(name, params, files, inputs, self.cfg)
        problems = self.cfg.problems()
        if problems:
            raise RequestError("; ".join(problems))
        out = plan["out_dir"]
        if os.path.exists(out) and (not os.path.isdir(out) or os.listdir(out)):
            raise RequestError(f"out_dir {out!r} exists and is not an empty directory")
        self.save(dict(request, plan=plan, submitted_at=time.time(), timeout_s=plan["timeout_s"], cancelled=False))
        self._start_launcher(name)
        return {"handle": name}

    # launching
    def _start_launcher(self, handle):
        with self._lock:
            if handle in self._launchers:
                return
            self._launchers.add(handle)
            self._unstarted.add(handle)
        threading.Thread(target=self._launch, args=(handle,), daemon=True, name=f"evtana-{handle}").start()

    def prepare(self, job):
        """Write the generated input files into out_dir; return the clean command argv and its text."""
        plan, handle = job["plan"], job["name"]
        out = plan["out_dir"]
        os.makedirs(out, exist_ok=True)
        list_file = None
        if plan["input"]["kind"] == "files":
            list_file = os.path.join(out, "input_files.files")
            with open(list_file, "w") as f:
                f.write("\n".join(plan["input"]["paths"]) + "\n")
        sel = plan["selections"]
        sel_file = None
        if sel and "path" in sel:
            sel_file = sel["path"]
        elif sel:
            sel_file = os.path.join(out, "selections.json")
            with open(sel_file, "w") as f:
                json.dump(sel["inline"], f, indent=1)
        macro = os.path.join(self.cfg.package_dir, "scripts", "make_histograms.C")
        call = macro_args(plan, list_file, sel_file, macro)
        argv = launcher.clean_command(self.cfg, out, launcher.root_argv(call))
        with open(self._file(handle, "cmd.sh"), "w") as f:
            f.write("#!/bin/bash\n# generated by the Mu2eEvtAna MCP server\n" + shlex.join(argv) + "\n")
        return argv

    def _launch(self, handle):
        try:
            job = self.load(handle)
            got = self.budget.acquire(job["plan"]["threads"], timeout=job["timeout_s"])
            if not got:
                self._fail(handle, "no free core in the server budget before the timeout (MU2EEVTANA_MAX_CORES)")
                return
            try:
                if self.load(handle).get("cancelled"):
                    return
                argv = self.prepare(job)
                proc = launcher.start(argv, self._file(handle, "rc"), self._file(handle, "job.log"))
                with self._lock:
                    self._procs[handle] = proc
                job = self.load(handle)
                job.update(pid=proc.pid, started_at=time.time(), deadline=time.time() + job["timeout_s"])
                self.save(job)
                with self._lock:
                    self._unstarted.discard(handle)        # only now: pid and deadline are on disk
                try:
                    proc.wait(timeout=job["timeout_s"])
                except Exception:
                    launcher.killpg(proc.pid)
                    proc.wait()
                    job = self.load(handle)
                    job["timed_out"] = True
                    self.save(job)
            finally:
                self.budget.release(got)
        except Exception as e:                                 # never let the thread die silently
            try:
                self._fail(handle, f"{type(e).__name__}: {e}")
            except Exception:
                pass
        finally:
            with self._lock:
                self._launchers.discard(handle)
                self._unstarted.discard(handle)
                self._procs.pop(handle, None)

    def _fail(self, handle, message):
        job = self.load(handle)
        job["error"] = message
        self.save(job)

    # state
    def alive(self, job):
        with self._lock:
            proc = self._procs.get(job["name"])
        if proc is not None:
            return proc.poll() is None
        return bool(job.get("pid")) and launcher.pid_alive(job["pid"])

    def _rc(self, handle):
        try:
            with open(self._file(handle, "rc")) as f:
                return int(f.read().strip())
        except (OSError, ValueError):
            return None

    def state(self, job):
        """(state, message) from disk record, process, exit-status file and log."""
        handle, plan = job["name"], job["plan"]
        log = self._file(handle, "job.log")
        if job.get("cancelled"):
            return "cancelled", "cancelled"
        if job.get("error"):
            return "failed", job["error"]
        rc = self._rc(handle)
        if rc is not None:
            problem = launcher.log_problem(log)
            if rc != 0:
                return "failed", f"root.exe exited with status {rc}" + (f": {problem}" if problem else f"; see {log}")
            if problem:
                return "failed", f"{problem} (see {log})"
            if not output_files(plan):
                return "failed", f"the job ended without a histogram file in {plan['out_dir']}; see {log}"
            return "completed", ""
        if job.get("pid"):
            if self.alive(job):
                if job.get("deadline") and time.time() > job["deadline"] + 5:      # launcher thread gone (restart)
                    launcher.killpg(job["pid"])
                    return "failed", f"timeout: still running {job['timeout_s']} s after the start; killed"
                return "working", f"running (pid {job['pid']})"
            if job.get("timed_out"):
                return "failed", f"timeout: no result after {job['timeout_s']} s; the process was killed; see {log}"
            tail = launcher.tail(log, 5)
            return "failed", f"the process ended without an exit status (killed or server host restarted); log tail: {tail}"
        self._start_launcher(handle)       # queued; after a server restart nobody is launching it
        return "working", "queued for the core budget"

    def status(self, handle):
        job = self.load(handle)
        state, message = self.state(job)
        return {"state": state, "message": message, "poll_ms": POLL_MS, "progress": None}

    def cancel(self, handle):
        job = self.load(handle)
        state, _ = self.state(job)
        if state in ("completed", "failed"):
            return {"state": state}
        job["cancelled"] = True
        self.save(job)
        if job.get("pid"):
            launcher.killpg(job["pid"])
        return {"state": "cancelled"}
