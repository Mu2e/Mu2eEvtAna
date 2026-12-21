"""The tools of the server: interactive ones (no job) here, the Mu2eBO contract tools in kit.py.

Functions of `Context` return plain JSON-able dicts `{status: "ok", ...}`; a failure raises `ToolError`, which the protocol
layer turns into an `isError` result `{status: "error", message}`. `validate_selections` is an answer, not a failure:
an invalid file comes back as `{status: "error", valid: false, message, problems: [{path, message}]}` (a normal result).
"""
import argparse
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

from . import __version__, launcher
from .config import HELPERS_DIR, PACKAGE_ROOT, ConfigError, Config, CoreBudget, check_output_path
from .jobs import ANALYZERS, JobManager
from .protocol import Server, ToolError, run_stdio

INSTRUCTIONS = (
    "Runs the Mu2eEvtAna histogramming stage: validate JSON selection sets, build ntuple file lists, run an analyzer "
    "over one sample (async: submit/status/results/cancel) and inspect the histogram file (sets, Norm flags). "
    "Statistics (Combine) is a separate server. Normalization is reported as read from the Norm tree, never guessed.")

_SC = None


def selection_module():
    """python/selection_config.py of this package, loaded by path (needs neither ROOT nor pyevtana)."""
    global _SC
    if _SC is None:
        path = os.path.join(PACKAGE_ROOT, "python", "selection_config.py")
        spec = importlib.util.spec_from_file_location("selection_config", path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules["selection_config"] = mod            # dataclasses look the module up while it executes
        spec.loader.exec_module(mod)
        _SC = mod
    return _SC


def split_problem(message, source):
    """A SelectionConfigError message -> {path, message}: "Selection config <src>: <where>: <what>"."""
    text = message
    prefix = f"Selection config {source}: "
    if text.startswith(prefix):
        text = text[len(prefix):]
    path, sep, rest = text.partition(": ")
    if not sep:
        return {"path": "", "message": text}
    return {"path": path, "message": rest}


def norm_summary(norm):
    """Totals and flags of the Norm rows as read: counts are summed over rows, a flag holds only if it is 1 in every row.
    A flag column that is absent is None (unknown), never assumed 1."""
    if not norm or not norm.get("rows"):
        return {"n_rows": 0, "totals": {}, "flags": {}}
    rows, cols = norm["rows"], norm.get("columns", [])
    totals = {c: sum(r[c] for r in rows) for c in cols if not c.endswith("_ok") and all(c in r and r[c] is not None for r in rows)}
    flags = {}
    for f in ("ngen_ok", "proc_ok", "live_ok"):
        flags[f] = (all(r.get(f) == 1 for r in rows)) if f in cols else None
    return {"n_rows": len(rows), "totals": totals, "flags": flags}


class Context:
    def __init__(self, cfg=None):
        self.cfg = cfg or Config()
        self.budget = CoreBudget(self.cfg.max_cores)
        self.jobs = JobManager(self.cfg, self.budget)

    # --- helpers ---------------------------------------------------------------------------------------------------

    def state_tmp(self):
        base = os.path.join(self.cfg.state_dir, "tmp")
        os.makedirs(base, exist_ok=True)
        return tempfile.mkdtemp(prefix="run-", dir=base)

    def out_path(self, path, label):
        try:
            return check_output_path(path, self.cfg.work_root, label)
        except ValueError as e:
            raise ToolError(str(e)) from None

    def _launch_problems(self):
        problems = self.cfg.problems()
        if problems:
            raise ToolError("; ".join(problems), problems=problems)

    # --- interactive tools -----------------------------------------------------------------------------------------

    def environment(self, check_root=False, timeout_s=120):
        info = dict(self.cfg.describe(), status="ok", server_version=__version__, python=sys.version.split()[0],
                    problems=self.cfg.problems(), cores_in_use=self.budget.used)
        info["git_describe"] = None
        if os.path.isdir(os.path.join(PACKAGE_ROOT, ".git")) or os.path.isfile(os.path.join(PACKAGE_ROOT, ".git")):
            try:
                r = subprocess.run(["git", "-C", PACKAGE_ROOT, "describe", "--always", "--dirty"], capture_output=True,
                                   text=True, timeout=10)
                info["git_describe"] = r.stdout.strip() or None
            except (OSError, subprocess.SubprocessError):
                pass
        if self.cfg.mode == "musing":
            info["musing_spec"] = self.cfg.musing
        info["root_version"] = None
        if check_root:
            if self.cfg.mode == "none":
                raise ToolError("no muse environment configured; cannot run root.exe", problems=info["problems"])
            argv = launcher.clean_command(self.cfg, self.state_tmp(), ["root.exe", "--version"])
            rc, out, timed_out = launcher.run_capture(argv, timeout_s)
            m = re.search(r"ROOT Version:?\s*(\S+)|^(\d+\.\d+/\d+)\s*$", out, re.M)
            info["root_version"] = (m.group(1) or m.group(2)) if m else None
            info["root_check"] = {"returncode": rc, "timed_out": timed_out, "output_tail": out.strip().splitlines()[-3:]}
        return info

    def list_analyzers(self):
        rows = [dict(name=k, **v) for k, v in sorted(ANALYZERS.items())]
        return {"status": "ok", "analyzers": rows,
                "note": "analyzers of other packages are registered with RegisterAnalyzer() in scripts/functions.C and "
                        "are not known to this table"}

    def list_selection_variables(self, filter=None):
        sc = selection_module()
        needle = (filter or "").lower()
        rows = [{"name": v.name, "units": v.units, "description": v.description, "multi": v.multi, "python": v.python}
                for v in sc.VARIABLES if not needle or needle in v.name.lower() or needle in v.description.lower()]
        return {"status": "ok", "n_variables": len(rows), "variables": rows,
                "note": "multi: several values per candidate, the cut needs quant any/all/none; python=false: valid "
                        "for the C++ analyzers only"}

    def validate_selections(self, selections):
        sc = selection_module()
        if isinstance(selections, dict):
            source = "<inline>"
            try:
                text = json.dumps(selections)
            except (TypeError, ValueError) as e:
                raise ToolError(f"inline selections are not JSON-serializable: {e}") from None
            loader = lambda: sc.loads(text, source=source)
        elif isinstance(selections, str) and selections:
            source = os.path.abspath(os.path.expanduser(selections))
            loader = lambda: sc.load(source)
        else:
            raise ToolError("selections must be a file path or an inline object")
        try:
            config = loader()
        except sc.SelectionConfigError as e:
            msg = str(e)
            return {"status": "error", "valid": False, "source": source, "message": msg,
                    "problems": [split_problem(msg, source)]}
        sets = [{"id": s.id, "name": s.name, "parent": s.parent, "derivation": s.derivation, "hists": s.hists,
                 "n_cuts": len(s.cuts)} for s in config]
        return {"status": "ok", "valid": True, "source": source, "n_sets": len(sets), "sets": sets, "problems": []}

    def make_file_list(self, dataset, out_file, max_files=None, overwrite=False, timeout_s=600):
        if not re.fullmatch(r"(mu2e:)?nts\.[A-Za-z0-9_.+-]+\.root", dataset or ""):
            raise ToolError(f"dataset must be an ntuple dataset name nts.<owner>.<desc>.<config>.root, got {dataset!r}")
        if max_files is not None and (not isinstance(max_files, int) or max_files < 1):
            raise ToolError("max_files must be a positive integer")
        out_file = self.out_path(out_file, "out_file")
        if os.path.exists(out_file) and not overwrite:
            raise ToolError(f"out_file {out_file!r} exists (pass overwrite=true to replace it)")
        script = os.path.join(self.cfg.package_dir, "scripts", "make_file_lists.py")
        if not os.path.isfile(script):
            raise ToolError(f"{script} not found")
        scratch = self.state_tmp()
        name = dataset.replace("mu2e:", "", 1)
        try:
            argv = launcher.ops_command(self.cfg, scratch, ["python3", script, "--out-dir", scratch, name])
        except launcher.LaunchError as e:
            raise ToolError(str(e)) from None
        rc, out, timed_out = launcher.run_capture(argv, timeout_s)
        produced = os.path.join(scratch, f"{name}.files")
        try:
            if rc != 0 or not os.path.isfile(produced):
                low = out.lower()
                hint = ""
                if timed_out:
                    hint = f"timed out after {timeout_s} s"
                elif any(k in low for k in ("token", "authent", "401", "login", "credential", "permission denied")):
                    hint = "metacat authentication failed: run getToken / the metacat login in a shell, then retry"
                elif "command not found" in low or "no metacat" in low or "no python3 after" in low:
                    hint = "the metacat client is not available after `muse setup ops`"
                raise ToolError(hint or f"make_file_lists.py failed (exit {rc})", output_tail=out.strip().splitlines()[-8:])
            with open(produced) as f:
                paths = [l.strip() for l in f if l.strip()]
            total = len(paths)
            if max_files:
                paths = paths[:max_files]
            os.makedirs(os.path.dirname(out_file), exist_ok=True)
            with open(out_file, "w") as f:
                f.write("\n".join(paths) + "\n")
        finally:
            shutil.rmtree(scratch, ignore_errors=True)
        info = {"status": "ok", "out_file": out_file, "n_files": len(paths), "n_files_dataset": total}
        m = re.search(r"datasets\.emplace_back\(\w+\s*,\s*\"[^\"]*\"\s*,\s*\"[^\"]*\"\s*,\s*(\d+)\s*,\s*(\d+)\)", out)
        if m:
            info.update(n_events=int(m.group(1)), n_gen=int(m.group(2)))
            info["counts_cover"] = "all files of the dataset" + (" (more than the list written: max_files)" if max_files and total > len(paths) else "")
        info["partial_dataset"] = "PARTIAL" in out
        info["warnings"] = [l.strip() for l in out.splitlines() if "WARNING" in l][:5]
        return info

    def inspect_histograms(self, file, reference="", list_histograms=False, timeout_s=300):
        self._launch_problems()
        path = os.path.abspath(os.path.expanduser(file))
        if not (path.startswith("root://") or os.path.isfile(path)):
            raise ToolError(f"histogram file not found: {path}")
        macro = os.path.join(HELPERS_DIR, "inspect_file.C")
        try:
            call = launcher.macro_call(macro, [path, reference or "", 1 if list_histograms else 0], "inspect_file")
        except launcher.LaunchError as e:
            raise ToolError(str(e)) from None
        scratch = self.state_tmp()
        try:
            argv = launcher.clean_command(self.cfg, scratch, launcher.root_argv(call))
            rc, out, timed_out = launcher.run_capture(argv, timeout_s)
        finally:
            shutil.rmtree(scratch, ignore_errors=True)
        doc = launcher.extract_json_block(out)
        if doc is None:
            tail = out.strip().splitlines()[-8:]
            raise ToolError("timed out" if timed_out else f"inspect_file.C printed no JSON document (exit {rc})",
                            output_tail=tail)
        if not doc.get("ok"):
            raise ToolError(doc.get("error", "inspect failed"))
        return self._shape_inspect(doc)

    @staticmethod
    def _shape_inspect(doc):
        configured = {}
        index = None
        if doc.get("ana_sets"):
            try:
                index = json.loads(doc["ana_sets"])
                configured = {s["id"]: s for s in index.get("sets", [])}
            except ValueError:
                index = None
        sets = []
        for s in doc.get("sets", []):
            row = dict(s)
            c = configured.get(s["id"])
            row["configured"] = c is not None
            if c:
                row.update(name=c.get("name"), parent=c.get("parent"), derivation=c.get("derivation", ""))
            sets.append(row)
        norm = doc.get("norm")
        out = {"status": "ok", "file": doc["file"], "size_bytes": doc.get("size_bytes"), "n_sets": len(sets), "sets": sets,
               "n_configured_sets": len(configured), "has_selection_config": doc.get("has_selection_config", False),
               "selection_index_source": index.get("source") if index else None, "norm": None}
        if norm is not None:
            out["norm"] = {"columns": norm.get("columns", []), "rows": norm.get("rows", []), **norm_summary(norm)}
        else:
            out["norm_missing"] = "no Ana/data/Norm tree in the file"
        if "warning" in doc:
            out["warning"] = doc["warning"]
        return out


# --- registration ---------------------------------------------------------------------------------------------------

def _obj(props, required=()):
    return {"type": "object", "properties": props, "required": list(required), "additionalProperties": False}


def make_server(cfg=None):
    ctx = Context(cfg)
    server = Server("mu2eevtana-mcp", __version__, INSTRUCTIONS)
    server.context = ctx
    server.close_hooks.append(ctx.jobs.settle)
    sel = {"type": ["string", "object"], "description": "path of a JSON selection file, or an inline selection object"}
    server.add_tool("environment", "Which muse environment is configured, package root and version, core budget and state "
                    "directory. check_root=true also runs `root.exe --version` in the job environment.",
                    _obj({"check_root": {"type": "boolean"}, "timeout_s": {"type": "number"}}), ctx.environment)
    server.add_tool("list_analyzers", "Analyzer functions (cnv_ana, ...) and which take a JSON selection file.",
                    _obj({}), ctx.list_analyzers)
    server.add_tool("list_selection_variables", "Variables usable in JSON selection cuts: name, units, meaning, whether "
                    "multi-valued and python-evaluable. Optional substring filter.",
                    _obj({"filter": {"type": "string"}}), ctx.list_selection_variables)
    server.add_tool("validate_selections", "Validate a JSON selection-set file or inline object (schema "
                    "mu2eevtana.selections/1) without ROOT. Invalid input returns valid=false with problems[] naming the key path.",
                    _obj({"selections": sel}, ["selections"]), ctx.validate_selections)
    server.add_tool("make_file_list", "Write an ntuple file list for a dataset (nts.<owner>.<desc>.<config>.root) and report "
                    "N(events)/N(gen) summed over the parent files. Needs a metacat login (getToken).",
                    _obj({"dataset": {"type": "string"}, "out_file": {"type": "string"}, "max_files": {"type": "integer"},
                          "overwrite": {"type": "boolean"}, "timeout_s": {"type": "number"}}, ["dataset", "out_file"]),
                    ctx.make_file_list)
    server.add_tool("inspect_histograms", "Summarize a histogram file: sets and histogram counts, entries of a reference "
                    "histogram per set, the configured-set index, and the Norm tree rows with their flags as read.",
                    _obj({"file": {"type": "string"}, "reference": {"type": "string", "description": "'<type>/<hist>', "
                          "default the first trk histogram"}, "list_histograms": {"type": "boolean"},
                          "timeout_s": {"type": "number"}}, ["file"]), ctx.inspect_histograms)
    from . import kit
    kit.register(server, ctx)
    return server


def main(argv=None):
    parser = argparse.ArgumentParser(prog="mu2eevtana-mcp", description="Mu2eEvtAna stdio MCP server (see docs/mcp.md).")
    parser.add_argument("--version", action="store_true", help="print the version and exit")
    parser.add_argument("--check", action="store_true", help="print the resolved configuration and problems, then exit")
    args = parser.parse_args(argv)
    if args.version:
        print(__version__)
        return 0
    try:
        cfg = Config()
    except ConfigError as e:
        print(f"mu2eevtana-mcp: {e}", file=sys.stderr)
        return 2
    if args.check:
        print(json.dumps(dict(cfg.describe(), problems=cfg.problems()), indent=1))
        return 0
    if cfg.max_cores_note:
        print(f"[evtana_mcp] {cfg.max_cores_note}", file=sys.stderr)
    run_stdio(make_server(cfg))
    return 0
