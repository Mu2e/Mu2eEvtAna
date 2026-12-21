"""Mu2eBO evaluator-contract tools (a "kit"): submit / status / results / check / describe / cancel.

One kit job = one histogram job over one sample (the same macro and command as `scripts/make_histograms.C`, see jobs.py).
Contract rules honoured here: the handle returned by `submit` equals the submitted `name`; resubmitting the same name with
the same arguments returns the same handle and different arguments are refused; `status` returns
`{state, message, poll_ms, progress}`; `results` returns `{metrics, files, metadata}` with numeric metrics and FileRefs
`{name, uri, kind}` (`file://` uris); a declared metric the job could not produce is left out, which fails the Mu2eBO step.

Params of `submit` are listed by `describe` (jobs.PARAMS). Declared metrics: `nseen`, `naccept`, `norm_ok`.
  nseen, naccept   Norm tree counts summed over its rows; absent if the tree lacks them
  norm_ok          1 only if the Norm flags ngen_ok and proc_ok (and live_ok when params.livetime_required is true, for
                   cosmic samples) are 1 in every row; 0 if a flag is 0 or missing. Never inferred from the entry count.
  ngen, nproc      extra metrics, present only when their flag is 1 (otherwise see metadata)
The Norm counts cover the files and entries read: with max_entries the counts are those of the whole files of which entries
were read, so scale by nseen / nproc before using ngen or livetime (metadata says so).
"""
import json
import os
import re

from . import __version__, launcher
from .jobs import METRICS, PARAMS, RequestError, STATES, output_files, plan_request
from .protocol import ToolError
from .tools import norm_summary

_FILE_KINDS = {".root": "root", ".json": "json", ".txt": "text", ".log": "text", ".files": "text"}


def file_ref(path, base):
    ext = os.path.splitext(path)[1].lower()
    return {"name": os.path.relpath(path, base), "uri": "file://" + os.path.abspath(path), "kind": _FILE_KINDS.get(ext, "file")}


def _guard(fn):
    def run(*a, **k):
        try:
            return fn(*a, **k)
        except (RequestError, launcher.LaunchError) as e:
            raise ToolError(str(e)) from None
    run.__doc__ = fn.__doc__
    return run


def metrics_from_norm(rows, columns, livetime_required):
    """(metrics, summary) from Norm rows as read; see the module docstring for the rules."""
    summ = norm_summary({"rows": rows, "columns": columns})
    totals, flags = summ["totals"], summ["flags"]
    metrics = {}
    for key in ("nseen", "naccept"):
        if key in totals:
            metrics[key] = float(totals[key])
    ok = flags.get("ngen_ok") is True and flags.get("proc_ok") is True
    if livetime_required:
        ok = ok and flags.get("live_ok") is True
    metrics["norm_ok"] = 1.0 if ok else 0.0
    if flags.get("ngen_ok") is True and "ngen" in totals:
        metrics["ngen"] = float(totals["ngen"])
    if flags.get("proc_ok") is True and "nproc" in totals:
        metrics["nproc"] = float(totals["nproc"])
    return metrics, summ


def register(server, ctx):
    jobs, cfg = ctx.jobs, ctx.cfg

    def inspected(job, path):
        """inspect_histograms of an output file, cached next to the job state (valid while the file is unchanged)."""
        cache = os.path.join(jobs.job_dir(job["name"]), "inspect_" + re.sub(r"[^A-Za-z0-9_.-]", "_", os.path.basename(path)) + ".json")
        if os.path.isfile(cache) and os.path.getmtime(cache) >= os.path.getmtime(path):
            with open(cache) as f:
                return json.load(f)
        doc = ctx.inspect_histograms(path)
        tmp = cache + ".tmp"
        with open(tmp, "w") as f:
            json.dump(doc, f)
        os.replace(tmp, cache)
        return doc

    @_guard
    def submit(name, params, files=None, inputs=None):
        return jobs.submit(name, params, files, inputs)

    @_guard
    def status(handle):
        return jobs.status(handle)

    @_guard
    def cancel(handle):
        return jobs.cancel(handle)

    @_guard
    def results(handle):
        job = jobs.load(handle)
        state, message = jobs.state(job)
        if state != "completed":
            raise ToolError(f"{handle!r} is {state}, not completed" + (f": {message}" if message else ""))
        plan = job["plan"]
        outs = output_files(plan)
        docs, rows, columns = [], [], []
        for path in outs:
            doc = inspected(job, path)
            docs.append(doc)
            if doc.get("norm"):
                rows += doc["norm"]["rows"]
                columns += [c for c in doc["norm"]["columns"] if c not in columns]
        metrics, summ = metrics_from_norm(rows, columns, plan["livetime_required"])
        notes = []
        if not rows:
            notes.append("no Norm tree rows in the output: nseen/naccept absent and norm_ok = 0")
        elif summ["flags"].get("ngen_ok") is None:
            notes.append("the Norm tree has no ngen_ok/proc_ok flags (an ntuple without the subrun tree?): norm_ok = 0")
        if plan["max_entries"] > 0:
            notes.append(f"max_entries={plan['max_entries']}: if it stopped before the end of the input, the Norm counts still cover the whole files "
                         "read, scale ngen and livetime by nseen/nproc before using them")
        base = plan["out_dir"]
        refs = [file_ref(p, base) for p in outs]
        extra = [os.path.join(base, n) for n in ("selections.json", "input_files.files")]
        refs += [file_ref(p, base) for p in extra if os.path.isfile(p)]
        log = os.path.join(jobs.job_dir(handle), "job.log")
        if os.path.isfile(log):
            refs.append(file_ref(log, os.path.dirname(log)))
        sets = sorted({s["id"] for d in docs for s in d.get("sets", [])})
        metadata = {"analyzer": plan["analyzer"], "mode": plan["mode"], "name_tag": plan["name_tag"],
                    "max_entries": plan["max_entries"], "threads": plan["threads"], "out_dir": base,
                    "livetime_required": plan["livetime_required"], "input": plan["input"],
                    "norm": {"flags": summ["flags"], "totals": summ["totals"], "n_rows": summ["n_rows"]},
                    "set_ids": sets, "inspect": docs, "notes": notes, "server_version": __version__}
        return {"metrics": metrics, "files": refs, "metadata": json.loads(json.dumps(metadata, default=str))}

    @_guard
    def check(name, params=None, files=None, inputs=None):
        files, inputs, params = list(files or []), list(inputs or []), dict(params or {})
        old = None
        path = os.path.join(jobs.job_dir(name), "job.json")
        if os.path.isfile(path):
            with open(path) as f:
                old = json.load(f)
        request = {"name": name, "params": params, "files": files, "inputs": inputs}
        if old is not None:
            if {k: old.get(k) for k in request} != request:
                return {"ok": False, "message": f"{name!r} was already submitted with different params, files or inputs"}
            return {"ok": True, "message": "already submitted with the same arguments"}
        try:
            plan = plan_request(name, params, files, inputs, cfg)
        except RequestError as e:
            return {"ok": False, "message": str(e)}
        problems = list(cfg.problems())
        sel = plan["selections"]
        if sel:
            res = ctx.validate_selections(sel["path"] if "path" in sel else sel["inline"])
            if not res["valid"]:
                problems.append("invalid selections: " + res["message"])
        inp = plan["input"]
        if inp["kind"] == "file_list" and not os.path.isfile(inp["value"]):
            problems.append(f"file list not found: {inp['value']}")
        if inp["kind"] == "files":
            missing = [p for p in inp["paths"] if "://" not in p and not os.path.isfile(p)]
            if missing:
                problems.append(f"input file(s) not found: {missing[:3]}")
        if inp["kind"] == "dataset":
            datasets_c = os.path.join(cfg.package_dir, "scripts", "datasets.C")
            try:
                with open(datasets_c) as f:
                    known = f'"{inp["value"]}"' in f.read()
            except OSError:
                known = False
            if not known:
                problems.append(f"dataset {inp['value']!r} is not listed in {datasets_c}")
        out = plan["out_dir"]
        if os.path.exists(out):
            if not os.path.isdir(out) or os.listdir(out):
                problems.append(f"out_dir {out!r} exists and is not an empty directory")
        else:
            parent = out
            while not os.path.exists(parent):
                parent = os.path.dirname(parent)
            if not os.access(parent, os.W_OK):
                problems.append(f"cannot create out_dir {out!r}: {parent!r} is not writable")
        if ctx.budget.total < plan["threads"]:
            problems.append(f"threads={plan['threads']} exceeds the core budget {ctx.budget.total}")
        return {"ok": not problems, "message": "; ".join(problems)}

    @_guard
    def describe(params=None):
        out = {"params": sorted(PARAMS), "metrics": list(METRICS), "accepts_lists": False,
               "param_help": PARAMS, "states": list(STATES)}
        sel = (params or {}).get("selections")
        if sel:
            res = ctx.validate_selections(sel)
            if res["valid"]:
                out["selection_sets"] = res["sets"]
            else:
                out["selection_problems"] = res["problems"]
        return out

    obj = lambda props, req=(): {"type": "object", "properties": props, "required": list(req), "additionalProperties": False}
    refs = {"type": "array", "items": {"type": "object"}, "description": "Mu2eBO FileRefs {name, uri, kind}"}
    server.add_tool("submit", "Mu2eBO contract: start a histogram job over one sample (async). The handle equals `name`; "
                    "the same name with the same arguments is idempotent, different arguments are refused. params: "
                    + "; ".join(f"{k}: {v}" for k, v in PARAMS.items()),
                    obj({"name": {"type": "string"}, "params": {"type": "object"}, "files": refs, "inputs": refs},
                        ["name", "params"]), submit)
    server.add_tool("status", "Mu2eBO contract: {state: working|completed|failed|cancelled, message, poll_ms, progress}.",
                    obj({"handle": {"type": "string"}}, ["handle"]), status)
    server.add_tool("results", "Mu2eBO contract: {metrics, files, metadata} of a completed job: nseen, naccept, norm_ok "
                    "(and ngen, nproc when their Norm flags are 1), the histogram file as a FileRef, and the "
                    "inspect_histograms summary (sets, Norm rows and flags) in metadata.",
                    obj({"handle": {"type": "string"}}, ["handle"]), results)
    server.add_tool("check", "Mu2eBO contract: cheap pre-flight of a submit: muse environment, analyzer, selections, "
                    "inputs, out_dir, core budget. Returns {ok, message}.",
                    obj({"name": {"type": "string"}, "params": {"type": "object"}, "files": refs, "inputs": refs}, ["name"]),
                    check)
    server.add_tool("describe", "Mu2eBO contract: parameter and metric names (accepts_lists=false); with params.selections "
                    "also the sets/regions that selection file will produce.",
                    obj({"params": {"type": "object"}}), describe)
    server.add_tool("cancel", "Mu2eBO contract: kill the job's process group; returns {state}.",
                    obj({"handle": {"type": "string"}}, ["handle"]), cancel)
