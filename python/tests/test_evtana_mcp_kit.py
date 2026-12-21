"""Kit (Mu2eBO contract) tests: submit -> status -> results with a STUB launcher (a fake root.exe, no muse or ROOT)."""
import json
import os
import time
import unittest

from evtana_stub import EXAMPLE_SELECTIONS, NORM_OK, NORM_OLD, StubEnv

from evtana_mcp.config import Config
from evtana_mcp.protocol import ToolError
from evtana_mcp.tools import Context, make_server

CONTRACT_STATES = ("working", "completed", "failed", "cancelled")


def tool(server, name):
    return server.tools[name].func


class KitBase(unittest.TestCase):
    def setUp(self):
        self.s = StubEnv()
        self.addCleanup(self.s.close)
        self.start()

    def start(self, **extra):
        self.server = make_server(Config(self.s.environ(**extra)))
        self.ctx = self.server.context
        self.submit, self.status, self.results = (tool(self.server, n) for n in ("submit", "status", "results"))
        self.check, self.describe, self.cancel = (tool(self.server, n) for n in ("check", "describe", "cancel"))

    def params(self, name, **kw):
        p = {"out_dir": self.s.out(name), "file_list": os.path.join(self.s.dir, "in.files"), "max_entries": 10000}
        p.update(kw)
        return p

    def wait(self, handle, want=("completed", "failed", "cancelled"), timeout=30):
        t0 = time.time()
        while time.time() - t0 < timeout:
            st = self.status(handle)
            self.assertIn(st["state"], CONTRACT_STATES)
            if st["state"] in want:
                return st
            time.sleep(0.1)
        self.fail(f"{handle} still {st}")

    @property
    def infile(self):
        path = os.path.join(self.s.dir, "in.files")
        with open(path, "w") as f:
            f.write("/data/a.root\n")
        return path


class FlowTest(KitBase):
    def test_full_flow_with_contract_shapes(self):
        self.infile
        self.s.set_inspect(NORM_OK)
        r = self.submit("study.hist", self.params("study.hist"))
        self.assertEqual(r, {"handle": "study.hist"})                       # handle == name
        st = self.wait("study.hist")
        self.assertEqual(st["state"], "completed", st)
        self.assertEqual(set(st), {"state", "message", "poll_ms", "progress"})
        self.assertIsInstance(st["poll_ms"], int)
        self.assertIsNone(st["progress"])
        res = self.results("study.hist")
        self.assertEqual(set(res), {"metrics", "files", "metadata"})
        for k in ("nseen", "naccept", "norm_ok"):                           # every declared metric present
            self.assertIn(k, res["metrics"])
        self.assertEqual(res["metrics"]["nseen"], 2000.0)
        self.assertEqual(res["metrics"]["naccept"], 1700.0)
        self.assertEqual(res["metrics"]["norm_ok"], 1.0)
        self.assertEqual(res["metrics"]["ngen"], 8000.0)
        for v in res["metrics"].values():
            self.assertIsInstance(v, float)
        for ref in res["files"]:
            self.assertTrue(ref["name"] and ref["kind"] and ref["uri"].startswith("file://"))
        hist = [f for f in res["files"] if f["kind"] == "root"]
        self.assertEqual([f["name"] for f in hist], ["ConvAna.cnv_ana.study_hist.m1.root"])
        self.assertTrue(os.path.isfile(hist[0]["uri"][len("file://"):]))
        self.assertEqual(res["metadata"]["norm"]["flags"]["ngen_ok"], True)
        self.assertEqual(res["metadata"]["set_ids"], [75])
        self.assertTrue(any("max_entries" in n for n in res["metadata"]["notes"]))
        json.dumps(res)
        # the job ran in out_dir, one thread, with a clean environment, and the macro call is what was asked for
        calls = [c for c in self.s.calls() if "make_histograms" in c["argv"][-1]]
        self.assertEqual(len(calls), 1)
        c = calls[0]
        self.assertEqual(c["cwd"], self.s.out("study.hist"))
        self.assertEqual(c["env"]["OPENBLAS_NUM_THREADS"], "1")
        self.assertIsNone(c["env"]["PYENV_ROOT"])
        self.assertEqual(c["argv"][:2], ["-q", "-b"])
        self.assertTrue(c["argv"][-1].endswith(
            f'make_histograms.C(1, "{os.path.join(self.s.dir, "in.files")}", 1, "cnv_ana", 1, 10000, "study_hist", "", "")'))

    def test_generated_inputs_and_inline_selections(self):
        sel = {"schema": "mu2eevtana.selections/1", "cuts": {"c": {"var": "trk.p", "gt": 90}},
               "sets": [{"id": 1, "name": "s", "cuts": ["c"]}]}
        files = [{"name": "a", "uri": "file:///data/a.root", "kind": "root"}]
        inputs = [{"name": "b", "uri": "root://x.y//b.root", "kind": "root"}]
        self.submit("g", {"out_dir": self.s.out("g"), "selections": sel}, files, inputs)
        self.assertEqual(self.wait("g")["state"], "completed")
        with open(os.path.join(self.s.out("g"), "input_files.files")) as f:
            self.assertEqual(f.read().split(), ["/data/a.root", "root://x.y//b.root"])
        with open(os.path.join(self.s.out("g"), "selections.json")) as f:
            self.assertEqual(json.load(f), sel)
        call = self.s.calls()[0]["argv"][-1]
        self.assertIn(os.path.join(self.s.out("g"), "input_files.files"), call)
        self.assertIn(os.path.join(self.s.out("g"), "selections.json"), call)

    def test_selection_path_is_passed_absolute(self):
        self.infile
        self.submit("p", self.params("p", selections=EXAMPLE_SELECTIONS))
        self.wait("p")
        self.assertTrue(self.s.calls()[0]["argv"][-1].endswith(f'"{EXAMPLE_SELECTIONS}")'))

    def test_failures_are_reported(self):
        self.infile
        for flag, fragment in (("fail=fail", "status 7"), ("fail=break", "Break"), ("noout=1", "without a histogram file")):
            name, val = flag.split("=")
            for fn in ("fail", "noout", "sleep"):
                p = os.path.join(self.s.stub, fn)
                if os.path.exists(p):
                    os.remove(p)
            self.s.set_flag(name, val)
            h = "bad_" + name + val
            self.submit(h, self.params(h))
            st = self.wait(h)
            self.assertEqual(st["state"], "failed", st)
            self.assertIn(fragment, st["message"])
            with self.assertRaises(ToolError):
                self.results(h)

    def test_results_before_completion_and_unknown_handle(self):
        self.infile
        self.s.set_flag("sleep", "3")
        self.submit("slow", self.params("slow"))
        self.assertEqual(self.status("slow")["state"], "working")
        with self.assertRaises(ToolError):
            self.results("slow")
        self.cancel("slow")
        with self.assertRaises(ToolError):
            self.status("nonexistent")


class NormRulesTest(KitBase):
    def run_job(self, name, norm, **kw):
        self.infile
        self.s.set_inspect(norm)
        self.submit(name, self.params(name, **kw))
        self.assertEqual(self.wait(name)["state"], "completed")
        return self.results(name)

    def test_old_ntuple_without_flags_is_not_norm_ok(self):
        res = self.run_job("old", NORM_OLD)
        self.assertEqual(res["metrics"]["norm_ok"], 0.0)
        self.assertNotIn("ngen", res["metrics"])                           # never offered without its flag
        self.assertEqual(res["metrics"]["nseen"], 2000.0)
        self.assertIsNone(res["metadata"]["norm"]["flags"]["ngen_ok"])
        self.assertTrue(any("no ngen_ok" in n for n in res["metadata"]["notes"]))

    def test_flag_zero_and_livetime_required(self):
        bad = json.loads(json.dumps(NORM_OK))
        bad["rows"][0]["proc_ok"] = 0
        res = self.run_job("p0", bad)
        self.assertEqual(res["metrics"]["norm_ok"], 0.0)
        self.assertNotIn("nproc", res["metrics"])
        self.assertEqual(res["metrics"]["ngen"], 8000.0)
        res = self.run_job("nolive", NORM_OK)                              # live_ok = 0 does not matter for non-cosmic
        self.assertEqual(res["metrics"]["norm_ok"], 1.0)
        res = self.run_job("cosmic", NORM_OK, livetime_required=True)
        self.assertEqual(res["metrics"]["norm_ok"], 0.0)
        live = json.loads(json.dumps(NORM_OK))
        live["rows"][0].update(live_ok=1, livetime=12.5)
        res = self.run_job("cosmic2", live, livetime_required=True)
        self.assertEqual(res["metrics"]["norm_ok"], 1.0)

    def test_missing_norm_tree_leaves_counts_absent(self):
        res = self.run_job("nonorm", None)
        self.assertEqual(res["metrics"], {"norm_ok": 0.0})                 # nseen/naccept absent: Mu2eBO fails the step
        self.assertTrue(any("no Norm tree" in n for n in res["metadata"]["notes"]))

    def test_rows_are_summed_and_flags_must_hold_in_every_row(self):
        two = json.loads(json.dumps(NORM_OK))
        two["rows"].append(dict(two["rows"][0], proc_ok=0))
        res = self.run_job("merged", two)
        self.assertEqual(res["metrics"]["nseen"], 4000.0)
        self.assertEqual(res["metrics"]["norm_ok"], 0.0)


class IdempotencyTest(KitBase):
    def test_resubmit_same_and_different(self):
        self.infile
        self.s.set_flag("sleep", "2")
        p = self.params("same")
        self.assertEqual(self.submit("same", p), {"handle": "same"})
        self.assertEqual(self.submit("same", dict(p)), {"handle": "same"})
        with self.assertRaises(ToolError) as cm:
            self.submit("same", dict(p, mode=2))
        self.assertIn("different", str(cm.exception))
        with self.assertRaises(ToolError):
            self.submit("same", p, files=[{"name": "a", "uri": "file:///a.root", "kind": "root"}])
        self.wait("same")
        self.assertEqual(len([c for c in self.s.calls() if "make_histograms" in c["argv"][-1]]), 1)   # ran once
        self.assertEqual(self.submit("same", p), {"handle": "same"})                                    # still idempotent when done

    def test_out_dir_must_be_new_or_empty(self):
        self.infile
        os.makedirs(self.s.out("used"))
        open(os.path.join(self.s.out("used"), "f"), "w").close()
        with self.assertRaises(ToolError):
            self.submit("u", self.params("used"))
        os.makedirs(self.s.out("empty"))
        self.submit("e", self.params("empty"))
        self.assertEqual(self.wait("e")["state"], "completed")

    def test_weird_names_get_safe_state_dirs(self):
        self.infile
        self.submit("../../etc/x y", self.params("w1"))
        self.assertTrue(os.path.realpath(self.ctx.jobs.job_dir("../../etc/x y")).startswith(self.s.state))
        self.assertEqual(self.wait("../../etc/x y")["state"], "completed")


class RestartAndCancelTest(KitBase):
    def test_state_survives_a_server_restart(self):
        self.infile
        self.s.set_inspect(NORM_OK)
        self.submit("done", self.params("done"))
        self.assertEqual(self.wait("done")["state"], "completed")
        self.s.set_flag("sleep", "30")
        self.submit("run", self.params("run"))
        for _ in range(100):
            if self.ctx.jobs.load("run").get("pid"):
                break
            time.sleep(0.1)
        pid = self.ctx.jobs.load("run")["pid"]
        self.start()                                                        # a new server instance on the same state dir
        self.assertEqual(self.status("done")["state"], "completed")
        self.assertEqual(self.status("run")["state"], "working")
        self.assertEqual(self.results("done")["metrics"]["nseen"], 2000.0)
        self.assertEqual(self.submit("done", self.params("done")), {"handle": "done"})
        self.assertEqual(self.cancel("run"), {"state": "cancelled"})
        self.assertEqual(self.status("run")["state"], "cancelled")
        time.sleep(0.5)
        self.assertFalse(os.path.exists(f"/proc/{pid}") and open(f"/proc/{pid}/stat").read().rsplit(")", 1)[1].split()[0] != "Z")

    def test_killed_job_without_exit_status_fails_with_log_tail(self):
        self.infile
        self.s.set_flag("sleep", "30")
        self.submit("k", self.params("k"))
        for _ in range(100):
            if self.ctx.jobs.load("k").get("pid"):
                break
            time.sleep(0.1)
        os.killpg(self.ctx.jobs.load("k")["pid"], 9)                        # as a host reboot / OOM would
        self.start()
        st = self.wait("k", want=("failed",))
        self.assertIn("without an exit status", st["message"])

    def test_cancel_a_queued_job_and_core_budget(self):
        self.infile
        self.start(MU2EEVTANA_MAX_CORES="1")
        self.s.set_flag("sleep", "30")
        self.submit("first", self.params("first"))
        for _ in range(100):
            if self.ctx.jobs.load("first").get("pid"):
                break
            time.sleep(0.1)
        self.submit("second", self.params("second"))
        time.sleep(0.5)
        st = self.status("second")
        self.assertEqual(st["state"], "working")
        self.assertIn("queued", st["message"])
        self.assertIsNone(self.ctx.jobs.load("second").get("pid"))
        self.assertEqual(self.cancel("second"), {"state": "cancelled"})
        self.assertEqual(self.cancel("first"), {"state": "cancelled"})
        self.assertEqual(self.cancel("first"), {"state": "cancelled"})

    def test_cancel_of_finished_job_reports_its_state(self):
        self.infile
        self.submit("fin", self.params("fin"))
        self.wait("fin")
        self.assertEqual(self.cancel("fin"), {"state": "completed"})


class CheckDescribeTest(KitBase):
    def test_check(self):
        self.infile
        ok = self.check("c", self.params("c"))
        self.assertEqual(ok, {"ok": True, "message": ""})
        for params, fragment in (
                (dict(self.params("c"), file_list="/no/such.files"), "file list not found"),
                (dict(self.params("c"), analyzer="x"), "unknown analyzer"),
                (dict(self.params("c"), selections="/no/sel.json"), "invalid selections"),
                (dict(self.params("c"), threads=9), "core budget"),
                ({"file_list": self.infile}, "out_dir"),
                (dict(self.params("c"), dataset="no_such_dataset"), "exactly one input")):
            params = {k: v for k, v in params.items() if v is not None}
            r = self.check("c", params)
            self.assertFalse(r["ok"], fragment)
            self.assertIn(fragment, r["message"])
        r = self.check("c", {"out_dir": self.s.out("c"), "dataset": "no_such_dataset"})
        self.assertFalse(r["ok"])
        self.assertIn("not listed", r["message"])
        r = self.check("c", dict(self.params("c"), selections=EXAMPLE_SELECTIONS))
        self.assertTrue(r["ok"], r)
        os.makedirs(self.s.out("busy"))
        open(os.path.join(self.s.out("busy"), "f"), "w").close()
        self.assertFalse(self.check("c", self.params("busy"))["ok"])
        self.assertTrue(self.check("c", {"out_dir": self.s.out("c"), "dataset": "cele1b1s5r0101"})["ok"])

    def test_check_reports_a_missing_muse_environment(self):
        env = self.s.environ()
        del env["MU2EEVTANA_MUSE_WORK_AREA"]
        self.server = make_server(Config(env))
        r = tool(self.server, "check")("c", {"out_dir": self.s.out("c"), "dataset": "cele1b1s5r0101"})
        self.assertFalse(r["ok"])
        self.assertIn("no muse environment", r["message"])

    def test_check_of_existing_submission(self):
        self.infile
        self.submit("x", self.params("x"))
        self.assertTrue(self.check("x", self.params("x"))["ok"])
        self.assertFalse(self.check("x", self.params("x", mode=3))["ok"])
        self.wait("x")

    def test_describe(self):
        d = self.describe()
        self.assertEqual(d["metrics"], ["nseen", "naccept", "norm_ok"])
        self.assertFalse(d["accepts_lists"])
        for k in ("analyzer", "selections", "out_dir", "max_entries", "threads", "file_list", "dataset", "livetime_required"):
            self.assertIn(k, d["params"])
        self.assertTrue(all(isinstance(x, str) for x in d["params"] + d["metrics"]))
        d = self.describe({"selections": EXAMPLE_SELECTIONS})
        self.assertGreater(len(d["selection_sets"]), 10)
        d = self.describe({"selections": "/no/such.json"})
        self.assertIn("selection_problems", d)
        self.assertNotIn("selection_sets", d)


if __name__ == "__main__":
    unittest.main()
