"""Tests of config, command construction, sandbox and the interactive tools. No ROOT or muse needed."""
import copy
import json
import os
import re
import shlex
import stat
import tempfile
import threading
import time
import unittest

from evtana_stub import EXAMPLE_SELECTIONS, REPO, StubEnv

from evtana_mcp import launcher
from evtana_mcp.config import Config, CoreBudget, check_output_path
from evtana_mcp.jobs import ANALYZERS, RequestError, plan_request
from evtana_mcp.protocol import ToolError
from evtana_mcp.tools import Context, selection_module


class ValidateSelectionsTest(unittest.TestCase):
    def setUp(self):
        self.stub = StubEnv()
        self.ctx = Context(Config(self.stub.environ()))
        with open(EXAMPLE_SELECTIONS) as f:
            self.good = json.loads(re.sub(r"^\s*//.*$", "", f.read(), flags=re.M))

    def tearDown(self):
        self.stub.close()

    def test_example_file_is_valid(self):
        r = self.ctx.validate_selections(EXAMPLE_SELECTIONS)
        self.assertTrue(r["valid"], r)
        self.assertEqual(r["status"], "ok")
        self.assertGreater(r["n_sets"], 10)
        self.assertTrue(any(s["parent"] is not None for s in r["sets"]))
        self.assertEqual(r["problems"], [])

    def test_inline_object(self):
        r = self.ctx.validate_selections(self.good)
        self.assertTrue(r["valid"])
        self.assertEqual(r["source"], "<inline>")

    def _invalid(self, doc, fragment, path_fragment):
        r = self.ctx.validate_selections(doc)
        self.assertFalse(r["valid"], r)
        self.assertEqual(r["status"], "error")
        self.assertIn(fragment, r["message"])
        self.assertTrue(r["problems"])
        self.assertIn(path_fragment, r["problems"][0]["path"], r["problems"])

    def test_unknown_key_names_the_path(self):
        bad = copy.deepcopy(self.good)
        bad["sets"][0]["bogus"] = 1
        self._invalid(bad, 'unknown key "bogus"', "sets[0]")

    def test_unknown_variable_names_the_cut(self):
        bad = copy.deepcopy(self.good)
        bad["cuts"]["electron"] = {"var": "trk.nonsense", "gt": 1}
        self._invalid(bad, "unknown variable", "electron")

    def test_duplicate_id_and_schema(self):
        bad = copy.deepcopy(self.good)
        bad["sets"][1]["id"] = bad["sets"][0]["id"]
        self._invalid(bad, "duplicate id", "sets[1]")
        bad = copy.deepcopy(self.good)
        bad["schema"] = "other/1"
        self._invalid(bad, "unsupported schema", "top level")

    def test_files_missing_and_bad_json(self):
        r = self.ctx.validate_selections("/nonexistent/sel.json")
        self.assertFalse(r["valid"])
        self.assertIn("Unable to open", r["message"])
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
            f.write('{"schema": ')
        try:
            r = self.ctx.validate_selections(f.name)
        finally:
            os.unlink(f.name)
        self.assertFalse(r["valid"])
        self.assertIn("JSON syntax error", r["message"])

    def test_bad_argument_type(self):
        with self.assertRaises(ToolError):
            self.ctx.validate_selections("")


class ListingTest(unittest.TestCase):
    def setUp(self):
        self.stub = StubEnv()
        self.ctx = Context(Config(self.stub.environ()))

    def tearDown(self):
        self.stub.close()

    def test_variables_match_the_parser_table(self):
        sc = selection_module()
        r = self.ctx.list_selection_variables()
        self.assertEqual([v["name"] for v in r["variables"]], [v.name for v in sc.VARIABLES])
        f = self.ctx.list_selection_variables(filter="CRV")
        self.assertTrue(f["variables"])
        self.assertTrue(all("crv" in v["name"].lower() or "crv" in v["description"].lower() for v in f["variables"]))
        self.assertTrue(next(v for v in r["variables"] if v["name"] == "crv.dt")["multi"])

    def test_analyzer_table_matches_functions_C(self):
        with open(os.path.join(REPO, "scripts", "functions.C")) as f:
            text = f.read()
        registry = dict(re.findall(r'\{"(\w+)"\s*,\s*\{"([\w:]+)"', text))
        self.assertEqual({k: v["class"] for k, v in ANALYZERS.items()}, registry)
        # selections support = the class overrides SetSelectionConfig
        overriding = set()
        for fn in os.listdir(os.path.join(REPO, "src")):
            if fn.endswith(".cc"):
                with open(os.path.join(REPO, "src", fn)) as f:
                    overriding.update(re.findall(r"bool (\w+)::SetSelectionConfig", f.read()))
        for name, info in ANALYZERS.items():
            cls = info["class"].split("::")[-1]
            self.assertEqual(info["selections"], cls in overriding, name)
        listed = {a["name"] for a in self.ctx.list_analyzers()["analyzers"]}
        self.assertEqual(listed, set(registry))

    def test_environment(self):
        e = self.ctx.environment()
        self.assertEqual(e["mode"], "work_area")
        self.assertEqual(e["max_cores"], 4)
        self.assertEqual(e["problems"], [])
        self.assertEqual(e["package_root"], REPO)
        e = self.ctx.environment(check_root=True)          # runs the stub root.exe --version
        self.assertEqual(e["root_check"]["returncode"], 0)


class ConfigTest(unittest.TestCase):
    def test_modes(self):
        s = StubEnv()
        self.addCleanup(s.close)
        self.assertEqual(Config(s.environ()).mode, "work_area")
        env = s.environ(MU2EEVTANA_MUSING="AnalysisMDC2025 v02_05_00")
        self.assertEqual(Config(env).mode, "work_area")            # a work area wins
        del env["MU2EEVTANA_MUSE_WORK_AREA"]
        self.assertEqual(Config(env).mode, "musing")
        del env["MU2EEVTANA_MUSING"]
        self.assertEqual(Config(env).mode, "none")
        self.assertTrue(any("no muse environment" in p for p in Config(env).problems()))
        env.update(MUSE_WORK_DIR="/w", PATH=os.path.join(s.stub, "bin") + os.pathsep + env["PATH"])
        self.assertEqual(Config(env).mode, "inherited")

    def test_core_cap_and_errors(self):
        c = Config({"MU2EEVTANA_MAX_CORES": "64"})
        self.assertEqual(c.max_cores, 20)
        self.assertIn("hard cap", c.max_cores_note)
        self.assertEqual(Config({}).max_cores, 4)
        from evtana_mcp.config import ConfigError
        for bad in ("0", "-2", "x"):
            with self.assertRaises(ConfigError):
                Config({"MU2EEVTANA_MAX_CORES": bad})

    def test_state_dir_default_follows_xdg_and_home(self):
        self.assertEqual(Config({"XDG_STATE_HOME": "/s"}).state_dir, "/s/mu2eevtana-mcp")
        self.assertTrue(Config({}).state_dir.endswith("/.local/state/mu2eevtana-mcp"))


class SandboxTest(unittest.TestCase):
    def test_escapes_are_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            root = os.path.realpath(d)
            self.assertEqual(check_output_path(os.path.join(root, "a", "b"), root), os.path.join(root, "a", "b"))
            for bad in (os.path.join(root, "..", "x"), os.path.join(root, "a", "..", "..", "x"), "/tmp/elsewhere_xyz", "rel/../../x"):
                with self.assertRaises(ValueError, msg=bad):
                    check_output_path(bad, root)
            os.symlink("/tmp", os.path.join(root, "link"))
            with self.assertRaises(ValueError):
                check_output_path(os.path.join(root, "link", "x"), root)         # symlink leaving the root
            with self.assertRaises(ValueError):
                check_output_path(root + "_sibling", root)                       # prefix but not inside
            self.assertEqual(check_output_path(root, root), root)
            with self.assertRaises(ValueError):
                check_output_path("", root)

    def test_no_root_means_no_restriction_but_dotdot_still_refused(self):
        self.assertEqual(check_output_path("/a/b", None), "/a/b")
        with self.assertRaises(ValueError):
            check_output_path("/a/../b", None)

    def test_plan_request_applies_the_sandbox(self):
        s = StubEnv()
        self.addCleanup(s.close)
        cfg = Config(s.environ(MU2EEVTANA_WORK_ROOT=s.out_root))
        ok = plan_request("n", {"out_dir": s.out("o"), "file_list": "/x.files"}, [], [], cfg)
        self.assertEqual(ok["out_dir"], s.out("o"))
        with self.assertRaises(RequestError):
            plan_request("n", {"out_dir": os.path.join(s.out_root, "..", "o"), "file_list": "/x.files"}, [], [], cfg)
        with self.assertRaises(RequestError):
            plan_request("n", {"out_dir": "/tmp/not_in_root", "file_list": "/x.files"}, [], [], cfg)

    def test_make_file_list_output_is_sandboxed(self):
        s = StubEnv()
        self.addCleanup(s.close)
        ctx = Context(Config(s.environ(MU2EEVTANA_WORK_ROOT=s.out_root)))
        with self.assertRaises(ToolError):
            ctx.make_file_list("nts.mu2e.X.Y.root", "/tmp/escape.files")
        with self.assertRaises(ToolError):
            ctx.make_file_list("not-a-dataset", s.out("a.files"))


class CoreBudgetTest(unittest.TestCase):
    def test_budget(self):
        b = CoreBudget(2)
        self.assertEqual(b.acquire(1, 1), 1)
        self.assertEqual(b.acquire(1, 1), 1)
        t0 = time.time()
        self.assertEqual(b.acquire(1, 0.3), 0)                       # full: waits, then gives up
        self.assertGreaterEqual(time.time() - t0, 0.25)
        got = []
        t = threading.Thread(target=lambda: got.append(b.acquire(1, 5)))
        t.start()
        time.sleep(0.2)
        b.release(1)
        t.join(5)
        self.assertEqual(got, [1])
        self.assertEqual(b.acquire(3, 1), 0)                         # more than the whole budget: never granted
        self.assertEqual(b.used, 2)


class CommandTest(unittest.TestCase):
    def setUp(self):
        self.s = StubEnv()
        self.addCleanup(self.s.close)
        self.argv = ["root.exe", "-q", "-b", 'x.C(1, "a b", 2)']

    def script(self, cmd):
        self.assertEqual(cmd[:2], ["env", "-i"])
        i = cmd.index("bash")
        self.assertEqual(cmd[i + 1], "-c")
        return cmd[2:i], cmd[i + 2]

    def test_work_area_mode(self):
        cfg = Config(self.s.environ(BEARER_TOKEN_FILE="/tok", PYENV_ROOT="/py", PYTHONPATH="/pp", SECRET_THING="s"))
        env, script = self.script(launcher.clean_command(cfg, "/out dir", self.argv))
        names = [e.split("=")[0] for e in env]
        for k in ("HOME", "BEARER_TOKEN_FILE", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
            self.assertIn(k, names)
        for k in ("PYENV_ROOT", "PYTHONPATH", "SECRET_THING", "PATH"):
            self.assertNotIn(k, names)
        lines = script.splitlines()
        self.assertEqual(lines[0], f"source {shlex.quote(self.s.setup)}")
        self.assertTrue(lines[1].startswith(f"cd {shlex.quote(self.s.work_area)} ||"))
        self.assertEqual(lines[2], "muse setup")
        self.assertIn("cd '/out dir' ||", lines[3])
        self.assertTrue(lines[4].startswith("export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1"))
        self.assertEqual(lines[-1], "exec " + shlex.join(self.argv))
        self.assertEqual(shlex.split(lines[-1])[1:], self.argv)           # the macro call survives quoting exactly
        self.assertNotIn("set -e", script)

    def test_musing_mode(self):
        env = self.s.environ(MU2EEVTANA_MUSING="AnalysisMDC2025 v02_05_00")
        del env["MU2EEVTANA_MUSE_WORK_AREA"]
        cfg = Config(env)
        _, script = self.script(launcher.clean_command(cfg, "/out", self.argv))
        lines = script.splitlines()
        self.assertEqual(lines[0], f"source {shlex.quote(self.s.setup)}")
        self.assertEqual(lines[1], "muse setup AnalysisMDC2025 v02_05_00")
        self.assertNotIn(self.s.work_area, script)
        self.assertEqual(lines[2], "cd /out || { echo 'cannot cd to the output directory' >&2; exit 3; }")

    def test_inherited_mode(self):
        env = self.s.environ(MUSE_WORK_DIR="/w", PYENV_ROOT="/py", VIRTUAL_ENV="/v", MY_VAR="keep",
                             PATH=os.path.join(self.s.stub, "bin") + os.pathsep + "/usr/bin")
        del env["MU2EEVTANA_MUSE_WORK_AREA"]
        cfg = Config(env)
        self.assertEqual(cfg.mode, "inherited")
        e, script = self.script(launcher.clean_command(cfg, "/out", self.argv))
        names = [x.split("=")[0] for x in e]
        self.assertIn("PATH", names)
        self.assertIn("MUSE_WORK_DIR", names)
        self.assertIn("MY_VAR", names)
        for k in ("PYENV_ROOT", "VIRTUAL_ENV", "MU2EEVTANA_STATE_DIR"):
            self.assertNotIn(k, names)
        self.assertNotIn("source", script)
        self.assertNotIn("muse setup", script.replace("(the muse environment", ""))

    def test_no_environment_refuses(self):
        with self.assertRaises(launcher.LaunchError):
            launcher.clean_command(Config({}), "/out", self.argv)

    def test_argument_escaping(self):
        self.assertEqual(launcher.c_string('a"b\\c'), '"a\\"b\\\\c"')
        for bad in ("a\nb", "a\rb", "a\x00b", "a\x1bb"):
            with self.assertRaises(launcher.LaunchError):
                launcher.c_string(bad)
        with self.assertRaises(launcher.LaunchError):
            launcher.macro_call("/p/with space/m.C", [1])
        call = launcher.macro_call("/p/m.C", [1, 'we"ird', True, -1, "x y"])
        self.assertEqual(call, '/p/m.C(1, "we\\"ird", true, -1, "x y")')
        cfg = Config(self.s.environ())
        for field, value in (("dataset", "a\nb"), ("name_tag", "t'ag"), ("file_list", "l\nist")):
            params = {"out_dir": self.s.out("o")}
            params[field] = value
            if field != "dataset" and field != "file_list":
                params["dataset"] = "d"
            with self.assertRaises(RequestError, msg=field):
                plan_request("n", params, [], [], cfg)
        # a path with a quote, a space and a dollar sign survives the shell quoting and the C literal
        weird = "/tmp/it's a $dir/x.files"
        plan = plan_request("n", {"out_dir": self.s.out("o"), "file_list": weird}, [], [], cfg)
        from evtana_mcp.jobs import macro_args
        call = macro_args(plan, None, None, "/m.C")
        argv = launcher.clean_command(cfg, plan["out_dir"], launcher.root_argv(call))
        exec_line = argv[-1].splitlines()[-1]
        self.assertEqual(shlex.split(exec_line)[-1], call)
        self.assertIn(weird, call)


class PlanTest(unittest.TestCase):
    def setUp(self):
        self.s = StubEnv()
        self.addCleanup(self.s.close)
        self.cfg = Config(self.s.environ())

    def plan(self, params, files=None, inputs=None, name="n"):
        return plan_request(name, params, files, inputs, self.cfg)

    def test_defaults_and_inputs(self):
        p = self.plan({"out_dir": self.s.out("o"), "dataset": "cele1b1s5r0101"})
        self.assertEqual((p["analyzer"], p["mode"], p["threads"], p["max_entries"]), ("cnv_ana", 1, 1, 100000))
        self.assertEqual(p["name_tag"], "n")
        refs = [{"name": "a", "uri": "file:///data/a.root", "kind": "root"}, {"name": "b", "uri": "root://h//b.root", "kind": "root"}]
        p = self.plan({"out_dir": self.s.out("o")}, files=refs[:1], inputs=refs[1:], name="cfg.step")
        self.assertEqual(p["input"], {"kind": "files", "paths": ["/data/a.root", "root://h//b.root"]})
        self.assertEqual(p["name_tag"], "cfg_step")

    def test_all_entries_only_when_explicit(self):
        self.assertEqual(self.plan({"out_dir": self.s.out("o"), "dataset": "d", "max_entries": 0})["max_entries"], -1)
        self.assertEqual(self.plan({"out_dir": self.s.out("o"), "dataset": "d", "max_entries": -1})["max_entries"], -1)

    def test_refusals(self):
        base = {"out_dir": self.s.out("o"), "dataset": "d"}
        cases = [({"dataset": "d"}, "out_dir"), (dict(base, typo=1), "unknown parameter"),
                 ({"out_dir": self.s.out("o")}, "exactly one input"), (dict(base, file_list="/f"), "exactly one input"),
                 (dict(base, analyzer="nope"), "unknown analyzer"), (dict(base, threads=99), "core budget"),
                 (dict(base, threads=0), "at least 1"), (dict(base, mode="x"), "integer"),
                 (dict(base, analyzer="run1b_ana", selections="s.json"), "takes no selection"),
                 (dict(base, timeout_s=-1), "timeout_s"), (dict(base, livetime_required="yes"), "livetime_required")]
        for params, fragment in cases:
            with self.assertRaises(RequestError, msg=fragment) as cm:
                self.plan(params)
            self.assertIn(fragment, str(cm.exception))

    def test_inline_selections_are_kept(self):
        p = self.plan({"out_dir": self.s.out("o"), "dataset": "d", "selections": {"schema": "x"}})
        self.assertEqual(p["selections"], {"inline": {"schema": "x"}})


if __name__ == "__main__":
    unittest.main()
