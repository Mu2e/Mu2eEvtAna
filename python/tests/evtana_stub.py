"""Shared helpers of the evtana_mcp tests: paths, and a stub muse environment with a fake `root.exe` (no muse, no ROOT)."""
import json
import os
import stat
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
PYDIR = os.path.dirname(HERE)
REPO = os.path.dirname(PYDIR)
sys.path.insert(0, PYDIR)
BIN = os.path.join(REPO, "bin", "mu2eevtana-mcp")
EXAMPLE_SELECTIONS = os.path.join(REPO, "data", "selections", "run1a_mumem_example.json")

ROOT_STUB = r'''#!/usr/bin/env python3
"""fake root.exe: records the call, then writes a tiny output (make_histograms) or prints canned JSON (inspect_file)."""
import json, os, re, sys, time
stub = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
call = sys.argv[-1]
with open(os.path.join(stub, "calls.log"), "a") as f:
    f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd(), "env": {k: os.environ.get(k) for k in
            ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "PYENV_ROOT", "PYTHONPATH")}}) + "\n")
def flag(name):
    p = os.path.join(stub, name)
    return open(p).read().strip() if os.path.exists(p) else None
print("Welcome to fake ROOT")
if "inspect_file" in call:
    doc = flag("inspect.json") or json.dumps({"ok": True, "file": "x", "sets": [], "norm": None})
    print("noise before\n===MU2EEVTANA_JSON_BEGIN===\n" + doc + "\n===MU2EEVTANA_JSON_END===\nnoise after")
    sys.exit(0)
m = re.search(r'\(1, "((?:[^"\\]|\\.)*)", (-?\d+), "(\w+)", (\d+), (-?\d+), "([^"]*)", "([^"]*)", "((?:[^"\\]|\\.)*)"\)$', call)
if not m:
    print("fake root: cannot parse the call", call); sys.exit(0)
dataset, mode, func, threads, nent, tag = m.group(1), m.group(2), m.group(3), m.group(4), m.group(5), m.group(6)
if flag("sleep"):
    time.sleep(float(flag("sleep")))
if flag("fail"):
    print("*** Break *** segmentation violation" if flag("fail") == "break" else "fake failure"); sys.exit(0 if flag("fail") == "break" else 7)
if flag("noout"):
    print("ran without output"); sys.exit(0)
cls = {"cnv_ana": "ConvAna", "mu2e_ana": "Mu2eEvtAna", "rmc_ana": "RMCAna", "run1b_ana": "Run1BAna"}[func]
open(f"{cls}.{func}.{tag}.m{mode}.root", "w").write("stub histogram file\n")
print(f"Processing input {dataset} with name tag {tag}; threads {threads}; max_entries {nent}")
'''

SETUP_STUB = '''# fake setupmu2e-art.sh: defines `muse` and puts the fake root.exe on PATH
muse() { echo "fake muse $*"; }
export PATH="{stub}/bin:$PATH"
'''

NORM_OK = {"columns": ["ngen", "ngen_ok", "nntuple", "nseen", "npresel", "naccept", "nneg", "nproc", "proc_ok", "livetime", "live_ok"],
           "rows": [{"ngen": 8000, "ngen_ok": 1, "nntuple": 8000, "nseen": 2000, "npresel": 2000, "naccept": 1700, "nneg": 0,
                     "nproc": 8000, "proc_ok": 1, "livetime": 0, "live_ok": 0}]}
NORM_OLD = {"columns": ["ngen", "nntuple", "nseen", "npresel", "naccept", "nneg"],
            "rows": [{"ngen": 8212, "nntuple": 8212, "nseen": 2000, "npresel": 2000, "naccept": 1714, "nneg": 0}]}


def inspect_doc(norm, path="x.root"):
    return {"ok": True, "file": path, "size_bytes": 12, "sets": [{"id": 75, "types": {"evt": 3, "trk": 5}, "reference": "trk/obs",
            "entries": 1700, "integral": 1700}], "norm": norm, "has_selection_config": False}


class StubEnv:
    """A temp dir with the fake root.exe, setup script and a fake work area; `environ()` gives the server environment."""

    def __init__(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="evtana_stub_")
        self.dir = os.path.realpath(self.tmp.name)
        self.stub = os.path.join(self.dir, "stub")
        os.makedirs(os.path.join(self.stub, "bin"))
        exe = os.path.join(self.stub, "bin", "root.exe")
        with open(exe, "w") as f:
            f.write(ROOT_STUB)
        os.chmod(exe, os.stat(exe).st_mode | stat.S_IXUSR)
        self.setup = os.path.join(self.stub, "setup.sh")
        with open(self.setup, "w") as f:
            f.write(SETUP_STUB.replace("{stub}", self.stub))
        self.work_area = os.path.join(self.dir, "work_area")
        self.state = os.path.join(self.dir, "state")
        self.out_root = os.path.join(self.dir, "out")
        for d in (self.work_area, self.out_root):
            os.makedirs(d)

    def environ(self, **extra):
        env = {"HOME": self.dir, "PATH": os.environ.get("PATH", "/usr/bin:/bin"), "MU2E_SETUP": self.setup,
               "MU2EEVTANA_MUSE_WORK_AREA": self.work_area, "MU2EEVTANA_STATE_DIR": self.state}
        env.update(extra)
        return env

    def set_flag(self, name, text):
        with open(os.path.join(self.stub, name), "w") as f:
            f.write(text)

    def set_inspect(self, norm):
        self.set_flag("inspect.json", json.dumps(inspect_doc(norm)))

    def calls(self):
        path = os.path.join(self.stub, "calls.log")
        if not os.path.exists(path):
            return []
        with open(path) as f:
            return [json.loads(l) for l in f]

    def out(self, name):
        return os.path.join(self.out_root, name)

    def close(self):
        self.tmp.cleanup()
