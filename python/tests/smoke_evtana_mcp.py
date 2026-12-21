#!/usr/bin/env python3
"""REAL smoke test of the MCP server, run by hand (not part of the unit suite): a short histogram job in a real muse
environment, driven over the stdio protocol exactly as an MCP client would.

    python3 smoke_evtana_mcp.py --work-area <built muse work dir> --out-dir <NEW dir> --input <ntuple file> \\
        [--input ...] [--max-entries 10000] [--selections <json>] [--package-dir <Mu2eEvtAna dir whose macros run>]

The work area is only used to set up the environment (`muse setup`). By default the macros run are those of the package that
holds this script; pass --package-dir to run the macros of the work area's own Mu2eEvtAna clone instead. Inputs that are
`root://` URLs need a token (`getToken`). The out dir must not exist yet. One thread; a few minutes at most.
"""
import argparse
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
BIN = os.path.join(REPO, "bin", "mu2eevtana-mcp")


class Client:
    def __init__(self, env):
        self.p = subprocess.Popen([sys.executable, BIN], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, env=env, bufsize=1)
        self.n = 0

    def request(self, method, params=None):
        self.n += 1
        self.p.stdin.write(json.dumps({"jsonrpc": "2.0", "id": self.n, "method": method, "params": params or {}}) + "\n")
        self.p.stdin.flush()
        reply = json.loads(self.p.stdout.readline())
        assert reply["id"] == self.n, reply
        return reply

    def call(self, tool_name, **args):
        r = self.request("tools/call", {"name": tool_name, "arguments": args})
        if "error" in r:
            raise SystemExit(f"{tool_name}: protocol error {r['error']}")
        return r["result"]["structuredContent"], r["result"]["isError"]

    def close(self):
        self.p.stdin.close()
        self.p.wait(timeout=60)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work-area", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--input", action="append", required=True)
    ap.add_argument("--max-entries", type=int, default=10000)
    ap.add_argument("--selections", default=os.path.join(REPO, "data", "selections", "run1a_mumem_example.json"))
    ap.add_argument("--package-dir", default=None)
    ap.add_argument("--timeout", type=float, default=1800)
    a = ap.parse_args()
    out_dir = os.path.abspath(a.out_dir)
    if os.path.exists(out_dir):
        raise SystemExit(f"{out_dir} exists: use a new directory")
    env = {k: os.environ[k] for k in ("HOME", "PATH", "USER", "BEARER_TOKEN_FILE", "XDG_RUNTIME_DIR", "X509_USER_PROXY",
                                      "KRB5CCNAME") if k in os.environ}
    env.update(MU2EEVTANA_MUSE_WORK_AREA=os.path.abspath(a.work_area), MU2EEVTANA_MAX_CORES="1",
               MU2EEVTANA_STATE_DIR=os.path.join(os.path.dirname(out_dir), "mcp_state_" + os.path.basename(out_dir)),
               MU2EEVTANA_WORK_ROOT=os.path.dirname(out_dir))
    if a.package_dir:
        env["MU2EEVTANA_PACKAGE_DIR"] = os.path.abspath(a.package_dir)
    c = Client(env)
    t0 = time.time()
    print("initialize:", c.request("initialize", {"protocolVersion": "2025-06-18", "capabilities": {},
                                                  "clientInfo": {"name": "smoke", "version": "0"}})["result"]["serverInfo"])
    c.request("tools/list")
    environment, _ = c.call("environment", check_root=True)
    print("environment:", json.dumps({k: environment[k] for k in ("mode", "problems", "root_version", "git_describe")}))
    files = [{"name": os.path.basename(f), "uri": f if "://" in f else "file://" + os.path.abspath(f), "kind": "root"} for f in a.input]
    params = {"out_dir": out_dir, "max_entries": a.max_entries, "selections": a.selections, "threads": 1}
    chk, _ = c.call("check", name="smoke.hist", params=params, files=files)
    print("check:", chk)
    if not chk["ok"]:
        c.close()
        raise SystemExit(1)
    print("submit:", c.call("submit", name="smoke.hist", params=params, files=files)[0])
    while True:
        st, _ = c.call("status", handle="smoke.hist")
        if st["state"] != "working":
            break
        if time.time() - t0 > a.timeout:
            c.call("cancel", handle="smoke.hist")
            raise SystemExit("timed out")
        time.sleep(5)
    print("status:", st, f"({time.time() - t0:.0f} s since start)")
    if st["state"] != "completed":
        log = os.path.join(env["MU2EEVTANA_STATE_DIR"], "jobs", "smoke.hist", "job.log")
        print(subprocess.run(["tail", "-n", "25", log], capture_output=True, text=True).stdout)
        c.close()
        raise SystemExit(1)
    res, err = c.call("results", handle="smoke.hist")
    meta = res["metadata"]
    print("metrics:", res["metrics"])
    print("files:", [f["name"] for f in res["files"]])
    print("norm:", json.dumps(meta["norm"]))
    print("notes:", meta["notes"])
    print("n sets:", len(meta["set_ids"]), "ids:", meta["set_ids"])
    ins, _ = c.call("inspect_histograms", file=[f["uri"][7:] for f in res["files"] if f["kind"] == "root"][0])
    print("inspect: n_sets", ins["n_sets"], "configured", ins["n_configured_sets"], "has_selection_config", ins["has_selection_config"])
    for s in ins["sets"][:6] + [x for x in ins["sets"] if x.get("configured")][:6]:
        print("  set", s["id"], s.get("name"), s.get("parent"), s["types"], s.get("reference"), s.get("entries"))
    c.close()
    print(f"total {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
