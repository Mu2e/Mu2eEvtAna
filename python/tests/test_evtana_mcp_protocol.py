"""Protocol tests of the stdio server: a subprocess speaking JSON-RPC lines. No ROOT or muse needed.

    python3 -m unittest discover -s Mu2eEvtAna/python/tests -p 'test_evtana_mcp_*.py'
"""
import json
import os
import subprocess
import sys
import unittest

from evtana_stub import BIN, EXAMPLE_SELECTIONS, StubEnv


def rpc(method, id=None, params=None):
    msg = {"jsonrpc": "2.0", "method": method}
    if id is not None:
        msg["id"] = id
    if params is not None:
        msg["params"] = params
    return json.dumps(msg)


def talk(lines, env):
    """Send the lines, close stdin, return (list of decoded stdout lines, stderr text, returncode)."""
    p = subprocess.run([sys.executable, BIN], input="\n".join(lines) + "\n", capture_output=True, text=True, env=env, timeout=60)
    return [json.loads(l) for l in p.stdout.splitlines()], p.stderr, p.returncode


class ProtocolTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stub = StubEnv()
        cls.env = cls.stub.environ()

    @classmethod
    def tearDownClass(cls):
        cls.stub.close()

    def by_id(self, replies):
        return {r.get("id"): r for r in replies}

    def test_initialize_negotiation_and_listing(self):
        replies, err, rc = talk([
            rpc("initialize", 1, {"protocolVersion": "2025-03-26", "capabilities": {}, "clientInfo": {"name": "t", "version": "0"}}),
            rpc("notifications/initialized"),
            rpc("initialize", 2, {"protocolVersion": "1999-01-01"}),
            rpc("ping", 3),
            rpc("tools/list", 4)], self.env)
        self.assertEqual(rc, 0)
        r = self.by_id(replies)
        self.assertEqual(len(replies), 4, "the notification must not be answered")
        self.assertEqual(r[1]["result"]["protocolVersion"], "2025-03-26")
        self.assertIn("tools", r[1]["result"]["capabilities"])
        self.assertEqual(r[1]["result"]["serverInfo"]["name"], "mu2eevtana-mcp")
        self.assertIn(r[2]["result"]["protocolVersion"], ("2025-06-18", "2025-03-26", "2024-11-05"))
        self.assertEqual(r[3]["result"], {})
        names = {t["name"] for t in r[4]["result"]["tools"]}
        self.assertEqual(names, {"environment", "list_analyzers", "list_selection_variables", "validate_selections",
                                 "make_file_list", "inspect_histograms", "submit", "status", "results", "check",
                                 "describe", "cancel"})
        for t in r[4]["result"]["tools"]:
            self.assertEqual(t["inputSchema"]["type"], "object", t["name"])
            self.assertIn("properties", t["inputSchema"], t["name"])
            self.assertTrue(t["description"], t["name"])
            for req in t["inputSchema"].get("required", []):
                self.assertIn(req, t["inputSchema"]["properties"], t["name"])

    def test_error_mapping(self):
        replies, err, rc = talk(["{not json", "[]", json.dumps({"jsonrpc": "2.0", "id": 5}),
                                 rpc("no/such/method", 6),
                                 rpc("tools/call", 7, {"name": "nope", "arguments": {}}),
                                 rpc("tools/call", 8, {"name": "validate_selections", "arguments": []}),
                                 rpc("tools/call", 9, {"name": "validate_selections", "arguments": {}}),
                                 rpc("tools/call", 10, {"name": "validate_selections", "arguments": {"selections": 3}}),
                                 rpc("tools/call", 11, {"name": "validate_selections", "arguments": {"selections": "x", "bogus": 1}}),
                                 rpc("notifications/something")], self.env)
        self.assertEqual(rc, 0)
        codes = {r.get("id"): r["error"]["code"] for r in replies if "error" in r}
        self.assertIn(-32700, [r["error"]["code"] for r in replies if "error" in r])       # parse error
        self.assertIn(-32600, [r["error"]["code"] for r in replies if "error" in r])       # empty batch / not a request
        self.assertEqual(codes[6], -32601)
        self.assertEqual(codes[7], -32602)
        self.assertEqual(codes[8], -32602)
        r = self.by_id(replies)
        for i in (9, 10, 11):                                                              # tool-level: isError results
            self.assertTrue(r[i]["result"]["isError"], i)
            self.assertEqual(r[i]["result"]["structuredContent"]["status"], "error")
            self.assertIn("message", r[i]["result"]["structuredContent"])

    def test_batch(self):
        replies, _, _ = talk([json.dumps([json.loads(rpc("ping", 1)), json.loads(rpc("notifications/initialized")),
                                          json.loads(rpc("tools/list", 2))])], self.env)
        self.assertEqual(len(replies), 1)
        self.assertEqual([x["id"] for x in replies[0]], [1, 2])

    def test_tool_call_result_shape_and_stdout_clean(self):
        replies, err, rc = talk([
            rpc("tools/call", 1, {"name": "validate_selections", "arguments": {"selections": EXAMPLE_SELECTIONS}}),
            rpc("tools/call", 2, {"name": "list_analyzers", "arguments": {}})], self.env)
        r = self.by_id(replies)
        res = r[1]["result"]
        self.assertFalse(res["isError"])
        self.assertEqual(res["content"][0]["type"], "text")
        self.assertEqual(json.loads(res["content"][0]["text"]), res["structuredContent"])
        self.assertTrue(res["structuredContent"]["valid"])
        self.assertEqual(r[2]["result"]["structuredContent"]["status"], "ok")

    def test_nothing_written_under_package_root(self):
        root = os.path.dirname(os.path.dirname(BIN))
        before = set()
        for d, _, files in os.walk(root):
            if ".git" in d.split(os.sep):
                continue
            before.update(os.path.join(d, f) for f in files)
        talk([rpc("tools/call", 1, {"name": "list_analyzers", "arguments": {}})], self.env)
        after = set()
        for d, _, files in os.walk(root):
            if ".git" in d.split(os.sep):
                continue
            after.update(os.path.join(d, f) for f in files)
        self.assertEqual(after - before, set())

    def test_submit_in_one_server_status_in_the_next(self):
        """Job state is on disk: a second server process sees the job the first one started."""
        import time
        out = os.path.join(self.stub.out_root, "stdio_job")
        lst = os.path.join(self.stub.dir, "l.files")
        open(lst, "w").write("/data/a.root\n")
        call = lambda i, name, args: rpc("tools/call", i, {"name": name, "arguments": args})
        replies, _, _ = talk([call(1, "submit", {"name": "s.1", "params": {"out_dir": out, "file_list": lst}})], self.env)
        self.assertEqual(replies[0]["result"]["structuredContent"], {"handle": "s.1"})
        state = None
        for _ in range(50):
            replies, _, _ = talk([call(1, "status", {"handle": "s.1"})], self.env)
            state = replies[0]["result"]["structuredContent"]["state"]
            if state != "working":
                break
            time.sleep(0.2)
        self.assertEqual(state, "completed")

    def test_cli_flags(self):
        out = subprocess.run([sys.executable, BIN, "--check"], capture_output=True, text=True, env=self.env, timeout=30)
        self.assertEqual(json.loads(out.stdout)["mode"], "work_area")
        bad = subprocess.run([sys.executable, BIN, "--check"], capture_output=True, text=True,
                             env=dict(self.env, MU2EEVTANA_MAX_CORES="many"), timeout=30)
        self.assertEqual(bad.returncode, 2)
        self.assertIn("MU2EEVTANA_MAX_CORES", bad.stderr)


if __name__ == "__main__":
    unittest.main()
