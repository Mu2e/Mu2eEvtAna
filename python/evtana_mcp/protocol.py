"""A minimal MCP server over stdio: JSON-RPC 2.0, one JSON message per line (the MCP stdio transport).

Standard library only. Implements `initialize` (protocol version negotiation, `tools` capability), the
`notifications/initialized` notification, `ping`, `tools/list` and `tools/call`; other notifications are ignored and
other requests get a "method not found" error. Tool failures are results with `isError: true`; protocol problems
(parse error, bad request, unknown method or tool) are JSON-RPC errors. Requests run in threads, so a slow tool never
blocks `ping` or `cancel`. Nothing but protocol messages is written to stdout: `serve` takes the stream explicitly and
`run_stdio` redirects `sys.stdout` to stderr for the rest of the process.
"""
import json
import sys
import threading

SUPPORTED_VERSIONS = ("2025-06-18", "2025-03-26", "2024-11-05")

PARSE_ERROR = -32700
INVALID_REQUEST = -32600
METHOD_NOT_FOUND = -32601
INVALID_PARAMS = -32602
INTERNAL_ERROR = -32603


class ToolError(Exception):
    """A tool failure the caller should see: becomes an `isError` result `{status: "error", message, ...extra}`."""

    def __init__(self, message, **extra):
        super().__init__(message)
        self.message = message
        self.extra = extra


class Tool:
    def __init__(self, name, description, schema, func):
        self.name, self.description, self.schema, self.func = name, description, schema, func

    def listing(self):
        return {"name": self.name, "description": self.description, "inputSchema": self.schema}


_TYPES = {"string": str, "boolean": bool, "object": dict, "array": list}


def _type_ok(value, kind):
    if kind == "integer":
        return isinstance(value, int) and not isinstance(value, bool)
    if kind == "number":
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    if kind == "null":
        return value is None
    return isinstance(value, _TYPES[kind])


def check_arguments(schema, args):
    """Problems of `args` against the (simple) object schema: required keys, unknown keys, top-level types, enums."""
    problems = []
    props = schema.get("properties", {})
    for key in schema.get("required", []):
        if key not in args:
            problems.append(f"missing required argument {key!r}")
    for key, value in args.items():
        if key not in props:
            problems.append(f"unknown argument {key!r} (allowed: {sorted(props)})")
            continue
        kinds = props[key].get("type")
        kinds = [kinds] if isinstance(kinds, str) else (kinds or [])
        if kinds and not any(_type_ok(value, k) for k in kinds):
            problems.append(f"argument {key!r} must be of type {'/'.join(kinds)}, got {type(value).__name__}")
        elif "enum" in props[key] and value not in props[key]["enum"]:
            problems.append(f"argument {key!r} must be one of {props[key]['enum']}")
    return problems


class Server:
    def __init__(self, name, version, instructions=None):
        self.name, self.version, self.instructions = name, version, instructions
        self.tools = {}
        self.close_hooks = []         # called after the input ended and all requests were answered
        self._write_lock = threading.Lock()

    def add_tool(self, name, description, schema, func):
        if name in self.tools:
            raise ValueError(f"tool {name!r} registered twice")
        self.tools[name] = Tool(name, description, schema, func)

    def tool(self, name, description, schema):
        def deco(func):
            self.add_tool(name, description, schema, func)
            return func
        return deco

    # --- message handling ---------------------------------------------------------------------------------------

    def handle(self, msg):
        """One decoded JSON-RPC message -> the response object, or None for a notification."""
        if not isinstance(msg, dict) or msg.get("jsonrpc") != "2.0" or not isinstance(msg.get("method"), str):
            if isinstance(msg, dict) and "id" in msg and ("result" in msg or "error" in msg):
                return None                                    # a response to a request we never send: ignore
            rid = msg.get("id") if isinstance(msg, dict) else None
            return _error(rid, INVALID_REQUEST, "not a JSON-RPC 2.0 request")
        method, rid = msg["method"], msg.get("id")
        is_request = "id" in msg
        params = msg.get("params") or {}
        try:
            if not isinstance(params, dict):
                raise _ProtocolError(INVALID_PARAMS, "params must be an object")
            if method == "initialize":
                result = self._initialize(params)
            elif method == "ping":
                result = {}
            elif method == "tools/list":
                result = {"tools": [t.listing() for t in self.tools.values()]}
            elif method == "tools/call":
                result = self._call(params)
            elif not is_request:
                return None                                    # notifications/initialized, cancelled, ...
            else:
                raise _ProtocolError(METHOD_NOT_FOUND, f"method not found: {method}")
        except _ProtocolError as e:
            return _error(rid, e.code, e.message) if is_request else None
        except Exception as e:                                 # a bug in the server, not in a tool
            return _error(rid, INTERNAL_ERROR, f"{type(e).__name__}: {e}") if is_request else None
        return {"jsonrpc": "2.0", "id": rid, "result": result} if is_request else None

    def _initialize(self, params):
        wanted = params.get("protocolVersion")
        version = wanted if wanted in SUPPORTED_VERSIONS else SUPPORTED_VERSIONS[0]
        out = {"protocolVersion": version, "capabilities": {"tools": {"listChanged": False}},
               "serverInfo": {"name": self.name, "version": self.version}}
        if self.instructions:
            out["instructions"] = self.instructions
        return out

    def _call(self, params):
        name, args = params.get("name"), params.get("arguments")
        tool = self.tools.get(name) if isinstance(name, str) else None
        if tool is None:
            raise _ProtocolError(INVALID_PARAMS, f"unknown tool: {name!r}")
        if args is None:
            args = {}
        if not isinstance(args, dict):
            raise _ProtocolError(INVALID_PARAMS, "arguments must be an object")
        problems = check_arguments(tool.schema, args)
        if problems:
            return _tool_result({"status": "error", "message": "; ".join(problems), "problems": problems}, True)
        try:
            out = tool.func(**args)
            if not isinstance(out, dict):
                raise TypeError(f"tool {name} returned {type(out).__name__}, not an object")
            return _tool_result(out, False)
        except ToolError as e:
            return _tool_result(dict({"status": "error", "message": e.message}, **e.extra), True)
        except Exception as e:                                 # unexpected: report it as a failure of the call
            print(f"[evtana_mcp] tool {name} crashed: {type(e).__name__}: {e}", file=sys.stderr)
            return _tool_result({"status": "error", "message": f"{type(e).__name__}: {e}"}, True)

    # --- transport ----------------------------------------------------------------------------------------------

    def _send(self, out, obj):
        line = json.dumps(obj, separators=(",", ":"), default=str)     # ensure_ascii: never contains a raw newline
        with self._write_lock:
            out.write(line + "\n")
            out.flush()

    def _process_line(self, line, out):
        try:
            msg = json.loads(line)
        except ValueError:
            self._send(out, _error(None, PARSE_ERROR, "parse error"))
            return
        if isinstance(msg, list):                              # a batch (MCP 2025-03-26)
            if not msg:
                self._send(out, _error(None, INVALID_REQUEST, "empty batch"))
                return
            replies = [r for r in (self.handle(m) for m in msg) if r is not None]
            if replies:
                self._send(out, replies)
            return
        reply = self.handle(msg)
        if reply is not None:
            self._send(out, reply)

    def serve(self, stdin, stdout):
        """Read newline-delimited messages until EOF; requests are handled in threads, all finished before returning."""
        threads = []
        for line in stdin:
            line = line.strip()
            if not line:
                continue
            t = threading.Thread(target=self._process_line, args=(line, stdout), daemon=True)
            t.start()
            threads = [x for x in threads if x.is_alive()] + [t]
        for t in threads:
            t.join()
        for hook in self.close_hooks:
            hook()


class _ProtocolError(Exception):
    def __init__(self, code, message):
        super().__init__(message)
        self.code, self.message = code, message


def _error(rid, code, message):
    return {"jsonrpc": "2.0", "id": rid, "error": {"code": code, "message": message}}


def _tool_result(obj, is_error):
    return {"content": [{"type": "text", "text": json.dumps(obj, default=str)}], "structuredContent": obj,
            "isError": is_error}


def run_stdio(server):
    """Serve on the process's stdin/stdout; stray `print`s of the process go to stderr."""
    out = sys.stdout
    sys.stdout = sys.stderr
    server.serve(sys.stdin, out)
