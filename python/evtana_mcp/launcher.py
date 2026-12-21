"""Builds the clean muse command of a job, starts and kills it (own process group), reads its log.

A job is always `env -i <few variables> bash -c '<setup>; cd <out dir>; exec root.exe -q -b <macro call>'` run by an
outer `bash -c` that records the exit status in an `rc` file (so the status survives a server restart). The server
never imports ROOT and never writes under the package root.
"""
import os
import re
import shlex
import signal
import subprocess

THREAD_VARS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
#: variables of the server's environment handed to a job: identity, and the credentials the xrootd/metacat clients read
PASS_VARS = ("HOME", "USER", "LOGNAME", "LANG", "BEARER_TOKEN_FILE", "BEARER_TOKEN", "X509_USER_PROXY", "KRB5CCNAME",
             "XDG_RUNTIME_DIR", "TMPDIR")
#: never inherited into a job (python environments, pyenv/conda/venv shims): jobs run in the official muse environment
FILTERED_PREFIXES = ("PYENV", "PYTHON", "VIRTUAL_ENV", "CONDA", "PIP_", "MU2EEVTANA_", "OLDPWD", "_")
MARKER_BEGIN = "===MU2EEVTANA_JSON_BEGIN==="
MARKER_END = "===MU2EEVTANA_JSON_END==="


class LaunchError(ValueError):
    pass


def c_string(value, label="argument"):
    """`value` as a C string literal for a ROOT macro call. Backslashes and quotes are escaped; control characters
    (newlines, ...) cannot be passed safely and are refused."""
    if not isinstance(value, str):
        raise LaunchError(f"{label} must be a string, got {type(value).__name__}")
    if any(ord(c) < 32 or ord(c) == 127 for c in value):
        raise LaunchError(f"{label} contains a newline or other control character: {value!r}")
    return '"' + value.replace("\\", "\\\\").replace('"', '\\"') + '"'


def macro_call(macro, args, label="macro"):
    """`<macro>(a, "b", ...)`: ints and bools verbatim, strings through c_string."""
    if any(c in macro for c in " \t\n'\"\\()"):
        raise LaunchError(f"{label} path contains a space, quote, backslash or parenthesis: {macro!r}")
    parts = []
    for i, a in enumerate(args):
        if isinstance(a, bool):
            parts.append("true" if a else "false")
        elif isinstance(a, int):
            parts.append(str(a))
        else:
            parts.append(c_string(a, f"argument {i + 1} of {os.path.basename(macro)}"))
    return f"{macro}({', '.join(parts)})"


def _env_assignments(cfg, environ=None):
    env = dict(cfg.environ if environ is None else environ)
    if cfg.mode == "inherited":
        keep = {k: v for k, v in env.items() if not k.startswith(FILTERED_PREFIXES)}
    else:
        keep = {k: env[k] for k in PASS_VARS if env.get(k)}
        keep.setdefault("HOME", os.path.expanduser("~"))
    for k in THREAD_VARS:
        keep[k] = "1"
    return [f"{k}={v}" for k, v in keep.items()]


def setup_lines(cfg):
    """The bash lines that put root.exe on PATH, for the configured mode."""
    if cfg.mode == "work_area":
        return [f"source {shlex.quote(cfg.mu2e_setup)}",
                f"cd {shlex.quote(cfg.work_area)} || {{ echo 'cannot cd to the muse work area' >&2; exit 3; }}",
                "muse setup"]
    if cfg.mode == "musing":
        return [f"source {shlex.quote(cfg.mu2e_setup)}", "muse setup " + " ".join(shlex.quote(a) for a in cfg.musing_args)]
    if cfg.mode == "inherited":
        return []
    raise LaunchError("; ".join(cfg.problems()) or "no muse environment configured")


def job_script(cfg, cwd, argv):
    """The inner bash script: setup, cd, thread limits, root.exe present, then exec `argv`."""
    lines = setup_lines(cfg)                                   # setup scripts return non-zero: no `set -e`, check below
    lines += [f"cd {shlex.quote(cwd)} || {{ echo 'cannot cd to the output directory' >&2; exit 3; }}",
              "export " + " ".join(f"{k}=1" for k in THREAD_VARS)]
    tool = argv[0]
    lines += [f"command -v {shlex.quote(tool)} >/dev/null 2>&1 || "
              f"{{ echo '{tool} not found on PATH (the muse environment did not provide it)' >&2; exit 4; }}",
              "exec " + shlex.join(argv)]
    return "\n".join(lines)


def clean_command(cfg, cwd, argv, environ=None):
    """argv of the clean command: `env -i <vars> bash -c <script>`."""
    return ["env", "-i"] + _env_assignments(cfg, environ) + ["bash", "-c", job_script(cfg, cwd, argv)]


def root_argv(macro_call_string):
    return ["root.exe", "-q", "-b", macro_call_string]


def ops_command(cfg, cwd, argv):
    """A clean command for tools that need the metacat client: Mu2e setup + `muse setup ops` (no work area needed)."""
    if not os.path.isfile(cfg.mu2e_setup):
        raise LaunchError(f"setup script not found: {cfg.mu2e_setup} (MU2E_SETUP)")
    script = "\n".join([f"source {shlex.quote(cfg.mu2e_setup)}", "muse setup ops",
                        f"cd {shlex.quote(cwd)} || exit 3",
                        f"command -v {shlex.quote(argv[0])} >/dev/null 2>&1 || {{ echo 'no {argv[0]} after muse setup ops' >&2; exit 4; }}",
                        "exec " + shlex.join(argv)])
    keep = [f"{k}={cfg.environ[k]}" for k in PASS_VARS if cfg.environ.get(k)]
    return ["env", "-i"] + keep + ["bash", "-c", script]


def wrapped(argv, rc_file):
    """The outer script text: run `argv`, then record its exit status atomically in `rc_file`."""
    q = shlex.quote
    return f"{shlex.join(argv)}\nrc=$?\necho $rc > {q(rc_file)}.tmp && mv {q(rc_file)}.tmp {q(rc_file)}\n"


def start(argv, rc_file, log_path):
    """Start the job in its own process group (outer bash records the status); returns the Popen."""
    with open(log_path, "ab") as log:
        return subprocess.Popen(["bash", "-c", wrapped(argv, rc_file)], stdin=subprocess.DEVNULL, stdout=log,
                                stderr=subprocess.STDOUT, start_new_session=True, close_fds=True)


def killpg(pid):
    try:
        os.killpg(pid, signal.SIGKILL)
    except (ProcessLookupError, PermissionError):
        pass


def pid_alive(pid):
    """Is `pid` running (a zombie counts as gone)? Works for processes of an earlier server instance."""
    try:
        with open(f"/proc/{pid}/stat") as f:
            return f.read().rsplit(")", 1)[1].split()[0] != "Z"
    except (OSError, IndexError):
        return False


def run_capture(argv, timeout, cwd=None):
    """Run a clean command to completion in its own session; (returncode, combined output, timed_out)."""
    proc = subprocess.Popen(argv, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, cwd=cwd,
                            start_new_session=True, close_fds=True)
    try:
        out, _ = proc.communicate(timeout=timeout)
        return proc.returncode, out.decode("utf-8", "replace"), False
    except subprocess.TimeoutExpired:
        killpg(proc.pid)
        out, _ = proc.communicate()
        return -9, out.decode("utf-8", "replace"), True


def extract_json_block(text):
    """The JSON document printed between the marker lines (the last one if repeated); None if absent."""
    import json
    start = text.rfind(MARKER_BEGIN)
    if start < 0:
        return None
    end = text.find(MARKER_END, start)
    if end < 0:
        return None
    try:
        return json.loads(text[start + len(MARKER_BEGIN):end].strip())
    except ValueError:
        return None


def tail(path, n=20, width=300):
    try:
        with open(path, errors="replace") as f:
            lines = f.read().splitlines()[-n:]
    except OSError:
        return ""
    return "\n".join(l[:width] for l in lines)


#: lines of a log that mean the job failed even if root.exe exited 0 (ROOT macros usually exit 0 after an error)
HARD_PATTERNS = re.compile(r"\*\*\* Break \*\*\*|Segmentation violation|Failed to get token|Auth failed|No protocols left|"
                           r"is neither a known dataset nor an existing file|Selection config file .* not found|"
                           r"Failed to load the selection config|is not registered|not found on PATH|"
                           r"cannot cd to|Requested \d+ parallel")


def log_problem(path):
    """The first line of the log that signals a hard failure, else None."""
    try:
        with open(path, errors="replace") as f:
            for line in f:
                if HARD_PATTERNS.search(line):
                    return line.strip()[:300]
    except OSError:
        pass
    return None
