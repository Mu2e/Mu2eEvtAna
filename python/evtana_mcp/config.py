"""Server configuration from environment variables, the core budget and the output sandbox. See docs/mcp.md.

Nothing here refers to a user, a clone name or a work area: the package root comes from this file's location, and
everything else from the variables below or from tool arguments.
"""
import os
import shlex
import shutil
import threading
import time

DEFAULT_MU2E_SETUP = "/cvmfs/mu2e.opensciencegrid.org/setupmu2e-art.sh"
DEFAULT_MAX_CORES = 4
HARD_MAX_CORES = 20

#: .../<package root>/python/evtana_mcp/config.py -> <package root>
PACKAGE_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.realpath(__file__))))
HELPERS_DIR = os.path.join(os.path.dirname(os.path.realpath(__file__)), "helpers")

ENV_VARS = {
    "MU2EEVTANA_MUSE_WORK_AREA": "a muse work directory with a build: jobs run `cd <dir>; muse setup`",
    "MU2EEVTANA_MUSING": "a musing spec such as 'AnalysisMDC2025 v02_05_00': jobs run `muse setup <spec>` (no work area given)",
    "MU2E_SETUP": f"Mu2e setup script (default {DEFAULT_MU2E_SETUP})",
    "MU2EEVTANA_STATE_DIR": "job state and logs (default $XDG_STATE_HOME or ~/.local/state, plus /mu2eevtana-mcp)",
    "MU2EEVTANA_WORK_ROOT": "if set, every output path must be inside this directory",
    "MU2EEVTANA_MAX_CORES": f"core budget of all jobs of this server (default {DEFAULT_MAX_CORES}, hard cap {HARD_MAX_CORES})",
    "MU2EEVTANA_PACKAGE_DIR": "advanced: the Mu2eEvtAna directory whose scripts/ and data/ the jobs use (default: this package)",
}


class ConfigError(ValueError):
    pass


def _clean(environ, name):
    value = (environ.get(name) or "").strip()
    return value or None


class Config:
    """The resolved configuration. `mode` is one of work_area, musing, inherited, none."""

    def __init__(self, environ=None):
        env = dict(os.environ if environ is None else environ)
        self.environ = env
        self.package_root = PACKAGE_ROOT
        self.package_dir = os.path.abspath(os.path.expanduser(_clean(env, "MU2EEVTANA_PACKAGE_DIR") or PACKAGE_ROOT))
        self.mu2e_setup = _clean(env, "MU2E_SETUP") or DEFAULT_MU2E_SETUP
        self.work_area = _clean(env, "MU2EEVTANA_MUSE_WORK_AREA")
        if self.work_area:
            self.work_area = os.path.abspath(os.path.expanduser(self.work_area))
        self.musing = _clean(env, "MU2EEVTANA_MUSING")
        if self.work_area:
            self.mode = "work_area"
        elif self.musing:
            self.mode = "musing"
        elif env.get("MUSE_WORK_DIR") and shutil.which("root.exe", path=env.get("PATH", "")):
            self.mode = "inherited"
        else:
            self.mode = "none"
        state = _clean(env, "MU2EEVTANA_STATE_DIR")
        if not state:
            base = _clean(env, "XDG_STATE_HOME") or os.path.join(os.path.expanduser("~"), ".local", "state")
            state = os.path.join(base, "mu2eevtana-mcp")
        self.state_dir = os.path.abspath(os.path.expanduser(state))
        root = _clean(env, "MU2EEVTANA_WORK_ROOT")
        self.work_root = os.path.realpath(os.path.abspath(os.path.expanduser(root))) if root else None
        self.max_cores_note = ""
        raw = _clean(env, "MU2EEVTANA_MAX_CORES")
        cores = DEFAULT_MAX_CORES
        if raw is not None:
            try:
                cores = int(raw)
            except ValueError:
                raise ConfigError(f"MU2EEVTANA_MAX_CORES must be an integer, got {raw!r}") from None
            if cores < 1:
                raise ConfigError(f"MU2EEVTANA_MAX_CORES must be at least 1, got {cores}")
            if cores > HARD_MAX_CORES:
                self.max_cores_note = f"MU2EEVTANA_MAX_CORES={cores} lowered to the hard cap {HARD_MAX_CORES}"
                cores = HARD_MAX_CORES
        self.max_cores = cores

    @property
    def musing_args(self):
        return shlex.split(self.musing) if self.musing else []

    def problems(self):
        """What stops a job from starting (empty if the muse environment is resolvable)."""
        out = []
        if self.mode == "none":
            out.append("no muse environment configured: set MU2EEVTANA_MUSE_WORK_AREA (a built work area) or "
                       "MU2EEVTANA_MUSING (e.g. 'AnalysisMDC2025 v02_05_00'), or start the server from an already "
                       "set up muse environment (MUSE_WORK_DIR set and root.exe on PATH)")
        if self.mode in ("work_area", "musing") and not os.path.isfile(self.mu2e_setup):
            out.append(f"setup script not found: {self.mu2e_setup} (MU2E_SETUP)")
        if self.mode == "work_area" and not os.path.isdir(self.work_area):
            out.append(f"MU2EEVTANA_MUSE_WORK_AREA is not a directory: {self.work_area}")
        if not os.path.isfile(os.path.join(self.package_dir, "scripts", "make_histograms.C")):
            out.append(f"scripts/make_histograms.C not found under {self.package_dir}")
        if any(c in self.package_dir for c in " \t\n'\"\\"):
            out.append(f"the package directory path contains a space, quote or backslash: {self.package_dir!r}")
        return out

    def describe(self):
        return {"mode": self.mode, "work_area": self.work_area, "musing": self.musing, "mu2e_setup": self.mu2e_setup,
                "package_root": self.package_root, "package_dir": self.package_dir, "state_dir": self.state_dir,
                "work_root": self.work_root, "max_cores": self.max_cores, "max_cores_note": self.max_cores_note}


def check_output_path(path, work_root, label="path"):
    """The absolute, symlink-resolved form of an output path; refused if `work_root` is set and the path leaves it.

    A literal `..` component is refused whether or not it stays inside: a sandbox check should not depend on it.
    """
    if not isinstance(path, str) or not path.strip():
        raise ValueError(f"{label} must be a non-empty string")
    if "\x00" in path:
        raise ValueError(f"{label} contains a NUL byte")
    path = os.path.expanduser(path)
    if ".." in path.replace("\\", "/").split("/"):
        raise ValueError(f"{label} {path!r}: '..' components are not allowed")
    full = os.path.realpath(os.path.abspath(path))
    if work_root:
        root = os.path.realpath(work_root)
        if full != root and not full.startswith(root + os.sep):
            raise ValueError(f"{label} {full!r} is outside the work root {root!r} (MU2EEVTANA_WORK_ROOT)")
    return full


class CoreBudget:
    """Cores in use by the jobs of this server process; `acquire` waits for a free share (jobs are queued, not refused)."""

    def __init__(self, total):
        self.total = total
        self.used = 0
        self._cond = threading.Condition()

    def acquire(self, cores, timeout):
        cores = max(1, int(cores))
        if cores > self.total:
            return 0
        deadline = time.time() + timeout
        with self._cond:
            while self.used + cores > self.total:
                left = deadline - time.time()
                if left <= 0 or not self._cond.wait(left):
                    if self.used + cores > self.total:
                        return 0
            self.used += cores
            return cores

    def release(self, cores):
        with self._cond:
            self.used = max(0, self.used - cores)
            self._cond.notify_all()

    def free(self):
        with self._cond:
            return self.total - self.used
