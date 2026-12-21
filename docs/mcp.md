# Mu2eEvtAna MCP server

`bin/mu2eevtana-mcp` lets an agent (Claude Code, ...) or a [Mu2eBO](https://github.com/Mu2e/Mu2eBO) workflow run the
**histogramming stage** of an analysis without hand-written commands:

```
EventNtuple files --[ Mu2eEvtAna MCP (muse env) ]--> histogram files + Norm info --[ Mu2eStat MCP (Combine env) ]--> limits
```

It wraps what already exists (`scripts/make_histograms.C`, the JSON selection sets, `scripts/make_file_lists.py`,
`python/selection_config.py`); it adds no physics and no analysis code. The two stages exchange ROOT files and JSON only.
Design and requirements: [mcp_design.md](mcp_design.md).

## Why a stdlib-only server

muse's Python, pyenv `rootana` and a cvmfs musing's Python have no `fastmcp` or `mcp` package, and nothing should have to be
installed to use the package. The server is a small JSON-RPC 2.0 implementation of the MCP stdio transport
(`initialize`, `ping`, `tools/list`, `tools/call`; newline-delimited messages) in `python/evtana_mcp/protocol.py`. It runs under
any Python >= 3.9, never imports ROOT, and launches jobs as `bash -c` commands in a clean environment. Only protocol
messages go to stdout; diagnostics go to stderr.

## Setup

The server finds the package from its own location, so the same file works from a clone in a work area and from a read-only
(cvmfs) install in a musing. **Nothing is written under the package directory**: outputs go to the `out_dir` you give, job
state and logs to `MU2EEVTANA_STATE_DIR`.

Choose where jobs get their muse environment with environment variables of the server process:

| Variable | Meaning |
|---|---|
| `MU2EEVTANA_MUSE_WORK_AREA` | a built muse work directory: jobs run `cd <dir>; muse setup` |
| `MU2EEVTANA_MUSING` | a musing spec, e.g. `AnalysisMDC2025 v02_05_00`: jobs run `muse setup <spec>` (used when no work area is given) |
| `MU2E_SETUP` | Mu2e setup script (default `/cvmfs/mu2e.opensciencegrid.org/setupmu2e-art.sh`) |
| `MU2EEVTANA_STATE_DIR` | job state and logs (default `$XDG_STATE_HOME`, else `~/.local/state`, plus `/mu2eevtana-mcp`) |
| `MU2EEVTANA_WORK_ROOT` | if set, every output path (`out_dir`, `out_file`) must be inside it; `..` components and symlinks that leave it are refused |
| `MU2EEVTANA_MAX_CORES` | core budget over all jobs of the server (default 4, hard cap 20); a job's `threads` count against it |
| `MU2EEVTANA_PACKAGE_DIR` | advanced: use the `scripts/` and `data/` of another Mu2eEvtAna directory (default: the package the server lives in) |

With neither a work area nor a musing, the server falls back to the environment it was started in (`MUSE_WORK_DIR` set and
`root.exe` on `PATH`); the job then gets that environment minus Python-environment variables (`PYENV*`, `PYTHON*`,
`VIRTUAL_ENV`, `CONDA*`). `environment` and `mu2eevtana-mcp --check` report which of the three is in use and any problem.

In every mode a job is `env -i HOME=... <token variables> bash -c 'source <MU2E_SETUP>; <muse setup>; cd <out_dir>; exec root.exe -q -b <macro call>'`
(`OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=MKL_NUM_THREADS=1`), in its own process group. xrootd inputs need a token: run `getToken`
before starting the server (`BEARER_TOKEN_FILE`, `XDG_RUNTIME_DIR`, `X509_USER_PROXY` and `KRB5CCNAME` are passed to jobs).

### Claude Code (`.mcp.json`)

Work area (a clone of Mu2eEvtAna inside a built muse work directory):

```json
{"mcpServers": {"mu2eevtana": {
  "command": "<muse work area>/Mu2eEvtAna/bin/mu2eevtana-mcp",
  "env": {"MU2EEVTANA_MUSE_WORK_AREA": "<muse work area>",
          "MU2EEVTANA_WORK_ROOT": "<scratch or data directory for outputs>",
          "MU2EEVTANA_STATE_DIR": "<state directory>"}}}}
```

Musing (the package installed with the musing; no work area):

```json
{"mcpServers": {"mu2eevtana": {
  "command": "<musing install directory>/Mu2eEvtAna/bin/mu2eevtana-mcp",
  "env": {"MU2EEVTANA_MUSING": "AnalysisMDC2025 v02_05_00",
          "MU2EEVTANA_WORK_ROOT": "<scratch or data directory for outputs>"}}}}
```

If `bin/mu2eevtana-mcp` is not executable where it is installed, use `"command": "python3", "args": ["<path>/bin/mu2eevtana-mcp"]`.

### Mu2eBO (`kits.toml`)

The same server is a Mu2eBO native contract kit. Add an entry next to the other kits (use Mu2eBO's `kits.toml` key set;
`${...}` tokens are resolved from the environment that starts Mu2eBO):

```toml
[evtana]
command = ["${MU2EEVTANA_DIR}/bin/mu2eevtana-mcp"]
check = true
# executors, poll_s, timeouts, ...: as for the other kits
env = { MU2EEVTANA_MUSE_WORK_AREA = "${MU2EEVTANA_WORK_AREA}", MU2EEVTANA_WORK_ROOT = "${STUDY_DATA_DIR}" }
```

A study then has `evtana` steps (one per sample: `files` = ntuple FileRefs, `fixed` = `{analyzer, selections, max_entries, ...}`,
`out_dir` a per-step directory) and a Mu2eStat step whose `files_from` lists them: the histogram files in each step's
`results.files` are the Combine step's inputs. The two kits run in different environments (muse and Combine), which is the
point of having two servers. The handle of a step is its name; `norm_ok` and the other metrics are readable by objectives.

## Tools

Every tool returns a JSON object (MCP `structuredContent`, also as text). A tool failure is an `isError` result
`{status: "error", message, ...}`; protocol problems are JSON-RPC errors.

### Interactive (no job)

| Tool | Does |
|---|---|
| `environment(check_root?)` | configured muse source (`work_area`, `musing`, `inherited`, `none`), problems, package root and `git describe`, core budget and state dir; `check_root` also runs `root.exe --version` in the job environment |
| `list_analyzers()` | `mu2e_ana`, `cnv_ana`, `rmc_ana`, `run1b_ana` and which take a JSON selection file (only `cnv_ana`) |
| `list_selection_variables(filter?)` | the variables of JSON cuts: name, units, meaning, `multi` (needs `quant`), `python` |
| `validate_selections(selections)` | schema check of a selection file path or an inline object (no ROOT). Valid: `{valid: true, sets: [...]}`. Invalid: a normal result with `valid: false`, `message` and `problems: [{path, message}]` naming the key path |
| `make_file_list(dataset, out_file, max_files?, overwrite?)` | writes an ntuple file list for `nts.<owner>.<desc>.<config>.root` and reports N(events), N(gen) of the parent files; runs `make_file_lists.py` after `muse setup ops`; needs a metacat login (`getToken`), and says so when authentication fails. The counts always cover the whole dataset, also with `max_files` |
| `inspect_histograms(file, reference?, list_histograms?)` | runs `python/evtana_mcp/helpers/inspect_file.C` in the muse environment: sets (`Ana/Hist/<type>_<id>`), entries and integral of a reference histogram per set (default: the first `trk` histogram), the configured-set index (`Ana/sets`: names, parents, derivation), and the `Norm` rows with their flags exactly as stored |

### Asynchronous (the Mu2eBO contract)

| Tool | Does |
|---|---|
| `submit(name, params, files?, inputs?)` | starts one histogram job (one sample); returns `{handle}` with `handle == name`. The same name with the same arguments returns the same handle; different arguments are refused |
| `status(handle)` | `{state: working|completed|failed|cancelled, message, poll_ms, progress}` (`progress` is always `null`) |
| `results(handle)` | `{metrics, files, metadata}` (below) |
| `check(name, params, files?, inputs?)` | pre-flight `{ok, message}`: muse environment resolvable, analyzer, selections valid, inputs exist (a `dataset` must be listed in `scripts/datasets.C`), `out_dir` new or empty and creatable, inside the work root, threads within the budget |
| `describe(params?)` | `{params, metrics, accepts_lists: false, param_help}`; with `params.selections` also the sets and regions the file produces |
| `cancel(handle)` | kills the job's process group; `{state}` |

`submit` params (flat, unknown names are refused):

| Param | Meaning |
|---|---|
| `out_dir` | **required.** Output directory, new or empty |
| input | exactly one of `file_list` (a file with one ntuple path or `root://` URL per line), `dataset` (a key of `scripts/datasets.C`), or the `files`/`inputs` FileRefs (written to `<out_dir>/input_files.files`; `file://` becomes a path, `root://` is unchanged) |
| `analyzer` | default `cnv_ana` |
| `selections` | a JSON selection file path, or an inline object (written to `<out_dir>/selections.json` after validation); `cnv_ana` only |
| `mode` | default 1 (part of the output file name) |
| `threads` | default 1; reserves that many cores of `MU2EEVTANA_MAX_CORES` (jobs queue for the budget) |
| `max_entries` | default 100000; `-1` or `0` means all entries and only if given explicitly |
| `name_tag` | output name tag; default: the handle with unsafe characters replaced by `_` |
| `timeout_s` | default 3600 |
| `livetime_required` | `true` for a cosmic sample: `norm_ok` then also needs `live_ok` |

The output is `<out_dir>/<Analyzer>.<function>.<tag>.m<mode>.root`.

**Metrics** (numbers; a declared metric a job cannot produce is left out, which fails the Mu2eBO step by name). Declared by
`describe`: `nseen`, `naccept` (the `Norm` counts, summed over its rows) and `norm_ok`. `norm_ok` is 1 only if `ngen_ok` and
`proc_ok` (and `live_ok` when `livetime_required`) are 1 in **every** row of the `Norm` tree, and 0 if a flag is 0 or the tree has no
such flag (ntuples made without the subrun tree). `ngen` and `nproc` are added only when their flag is 1. Nothing is ever
defaulted from the entry count; `metadata.norm` repeats the flags and totals as read, and `metadata.notes` says when the counts
need scaling (`max_entries` stops inside the first file: scale `ngen` and `livetime` by `nseen / nproc`).
`metadata.inspect` holds the `inspect_histograms` summary of each output file.

**State** is on disk (`<state dir>/jobs/<handle>/{job.json, job.log, cmd.sh, rc}`), so `status`, `results` and `cancel` work
after the server restarts; a job still queued for cores is started by the next server that is asked about it. A job whose process
group is gone without an exit status (killed, host rebooted) is `failed` with the log tail. ROOT macros usually exit 0 after an
error, so a finished job also fails when its log shows a hard error (`*** Break ***`, token failure, unknown input, selection
file not loaded) or when no histogram file exists.

## Musing readiness

Checked by the unit tests: no file under the package directory is written at run time, the server needs no variable naming a work
area when `MU2EEVTANA_MUSING` is set, and the command shapes for all three environments. Not yet true while the macros reach back
through `${MUSE_WORK_DIR}/Mu2eEvtAna/...`: see the checklist in [mcp_design.md](mcp_design.md) section 7 (work item A makes the
macros relocatable).

## Tests

```bash
python3 -m unittest discover -s Mu2eEvtAna/python/tests -p 'test_evtana_mcp_*.py'     # no ROOT, no muse
python3 Mu2eEvtAna/python/tests/smoke_evtana_mcp.py --help                           # real job, by hand
```

The unit tests drive the server over stdio and run the whole `submit` -> `status` -> `results` flow with a fake `root.exe`
behind a fake setup script.
