# Mu2eEvtAna MCP server: design note

*Status: design (2026-12-21); implemented as described in [mcp.md](mcp.md), which is the user documentation.*

## 1. Purpose and scope

Let an agent or a Mu2eBO workflow run the **histogramming stage** of an analysis without hand-written commands:

```
EventNtuple files ──[ Mu2eEvtAna MCP (muse env) ]──▶ histogram files + Norm info ──[ Mu2eStat MCP (Combine env) ]──▶ limits
```

The server is the muse-side twin of Mu2eStat's server. The two stages exchange **ROOT files and JSON only**, because
Combine's ROOT cannot share a process with muse's. The server wraps what already exists (`make_histograms.C`, the JSON
selection sets, `make_file_lists.py`, `selection_config.py`); it adds no physics and no new analysis code.

In scope: validate selections, list variables, build file lists, run a histogram job (async), inspect an output file
(sets, histogram paths, Norm flags), and expose the same job as a Mu2eBO contract kit.
Out of scope: Combine/statistics (Mu2eStat), plotting, fitting, new analyzers (C++), migrating BNVAna/mumep_ana.

## 2. Hard requirements

1. **Works from a work-area clone and from a musing on cvmfs** (an `AnalysisMDC2025`-style musing is expected to ship
   Mu2eEvtAna). Consequences:
   - The package root is found from the server's own `__file__`, never from `$MUSE_WORK_DIR`, a home directory or a clone name.
   - **Nothing is ever written under the package root** (cvmfs is read-only). Outputs, file lists, logs and job state go
     under a user-given output directory / state directory.
   - The muse environment of a job is chosen by configuration, not baked in (section 4).
2. **No third-party Python dependency.** muse's Python and pyenv `rootana` have no `fastmcp`/`mcp`, and a musing's Python
   will not either. The server is a small **stdlib-only stdio MCP server** (JSON-RPC 2.0: `initialize`, `tools/list`,
   `tools/call`, `ping`, notifications ignored). It must run under any Python >= 3.9. If `fastmcp` is importable it is
   not used; one code path, no optional behaviour. (Nothing is installed to run it.)
3. **Jobs run in the official muse environment, in a clean environment**, never under pyenv or inside the server's own
   process: the server only launches `bash -c` commands. The server itself needs no ROOT.
4. **General users only**: no personal paths, usernames, private branch names. Per-user values come from environment
   variables or the tool arguments.
5. **Shared-machine rules**: a core budget (`MU2EEVTANA_MAX_CORES`, default 4, hard cap 20, counting all jobs of the server),
   one thread per job unless asked, `OPENBLAS/OMP/MKL_NUM_THREADS=1`. No job reads or writes a directory it was not given.
6. **Normalization is never guessed.** Results report the Norm tree flags (`ngen_ok`, `live_ok`, `proc_ok`) as they are; a
   missing count is reported as missing, never replaced by the entry count or an average.
7. Cuts stay in the JSON selection files; the server only passes them through (inline JSON is written to the output
   directory and validated first).

## 3. Package layout (in the Mu2eEvtAna repo)

```
python/evtana_mcp/
  __init__.py
  __main__.py        # python -m evtana_mcp  (stdio server)
  protocol.py        # minimal MCP stdio JSON-RPC server: tool registry, schemas, error mapping
  config.py          # environment/muse launch configuration, core budget, state dir
  launcher.py        # builds the clean `bash -c` muse command, runs/cancels jobs (process groups), parses logs
  jobs.py            # on-disk job state (job.json, job.log), handles, idempotent resubmit
  tools.py           # the tool functions (section 5), pure functions + thin wrappers
  kit.py             # Mu2eBO contract tools: submit/status/results/check/describe/cancel on top of jobs.py
  helpers/inspect_file.C   # PyROOT-free ROOT macro run in the muse env: prints one JSON document (sets, hists, Norm)
bin/mu2eevtana-mcp   # tiny shell/Python wrapper that resolves its own location and runs python -m evtana_mcp
python/tests/test_evtana_mcp_*.py
docs/mcp.md          # user documentation (this note, trimmed, becomes the design appendix)
```

`bin/mu2eevtana-mcp` is the one entry point to put in `.mcp.json` / Mu2eBO `kits.toml`. In a work area it lives at
`<work area>/Mu2eEvtAna/bin/`; in a musing, wherever the musing installs the package.

## 4. Muse environment of a job (configuration)

The job command is assembled in `launcher.py` and always has the same shape:

```
env -i HOME=$HOME USER=$USER <token vars: BEARER_TOKEN_FILE X509_USER_PROXY KRB5CCNAME if set> \
  bash -c 'source <MU2E_SETUP>; <muse setup line>; cd <outdir>; \
           OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 root.exe -q -b <macro call>'
```

Selected by environment variables read by the server (all documented, none personal):

| Variable | Meaning |
|---|---|
| `MU2EEVTANA_MUSE_WORK_AREA` | a muse work directory (with a build): `cd <dir>; muse setup` |
| `MU2EEVTANA_MUSING` | a musing spec such as `AnalysisMDC2025 v02_05_00`: `muse setup <spec>`; used when no work area is given |
| `MU2E_SETUP` | setup script (default `/cvmfs/mu2e.opensciencegrid.org/setupmu2e-art.sh`) |
| `MU2EEVTANA_STATE_DIR` | job state and logs (default `$XDG_STATE_HOME`/`~/.local/state` + `/mu2eevtana-mcp`) |
| `MU2EEVTANA_WORK_ROOT` | if set, every output directory argument must be inside it (sandbox for shared servers) |
| `MU2EEVTANA_MAX_CORES` | core budget (default 4, max 20) |

If neither the work area nor the musing is set, the server falls back to "the muse environment that started the server"
(`$MUSE_WORK_DIR` set and `root.exe` on PATH): then a job just runs `root.exe` with the inherited, filtered environment.
`check` reports which of the three is in use.

**Prerequisite (existing code, small change): make the macros relocatable.** Today several macros reach back through
`${MUSE_WORK_DIR}/Mu2eEvtAna/...` (`make_histograms.C`, `functions.C`, `utils.C` build sub-commands from it) and the
README runs everything as `Mu2eEvtAna/scripts/...` relative to the work directory; `datasets.C` and `file_lists/` are read
from inside the package. For a musing the macros must resolve their own directory (`gSystem->DirName` of the macro file,
or `Mu2eEvtAna_DIR`-style variable set by the launcher) and write only to the current directory or given paths.
Output parity (set-75 histograms identical) is the test. This is **work item A** below and does not change behavior for
existing users.

## 5. Tools

All tools return JSON objects `{status: "ok"|"error", ...}`; errors carry `message` and, for validation, `problems[]` with
key paths. Arguments are scalars/lists/small objects.

Interactive (no job):

| Tool | Does | Needs ROOT/muse |
|---|---|---|
| `environment()` | which muse source is configured, versions, core budget, state dir, package root, git describe of Mu2eEvtAna if available | no (runs `root.exe --version` only if configured: optional) |
| `list_analyzers()` | analyzer functions (`mu2e_ana`, `cnv_ana`, `rmc_ana`, `run1b_ana`, plus registered) and which support `selections` | no (static table read from `scripts/functions.C`, plus a test that the table matches) |
| `list_selection_variables(filter?)` | name, units, meaning, python-evaluable | no (`python/selection_config.py --variables`) |
| `validate_selections(selections)` | schema validation of a JSON file path or inline object; errors with key paths | no (`selection_config.py`) |
| `make_file_list(dataset, out_file, max_files?)` | writes an ntuple file list and prints N(events)/N(gen) | muse + metacat login (`make_file_lists.py`, runs in the muse env; clear error asking for `getToken`/login when auth fails) |
| `inspect_histograms(file)` | sets and their histogram paths, per-set entries of one reference histogram, `Ana/sets` index, Norm tree rows with flags; JSON | muse (ROOT macro `helpers/inspect_file.C`), fast |

Async (also the Mu2eBO kit):

| Tool | Does |
|---|---|
| `submit(name, params, files, inputs)` | start a histogram job (below); returns the handle (= `name`); resubmitting the same name with the same arguments returns the same handle, different arguments are refused |
| `status(handle)` | `{state: working|completed|failed|cancelled, message, poll_ms, progress}` (progress from the log if the analyzer prints it, else null) |
| `results(handle)` | `{metrics, files, metadata}`: files = histogram file(s) as `file://` FileRefs; metadata = `inspect_histograms` output (sets, Norm rows and flags); metrics below |
| `check(params, files, inputs)` | cheap pre-flight: muse environment resolvable, analyzer known, selections valid, input files/list exist, output dir writable and inside the work root, budget available |
| `describe(params?)` | parameter and metric names/types/defaults; with `params.selections` also lists the sets/regions that file will produce |
| `cancel(handle)` | kill the job's process group |

`submit` params (flat): `analyzer` (default `cnv_ana`), `selections` (path or inline object), `mode` (default 1),
`threads` (default 1), `max_entries` (default 1e5; `-1`/0 for all only if explicitly given), `name_tag`, `out_dir`
(required, a new or empty directory), `timeout_s`; the input is exactly one of `file_list`, `dataset`, or `files`/`inputs`
(FileRefs, comma-joined into a generated list file inside `out_dir`). One job = one sample (one ntuple dataset), matching the
rule "one histogram file per sample".

Contract metrics (numbers only, declared so a missing one fails the step): `nseen`, `naccept`, `ngen`, `nproc`, plus
`norm_ok` (1 only if `ngen_ok`, `proc_ok` and, for cosmic samples, `live_ok` hold). Never defaulted: if a count is not
available the metric is absent and `norm_ok` is 0, and the contract's "declared metric missing" rule applies (the kit
declares only the always-present ones `nseen`, `naccept`, `norm_ok`; `ngen`/`livetime` are in `metadata`).

State: `<state dir>/jobs/<handle>/{job.json, job.log, cmd.sh}`; the server restarts cleanly (a handle found `working` whose
process group is gone is marked `failed` with the log tail).

## 6. Relationship to the other pieces

- **Mu2eStat** (Combine env): consumes the histogram files and the `inspect_histograms` JSON. A later Mu2eStat tool,
  `scaffold_config`, can read that JSON to draft a `config_builder` config (samples, Norm flags, set/histogram names).
- **Mu2eBO**: one more `kits.toml` entry (`[evtana]`, command `bin/mu2eevtana-mcp`), steps `files_from` chain
  `evtana` steps into `statkit` steps. Both kits have their own environments, which removes the "one study, two
  environments" problem (PLAN item 8). The Mu2eBO entry is **not** opened as a PR until the user says so.
- **analysis-mcp**: untouched. The shelved `evtana_histograms` branch there stays shelved.

## 7. Musing and cvmfs checklist (for when Mu2eEvtAna moves into AnalysisMDC2025)

- [ ] No file under the package root is written at run time (file lists, caches, `__pycache__` are redirected or ignored).
- [ ] The server needs no environment variable naming a work area when started from inside an already set up musing.
- [ ] Macros find each other without `MUSE_WORK_DIR` (work item A).
- [ ] The data files the code reads (`datasets.C`, `data/selections/*.json`, `plotter/physics/Mu2ePhysics.C`) are found
      relative to the package and exist in the installed layout.
- [ ] `bin/mu2eevtana-mcp` and `python/evtana_mcp` are part of the musing's install set; no compiled piece is needed.
- [ ] Version reporting: `environment()` returns the musing name/version when the job environment is a musing.

## 8. Work split for implementation (Sonnet agents)

| Item | Scope |
|---|---|
| **A** relocatable macros | remove `${MUSE_WORK_DIR}`/cwd-relative assumptions in `scripts/*.C` and `file_lists`/`datasets.C` access; outputs only to cwd/given paths; parity test (set-75 histograms identical on a short run) and README update |
| **B** server core | `protocol.py`, `config.py`, `launcher.py`, `jobs.py`, `tools.py` (interactive tools), `helpers/inspect_file.C`, `bin/mu2eevtana-mcp`, unit tests with a stub launcher and a stdio protocol test; one real smoke job on a short MDC2025au ntuple list |
| **C** kit + docs | `kit.py` (submit/status/results/check/describe/cancel), contract-rule tests (handle equals name, declared metrics), `docs/mcp.md`, README section, `.mcp.json`/`kits.toml` snippets; runs after B |

A and B are independent (B's smoke test uses the work-area layout that works today). Merging is the user's call; nothing is
pushed.

## 9. As implemented: differences from the design above

- `bin/mu2eevtana-mcp` is a small Python script (not shell); it disables bytecode writing so a read-only install stays untouched.
- Extra variable `MU2EEVTANA_PACKAGE_DIR`: the Mu2eEvtAna directory whose `scripts/` jobs run (default: the package the server
  lives in). Needed while the macros are not yet relocatable, and for testing one package's server against another's macros.
- `validate_selections` returns an invalid file as a normal result (`valid: false`, `problems[]`), since the tool worked; other
  failures are `isError` results.
- `submit` adds `livetime_required` (cosmic samples: `norm_ok` also needs `live_ok`); the server cannot tell a cosmic sample by itself
  and does not guess. `name_tag` defaults to the sanitized handle. Unknown params are refused. `ngen` and `nproc` are returned as
  metrics only when their Norm flag is 1; the declared metrics are `nseen`, `naccept`, `norm_ok`.
- `status.progress` is always `null` (the analyzers print no machine-readable progress).
- `results` runs `inspect_histograms` lazily (cached next to the job state) rather than at job end.
- `make_file_list` needs only `muse setup ops` (a metacat client), not the analysis work area or musing.
- A finished job is also `failed` when its log shows a hard error although `root.exe` exited 0 (ROOT macros usually do).
