# Mu2eEvtAna

Histogramming and selections for Mu2e EventNtuple inputs, built on EventNtuple's `rooutil`, with a ROOT plotting tool
for signal/background stacks.

## Build

From a muse work directory that holds `Mu2eEvtAna` and `EventNtuple`:

```bash
git clone git@github.com:michaelmackenzie/Mu2eEvtAna.git
mu2einit          # source /cvmfs/mu2e.opensciencegrid.org/setupmu2e-art.sh
muse setup
muse build -j<N>
```

Run every command below from the work directory, after `mu2einit` and `muse setup`.

## Quick test

```bash
root.exe -q -b "Mu2eEvtAna/test/test.C"        # Mu2eEvtAna on a short file list
root.exe -q -b "Mu2eEvtAna/test/test_run1b.C"  # Run1BAna
```

`test_conv.C`, `test_rmc.C`, and `test_eventntuple.C` cover the other analyzers and the raw `rooutil` reading.

## Making histograms

`scripts/make_histograms.C` runs an analyzer over a dataset, a file list, or a single ntuple:

```bash
# make_histograms(processes, dataset, mode, function, threads, max_entries, name_tag)
root.exe -q -b 'Mu2eEvtAna/scripts/make_histograms.C(1, "cele1b1s5r0101", 1, "cnv_ana", 4, 1e6)'
root.exe -q -b 'Mu2eEvtAna/scripts/make_histograms.C(1, "my_files.txt", 1, "run1b_ana", 1, 1e5, "mytag")'
```

- **Datasets** are defined in `scripts/datasets.C` as a key, the ntuple dataset name, N(events), and N(generated).
  Their file lists are `file_lists/<dataset name>.files`. `scripts/make_file_lists.py <ntuple datasets>` writes them and
  prints N(events) and N(generated), summed over the parent mcs files (needs `muse setup ops` and a metacat login).
  With an empty dataset, every entry flagged for processing runs.
- **Output** is `<Analyzer>.<function>.<tag>.m<mode>.root` in the current directory, e.g.
  `Run1BAna.run1b_ana.fele0b1s51r0204.m1.root`. Threads write per-thread files that are merged
  (`scripts/merge_hist_files.sh`).
- **Beam intensity:** MC is re-weighted from its simulated N(POT) per microbunch, read from the dataset tag (Run 1B
  `b1r02XX`: 5.92e6, `b1r00XX`/`b1r01XX`: 1.58e7, `b2`: 3.93e7), to the analyzer's `beam_mu_goal_` (Run1BAna: 6.14e6,
  others: off). Mode 2 re-weights every sample but Run 1B to 2BB (3.93e7). Cosmic-ray and no-primary samples follow a
  log-normal intensity distribution, all others x * log-normal. A name without a dataset tag is not re-weighted.
- **Remote files:** file lists are read over xrootd, which needs a token (`getToken`). A single local `/pnfs` file is
  read directly.
- Keep threads plus any other jobs within the node's shared core budget.
- **Relocatable:** the macros can be run by absolute path from any directory, e.g.
  `root.exe -q -b '<path to Mu2eEvtAna>/scripts/make_histograms.C(1, "my_files.txt", 1, "cnv_ana", 1, 1e5)'`, from a
  work-area clone or from a read-only install (such as a musing on cvmfs). The package root (data, `file_lists/`, the
  sub-commands started for threads/processes) is taken from the environment variable `MU2EEVTANA_DIR` (a Mu2eEvtAna
  directory) if set, else from the directory of the macro being run, else from `${MUSE_WORK_DIR}/Mu2eEvtAna`.
  Nothing is written under the package root: outputs, `log/`, `temp/` and `output/` go to the current directory.
  The compiled analyzers locate the MVA weights (`data/*_MLP.weights.xml`) with `Mu2eEvtAna::DataFilePath()`
  (`inc/DataFilePath.hh`), independent of `${MUSE_WORK_DIR}`: first `${MU2EEVTANA_DIR}/data/<file>`, then
  `mu2e::ConfigFileLookupPolicy` on `Mu2eEvtAna/data/<file>` (the `MU2E_SEARCH_PATH` set by muse: work area, backing
  and musing sources), then the old `${MUSE_WORK_DIR}/Mu2eEvtAna/data` (or `./Mu2eEvtAna/data`). If none has the file,
  booking fails with an error listing every location tried.

### Analyzers

| Function | Class | Purpose |
|---|---|---|
| `mu2e_ana` | `Mu2eEvtAna` | Base event, track, calorimeter, and CRV histograms |
| `cnv_ana` | `ConvAna` | Conversion-electron/positron selections (Run 1A); applies the pion survival weight to non-Physical RPC samples |
| `rmc_ana` | `RMCAna` | RMC selections |
| `run1b_ana` | `Run1BAna` | Run 1B (field-off) calorimeter selections: RMC, RPC, CE, protons |

Other packages register their own analyzers with `RegisterAnalyzer(function, class, libraries)` (see
`scripts/functions.C`).

`Run1BAna` applies the per-event physics weights and MC vetoes described in its header (`inc/Run1BAna.hh`):
- DIO and Plestid RMC spectrum weights for the flat-spectrum samples,
- the pion survival weight for RPC,
- beam-intensity re-weighting to 1.5 kW (6.14e6 POT per microbunch),
- a veto of non-primary clusters in primary samples (not cosmics: stage-2 cosmic SimParticles have no prirel to the CRY
  primary), and of the RMC/proton/neutron/DIO tails in pileup.

It stops with an error when an ntuple lacks the information a weight or veto needs.

**RPC pion survival weight.** Only *non-Physical* RPC samples (`RPC{External,Internal}Mix1BB*`, RPCGun with the pion decay off)
carry the pion survival probability, exp(-pion proper time) in [0, 1], as a per-event weight: leaf `evtwt.generate`.
`Mu2eEvtAna::InitRPCWeight()` / `ApplyRPCWeight()` (shared by `Run1BAna` and `ConvAna`) multiply the histogram fill weight by it.
*Physical* RPC samples (`RPC{External,Internal}Physical*`, e.g. the Run 1A `RPC*PhysicalMix1BB` datasets) get **no** per-event
weight: their pion stops are accepted/rejected on the lifetime weight (`PhysicalPionStops.fcl`) and the generator decays the
pion, so the survival is already in the event selection. Their stored `evtwt.StopSelector` is informational, and applying it
would double count. The normalization of Physical samples is the analysis' job.
- Physical or not is read from the input file names (`Physical` in the name). `ConvAna` stops with an error if the names are
  neither `RPCExternal*` nor `RPCInternal*`; `Run1BAna` treats unidentified names as non-Physical.
- The analyzer prints which case applies for each RPC input.
- A non-Physical RPC ntuple without the `evtwt.` branch or `generate` leaf, or an event with a weight outside [0, 1], is an
  error: no average or default weight is ever substituted. The `Norm` tree counts (`ngen`, `nseen`, ...) stay unweighted.
- Rate for non-Physical samples: **pion stops per POT x RPC branching fraction**, with **no average survival factor**: the
  weights already carry the survival probability.

### Output layout

```
Ana/Hist/<type>_<set>/<hist>   # type: evt, trk, cls, tcs, lns, crv, ...; set: selection index
Ana/data/Norm                  # TTree with ngen, nntuple, nseen, npresel, naccept, nneg, nproc, livetime and their *_ok flags
Ana/sets                       # JSON index of the configured selection sets (when a selection config is used)
```

## Configurable selection sets

`ConvAna` (`cnv_ana`) can book and fill extra histogram sets, with their control regions, from a JSON file instead of
code. The sets use the same histogram types, fill functions, and output layout as the built-in ones, and the built-in
sets are unchanged when no file is given.

```bash
# make_histograms(processes, dataset, mode, function, threads, max_entries, name_tag, presel_file, selections)
root.exe -q -b 'Mu2eEvtAna/scripts/make_histograms.C(1, "my_files.txt", 1, "cnv_ana", 1, 1e5, "mytag", "", "Mu2eEvtAna/data/selections/run1a_mumem_example.json")'
```

From C++/ROOT call `ana->SetSelectionConfig(path)` before `Process()`; it returns `false` and prints the reason if the file
is invalid. `data/selections/run1a_mumem_example.json` is a complete example. `scripts/list_selection_variables.C` prints
the variables, and `test/compare_selection_sets.py` compares a configured set with a built-in one bin by bin.

### File format

```json
{
  "schema": "mu2eevtana.selections/1",
  "cuts": {
    "electron": {"var": "trk.charge", "max": 0},
    "p_window": {"var": "trk.p", "gt": 90, "max": 110},
    "t0_late":  {"var": "trk.t0", "gt": 540},
    "t0_early": {"var": "trk.t0", "max": 540},
    "crv_veto": {"var": "crv.dt", "quant": "none", "gt": 0, "max": 150}
  },
  "sets": [
    {"id": 9175, "name": "sr", "cuts": ["electron", "p_window", "t0_late", "crv_veto"],
     "hists": ["evt", "trk", "crv", "sys"],
     "regions": [
       {"id": 9176, "name": "sr_crv_cr",  "invert": ["crv_veto"]},
       {"id": 9177, "name": "sr_time_cr", "replace": {"t0_late": "t0_early"}}
     ]}
  ]
}
```

- **`cuts`** are named, reusable cuts. A cut is a predicate on one variable, or a combination of cuts.
  - Predicate keys (all given keys must hold): `min` (x >= min), `max` (x < max), `gt` (x > value), `le` (x <= value),
    `eq`, `ne`, `in` (list of values), `outside` (`[lo, hi]`, true when x is not in [lo, hi)), `abs` (`true`: test |x|).
    `min`/`max` make the half-open range [min, max). Values that are not finite never pass.
  - Combinators: `{"all": [...]}`, `{"any": [...]}`, `{"not": cut}`. Items are cut names or inline cut objects.
  - A variable with several values per candidate (`crv.dt`) needs `"quant": "any"`, `"all"` or `"none"`: the cut
    passes if any / every / no value satisfies the predicate.
- **`sets`** each have an integer `id`, a unique `name`, the list of `cuts` that must all pass, and the histogram types
  to book in `hists` (`evt`, `trk`, `crv`, `sys`, `trs`; default `evt`, `trk`). The set is filled for each
  candidate track that passes every cut, with the candidate rules of the built-in sets (a well-fit downstream electron
  fit with a tracker-front segment; tracks of other origin are skipped in primary samples).
- **`regions`** of a set are variants of its cut list, each with its own explicit `id` and `name`, applied in this
  order: `replace` (`{cut name: cut}`), `invert` (negate the named cuts), `drop` (remove cuts), `add` (cuts to append).
  A region books the parent's histogram types unless it lists `hists`. Region ids are not tied to the offsets of the
  built-in control regions (`+1000` CRV, `+2000` time, `+4000` charge); the example reproduces them as `9000 + offset + set`.
- **Ids** must be in [0, `kMaxHists`) = [0, 10000) and unique within the file, and must not be an id the analyzer
  books itself (the job stops with an error). All errors name the set, cut and line.

Unknown keys, variables and cut names are errors, not warnings. There is no free-form expression: new quantities are
added to the variable registry (`src/SelectionVariables.cc`).

### Variables

Names are `trk.*` (the candidate track), `crv.*`, `evt.*` (the event, the sample, and the trigger), and `mc.*`
(simulation truth). `Mu2eEvtAna::SelectionConfig::PrintVariables()` prints the same list. The `python` column says whether
the python path (below) can evaluate the variable. This table is generated by `python python/selection_config.py --variables --markdown`.

| variable | units | python | meaning |
|---|---|---|---|
| `trk.p` | MeV/c | yes | momentum at the tracker front |
| `trk.pt` | MeV/c | yes | transverse momentum at the tracker front |
| `trk.pz` | MeV/c | yes | longitudinal momentum at the tracker front |
| `trk.t0` | ns | yes | track time at the tracker front |
| `trk.t0err` | ns | yes | track time uncertainty at the tracker middle |
| `trk.charge` |  | yes | fit charge (+1 or -1) |
| `trk.fit_pdg` |  | yes | fit particle hypothesis PDG ID |
| `trk.d0` | mm | yes | transverse impact parameter at the tracker front (maxr - 2*radius, unsigned) |
| `trk.rmax` | mm | yes | maximum helix radius at the tracker front |
| `trk.tdip` |  | yes | tan(dip angle) at the tracker front |
| `trk.cos_theta` |  | yes | cos(polar angle) at the tracker front |
| `trk.nactive` |  | yes | number of active hits in the fit |
| `trk.fitcon` |  | yes | fit consistency (chi^2 probability) |
| `trk.trkqual` |  | yes | official track quality (EventNtuple) |
| `trk.alt_trkqual` |  | no | locally evaluated track quality MVA |
| `trk.pid` |  | yes | official track + calorimeter PID score |
| `trk.alt_pid` |  | no | locally evaluated track + calorimeter PID MVA |
| `trk.trkpid` |  | no | official tracker-only PID score |
| `trk.alt_trkpid` |  | no | locally evaluated tracker-only PID MVA |
| `trk.cosmic_id` |  | no | locally evaluated cosmic-ID MVA |
| `trk.cluster_e` | MeV | yes | energy of the associated calorimeter cluster (0 if none) |
| `trk.ep` |  | yes | calorimeter cluster energy / track momentum |
| `trk.tz_slope` |  | no | slope of the track time vs z |
| `trk.st_boundary` |  | yes | 1 if the track crosses the stopping target boundary, else 0 |
| `trk.n_st_inter` |  | yes | number of stopping-target foil intersections |
| `trk.opa_inter` |  | yes | 1 if the track intersects the OPA, else 0 |
| `trk.tsda_inter` |  | yes | 1 if the track intersects the TSDA, else 0 |
| `trk.upstream_veto` |  | yes | 1 if an upstream track makes this a reflection candidate (dt in [40,110] ns), else 0 |
| `trk.multi_trk` |  | yes | 1 if another downstream electron-like track is within 150 ns, else 0 |
| `trk.crv_best_dt` | ns | no | track t0 minus the time of the best-matched CRV cluster (1e6 if none) |
| `crv.dt` | ns | yes | track t0 minus the time of each CRV coincidence cluster in the event (one value per cluster) (several values: needs `quant`) |
| `evt.apr` |  | yes | 1 if the APR trigger fired, else 0 |
| `evt.cpr` |  | yes | 1 if the CPR trigger fired, else 0 |
| `evt.trigger` |  | yes | 1 if the APR or CPR trigger fired, else 0 |
| `evt.is_offspill` |  | yes | 1 for an off-spill sample (no upper t0 edge applies), else 0 (a driver option in python) |
| `evt.is_dio_like` |  | yes | 1 for DIO, flat e- and mock-data ensemble samples, else 0 (a driver option in python) |
| `evt.ntracks` |  | yes | number of tracks in the event |
| `evt.ngood_tracks` |  | no | number of well-fit tracks |
| `evt.nde_tracks` |  | no | number of downstream electron tracks |
| `evt.ncalo_clusters` |  | yes | number of calorimeter clusters |
| `evt.ncrv_clusters` |  | yes | number of CRV coincidence clusters |
| `evt.inst_lumi` |  | no | instantaneous luminosity (POT per pulse) |
| `mc.pdg` |  | no | PDG ID of the main MC particle of the track |
| `mc.p` | MeV/c | no | true momentum at the tracker front |
| `mc.t0` | ns | no | true time at the tracker front |
| `mc.delta_p` | MeV/c | no | reconstructed minus true momentum at the front |

Flags (`trk.st_boundary`, `evt.trigger`, ...) are 1 or 0, so test them with `"eq": 1` or `"eq": 0`.
Comparisons are made in double precision on the track's float values.

### Output

- Histograms are in `Ana/Hist/<type>_<id>/...`, as for the built-in sets.
- `Ana/sets` is a `TNamed` whose title is a JSON index of the configured sets: id, name, parent set, how a region
  differs from it, histogram types, and the cuts. `Ana/selection_config` holds the configuration file text. Merged multi-thread outputs hold each record once.

### Python

`python/selection_config.py` reads the same files with the same checks (unknown keys, variables and cuts, duplicate
ids or names, ids out of range, bad regions, vector variables without `quant`, JSON syntax; comments are accepted). It
needs neither ROOT nor pyevtana: `python python/selection_config.py config.json` validates a file and lists its sets.
`python/make_histograms.py <dataset | file.root | file.files> --selections config.json` books the configured sets next to
the built-in python sets and writes them in the same layout, including `Ana/sets` and `Ana/selection_config`.

- A set is evaluated on the candidate tracks of `ConvAna`: a good fit with a tracker-front segment, an electron or positron
  hypothesis and a downstream first segment. The python cut flow lists this as `candidate_track`.
- Only the `evt` and `trk` histogram types are booked; `crv`, `sys` and `trs` are skipped with a note.
- A variable marked `no` in the table is valid in the file but raises `UnsupportedVariableError` ("not supported in
  python") when the sets are built. `evt.is_offspill` and `evt.is_dio_like` describe the sample, so they come from
  `--offspill` and `--dio-like` (both default to 0).
- Syntax errors report the line; other messages name the set, cut or region but carry no line number.
- Tests, which need no ROOT files: `python3 -m unittest discover -s python/tests`.

## Plotting

`plotter/` is a ROOT-macro tool for stacked backgrounds with any number of signals, stacked or overlaid, and ratio,
difference, or significance lower panels. It holds no physics: each analysis gives its samples' normalizations, and
shared constants are in `plotter/physics/Mu2ePhysics.C`. See [plotter/README.md](plotter/README.md).

| Example | What it makes |
|---|---|
| [plotter/examples/run1a/](plotter/examples/run1a/README.md) | Run 1A μ⁻ → e⁻ and μ⁻ → e⁺ stack plots of the track variables |
| [plotter/examples/run1b/](plotter/examples/run1b/README.md) | Run 1B stack plots of every selection's variables (RMC, RPC, CE, protons, neutrons) |

```bash
root.exe -q -b 'Mu2eEvtAna/plotter/examples/run1b/make_plots.C(".", "figures/run1b")'
root.exe -q -b -l 'Mu2eEvtAna/plotter/test/test_plotter.C("<scratch dir>")'   # plotter self-test
```

## Statistical models (Combine)

`combine/` holds `mu2ecombine`, a Python package that turns the histogram files (or any ROOT TH1s and RooFit PDFs) into
[Combine](https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/) datacards and shape files. A short script
declares the channels, processes, and uncertainties. The package writes ordinary cards and a `commands.sh`, and you run
Combine yourself for the limits, fits, and post-fit figures. See [combine/README.md](combine/README.md).

```python
import mu2ecombine as mc
p = mc.observable("p", 100, 110, bin_width=0.2, title="p [MeV/c]")
model = mc.Model("my_search", poi_range=(0, 50))
sr = model.channel("sr", p)
sr.add("signal", mc.Fit("dscb", signal_th1), signal=True)
sr.add("dio", dio_th1)
model.lnN("lumi", 1.1)
model.write("output/my_search")        # then run Combine there, e.g. the commands in commands.sh
```

## Python

`python/` produces the same histogram files from EventNtuples with
[`pyevtana`](https://github.com/michaelmackenzie/pyevtana); see [python/README.md](python/README.md).

## MCP server (agents and Mu2eBO workflows)

`bin/mu2eevtana-mcp` is a stdio [MCP](https://modelcontextprotocol.io) server for the histogramming stage: validate
selection sets, list variables, build file lists, run a histogram job asynchronously, and inspect the output file (sets and
`Norm` flags). It needs only the Python standard library (>= 3.9), runs jobs in a clean muse environment, writes nothing under
the package directory, and also serves Mu2eBO's evaluator contract (`submit`, `status`, `results`, `check`, `describe`,
`cancel`). Setup for a work area or a musing, `.mcp.json` and `kits.toml` snippets, and the tool reference:
[docs/mcp.md](docs/mcp.md); design: [docs/mcp_design.md](docs/mcp_design.md).

## Layout

| Directory | Contents |
|---|---|
| `inc/`, `src/` | Analyzer classes and the event, track, cluster, and histogram types |
| `scripts/` | Processing (`make_histograms.C`, `datasets.C`, `functions.C`) and helper scripts |
| `file_lists/` | Ntuple file lists, one per dataset |
| `data/` | MVA weight files |
| `test/` | Test macros |
| `plotter/` | Plotting tool and examples |
| `python/` | Python histogramming |
| `combine/` | Combine model building (`mu2ecombine`) |
| `bin/`, `python/evtana_mcp/`, `docs/` | MCP server, its code, and its documentation |

## Normalization counts from the subrun tree

N(generated), N(processed) and the cosmic livetime are read from each input file's `EventNtuple/subrunNtuple`
(`genEventCount`, `procEventCount`, `cosmicLivetime`), summed over the files read, and written to the `Norm` tree.
Ntuples made before that tree existed (for example MDC2025au) do not have it.

| branch | meaning |
|---|---|
| `ngen`, `ngen_ok` | N(gen) summed over the subruns of the files read; `ngen_ok` is 1 only if every subrun has `genEventCount >= 0` and no (run, subrun) is repeated across files. `ngen` is 0 otherwise: **the entry count is never used as N(gen)** |
| `nproc`, `proc_ok` | events the ntuple maker processed; `proc_ok` is 1 only if it equals the entries of the files read, so 0 flags missing or truncated events |
| `livetime`, `live_ok` | cosmic livetime [s]; `live_ok` is 0 for samples with no livetime product (the ntuple maker stores -1) |

Notes:
- The counts cover **the files read**. If only part of the entries is processed (`max_entries`, `first_entry`), scale by
  `nseen / nproc` (or `nseen / nntuple`) before using `ngen` or `livetime`, e.g. when `max_entries` stops inside the first file.
- Combining outputs (hadd, thread merges) concatenates the `Norm` entries: sum the counts, and treat a quantity as
  available only if its flag is 1 in every entry.
- The Python loader (`python/make_histograms.py`) reads the same trees (`histograms.subrun_counts`). It keeps its
  dataset-table estimate of `ngen` when the exact count is unavailable (`ngen_ok = 0`).
