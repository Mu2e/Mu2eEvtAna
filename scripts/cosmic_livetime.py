#!/usr/bin/env python3
"""Sum the simulated cosmic-ray livetime of a set of files, reading only their SubRun records.

The livetime is the SubRun CosmicLivetime product. It is read from
  - EventNtuple files: the EventNtuple/subrunNtuple tree (srinfo.run, srinfo.subrun, cosmicLivetime), or
  - art files (dts, dig, mcs, ...): the SubRuns tree, decoding the CosmicLivetime and SubRunAuxiliary records
    directly, so no event is read. Much faster than an art job with Offline/Print/fcl/printCosmicLivetime.fcl.
Each (run, subrun) is counted once: a SubRun found in several files is reported, and its livetime is taken once
when every copy agrees (it is an error otherwise).

Samples resampled before Mu2e/Offline#1940 (Offline v13_36_00, e.g. dts.mu2e.CosmicSignal.MDC2025ap and everything
made from it) store floor(N/G) instead of N/G times the stage-1 livetime: pass --scale 1.2891 for those (see
Offline/EventMixing/src/CosmicLivetimeRescaler_module.cc). Check the SimJob's Offline version with fcldump.

Setup: source /cvmfs/mu2e.opensciencegrid.org/setupmu2e-art.sh; pyenv rootana 2.5.0

Usage:
  python3 Mu2eEvtAna/scripts/cosmic_livetime.py Mu2eEvtAna/file_lists/<dataset>.files [more lists or files ...]
  python3 Mu2eEvtAna/scripts/cosmic_livetime.py <dataset>.files --jobs 8 --json out.json
"""
import argparse
import json
import os
import struct
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import uproot

U8 = uproot.interpretation.jagged.AsJagged(uproot.interpretation.numerical.AsDtype("u1"))


def _art_livetimes(subruns):
    """(run, subrun, livetime) arrays from an art SubRuns tree, or None if it has no CosmicLivetime."""
    keys = [k for k in subruns.keys() if k.startswith("mu2e::CosmicLivetime_") and k.endswith(".obj")]
    if not keys:
        return None
    if len(keys) > 1:
        raise RuntimeError(f"several CosmicLivetime products: {keys}")
    live = []
    for raw in subruns[keys[0]].array(U8, library="np"):
        b = bytes(raw)
        # byte count (4), version (2), checksum (4), then primaries (u64) and 5 floats: area, lowE, highE, flux, livetime
        if len(b) != 38:
            raise RuntimeError(f"unexpected CosmicLivetime record length {len(b)}")
        live.append(struct.unpack(">f", b[34:38])[0])
    runs, subs = [], []
    for raw in subruns["SubRunAuxiliary"].array(U8, library="np"):
        b = bytes(raw)
        # SubRunAuxiliary: ... SubRunID{ RunID{ run }, subRun }: the SubRunID and RunID object headers are
        # "40000010 000a" and "40000006 000a", followed by run and subrun (big-endian u32)
        i = b.find(bytes.fromhex("40000006000a"))
        if i < 0:
            raise RuntimeError("could not find the SubRunID in SubRunAuxiliary")
        r, s = struct.unpack(">II", b[i + 6:i + 14])
        runs.append(r)
        subs.append(s)
    return np.array(runs), np.array(subs), np.array(live, dtype=np.float64)


def read_file(path):
    """Per-SubRun (run, subrun, livetime) of one file, and the format it was read from."""
    with uproot.open(path) as f:
        if "EventNtuple/subrunNtuple" in f:
            t = f["EventNtuple/subrunNtuple"]
            if "cosmicLivetime" not in t.keys():
                raise RuntimeError(f"{path}: subrunNtuple has no cosmicLivetime branch")
            a = t.arrays(["srinfo/run", "srinfo/subrun", "cosmicLivetime"], library="np")
            return a["srinfo/run"], a["srinfo/subrun"], a["cosmicLivetime"].astype(np.float64), "ntuple"
        if "SubRuns" in f:
            res = _art_livetimes(f["SubRuns"])
            if res is None:
                raise RuntimeError(f"{path}: no CosmicLivetime product in the SubRuns tree")
            return (*res, "art")
    raise RuntimeError(f"{path}: neither EventNtuple/subrunNtuple nor an art SubRuns tree")


def expand(inputs):
    files = []
    for x in inputs:
        if x.endswith((".root", ".art")):
            files.append(x)
        else:
            with open(x) as fl:
                files += [ln.strip() for ln in fl if ln.strip() and not ln.startswith("#")]
    return files


def cosmic_livetime(files, jobs=8):
    """Sum the livetime of the given files. Returns a dict with the total and bookkeeping."""
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        results = list(pool.map(read_file, files))
    seen = {}
    ndup = 0
    formats = set()
    for path, (runs, subs, live, fmt) in zip(files, results):
        formats.add(fmt)
        for r, s, l in zip(runs.tolist(), subs.tolist(), live.tolist()):
            if (r, s) in seen:
                ndup += 1
                if not np.isclose(seen[(r, s)], l, rtol=1e-6):
                    raise RuntimeError(f"run {r} subrun {s}: livetimes differ between copies "
                                       f"({seen[(r, s)]} and {l}, last in {path})")
                continue
            seen[(r, s)] = l
    vals = np.array(list(seen.values()))
    return {"files": len(files), "subruns": len(seen), "duplicate_subruns": ndup, "formats": sorted(formats),
            "livetime": float(vals.sum()), "livetime_per_subrun_mean": float(vals.mean()) if len(vals) else 0.,
            "zero_livetime_subruns": int((vals <= 0).sum())}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("inputs", nargs="+", help="file lists (one path per line) or .root/.art files")
    p.add_argument("--jobs", type=int, default=8, help="parallel file readers (I/O threads; default 8)")
    p.add_argument("--scale", type=float, default=1., help="correction factor for the stored livetime (default 1)")
    p.add_argument("--json", help="write the result to this json file")
    args = p.parse_args()

    files = expand(args.inputs)
    if not files:
        sys.exit("no input files")
    res = cosmic_livetime(files, args.jobs)
    res["scale"] = args.scale
    res["livetime_corrected"] = res["livetime"] * args.scale
    print(f"{res['files']} files ({', '.join(res['formats'])}), {res['subruns']} subruns "
          f"({res['duplicate_subruns']} duplicate copies skipped, {res['zero_livetime_subruns']} with zero livetime)")
    print(f"Livetime: {res['livetime']:.6g} s stored"
          + (f", x {args.scale} = {res['livetime_corrected']:.6g} s" if args.scale != 1. else ""))
    if args.json:
        with open(args.json, "w") as fj:
            json.dump(res, fj, indent=2)


if __name__ == "__main__":
    main()
