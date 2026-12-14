#!/usr/bin/env python3
"""Get N(events) and N(generated) for ntuple datasets from their parent mcs datasets.

For each ntuple (nts) dataset, the parent dataset is found from the SAM metadata of one of its files, following
parents until a dataset of the requested tier (default mcs) is reached. mu2eGenFilterEff is then run on that
parent dataset, giving the number of events in it and the number of events generated in the EmptyEvent stage.

Datasets can be given as full names (nts.mu2e.X.Y.root) or as the short names of scripts/datasets.C
(e.g. cele1b1s5r0103). --tag selects every short name in datasets.C ending in the tag (e.g. --tag r0103).

The mu2eGenFilterEff output for each parent is written to <outdir>/<parent>.gen. An existing .gen file is read
instead of being remade (use --force to remake it in a new file with a numbered suffix).

Requires samweb and mu2eGenFilterEff (mu2efiletools) on PATH, e.g.:
    source /cvmfs/mu2e.opensciencegrid.org/setupmu2e-art.sh; muse setup ops
or  source /cvmfs/mu2e.opensciencegrid.org/setupmu2e-art.sh; setup mu2efiletools; setup sam_web_client

Examples:
    python3 get_gen_counts.py --tag r0103 --outdir gen_counts
    python3 get_gen_counts.py cele1b1s5r0103 nts.mu2e.DIOtail95Mix1BB.MDC2025bi_best_v2_0.root
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent


def read_datasets_c(path):
    """Map short name -> full dataset name from the emplace_back lines of datasets.C (commented lines skipped)."""
    pattern = re.compile(r'^\s*datasets\.emplace_back\(\s*[^,]+,\s*"([^"]+)"\s*,\s*"([^"]+)"')
    names = {}
    with open(path) as f:
        for line in f:
            m = pattern.match(line)
            if m:
                names[m.group(1)] = m.group(2)
    return names


def samweb(*args):
    out = subprocess.run(["samweb", *args], capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError(f"samweb {' '.join(args)} failed: {out.stderr.strip()}")
    return out.stdout


def dataset_of(file_name):
    """Dataset name of a file: drop the sequencer field (tier.owner.desc.config.seq.ext -> tier.owner.desc.config.ext)."""
    fields = file_name.split(".")
    if len(fields) != 6:
        raise ValueError(f"Unexpected file name {file_name}")
    return ".".join(fields[:4] + fields[5:])


def parent_dataset(dataset, tier):
    """Follow the parents of one file of the dataset until a dataset of the given tier is found."""
    current = dataset
    for _ in range(5):
        if current.split(".")[0] == tier:
            return current
        files = samweb("list-files", f"dh.dataset={current} and availability:anylocation with limit 1").split()
        if not files:
            raise RuntimeError(f"No files found for dataset {current}")
        meta = json.loads(samweb("get-metadata", "--json", files[0]))
        # cnf (job configuration tarball) parents are not data
        parents = [p["file_name"] for p in meta.get("parents", []) if not p["file_name"].startswith("cnf.")]
        if not parents:
            raise RuntimeError(f"No data parents found for {files[0]}")
        datasets = {dataset_of(p) for p in parents}
        if len(datasets) > 1:
            raise RuntimeError(f"Several parent datasets for {files[0]}: {sorted(datasets)}")
        current = datasets.pop()
    raise RuntimeError(f"No {tier} parent found for {dataset}")


def read_gen_file(path):
    """Parse a mu2eGenFilterEff output: 'desc, N(events), N(generated), efficiency' after the table line."""
    with open(path) as f:
        lines = [l.strip() for l in f if l.strip()]
    if len(lines) < 2:
        raise RuntimeError(f"No result in {path}")
    fields = [x.strip() for x in lines[1].split(",")]
    return int(fields[1]), int(fields[2])


def gen_counts(parent, outdir, force):
    out = outdir / f"{parent}.gen"
    if out.exists() and not force:
        return read_gen_file(out), out
    n = 1
    while out.exists():  # never overwrite a previous result
        out = outdir / f"{parent}.{n}.gen"
        n += 1
    res = subprocess.run(["mu2eGenFilterEff", f"--outfile={out}", parent], capture_output=True, text=True)
    if res.returncode != 0 or not out.exists():
        raise RuntimeError(f"mu2eGenFilterEff failed for {parent}: {res.stderr.strip()[-500:]}")
    return read_gen_file(out), out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("datasets", nargs="*", help="short names from datasets.C or full dataset names")
    parser.add_argument("--tag", help="select every datasets.C short name ending in this tag (e.g. r0103)")
    parser.add_argument("--datasets-file", default=str(SCRIPT_DIR / "datasets.C"), help="datasets.C to read")
    parser.add_argument("--tier", default="mcs", help="parent data tier to count (default mcs)")
    parser.add_argument("--outdir", default=".", help="directory for the mu2eGenFilterEff outputs (default .)")
    parser.add_argument("--force", action="store_true", help="rerun even if a .gen output exists")
    parser.add_argument("--jobs", type=int, default=4, help="datasets to process in parallel (default 4)")
    args = parser.parse_args()

    for tool in ("samweb", "mu2eGenFilterEff"):
        if not shutil.which(tool):
            sys.exit(f"{tool} not found: run 'muse setup ops' (or 'setup mu2efiletools') first")

    short_names = read_datasets_c(args.datasets_file)
    requests = []  # (label, dataset)
    if args.tag:
        requests += [(s, d) for s, d in short_names.items() if s.endswith(args.tag)]
    for name in args.datasets:
        if name in short_names:
            requests.append((name, short_names[name]))
        elif name.count(".") >= 4:
            requests.append((name.split(".")[2], name))
        else:
            sys.exit(f"Unknown dataset {name}: not a datasets.C short name or a full dataset name")
    if not requests:
        parser.error("no datasets given")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    def process(request):
        label, dataset = request
        try:
            parent = parent_dataset(dataset, args.tier)
            (nevents, ngen), out = gen_counts(parent, outdir, args.force)
            return label, parent, nevents, ngen, None
        except Exception as e:  # report and continue with the other datasets
            return label, dataset, None, None, str(e)

    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        results = list(pool.map(process, requests))

    width = max(len(r[0]) for r in results)
    print(f"{'name':<{width}}  {'N(events)':>10}  {'N(gen)':>12}  {'eff':>9}  parent")
    nfail = 0
    for label, parent, nevents, ngen, err in results:
        if err:
            nfail += 1
            print(f"{label:<{width}}  ERROR: {err}")
            continue
        print(f"{label:<{width}}  {nevents:>10}  {ngen:>12.4g}  {nevents / ngen:>9.3e}  {parent}")
    sys.exit(1 if nfail else 0)


if __name__ == "__main__":
    main()
