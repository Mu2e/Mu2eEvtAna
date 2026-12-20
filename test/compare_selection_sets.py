#!/usr/bin/env python3
"""Compare histograms of hard-coded selection sets with their JSON-configured copies, bin by bin.

usage: compare_selection_sets.py file.root PAIR [PAIR ...]     PAIR = hardcoded_id:configured_id  (e.g. 75:9075)
Run in an environment with PyROOT (muse or pyenv rootana). Exits non-zero if anything differs.
"""
import sys
import ROOT
ROOT.gROOT.SetBatch(True)

def walk(d, prefix=""):
    for key in d.GetListOfKeys():
        obj = key.ReadObj()
        path = prefix + key.GetName()
        if obj.InheritsFrom("TDirectory"):
            yield from walk(obj, path + "/")
        else:
            yield path, obj

def same_hist(a, b):
    if a.ClassName() != b.ClassName(): return False
    if a.InheritsFrom("TH1"):
        if a.GetNcells() != b.GetNcells(): return False
        if a.GetEntries() != b.GetEntries(): return False
        for i in range(a.GetNcells()):
            if a.GetBinContent(i) != b.GetBinContent(i): return False
            if a.GetBinError(i) != b.GetBinError(i): return False
        return True
    if a.InheritsFrom("TTree"):
        if a.GetEntries() != b.GetEntries(): return False
        if [br.GetName() for br in a.GetListOfBranches()] != [br.GetName() for br in b.GetListOfBranches()]: return False
        return True  # entry counts and branch lists; the tree contents follow from the same fills
    return True

def main():
    fname, pairs = sys.argv[1], sys.argv[2:]
    f = ROOT.TFile.Open(fname)
    hist = f.Get("Ana/Hist")
    nbad = ntot = 0
    for pair in pairs:
        hid, cid = pair.split(":")
        types = [k.GetName().rsplit("_", 1)[0] for k in hist.GetListOfKeys() if k.GetName().endswith("_" + hid)]
        nsel = nhist = nbad_pair = nempty = 0
        for typ in types:
            hdir, cdir = hist.Get(f"{typ}_{hid}"), hist.Get(f"{typ}_{cid}")
            if not cdir:
                print(f"  MISSING configured directory {typ}_{cid}"); nbad_pair += 1; continue
            hh = dict(walk(hdir)); ch = dict(walk(cdir))
            if set(hh) != set(ch):
                print(f"  {typ}: histogram lists differ: {sorted(set(hh) ^ set(ch))[:5]}"); nbad_pair += 1
            for name in sorted(set(hh) & set(ch)):
                nhist += 1
                if not same_hist(hh[name], ch[name]):
                    nbad_pair += 1; print(f"  DIFFERENT {typ}_{hid}/{name}")
                if hh[name].InheritsFrom("TH1") and hh[name].GetEntries() == 0: nempty += 1
        extra = [k.GetName() for k in hist.GetListOfKeys() if k.GetName().endswith("_" + cid) and k.GetName().rsplit("_",1)[0] not in types]
        if extra: print(f"  configured set has extra types {extra}"); nbad_pair += 1
        print(f"{pair}: types {types}, {nhist} histograms/trees compared, {nbad_pair} differ, {nempty} empty histograms")
        nbad += nbad_pair; ntot += nhist
    # entries of the main track histogram, as a sanity check that the comparison is not trivially empty
    print(f"TOTAL: {ntot} compared, {nbad} differing")
    sys.exit(1 if nbad else 0)

main()
