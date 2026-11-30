#!/usr/bin/env python3
"""Convert FixedFOM_WithMultiwire *_mwfom.root friends (RNTuple 'bnbinfo') to TTree sidecars
*_mwfom_tree.root with the columns dataquality.py needs. Needed because uproot 5.5.1 (fitter env)
reads only the last cluster group of these RNTuples. Run with a python that has PyROOT:
    python3 mwfom_to_ttree.py data/sbnd_run1_part1_mwfom.root [...]
"""
import sys
import ROOT

COLS = ["run", "subrun", "event", "t", "FOM_best", "FOM_mw", "FOM_mw_or_best", "mw_status", "w_effpot"]
for src in sys.argv[1:]:
    dst = src.replace("_mwfom.root", "_mwfom_tree.root")
    df = ROOT.RDataFrame("bnbinfo", src)
    have = set(str(c) for c in df.GetColumnNames())
    cols = [c for c in COLS if c in have]
    n = df.Count().GetValue()
    df.Snapshot("bnbinfo", dst, cols)
    print(f"{src} -> {dst}: {n} rows, columns {cols}")
