#!/usr/bin/env python3
"""Before / after the numu_round3af numu CC BDT (numu_bdt.py) in the
presel+uboone selection, on MC (the simulation charge correction applied):

  old      cuts.CHAINS["presel+uboone"]: shipped numu_score < SCORE_CUTS["wc_numu"]
  swap     the same thresholds with numu_score_3af ("presel+uboone_numu3af_oldcuts")
  retuned  the score thresholds (wc_numu on numu_score_3af, ub_numu, ub_other,
           wc_nue) re-optimised on a grid around the current ones, as the
           Nov18 tuning: maximise eff x purity of the worse file half (even /
           odd files)
  old_retuned  the same retuning with the shipped numu_score: what retuning alone gains

Outputs (-o):
  numu_scores_nminus1.png   numu_score and numu_score_3af with every other
                            cut of the old selection applied (stacked by
                            truth group, per 1e20 POT), thresholds marked
  numu_cut_scan.png         efficiency vs purity scanning the wc_numu
                            threshold alone, old against new score, the
                            other cuts fixed (and with the retuned ones)
  numu_selections.png       efficiency, purity and eff x purity of the three
                            selections; background make-up after each
  numu_final_energy.png     shower-energy distributions after each
  numu_cutflows.csv, numu_tuning.txt   cutflow per selection; the scan result

  python analysis_village/SinglePhotonWC/compare_numu_score.py -i <MC .df> --uboone-bdt <dir> -o numu_compare/ [--cache <dir>]
"""

import argparse
import itertools
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from analysis_village.SinglePhotonWC import cuts, cutflow  # noqa: E402
from analysis_village.SinglePhotonWC.plot_selection import GROUPS, load_cached, stack, fs  # noqa: E402

GRID = dict(   # threshold values scanned per score cut (the current ones are on the grid)
    wc_numu=np.round(np.arange(-2.0, 2.01, 0.2), 2),
    ub_numu=np.round(np.arange(0.4, 2.01, 0.2), 2),
    ub_other=np.round(np.arange(-0.5, 0.51, 0.1), 2),
    wc_nue=np.round(np.arange(4.5, 8.01, 0.5), 2),
)
SCORE_COLS = dict(wc_numu=("numu_score", "<"), ub_numu=("ub_numu", ">"), ub_other=("ub_other", ">"), wc_nue=("nue_score", "<"))
COLORS = {"old": "#a3a29d", "old_retuned": "#7f5bd5", "swap": "#2a78d6", "retuned": "#1f1f1e"}


def chain_for(th, numu):
    return {**cuts.PRESELECTION, **cuts.ub_selection({**cuts.SCORE_CUTS, **th}, numu=numu)}


def stats(w, m, pot, chain):
    t = cutflow.cutflow(w, m, pot, chain)
    r = t.iloc[-1]
    return r, t


def tune(w, m, half, numu="numu_score_3af"):
    """Grid scan of the score thresholds (the other cuts fixed); candidate-level efficiency (signal candidates /
    signal neutrinos: duplicate signal candidates are rare) and purity per file half. Returns (the thresholds with
    the best eff x purity of the worse half, the table of every point); the chosen point is re-checked exactly."""
    full = chain_for({}, numu)
    base = cuts.passes(w, {k: c for k, c in full.items() if k not in SCORE_COLS}).to_numpy()
    sig = cuts.is_signal_cat(w.cat).to_numpy()
    cols = {k: (numu if k == "wc_numu" else col) for k, (col, _) in SCORE_COLS.items()}
    H = {}
    for h in (0, 1):
        s = base & (half(w.index) == h)
        H[h] = (sig[s], {k: w[cols[k]].to_numpy(float)[s] for k in SCORE_COLS},
                cuts.is_signal_cat(m.cat[half(m.index) == h]).sum())
    rows = []
    for combo in itertools.product(*GRID.values()):
        th = dict(zip(GRID, combo))
        r = dict(th)
        for h, (sg, v, nsig) in H.items():
            keep = np.ones(len(sg), bool)
            for k, t in th.items():
                keep &= (v[k] < t) if SCORE_COLS[k][1] == "<" else (v[k] > t)
            ns, n = (keep & sg).sum(), keep.sum()
            e, p = ns / nsig, (ns / n if n else 0.0)
            r["eff%d" % h], r["pur%d" % h], r["fom%d" % h] = e, p, e * p
        r["fom_worse"] = min(r["fom0"], r["fom1"])
        rows.append(r)
    T = pd.DataFrame(rows).sort_values("fom_worse", ascending=False)
    return {k: float(T.iloc[0][k]) for k in GRID}, T


def plot_nminus1(w, sc, out):
    old = cuts.CHAINS["presel+uboone"]
    q = w[cuts.passes(w, {k: v for k, v in old.items() if k != "wc_numu"})]
    fig, axs = plt.subplots(1, 2, figsize=(16, 6), sharey=True)
    bins = np.linspace(-4, 4, 41)
    for a, col, lab in zip(axs, ["numu_score", "numu_score_3af"], ["shipped numu_score", "numu_round3af numu_score_3af"]):
        stack(a, q.assign(_v=q[col].clip(bins[0] + 1e-6, bins[-1] - 1e-6)), "_v", bins, sc)
        a.axvline(cuts.SCORE_CUTS["wc_numu"], color="#222", lw=1.6, ls="--")
        s = cuts.is_signal_cat(q.cat)
        k = q[col] < cuts.SCORE_CUTS["wc_numu"]
        a.set_title("%s (overflow in the end bins)\ncut < %g keeps %.1f%% of signal, %.1f%% of background (all other cuts applied)"
                    % (lab, cuts.SCORE_CUTS["wc_numu"], 100 * k[s].mean(), 100 * k[~s].mean()), loc="left", fontsize=fs(10))
        a.set_xlabel(col)
    axs[0].set_ylabel("candidates / 1e20 POT")
    axs[1].legend(frameon=False, fontsize=fs(8))
    fig.tight_layout()
    fig.savefig(os.path.join(out, "numu_scores_nminus1.png"), dpi=130)
    plt.close(fig)


def plot_scan(w, m, best, out):
    """eff vs purity scanning wc_numu alone."""
    sig = cuts.is_signal_cat(w.cat).to_numpy()
    nsig = cuts.is_signal_cat(m.cat).sum()
    fig, a = plt.subplots(figsize=(8.5, 6.5))
    rows = []
    for lab, col, th, colr in [("shipped numu_score, other cuts as now", "numu_score", {}, COLORS["old"]),
                               ("numu_score_3af, other cuts as now", "numu_score_3af", {}, COLORS["swap"]),
                               ("numu_score_3af, other cuts retuned", "numu_score_3af",
                                {k: v for k, v in best.items() if k != "wc_numu"}, COLORS["retuned"])]:
        ch = chain_for(th, col)
        base = cuts.passes(w, {k: c for k, c in ch.items() if k != "wc_numu"}).to_numpy()
        v = w[col].to_numpy(float)
        E, P = [], []
        for t in np.arange(-4, 4.01, 0.1):
            keep = base & (v < t)
            E.append(100 * (keep & sig).sum() / nsig)
            P.append(100 * (keep & sig).sum() / max(keep.sum(), 1))
            rows.append(dict(curve=lab, threshold=t, eff=E[-1], purity=P[-1]))
        a.plot(P, E, "-", color=colr, lw=1.8, label=lab)
        for t0, mk in [(cuts.SCORE_CUTS["wc_numu"], "o"), (best["wc_numu"], "s")]:
            keep = base & (v < t0)
            a.plot(100 * (keep & sig).sum() / max(keep.sum(), 1), 100 * (keep & sig).sum() / nsig, mk, color=colr, ms=7)
    a.plot([], [], "o", color="#555", label="threshold %g (current)" % cuts.SCORE_CUTS["wc_numu"])
    a.plot([], [], "s", color="#555", label="threshold %g (retuned)" % best["wc_numu"])
    a.set_xlabel("purity [%]")
    a.set_ylabel("efficiency [%]")
    a.set_title("Scanning the wc_numu threshold (cut: score < threshold)", loc="left", fontsize=fs(10.5))
    a.legend(frameon=False, fontsize=fs(9))
    a.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "numu_cut_scan.png"), dpi=130)
    plt.close(fig)
    return pd.DataFrame(rows)


BKG = [(lab, cs, c) for lab, cs, c in GROUPS if not set(cs) & set(cuts.SIGNAL_CATEGORIES)]


def plot_selections(res, sc, out):
    fig, axs = plt.subplots(1, 2, figsize=(16, 7))
    a = axs[0]
    names = list(res)
    x = np.arange(3)
    for i, n in enumerate(names):
        r = res[n]["row"]
        vals = [r.eff, r.purity, r.eff * r.purity / 100]
        errs = [r.eff_err, r.purity_err, r.eff * r.purity / 100 * np.hypot(r.eff_err / r.eff, r.purity_err / r.purity)]
        wd = 0.8 / len(names)
        b = a.bar(x + (i - (len(names) - 1) / 2) * wd, vals, wd * 0.92, yerr=errs, color=COLORS[n], label=res[n]["label"], capsize=3)
        a.bar_label(b, fmt="%.1f", padding=2, fontsize=fs(8.5))
    a.set_xticks(x)
    a.set_xticklabels(["efficiency [%]", "purity [%]", "eff × purity [%]"])
    top = max(max(r.eff + r.eff_err, r.purity + r.purity_err) for r in (res[n]["row"] for n in names))
    a.set_ylim(0, 1.15 * top)
    a.legend(frameon=False, fontsize=fs(9), loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2)
    a.set_title("After the full selection (MC)", loc="left", fontsize=fs(10.5))
    a = axs[1]
    left = np.zeros(len(names))
    for lab, cs, c in BKG:
        v = np.array([res[n]["sel"].cat.isin(cs).sum() * sc for n in names])
        a.barh(np.arange(len(names)), v, left=left, color=c, label=lab, edgecolor="white", linewidth=0.6)
        left += v
    a.set_yticks(np.arange(len(names)))
    a.set_yticklabels([res[n]["label"] for n in names], fontsize=fs(9))
    a.set_xlabel("background candidates / 1e20 POT")
    a.legend(frameon=False, fontsize=fs(8), loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2)
    a.set_title("Background make-up after the full selection", loc="left", fontsize=fs(10.5))
    fig.tight_layout()
    fig.savefig(os.path.join(out, "numu_selections.png"), dpi=130)
    plt.close(fig)


def plot_energy(res, sc, out):
    from analysis_village.SinglePhotonWC.plot_selection import ENERGY_BINS
    fig, axs = plt.subplots(1, 2, figsize=(16, 5.5), sharex=True)
    c = 0.5 * (ENERGY_BINS[1:] + ENERGY_BINS[:-1])
    for n, d in res.items():
        s = cuts.is_signal_cat(d["sel"].cat)
        for a, m, lab in [(axs[0], s, "signal"), (axs[1], ~s, "background")]:
            h = np.histogram(d["sel"].shw_sp_energy[m], ENERGY_BINS)[0]
            a.stairs(h * sc, ENERGY_BINS, color=COLORS[n], lw=2, label="%s: %.1f" % (d["label"], h.sum() * sc))
            a.errorbar(c, h * sc, np.sqrt(h) * sc, fmt="none", color=COLORS[n], lw=1)
            a.set_title(lab, loc="left")
    for a in axs:
        a.set_xlabel("shw_sp_energy [MeV]")
        a.set_ylim(bottom=0)
        a.legend(frameon=False, fontsize=fs(9), title="candidates / 1e20 POT")
    axs[0].set_ylabel("candidates / 1e20 POT / 100 MeV")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "numu_final_energy.png"), dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--inputs", nargs="+", required=True)
    ap.add_argument("--uboone-bdt", required=True)
    ap.add_argument("-o", "--outdir", default="numu_compare")
    ap.add_argument("--cache")
    ap.add_argument("-j", "--nproc", type=int)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    w, m, pot = load_cached(args.inputs, args.uboone_bdt, args.cache, args.nproc)
    if "numu_score_3af" not in w:
        sys.exit("no numu_score_3af: the inputs need the numuobj table (configs with numu_bdt.make_wc_numuobj_df)")
    sc = 1e20 / pot
    half = lambda idx: idx.get_level_values("file").to_numpy() % 2
    best, T = tune(w, m, half)
    T.head(50).to_csv(os.path.join(args.outdir, "numu_tuning_top50.csv"), index=False, float_format="%.4g")
    best_old, T_old = tune(w, m, half, numu="numu_score")
    T_old.head(50).to_csv(os.path.join(args.outdir, "numu_tuning_top50_shipped.csv"), index=False, float_format="%.4g")
    sels = {"old": ("shipped numu_score, current cuts", cuts.CHAINS["presel+uboone"]),
            "old_retuned": ("shipped numu_score, retuned cuts", chain_for(best_old, "numu_score")),
            "swap": ("numu_score_3af, current cuts", cuts.CHAINS["presel+uboone_numu3af_oldcuts"]),
            "retuned": ("numu_score_3af, retuned cuts", chain_for(best, "numu_score_3af"))}
    res, lines, flows = {}, [], []
    for n, (lab, ch) in sels.items():
        r, t = stats(w, m, pot, ch)
        res[n] = dict(label=lab, row=r, sel=w[cuts.passes(w, ch)])
        flows.append(t.assign(selection=n))
        hr = []
        for h in (0, 1):
            rh, _ = stats(w[half(w.index) == h], m[half(m.index) == h], pot / 2, ch)
            hr.append("half %d: eff %.1f%% purity %.1f%%" % (h, rh.eff, rh.purity))
        lines.append("%-36s eff %.2f +- %.2f %%, purity %.2f +- %.2f %%, eff x purity %.2f %%; signal %.1f, background %.1f / 1e20 POT (%s)"
                     % (lab, r.eff, r.eff_err, r.purity, r.purity_err, r.eff * r.purity / 100,
                        cuts.is_signal_cat(res[n]["sel"].cat).sum() * sc, (~cuts.is_signal_cat(res[n]["sel"].cat)).sum() * sc,
                        "; ".join(hr)))
    lines = ["MC: %d candidates, %.3g POT; current thresholds %s" % (len(w), pot, {k: cuts.SCORE_CUTS[k] for k in GRID}),
             "retuned (best eff x purity of the worse file half on the grid): numu_score_3af %s; shipped numu_score %s"
             % (best, best_old), ""] + lines
    pd.concat(flows).to_csv(os.path.join(args.outdir, "numu_cutflows.csv"), float_format="%.4g")
    plot_nminus1(w, sc, args.outdir)
    plot_scan(w, m, best, args.outdir).to_csv(os.path.join(args.outdir, "numu_cut_scan.csv"), index=False, float_format="%.4g")
    plot_selections(res, sc, args.outdir)
    plot_energy(res, sc, args.outdir)
    open(os.path.join(args.outdir, "numu_tuning.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("wrote the plots to %s" % args.outdir)


if __name__ == "__main__":
    main()
