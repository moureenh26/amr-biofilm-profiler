#!/usr/bin/env python3
"""AMR-biofilm co-occurrence statistics and figures.

Inputs : results/isolates.csv, amr_matrix.csv, biofilm_matrix.csv, mlst_forced.tsv
Outputs: results/prevalence.csv
         results/resistance_count_tests.csv   (biofilm gene vs number of drug classes)
         results/cooccurrence_stats.csv       (biofilm gene vs drug class, Fisher)
         results/qc_biofilm_heatmap_<species>.png, results/biofilm_summary_plot.png (300 DPI)
Each test is run on all isolates ("all") and on a lineage-thinned subset with one
isolate per sequence type per country ("one_per_ST_country").
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.patches import Patch
from scipy import stats

# ---- analysis choices (state these in the methods) -----------------------
LO, HI, MIN_MINOR = 0.10, 0.90, 5   # test only features with 10-90% prevalence, >=5 per side
FDR = 0.05
# ---- palette (validated reference palette, light surface) ----------------
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
COUNTRY_COLORS = {"Bangladesh": BLUE, "India": ORANGE, "Pakistan": AQUA}
SPECIES_LABEL = {"Ecoli": "Escherichia coli", "Saureus": "Staphylococcus aureus"}


def bh(p):
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    adj = p[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(adj, 1)
    return out


def variable_cols(df, lo=LO, hi=HI, min_minor=MIN_MINOR):
    n, s = len(df), df.sum()
    minor = np.minimum(s, n - s)
    return [c for c in df.columns if minor[c] >= min_minor and lo <= s[c] / n <= hi]


def load(res):
    iso = pd.read_csv(res / "isolates.csv", dtype={"accession": str}).set_index("accession")
    bio = pd.read_csv(res / "biofilm_matrix.csv", index_col=0)
    cls = pd.DataFrame({a: {c: 1 for c in str(v).split(";") if c and c != "nan"}
                        for a, v in iso["amr_classes"].items()}).T.fillna(0).astype(int)
    cls = cls.reindex(iso.index).fillna(0).astype(int)
    m = pd.read_csv(res / "mlst_forced.tsv", sep="\t", header=None, usecols=[0, 2],
                    names=["file", "ST"], dtype=str)
    m["accession"] = m["file"].str.extract(r"(GCA_\d+\.\d+)")
    m = m.dropna(subset=["accession"]).drop_duplicates("accession")
    m["ST"] = m["ST"].replace({"-": "NT", "~": "NT"}).fillna("NT")
    iso["ST"] = m.set_index("accession")["ST"].reindex(iso.index).fillna("NT")
    return iso, bio.reindex(iso.index).fillna(0).astype(int), cls


def thin(iso):
    """One isolate per (ST, country); untypeable isolates are all kept."""
    nt = iso[iso["ST"] == "NT"]
    typed = iso[iso["ST"] != "NT"].groupby(["ST", "country"], sort=False).head(1)
    return pd.concat([typed, nt]).index


def fisher_row(x, y):
    a = int(((x == 1) & (y == 1)).sum()); b = int(((x == 1) & (y == 0)).sum())
    c = int(((x == 0) & (y == 1)).sum()); d = int(((x == 0) & (y == 0)).sum())
    _, p = stats.fisher_exact([[a, b], [c, d]])
    or_ = (a + .5) * (d + .5) / ((b + .5) * (c + .5))
    se = np.sqrt(1 / (a + .5) + 1 / (b + .5) + 1 / (c + .5) + 1 / (d + .5))
    return dict(a_both=a, b_gene_only=b, c_class_only=c, d_neither=d, odds_ratio=or_,
                ci_low=np.exp(np.log(or_) - 1.96 * se), ci_high=np.exp(np.log(or_) + 1.96 * se), p=p)


def analyse(sp, iso, bio, cls, tag):
    idx = iso.index
    genes = variable_cols(bio.loc[idx])
    classes = variable_cols(cls.loc[idx])
    fr, cr = [], []
    for g in genes:
        x = bio.loc[idx, g]
        for f in classes:
            fr.append(dict(species=sp, analysis=tag, n=len(idx), biofilm_gene=g, drug_class=f,
                           **fisher_row(x, cls.loc[idx, f])))
        has, no = iso.loc[x[x == 1].index, "n_amr_classes"], iso.loc[x[x == 0].index, "n_amr_classes"]
        u, p = stats.mannwhitneyu(has, no, alternative="two-sided")
        cr.append(dict(species=sp, analysis=tag, n=len(idx), biofilm_gene=g, n_with=len(has),
                       n_without=len(no), median_classes_with=has.median(),
                       median_classes_without=no.median(), rank_biserial=2 * u / (len(has) * len(no)) - 1, p=p))
    fr, cr = pd.DataFrame(fr), pd.DataFrame(cr)
    for d in (fr, cr):
        if len(d):
            d["q_BH"] = bh(d["p"].values)
    return fr, cr


def prevalence(iso, bio, cls):
    rows = []
    for sp, sub in iso.groupby("species"):
        for grp, ids in [("All", sub.index)] + [(c, g.index) for c, g in sub.groupby("country")]:
            for kind, m in (("biofilm_gene", bio), ("drug_class", cls)):
                s = m.loc[ids].sum()
                rows += [dict(species=sp, group=grp, type=kind, feature=f, n=len(ids), count=int(s[f]),
                              pct=round(100 * s[f] / len(ids), 1)) for f in m.columns]
    return pd.DataFrame(rows)


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.yaxis.grid(True, color=GRID, lw=.8)
    ax.set_axisbelow(True)


def heatmap(sp, iso, bio, out):
    cols = variable_cols(bio.loc[iso.index], lo=0.02, hi=0.98, min_minor=3)
    if len(cols) < 2:
        print(f"  (heatmap skipped for {sp}: <2 variable genes)")
        return
    data = bio.loc[iso.index, cols]
    rc = pd.DataFrame({"Country": iso["country"].map(COUNTRY_COLORS).fillna("#bbbbbb"),
                       "MDR": iso["MDR"].map({1: INK, 0: "#dddddd"})}, index=iso.index)
    g = sns.clustermap(data, cmap=matplotlib.colors.ListedColormap(["#eeeeee", BLUE]),
                       method="average", metric="hamming", row_colors=rc, cbar_pos=None,
                       figsize=(max(5, .45 * len(cols) + 3), 8), yticklabels=False,
                       linewidths=0, dendrogram_ratio=(.12, .08), vmin=0, vmax=1)
    g.ax_heatmap.set_ylabel(f"{SPECIES_LABEL[sp]} isolates (n={len(iso)})", color=INK2)
    g.ax_heatmap.tick_params(axis="x", labelsize=8, colors=INK2)
    handles = [Patch(color=c, label=k) for k, c in COUNTRY_COLORS.items() if k in set(iso["country"])]
    handles += [Patch(color=INK, label="MDR (>=3 classes)"), Patch(color="#dddddd", label="Not MDR"),
                Patch(color=BLUE, label="Gene present"), Patch(color="#eeeeee", label="Gene absent")]
    g.ax_heatmap.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, fontsize=8)
    g.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(g.fig)


def summary_plot(iso, bio, ncl, out):
    sps = [s for s in ("Ecoli", "Saureus") if s in set(iso["species"])]
    sets = {s: variable_cols(bio.loc[iso.index[iso["species"] == s]]) for s in sps}
    sps = [s for s in sps if sets[s]]
    if not sps:
        print("  (summary plot skipped: no variable biofilm genes)")
        return
    fig, axes = plt.subplots(1, len(sps), figsize=(3 + 1.1 * sum(len(sets[s]) for s in sps), 4.2),
                             gridspec_kw={"width_ratios": [len(sets[s]) + 1 for s in sps]}, squeeze=False)
    for ax, sp in zip(axes[0], sps):
        sub = iso[iso["species"] == sp]
        high = sub["n_amr_classes"] > sub["n_amr_classes"].median()
        genes, x, w = sets[sp], np.arange(len(sets[sp])), 0.38
        lowp = [100 * bio.loc[sub.index[~high], g].mean() for g in genes]
        highp = [100 * bio.loc[sub.index[high], g].mean() for g in genes]
        ax.bar(x - w / 2 - .01, lowp, w, color=BLUE, label=f"Fewer classes (n={(~high).sum()})")
        ax.bar(x + w / 2 + .01, highp, w, color=ORANGE, label=f"More classes (n={high.sum()})")
        t = ncl[(ncl.species == sp) & (ncl.analysis == "all")].set_index("biofilm_gene")
        for i, g in enumerate(genes):
            if g in t.index and t.loc[g, "q_BH"] < FDR:
                ax.text(i, max(lowp[i], highp[i]) + 2, "*", ha="center", color=INK, fontsize=14)
        ax.set_xticks(x, genes, rotation=45, ha="right")
        ax.set_ylim(0, 128)
        ax.set_yticks(range(0, 101, 20))
        ax.set_ylabel("Isolates carrying gene (%)", color=INK2, fontsize=9)
        ax.set_title(SPECIES_LABEL[sp], color=INK, fontsize=10, loc="left", style="italic")
        style(ax)
        ax.legend(frameon=False, fontsize=8, loc="upper left", ncol=1)
    fig.text(0.01, 0.005, "Split at the species median number of drug classes. * = FDR < 0.05 "
             "(Mann-Whitney, resistance-class count by gene carriage).", fontsize=7, color=INK2)
    fig.tight_layout(rect=(0, .03, 1, 1))
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", default="results")
    res = Path(ap.parse_args().results)
    iso, bio, cls = load(res)
    prevalence(iso, bio, cls).to_csv(res / "prevalence.csv", index=False)

    fisher, ncl = [], []
    for sp, sub in iso.groupby("species"):
        for tag, ids in (("all", sub.index), ("one_per_ST_country", thin(sub))):
            f, c = analyse(sp, sub.loc[ids], bio, cls, tag)
            fisher.append(f); ncl.append(c)
            print(f"{sp:8s} {tag:19s} n={len(ids):3d}  "
                  f"genes tested={c['biofilm_gene'].nunique() if len(c) else 0}")
    fisher = pd.concat(fisher, ignore_index=True); ncl = pd.concat(ncl, ignore_index=True)
    fisher.to_csv(res / "cooccurrence_stats.csv", index=False)
    ncl.to_csv(res / "resistance_count_tests.csv", index=False)

    for sp, sub in iso.groupby("species"):
        heatmap(sp, sub, bio, res / f"qc_biofilm_heatmap_{sp}.png")
    summary_plot(iso, bio, ncl, res / "biofilm_summary_plot.png")

    print("\nSignificant (FDR<0.05):")
    for name, d in (("resistance-count tests", ncl), ("gene x class Fisher", fisher)):
        if len(d):
            print(f"  {name}:\n" + d[d.q_BH < FDR].groupby(["species", "analysis"]).size().to_string())
    print("\nTop 8 gene x class pairs by q (all isolates):")
    show = fisher[fisher.analysis == "all"].sort_values("p").head(8)
    print(show[["species", "biofilm_gene", "drug_class", "odds_ratio", "ci_low", "ci_high", "p", "q_BH"]]
          .round(3).to_string(index=False))


if __name__ == "__main__":
    main()
