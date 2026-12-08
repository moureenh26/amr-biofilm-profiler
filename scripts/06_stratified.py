#!/usr/bin/env python3
"""Gene x drug-class association within sequence types (Cochran-Mantel-Haenszel).

Re-tests the pairs from the pooled 'all' analysis, comparing isolates only with
others of the same ST. Untypeable isolates are left out (no known lineage).
A stratum is informative only if both gene and class vary inside it.
"""
import numpy as np
import pandas as pd
from scipy import stats

MIN_INFORMATIVE = 10  # isolates in informative strata needed to run a test


def cmh(x, y, strata):
    num = var = R = S = PR = PSQR = QS = 0.0
    k = n_inf = 0
    for _, i in pd.Series(strata).groupby(strata).indices.items():
        xs, ys, n = x[i], y[i], len(i)
        if n < 2 or xs.min() == xs.max() or ys.min() == ys.max():
            continue
        a = ((xs == 1) & (ys == 1)).sum(); b = ((xs == 1) & (ys == 0)).sum()
        c = ((xs == 0) & (ys == 1)).sum(); d = ((xs == 0) & (ys == 0)).sum()
        num += a - (a + b) * (a + c) / n
        var += (a + b) * (c + d) * (a + c) * (b + d) / (n * n * (n - 1))
        r, s, P, Q = a * d / n, b * c / n, (a + d) / n, (b + c) / n
        R += r; S += s; PR += P * r; PSQR += P * s + Q * r; QS += Q * s
        k += 1; n_inf += n
    out = dict(informative_STs=k, informative_n=n_inf, or_MH=np.nan, ci_low=np.nan,
               ci_high=np.nan, p=np.nan)
    if n_inf < MIN_INFORMATIVE:
        return out
    out["p"] = stats.chi2.sf(max(abs(num) - 0.5, 0) ** 2 / var, 1)
    out["or_MH"] = R / S if S else np.inf
    if R and S:  # Robins-Breslow-Greenland interval
        se = np.sqrt(PR / (2 * R * R) + PSQR / (2 * R * S) + QS / (2 * S * S))
        out["ci_low"], out["ci_high"] = np.exp(np.log(R / S) + np.array([-1.96, 1.96]) * se)
    return out


def bh(p):
    n, order = len(p), np.argsort(p)
    adj = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n); out[order] = np.minimum(adj, 1)
    return out


def main():
    iso = pd.read_csv("results/isolates.csv").set_index("accession")
    bio = pd.read_csv("results/biofilm_matrix.csv", index_col=0)
    m = pd.read_csv("results/mlst_forced.tsv", sep="\t", header=None, usecols=[0, 2],
                    names=["file", "ST"], dtype=str)
    m["accession"] = m.file.str.extract(r"(GCA_\d+\.\d+)")
    m = m.dropna(subset=["accession"]).drop_duplicates("accession")
    iso["ST"] = m.set_index("accession").ST.reindex(iso.index)
    pooled = pd.read_csv("results/cooccurrence_stats.csv")
    pooled = pooled[pooled.analysis == "all"]
    rows = []
    for r in pooled.itertuples():
        e = iso[(iso.species == r.species) & iso.ST.notna() & ~iso.ST.isin(["-", "~"])]
        x = bio[r.biofilm_gene].reindex(e.index).fillna(0).to_numpy()
        y = e.amr_classes.fillna("").map(lambda s: int(r.drug_class in s.split(";"))).to_numpy()
        rows.append(dict(species=r.species, biofilm_gene=r.biofilm_gene, drug_class=r.drug_class,
                         or_pooled=r.odds_ratio, q_pooled=r.q_BH, **cmh(x, y, e.ST.to_numpy())))
    out = pd.DataFrame(rows)
    out["q_MH"] = np.nan
    for sp, g in out[out.p.notna()].groupby("species"):
        out.loc[g.index, "q_MH"] = bh(g.p.to_numpy())
    out.to_csv("results/stratified_stats.csv", index=False)
    for sp, g in out.groupby("species"):
        sig = g[g.q_pooled < 0.05]
        print(f"\n{sp}: {len(sig)} pairs significant when pooled")
        print("  not testable within ST:", int(sig.p.isna().sum()))
        print("  tested, no longer significant:", int((sig.q_MH >= 0.05).sum()))
        print("  still significant within ST:", int((sig.q_MH < 0.05).sum()))
        keep = g[g.q_MH < 0.05].sort_values("q_MH")
        if len(keep):
            print(keep[["biofilm_gene", "drug_class", "or_pooled", "or_MH", "informative_STs",
                        "informative_n", "q_MH"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
