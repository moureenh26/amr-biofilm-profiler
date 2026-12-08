#!/usr/bin/env python3
"""Parse AMRFinderPlus + Abricate outputs into tidy 0/1 matrices and MDR calls.

Inputs : results/qc_passed_metadata.tsv, results/screen/{amrfinder,abricate}/
Outputs: results/amr_matrix.csv, results/biofilm_matrix.csv, results/isolates.csv
"""
import argparse
import re
from pathlib import Path

import pandas as pd

# --- decisions to review (see README methods) ---------------------------
MDR_MIN_CLASSES = 3                      # >=3 antimicrobial classes = MDR
EXCLUDE_AMR_CLASSES = {"EFFLUX"}         # not a drug class
EXCLUDE_AMR_SYMBOL_PREFIX = ("blaEC",)   # intrinsic chromosomal E. coli ampC
# intrinsic efflux genes / regulators of beta-lactam genes (not resistance by themselves)
EXCLUDE_AMR_SYMBOLS = {"mepA", "tet(38)", "blaI", "blaR1", "mecR1", "mecI"}
# biofilm-associated gene names looked for in VFDB / custom-panel hits
BIOFILM_PATTERN = re.compile(
    r"^(fim[A-Z]|csg[A-Z]|pga[A-D]|bcs[A-Z]|flu|agn43|ica[A-D]|bap|"
    r"fnb[AB]|clf[AB]|sdr[CDE]|cna|eno|ebp[S]|atl|sarA|agr[A-D]|"
    r"ecp[A-E]|yeh[A-D]|bcf[A-G]|fdeC|ehaA|tia|ycb[A-F])", re.I)
# ------------------------------------------------------------------------


def read_amrfinder(path):
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    return df[df["Type"] == "AMR"] if "Type" in df else df.iloc[0:0]


def read_abricate(path):
    try:
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=["GENE"])


def amr_classes(df):
    classes = set()
    for _, r in df.iterrows():
        if r["Element symbol"] in EXCLUDE_AMR_SYMBOLS or r["Element symbol"].startswith(EXCLUDE_AMR_SYMBOL_PREFIX):
            continue
        for c in re.split(r"[/;]", r["Class"]):
            c = c.strip()
            if c and c != "NA" and c not in EXCLUDE_AMR_CLASSES:
                classes.add(c)
    return classes


def to_matrix(rows, index):
    m = pd.DataFrame(rows, index=index).fillna(0).astype(int)
    return m.loc[:, sorted(m.columns)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--meta", default="results/qc_passed_metadata.tsv")
    ap.add_argument("--screen", default="results/screen")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()

    meta = pd.read_csv(a.meta, sep="\t", dtype=str)
    screen, out = Path(a.screen), Path(a.out)
    amr_rows, bio_rows, iso = {}, {}, []
    class_counts = {}

    for _, r in meta.iterrows():
        acc = r["accession"]
        f = screen / "amrfinder" / f"{acc}.tsv"
        if not f.exists():
            print(f"WARNING: no AMRFinder output for {acc}")
            continue
        amr = read_amrfinder(f)
        amr_rows[acc] = {s: 1 for s in amr["Element symbol"]}
        cls = amr_classes(amr)
        for c in cls:
            class_counts[c] = class_counts.get(c, 0) + 1

        genes = set()
        for g in (screen / "abricate").glob(f"{acc}.*.tsv"):
            genes |= {x for x in read_abricate(g)["GENE"] if BIOFILM_PATTERN.match(x)}
        bio_rows[acc] = {g: 1 for g in genes}

        iso.append({"accession": acc, "species": r["species"],
                    "country": r["country"],
                    "year": int(float(r["year"])) if r["year"] not in ("", "nan") and pd.notna(r["year"]) else "",
                    "n_amr_genes": len(amr_rows[acc]),
                    "n_amr_classes": len(cls),
                    "amr_classes": ";".join(sorted(cls)),
                    "MDR": int(len(cls) >= MDR_MIN_CLASSES)})

    idx = list(amr_rows)
    out.mkdir(parents=True, exist_ok=True)
    to_matrix(list(amr_rows.values()), idx).rename_axis("accession").to_csv(out / "amr_matrix.csv")
    to_matrix([bio_rows[i] for i in idx], idx).rename_axis("accession").to_csv(out / "biofilm_matrix.csv")
    isolates = pd.DataFrame(iso)
    isolates.to_csv(out / "isolates.csv", index=False)

    print(f"Isolates parsed: {len(isolates)}")
    print(isolates.groupby("species")["MDR"].agg(["sum", "count"]).to_string())
    print("\nDrug classes counted toward MDR (isolates per class) - REVIEW:")
    print(pd.Series(class_counts).sort_values(ascending=False).to_string())


if __name__ == "__main__":
    main()
