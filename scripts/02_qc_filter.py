#!/usr/bin/env python3
"""Cohort selection + assembly QC.

Reads the metadata TSVs written by 01_fetch_metadata.sh, keeps human isolates
from the target countries (one genome per BioSample), applies the
species-specific QC thresholds in config/species_config.yaml and writes:
  qc_passed_metadata.tsv  - genomes that go on to gene screening
  qc_excluded.tsv         - every rejected genome, with stage and reason
"""
import argparse
from pathlib import Path

import pandas as pd
import yaml

# Column order of --fields in 01_fetch_metadata.sh (read by position, not name)
COLS = ["accession", "biosample", "geo", "host", "source", "date",
        "length", "n50", "contigs"]


def load_metadata(meta_dir, species_list, countries):
    frames = []
    for sp in species_list:
        for c in countries:
            f = Path(meta_dir) / f"{sp}_{c.replace(' ', '_')}_meta.tsv"
            if not f.exists():
                continue
            df = pd.read_csv(f, sep="\t", header=0, names=COLS, dtype=str,
                             keep_default_na=False)
            df["species"] = sp
            frames.append(df)
    if not frames:
        raise SystemExit("No metadata files found in " + str(meta_dir))
    df = pd.concat(frames, ignore_index=True)
    for col in ["length", "n50", "contigs"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df["country"] = df["geo"].str.split(":").str[0].str.strip()
    df["year"] = pd.to_numeric(df["date"].str[:4], errors="coerce")
    # the same genome can be returned by two searches
    return df.drop_duplicates("accession").reset_index(drop=True)


def cohort_filter(df, cfg):
    """Return (kept, excluded) after host/country/one-per-BioSample rules."""
    reason = pd.Series("", index=df.index)
    reason[df["host"] != cfg["cohort"]["host"]] = "host_not_human"
    wrong_country = ~df["country"].isin(cfg["cohort"]["countries"])
    reason[(reason == "") & wrong_country] = "country_not_in_cohort"
    # one genome per BioSample: keep the least fragmented assembly
    ok = df[reason == ""].sort_values(["contigs", "n50"], ascending=[True, False])
    dup = ok.duplicated(["species", "biosample"], keep="first")
    reason[dup[dup].index] = "duplicate_biosample"
    out = df.assign(stage="cohort", reason=reason)
    return out[out.reason == ""], out[out.reason != ""]


def qc_filter(df, cfg):
    """Apply species-specific assembly thresholds; return (passed, failed)."""
    reasons = []
    for _, r in df.iterrows():
        t = cfg["species"][r["species"]]
        why = []
        if pd.isna(r["length"]) or pd.isna(r["n50"]) or pd.isna(r["contigs"]):
            why.append("missing_assembly_stats")
        else:
            if not t["min_length"] <= r["length"] <= t["max_length"]:
                why.append("genome_length_out_of_range")
            if r["contigs"] > t["max_contigs"]:
                why.append("too_many_contigs")
            if r["n50"] < t["min_n50"]:
                why.append("n50_too_low")
        reasons.append(";".join(why))
    out = df.assign(stage="qc", reason=reasons)
    return out[out.reason == ""], out[out.reason != ""]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="config/species_config.yaml")
    ap.add_argument("--meta-dir", default="data/raw")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()

    cfg = yaml.safe_load(open(a.config))
    df = load_metadata(a.meta_dir, cfg["species"].keys(), cfg["cohort"]["countries"])
    kept, ex1 = cohort_filter(df, cfg)
    passed, ex2 = qc_filter(kept, cfg)

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    passed.drop(columns=["stage", "reason"]).to_csv(
        out / "qc_passed_metadata.tsv", sep="\t", index=False)
    pd.concat([ex1, ex2])[["accession", "species", "country", "stage", "reason"]] \
        .to_csv(out / "qc_excluded.tsv", sep="\t", index=False)

    print(f"Fetched (unique accessions): {len(df)}")
    print(f"Excluded at cohort stage:    {len(ex1)}")
    print(ex1.reason.value_counts().to_string())
    print(f"Excluded at QC stage:        {len(ex2)}")
    print(ex2.reason.value_counts().to_string() if len(ex2) else "  (none)")
    print(f"PASSED: {len(passed)}")
    print(passed.groupby(["species", "country"]).size().to_string())


if __name__ == "__main__":
    main()
