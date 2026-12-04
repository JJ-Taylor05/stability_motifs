#!/usr/bin/env python3
"""
Calculate per region and whole mRNA bitscores for polyadenylation element, AU rich element, and Pumilio 
binding element.

Outputs all scores in one long format TSV. Joins the bitscore to the appropriate half-life value by 
matching the Gene ID to the transcript ID using Ensembl API.

Usage
---------------------
    python sum_of_bits.py \\
        --stable    fimostable.tsv \
        --unstable  fimounstable.tsv \
        --boundaries    transcript_boundaries.csv \
        --halflife  human_halflife_data_sorted.csv \
        --output    motif_scores \
        --outdir    bitscores \
"""

import argparse
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ENSEMBL_LOOKUP_URL = "https://rest.ensembl.org/lookup/id"
BATCH_SIZE    = 100
RETRY_LIMIT   = 3
RETRY_BACKOFF = 10


# Grouping of STREME IDs into motif groups
# polyA = polyadenylation element
# PBE = Pumilio binding element
# ARE = AU rich element
MOTIF_GROUPS = [
    {"name": "polyA",       "source": "stable",   "ids": ["3-YCAAUAAA"]},
    {"name": "PBE",         "source": "unstable", "ids": ["2-UGUACAUAU", "7-URUGUAUACA", "8-AAUGUAUAUU"]},
    {"name": "ARE",         "source": "unstable", "ids": ["1-AUAUUUAUUU", "3-UUAUUUUAUU", "5-UUAUUUAUU"]},
]

# Regions to sum bitscores for
OUTPUT_REGIONS = [
    ("mRNA",   "whole"),
    ("5' UTR", "utr5"),
    ("CDS",    "cds"),
    ("3' UTR", "utr3"),
]


# Input flags
def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("-s", "--stable",         required=True)
    p.add_argument("-u", "--unstable",       required=True)
    p.add_argument("-b", "--boundaries-csv", required=True)
    p.add_argument("-l", "--halflife",       required=True)
    p.add_argument("-o", "--output",         required=True)
    p.add_argument("-d", "--outdir",         default=".")
    return p.parse_args()


# Reads FIMO file containing motif bitscores
def load_group_hits(path, group):
    df = pd.read_csv(
        path, sep="\t", comment="#",
        usecols=["motif_id", "sequence_name", "start", "stop", "score"],
    )

    df = df[df["motif_id"].isin(group["ids"])].copy()

    for motif_id in group["ids"]:
        n = (df["motif_id"] == motif_id).sum()
        print(f"    {motif_id}: {n:,} hits")
        if n == 0:
            print(f"    WARNING: no hits found for {motif_id}")

    df["sequence_id"] = df["sequence_name"].str.replace(r"\.\d+$", "", regex=True)

    return df


# Prevents duplicate hits from two different motif IDs being counted twice in the same 
# mRNA, takes the best hit for score sum
def collapse_identical_hits(df):
    before = len(df)

    df = df.sort_values("score", ascending=False)
    df = df.drop_duplicates(subset=["sequence_id", "start", "stop"], keep="first")

    print(f"    {before - len(df):,} identical-position hit(s) counted once "
          f"→ {len(df):,} hits kept")

    return df


def load_boundaries(path):
    cols = ["sequence_id",
            "utr5_start", "utr5_end",
            "cds_start",  "cds_end",
            "utr3_start", "utr3_end"]
    return pd.read_csv(path, usecols=cols)


# Assigns hits from FIMO to mRNA regions, overlapping hits are mapped to region with 
# majority occupancy, transcripts without boundaries have hits dropped
def assign_regions(hits, boundaries):
    merged = hits.merge(boundaries, on="sequence_id", how="inner")

    hit_start = merged["start"] - 1
    hit_end   = merged["stop"]

    region_names = ["utr5", "cds", "utr3"]
    overlaps = pd.DataFrame(index=merged.index)
    for name in region_names:
        overlap = (np.minimum(hit_end, merged[f"{name}_end"])
                   - np.maximum(hit_start, merged[f"{name}_start"]))
        overlaps[name] = overlap.clip(lower=0)

    merged["region"] = overlaps.idxmax(axis=1)
    merged.loc[overlaps.max(axis=1) == 0, "region"] = "outside"

    return merged


# Reads half-life CSV to join half-life values to calculated bitscores
def load_halflife(path):
    df = pd.read_csv(path, header=None,
                     names=["gene_id", "gene_name", "half_life"])
    df["gene_id"] = df["gene_id"].str.strip()
    df = df.drop_duplicates(subset="gene_id").set_index("gene_id")
    print(f"  Loaded {len(df):,} gene entries from {path}")
    return df


def ensembl_lookup_batch(transcript_ids):
    payload = json.dumps({"ids": transcript_ids}).encode("utf-8")
    req = urllib.request.Request(
        ENSEMBL_LOOKUP_URL,
        data=payload,
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        method="POST",
    )

    for attempt in range(1, RETRY_LIMIT + 1):
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = json.loads(resp.read().decode("utf-8"))

            result = {}
            for tid, info in data.items():
                if info and "Parent" in info:
                    result[tid.split(".")[0]] = info["Parent"].split(".")[0]
            return result

        except urllib.error.HTTPError as e:
            if e.code == 429:
                wait = int(e.headers.get("Retry-After", RETRY_BACKOFF))
                print(f"  Rate limited — waiting {wait}s (attempt {attempt}/{RETRY_LIMIT})")
                time.sleep(wait)
            else:
                print(f"  [WARNING] HTTP {e.code} from Ensembl API: {e.reason}",
                      file=sys.stderr)
                return {}
        except Exception as e:
            print(f"  [WARNING] API error (attempt {attempt}/{RETRY_LIMIT}): {e}",
                  file=sys.stderr)
            if attempt < RETRY_LIMIT:
                time.sleep(RETRY_BACKOFF)

    print("  [ERROR] Ensembl API failed after all retries.", file=sys.stderr)
    return {}


def map_transcripts_to_genes(transcript_ids):
    ids = [tid.split(".")[0] for tid in transcript_ids]
    total = len(ids)
    mapping = {}

    print(f"  Querying Ensembl REST API for {total:,} transcripts "
          f"in batches of {BATCH_SIZE}...")

    for i in range(0, total, BATCH_SIZE):
        batch = ids[i : i + BATCH_SIZE]
        print(f"    Batch {i // BATCH_SIZE + 1}/{(total + BATCH_SIZE - 1) // BATCH_SIZE}...")
        mapping.update(ensembl_lookup_batch(batch))
        if i + BATCH_SIZE < total:
            time.sleep(2)

    print(f"  Mapped {len(mapping):,} / {total:,} transcripts to gene IDs")
    return mapping


def attach_halflife(table, transcript_to_gene, halflife):
    gene_ids = table.index.map(transcript_to_gene)
    info = halflife.reindex(gene_ids)

    table.insert(0, "gene_id",   gene_ids)
    table["half_life"] = info["half_life"].values

    return table


# Sums bitscores per transcript per motif
def summarise(hits, all_ids):
    scores = hits.groupby(["sequence_id", "motif_group"])["score"].sum().unstack("motif_group")

    names = [g["name"] for g in MOTIF_GROUPS]
    scores = scores.reindex(index=all_ids, columns=names).fillna(0)
    scores.columns = [f"{c}_score" for c in scores.columns]

    return scores.sort_index()


def write_output(out_path, table):
    table.to_csv(out_path, sep="\t", index=False, float_format="%.6f")
    print(f"  Wrote {len(table):,} rows → {out_path}")


def main():
    args = parse_args()

    sources = {"stable": args.stable, "unstable": args.unstable}
    for p in [args.stable, args.unstable, args.boundaries_csv, args.halflife]:
        if not Path(p).exists():
            sys.exit(f"ERROR: Input file not found: {p}")

    out_dir = Path(args.outdir)
    out_dir.mkdir(parents=True, exist_ok=True)

    print("Reading region boundaries:")
    boundaries = load_boundaries(args.boundaries_csv)
    print(f"  {len(boundaries):,} transcripts with boundaries")

    print("\nReading half-life data:")
    halflife = load_halflife(args.halflife)

    print("\nMapping transcripts to genes via Ensembl REST API:")
    transcript_to_gene = map_transcripts_to_genes(boundaries["sequence_id"])
    if not transcript_to_gene:
        sys.exit("ERROR: no transcripts could be mapped to genes; check network access.")

    n_with_halflife = sum(g in halflife.index for g in transcript_to_gene.values())
    print(f"  {n_with_halflife:,} transcripts map to a gene with a half-life value")

    all_hits = []
    for group in MOTIF_GROUPS:
        print(f"\nLoading {group['name']} from {group['source']} file:")
        hits = load_group_hits(sources[group["source"]], group)
        hits = collapse_identical_hits(hits)
        hits["motif_group"] = group["name"]
        all_hits.append(hits)

    all_hits = pd.concat(all_hits, ignore_index=True)

    n_missing = (~all_hits["sequence_id"].isin(boundaries["sequence_id"])).sum()
    print(f"\n{n_missing:,} hit(s) skipped: transcript not in boundaries CSV")

    all_hits = assign_regions(all_hits, boundaries)
    n_outside = (all_hits["region"] == "outside").sum()
    print(f"{n_outside:,} hit(s) lie entirely beyond the boundary-defined transcript "
          "length (not counted in any region, but kept in the mRNA scores)")

    print()
    region_tables = []
    for label, suffix in OUTPUT_REGIONS:
        print(f"Scoring {label}:")

        if suffix == "whole":
            subset = all_hits
        else:
            subset = all_hits[all_hits["region"] == suffix]

        scores = summarise(subset, boundaries["sequence_id"])

        scores.insert(0, "region", label)
        region_tables.append(scores)

    combined = pd.concat(region_tables)

    combined = attach_halflife(combined, transcript_to_gene, halflife)

    n_before  = combined.index.nunique()
    n_no_gene = combined[combined["gene_id"].isna()].index.nunique()
    combined  = combined.dropna(subset=["half_life"])
    n_removed = n_before - combined.index.nunique()
    print(f"\nRemoved {n_removed:,} of {n_before:,} transcripts with no half-life value "
          f"({n_no_gene:,} had no gene mapping, "
          f"{n_removed - n_no_gene:,} mapped to a gene absent from the half-life data)")

    combined.index.name = "transcript_id"
    combined = combined.reset_index()

    combined = combined[["transcript_id", "gene_id", "region",
                         "ARE_score", "PBE_score", "polyA_score", "half_life"]]

    out_path = out_dir / f"{args.output}.tsv"
    write_output(out_path, combined)

    print("\nDone.")


if __name__ == "__main__":
    main()
