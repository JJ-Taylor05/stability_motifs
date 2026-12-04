# stability_motifs

![Version](https://img.shields.io/badge/version-vX.Y.Z-blue)
![Python](https://img.shields.io/badge/python-X.Y%2B-blue)
![MEME Suite](https://img.shields.io/badge/MEME%20Suite-X.Y.Z-green)

A pipeline for discovering sequence motifs associated with human mRNA stability, and for scoring those motifs across mRNA regions against measured half-lives.

## Contents

- [Overview](#overview)
- [Repository contents](#repository-contents)
- [Requirements](#requirements)
- [Installation](#installation)
- [Input files](#input-files)
- [Usage](#usage)
- [Output](#output)
- [Notes and limitations](#notes-and-limitations)
- [Versioning](#versioning)
- [References](#references)
- [License](#license)

## Overview

1. Build stable, unstable and average mRNA sets, with paralog filtering.
2. Discover motifs enriched in the stable and unstable sets with STREME.
3. Fetch canonical cDNA sequences for all genes in the half-life table.
4. Locate motif occurrences with FIMO.
5. Sum motif bitscores per mRNA region and join them to half-life values.

## Repository contents

| Script | Purpose |
|---|---|
| `stability_set_formation.py` | Forms the stability sets as FASTA files |
| `get_all_mrnas.sh` | Fetches the canonical cDNA for every gene ID in a CSV |
| `sum_of_bits.py` | Sums motif bitscores per transcript and region, and attaches half-lives |

## Requirements

| Software | Version | Used for |
|---|---|---|
| Python | X.Y | Python scripts |
| requests | X.Y.Z | Ensembl and InterPro requests |
| Biopython | X.Y | Pairwise protein alignment |
| NumPy | X.Y.Z | Region assignment |
| pandas | X.Y.Z | Table processing |
| MEME Suite (STREME, FIMO) | X.Y.Z | Motif discovery and scanning |
| Bash, curl | X.Y | `get_all_mrnas.sh` |

Internet access to the Ensembl and InterPro REST APIs is required.

| Data source | Release / access date |
|---|---|
| Ensembl | Release XXX, accessed YYYY-MM-DD |
| InterPro / Pfam | Release XXX, accessed YYYY-MM-DD |

## Installation

```bash
git clone https://github.com/JJ-Taylor05/stability_motifs.git
cd stability_motifs
pip install requests biopython numpy pandas
```

Install the MEME Suite by following the [official instructions](https://meme-suite.org/meme/doc/install.html).

## Input files

**Half-life table** (`human_halflife_data_sorted.csv`): derived from Table S2 of Agarwal & Kelley (2022). It has no header row, and must be sorted from least stable (top) to most stable (bottom).

| Column | Content |
|---|---|
| 1 | Ensembl gene ID |
| 2 | Gene name |
| 3 | Half-life value |

**Transcript boundaries** (`transcript_boundaries.csv`): needs a header row with these columns:

```
sequence_id,utr5_start,utr5_end,cds_start,cds_end,utr3_start,utr3_end
```

`sequence_id` is an Ensembl transcript ID without a version suffix. Coordinates are relative to the cDNA, 0-based and end-exclusive.

> TODO: describe how this file is generated.

## Usage

Run all commands from the repository root.

### 1. Form the stability sets

```bash
python stability_set_formation.py human_halflife_data_sorted.csv \
    --unstable 1539 --stable 1539 --average 1392
```

| Option | Description | Default |
|---|---|---|
| `--unstable N` | Sequences taken from the top of the table | 0 |
| `--stable N` | Sequences taken from the bottom of the table | 0 |
| `--average N` | Sequences taken from the middle of the table | 0 |
| `--identity-threshold F` | Maximum amino acid identity between domain-sharing proteins | 0.30 |

For each gene, the script:

1. Finds the canonical transcript in Ensembl.
2. Maps it to a UniProt accession (Swiss-Prot preferred, otherwise TrEMBL).
3. Fetches its Pfam domains from InterPro.
4. Fetches its cDNA and protein sequences.
5. If it shares a Pfam domain with an accepted sequence in the same set, aligns the two proteins (global alignment, BLOSUM62, gap open -10, gap extend -0.5). It is rejected if identity exceeds the threshold.

Identity is the number of identical aligned residues divided by the length of the longer protein. Each set is filtered independently. Genes without a UniProt accession or Pfam domain, or whose requests fail, are skipped with a warning.

The stable and unstable sets are split into training and test sets at approximately 90:10, by random assignment with a fixed seed (42). The average set is not split.

Results of the reported run:

| Set | Accepted | Rejected as paralogs | Train | Test |
|---|---|---|---|---|
| Unstable | 1539 | 675 | 1391 | 148 |
| Stable | 1539 | 281 | 1391 | 148 |
| Average | 1392 | not recorded | not split | not split |

### 2. Discover motifs with STREME

Each set is searched using the opposing training set as the background (discriminative motif discovery).

```bash
mkdir -p stable_data unstable_data

streme --rna --evalue \
    --oc stable_data/stable_streme_conserv \
    --p stable_train.fa --n unstable_train.fa

streme --rna --evalue \
    --oc unstable_data/unstable_streme_conserv \
    --p unstable_train.fa --n stable_train.fa
```

### 3. Fetch all mRNA sequences

```bash
bash get_all_mrnas.sh human_halflife_data_sorted.csv
cat human_halflife_data_sorted_part{1..5}.fa > all_mrnas.fa
```

The table is processed in five chunks, with up to 10 parallel requests. Genes that cannot be retrieved are reported as warnings and left out.

### 4. Scan for motif occurrences with FIMO

> TODO: confirm these commands and record any non-default settings, such as the p-value threshold.

```bash
fimo --oc fimo_stable stable_data/stable_streme_conserv/streme.txt all_mrnas.fa
fimo --oc fimo_unstable unstable_data/unstable_streme_conserv/streme.txt all_mrnas.fa

cp fimo_stable/fimo.tsv fimostable.tsv
cp fimo_unstable/fimo.tsv fimounstable.tsv
```

### 5. Sum motif bitscores

```bash
python sum_of_bits.py \
    --stable fimostable.tsv \
    --unstable fimounstable.tsv \
    --boundaries-csv transcript_boundaries.csv \
    --halflife human_halflife_data_sorted.csv \
    --output motif_scores \
    --outdir bitscores
```

Motif groups are defined in `MOTIF_GROUPS` within the script:

| Group | Source | STREME motif IDs |
|---|---|---|
| Polyadenylation element (polyA) | Stable | `3-YCAAUAAA` |
| Pumilio binding element (PBE) | Unstable | `2-UGUACAUAU`, `7-URUGUAUACA`, `8-AAUGUAUAUU` |
| AU-rich element (ARE) | Unstable | `1-AUAUUUAUUU`, `3-UUAUUUUAUU`, `5-UUAUUUAUU` |

> These IDs are specific to the reported STREME run. Update them if STREME is re-run on different sets.

Scoring rules:

- Within a motif group, hits at identical positions are counted once, keeping the highest score. Partially overlapping hits are all counted.
- Each hit is assigned to the region (5' UTR, CDS or 3' UTR) that contains most of it.
- Whole-mRNA scores include every hit on a transcript listed in the boundaries file.
- Transcripts without a half-life value are removed.

## Output

| File | Description |
|---|---|
| `unstable_train.fa`, `unstable_test.fa` | Unstable set |
| `stable_train.fa`, `stable_test.fa` | Stable set |
| `average.fa` | Average set |
| `*_streme_conserv/` | STREME results |
| `human_halflife_data_sorted_part1.fa` to `part5.fa` | All canonical cDNAs |
| `bitscores/motif_scores.tsv` | Long-format table, one row per transcript per region |

Columns of `motif_scores.tsv`:

```
transcript_id  gene_id  region  ARE_score  PBE_score  polyA_score  half_life
```

## Notes and limitations

- Sequences and annotations come from live APIs, so re-running the pipeline at a later date may give different sets.
- Failed or rate-limited requests cause genes to be skipped, which can also change set membership between runs. Check the warnings.
- The test sets are reserved for later validation.

## Versioning

This project uses [Semantic Versioning](https://semver.org/).

| Version | Date | Changes |
|---|---|---|
| vX.Y.Z | YYYY-MM-DD | Initial release |

## References

- Agarwal V, Kelley DR (2022). The genetic and biochemical determinants of mRNA degradation rates in mammals. *Genome Biology* 23:245. https://doi.org/10.1186/s13059-022-02811-x
- Bailey TL (2021). STREME: accurate and versatile sequence motif discovery. *Bioinformatics* 37:2834-2840. https://doi.org/10.1093/bioinformatics/btab203
- Grant CE, Bailey TL, Noble WS (2011). FIMO: scanning for occurrences of a given motif. *Bioinformatics* 27:1017-1018. https://doi.org/10.1093/bioinformatics/btr064

## License

TODO: add a license.
