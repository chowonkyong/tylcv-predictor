# TYLCV Cluster and Strain Predictor

Cluster and strain assignment for *Tomato yellow leaf curl virus*
(TYLCV) from a nucleotide sequence, with a deployable Streamlit web app.

Reference cohort: 1,526 sequence-verified complete genomes retrieved
2026-12-24. Clusters C1–C43 are 97% identity clusters
(C1 862, C2 287, C3 142, C4 46, C5 28, …). Strain assignment follows
the manuscript rule: closest of seven strain reference genomes
(IL X15656.1, Mld X76319.1, Bou GU076454.1, IR AJ132711.1,
Kah EU635776.1, Ker GU076442.1, OM FJ956700.1) at 94% identity or
above, otherwise unassigned. Cohort strain counts: IL 1,356, Mld 147,
OM 7, IR 5, unassigned 11. South Korean genomes: 211 (IL 149, Mld 62).

TYLCV is a circular genome and records start at different positions,
so the input may start at any position and on either strand. Identity
is computed by rotation-aware banded pairwise alignment
(matches / aligned columns where both sequences have a base). This
approximates the manuscript MAFFT alignment-column identity; in a
40-genome check against the manuscript strain assignment, strain
agreed for 40/40 genomes and best identity differed by 0.39 percentage
points on average (maximum 1.64).

## What it reports

- **Cluster**: the cluster of the nearest cohort genome when pairwise
  identity reaches the 97% cluster criterion; otherwise
  "no cluster at 97% identity" with the closest genome shown.
  Canonical 6-mer centroid ranking (top five clusters) is reported as
  supporting evidence. Centroid alone reproduced cohort cluster
  labels for only 65.1% of training genomes because C1 and C2 overlap
  and are not monophyletic, so it is not the primary assignment.
- **Strain**: assigned strain, best and second reference identities,
  and identities to all seven references.
- **Nearest reference genomes** (five): accession, cluster, strain,
  country, host, year and pairwise identity.
- **Completeness check**: length against the 2,781 nt genome,
  ambiguous bases and a verdict. No start-codon check, because the
  record origin of a circular genome is arbitrary.
- **Country similarity** (top five, country groups with n ≥ 3):
  cosine to the mean 6-mer profile of each country group.
  Similarity only; not an origin claim.

Amino-acid variant reporting, present in the PVY/TuMV predictors, is
not included: TYLCV genes overlap on both strands of a circular
genome, so a position-wise variant list against one reference would
be misleading without gene-aware alignment.

## Run the web app

Local:

```bash
pip install -r requirements.txt
streamlit run app.py
```

Deploy: Streamlit Community Cloud, main file `app.py`.

## Command line

```bash
python3 predictor.py examples/example_sequences.fasta
```

Input may be FASTA (multiple records) or a raw sequence. At least
200 nt are required; fragment results are provisional.

## Files

- `app.py` — Streamlit interface
- `predictor.py` — prediction core (standard library only)
- `model.json` — 6-mer cluster centroids, strain reference sequences,
  training counts and examples
- `reference_genomes_1.fasta` … `reference_genomes_5.fasta` — the
  1,526 cohort genomes, split below 1.1 MB per file for upload limits
- `reference_metadata.tsv` — accession, cluster, strain, country,
  host and year for the cohort
- `examples/example_sequences.fasta` — Korean IL (C1), Korean Mld
  (C3) and Korean IL (C4) cohort genomes
- `tests/test_predictor.py` — example, rotation, reverse-complement,
  fragment and multi-record tests

## Tests

```bash
python3 tests/test_predictor.py
```

All tests pass. Examples are assigned to their own cluster and
strain, with themselves as the nearest genome at 100% identity;
rotated and reverse-complement inputs give the same assignment.

## Cautions

Cluster labels are sequence-derived 97% identity clusters, not
phylogeny. Strain lists differ between sources (seven references
here, following Marchant et al. representatives). Country similarity
is not evidence of origin or introduction route. This is a research
tool; diagnostic use requires experimental validation.
