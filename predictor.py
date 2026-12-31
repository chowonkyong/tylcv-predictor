"""TYLCV cluster and strain predictor core. Standard library only.

Cluster: canonical 6-mer centroid trained on the 1,526 sequence-verified
complete genomes (clusters C1-C43 at 97% identity).
Strain: rotation-aware ungapped identity to seven strain reference
genomes (IL, Mld, Bou, IR, Kah, Ker, OM); assigned to the closest
reference when identity is at least 94%, otherwise unassigned.
TYLCV is a circular genome and records start at different positions,
so identity is computed at the best rotation offset found by exact
18-mer seed voting, on both strands.
"""
import csv, glob, json, math, os
from collections import Counter

MODEL = json.load(open(os.path.join(os.path.dirname(__file__), "model.json")))
IDX = {k: i for i, k in enumerate(MODEL["kmers"])}
COMP = str.maketrans("ACGTN", "TGCAN")
EXPECTED_LENGTH = MODEL["expected_genome_length"]


def clean(text):
    lines = [l for l in text.splitlines() if not l.startswith(">")]
    s = "".join(lines).upper().replace("U", "T").replace("-", "")
    return "".join(c for c in s if c in "ACGTN")


def _canon(k):
    rc = k.translate(COMP)[::-1]
    return k if k < rc else rc


def feats(s):
    v = [0.0] * len(MODEL["kmers"])
    n = 0
    for i in range(len(s) - 5):
        k = s[i:i + 6]
        if "N" in k:
            continue
        j = IDX.get(_canon(k))
        if j is not None:
            v[j] += 1
            n += 1
    if n == 0:
        return v
    v = [math.sqrt(x / n) for x in v]
    norm = math.sqrt(sum(x * x for x in v)) or 1.0
    return [x / norm for x in v]


def cluster_scores(s):
    v = feats(s)
    return {lab: sum(a * b for a, b in zip(v, MODEL["centroids"][lab]))
            for lab in MODEL["labels"]}


def _revcomp(s):
    return s.translate(COMP)[::-1]


def _seed_offset(query, ref, seed=20):
    """Rotation offset of ref that best matches query, by exact seed
    voting. Returns (offset, votes)."""
    L = len(ref)
    index = {}
    doubled = ref + ref[:seed - 1]
    for i in range(L):
        k = doubled[i:i + seed]
        if "N" not in k:
            index.setdefault(k, []).append(i)
    votes = Counter()
    step = max(1, len(query) // 200)
    for i in range(0, len(query) - seed + 1, step):
        for pos in index.get(query[i:i + seed], []):
            votes[(pos - i) % L] += 1
    if not votes:
        return 0, 0
    offset, count = votes.most_common(1)[0]
    return offset, count


def _banded_identity(q, r, band=60):
    """Pairwise identity from a banded global alignment.

    Identity is matches / aligned columns where both sequences have a
    base, the manuscript definition. Gap columns are excluded.
    """
    n, m = len(q), len(r)
    if n == 0 or m == 0:
        return 0.0, 0
    band = max(band, abs(n - m) + 10)
    NEG = -10 ** 9
    prev = [NEG] * (m + 1)
    prev[0] = 0
    for j in range(1, min(m, band) + 1):
        prev[j] = prev[j - 1] - 2
    trace = []
    for i in range(1, n + 1):
        cur = [NEG] * (m + 1)
        tr = bytearray(m + 1)
        lo = max(0, i - band)
        hi = min(m, i + band)
        if lo == 0:
            cur[0] = prev[0] - 2
            tr[0] = 1
        qi = q[i - 1]
        for j in range(max(1, lo), hi + 1):
            diag = prev[j - 1] + (1 if qi == r[j - 1] else -1)
            up = prev[j] - 2
            left = cur[j - 1] - 2
            if diag >= up and diag >= left:
                cur[j] = diag
            elif up >= left:
                cur[j] = up
                tr[j] = 1
            else:
                cur[j] = left
                tr[j] = 2
        trace.append(tr)
        prev = cur
    i, j = n, m
    match = compared = 0
    while i > 0 or j > 0:
        if i > 0 and j > 0 and trace[i - 1][j] == 0:
            if q[i - 1] in "ACGT" and r[j - 1] in "ACGT":
                compared += 1
                match += q[i - 1] == r[j - 1]
            i -= 1
            j -= 1
        elif i > 0 and (j == 0 or trace[i - 1][j] == 1):
            i -= 1
        else:
            j -= 1
    return (match / compared if compared else 0.0), compared


def rotation_identity(query, ref):
    """Alignment identity to a circular reference at any rotation.

    The strand and rotation offset are chosen by exact seed voting,
    then identity comes from a banded global alignment, so indels do
    not shift the comparison. Returns (identity, compared_nt, strand).
    """
    if not ref or len(query) < 20:
        return 0.0, 0, "+"
    candidates = []
    for strand, q in (("+", query), ("-", _revcomp(query))):
        offset, votes = _seed_offset(q, ref)
        candidates.append((votes, strand, q, offset))
    votes, strand, q, offset = max(candidates)
    rotated = ref[offset:] + ref[:offset]
    if len(q) < len(rotated):
        # Fragment query: align against the matching window of the
        # circular reference, with a margin for indels.
        rotated = (rotated + rotated)[:len(q) + 120]
    identity, compared = _banded_identity(q, rotated)
    return identity, compared, strand


def strain_assignment(s):
    """Identity to the seven strain references; 94% assignment rule."""
    rows = []
    for ref in MODEL["strain_references"]:
        identity, compared, strand = rotation_identity(s, ref["sequence"])
        rows.append({"strain": ref["strain"], "accession": ref["accession"],
                     "identity_pct": round(identity * 100, 2),
                     "compared_nt": compared, "strand": strand})
    rows.sort(key=lambda r: -r["identity_pct"])
    best = rows[0]
    assigned = (best["strain"]
                if best["identity_pct"] >= MODEL["strain_threshold_pct"]
                else "unassigned")
    return {"assigned_strain": assigned,
            "best_strain": best["strain"],
            "best_identity_pct": best["identity_pct"],
            "second_strain": rows[1]["strain"],
            "second_identity_pct": rows[1]["identity_pct"],
            "threshold_pct": MODEL["strain_threshold_pct"],
            "identities": rows,
            "note": "Closest of seven strain references (Marchant et al. "
                    "representatives); strain lists differ between "
                    "sources. Identity is from a rotation-aware banded "
                    "pairwise alignment (matches / columns where both "
                    "sequences have a base); it approximates, and can "
                    "differ by about 1-2 percentage points from, the "
                    "manuscript MAFFT alignment-column identity."}


# --- Reference cohort: nearest genomes and country similarity. ---
_REF_DIR = os.path.dirname(os.path.abspath(__file__))
_REFERENCE = None


def _load_reference():
    global _REFERENCE
    if _REFERENCE is not None:
        return _REFERENCE
    seq_paths = sorted(glob.glob(os.path.join(_REF_DIR,
                                               "reference_genomes_*.fasta")))
    meta_path = os.path.join(_REF_DIR, "reference_metadata.tsv")
    if not seq_paths or not os.path.exists(meta_path):
        _REFERENCE = []
        return _REFERENCE
    meta = {}
    with open(meta_path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            meta[row["accession"]] = row
    records = []
    for seq_path in seq_paths:
        name, buf = None, []
        with open(seq_path, encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if line.startswith(">"):
                    if name:
                        records.append((name, "".join(buf)))
                    name, buf = line[1:].split()[0], []
                elif line:
                    buf.append(line.upper())
        if name:
            records.append((name, "".join(buf)))
    out = []
    for accession, seq in records:
        m = meta.get(accession, {})
        country = (m.get("country") or "").strip()
        if country in ("Korea", "Republic of Korea"):
            country = "South Korea"
        out.append({"accession": accession, "sequence": seq,
                    "cluster": m.get("cluster", ""),
                    "strain": m.get("strain", ""), "country": country,
                    "host": m.get("host", ""), "year": m.get("year", ""),
                    "feats": feats(seq)})
    _REFERENCE = out
    return out


def nearest_genomes(s, top=5):
    """Rank cohort genomes by k-mer cosine, then report rotation-aware
    ungapped identity for the top hits."""
    refs = _load_reference()
    if not refs:
        return []
    v = feats(s)
    scored = sorted(refs,
                    key=lambda r: -sum(a * b for a, b in zip(v, r["feats"])))
    out = []
    for r in scored[:top]:
        cosine = sum(a * b for a, b in zip(v, r["feats"]))
        identity, compared, strand = rotation_identity(s, r["sequence"])
        out.append({"accession": r["accession"], "cluster": r["cluster"],
                    "strain": r["strain"],
                    "country": r["country"] or "unknown",
                    "host": r["host"], "year": r["year"],
                    "kmer_cosine": round(cosine, 4),
                    "identity_pct": round(identity * 100, 2),
                    "compared_nt": compared, "strand": strand})
    return out


def country_similarity(s, top=5, min_n=3):
    """Cosine to the mean k-mer profile of each country group (n>=3).
    Similarity only; not an origin claim."""
    refs = _load_reference()
    if not refs:
        return []
    groups = {}
    for r in refs:
        if r["country"] and r["country"] != "Missing":
            groups.setdefault(r["country"], []).append(r["feats"])
    v = feats(s)
    out = []
    for country, vecs in groups.items():
        if len(vecs) < min_n:
            continue
        centroid = [sum(vec[i] for vec in vecs) / len(vecs)
                    for i in range(len(v))]
        norm = math.sqrt(sum(x * x for x in centroid)) or 1.0
        cosine = sum(a * b for a, b in zip(v, centroid)) / norm
        out.append({"country": country, "n": len(vecs),
                    "centroid_cosine": round(cosine, 4)})
    return sorted(out, key=lambda x: -x["centroid_cosine"])[:top]


def completeness(s):
    """Genome completeness check for a circular ~2,781 nt genome.
    No start-codon check: the record origin is arbitrary."""
    ambiguous = s.count("N")
    pct = len(s) / EXPECTED_LENGTH * 100
    if 2600 <= len(s) <= 3000:
        verdict = "complete-like genome length"
    elif len(s) > 3000:
        verdict = "longer than one genome (concatemer, dimer or mixed input)"
    elif len(s) >= 1500:
        verdict = "partial genome"
    else:
        verdict = "fragment"
    return {"length": len(s), "expected_genome_length": EXPECTED_LENGTH,
            "length_pct_of_genome": round(pct, 1),
            "ambiguous_nt": ambiguous,
            "ambiguous_pct": round(ambiguous / len(s) * 100, 2) if s else 0,
            "verdict": verdict}


def predict(text):
    s = clean(text)
    if len(s) < 200:
        return {"error": "Sequence too short: at least 200 nt are required.",
                "length": len(s)}
    scores = cluster_scores(s)
    ranked = sorted(scores, key=scores.get, reverse=True)
    nearest = nearest_genomes(s)
    # Cluster assignment follows the 97% identity cluster definition:
    # the cluster of the nearest cohort genome when identity reaches
    # 97%. The k-mer centroid ranking is reported as supporting
    # evidence; centroid alone reproduced cohort cluster labels for
    # only 65.1% of training genomes (C1/C2 overlap), so it is not
    # used as the primary assignment.
    if nearest and nearest[0]["identity_pct"] >= 97.0:
        predicted_cluster = nearest[0]["cluster"]
        cluster_basis = (f"nearest genome {nearest[0]['accession']} at "
                         f"{nearest[0]['identity_pct']}% identity "
                         f"(>=97% cluster criterion)")
    elif nearest:
        predicted_cluster = "no cluster at 97% identity"
        cluster_basis = (f"closest genome {nearest[0]['accession']} "
                         f"({nearest[0]['cluster']}) at "
                         f"{nearest[0]['identity_pct']}% identity, below "
                         f"the 97% cluster criterion; centroid ranking "
                         f"is provisional")
    else:
        predicted_cluster = ranked[0]
        cluster_basis = "k-mer centroid only (reference cohort missing)"
    result = {
        "length": len(s),
        "predicted_cluster": predicted_cluster,
        "cluster_basis": cluster_basis,
        "centroid_top_cluster": ranked[0],
        "cluster_centroid_cosine": {k: round(v, 4)
                                     for k, v in scores.items()},
        "top_clusters": [{"cluster": lab,
                          "centroid_cosine": round(scores[lab], 4),
                          "training_n": MODEL["training"]["counts"][lab]}
                         for lab in ranked[:5]],
        "margin": round(scores[ranked[0]] - scores[ranked[1]], 4),
        "low_similarity_warning": scores[ranked[0]] < 0.80,
        "reliability": ("full-length range" if len(s) >= 2400 else
                        "partial genome, provisional" if len(s) >= 1000 else
                        "fragment, provisional"),
        "strain": strain_assignment(s),
        "completeness": completeness(s),
        "nearest_genomes": nearest,
        "country_similarity": country_similarity(s),
    }
    return result


def parse_fasta(text):
    """Return [(name, sequence_text), ...]. Raw sequence gives one record."""
    records, name, buf = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None or buf:
                records.append((name or "query", "\n".join(buf)))
            name, buf = line[1:].strip() or "query", []
        elif line:
            buf.append(line)
    if name is not None or buf:
        records.append((name or "query", "\n".join(buf)))
    return records or [("query", "")]


def predict_records(text):
    out = []
    for name, seq in parse_fasta(text):
        r = predict(seq)
        out.append({"name": name, **r})
    return out


if __name__ == "__main__":
    import sys
    text = open(sys.argv[1]).read() if len(sys.argv) > 1 else sys.stdin.read()
    results = predict_records(text)
    print(json.dumps(results[0] if len(results) == 1 else results, indent=2))
