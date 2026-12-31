"""Tests for the TYLCV predictor. Run: python3 tests/test_predictor.py"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from predictor import MODEL, predict, predict_records, _revcomp

# Examples: Korean IL (C1), Korean Mld (C3), Korean IL (C4)
expected = {"Korean IL (C1)": ("C1", "IL"),
            "Korean Mld (C3)": ("C3", "Mld"),
            "Korean IL (C4)": ("C4", "IL")}
for name, ex in MODEL["examples"].items():
    r = predict(ex["sequence"])
    cluster, strain = expected[name]
    assert r["predicted_cluster"] == cluster, (name, r["predicted_cluster"])
    assert r["strain"]["assigned_strain"] == strain, (name, r["strain"])
    assert r["nearest_genomes"][0]["accession"] == ex["accession"]
    assert r["nearest_genomes"][0]["identity_pct"] == 100.0
    assert r["completeness"]["verdict"] == "complete-like genome length"
    assert r["country_similarity"], name
    print(name, ex["accession"], "->", r["predicted_cluster"],
          r["strain"]["assigned_strain"],
          r["strain"]["best_identity_pct"])

# Rotation invariance: circular genome starting at another position
seq = MODEL["examples"]["Korean Mld (C3)"]["sequence"]
rotated = seq[1000:] + seq[:1000]
r = predict(rotated)
assert r["predicted_cluster"] == "C3", r["predicted_cluster"]
assert r["strain"]["assigned_strain"] == "Mld", r["strain"]
print("rotation ->", r["predicted_cluster"], r["strain"]["assigned_strain"],
      r["strain"]["best_identity_pct"])

# Reverse complement input
r = predict(_revcomp(seq))
assert r["predicted_cluster"] == "C3", r["predicted_cluster"]
assert r["strain"]["assigned_strain"] == "Mld", r["strain"]
print("revcomp ->", r["predicted_cluster"], r["strain"]["assigned_strain"],
      r["strain"]["best_identity_pct"])

# Fragment: provisional, still returns strain identities
r = predict(seq[:800])
assert "fragment" in r["reliability"] or "partial" in r["reliability"]
assert len(r["strain"]["identities"]) == 7
print("fragment ->", r["predicted_cluster"], r["strain"]["assigned_strain"],
      r["reliability"])

# Too short and multi-record handling
assert "error" in predict("ACGT" * 10)
text = "".join(f">{ex['accession']}\n{ex['sequence']}\n"
               for ex in MODEL["examples"].values())
results = predict_records(text)
assert len(results) == 3
assert all("error" not in r for r in results)
print("multi-record ->", [r["predicted_cluster"] for r in results])

print("all tests passed")
