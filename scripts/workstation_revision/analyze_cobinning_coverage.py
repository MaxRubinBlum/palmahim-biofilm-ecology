import pandas as pd
import numpy as np
from pathlib import Path

base = Path("/media/bioinf/C_12TB/26_biofilms")
atlas = base / "atlas"
rev = base / "revision"

out = rev / "assembly_coverage"
out.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# 1. Load master assembly contig mapping
# --------------------------------------------------

mapping = pd.read_csv(
    rev / "contig_mapping/assembly_contig_mapping.tsv.gz",
    sep="\t",
    usecols=[
        "Contig",
        "AssemblySample",
        "Length",
        "SampleBin",
        "MAG",
        "Status"
    ],
    low_memory=False
)

assert not mapping["Contig"].duplicated().any()

# --------------------------------------------------
# 2. Load original competitive coverage estimates
# --------------------------------------------------

coverage = pd.read_csv(
    atlas / "Intermediate/cobinning/All/coverage.tsv",
    sep="\t"
)

samples = [
    c.removesuffix(".sorted.bam")
    for c in coverage.columns
    if c.endswith(".sorted.bam")
]

assert len(samples) == 19

coverage = coverage.rename(
    columns={
        f"{s}.sorted.bam": s
        for s in samples
    }
)

# Convert Bio1:Bio1_123 to Bio1_123
names = coverage["contigName"].str.split(":", n=1, expand=True)

coverage["ReferenceSample"] = names[0]
coverage["Contig"] = names[1]

assert not coverage["Contig"].duplicated().any()

# --------------------------------------------------
# 3. Join coverage to original assembly contigs
# --------------------------------------------------

df = coverage.merge(
    mapping,
    on="Contig",
    how="left",
    validate="one_to_one",
    indicator=True
)

assert df["_merge"].eq("both").all()
assert df["ReferenceSample"].eq(df["AssemblySample"]).all()

# JGI lengths are sometimes rounded in scientific notation.
# Use exact lengths from the original assembly FASTA files.
assert np.allclose(
    df["contigLen"],
    df["Length"],
    rtol=1e-5,
    atol=1
)

assert df[samples].notna().all().all()
assert (df[samples] >= 0).all().all()

print("Coverage reference contigs:", len(df))
print("Full assembly contigs:", len(mapping))

# --------------------------------------------------
# 4. Quantify assembly sequence retained in reference
# --------------------------------------------------

full = mapping.groupby("AssemblySample").agg(
    Assembly_contigs=("Contig", "size"),
    Assembly_bp=("Length", "sum")
)

filtered = df.groupby("AssemblySample").agg(
    Reference_contigs=("Contig", "size"),
    Reference_bp=("Length", "sum")
)

reference_stats = full.join(filtered)

reference_stats["Contigs_retained_pct"] = (
    100 * reference_stats["Reference_contigs"]
    / reference_stats["Assembly_contigs"]
)

reference_stats["Bases_retained_pct"] = (
    100 * reference_stats["Reference_bp"]
    / reference_stats["Assembly_bp"]
)

reference_stats.to_csv(
    out / "cobinning_reference_completeness.tsv",
    sep="\t"
)

# --------------------------------------------------
# 5. Coverage-weighted sequence mass
# --------------------------------------------------

weighted = df[samples].multiply(
    df["Length"], axis=0
)

# --------------------------------------------------
# 6. Representation by genome recovery category
# --------------------------------------------------

status_mass = weighted.groupby(df["Status"]).sum()

status_percent = status_mass.div(
    status_mass.sum(axis=0), axis=1
) * 100

status_mass.T.to_csv(
    out / "recovery_category_weighted_mass.tsv",
    sep="\t"
)

status_percent.T.to_csv(
    out / "recovery_category_percent.tsv",
    sep="\t"
)

# --------------------------------------------------
# 7. Total representation by MAG clusters
# --------------------------------------------------

retained = df["MAG"].notna()

mag_mass = weighted.loc[retained].groupby(
    df.loc[retained, "MAG"]
).sum()

# Contribution to all coverage-weighted sequence mass
mag_total_fraction = mag_mass.div(
    status_mass.sum(axis=0), axis=1
) * 100

# Composition within represented MAG clusters
mag_represented_fraction = mag_mass.div(
    mag_mass.sum(axis=0), axis=1
) * 100

assert len(mag_mass) == 565

mag_mass.to_csv(
    out / "MAG_cluster_weighted_mass.tsv",
    sep="\t"
)

mag_total_fraction.to_csv(
    out / "MAG_cluster_percent_total_reference.tsv",
    sep="\t"
)

mag_represented_fraction.to_csv(
    out / "MAG_cluster_percent_represented.tsv",
    sep="\t"
)

# --------------------------------------------------
# 8. Summary
# --------------------------------------------------

summary = status_percent.T.copy()

summary["All_represented_MAG_clusters"] = (
    summary.get("representative_MAG", 0)
    + summary.get("redundant_bin", 0)
)

summary["Not_represented"] = (
    100 - summary["All_represented_MAG_clusters"]
)

summary = summary.join(
    reference_stats[["Bases_retained_pct"]]
)

summary.to_csv(
    out / "sample_recovery_summary.tsv",
    sep="\t"
)

print("\nAssembly reference completeness:")
print(reference_stats.round(2).to_string())

print("\nCoverage-weighted MAG representation (%):")
print(summary.round(2).to_string())

print("\nSummary statistics:")
print(summary.describe().round(2).to_string())

print("\nResults written to:", out)

