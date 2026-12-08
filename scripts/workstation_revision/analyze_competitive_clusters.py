#!/usr/bin/env python3

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sample = sys.argv[1]

base = Path("/media/bioinf/C_12TB/26_biofilms/revision")
out = base / "competitive_mapping"

mapping = pd.read_csv(
    base / "contig_mapping/assembly_contig_mapping.tsv.gz",
    sep="\t",
    usecols=[
        "Contig", "AssemblySample",
        "Length", "MAG", "Status"
    ],
    low_memory=False
)

assert mapping.Contig.is_unique

exact = pd.read_csv(
    out / "reference/assembly_contig2MAG.tsv",
    sep="\t"
)[["Contig", "MAG"]].rename(
    columns={"MAG": "Exact_MAG"}
)

assert exact.Contig.is_unique

counts = pd.read_csv(
    out / "counts_v2" /
    f"{sample}_all_assemblies_all_contig_counts.tsv.gz",
    sep="\t"
)

df = counts.merge(
    mapping,
    on="Contig",
    how="left",
    validate="one_to_one"
).merge(
    exact,
    on="Contig",
    how="left",
    validate="one_to_one"
)

assert df.AssemblySample.notna().all()

df["Cluster_MAG"] = df["MAG"].where(
    df["MAG"].fillna("").str.fullmatch(r"MAG\d+")
)

conflicts = (
    df.Exact_MAG.notna()
    & df.Cluster_MAG.notna()
    & df.Exact_MAG.ne(df.Cluster_MAG)
)

print("Conflicting exact and bin-based MAG assignments:",
      conflicts.sum())

df["Assigned_MAG"] = df.Exact_MAG.combine_first(
    df.Cluster_MAG
)

df["Category"] = np.select(
    [
        df.Exact_MAG.notna(),
        df.Status.eq("representative_MAG"),
        df.Status.eq("redundant_bin"),
        df.Status.eq("excluded_bin")
    ],
    [
        "Exact_MAG",
        "Representative_bin_nonexact",
        "Redundant_bin",
        "Excluded_bin"
    ],
    default="Remaining_assembly"
)

new = pd.read_csv(
    out / "counts_v2" /
    f"{sample}_all_assemblies_summary.tsv",
    sep="\t"
)

old_path = (
    out / "counts" /
    f"{sample}_all_assemblies_summary.tsv"
)

if old_path.exists():

    old = pd.read_csv(old_path, sep="\t")

    pd.testing.assert_frame_equal(
        old, new, check_exact=False
    )

baseline = pd.read_csv(
    out / "counts" /
    f"{sample}_MAG_catalogue_summary.tsv",
    sep="\t"
)

assert new.Total_reads.nunique() == 1
assert baseline.Total_reads.nunique() == 1

assert (
    baseline.Total_reads.iloc[0]
    == new.Total_reads.iloc[0]
)

total_reads = new.Total_reads.iloc[0]

rows = []
mag_rows = []

for identity in [97, 99]:
    for mq in [0, 20]:

        rc = f"Reads_ID{identity}_MQ{mq}"
        bc = f"Bases_ID{identity}_MQ{mq}"

        passing = df[rc].sum()

        expected = new.loc[
            new.Identity.eq(identity) & new.MAPQ.eq(mq),
            "Passing_reads"
        ].iloc[0]

        assert passing == expected

        summary = df.groupby("Category")[[rc, bc]].sum()

        summary.columns = ["Reads", "Aligned_bases"]

        summary["Input_reads_pct"] = (
            100 * summary.Reads / total_reads
        )

        summary["Passing_reads_pct"] = (
            100 * summary.Reads / passing
        )

        summary["Identity"] = identity
        summary["MAPQ"] = mq

        rows.append(summary.reset_index())

        print(f"\nIdentity {identity}, MAPQ {mq}\n")
        print(summary.round(3).to_string())

        # MAG-linked recruitment mass, NOT genome-normalized
        # population abundance.
        cluster = df.groupby(
            ["Assigned_MAG", "Category"]
        )[[rc, bc]].sum().reset_index()

        cluster["Identity"] = identity
        cluster["MAPQ"] = mq

        mag_rows.append(cluster)

        print("\nMAG124 recruitment by category and assembly:\n")

        x = df.loc[df.Assigned_MAG.eq("MAG124")]

        print(
            x.groupby(
                ["Category", "AssemblySample"]
            )[[rc, bc]].sum().to_string()
        )

pd.concat(rows).to_csv(
    out / f"summary/{sample}_recovery_categories.tsv",
    sep="\t", index=False
)

pd.concat(mag_rows).to_csv(
    out / f"summary/{sample}_cluster_recruitment.tsv",
    sep="\t", index=False
)

print("\nAll checks passed.")
