#!/usr/bin/env python3

import pandas as pd
import numpy as np
from pathlib import Path

BASE = Path("/media/bioinf/C_12TB/26_biofilms/revision")
OUT = BASE / "competitive_mapping"
DEST = OUT / "combined_results"
DEST.mkdir(exist_ok=True)

groups = {
    "Carbonate": [
        "Bio1", "Bio2", "Bio3", "Bio4",
        "Bio6", "Bio7", "Bio8", "Bio9"
    ],
    "Plastic": ["PM27", "PM28", "PM29", "PM30", "PM39"],
    "Shark_egg": ["EGGPM35", "EGGPM36"],
    "ARMS": ["PBB", "PBT"],
    "Crab": ["CrabPM21"],
    "Anemone": ["AnemPM22"]
}

metadata = {
    sample: substrate
    for substrate, samples in groups.items()
    for sample in samples
}

samples = list(metadata)

conditions = ["Identity", "MAPQ"]

mag_summaries = []
assembly_summaries = []
category_tables = []
combined = []

for sample in samples:

    mag = pd.read_csv(
        OUT / "counts" /
        f"{sample}_MAG_catalogue_summary.tsv",
        sep="\t"
    )

    asm = pd.read_csv(
        OUT / "counts_v2" /
        f"{sample}_all_assemblies_summary.tsv",
        sep="\t"
    )

    cat = pd.read_csv(
        OUT / "summary" /
        f"{sample}_recovery_categories.tsv",
        sep="\t"
    )

    assert len(mag) == len(asm) == 4, sample

    mag = mag.sort_values(conditions)
    asm = asm.sort_values(conditions)

    assert mag[conditions].values.tolist() == \
           asm[conditions].values.tolist(), sample

    assert mag.Total_reads.tolist() == \
           asm.Total_reads.tolist(), sample

    cat["Sample"] = sample
    cat["Substrate"] = metadata[sample]

    mag_summaries.append(mag)
    assembly_summaries.append(asm)
    category_tables.append(cat)

    for m, a in zip(
        mag.itertuples(), asm.itertuples()
    ):

        c = cat.loc[
            cat.Identity.eq(a.Identity) &
            cat.MAPQ.eq(a.MAPQ)
        ]

        assert c.Reads.sum() == a.Passing_reads, (
            sample, a.Identity, a.MAPQ, "Read count mismatch"
        )

        assert c.Aligned_bases.sum() == \
            a.Passing_aligned_bases, (
                sample, a.Identity, a.MAPQ,
                "Aligned base mismatch"
            )

        counts = c.groupby("Category").Reads.sum()

        exact = counts.get("Exact_MAG", 0)
        redundant = counts.get("Redundant_bin", 0)

        representative = counts.get(
            "Representative_bin_nonexact", 0
        )

        excluded = counts.get("Excluded_bin", 0)
        remaining = counts.get("Remaining_assembly", 0)

        linked = exact + redundant + representative

        assert exact == a.MAG_linked_reads, sample

        assert (
            linked + excluded + remaining
            == a.Passing_reads
        ), sample

        total = a.Total_reads

        combined.append({
            "Sample": sample,
            "Substrate": metadata[sample],
            "Identity": a.Identity,
            "MAPQ": a.MAPQ,
            "Total_reads": total,

            "MAG_only_pct":
                100 * m.Passing_reads / total,

            "Competitive_exact_MAG_pct":
                100 * exact / total,

            "Competitive_redundant_bin_pct":
                100 * redundant / total,

            "Competitive_representative_nonexact_pct":
                100 * representative / total,

            "Competitive_MAG_cluster_pct":
                100 * linked / total,

            "Competitive_excluded_bin_pct":
                100 * excluded / total,

            "Competitive_remaining_assembly_pct":
                100 * remaining / total,

            "Competitive_total_pct":
                100 * a.Passing_reads / total,

            "Unmapped_or_filtered_pct":
                100 * (total - a.Passing_reads) / total,

            "MAG_cluster_pct_of_passing":
                100 * linked / a.Passing_reads,

            "Exact_to_MAG_only_ratio_pct":
                100 * exact / m.Passing_reads,

            "Cluster_to_MAG_only_ratio_pct":
                100 * linked / m.Passing_reads
        })

result = pd.DataFrame(combined)

assert len(result) == 19 * 4

result.to_csv(
    DEST / "competitive_recruitment.tsv",
    sep="\t", index=False
)

pd.concat(
    mag_summaries, ignore_index=True
).to_csv(
    DEST / "MAG_only_mapping_summary.tsv",
    sep="\t", index=False
)

pd.concat(
    assembly_summaries, ignore_index=True
).to_csv(
    DEST / "assembly_mapping_summary.tsv",
    sep="\t", index=False
)

pd.concat(
    category_tables, ignore_index=True
).to_csv(
    DEST / "recovery_categories.tsv",
    sep="\t", index=False
)

primary = result.loc[
    result.Identity.eq(97) &
    result.MAPQ.eq(0)
].copy()

primary.to_csv(
    DEST / "primary_recruitment.tsv",
    sep="\t", index=False
)

cols = [
    "MAG_only_pct",
    "Competitive_exact_MAG_pct",
    "Competitive_MAG_cluster_pct",
    "Competitive_total_pct",
    "Cluster_to_MAG_only_ratio_pct"
]

print("\nPRIMARY RESULTS: ID97 MAPQ0\n")

print(
    primary[["Sample"] + cols]
    .round(2).to_string(index=False)
)

print("\nACROSS ALL SAMPLES\n")

print(
    primary[cols]
    .agg(["min", "median", "mean", "max"])
    .round(2).to_string()
)

print("\nSUBSTRATE MEDIANS\n")

print(
    primary.groupby("Substrate")[cols]
    .median().round(2).to_string()
)

print("\nTHRESHOLD SENSITIVITY\n")

print(
    result.groupby(conditions)[cols]
    .median().round(2).to_string()
)

print("\nAll consistency checks passed.")
print("Results:", DEST)
