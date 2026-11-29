import pandas as pd
import numpy as np

from pathlib import Path

BASE = Path("/media/bioinf/C_12TB/26_biofilms")
OUT = BASE / "revision/singlem"
DEST = OUT / "rarefaction"

DEST.mkdir(exist_ok=True)

N_REPLICATES = 100
SEED = 42
rng = np.random.default_rng(SEED)

# --------------------------------------------------
# Load validated on-target OTU table
# --------------------------------------------------

df = pd.read_csv(
    OUT / "analysis_qc/on_target_otu.tsv",
    sep="\t"
)

df["sample"] = df["sample"].str.replace(
    r"_1$", "", regex=True
)

df["domain"] = df["taxonomy"].str.extract(
    r"(d__[^;]+)"
)[0]

df = df.loc[
    df["domain"].eq("d__Bacteria")
].copy()

assert df["sample"].nunique() == 19
assert df["gene"].nunique() == 35

assert not df.duplicated(
    ["sample", "gene", "sequence"]
).any()

assert (df["num_hits"] >= 0).all()
assert np.all(df["num_hits"] == df["num_hits"].astype(int))

df["num_hits"] = df["num_hits"].astype(int)

# --------------------------------------------------
# Determine available marker sequencing depth
# --------------------------------------------------

depth = df.groupby(
    ["gene", "sample"]
)["num_hits"].sum().unstack(fill_value=0)

depth.to_csv(
    DEST / "marker_read_depth.tsv",
    sep="\t"
)

minimum_depth = depth.min(axis=1)

depth_summary = pd.DataFrame({
    "Minimum_reads": minimum_depth,
    "Median_reads": depth.median(axis=1),
    "Maximum_reads": depth.max(axis=1)
})

print("\nMarker sequencing depth:\n")
print(depth_summary.sort_values("Minimum_reads").to_string())

print("\nNumber of markers retained at each depth:")

for n in [100, 250, 500, 1000, 1500, 2000, 3000]:
    print(n, int((minimum_depth >= n).sum()))

# Prefer 1000 reads per marker.
# Require at least 30 of the 35 bacterial markers.

if (minimum_depth >= 1000).sum() >= 30:

    PRIMARY_DEPTH = 1000

elif (minimum_depth >= 500).sum() >= 30:

    PRIMARY_DEPTH = 500

else:

    raise RuntimeError(
        "Fewer than 30 markers reach 500 reads "
        "in every sample. Inspect marker_read_depth.tsv."
    )

markers = minimum_depth[
    minimum_depth >= PRIMARY_DEPTH
].index.tolist()

depth_summary["Retained"] = (
    depth_summary.index.isin(markers)
)

depth_summary.to_csv(
    DEST / "marker_selection.tsv",
    sep="\t"
)

print("\nPrimary rarefaction depth:", PRIMARY_DEPTH)
print("Retained markers:", len(markers))

df = df.loc[df["gene"].isin(markers)].copy()

# Same marker set at every rarefaction depth

max_common_depth = int(
    minimum_depth.loc[markers].min()
)

depths = sorted(set(
    n for n in [
        50, 100, 250, 500, 750,
        1000, 1500, 2000, 3000,
        PRIMARY_DEPTH, max_common_depth
    ]
    if n <= max_common_depth
))

print("Rarefaction depths:", depths)

# --------------------------------------------------
# Diversity metrics
# --------------------------------------------------

def diversity(counts, min_hits=1):

    counts = counts.copy()

    counts[counts < min_hits] = 0

    totals = counts.sum(axis=1)

    richness = (counts > 0).sum(axis=1)

    p = np.divide(
        counts,
        totals[:, None],
        out=np.zeros(counts.shape, dtype=float),
        where=totals[:, None] > 0
    )

    h = -(
        p * np.log(np.maximum(p, 1e-300))
    ).sum(axis=1)

    h[totals == 0] = np.nan

    return richness, h

# --------------------------------------------------
# Rarefy independently for each sample and marker
# --------------------------------------------------

results = []

for (sample, gene), g in df.groupby(["sample", "gene"]):

    counts = g["num_hits"].to_numpy(dtype=np.int64)

    counts = counts[counts > 0]

    total = counts.sum()

    for n in depths:

        assert total >= n

        draws = rng.multivariate_hypergeometric(
            counts,
            n,
            size=N_REPLICATES
        )

        for min_hits in [1, 2, 5]:

            richness, h = diversity(
                draws,
                min_hits=min_hits
            )

            results.append({
                "Sample": sample,
                "Marker": gene,
                "Depth": n,
                "Minimum_hits": min_hits,
                "Replicates": N_REPLICATES,
                "Richness_mean": np.nanmean(richness),
                "Shannon_mean": np.nanmean(h),
                "Shannon_sd": np.nanstd(h),
                "Effective_Shannon_mean":
                    np.nanmean(np.exp(h))
            })

result = pd.DataFrame(results)

result.to_csv(
    DEST / "marker_rarefaction.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------
# Summarize diversity across markers
# --------------------------------------------------

summary = result.groupby([
    "Sample",
    "Depth",
    "Minimum_hits"
]).agg(
    N_markers=("Marker", "nunique"),
    Median_Shannon=("Shannon_mean", "median"),
    Mean_Shannon=("Shannon_mean", "mean"),
    Median_richness=("Richness_mean", "median"),
    Median_effective_Shannon=(
        "Effective_Shannon_mean", "median"
    )
).reset_index()

def substrate(sample):

    if sample.startswith("Bio"):
        return "Carbonate"

    if sample.startswith("PM"):
        return "Plastic"

    if sample.startswith("EGG"):
        return "Shark_egg"

    if sample in ["PBB", "PBT"]:
        return "ARMS"

    if sample == "CrabPM21":
        return "Crab"

    if sample == "AnemPM22":
        return "Anemone"

    raise ValueError(sample)

summary["Substrate"] = summary["Sample"].map(substrate)

summary.to_csv(
    DEST / "sample_rarefaction.tsv",
    sep="\t", index=False
)

primary = summary.loc[
    summary["Depth"].eq(PRIMARY_DEPTH)
].copy()

primary.to_csv(
    DEST / "primary_rarefied_diversity.tsv",
    sep="\t", index=False
)

print("\nPrimary rarefied Shannon diversity:\n")

table = primary.pivot(
    index=["Substrate", "Sample"],
    columns="Minimum_hits",
    values="Median_Shannon"
)

print(table.round(3).to_string())

print("\nSubstrate-level summaries:\n")

print(
    primary.groupby([
        "Substrate", "Minimum_hits"
    ]).agg(
        Samples=("Sample", "nunique"),
        Median_Shannon=("Median_Shannon", "median"),
        Minimum_Shannon=("Median_Shannon", "min"),
        Maximum_Shannon=("Median_Shannon", "max")
    ).round(3).to_string()
)

print("\nAnalysis completed")

