import pandas as pd
from pathlib import Path

base = Path("/media/bioinf/C_12TB/26_biofilms")
out = base / "revision/rps3"

# Filtered marker metadata
markers = pd.read_csv(
    out / "markers/rpS3_prokaryotes.tsv",
    sep="\t"
)

# MMseqs2 cluster membership
clusters = pd.read_csv(
    out / "clusters/rpS3_99_cluster.tsv",
    sep="\t",
    header=None,
    names=["OTU", "Gene"]
)

assert not clusters["Gene"].duplicated().any()
assert set(clusters["Gene"]) == set(markers["Gene"])

df = markers.merge(
    clusters,
    on="Gene",
    validate="one_to_one"
)

df["Direct_recovery"] = df["Status"].eq(
    "representative_MAG"
)

df["MAG_cluster_linked"] = df["MAG"].notna()

# Check for mixed bacterial/archaeal clusters
assert df.groupby("OTU")["Domain"].nunique().max() == 1

# --------------------------------------------------
# Summarize each rpS3 OTU across all assemblies
# --------------------------------------------------

otu = df.groupby("OTU").agg(
    Domain=("Domain", "first"),
    Marker_sequences=("Gene", "size"),
    Assemblies=("Sample", "nunique"),
    Representative_markers=("Direct_recovery", "sum"),
    MAG_linked_markers=("MAG_cluster_linked", "sum"),
    N_MAGs=("MAG", "nunique"),
    MAGs=("MAG", lambda x: ";".join(
        sorted(set(x.dropna().astype(str)))
    ))
).reset_index()

otu["Representation"] = "No_MAG_link"

otu.loc[
    otu["MAG_linked_markers"] > 0,
    "Representation"
] = "Linked_via_nonrepresentative_bin"

otu.loc[
    otu["Representative_markers"] > 0,
    "Representation"
] = "Representative_bin_marker"

otu.to_csv(
    out / "clusters/rpS3_OTU_metadata.tsv",
    sep="\t",
    index=False
)

# Add OTU-level representation to individual markers
df = df.merge(
    otu[["OTU", "Representation", "N_MAGs"]],
    on="OTU",
    validate="many_to_one"
)

df.to_csv(
    out / "clusters/rpS3_marker_metadata.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------
# Observed OTUs in each assembly
# --------------------------------------------------

presence = pd.crosstab(
    df["OTU"],
    df["Sample"]
).gt(0).astype(int)

presence.to_csv(
    out / "clusters/rpS3_assembly_presence.tsv",
    sep="\t"
)

# --------------------------------------------------
# Representation of assembly-detected OTUs by MAGs
# --------------------------------------------------

sample_otus = df[
    ["Sample", "OTU", "Representation"]
].drop_duplicates()

summary = pd.crosstab(
    sample_otus["Sample"],
    sample_otus["Representation"]
)

summary["Total_OTUs"] = summary.sum(axis=1)

summary["MAG_linked_OTUs"] = (
    summary.get("Representative_bin_marker", 0)
    + summary.get("Linked_via_nonrepresentative_bin", 0)
)

summary["MAG_linked_OTUs_pct"] = (
    100 * summary["MAG_linked_OTUs"]
    / summary["Total_OTUs"]
)

summary.to_csv(
    out / "clusters/rpS3_sample_recovery.tsv",
    sep="\t"
)

# --------------------------------------------------
# Report results
# --------------------------------------------------

print("\nTotal marker sequences:", len(df))
print("Total nonredundant OTUs:", len(otu))

print("\nOTUs by domain:")
print(otu["Domain"].value_counts().to_string())

print("\nGlobal OTU representation:")
print(
    otu["Representation"].value_counts().to_string()
)

print("\nGlobal OTU representation (%):")
print(
    otu["Representation"]
    .value_counts(normalize=True)
    .mul(100).round(2).to_string()
)

print("\nOTUs linked to multiple MAGs:",
      (otu["N_MAGs"] > 1).sum())

print("\nUnique MAGs linked to rpS3 markers:",
      df["MAG"].nunique())

print("\nAssembly-detected OTUs by sample:")
print(summary.round(2).to_string())

print("\nMarker recovery categories:")
print(
    pd.crosstab(
        df["Sample"],
        df["Status"],
        margins=True
    ).to_string()
)

