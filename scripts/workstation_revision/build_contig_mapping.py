import pandas as pd
from pathlib import Path

atlas = Path("/media/bioinf/C_12TB/26_biofilms/atlas")
out = atlas.parent / "revision/contig_mapping"
out.mkdir(parents=True, exist_ok=True)

# Original VAMB contig assignments
clusters = pd.read_csv(
    atlas / "Binning/vamb/vamb_clusters.tsv.gz",
    sep="\t",
    dtype=str,
    keep_default_na=False
)

# Original bins mapped to dereplicated MAGs
bins = pd.read_csv(
    atlas / "genomes/clustering/allbins2genome.tsv",
    sep="\t",
    dtype=str
)

# All CheckM2-assessed bins
quality = pd.read_csv(
    atlas / "Binning/vamb/raw_bins/checkm2_quality_report.tsv",
    sep="\t"
).rename(columns={"Bin Id": "SampleBin"})

assert not clusters["Contig"].duplicated().any()
assert not bins["genome"].duplicated().any()
assert not quality["SampleBin"].duplicated().any()

assert set(bins["genome"]).issubset(set(quality["SampleBin"]))

# Connect original bins to final MAGs
clusters = clusters.merge(
    bins.rename(columns={"genome": "SampleBin"}),
    on="SampleBin",
    how="left",
    validate="many_to_one"
)

# Add original bin quality
clusters = clusters.merge(
    quality[["SampleBin", "Completeness",
             "Contamination", "Quality_score"]],
    on="SampleBin",
    how="left",
    validate="many_to_one"
)

clusters = clusters.set_index("Contig")

# Read all original assembly contigs and their lengths
def fasta_lengths(path):
    name = None
    length = 0

    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, length
                name = line[1:].split()[0]
                length = 0
            else:
                length += len(line.strip())

    if name is not None:
        yield name, length


records = []

for fasta in sorted((atlas / "Assembly/fasta").glob("*.fasta")):
    print("Reading:", fasta.name, flush=True)

    for contig, length in fasta_lengths(fasta):
        records.append((contig, fasta.stem, length))

assembly = pd.DataFrame(
    records,
    columns=["Contig", "AssemblySample", "Length"]
)

assert not assembly["Contig"].duplicated().any()

# Check identifier correspondence
missing = clusters.index.difference(assembly["Contig"])

print("VAMB contigs absent from assemblies:", len(missing))

if len(missing):
    raise ValueError(
        "Some VAMB contig identifiers do not match the assemblies"
    )

# Retain ALL assembly contigs
table = assembly.merge(
    clusters.reset_index(),
    on="Contig",
    how="left",
    validate="one_to_one",
    indicator=True
)

matched = table["_merge"].eq("both")

assert table.loc[matched, "AssemblySample"].eq(
    table.loc[matched, "Sample"]
).all()

# Define recovery categories
table["Status"] = "not_in_VAMB"

table.loc[matched, "Status"] = "no_assessed_bin"

assessed = table["SampleBin"].isin(quality["SampleBin"])
table.loc[assessed, "Status"] = "excluded_bin"

retained = table["MAG"].notna()
table.loc[retained, "Status"] = "redundant_bin"

representative = retained & (
    table["SampleBin"] == table["Representative"]
)

table.loc[representative, "Status"] = "representative_MAG"

table = table.drop(columns="_merge")

# Save master table
table.to_csv(
    out / "assembly_contig_mapping.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip"
)

# Summarize contig numbers and assembly sequence lengths
summary = (
    table.groupby(["AssemblySample", "Status"])
    .agg(
        Contigs=("Contig", "size"),
        Bases=("Length", "sum")
    )
    .reset_index()
)

summary["Percent_assembly_bases"] = (
    100 * summary["Bases"] /
    summary.groupby("AssemblySample")["Bases"].transform("sum")
)

summary.to_csv(
    out / "assembly_recovery_summary.tsv",
    sep="\t",
    index=False
)

print("\nGlobal recovery summary:")

print(
    table.groupby("Status")
    .agg(Contigs=("Contig", "size"),
         Bases=("Length", "sum"))
    .to_string()
)

print("\nPercentage of assembled bases by sample:")

print(
    summary.pivot(
        index="AssemblySample",
        columns="Status",
        values="Percent_assembly_bases"
    ).fillna(0).round(2).to_string()
)

