import pandas as pd
from pathlib import Path

base = Path("/media/bioinf/C_12TB/26_biofilms")
out = base / "revision/rps3"

(out / "markers").mkdir(exist_ok=True)

# Published model-specific bit-score thresholds
cutoffs = {
    "Bacteria": 111,
    "Archaea": 172,
    "Eukaryotes": 175
}

MIN_LENGTH = 120
MAX_LENGTH = 450
MIN_HMM_COVERAGE = 0.80

records = []

files = sorted((out / "hits").glob("*.domtbl"))
assert len(files) == 57, f"Expected 57 HMM files, found {len(files)}"

# --------------------------------------------------
# Parse HMMER domain tables
# --------------------------------------------------

for file in files:

    sample, domain = file.stem.rsplit("_", 1)

    with open(file) as handle:

        for line in handle:

            if line.startswith("#") or not line.strip():
                continue

            x = line.split(maxsplit=22)

            gene = x[0]
            protein_length = int(x[2])
            hmm_length = int(x[5])

            hmm_from = int(x[15])
            hmm_to = int(x[16])

            hmm_coverage = (
                hmm_to - hmm_from + 1
            ) / hmm_length

            records.append({
                "Gene": gene,
                "Contig": gene.rsplit("_", 1)[0],
                "Sample": sample,
                "Domain": domain,
                "Protein_length": protein_length,
                "HMM_length": hmm_length,
                "Evalue": float(x[6]),
                "Bit_score": float(x[7]),
                "Domain_bit_score": float(x[13]),
                "Domain_iEvalue": float(x[12]),
                "HMM_coverage": hmm_coverage
            })

hits = pd.DataFrame(records)

# Keep the strongest individual alignment per gene/model
hits = (
    hits.sort_values("Domain_bit_score", ascending=False)
    .drop_duplicates(["Gene", "Domain"])
    .copy()
)

hits["Score_cutoff"] = hits["Domain"].map(cutoffs)

hits["Pass_score"] = (
    hits["Bit_score"] >= hits["Score_cutoff"]
)

hits["Pass_length"] = hits["Protein_length"].between(
    MIN_LENGTH, MAX_LENGTH
)

hits["Pass_coverage"] = (
    hits["HMM_coverage"] >= MIN_HMM_COVERAGE
)

hits["Pass"] = (
    hits["Pass_score"]
    & hits["Pass_length"]
    & hits["Pass_coverage"]
    & (hits["Domain_iEvalue"] <= 1e-5)
)

hits.to_csv(
    out / "markers/all_HMM_hits.tsv",
    sep="\t", index=False
)

# --------------------------------------------------
# Retain qualifying hits
# --------------------------------------------------

passed = hits.loc[hits["Pass"]].copy()

# Identify genes qualifying under multiple domain models
n_domains = passed.groupby("Gene")["Domain"].nunique()

ambiguous_ids = n_domains[n_domains > 1].index

ambiguous = passed.loc[
    passed["Gene"].isin(ambiguous_ids)
].sort_values(
    ["Gene", "Bit_score"],
    ascending=[True, False]
)

ambiguous.to_csv(
    out / "markers/ambiguous_domain_hits.tsv",
    sep="\t", index=False
)

# Temporarily exclude ambiguous domain assignments
markers = passed.loc[
    ~passed["Gene"].isin(ambiguous_ids)
].copy()

assert not markers["Gene"].duplicated().any()

# --------------------------------------------------
# Connect markers to original contigs and MAGs
# --------------------------------------------------

mapping = pd.read_csv(
    base / "revision/contig_mapping/assembly_contig_mapping.tsv.gz",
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

mapping = mapping.rename(
    columns={"Length": "Contig_length"}
)

markers = markers.merge(
    mapping,
    on="Contig",
    how="left",
    validate="many_to_one",
    indicator=True
)

assert markers["_merge"].eq("both").all()
assert markers["Sample"].eq(markers["AssemblySample"]).all()

markers = markers.drop(columns="_merge")

markers.to_csv(
    out / "markers/rpS3_all_domains.tsv",
    sep="\t", index=False
)

# Retain prokaryotic markers for community diversity analysis
prok = markers.loc[
    markers["Domain"].isin(["Bacteria", "Archaea"])
].copy()

prok = prok.sort_values(["Sample", "Gene"])

prok.to_csv(
    out / "markers/rpS3_prokaryotes.tsv",
    sep="\t", index=False
)

prok[["Gene"]].to_csv(
    out / "markers/rpS3_prokaryotes.ids",
    index=False,
    header=False
)

# --------------------------------------------------
# Summaries
# --------------------------------------------------

print("\nUnique candidate genes:", hits["Gene"].nunique())
print("Ambiguous domain assignments:", len(ambiguous_ids))
print("Retained prokaryotic markers:", len(prok))

print("\nRetained markers by domain and sample:")

print(
    pd.crosstab(
        markers["Sample"],
        markers["Domain"],
        margins=True
    ).to_string()
)

print("\nProkaryotic markers by genome recovery category:")

print(
    pd.crosstab(
        prok["Sample"],
        prok["Status"],
        margins=True
    ).to_string()
)

print("\nMarker length and HMM coverage:")

print(
    markers.groupby("Domain")[
        ["Protein_length", "Bit_score", "HMM_coverage"]
    ].agg(["min", "median", "max"]).round(2).to_string()
)

print("\nProkaryotic markers linked to a MAG:",
      prok["MAG"].notna().sum())

print("Prokaryotic markers outside MAG clusters:",
      prok["MAG"].isna().sum())

