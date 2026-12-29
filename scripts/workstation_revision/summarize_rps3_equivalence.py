#!/usr/bin/env python3

from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd

BASE = Path("/media/bioinf/C_12TB/26_biofilms")
OUT = BASE / "revision/rps3"
DEST = OUT / "diversity"
DEST.mkdir(exist_ok=True)

SAMPLES = [
    "AnemPM22",
    "Bio1", "Bio2", "Bio3", "Bio4",
    "Bio6", "Bio7", "Bio8", "Bio9",
    "CrabPM21",
    "EGGPM35", "EGGPM36",
    "PBB", "PBT",
    "PM27", "PM28", "PM29", "PM30", "PM39"
]

CLUSTERS = {
    97: OUT / "clusters/rpS3_0.97_cluster.tsv",
    99: OUT / "clusters/rpS3_99_cluster.tsv",
    100: OUT / "clusters/rpS3_1.00_cluster.tsv"
}

def read_fasta(path):

    sequences = {}
    name = None
    parts = []

    with open(path) as f:

        for line in f:

            if line.startswith(">"):

                if name is not None:
                    sequences[name] = "".join(parts).upper()

                name = line[1:].split()[0]
                parts = []

            else:
                parts.append(line.strip())

        if name is not None:
            sequences[name] = "".join(parts).upper()

    return sequences


def shannon(values):

    x = np.asarray(values, dtype=float)
    x = x[x > 0]

    if not len(x):
        return np.nan

    p = x / x.sum()

    return -(p * np.log(p)).sum()


def matrix_from_dict(data, otus):

    return pd.DataFrame.from_dict(
        data, orient="index"
    ).reindex(
        index=SAMPLES,
        columns=otus
    ).fillna(0)


# --------------------------------------------------
# Marker sequences and metadata
# --------------------------------------------------

meta = pd.read_csv(
    OUT / "markers/rpS3_prokaryotes.tsv",
    sep="\t"
)

meta = meta.set_index("Gene", drop=False)

assert meta.index.is_unique

sequences = read_fasta(
    OUT / "markers/rpS3_prokaryotes.fna"
)

assert set(meta.index) == set(sequences)

meta["MAG_linked"] = (
    meta["MAG"].fillna("").astype(str)
    .str.fullmatch(r"MAG\d+")
)

meta["Representative_marker"] = (
    meta["Status"].eq("representative_MAG")
    & meta["MAG_linked"]
)

print("Marker sequences:", len(meta), flush=True)


# --------------------------------------------------
# Read equivalence tables
# --------------------------------------------------

equivalence = {}

for sample in SAMPLES:

    tables = []

    for mate in [1, 2]:

        path = (
            OUT / "mapping/counts_eq" /
            f"{sample}_R{mate}.eq.tsv"
        )

        assert path.is_file(), f"Missing: {path}"

        df = pd.read_csv(path, sep="\t")

        required = {
            "Identity", "Read_length", "Genes", "Reads"
        }

        assert required.issubset(df.columns), path

        tables.append(df)

    df = pd.concat(tables, ignore_index=True)

    df["Identity"] = pd.to_numeric(df["Identity"])
    df["Read_length"] = pd.to_numeric(df["Read_length"])
    df["Reads"] = pd.to_numeric(df["Reads"])

    # Accept fractional or percentage identity labels.
    if df["Identity"].max() > 1:
        df["Identity"] /= 100

    assert (df["Reads"] >= 0).all()
    assert (df["Read_length"] > 0).all()

    df = df.groupby(
        ["Identity", "Read_length", "Genes"],
        as_index=False
    )["Reads"].sum()

    equivalence[sample] = df

print("Loaded", len(equivalence), "samples", flush=True)


# --------------------------------------------------
# Cluster-level analysis
# --------------------------------------------------

results = []

for aa_identity, cluster_file in CLUSTERS.items():

    clusters = pd.read_csv(
        cluster_file,
        sep="\t",
        header=None,
        names=["OTU", "Gene"]
    )

    assert clusters["Gene"].is_unique
    assert set(clusters["Gene"]) == set(meta.index)

    gene2otu = clusters.set_index("Gene")["OTU"].to_dict()

    cm = clusters.join(
        meta.drop(columns="Gene"),
        on="Gene"
    )

    otu_rows = []

    for otu, g in cm.groupby("OTU"):

        domains = sorted(g["Domain"].dropna().unique())

        mags = sorted(
            g.loc[g["MAG_linked"], "MAG"].unique()
        )

        # Avoid weighting an identical marker sequence
        # repeatedly when estimating target length.
        distinct_sequences = {
            sequences[gene] for gene in g["Gene"]
        }

        target_length = np.median([
            len(seq) for seq in distinct_sequences
        ])

        representative = bool(
            g["Representative_marker"].any()
        )

        linked = bool(g["MAG_linked"].any())

        if representative:
            representation = "Representative_bin_marker"

        elif linked:
            representation = "Linked_via_nonrepresentative_bin"

        else:
            representation = "No_MAG_link"

        otu_rows.append({
            "OTU": otu,
            "Domain": ";".join(domains),
            "Marker_sequences": len(g),
            "MAG_linked_markers": int(g["MAG_linked"].sum()),
            "Representative_markers":
                int(g["Representative_marker"].sum()),
            "MAGs": ";".join(mags),
            "N_MAGs": len(mags),
            "Median_target_length": target_length,
            "MAG_linked": linked,
            "Representative": representative,
            "Representation": representation
        })

    om = pd.DataFrame(otu_rows).set_index("OTU")

    om.to_csv(
        DEST / f"OTU_metadata_AA{aa_identity}.tsv",
        sep="\t"
    )

    print(
        "\nAA identity:", aa_identity,
        "OTUs:", len(om),
        "MAG-linked:", om["MAG_linked"].sum(),
        flush=True
    )

    lengths = om["Median_target_length"].to_dict()
    linked = om["MAG_linked"].to_dict()
    representative = om["Representative"].to_dict()

    # ----------------------------------------------
    # Read recruitment sensitivity
    # ----------------------------------------------

    for nt_identity in [97, 99]:

        fractional_all = {}
        unique_all = {}
        fractional_counts_all = {}

        for sample in SAMPLES:

            df = equivalence[sample]

            df = df.loc[
                np.isclose(df["Identity"], nt_identity / 100)
            ]

            assert len(df), (sample, nt_identity)

            fractional = defaultdict(float)
            unique = defaultdict(float)
            fractional_counts = defaultdict(float)

            eligible = 0
            ambiguous_otu = 0
            ambiguous_representation = 0

            lower_linked = 0
            upper_linked = 0

            for row in df.itertuples(index=False):

                genes = [
                    x.strip()
                    for x in str(row.Genes).split(";")
                    if x.strip()
                ]

                otus = sorted({
                    gene2otu[gene] for gene in genes
                })

                assert len(otus) > 0

                reads = int(row.Reads)
                read_length = int(row.Read_length)

                eligible += reads

                if len(otus) > 1:
                    ambiguous_otu += reads

                linkage = [linked[o] for o in otus]

                if all(linkage):
                    lower_linked += reads

                if any(linkage):
                    upper_linked += reads

                if any(linkage) and not all(linkage):
                    ambiguous_representation += reads

                for otu in otus:

                    effective_length = max(
                        lengths[otu] - read_length + 1,
                        1
                    )

                    share = reads / len(otus)

                    fractional_counts[otu] += share

                    fractional[otu] += (
                        share / effective_length
                    )

                    if len(otus) == 1:

                        unique[otu] += (
                            reads / effective_length
                        )

            assert eligible > 0

            assert np.isclose(
                sum(fractional_counts.values()),
                eligible
            )

            total = sum(fractional.values())

            mag_abundance = sum(
                v for o, v in fractional.items()
                if linked[o]
            )

            rep_abundance = sum(
                v for o, v in fractional.items()
                if representative[o]
            )

            h = shannon(list(fractional.values()))

            results.append({

                "Sample": sample,

                "AA_identity": aa_identity,
                "NT_identity": nt_identity,

                "Eligible_reads": eligible,

                "Ambiguous_OTU_pct":
                    100 * ambiguous_otu / eligible,

                "Ambiguous_representation_pct":
                    100 * ambiguous_representation / eligible,

                "MAG_linked_lower_bound_pct":
                    100 * lower_linked / eligible,

                "MAG_linked_upper_bound_pct":
                    100 * upper_linked / eligible,

                "MAG_linked_fractional_abundance_pct":
                    100 * mag_abundance / total,

                "Representative_fractional_abundance_pct":
                    100 * rep_abundance / total,

                "Observed_OTUs":
                    sum(v > 0 for v in fractional.values()),

                "OTUs_ge10_fractional_reads":
                    sum(v >= 10 for v in fractional_counts.values()),

                "Shannon_fractional": h,

                "Shannon_unique":
                    shannon(list(unique.values())),

                "Shannon_MAG_linked":
                    shannon([
                        v for o, v in fractional.items()
                        if linked[o]
                    ]),

                "Shannon_representative":
                    shannon([
                        v for o, v in fractional.items()
                        if representative[o]
                    ]),

                "Effective_Shannon": np.exp(h)
            })

            fractional_all[sample] = dict(fractional)
            unique_all[sample] = dict(unique)
            fractional_counts_all[sample] = dict(fractional_counts)

        suffix = f"AA{aa_identity}_NT{nt_identity}"

        fa = matrix_from_dict(
            fractional_all, om.index
        )

        ua = matrix_from_dict(
            unique_all, om.index
        )

        fc = matrix_from_dict(
            fractional_counts_all, om.index
        )

        relative = fa.div(fa.sum(axis=1), axis=0)

        assert np.allclose(
            relative.sum(axis=1), 1
        )

        fa.to_csv(
            DEST / f"fractional_abundance_{suffix}.tsv",
            sep="\t"
        )

        relative.to_csv(
            DEST / f"relative_abundance_{suffix}.tsv",
            sep="\t"
        )

        ua.to_csv(
            DEST / f"unique_abundance_{suffix}.tsv",
            sep="\t"
        )

        fc.to_csv(
            DEST / f"fractional_counts_{suffix}.tsv",
            sep="\t"
        )

        print(
            "Completed:", suffix,
            flush=True
        )


# --------------------------------------------------
# Final summaries
# --------------------------------------------------

result = pd.DataFrame(results)

assert len(result) == 19 * 3 * 2

result.to_csv(
    DEST / "rpS3_full_sensitivity_analysis.tsv",
    sep="\t",
    index=False
)

primary = result.loc[
    result["AA_identity"].eq(99)
    & result["NT_identity"].eq(97)
].copy()

assert len(primary) == 19

primary.to_csv(
    DEST / "rpS3_primary_results.tsv",
    sep="\t",
    index=False
)

columns = [
    "Sample",
    "Eligible_reads",
    "Ambiguous_OTU_pct",
    "MAG_linked_lower_bound_pct",
    "MAG_linked_upper_bound_pct",
    "MAG_linked_fractional_abundance_pct",
    "Observed_OTUs",
    "OTUs_ge10_fractional_reads",
    "Shannon_fractional",
    "Shannon_unique",
    "Shannon_MAG_linked"
]

print("\nPRIMARY ANALYSIS: AA99 / NT97\n")

print(
    primary[columns]
    .round(3)
    .to_string(index=False)
)

print("\nSENSITIVITY SUMMARY\n")

print(
    result.groupby(["AA_identity", "NT_identity"])[[
        "MAG_linked_fractional_abundance_pct",
        "Observed_OTUs",
        "Shannon_fractional"
    ]].agg(["min", "median", "max"])
    .round(3)
    .to_string()
)

print("\nAnalysis completed")
