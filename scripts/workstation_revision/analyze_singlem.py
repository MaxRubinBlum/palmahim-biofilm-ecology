import pandas as pd
import numpy as np

from pathlib import Path

out = Path("/media/bioinf/C_12TB/26_biofilms/revision/singlem")
dest = out / "analysis"
dest.mkdir(exist_ok=True)

KEY = ["sample", "gene", "sequence"]
GROUP = ["sample", "domain", "gene"]

# --------------------------------------------------
# Load original raw-read marker tables
# --------------------------------------------------

files = sorted((out / "otu").glob("*_otu.tsv"))

assert len(files) == 19

raw = pd.concat(
    [pd.read_csv(f, sep="\t") for f in files],
    ignore_index=True
)

raw["sample"] = raw["sample"].str.replace(
    r"_1$", "", regex=True
)

raw["domain"] = raw["taxonomy"].str.extract(
    r"(d__[^;]+)"
)[0]

assert not raw.duplicated(KEY).any()
assert raw["coverage"].ge(0).all()

print("Total marker OTU observations:", len(raw))

print("\nMarker OTUs by domain:")
print(raw["domain"].value_counts(dropna=False))

# Analyse Bacteria and Archaea separately.
# Do not assign domain-unresolved OTUs arbitrarily.

raw = raw.loc[
    raw["domain"].isin(["d__Bacteria", "d__Archaea"])
].copy()

raw_index = pd.MultiIndex.from_frame(raw[KEY])

print("\nNumber of markers per domain:")
print(raw.groupby("domain")["gene"].nunique())

# --------------------------------------------------
# Taxonomic ranks
# --------------------------------------------------

ranks = {
    "phylum": "p",
    "class": "c",
    "order": "o",
    "family": "f",
    "genus": "g"
}

for rank, prefix in ranks.items():

    raw[rank] = raw["taxonomy"].str.extract(
        rf"({prefix}__[^;]+)"
    )[0].fillna("Unresolved")

# --------------------------------------------------
# Alpha diversity independently for each marker
# --------------------------------------------------

diversity = []

for min_hits in [1, 2, 5, 10]:

    sub = raw.loc[raw["num_hits"] >= min_hits]

    for (sample, domain, gene), g in sub.groupby(GROUP):

        x = g["coverage"].to_numpy(dtype=float)
        x = x[x > 0]

        if len(x) == 0:
            continue

        p = x / x.sum()
        h = -(p * np.log(p)).sum()

        diversity.append({
            "sample": sample,
            "domain": domain,
            "gene": gene,
            "minimum_hits": min_hits,
            "marker_reads": g["num_hits"].sum(),
            "richness": len(x),
            "Shannon": h,
            "Effective_Shannon": np.exp(h)
        })

div = pd.DataFrame(diversity)

div.to_csv(
    dest / "marker_alpha_diversity.tsv",
    sep="\t", index=False
)

div_summary = div.groupby(
    ["sample", "domain", "minimum_hits"]
).agg(
    N_markers=("gene", "nunique"),
    Median_Shannon=("Shannon", "median"),
    Mean_Shannon=("Shannon", "mean"),
    Median_richness=("richness", "median"),
    Median_effective_Shannon=("Effective_Shannon", "median"),
    Median_marker_reads=("marker_reads", "median")
).reset_index()

div_summary.to_csv(
    dest / "sample_alpha_diversity.tsv",
    sep="\t", index=False
)

# --------------------------------------------------
# Read appraisal matches
# --------------------------------------------------

def load_matches(file):

    df = pd.read_csv(
        file, sep="\t", comment="#"
    )

    df["sample"] = df["sample"].str.replace(
        r"_1$", "", regex=True
    )

    return pd.MultiIndex.from_frame(
        df[KEY].drop_duplicates()
    )

# --------------------------------------------------
# Recovery analysis
# --------------------------------------------------

for mode in ["exact", "imperfect"]:

    print(f"\nProcessing {mode} appraisal")

    source = out / "appraisal" / mode / "pooled"

    binned = load_matches(source / "binned.tsv")
    assembled = load_matches(source / "assembled.tsv")
    unbinned = load_matches(source / "unbinned.tsv")
    unaccounted = load_matches(source / "unaccounted.tsv")

    df = raw.copy()

    df["MAG_match"] = raw_index.isin(binned)
    df["Assembly_match"] = raw_index.isin(assembled)

    df["Reported_unbinned"] = raw_index.isin(unbinned)
    df["Reported_unaccounted"] = raw_index.isin(unaccounted)

    df["Recovery"] = np.select(
        [
            df["MAG_match"],
            df["Assembly_match"]
        ],
        [
            "MAG_linked",
            "Assembled_only"
        ],
        default="Unaccounted"
    )

    # Validate recovery category consistency

    print("MAG matches without assembly match:",
          (df["MAG_match"] & ~df["Assembly_match"]).sum())

    print("Discrepancies with exported unbinned table:",
          (df["Reported_unbinned"] !=
           df["Recovery"].eq("Assembled_only")).sum())

    print("Discrepancies with exported unaccounted table:",
          (df["Reported_unaccounted"] !=
           df["Recovery"].eq("Unaccounted")).sum())

    # Normalize coverage within each marker and domain

    total = df.groupby(GROUP)["coverage"].transform("sum")

    df["marker_fraction"] = np.divide(
        df["coverage"],
        total,
        out=np.zeros(len(df)),
        where=total > 0
    )

    df.to_csv(
        dest / f"OTU_recovery_{mode}.tsv.gz",
        sep="\t", index=False,
        compression="gzip"
    )

    # --------------------------------------------------
    # Recovery proportions for every marker
    # --------------------------------------------------

    marker = df.groupby(
        GROUP + ["Recovery"]
    )["marker_fraction"].sum().unstack(
        fill_value=0
    )

    marker = marker.reindex(
        columns=[
            "MAG_linked",
            "Assembled_only",
            "Unaccounted"
        ],
        fill_value=0
    )

    marker.to_csv(
        dest / f"marker_recovery_{mode}.tsv",
        sep="\t"
    )

    recovery = marker.groupby(
        ["sample", "domain"]
    ).mean() * 100

    recovery["N_markers"] = marker.groupby(
        ["sample", "domain"]
    ).size()

    recovery.to_csv(
        dest / f"sample_recovery_{mode}.tsv",
        sep="\t"
    )

    # --------------------------------------------------
    # Taxonomic recovery
    # --------------------------------------------------

    n_markers = df.groupby(
        ["sample", "domain"]
    )["gene"].nunique()

    for rank in ranks:

        # Retain higher-level taxonomy for unresolved ranks
        taxon = df["taxonomy"].str.extract(
            rf"^(.*?{ranks[rank]}__[^;]+)"
        )[0]

        df["lineage"] = taxon.fillna(
            df["taxonomy"] + "; Unresolved_" + rank
        )

        tax = df.groupby(
            ["sample", "domain", "lineage", "Recovery"]
        )["marker_fraction"].sum().unstack(
            fill_value=0
        )

        tax = tax.reindex(
            columns=[
                "MAG_linked",
                "Assembled_only",
                "Unaccounted"
            ],
            fill_value=0
        )

        tax = tax.reset_index()

        tax = tax.join(
            n_markers.rename("N_markers"),
            on=["sample", "domain"]
        )

        cols = [
            "MAG_linked",
            "Assembled_only",
            "Unaccounted"
        ]

        tax[cols] = tax[cols].div(
            tax["N_markers"], axis=0
        ) * 100

        tax["Community_pct"] = tax[cols].sum(axis=1)

        tax["MAG_recovery_within_lineage_pct"] = (
            100 * tax["MAG_linked"] /
            tax["Community_pct"]
        )

        tax.to_csv(
            dest / f"taxonomy_recovery_{rank}_{mode}.tsv",
            sep="\t", index=False
        )

    print("\nBacterial recovery (%):")
    print(recovery.xs("d__Bacteria", level="domain")
          .round(2).to_string())

# --------------------------------------------------
# Condensed SingleM taxonomic profiles
# --------------------------------------------------

profiles = pd.concat(
    [
        pd.read_csv(f, sep="\t")
        for f in sorted((out / "profiles").glob("*_profile.tsv"))
    ],
    ignore_index=True
)

profiles["sample"] = profiles["sample"].str.replace(
    r"_1$", "", regex=True
)

profiles["domain"] = profiles["taxonomy"].str.extract(
    r"(d__[^;]+)"
)[0].fillna("Unresolved")

domain = profiles.groupby(
    ["sample", "domain"]
)["coverage"].sum().unstack(fill_value=0)

domain_relative = domain.div(
    domain.sum(axis=1), axis=0
) * 100

domain_relative.to_csv(
    dest / "domain_relative_abundance.tsv",
    sep="\t"
)

profiles.to_csv(
    dest / "combined_condensed_profiles.tsv",
    sep="\t", index=False
)

print("\nDomain-level composition (%):")
print(domain_relative.round(2).to_string())

print("\nBacterial Shannon diversity (minimum 5 hits):")

print(div_summary.loc[
    (div_summary["domain"] == "d__Bacteria") &
    (div_summary["minimum_hits"] == 5)
].round(3).to_string(index=False))

print("\nAnalysis completed")

