import pandas as pd
import numpy as np
from pathlib import Path
from itertools import combinations

out = Path("/media/bioinf/C_12TB/26_biofilms/revision/singlem")
dest = out / "mag_comparison"
inputs = dest / "inputs"

# Original manuscript MAG abundance and taxonomy
abundance = pd.read_csv(
    inputs / "mag_abundance.tsv",
    sep="\t", index_col=0
)

taxonomy = pd.read_csv(
    inputs / "mag_taxonomy.tsv",
    sep="\t", index_col=0
)

assert abundance.shape == (19, 565)
assert set(abundance.columns) == set(taxonomy.index)
assert np.allclose(abundance.sum(axis=1), 1)

# Restrict to Bacteria for comparison with SingleM
taxonomy = taxonomy.loc[
    taxonomy["Domain"].eq("Bacteria")
].copy()

abundance = abundance[taxonomy.index]

abundance = abundance.div(
    abundance.sum(axis=1), axis=0
)

assert len(taxonomy) == 559

ranks = [
    ("phylum", "p", "phylum"),
    ("class", "c", "class"),
    ("order", "o", "Order"),
    ("family", "f", "family"),
    ("genus", "g", "genus")
]

def mag_label(row, rank):
    # Retain nearest resolved ancestor for missing ranks.
    for name, prefix, column in reversed(ranks):
        if name not in rank:
            continue
        value = row[column]
        if pd.notna(value) and str(value).strip():
            label = f"{prefix}__{value}"
            if name != rank[-1]:
                return "Unresolved@" + label
            return label
    return "Unresolved@d__Bacteria"

def singlem_label(lineage, prefix):
    parts = [
        x.strip() for x in lineage.split(";")
    ]

    target = [
        x for x in parts
        if x.startswith(prefix + "__")
        and len(x) > 3
    ]

    if target:
        return target[0]

    resolved = [
        x for x in parts
        if "__" in x and len(x) > 3
    ]

    if resolved:
        return "Unresolved@" + resolved[-1]

    return "Unresolved@d__Bacteria"

def normalize(matrix):
    assert (matrix.sum(axis=1) > 0).all()
    return matrix.div(matrix.sum(axis=1), axis=0)

def bray(x, y):
    return np.abs(x-y).sum() / (x+y).sum()

results = []
unmatched = []

for target in ["phylum", "order", "genus"]:

    print("\n" + "=" * 60)
    print(target.upper())

    rank_names = [x[0] for x in ranks]
    allowed = rank_names[:rank_names.index(target)+1]

    prefix = next(
        x[1] for x in ranks if x[0] == target
    )

    # Original MAG profile
    labels = taxonomy.apply(
        lambda row: mag_label(row, allowed),
        axis=1
    )

    mag = abundance.T.groupby(labels).sum().T

    # SingleM marker-averaged profile
    df = pd.read_csv(
        out / "analysis_filtered" /
        f"taxonomy_recovery_{target}_imperfect.tsv",
        sep="\t"
    )

    df = df.loc[
        df["domain"].eq("d__Bacteria")
    ].copy()

    df["Taxon"] = df["lineage"].map(
        lambda x: singlem_label(x, prefix)
    )

    all_singlem = df.pivot_table(
        index="sample",
        columns="Taxon",
        values="Community_pct",
        aggfunc="sum",
        fill_value=0
    )

    linked = df.pivot_table(
        index="sample",
        columns="Taxon",
        values="MAG_linked",
        aggfunc="sum",
        fill_value=0
    )

    assert set(mag.index) == set(all_singlem.index)
    assert set(mag.index) == set(linked.index)
    assert np.allclose(
        all_singlem.sum(axis=1), 100
    )

    # Normalize independently within each profile
    profiles = {
        "SingleM_all": normalize(all_singlem),
        "SingleM_MAG_linked": normalize(linked),
        "Original_MAGs": normalize(mag)
    }

    taxa = sorted(set().union(
        *(set(x.columns) for x in profiles.values())
    ))

    samples = sorted(mag.index)

    for name, mat in profiles.items():

        mat = mat.reindex(
            index=samples,
            columns=taxa,
            fill_value=0
        )

        profiles[name] = mat

        mat.to_csv(
            dest / f"{target}_{name}.tsv",
            sep="\t"
        )

    # Compare profiles for each sample
    for sample in samples:

        for a, b in combinations(profiles, 2):

            x = profiles[a].loc[sample]
            y = profiles[b].loc[sample]

            results.append({
                "Rank": target,
                "Sample": sample,
                "Profile_A": a,
                "Profile_B": b,
                "Bray_Curtis": bray(x, y)
            })

    # Diagnose taxonomic name differences.
    # These may reflect biological differences, taxonomic
    # resolution, or changes between GTDB releases.
    sm_names = set(all_singlem.columns)
    mag_names = set(mag.columns)

    for name, matrix, other_names in [
        ("SingleM_all", profiles["SingleM_all"], mag_names),
        ("Original_MAGs", profiles["Original_MAGs"], sm_names)
    ]:

        for taxon in matrix.columns:

            if taxon in other_names:
                continue

            if matrix[taxon].sum() == 0:
                continue

            unmatched.append({
                "Rank": target,
                "Profile": name,
                "Taxon": taxon,
                "Mean_abundance_pct":
                    100 * matrix[taxon].mean(),
                "Maximum_abundance_pct":
                    100 * matrix[taxon].max()
            })

    print("Original MAG taxa:", len(mag_names))
    print("SingleM taxa:", len(sm_names))
    print("Shared taxonomic labels:",
          len(sm_names & mag_names))

result = pd.DataFrame(results)

result.to_csv(
    dest / "profile_dissimilarity.tsv",
    sep="\t", index=False
)

unmatched = pd.DataFrame(unmatched)

unmatched.to_csv(
    dest / "unmatched_taxonomic_labels.tsv",
    sep="\t", index=False
)

print("\nPROFILE DISSIMILARITY SUMMARY")

print(
    result.groupby([
        "Rank", "Profile_A", "Profile_B"
    ])["Bray_Curtis"].agg([
        "median", "mean", "min", "max"
    ]).round(3).to_string()
)

print("\nMOST ABUNDANT UNMATCHED LABELS")

for rank in ["phylum", "order", "genus"]:

    print("\n", rank)

    print(
        unmatched.loc[
            unmatched["Rank"].eq(rank)
        ].nlargest(
            10, "Mean_abundance_pct"
        ).round(3).to_string(index=False)
    )

print("\nAnalysis completed")
