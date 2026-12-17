import pandas as pd
import numpy as np
import re
from pathlib import Path

out = Path("/media/bioinf/C_12TB/26_biofilms/revision/singlem")
dest = out / "mag_comparison"

samples = ["EGGPM35", "EGGPM36", "PM29"]
key = ["sample", "gene", "sequence"]

tax = pd.read_csv(
    dest / "inputs/mag_taxonomy.tsv",
    sep="\t", index_col=0
)

ab = pd.read_csv(
    dest / "inputs/mag_abundance.tsv",
    sep="\t", index_col=0
)

uwma = set(
    tax.index[
        tax["Order"].eq("UWMA-0217")
    ]
)

bacterial_mags = tax.index[
    tax["Domain"].eq("Bacteria")
]

ab_bac = ab[bacterial_mags].copy()
ab_bac = ab_bac.div(ab_bac.sum(axis=1), axis=0)

raw = pd.read_csv(
    out / "analysis_qc/on_target_otu.tsv",
    sep="\t"
)

raw["sample"] = raw["sample"].str.replace(
    r"_1$", "", regex=True
)

raw = raw.loc[
    raw["sample"].isin(samples)
    & raw["taxonomy"].str.contains(
        r"d__Bacteria(?:;|$)", regex=True, na=False
    )
].copy()

assert not raw.duplicated(key).any()
assert raw["gene"].nunique() == 35

raw["Assigned_order"] = (
    raw["taxonomy"]
    .str.extract(r"(o__[^;]+)")[0]
    .fillna("Unresolved")
)

raw["marker_fraction"] = (
    raw["coverage"] /
    raw.groupby(["sample", "gene"])["coverage"]
       .transform("sum")
)

summary = []
marker_results = []

for mode in ["exact", "imperfect"]:

    matched = pd.read_csv(
        dest / "targeted_appraisal" /
        f"{mode}_binned.tsv",
        sep="\t"
    )

    matched["sample"] = matched["sample"].str.replace(
        r"_1$", "", regex=True
    )

    matched = matched.loc[
        matched["taxonomy"].str.contains(
            r"d__Bacteria(?:;|$)", regex=True, na=False
        )
    ].copy()

    # Extract all reported MAG identifiers.
    matched["MAGs"] = matched["found_in"].map(
        lambda x: set(re.findall(r"MAG\d+", str(x)))
    )

    assert matched["MAGs"].map(bool).all()

    observed_ids = set().union(*matched["MAGs"])
    assert observed_ids.issubset(set(tax.index))

    # Combine repeated entries without counting their
    # coverage multiple times.
    matches = matched.groupby(key)["MAGs"].agg(
        lambda x: set().union(*x)
    ).reset_index()

    df = raw.merge(matches, on=key, how="left")

    df["MAGs"] = df["MAGs"].map(
        lambda x: x if isinstance(x, set) else set()
    )

    df["Any_MAG"] = df["MAGs"].map(bool)

    df["MAG124_only"] = df["MAGs"].map(
        lambda x: x == {"MAG124"}
    )

    df["MAG124_possible"] = df["MAGs"].map(
        lambda x: "MAG124" in x
    )

    df["UWMA_only"] = df["MAGs"].map(
        lambda x: bool(x) and x.issubset(uwma)
    )

    df["UWMA_possible"] = df["MAGs"].map(
        lambda x: bool(x & uwma)
    )

    df["UWMA_taxonomy"] = (
        df["Assigned_order"].eq("o__UWMA-0217")
    )

    df["MAG124_other_order"] = (
        df["MAG124_only"]
        & ~df["UWMA_taxonomy"]
        & df["Assigned_order"].ne("Unresolved")
    )

    df["MAG124_unresolved"] = (
        df["MAG124_only"]
        & df["Assigned_order"].eq("Unresolved")
    )

    metrics = [
        "Any_MAG",
        "MAG124_only",
        "MAG124_possible",
        "UWMA_only",
        "UWMA_possible",
        "UWMA_taxonomy",
        "MAG124_other_order",
        "MAG124_unresolved"
    ]

    for metric in metrics:

        df[metric] = (
            df[metric].astype(float)
            * df["marker_fraction"]
        )

    marker = df.groupby(
        ["sample", "gene"]
    )[metrics].sum() * 100

    marker = marker.reset_index()

    marker["Mode"] = mode

    marker_results.append(marker)

    for sample, g in marker.groupby("sample"):

        vals = g[metrics].mean()
        linked = vals["Any_MAG"]

        summary.append({
            "Mode": mode,
            "Sample": sample,

            "Original_MAG124_pct":
                ab_bac.loc[sample, "MAG124"] * 100,

            "Original_UWMA_pct":
                ab_bac.loc[sample, sorted(uwma)].sum() * 100,

            "SingleM_UWMA_taxonomy_pct":
                vals["UWMA_taxonomy"],

            "MAG124_only_all_pct":
                vals["MAG124_only"],

            "MAG124_possible_all_pct":
                vals["MAG124_possible"],

            "UWMA_only_all_pct":
                vals["UWMA_only"],

            "UWMA_possible_all_pct":
                vals["UWMA_possible"],

            "MAG124_only_linked_pct":
                100 * vals["MAG124_only"] / linked,

            "MAG124_possible_linked_pct":
                100 * vals["MAG124_possible"] / linked,

            "UWMA_only_linked_pct":
                100 * vals["UWMA_only"] / linked,

            "UWMA_possible_linked_pct":
                100 * vals["UWMA_possible"] / linked,

            "MAG124_other_order_pct":
                vals["MAG124_other_order"],

            "MAG124_unresolved_pct":
                vals["MAG124_unresolved"],

            "Total_MAG_linked_pct":
                linked,

            "MAG124_median_marker_pct":
                g["MAG124_only"].median(),

            "MAG124_marker_Q25":
                g["MAG124_only"].quantile(0.25),

            "MAG124_marker_Q75":
                g["MAG124_only"].quantile(0.75)
        })

result = pd.DataFrame(summary)

result.to_csv(
    dest / "UWMA0217_abundance_diagnostic.tsv",
    sep="\t", index=False
)

pd.concat(marker_results).to_csv(
    dest / "UWMA0217_marker_abundance.tsv",
    sep="\t", index=False
)

for mode in ["exact", "imperfect"]:

    print("\n" + "=" * 70)
    print(mode.upper())

    print(
        result.loc[
            result["Mode"].eq(mode)
        ].set_index("Sample").T.round(2).to_string()
    )

print("\nAnalysis completed")
