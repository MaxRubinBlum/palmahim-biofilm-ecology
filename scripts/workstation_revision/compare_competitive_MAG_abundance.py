#!/usr/bin/env python3

import pandas as pd
import numpy as np
from pathlib import Path

BASE = Path("/media/bioinf/C_12TB/26_biofilms/revision")
OUT = BASE / "competitive_mapping"
DEST = OUT / "combined_results"

lengths = pd.read_csv(
    OUT / "reference/MAG_lengths.tsv",
    sep="\t"
).set_index("MAG").Length

assert len(lengths) == 565
assert lengths.gt(0).all()

samples = pd.read_csv(
    DEST / "primary_recruitment.tsv",
    sep="\t"
).Sample.tolist()

rows = []
diagnostics = []

for identity in [97, 99]:
    for mq in [0, 20]:

        suffix = f"ID{identity}_MQ{mq}"
        col = f"Bases_{suffix}"

        matrices = {
            "MAG_only": {},
            "Competitive_exact": {}
        }

        for sample in samples:

            for method, folder, reference in [
                (
                    "MAG_only",
                    "counts",
                    "MAG_catalogue"
                ),
                (
                    "Competitive_exact",
                    "counts_v2",
                    "all_assemblies"
                )
            ]:

                df = pd.read_csv(
                    OUT / folder /
                    f"{sample}_{reference}_MAG_counts.tsv",
                    sep="\t"
                )

                assert df.MAG.is_unique

                assert set(df.MAG).issubset(lengths.index)

                bases = (
                    df.set_index("MAG")[col]
                    .reindex(lengths.index, fill_value=0)
                )

                depth = bases / lengths

                assert depth.sum() > 0

                relative = 100 * depth / depth.sum()

                matrices[method][sample] = relative

                for mag in lengths.index:

                    rows.append({
                        "Sample": sample,
                        "MAG": mag,
                        "Identity": identity,
                        "MAPQ": mq,
                        "Method": method,
                        "Aligned_bases": bases.loc[mag],
                        "Mean_depth_proxy": depth.loc[mag],
                        "Relative_abundance_pct":
                            relative.loc[mag]
                    })

            a = matrices["MAG_only"][sample]
            b = matrices["Competitive_exact"][sample]

            bc = (a-b).abs().sum() / (a+b).sum()

            diagnostics.append({
                "Sample": sample,
                "Identity": identity,
                "MAPQ": mq,
                "Bray_Curtis": bc,
                "Spearman": a.rank(method="average").corr(b.rank(method="average")),
                "MAG124_MAG_only_pct": a.loc["MAG124"],
                "MAG124_competitive_pct": b.loc["MAG124"],
                "Top_MAG_only": a.idxmax(),
                "Top_competitive_MAG": b.idxmax()
            })

        for method, matrix in matrices.items():

            df = pd.DataFrame(matrix)

            assert np.allclose(df.sum(axis=0), 100)

            df.to_csv(
                DEST / f"{method}_abundance_{suffix}.tsv",
                sep="\t"
            )

pd.DataFrame(rows).to_csv(
    DEST / "MAG_abundance_long.tsv.gz",
    sep="\t", index=False
)

diagnostics = pd.DataFrame(diagnostics)

diagnostics.to_csv(
    DEST / "MAG_abundance_comparison.tsv",
    sep="\t", index=False
)

primary = diagnostics.loc[
    diagnostics.Identity.eq(97) &
    diagnostics.MAPQ.eq(0)
]

print("\nPRIMARY MAG ABUNDANCE COMPARISON\n")

print(primary.round(3).to_string(index=False))

print("\nMEDIAN BRAY-CURTIS DISSIMILARITY\n")

print(
    diagnostics.groupby(["Identity", "MAPQ"])
    .Bray_Curtis.median()
)

print("\nAll checks passed.")
