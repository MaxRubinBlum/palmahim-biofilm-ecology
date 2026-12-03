import pandas as pd
import numpy as np
from pathlib import Path

out = Path("/media/bioinf/C_12TB/26_biofilms/revision/singlem")
dest = out / "beta_diversity"
dest.mkdir(exist_ok=True)

df = pd.read_csv(
    out / "analysis_qc/on_target_otu.tsv",
    sep="\t"
)

df["sample"] = df["sample"].str.replace(
    r"_1$", "", regex=True
)

df = df.loc[
    df["taxonomy"].str.contains(
        r"d__Bacteria(?:;|$)", regex=True, na=False
    )
].copy()

samples = sorted(df["sample"].unique())
markers = sorted(df["gene"].unique())

assert len(samples) == 19
assert len(markers) == 35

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

metadata = pd.DataFrame({
    "Sample": samples,
    "Substrate": [substrate(x) for x in samples]
})

metadata.to_csv(
    dest / "sample_metadata.tsv",
    sep="\t", index=False
)

# Test sensitivity to rare marker variants.
for min_hits in [1, 2, 5]:

    distances = []

    for marker in markers:

        sub = df.loc[
            (df["gene"] == marker)
            & (df["num_hits"] >= min_hits)
        ]

        mat = sub.pivot_table(
            index="sample",
            columns="sequence",
            values="coverage",
            aggfunc="sum",
            fill_value=0
        ).reindex(samples, fill_value=0)

        x = mat.to_numpy(dtype=float)

        assert (x.sum(axis=1) > 0).all()

        # Normalize each sample within this marker.
        x /= x.sum(axis=1, keepdims=True)

        # Bray-Curtis on normalized abundance:
        # 0.5 * sum of absolute differences.
        d = np.zeros((len(samples), len(samples)))

        for i in range(len(samples)):
            d[i] = 0.5 * np.abs(x - x[i]).sum(axis=1)

        distances.append(d)

    stack = np.stack(distances)

    mean_d = stack.mean(axis=0)
    median_d = np.median(stack, axis=0)

    assert np.allclose(mean_d, mean_d.T)
    assert np.allclose(np.diag(mean_d), 0)

    pd.DataFrame(
        mean_d, index=samples, columns=samples
    ).to_csv(
        dest / f"bray_mean_min{min_hits}.tsv",
        sep="\t"
    )

    pd.DataFrame(
        median_d, index=samples, columns=samples
    ).to_csv(
        dest / f"bray_median_min{min_hits}.tsv",
        sep="\t"
    )

    np.save(
        dest / f"marker_distances_min{min_hits}.npy",
        stack
    )

    print(
        f"Minimum hits: {min_hits}; "
        f"markers: {len(distances)}; "
        f"mean pairwise Bray-Curtis: "
        f"{mean_d[np.triu_indices(len(samples), 1)].mean():.4f}"
    )

print("Beta diversity matrices completed")
