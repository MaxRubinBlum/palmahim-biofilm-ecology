import pandas as pd
import numpy as np

from collections import defaultdict, Counter
from pathlib import Path
from statistics import median

out = Path(
    "/media/bioinf/C_12TB/26_biofilms/revision/rps3"
)

meta = pd.read_csv(
    out / "clusters/rpS3_OTU_metadata.tsv",
    sep="\t"
).set_index("OTU")

clusters = pd.read_csv(
    out / "clusters/rpS3_99_cluster.tsv",
    sep="\t",
    header=None,
    names=["OTU", "Gene"]
)

gene_to_otu = dict(
    zip(clusters["Gene"], clusters["OTU"])
)

linked = meta["Representation"].ne("No_MAG_link").to_dict()

# Read nucleotide marker lengths
lengths = {}
name = None

with open(out / "markers/rpS3_prokaryotes.fna") as f:

    for line in f:

        if line.startswith(">"):

            name = line[1:].split()[0]
            lengths[name] = 0

        else:

            lengths[name] += len(line.strip())

def shannon(abundance):

    x = np.array(list(abundance.values()), dtype=float)
    x = x[x > 0]

    if x.sum() == 0:
        return np.nan

    p = x / x.sum()

    return -(p * np.log(p)).sum()


for sample in ["PM29", "CrabPM21"]:

    eq = pd.concat([
        pd.read_csv(
            out / f"mapping/counts_eq/{sample}_R{mate}.eq.tsv",
            sep="\t"
        )
        for mate in [1, 2]
    ], ignore_index=True)

    print("\n" + "=" * 65)
    print(sample)

    for threshold in [0.97, 0.99]:

        sub = eq.loc[
            np.isclose(eq["Identity"], threshold)
        ]

        stats = Counter()

        unique = defaultdict(float)
        fractional = defaultdict(float)

        for row in sub.itertuples(index=False):

            genes = row.Genes.split(";")
            n = row.Reads

            # Group equally good nucleotide targets by OTU
            targets = defaultdict(list)

            for gene in genes:

                targets[gene_to_otu[gene]].append(
                    lengths[gene]
                )

            otus = list(targets)
            n_otus = len(otus)

            stats["Total_eligible"] += n

            categories = {
                linked[otu] for otu in otus
            }

            if categories == {True}:

                stats["Definitely_MAG_linked"] += n

            elif categories == {False}:

                stats["Definitely_unrepresented"] += n

            else:

                stats["Ambiguous_MAG_representation"] += n

            if n_otus == 1:

                stats["Unique_OTU"] += n

            else:

                stats["Ambiguous_OTU"] += n

            for otu in otus:

                effective_length = max(
                    median(set(targets[otu]))
                    - row.Read_length + 1,
                    1
                )

                weight = n / effective_length

                # Equal fractional allocation at OTU level
                fractional[otu] += weight / n_otus

                if n_otus == 1:

                    unique[otu] += weight

        print(f"\nIdentity: {threshold}")

        total = stats["Total_eligible"]

        for key, value in stats.items():

            print(
                f"{key:32s}",
                f"{value:8d}",
                f"{100 * value / total:7.2f}%"
            )

        print("\nMAG-linked read fraction bounds:")

        lower = stats["Definitely_MAG_linked"] / total

        upper = (
            stats["Definitely_MAG_linked"]
            + stats["Ambiguous_MAG_representation"]
        ) / total

        print(
            f"{100 * lower:.2f}% – {100 * upper:.2f}%"
        )

        for method, abundance in [
            ("Unique only", unique),
            ("Fractional", fractional)
        ]:

            h = shannon(abundance)

            represented = sum(
                value
                for otu, value in abundance.items()
                if linked[otu]
            )

            represented_pct = (
                100 * represented / sum(abundance.values())
            )

            print(f"\n{method}")

            print("Shannon H:", round(h, 3))

            print(
                "MAG-linked abundance (%):",
                round(represented_pct, 2)
            )
