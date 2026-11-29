#!/usr/bin/env python3

import sys
import re
import csv
import json
import statistics
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

cluster_file = Path(sys.argv[1])
output_prefix = sys.argv[2]

thresholds = [0.97, 0.99]

# Gene-to-OTU assignments
gene_to_otu = {}

with open(cluster_file) as f:
    for line in f:
        otu, gene = line.rstrip("\n").split("\t")
        assert gene not in gene_to_otu
        gene_to_otu[gene] = otu

otus = sorted(set(gene_to_otu.values()))

counts = {t: Counter() for t in thresholds}
normalized = {t: defaultdict(float) for t in thresholds}
stats = {t: Counter() for t in thresholds}

reference_lengths = {}

equivalence = {t: Counter() for t in thresholds}


cigar_pattern = re.compile(r"(\d+)([MIDNSHP=X])")


def records():
    for line in sys.stdin:

        if line.startswith("@SQ"):
            fields = dict(
                x.split(":", 1)
                for x in line.rstrip().split("\t")[1:]
            )
            reference_lengths[fields["SN"]] = int(fields["LN"])
            continue

        if line.startswith("@"):
            continue

        yield line.rstrip("\n").split("\t")


# Each group represents alignments of one sequencing read.
for read_name, group in groupby(records(), key=lambda x: x[0]):

    candidates = []

    for fields in group:

        flag = int(fields[1])
        gene = fields[2]

        # Exclude unmapped and supplementary alignments.
        # Retain secondary alignments for ambiguity assessment.
        if flag & 4 or flag & 2048:
            continue

        if gene not in gene_to_otu:
            raise ValueError(f"Unknown reference: {gene}")

        cigar = [
            (int(n), op)
            for n, op in cigar_pattern.findall(fields[5])
        ]

        if any(op in "SHN" for n, op in cigar):
            continue

        query_length = sum(
            n for n, op in cigar if op in "MI=X"
        )

        alignment_length = sum(
            n for n, op in cigar if op in "MID=X"
        )

        if query_length < 75 or alignment_length == 0:
            continue

        nm = next(
            (
                int(x.split(":")[-1])
                for x in fields[11:]
                if x.startswith("NM:i:")
            ),
            None
        )

        if nm is None:
            raise ValueError("Missing NM tag")

        identity = 1 - nm / alignment_length

        candidates.append(
            (gene, nm, identity, query_length)
        )

    for threshold in thresholds:

        stats[threshold]["Reads_with_reported_alignment"] += 1

        eligible = [
            x for x in candidates
            if x[2] >= threshold
        ]

        if not eligible:
            stats[threshold]["Failed_filters"] += 1
            continue

        # Retain alignments with the smallest edit distance.
        best_nm = min(x[1] for x in eligible)

        best = [
            x for x in eligible if x[1] == best_nm
        ]

        best_otus = {
            gene_to_otu[x[0]] for x in best
        }

        # Retain all equally good nucleotide targets
        # before excluding cross-OTU ambiguous reads.
        key = (
            best[0][3],
            tuple(sorted({x[0] for x in best}))
        )

        equivalence[threshold][key] += 1

        if len(best_otus) != 1:

            stats[threshold]["Ambiguous_between_OTUs"] += 1
            continue

        otu = next(iter(best_otus))

        counts[threshold][otu] += 1

        stats[threshold]["Assigned_reads"] += 1

        if len({x[0] for x in best}) > 1:
            stats[threshold]["Ambiguous_within_OTU"] += 1

        # Effective length for end-to-end read recruitment.
        # Use the median length of equally good target variants.
        lengths = {
            reference_lengths[x[0]] for x in best
        }

        target_length = statistics.median(lengths)
        read_length = best[0][3]

        effective_length = max(
            target_length - read_length + 1, 1
        )

        normalized[threshold][otu] += (
            1.0 / effective_length
        )


# Write abundance tables, including zero-abundance OTUs.
with open(output_prefix + ".tsv", "w") as f:

    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "OTU",
        "Reads_97",
        "Normalized_97",
        "Reads_99",
        "Normalized_99"
    ])

    for otu in otus:

        writer.writerow([
            otu,
            counts[0.97][otu],
            normalized[0.97][otu],
            counts[0.99][otu],
            normalized[0.99][otu]
        ])


# Save equivalence classes
with open(output_prefix + ".eq.tsv", "w") as f:

    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "Identity",
        "Read_length",
        "Genes",
        "Reads"
    ])

    for threshold in thresholds:

        for (read_length, genes), count in sorted(
            equivalence[threshold].items()
        ):

            writer.writerow([
                threshold,
                read_length,
                ";".join(genes),
                count
            ])


with open(output_prefix + ".json", "w") as f:

    json.dump(
        {
            str(t): dict(stats[t])
            for t in thresholds
        },
        f,
        indent=2
    )

for threshold in thresholds:

    print(
        threshold,
        dict(stats[threshold]),
        file=sys.stderr
    )
