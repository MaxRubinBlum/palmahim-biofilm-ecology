#!/usr/bin/env python3

import argparse
import csv
import gzip
import re
import sys

from pathlib import Path
from collections import defaultdict, Counter

parser = argparse.ArgumentParser()
parser.add_argument("--sample", required=True)
parser.add_argument("--reference", required=True)
parser.add_argument("--lookup", required=True)
parser.add_argument("--outdir", required=True)
args = parser.parse_args()

out = Path(args.outdir)
out.mkdir(parents=True, exist_ok=True)

lookup = {}

with open(args.lookup) as f:
    for row in csv.DictReader(f, delimiter="\t"):

        key = row["Contig"]
        value = (row["MAG"], row["MAG_contig"])

        if key in lookup:
            assert lookup[key] == value

        lookup[key] = value

conditions = [(97, 0), (97, 20), (99, 0), (99, 20)]

pattern = re.compile(r"(\d+)([MIDNSHP=X])")

stats = Counter()

summary = [[0, 0, 0, 0] for _ in conditions]

mag_counts = defaultdict(lambda: [0] * 8)
all_contig_counts = defaultdict(lambda: [0] * 8)
contig_counts = defaultdict(lambda: [0] * 8)

for line in sys.stdin:

    if line.startswith("@"):
        continue

    fields = line.rstrip("\n").split("\t")
    flag = int(fields[1])

    if flag & 256:
        stats["Secondary"] += 1
        continue

    if flag & 2048:
        stats["Supplementary"] += 1
        continue

    stats["Total_reads"] += 1

    if flag & 4:
        stats["Unmapped"] += 1
        continue

    stats["Mapped"] += 1

    reference = fields[2]
    mapq = int(fields[4])
    cigar = fields[5]

    if cigar == "*":
        raise RuntimeError("Mapped read without CIGAR")

    ops = defaultdict(int)

    for length, operation in pattern.findall(cigar):
        ops[operation] += int(length)

    aligned_query = (
        ops["M"] + ops["I"] +
        ops["="] + ops["X"]
    )

    query_length = (
        aligned_query + ops["S"] + ops["H"]
    )

    if query_length == 0:
        continue

    if aligned_query / query_length < 0.80:
        continue

    alignment_length = (
        ops["M"] + ops["I"] + ops["D"] +
        ops["="] + ops["X"]
    )

    if alignment_length == 0:
        continue

    nm = next(
        (int(tag[5:]) for tag in fields[11:]
         if tag.startswith("NM:i:")),
        None
    )

    if nm is None:
        raise RuntimeError("Missing NM tag")

    identity = 100 * (1 - nm / alignment_length)

    aligned_bases = ops["M"] + ops["="] + ops["X"]

    mag_info = lookup.get(reference)

    for i, (min_identity, min_mapq) in enumerate(conditions):

        if identity < min_identity or mapq < min_mapq:
            continue

        summary[i][0] += 1
        summary[i][1] += aligned_bases

        all_contig_counts[reference][2*i] += 1
        all_contig_counts[reference][2*i+1] += aligned_bases

        if mag_info is None:
            continue

        mag, mag_contig = mag_info

        summary[i][2] += 1
        summary[i][3] += aligned_bases

        mag_counts[mag][2*i] += 1
        mag_counts[mag][2*i+1] += aligned_bases

        key = (reference, mag, mag_contig)

        contig_counts[key][2*i] += 1
        contig_counts[key][2*i+1] += aligned_bases

total = stats["Total_reads"]

assert total > 0
assert total == stats["Mapped"] + stats["Unmapped"]

prefix = f"{args.sample}_{args.reference}"

with open(out / f"{prefix}_summary.tsv", "w") as f:

    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "Sample",
        "Reference",
        "Identity",
        "MAPQ",
        "Total_reads",
        "Unmapped_reads",
        "Mapped_before_filtering",
        "Passing_reads",
        "Passing_aligned_bases",
        "MAG_linked_reads",
        "MAG_linked_aligned_bases",
        "Other_assembled_reads",
        "Other_assembled_aligned_bases",
        "Passing_reads_pct",
        "MAG_linked_input_reads_pct",
        "MAG_linked_passing_reads_pct"
    ])

    for (identity, mapq), values in zip(conditions, summary):

        reads, bases, mag_reads, mag_bases = values

        assert mag_reads <= reads <= total

        if args.reference == "MAG_catalogue":
            assert reads == mag_reads

        writer.writerow([
            args.sample,
            args.reference,
            identity,
            mapq,
            total,
            stats["Unmapped"],
            stats["Mapped"],
            reads,
            bases,
            mag_reads,
            mag_bases,
            reads - mag_reads,
            bases - mag_bases,
            100 * reads / total,
            100 * mag_reads / total,
            100 * mag_reads / reads if reads else 0
        ])

columns = []

for identity, mapq in conditions:
    columns.extend([
        f"Reads_ID{identity}_MQ{mapq}",
        f"Bases_ID{identity}_MQ{mapq}"
    ])

with open(out / f"{prefix}_MAG_counts.tsv", "w") as f:

    writer = csv.writer(f, delimiter="\t")
    writer.writerow(["MAG"] + columns)

    for mag, values in sorted(mag_counts.items()):
        writer.writerow([mag] + values)

with open(out / f"{prefix}_contig_counts.tsv", "w") as f:

    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "Reference_contig",
        "MAG",
        "MAG_contig"
    ] + columns)

    for key, values in sorted(contig_counts.items()):
        writer.writerow(list(key) + values)

for i in range(len(conditions)):
    assert sum(
        v[2*i] for v in all_contig_counts.values()
    ) == summary[i][0]

    assert sum(
        v[2*i+1] for v in all_contig_counts.values()
    ) == summary[i][1]

with gzip.open(
    out / f"{prefix}_all_contig_counts.tsv.gz",
    "wt"
) as f:

    writer = csv.writer(f, delimiter="\t")

    writer.writerow(["Contig"] + columns)

    for contig, values in sorted(all_contig_counts.items()):
        writer.writerow([contig] + values)

print("Reference contigs with passing reads:",
      len(all_contig_counts))

print("Sample:", args.sample)
print("Reference:", args.reference)
print("Statistics:", dict(stats))

for condition, values in zip(conditions, summary):

    print(
        "Identity/MAPQ:", condition,
        "Passing reads:", values[0],
        "MAG-linked reads:", values[2],
        "MAG recruitment (%):",
        round(100 * values[2] / total, 3)
    )

print("Counting completed")
