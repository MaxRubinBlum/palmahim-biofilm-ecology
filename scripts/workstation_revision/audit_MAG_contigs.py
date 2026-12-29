import hashlib
import csv
import gzip
from pathlib import Path
from collections import defaultdict, Counter

base = Path("/media/bioinf/C_12TB/26_biofilms")

asm = base / "atlas/Assembly/fasta"
mag = base / "atlas/genomes/genomes"

dest = base / "revision/contig_mapping"
dest.mkdir(exist_ok=True)

complement = str.maketrans("ACGT", "TGCA")

def fasta(path):
    name = None
    seq = []

    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq).upper()

                name = line[1:].split()[0]
                seq = []

            else:
                seq.append(line.strip())

        if name is not None:
            yield name, "".join(seq).upper()

def digest(seq):
    forward = hashlib.sha256(seq.encode()).digest()

    reverse = hashlib.sha256(
        seq.translate(complement)[::-1].encode()
    ).digest()

    return min(forward, reverse)

# Index exact final MAG sequences.

index = defaultdict(list)
mag_contigs = {}
mag_lengths = {}

files = sorted(mag.glob("MAG*.fasta"))

assert len(files) == 565

for file in files:

    genome = file.stem

    for contig, seq in fasta(file):

        key = (genome, contig)

        index[digest(seq)].append(key)

        mag_contigs[key] = 0
        mag_lengths[key] = len(seq)

print("MAGs:", len(files), flush=True)
print("MAG contigs:", len(mag_contigs), flush=True)
print("Distinct sequence hashes:", len(index), flush=True)

# Search original assemblies.

matched_assembly = set()

with gzip.open(
    dest / "exact_MAG_assembly_matches.tsv.gz",
    "wt"
) as f:

    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "MAG",
        "MAG_contig",
        "Assembly",
        "Assembly_contig",
        "Length",
        "Number_of_MAG_sequence_matches"
    ])

    for file in sorted(asm.glob("*.fasta")):

        n = 0
        matched = 0

        for contig, seq in fasta(file):

            n += 1

            hits = index.get(digest(seq))

            if not hits:
                continue

            matched += 1
            matched_assembly.add(contig)

            for key in hits:

                mag_contigs[key] += 1

                writer.writerow([
                    key[0],
                    key[1],
                    file.stem,
                    contig,
                    len(seq),
                    len(hits)
                ])

        print(
            file.stem,
            "contigs:", n,
            "matched:", matched,
            flush=True
        )

# Summarize exact recovery by MAG.

summary = defaultdict(Counter)

for key, n in mag_contigs.items():

    genome, contig = key

    s = summary[genome]

    s["Total_contigs"] += 1
    s["Total_bases"] += mag_lengths[key]

    if n > 0:
        s["Matched_contigs"] += 1
        s["Matched_bases"] += mag_lengths[key]

    if n > 1:
        s["Multiple_assembly_matches"] += 1

with open(
    dest / "exact_MAG_match_summary.tsv",
    "w"
) as f:

    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "MAG",
        "Total_contigs",
        "Matched_contigs",
        "Total_bases",
        "Matched_bases",
        "Multiple_assembly_matches",
        "Matched_bases_pct"
    ])

    for genome, s in sorted(summary.items()):

        writer.writerow([
            genome,
            s["Total_contigs"],
            s["Matched_contigs"],
            s["Total_bases"],
            s["Matched_bases"],
            s["Multiple_assembly_matches"],
            100 * s["Matched_bases"] / s["Total_bases"]
        ])

print("\nFINAL SUMMARY")

print("Total MAG contigs:", len(mag_contigs))

print(
    "MAG contigs with exact assembly matches:",
    sum(n > 0 for n in mag_contigs.values())
)

print(
    "MAG contigs matching multiple assembly contigs:",
    sum(n > 1 for n in mag_contigs.values())
)

print(
    "MAG contigs without exact assembly matches:",
    sum(n == 0 for n in mag_contigs.values())
)

print(
    "Distinct matching assembly contig identifiers:",
    len(matched_assembly)
)

print(
    "Matched MAG sequence (%):",
    100 * sum(
        mag_lengths[k]
        for k, n in mag_contigs.items()
        if n > 0
    ) / sum(mag_lengths.values())
)

print("\nMAG124:", dict(summary["MAG124"]))
