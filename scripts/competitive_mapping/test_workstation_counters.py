#!/usr/bin/env python3
"""Regression test for the verbatim workstation competitive-mapping counters."""
import csv
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile

SOURCE = Path(__file__).resolve().parents[1] / "workstation_revision"

def sam_line(qname, flag, ref, mapq, cigar, nm=0):
    fields = [qname, str(flag), ref, "1" if ref != "*" else "0",
              str(mapq), cigar, "*", "0", "0", "*", "*"]
    if not flag & 4:
        fields.append(f"NM:i:{nm}")
    return "\t".join(fields) + "\n"

def main():
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        lookup = p / "lookup.tsv"
        lookup.write_text("Contig\tMAG\tMAG_contig\nexact\tMAG001\tMAG001_1\n")
        sam = "@HD\tVN:1.6\n" + "".join([
            sam_line("a", 0, "exact", 60, "100M"),
            sam_line("b", 0, "other", 0, "100M", 2),
            sam_line("c", 0, "exact", 0, "100M"),
            sam_line("d", 0, "other", 20, "100M"),
            sam_line("e", 0, "other", 60, "100M", 4),
            sam_line("f", 0, "exact", 60, "20M80S"),
            sam_line("g", 0, "exact", 20, "80M20S", 1),
            sam_line("h", 4, "*", 0, "*"),
            sam_line("a", 256, "other", 60, "100M"),
            sam_line("a", 2048, "other", 60, "100M"),
        ])
        prefix = "synthetic_all_assemblies"
        for script, folder in [("count_competitive_mapping.py", "old"),
                               ("count_competitive_mapping_v2.py", "new")]:
            subprocess.run([sys.executable, str(SOURCE / script),
                            "--sample", "synthetic", "--reference", "all_assemblies",
                            "--lookup", str(lookup), "--outdir", str(p / folder)],
                           input=sam, text=True, check=True, capture_output=True)
        old = p / "old" / f"{prefix}_summary.tsv"
        new = p / "new" / f"{prefix}_summary.tsv"
        assert old.read_bytes() == new.read_bytes()
        with new.open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        assert [(int(r["Identity"]), int(r["MAPQ"])) for r in rows] == [
            (97, 0), (97, 20), (99, 0), (99, 20)]
        for field, expected in {
            "Total_reads": [8] * 4,
            "Passing_reads": [5, 3, 3, 2],
            "Passing_aligned_bases": [480, 280, 300, 200],
            "MAG_linked_reads": [3, 2, 2, 1],
            "MAG_linked_aligned_bases": [280, 180, 200, 100],
        }.items():
            assert [int(r[field]) for r in rows] == expected, field
        with gzip.open(p / "new" / f"{prefix}_all_contig_counts.tsv.gz", "rt") as f:
            reader = csv.reader(f, delimiter="\t")
            next(reader)
            totals = [sum(int(x) for x in col) for col in zip(*[row[1:] for row in reader])]
        assert totals == [5, 480, 3, 280, 3, 300, 2, 200]
        print("PASS: original v1/v2 counter parity and all-contig mass conservation.")

if __name__ == "__main__":
    main()
