#!/usr/bin/env python3

import csv
import re
import hashlib
from pathlib import Path

MET = Path("/home/bioinf/bin/metabolic/METABOLIC")

OUT = Path(
    "/media/bioinf/C_12TB/26_biofilms/"
    "revision/assembly_functions"
)

TEMPLATE = MET / "METABOLIC_template_and_database"

# Gene symbols used in the METABOLIC annotation table.
symbols = re.compile(
    r"\b(?:"
    r"pmo[ABC]+|pxm[ABC]+|amo[ABC]+|"
    r"mmo[XYZBCD]+|"
    r"mxa[FIJ]+|xox[FGJ]+|"
    r"mcr[ABG]+|"
    r"sox[ABCDXYZ]+|"
    r"dsr[ABCDEFHLMKJOPN]+|"
    r"apr[AB]+|sat|sqr|fcc[AB]+|"
    r"rbc[LS]+|cbb[LSMP]+|prk|"
    r"acl[AB]+|ccs[AB]+|ccl|"
    r"hps|phi|fae|mtd[AB]?|mch|fhc[ABCD]+"
    r")\b",
    re.I
)

# Descriptive names, including homologues requiring
# subsequent classification.
descriptions = re.compile(
    r"methane monooxygenase|"
    r"ammonia monooxygenase|"
    r"particulate methane|"
    r"soluble methane|"
    r"copper.containing membrane monooxygenase|"
    r"methanol dehydrogenase|"
    r"methyl.coenzyme M reductase|"
    r"dissimilatory sulfite reductase|"
    r"sulfite reductase|"
    r"adenylylsulfate reductase|"
    r"adenosine.5.phosphosulfate reductase|"
    r"sulfate adenylyltransferase|"
    r"ATP sulfurylase|"
    r"sulfide.quinone|"
    r"sulfide dehydrogenase|"
    r"flavocytochrome c sulfide|"
    r"thiosulfate oxidation|"
    r"thiosulfate oxidizing|"
    r"sulfosulfanyl|"
    r"thiohydrolase Sox|"
    r"Rubisco|"
    r"ribulose.bisphosphate carboxylase|"
    r"ribulose.1,5.bisphosphate carboxylase|"
    r"phosphoribulokinase|"
    r"ATP.citrate lyase|"
    r"citryl.CoA|"
    r"hexulose.6.phosphate|"
    r"formaldehyde.activating enzyme",
    re.I
)

# Include these methane-metabolism KOs explicitly,
# where present in the installed database.
explicit_kos = {
    "K10944", "K10945", "K10946",
    "K16157", "K16158", "K16159",
    "K16160", "K16161", "K16162",
    "K14028", "K14029", "K23995",
    "K01601", "K00855", "K17224"
}

with open(MET / "kofam_database/ko_list") as f:
    kofam = {
        r["knum"]: r
        for r in csv.DictReader(f, delimiter="\t")
    }

models = {}
skipped = []

def add_model(path, threshold, score_type, source, annotation):

    if not path.is_file():
        skipped.append((str(path), "Missing HMM", annotation))
        return

    try:
        threshold = float(threshold)
    except (ValueError, TypeError):
        skipped.append((str(path), "No curated threshold", annotation))
        return

    if score_type not in {"full", "domain"}:
        raise ValueError((path, score_type))

    key = str(path)

    if key in models:
        old = models[key]

        assert old["Threshold"] == threshold, key
        assert old["Score_type"] == score_type, key

        old["Annotation"] += "; " + annotation
        return

    raw = path.read_bytes()

    names = re.findall(
        rb"^NAME\s+(\S+)",
        raw,
        flags=re.M
    )

    assert len(names) == 1, path

    models[key] = {
        "Model": path.stem,
        "HMM_name": names[0].decode(),
        "Source": source,
        "Threshold": threshold,
        "Score_type": score_type,
        "Annotation": annotation,
        "Path": str(path),
        "SHA256": hashlib.sha256(raw).hexdigest()
    }

def add_kofam(ko, annotation=""):

    if ko not in kofam:
        skipped.append((ko, "KO not installed", annotation))
        return

    r = kofam[ko]

    add_model(
        MET / "kofam_database/profiles" / f"{ko}.hmm",
        r["threshold"],
        r["score_type"],
        "KOfam",
        r["definition"] + "; " + annotation
    )

# Select relevant models from METABOLIC's annotation table.
with open(TEMPLATE / "hmm_table_template.txt") as f:

    for line in f:

        if line.startswith("#") or not line.strip():
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) < 11:
            continue

        annotation = " | ".join(fields[2:5])

        if not (
            symbols.search(annotation)
            or descriptions.search(annotation)
        ):
            continue

        files = [
            x.strip() for x in fields[5].split(",")
        ]

        thresholds = [
            x.strip() for x in fields[10].split(",")
        ]

        for i, filename in enumerate(files):

            if not filename.endswith(".hmm"):
                continue

            if re.fullmatch(r"K\d{5}\.hmm", filename):

                add_kofam(
                    filename[:-4],
                    annotation
                )

            else:

                if len(files) != len(thresholds):
                    raise ValueError(
                        f"Threshold mismatch: {line}"
                    )

                threshold, score_type = (
                    thresholds[i].split("|")
                )

                add_model(
                    MET / "METABOLIC_hmm_db" / filename,
                    threshold,
                    score_type,
                    "METABOLIC_custom",
                    annotation
                )

# Complement the selected models using KOfam definitions.
for ko, row in kofam.items():

    if (
        ko in explicit_kos
        or descriptions.search(row["definition"])
    ):
        add_kofam(ko)

assert models, "No models selected"

rows = sorted(
    models.values(),
    key=lambda r: (r["Source"], r["Model"])
)

assert len({r["Model"] for r in rows}) == len(rows)

manifest = OUT / "hmms/functional_HMM_manifest.tsv"

with open(manifest, "w") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=list(rows[0]),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows)

with open(OUT / "hmms/skipped_models.tsv", "w") as f:

    writer = csv.writer(f, delimiter="\t")
    writer.writerow(["Model", "Reason", "Annotation"])
    writer.writerows(skipped)

# Preserve an archival copy of the selected HMM profiles.
with open(OUT / "hmms/functional_candidates.hmm", "wb") as f:

    for row in rows:
        raw = Path(row["Path"]).read_bytes()
        f.write(raw.rstrip() + b"\n")

print("Selected models:", len(rows))
print("Skipped models:", len(skipped))

for source in sorted({r["Source"] for r in rows}):
    print(source, sum(r["Source"] == source for r in rows))

print("\nManifest:", manifest)

for row in rows:
    print(
        row["Model"],
        row["Threshold"],
        row["Score_type"],
        row["Annotation"][:120],
        sep="\t"
    )
