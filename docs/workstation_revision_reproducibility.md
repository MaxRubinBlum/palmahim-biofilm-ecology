# Original revision workstation scripts

## Source snapshot

The source files in [scripts/workstation_revision/](../scripts/workstation_revision/) are **verbatim** copies of the 29 Python, Bash and R files from the uploaded `revision_scripts.tar.gz` archive (2026-11-29; SHA-256 `95240591c6382a22e811d6b52cf3afe5c86b963b6c99a00941305c66b4a052aa`). No code was rewritten, renamed or parameterized within this source snapshot. Python bytecode caches were excluded. Original shell executable bits were preserved.

The [source manifest](../provenance/workstation_revision_manifest.tsv) records each repository path, byte count, SHA-256 and Git blob SHA. All 29 committed Git blob identifiers were checked against those calculated directly from the uploaded files before updating the revision branch. This preserves the actual upstream code separately from portable reference scripts and downstream figure code.

From the repository root, verify the archived source hashes:

```bash
python - <<'PY'
import csv, hashlib
from pathlib import Path
with open("provenance/workstation_revision_manifest.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        raw = Path(row["file"]).read_bytes()
        assert len(raw) == int(row["bytes"]), row["file"]
        assert hashlib.sha256(raw).hexdigest() == row["sha256"], row["file"]
print("All 29 workstation source files match the manifest.")
PY
```

## Workflow inventory

| Stage | Original scripts in scripts/workstation_revision/ | Status / selection |
|---|---|---|
| ATLAS contig and bin assignments | build_contig_mapping.py; audit_MAG_contigs.py; analyze_cobinning_coverage.py | Original assembly-wide exact sequence audit and historical co-binning coverage analysis |
| Competitive DNA recruitment | count_competitive_mapping.py; count_competitive_mapping_v2.py; run_competitive_mapping.sh; run_competitive_mapping_v2.sh; analyze_competitive_clusters.py; summarize_competitive_mapping.py; compare_competitive_MAG_abundance.py | v2 production wrapper; original counter for MAG reference and v2 counter for pooled assemblies; use original sparse cluster export with condition-specific columns |
| rpS3 candidate recovery | recover_rps3.sh; filter_rps3.py; summarize_rps3_clusters.py | Original gene prediction, HMM recovery, marker filtering and clustering summary |
| rpS3 read recruitment | map_rps3.sh; count_rps3_reads.py; map_rps3_v2.sh; count_rps3_reads_v2.py; summarize_rps3_equivalence.py; analyze_rps3_ambiguity.py | v2 equivalence-class workflow for the primary analysis; older v1 scripts retained for provenance |
| SingleM | singlem_references.sh; singlem_appraise_all.sh; analyze_singlem.py; analyze_singlem_filtered.py; rarefy_singlem.py; singlem_beta_diversity.py; singlem_statistics.R; compare_singlem_MAGs.py; diagnose_UWMA0217.py | Filtered marker recovery is the primary workflow; unfiltered script is historical |
| Assembly-wide functional screening | build_functional_HMM_panel.py | HMM panel construction only; downstream search and validation scripts are absent from this snapshot; no completed HMM search is implied |

The production paths are deliberately preserved in the original scripts. For a clean rerun, stage the original ATLAS assemblies and metadata, MAGs, reads, reference indices and marker databases under an equivalent directory structure, or adapt a **working copy** of the scripts. Some scripts expect directories or indices created by earlier interactive commands. Do not execute both historical and production versions against the same output folders. Run with Bash, not sh; completed jobs use .done sentinels, so use new output directories or remove only the appropriate sentinels on a deliberate clean rerun.

## Validation

- All 21 Python scripts passed Python AST syntax parsing.
- All seven Bash scripts passed bash -n.
- The one R script was archived but not parsed or run during this import (Rscript was unavailable in the verification container).
- The actual v1 and v2 competitive counters passed a synthetic SAM regression test covering four identity/MAPQ conditions, primary-record selection, exclusion of secondary/supplementary alignments, query clipping, identity filtering, MAG-linked counts and all-contig mass conservation. The counters produced identical summary tables. Run `python scripts/competitive_mapping/test_workstation_counters.py` to repeat the test (standard library only).
- Full end-to-end reruns on the workstation sequence data were not performed during this import. The separate downstream competitive analysis was previously validated against the exported production tables; see [competitive mapping reproducibility](competitive_mapping_reproducibility.md).

## Still required before the archival release

Preserve the original interactive reference-preparation commands, exact reference FASTA and index manifests, raw-read invocation and input checksums, environment versions and mapping logs, rpS3 HMM accessions/versions and checksums, the MMseqs2 clustering and Bowtie2 index construction commands, and the SingleM raw-read and off-target filtering invocation. The large sequence and result files are intentionally not duplicated in this public source repository. The existing code snapshot does not contain the functional search/validation/extraction scripts; archive those only once they are actually saved and exercised. Complete the remaining rpS3 dispersion, functional gene validation and aggregation-aware statistical analyses separately.

See [SingleM](singlem_reproducibility.md) and [competitive mapping / rpS3](competitive_mapping_reproducibility.md) for downstream input schemas, commands, normalization and interpretation.
