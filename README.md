# Hydrocarbon seep biofilms share recurring metabolic capacities across diverse substrates

Custom analysis code, figure recipes and reproducibility documentation for the Palmahim Disturbance biofilm study (Rubin-Blum et al.). This repository is the **29 December 2026 reconciled submission-revision snapshot**, not an assertion of peer-reviewed acceptance.

## Start here

- [Final analysis and figure inventory](docs/revision_inventory.md): each result, its workflow and required source files.
- [Submission archive manifests and validation](provenance/submission_final/): fingerprints of the exact Source Data and Supplementary Tables accompanying the revision, and aggregate checks.
- [Software checklist](docs/nature_software_checklist.md): installation, dependencies, testing and scope.
- [Original and intermediate workflows](docs/analysis_manifest.md): retained to make changes throughout revision traceable. Use the final inventory for current definitions and figure numbering.

## Installation

The portable downstream workflows run on Linux with Python 3.11–3.13. A standard computer is sufficient for the synthetic demo; whole-metagenome assembly and competitive mapping require substantially more storage, RAM and compute. The original workstation steps and third-party database versions are documented in the manuscript, Supplementary Methods, Table S2 and individual workflow guides.

```bash
git clone https://github.com/MaxRubinBlum/palmahim-biofilm-ecology.git
cd palmahim-biofilm-ecology
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Alternatively use `conda env create -f environment.yml` and `conda activate palmahim-biofilm-ecology` (includes R). Installation time depends on package download speed; the Python demo takes seconds after installation. Some specialist upstream workflows additionally require Biopython, PyMuPDF, lxml or separate bioinformatic software; see the individual archived README files. Do not install current database releases as substitutes for original ones.

## Reproducibility

### 1. Run without biological data

```bash
python scripts/run_demo.py --outdir outputs/demo_ci
python -m unittest discover -s scripts/submission_final/tests -v
python scripts/competitive_mapping/test_workstation_counters.py
```

The synthetic demo reproduces the original portable abundance/statistical core; expected metrics are in [demo/expected_metrics.json](demo/expected_metrics.json). The archive-verifier tests exercise basic consistency and safe extraction; the mapping counter test checks v1/v2 parity and mass conservation. These are not biological reruns. See [GitHub Actions](.github/workflows/reproducibility.yml) for automated smoke tests.

### 2. Verify the exact submission data

Obtain the two ZIP files accompanying the manuscript revision (through the journal submission or subsequent data deposit). They are not embedded in this code repository. From the repository root, with both files present:

```bash
sha256sum -c provenance/submission_final/archives.sha256
python scripts/submission_final/verify_submission.py \
  --source-data Palmahim_Source_Data.zip \
  --tables Palmahim_Supplementary_Tables_final.zip \
  --report outputs/submission_validation.json
```

Expected result: PASS; 336 listed source files, nine workbooks and 42 direct worksheet-to-source comparisons. See [validation metrics](provenance/submission_final/validation_metrics.json). The outer ZIP hashes distinguish the exact submission files from other versions. The verifier checks internal hashes and selected quantitative results; it does not reconstruct MAGs or independently repeat all statistical analyses from reads.

### 3. Replay numeric figures and a statistical check

```bash
python scripts/submission_final/replay_figures.py \
  --source-data Palmahim_Source_Data.zip --out outputs/figure_replay

unzip -q Palmahim_Source_Data.zip -d outputs/source_data
python scripts/submission_final/recompute_yield_correlations.py \
  --source outputs/source_data --out outputs/yield_correlations.tsv
```

The figure replay covers Figs. 2, 3, 6–7 and Supplementary Figs. S3, S6–S15. All eight groups were tested with the exact final source archive; Fig. 3 also checks regenerated tabular links against frozen inputs. The yield check reproduces all 25 archived permutation comparisons. Final manual artwork/layout can differ from regenerated plots. The final layout consolidates S3a/b and removes redundant figure text without changing frozen plot inputs; recovered original vectors for S2, S4 and S5 are included in Source Data. The S8 label “NrdJ only” is a display abbreviation, defined in the manuscript. Figure 4 numeric labels 1–17 are reconciled with the final artwork; tree, map, imaging and network layout coverage is specified in the [final inventory](docs/revision_inventory.md). Use `--only F3`, for example, to run a single replay group.

### 4. Reconstruct upstream analyses

Use the original workstation commands, revision scripts, archive manifests and run logs linked by analysis in the [final inventory](docs/revision_inventory.md). Historical packages may need their matching data members and original software environments restored before their checksums pass. The sequence-data accession specified in the manuscript is **NCBI BioProject PRJNA1498788**; repository documentation does not independently certify current public release/access status. Do not substitute synthetic or MAG-only data for full assemblies, reads or archived annotations.

## Interpretation

Marker-based community diversity is distinct from the relative representation of recovered MAGs. The 19 metagenomes include 18 biofilm subsamples from six objects and one anemone sample; substrate categories are not independent replicate groups. Broad functional aggregation, candidate C1 links and transcript detection are descriptive evidence, not proof of equivalent process rates, metabolite exchange or substrate effects. RNA sensitivity analyses complement rather than replace the final MAG-reference expression figures.

## License and citation

Custom code is distributed under the [MIT license](LICENSE); third-party tools and databases retain their respective licenses. See [CITATION.cff](CITATION.cff) for citation metadata. Cite the associated manuscript and the Git commit used. No publication DOI or permanent release DOI is implied by this snapshot.
