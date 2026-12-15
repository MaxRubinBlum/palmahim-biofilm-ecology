# Stage 10 provenance parser correction (2026-12-15)

The workstation preflight resolved all input paths, and package, SAF and frozen-count hashes passed. Original PT9 Bowtie2 was 2.4.5; the rps3 environment initially had 2.5.5. User installed historical Bowtie2 separately. The subsequent apparent version mismatch 1.25 vs 2.4.5 was caused by the original parser matching the word bowtie2 anywhere in @PG lines, including SAMtools provenance. No read mapping started.

Patch stage10_fix_program_id.py (external, SHA256 3f27bede0b0e2de17061eecb1e14c7967221e7d5dcd3cf3555ecfa7d3f7f09af) selects actual Bowtie2 program records by PN, falling back to ID, including aligner binary names and numeric suffixes. It requires a single matching historical version per library; unresolved provenance is fatal. Preflight command extraction uses the same identification rule. No version bypass, parameter change, input changes or change to the baseline gate. Patch checks original manifest before changing files, validates syntax and updates only two checksums. Tested on original archive plus synthetic SAM header containing SAMtools 1.25 with Bowtie2 in CL and PP fields; correct 2.4.5 accepted, 2.5.5 rejected. Actual workstation header still to be verified.

Patched hashes:
- run_stage10.sh: 9009ddd9ea8410024aff2cfc0a85478d657488ecd9733d73a7970af4bcf85b13
- preflight.py: ef58fde15ffdecd7a964be1825a18e5477de8ff9b896dedd65f768a2009c4275
- package_SHA256.txt: 2f174bea11d2d9cab7dd45d940b234c3f2950b5cc01a7860add108e6f437f86e

From revision root: python stage10_fix_program_id.py; bash RNA_competitive_stage10/run_stage10.sh preflight; inspect original_mapping_commands.tsv, then bash RNA_competitive_stage10/run_stage10.sh run. Do not re-extract original archive over patched files. Existing manifests are preserved. Actual baseline and competitive recruitment remain pending. Keep PR draft; documentation only, external patch and scripts pending archival synchronization.
