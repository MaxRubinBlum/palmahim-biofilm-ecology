# Supplementary marker validation — revision working figures

The figures are intended as Supplementary Figs. 9–11 in the combined Supplementary Information/Methods document. Numbering remains provisional until the full revision is assembled.

- S9: MAG representation, taxonomic profile agreement, prokaryotic rpS3 representation and the MAG124 abundance diagnostic. Replotted from the previously frozen Palmahim_Figure2_revision.zip source data. Panel c displays length-normalized point estimates only: the archived raw read-record ambiguity bounds quantify a different denominator and are not uncertainty intervals on these points. All point estimates are unchanged.
- S10: depth-standardized Shannon and marker richness for all 19 metagenomes. One line per sample. Source data from SingleM_Fig2_revision(1).zip and rpS3_revision(1).zip. Curves evaluate sequencing depth, not extraction bias or saturation.
- S11: prokaryotic rpS3 cluster representation sensitivity; bacterial marker Shannon at 10,000 eligible reads; descriptive PCoA; rank correspondence with SingleM. Binning-independent, assembly-dependent. Primary SingleM omnibus test P = 0.05257 and planned carbonate-plastic contrast nominal P = 0.04507. Secondary rpS3 omnibus P = 0.0231 and nominal carbonate-plastic contrast P = 0.01865. The rpS3 PERMANOVA is not interpreted pending dispersion testing. Marker abundances and cluster richness are not total read recruitment or species richness.

Run `python plot_figures.py` and `python marker_diversity_figures.py` (NumPy, pandas, Matplotlib); all figure source tables are in source_data. SVGs have editable text. Figures use consistent substrate colors, including the original Figure 2 sample order in S9.

Before submission: confirm upstream rpS3 HMM source/accessions and version, MMseqs2 clustering command/coverage options, and software versions from original workstation logs; insert formal references for SingleM and rpS3 in the manuscript reference manager; reconcile figure numbering and Supplementary Table S2 software parameters during final pass. Repository: https://github.com/MaxRubinBlum/palmahim-biofilm-ecology.
