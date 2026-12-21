# Cardiac-immune microniches organise macrophage states in the regenerating heart

Analysis code for:

> Razaghi, E.\*, Tüzüner, S.\*, Gungoosingh, T., Wong, W. S., Chang, K. Y., Çil, K., Alonaizan, R., Bevan, L., Richardson, R., & Simões, F. C. (2026). **Cardiac-immune microniches organise macrophage states in the regenerating heart.** *Development*, 153, dev206157. https://doi.org/10.1242/dev.206157

## Data and interactive resource

- **Interactive MERFISH dashboard:** https://simoeslab-regenerating-heart-dashboard.hf.space/
- **GEO depositions:**
  - `GSE316360` — `mpeg1.1+` scRNA-seq (homeostatic, sham, 5 dpi cryoinjury)
  - `GSE316465` — 10x Visium spatial transcriptomics
  - `GSE316357` — Processed MERSCOPE (MERFISH) spatial transcriptomics
- **Published whole-heart reference atlas:** Hu et al. (2022), `GSE159032`

## Scripts

1. `01_scRNAseq.r` — QC, Scrublet doublet removal, SCTransform v2 integration, Leiden clustering, lineage annotation, macrophage subclustering, DGE/GO enrichment, and Fig. 1 / Fig. S1 plots.
2. `02_AtlasCombining.r` — Combines the `mpeg1.1+` scRNA-seq dataset with the Hu et al. (2022) whole-heart atlas (`GSE159032`) using Lawson v4.3.2 gene symbols and runs SCTransform v2.
3. `03_NicheNet.r` — Zebrafish-adapted differential NicheNet ligand–receptor–target inference (structural senders to `mpeg1.1+` receivers).
4. `04_preprocessing_spatial.py` — scVI integration and scANVI cell-type label transfer from the combined scRNA-seq reference onto Baysor-segmented MERFISH sections.
5. `05_NicheCompass.py` — Zebrafish-adapted NicheCompass modelling for whole-heart niches (14 QC-passed sections) and injury-zone microniches (WT and `csf1ra` mutant 5 dpi).
6. `06_spatial_analysis_and_figures.py` — Spatial cell-type and niche maps, proportions, fluorescence-style transcript glow plots, and WT vs `csf1ra` mutant differential expression / volcano plots (Figs. 3–5, S8).
7. `07_microniche_stats_and_correlations.py` — 1000× GP log Bayes factor permutation tests, nearest-neighbour (`cKDTree`) sender–receiver colocalization, microniche–macrophage-state Pearson correlations, and WT vs `csf1ra` mutant macrophage-state scoring (Figs. S4, S6, S8, S9).

## Main software versions

- **R (v4.4.3):** Seurat (v4.3.0.1), sctransform (v0.4.1), SCP (v0.5.6), scCustomize (v1.1.3), clusterProfiler, nichenetr
- **Python:** scanpy, scvi-tools, squidpy, nichecompass (v0.3.0, zebrafish-adapted), scipy, statsmodels
