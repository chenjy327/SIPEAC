<p align="center">
  <img src="sipeac_title.svg" alt="SIPEAC" width="640">
</p>

<p align="center">
  <img src="https://img.shields.io/badge/R-4.2-276DC3?logo=r&logoColor=white" alt="R">
  <img src="https://img.shields.io/badge/Python-3-3776AB?logo=python&logoColor=white" alt="Python">
  <img src="https://img.shields.io/badge/Shell-bash-4EAA25?logo=gnubash&logoColor=white" alt="Shell">
  <a href="https://github.com/chenjy327/SIPEAC/"><img src="https://img.shields.io/github/repo-size/chenjy327/SIPEAC" alt="repo size"></a>
  <a href="https://github.com/chenjy327/SIPEAC/commits/main"><img src="https://img.shields.io/github/last-commit/chenjy327/SIPEAC" alt="last commit"></a>
  <a href="https://github.com/chenjy327/SIPEAC/"><img src="https://img.shields.io/github/stars/chenjy327/SIPEAC?style=social" alt="GitHub stars"></a>
</p>

## Analysis

| Script | Description |
|---|---|
| [run.pacbio.sh](Code/run.pacbio.sh), [ccs2dedup.sh](Code/ccs2dedup.sh) | Process spatial SMRT-seq reads from CCS to deduplicated receptor molecules. |
| [Step2.ReverseComplement_pTreads.py](Code/Step2.ReverseComplement_pTreads.py), [Step3.Barcode.UMI.detection.py](Code/Step3.Barcode.UMI.detection.py), [Step4.rmpA.py](Code/Step4.rmpA.py) | Reverse-complement reads, detect spatial barcodes and UMIs, and trim poly(A). |
| [Step6.dedup.py](Code/Step6.dedup.py), [Step7.map2ST.py](Code/Step7.map2ST.py), [Convert2BinX.py](Code/Convert2BinX.py) | Deduplicate molecules, map them to Stereo-seq coordinates, and assign spatial bins. |
| [run.changeo.sh](Code/run.changeo.sh), [add_info.R](Code/add_info.R), [rename_column.R](Code/rename_column.R) | Annotate receptor sequences with IgBLAST and Change-O, group clones, and calculate somatic hypermutation. |
| [antibody_HL_SIPEAC](Code/antibody_HL_SIPEAC) | Train the heavy/light-chain pairing model and score candidate pairs. |
| [run.repair.sh](Code/run.repair.sh) | Run the Repair benchmark against the single-cell reference. |
| [Figure1.R](Code/Figure1.R) | **Fig. 1.** Receptor abundance, clonal expansion, and spatial distribution. |
| [Figure2,E3.R](Code/Figure2%2CE3.R) | **Fig. 2 and Extended Data Fig. 3.** Heavy/light-chain pairing and the two-method SIPEAC–Repair comparison in Fig. 2e,f. |
| [Figure3.R](Code/Figure3.R) | **Fig. 3.** Spatial analysis of antibody clones and lineages. |
| [Figure E1.R](Code/Figure%20E1.R) | **Extended Data Fig. 1.** Breast cancer isotypes and expansion (f,g), and spatial receptor expression and clone locations (i). |
| [Figure E2.R](Code/Figure%20E2.R) | **Extended Data Fig. 2.** Regional clonotype sharing and spatial analyses. |
| [Figure E4j.R](Code/Figure%20E4j.R) | **Extended Data Fig. 4j.** IFI30 expression in in-house single-cell and bulk RNA-seq cohorts and TCGA-LIHC. Inputs belong in `data/IFI30_expression/`. |
| [figure_helpers.R](Code/figure_helpers.R) | Shared figure functions and colors. Run figure scripts from the repository root. Set `SIPEAC_PYTHON` to select the spatial plotting interpreter. |
| [06_Sequencing_QC.R](Code/06_Sequencing_QC.R), [06_sequencing_qc_functions.R](Code/06_sequencing_qc_functions.R) | Read depth, BCR coverage, housekeeping-gene recovery, and BCR redundancy (Extended Data Fig. 1b–e). |
| [08_New_antibody_selection.R](Code/08_New_antibody_selection.R) | Candidate antibody selection. |
| [10_Isotype_expansion.R](Code/10_Isotype_expansion.R) | Isotype abundance and clonal expansion across tissues. |
| [11_TCGA_antigen.R](Code/11_TCGA_antigen.R) | TCGA-LIHC antigen expression by tissue and TLS status. |
| [12_Antibody_TLS.R](Code/12_Antibody_TLS.R) | Fraction of antibody-positive bins inside TLS. |
| [15_Antibody_phylogeny.R](Code/15_Antibody_phylogeny.R) | Antibody families and spatial lineage trees. |
| [16_ssDNA_prepare.R](Code/16_ssDNA_prepare.R) | ssDNA segmentation data and coordinate export. |
| [17_ssDNA_pairing.R](Code/17_ssDNA_pairing.R) | SIPEAC pairing against ssDNA and single-cell references. Run once per `bin_size` (20, 50, and 110). |
| [18_ssDNA_reference.R](Code/18_ssDNA_reference.R) | Direct ssDNA pairing against the single-cell reference. |
| [19_ssDNA_comparison.R](Code/19_ssDNA_comparison.R) | ANOVA and Tukey comparisons of ssDNA and three spatial resolutions. Run after scripts 17 and 18. |
| [utils_io.R](Code/utils_io.R) | Project paths and table I/O. |
| [utils_plot.R](Code/utils_plot.R), [utils_spatial_plot.py](Code/utils_spatial_plot.py) | Figure export and spatial plotting. |
| [utils_spatial_expand.R](Code/utils_spatial_expand.R) | Expand spatial regions by a specified number of layers. |
