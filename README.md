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

## Sequencing and pairing

| Script | Analysis |
|---|---|
| [run.pacbio.sh](Code/run.pacbio.sh), [ccs2dedup.sh](Code/ccs2dedup.sh) | Process spatial SMRT-seq reads from CCS to deduplicated receptor molecules. |
| [Step2.ReverseComplement_pTreads.py](Code/Step2.ReverseComplement_pTreads.py), [Step3.Barcode.UMI.detection.py](Code/Step3.Barcode.UMI.detection.py), [Step4.rmpA.py](Code/Step4.rmpA.py) | Reverse-complement reads, detect spatial barcodes and UMIs, and trim poly(A). |
| [Step6.dedup.py](Code/Step6.dedup.py), [Step7.map2ST.py](Code/Step7.map2ST.py), [Convert2BinX.py](Code/Convert2BinX.py) | Deduplicate molecules, map them to Stereo-seq coordinates, and assign spatial bins. |
| [run.changeo.sh](Code/run.changeo.sh), [add_info.R](Code/add_info.R), [rename_column.R](Code/rename_column.R) | Annotate receptor sequences with IgBLAST and Change-O, group clones, and calculate somatic hypermutation. |
| [antibody_HL_SIPEAC](Code/antibody_HL_SIPEAC) | Train the heavy/light-chain pairing model and score candidate pairs. |
| [run.repair.sh](Code/run.repair.sh) | Run the Repair benchmark against the single-cell reference. |

## Figure scripts

| Figure | Script | Analysis |
|---|---|---|
| Fig. 1 | [Figure1.R](Code/Figure1.R) | Receptor abundance, clonal expansion, and spatial distribution. |
| Fig. 2 and Extended Data Fig. 3 | [Figure2,E3.R](Code/Figure2%2CE3.R) | Heavy/light-chain pairing and the two-method SIPEAC–Repair comparison in Fig. 2e,f. |
| Fig. 3 | [Figure3.R](Code/Figure3.R) | Spatial analysis of antibody clones and lineages. |
| Extended Data Fig. 1 | [Figure E1.R](Code/Figure%20E1.R) | Breast cancer isotypes and expansion (f,g), and spatial receptor expression and clone locations (i). The sequencing QC script below covers panels b–e. |
| Extended Data Fig. 2 | [Figure E2.R](Code/Figure%20E2.R) | Regional clonotype sharing and spatial analyses. |
| Extended Data Fig. 4j | [Figure E4j.R](Code/Figure%20E4j.R) | IFI30 expression in in-house single-cell and bulk RNA-seq cohorts and TCGA-LIHC. Inputs belong in `data/IFI30_expression/`. |

Run the figure scripts from the repository root. [figure_helpers.R](Code/figure_helpers.R) provides shared functions and colors. Set `SIPEAC_PYTHON` to select the Python interpreter used by this helper for spatial plots.

## Manuscript analyses

Open the scripts in RStudio with the repository root as the working directory. For the ssDNA comparison, run script 17 for each `bin_size` (20, 50, and 110), then run 18 and 19.

| Analysis | Script | Helper |
|---|---|---|
| Read depth, BCR coverage, housekeeping-gene recovery, and BCR redundancy (Extended Data Fig. 1b–e) | [06_Sequencing_QC.R](Code/06_Sequencing_QC.R) | [06_sequencing_qc_functions.R](Code/06_sequencing_qc_functions.R) |
| Candidate antibody selection | [08_New_antibody_selection.R](Code/08_New_antibody_selection.R) |  |
| Isotype abundance and clonal expansion across tissues | [10_Isotype_expansion.R](Code/10_Isotype_expansion.R) |  |
| TCGA-LIHC antigen expression by tissue and TLS status | [11_TCGA_antigen.R](Code/11_TCGA_antigen.R) |  |
| Fraction of antibody-positive bins inside TLS | [12_Antibody_TLS.R](Code/12_Antibody_TLS.R) |  |
| Antibody families and spatial lineage trees | [15_Antibody_phylogeny.R](Code/15_Antibody_phylogeny.R) |  |
| ssDNA segmentation data and coordinate export | [16_ssDNA_prepare.R](Code/16_ssDNA_prepare.R) |  |
| SIPEAC pairing against ssDNA and single-cell references | [17_ssDNA_pairing.R](Code/17_ssDNA_pairing.R) |  |
| Direct ssDNA pairing against the single-cell reference | [18_ssDNA_reference.R](Code/18_ssDNA_reference.R) |  |
| ANOVA and Tukey comparisons of ssDNA and three spatial resolutions | [19_ssDNA_comparison.R](Code/19_ssDNA_comparison.R) |  |

| Shared code | Purpose |
|---|---|
| [utils_io.R](Code/utils_io.R) | Project paths and table I/O. |
| [utils_plot.R](Code/utils_plot.R), [utils_spatial_plot.py](Code/utils_spatial_plot.py) | Figure export and spatial plotting. |
| [utils_spatial_expand.R](Code/utils_spatial_expand.R) | Expand spatial regions by a specified number of layers. |
