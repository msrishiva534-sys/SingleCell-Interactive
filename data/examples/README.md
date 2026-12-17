# Peripheral blood mononuclear cells

The file `pbmc_small.tsv.gz` contains only the RNA counts layer of [SeuratObject 5.4.0, pbmc_small](https://satijalab.github.io/seurat-object/reference/pbmc_small.html), a subset of the 10x Genomics PBMC 3k dataset. All 230 gene names, 80 cell barcodes and 19,633 counts are preserved in source order. The app computes its own normalization, feature ranking and PCA from this table.

Totals cover just these 230 genes. No MT- genes are present, so mitochondrial QC is unavailable. The supplied columns are selected cells. The example has no empty-droplet reference, and prior ambient correction is unspecified. Use the example to understand the calculations. It has no independent labels to verify biological accuracy.

To verify the count matrix against the source package, run `Rscript --vanilla tests/phase-pbmc.R` from the project root with SeuratObject 5 installed. With no SeuratObject installation the same script checks the local matrix, one cell's trace, all residuals, and data switching.

# PBMC 1k (all genes), for cell typing

`pbmc1k_v3/filtered_feature_bc_matrix/` is the unmodified Cell Ranger 3.0.0 filtered output of the 10x Genomics dataset *1k PBMCs from a Healthy Donor (v3 chemistry)*: 33,538 genes × 1,222 called barcodes. Source: https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/ . Licence: Creative Commons Attribution 4.0 (10x Genomics).

`pbmc1k_v3/background_droplets_1_99/` keeps the raw droplets from the same capture whose RNA total lies strictly between 0 and 100 (233,233 droplets). This is the range SoupX uses for its soup profile. `BUILD.txt` records the source MD5s. To rebuild it from the two 10x tarballs, run `Rscript --vanilla tools/make_pbmc1k.R <folder>`.

The cells have no independent labels. Model agreement on this sample is not accuracy.
