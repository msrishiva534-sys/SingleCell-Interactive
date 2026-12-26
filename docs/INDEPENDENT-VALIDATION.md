# Do other measurements support the groups we found in RNA?

Imagine that a quality filter removes most of a cell type. The remaining cells might form a convincing group. Looking only at that group would hide the loss. Start with **how many of the original cells survived**. Then ask **how often the measurements agree among the survivors**.

These checks use sorting labels, antibody measurements and pancreatic libraries to ask different questions. Reproducing a count or matching a barcode verifies the calculation. Biological interpretation also depends on the quality and independence of the comparison measurement.

## 1. Can QC selectively remove a sorted population?

[GEO series GSE229791](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE229791) supplies the [PDC101 RNA matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE229nnn/GSE229791/suppl/GSE229791_PDC101.gex.matrix.txt.gz). [Sample GSM7177809](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7177809) documents the sort and hashtags. The [MMoCHi paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11840950/) describes the sorted populations and basic QC criteria. The following results are SingleCell Interactive calculations. This is one volunteer. Treat the two barcode suffixes as technical partitions, without assigning physical order or counting two donors.

**Observed variation.** Six 16-base sequences occur in both partitions. Removing the suffix would conflate observations. [pdc101.py](../tests/acceptance/validation/pdc101.py) checks the file digest, verifies the eight hashtag-to-population assignments and preserves the suffix. It converts 60,725 rows by 10,487 cells into sparse triplets. [pdc101.R](../tests/acceptance/validation/pdc101.R) reconciles every column and all 42,259,137 RNA counts. Sort and hashtag labels stay outside the expression keys and model. CD4 and CD8 naïve and memory subsets, CD8 TEMRA and monocytes provide eight external groups, or three when collapsed to CD4, CD8 and monocyte.

| Partition | All retained | Sorted monocytes retained | Sorted T cells retained | Monocytes excluded by high gene count alone |
|---|---:|---:|---:|---:|
| 0 | 3,534 / 3,927 | 250 / 473 | 3,284 / 3,454 | 144 |
| 1 | 6,045 / 6,560 | 785 / 1,195 | 5,260 / 5,365 | 283 |

Compute the [default limits](../R/qc.R) separately within each partition, pooling its sorts. On the original scale the upper gene-count boundary in partition 0 is exp(7.0749632 + 5 × 0.1461419) − 1 ≈ 2,453.49 genes. Partition 1 gives 1,938.57. The distribution used to estimate the cutoff is dominated by T cells.

[The independent Python audit](../tests/acceptance/validation/audit-qc.py) reads the deposit again and checks all 16 sort-by-partition coverage rows against R. High detected genes alone accounted for 427 / 1,668 monocytes and 2 / 8,819 T cells. Another 99 monocytes had high genes alongside other flags. All 427 met the paper’s three basic limits of at least 1,000 counts and 200 genes with at most 10% MT. Applying those three criteria here does not reproduce the study’s whole processing chain. A sort label cannot establish viability or rule out multiplets. These flags warrant inspection before adoption. No default was retuned.

**Why the denominator matters.** In partition 0, seed 42, the best monocyte cluster contained 243 of the 250 retained monocytes. That is 97.2% of survivors but only 243 / 473 or 51.4% of supplied monocytes. A high post-QC match can conceal selective loss.

**Depth without altering counts.** Within retained CD8 effector memory cells, compare the lower and upper depth quartiles, including ties. Among 15 outgoing links per cell, links to the same sort rose from 1,010 / 2,415 to 1,536 / 2,415 in partition 0 and from 2,103 / 4,125 to 2,690 / 4,140 in partition 1. This exploratory contrast is confounded by composition and genuine state differences. It cannot isolate the effect of sequencing depth.

### Controlled RNA omission on measured cells

Following [Duò et al.](https://pubmed.ncbi.nlm.nih.gov/30271584/), separate assignment agreement, group count and variation between runs. The marker panel and validation design are our choices. For each partition keep the QC cohort fixed, normalize to 10,000 with log1p, select 2,000 features by count deviance, center and scale the selected genes before fitting 30 PCs and build a 15-neighbor Euclidean graph. Compare Leiden resolution 1 at seeds 42 and 43. Remove CD4, CD8A and CD8B before renormalizing and refitting, including the row outside baseline PCA. Check the exact subtraction from every retained total.

| Partition | Directed links preserved | Eight-group adjusted Rand index, seed 42 | Seed 43 | Clusters before → after at seeds 42 / 43 |
|---|---:|---:|---:|---|
| 0 | 48,814 / 53,010 | 0.389 → 0.340 | 0.382 → 0.342 | 9 → 8 / 9 → 8 |
| 1 | 83,065 / 90,675 | 0.398 → 0.387 | 0.412 → 0.398 | 7 → 8 / 7 → 7 |

[compare.R](../tests/acceptance/validation/compare.R) checks the 16 combinations of partition, seed, fit and label granularity against [independent.R](../tests/acceptance/validation/independent.R). For the adjusted Rand index, A counts pairs grouped together by both assignments. B and C count pairs grouped together by the first and second assignment respectively, each including A. N counts all possible pairs. The chance expectation is E = BC/N. ARI = (A − E) / ((B + C)/2 − E). See the checker for degenerate cases. For each external class take the largest intersection divided by union with a cluster. Average these maxima with one vote per class, retaining tied winners in the detail. The two implementations agreed on all 16 ARIs, class means and group counts at saved precision. There were 88 best matches and no empirical ties. Neither score establishes a correct number of cell types.

## 2. Can preserved neighbors hide changes in clustering?

The [10x Genomics TotalSeq-B example](https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-gene-expression-and-cell-surface-protein-3-standard-3-0-0) pairs RNA with surface proteins in 713 filtered barcodes from another single donor. [10x-protein.R](../tests/acceptance/validation/10x-protein.R) separates 5,167,044 RNA and 3,686,238 antibody counts. Only RNA goes into QC and clustering. The surface measurement is a proxy from the same cells, with its own background and uncertainty.

Before inspecting the counts we chose an exploratory protein rule. Let m be the cell’s median of three Ig controls. For CD19 or CD3 with count y, require y ≥ 10 and y + 1 ≥ F(m + 1). Dominance also requires y + 1 ≥ F(other + 1). At F = 3 the groups before → after RNA QC were CD19 82 → 76, CD3 434 → 306, below gate 190 → 176 and ambiguous 7 → 7. Sensitivity runs use F = 2 and 4. This is a local rule without validated diagnostic thresholds. Excluding 128 / 434 CD3-dominant cells and 6 / 82 CD19-dominant cells makes the following results conditional on RNA QC.

Withhold CD19 and CD3D/E/G from RNA only, keeping all 565 survivors and protein assignments fixed. The refit removes 2,116 of 4,881,493 RNA counts. It retains 7,794 / 8,475 outgoing links. Links to the same gate stay at 1,077 / 1,140 for CD19 and move from 3,678 to 3,676 / 4,590 for CD3. Destinations outside either gate stay in the denominator.

Yet among the 306 × 305 / 2 = 46,665 CD3 pairs, the number co-clustering **falls from 9,983 to 8,678 at seed 42 and rises from 8,552 to 9,581 at seed 43**. This sign reversal rules out a claim of a consistent direction across these two starts. More seeds and independent donors would be needed for a general conclusion.

For both blood studies scDblFinder was diagnostic only. It predicted 90 / 3,534 and 143 / 6,045 among retained sorted cells and 19 / 565 in the paired example. These predictions do not evaluate previously excluded cells. No matched empty-droplet background was supplied for these tests. No correction was applied.

## 3. Does a change in the reference population change the QC decision?

[Baron et al., GSE84133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133) supplies four human donor files spanning 12 libraries. [baron-qc.R](../tests/acceptance/validation/baron-qc.R) holds the same 8,569 observations fixed and changes only the reference population. MT mapping is unavailable under the tested feature rule. [OSCA’s QC discussion](https://bioconductor.org/books/release/OSCA.basic/quality-control.html) motivates the comparison.

By library, by donor and pooled, the rule flagged 39, 14 and 11 cells respectively. Between library and pooled decisions, 6 flags overlapped, 33 appeared only by library and 5 only when pooled. Thus **38 decisions changed**. A post hoc example was the author-labeled delta group with 9 / 601 flagged locally, 3 by donor and 0 pooled. All nine local flags were high top-20 share alone. In one human2_lib2 cell, 2,848 / 5,148 counts (55.32%) came from the top 20 genes, above the local 53.30% limit and below the pooled 68.87% limit. SST contributed 2,471 counts. High concentration can reflect secretory specialization. This example cannot prove the cell was healthy.

## Try both PDC101 batches in Explore

In **Setup**, select the PDC101 archive once. In **Explore my data → Installed examples**, choose either batch and click **Load selected example**. The importer reads one group at a time and builds a sparse RNA matrix. The two initial QC results appear in the table above. Each count trace uses the original TSV field number, including the two gene metadata fields. The six repeated barcode sequences remain distinguishable by suffix. Both batches use the usual 512 MiB analysis estimate limit when opened separately. The file provides no basis for treating them as independent donors.

## Reproduce locally

Select **Full** and all three datasets under [Setup](SETUP.md#optional-public-datasets) and wait for verification. The compressed archives live outside Git in the local runtime. Checksums are pinned in the scripts. Use the application root and a Python environment with NumPy and assertions enabled. The following commands use the CellTypist interpreter and were tested with R 4.6.1. This invokes analysis functions directly. The original full validation script uses a test-only 1,536 MiB estimate limit to work with its combined sparse input. The standalone script is separate from the per-batch loader in Explore. Use the installed example for this special file format. A new temporary directory keeps expanded data separate. Retain the summary tables and terminal output before discarding work files.

```sh
set -eu
# Use the project's installed packages, including private libraries in paths containing spaces.
export R_LIBS="$(Rscript --vanilla -e 'source("R/setup_plan.R"); pl_setup_environment(); cat(paste(.libPaths(), collapse=.Platform$path.sep))')"
# Resolve an existing setup without creating a runtime or choosing a particular CPU or R version.
export PENCIL_RUNTIME="$(Rscript --vanilla -e 'source("R/setup_plan.R"); cat(pl_setup_root())')"
export PENCIL_CACHE="${PENCIL_CACHE:-$PENCIL_RUNTIME/references}"
export PENCIL_CELLTYPIST_MODELS="${PENCIL_CELLTYPIST_MODELS:-$PENCIL_RUNTIME/models}"
export PENCIL_CELLTYPIST_PYTHON="$(Rscript --vanilla -e 'source("R/setup_plan.R"); source("R/annotate_math.R"); pl_setup_environment(); cat(pl_celltypist_python())')"
archives="${PENCIL_DEMO_DIR:-$PENCIL_RUNTIME/data}"
p=tests/acceptance/validation
d=$(mktemp -d)
echo "$d"
f="$archives/GSE229791_PDC101.gex.matrix.txt.gz"
Rscript --vanilla "$p/independent.R" --self-test
Rscript --vanilla "$p/baron-qc.R" "$archives/GSE84133_RAW.tar"
Rscript --vanilla "$p/10x-protein.R" "$archives/pbmc_1k_protein_v3_filtered_feature_bc_matrix.tar.gz"
"$PENCIL_CELLTYPIST_PYTHON" "$p/pdc101.py" "$f" "$d/inputs"
Rscript --vanilla "$p/pdc101.R" "$d/inputs" "$d/results"
Rscript --vanilla "$p/compare.R" "$d/results"
"$PENCIL_CELLTYPIST_PYTHON" "$p/audit-qc.py" "$f" "$d/qc" "$d/results"
```

**Synthetic checks are separate.** The self-test exercises ties, missing labels, degenerate partitions and invalid keys. In a separate local check, the archived independent-random.R script checked 400 simulated label tables by direct unordered pair enumeration. To repeat it, place it beside independent.R in a scratch directory and run Rscript --vanilla independent-random.R there. The largest absolute ARI discrepancy was 1.09 × 10⁻¹⁵ or less. These test arithmetic. The three deposits above test behavior under measured variation. RNA omission is a computational intervention on the count matrix. It cannot model how a cell would respond to a biological knockout.
