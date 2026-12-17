# SingleCell Interactive: method sources, defaults and caveats

Compiled 2026-12-16. This file adds to `docs/LITERATURE.md` and does not repeat it. LITERATURE.md
already covers SoupX pooling, contamination-fraction algebra, adjustCounts, scDblFinder doublet
construction, MEX format, `mad()`, scuttle and Seurat layers.

**Evidence tags**
- **[page]**: read from a page fetched in this session (URL given).
- **[pkg]**: read from the installed package: `formals()`, deparsed source, Rd help, or a local run.
- **[xref]**: title, authors and year confirmed through Crossref or PubMed metadata only. The paper text was not read.
- **[NOT VERIFIED]**: the page could not be fetched (HTTP 403, 429 or a bot check), or nothing was found.

No user data was sent anywhere. Only public URLs and queries were used.

---

## Single-cell Best Practices pages (all [page] unless noted)

| Topic | URL |
|---|---|
| Quality control, plus ambient RNA (SoupX) and doublets (scDblFinder), all on this one page | https://www.sc-best-practices.org/preprocessing-visualization/quality-control/ |
| Normalization | https://www.sc-best-practices.org/preprocessing-visualization/normalization/ |
| Feature selection | https://www.sc-best-practices.org/preprocessing-visualization/feature-selection/ |
| Dimensionality reduction | https://www.sc-best-practices.org/preprocessing-visualization/dimensionality-reduction/ |
| Clustering | https://www.sc-best-practices.org/cellular-structure/clustering/ |
| Annotation | https://www.sc-best-practices.org/cellular-structure/annotation/ |
| Integration (listed on plan p.80, not fetched) | https://www.sc-best-practices.org/cellular-structure/integration/ |

- The handbook has **no separate ambient RNA or doublet page**. Both are sections of the QC page.
- The `.html` URL forms return 404. Use the trailing-slash forms above.

---

## 1. Shifted log normalization (log1p of count / total × L)

- **Citation:** Ahlmann-Eltze C, Huber W (2023). Comparison of transformations for single-cell RNA-seq data. *Nat Methods*. https://doi.org/10.1038/s41592-023-01814-1 [page]
- **Best Practices:** normalization page [page]. It uses `sc.pp.normalize_total(target_sum=None)`, so L = the median raw depth, then log1p.
- **Implementations:**
  - Seurat 6.0.1 `NormalizeData(normalization.method="LogNormalize", scale.factor=10000)`: "divided by the total counts for that cell and multiplied by the scale.factor ... natural-log transformed using log1p". [page] https://satijalab.org/seurat/reference/normalizedata
  - scanpy 1.13.1 `normalize_total(target_sum=None, exclude_highly_expressed=False, max_fraction=0.05)`. With None, the target is the median. [pkg]
- **Key results [page]:**
  - Shifted log followed by PCA "performs as well or better than the more sophisticated alternatives".
  - The paper's eq. 3 defines L as the **mean** depth, not the median. A fixed L sets an implied pseudo-count. At depth about 5,000, CPM (L = 10^6) gives y0 = 0.005, an implied overdispersion α = 50. Seurat's L = 10,000 gives y0 = 0.5 and α = 0.5.
  - The authors recommend choosing y0 = 1/(4α).
- **Limitations:**
  - The target L changes the relative weight of 0 versus 1 counts (plan p.143 shows this).
  - The transform removes global RNA-content differences.
  - The handbook says "a benchmark that also compares the impact of the normalization on a variety of different downstream analysis tasks is still outstanding". [page]
- **Plan check:**
  - p.142–143 arithmetic is correct: ln 1.18 = 0.1655, ln 1.54 = 0.4318, ln 11 = 2.3979, ln 31 = 3.4340.
  - p.43 is correct: 71/3,877 × 10⁴ = 183.131, and ln(184.131) = 5.2156.
  - Caveat for p.142: "median target follows the handbook" is right, but the cited paper's own default is the mean.

## 2. scran pooling size factors and quickCluster

- **Citation:** Lun ATL, Bach K, Marioni JC (2016). Pooling across cells to normalize single-cell RNA sequencing data with many zero counts. *Genome Biol* 17:75. https://doi.org/10.1186/s13059-016-0947-7 [xref]
- **Best Practices:** normalization page [page]. It passes **raw counts**, coarse Leiden `clusters`, and `min.mean=0.1`.
- **Installed versions:** scran 1.42.0 and scuttle 1.24.0. `scran::computeSumFactors(...)` simply calls `scuttle::computePooledFactors` [pkg].
- **Defaults [pkg]:**
  - `sizes=seq(21,101,5)`, `clusters=NULL`, `ref.clust=NULL` (the cluster with the most non-zero genes in its average profile), `max.cluster.size=3000`, `positive=TRUE`, `scaling=NULL` (library size), `min.mean=NULL`.
  - With `min.mean=NULL`, the threshold is 0.1 if the median library size is ≤ 50,000. It is 1 if the median is ≥ 1e5. In between it is 0.1 with the warning "assuming UMI data".
  - The output is divided by the mean of the positive factors.
- **quickCluster defaults [pkg]:**
  - `min.size=100`, `method="igraph"`, `graph.fun="walktrap"`, `use.ranks=FALSE`, `d=NULL`.
  - With `d=NULL` it runs library-size log-normalization, then `modelGeneVar`, then `getTopHVGs(n=500, prop=0.1)`, then `getDenoisedPCs`, then an SNN graph, then walktrap. Clusters smaller than `min.size` are merged.
- **Failure modes [pkg]:**
  - Non-positive factors trigger the warning "encountered non-positive size factor estimates". With `positive=TRUE` they are replaced by `cleanSizeFactors()`, an nls fit of detected genes against size factor. If that fit fails, they are set to `min(positive)`.
  - `quickCluster` stops with "fewer cells than the minimum cluster size" when there are fewer than 100 cells. This was reproduced with 80 cells.
  - Help text: use "at least 100 cells per cluster". A cluster smaller than 21 cells "degrade[s] to performing library size normalization".
  - Zero-total cells stop the function with an error.
  - Prescaling by library size "may perform poorly ... extreme differential expression and strong composition biases".
  - Assumption: most genes are not differentially expressed within a cluster.
- **Deprecation [pkg]:** scran `modelGeneVar`/`findMarkers` and scuttle `cleanSizeFactors`/`logNormCounts` all emit `.Deprecated()` in favour of **scrapper**. They still work, but expect warnings in logs.
- **Plan check (p.99):** consistent. Add the 100-cell minimum and the silent fallback to library-size factors for tiny clusters.

## 3. Analytic Pearson residuals; SCTransform / sctransform v2

- **Citations:**
  - Lause J, Berens P, Kobak D (2021). *Genome Biol* 22:258. https://doi.org/10.1186/s13059-021-02451-7 [page]
  - Hafemeister C, Satija R (2019). *Genome Biol* 20:296. https://doi.org/10.1186/s13059-019-1874-1 [xref]
  - Choudhary S, Satija R (2022). Comparison and evaluation of statistical error models for scRNA-seq. *Genome Biol*. https://doi.org/10.1186/s13059-021-02584-9 [xref]
- **Formula, Lause eq. 4/12 [page]:**
  - Z_cg = (X_cg − μ̂_cg) / sqrt(μ̂_cg + μ̂_cg²/θ), with μ̂_cg = (Σ_j X_cj · Σ_i X_ig) / Σ_ij X_ij and θ = 100.
  - Residuals are clipped to [−√n, √n], where n = number of cells, "following Hafemeister and Satija".
  - θ → ∞ gives the Poisson model. θ = 10, 100 and Poisson gave "only minor differences" for HVG selection.
- **scanpy 1.13.1 [pkg]:**
  - `sc.experimental.pp.normalize_pearson_residuals(adata, *, theta=100, clip=None, check_values=True, layer=None, inplace=True)`. With `clip=None`, clip = √(n_obs) on both sides. Cells or genes with μ = 0 get residual 0. A warning is raised if the input is not integer.
  - `sc.experimental.pp.highly_variable_genes(flavor="pearson_residuals", theta=100, clip=None, n_top_genes=None, batch_key=None)`.
- **sctransform 0.4.3 `vst()` defaults [pkg]:**
  - `method="poisson"`, `n_genes=2000`, `n_cells=NULL`, `res_clip_range=c(-sqrt(ncol(umi)), sqrt(ncol(umi)))`, `min_cells=5`, `bin_size=500`, `theta_regularization="od_factor"`, `vst.flavor=NULL`.
  - `vst.flavor="v2"` switches to `method="glmGamPoi_offset"` (or `nb_offset` without glmGamPoi), `exclude_poisson=TRUE`, `min_variance="umi_median"` and `n_cells=2000`.
- **Seurat 6.0.1 `SCTransform.default` [pkg]:**
  - `vst.flavor="v2"`, `ncells=5000`, `variable.features.n=3000`, `do.center=TRUE`, `do.scale=FALSE`, `seed.use=1448145`.
  - **Its `clip.range` defaults to ±sqrt(ncells/30), not ±√n.** These three implementations clip differently.
- **Limitations [page]:**
  - Lause et al. show that per-gene θ estimates in the original SCTransform were unstable. They found θ ≈ 100 better than θ ≈ 10 for technical variation.
  - Residuals "may even be 'too sensitive'" for genes expressed in a handful of cells. Clipping controls this.
  - Ahlmann-Eltze & Huber found that residual methods do not beat log + PCA in their benchmarks.
- **Plan check (p.99):** the toy formula with variance = μ + μ²/θ matches eq. 4. State the clip as ±√(number of cells) and name the implementation, because Seurat uses √(n/30).

## 4. Binomial deviance (scry) and scran modelGeneVar / getTopHVGs

- **Citation:** Townes FW, Hicks SC, Aryee MJ, Irizarry RA (2019). *Genome Biol* 20:295. https://doi.org/10.1186/s13059-019-1861-6 [xref; the handbook cites it, page]
- **Best Practices:** feature-selection page [page]. It runs scry on **raw counts**, keeps the top 4,000 genes, and notes that passing `batch` "fits the null model within each batch".
- **scry 1.26.0 [pkg]:**
  - `devianceFeatureSelection(object, assay="counts", fam=c("binomial","poisson"), batch=NULL, nkeep=NULL, sorted=FALSE)`.
  - Binomial deviance per gene = 2(ll_sat − ll_null), with size factor = column sums and null p_g = gene total / grand total. NA is set to 0.
  - With `batch`, the per-batch deviances are **summed**.
- **scran::modelGeneVar 1.42.0 [pkg]:**
  - It needs **log-normalized** values (`assay.type="logcounts"`). It fits a trend of variance against mean (`fitTrendVar`: parametric, lowess, density weights, `min.mean=0.1`).
  - `bio` = total variance − trend, "under the assumption that most genes exhibit a low baseline level of variation".
  - `block` fits within blocks and combines them (`equiweight=TRUE`, `method="fisher"`).
- **getTopHVGs [pkg]:**
  - `var.field="bio"`, `var.threshold=0`, `n=NULL`, `prop=NULL`, `fdr.threshold=NULL`.
  - With `n` and `prop` both NULL, it returns all genes with bio > 0.
- **Limitations:**
  - Deviance ranking favours high-mean genes. The handbook notes "genes with a high mean expression are selected as highly deviant". [page]
  - modelGeneVar depends on the log/pseudo-count choice and on the trend fit.
  - No single list length is best. See Zappia et al. 2025, *Nat Methods*, https://doi.org/10.1038/s41592-025-02624-3 [xref].
- **Plan check (p.99):**
  - Correct: scry and seurat_v3 expect counts. scanpy says seurat_v3 "expects raw count data" [pkg].
  - Add that modelGeneVar requires the log layer.

## 5. PCA, kNN graph and UMAP (uwot)

- **Citations:**
  - McInnes L, Healy J, Melville J. UMAP. arXiv:1802.03426, v3 dated 18 Sep 2020. https://arxiv.org/abs/1802.03426 [page]
  - uwot reference: https://jlmelville.github.io/uwot/reference/umap.html (not fetched; the installed Rd was read instead) [pkg]
- **Best Practices:**
  - Dimensionality-reduction page [page]: PCA on the scran-normalized layer with highly-deviant genes, `sc.pp.neighbors` defaults, then UMAP.
  - Clustering page: 30 PCs. It warns "We recommend not interpreting distances between clusters visualized on UMAP embeddings."
- **PCA defaults [pkg]:** `stats::prcomp(center=TRUE, scale.=FALSE)` and `irlba::prcomp_irlba(n=3, center=TRUE, scale.=FALSE)`. **Standardization is off by default** and must be requested.
- **uwot 0.2.5 `umap()` defaults [pkg]:**
  - `n_neighbors=15`, `metric="euclidean"`, `n_components=2`, `min_dist=0.01`, `spread=1`, `set_op_mix_ratio=1`, `local_connectivity=1`, `bandwidth=1`, `repulsion_strength=1`, `negative_sample_rate=5`, `learning_rate=1`, `init="spectral"`, `n_epochs=NULL`, `n_sgd_threads=0`, `seed=NULL`, `binary_edge_weights=FALSE`.
  - **Smoothing target:** `log2(k) * bandwidth` for a dense kNN list, where k includes self. For **sparse** neighbor input it is `log2(k + 1) * bandwidth`.
  - **Fuzzy union** (`set_op_mix_ratio=1`): W = A + Aᵀ − A∘Aᵀ.
  - **a and b:** `find_ab_params()` fits 1/(1 + a·x^(2b)) by nls on 300 points from 0 to 3·spread. With spread = 1: min_dist 0.01 gives a = 1.8956, b = 0.8006. 0.1 gives 1.5769/0.8951. 0.3 gives 0.9922/1.1123. 0.5 gives 0.5830/1.3342.
  - **n_epochs default:** 500 if ≤ 10,000 vertices, otherwise 200.
  - **Edge pruning (source):** `V@x[V@x < max(V@x)/n_epochs] <- 0; V <- drop0(V)`. Edges **strictly below** max/n_epochs are removed before optimization. Each remaining edge is sampled every n_epochs/(n_epochs·w/max w) epochs.
  - The Rd says the returned `fgraph` "is dependent on `n_epochs`". It was checked to be post-pruning: minimum weight 0.0064 is greater than 1/200. "setting `n_epochs = 0` will avoid any further sparsifying". `uwot::similarity_graph()` also exists.
  - **Spectral init** falls back to `"spca"` with `init_sdev=1` if the graph has more than one connected component.
  - With `n_sgd_threads=0`, the optimization is single-threaded and reproducible with `seed` or `set.seed()`.
- **Other implementations' defaults differ [pkg]:**
  - Seurat `RunUMAP`: `n.neighbors=30`, `min.dist=0.3`, `metric="cosine"`, `seed.use=42`.
  - scanpy `tl.umap`: `min_dist=0.5`.
  - umap-learn: `min_dist=0.1` (from memory, not re-checked).
- **Limitations:**
  - Chari T, Pachter L (2023). The specious art of single-cell genomics. *PLoS Comput Biol* 19:e1011288. https://doi.org/10.1371/journal.pcbi.1011288. **Erratum 2025:** doi:10.1371/journal.pcbi.1013655. [xref/PubMed abstract]
  - Kobak & Linderman (2021). Initialization is critical. *Nat Biotechnol*. https://doi.org/10.1038/s41587-020-00809-z [xref]
  - Narayan et al. (2021), density distortion. https://doi.org/10.1038/s41587-020-00801-7 [xref]
- **Plan check:**
  - **p.102:** uses min_dist 0.1, but the uwot default is 0.01, so set it explicitly. "Keep the graph fixed" is not fully true inside `umap()`: the optimized graph depends on `n_epochs`, and the default changes at 10,000 cells.
  - **p.103:** "graph ... before layout pruning" is correct and necessary. Get it from `similarity_graph()` or `umap(..., n_epochs=0, ret_extra="fgraph")`, not from a normal `umap()` `fgraph`.
  - **p.101:** the irlba version cited is 2.3.7, but 2.4.1 is installed. FNN 1.1.4.1 matches.

## 6. Leiden (igraph::cluster_leiden)

- **Citation:** Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep* 9:5233. https://doi.org/10.1038/s41598-019-41695-z [PubMed abstract: "guaranteed to be connected"]
- **Best Practices:** clustering page [page]. It uses `sc.tl.leiden(flavor="igraph", n_iterations=2)` at resolutions 0.25, 0.5 and 1.0, and notes scanpy's default resolution is 1.0. scanpy's igraph path sets `objective_function="modularity"` [pkg].
- **igraph 2.3.4 defaults [pkg]:**
  - Signature: `cluster_leiden(graph, objective_function=c("CPM","modularity"), ..., weights=NULL, resolution=1, resolution_parameter=deprecated(), beta=0.01, initial_membership=NULL, n_iterations=2, vertex_weights=NULL)`.
  - **The default objective is CPM.** On a weighted test graph (200 nodes, weights < 1), the default call returned **200 singleton clusters**. `objective_function="modularity"` returned 9.
  - With modularity, igraph sets vertex weights to the node strength and rescales resolution by 1/Σstrength (standard modularity).
  - `resolution_parameter` has been soft-deprecated since 2.1.0.
  - `n_iterations < 0` iterates until quality stops improving.
  - `weights=NULL` uses the `weight` edge attribute if one is present.
- **Seurat `FindClusters` [pkg]:** the default is `algorithm=1` (Louvain), `resolution=0.8`. Leiden is `algorithm=4`, with `leiden_method=c("leidenbase","igraph")` and `leiden_objective_function` defaulting to "modularity".
- **Limitations:**
  - Modularity has a resolution limit. Fortunato & Barthélemy (2007), *PNAS*. https://doi.org/10.1073/pnas.0605965104 [xref]
  - Results depend on the seed, graph, k and resolution.
  - chooseR (Patterson-Cross et al. 2021): https://doi.org/10.1186/s12859-021-03957-4 [xref]
- **Plan check:**
  - p.64 and p.103: "modularity objective explicitly selected" is correct and **essential**.
  - p.103 cites igraph 2.3.3, but 2.3.4 is installed.

## 7. Wilcoxon marker ranking and double dipping

- **Defaults differ [pkg]:**
  - Seurat `FindMarkers`: `test.use="wilcox"`, `logfc.threshold=0.1`, `min.pct=0.01`, `only.pos=FALSE`, `min.cells.group=3`.
  - scanpy `rank_genes_groups`: `method='t-test'` by default.
  - scran `findMarkers`: `test.type="t"`. `"wilcox"` reports the AUC. It is deprecated in favour of `scrapper::scoreMarkers.se`.
- **Double dipping [PubMed abstracts]:**
  - Zhang JM, Kamath GM, Tse DN (2019). Valid post-clustering differential analysis for single-cell RNA-seq. *Cell Syst* 9:383. https://doi.org/10.1016/j.cels.2019.07.012. Quote: "clustering 'forces' separation, reusing the same dataset generates artificially low p values".
  - Neufeld A et al. (2022/2023). Inference after latent variable estimation for single-cell RNA sequencing data (count splitting, Poisson assumption). *Biostatistics* 25:270. https://doi.org/10.1093/biostatistics/kxac047
  - Song D et al. (2023). ClusterDE / synthetic null. bioRxiv. https://doi.org/10.1101/2023.07.21.550107 [xref]. The Crossref title is now "Synthetic control removes spurious discoveries from double dipping in single-cell and spatial transcriptomics data".
- **Plan check:** p.64 and p.103 wording ("exploratory") is correct. Cells are not independent replicates.

## 8. SingleR and celldex references

- **Citation:** Aran D et al. (2019). Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. *Nat Immunol* 20:163. https://doi.org/10.1038/s41590-018-0276-y [xref; package CITATION, pkg]
- **Diagnostics:** https://bioconductor.org/books/release/SingleRBook/annotation-diagnostics.html [page]
- **SingleR 2.16.0 defaults [pkg]:**
  - `genes="de"`, `de.method="classic"`, `quantile=0.8`, `fine.tune=TRUE`, `tune.thresh=0.05`, `prune=TRUE`, `aggr.ref=FALSE`, `assay.type.test/ref="logcounts"`.
  - Any monotonic transform gives the same correlations, so raw counts are acceptable.
  - `pruneScores(nmads=3, min.diff.med=-Inf, min.diff.next=0)`.
- **Output columns (checked with a local run) [pkg]:**
  - Columns are `scores`, `labels`, `delta.next` and `pruned.labels`.
  - **There is no `first.labels` column in 2.16.0**, with or without fine-tuning. Older versions documented it, so do not depend on it.
  - `scores` holds **pre-fine-tuning** values only. "the label with the highest score for a cell may not be the cell's final label" [page].
  - `delta.next` is the gap between the best and next-best score after fine-tuning.
  - `pruned.labels` is set to NA for cells with outlier-low delta, where delta = assigned score − median score across labels, per pre-tuning label, at 3 MADs [page/pkg].
  - The book says the default pruning "may not be appropriate for every dataset" [page].
- **celldex 1.24.0** (references version `"2024-02-26"`) [pkg; vignette page https://bioconductor.org/packages/release/data/experiment/vignettes/celldex/inst/doc/userguide.html]:
  - **MonacoImmuneData (`monaco_immune`):**
    - Human; 114 bulk RNA-seq samples of sorted immune cells (GSE107011); TPM then log2; GRCh38; 46,077 genes.
    - **10 label.main / 29 label.fine / 28 label.ont.**
    - Citation: Monaco G et al. (2019). *Cell Rep* 26:1627. https://doi.org/10.1016/j.celrep.2019.01.041 [xref]
    - The vignette calls it the reference that "best covers all of the bases for a typical PBMC sample".
  - **HumanPrimaryCellAtlasData (`hpca`):**
    - Human; 713 **microarray** samples; 19,363 genes.
    - Computed from the data: **36 label.main / 157 label.fine / 66 label.ont.** The bundled 1.0.0 metadata CSV still says "38 main cell types (169 subtypes)", which is out of date.
    - Citation: Mabbott NA et al. (2013). *BMC Genomics* 14:632. https://doi.org/10.1186/1471-2164-14-632 [xref]
    - The vignette says it "contains many cells and cell lines that have been treated or collected from pathogenic conditions" [page].
  - **Licence:**
    - The package is **GPL-3** (DESCRIPTION) [pkg].
    - **No data-specific licence or terms of use was found** in the package files, the vignette or the metadata. The data derive from public GEO and published sources.
    - Treat the data licence as **unspecified** and cite the original papers. [NOT VERIFIED: the NCBI GEO disclaimer page was blocked by a bot check.]
- **Plan check (p.95–96):** consistent. Note that Monaco covers immune cells only and HPCA is microarray-based.

## 9. CellTypist (Immune_All_High / Immune_All_Low)

- **Citations [xref]:**
  - Domínguez Conde C et al. (2022). Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science* 376:eabl5197. https://doi.org/10.1126/science.abl5197
  - Xu C et al. (2023). Automatic cell-type harmonization and integration across Human Cell Atlas datasets. *Cell* 186:5876. https://doi.org/10.1016/j.cell.2023.11.026
- **Best Practices:** annotation page [page]. It normalizes to 10⁴ and log1p, uses Immune_All_Low and Immune_All_High, and runs **`majority_voting=True`**.
- **Model facts** ([page] https://celltypist.cog.sanger.ac.uk/models/models.json, last_update 2026-03-16, and [pkg] from loading the local pickles):

  | Model | Version | Date | Details (models.json) | Labels | Genes | sha256 (local copy) |
  |---|---|---|---|---|---|---|
  | Immune_All_High.pkl | v2 | 2022-07-16 | "immune populations combined from 20 tissues of 18 studies" | 32 | 6,639 | a715fec36c2c421f7c4e31cf4cb4bea883eedab7fd7b20a4b76f091c22660448 |
  | Immune_All_Low.pkl | v2 | 2022-07-16 | "immune sub-populations combined from 20 tissues of 18 studies" | 98 | 6,639 | 290874d35dac039d4c9218c343fde4aac1077709b72a331ce7266f6828c36502 |

  - The classifier is sklearn `LogisticRegression` with `multi_class="ovr"` and `solver="sag"`. The scaler has `with_mean=True`.
  - "Low" is low hierarchy and high resolution. "High" is coarse [page: celltypist.org/models].
  - Human_Lung_Atlas.pkl is also listed in models.json.
- **celltypist 1.7.1 `annotate()` signature [pkg]:** `(filename, model=None, transpose_input=False, gene_file=None, cell_file=None, mode='best match', p_thres=0.5, majority_voting=False, over_clustering=None, use_GPU=False, min_prop=0)`.
- **Source behaviour [pkg] (`classifier.py`):**
  - **Input check:** for AnnData input, if X.min < 0 or X.max > 9.22 it falls back to `.raw`. It then only **warns** if expm1(first cell).sum differs from 10,000 by more than 1: "expect ALL genes and log1p normalized expression to 10000 counts per cell". For count files (csv, mtx and so on), CellTypist itself runs `normalize_total(1e4)` and then `log1p`.
  - **Gene matching:**
    - Genes are matched by exact name. If none overlap: `ValueError("No features overlap with the model")`.
    - **Model genes missing from the query are dropped from the coefficient matrix, not treated as zero.** Measured zeros, by contrast, become negative z-scores. This is why the README says to include non-expressed genes.
    - After scaling (x − mean)/sd, values above 10 are clipped to 10. There is no lower clip.
  - **Scores:**
    - `decision_matrix` = `classifier.decision_function()`.
    - `probability_matrix` = `expit(decision)`, a per-label one-vs-rest sigmoid. These **do not sum to 1**.
    - "best match" takes the argmax of the decision scores. Because the sigmoid is monotonic, this is the same label as the argmax of the probabilities.
    - "prob match" assigns every label with p > `p_thres`, joined by "|", or "Unassigned".
    - `conf_score` in `to_adata()` is the probability of the predicted or majority label.
  - **Majority voting:**
    - If no `connectivities` graph exists, it builds one: `filter_genes(min_cells=5)`, HVG `n_top_genes=min(2500, n_vars)`, `scale(max_value=10)`, PCA with 50 components, `neighbors(n_neighbors=10)`.
    - It then runs Leiden (`flavor='igraph'`, `n_iterations=2`). Resolution is 5, 10, 15, 20, 25 or 30 for fewer than 5k, 20k, 40k, 100k, 200k cells, or more.
    - Each subcluster gets the label with the largest vote count. If the dominant fraction is below `min_prop` (default 0), the subcluster is labelled "Heterogeneous".
- **Licence / redistribution:**
  - The **code is MIT** [page: https://raw.githubusercontent.com/Teichlab/celltypist/main/LICENSE].
  - **No licence is stated for the model files.** There is no field in models.json, none in the pickle `description`, and none on /models or /faq [page].
  - The celltypist.org "Terms & Conditions" link goes to the Sanger Terms of Use (https://www.sanger.ac.uk/terms-of-use/) [page]. These say: "Unless otherwise stated, all content created and hosted by Sanger on its websites is licensed under ... **CC BY-NC-ND 4.0**". They also say the terms "apply equally to any Sanger datasets".
  - The models are hosted at celltypist.cog.sanger.ac.uk. The conservative reading is that the models are **CC BY-NC-ND 4.0**: non-commercial use only, no redistribution of modified versions, attribution required. This is an inference, not legal advice.
  - Recommendation: **do not bundle the .pkl files**. Download them from the official URL at user request, pin the sha256, and confirm terms with celltypist@sanger.ac.uk for any corporate use.
- **Pickle risk:**
  - `models.Model.load` calls `pickle.load` (models.py line 98) [pkg].
  - Python docs: "The pickle module is not secure ... It is possible to construct malicious pickle data which will execute arbitrary code during unpickling." [page https://docs.python.org/3/library/pickle.html]
  - Only load hash-verified official files, in a separate process.
- **Plan check:**
  - p.65 is correct: majority voting is off by default, the highest decision score wins, and sigmoids need not sum to one.
  - p.96: add that missing model genes are silently dropped. Report overlap as a fraction of the 6,639 model genes.
  - Note that the handbook turns majority voting **on**.

## 10. Annotation benchmarks and limitations

- **Abdelaal T et al. (2019).** A comparison of automatic cell identification methods for single-cell RNA sequencing data. *Genome Biol* 20:194. https://doi.org/10.1186/s13059-019-1795-z [page PMC6734286]
  - Overall result: SVM "has overall the best performance". Classifiers do worse on "complex datasets with overlapping classes or deep annotations".
  - Unseen-population test (**Fig. 6b**) used Zheng 68K, stratified-downsampled to 11%. When all T cells were withheld, "SVMrejection labels almost all T cells as B cells".
  - Negative control (**Fig. 6a**): SVMrejection and scmapcell "failed when trained on mouse pancreatic data and tested on mouse brain data", labelling all cells as beta cells.
  - SingleR in that benchmark was v0.2.2, with no rejection option.
- **Hierarchical reject option:** Theunissen L et al. (2024). Uncertainty-aware single-cell annotation with a hierarchical reject option. *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btae128 [xref]
- **Plan check (p.97):** the SVM statement matches Fig. 6b.

## 11. Ambient RNA: SoupX, DecontX and the kidney benchmark

- **SoupX:** Young MD, Behjati S (2020). *GigaScience* 9:giaa151. https://doi.org/10.1093/gigascience/giaa151 [xref]. Installed version 1.6.2, licence GPL-2.
  - `estimateSoup(soupRange=c(0,100), keepDroplets=FALSE)` uses strict bounds (LITERATURE.md §1).
  - **`autoEstCont` defaults [pkg]:** `tfidfMin=1`, `soupQuantile=0.9`, `maxMarkers=100`, `contaminationRange=c(0.01,0.8)`, `rhoMaxFDR=0.2`, `priorRho=0.05`, `priorRhoStdDev=0.1`, `forceAccept=FALSE`.
  - autoEstCont **requires clusters**. It stops with "Clustering information must be supplied, run setClusters first." It also stops if no markers pass. It warns if fewer than 10 do.
  - **Gamma prior [pkg, computed from source]:** shape k = 1.160 and scale 0.312, so the **mode is 0.05** (correct on plan p.46). The mean is 0.36 and the SD is 0.34. `priorRhoStdDev=0.1` is **not** the SD of the prior actually used.
  - **`adjustCounts`:** `method=c("subtraction","soupOnly","multinomial")`, `roundToInt=FALSE`, `tol=1e-3`, `pCut=0.01`. Clusters are taken from metaData if present, with a warning otherwise.
- **DecontX:** Yang S et al. (2020). *Genome Biol* 21:57. https://doi.org/10.1186/s13059-020-1950-6 [xref]. Vignette (decontX 1.12.1, Bioc 3.24): https://bioconductor.org/packages/release/bioc/vignettes/decontX/inst/doc/decontX.html [page]
  - **Inputs:** filtered counts as an SCE or matrix (`assayName="counts"`), optional `z` clusters (otherwise heuristic clustering with scrapper since 1.11.1; `legacyInit=TRUE` restores the old behaviour), `batch`, `background` (raw droplet matrix) and `bgBatch`.
  - Without `background`, contamination is modelled from the other clusters. This needs at least 2 clusters.
  - Output `decontXcounts` is **non-integer**.
  - The vignette FAQ says to run doublet detection on the **original counts**.
  - **Installation caveat [pkg]:** `celda::decontX` (celda 1.30.1) is now a shim that errors unless the separate **decontX** package is installed. decontX is **not installed** here.
- **Kidney benchmark (plan p.127/130):** Janssen P, Kliesmete Z, Vieth B, ..., Enard W, Hellmann I (2023). The effect of background noise and its removal on the analysis of single-cell expression data. *Genome Biol* 24:140. https://doi.org/10.1186/s13059-023-02978-x (PMC10278251) [page]
  - Design: mouse kidney cells pooled from CAST/EiJ, C57BL/6J and 129S1/SvImJ, with genotype-based background estimates.
  - Background levels: rep2 median about 11%, nuc2 35%, nuc3 17%, rep3 3% (most rep3 cells were below 3%).
  - Fig. 6B, rep2, Slc34a1 detection in non-PT cells: about 60% uncorrected, SoupX 54%, CellBender 7%, DecontX with background 9%, DecontX default 2%.
  - nuc2: DecontX default 87%, DecontX with background 20%, CellBender 4%, SoupX below 1%.
  - **All of plan p.130's values match.**
  - Conclusion: "CellBender shows the most robust performance ... DecontX' and SoupX' performance seems to require parameter tuning". SoupX was reported with default settings.
  - Data: GEO GSE218853. The Zenodo data concept DOI is 10.5281/zenodo.7328631. The paper cites v1, 10.5281/zenodo.7328632. **The plan's link zenodo.org/records/20030125 is "version 3" (2026-05-06), CC BY 4.0**, and contains rep2.zip and nuc2.zip [Zenodo API]. Its contents may differ from what the paper used.
  - Code: GPL-3.
- **Related [xref]:**
  - scCDC, Wang et al. (2024): https://doi.org/10.1186/s13059-024-03284-w
  - Cargnelli CB, Nielsen JV (2026). Benchmarking computational decontamination of ambient RNA. *Front Bioinform*. https://doi.org/10.3389/fbinf.2026.1844838 (PubMed 42688285)

## 12. scDblFinder

- **Citation:** Germain P-L, Lun A, Garcia Meixide C, Macnair W, Robinson MD (2021/2022). Doublet identification in single-cell sequencing data using scDblFinder. *F1000Research* 10:979. https://doi.org/10.12688/f1000research.73600.2 [PubMed]
- **Vignette (1.28.1):** https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html [page]
- **Installed version: 1.28.1** [pkg]. **Plan p.44 cites 1.24.7.**
- **Defaults [pkg]:**
  - `clusters=NULL` (random pairs), `samples=NULL`, `dbr=NULL`, `dbr.sd=NULL`, **`dbr.per1k=0.008`**, `nfeatures=1352`, `dims=20`, `includePCs=19`, `removeUnidentifiable=TRUE`, `score="xgb"`, `iter=3`, `multiSampleMode="split"`, `returnType="sce"`.
  - The expected rate is dbr = 0.008 × (cells given)/1,000. For 1,222 cells that is about 0.98%. For 5,000 cells it is 4%.
- **Doublet construction:** `getArtificialDoublets(n=3000, resamp=0.25, halfSize=0.25, adjustSize=0.25, propRandom=0.1, trim.q=c(0.05,0.95))`. These are sums of counts. See LITERATURE.md §4.
- **dbr.sd discrepancy [pkg, traced]:**
  - The Rd says that if `dbr.sd` is NULL it "will be 40% of `dbr` (minimum 0.02)".
  - But `scDblFinder()` passes through `.scDblscore`, which sets **`dbr.sd <- 0.5*dbr + 0.025`** first. With 1,242 cells the traced value was 0.02997.
  - The 40% / 0.02 rule applies only when `doubletThresholding()` is called directly.
- **Vignette guidance [page]:**
  - "it is usually safe to leave the dbr empty". Use `dbr.per1k=0.004` for HT chips. Use `dbr.sd=1` if the rate is unknown.
  - The `samples` argument means captures. For hashed multiplexed data, give the batches.
  - Input should exclude empty drops. "Further quality filtering should be performed downstream".
  - Prior decontamination, "especially with DecontX", lowers accuracy.
  - Homotypic doublets are detected poorly.
  - The FAQ says "roughly 1% per 1000 cells", which is inconsistent with the 0.8% default in the same vignette.
- **Output columns [pkg, local run]:**
  - The default `sce` return adds `scDblFinder.class`, `.score`, `.weighted` and `.cxds_score`. **There is no `.ratio`.**
  - `returnType="full"` gives `ratio.k3`, `ratio.k10`, `ratio.k15`, `ratio.k20`, `ratio.k25`, plus `src`, `type`, `include.in.training`, `score` and `class`. This settles the "Unclear" item in LITERATURE.md §4.
- **Benchmark:** Xi NM, Li JJ (2021). Benchmarking computational doublet-detection methods for single-cell RNA sequencing data. *Cell Syst* 12:176. https://doi.org/10.1016/j.cels.2020.11.008 [PubMed abstract]
  - Nine methods were compared on 16 real datasets with experimentally annotated doublets.
  - The **abstract says DoubletFinder had the best accuracy**. The handbook says an addendum found scDblFinder best. [The addendum was NOT VERIFIED: PMC returned 403.]
- **Vaeda:** Schriever H, Kostka D (2022). *Bioinformatics*. https://doi.org/10.1093/bioinformatics/btac720 [xref]. **The Table 2 values on plan p.133 are NOT VERIFIED** (OUP blocked by Cloudflare).

## 13. 10x Genomics multiplet-rate tables (PDFs downloaded and text-extracted) [page]

| Cells recovered | ~Cells loaded (v3 / v3.1) | Multiplet % v3 (CG000183 Rev C, p.16) and v3.1 (CG000204 Rev D, PDF p.18) | GEM-X 3′ v4 (CG000731 Rev A, PDF pp.19–20) |
|---|---|---|---|
| 500 | 800 | 0.4 | 0.20 |
| 1,000 | 1,600 | 0.8 | 0.40 |
| 2,000 | 3,200 | 1.6 | 0.80 |
| 3,000 | 4,800 | 2.3 | 1.20 |
| 4,000 | 6,400 | 3.1 | 1.60 |
| 5,000 | 8,000 | 3.9 | 2.00 |
| 6,000 | 9,600 | 4.6 | 2.40 |
| 7,000 | 11,200 | 5.4 | 2.80 |
| 8,000 | 12,800 | 6.1 | 3.20 |
| 9,000 | 14,400 | 6.9 | 3.60 |
| 10,000 | 16,000 | 7.6 | 4.00 |

- **Sources:**
  - v3.1: https://cdn.10xgenomics.com/image/upload/v1660261285/support-documents/CG000204_ChromiumNextGEMSingleCell3_v3.1_Rev_D.pdf#page=18
  - v3: https://assets.ctfassets.net/an68im79xiti/4tjk4KvXzTWgTs8f3tvUjq/2259891d68c53693e753e1b45e42de2d/CG000183_ChromiumSingleCell3__v3_UG_Rev_C.pdf
  - v4: https://cdn.10xgenomics.com/image/upload/v1710230393/support-documents/CG000731_ChromiumGEM-X_SingleCell3_ReagentKits_v4_UserGuide_RevA.pdf#page=20
  - The v4 table continues to 20,000 recovered cells at 8.0%.
- **Notes:**
  - The text layer of the PDF misaligns the "loaded" column. The loaded values above use the 1.6× ratio that the table itself shows.
  - **The v3 and v3.1 tables are identical.** pbmc_1k_v3 is **v3** chemistry, so CG000183 is the matching guide.
  - These figures apply only to the matching chip and chemistry at the stated loading. They are approximate expectations, not measurements. The rate depends on cells **loaded**, which the scDblFinder vignette also notes.
- **Plan check (p.132):** all dots match, and the v4 figure of 2.0% at 5,000 matches.

## 14. Mitochondrial QC caveats

- **Handbook [page]:** flags cells only when they are both above 3 MADs on logit(mt) **and** above 8%. It adds that the 8% cutoff "is not universal since mitochondrial content differs between cell types and tissues", and that cells "involved in respiratory processes ... should not be filtered out".
- **Osorio D, Cai JJ (2021).** *Bioinformatics* 37:963. https://doi.org/10.1093/bioinformatics/btaa751 [page PubMed abstract]
  - A 5% cutoff "performs well" for mouse tissues.
  - For human tissues it "fails to accurately discriminate ... in 29.5% (13 of 44) tissues".
  - They also warn that omitting the filter may mislead.
- **Galow A-M et al. (2021).** Quality control in scRNA-Seq can discriminate pacemaker cells: the mtRNA bias. *Cell Mol Life Sci* 78:6585. https://doi.org/10.1007/s00018-021-03916-5 [page PMC8558157]
  - Quote: "only 3 out of 181 cells would pass the 5%-threshold" in the SAN cluster. They found 181 cells versus 200 in the original Goodyer annotation.
  - **Plan p.131 matches.** GSM3885058 was not checked because GEO was blocked.
- **valiDrops:** Kavaliauskaite G, Madsen JGS (2023). *NAR Genom Bioinform* 5:lqad101. https://doi.org/10.1093/nargab/lqad101 [page]
  - Fig. 5 uses datasets with induced death and sorted live/dead cells (O'Flanagan; Ordoñez-Rueda).
  - "there are dead cells that pass quality control".

## 15. Datasets and licences

- **pbmc_1k_v3** ("1k PBMCs from a Healthy Donor (v3 chemistry)") [page, via web.archive.org because the live page returned 429]:
  - 1,222 cells; NovaSeq; about 54,000 reads per cell; `--expect-cells=1000`; published 2018-11-19.
  - Statement: "licensed under the **Creative Commons Attribution 4.0** International (CC BY 4.0)".
  - File URLs return HTTP 200: `https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_{filtered,raw}_feature_bc_matrix.{tar.gz,h5}`. The filtered tar.gz is 9,610,650 bytes and the raw tar.gz is 33,963,757 bytes.
- **PBMC 3k** [page, archive]:
  - 2,700 cells; NextSeq 500; about 69,000 reads per cell; `--cells=3000`; published 2016-05-26; Cell Ranger 1.1.0 (v1 chemistry, GemCode barcodes).
  - **CC BY 4.0.**
  - `https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz` returns 200.
- **SeuratObject `pbmc_small`** [pkg]:
  - SeuratObject 5.4.0, licence MIT.
  - 80 cells × 230 features, "A subsetted version of 10X Genomics' 3k PBMC dataset". It includes precomputed `RNA_snn_res.1` groups (36/25/19), PCA and tSNE.
  - The underlying data is CC BY 4.0, so attribution to 10x is required.
- **Zheng GXY et al. (2017).** Massively parallel digital transcriptional profiling of single cells. *Nat Commun* 8:14049. https://doi.org/10.1038/ncomms14049 [xref]
  - **DuoClustering2018 1.31.0 `sce_full_Zhengmix8eq`** [pkg; ExperimentHub EH1532; hg19]. Package licence GPL (≥2).
  - Loaded object: **3,994 cells × 15,716 genes**. The Rd says 16,443 features, which does not match.
  - Labels (`phenoid`): b.cells 499, cd14.monocytes 600, cd4.t.helper 400, cd56.nk 600, memory.t 500, naive.cytotoxic 398, naive.t 499, regulatory.t 498.
  - Rd: "pre-sorted cell types ... combined into three artificial data sets ... The annotated cell type (obtained by pre-sorting of the cells) is used as the true cell label". QC removed cells more than 3 MADs low on log library size or log features.
  - **What the labels mean:** each label is the sorted source population. Each population was a **separate 10x capture**, mixed **in silico**. As a result:
    - Labels are confounded with capture and batch.
    - There are no cross-type doublets and no shared ambient profile.
    - The CD4 categories overlap biologically.
    - The exact sorting/enrichment method was not checked here.
  - **Licence:** the 10x pages for these sorted datasets show "CC BY 4.0". This comes only from a search snippet for the CD19+ B cells page; the page itself was **not fetched** (429).

---

## Version table (installed, read 2026-12-16) [pkg]

| Component | Version | | Component | Version |
|---|---|---|---|---|
| R | 4.6.2 (2026-10-29 ucrt) | | scDblFinder | 1.28.1 |
| Bioconductor | 3.24 | | sctransform | 0.4.3 |
| shiny | 1.16.0 | | Seurat | 6.0.1 |
| Matrix | 1.7.6 | | SeuratObject | 5.4.0 |
| uwot | 0.2.5 | | glmGamPoi | 1.26.0 |
| igraph | 2.3.4 | | scry | 1.26.0 |
| irlba | 2.4.1 | | FNN | 1.1.4.1 |
| plotly | 4.12.1 | | BiocNeighbors | 2.8.0 |
| SingleR | 2.16.0 | | bluster | 1.24.0 |
| celldex | 1.24.0 (refs "2024-02-26") | | DuoClustering2018 | 1.31.0 |
| scran | 1.42.0 | | TENxPBMCData | 1.32.0 |
| scuttle | 1.24.0 | | decontX | **not installed** |
| SoupX | 1.6.2 | | Python (venv) | 3.14.7 |
| celda | 1.30.1 | | celltypist | 1.7.1 |
| scanpy | 1.13.1 | | scikit-learn | 1.10.0 |
| numpy | 2.5.5 | | anndata | 0.14.0 |
| scipy | 1.18.1 | | pandas | 3.1.2 |

## Plan statements that need correction or a caveat (summary)

1. **p.44:** the cited scDblFinder version is 1.24.7, but **1.28.1** is installed. The effective `dbr.sd` default is 0.5·dbr + 0.025, not the documented 40% of dbr.
2. **p.101:** cites irlba 2.3.7; **2.4.1** is installed.
3. **p.103:** cites igraph 2.3.3; **2.3.4** is installed.
4. **p.64/103:** selecting modularity explicitly is required. **The igraph default objective is CPM**, which gives singletons on graphs with weights below 1.
5. **p.102/103:** the uwot `min_dist` default is **0.01**, so set 0.1 explicitly. The graph that `umap()` optimizes, and its `fgraph`, are pruned at w < max(w)/n_epochs, and n_epochs drops from 500 to 200 above 10,000 cells. Take the "before layout pruning" graph from `similarity_graph()` or from `n_epochs=0`.
6. **p.46:** the SoupX prior mode of 0.05 is correct. The prior's actual SD is about 0.34, not `priorRhoStdDev=0.1`.
7. **p.65/96:** CellTypist drops model genes that are missing from the query instead of treating them as zero. It clips z-scores only above 10. Its input check only warns.
8. **p.99:** the Pearson-residual clip is ±√(number of cells) in scanpy, sctransform and Lause et al. Seurat `SCTransform` uses ±√(cells/30).
9. **p.130 (Zenodo):** the record linked is version 3 (2026). The paper used v1 (10.5281/zenodo.7328632).
10. **p.133:** the Vaeda Table 2 figures could not be verified. Xi & Li's abstract names DoubletFinder as most accurate.
11. **Handbook vs package:** the scDblFinder `.ratio` column is absent from the default output in 1.28.1 (local run).
12. **DuoClustering2018:** the Rd says 16,443 features, but the object has 15,716. **celldex HPCA:** the metadata says 38/169 labels, but the data has 36/157.
