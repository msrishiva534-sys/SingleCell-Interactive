# How closely does the classroom follow the research methods?

Checked 2026-12-14 against primary sources: package source on GitHub, official docs,
and sc-best-practices.org. The spec is `Bob-and-Joe-single-cell-software-plan.pdf`
(35 pages) and the contract is `docs/API.md`. Package versions read: SoupX 1.6.2 (master),
scDblFinder 1.29.1 (devel) and 1.28.1 (Bioconductor release vignette), scuttle 1.23.2 (master),
Seurat 6.0.1 (main; the v5 layer API is unchanged), R stats (r-source trunk).

The following items were verified in an earlier pass and were not re-checked here. The handbook
QC uses unscaled `median_abs_deviation`, 5 MADs on log1p total, log1p genes and pct top-20, plus
the logit MT fraction `(mt+1)/(total+2)` with 3 MADs (upper) AND `pct_mt > 8`. scuttle
`isOutlier` uses log2, `stats::mad` with 1.4826 and strict comparisons. SoupX `soupRange = c(0,100)`
excludes the endpoints. Seurat LogNormalize uses count/total x 1e4 followed by log1p. The
handbook's shifted log uses L = median total.

Verdict key: **Confirmed** = the spec matches the tool. **Differs** = the tool or a cited source
does something else. **Unclear** = the sources disagree or cannot settle it.

---

## 1. SoupX `estimateSoup`: how the soup profile is computed

**Claim (PDF p.14):** "Pool counts before dividing so a droplet with more captured molecules
contributes proportionally more evidence." 37 red / 74 pooled counts = 50%.

**Verdict: Confirmed.** The profile is the pooled ratio (gene row sums over the selected droplets,
divided by their grand total). It is not the mean of per-droplet fractions.

**Source:** https://raw.githubusercontent.com/constantAmateur/SoupX/master/R/estimateSoup.R

```r
w = which(sc$nDropUMIs > soupRange[1] & sc$nDropUMIs < soupRange[2])
sc$soupProfile = data.frame(row.names=rownames(sc$tod),
                            est = rowSums(sc$tod[,w,drop=FALSE])/sum(sc$tod[,w]),
                            counts = rowSums(sc$tod[,w,drop=FALSE]))
```

`nDropUMIs` is `colSums(tod)` of the raw (unfiltered) droplet table
(https://raw.githubusercontent.com/constantAmateur/SoupX/master/R/classFunctions.R:
`out$nDropUMIs = colSums(tod)`). `SoupChannel()` calls `estimateSoup()` with its defaults
when `calcSoupProfile=TRUE`.

In the practice run, a per-droplet average would give red = mean(6/12, 10/23, 4/8, 17/31) =
0.495 instead of 0.500. Here the two numbers are close. In general they are not.

**What the app should say:** "SoupX adds up each gene's counts across all the low-count droplets
and divides by their combined total. Big droplets count for more. We do the same: 37 red out of
74 pooled counts."

`soup_profile()` in API.md matches this.

---

## 2. SoupX contamination fraction (one-marker logic, PDF pp.15-16)

**Claim:** rho = (observed marker counts in non-expressing cells) / (soup share of marker x total
counts of those cells). The PDF and API.md compute it as `attributed / share / group_total`.

**Verdict: Confirmed (formula).** One mechanism differs: SoupX has no "owned marker counts"
term (see below).

**Source:** https://raw.githubusercontent.com/constantAmateur/SoupX/master/R/calculateContaminationFraction.R

```r
sFrac = sum(sc$soupProfile[tgts,'est'])          # soup share of the marker gene set
cnts = as.matrix(sc$toc[tgts,w,drop=FALSE])       # w = cells flagged as non-expressing
... counts=colSums(cnts)
df$nUMIs = sc$metaData[df$cells,'nUMIs']          # each cell's total counts
df$expSoupCnts = df$nUMIs * df$soupFrac
sc$fit = glm(counts ~ 1,family=poisson(),offset=log(expSoupCnts),data=df)
sc = setContaminationFraction(sc,exp(coef(sc$fit)),forceAccept=forceAccept)
```

An intercept-only Poisson GLM with offset log(E_i) has the maximum-likelihood solution
exp(b) = sum(observed) / sum(expected). So SoupX's rho = (pooled observed marker counts) /
(soup share x pooled total counts). This equals the PDF's `(attributed / share) / group_total`:
10 / (0.5 x 100) = 10 / 0.5 / 100 = 0.20.

The documentation states the key assumption: "any expression from a gene set in cell marked as a
'non-expressor' for that gene set, must be derived from the soup."

`autoEstCont` (https://raw.githubusercontent.com/constantAmateur/SoupX/master/R/autoEstCont.R)
first sums cells within each cluster. It then computes `rhos = obsCnts/expCnts` with
`expCnts = outer(ssc$soupProfile$est, ssc$metaData$nUMIs)` for each marker x cluster pair. It
combines these estimates with gamma-prior posteriors (`priorRho=0.05`, `priorRhoStdDev=0.10`) and
reports the posterior mode, restricted to `contaminationRange=c(0.01,0.8)`. This matches the PDF
statement on p.16 that SoupX "combines evidence from many marker and cell-group pairs into a
global estimate."

**Where the classroom differs:** SoupX never subtracts an assumed number of "owned" marker counts.
It decides which cells count as non-expressors (`useToEst`, usually from
`estimateNonExpressingCells`) and treats all of their marker counts as soup. The PDF's "assumed
owned orange" slider is a teaching device that shows the same sensitivity, not a SoupX parameter.

**What the app should say:** "SoupX picks cells that should not make this gene and assumes every
copy they contain came from the soup. Contamination = observed marker counts / (marker's share of
the soup x those cells' total counts). Our 'owned orange' slider asks what happens if that
assumption is partly wrong. SoupX itself handles this by choosing which cells to trust."

---

## 3. SoupX `adjustCounts`: method, fractional output, non-negativity

**Claims:** The default method is "subtraction". Output can be fractional (`roundToInt` defaults
to FALSE). Counts are never negative.

**Verdict: Confirmed on all three.**

**Source:** https://raw.githubusercontent.com/constantAmateur/SoupX/master/R/adjustCounts.R

```r
adjustCounts = function(sc,clusters=NULL,method=c('subtraction','soupOnly','multinomial'),roundToInt=FALSE,...)
```

- Default method: `match.arg(method)` selects the first entry, `'subtraction'`. The docs say it
  "should almost always be left at the default ('subtraction')".
- Fractional output: with `roundToInt=FALSE`, no rounding happens. With `TRUE`, SoupX uses
  stochastic rounding: `out@x = floor(out@x)+rbinom(length(out@x),1,out@x-floor(out@x))`.
  Note that the handbook itself calls `adjustCounts(sc, roundToInt = TRUE)`.
- Never negative: each cell's expected soup total `nUMIs * rho` is spread over genes by
  `alloc(expSoupCnts[e], out[,e], soupFrac)`
  (https://raw.githubusercontent.com/constantAmateur/SoupX/master/R/utils.R). In `alloc`, the
  observed count of each gene is the upper limit (`bucketLims`) on what can be removed from it.
  A gene that runs out is set to exactly its observed value, and the remainder is passed on to
  the other genes ("redistributes any 'unused' counts"). Afterwards only positive entries are
  kept (`w = which(out@x>0)`).
- Without clusters, SoupX warns: "You will almost certainly get better results if you cluster
  data first."

**Check against the classroom (PDF p.17):** Running SoupX's `alloc` logic on Amy (red 2, orange 1,
seven others at 1; soup = 50% red / 50% orange; rho = 0.2; nUMIs = 10) removes exactly 1 red and
1 orange. The adjusted total is 8. The PDF result is what SoupX's subtraction would produce.

Real SoupX applies the correction to every cell in the channel, not just Amy. Under the same
settings, Bob (red 2, no orange) would lose 1.2 red and keep 0.8. That is a fractional count, and
the whole 20% of his total comes off red because orange is empty. The PDF's "Amy only" toggle is
a classroom simplification.

**What the app should say:** "SoupX removes each cell's expected soup (total x contamination
fraction), split across genes by the soup recipe. It never removes more than a gene actually
has, so counts cannot go below zero. Its default output can be fractional, such as 0.8 of a
pencil. We only correct Amy, to keep the story simple. SoupX corrects every cell."

---

## 4. scDblFinder: how artificial doublets are made, `ratio`, `score`

**Claim A (handbook):** "scDblFinder randomly selects two droplets and creates artificial doublets
from those by averaging their gene expression profiles."

**Verdict: Differs.** scDblFinder sums the counts by default. Only a subset of the artificial
doublets is halved (which is equivalent to averaging) and Poisson-resampled.

**Source:** https://raw.githubusercontent.com/plger/scDblFinder/devel/R/getArtificialDoublets.R

```r
getArtificialDoublets <- function( x, n=3000, clusters=NULL, resamp=0.25,
                                   halfSize=0.25, adjustSize=0.25, propRandom=0.1, ...
# createDoublets():
  # sum every pair in the input order ...
  x1 <- x[,dbl.idx[,1],drop=FALSE]+x[,dbl.idx[,2],drop=FALSE]
  ...
  if(halfSize>0){
    wAd <- sample.int(npairs, size=ceiling(halfSize*npairs))
    if(length(wAd)>0)    x[,wAd] <- x[,wAd]/2
  }
```

The `halfSize` parameter is documented as "whether to half the library size of doublets (instead
of just summing up the cells)". The Bioconductor vignette
(https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html,
section 1.3.3) says: "A proportion of the doublets will simply use the sum of counts of the
composing cells, while the rest will undergo a library size adjustment and poisson resampling."

In the default random mode (`clusters=NULL`), about 75% of artificial doublets are plain sums,
and about 25% are halved and then Poisson-resampled. Only cells between the 5th and 95th
library-size percentiles are used (`trim.q`). With clusters, `adjustSize` additionally reweights
about 25% of pairs and rescales them to the summed library size.

**Claim B (PDF pp.18-19):** "copy the two columns and add them row by row". scDblFinder "creates
artificial mixtures. It compares real profiles with artificial ones in a space that summarizes
expression patterns ... A classifier also considers other features." Also: "A real doublet can
also capture fewer counts than the sum of two separately measured cells." A local share of 3/5
"is neither the program's final score nor a 60% probability".

**Verdict: Confirmed.** Summing is scDblFinder's base construction. The vignette (1.3.4-1.3.5)
says a new PCA is run on real and artificial cells together, kNN features are gathered, and
"gradient boosted trees [are] trained on the kNN-derived properties along with a few additional
features (e.g. library size, number of non-zero features, ... cxds score)". The "fewer counts"
caveat matches the `halfSize`/`adjustSize` options.

**Claim C: meaning of `scDblFinder.score` and `scDblFinder.ratio`.**

- `scDblFinder.score`: **Confirmed.** The vignette calls it "the final doublet score". It comes
  from the classifier and "can be interpreted as a probability". The call (`scDblFinder.class`)
  uses a threshold that balances misclassification against the expected doublet rate
  (`dbr.per1k=0.008`, i.e. about 0.8% per 1000 cells). It is not a fixed 0.5 cutoff.
- `scDblFinder.ratio`: **Unclear.** The vignette and handbook describe it as "the proportion of
  the KNN that are doublets". In the current source
  (https://raw.githubusercontent.com/plger/scDblFinder/devel/R/scDblFinder.R), the ratio is only
  computed under per-k names: `d[[paste0("ratio.k",ki)]] <- rowSums(knn$type[,seq_len(ki)])/ki`.
  The function that copies results to colData looks for a column named exactly `"ratio"`
  (`fields <- c("sample","cluster","class","score","ratio","weighted", ...)`, then
  `if(!is.null(d[[f]]))`). No plain `ratio` column was found in versions from 2021 to 2026. A
  column `ratio=rowSums(knn$type)/max(k)` existed in the 2020 version. So `scDblFinder.ratio`
  may be missing from current output, while `scDblFinder.weighted` (distance-weighted doublet
  share) is present. This was not run, because scDblFinder is not installed here.

**What the app should say:** "scDblFinder builds fake doublets mostly by adding two real cells'
counts. Some are shrunk to half size, because real doublets often capture fewer molecules. It
then looks at each real cell's nearest neighbours. Many fake doublets nearby is one clue among
several that a classifier turns into a score from 0 to 1." Do not say "averaging". Do not rely on
a `scDblFinder.ratio` column existing. Use `.score` and `.class`, and optionally `.weighted`.

---

## 5. 10x Matrix Market (MEX) format

**Claims (PDF p.5, p.28; API.md):** sparse coordinates; `(1, 1, 2)` = first gene, first bag,
count 2; `features.tsv.gz` has id, name and type; "Filtered" means already-selected likely cells;
a filtered matrix cannot supply the empty pool.

**Verdict: Confirmed.**

**Sources:**
- 10x Cell Ranger MEX page. The live page returned HTTP 429, so this was read through the archive
  copy:
  https://web.archive.org/web/2025/https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-outputs-mex-matrices
  - Unfiltered: "Contains every barcode from the fixed list of known-good barcode sequences that
    has at least one read. This includes background and cell-associated barcodes."
    (`outs/raw_feature_bc_matrix/`)
  - Filtered: "Contains only detected cell-associated barcodes." (`outs/filtered_feature_bc_matrix/`)
  - features.tsv.gz: "the feature ID and name are stored in the first and second column ... The
    third column identifies the type of feature, which will be one of Gene Expression, Antibody
    Capture, CRISPR Guide Capture, Multiplexing Capture, or CUSTOM". The example has no header
    row. Barcodes carry a `-1` style suffix.
  - "Prior to Cell Ranger 3.0 ... genes.csv has been replaced by features.csv.gz ... and the
    matrix and barcode files are now gzipped." (Older output uses an uncompressed 2-column
    `genes.tsv`.)
- 10x KB: https://kb.10xgenomics.com/s/article/115000794686-How-is-the-MEX-format-used-for-the-gene-barcode-matrices
  "The index in the MEX file is 1-based." Example: `154 1 21` = gene on line 154, barcode on line
  1, UMI count 21.
- Cell Ranger writer, https://raw.githubusercontent.com/10XGenomics/cellranger/main/lib/python/cellranger/matrix.py
  (`save_mex`):
  ```python
  stream.write(f"%%MatrixMarket matrix {rep} {field} {symmetry}\n".encode())   # coordinate integer general
  ... stream.write(b"%")  # comment line: metadata_json: {...}
  stream.write(b"%i %i %i\n" % (rows, cols, self.m.nnz))
  # write row, col, val in 1-based indexing, iterating the CSC by column.
  ```
  The header is `%%MatrixMarket matrix coordinate integer general`. Next come one or more `%`
  comment lines (Cell Ranger writes `%metadata_json: ...`), then `rows cols nnz`, then entries
  ordered by column (barcode). A real header from SoupX's toy 10x data:
  `%%MatrixMarket matrix coordinate integer general` / `226 62 3683`.
- NIST spec: https://math.nist.gov/MatrixMarket/formats.html ("Indices are 1-based, i.e. A(1,1)
  is the first element"; field may be real, complex, integer or pattern).

**What the app should say:** "matrix.mtx lists only the non-zero squares, one per line as
gene-row, barcode-column, count. Counting starts at 1, not 0. features.tsv.gz gives each row's
ID, name and type. barcodes.tsv.gz names the columns. 'Filtered' keeps only barcodes Cell Ranger
called cells. 'Raw' keeps every barcode with at least one read, including empty droplets, which
SoupX needs."

Implementation note for `read_counts_mex`: skip all `%` comment lines, not just the first. Accept
`integer` (and `real` only if the values are whole numbers). Treat features without a third
column (pre-3.0 `genes.tsv`) as unknown type. Do not guess "Gene Expression" silently.

---

## 6. R `stats::mad` constant

**Claim (PDF p.9, API.md):** the default constant is 1.4826; `mad(x, constant = 1)` gives the
unscaled MAD.

**Verdict: Confirmed.**

**Source:** https://raw.githubusercontent.com/wch/r-source/trunk/src/library/stats/R/mad.R

```r
mad <- function(x, center = median(x), constant = 1.4826, na.rm = FALSE, low = FALSE, high = FALSE)
    constant * ... median(abs(x - center))
```

From mad.Rd: "The actual value calculated is `constant * cMedian(abs(x - center))`". "The default
`constant = 1.4826` (approximately `1/qnorm(3/4)`) ensures consistency, i.e. E[mad] = sigma for
normal data." The help example `mad(c(1:9), constant = 1)` returns 2.

Classroom: the unscaled MAD on ln(1+T) is 0.262364, giving 5-MAD bounds 0.990764 to 3.614406.
With 1.4826, the MAD is 0.388981 and the bounds are 0.3577 to 4.2475. So scuttle's
`isOutlier(nmads=5)` is equivalent to about 7.4 unscaled MADs.

**What the app should say:** "R's mad() multiplies by 1.4826 unless you set constant = 1. The
handbook (Python) uses the plain, unscaled MAD, so we do too. A Bioconductor workflow using
scuttle uses the scaled version, which makes '5 MADs' about 50% wider."

---

## 7. scuttle `librarySizeFactors` / `logNormCounts`

**Claim to explain:** how a Bioconductor workflow differs from the PDF's ln(1 + count/total x 60).

**Verdict: Confirmed.** scuttle centers size factors to a mean of 1 and uses log2(x + 1).

**Sources:**
- https://raw.githubusercontent.com/LTLA/scuttle/master/R/librarySizeFactors.R
  ```r
  lib.sizes <- colSums(x)
  lib.sizes/mean(lib.sizes)
  ```
  "Library sizes are converted into size factors by scaling them so that their mean across cells
  is unity. This ensures that the normalized values are still on the same scale as the raw counts."
- https://raw.githubusercontent.com/LTLA/scuttle/master/R/logNormCounts.R: defaults
  `transform="log", pseudo.count=1, center.size.factors=TRUE`.
- https://raw.githubusercontent.com/LTLA/scuttle/master/R/normalizeCounts.R
  ```r
  norm_exprs <- t(t(x) / size.factors)
  ... norm_exprs <- log1p(norm_exprs)/log(2)      # = log2(x/sf + 1)
  ```
  "If `center.size.factors=TRUE`, size factors are centred at unity" and "the pseudo-count can
  actually be interpreted as a *count*".
- All three functions now emit `.Deprecated(...)` in favor of the **scrapper** package
  (`scrapper::centerSizeFactors`, `scrapper::normalizeRnaCounts.se`). They still work.

Classroom equivalent: the effective target is the mean retained total, 80/7 = 11.43, not 60, and
the log is base 2. Bob: size factor 6/11.43 = 0.525, red 2/0.525 = 3.81, log2(4.81) = 2.27. Joe
gets the same value, so the tie survives. The PDF gives ln(21) = 3.04. Sam: 2.09 (PDF 2.90).
Tess: 0.86 (PDF 1.67).

**What the app should say:** "Bioconductor (scuttle) divides each cell by its total relative to
the average cell, so the target is the mean depth, not 60, and then takes log2(x + 1). Seurat
uses a target of 10,000 and the natural log. The handbook uses the median depth and the natural
log. Bob and Joe tie under every one of these, but the plotted numbers differ."

---

## 8. Seurat v5 layers and `ScaleData`

**Claim (PDF p.2):** "Seurat can perform scaling and log transformation together."

**Verdict: Confirmed, but the wording is ambiguous.** `NormalizeData(method="LogNormalize")`
scales each cell to a common total and takes log1p in one call. In Seurat's own vocabulary,
however, "scaling" means `ScaleData`, a separate per-gene z-score step.

**Sources:**
- https://raw.githubusercontent.com/satijalab/seurat/main/R/preprocessing5.R
  ```r
  LogNormalize.default ...  xnorm <- log1p(x = x / sum(x) * scale.factor)   # scale.factor = 1e4
  NormalizeData.StdAssay <- function(object, normalization.method = 'LogNormalize',
      scale.factor = 1e4, margin = 1L, layer = 'counts', save = 'data', ...)
  ScaleData.StdAssay <- function(object, features = NULL, layer = 'data', ...,
      do.scale= TRUE, do.center = TRUE, scale.max = 10, ..., save = 'scale.data', ...)
    features <- features %||% VariableFeatures(object = object)
  ```
  The layer flow is `counts` -> NormalizeData -> `data` -> ScaleData -> `scale.data`. By default
  ScaleData uses only the variable features, and falls back to all features if none are set.
- https://raw.githubusercontent.com/satijalab/seurat/main/R/generics.R: "Setting center to TRUE
  will center the expression for each feature by subtracting the average expression for that
  feature. Setting scale to TRUE will scale ... by dividing the centered feature expression
  levels by their standard deviations".
- https://raw.githubusercontent.com/satijalab/seurat/main/R/preprocessing.R: "@param scale.max
  Max value to return for scaled data. The default is 10. Setting this can help reduce the effects
  of features that are only expressed in a very small number of cells."
- https://raw.githubusercontent.com/satijalab/seurat/main/src/data_manipulation.cpp: the SD uses
  n - 1 (`variance / (cols - 1)`). The clip is **upper only**:
  `inline double clip_scale_value(double value, double scale_max) { if (value > scale_max) return scale_max; return value; }`
  Negative z-scores are not clipped at -10.
- Layer access (https://satijalab.org/seurat/articles/seurat5_essential_commands):
  `pbmc[["RNA"]]$counts`, `LayerData(pbmc, assay = "RNA", layer = "counts")`, and
  `GetAssayData(... layer = "counts")` ("use 'layer' instead of 'slot'").

**What the app should say:** "In Seurat, NormalizeData does our 'scale to a common total, then
log1p' in one step: count / cell total x 10,000, then ln(1 + x). It stores the result in the
`data` layer and leaves `counts` untouched. ScaleData is a different step. It turns each gene into
a z-score across cells (subtract the mean, divide by the SD), caps values above 10, and stores
them in `scale.data` for PCA. SingleCell Interactive stops before z-scoring."

Suggested PDF edit: "Seurat's NormalizeData can rescale each cell and log-transform in one step."

---

## 9. Other claims and the worked arithmetic (PDF pp.4-34)

The arithmetic was recomputed with Python (`python -I`) from the page-4 matrix. Every value on
pages 4-34 that was checked matches to the printed precision. These include: totals, nnz (98, 77,
63, 62), all logs, medians, MADs and bounds (p.9, p.11, p.12, p.13), MT log-odds and distances,
top-5 shares, the soup shares (37/74, 22/74 = 0.595, 20/43 = 46.51%), Class A (100 counts, 10
orange; 20/16/12/8/4/0%), scaled and logged values (20, 17.1429, 7.5, 4.2857; ln 21 =
3.044522438; 2.1401, 2.5649, 2.8983, 1.6650), the medians 9 and 8 and 8/3, ln(61) = 4.1109, the
sum of logs 8.8764, the Nora ratio 40/10, the Sam distance 21.618, the raw Bob-Joe distance
3.606, and the pseudobulk sums.

### 9a. Arithmetic or attribution error, p.13

**Claim:** "The fifth logged gene count is Mia's ln(9) = 2.197225. The fifth absolute distance is
**Sam's** 0.287682."

**Verdict: Differs (wrong bag named; the value is right).** Sorted distances on ln(1+G): Mia
0.0000, Amy 0.1054, Lee 0.1054, Sam 0.2513, **Bag X 0.2877**, Bob 0.8109, Joe 0.8109, Tess
1.0609, Nora 1.0986. The fifth is **Bag X's** 0.287682. Sam's own distance is 0.2513, as the p.13
table itself shows. The next sentence, "again Sam's", should read "this time Sam's". For the
top-5 shares, Sam is fifth at 23.2143, which is correct.

**What the app should say:** generate this sentence from the computed ranking rather than from
hard-coded text.

### 9b. Handbook wording on doublets: "averaging"

See item 4. **Differs** from scDblFinder's source, which sums counts by default. The PDF's
"add them row by row" is the accurate version. If the app quotes the handbook, add a note.

### 9c. Step order: ambient correction before doublet detection

**Context:** the PDF and the handbook both run QC, then SoupX, then scDblFinder (the handbook runs
scDblFinder "on the SoupX-corrected counts").

**Verdict: Unclear (not settled in the field).** The scDblFinder vignette (1.5.12) says "Further
quality filtering should be performed downstream of doublet detection". It also says "a recent
study indicates that prior decontamination (especially with DecontX) decreases the accuracy of
doublet identification, so this should be avoided (this was instead not much of a problem with
cellbender)." The handbook itself says "Whether it should run before or after ambient RNA
correction is unsettled."

**What the app should say:** "Tools disagree on the order of these steps. scDblFinder's authors
suggest finding doublets before heavy QC filtering and before decontamination. The classroom
order is for teaching."

### 9d. "Seurat can perform scaling and log transformation together" (p.2)

See item 8. Confirmed, but the wording should be clarified.

### 9e. SoupX applies to the whole channel (p.17)

The PDF's Amy-only correction matches SoupX's per-cell arithmetic exactly (see item 3). In SoupX
the same rho and soup profile apply to every cell, so other cells would also change, sometimes to
fractional values. The PDF already says "In real data use a validated correction method across
the capture." Keep that sentence visible beside the toggle.

### 9f. Minor notes (no change needed)

- p.9: "A value equal to either bound passes" matches the handbook (`<` / `>`).
- p.12: "With 25 features, 20 would capture all counts for eight candidates and 3 + 2 + 18 = 23 of
  28 for Tess. Eight identical shares give a MAD of zero." Verified: eight candidates have 20 or
  fewer detected genes, so their 100% shares give a median of 100 and a MAD of 0.
- p.14: C, D, F and G (12, 23, 8, 31) are all strictly inside (0, 100). A, B and E are excluded.
  With (0, 25), G (31) drops. Verified.
- API.md: `mt_logodds = log((mt + 1) / (other + 1))` equals logit((mt+1)/(total+2)).
  `estimate_contamination` is algebraically identical to SoupX's ratio (item 2).

---

## Explainer text for the app

### Ambient RNA (SoupX)

When cells are prepared, some break open and spill RNA into the surrounding liquid (the "soup").
Every droplet catches a little of it, so a cell's counts can include molecules that were never
its own. SoupX estimates the soup's recipe from near-empty droplets. In the real tool those are
droplets with between 0 and 100 counts, pooled together. It then estimates what fraction of each
cell is soup by measuring a gene in cells that should not make it, and subtracts each cell's
expected share without ever going below zero. In the classroom we use one marker and correct only
Amy. Real SoupX combines many markers and cell groups, corrects every cell in the capture, and can
leave fractional counts.

### Doublets (scDblFinder)

Sometimes two cells land in one droplet and their RNA is counted under a single barcode. That
"bag" looks like one big or oddly mixed cell. scDblFinder makes fake doublets, mostly by adding two
real cells' counts and sometimes shrinking the result to half size. It then checks whether each
real cell sits among many fakes in a simplified expression map. A trained classifier combines that
with other clues, such as total counts and genes detected, into a score from 0 to 1, and then sets
a cutoff. Our classroom builds one doublet by hand so the answer is known. Real detection is
probabilistic, works within one capture, and struggles when the two cells are the same type (like
Bob and Joe).

### QC with MADs

To decide whether a bag is unusual, we compare it with the typical bag rather than a fixed number.
We take the median, then the median of each bag's distance from it (the MAD), and flag bags more
than 5 MADs away. Totals and gene counts are logged first. Mitochondrial share needs both a high
log-odds (3 MADs) and more than 8%. This follows the sc-best-practices handbook, which uses the
plain MAD. R's mad() and Bioconductor's scuttle multiply it by 1.4826 by default, which widens the
limits. A flag means "look closer", not "bad cell": rare or very active cells can be outliers too.

### Normalization

Bob has 2 red out of 6 and Joe has 4 red out of 12, so they used red for the same share of what
was captured. Normalization divides each count by the bag's total and multiplies by a common
target, so bags captured at different depths can be compared. We use a target of 60 so the
arithmetic is easy. Seurat uses 10,000, the handbook uses the median total, and Bioconductor uses
the mean total. The result is a share, not a molecule count. It cannot tell you whether Joe's cell
really made more RNA or was simply captured better.

### log1p

After scaling, we take ln(1 + x) of each value. Zero stays zero, the order never changes, and big
values are squeezed together while small differences stay visible: 0 to 1 moves 0.69, but 20 to
21 moves only 0.05. Seurat also uses the natural log. Bioconductor's scuttle uses log2(x + 1), so
its numbers are smaller but rank the same. The log of a sum is not the sum of the logs. Keep the
original total if you ever want to undo the steps and get back to Bob's 2 red pencils.
