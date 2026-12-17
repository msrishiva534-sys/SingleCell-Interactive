# Cell typing against independent sort labels (Zheng et al. 2017)

Generated 2026-12-16 03:16 by `Rscript tools/evaluate_zheng.R`. Data: DuoClustering2018 `sce_full_Zhengmix8eq`, 3994 cells, 8 FACS-sorted populations, all from one donor.

Precision and recall are computed after an explicit coarse mapping (`pl_suggest_coarse`, the app default). Sorted T-cell subsets are pooled to `T cell` because the coarse vocabulary has no CD4/CD8 split.
Limits: one donor, so donor hold-out is impossible. Each sorted population was a separate 10x capture mixed in silico, so labels are confounded with capture, and there are no cross-type doublets or shared ambient RNA. Sorted populations are cleaner than a real sample. CellTypist's training data overlap with these cells is unknown; Monaco and HPCA are bulk references with no cell overlap.
This is evidence about these sorted cells, not about your sample.

### SingleR 2.16.0 · MonacoImmuneData · main labels

Matched tissue: sorted blood immune populations, bulk RNA-seq.

Coverage (called, not Unknown): 99.6% · rejected: 0.4% · correct among called and mapped: 97.4%

| Sorted class (coarse) | Cells | Called | Predicted as class | Correct | Precision | Recall | Rejected | No mapping |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| B cell | 499 | 499 | 506 | 499 | 98.6% | 100.0% | 0 | 0 |
| Monocyte / macrophage | 600 | 597 | 514 | 514 | 100.0% | 85.7% | 3 | 0 |
| NK / ILC | 600 | 594 | 585 | 583 | 99.7% | 97.2% | 6 | 0 |
| T cell | 2295 | 2290 | 2293 | 2282 | 99.5% | 99.4% | 5 | 0 |

### SingleR 2.16.0 · HumanPrimaryCellAtlasData · main labels

Intentionally mismatched reference: mostly cultured primary cells, microarray. Expect lower precision for subsets it lacks.

Coverage (called, not Unknown): 99.5% · rejected: 0.5% · correct among called and mapped: 99.1%

| Sorted class (coarse) | Cells | Called | Predicted as class | Correct | Precision | Recall | Rejected | No mapping |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| B cell | 499 | 498 | 519 | 498 | 96.0% | 99.8% | 1 | 0 |
| Monocyte / macrophage | 600 | 598 | 577 | 577 | 100.0% | 96.2% | 2 | 0 |
| NK / ILC | 600 | 596 | 593 | 589 | 99.3% | 98.2% | 4 | 0 |
| T cell | 2295 | 2283 | 2279 | 2274 | 99.8% | 99.1% | 12 | 0 |

### CellTypist 1.7.1 · CellTypist Immune_All_High v2

Best-match mode, no majority voting. CellTypist has no Unknown call here, so every cell receives a label.

Coverage (called, not Unknown): 100.0% · rejected: 0.0% · correct among called and mapped: 98.1%

| Sorted class (coarse) | Cells | Called | Predicted as class | Correct | Precision | Recall | Rejected | No mapping |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| B cell | 499 | 499 | 504 | 499 | 99.0% | 100.0% | 0 | 0 |
| Monocyte / macrophage | 600 | 600 | 541 | 541 | 100.0% | 90.2% | 0 | 1 |
| NK / ILC | 600 | 600 | 598 | 590 | 98.7% | 98.3% | 0 | 1 |
| T cell | 2295 | 2295 | 2293 | 2284 | 99.6% | 99.5% | 0 | 1 |

### CellTypist 1.7.1 · CellTypist Immune_All_Low v2

Best-match mode, no majority voting. CellTypist has no Unknown call here, so every cell receives a label.

Coverage (called, not Unknown): 100.0% · rejected: 0.0% · correct among called and mapped: 96.8%

| Sorted class (coarse) | Cells | Called | Predicted as class | Correct | Precision | Recall | Rejected | No mapping |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| B cell | 499 | 499 | 520 | 498 | 95.8% | 99.8% | 0 | 0 |
| Monocyte / macrophage | 600 | 600 | 521 | 517 | 99.2% | 86.2% | 0 | 0 |
| NK / ILC | 600 | 600 | 595 | 588 | 98.8% | 98.0% | 0 | 0 |
| T cell | 2295 | 2295 | 2274 | 2260 | 99.4% | 98.5% | 0 | 4 |

### Held-out type (D05): Monaco without `B cells`, queried with the sorted B cells

Reference loaded through the plain-text local-reference path (94 samples, 9 labels, B cells removed).
Of 499 sorted B cells, 24 were pruned to Unknown. The rest received a label the reference does contain:

| Assigned label | Cells |
|---|---:|
| Dendritic cells | 420 |
| Progenitors | 55 |
| Unknown | 24 |

SingleR delta.next (gap between the best and next label after fine-tuning), 10th / 50th / 90th percentile:

| Group | 10% | 50% | 90% |
|---|---:|---:|---:|
| Held-out B cells | 0.003 | 0.045 | 0.134 |
| Other sorted cells | 0.008 | 0.048 | 0.082 |

A forced match can look confident. Check MS4A1, CD79A and CD79B in Marker review before accepting a label for such a group.

