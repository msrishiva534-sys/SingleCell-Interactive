# Follow one bag from counts to UMAP

Open `SingleCell-Interactive.Rproj`. This companion runs separately from Shiny, on the original classroom with default QC and no edits. It ignores any current selections in the app.

In the **R console**, install any missing packages once.

```r
install.packages(c("Matrix", "jsonlite", "uwot"))
```

In the **Terminal** tab, run from the folder containing `SingleCell-Interactive.Rproj`.

```sh
Rscript --vanilla tools/trace_to_umap.R
```

Open **`trace-umap/umap.pdf`**. Why can Bob and Joe end up apart? Bob has 2 G01 pencils out of 6 and Joe has 4 out of 12. Both give 20 per 60, since `60 × 2/6 = 60 × 4/12 = 20`. The same equality holds for all their colors. Check their identical rows in `scores.csv`. UMAP optimizes a layout from a neighborhood graph, so identical profiles can occupy different positions. This separation alone provides no evidence for different cell types.

For another run, append a new folder name to the command. The script refuses to overwrite an existing folder.

## Check the arithmetic

| Open in the output folder | What to verify |
|---|---|
| `qc.csv`, `qc_limits.csv`, `retained_counts.csv`, `totals.csv` | Seven bags remain. Add each column across all 25 colors. The totals sum to `6 + 12 + 10 + 8 + 9 + 7 + 28 = 80`. |
| `deviance_terms.csv`, `deviance.csv` | For each gene, add the seven binomial deviance contributions. Rank by this sum and take the top six positive scores including ties. The ranking uses original counts. It can select mitochondrial genes or duplicate patterns. Compare G03 and G05. |
| `per60.csv`, `log1p.csv`, `standardized.csv` | For each selected gene, calculate `60 × count / full bag total`, then `ln(1 + result)`, then `(logged value − gene mean) / sample SD` across bags. |
| `loadings.csv`, `scores.csv`, `variance.csv` | Multiply each standardized gene value by its loading on a PC and sum the products. The first three PCs enter the distance calculation. Each variance fraction is the PC variance divided by the six standardized genes’ total variance, 6. |
| `neighbors.csv`, `umap.csv`, `umap.pdf` | Compare the three nearest other bags by Euclidean distance in those PCs with the final two-dimensional layout. The classroom breaks distance ties at ten decimal places by input order. |

Try reconstructing one edge in the **R console**.

```r
edges <- read.csv("trace-umap/neighbors.csv")
pair <- subset(edges, barcode == "Amy" & neighbor == "Sam")
forward <- with(pair, exp(-max(0, distance - rho) / sigma))
combined <- forward + pair$reverse - forward * pair$reverse
c(Amy_to_Sam = forward, Sam_to_Amy = pair$reverse,
  combined = combined, from_uwot = pair$graph)
stopifnot(abs(combined - pair$graph) < 1e-5)
```

Here `rho` is Amy’s nearest positive distance. The package adjusts the local scale `sigma` so her three outgoing weights sum to approximately `log₂(1 self + 3 others) = 2`. Sam has his own scale. The combined weight uses both directions. Very weak edges may be pruned, so `union` and the returned `graph` can differ for other pairs.

## Optional single-capture TSV

Use only if you have confirmed that each column is a called cell and the entries are uncorrected, unnormalized UMI counts. The first column must hold unique gene IDs and the header must identify the barcodes. Install `FNN` and `irlba` in R with `install.packages(c("FNN", "irlba"))`. In the Terminal, substitute the path to your tab-separated file and a new output folder.

```sh
Rscript --vanilla tools/trace_to_umap.R --called-tsv "counts.tsv.gz" my-trace
```

The switch records your input assumption. Integer counts alone cannot verify it. This script performs no cell calling, ambient RNA correction or doublet detection. It applies the app’s default QC with top-20 gene share and a case-insensitive `MT-` prefix. Check `qc.csv` and gene naming before interpreting the map. Missing prefix matches make mitochondrial QC unavailable.

The example uses a fixed target of 10,000, up to 2,000 positive-deviance genes plus ties, up to 30 PCs and up to 15 other neighbors. These are teaching choices. For this laptop exercise the limits are 10,000 input columns, 4,000 selected genes and 20 million entries in the selected block. The run needs at least five retained profiles and two independent PCs.

Real runs replace the classroom-only matrices with a sparse `selected_log1p.rds` (barcodes × selected genes). `umap.pdf` omits barcode labels. **Keep the output folder private** because the tables and R object retain identifiers. `run.txt` records the input checksum, settings and software versions. A fixed seed helps repeat the run, but PC signs and map positions can change across software versions.

Method references include [Townes et al. on binomial deviance](https://doi.org/10.1186/s13059-019-1861-6) and the [uwot parameter reference](https://jlmelville.github.io/uwot/reference/umap.html). The example was tested with uwot 0.2.4.
