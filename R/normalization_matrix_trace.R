# Link the one example shown in the arithmetic to the exact retained cell and
# gene. All coordinates are resolved on the server from a frozen map, never
# from an ID supplied by the browser or the independent global selection.
pl_map_entry <- function(run, map, index, order, block, method="raw") {
  if (!is.character(order) || length(order)!=1L || !order %in% c("file","genes","cells","both") ||
      !is.numeric(block) || length(block)!=1L || !is.finite(block) || block!=floor(block) ||
      block<1 || block>map$b^2 || !is.character(method) || length(method)!=1L)
    stop("Choose a block in this map.")
  m <- map$orders[[order]]
  if (is.null(index) || is.null(m$example) || !method %in% names(m$sums) ||
      length(index$cells)!=map$n || length(index$genes)!=map$genes)
    stop("Open the current count comparison again.")
  cells <- index$cells
  genes <- index$genes
  if (order %in% c("cells","both")) cells <- cells[index$cell_order]
  if (order %in% c("genes","both")) genes <- genes[index$gene_order]
  col_group <- (block-1L) %/% map$b + 1L
  row_group <- (block-1L) %% map$b + 1L
  positions <- function(counts, group) seq_len(counts[group]) + sum(head(counts, group-1L))
  cc <- cells[positions(m$cells,col_group)]
  gg <- genes[positions(m$genes,row_group)]
  ci <- cells[m$cellPosition[col_group]]
  gi <- genes[m$genePosition[block]]
  counts <- run$branch
  gene <- rownames(counts)[gi]
  id <- colnames(counts)[ci]
  if (!ci %in% cc || !gi %in% gg || !gene %in% rownames(run$raw) || !id %in% colnames(run$raw) ||
      !identical(unname(run$retained),colnames(counts)) ||
      counts[gi,ci]!=m$example[block] || run$raw[gene,id]!=m$example[block] ||
      sum(counts[,ci])!=m$depth[[col_group]][1L] || sum(counts[gi,index$cells])!=m$geneTotal[block])
    stop("The example is no longer linked to these counts. Open the current map again.")
  # Only the selected block is read. Cell totals and map totals have different
  # denominators, particularly for a sampled or fitted stencil.
  piece <- counts[gg,cc,drop=FALSE]
  total <- sum(piece)
  if (!identical(as.numeric(total),as.numeric(m$sums$raw[block])))
    stop("The selected block and count matrix do not match.")
  list(gene=gene, barcode=id, gene_row=gi, cell_column=ci,
       gene_group=row_group, cell_group=col_group, count=as.numeric(counts[gi,ci]),
       gene_total=m$geneTotal[block], cell_total=as.numeric(sum(counts[,ci])),
       total=as.numeric(total), map_cells=index$cells, map_genes=index$genes,
       columns=cc, rows=gg, gene_sums=as.numeric(Matrix::rowSums(piece)),
       cell_sums=as.numeric(Matrix::colSums(piece)), method=method,
       factor=if (method=="Active" && identical(map$active,"scran")) m$saved$factor[block],
       value=if (method=="Active") m$saved$value[block])
}

# Any positive divisor would return zero at an undetected gene. Check the
# divisor itself before reconstructing a pool, even when the saved log agrees.
pl_map_scran_match <- function(d, pool) {
  expected <- pool$factors[d$barcode]
  if (length(expected)!=1L || !is.finite(expected) || expected<=0 ||
      !identical(as.numeric(expected),as.numeric(d$factor)))
    stop("The saved scran factor changed. Open the current stencil again.")
  TRUE
}

pl_map_rows <- function(v, section) {
  run <- v$run
  d <- v$d
  counts <- run$branch
  if (section=="cells") {
    ids <- colnames(counts)[d$columns]
    return(data.frame(Barcode=ids, "Imported column"=match(ids,colnames(run$raw)),
      "Block counts"=d$cell_sums, "Selected gene"=as.numeric(counts[d$gene_row,d$columns]),
      "Cell total"=as.numeric(Matrix::colSums(counts[,d$columns,drop=FALSE])),check.names=FALSE))
  }
  if (section=="genes") {
    ids <- rownames(counts)[d$rows]
    return(data.frame(Gene=pl_source_gene(run,ids), "Imported row"=match(ids,rownames(run$raw)),
      "Block counts"=d$gene_sums, "Selected cell"=as.numeric(counts[d$rows,d$cell_column]),
      "Displayed cells"=as.numeric(Matrix::rowSums(counts[d$rows,d$map_cells,drop=FALSE])),check.names=FALSE))
  }
  values <- as.numeric(counts[,d$cell_column])
  nz <- which(values>0)
  ids <- rownames(counts)[nz]
  data.frame(Gene=pl_source_gene(run,ids), "Imported row"=match(ids,rownames(run$raw)), Counts=values[nz],
    "Running total"=cumsum(values[nz]), check.names=FALSE)
}

pl_map_entry_view <- function(v, ns) {
  d <- v$d
  n <- function(x) format(x, big.mark=",", trim=TRUE, scientific=FALSE)
  tagList(
    p(strong("Cell group ", d$cell_group," · gene group ", d$gene_group),
      " · ", n(length(d$columns)), " cells × ", n(length(d$rows)), " genes = ",
      n(length(d$columns)*length(d$rows)), " entries. Their counts add up to ", n(d$total), "."),
    pl_matrix_source(v$run, d$gene, d$barcode),
    tags$details(tags$summary("Why this gene and cell?"),
      p("The imported matrix has a row for each gene and a column for each cell. The map draws cells down and genes across. We take the lowest-total cell here and the first gene in this group with one count in that cell. If none has one count, we use the gene with the largest count in that cell. Ties follow the displayed order."),
      p("This is one worked example. Every entry in the block, including zeros, contributes to the average.")),
    p("The selected cell has ",n(d$cell_total)," counts across all ",n(nrow(v$run$branch)),
      " measured genes. This gene has ",n(d$gene_total)," counts across the ",n(length(d$map_cells)),
      " displayed cells. Both include counts outside this block."),
    tags$details(tags$summary("Which cells contribute to the block total?"),
      p("Sum the block counts down the table. Each cell total also includes the other genes."),
      DT::DTOutput(ns("nl_entry_cells"))),
    tags$details(tags$summary("Which genes contribute to the block total?"),
      p("Summing the block counts by gene gives the same total. The last column includes all cells on this map."),
      DT::DTOutput(ns("nl_entry_genes"))),
    tags$details(tags$summary("How does this cell reach ",n(d$cell_total)," counts?"),
      p("Nonzero genes in input row order. Zeros add nothing. The running total follows that order even when you sort the table."),
      DT::DTOutput(ns("nl_entry_total"))),
    if (d$method=="Active") p(strong("Saved entry · "),pl_layer_short(d$value),
      " from ", if (v$preview) "the completed preview" else "the active analysis",
      ". Its fit used ",n(ncol(v$run$branch))," retained cells.", if (length(d$map_cells)<ncol(v$run$branch)) " This includes cells outside the display sample."),
    if (identical(v$fit,"sct")) p("The fitted gene parameters above come from the saved SCTransform model across cells. The one observed count cannot determine θ on its own."),
    if (!is.null(v$x)) pl_pool_calculation(v$z,v$p,v$x,ns,"nl_pool"))
}
