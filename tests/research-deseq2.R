# Alternative donor-level engine. All observations are synthetic. Run from the project root.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R","[.]R$",full.names=TRUE)) source(f)
options(pencil.jobs.inline=TRUE)
ex <- pl_de_example()
plan <- function(a,b) pl_de_plan(ex$run,ex$meta,"T",a,b,paired=TRUE)
p <- plan("control","treated")
failed <- character()
check <- function(label,expr) tryCatch({
  force(expr)
  cat("PASS",label,"\n")
},error=function(e) {
  failed <<- c(failed,label)
  cat("FAIL",label,conditionMessage(e),"\n")
})
check("Choose a condition engine explicitly, with edgeR still the default",{
  ui <- as.character(pl_research_de_ui(identity))
  # Keep the overview consistent with the two options researchers can actually select.
  about <- paste(readLines("app.R", warn=FALSE),collapse=" ")
  if (!grepl("edgeR",about,fixed=TRUE) || !grepl("DESeq2",about,fixed=TRUE))
    stop("About omits an available condition comparison method.")
  stopifnot(grepl('id="de_engine"',ui,fixed=TRUE),grepl("DESeq2",ui),grepl("edgeR",ui),
            identical(pl_de_fit(p$counts,p$design)$engine,"edgeR"))
})
check("A missing or unknown engine never switches to edgeR", {
  note <- pl_de_packages(available=function(pkg) pkg!="DESeq2",engine="DESeq2")
  stopifnot(grepl("DESeq2",note),grepl("Setup",note),
            is.null(pl_de_packages(available=function(pkg) pkg=="DESeq2",engine="DESeq2")),
            inherits(try(pl_de_fit(p$counts,p$design,"other"),silent=TRUE),"try-error"))
})
# Check supplied design against an independently built paired formula and hand-added original counts.
check("DESeq2 matches a separate donor formula, size factors, Wald test and BH family", {
  model <- pl_de_fit(p$counts,p$design,"DESeq2")
  u <- p$units
  manual <- vapply(u$sample,function(id) Matrix::rowSums(ex$run$raw[,ex$meta$sample==id & ex$meta$cell_type=="T",drop=FALSE]),
                   numeric(nrow(ex$run$raw)))
  dimnames(manual) <- dimnames(p$counts)
  stopifnot(identical(unname(manual),unname(as.matrix(p$counts))))
  info <- data.frame(person=factor(u$donor),state=factor(u$condition,levels=c("control","treated")),row.names=u$unit)
  dds <- DESeq2::DESeqDataSetFromMatrix(manual[rowSums(manual)>0,,drop=FALSE],info,~person+state)
  fit <- DESeq2::DESeq(dds,test="Wald",sfType="ratio",betaPrior=FALSE,minReplicatesForReplace=Inf,quiet=TRUE)
  res <- DESeq2::results(fit,name="state_treated_vs_control",independentFiltering=FALSE)
  z <- model$table[match(rownames(res),model$table$gene),]
  ok <- is.finite(res$pvalue)
  stopifnot(identical(model$engine,"DESeq2"),identical(model$version,as.character(packageVersion("DESeq2"))),
            identical(model$excluded,"Absent"),!any(c("df","F","TMM") %in% c(names(z),names(model$factors))),
            identical(z$gene,rownames(res)),identical(model$factors$unit,u$unit),
            max(abs(model$factors$size_factor-DESeq2::sizeFactors(fit)))<1e-10,
            max(abs(z$logFC[ok]-res$log2FoldChange[ok]))<1e-6,
            max(abs(z$lfcSE[ok]-res$lfcSE[ok]))<1e-6,max(abs(z$Wald[ok]-res$stat[ok]))<1e-6,
            max(abs(z$PValue[ok]-res$pvalue[ok]))<1e-6,
            all(is.na(z$PValue)==!ok),all(is.na(z$FDR)==!ok),
            max(abs(z$FDR[ok]-p.adjust(z$PValue[ok],"BH")))<1e-9)
})
check("Reversing the paired DESeq2 comparison reverses effects, preserving two-sided evidence", {
  rev <- plan("treated","control")
  other <- pl_de_fit(rev$counts,rev$design,"DESeq2")$table
  previous <- model$table[match(other$gene,model$table$gene),]
  ok <- is.finite(previous$PValue)
  stopifnot(all(is.finite(other$PValue)==ok),max(abs(previous$logFC[ok]+other$logFC[ok]))<1e-4,
            max(abs(previous$PValue[ok]-other$PValue[ok]))<1e-4)
})
check("A ratio factor needs shared positive genes and raw integer sample totals", {
  count <- as.matrix(p$counts)
  count[seq(1,nrow(count),2),1] <- 0
  count[seq(2,nrow(count),2),2] <- 0
  refusal <- function(m) tryCatch({pl_de_fit(m,p$design,"DESeq2"); ""},error=conditionMessage)
  stopifnot(grepl("positive",refusal(count)))
  count[2,1] <- 1.5
  stopifnot(grepl("integer",refusal(count)))
  count[2,1] <- as.double(.Machine$integer.max)+1
  stopifnot(grepl("integer",refusal(count)))
})
check("A simulated influential donor does not turn withheld evidence into a zero p-value", {
  meta <- ex$meta
  meta$donor <- meta$sample
  stress <- pl_de_plan(ex$run,meta,"T","control","treated")
  # One deliberately extreme sample, with six separate observations in each condition.
  stress$counts[1,1] <- 100000
  z <- pl_de_fit(stress$counts,stress$design,"DESeq2")$table
  ok <- is.finite(z$PValue)
  stopifnot(is.na(z$PValue[z$gene=="Gene1"]),all(is.na(z$FDR[!ok])),
            max(abs(z$FDR[ok]-p.adjust(z$PValue[ok],"BH")))<1e-9,
            grepl("blank p-value",as.character(pl_de_interpret(z,"Gene1",NULL,stress,TRUE))))
})
server <- function(input,output,session) {
  ctx <- list(registry=pl_job_registry(session),source_token=reactive(1L),run=reactive(ex$run),
              graph=list(part=reactive(NULL)),private=reactive(FALSE))
  pl_research_de_server(input,output,session,ctx)
}
check("Switching engines invalidates the result, labels the method and replays the exact engine version", {
  testServer(server,{
    session$setInputs(de_mode="conditions",de_example=TRUE,de_min=1,de_paired=TRUE,de_merge=FALSE,
                      de_gene="Gene1",de_type="T",de_ref="control",de_alt="treated",de_engine="edgeR")
    session$setInputs(de_fit=1)
    stopifnot(grepl("Complete",output$de_status$html))
    session$setInputs(de_engine="DESeq2")
    stopifnot(grepl("Inputs changed",output$de_status$html),!output$de_exportable)
    session$setInputs(de_fit=2)
    stopifnot(grepl("Complete",output$de_status$html),grepl("DESeq2",output$de_help$html),
              grepl("Wald",output$de_help$html),!grepl("TMM",output$de_help$html))
    folder <- tempfile("de-engine-")
    dir.create(folder)
    unzip(output$de_zip,exdir=folder)
    old <- setwd(folder)
    tryCatch({
      loaded <- readRDS("samples.rds")
      history <- read.csv("attempts.csv")
      stopifnot(loaded$engine=="DESeq2",identical(history$engine,c("edgeR","DESeq2")),
                identical(history$status,c("Complete","Complete")))
      sys.source("replay.R",new.env())
      orig <- read.csv("genes.csv")
      replay <- read.csv("replayed.csv")
      stopifnot(identical(orig$gene,replay$gene),max(abs(orig$Wald-replay$Wald),na.rm=TRUE)<1e-7)
      loaded$version <- "0.0.0"
      saveRDS(loaded,"samples.rds")
      stopifnot(inherits(try(sys.source("replay.R",new.env()),silent=TRUE),"try-error"))
    },finally={setwd(old); unlink(folder,recursive=TRUE)})
    session$setInputs(de_engine="edgeR")
    stopifnot(grepl("Inputs changed",output$de_status$html),!output$de_exportable)
  })
})
if (length(failed)) stop(length(failed)," DE engine checks failed.")

# Optional existing local archive. Reuse the same independent donor aggregation and edgeR check.
if (length(commandArgs(TRUE))) local({
  source("tests/research-de-baron.R",local=TRUE)
  model <- pl_de_fit(x$counts,x$design,"DESeq2")
  info <- data.frame(state=factor(c("mockA","mockA","mockB","mockB")),row.names=x$units$unit)
  colnames(manual) <- x$units$unit
  dds <- DESeq2::DESeqDataSetFromMatrix(manual[rowSums(manual)>0,,drop=FALSE],info,~state)
  fit <- DESeq2::DESeq(dds,sfType="ratio",test="Wald",betaPrior=FALSE,minReplicatesForReplace=Inf,quiet=TRUE)
  res <- DESeq2::results(fit,name="state_mockB_vs_mockA",independentFiltering=FALSE)
  tab <- model$table[match(rownames(res),model$table$gene),]
  stopifnot(identical(rownames(res),tab$gene),identical(is.na(tab$PValue),is.na(res$pvalue)),
            max(abs(tab$logFC-res$log2FoldChange),na.rm=TRUE)<1e-6,
            max(abs(tab$Wald-res$stat),na.rm=TRUE)<1e-6,
            max(abs(tab$PValue-res$pvalue),na.rm=TRUE)<1e-6,max(abs(tab$FDR-res$padj),na.rm=TRUE)<1e-6)
  cat("PASS Baron DESeq2",model$version,nrow(tab),"fitted",sum(is.finite(tab$PValue)),"tested",
      length(model$excluded),"excluded",model$positive_genes,"shared positives. Mock contrast only.\n")
})
