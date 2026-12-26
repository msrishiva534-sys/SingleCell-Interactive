# Exercise the linked controls, metadata return path and repeatable export in a disposable session.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R","[.]R$",full.names=TRUE)) source(f)
options(pencil.jobs.inline=TRUE)
ex <- pl_de_example()
run <- ex$run
fp <- tempfile(fileext=".tsv")
write.table(transform(ex$meta,clinical_notes="private-canary"),fp,sep="\t",row.names=FALSE)
upload <- data.frame(name=basename(fp),size=file.size(fp),datapath=fp,type="text/plain")
server <- function(input,output,session) {
  reg <- pl_job_registry(session)
  membership <- setNames(ifelse(ex$meta$cell_type=="T","1","2"),run$retained)
  picked <- reactiveVal("Gene1")
  # Capture what Shiny actually sends to the browser after a change to the retained cells.
  sent <- new.env(parent=emptyenv())
  session$sendInputMessage <- function(inputId,message) sent[[inputId]] <- message
  revision <- reactiveVal(1L)
  ctx <- list(registry=reg,source_token=reactive(1L),run=reactive({revision(); run}),
    gene=picked,barcode=reactive(NULL),private=reactive(TRUE),
    active=reactive(list(expr=list(log=log1p(run$raw),target=10000))),
    graph=list(part=reactive({revision(); list(membership=membership)}),part_key=reactive("example")),
    pick=function(gene=NULL,barcode=NULL) if (!is.null(gene)) picked(gene))
  labels <- pl_research_de_server(input,output,session,ctx)
}
testServer(server,{
  session$setInputs(de_mode="conditions",de_example=TRUE,de_min=1,de_paired=TRUE,de_merge=FALSE,
                    de_gene="Gene1",de_type="T",de_ref="control",de_alt="treated")
  stopifnot(is.null(labels()),grepl("treated",output$de_summary$html), nzchar(output$de_plot$src),
            grepl("statmod",output$de_dependencies$html),grepl("limma",output$de_dependencies$html))
  session$setInputs(de_fit=1)
  stopifnot(grepl("Complete",output$de_status$html),grepl("genes",output$de_help$html),
            grepl("What challenges",output$de_help$html),grepl("Still uncertain",output$de_help$html))
  archive <- output$de_zip
  testdir <- tempfile("replay-")
  dir.create(testdir)
  unzip(archive,exdir=testdir)
  saved <- getwd()
  tryCatch({
    setwd(testdir)
    sys.source("replay.R",new.env())
    old <- read.csv("genes.csv")
    new <- read.csv("replayed.csv")
    stopifnot(identical(old$gene,new$gene),max(abs(old$logFC-new$logFC))<1e-7)
  },finally=setwd(saved))
  session$setInputs(de_ref="treated",de_alt="control")
  stopifnot(grepl("Inputs changed",output$de_status$html))
  cat("PASS Synthetic paired example, clickable plot generation, ZIP replay and invalidating the old fit\n")
  # R writes a missing value as an unquoted NA. It must never create a second paired donor.
  missing <- ex$meta
  missing$cell_type[!missing$donor %in% c("D1","D2")] <- "B"
  missing$donor[missing$donor=="D2"] <- NA_character_
  bad <- tempfile(fileext=".tsv")
  write.table(missing,bad,sep="\t",row.names=FALSE)
  session$setInputs(de_file=data.frame(name=basename(bad),size=file.size(bad),datapath=bad,type="text/plain"),
                    de_example=FALSE,de_type="T",de_ref="control",de_alt="treated")
  stopifnot(is.null(labels()),grepl("Missing donor",output$de_meta_status$html),!output$de_exportable)
  cat("PASS A missing donor written by R cannot manufacture a second pair\n")
  session$setInputs(de_file=upload,de_example=FALSE,de_mode="markers",de_a="1",de_b="__rest__")
  stopifnot(identical(labels()$barcode,run$retained),grepl("other|rest",output$de_summary$html),
            !"clinical_notes" %in% names(labels()), grepl("Ignored",output$de_meta_status$html))
  session$setInputs(de_fit=2)
  stopifnot(grepl("Complete",output$de_status$html),grepl("detected",output$de_trace$html),nzchar(output$de_plot$src),
            grepl("What challenges",output$de_help$html),grepl("Still uncertain",output$de_help$html))
  cat("PASS Sheet alignment, marker-versus-rest and independent marker plot\n")
  # The default and MAST target the same cells. Switching must invalidate the other method's ZIP.
  session$setInputs(de_screen="mast",de_adjust=FALSE)
  stopifnot(!output$de_exportable,grepl("Inputs changed",output$de_status$html))
  session$setInputs(de_fit=20)
  stopifnot(grepl("Complete",output$de_status$html),grepl("MAST",output$de_help$html))
  tmp <- tempfile()
  unzip(output$de_zip,exdir=tmp)
  old <- setwd(tmp)
  actual <- read.csv("genes.csv")
  source("replay.R",local=new.env(parent=globalenv()))
  check <- read.csv("replayed.csv")
  setwd(old)
  unlink(tmp,recursive=TRUE)
  j <- match(actual$gene,check$gene)
  stopifnot(!anyNA(j),isTRUE(all.equal(actual$cell_BH,check$cell_BH[j],tolerance=1e-8)))
  session$setInputs(de_adjust=TRUE)
  stopifnot(!output$de_exportable)
  session$setInputs(de_screen="wilcox")
  stopifnot(!output$de_exportable)
  cat("PASS Switching cell methods clears stale results and private MAST export replays\n")
  # The synthetic export must not inherit other studies' private attempt labels.
  session$setInputs(de_mode="conditions",de_example=TRUE,de_ref="control",de_alt="treated")
  session$setInputs(de_fit=3)
  private_check <- read.csv(unz(output$de_zip, "attempts.csv"))
  stopifnot(all(private_check$type=="synthetic"))
  cat("PASS Synthetic ZIP contains no imported sample history\n")
  session$setInputs(de_example=FALSE,de_type="T",de_ref="treated",de_alt="control",de_a="2",de_b="1")
  revision(2L)
  session$flushReact()
  expected <- c(de_type="T",de_ref="treated",de_alt="control",de_a="2",de_b="1")
  actual <- vapply(names(expected),function(id) pl_or(sent[[id]]$value,"(reset)"),"")
  if (!identical(expected,actual)) stop("A refresh changed the question. Sent ",paste(names(actual),actual,collapse=", "))
  cat("PASS Valid cell type, reversed contrast and marker groups survive a study refresh\n")
})
