# From project root. Optionally pass the uncompressed MCC-001-06-1A counts TSV.
library(shiny)
mcc <- commandArgs(TRUE)
if(length(mcc)) mcc <- normalizePath(mcc[1], mustWork = TRUE)
testServer(shinyAppDir("."), {
 session$setInputs(`learn-bag`="Bob",`learn-bag2`="Joe",`learn-gene`="G01",`learn-guess`=FALSE,`learn-guess_min`=4,`learn-nm_total`=5,`learn-nm_genes`=5,`learn-nm_topk`=5,`learn-nm_mt`=3,`learn-mt_pct`=8,`learn-amy`=FALSE,`learn-target_rule`="fixed",`learn-target_fixed`=60,`learn-umi_reads`="R1 R1 R1 R2 R2",`learn-soup_range`=c(0,100),`learn-owned_orange`=0,`learn-dbl_a`="Bob",`learn-dbl_b`="Mia",
 `explore-filtered`="filtered",`explore-mt_prefix`="MT",`explore-top_k`=5,`explore-nm_total`=5,`explore-nm_genes`=5,`explore-nm_topk`=5,`explore-nm_mt`=3,`explore-mt_pct`=8,`explore-target_rule`="fixed",`explore-target_fixed`=60,`explore-raw_ok`=FALSE)
  stopifnot(grepl("Bob: 2 / 6 x 60 = 20", output[["learn-intro_answer"]]$html, fixed = TRUE))
  upload <- function(files) data.frame(name=basename(files), datapath=files, size=file.size(files), type="text/plain")
  session$setInputs(`explore-files`=upload(list.files("data/classroom/mex", full.names=TRUE)),
                    `explore-raw_ok`=TRUE, `explore-bc`="Joe", `explore-gene`="G01")
  stopifnot(output[["explore-loaded"]], grepl("4 x 60 / 12",output[["explore-g_back"]]$html,fixed=TRUE))
  cat("PASS classroom and MTX trace\n")
  small <- tempfile(fileext=".tsv.gz")
  con <- gzfile(small,"wt")
  writeLines(c("gene\tsample_A\tsample_B","A\t1\t2","MT-B\t2\t4"),con)
  close(con)
  session$setInputs(`explore-files`=upload(small), `explore-bc`="sample_A", `explore-gene`="A")
  stopifnot(grepl("TSV line 2, field 2",output[["explore-g_back"]]$html))
  cat("PASS compressed TSV\n")
  if(length(mcc)) {
    session$setInputs(`explore-files`=upload(mcc), `explore-bc`="AAACCTGAGCCGGTAA-1", `explore-gene`="HBB",
                      `explore-target_fixed`=10000, `explore-top_k`=20, `explore-mt_prefix`="MT-")
    stopifnot(grepl("9,608,283",output[["explore-import_report"]]$html),
              grepl("3,530",output[["explore-q_summary"]]$html),
              grepl("4.402383",output[["explore-g_back"]]$html,fixed=TRUE))
    cat("PASS MCC import, QC and HBB trace\n")
  }
  z <- output[["explore-export"]]
  dest <- tempfile()
  files <- unzip(z,exdir=dest)
  stopifnot(length(files)>=5, !any(grepl(input[["explore-bc"]],unlist(lapply(files,readLines)),fixed=TRUE)))
  cat("PASS ZIP export without original barcode\n")
})
