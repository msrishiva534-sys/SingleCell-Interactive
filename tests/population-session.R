# Exercise the real Explore server with the bundled PBMC panel and a simulated correction.
suppressPackageStartupMessages(library(shiny))
for (file in list.files("R",pattern="[.]R$",full.names=TRUE)) source(file)
options(pencil.project=normalizePath("."),pencil.jobs.inline=TRUE)
# Require each assertion. A missing result must never count as success.
check <- function(label,...) {
  stopifnot(...)
  cat("PASS",label,"\n")
}
testServer(exploreServer,args=list(classroom_mex_dir=normalizePath("data/classroom/mex")),{
  session$setInputs(filtered="filtered",mt_prefix="MT-",top_k=20,nm_total=5,nm_genes=5,
    nm_topk=5,nm_mt=3,mt_pct=8,target_rule="fixed",target_fixed=10000,raw_ok=TRUE,
    units="umi",correction="no",nfeat=2000,npc=30,standard=TRUE,pill="Differential expression")
  session$setInputs(pbmc=1)
  parent <- run()
  ids <- parent$retained
  session$setInputs(bc=ids[24],gene="LYZ",de_gate="LYZ",de_mode="detection",de_cutoff=1)
  seen <- ids[as.numeric(parent$raw["LYZ",ids])>0]
  missed <- setdiff(ids,seen)
  check("Any expressed gene can define both groups before PCA",length(ids)==80,is.null(phase$active()),
        grepl(paste("A ·",length(seen)),gsub("[[:space:]]+"," ",output$de_summary$html),fixed=TRUE),
        grepl("Median original",output$de_summary$html),nzchar(output$de_plot$src))
  session$setInputs(de_show_a=1)
  check("Original-count group A highlights only detections",identical(focus()$ids,seen))
  # Save the exact barcodes, then inspect an independent gene without changing the split.
  session$setInputs(pop_save_a=2,gene="IL7R",de_fit=1,export_ids=TRUE)
  check("Inspecting a new gene preserves the grouping gene",identical(slots()$a$ids,seen),
        isTRUE(output$de_exportable),grepl("IL7R",output$de_trace$html),grepl("Complete",output$de_status$html))
  folder <- tempfile("pop-test-")
  unzip(output$de_zip,exdir=folder)
  read <- function(name) read.csv(file.path(folder,paste0(name,".csv")))
  groups <- read("groups")
  check("Private comparison includes original counts and excludes the selecting gene from ranks",
        identical(groups$barcode[groups$group=="A"],seen),identical(groups$barcode[groups$group=="B"],missed),
        all(groups$grouping_UMIs==parent$raw["LYZ",groups$barcode]),read("selection")$gene=="LYZ",
        !"LYZ" %in% read("genes")$gene)
  unlink(folder,recursive=TRUE)
  session$setInputs(de_cutoff=2)
  check("Changing the rule hides stale results",!isTRUE(output$de_exportable),grepl("Inputs changed",output$de_status$html))
  session$setInputs(de_cutoff=1,de_show_b=1)
  session$setInputs(pop_save_b=1,de_mode="selected",de_selection="ab")
  check("Saved groups can be compared directly",identical(slots()$b$ids,missed),isTRUE(output$de_ready))
  session$setInputs(pop_save_a=3)
  check("Overlapping groups cannot be run",!isTRUE(output$de_ready))
  session$setInputs(gene="GP9")
  session$setInputs(g_raw_click=list(x=.3))
  check("Clicking a bar selects its exact members",identical(focus()$ids,ids[as.numeric(parent$raw["GP9",ids])==0]),
        grepl("barcodes",output$g_bin$html),nzchar(output$g_raw$src))
  session$setInputs(gene="LYZ")
  session$setInputs(g_raw_brush=list(xmin=1,xmax=2))
  hits <- ids[as.numeric(parent$raw["LYZ",ids]) %in% 1:2]
  check("A dragged band uses inclusive measurements",length(hits)>0,identical(focus()$ids,hits))
  mid <- median(log1p(parent$metrics$total))
  session$setInputs(q_total_brush=list(xmin=0,xmax=mid))
  lower <- parent$metrics$barcode[log1p(parent$metrics$total)<=mid]
  check("QC drag uses the displayed log axis",identical(focus()$ids,lower),nzchar(output$q_total$src))
  session$setInputs(fit=1)
  session$setInputs(gr_npcs=30,gr_k=15,gr_metric="euclidean",um_epochs=30,um_seed=17,
                    cl_seed=42,cl_res=1,gr_all=1)
  cl <- graph$part()$membership
  pk <- graph$part_key()
  layout <- graph$map2()$coords
  key <- phase$active()$key
  stopifnot(length(unique(cl))>=2L,nrow(layout)==80L)
  chosen <- unique(cl)[1:2]
  session$setInputs(um_groups=paste0(pk,"/",chosen),um_highlight=1)
  check("Cluster picker gathers all current members",identical(focus()$ids,ids[cl %in% chosen]))
  session$setInputs(um_groups="old/C1",um_highlight=2)
  check("A delayed cluster choice cannot select a different C1",identical(focus()$ids,ids[cl %in% chosen]))
  # Simulate a lasso event. The browser test also exercises actual mouse input.
  sub <- ids[1:40]
  session$setInputs(map_pick=list(run=graph$graph_key(),ids=rev(sub)))
  session$setInputs(pop_save_a=4)
  check("An unsorted map selection keeps the correct cells",identical(focus()$ids,sub))
  session$setInputs(pop_use=1)
  check("Subset switches all analysis inputs together and revokes export permission",
        identical(run()$retained,sub),is.null(phase$active()),is.null(graph$graph()),!private(),
        !length(slots()),!length(focus()$ids),grepl("Return to previous",output$ar_child$html))
  session$setInputs(fit=2)
  check("PCA uses only subset cells",identical(rownames(phase$active()$fit$scores),sub))
  unzip(output$export,exdir=folder)
  files <- list.files(folder,full.names=TRUE,recursive=TRUE)
  content <- paste(vapply(files,function(f) paste(readLines(f,warn=FALSE),collapse=""),character(1)),collapse="")
  check("Aliased ZIP withholds original IDs and full-capture recipe",!any(vapply(ids,grepl,logical(1),x=content,fixed=TRUE)),
        !file.exists(file.path(folder,"recipe.json")),nrow(read("subset"))==length(sub))
  unlink(folder,recursive=TRUE)
  session$setInputs(export_ids=TRUE)
  unzip(output$export,exdir=folder)
  check("Private ZIP exports only the selected roster in original order",identical(read("subset")$barcode,sub),
        identical(read("subset")$matrix_column,match(sub,colnames(parent$raw))),!file.exists(file.path(folder,"recipe.json")))
  unlink(folder,recursive=TRUE)
  # An artifact step inside the subset must still be reversible.
  selected_run <- run()
  matrix <- selected_run$branch
  matrix["LYZ",ids[24]] <- 0
  ctx$adopt(list(parent=selected_run$id,kind="Mock",name="Simulated",counts=matrix,created="test"))
  session$flushReact()
  check("Original detections survive an estimated zero",run()$branch["LYZ",ids[24]]==0,
        ids[24] %in% pl_detection_groups(run(),"LYZ",1)$a)
  session$setInputs(ar_restore=1)
  check("Return from correction restores fitted subset",identical(run(),selected_run),
        identical(rownames(phase$active()$fit$scores),sub),is.null(returning()))
  session$setInputs(ar_restore=2)
  check("Return restores full PCA, map, cluster membership, saved cells and highlight",identical(run(),parent),
        identical(phase$active()$key,key),identical(graph$map2()$coords,layout),identical(graph$part()$membership,cl),
        identical(focus()$ids,sub),identical(slots()$a$ids,sub),!private(),is.null(returning()))
  # These donor labels are invented for a UI check. The app must still block inference on this example.
  form <- tempfile(fileext=".tsv")
  m <- data.frame(capture=parent$settings$capture,barcode=ids,donor=rep(paste0("D",1:4),20),
                  condition=rep(c("baseline","treated"),each=4,length.out=80))
  m$sample <- paste(m$donor,m$condition)
  write.table(m,form,sep="\t",row.names=FALSE)
  session$setInputs(de_file=data.frame(datapath=form,name="sheet.tsv",size=file.size(form)),
    de_mode="conditions",de_example=FALSE,de_scope="focus",de_mix=TRUE,de_min=1,
    de_paired=TRUE,de_ref="baseline",de_alt="treated",de_engine="edgeR")
  session$setInputs(de_slice="donor",de_values=c("D1","D3"),de_narrow=1)
  group1 <- intersect(sub,m$barcode[m$donor %in% c("D1","D3")])
  check("Intersect the current map selection with two donors",identical(focus()$ids,group1),
        identical(graph_ctx$extra_value("extra:donor",rev(ids))$values,setNames(rev(m$donor),rev(ids))))
  check("Condition summary counts only selected paired donors and protects the teaching example",
        grepl("baseline 2 \\(10 cells\\)",gsub("[[:space:]]+"," ",output$de_summary$html)),
        grepl("Descriptive only",output$de_summary$html))
  session$setInputs(pop_save_a=5)
  session$setInputs(de_values="D2",de_choose=1)
  session$setInputs(pop_add_a=1)
  check("A second donor group can be added without dropping the original selection",
        identical(slots()$a$ids,ids[ids %in% union(group1,m$barcode[m$donor=="D2"])]))
  session$setInputs(de_scope="a")
  check("Switching to saved A updates the number of contributing donors and counts",
        grepl("treated 3 \\(20 cells\\)",gsub("[[:space:]]+"," ",output$de_summary$html)))
  # Check the screen on this real count matrix using invented labels. Selecting a type must
  # work even when the small panel does not contain a particular RNA pattern.
  m$cell_type <- rep(c("type 1","type 2"),each=40)
  write.table(m,form,sep="\t",row.names=FALSE)
  session$setInputs(de_file=data.frame(datapath=form,name="types.tsv",size=file.size(form)))
  # Artificial donor labels exercise the UI wiring only. No donor effect is inferred.
  session$setInputs(hb_field="donor",hb_theta=2,hb_seed=19,hb_colour="total",um_colour="total")
  session$setInputs(hb_run=1)
  integrated <- ctx$harmony()
  check("A second map retains exact parent counts, graph and clusters",
        !is.null(integrated),identical(graph$map2()$coords,layout),identical(graph$part()$membership,cl),
        identical(run()$branch,parent$branch),grepl("Total counts",output$um_depth$html),
        grepl("Total counts",output$hb_depth$html))
  cell <- ids[1L]
  session$setInputs(hb_map_pick=list(id=cell,run=integrated$key))
  check("Identical barcode links both maps to the original count column",
        identical(input$hb_map_pick$id,cell),grepl("neighbors",output$hb_changes$html),
        identical(ctx$harmony()$key,integrated$key))
  h <- unname(integrated$part$membership[cell])
  session$setInputs(hb_groups=paste0(integrated$key,"/",h),hb_highlight=1)
  check("An integrated group supplies the original barcodes for further analysis",
        identical(focus()$ids,ids[integrated$part$membership==h]),
        identical(graph_ctx$extra_value("extra:harmony",ids)$values,integrated$part$membership))
  session$setInputs(hb_theta=3)
  session$setInputs(hb_map_pick=list(ids=ids[1:3],run=integrated$key))
  check("Changed controls retire the old comparison and stale plot events",
        is.null(ctx$harmony()),identical(focus()$ids,ids[integrated$part$membership==h]))
  session$setInputs(cs_source="Sample sheet · cell type",cs_types="type 1",cs_signal="type")
  session$setInputs(cs_highlight=1)
  check("A type-only screen highlights original barcodes independently of gene coverage",
        identical(focus()$ids,sub),grepl("40",output$cs_preview$html))
  session$setInputs(cs_drop=1)
  session$setInputs(cs_types="type 2")
  session$setInputs(cs_accept=1)
  check("A changed preview cannot confirm an old exclusion",identical(run()$id,parent$id))
  session$setInputs(cs_types="type 1",cs_drop=2)
  session$setInputs(cs_accept=2)
  check("Leaving out one cell type retains every gene and the complementary cells",
    identical(run()$retained,setdiff(ids,sub)),identical(rownames(run()$branch),rownames(parent$raw)))
  session$setInputs(ar_restore=3)
  check("Screen exclusion is reversible without a refit",identical(run(),parent),
        identical(graph$map2()$coords,layout),identical(phase$active()$key,key))
  unlink(form)
  session$setInputs(pbmc=2)
  check("Reloading the same barcodes clears all selections",!length(slots()),!length(focus()$ids))
})
