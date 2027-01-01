# Rscript --vanilla tests/e2e/test-normalization-upload-math.R
# Create new files rather than relying on either of the bundled blood datasets.
# Synthetic counts exercise the display, never the quality of a recommendation.
Sys.setenv(NOT_CRAN="true",no_proxy="127.0.0.1,localhost")
if(nzchar(Sys.getenv("ADVISOR_SCREENSHOTS"))) options(chromote.timeout.command=60)
run <- function() {
  copy <- tempfile("upload-math-")
  stopifnot(dir.create(copy),all(file.copy(c("app.R","R","www","data","tools"),copy,recursive=TRUE)))
  browser <- chromote::Chromote$new(browser=chromote::Chrome$new(args=c(
    chromote::default_chrome_args(),"--no-first-run","--disable-background-networking",
    "--use-angle=swiftshader","--enable-unsafe-swiftshader")))
  on.exit(browser$close())
  chromote::set_default_chromote_object(browser)
  app <- shinytest2::AppDriver$new(copy,name="upload-math",width=1366,height=950,
                                   load_timeout=90000,timeout=90000)
  on.exit(app$stop(),add=TRUE,after=FALSE)
  app$set_inputs(top="explore")
  text <- function(id) app$get_js(sprintf("document.getElementById('explore-%s')?.innerText || ''",id))
  wait <- function(id,word) {
    end <- Sys.time()+45
    while (!grepl(word,text(id),fixed=TRUE)) {
      if (Sys.time()>end) stop("Expected ",word," in ",id,". Saw ",substr(text(id),1,500)," ",text("status"))
      Sys.sleep(.2)
    }
  }
  click <- function(selector) app$run_js(sprintf("document.querySelector('%s').click()",selector))
  synthetic <- function(n,g) {
    # Two measured genes stay off the display. One still affects the first cell's
    # denominator. The final low-depth barcode should be removed by standard QC.
    x <- matrix(rpois(g*n,1.25),nrow=g)
    rare <- numeric(n)
    first <- which.min(colSums(x))
    # Move an existing count, so a tie for lowest depth cannot change the example.
    gene <- which.max(x[,first])
    x[gene,first] <- x[gene,first]-1L
    rare[first] <- 1L
    x <- rbind(x,rare,0)
    x <- cbind(x,c(1L,rep(0L,nrow(x)-1L)))
    dimnames(x) <- list(paste0("fakeGene",seq_len(nrow(x))),paste0("fakeCell",seq_len(ncol(x))))
    x
  }
  run_one <- function(x,tag) {
    mex <- identical(tag,"mixed-mex")
    if (mex) {
      # The extra antibody row is larger than any cell's RNA depth. It must
      # shift the source coordinate by one without changing an RNA total.
      work <- tempfile("mixed-")
      stopifnot(dir.create(work))
      on.exit(unlink(work,recursive=TRUE),add=TRUE)
      m <- rbind(rep(5000,ncol(x)),x)
      Matrix::writeMM(Matrix::Matrix(m,sparse=TRUE),file.path(work,"matrix.mtx"))
      writeLines(c("protein1\tprotein1\tAntibody Capture",
                   paste(rownames(x),rownames(x),"Gene Expression",sep="\t")),
                 file.path(work,"features.tsv"))
      writeLines(colnames(x),file.path(work,"barcodes.tsv"))
      path <- file.path(work,"mixed-counts.zip")
      zip::zip(path,c("matrix.mtx","features.tsv","barcodes.tsv"),root=work)
    } else {
      path <- tempfile(fileext=".tsv")
      write.table(data.frame(gene=rownames(x),x,check.names=FALSE),path,quote=FALSE,row.names=FALSE,sep="\t")
    }
    app$upload_file("explore-files"=path)
    app$wait_for_idle()
    app$set_inputs("explore-filtered"="filtered","explore-units"="umi","explore-correction"="no","explore-raw_ok"=TRUE)
    kept <- x[,-ncol(x),drop=FALSE]
    n <- ncol(kept)
    wait("context",paste(n,"retained of",n+1L))
    app$set_inputs("explore-pill"="Normalize","explore-adv_goal"="major",
                   "explore-adv_composition"="mixed","explore-adv_context"="within")
    wait("adv_profile",paste(n,"×",nrow(x)))
    wait("adv_choice","Log 1,000")
    app$set_inputs("explore-adv_choice"="log1k")
    app$click("explore-adv_see",wait_=FALSE)
    wait("nl_view","Read-only comparison")
    click("#explore-nl_blocks summary")
    # Independently reconstruct groups with cumulative end positions. Include
    # ALL measured genes in cell totals, even those absent from the plot.
    depths <- colSums(kept)
    cells <- order(depths,seq_along(depths))
    genes <- which(rowSums(kept>0)>=5)
    genes <- genes[order(rowSums(kept)[genes],genes)]
    g <- length(genes)
    b <- min(8L,g,max(2L,n%/%4L))
    stopifnot(g==nrow(x)-2L,depths[cells[1]]>sum(kept[genes,cells[1]]))
    groups <- function(v) {
      ends <- c(0,ceiling(seq_len(b)*length(v)/b))
      lapply(1:b,function(j) v[seq.int(ends[j]+1L,ends[j+1L])])
    }
    rows <- groups(cells)
    columns <- groups(genes)
    blocks <- function(y,f=mean)
      unname(unlist(lapply(rows,function(i) vapply(columns,function(j) f(y[j,i,drop=FALSE]),numeric(1)))))
    visible <- unlist(app$get_js("Array.from(document.querySelectorAll('[data-nl=blockGrid] td button'),e=>Number(e.innerText.replaceAll(',','')))"))
    stopifnot(length(visible)==b*b,all(visible==blocks(kept,sum)),sum(visible)==sum(kept[genes,]))
    log1k <- log1p(1000*sweep(kept,2,depths,"/"))
    expected <- outer(rowSums(kept),depths)/sum(kept)
    residual <- (kept-expected)/sqrt(expected+expected^2/100)
    residual[] <- pmin(sqrt(n),pmax(-sqrt(n),residual))
    # Visible values have four significant digits. Check each tile's accessible
    # label, not the implementation's internal arrays.
    compare <- function(key,y) {
      titles <- unlist(app$get_js(sprintf("Array.from(document.querySelectorAll('[data-layer=%s] .nl-tile'),e=>e.getAttribute('aria-label'))",key)))
      shown <- as.numeric(sub(".* per gene per cell ([^ ]+) .*","\\1",titles))
      want <- blocks(y)
      stopifnot(length(shown)==length(want),all(abs(shown-want)<=.000501*abs(want)+1e-11))
    }
    compare("raw",kept)
    compare("Log1k",log1k)
    compare("Log10k",log1p(10000*sweep(kept,2,depths,"/")))
    compare("Pearson100",residual)
    # Inspect the first block in this actual upload, with its own cell totals.
    click("[data-nl=blockGrid] td button")
    click("#explore-nl_math summary")
    calc <- text("nl_calc")
    i <- rows[[1]]
    j <- columns[[1]]
    v <- kept[j,i[1]]
    pos <- match(1,v,nomatch=which.max(v))
    fmt <- function(z) format(z,big.mark=",",trim=TRUE,scientific=FALSE)
    for (word in c(paste(length(i),"cells ×",length(j),"genes"),
      paste(sum(kept[j,i]),"counts ÷",length(i),"cells"),
      paste0("gene j = ",pos," in the displayed matrix"),
      paste("1,000 ×",v[pos],"÷",depths[i[1]]),
      paste(fmt(sum(kept)),"counts across the displayed cells"))) {
      if (!grepl(word,calc,fixed=TRUE)) stop("Missing ",word," in ",calc)
    }
    stopifnot(!grepl("402,103|33,538|12,150",calc))
    number <- function(label) {
      s <- app$get_js(sprintf("Array.from(document.querySelectorAll('[data-nl=countMath] dt')).find(e=>e.textContent==='%s').nextElementSibling.textContent",label))
      as.numeric(gsub(",","",sub("^.*≈ ","",s),fixed=TRUE))
    }
    stopifnot(abs(number("Average log value per gene per cell")-mean(log1k[j,i]))<1e-5,
              abs(number("Counts per gene per cell")-mean(kept[j,i]))<1e-5,
              abs(number("Add 1 and take the natural log")-log1k[j[pos],i[1]])<1e-5)
    click("#explore-nl_trace > summary")
    wait("nl_entry_view","Imported RNA matrix")
    locus <- function(gene,column) {
      if (mex) sprintf("Source matrix row %d, column %d.",gene+1L,column) else
        sprintf("TSV line %d, field %d",gene+1L,column+1L)
    }
    check_entry <- function(gene,column) {
      wait("nl_entry_view",locus(gene,column))
      expect <- sprintf("gene row %d (%s) × cell column %d (%s) = %s count",gene,
          rownames(x)[gene],column,colnames(x)[column],x[gene,column])
      stopifnot(grepl(expect,text("nl_entry_view"),fixed=TRUE),
                !grepl("protein1",text("nl_entry_view"),fixed=TRUE))
    }
    check_entry(j[pos],i[1])
    click("#explore-nl_trace > summary")
    root <- Sys.getenv("ADVISOR_SCREENSHOTS")
    if (nzchar(root)) {
      rect <- app$get_js("(() => {const r=document.querySelector('.nl-stencils').getBoundingClientRect();
        return {x:r.left+scrollX,y:r.top+scrollY,width:r.width,height:r.height,scale:1};})()")
      png <- app$get_chromote_session()$Page$captureScreenshot(format="png",captureBeyondViewport=TRUE,clip=as.list(rect))
      writeBin(jsonlite::base64_dec(png$data),file.path(root,paste0("upload-math-",tag,".png")))
    }
    click("[data-layer=Pearson100] .nl-stencil-value")
    r <- residual[j,i,drop=FALSE]
    expected_sum <- sum(r)
    stopifnot(abs(number("Expected count in this cell")-expected[j[pos],i[1]])<1e-8,
              abs(number("Sum of signed residuals")-expected_sum)<1e-8,
              abs(number("Sum by raw count")-expected_sum)<1e-8,
              abs(number("Average residual per gene per cell")-mean(r))<1e-8,
              grepl(paste(sum(r>0),"above +",sum(r<0),"below +",sum(r==0),"at expectation =",
                          length(r)),text("nl_calc"),fixed=TRUE))
    if (mex) {
      # Switching to input order changes the illustrated cell and gene.
      app$run_js("(()=>{const o=document.querySelector('[data-nl=order]');o.value='file';o.dispatchEvent(new Event('change',{bubbles:true}))})()")
      click("[data-nl=blockGrid] td button")
      file_rows <- groups(seq_len(n))[[1]]
      file_cols <- groups(sort(genes))[[1]]
      cell <- file_rows[which.min(depths[file_rows])]
      vec <- kept[file_cols,cell]
      gene <- file_cols[match(1,vec,nomatch=which.max(vec))]
      click("#explore-nl_trace > summary")
      check_entry(gene,cell)
      cat("PASS input and sorted orders on a mixed 10x upload link to the original feature rows after dropping an antibody row\n")
    }
    cat("PASS",tag,":",n,"retained cells,",g,"displayed of",nrow(x),"genes,",b*b,
        "raw sums and four stencils. First block =",sum(kept[j,i]),"counts. Mean log =",mean(log1k[j,i]),"\n")
    visible
  }
  set.seed(257)
  first <- synthetic(37L,51L)
  second <- synthetic(23L,29L)
  a <- run_one(first,"uneven")
  b <- run_one(second,"smaller")
  c <- run_one(second*2,"doubled")
  stopifnot(length(a)==64L,length(b)==25L,all(c==2*b))
  cat("PASS repeated upload with the same dimensions replaces the previous counts\n")
  mixed <- run_one(second,"mixed-mex")
  stopifnot(identical(mixed,b))
}
run()
