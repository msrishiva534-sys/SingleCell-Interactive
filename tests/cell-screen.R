# Synthetic fault tests check arithmetic and selection. They do not label real cells as healthy or damaged.
suppressPackageStartupMessages(library(shiny))
for (f in list.files("R","[.]R$",full.names=TRUE)) source(f)
gene <- c("mt-Nd1","MT-CO1","Rpl10a","RPS4X","RPS6KA1","RPL7P1","Hba-a1","HBB","HBP1",
          "HBS1L","Malat1","NEAT1","Fos","Jun","HSPA1A","MCM2","Pcna","MKI67","Top2a","Other")
ids <- paste0("b",1:8)
x <- matrix(0,length(gene),length(ids),dimnames=list(paste0("g",seq_along(gene)),ids))
x[20,] <- c(90,80,90,100,99,0,5e8,80)
x[1,] <- c(10,20,10,0,1,0,5e8,20)
x[3:19,4] <- 1
r <- list(raw=Matrix::Matrix(x,sparse=TRUE),features=data.frame(feature_id=rownames(x),name=gene),
          candidates=ids,retained=ids[-6],settings=list(capture="simulated"),id="rna")
reject <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
m <- pl_screen_values(r,"mt")
stopifnot(identical(m$barcode,ids),all(m$percent[c(1,2,3,5,7,8)]==c(10,20,10,1,50,20)),
          is.na(m$percent[6]),m$total[7]==1e9)
cat("PASS Sparse counts, zero depth and very high depth use original column totals\n")
# RPS6KA1 is a kinase. HBP1 and HBS1L are not globin subunits.
for (key in c("ribo","hb","nucleus","stress","s","g2m")) {
  v <- pl_screen_values(r,key)
  stopifnot(v$count[4]==if(key=="stress")3 else 2,
            v$total[4]==117,v$percent[4]==100*v$count[4]/117)
}
cat("PASS Human and mouse RNA screens reject look-alike symbols, including a kinase and a pseudogene\n")
# Only two of the eight DNA-copying genes are in these data. Count a repeated symbol once.
partial <- r
partial$features$name[10] <- "Mcm2"
stopifnot(grepl("2 of 8",pl_cycle_coverage(partial,"s"),fixed=TRUE),
          grepl("2 of 8",pl_cycle_coverage(partial,"g2m"),fixed=TRUE),
          is.null(pl_cycle_coverage(partial,"stress")))
partial$features$name <- NA_character_
stopifnot(grepl("0 of 8",pl_cycle_coverage(partial,"s"),fixed=TRUE))
cat("PASS Partial and missing panels report the distinct cycle genes available\n")
r$branch <- r$raw*0
stopifnot(identical(m,pl_screen_values(r,"mt")))
blind <- r
blind$features$name <- NA_character_
reject(pl_screen_values(blind,"hb"))
missing <- r
missing$raw[1,1] <- NA_real_
reject(pl_screen_values(missing,"mt"))
cat("PASS Unavailable genes, missing measurements and a correction layer cannot fabricate a zero\n")
types <- setNames(c("nodal","working","nodal","working","nodal","nodal","working","nodal"),ids)
donor <- setNames(rep(c("A","B"),4),ids)
# A threshold can remove an entire rare type. Confirmation must refer to the actual IDs.
a <- pl_screen_plan(r,m,rev(types),"nodal",rev(donor),"atleast",10)
stopifnot(identical(a$ids,ids[c(1,3,8)]),identical(a$rest,ids[c(2,4,5,7)]),
          identical(sum(a$by_type$matched),3L),sum(a$by_donor$matched)==3,
          sum(a$by_type$retained)==7,sum(a$by_type$input)==8)
b <- pl_screen_plan(r,m,types,"nodal",donor,"atmost",1)
stopifnot(identical(b$ids,ids[5]),!identical(a$key,b$key))
z <- pl_screen_plan(r,NULL,types,"working",donor)
stopifnot(identical(z$ids,ids[c(2,4,7)]))
for (v in list(-1,101,NA,Inf,NULL,"")) reject(pl_screen_plan(r,m,types,"nodal",donor,"atleast",v))
reject(pl_screen_plan(r,m,types,"unknown",donor,"atleast",10))
reject(pl_screen_plan(r,m,unname(types),"nodal",donor,"atleast",10))
cat("PASS Cutoff ties, labelled subsets, donor totals, excluded cells and unknown types stay distinct\n")
