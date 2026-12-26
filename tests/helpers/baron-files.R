# Reuse the project's vetted sparse adapter. Do not run the unrelated QC test suite.
reader <- Filter(function(x) is.call(x) && identical(x[[1L]],quote(`<-`)) && identical(x[[2L]],quote(read_baron)),
                 as.list(parse(file="tests/acceptance/baron.R")))
stopifnot(length(reader)==1L)
eval(reader[[1L]])
members <- sort(grep("_human[1-4]_umifm_counts.csv.gz$",utils::untar(archive,list=TRUE),value=TRUE))
stopifnot(length(members)==4)
