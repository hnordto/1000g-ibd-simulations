

readIBIS <- function(path) {
  read.delim(
    path,
    header = FALSE,
    col.names = c("sample1", "sample2", "chrom", "startMb", "endMb", "IBD", "startcM", "endcM",
                  "lengthcM", "nMarkers", "nError", "densError")
  )
}

readSeg <- function(path) {
  read.delim(
    path,
    header = FALSE,
    col.names = c("sample1", "sample2", "chrom", "startMb", "endMb", "IBD", "startCM", "endcM", "lengthcM")
  )
}

library(tidyverse)
library(ibdrel)

setwd("//wsl.localhost/Ubuntu/home/hnordt/1000g-ibd-simulations")


segfiles <- list.files("data/simulations/ibis/test", pattern = "\\.seg")
segfiles <- segfiles[!grepl("temp", segfiles)]

rels.to.ibdrel <- data.frame(
  original = c(
    "parent", "maternal-grandparent", "paternal-grandparent", "maternal-halfsibling", "paternal-halfsibling", "maternal-avuncular", "paternal-avuncular",
    "maternal-firstcousin", "paternal-firstcousin", "maternal-firstcousin1R", "paternal-firstcousin1R",
    "maternal-secondcousin", "paternal-secondcousin", "maternal-secondcousin1R", "paternal-secondcousin1R", "maternal-thirdcousin", "paternal-thirdcousin",
    "maternal-thirdcousin1R", "paternal-thirdcousin1R", "maternal-fourthcousin", "paternal-fourthcousin", "maternal-fourthcousin1R", "paternal-fourthcousin1R",
    "maternal-fifthcousin", "paternal-fifthcousin"
  ),
  ibdrel.sexpsecific = c("P", "GP-f", "GP-m", "H-S-f", "H-S-m", "A-f", "A-m", "1C-f","1C-m","1C1R-f", "1C1R-m", "2C-f","2C-m",
                         "2C1R-f", "2C1R-m", "3C-f", "3C-m", "3C1R-f", "3C1R-m",
                         "4C-f", "4C-m", "4C1R-f", "4C1R-m", "5C-f", "5C-m")
)

ibisdata <- lapply(segfiles, function(file) {
  idx = which(file == segfiles)
  data <- readIBIS(file.path("data/simulations/ibis/test/",file))

  data$rel1 <- sapply(data$sample1, function(x) {
    strsplit(x,":")[[1]][1]
  })
  data$rel2 <- sapply(data$sample2, function(x) {
    strsplit(x, ":")[[1]][1]
  })

  data <- data[data$rel1 == data$rel2,]

  data$sim <- sapply(data$rel1, function(x) {
    tail(stringr::str_extract_all(x, "\\d+")[[1]], 1)
  })

  data$sim <- paste0("batch-",idx,"-",data$sim)

  data$rel <- sapply(data$rel1, function(x) {
    stringr::str_replace(x,  "\\d+(?!.*\\d)", "")
  })

  data[c("rel1","rel2","sample1","sample2")] <- NULL


  data |>
    group_by(sim, rel) |>
    summarise(obs = list(lengthcM)) |>
    left_join(rels.to.ibdrel, by = c("rel" = "original")) -> obsdata

  list(data=data, obsdata=obsdata)

})

ibisdata.segments <- do.call(rbind, lapply(ibisdata, "[[", "obsdata"))
ibisdata.full <- do.call(rbind, lapply(ibisdata, "[[", "data"))

# Convert test data to different formats

# ibdrel
segments.test <- split(ibisdata.segments$obs, ibisdata.segments$ibdrel.sexpsecific)

saveRDS(segments.test, "data/final_segments/ibdrel/segments.rds")

#model.dta <- removePeds(ibdrel_unilineal, c("P", "GP-f", "GP-f", "hS-f", "hS-m", "A-f", "A-m", "1C-f","1C-fm","1C-m","1C1R-f", "1C1R-m", "2C-f","2C-m",
#               "2C1R-f", "2C1R-m", "3C-f", "3C-m",
#               "4C-f", "5C-f"), "include")


#model = fitModel(model.dta, features = c("count", "length", "total"))


# IBDKinship

set.seed(08122026)

rels.to.ibdkinship = data.frame(original = unique(ibisdata.full$rel),
                                ibdkinship = c("pach", "grand", "grand", "hsibling", "hsibling",
                                               "avuncular", "avuncular", "1cousin", "1cousin",
                                               "1cor", "1cor", "2cousin", "2cousin", "2cor", "2cor", "3cousin", "3cousin",
                                               "unrelated", "unrelated"))
ibisdata.full <- left_join(ibisdata.full, rels.to.ibdkinship, by = c("rel" = "original"))

rels <- unique(ibisdata.full$rel)
rels.ibdkinship = unique(ibisdata.full$ibdkinship)

for (i in 1:length(rels.ibdkinship)) {
  this.rel = rels.ibdkinship[i]


  getsamples.dict <- ibisdata.full |>
    filter(ibdkinship == this.rel) |>
    group_by(rel, sim) |>
    summarise("n" = n()) |>
    filter("n" > 0)

  idx = sample(nrow(getsamples.dict), 100, replace = FALSE)

  pairs.to.keep <- getsamples.dict[idx, c("rel", "sim")]

  rel.dta <- ibisdata.full |>
    semi_join(pairs.to.keep, by = c("rel", "sim"))
  rel.dta$id <- paste0(rel.dta$rel,"-",rel.dta$sim)

  for (chr in seq(1, 22)) {
    rel_chr <- lapply(seq_along(unique(rel.dta$id)), function(simid) {
      whichsim = unique(rel.dta$id)[simid]
      d = rel.dta[rel.dta$id==whichsim,]
      d = d[d$chrom==chr,]

      if (nrow(d) > 0) {
        data.frame(sample = simid, ibd = d$lengthcM)
      } else {
        NULL
      }

    })

    rel_chr <- do.call(rbind, rel_chr)

    filename = paste0("chr", chr, "-", this.rel, ".txt")
    writepath = file.path("data/final_segments/ibdkinship",filename)

    write.table(rel_chr, file = writepath, col.names = F, quote = F, row.names = F)

  }

}


# Smith et al
set.seed(08122026)

metadata = ibdrel_unilineal$metadata

# Only keep test data with r > 2^(-15/2) (see smith et al)
# r = IBD1/2 * 0.5

genomeLength <- 3537.731689 # Consistent with HapMap. Must be the same in training data!!!
total.thresh <- 2 * (genomeLength*(2^(-15/2)))

segments.test.filtered <- lapply(segments.test, function(rel) {
  Filter(function(sim) sum(sim) >= total.thresh, rel)
})

rels.to.deg <- lookupClass(NULL, to = "deg", from = "sex.eqclass", metadata, FALSE)

segments.test.smith <- list()
for (deg in seq(1,7)) {
  which.rels <- names(rels.to.deg[rels.to.deg == deg])

  segments.test.filtered.subset <- segments.test.filtered[names(segments.test.filtered) %in% which.rels]
  segments.test.filtered.subset <- unlist(segments.test.filtered.subset, use.names = FALSE, recursive = FALSE)

  idx = sample(length(segments.test.filtered.subset), 100, replace = FALSE)

  segments.test.filtered.subset2 = segments.test.filtered.subset[idx]

  segments.test.smith[[as.character(deg)]] = segments.test.filtered.subset2

  features <- lapply(list(segments.test.filtered.subset2), prepareFeatures, featureSel = c("count", "total"), cutoff = 0)
  counts <- unlist(lapply(features, "[[", "count"))
  total <- unlist(lapply(features, "[[", "total"))

  df.tmp <- data.frame("ibdprop" = (total / genomeLength)/2,
                       "ibdcount" = counts,
                       "degree" = deg,
                       "name" = paste0("degree-",deg,"-","pair-",seq(1,length(counts))))
  if (deg == 1) {
    df.test <- df.tmp
  } else {
    df.test <- rbind(df.test, df.tmp)
  }
}

saveRDS(segments.test.smith, "data/final_segments/ibdrel/segments_test_smith.rds")

#data = aggregateSegments(segments.test.filtered, metadata, "deg", F)



#features2 <- lapply(data, prepareFeatures, featureSel = c("count", "total"), cutoff = 0)



#counts.test <- lapply(features, "[[", "count")
#total.test <- lapply(features, "[[", "total")

# Add small random variation to avoid estimation error in Bayes classifier
#counts.test[[1]] <- counts.test[[1]] + runif(length(counts.test[[1]]), -0.25,0.25)
#total.test[[1]] <- total.test[[1]] + runif(length(total.test[[1]]), -0.25, 0.25)

#for (i in 1:length(counts.test)) {
#  counts <- counts.test[[i]]
#  total <- total.test[[i]]

#  set.seed(181102026)

#  idx = sample(length(counts), 100, replace = FALSE)

#  counts = counts[idx]
#  total = total[idx]

#  df.tmp <- data.frame("ibdprop" = (total / genomeLength)/2,
#                       "ibdcount" = counts,
#                       "degree" = i,
#                       "name" = paste0("degree-",i,"-","pair-",seq(1,length(counts))))#
#
#  if (i == 1) {
#    df.test <- df.tmp
#  } else {
#    df.test <- rbind(df.test, df.tmp)
#  }
#}

for ( deg in seq(1,7)) {

  df.sub = df.test[df.test$degree == deg,]



  write.table(df.sub,
              file = paste0("data/final_segments/smith2022/test_",deg,".csv"),
              sep = ",", col.names = F, quote = F, row.names = F)
}

cat(nrow(df.test[df.test$degree %in% c(1,2,3,4,5,6,7),]))


# Validation data

segfiles <- list.files("data/simulations/ibis/validation", pattern = "\\.seg")
segfiles <- segfiles[!grepl("temp", segfiles)]

ibisdata <- lapply(segfiles, function(file) {
  idx = which(file == segfiles)
  data <- readIBIS(file.path("data/simulations/ibis/validation/",file))

  data$rel1 <- sapply(data$sample1, function(x) {
    strsplit(x,":")[[1]][1]
  })
  data$rel2 <- sapply(data$sample2, function(x) {
    strsplit(x, ":")[[1]][1]
  })

  data <- data[data$rel1 == data$rel2,]

  data$sim <- sapply(data$rel1, function(x) {
    tail(stringr::str_extract_all(x, "\\d+")[[1]], 1)
  })

  data$sim <- paste0("batch-",idx,"-",data$sim)

  data$rel <- sapply(data$rel1, function(x) {
    stringr::str_replace(x,  "\\d+(?!.*\\d)", "")
  })

  data[c("rel1","rel2","sample1","sample2")] <- NULL


  data |>
    group_by(sim, rel) |>
    summarise(obs = list(lengthcM)) |>
    left_join(rels.to.ibdrel, by = c("rel" = "original")) -> obsdata

  list(data=data, obsdata=obsdata)

})

ibisdata.segments <- do.call(rbind, lapply(ibisdata, "[[", "obsdata"))
ibisdata.full <- do.call(rbind, lapply(ibisdata, "[[", "data"))

# Convert validation data to different formats

# ibdrel
segments.validation <- split(ibisdata.segments$obs, ibisdata.segments$ibdrel.sexpsecific)

saveRDS(segments.validation, "data/final_segments/ibdrel/segments_validation.rds")

# ERSA??

#ibisdata <- lapply(segfiles, function(file) {
#  idx = which(file == segfiles)
#  data <- readIBIS(file.path("data/simulations/ibis",file))

#  data$rel1 <- sapply(data$sample1, function(x) {
#    strsplit(x,":")[[1]][1]
#  })
#  data$rel2 <- sapply(data$sample2, function(x) {
#    strsplit(x, ":")[[1]][1]
#  })

#  data <- data[data$rel1 == data$rel2,]


#  data[c("rel1","rel2")] <- NULL

#  data

#})

#ibisdata <- do.call(rbind, ibisdata)

#write.table(
#  ibisdata,
#  file = paste0("ersadata/ibisdata.seg"),
#  col.names = F, quote = F, row.names = F
#)

