
readSeg <- function(path) {
  read.delim(
    path,
    header = FALSE,
    col.names = c("sample1", "sample2", "chrom", "startMb", "endMb", "IBD", "startCM", "endcM", "lengthcM")
  )
}

setwd("//wsl.localhost/Ubuntu/home/hnordt")


segfiles <- list.files("1000g-ibd-simulations/smith2022/pedsim", pattern = "\\.seg")
segfiles <- segfiles[!segfiles %in% "all_nop.seg"]

#p <- read.delim("1000g-relatedness-inference/smith2022/pedsim/p.seg", header = FALSE)
#p <- p[
#  !grepl("_g1-b1-s1$", p[[1]]) &
#  !grepl("_g1-b1-s1$", p[[2]]),
#]

#write.table(
#  p,
#  "1000g-relatedness-inference/smith2022/pedsim/p.seg",
#  sep = "\t",
#  row.names = FALSE,
#  quote = FALSE
#)

for (file in segfiles) {
  data.path <- file.path("1000g-ibd-simulations/smith2022/pedsim", file)

  data <- readSeg(data.path)

  data <- data[
    !grepl("-s1$", data[[1]]) &
    !grepl("-s1$", data[[2]]),
  ]

  write.table(
    data,
    data.path,
    sep = "\t",
    row.names = F,
    quote = F,
    col.names = F
  )


}


for (file in segfiles) {
  data.path <- file.path("1000g-ibd-simulations/smith2022/pedsim", file)
  system2(
    "python3",
    args = c("1000g-ibd-simulations/smith2022/ibd_props.py",
             data.path,
             "1000g-ibd-simulations/data/processed/genetic_maps/refined_mf.simmap")
  )

}

readSmithInput <- function(path) {
  read.delim(
    path,
    header = FALSE,
    sep = ",",
    col.names = c("ibdprop", "ibdcount", "degree", "name")
  )
}

segfiles.processed <- list.files("1000g-ibd-simulations/smith2022/pedsim", pattern = "\\.csv")


smith.input <- lapply(segfiles.processed, function(file) {
  readSmithInput(file.path("1000g-ibd-simulations/smith2022/pedsim", file))
})
smith.input <- do.call(rbind, smith.input)

for (deg in seq(1,7)) {

  data.sub <- smith.input[smith.input$degree == deg, ]
  # Adding some variation to PO to avoid error when computing PDFs (needs slight variation)
  if (deg == 1) {
    data.sub$ibdprop = data.sub$ibdprop + runif(length(data.sub$ibdprop), -0.25, 0.25)
    data.sub$ibdcount = data.sub$ibdcount + runif(length(data.sub$ibdcount), -0.25, 0.25)
  }

  write.table(data.sub,
              file = paste0("1000g-ibd-simulations/smith2022/train/train_",deg,".csv"),
              sep = ",", col.names=FALSE, quote = F, row.names = F)
}

cat(nrow(smith.input))
