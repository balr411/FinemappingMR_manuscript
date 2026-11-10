# Packages used by the workflow scripts. renv scans this file when snapshotting;
# it is not run by the workflow.
library("argparser")
library("GWASBrewer")
library("TwoSampleMR")
library("susieR")
library("hapsim")
library("dplyr")
library("Matrix")
library("data.table")
library("matrixStats")
library("coloc")
library("stringr")
library("plyr")
library("mr.raps")
library("finemappingMR")   # balr411/finemappingMR
library("gsmr2")           # jianyanglab/gsmr2
library("cisMRcML")        # ZhaotongL/cisMRcML
library("genio")           # CRAN (used for the misspecified LD simulations)
library("reticulate")      # CRAN (PanUKBB analysis)
library("GenomicRanges")   # Bioconductor (PanUKBB analysis)
library("GFA")             # jean997/GFA (PanUKBB cross-trait LDSC)
