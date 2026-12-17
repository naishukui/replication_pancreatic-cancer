setwd("/rsrch6/home/biostatistics/nkui/csmGmm_reproduce/Fig4")
here::i_am("Fig4/ukb_rep.R")

# load libraries
library(data.table)
library(dplyr)
library(devtools)
library(ks)
library(csmGmm)
library(here)
library(locfdr)
library(stringr)

codePath <- c(here::here("SupportingCode"))
toBeSourced <- list.files(codePath, "\\.R$")
purrr::map(paste0(codePath, "/", toBeSourced), source)

args <- commandArgs(trailingOnly=TRUE)
replication <- TRUE

# controls convergence of EM algorithms
oldEps <- 0.01
newEps <- 10^(-5)

initPiList <- list(c(0.82), c(0.02, 0.02), c(0.02, 0.02), c(0.1))
initMuList <- list(matrix(data=0, nrow=2, ncol=1), matrix(data=c(0, 3, 0, 6), nrow=2),
                   matrix(data=c(3, 0, 6, 0), nrow=2), matrix(data=c(8, 8), nrow=2))

# Set the base directory for your I/O files
base_dir <- "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/"

# 1. Define configuration for the three runs
runs <- list(
  usjp = list(
    suffix = "usjp",
    z_cols = c("Zus", "Zjp"),
    p_cols = c("pUS", "pJP"),
    marker = "chrpos" # Change to "marker.x" if that is what your dataset uses
  ),
  useu = list(
    suffix = "useu",
    z_cols = c("Zus", "Zeu"),
    p_cols = c("pUS", "pEU"),
    marker = "chrpos"
  ),
  eujp = list(
    suffix = "eujp",
    z_cols = c("Zeu", "Zjp"),
    p_cols = c("pEU", "pJP"),
    marker = "chrpos"
  )
)

# 2. Loop through each population pair
for (run_name in names(runs)) {
  
  message(paste("Starting csmGmm run for:", run_name))
  cfg <- runs[[run_name]]
  
  # Define dynamic file paths
  file_in      <- file.path(base_dir, paste0("gwas_meta_real2_", cfg$suffix, "_38.tsv"))
  file_newlfdr <- file.path(base_dir, paste0("newlfdr_real2_", cfg$suffix, "_38.txt"))
  file_out     <- file.path(base_dir, paste0("rep_real2_", cfg$suffix, "_38.txt"))
  lfdr_out     <- file.path(base_dir, paste0("rep_real2lfdr_", cfg$suffix, "_38.txt"))
  file_muInfo  <- file.path(base_dir, paste0("muInfo_", cfg$suffix, "_38.txt"))
  file_piInfo  <- file.path(base_dir, paste0("piInfo_", cfg$suffix, "_38.txt"))
  
  # Load data
  combo <- fread(file_in)
  
  # Select dynamic Z and P columns
  testDat <- combo %>% select(all_of(c(cfg$z_cols, cfg$p_cols))) %>% as.matrix()
  
  # adjust so test statistics are not too large for R
  for (col_it in 1:(ncol(testDat)/2)) {
    tooBig <- which(testDat[, col_it] > 8.1)
    tooSmall <- which(testDat[, col_it] < -8.1)
    if (length(tooBig) > 0) {
      testDat[tooBig, col_it] <- 8.1
    }
    if (length(tooSmall) > 0) {
      testDat[tooSmall, col_it] <- -8.1
    }
  }
  
  # adjust so p-values are not 0 or 1
  for (col_it in ((ncol(testDat)/2)+1):ncol(testDat)) {
    tooBig <- which(testDat[, col_it] == 1)
    tooSmall <- which(testDat[, col_it] == 0)
    minVal <- min(testDat[which(testDat[, col_it] > 0), col_it]) 
    if (length(tooBig) > 0) {                
      testDat[tooBig, col_it] <- 0.999        
    }        
    if (length(tooSmall) > 0) {                
      testDat[tooSmall, col_it] <- minVal          
    }
  }
  
  # Run EM algorithm (using the first 2 columns which are the Z-scores)
  newRes <- symm_fit_ind_EM(testStats = testDat[, 1:2], 
                            sameDirAlt = replication, 
                            initMuList = initMuList, 
                            initPiList = initPiList, 
                            eps = newEps)
  
  # Write EM algorithm results
  write.table(newRes$lfdrResults, file_newlfdr, append=F, quote=F, row.names=F, col.names=T)
  write.table(do.call(cbind, newRes$muInfo), file_muInfo, append=F, quote=F, row.names=F, col.names=T)
  write.table(do.call(cbind, newRes$piInfo), file_piInfo, append=F, quote=F, row.names=F, col.names=T)
  
  #----------------summarize-----------------------------#
  # nominal fdr
  fdrLimitNew <- 0.1
  
  # new 
  tempNew <- fread(file_newlfdr, header=T, data.table=F)
  
  # Dynamically select the Z scores and the marker column
  tempDat <- combo %>% select(all_of(cfg$z_cols), all_of(cfg$marker)) %>%
    mutate(origIdx = 1:nrow(.)) %>%   
    mutate(newLfdr = tempNew$x) %>%
    arrange(newLfdr) %>%
    mutate(cumNew = cummean(newLfdr)) %>%
    mutate(rejNew = ifelse(cumNew < fdrLimitNew, 1, 0)) %>%
    arrange(origIdx)
  
  # any rejection
  tempDat <- tempDat %>% mutate(rejAny = ifelse( rejNew == 1, 1, 0))
  rejectDat <- tempDat %>% filter(rejAny == 1)
  
  # Extract POS from the marker column dynamically
  tempDat$pos <- str_extract(tempDat[[cfg$marker]], "(?<=:)[0-9]+")
  rejectDat$pos <- str_extract(rejectDat[[cfg$marker]], "(?<=:)[0-9]+")
  
  # Write summarized results
  write.table(tempDat, lfdr_out, append=F, quote=F, row.names=F, col.names=T, sep='\t')
  write.table(rejectDat, file_out, append=F, quote=F, row.names=F, col.names=T, sep='\t')
  
  message(paste("Finished run for:", run_name, "- Found", nrow(rejectDat), "rejections.\n"))
}
