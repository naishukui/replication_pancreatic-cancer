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
subfolder <- "chr1pop3e10/"
inputDir <-paste0( "/rsrch6/home/biostatistics/nkui/1000genomes/gwas_summary/",subfolder)
outputDir <- paste0("/rsrch6/home/biostatistics/nkui/1000genomes/csmGmm_rep/",subfolder)

args <- commandArgs(trailingOnly=TRUE)
es_number <- as.numeric(args[1])
run_number  <- as.numeric(args[2])
effect_sizes <- c(0.5, 1, 1.5, 2)
es <- effect_sizes[es_number]

replication <- TRUE

  
  file_in <- paste0(inputDir,"gwas_meta_es", es, "_run", run_number, ".txt")
  file_newlfdr <- paste0(outputDir,"newlfdr_es", es, "_run", run_number, ".txt")
  file_out <- paste0(outputDir,"gwas_rep_es", es, "_run", run_number, ".txt")
  
  # controls convergence of EM algorithms
  oldEps <- 0.01
  newEps <- 10^(-5)
  
  combo <- fread(file_in)
  testDat <- combo %>% select(Zaf, Zeu,Zea, pAF, pEU,pEA)
  testDat <- testDat %>% as.matrix(.)
  
  # adjust so test statistics are not too large for R
  testDat <- testDat %>% as.matrix(.)
  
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
  
  
  # initPiList <- list(c(0.82), c(0.02, 0.02), c(0.02, 0.02), c(0.1))
  # initMuList <- list(matrix(data=0, nrow=2, ncol=1), matrix(data=c(0, 3, 0, 6), nrow=2),
  #                    matrix(data=c(3, 0, 6, 0), nrow=2), matrix(data=c(8, 8), nrow=2))
  # newRes <- symm_fit_ind_EM(testStats = testDat[, 1:2], sameDirAlt = replication, initMuList = initMuList, initPiList = initPiList, eps=newEps)
  
  
  #3way
  initPiList <- list(c(0.82))
  for (i in 2:7) {initPiList[[i]] <- c(0.08 / 12, 0.08 / 12)}
  initPiList[[8]] <- c(0.1)
  tempH <- expand.grid(c(0, 1), c(0, 1), c(0, 1)) %>%
    mutate(s = Var1 + Var2 + Var3) %>%
    arrange(s) %>%
    select(-s) %>%
    as.matrix(.)
  initMuList <- list(matrix(data=0, nrow=3, ncol=1))
  for (i in 2:7) {
    initMuList[[i]] <- cbind(rep(2, 3), rep(5, 3))
  }
  initMuList[[8]] <- matrix(data=c(8, 8, 8), nrow=3)
  
  newRes <- symm_fit_ind_EM(testStats = testDat[, 1:3], initMuList = initMuList, initPiList = initPiList, eps = newEps)
  
  write.table(newRes$lfdrResults, file_newlfdr, append=F, quote=F, row.names=F, col.names=T)
  write.table(do.call(cbind, newRes$muInfo), paste0(outputDir, "muInfo_es",es,"_run",run_number,".txt"), append=F, quote=F, row.names=F, col.names=T)
  write.table(do.call(cbind, newRes$piInfo), paste0(outputDir, "piInfo_es",es,"_run",run_number,".txt"), append=F, quote=F, row.names=F, col.names=T)
  
  #----------------summarize-----------------------------#
  # nominal fdr
  fdrLimitNew <- 0.1
  
  # results
  allResults <- c()
  
  # hold temporary results
  tempRes <- data.frame(Method=c("New"), numReject=NA)
  
  # new 
  tempNew <- fread(file_newlfdr, header=T, data.table=F)
  
  tempDat <- combo %>% select(Zaf,Zeu, Zea, marker.x) %>% #-------changed chrpos to variant
    mutate(origIdx = 1:nrow(.)) %>%   
    mutate(newLfdr = tempNew$x) %>%
    arrange(newLfdr) %>%
    mutate(cumNew = cummean(newLfdr)) %>%
    mutate(rejNew = ifelse(cumNew < fdrLimitNew, 1, 0)) %>%
    arrange(origIdx)
  
  tempRes$numReject[1] <- sum(tempDat$rejNew)
  sum(tempDat$rejNew)
  
  # any rejection
  tempDat <- tempDat %>% mutate(rejAny = ifelse( rejNew == 1, 1, 0))
  rejectDat <- tempDat %>% filter(rejAny == 1)
  
  
  rejectDat$pos <- str_extract(rejectDat$marker.x, "(?<=:)[0-9]+")
  
  write.table(rejectDat, file_out, append=F, quote=F, row.names=F, col.names=T, sep='\t')
  
  # number_rep <- sum(rejectDat$pos  %in% causal_pos)
  # print(paste("replication analysis identified",number_rep, "causal variants out of",dim(rejectDat)[1],"significant results" ))
  


