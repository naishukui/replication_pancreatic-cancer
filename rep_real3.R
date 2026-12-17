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


# real data location
file_in <-"/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/gwas_meta_real3_38.tsv"
file_newlfdr <- "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/newlfdr_real3_38.txt"
file_out <- "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/rep_real3_38.txt"
lfdr_out <- "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/rep_real3lrdr_38.txt"
outputDir <- "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/"

# controls convergence of EM algorithms
oldEps <- 0.01
newEps <- 10^(-5)

combo <- fread(file_in)
testDat <- combo %>% select(Zus, Zeu,Zjp, pUS, pEU,pJP)   # real data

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
#real data
write.table(newRes$lfdrResults, file_newlfdr, append=F, quote=F, row.names=F, col.names=T)
write.table(do.call(cbind, newRes$muInfo), paste0(outputDir, "muInfo_real3_38.txt"), append=F, quote=F, row.names=F, col.names=T)
write.table(do.call(cbind, newRes$piInfo), paste0(outputDir, "piInfo_real3_38.txt"), append=F, quote=F, row.names=F, col.names=T)


#----------------summarize-----------------------------#
# nominal fdr
fdrLimitNew <- 0.1

# results
allResults <- c()

# hold temporary results
tempRes <- data.frame(Method=c("New"), numReject=NA)

# new 
tempNew <- fread(file_newlfdr, header=T, data.table=F)

tempDat <- combo %>% select(Zus, Zeu, Zjp, chrpos) %>% #-------changed chrpos to variant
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


rejectDat$pos <- str_extract(rejectDat$chrpos, "(?<=:)[0-9]+")
rejectDat$chr <- sub("(\\d+):.*", "\\1", rejectDat$chrpos)
write.table(rejectDat, file_out, append=F, quote=F, row.names=F, col.names=T, sep='\t')

tempDat$pos <- str_extract(tempDat$chrpos, "(?<=:)[0-9]+")
tempDat$chr <- sub("(\\d+):.*", "\\1", tempDat$chrpos)
write.table(tempDat, lfdr_out, append=F, quote=F, row.names=F, col.names=T, sep='\t')




