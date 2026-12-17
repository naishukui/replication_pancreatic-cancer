# Build prediction model for pancreatic cancer using clinical covariates

library(dplyr)
library(magrittr)
library(data.table)
library(SeqArray)
library(pROC)

# open all the data
setwd("/rsrch3/home/biostatistics/rsun3/ukb/analysis/pancreaticGxE")
lastICD <- fread("ukb_lastFUP.txt") %>%
  select(eid, lastICD) %>%
  set_colnames(c("eid", "lastICDfup"))
anyCancerDat <- fread("ukb_any_cancer.txt") %>%
  select(eid, cancer)
anyCancerLarsDat <- fread("all_cancers_lars.txt")
deathDat <- fread("ukb_death_smoking.txt") %>%
  select(-smoking)
dobDat <- fread("dob_attended_times.txt") %>%
  merge(., deathDat, by="eid") %>%
  mutate(lastAssess = pmax(date1, date2, date3, date4, death, na.rm=TRUE))
# 4 of the times are NA because we got them from categories without times
pancDat <- fread("ukb_pancreatic_cancer_withtime_full.txt")  %>%
  mutate(primaryDeathTime = ifelse(primaryDeath > 0, primaryDeathTime, NA)) %>%
  mutate(cancer10Time = ifelse(cancer10 > 0, cancer10Time, NA)) %>%
  mutate(main10Time = ifelse(main10 > 0, main10Time, NA)) %>%
  mutate(all10Time = ifelse(all10 > 0, all10Time, NA)) %>%
  mutate(main9Time = ifelse(main9 > 0, main9Time, NA)) %>%
  mutate(all9Time = ifelse(all9 > 0, all9Time, NA)) %>%
  mutate(pancTime = pmin(primaryDeathTime, cancer10Time, main10Time, all10Time,
                         main9Time, all9Time, na.rm=TRUE))
# pancDat %>% filter(is.na(pancTime & pancCancer == 1))
# make the class of diabetes
followupDat <- dobDat %>% select(eid, lastAssess) %>%
  merge(., pancDat %>% select(eid, pancCancer, pancTime), by="eid") %>%
  merge(., lastICD, by="eid") %>%
  mutate(lastAssess = as.Date(lastAssess), pancTime = as.Date(pancTime)) %>%
  mutate(lastFUP = pmax(lastAssess, lastICDfup))

# age and sex
setwd("/rsrch3/home/biostatistics/rsun3/ukb/phenotypes")
ageSexDat <- fread("ukbAgeSex.txt", header=T, data.table=F) %>%
  set_colnames(c("ID", "Age", "Age2", "Age3", "Age4", "Sex")) %>%
  select(ID, Age, Sex) %>%
  filter(!is.na(ID) & !is.na(Age) & !is.na(Sex))

# smoking
copdDat <- fread("UKBcopd.txt") %>% select(eid, packYears, everSmoke) %>%
  filter(!is.na(everSmoke)) %>%
  set_colnames(c("ID", "packYears", "everSmoke"))

# eigenvectors
evecsDat <- fread("evecs_n502524_20200702.txt") %>%
  set_colnames(c("ID", paste0("evec", 1:40))) %>%
  select(ID, paste0("evec", 1:10)) %>%
  filter(!is.na(ID) & !is.na(evec1))

# lars pheno file
larsPheno <- fread("ukbPancreaticCancer2.txt") %>%
  set_colnames(c("ID", "pancCancer2")) %>%
  filter(!is.na(ID) & !is.na(pancCancer2))

# put it all together
allCov <- merge(followupDat, anyCancerDat, by="eid") %>%
  merge(., anyCancerLarsDat, by="eid") %>%
  merge(., ageSexDat, by.x="eid", by.y="ID") %>%
  merge(., copdDat, by.x="eid", by.y="ID") %>%
  merge(., evecsDat, by.x="eid", by.y="ID") %>%
  merge(., larsPheno, by.x="eid", by.y="ID") %>% 
  mutate(ID = paste0(eid, "_", eid)) %>%
  filter(!is.na(pancCancer) & !is.na(pancCancer2) & !is.na(Age) & !is.na(everSmoke) & !is.na(Sex)) %>%
  mutate(anyCancer = ifelse(cancer.x > 0 | cancer.y > 0 | benign > 0, 1, 0)) 

# write this down so we can use it for figures later
setwd("/rsrch3/home/biostatistics/rsun3/ukb/analysis/pancreaticGxE")
#write.table(allCov, "all_subjects_for_prs.txt", append=F, quote=F, row.names=F, col.names=T, sep='\t')

# get a snp - so we can have the right sample
setwd("/rsrch3/home/biostatistics/rsun3/ukb/gwas_data/imputed_gds")
gdsfile <- seqOpen(paste0("ukb_imp_chr", 1, "_v3_qc.gds"), allow.duplicate = TRUE)

# get the sample IDs
sampleID <- seqGetData(gdsfile, "sample.id")

# set the filter
seqSetFilter(gdsfile, variant.id=1)

# get genotypes 
seqData <- SeqArray::seqGetData(gdsfile, "annotation/format/DS")
geno <- data.frame(seqData) %>%
  set_colnames("X1") %>%
  mutate(ID = sampleID) %>%
  merge(., allCov, by="ID") 
  #filter(pancCancer == 1 | anyCancer == 0)

# get the model weights
fullMod <- glm(pancCancer ~ Age + everSmoke + Sex, 
               family=binomial(), data=geno)
summary(fullMod)$coefficients
# the model weights
weights <- summary(fullMod)$coefficients[2:nrow(summary(fullMod)$coefficients), 1]

# find no cancer sample
controlID <- geno %>% filter(anyCancer == 0) %>%
  select(ID) %>%
  unlist(.)
# get the IDs os subjects who we have snp data for
  setwd("/rsrch3/home/biostatistics/rsun3/ukb/analysis/pancreaticGxE")
haveSNPID <- fread("top_snps_20230630.txt") %>%
  select(ID) %>%
  unlist(.)

# get some matching controls
pancSubset <- geno %>% filter(pancCancer == 1)
uniqueAges <- sort(unique(pancSubset$Age))

# match by age and sex
set.seed(10)
allControls <- geno %>% filter(ID %in% controlID) %>% filter(ID %in% haveSNPID)
controlSubset <- c()
for (age_it in 1:length(uniqueAges)) {
  tempAge <- uniqueAges[age_it]
  #tempNumMales <- 10 * length(which(pancSubset$Age == tempAge & pancSubset$Sex == 1))
  #tempNumFemales <- 10 * length(which(pancSubset$Age == tempAge & pancSubset$Sex == 0))
  #tempMaleDat <- allControls %>% filter(Age == tempAge & Sex == 1) %>%
  #  sample_n(tempNumMales)
  #tempFemaleDat <- allControls %>% filter(Age == tempAge & Sex == 0) %>%
  #  sample_n(tempNumFemales)
  tempNum <- 10 * length(which(pancSubset$Age == tempAge))
  tempDat <- allControls %>% filter(Age == tempAge) %>%
    sample_n(tempNum)
  # add 
  controlSubset <- rbind(controlSubset, tempDat)
  #controlSubset <- rbind(controlSubset, tempMaleDat, tempFemaleDat)
  
  cat(age_it)
}

# prs - AUC of 0.5
clinicalPRSdat <- rbind(pancSubset, controlSubset) %>% mutate(cPRS = weights[1] * Age + weights[2] * everSmoke + weights[3] * Sex)
g <- roc(clinicalPRSdat$pancCancer ~ clinicalPRSdat$cPRS, ci=TRUE)

# write it
setwd("/rsrch3/home/biostatistics/rsun3/ukb/analysis/pancreaticGxE")
write.table(clinicalPRSdat, "prs_cohort_20230708.txt", append=F, quote=F, row.names=F, col.names=T, sep='\t')


#------------------------------------------------------------------#
#------------------------------------------------------------------#
# Add the genetic side

# open the clinical part
setwd("/rsrch3/home/biostatistics/rsun3/ukb/analysis/pancreaticGxE")
clinicalPRSdat <- fread("prs_cohort_20230708.txt")

# read the snps
snpTab <- fread("top_snps_20230701.txt") %>%
  filter(ID %in% clinicalPRSdat$ID) %>%
  merge(., clinicalPRSdat %>% select(ID, everSmoke)) %>% 
  as.data.frame(.) 
snpInfo <- fread("top_snps_info_20230702.txt") 
# read the prs weights
prsStats <- fread("prs_tab_full.txt") %>%
  mutate(EAF = NA, myEAF=NA, myBeta=NA, myP=NA, myColIdx = NA, myallele=NA)

# loop through snps
prsScoreVec <- rep(0, nrow(snpTab))
for (snp_it in 1:nrow(prsStats)) {

  # risk allele
  riskA <- prsStats$Risk.allele[snp_it]
  if (nchar(riskA) > 1) {next}
  
  # snp index
  tempIdx <- which(snpInfo$chr == prsStats$chr[snp_it] & snpInfo$BP37 == prsStats$BP37[snp_it]) 
  tempCol <- which(colnames(snpTab) == paste0("SNP", tempIdx))
  if (length(tempCol) == 0) {next} 
  prsStats$myColIdx[snp_it] <- tempCol

  # do I need to flip my allele
  prsStats$myallele[snp_it] <- substr(snpInfo$allele[tempIdx], 1, 3)
  tempFlip <- ifelse(riskA == substr(snpInfo$allele[tempIdx], 1, 1), TRUE, FALSE)
  if (tempFlip) {
    prsStats$myBeta[snp_it] <- -snpInfo$mainSNP[tempIdx]
    tempCount <- rep(2, nrow(snpTab)) - snpTab[, tempCol]
  } else {
    prsStats$myBeta[snp_it] <- snpInfo$mainSNP[tempIdx]
    tempCount <-  snpTab[, tempCol]
  }
  # record my EAF
  prsStats$myEAF[snp_it] <- mean(tempCount) / 2
  # record their EAF
  if (substr(prsStats$MAF[snp_it], 1, 1) == prsStats$Risk.allele[snp_it]) {
    prsStats$EAF[snp_it] <- as.numeric(substr(prsStats$MAF[snp_it], 3, nchar(prsStats$MAF[snp_it])))
  } else {
    prsStats$EAF[snp_it] <- 1 - as.numeric(substr(prsStats$MAF[snp_it], 3, nchar(prsStats$MAF[snp_it])))
  }
  # record my p-value 
  prsStats$myP[snp_it] <- snpInfo$mainSNPp[tempIdx] 
  # get the weight
  tempWeight <- log(prsStats$OR[snp_it])
  prsScoreVec <- prsScoreVec + tempWeight * tempCount
  cat(snp_it)
}

prsDF <- data.frame(ID = snpTab$ID, gPRS = prsScoreVec) %>%
  mutate(gPRS = gPRS - mean(gPRS)) %>%
  mutate(gPRS = gPRS / sd(gPRS))
mainEffPRSdat <- merge(clinicalPRSdat, prsDF, by="ID") %>%
  mutate(mainPRS = cPRS + gPRS)

g2 <- roc(mainEffPRSdat$pancCancer ~ mainEffPRSdat$mainPRS, ci=TRUE)

# add the interaction terms
setwd("/rsrch3/home/biostatistics/rsun3/ukb/analysis/pancreaticGxE")
catDat <- fread("gwasCatalogPancreatic_new_bp37.txt") %>%
  select(chr_new, BP37, type) %>% 
  filter(type != "main") %>%
  select(-type) %>%
  mutate(pBICS = NA) %>%
  mutate(chrpos = paste0(chr_new, ":", BP37)) 
bicsSmall <- fread("all_BICS_maf001.txt") %>%
  filter(BICS < 5 * 10^(-6)) %>%
  select(chromosome, position, BICS) %>%
  set_colnames(c("chr_new", "BP37", "pBICS")) %>%
  mutate(chrpos = paste0(chr_new, ":", BP37))
intTermsDF <- rbind(catDat, bicsSmall) %>%
  distinct(chrpos, .keep_all = T)

# cut snpInfo to just these SNPs
intInfo <- snpInfo %>% mutate(idx = 1:nrow(.)) %>%
  filter(variantID %in% c(161851, 3472271, 3961702, 150007, 1767866, 357136, 1653113, 147946, 1243343) | chrpos %in% paste0(prsStats$chr, ":", prsStats$BP37)) %>%
  #filter(variantID %in% c(4413450, 2818918, 352891, 161851, 3472271, 3961702, 150007, 1767866, 357136, 1653113, 147946, 1243343)) %>%  
  mutate(intEAF=NA) 

# loop through SNPs
intScoreVec <- rep(0, nrow(snpTab))
intScoreVecPlus <- rep(0, nrow(snpTab))
for (snp_it in 1:nrow(intInfo)) {
 
  # snp index
  tempIdx <- intInfo$idx[snp_it] 
  tempCol <- which(colnames(snpTab) == paste0("SNP", tempIdx))
  if (length(tempCol) == 0) {next} 
  tempSNP <- unlist(snpTab[, tempCol]) 

  # record my EAF
  intInfo$intEAF[snp_it] <- mean(tempSNP, na.rm=T) / 2
    
  # get the weight
  intScoreVecPlus <- intScoreVecPlus + intInfo$mainSNP[snp_it] * tempSNP + intInfo$intBeta[snp_it] * tempSNP * snpTab$everSmoke
  intScoreVec <- intScoreVec +  
    intInfo$intBeta[snp_it] * tempSNP * snpTab$everSmoke

  cat(snp_it)
}

intPRSdat <- data.frame(ID = snpTab$ID, intPRS = intScoreVec, intPRSplus = intScoreVecPlus) %>%
  mutate(intPRS = intPRS - mean(intPRS)) %>%
  mutate(intPRS = intPRS / sd(intPRS)) %>%
  mutate(intPRSplus = intPRSplus - mean(intPRSplus)) %>%
  mutate(intPRSplus = intPRSplus / sd(intPRSplus))

allPRSdat <- mainEffPRSdat %>% merge(., intPRSdat, by="ID") %>% 
  #mutate(cPRSstandard = cPRS - mean(cPRS)) %>%
  #mutate(cPRSstandard = cPRSstandard / sd(cPRSstandard)) %>%
  mutate(allPRS = intPRS + cPRS + gPRS) %>%
  mutate(genePRS = intPRS + gPRS) %>% 
  mutate(genePRSplus = intPRSplus + gPRS)
mean(allPRSdat$intPRS[which(allPRSdat$pancCancer == 1)])
mean(allPRSdat$intPRS[which(allPRSdat$pancCancer == 0)])
mean(allPRSdat$intPRSplus[which(allPRSdat$pancCancer == 1)])
mean(allPRSdat$intPRSplus[which(allPRSdat$pancCancer == 0)])


#g3 <- roc(allPRSdat$pancCancer ~ allPRSdat$allPRS, ci=TRUE)
#g3

g4 <- roc(allPRSdat$pancCancer ~ allPRSdat$gPRS, ci=TRUE)
g4

g5 <- roc(allPRSdat$pancCancer ~ allPRSdat$genePRS, ci=TRUE)
g5

g6 <- roc(allPRSdat$pancCancer ~ allPRSdat$genePRSplus, ci=TRUE)
g6

roc.test(g4, g5)
roc.test(g4, g6)










# The g5 with just genetic main effects (from gwas catalog/Gut paper) +
# interaction effects from my findings and other GxE interactino paper is 
# the best with AUC 0.62.

# The g3 with all three effects has AUC of 0.61.

# The g4 with only genetic main effects has AUC of 0.6.

# The g2 with genetic and clinical effects has AUC of 0.6 also.
  








                 






























