# Load necessary libraries
library(data.table)
library(dplyr)
library(ggplot2)

library(SeqArray)
library(pROC)

# --- Configuration ---
BASE_DIR <- "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/"
GDS_DIR <- "/rsrch6/home/biostatistics/nkui/ukbiobank_gds/"
GDS_DIR2 <- "/rsrch6/home/biostatistics/nkui/ukbiobank/output6/agds/"

#load UKB test sample ID and covaraites
clinicalPRSdat <- fread("/rsrch6/home/biostatistics/nkui/forPRS/prs_cohort_20230708.txt")
#load MDA test sample ID and covaraites
#clinicalPRSdat <- read.table(file = "/rsrch6/home/biostatistics/nkui/ukbiobank/S2_covar.txt", header = TRUE,sep='\t') 
#setnames(clinicalPRSdat, "aff", "pancCancer")
#Source1 : significant 158 SNPs from GWAS catalogue
gwas_snp <- read.table("/rsrch6/home/biostatistics/nkui/forPRS/revision/pdac_t2d_pleio_topsnps_20251015.txt", header = TRUE)

gwas_cat <- gwas_snp %>%
  filter(gwascat == 1) %>%
  select(
    CHR = chromosome,
    POS = base_pair_location, #build38
    #POS = BP37, #build38
    # REF = effect_allele,
    # ALT = other_allele,
    # Est = beta # changed from ukbBeta
    
    REF = ukbEA,
    ALT = ukbNEA,
    Est = ukbBeta 
  ) %>%
  mutate(chrpos = paste(CHR, POS, sep = ":"))  #mutate(uniqueid = paste(CHR, POS, REF, ALT, sep = ":")) %>%

est_mean <- mean(gwas_cat$Est, na.rm = TRUE)
est_sd <- sd(gwas_cat$Est, na.rm = TRUE)
# Keep rows where the absolute difference from the mean is <= 2 SDs
gwas_known <- subset(gwas_cat, abs(Est - est_mean) <= 2 * est_sd)

# write.table(gwas_known, paste0(BASE_DIR, "gwas_known.txt"), append=F, quote=F, row.names=F, col.names=T)

#Source2 : SNPs from GWAS meta analysis from three populations build37
# gwas_meta1 <- fread(paste0(BASE_DIR, "gwas_old/gwas_meta_real2_usjp.tsv"))
# gwas_meta2 <- fread(paste0(BASE_DIR, "gwas_old/gwas_meta_real2_useu.tsv"))
# gwas_meta3 <- fread(paste0(BASE_DIR, "gwas_old/gwas_meta_real2_eujp.tsv"))
# gwas_meta123 <- fread(paste0(BASE_DIR, "gwas_old/gwas_meta_real3.tsv"))
# 
# rejects1o <- fread(paste0(BASE_DIR, "rep_real2_usjp.txt"))
# rejects2o <- fread(paste0(BASE_DIR, "rep_real2_useu.txt"))
# rejects3o <- fread(paste0(BASE_DIR, "rep_real2_eujp.txt"))
# rejects_all3o <- fread(paste0(BASE_DIR, "rep_real3.txt"))

#Source2 : SNPs from GWAS meta analysis from three populations build38
BASE_DIR <- "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/"

gwas_meta1 <- fread(paste0(BASE_DIR, "gwas_meta_real2_usjp_38.tsv"))
gwas_meta2 <- fread(paste0(BASE_DIR, "gwas_meta_real2_useu_38.tsv"))
gwas_meta3 <- fread(paste0(BASE_DIR, "gwas_meta_real2_eujp_38.tsv"))
gwas_meta123 <- fread(paste0(BASE_DIR, "gwas_meta_real3_38.tsv"))
# gwas_meta123old <- fread("/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/gwas_old/gwas_meta_real3.tsv")


rejects1 <- fread(paste0(BASE_DIR, "rep_real2_usjp_38.txt"))
rejects2 <- fread(paste0(BASE_DIR, "rep_real2_useu_38.txt"))
rejects3 <- fread(paste0(BASE_DIR, "rep_real2_eujp_38.txt"))
rejects_all3 <- fread(paste0(BASE_DIR, "rep_real3_38.txt"))

candidate_snp1 <- gwas_meta1 %>% filter(chrpos %in% rejects1$chrpos)
candidate_snp2 <- gwas_meta2 %>% filter(chrpos %in% rejects2$chrpos)
candidate_snp3 <- gwas_meta3 %>% filter(chrpos %in% rejects3$chrpos)
candidate_snp_all3 <- gwas_meta123 %>% filter(chrpos %in% rejects_all3$chrpos)

candidate_snp_clean1 <- candidate_snp1 %>%
  select(CHR, POS, EAus, NEAus, betaUS, chrpos) %>%
  rename(ALT = EAus, 
         REF = NEAus, 
         Est = betaUS)

candidate_snp_clean2 <- candidate_snp2 %>%
  select(CHR, POS, EAus, NEAus, betaUS, chrpos) %>%
  rename(ALT = EAus, 
         REF = NEAus, 
         Est = betaUS)

candidate_snp_clean3 <- candidate_snp3 %>%
  select(CHR, POS, EAeu, NEAeu, betaEU, chrpos) %>%
  rename(ALT = EAeu, 
         REF = NEAeu, 
         Est = betaEU)

candidate_snp_cleanall <- candidate_snp_all3 %>%
  select(CHR, POS, EAus, NEAus, betaUS, chrpos) %>%
  rename(ALT = EAus, 
         REF = NEAus, 
         Est = betaUS)

# write.table(candidate_snp_clean1, paste0(BASE_DIR, "rejects_usjp.txt"), append=F, quote=F, row.names=F, col.names=T)
# write.table(candidate_snp_clean2, paste0(BASE_DIR, "rejects_useu.txt"), append=F, quote=F, row.names=F, col.names=T)
# write.table(candidate_snp_clean3, paste0(BASE_DIR, "rejects_eujp.txt"), append=F, quote=F, row.names=F, col.names=T)
# write.table(candidate_snp_cleanall, paste0(BASE_DIR, "rejects_allnew.txt"), append=F, quote=F, row.names=F, col.names=T)


gwas_cutoffs <- c(0,1, 5e-4, 5e-5, 5e-6, 5e-7, 5e-8)
#gwas_cutoffs <- c( 5e-4, 5e-5, 5e-6, 5e-7, 5e-8)
#gwas_cutoffs <- c(0)

auc_results <- list()
all_roc_data <- data.frame()
all_or_data <- data.frame() 

for (i in seq_along(gwas_cutoffs)) {
  cutoff <- gwas_cutoffs[i]
  
  if (cutoff == 0) {
    # Replication method: SNPs NOT in the 'rejects' list (Passed QC/Replication)
    method_name <- "Replication"
     # candidate_snp_123 <- rbind(candidate_snp_clean1,candidate_snp_clean2,candidate_snp_clean3)
     # candidate_snp <- unique(candidate_snp_123, by = "chrpos")
     #candidate_snp <- candidate_snp_clean1 # us-jp only
     candidate_snp <- candidate_snp_cleanall # 3way
  } else if (cutoff ==1){
    method_name <- "Simple 5e-03"
    threshold <-  5e-3
    
    sig <- gwas_meta123[pJP < threshold  & pUS < threshold & pEU < threshold]
    candidate_temp<- sig[sign(betaJP) == sign(betaUS) & sign(betaEU)== sign(betaUS)]
    candidate_snp <- candidate_temp %>%
      select(CHR, POS, EAus, NEAus, betaUS, chrpos) %>%
      rename(ALT = EAus,
             REF = NEAus,
             Est = betaUS)
    
    # sig <- gwas_meta1[pJP < threshold  & pUS < threshold ]
    # candidate_temp<- sig[sign(betaJP) == sign(betaUS)]
    # candidate_snp <- candidate_temp %>%
    #   select(CHR, POS, EAus, NEAus, betaUS, chrpos) %>%
    #   rename(ALT = EAus,
    #          REF = NEAus,
    #          Est = betaUS)
    
  } else {
    # Meta-analysis Cutoff method: p_meta < cutoff
    method_name <- paste0("Meta ", cutoff)
 
    candidate_temp <- gwas_meta123[p_meta < cutoff, ]
    #candidate_temp <- gwas_meta1[p_meta < cutoff, ]
    
    candidate_snp <- candidate_temp %>%
      select(CHR, POS, EAus, NEAus, betaUS, chrpos) %>%
      rename(ALT = EAus,
             REF = NEAus,
             Est = betaUS)
     #write.table(candidate_snp, paste0(BASE_DIR, "meta_new.txt"), append=F, quote=F, row.names=F, col.names=T)

   }
  
  setDT(candidate_snp)
  setDT(gwas_known)
  combined_dt <- rbind(gwas_known,candidate_snp)
  #combined_dt <- candidate_snp
  candidate_snp_plus <- unique(combined_dt, by = "chrpos") 
  
  num_snps <- nrow(candidate_snp_plus)
  print(paste0("--- Running Method: ", method_name, " (SNPs: ", num_snps, ") ---"))
  
  
  # --- Step 2: Extract Genotypes from GDS Files ---
  geno_all <- clinicalPRSdat# Reset geno_all for each run
  snpInfo <- data.frame(chromosome = c(), position = c(), REF = c(), ALT = c(), rsid = c())
  
  rejects_chr <- as.numeric(names(table(candidate_snp_plus$CHR))) 
  
  for (chr in rejects_chr) {
    #UKB
    gdsfile <- seqOpen(paste0(GDS_DIR, "ukb_imp_chr", chr, "_v3_qc.gds"), allow.duplicate = TRUE)
    #MDA
    #gdsfile <- seqOpen(paste0(GDS_DIR2, "chr", chr, ".gds"), allow.duplicate = TRUE)
    
    gwas_chr <- candidate_snp_plus %>% filter(CHR == chr)
    
    # Get all variant info from GDS for the current chromosome
    # chromosome <- as.numeric(seqGetData(gdsfile, "chromosome"))
    # position <- as.numeric(seqGetData(gdsfile, "position"))
    
    chromosome <- read.gdsn(index.gdsn(gdsfile, "chr38"))
    position  <- read.gdsn(index.gdsn(gdsfile, "position38"))
    
    REF <- as.character(seqGetData(gdsfile, "$ref"))
    ALT <- as.character(seqGetData(gdsfile, "$alt"))
    #for UKB
    rsid <- seqGetData(gdsfile, "annotation/id")
    #for MDA
    #rsid <- seqGetData(gdsfile, "annotation/info/FunctionalAnnotation/rsid")
    variant.id <- as.numeric(seqGetData(gdsfile, "variant.id"))
    
    gds_df <- data.frame(CHR = chromosome, POS = position, REF, ALT, rsid = rsid, variant.id)
    gds_df <- gds_df %>% distinct(rsid, .keep_all = TRUE)
    
    # Match variants between GWAS results and GDS file (by CHR, POS, and allele check)
    matched_variants <- gwas_chr %>%
      inner_join(gds_df, by = c("CHR", "POS")) %>% 
      # filter((REF.x == REF.y ) |
      #          (REF.x == ALT.y ))
      filter((REF.x == REF.y & ALT.x == ALT.y) |
             (REF.x == ALT.y & ALT.x == REF.y))
      # filter((EAus == REF & NEAus == ALT) | 
      #        (EAus == ALT & NEAus == REF))
    
    # Filter GDS to the matched variants and target samples
    
    print(paste0("CHR",chr,", ", nrow(matched_variants)," variants matched by POS and allele out of ",nrow(gwas_chr), " variants in catalogue data" ) ) 
    
    
    if (nrow(matched_variants)==0) {
      seqClose(gdsfile)
      next
    } else{
      
    is.in <- variant.id %in% matched_variants$variant.id
    seqSetFilter(gdsfile, sample.id = clinicalPRSdat$ID, variant.id = variant.id[is.in])
    
    filt_vid <- as.numeric(seqGetData(gdsfile, "variant.id"))
    idx <- match(filt_vid, variant.id)          # rows in the full-length vectors
    
    # Extract Genotype Data (Dosage) and SNP Info
    sub_snp_info <- data.frame(
      # CHR = as.numeric(seqGetData(gdsfile, "chromosome")),
      # POS = as.numeric(seqGetData(gdsfile, "position")),
      CHR  = chromosome[idx],                    # build38, length = 53
      POS  = position[idx],                      # build38, length = 53
      REF = seqGetData(gdsfile, "$ref"),
      ALT = seqGetData(gdsfile, "$alt"),
      rsid = seqGetData(gdsfile, "annotation/id")#UKB
      # rsid <- seqGetData(gdsfile, "annotation/info/FunctionalAnnotation/rsid") #MDA

    )
    subsampleID <- seqGetData(gdsfile, "sample.id")
     subrsid <- seqGetData(gdsfile, "annotation/id")#UKB
    #subrsid <- seqGetData(gdsfile, "annotation/info/FunctionalAnnotation/rsid") #MDA
     genotype <- SeqArray::seqGetData(gdsfile, "annotation/format/DS")# UKB
    #genotype <- seqGetData(gdsfile, "$dosage") #MDA
    
    #----------------------------------------------------------------------------#
    if (ncol(genotype) > 1) {
      
      cor_mat <- cor(genotype, use = "pairwise.complete.obs")
      
      drop_indices <- c()
      
      for (i in 1:(ncol(cor_mat) - 1)) {
        if (i %in% drop_indices) next # Skip if i is already dropped
        
        for (j in (i + 1):ncol(cor_mat)) {
          if (j %in% drop_indices) next # Skip if j is already dropped
          
          if (!is.na(cor_mat[i, j]) && cor_mat[i, j] > 0.3) {
            drop_indices <- c(drop_indices, j) # Mark the second variant (j) for removal
          }
        }
      }
      
      # If there are variants to drop, subset the data
      if (length(drop_indices) > 0) {
        keep_indices <- setdiff(1:ncol(genotype), drop_indices)
        
        # Subset genotype matrix
        genotype <- genotype[, keep_indices, drop = FALSE]
        
        # Subset metadata to match
        sub_snp_info <- sub_snp_info[keep_indices, ]
        subrsid <- subrsid[keep_indices]
        
        print(paste0("Removed ", length(drop_indices), " variants due to correlation > 0.3"))
      }
    }

    #----------------------------------------------------------------------------#
    geno <- as.data.frame(genotype)
    colnames(geno) <- subrsid 
    geno <- geno %>% mutate(ID = subsampleID) 
    geno_all <- merge(geno_all, geno, by = "ID")
    
    snpInfo <- rbind(snpInfo, sub_snp_info)
    
    seqClose(gdsfile)
    }
  }
  
  # --- Step 3: PRS Calculation ---
  snpTab <- geno_all
  prsStats <- candidate_snp_plus
  combo <- merge(prsStats, snpInfo, by = c("CHR", "POS"))
  dim(combo)
  num_snps_new <- nrow(combo)
  prsScoreVec <- rep(0, nrow(snpTab))
  
 # combo <- combo[!is.na(rsid.y)]#----- for eu and jp data change this to rsid
  
  for (snp_it in 1:nrow(combo)) {
    riskA <- combo$ALT.x[snp_it]  #change EAjp to ALT
    tempCol <- which(colnames(snpTab) == combo$rsid[snp_it])
    
    noFlip <- combo$REF.y[snp_it] == riskA
    
    if (noFlip) {
      tempCount <- 2 - snpTab[[tempCol]] 
    } else {
      tempCount <- snpTab[[tempCol]]
    }
    
    tempWeight <- combo$Est[snp_it] #change betaUS to Est
    prsScoreVec <- prsScoreVec + tempWeight * tempCount
  }
  
  # Standardize PRS
  prsDF <- data.frame(ID = snpTab$ID, gPRS = prsScoreVec) %>%
    mutate(gPRS = gPRS - mean(gPRS)) %>%
    mutate(gPRS = gPRS / sd(gPRS))
  
  mainEffPRSdat <- merge(clinicalPRSdat, prsDF, by="ID")
  
  gc <- roc(mainEffPRSdat$pancCancer ~ mainEffPRSdat$gPRS, quiet = TRUE)
  auc_ci <- ci.auc(gc, method = "delong", conf.level = 0.95)

  # Store AUC result
  auc_results[[method_name]] <- list(
    AUC = as.numeric(auc(gc)),
    CI_lower = as.numeric(auc_ci[1]),
    CI_upper = as.numeric(auc_ci[3]),
    N_SNPs = num_snps_new
  )
  
  # 1. Get the coordinates directly from the pROC object (gc)
  roc_coords <- data.frame(
    specificity = gc$specificities,
    sensitivity = gc$sensitivities
  )
  
  # 2. Add method/AUC information
  roc_dt <- as.data.table(roc_coords)
  roc_dt[, AUC := round(gc$auc[1], 3)]
  roc_dt[, method := paste0(method_name, " (AUC: ", AUC, " SNPs: ", num_snps_new, ")" )]
  
  # 3. Append to the master data frame
  all_roc_data <- rbind(all_roc_data, roc_dt) 
  # *** Removed the single ROC plot and ggsave in the loop ***
  print(paste0("AUC (95% CI): ", round(auc(gc), 3), " (", round(auc_ci[1], 3), "-", round(auc_ci[3], 3), ")"))
  
  #----------------------#
  # --- Step 5: OR Calculation and Data Collection ---
  
  # Calculate Deciles (10 groups, as in your original code)
  mainEffPRSdat[, PRS_Group := ntile(gPRS, 10)]
  mainEffPRSdat[, PRS_Group := factor(PRS_Group, levels = 1:10)]
  mainEffPRSdat[, PRS_Group := relevel(PRS_Group, ref = "1")]
  
  model_or <- glm(pancCancer ~ PRS_Group,
                  data = mainEffPRSdat,
                  family = binomial(link = "logit"))
  
  OR_data_raw <- exp(cbind(OR = coef(model_or), confint(model_or)))
  OR_dt <- as.data.table(OR_data_raw)
  setnames(OR_dt, old = c("OR", "2.5 %", "97.5 %"),
           new = c("OR", "LOWER_CI", "UPPER_CI"))
  
  # The factor levels must match the number of deciles used (10 here)
  OR_dt[, Group := factor(c(1, 2:10), levels = 1:10)]
  OR_dt[Group == 1, `:=`(OR = 1, LOWER_CI = 1, UPPER_CI = 1)]
  
  # *** NEW: Add method information and collect data ***
  OR_dt[, method := method_name]
  all_or_data <- rbind(all_or_data, OR_dt) # Collect data for combined plot

}

auc_df <- data.table::rbindlist(lapply(names(auc_results), function(name) {
  data.table::data.table(
    scenario = name,
    AUC = auc_results[[name]]$AUC,
    CI_lower = auc_results[[name]]$CI_lower,
    CI_upper = auc_results[[name]]$CI_upper,
    N_SNPs = auc_results[[name]]$N_SNPs
  )
}))

write.table(auc_df, paste0(BASE_DIR, "auc_3_prs.txt"), append=F, quote=F, row.names=F, col.names=T, sep='\t')

write.table(all_roc_data, paste0(BASE_DIR, "roc_3_prs_auc.txt"), append=F, quote=F, row.names=F, col.names=T, sep='\t')
write.table(all_or_data, paste0(BASE_DIR, "or_3_prs_auc.txt"), append=F, quote=F, row.names=F, col.names=T, sep='\t')


