library(data.table)
library(gdsfmt)
library(SeqArray)
library(SeqVarTools)
library(STAAR)
library(STAARpipeline)
args <- commandArgs(trailingOnly=TRUE)
population_index <- as.numeric(args[1])
effect_size_index <- as.numeric(args[2])
run_number <- as.numeric(args[3])
effect_num <- 10
subfolder <- "chr1pop3e10"
# Set the working directory once at the beginning
setwd("/rsrch6/home/biostatistics/nkui/1000genomes/")
set.seed(run_number)

effect_sizes_vec <- c(0.5, 1, 1.5, 2)
population_vec <- c("AFR", "EUR","EAS")
effect_size <- effect_sizes_vec[effect_size_index]
population <- population_vec[population_index]
# Read common variants once
commonvariant <- as.vector(read.table("data/commonvariant3.txt", header = TRUE, sep = "\t"))$x
indices <- seq(from = 33, to = length(commonvariant), by = floor(length(commonvariant) / effect_num)) 
effect_num <- length(indices)
causal_variant <- commonvariant[indices]
beta <- rep(effect_size,effect_num)
beta[1:effect_num/2] <- beta[1:effect_num/2] * -1

gds_file_path <- paste0("data/", population, "_chr1.gds")
gdsfile <- seqOpen(gds_file_path)
seqSetFilter(gdsfile, variant.id = causal_variant)

Geno <- seqGetData(gdsfile, "$dosage")
genotype <- matrix_flip(Geno)
geno <- genotype$Geno

prs <- apply(geno, 1, function(x) {
  sum(x * beta)
})
beta0 <- -1
prob <- exp(beta0 + prs) / (1 + exp(beta0 + prs))
sample.id <- seqGetData(gdsfile, "sample.id")
n_size <- length(sample.id)
# Define a function to perform the GWAS for a given population

   #this is the simulation part
  pheno <- rbinom(length(prob), 1, prob)
  phenodata <- data.frame(sample.id, pheno)
 
write.table(phenodata, paste0("gwas_summary/",subfolder,"/pheno", population, "_es", effect_size, "_run", run_number, ".txt"), 
              append = FALSE, quote = FALSE, row.names = FALSE, col.names = TRUE, sep = '\t')
  
  
  #phenodata <- read.table(paste0("gwas_summary/pheno", population, ".txt"), header = TRUE, sep = "\t")
  seqResetFilter(gdsfile)
  
  # Set up variant filters and retrieve data
  seqSetFilter(gdsfile, variant.id = commonvariant)
  position <- seqGetData(gdsfile, "position")
  variantid <- seqGetData(gdsfile, "variant.id")
  REF <- as.character(seqGetData(gdsfile, "$ref"))
  ALT <- as.character(seqGetData(gdsfile, "$alt"))
  Geno <- seqGetData(gdsfile, "$dosage")
  
  # Process genotype data
  genotype <- matrix_flip(Geno)
  geno <- genotype$Geno
  MAF <- genotype$MAF
  
  ref_freq <- colMeans(Geno) /2
  alt_freq <- 1 - ref_freq
  
  flip <- genotype$MAF != alt_freq
  effect_allele <- ifelse(flip, REF, ALT)
  other_allele <- ifelse(flip, ALT, REF)
  
  gwas_summary <- data.frame()
  
  # Loop through each SNP
  for (i in 1:length(variantid)) {
    geno1snp <- geno[, i]
    reg_data <- data.frame(
      pheno = phenodata$pheno,
      geno = geno1snp
    )
    
    gwas_model <- glm(pheno ~ geno, data = reg_data, family = "binomial")
    
    summary_stats <- summary(gwas_model)$coefficients
    p_val <- summary_stats["geno", "Pr(>|z|)"]
    beta_val <- summary_stats["geno", "Estimate"]
    se_val <- summary_stats["geno", "Std. Error"]
    
    gwas_summary <- rbind(gwas_summary, data.frame(
      chr = 1,
      N = n_size,
      pos = position[i],
      variant = variantid[i],
      effect_allele = effect_allele[i],
      other_allele = other_allele[i],
      allele_freq = MAF[i],
      pvalue = p_val,
      beta = beta_val,
      se = se_val,
      marker = paste0(1, ":", position[i], ":", effect_allele[i])
    ))
    
    
    # Optional: Print progress
    if (i %% 1000 == 0) {
      cat("Processed", i, "SNPs for", population, "...\n")
    }
  }
  
  # Write the summary table
  write.table(gwas_summary, paste0("gwas_summary/",subfolder,"/gwas_summary", population, "_es", effect_size, "_run", run_number, ".txt"), 
              append = FALSE, quote = FALSE, row.names = FALSE, col.names = TRUE, sep = '\t')
  
  # Close the GDS file
  seqClose(gdsfile)

