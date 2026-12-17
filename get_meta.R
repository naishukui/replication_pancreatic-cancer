library(data.table)
library(dplyr)

# --- 1. Read Command-Line Arguments ---
insub <- "10k/chr1pop3e100/"
outsub1 <- "10k/chr1pop2e100_afeu/"
outsub2 <- "10k/chr1pop2e100_afea/"
outsub3 <- "10k/chr1pop2e100_eaeu/"
inputDir <- paste0("/rsrch6/home/biostatistics/nkui/1000genomes/gwas_summary/",insub)
outputDir1 <- paste0("/rsrch6/home/biostatistics/nkui/1000genomes/gwas_summary/",outsub1)
outputDir2 <- paste0("/rsrch6/home/biostatistics/nkui/1000genomes/gwas_summary/",outsub2)
outputDir3 <- paste0("/rsrch6/home/biostatistics/nkui/1000genomes/gwas_summary/",outsub3)

args <- commandArgs(trailingOnly=TRUE)
run_number  <- args[1]
effect_sizes <- c(0.5, 1, 1.5, 2)
for (es in effect_sizes) {
cat("Running meta-analysis for effect size:", es, "and run:", run_number, "\n")

# --- 2. Construct Dynamic Filenames ---
file_afr <- paste0(inputDir,"gwas_summaryAFR_es", es, "_run", run_number, ".txt")
file_eur <- paste0(inputDir,"gwas_summaryEUR_es", es, "_run", run_number, ".txt")
file_eas <- paste0(inputDir,"gwas_summaryEAS_es", es, "_run", run_number, ".txt")

file_out1 <- paste0(outputDir1,"gwas_meta_es", es, "_run", run_number, ".txt")
file_out2 <- paste0(outputDir2,"gwas_meta_es", es, "_run", run_number, ".txt")
file_out3 <- paste0(outputDir3,"gwas_meta_es", es, "_run", run_number, ".txt")

# --- 3. Read and Prepare Data ---
gwas_summaryAFR <- read.table(file_afr, header = TRUE, sep = "\t")
gwas_summaryEUR <- read.table(file_eur, header = TRUE, sep = "\t")
gwas_summaryEAS <- read.table(file_eas, header = TRUE, sep = "\t")

# Calculate Z-scores and rename columns to avoid clashes
gwas_summaryAFR$Zaf <- gwas_summaryAFR$beta / gwas_summaryAFR$se
setnames(gwas_summaryAFR, old = c("pvalue", "beta", "se"), new = c("pAF", "betaAF", "seAF"))

gwas_summaryEUR$Zeu <- gwas_summaryEUR$beta / gwas_summaryEUR$se
setnames(gwas_summaryEUR, old = c("pvalue", "beta", "se"), new = c("pEU", "betaEU", "seEU"))

gwas_summaryEAS$Zea <- gwas_summaryEAS$beta / gwas_summaryEAS$se
setnames(gwas_summaryEAS, old = c("pvalue", "beta", "se"), new = c("pEA", "betaEA", "seEA"))

# --- 4. Merge and Harmonize Alleles ---
combo1 <- merge(
  gwas_summaryAFR,
  gwas_summaryEUR,
  by = c("chr", "pos", "variant"),
  all = FALSE,
  suffixes = c(".AF", ".EU") # Use cleaner suffixes
)

combo2 <- merge(
  gwas_summaryAFR,
  gwas_summaryEAS,
  by = c("chr", "pos", "variant"),
  all = FALSE,
  suffixes = c(".AF", ".EA") # Use cleaner suffixes
)

combo3 <- merge(
  gwas_summaryEAS,
  gwas_summaryEUR,
  by = c("chr", "pos", "variant"),
  all = FALSE,
  suffixes = c(".EA", ".EU") # Use cleaner suffixes
)

setDT(combo1)
setDT(combo2)
setDT(combo3)

# Harmonize effect alleles
combo1[effect_allele.AF == effect_allele.EU, match_type := "Direct Match"]
combo1[effect_allele.AF == other_allele.EU, match_type := "Flip Match"]
combo1[match_type == "Flip Match", `:=`(Zeu = -Zeu, betaEU = -betaEU)]
gwas_combine1 <- combo1[!is.na(match_type)]

combo2[effect_allele.AF == effect_allele.EA, match_type := "Direct Match"]
combo2[effect_allele.AF == other_allele.EA, match_type := "Flip Match"]
combo2[match_type == "Flip Match", `:=`(Zea = -Zea, betaEA = -betaEA)]
gwas_combine2 <- combo2[!is.na(match_type)]

combo3[effect_allele.EA == effect_allele.EU, match_type := "Direct Match"]
combo3[effect_allele.EA == other_allele.EU, match_type := "Flip Match"]
combo3[match_type == "Flip Match", `:=`(Zeu = -Zeu, betaEU = -betaEU)]
gwas_combine3 <- combo3[!is.na(match_type)]

# --- 5. Perform Meta-Analysis (Stouffer's Method) ---
gwas_meta1 <- gwas_combine1 %>%
  mutate(
    nAF = 661, # Sample size for AFR
    nEU = 503, # Sample size for EUR
    wAF = sqrt(nAF),
    wEU = sqrt(nEU),
    Z_meta = (Zaf * wAF + Zeu * wEU) / sqrt(wAF^2 + wEU^2),
    p_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE)
  )

gwas_meta2 <- gwas_combine2 %>%
  mutate(
    nAF = 661, # Sample size for AFR
    nEA = 504, # Sample size for EUR
    wAF = sqrt(nAF),
    wEA = sqrt(nEA),
    Z_meta = (Zaf * wAF + Zea * wEA) / sqrt(wAF^2 + wEA^2),
    p_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE)
  )

gwas_meta3 <- gwas_combine3 %>%
  mutate(
    nEA = 504, # Sample size for AFR
    nEU = 503, # Sample size for EUR
    wEA = sqrt(nEA),
    wEU = sqrt(nEU),
    Z_meta = (Zea * wEA + Zeu * wEU) / sqrt(wEA^2 + wEU^2),
    p_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE)
  )

# --- 6. Write Final Output ---
# Select and reorder columns for a clean output file
# output_cols <- c(
#   "chr", "pos", "variant", "effect_allele.AF", "other_allele.AF","Zaf",
#   "betaAF", "seAF", "pAF", "Zeu","betaEU", "seEU", "pEU",
#   "Z_meta", "p_meta", "match_type","marker.AF"
# )
# final_results <- gwas_meta

write.table(gwas_meta1, file_out1, append = FALSE, quote = FALSE, row.names = FALSE, col.names = TRUE, sep = '\t')
write.table(gwas_meta2, file_out2, append = FALSE, quote = FALSE, row.names = FALSE, col.names = TRUE, sep = '\t')
write.table(gwas_meta3, file_out3, append = FALSE, quote = FALSE, row.names = FALSE, col.names = TRUE, sep = '\t')

}
