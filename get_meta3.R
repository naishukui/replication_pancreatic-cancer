library(data.table)
library(dplyr)

# --- 1. Read Command-Line Arguments ---
subfolder <- "chr1pop3e10"
setwd(paste0("/rsrch6/home/biostatistics/nkui/1000genomes/gwas_summary/",subfolder,"/"))

args <- commandArgs(trailingOnly=TRUE)
run_number  <- args[1]
effect_sizes <- c(0.5, 1, 1.5, 2)
for (es in effect_sizes) {
cat("Running meta-analysis for effect size:", es, "and run:", run_number, "\n")

# --- 2. Construct Dynamic Filenames ---
file_afr <- paste0("gwas_summaryAFR_es", es, "_run", run_number, ".txt")
file_eur <- paste0("gwas_summaryEUR_es", es, "_run", run_number, ".txt")
file_eas <- paste0("gwas_summaryEAS_es", es, "_run", run_number, ".txt")
file_out <- paste0("gwas_meta_es", es, "_run", run_number, ".txt")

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
# combo <- merge(
#   gwas_summaryAFR,
#   gwas_summaryEUR,
#   by = c("chr", "pos", "variant"),
#   all = FALSE,
#   suffixes = c(".AF", ".EU") 
# )

data_list <- list(gwas_summaryAFR, gwas_summaryEUR, gwas_summaryEAS)
# Use Reduce to apply merge iteratively to the list
combo <- Reduce(function(x, y) merge(x, y, by = c("chr", "pos", "variant"), all = FALSE), data_list)


setDT(combo)

combo[effect_allele.x == effect_allele.y, match_type_EU := "Direct Match"]
combo[effect_allele.x == other_allele.y, match_type_EU := "Flip Match"]
combo[match_type_EU == "Flip Match", `:=`(Zeu = -Zeu, betaEU = -betaEU)]

# Step B: Harmonize EAS against AFR
combo[effect_allele.x == effect_allele, match_type_EA := "Direct Match"]
combo[effect_allele.x == other_allele, match_type_EA := "Flip Match"]
combo[match_type_EA == "Flip Match", `:=`(Zea = -Zea, betaEA = -betaEA)]


# Filter for variants that could be successfully harmonized
gwas_combine <- combo[!is.na(match_type_EU) & !is.na(match_type_EA)]

# --- 5. Perform Meta-Analysis (Stouffer's Method) ---
gwas_meta <- gwas_combine %>%
  mutate(
    nAF = 661, # Sample size for AFR
    nEU = 503, # Sample size for EUR
    nEA = 504, 
    wAF = sqrt(nAF),
    wEU = sqrt(nEU),
    wEA = sqrt(nEA),
    # Weighted Z-score formula
    Z_meta = (Zaf * wAF + Zeu * wEU +  Zea * wEA) / sqrt(wAF^2 + wEU^2 + wEA^2),
    # Two-sided p-value from the meta-analysis Z-score
    p_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE)
  )

# --- 6. Write Final Output ---
# Select and reorder columns for a clean output file
output_cols <- c(
  "chr", "pos", "variant", "effect_allele.x", "other_allele.x",
  "betaAF", "seAF", "pAF", "betaEU", "seEU", "pEU", "betaEA", "seEA", "pEA",
  "Z_meta", "p_meta", "match_type_EU", "match_type_EA"
)
final_results <- gwas_meta #[, ..output_cols]

write.table(final_results, file_out, append = FALSE, quote = FALSE, row.names = FALSE, col.names = TRUE, sep = '\t')

}
