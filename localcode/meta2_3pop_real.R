#doing meta analysis for three population using GWAS catalog data : EU + US + JP

library(data.table)
library(dplyr)
file1_path <- "/rsrch6/home/biostatistics/nkui/data_csmGmm/rep/GCST90479786_buildGRCh37_VermaAF.tsv"
file2_path <- "/rsrch6/home/biostatistics/nkui/data_csmGmm/rep/Japan_PC_buildGRCh37_lin.tsv"
file3_path <- "/rsrch6/home/biostatistics/nkui/data_csmGmm/rep/GCST90011858_buildGRCh37_EU.tsv"

file1_path <- "/rsrch6/home/biostatistics/nkui/data_csmGmm/rep/GCST90479786_buildGRCh38_VermaAF.tsv"
file2_path <- "/rsrch6/home/biostatistics/nkui/data_csmGmm/rep/Japan_PC_buildGRCh38_lin.tsv"
file3_path <- "/rsrch6/home/biostatistics/nkui/data_csmGmm/rep/GCST90011858_buildGRCh38_EU.tsv"


dt1 <- fread(file1_path, sep = "\t", header = TRUE)  
dt2 <- fread(file2_path, sep = "\t", header = TRUE) 
dt3 <- fread(file3_path, sep = "\t", header = TRUE)  

dt1new <- dt1[, .(
  rsid = rsid,
  # CHR37 = CHR_GRCh37,
  # POS37 = POS_GRCh37,
  CHR = chromosome,
  POS = base_pair_location,
  
  EAus = effect_allele,
  NEAus = other_allele,
  EAFus = effect_allele_frequency,
  ORus = odds_ratio,
  pUS = p_value
)]

dt1new[, betaUS := log(ORus)]
dt1new[, Zus := sign(betaUS) * qnorm(pUS / 2, lower.tail = FALSE)]
dt1new[, seUS := betaUS / Zus]


dt2new <- dt2[, .(
  # CHR = CHR,
  # POS = POS,
  CHR = CHR_GRCh38,
  POS = POS_GRCh38,
  EAjp = EA,   
  NEAjp = NEA, 
  betaJP = BETA, 
  seJP = SE,     
  pJP = P      
)]

dt2new[, Zjp := betaJP / seJP]


dt3new <- dt3[, .(
  # CHR = chromosome,
  # POS = base_pair_location,
  CHR = CHR_GRCh38,
  POS = POS_GRCh38,
  
  EAeu = effect_allele,
  NEAeu = other_allele,
  EAFeu = effect_allele_frequency,
  betaEU = beta,
  seEU = standard_error,
  pEU = p_value
)]

dt3new[, Zeu := betaEU / seEU]



# 1. Define global sample sizes
nUS <- 450633 # dt1$n[1]
nJP <- 33283  # dt2$N[1]
nEU <- 2933   # 1317 + 700

# 2. Set up the configuration for all three runs
runs <- list(
  us_jp = list(
    data  = list(dt1new, dt2new),
    n1    = nUS,      n2    = nJP,
    ea1   = "EAus",   ea2   = "EAjp",   nea2 = "NEAjp",
    z1    = "Zus",    z2    = "Zjp",    
    beta1 = "betaUS", beta2 = "betaJP", 
    se1   = "seUS",   se2   = "seJP",
    out   = "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/gwas_meta_real2_usjp_38.tsv"
  ),
  us_eu = list(
    data  = list(dt1new, dt3new),
    n1    = nUS,      n2    = nEU,
    ea1   = "EAus",   ea2   = "EAeu",   nea2 = "NEAeu",
    z1    = "Zus",    z2    = "Zeu",    
    beta1 = "betaUS", beta2 = "betaEU", 
    se1   = "seUS",   se2   = "seEU",
    out   = "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/gwas_meta_real2_useu_38.tsv"
  ),
  jp_eu = list(
    data  = list(dt2new, dt3new),
    n1    = nJP,      n2    = nEU,
    ea1   = "EAjp",   ea2   = "EAeu",   nea2 = "NEAeu",
    z1    = "Zjp",    z2    = "Zeu",    
    beta1 = "betaJP", beta2 = "betaEU", 
    se1   = "seJP",   se2   = "seEU",
    out   = "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/gwas_meta_real2_eujp_38.tsv"
  )
)

# 3. Loop through configurations and run the meta-analysis
for (run_name in names(runs)) {
  
  message(paste("Processing:", run_name))
  cfg <- runs[[run_name]]
  
  # Merge
  combo <- Reduce(function(x, y) merge(x, y, by = c("CHR", "POS"), all = FALSE), cfg$data)
  setDT(combo)
  
  # Harmonize using dynamic column evaluation via get()
  combo[get(cfg$ea1) == get(cfg$ea2), match_type := "Direct Match"]
  combo[get(cfg$ea1) == get(cfg$nea2), match_type := "Flip Match"]
  
  # Flip signs for Z and Beta where needed
  combo[match_type == "Flip Match", (cfg$z2) := -get(cfg$z2)]
  combo[match_type == "Flip Match", (cfg$beta2) := -get(cfg$beta2)]
  
  # Filter for variants that could be successfully harmonized
  gwas_combine <- combo[!is.na(match_type)]
  
  # Meta-analysis using dynamic evaluation via .data[[]]
  gwas_meta <- gwas_combine %>%
    mutate(
      # Add sample sizes and Stouffer's weights
      n1_col = cfg$n1,
      n2_col = cfg$n2,
      w1 = sqrt(cfg$n1),
      w2 = sqrt(cfg$n2),
      
      # Sample-size weighted Z-score (Stouffer's)
      Z_meta = (.data[[cfg$z1]] * w1 + .data[[cfg$z2]] * w2) / sqrt(w1^2 + w2^2),
      p_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE),
      
      # Inverse-variance weights (IVW)
      w1_sq = 1 / .data[[cfg$se1]]^2,
      w2_sq = 1 / .data[[cfg$se2]]^2,
      
      # IVW Beta and SE
      beta_meta2 = (.data[[cfg$beta1]] * w1_sq + .data[[cfg$beta2]] * w2_sq) / (w1_sq + w2_sq),
      se_meta2   = sqrt(1 / (w1_sq + w2_sq)),
      Z_meta2    = beta_meta2 / se_meta2,
      p_meta2    = 2 * pnorm(abs(Z_meta2), lower.tail = FALSE)
    )
  
  setDT(gwas_meta)
  gwas_meta[, chrpos := paste(CHR, POS, sep = ":")]
  
  # Write output
  fwrite(gwas_meta, cfg$out, sep = "\t", row.names = FALSE, quote = FALSE)
  message(paste("Saved:", cfg$out, "\n"))
}



#-----------for three population------------------#
data_list <- list(dt1new, dt2new, dt3new)

combo <- Reduce(function(x, y) merge(x, y, by = c("CHR", "POS"), all = FALSE), data_list)

setDT(combo)

combo[EAus == EAjp, match_type_JP := "Direct Match"]
combo[EAus == NEAjp, match_type_JP := "Flip Match"]
combo[match_type_JP == "Flip Match", `:=`(Zjp = -Zjp, betaJP = -betaJP)]

combo[EAus == EAeu, match_type_EU := "Direct Match"]
combo[EAus == NEAeu, match_type_EU := "Flip Match"]
combo[match_type_EU == "Flip Match", `:=`(Zeu = -Zeu, betaEU = -betaEU)]


# Filter for variants that could be successfully harmonized
gwas_combine <- combo[!is.na(match_type_EU) & !is.na(match_type_JP)]


gwas_meta <- gwas_combine %>%
  mutate(
    wUS = sqrt(nUS),
    wEU = sqrt(nEU),
    wJP = sqrt(nJP),
    Z_meta = (Zus * wUS + Zeu * wEU +  Zjp * wJP) / sqrt(wUS^2 + wEU^2 + wJP^2),
    p_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE),
    
    wUS2 = 1/seUS^2,
    wJP2 = 1/seJP^2,
    wEU2 = 1/seEU^2,
    beta_meta2 = (betaUS * wUS2 + betaJP * wJP2 + betaEU * wEU2)/(wUS2 + wJP2 + wEU2),
    se_meta2 =sqrt(1/(wUS2 + wJP2 + wEU2)),
    Z_meta2 = beta_meta2/se_meta2,
    p_meta2 = 2 * pnorm(abs(Z_meta2), lower.tail = FALSE)
  )

gwas_meta[, chrpos := paste(CHR, POS, sep = ":")]

fwrite(gwas_meta, "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/gwas_meta_real3_38.tsv", sep = "\t", row.names = FALSE, quote = FALSE)


