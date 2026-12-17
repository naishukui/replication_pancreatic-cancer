setwd("/Users/nkui/Library/CloudStorage/OneDrive-InsideMDAnderson/csmGmm/data/")

library(qqman)
library(data.table)

# 1. Define the configuration for all four plots
plots_config <- list(

  useu = list(
    meta_file = "gwas_meta_real2_useu.tsv",
    lfdr_file = "rep_real2lfdr_useu.txt",
    title     = "US - EU"
  ),
  eujp = list(
    meta_file = "gwas_meta_real2_eujp.tsv",
    lfdr_file = "rep_real2lfdr_eujp.txt",
    title     = "EU - JP"
  ),
  usjp = list(
    meta_file = "gwas_meta_real2_usjp.tsv",
    lfdr_file = "rep_real2lfdr_usjp.txt",
    title     = "US - JP"
  ),
  real3 = list(
    meta_file = "gwas_meta_real3.tsv",
    lfdr_file = "rep_real3lfdr.txt", 
    title     = "US - EU - JP"
  )
)

# 2. Open ONE large PNG device for the combined figure
# Width 2400 and Height 1600 provides plenty of room for 4 Miami plots
png("miami_plots_cumNew.png", width = 2400, height = 1600, res = 150)

# 3. Set layout: 4 rows, 2 columns. 
# 'mfcol' fills downwards first, so Column 1 gets Miami 1 & 2, Column 2 gets Miami 3 & 4.
par(mfcol = c(4, 2))

# 4. Loop through and plot each pair
for (run_name in names(plots_config)) {
  
  cfg <- plots_config[[run_name]]
  message(paste("Processing panel for:", cfg$title))
  
  # --- DATA PREP: META-ANALYSIS ---
  df_meta <- fread(cfg$meta_file)
  df_meta <- df_meta[CHR %in% 1:22]
  df_meta[, CHR := as.numeric(CHR)]
  
  if (!"rsid" %in% names(df_meta)) {
    df_meta[, rsid := chrpos]
  } else {
    df_meta[is.na(rsid) | rsid == "", rsid := chrpos]
  }
  
  # --- DATA PREP: LFDR ---
  df_lfdr <- fread(cfg$lfdr_file)
  
  df_lfdr[, CHR := as.numeric(sub(":.*", "", chrpos))]
  df_lfdr[, POS := as.numeric(sub(".*:", "", chrpos))]
  df_lfdr <- df_lfdr[CHR %in% 1:22]
  df_lfdr[cumNew == 0, cumNew := 1e-10] 
  
  # --- CALCULATE MAX Y-LIMITS ---
  max_y_meta <- max(-log10(df_meta$p_meta), na.rm = TRUE) + 1
  max_y_lfdr <- max(-log10(df_lfdr$cumNew), na.rm = TRUE) + 1
  
  # --- TOP PLOT: META-ANALYSIS ---
  # Margins: Small bottom margin to stay close to its paired LFDR plot
  par(mar = c(1.5, 5, 4, 3))
  
  manhattan(df_meta, 
            chr = "CHR", 
            bp = "POS", 
            p = "p_meta", 
            snp = "rsid", 
            col = c("#4EA8C0", "#ffa453"),
            chrlabs = as.character(1:22),
            suggestiveline = -log10(1e-5),
            genomewideline = -log10(5e-8),
            ylim = c(0, max_y_meta),
            xaxt = "n",  
            xlab = "",
            ylab = "-log10(p)",
            main = cfg$title,
            cex = 0.6)
  
  # --- BOTTOM PLOT: LFDR ---
  # Margins: Normal bottom margin, small top margin
  par(mar = c(4, 5, 1.5, 3))
  
  manhattan(df_lfdr, 
            chr = "CHR", 
            bp = "POS", 
            p = "cumNew", 
            snp = "chrpos", 
            col = c("#4EA8C0", "#ffa453"), 
            chrlabs = as.character(1:22),
            suggestiveline = -log10(0.1),
            genomewideline = FALSE, 
            ylim = c(max_y_lfdr, 0), # Inverted Y-axis
            ylab = "-log10(lfdr)", 
            main = "", 
            cex = 0.6)
}

# 5. Close the graphical device to save the file
dev.off()

message("Combined figure with all 4 Miami plots generated successfully!")