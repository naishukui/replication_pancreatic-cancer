library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)

#setwd("/Users/nkui/Library/CloudStorage/OneDrive-InsideMDAnderson/csmGmm/data/")
setwd("/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/")

rejects1 <- fread( "rep_real2_usjp.txt")
rejects2 <- fread("rep_real2_useu.txt")
rejects3 <- fread( "rep_real2_eujp.txt")
rejects_all3 <- fread("rep_real3.txt")

gwas_meta1 <- fread( "gwas_meta_real2_usjp.tsv")
gwas_meta2 <- fread( "gwas_meta_real2_useu.tsv")
gwas_meta3 <- fread("gwas_meta_real2_eujp.tsv")
gwas_meta123 <- fread("gwas_meta_real3.tsv")

meta_snp1 <- gwas_meta1[p_meta < 5e-8, ] %>%
  select(CHR, POS, EAus, NEAus, betaUS, chrpos) %>%
  rename(ALT = EAus,
         REF = NEAus,
         Est = betaUS)
meta_snp2 <- gwas_meta2[p_meta < 5e-8, ] %>%
  select(CHR, POS, EAus, NEAus, betaUS, chrpos) %>%
  rename(ALT = EAus,
         REF = NEAus,
         Est = betaUS)
meta_snp3 <- gwas_meta3[p_meta < 5e-8, ] %>%
  select(CHR, POS, EAeu, NEAeu, betaEU, chrpos) %>%
  rename(ALT = EAeu, 
         REF = NEAeu, 
         Est = betaEU)
meta_all3 <- gwas_meta123[p_meta < 5e-8, ] %>%
  select(CHR, POS, EAeu, NEAeu, betaEU, chrpos) %>%
  rename(ALT = EAeu, 
         REF = NEAeu, 
         Est = betaEU)

rep_snp1 <- gwas_meta1 %>% filter(chrpos %in% rejects1$chrpos) %>%
  select(CHR, POS, EAus, NEAus, betaUS, chrpos,rsid) %>%
  rename(ALT = EAus, 
         REF = NEAus, 
         Est = betaUS)

rep_snp2 <- gwas_meta2 %>% filter(chrpos %in% rejects2$chrpos) %>%
  select(CHR, POS, EAus, NEAus, betaUS, chrpos,rsid) %>%
  rename(ALT = EAus, 
         REF = NEAus, 
         Est = betaUS)

rep_snp3 <- gwas_meta123 %>% filter(chrpos %in% rejects_all3$chrpos) %>%
  select(CHR, POS, EAeu, NEAeu, betaEU, chrpos,rsid) %>%
  rename(ALT = EAeu, 
         REF = NEAeu, 
         Est = betaEU)

rep_all3 <- gwas_meta123 %>% filter(chrpos %in% rejects_all3$chrpos)%>%
  select(CHR, POS, EAus, NEAus, betaUS, chrpos,rsid) %>%
  rename(ALT = EAus, 
         REF = NEAus, 
         Est = betaUS)
rep_snp_123 <- rbind(rep_snp1,rep_snp2,rep_snp3)

# write.table(rep_all3, "rep_all3.txt", append=F, quote=F, row.names=F, col.names=T, sep='\t')
# rsync seadragon.mdanderson.edu:/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/rep_all3.txt . 

# 2. Extract Population-Specific META-ANALYSIS Hits (p_meta < 5e-8)
jp_meta_snps <- unique(c(gwas_meta1[p_meta < 5e-8]$chrpos, gwas_meta3[p_meta < 5e-8]$chrpos, gwas_meta123[p_meta < 5e-8]$chrpos))
eu_meta_snps <- unique(c(gwas_meta2[p_meta < 5e-8]$chrpos, gwas_meta3[p_meta < 5e-8]$chrpos, gwas_meta123[p_meta < 5e-8]$chrpos))
us_meta_snps <- unique(c(gwas_meta1[p_meta < 5e-8]$chrpos, gwas_meta2[p_meta < 5e-8]$chrpos, gwas_meta123[p_meta < 5e-8]$chrpos))

# 3. Extract Population-Specific REPLICATION Hits (from csmGmm)
jp_rep_snps <- unique(c(rejects1$chrpos, rejects3$chrpos, rejects_all3$chrpos))
eu_rep_snps <- unique(c(rejects2$chrpos, rejects3$chrpos, rejects_all3$chrpos))
us_rep_snps <- unique(c(rejects1$chrpos, rejects2$chrpos, rejects_all3$chrpos))

# 4. THE NEW CHECKPOINT: Find the Overlaps
jp_overlap <- intersect(jp_meta_snps, jp_rep_snps)
eu_overlap <- intersect(eu_meta_snps, eu_rep_snps)
us_overlap <- intersect(us_meta_snps, us_rep_snps)

message(paste(" - Japan Overlaps found:", length(jp_overlap)))
message(paste(" - Europe Overlaps found:", length(eu_overlap)))
message(paste(" - US Overlaps found:", length(us_overlap)))

# 5. Configuration for the datasets
datasets <- list(
  us = list(
    file = "GCST90479786_buildGRCh37_VermaAF.tsv", chr = "CHR_GRCh37", bp = "POS_GRCh37", p = "p_value",
    title = "US", out = "manhattan_US_hl.png",
    meta_list = us_meta_snps, rep_list = us_rep_snps, overlap_list = us_overlap
  ),
  
  eu = list(
    file = "GCST90011858_buildGRCh37_EU.tsv", chr = "chromosome", bp = "base_pair_location", p = "p_value",
    title = "EU", out = "manhattan_EU_hl.png",
    meta_list = eu_meta_snps, rep_list = eu_rep_snps, overlap_list = eu_overlap
  ),

  jp = list(
    file = "Japan_PC_buildGRCh37_lin.tsv", chr = "CHR", bp = "POS", p = "P",
    title = "JP", out = "manhattan_JP_hl.png",
    meta_list = jp_meta_snps, rep_list = jp_rep_snps, overlap_list = jp_overlap
  )
)

plot_list <- list()

for (run_name in names(datasets)) {
  
  cfg <- datasets[[run_name]]
  message(paste("\nProcessing:", cfg$title))
  
  # Read and standardize data
  df <- fread(cfg$file)
  df[, CHR_plot := get(cfg$chr)]
  df[, BP_plot  := as.numeric(get(cfg$bp))]
  df[, P_plot   := as.numeric(get(cfg$p))]
  
  df <- df[CHR_plot %in% 1:22]
  df[, CHR_plot := as.numeric(CHR_plot)]
  df[, SNP_plot := paste0(CHR_plot, ":", BP_plot)]
  
  # Assign priority categories
  df[, Category := "Background"]
  df[SNP_plot %in% cfg$meta_list, Category := "Meta"]
  df[SNP_plot %in% cfg$rep_list, Category := "csmGmm"]
  df[SNP_plot %in% cfg$overlap_list, Category := "Overlap"]
  
  # Cumulative BP positions
  df_cum <- df %>%
    group_by(CHR_plot) %>%
    summarise(max_bp = max(BP_plot, na.rm = TRUE)) %>%
    mutate(bp_add = lag(cumsum(max_bp), default = 0)) %>%
    select(CHR_plot, bp_add)
  
  df <- df %>%
    inner_join(df_cum, by = "CHR_plot") %>%
    mutate(bp_cum = BP_plot + bp_add)
  
  axis_set <- df %>%
    group_by(CHR_plot) %>%
    summarize(center = mean(bp_cum, na.rm = TRUE))
  
  p <- ggplot(df, aes(x = bp_cum, y = -log10(P_plot))) +
    geom_point(
      data = filter(df, Category == "Background"),
      aes(color = as.factor(CHR_plot)),
      size = 1.2, alpha = 0.8
    ) +
    scale_color_manual(values = rep(c("#4EA8C0", "#4EA8C0"), 22), guide = "none") +
    
    geom_point(
      data = filter(df, Category != "Background"),
      aes(fill = Category, shape = Category, size = Category),
      color = "transparent"
    ) +
    
    scale_fill_manual(
      name = "Significance",
      values = c(
        "Meta" = "#E53935",
        "csmGmm" = "#8E24AA",
        "Overlap" =  "#ffa453"
      )
    ) +
    scale_shape_manual(
      name = "Significance",
      values = c(
        "Meta" = 21,
        "csmGmm" = 21,
        "Overlap" = 23
      )
    ) +
    scale_size_manual(
      name = "Significance",
      values = c(
        "Meta" = 2.5,
        "csmGmm" = 2.5,
        "Overlap" = 3.2
      )
    ) +
    
    scale_x_continuous(labels = axis_set$CHR_plot, breaks = axis_set$center) +
    scale_y_continuous(
      expand = c(0, 0),
      limits = c(0, max(-log10(df$P_plot), 10, na.rm = TRUE) + 1)
    ) +
    geom_hline(yintercept = -log10(5e-8), color = "gray40", linetype = "dashed") +
    geom_hline(yintercept = -log10(1e-5), color = "gray40", linetype = "dotted") +
    labs(title = cfg$title, x = "Chromosome", y = expression(-log[10](italic(p)))) +
    theme_minimal() +
    theme(
      legend.position = "top",
      legend.title = element_text(face = "bold"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      axis.text.x = element_text(angle = 0, size = 9),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  plot_list[[run_name]] <- p
}

# Combine into 3 rows x 1 column
combined_plot <- wrap_plots(plot_list, ncol = 1) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

ggsave(
  "manhattan3.png",
  plot = combined_plot,
  width = 12,
  height = 15,
  dpi = 150,
  bg = "white"
)

