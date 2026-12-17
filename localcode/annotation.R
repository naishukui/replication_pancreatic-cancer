# Load necessary libraries
library(data.table)
library(dplyr)
library(SeqArray)
library(pROC)
library(ggplot2)

# --- Configuration ---
BASE_DIR <- "/rsrch6/home/biostatistics/nkui/1000genomes/realdata/new/"
OUT_DIR <- "/rsrch6/home/biostatistics/nkui/1000genomes/favor/"
gwas_meta1 <- fread(paste0(BASE_DIR, "gwas_meta_real2_usjp.tsv"))
gwas_meta2 <- fread(paste0(BASE_DIR, "gwas_meta_real2_useu.tsv"))
gwas_meta3 <- fread(paste0(BASE_DIR, "gwas_meta_real2_eujp.tsv"))
gwas_meta123 <- fread(paste0(BASE_DIR, "gwas_meta_real3.tsv"))

rejects1 <- fread(paste0(BASE_DIR, "rep_real2_usjp.txt"))
rejects2 <- fread(paste0(BASE_DIR, "rep_real2_useu.txt"))
rejects3 <- fread(paste0(BASE_DIR, "rep_real2_eujp.txt"))

candidate_snp1 <- gwas_meta1 %>% filter(chrpos %in% rejects1$chrpos)
candidate_snp2 <- gwas_meta2 %>% filter(chrpos %in% rejects2$chrpos)
candidate_snp3 <- gwas_meta3 %>% filter(chrpos %in% rejects3$chrpos)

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

candidate_snp_123 <- rbind(candidate_snp_clean1,candidate_snp_clean2,candidate_snp_clean3)
candidate_snp <- unique(candidate_snp_123, by = "chrpos")

rep <-candidate_snp

candidate_temp <- gwas_meta123[order(p_meta)][1:nrow(rep), ]
candidate_snp <- candidate_temp %>%
  select(CHR, POS, EAus, NEAus, betaUS, chrpos) %>%
  rename(ALT = EAus,
         REF = NEAus,
         Est = betaUS)


meta <- candidate_snp
rep[, variant_vcf := paste(CHR, POS, REF, ALT, sep = "-")]
rep[, variant_alt_ref := paste(CHR, POS, ALT, REF, sep = "-")]

meta[, variant_vcf := paste(CHR, POS, REF, ALT, sep = "-")]
meta[, variant_alt_ref := paste(CHR, POS, ALT, REF, sep = "-")]

write.table(rep, paste0(OUT_DIR, "repSig_snp.txt"), append=F, quote=F, row.names=F, col.names=T, sep='\t')
write.table(meta, paste0(OUT_DIR, "metaSig_snp.txt"), append=F, quote=F, row.names=F, col.names=T, sep='\t')

#-------------------------BASH-----lift over to hg38 in ~/1000genomes/favor folder------------------------------------#
# 1. Remove the broken version
rm -f liftOver

# 2. Download an older, cluster-friendly version (v385)
wget -qO liftOver https://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64.v385/liftOver
chmod +x liftOver

# 3. Run the liftover loop again
for target in metaSig_snp.txt repSig_snp.txt; do
awk 'NR>1 {print "chr"$1, $2-1, $2, $3, $4, $5}' "$target" > tmp.bed
./liftOver tmp.bed hg19ToHg38.over.chain.gz lifted.bed unmapped_${target%.txt}.bed

target38="${target%.txt}_hg38.txt"
head -n 1 "$target" > "$target38"
awk '{gsub("chr","",$1); print $1, $3, $4, $5, $6, $1":"$3}' lifted.bed >> "$target38"
done

# Clean up temporary BED files
rm -f tmp.bed lifted.bed
#-------------------------BASH-----search in FAVOR//run lsf ----------------------------------#

#
cd /rsrch6/scratch/biostatistics/nkui/FAVORDB/
  
  FAVOR_DIR="/rsrch6/scratch/biostatistics/nkui/FAVORDB"
WORK_DIR="/rsrch6/home/biostatistics/nkui/1000genomes/favor"

for target in "$WORK_DIR"/metaSig_snp.txt "$WORK_DIR"/repSig_snp.txt; do
out="${WORK_DIR}/extracted_$(basename "$target" .txt).csv"
> "$out"
hw=0

for chr in $(awk 'NR>1 {print $1}' "$target" | sort -nu); do
for f in "$FAVOR_DIR"/chr${chr}.csv "$FAVOR_DIR"/chr${chr}_*.csv; do
[ -f "$f" ] || continue

awk -v hw="$hw" '
            NR==FNR { if(NR>1 && $1~/^[0-9XY]+$/) w[$1"-"$2"-"$4"-"$3]=1; next }
            FNR==1 { if(hw==0) print; next }
            { idx=index($0,","); if(idx>0 && substr($0,1,idx-1) in w) print }
            ' "$target" "$f" >> "$out"

hw=1
done
done
done

#-------------------------------------------------------------------------------------#
library(data.table)
rep38 <- fread("/rsrch6/home/biostatistics/nkui/1000genomes/favor/repSig_snp_hg38.txt", header = FALSE)
meta38 <- fread("/rsrch6/home/biostatistics/nkui/1000genomes/favor/metaSig_snp_hg38.txt",header = FALSE)
colnames(rep38) <- c("CHR", "POS", "ALT", "REF", "Est", "chrpos")
colnames(meta38) <- c("CHR", "POS", "ALT", "REF", "Est", "chrpos")

file_path1 <- "/rsrch6/home/biostatistics/nkui/1000genomes/favor/extracted_repSig_snp_hg38.csv"
file_path2 <- "/rsrch6/home/biostatistics/nkui/1000genomes/favor/extracted_metaSig_snp_hg38.csv"

repfavor <- fread(file_path1)
metafavor <- fread(file_path2)


repfavor_sub <- repfavor[,1:8]
metafavor_sub <- metafavor[,1:8]


final_rep_favor <- merge(
  x = rep38, 
  y = repfavor, 
  by.x = c("CHR", "POS", "ALT", "REF"), 
  by.y = c("chromosome", "position", "ref_vcf", "alt_vcf")
)

dim(final_rep_favor)

final_meta_favor <- merge(
  x = meta38, 
  y = metafavor, 
  by.x = c("CHR", "POS", "ALT", "REF"), 
  by.y = c("chromosome", "position", "ref_vcf", "alt_vcf")
)
dim(final_meta_favor)

write.table(final_rep_favor, "/rsrch6/home/biostatistics/nkui/1000genomes/favor/rep_favor.txt", append=F, quote=F, row.names=F, col.names=T, sep='\t')
write.table(final_meta_favor, "/rsrch6/home/biostatistics/nkui/1000genomes/favor/meta_favor.txt", append=F, quote=F, row.names=F, col.names=T, sep='\t')

rep13 <- final_rep_favor[final_rep_favor$CHR == 13,]
meta13 <- final_meta_favor[final_meta_favor$CHR == 13,]

summary(rep13$apc_conservation)
summary(rep13$apc_epigenetics)
summary(meta13$apc_conservation)
summary(meta13$apc_epigenetics)


> summary(rep13$apc_conservation)
Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
0.08521 1.29681 2.49508 2.38149 3.59918 4.64417       2 
    2 
> summary(meta13$apc_conservation)
Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
0.3687  2.0456  3.5992  4.2907  6.6116  8.5310 

> summary(rep13$apc_epigenetics)
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
0.4868  1.8977  7.1315  6.9779 10.9804 15.5706   
> summary(meta13$apc_epigenetics)
Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
0.8079  2.4003  3.0680  5.5353  8.3397 15.5706 


> table(rep38$CHR)

1  5  9 12 13 16 17 
4  2  1  2 19  4  2 
> table(meta38$CHR)

1  2  3  4  5  9 10 11 12 13 15 16 17 18 
#-------------------------------------------------------------#
library(ggplot2)
library(dplyr)

# rsync seadragon.mdanderson.edu:/rsrch6/home/biostatistics/nkui/1000genomes/favor/rep_favor.txt . 
# rsync seadragon.mdanderson.edu:/rsrch6/home/biostatistics/nkui/1000genomes/favor/meta_favor.txt .

final_rep_favor <- read.table("/Users/nkui/Library/CloudStorage/OneDrive-InsideMDAnderson/csmGmm/output/rep_favor.txt", header = TRUE, sep = "\t")
final_meta_favor <- read.table("/Users/nkui/Library/CloudStorage/OneDrive-InsideMDAnderson/csmGmm/output/meta_favor.txt", header = TRUE, sep = "\t")

vars <- c(
  "apc_conservation", "apc_conservation_v2", "apc_epigenetics", 
  "apc_epigenetics_active", "apc_epigenetics_repressed", "apc_epigenetics_transcription", 
  "apc_local_nucleotide_diversity", "apc_local_nucleotide_diversity_v2", "apc_local_nucleotide_diversity_v3", 
  "apc_mappability", "apc_micro_rna", "apc_mutation_density", 
  "apc_protein_function_v3", "apc_proximity_to_coding", "apc_proximity_to_coding_v2", 
  "apc_proximity_to_tsstes", "apc_transcription_factor", "fathmm_xf", 
  "linsight", "cadd_phred"
)


summary(final_meta_favor[, vars])
summary(final_rep_favor[, vars])

table(final_meta_favor$genecode_comprehensive_category)
table(final_rep_favor$genecode_comprehensive_category)

combined_df <- bind_rows(
  "Meta" = final_meta_favor, 
  "Replication"  = final_rep_favor, 
  .id = "Method"
)

# Calculate the cumulative position for the x-axis to align chromosomes side-by-side
combined_df <- combined_df %>%
  group_by(CHR) %>%
  summarise(chr_len = max(POS)) %>%
  mutate(tot = cumsum(as.numeric(chr_len)) - chr_len) %>%
  dplyr::select(-chr_len) %>%  # Explicitly calling dplyr's select here!
  left_join(combined_df, by = c("CHR" = "CHR")) %>%
  arrange(CHR, POS) %>%
  mutate(BPcum = POS + tot)

# Calculate the center position of each chromosome for the x-axis labels
axisdf <- combined_df %>%
  group_by(CHR) %>%
  summarize(center = (max(BPcum) + min(BPcum)) / 2)

# Generate the plot
ggplot(combined_df, aes(x = BPcum, y = apc_epigenetics)) +
  geom_point(aes(color = Method), alpha = 0.8, size = 2) +
  scale_color_manual(values = c("Meta" = "#1f77b4", "Replication" = "#ff7f0e")) +
  scale_x_continuous(label = axisdf$CHR, breaks = axisdf$center) +
  labs(x = "Chromosome", 
       y = "apc_epigenetics", 
       title = "apc_epigenetics",
       color = "Method") +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )   
    

