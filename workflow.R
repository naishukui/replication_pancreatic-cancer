

#-------------------Download 1000genomes and seperate the african and white population
#this is GRCh37: 
  for chr in {1..22}; do wget ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz done

#get GRCh38 
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/ALL.chr6.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz

wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20181203_biallelic_SNV/ALL.chr6.shapeit2_integrated_v1a.GRCh38.20181129.phased.vcf.gz
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20181203_biallelic_SNV/ALL.chr6.shapeit2_integrated_v1a.GRCh38.20181129.phased.vcf.gz.tbi



awk '$3=="AFR"' integrated_call_samples_v3.20130502.ALL.panel | cut -f1 > AFR.sample.list 
for chr in {1..22}; do bcftools view -S AFR.sample.list ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz -Oz -o AFR_chr${chr}.vcf.gz 
done 

awk '$3=="EUR"' integrated_call_samples_v3.20130502.ALL.panel | cut -f1 > EUR.sample.list 
for chr in {1..22}; do bcftools view -S AFR.sample.list 
Done

awk '$3=="EAS"' integrated_call_samples_v3.20130502.ALL.panel | cut -f1 > EAS.sample.list 

#create sub-population
for chr in {1..22}; do
bcftools view -S AFR.sample.list ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz -Oz -o AFR_chr${chr}.vcf.gz
done


#vcf to gds
# bcftools concat EAS_chr1.vcf.gz -o EAS_chr1.vcf

library(SeqVarTools)
vcffile <-"/rsrch6/home/biostatistics/nkui/1000genomes/rawdata/ALL.chr6.shapeit2_integrated_v1a.GRCh38.20181129.phased.vcf.gz"
gdsfile <- "/rsrch6/home/biostatistics/nkui/1000genomes/data/all.chr6.gds"
seqVCF2GDS(vcffile, gdsfile, fmt.import="GT", storage.option="LZMA_RA")

run_gwas_summary.lsf. run_meta.lsf. 
first run the gwas_summary to ge the results and the
#get_common_snps.R-------> get_gwas_summary.R  -----> get_gwas_meta.R  -----> get_rep.R   -----> powerplot.R 
#------------------------------1200 jobs--------------100 jobs---------------400 jobs------#

#do real dat
#meta3pop_real.R and --------->get_rep3.R-----------> PRS_3way.R
#meta2pop_real.R and --------->get_rep.R(already did this before)-----------> PRS_2way.R


#----------------------do not use-- METAL
wget https://csg.sph.umich.edu/abecasis/metal/download/Linux-metal.tar.gz
tar -xvf Linux-metal.tar.gz
./metal test.metal
awk 'BEGIN {OFS="\t"} FNR==1 {print $0, "N", "chrpos"; next} {print $0, 611, $1":"$2}' gwas_summaryAFR.txt 
> gwas_summaryAFR_new.txt

sort -k6,6g METAANALYSIS1.TBL > sorted.TBL

awk '$6 < 1e-08 || NR==1' sorted.TBL > top_results.txt
#27 top snps  also identified 3 out of 10 significant snps

awk 'BEGIN {OFS="\t"} FNR==1 {print $0, "N"; next} {print $0, 611}' gwas_summaryAFR.txt > gwas_summaryAFR.txt
awk 'BEGIN {OFS="\t"} FNR==1 {print $0, "N"; next} {print $0, 503}' gwas_summaryEUR.txt > gwas_summaryEUR.txt
