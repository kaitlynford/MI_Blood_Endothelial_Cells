# CellRanger Count and Aggregation for each source

# Farbehi et al. eLife 2019 
wget -r --no-parent ftp://ftp.ebi.ac.uk/pub/databases/arrayexpress/data/experiment/MTAB/E-MTAB-7376/

cellranger count --id=d0 \
  --transcriptome=refdata-gex-mm10-2020-A \
  --fastqs=fastq_path \
  --sample=Sham_day7_TIP_S2

cellranger count --id=d3 \
  --transcriptome=refdata-gex-mm10-2020-A \
  --fastqs=fastq_path \
  --sample=MI_day3_TIP_S2

cellranger count --id=d7 \
  --transcriptome=refdata-gex-mm10-2020-A \
  --fastqs=fastq_path \
  --sample=MI_day7_TIP_S2

cellranger aggr --id=Farbehi2019_aggr --csv=Farbehi_aggr.csv

# Forte et al. Cell Reports 2020
wget -r --no-parent ftp://ftp.ebi.ac.uk/pub/databases/arrayexpress/data/experiment/MTAB/E-MTAB-7895

cellranger count --id=d0 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=MF17010_GT17-12037_S7

cellranger count --id=d1 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=MF17013_GT17-12040_S10

cellranger count --id=d3 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=MF17014_GT17-12041_S11

cellranger count --id=d5 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=MF17015_GT17-12042_S12

cellranger count --id=d7 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=MF17016_GT17-12043_S13

cellranger count --id=d14 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=MF17017_GT17-15642_S4

cellranger count --id=d28 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=MF17018_GT17-15643_S5

cellranger aggr --id=Forte2020_aggr --csv=Forte_aggr.csv

# Tombor et al. Nature Communications 2021
wget -r --no-parent ftp://ftp.ebi.ac.uk/pub/databases/arrayexpress/data/experiment/MTAB/E-MTAB-9816/

cellranger count --id=d0 \
  --transcriptome=refdata-gex-mm10-2020-A \
  --fastqs=fastq_path \
  --sample=103471-001-001

cellranger count --id=d1 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=103471-001-002

cellranger count --id=d3 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=103471-001-003

cellranger count --id=d7 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=103471-001-004

cellranger count --id=d14 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=103548-001-005

cellranger count --id=d28 \
--transcriptome=refdata-gex-mm10-2020-A \
--fastqs=fastq_path \
--sample=103548-001-001


cellranger aggr --id=Tombor2021_aggr --csv=Tombor_aggr.csv
