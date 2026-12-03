RNA SEQ PIPELINE
conda activate ngs_pipeline

mkdir -p ~/NGS_Practical/{data/raw,data/trimmed,data/reference,results/fastqc,results/fastp,results/alignment,results/counts,results/differential_expression,results/enrichment,scripts}
cd ~/NGS_Practical

Check installed tools:

which fasterq-dump
which fastqc
which fastp
which hisat2
which samtools
which featureCounts

Download SRA accession:

cd ~/NGS_Practical/data/raw
prefetch ERR458493

Convert SRA to FASTQ:
fasterq-dump ERR458493 --outdir . --threads 4

For single-end data, this generates one FASTQ file.
Check the file:
ls -lh

Move to the raw data directory:
cd ~/NGS_Practical/data/raw

Run FastQC:
fastqc ERR458493.fastq -o ../../results/fastqc -t 4

Check the report files:
ls ../../results/fastqc

trimming
fastp -i ERR458493.fastq \
-o ../../data/trimmed/ERR458493_trimmed_q30.fastq \
-q 30 \
-l 36 \
--cut_front \
--cut_tail \
--cut_window_size 4 \
--cut_mean_quality 30 \
-h ../../results/fastp/fastp_q30_report.html \
-j ../../results/fastp/fastp_q30_report.json \
-w 4

check trimmed data
ls -lh ~/NGS_Practical/data/trimmed

Run FastQC again after trimming
fastqc ~/NGS_Practical/data/trimmed/ERR458493_trimmed_q30.fastq \
-o ~/NGS_Practical/results/fastqc \
-t 4

Download reference genome and annotation
For RNA-seq, obtain:
Reference genome FASTA (.fna or .fa)
Gene annotation file (.gtf or .gff3)
REF=~/Downloads/ncbi_dataset/ncbi_dataset/data/GCF_000146045.2/GCF_000146045.2_R64_genomic.fna
GTF=~/Downloads/ncbi_dataset/ncbi_dataset/data/GCF_000146045.2/genomic.gtf

Check files:
ls -lh "$REF" "$GTF"

indexing
cd ~/NGS_Practical
hisat2-build "$REF" data/reference/yeast_R64_index

Check index files:
ls data/reference


Alignment using HISAT2
Single-end reads

cd ~/NGS_Practical

hisat2 -p 4 \
-x data/reference/yeast_R64_index \
-U data/trimmed/ERR458493_trimmed_q30.fastq \
-S results/alignment/ERR458493.sam \
2> results/alignment/ERR458493_hisat2.log

Paired-end reads

hisat2 -p 4 \
-x data/reference/reference_index \
-1 data/trimmed/sample_R1.fastq \
-2 data/trimmed/sample_R2.fastq \
-S results/alignment/sample.sam

Check alignment statistics:
cat results/alignment/ERR458493_hisat2.log

Sort SAM and generate BAM
samtools sort -@ 4 \
-o results/alignment/ERR458493_sorted.bam \
results/alignment/ERR458493.sam

Index BAM
samtools index results/alignment/ERR458493_sorted.bam
This creates a .bai index file

Check alignment statistics
samtools flagstat results/alignment/ERR458493_sorted.bam

gene level read counting using featurCounts
featureCounts -T 4 \
-a "$GTF" \
-o results/counts/ERR458493_counts.txt \
-t exon \
-g gene_id \
results/alignment/ERR458493_sorted.bam

Check assignment summary:
cat results/counts/ERR458493_counts.txt.summary




R code for DEGs using DESeq2

* Install packages only if required
* install.packages("BiocManager")
* BiocManager::install("DESeq2")

library(DESeq2)

* Import raw count matrix
countData <- read.csv(
  "gene_count_matrix.csv",
  row.names = 1,
  check.names = FALSE
)

* Sample metadata
colData <- data.frame(
  condition = factor(
    c("WT", "WT", "WT", "MUT", "MUT", "MUT")
  ),
  row.names = colnames(countData)
)

* Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(countData)),
  colData = colData,
  design = ~ condition
)

* Remove genes with very low counts
dds <- dds[rowSums(counts(dds)) >= 10, ]

* Differential expression analysis
dds <- DESeq(dds)

*Compare mutant against WT
res <- results(
  dds,
  contrast = c("condition", "MUT", "WT")
)

* Sort results by adjusted p-value
res_ordered <- res[order(res$padj), ]

* Save results
write.csv(
  as.data.frame(res_ordered),
  "DESeq2_results.csv"
)


visualisation Heatmap of top variable genes

library(pheatmap)

* Variance stabilising transformation
vsd <- vst(dds, blind = FALSE)

* Select top 30 variable genes
gene_var <- rowVars(assay(vsd))
top_genes <- names(
  sort(gene_var, decreasing = TRUE)[1:30]
)

* Extract expression matrix
mat <- assay(vsd)[top_genes, ]

* Scale expression across samples
mat_scaled <- t(scale(t(mat)))

* Generate heatmap
pheatmap(
  mat_scaled,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  main = "Top 30 Variable Genes"
)
