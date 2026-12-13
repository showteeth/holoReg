#!/bin/bash

data_folder=/Gaolab2/songyabing/holoReg/histone/data
results_folder=/Gaolab2/songyabing/holoReg/histone/results
genome_folder=/Gaolab2/songyabing/holoReg/histone/genome

### RNA-seq (SHAM_rep1)
mkdir -p ${results_folder}/RNA-seq/SHAM_rep1/qc
fastqc -o ${results_folder}/RNA-seq/SHAM_rep1/qc -f fastq \
	--threads 4 ${data_folder}/RNA-seq/SHAM_rep1/SHAM_rep1_1.fastq ${data_folder}/RNA-seq/SHAM_rep1/SHAM_rep1_2.fastq

mkdir -p ${results_folder}/RNA-seq/SHAM_rep1/trim
trim_galore -q 20 --phred33 --fastqc_args "--threads 1 --outdir ${results_folder}/RNA-seq/SHAM_rep1/trim" \
	--length 50 --paired --retain_unpaired ${data_folder}/RNA-seq/SHAM_rep1/SHAM_rep1_1.fastq ${data_folder}/RNA-seq/SHAM_rep1/SHAM_rep1_2.fastq --dont_gzip \
	-o ${results_folder}/RNA-seq/SHAM_rep1/trim

# mapping
mapping_folder=${results_folder}/RNA-seq/SHAM_rep1/mapping
mkdir -p ${mapping_folder}
hisat2 -p 4 \
	-x ${genome_folder}/hisat2/Mus_musculus_hisat2 \
	-1 ${results_folder}/RNA-seq/SHAM_rep1/trim/*val_1.fq -2 ${results_folder}/RNA-seq/SHAM_rep1/trim/*val_2.fq \
	--new-summary --summary-file ${mapping_folder}/SHAM_rep1_hisat2.log \
	|samtools view -b >${mapping_folder}/SHAM_rep1.bam

# qualimap
sample_qualimap_folder=${results_folder}/RNA-seq/SHAM_rep1/qual
mkdir -p ${sample_qualimap_folder}
export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=${sample_qualimap_folder}"
qualimap rnaseq -bam ${mapping_folder}/SHAM_rep1.bam \
	-pe -gtf ${genome_folder}/Mus_musculus.gtf -outdir ${sample_qualimap_folder} --java-mem-size=20G

# counts
sample_counts_folder=${results_folder}/RNA-seq/SHAM_rep1/counts
mkdir -p ${sample_counts_folder}
samtools sort -@ 4 -n -o ${mapping_folder}/SHAM_rep1_sortname.bam ${mapping_folder}/SHAM_rep1.bam
htseq-count -s no \
	-f bam ${mapping_folder}/SHAM_rep1_sortname.bam \
	${genome_folder}/Mus_musculus.gtf >${sample_counts_folder}/SHAM_rep1.counts
sort -k 1,1 ${sample_counts_folder}/SHAM_rep1.counts >${sample_counts_folder}/SHAM_rep1_sorted.counts

# sort
samtools sort -@ 4 -m 2G -T SHAM_rep1_ -o ${mapping_folder}/SHAM_rep1_sorted.bam ${mapping_folder}/SHAM_rep1.bam
samtools index ${mapping_folder}/SHAM_rep1_sorted.bam

# gzip
find ${results_folder}/RNA-seq/SHAM_rep1 -name *fq -o -name *fastq |xargs -I {} pigz -p 4 {}

# merge bam files (SHAM_rep1, SHAM_rep2, SHAM_rep3, SHAM_rep4)
mkdir ${results_folder}/RNA-seq/bigwig
samtools merge ${results_folder}/RNA-seq/bigwig/RNA_SHAM_merged.bam ${results_folder}/RNA-seq/SHAM_rep1/mapping/SHAM_rep1_sorted.bam \
	${results_folder}/RNA-seq/SHAM_rep2/mapping/SHAM_rep2_sorted.bam ${results_folder}/RNA-seq/SHAM_rep3/mapping/SHAM_rep3_sorted.bam \
	${results_folder}/RNA-seq/SHAM_rep4/mapping/SHAM_rep4_sorted.bam
samtools index ${results_folder}/RNA-seq/bigwig/RNA_SHAM_merged.bam

# coverage
bamCoverage -b ${results_folder}/RNA-seq/bigwig/RNA_SHAM_merged.bam \
	-o ${results_folder}/RNA-seq/bigwig/SHAM_merged.bw --binSize 50 \
	--effectiveGenomeSize 2652783500 --numberOfProcessors 4



### ChIP-seq (SHAM_rep1)
mkdir -p ${results_folder}/ChIP-seq/SHAM24_ChIP/qc
fastqc -o ${results_folder}/ChIP-seq/SHAM24_ChIP/qc -f fastq \
	--threads 4 ${data_folder}/ChIP-seq/SHAM24_ChIP/SHAM24_ChIP_1.fastq ${data_folder}/ChIP-seq/SHAM24_ChIP/SHAM24_ChIP_2.fastq

mkdir -p ${results_folder}/ChIP-seq/SHAM24_ChIP/trim
trim_galore -q 20 --phred33 --fastqc_args "--threads 1 --outdir ${results_folder}/ChIP-seq/SHAM24_ChIP/trim" \
	--length 50 --paired --retain_unpaired ${data_folder}/ChIP-seq/SHAM24_ChIP/SHAM24_ChIP_1.fastq ${data_folder}/ChIP-seq/SHAM24_ChIP/SHAM24_ChIP_2.fastq --dont_gzip \
	-o ${results_folder}/ChIP-seq/SHAM24_ChIP/trim

mapping_folder=${results_folder}/ChIP-seq/SHAM24_ChIP/mapping
mkdir -p ${mapping_folder}
# bowtie2 mapping
bowtie2 -p 4 -x ${genome_folder}/bowtie2/Mus_musculus_bowtie2 \
	-1 ${results_folder}/ChIP-seq/SHAM24_ChIP/trim/*val_1.fq -2 ${results_folder}/ChIP-seq/SHAM24_ChIP/trim/*val_2.fq -S ${mapping_folder}/SHAM24_ChIP_bowtie2.sam \
	>${mapping_folder}/SHAM24_ChIP_bowtie2.log
samtools view -Sb ${mapping_folder}/SHAM24_ChIP_bowtie2.sam >${mapping_folder}/SHAM24_ChIP_bowtie2.bam
rm ${mapping_folder}/SHAM24_ChIP_bowtie2.sam

# sort
samtools sort -@ 4 -m 2G -T SHAM24_ChIP_ -o ${mapping_folder}/SHAM24_ChIP_sorted.bam ${mapping_folder}/SHAM24_ChIP_bowtie2.bam
samtools index ${mapping_folder}/SHAM24_ChIP_sorted.bam
rm ${mapping_folder}/SHAM24_ChIP_bowtie2.bam

# call peak
mkdir -p ${results_folder}/ChIP-seq/SHAM24/callpeak
macs2 callpeak \
	-t ${results_folder}/ChIP-seq/SHAM24_ChIP/mapping/SHAM24_ChIP_sorted.bam \
	-c ${results_folder}/ChIP-seq/SHAM24_input/mapping/SHAM24_input_sorted.bam \
	-f BAMPE -g 1.87e9 \
	-n SHAM24 \
	--outdir ${results_folder}/ChIP-seq/SHAM24/callpeak

# merge bam files (SHAM24, SHAM35)
mkdir ${results_folder}/ChIP-seq/bigwig
samtools merge ${results_folder}/ChIP-seq/bigwig/SHAM_ChIP_merged.bam \
	${results_folder}/ChIP-seq/SHAM24_ChIP/mapping/SHAM24_ChIP_sorted.bam ${results_folder}/ChIP-seq/SHAM35_ChIP/mapping/SHAM35_ChIP_sorted.bam
samtools index ${results_folder}/ChIP-seq/bigwig/SHAM_ChIP_merged.bam
samtools merge ${results_folder}/ChIP-seq/bigwig/SHAM_input_merged.bam \
	${results_folder}/ChIP-seq/SHAM24_input/mapping/SHAM24_input_sorted.bam ${results_folder}/ChIP-seq/SHAM35_input/mapping/SHAM35_input_sorted.bam
samtools index ${results_folder}/ChIP-seq/bigwig/SHAM_input_merged.bam

# coverage
bamCoverage -b ${results_folder}/ChIP-seq/bigwig/SHAM_ChIP_merged.bam \
	-o ${results_folder}/ChIP-seq/bigwig/SHAM_ChIP_merged.bw \
	--binSize 50 --effectiveGenomeSize 2652783500 --numberOfProcessors 4
bamCoverage -b ${results_folder}/ChIP-seq/bigwig/SHAM_input_merged.bam \
	-o ${results_folder}/ChIP-seq/bigwig/SHAM_input_merged.bw \
	--binSize 50 --effectiveGenomeSize 2652783500 --numberOfProcessors 4
