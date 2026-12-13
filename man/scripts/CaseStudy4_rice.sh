#!/bin/bash

data_folder=/Gaolab2/songyabing/holoReg/Rice/data
results_folder=/Gaolab2/songyabing/holoReg/Rice/results
genome_folder=/Gaolab2/songyabing/holoReg/Rice/genome

### RNA-seq (rna_1gl_rp1)
mkdir -p ${results_folder}/RNA-seq/rna_1gl_rp1/qc
fastqc -o ${results_folder}/RNA-seq/rna_1gl_rp1/qc -f fastq 	\
	--threads 2 ${data_folder}/RNA-seq/rna_1gl_rp1/*_1.fastq ${data_folder}/RNA-seq/rna_1gl_rp1/*_2.fastq

mkdir -p ${results_folder}/RNA-seq/rna_1gl_rp1/trim
trim_galore -q 20 --phred33 --fastqc_args "--threads 1 --outdir ${results_folder}/RNA-seq/rna_1gl_rp1/trim" \
	--length 50 --paired --retain_unpaired ${data_folder}/RNA-seq/rna_1gl_rp1/*_1.fastq ${data_folder}/RNA-seq/rna_1gl_rp1/*_2.fastq \
	--dont_gzip -o ${results_folder}/RNA-seq/rna_1gl_rp1/trim

# bowtie2 mapping
mkdir -p ${results_folder}/RNA-seq/rna_1gl_rp1/mapping
hisat2 -p 2 -x ${genome_folder}/hisat2/rice_hisat2 \
	-1 ${results_folder}/RNA-seq/rna_1gl_rp1/trim/*val_1.fq \
	-2 ${results_folder}/RNA-seq/rna_1gl_rp1/trim/*val_2.fq 	\
	--new-summary --summary-file ${results_folder}/RNA-seq/rna_1gl_rp1/mapping/rna_1gl_rp1_hisat2.log  \
	|samtools view -b >${results_folder}/RNA-seq/rna_1gl_rp1/mapping/rna_1gl_rp1.bam

# qualimap
mkdir -p ${results_folder}/RNA-seq/rna_1gl_rp1/qual
export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=${results_folder}/RNA-seq/rna_1gl_rp1/qual"
qualimap rnaseq -bam ${results_folder}/RNA-seq/rna_1gl_rp1/mapping/rna_1gl_rp1.bam 	\
	-pe -gtf ${genome_folder}/MH63RS3.gtf -outdir ${results_folder}/RNA-seq/rna_1gl_rp1/qual --java-mem-size=20G

# counts
samtools sort -@ 2 -n -o ${results_folder}/RNA-seq/rna_1gl_rp1/mapping/rna_1gl_rp1_sortname.bam ${results_folder}/RNA-seq/rna_1gl_rp1/mapping/rna_1gl_rp1.bam
samtools index ${results_folder}/RNA-seq/rna_1gl_rp1/mapping/rna_1gl_rp1_sortname.bam
mkdir -p ${results_folder}/RNA-seq/rna_1gl_rp1/counts
htseq-count -s no -f bam ${results_folder}/RNA-seq/rna_1gl_rp1/mapping/rna_1gl_rp1_sortname.bam \
	${genome_folder}/MH63RS3.gtf >${results_folder}/RNA-seq/rna_1gl_rp1/counts/rna_1gl_rp1.counts
sort -k 1,1 ${results_folder}/RNA-seq/rna_1gl_rp1/counts/rna_1gl_rp1.counts >${results_folder}/RNA-seq/rna_1gl_rp1/counts/rna_1gl_rp1_sorted.counts

# gzip
find ${results_folder}/RNA-seq/rna_1gl_rp1 -name *fq -o -name *fastq |xargs -I {} pigz -p 4 {}



### ATAC-seq (rna_1gl_rp1)
mkdir -p ${results_folder}/ATAC-seq/atac_1gl_rp1/qc
fastqc -o ${results_folder}/ATAC-seq/atac_1gl_rp1/qc -f fastq \
	--threads 4 ${data_folder}/ATAC-seq/atac_1gl_rp1/atac_1gl_rp1*_1.fastq ${data_folder}/ATAC-seq/atac_1gl_rp1/atac_1gl_rp1*_2.fastq

mkdir -p ${results_folder}/ATAC-seq/atac_1gl_rp1/trim
trim_galore -q 20 --phred33 --fastqc_args "--threads 1 --outdir ${results_folder}/ATAC-seq/atac_1gl_rp1/trim" \
	--length 50 --paired --retain_unpaired ${data_folder}/ATAC-seq/atac_1gl_rp1/atac_1gl_rp1*_1.fastq ${data_folder}/ATAC-seq/atac_1gl_rp1/atac_1gl_rp1*_2.fastq \
	--dont_gzip -o ${results_folder}/ATAC-seq/atac_1gl_rp1/trim

# bowtie2 mapping
mkdir -p ${results_folder}/ATAC-seq/atac_1gl_rp1/mapping
bowtie2 -p 4 -x ${genome_folder}/bowtie2/rice_bowtie2 \
	-1 ${results_folder}/ATAC-seq/atac_1gl_rp1/trim/*val_1.fq -2 ${results_folder}/ATAC-seq/atac_1gl_rp1/trim/*val_2.fq \
	-S ${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_bowtie2.sam \
	>${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_bowtie2.log
samtools view -Sb ${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_bowtie2.sam >${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_bowtie2.bam
rm ${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_bowtie2.sam

# sort
samtools sort -@ 4 -m 2G -T atac_1gl_rp1_ -o ${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_sorted.bam ${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_bowtie2.bam
samtools index ${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_sorted.bam
rm ${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_bowtie2.bam

# rmdup
java -jar /data/user/songyabing/software/GATK/picard-tools-1.124/picard.jar MarkDuplicates 	\
	I=${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_sorted.bam \
	O=${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_rmdup.bam \
	M=${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_rmdup.txt \
	CREATE_INDEX=true VALIDATION_STRINGENCY=SILENT REMOVE_DUPLICATES=true

# call peak
mkdir -p ${results_folder}/ATAC-seq/atac_1gl_rp1/callpeak
macs2 callpeak -t ${results_folder}/ATAC-seq/atac_1gl_rp1/mapping/atac_1gl_rp1_rmdup.bam \
	-f BAMPE --nomodel --shift -100 --extsize 200 -p 0.01 \
	-g 3.0e8 -n atac_1gl_rp1 --outdir ${results_folder}/ATAC-seq/atac_1gl_rp1/callpeak

# gzip
find ${data_folder} -name *fq -o -name *fastq |xargs -I {} pigz -p 4 {}
find ${results_folder}/ATAC-seq/atac_1gl_rp1 -name *fq -o -name *fastq |xargs -I {} pigz -p 4 {}
