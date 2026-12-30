# holoReg - Analyze single-omics data and perform multi-omics integration to reveal gene expression regulation.

# [<mark>Quick start</mark>](https://showteeth.github.io/holoReg/articles/QuickStart.html)

<img src = "man/figures/holoReg.png" align = "right" width = "200"/>

![License](https://img.shields.io/badge/license-GPL--3.0-blue.svg)
[![CODE\_SIZE](https://img.shields.io/github/languages/code-size/showteeth/holoReg.svg)](https://github.com/showteeth/holoReg)

## Introduction

`holoReg` aims to **reveal gene expression regulation via single-omics analyses (RNA-seq and ATAC-seq) and multi-omics integration (RNA-seq, ChIP-seq, and ATAC-seq)**. It covers the following functionalities (<span style="color: red;">key features are marked red</span>):

* **Prepare genome and annotations for well-studied and <span style="color: red;">less-studied species</span>**:
  - Prepare `OrgDB`, `TxDb`, `BSgenome`, and `organism.code` (KEGG mappings).
  - Prepare files for [BETA](https://pmc.ncbi.nlm.nih.gov/articles/PMC4135175/).
* **Load data from the local disk and GEO database**:
  - **Local disk**: 
    - Load the sample metadata and peak/gene count matrix to [DESeqDataSet](https://bioconductor.org/packages/release/bioc/html/DESeq2.html).
    - Generates consensus peaks from peak files. 
    - <span style="color: red;">Generate the peak count matrix automatically</span> when only *bam* files are available for peak count-based data (e.g. ChIP-seq and ATAC-seq data).
  - **GEO database**: 
    - Extract study information and sample metadata from the online sample description or supplementary file.
    - Extract <span style="color: red;">gene/peak count matrix</span> and load to [DESeqDataSet](https://bioconductor.org/packages/release/bioc/html/DESeq2.html).
    - Load a peak file to `data.frame` or download the peak files for subsequent consensus peak generation.
* **Basic data analyses**: 
  - **Quality control**: 
    - **Count matrix**: features detected and saturation analysis.
    - **Sample**: sample clustering based on Euclidean distance and Pearson correlation coefficient, principal component analysis (check batch and conduct batch correction), and <span style="color: red;">outlier detection</span>.
    - **Peak set**: generate profile of peaks around transcription start sites (TSSs) and gene body regions (`gene`, `transcript`, `exon`, `intron`, `3' UTR`, and `5' UTR`).
  - **Principal component analysis**:
    - **Explore**: scree plot (select the useful PCs), biplot (simultaneously display sample similarity and the top contributing features), and PC pairs plot (sample similarity under different PC combinations).
    - **<span style="color: red;">Analyze features with larger loadings (the loading means feature's contribution)</span>**: visualize features with positive/negative loadings, conduct GO enrichment analysis on features with positive/negative loadings.
    - **3D visualization**: visualize samples on three selected PCs.
  - **Differential analysis**:
    - Perform differential analysis using [DESeq2](https://bioconductor.org/packages/release/bioc/html/DESeq2.html).
    - <span style="color: red;">Provide diverse visualizations: volcano plot, scatter plot, MA plot, rank plot, feature boxplot, Heatmap, pie plot (peak count-based data)</span>.
  - **Functional enrichment analysis**:
    - **GO** (biological process, molecular function, cellular component) and **KEGG** enrichment on differentially expressed genes or annotated nearest genes of differential peaks.
    - **GSEA** on all genes (GSEA is not available for peak count-based data).
  - **Consensus peak generation**
  - **Peak annotation**
  - **Motif enrichment analysis**:
    - *de novo* motif discovery and known motif enrichment using [HOMER](http://homer.ucsd.edu/homer/ngs/peakMotifs.html) and [MEME (MEME-ChIP)](https://meme-suite.org/meme/doc/meme-chip.html).
    - Compare two motif sets in *meme* format using [Tomtom](https://meme-suite.org/meme/tools/tomtom).
  - **Gene ID conversion and count normalization**
* **Single-omics analyses for gene expression regulation**:
  - <span style="color: red;">**Infer regulators (transcription factors) from RNA-seq data**</span>:
    - **TF enrichment analysis for human/mouse data** using [BART](https://academic.oup.com/bioinformatics/article/34/16/2867/4956015?login=false), [ChEA3](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6602523) and [TFEA.ChIP](https://academic.oup.com/bioinformatics/article/35/24/5339/5538988).
    - **Motif enrichment analysis** based on the promoters of differentially expressed genes.
  - <span style="color: red;">**Infer GRN (gene regulatory network) from RNA-seq data**</span>:
    - **Coexpression-based method --- [WGCNA](https://pmc.ncbi.nlm.nih.gov/articles/PMC2631488/)**: find clusters of highly correlated genes (modules), module-trait association analysis, module preservation analysis, select module hub genes, identify trait-associated genes, and perform functional enrichment analysis on genes in a given module.
    - **Tree-based ensemble method --- [GENIE3](https://bioconductor.org/packages/release/bioc/html/GENIE3.html)**: infer TF-target pairs and generate the TF-target network.
    - **Method based on mutual information --- [ARACNe-AP](https://github.com/califano-lab/ARACNe-AP), [ARACNe](https://califano.c2b2.columbia.edu/aracne)**: infer TF-target pairs and generate the TF-target network
    - <span style="color: red;">**Combine results of multiple methods**: infer potential TFs regulating module gene expression by integrating `GENIE3`/`ARACNe`/`ARACNe-AP` and `WGCNA` results</span>.
  - <span style="color: red;">**Infer direct targets from RNA-seq data**</span>
  - <span style="color: red;">**Infer TFs from ATAC-seq data**</span>:
    - **Motif enrichment analysis to infer TFs**.
    - **Differential deviation analysis using [chromVAR](https://www.nature.com/articles/nmeth.4401) to infer TFs**.
    - Generate the TF-CRE network.
* **Multi-omics integration for gene expression regulation**:
  - <span style="color: red;">**Integrate RNA-seq with peak-based data to infer direct targets**</span>:
    - Methods: <span style="color: red;">**fixed cutoff-based method and distance-weighted method ([BETA](https://pmc.ncbi.nlm.nih.gov/articles/PMC4135175/)).**</span>
    - **Downstream analyses: functional enrichment analysis and motif enrichment analysis.**
  - <span style="color: red;">**Integrate RNA-seq with peak count matrix to infer TFs**</span>:
    - Methods: <span style="color: red;">**identify targets of differential peaks based on the annotated region or based on the distance.**</span>
    - **Downstream analyses: functional enrichment analysis, motif enrichment analysis, and generate the TF-CRE/CRE-target network.**
  - <span style="color: red;">**Integrate RNA-seq with peak count matrix to infer GRN**</span>:
    - Methods: <span style="color: red;">**select background peaks via random selection and [chromVAR](https://www.nature.com/articles/nmeth.4401).**</span>
    - **Generate the CRE-target network.**

To enhance the ease of use of the tool, we have also developed an interactive **Shiny application** for `holoReg`.

By the way, all plots generated are **publication-ready** , and most of them are based on `ggplot2`, so that users can easily modify them according to their needs. We also provide **various color palettes**, including **discrete** and **continuous**, **color blind friendly** and **multiple categorical variables**.

<hr />

## Citation

If you use [holoReg](https://showteeth.github.io/holoReg/) in published research, please cite:

* Hou J<sup>\#</sup>, **Song Y**<sup>\#</sup>, Xiao C<sup>\#</sup>, Sun Y, Shen J, Ma X, Zhou Q, Chiu SC, Xu Y, Huang Y, Chen YG, Zhu X<sup>\*</sup>, Wang J<sup>\*</sup>, Xiong JW<sup>\*</sup>. Cloche/Npas4l is a pro-regenerative platelet factor during zebrafish heart regeneration. **Dev Cell**. 2025 Jun 24:S1534-5807(25)00370-3. doi: 10.1016/j.devcel.2025.06.015. Epub ahead of print. PMID: 40602409.

<hr />

## Framework

<div align="center">
<img src="man/figures/holoReg_overview.png"  title="holoReg_overview"  alt="holoReg_overview" />
</div>

**KEGG**: Kyoto Encyclopedia of Genes and Genomes; **GEO**: Gene Expression Omnibus; **PCs**: principal components; **GO**: Gene Ontology; **GSEA**: Gene Set Enrichment Analysis; **TFs**: transcription factors; **DEGs**: differentially expressed genes; **GRN**: gene regulatory network; **DRs**: differential regions; **CRE**: *cis*-regulatory element; **DA**: differential analysis.

<hr />

## Installation

### R package

You can install `holoReg` via the Github repository:

``` r
install.packages("devtools")   #In case you have not installed it.
# For mac, you may need to install xquartz: brew install --cask xquartz
# install holoReg
devtools::install_github("showteeth/holoReg")
```

Install additional tools:

```bash
# MSPC
wget --quiet https://github.com/Genometric/MSPC/releases/latest/download/linux-x64.zip -O MSPC_linux_x64.zip && \
	unzip -q MSPC_linux_x64.zip -d mspc && cd mspc && chmod +x mspc && cd ..

# MEME
wget --no-check-certificate --quiet https://meme-suite.org/meme/meme-software/5.5.9/meme-5.5.9.tar.gz -O meme-5.5.9.tar.gz && \
	tar -zxf meme-5.5.9.tar.gz && cd meme-5.5.9 && ./configure --prefix=`pwd`/meme-5.5.9/meme --enable-build-libxml2 --enable-build-libxslt && \
	make && make install && cd ..
conda install -c bioconda perl-xml-simple
export PERL5LIB=~/miniconda3/envs/holoReg/lib/perl5/5.32/site_perl:$PERL5LIB

# HOMER
mkdir homer && cd homer && wget --quiet http://homer.ucsd.edu/homer/configureHomer.pl -O configureHomer.pl && \
	chmod +x configureHomer.pl && perl configureHomer.pl -install && perl configureHomer.pl -install mm10 && perl configureHomer.pl -install hg38 && cd ..

# BART2
pip install --no-cache-dir deeptools numpy pandas scipy tables scikit-learn matplotlib beta-binding-analysis
wget --quiet https://virginia.box.com/shared/static/jvwc097d7ca0oart6ka4ivonqi4qxkox.zip -O bart2.zip && \
	unzip -q bart2.zip
cd bart2 && wget --quiet https://virginia.box.com/shared/static/2kqczz9gixetcr9p4bl650uyrio5zd33.gz -O hg38_library.tar.gz && \
	tar -zxf hg38_library.tar.gz && wget --quiet https://virginia.box.com/shared/static/bxdggnhp4bjz2l5h2zjlisnzp0ac7axf.gz -O mm10_library.tar.gz && \
	tar -zxf mm10_library.tar.gz && cd ..
# !!! important: change the path in bart.conf
# rm /path/to/bart2/bart2/bart.conf
# echo -e "[path]\nhg38_library_dir = /path/to/bart2/\nmm10_library_dir = /path/to/bart2/" > /path/to/bart2/bart2/bart.conf

# bedtools
wget --quiet https://github.com/arq5x/bedtools2/releases/download/v2.30.0/bedtools.static.binary -O bedtools && chmod +x bedtools

# java
wget --quiet --no-check-certificate -c --header "Cookie: oraclelicense=accept-securebackup-cookie" http://javadl.oracle.com/webapps/download/AutoDL?BundleId=207221 -O jre-8u77-linux-x64.tar.gz && \
	tar -zxf jre-8u77-linux-x64.tar.gz
```

<mark>We have provided a [step-by-step installation guide based on R version 4.4.0](https://github.com/showteeth/holoReg/blob/main/INSTALL.md).</mark>

<hr />

### Docker image

We also provide a [docker image](https://hub.docker.com/repository/docker/soyabean/holoreg) to use:

```bash
# pull the image
docker pull soyabean/holoreg:0.4.1 # small size, without the Human and Mouse Data Libraries required by BART (https://github.com/zanglab/bart2)
# docker pull soyabean/holoreg:0.4.2 # full size

# run the image
docker run --rm -p 8888:8787 -e PASSWORD=passwd -e ROOT=TRUE -it soyabean/holoreg:0.4.1
```

**Notes**:

* After running the above codes, open browser and enter `http://localhost:8888/`, the user name is `rstudio`, the password is `passwd` (set by `-e PASSWORD=passwd`).
* If port `8888` is in use, change `-p 8888:8787`.
* The `findMotifsGenome.pl` path (`method.path` of `MotifDiscovery` and `MD4RNA`): `/opt/homer/bin/findMotifsGenome.pl`.
* The `memechip` path (`method.path` of `MotifDiscovery` and `MD4RNA`): `/opt/meme-5.5.9/meme/bin/meme-chip`.
* The `bedtools` path (`bedtools.path` of `MotifDiscovery` and `MD4RNA`): `/opt/bedtools`.
* The `perl library` path (`perl.lib.path` of `MotifDiscovery` and `MD4RNA`): `/usr/local/share/perl/5.38.2`.
* The `tomtom` path (`tomtom.path` of `MotifComparison`): `/opt/meme-5.5.9/meme/bin/tomtom`.
* The `mspc` path (`mspc.path` of `GetConsensusPeak`): `/opt/mspc/mspc`.
* The `bart2` path (`bart2.path` of `InferRegulator`): `/opt/bart2/bin/bart2`.
* The `java` path (`java.path` of `InferGRN`): `/opt/jre1.8.0_77/bin/java`.
* The `beta` path (`beta.path` of `RunBETA`): `/usr/local/bin/beta`.
* The `deeptools` path (`deeptools.path` of `ReadProfile`): `/usr/local/bin`.

<hr />

### Shiny application and its Docker image

The Shiny application and its Docker image are available at [holoRegShiny](https://github.com/showteeth/holoRegShiny).

<hr />

## Contact
For any question, feature request or bug report please write an email to `songyb0519@gmail.com`.

<hr />

## Code of Conduct
Please note that the holoReg project is released with a [Contributor Code of Conduct](https://contributor-covenant.org/version/2/0/CODE_OF_CONDUCT.html). By contributing to this project, you agree to abide by its terms.

<hr />


