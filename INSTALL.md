# Installation

Here, we show how to install `holoReg`.

## Prepare the environment

We use the R version 4.4.0:

```bash
conda create -n holoReg -c conda-forge r-base=4.4.0 -y
conda install -c conda-forge freetype pkg-config r-openssl -y
conda install -c conda-forge cmake compilers -y
```

<hr />

## R packages

```r
install.packages('https://cran.r-project.org/src/contrib/Archive/shiny/shiny_1.13.0.tar.gz', type= "source", repos = NULL)
install.packages('devtools')
pak::pkg_install('BiocManager', ask = FALSE, upgrade = FALSE)
pak::pkg_install('tidyverse', ask = FALSE, upgrade = FALSE)
pak::pkg_install('TFMPvalue@0.0.9', ask = FALSE, upgrade = FALSE)
BiocManager::install("TFBSTools", update = FALSE)
pak::pkg_install('RcppArmadillo@14.6.0-1', ask = FALSE, upgrade = FALSE)
pak::pkg_install('Rcpp@1.0.14', ask = FALSE, upgrade = FALSE)
BiocManager::install("chromVAR", update = FALSE)
BiocManager::install("DiffBind", update = FALSE)
pak::pkg_install('circlize', ask = FALSE, upgrade = FALSE)
pak::pkg_install('ggplotify', ask = FALSE, upgrade = FALSE)
pak::pkg_install('ggridges', ask = FALSE, upgrade = FALSE)
pak::pkg_install('ggvenn', ask = FALSE, upgrade = FALSE)
pak::pkg_install('Deriv@4.1.6', ask = FALSE, upgrade = FALSE)
pak::pkg_install('rstatix', ask = FALSE, upgrade = FALSE)
pak::pkg_install('ggpubr', ask = FALSE, upgrade = FALSE) # 
pak::pkg_install('igraph', ask = FALSE, upgrade = FALSE)
pak::pkg_install('patchwork', ask = FALSE, upgrade = FALSE)
pak::pkg_install('plot3D', ask = FALSE, upgrade = FALSE)
pak::pkg_install('viridis', ask = FALSE, upgrade = FALSE)
pak::pkg_install('ggnetwork', ask = FALSE, upgrade = FALSE)
pak::pkg_install('rrcov', ask = FALSE, upgrade = FALSE)
pak::pkg_install('fastcluster', ask = FALSE, upgrade = FALSE)
BiocManager::install('impute', update = FALSE)
BiocManager::install('preprocessCore', update = FALSE)
pak::pkg_install('WGCNA', ask = FALSE, upgrade = FALSE)
pak::pkg_install('ggpie@0.2.5', ask = FALSE, upgrade = FALSE)
pak::pkg_install('shadowtext@0.1.4', ask = FALSE, upgrade = FALSE)
pak::pkg_install('remotes', ask = FALSE, upgrade = FALSE)
BiocManager::install('fgsea', update = FALSE)
BiocManager::install('DOSE', update = FALSE)
devtools::install_bioc('3.12/enrichplot', ask = FALSE, upgrade = FALSE)
BiocManager::install("clusterProfiler", update = FALSE)
BiocManager::install("AnnotationForge", update = FALSE)
BiocManager::install("AnnotationHub", update = FALSE)
BiocManager::install("BSgenome", update = FALSE)
BiocManager::install("txdbmaker", update = FALSE)
# BiocManager::install("ChIPseeker", update = FALSE)
devtools::install_github('YuLab-SMU/ChIPseeker@c69028e720165db9c9c5215c70c044dbb33737f9', upgrade = 'never')
BiocManager::install("ComplexHeatmap", update = FALSE)
BiocManager::install("GENIE3", update = FALSE)
devtools::install_bioc('3.12/GEOquery', ask = FALSE, upgrade = FALSE)
BiocManager::install("NOISeq", update = FALSE)
BiocManager::install("TFEA.ChIP", update = FALSE)
BiocManager::install("minet", update = FALSE)
BiocManager::install("motifmatchr", update = FALSE)
BiocManager::install("sva", update = FALSE)
BiocManager::install("DEFormats", update = FALSE)
devtools::install_github("GreenleafLab/chromVARmotifs")
pak::pkg_install('shinyBS', ask = FALSE, upgrade = FALSE)
pak::pkg_install('shinydashboard', ask = FALSE, upgrade = FALSE)
pak::pkg_install('waiter', ask = FALSE, upgrade = FALSE)
pak::pkg_install('shinybusy', ask = FALSE, upgrade = FALSE)
pak::pkg_install('openxlsx', ask = FALSE, upgrade = FALSE)
pak::pkg_install('ggupset', ask = FALSE, upgrade = FALSE)
BiocManager::install("JASPAR2020", update = FALSE)
pak::pkg_install('doRNG', ask = FALSE, upgrade = FALSE)
```

<hr />

## Python packages

```bash
conda install -y python
conda install -c conda-forge scipy -y
conda install -c conda-forge libpython -y
pip install deeptools==3.5.2
pip install tables
conda install -c conda-forge openblas pkg-config -y
pip install scikit-learn
pip install pkg-resources-backport
pip install beta-binding-analysis
```

<hr />

## Command-line tools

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

<hr />
