# holoReg 2.0.6

Renamed to `holoReg`.

-------------

# holoReg 2.0.5
## New features
* Added functions for interactive plots (`PCA3Di`, `VolcanoPloti`, `ScatterPloti`, `MAPloti`, `RankPloti`, `RegulatorPloti`, and `InteDiffQuadi`).
* Updated docs.

## Minor changes
* Fixed bugs.

-------------

# holoReg 2.0.4
## New features
* Added `ModuleTF` and `ModuleTFPlot`.
* Added `CorHeatmap` and `CorScatter`.

## Minor changes
* Fixed bugs when building vignettes.

-------------

# holoReg 2.0.3
## New features
* Added `ParseGEOPeak`.
* Added `CreatePeakMatrix` and `PreparePeakMatrix`.

## Minor changes
* Changed `ParseGEO` to `ParseGEORNA`.
* Modified `ExtractGEOMeta` to support multiple descriptions.
* Changed `load2R` to `load2dds`.

-------------

# holoReg 2.0.2
## New features
* Added `PrepareMotif` and `RunchromVAR` to ddentify motifs associated with variability in chromatin accessibility.
* Added `MapPeak2Motif` and `MapGene2Motif`.
* Replaced `STREME`  with `MEME-ChIP` for motif analysis.
* Added `MA4RNA`.
* Added `GenePeakCor`.

## Minor changes
* Updated `ExistOrgAnno`, `PrepareOrgAnno`.
* Updated PCA-related plots to unify the plotting format.
* Updated `PrepareMotif` to support motif ID.
* Fixed bug in `MotifDiscovery`.
* Updated `MotifComparison`.
* Updated `ProcessEnhancer`.
* Changed `MA4RNA` to `MD4RNA`.
* Updated `DifferentialAnalysisVisualization.R`.
* Updated `RegulatorPlot`.
* Fixed bug in `GetConsensusPeak`.
* Fixed bug in `MapPeak2Motif`, `PrepareMotifPeak`, `PeakMatrix`.

-------------

# holoReg 2.0.1
## New features
* Added `RunBETA` to integrate RNA-seq and ChIP-seq with BETA2.
* Added `RunWGCNA`, `ExportWGCNANetwork`, `ModuleCompare`, `MEPlot`, `ModuleFE`.

## Minor changes
* Changed `VisGSEA` to `GSEAPlot`.
* Changed `VizRegulator` to `RegulatorPlot`.
* Changed `AnnoPeak` to `PeakAnno`.
* Updated `PeakProfile` for the updates of `ChIPseeker::peakHeatmap`.
* Updated `ExportWGCNANetwork` to support `igraph`.
* Fixed bugs in `InferRegulator`, `RunChEA3`, `RunBART2`, `RunTFEA`.
* Changed `PCABasic` to `PCAPlot`.
* Updated `LoadingGO`.

-------------

# holoReg 2.0.0
Rewrote and simplified most functions to better support non-model species.

-------------

# holoReg 1.5.0
## New features
* Added `Load2DDS` to load count matrix to R.
* Added `PP4GRN` to preprocess the count matrix for inferring gene regulatory network.
* Added `runARACNeAP` to infer gene regulatory network with ARACNe-AP.
* Added `InferGRN` to infer gene regulatory network with GENIE3, ARACNe-AP, ARACNe.
* Added `ConductDA` to conduct differential analysis with DESeq2.
* Added `ExistOrgAnno` and `PrepareOrgAnno` to create OrgDB and TxDb for non-model organism(s).

## Minor changes
* Changed `SampleRelation` to `SampleQC`.
* Simplified `ConductDESeq2`.
* Optimized the output folder in `ConductFE`.
* Removed `seq.style` in `AnnoPeak`.

-------------

# holoReg 1.4.2
## Minor changes
* Updated `ParseGEO`, `ExtractGEOMeta`.
* Fixed bugs in `CountQC`.
* Enhanced plot in `QCPCA`.
* Optimized files. 

-------------

# holoReg 1.4.1
## Minor changes
* Checked valid columns in `ExtractGEOMeta`.
* Added `timeout` to `ExtractGEOExpSupp` , `DownloadGEOSupp` and `ParseGEO`.
* Added `tryCatch` in `ParseGEO` and `DownloadGEOSupp`.
* Added `Gunzip` in deal with the removal of `gunzip` in GEOquery.

-------------

# holoReg 1.4.0
## New features
* Added `MotifDiscovery` to perform *de novo* motif discovery with STREME.
* Added `MotifCompare` to map motifs against a motif database.

## Minor changes
* Added `show.html` to `MotifDiscovery` and `MotifCompare` to control the pop-up window.
* Fixed bug in `InferRegulator`.
* Fixed bug in `DEbCA` (output ChIP-seq and ATAC-seq peak information).
* Added `Rank` column to TFs obtained with `BART2`.

-------------

# holoReg 1.3.0
## New features
* Added `RunChEA3` to identify TFs from gene expression reults with ChEA3.
* Added `RunBART2` to identify TFs from gene expression reults with BART2.
* Added `RunTFEA` to identify TFs from gene expression reults with TFEA.ChIP.
* Added `InferRegulator` to identify TFs from gene expression reults with ChEA3, BART2 and TFEA.ChIP.
* Added `VizRegulator` to visualize the identify TFs.
* Added `ReadProfile` to generate reads profile with deepTools.

## Minor changes
* Fixed bug in `PeakProfile`.
* Fixed bug in `VizRegulator`.
* Optimized bug in `FindMotif` and `holoReg`.

-------------

# holoReg 1.2.0
## New features
* Added `ProcessEnhancer` to get near genes of differential peaks.
* Updated `holoReg` to support enhancer-related data (use `species` instead of `org.db`. add `enhancer`, `seq.style`, `gtf.file`, `dis.threshold` and `n.cores`).
* Added `NetViz` to visualize enhancer-gene network.

## Minor changes
* Fixed bug in `ConductFE` when no KEGG enrichment results.
* Fixed bug in `ConductDESeq2` when total PCs number is smaller than 5.
* Fixed bug in `AnnoPeak` when using gtf file.
* Fixed bus in `PeakMatrix`.
* Added `count.matrix` parameter in `PeakMatrix` to support custom count matrix.
* Simplified the output of enhancer when integrating with RNA-seq.
* Fixed bug when `tibble` version > 3.1.8 (do not allow multiple columns with same name).

-------------

# holoReg 1.1.0
## New features
* Added `ParseGEO` to parse data from GEO.

-------------

# holoReg 1.0.1
## New features
* Added `DiffPeakPie` to stat genomic regions of differential peaks with pie plot.
* Added `EnrichPlot` to create bar or dot plot for functional enrichment analysis, this is useful for visualizing selected terms.

## Minor changes
* Fixed bug in `FindMotif`

-------------

# holoReg 1.0.0
## New features
* Added `DEbDE` and `DEbDEFE` to support integrating two differential expression results.
* Added `PeakbPeak` and `PeakbPeakFE` to support integrating peak annotation/differential expression results.
* Rewrote `InteDiffQuad` to support integration results of peak-related data and peak-related data (PeakbPeak), RNA-seq and RNA-seq (DEbDE), RNA-seq and peak-related data (holoReg).
* Added `InteFE` to replace `DEbDEFE`, `PeakbPeakFE` and `DEbPeakFE`.
* Added `InteVenn` to support integration results of peak-related data and peak-related data (PeakbPeak), RNA-seq and RNA-seq (DEbDE), RNA-seq and peak-related data (holoReg).

## Minor changes
* Fixed the way `PrepareDEPlot` filtering.
* Removed parameter `gene.type` in `DEbPeakFE`.
* Added parameter `gene.col` in `PlotDEbPeak` to show genes instead of peaks.
* Fixed bug in `PrepareVenn`.
* Fixed spelling mistakes (`consenus` -> `consensus`).

-------------

# holoReg 0.9.0
## New features
* Added `MotifEnrich` to support motif enrichment for differentially accessible/binding peaks.
* Updated documents.

## Minor changes
* Fixed bugs in `ExtractDA`.
* Fixed bugs in `holoReg`.

-------------

# holoReg 0.8.0
## New features
* Changed `holoReg`, `PlotDEbPeak`, `DEbPeakFE`, `FindMotif` to integrate differential expression analysis results of RNA-seq and ChIP-seq/ATAC-seq.
* Added `InteDiffQuad` to create quadrant diagram for differential expression analysis of RNA-seq and Peak-related data.

## Minor changes
* Added `peak.anno.key` to filter differential expression analysis results of ChIP-seq/ATAC-seq in `ConductDESeq2`.

-------------

# holoReg 0.7.0
## New features
* Added `PeakMatrix` to prepare peak matrix for differential expression analysis.
* Changed `ExportPCGenes`, `LoadingBar`, `LoadingHeat`, `LoadingPlot`, `LoadingGO`, `ConductDESeq2`, `ConductFE` to support ChIP-seq/ATAC-seq differential expression analysis results.

## Minor changes
* Fixed bugs in `ConductDESeq2`.

-------------

# holoReg 0.6.0
## New features
* Changed `CountQC` realted plots to ggplot2.
* Changed `AnnoPeak` pie plots to ggplot2.
* Exported `GetGeneLength` to get gene length. 
* Added `gene.length.file` to `NormalizedCount` to support gene length file as input.

## Minor changes
* Fixed some spelling mistakes (`threashold` -> `threshold`).

-------------

# holoReg 0.5.0
## New features
* Added `VisGSEA` to visualize GSEA results.

-------------

# holoReg 0.4.0
## New features
* Added `DEbCA` to support integrating RNA-seq, ChIP-seq and ATAC-seq.
* Modified `PlotDEbPeak` to support integrating RNA-seq, ChIP-seq and ATAC-seq.
* Updated all vignettes.

## Minor changes
* Fixed bugs in plot.

-------------

# holoReg 0.3.0
## New features
* Changed package name to `holoReg` to broaden its usage for ChIP-seq, ATAC-seq.

-------------

# holoReg 0.2.0
## New features
* Added `FindMotif` to find motif in interested peaks (suitable for RNA-seq and ATAC-seq integration).

-------------

# holoReg 0.1.0

* Added a `NEWS.md` file to track changes to the package.
