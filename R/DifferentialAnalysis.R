#' One-command Wrapper for Quality Control, Principal Component Analysis, Differential Analysis, Functional Enrichment Analysis.
#'
#' @param org.anno.list List contains OrgDB, Code. Can be obtained through \code{PrepareOrgAnno}.
#' @param daobj Object created by DESeq2 or edgeR. Can be obtained through \code{Load2DDS}, \code{ParseGEORNA}, \code{ParseGEOPeak}. Default: NULL.
#' @param meta.file File contains sample metadata (rownames: sample, tab separated).
#' \code{daobj} and \code{meta.file} cannot be NULL at the same time. Default: NULL.
#' @param gene.type The gene name type of count matrix. For peak-related data, corresponding to the gene name type of second field (peak|(gene)|annoType).
#' Valid values should be in \code{AnnotationDbi::columns(org.anno.list$OrgDB)}.
#' Possible values are ENSEMBL, ENTREZID, SYMBOL, GID. For KEGG enrichment, if gene ID type stored in KEGG is different from \code{gene.type}, skip KEGG.
#' Default: ENSEMBL.
#' @param group.key Column in \code{meta.file} that represents sample group information. Default: NULL (the first column).
#' @param ref.group Reference group name. When set NULL, select first element of groups. Default: NULL.
#' @param batch Batch column to conduct batch correction. Default value is NULL (no batch correction).
#' @param count.file File contains count matrix of all samples, the colnames should be consistent with rownames of \code{meta.file}
#' (for count matrix file from featureCounts, delete the command line starting with #).
#' If provided, use this instead of \code{count.folder}. Used when \code{meta.file} is not NULL. Default: NULL.
#' @param count.folder Folder contains sample count matrix files. The names of count matrix file should be consistent with rownames of \code{meta.file}.
#' Used when \code{meta.file} is not NULL. \code{count.file} and \code{count.folder} cannot be NULL at the same time. Default: NULL.
#' @param count.source The source of count file, chosen from htseq-count, featureCounts, STAR. Used when \code{meta.file} is not NULL. Default: htseq-count.
#' @param count.col The column index used when \code{count.source} is STAR. 2: counts for unstranded RNA-seq;
#' 3: counts for the 1st read strand aligned with RNA (htseq-count option -s yes);
#' 4: counts for the 2nd read strand aligned with RNA (htseq-count option -s reverse). Used when \code{meta.file} is not NULL. Default: 2.
#' @param min.count A feature is considered to be detected if the corresponding number of read counts is > \code{min.count}. Default: 10.
#' @param out.folder Folder to save all results. Default: NULL (current wording directory).
#' @param data.type Input data type, choose from RNA, ChIP, ATAC. Default: RNA.
#' @param peak.anno.key Peak location used to filter the peak (do not affect \code{enrich.loading.feature}) and differential analysis results,
#' chosen from Promoter, 5' UTR, 3' UTR, Exon, Intron, Downstream, Distal Intergenic, All.
#' Used when \code{data.type} is ChIP, ATAC. Default: Promoter.
#' @param transform.method Data transformation methods (used for quality control), chosen from rlog, vst and ntd. Default: rlog.
#' @param outlier.detection Logical value. If TRUE, conduct outlier detection with robust PCA.
#' @param rpca.method Robust PCA method, chosen from \code{\link{PcaGrid}}, \code{\link{PcaHubert}}. Used when \code{outlier.detection} is TRUE. Default: PcaGrid.
#' @param rpca.pc.num Number of principal components to compute, for \code{\link{PcaGrid}}, \code{\link{PcaHubert}}. Used when \code{outlier.detection} is TRUE. Default: 2.
#' @param enrich.loading.pc Vector contains PCs to conduct enrichment analysis. Default: 1:5.
#' @param enrich.loading.feature Top feature (gene/peak, descending order according to absolute value of loading) number of every PC to conduct enrichment analysis (\code{enrich.loading.feature} for positive and negative separately).
#' Default: 200.
#' @param target.gene.type Vector of target gene types (for gene ID conversion), should have overlaps with the columns of \code{org.anno.list$OrgDB}.
#' Default: c("ENSEMBL", "ENTREZID", "SYMBOL", "GENENAME", "GID").
#' @param signif Significance criterion, chosen from padj, pvalue. Default: padj.
#' @param signif.threshold Significance threshold to get differentially expressed genes or accessible/binding peaks. Default: 0.05.
#' @param l2fc.threshold Log2 fold change threshold to get differentially expressed genes or accessible/binding peaks. Default: 1.
#'
#' @return List contains quality control, principal component analysis, differential analysis results.
#' All results (quality control, principal component analysis, differential analysis results, functional enrichment analysis are stored under \code{out.folder}.)
#' @importFrom tools file_ext
#' @importFrom readxl read_excel
#' @importFrom magrittr %>%
#' @importFrom data.table fread
#' @importFrom stats as.formula dist cor prcomp na.omit
#' @importFrom tibble rownames_to_column column_to_rownames deframe
#' @importFrom ggplot2 ggplot aes geom_line aes_string geom_point theme_classic theme element_line element_blank geom_segment scale_y_discrete theme_void xlab ggsave scale_y_continuous scale_color_manual labs geom_bar geom_hline geom_vline scale_fill_manual geom_text theme_bw element_text coord_fixed margin arrow alpha
#' @importFrom reshape2 melt
#' @importFrom purrr set_names
#' @importFrom scales comma
#' @importFrom grDevices colorRampPalette pdf dev.off
#' @importFrom RColorBrewer brewer.pal
#' @importFrom NOISeq readData dat
#' @importFrom ComplexHeatmap pheatmap draw
#' @importFrom ggplotify as.ggplot
#' @importFrom grid grid.grabExpr
#' @importFrom SummarizedExperiment colData assay
#' @importFrom matrixStats rowVars
#' @importFrom DESeq2 rlog vst normTransform counts DESeqDataSetFromMatrix DESeq results DESeqDataSetFromHTSeqCount estimateSizeFactors
#' @importFrom sva ComBat_seq
#' @importFrom rrcov PcaGrid PcaHubert
#' @importFrom ggrepel geom_text_repel
#' @importFrom tidyr separate drop_na
#' @importFrom rlang .data
#' @importFrom DEFormats as.DESeqDataSet as.DGEList
#' @importFrom edgeR calcNormFactors cpm rpkm
#' @importFrom GenomicFeatures exonsBy
#' @importFrom GenomicRanges reduce width
#' @importFrom utils read.table write.table write.csv
#' @importFrom dplyr select mutate case_when mutate_at filter distinct group_by top_n arrange desc
#' @importFrom clusterProfiler download_KEGG enrichGO enrichKEGG setReadable filter
#' @importFrom enrichplot dotplot
#' @importFrom stringr str_wrap
#' @importFrom patchwork wrap_plots
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # prepare annotation
#' # mmu.anno.list = PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' # count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' # meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
#' # # for mouse, KEGG require ENTREZID, the gene ID type of count matrix in count.file is ENSEMBL, so skip KEGG
#' # snon.res = ConductDESeq2(meta.file = meta.file, org.anno.list = mmu.anno.list, gene.type = "ENSEMBL", # the gene ID type of count matrix in count.file
#' #                          group.key = "condition", ref.group = "WT",
#' #                          count.file = count.file, count.source = "htseq-count",
#' #                          out.folder = "./ConductDESeq2",
#' #                          signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0.3)
#' # # explore the results --- PCA
#' # pca.plots=PCAPlot(snon.res$PCA$PCAInfo, group.key="condition", legend.pos = "right")
#' # # distribution of explained variance across principal components
#' # pca.plots$scree
#' # # PC vs PC plot
#' # pca.plots$biplot
#' # # multiple PC vs PC plot
#' # pca.plots$pairs
#' # # explore the results --- Differential Analysis
#' # label.df <- data.frame(Gene = c("ENSMUSG00000022439.9", "ENSMUSG00000097814.5", "ENSMUSG00000061099.12", "ENSMUSG00000027849.18"))
#' # # label.df <- data.frame(Gene = c("ENSMUSG00000022439", "ENSMUSG00000097814", "ENSMUSG00000061099", "ENSMUSG00000027849")) # ENSEMBL genes without the version is also supported
#' # VolcanoPlot(da.list = da.list, label.df = label.df, label.key = "SYMBOL", point.alpha = 0.8, label.color = c("purple", "green"), tick.trans = NULL)
#' # ScatterPlot(da.list = da.list, label.df = label.df, label.key = "SYMBOL", point.alpha = 0.8, label.color = c("purple", "green"))
#' # MAPlot(da.list = da.list, label.df = label.df, label.key = "SYMBOL", point.alpha = 0.8, label.color = c("purple", "green"))
#' # RankPlot(da.list = da.list, label.df = label.df, label.key = "SYMBOL", point.alpha = 0.8, label.color = c("purple", "green"))
#' # FeatureBoxPlot(da.list = da.list, feature.df = label.df, feature.key = "SYMBOL")
#' # DAHeatmap(da.list = da.list, label.df = label.df, label.key = "SYMBOL")
ConductDESeq2 <- function(org.anno.list, daobj = NULL, meta.file = NULL, gene.type = "ENSEMBL", group.key = NULL, ref.group = NULL, batch = NULL,
                          count.file = NULL, count.folder = NULL, count.source = c("htseq-count", "featureCounts", "STAR"), count.col = 2, min.count = 10,
                          out.folder = NULL, data.type = c("RNA", "ChIP", "ATAC"),
                          peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All"),
                          transform.method = c("rlog", "vst", "ntd"),
                          outlier.detection = TRUE, rpca.method = c("PcaGrid", "PcaHubert"), rpca.pc.num = 2,
                          enrich.loading.pc = 1:5, enrich.loading.feature = 200,
                          target.gene.type = c("ENSEMBL", "ENTREZID", "SYMBOL", "GENENAME", "GID"),
                          signif = "padj", signif.threshold = 0.05, l2fc.threshold = 1) {
  # check parameters
  count.source <- match.arg(arg = count.source)
  data.type <- match.arg(arg = data.type)
  peak.anno.key <- match.arg(arg = peak.anno.key)
  transform.method <- match.arg(arg = transform.method)
  rpca.method <- match.arg(arg = rpca.method)

  if (!is.null(daobj)) {
    # identify analysis method
    if (class(daobj) == "DGEList") {
      message("The daobj is from edgeR (DGEList), convert to DESeq2 (DESeqDataSet) now!")
      # convert to DESeqDataSet
      daobj <- DEFormats::as.DESeqDataSet(daobj)
    } else if (class(daobj) == "DESeqDataSet") {
      message("The daobj is from DESeq2 (DESeqDataSet)!")
    } else {
      stop("Input object is either DESeq2 or edgeR results!")
    }
    raw.dds <- daobj
  } else if (!is.null(meta.file)) {
    # load count matrix to DESeqDataSet
    raw.dds <- Load2DDS(
      meta.file = meta.file, group.key = group.key, count.file = count.file, count.folder = count.folder,
      count.source = count.source, count.col = count.col, return.dds = TRUE
    )
  } else {
    stop("The daobj and meta.file/count.file/count.file are NULL, please provide at least one of them!")
  }

  # set output folder
  if (is.null(out.folder)) {
    out.folder <- getwd()
  }
  if (!dir.exists(out.folder)) {
    message(out.folder, " does not exist, create automatically!")
    dir.create(out.folder, recursive = TRUE)
  }

  # quality control on count matrix (raw dds)
  qc.out.folder <- file.path(out.folder, "1.QualityControl")
  dir.create(qc.out.folder, showWarnings = FALSE, recursive = TRUE)
  message("Conduct Quality Control on Count Matrix!")
  cpm.plot <- CountQC(daobj = raw.dds, group.key = group.key, type = "cpm")
  saturation.plot <- CountQC(daobj = raw.dds, group.key = group.key, type = "saturation", ndepth = 6, min.count = min.count)
  grDevices::pdf(file.path(qc.out.folder, "CountQC_CPM.pdf"), width = 10, height = 6)
  print(cpm.plot)
  grDevices::dev.off()
  grDevices::pdf(file.path(qc.out.folder, "CountQC_SequencingSaturation.pdf"), width = 10, height = 6)
  print(saturation.plot)
  grDevices::dev.off()

  # filter with counts and save results to dds
  message("Raw gene number: ", nrow(raw.dds))
  keep.genes <- rowSums(DESeq2::counts(raw.dds, normalized = FALSE)) >= min.count
  dds <- raw.dds[keep.genes, ]
  message("Gene number after filtered with counts bigger than ", min.count, " : ", nrow(dds))

  # quality control on samples (filtered dds)
  message("Conduct Quality Control on Samples!")
  sample.correlation.plot <- SampleQC(daobj = dds, transform.method = transform.method, group.key = group.key)
  grDevices::pdf(file.path(qc.out.folder, "SampleQC_ED_PCC.pdf"), width = 20, height = 10)
  print(sample.correlation.plot)
  grDevices::dev.off()

  # conduct PCA analysis
  message("Conduct PCA analysis (you can explore the PCA results with function PCAPlot, LoadingPlot, and PCA3D)!")
  pca.results <- QCPCA(
    daobj = dds, var.feature.num = NULL, group.key = group.key, transform.method = transform.method, batch = batch, raw.daobj = raw.dds, min.count = min.count,
    outlier.detection = outlier.detection, rpca.method = rpca.method, rpca.pc.num = rpca.pc.num
  )
  dds <- pca.results$daobj
  pca.out.folder <- file.path(out.folder, "2.PCA")
  dir.create(pca.out.folder, showWarnings = FALSE, recursive = TRUE)
  grDevices::pdf(file.path(qc.out.folder, "SampleQC_PCA.pdf"), width = 20, height = 15)
  print(pca.results$plot)
  grDevices::dev.off()
  qc.li <- list(CPM = cpm.plot, Saturation = saturation.plot, SampleCorrelation = sample.correlation.plot, PCA = pca.results$plot)
  pca.info <- pca.results$pca
  # check loading PC
  total.pcs <- ncol(pca.info$rotated)
  # check loading PC for enrichment analysis
  if (length(enrich.loading.pc) > total.pcs) {
    message("Total PCs ", total.pcs, " is smaller than enrich.loading.pc you provided, use ", total.pcs)
    enrich.loading.pc <- 1:total.pcs
  }
  # prepare org db
  org.anno.names <- names(org.anno.list)
  if (!"OrgDB" %in% org.anno.names) {
    stop("The required OrgDB is not in org.anno.list. You can use PrepareOrgAnno to generate org.anno.list!")
  }
  # PC loading gene enrichment analysis
  message("Conduct Functional Enrichment on PC Loading genes!")
  pc.loading.gene.df <- ExportPCFeatures(pca.info,
    data.type = data.type, peak.anno.key = peak.anno.key,
    pc = enrich.loading.pc, feature.num = enrich.loading.feature
  )
  pc.loading.go <- LoadingGO(
    pca = pca.info, org.anno.list = org.anno.list, pc = enrich.loading.pc, feature.num = enrich.loading.feature,
    gene.type = gene.type, data.type = data.type, peak.anno.key = peak.anno.key,
    go.type = "ALL", enrich.pvalue = 0.05, enrich.qvalue = 0.2,
    padj.method = "BH", show.term = 15, str.width = 30,
    save = TRUE, plot.size = c(7, 9), out.folder = pca.out.folder
  )

  message("Conduct Differential Analysis (you can explore the DA results with function VolcanoPlot, ScatterPlot, MAPlot, RankPlot, GenePlot, and DEHeatmap.)!")
  da.list <- ConductDA(
    daobj = dds, group.key = group.key, ref.group = ref.group, min.count = min.count, data.type = data.type,
    org.anno.list = org.anno.list, gene.type = gene.type, target.gene.type = target.gene.type,
    peak.anno.key = peak.anno.key, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold
  )
  dds <- da.list$daobj
  groups <- unique(as.character(dds@colData[, group.key]))
  treat.group <- setdiff(groups, ref.group)
  # create output folder
  deg.results.folder <- file.path(out.folder, "3.DifferentialAnalysis")
  dir.create(deg.results.folder, showWarnings = FALSE, recursive = TRUE)
  # save degs
  out.deg.str <- paste0(signif, signif.threshold, "_FC", l2fc.threshold, "_AllSig", ".csv")
  utils::write.csv(as.data.frame(da.list$SigResults),
    row.names = FALSE,
    file = file.path(deg.results.folder, paste("Condition", treat.group, ref.group, out.deg.str, sep = "_"))
  )
  out.up.str <- paste0(signif, signif.threshold, "_FC", l2fc.threshold, "_UpSig", ".csv")
  utils::write.csv(as.data.frame(da.list$UpSigResults),
    row.names = FALSE,
    file = file.path(deg.results.folder, paste("Condition", treat.group, ref.group, out.up.str, sep = "_"))
  )
  out.down.str <- paste0(signif, signif.threshold, "_FC", l2fc.threshold, "_DownSig", ".csv")
  utils::write.csv(as.data.frame(da.list$DownSigResults),
    row.names = FALSE,
    file = file.path(deg.results.folder, paste("Condition", treat.group, ref.group, out.down.str, sep = "_"))
  )
  utils::write.csv(as.data.frame(da.list$AllResults),
    file = file.path(deg.results.folder, paste("Condition", treat.group, ref.group, "all.csv", sep = "_"))
  )
  # save normalized counts
  message("Export Log2 DESeq2 Normalized Count Matrix (you can change the normalization method (DESeq2, TMM, CPM, RPKM, TPM) via function CountNormalization)!")
  normalized.counts <- CountNormalization(daobj = dds, org.anno.list = org.anno.list, norm.type = "DESeq2")
  normalized.counts <- as.matrix(log2(normalized.counts + 1))
  utils::write.csv(as.data.frame(normalized.counts),
    file = file.path(deg.results.folder, "normalized_counts.csv")
  )

  message("Conduct Functional Enrichment Analysis!")
  # create output folder
  fe.results.folder <- file.path(out.folder, "4.FunctionalEnrichment")
  dir.create(fe.results.folder, showWarnings = FALSE, recursive = TRUE)
  ConductFE(
    da.list = da.list, org.anno.list = org.anno.list, gene.key = NULL, gene.type = gene.type,
    enrich.type = "ALL", go.type = "ALL", enrich.pvalue = 0.05, enrich.qvalue = 0.2, padj.method = "BH",
    show.term = 15, str.width = 30, plot.size = c(7, 9), save = TRUE, out.folder = fe.results.folder
  )

  message("All Analysis Done!")
  return(list(
    QC = qc.li, PCA = list(PCAInfo = pca.info, PCLoadingFeature = pc.loading.gene.df),
    DA = list(
      rawdaobj = raw.dds, daobj = dds, AllResults = da.list$AllResults, SigResults = da.list$SigResults,
      UpSig = da.list$UpSigResults, DownSig = da.list$DownSigResults, NormCounts = normalized.counts, da.list = da.list
    )
  ))
}

#' Load Count Matrix and Metadata to DESeq2.
#'
#' @param meta.file File contains sample metadata (rownames: sample, tab separated).
#' @param group.key Column in \code{meta.file} that represents sample group information. Default: NULL (the first column).
#' @param count.file File contains count matrix of all samples, the colnames should be consistent with rownames of \code{meta.file}
#' (for count matrix file from featureCounts, delete the command line starting with #).
#' If provided, use this instead of \code{count.folder}. Default: NULL.
#' @param count.folder Folder contains count matrix file of every sample. The names of count matrix file should be consistent with rownames of \code{meta.file}.
#' Default: NULL. \code{count.file} and \code{count.folder} cannot be NULL at the same time.
#' @param count.source The source of count file, chosen from htseq-count, featureCounts, STAR. Default: htseq-count.
#' @param count.col The column index used when \code{count.source} is STAR. 2: counts for unstranded RNA-seq;
#' 3: counts for the 1st read strand aligned with RNA (htseq-count option -s yes);
#' 4: counts for the 2nd read strand aligned with RNA (htseq-count option -s reverse). Default: 2.
#' @param return.dds Logical value, whether to create DESeqDataSet. Default: TRUE.
#'
#' @return If \code{return.dds} is TRUE, return DESeqDataSet object, else return list contains count matrix and metadata.
#' @importFrom tools file_ext
#' @importFrom readxl read_excel
#' @importFrom magrittr %>%
#' @importFrom data.table fread
#' @importFrom DESeq2 DESeqDataSetFromMatrix DESeqDataSetFromHTSeqCount counts
#' @importFrom stats as.formula
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr select
#' @export
#'
#' @examples
#' library(DEbPeak)
#' count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
#' snon.dds <- Load2DDS(
#'   meta.file = meta.file, group.key = "condition", count.file = count.file,
#'   count.folder = NULL, return.dds = TRUE
#' )
Load2DDS <- function(meta.file, group.key = NULL, count.file = NULL, count.folder = NULL,
                     count.source = c("htseq-count", "featureCounts", "STAR"), count.col = 2, return.dds = TRUE) {
  # check parameters
  count.source <- match.arg(arg = count.source)

  # read metadata
  meta.info <- read.table(file = meta.file, header = TRUE, sep = "\t")
  if (is.null(group.key)) {
    group.key <- colnames(meta.info)[1]
  } else if (!group.key %in% colnames(meta.info)) {
    stop(paste0("group.key you provided is not in ", colnames(meta.info)))
  }
  if (!is.null(count.file)) {
    message("Load count matrix from single file!")
    count.matrix <- ReadFile(file.path = count.file, transpose = FALSE)
    # check sample names
    valid.sample.names <- intersect(colnames(count.matrix), rownames(meta.info))
    if (length(valid.sample.names) == 0) {
      stop("No valid sample detected between meta.file and count.file, please check!")
    }
    valid.count.matrix <- count.matrix[, valid.sample.names, drop = FALSE]
    rm.rownames <- c(
      "__no_feature", "__ambiguous", "__too_low_aQual", "__not_aligned", "__alignment_not_unique",
      "N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"
    )
    valid.count.matrix <- valid.count.matrix[!(rownames(valid.count.matrix) %in% rm.rownames), , drop = FALSE]
    valid.count.matrix[is.na(valid.count.matrix)] <- 0
    valid.meta.info <- meta.info[valid.sample.names, , drop = FALSE]
    if (return.dds) {
      # create raw dds
      out <- DESeq2::DESeqDataSetFromMatrix(
        countData = valid.count.matrix,
        colData = valid.meta.info,
        design = stats::as.formula(paste0("~", group.key))
      )
    } else {
      out <- list(mat = valid.count.matrix, meta = valid.meta.info)
    }
  } else {
    if (is.null(count.folder)) {
      stop("Both count.file and count.folder are NULL, please provide at least one of them!")
    }
    sample.names <- rownames(meta.info)
    valid.sample.pattern <- paste(paste0(sample.names, ".*"), collapse = "|")
    valid.count.files <- list.files(path = count.folder, full.names = TRUE, pattern = valid.sample.pattern)
    if (length(valid.count.files) == 0) {
      stop("There is no valid file under count.folder that matches the sample name in meta.file, please check!")
    }
    if (length(valid.count.files) != length(sample.names)) {
      warning("The number of valid files under count.folder is different from the number of sample name in meta.file, please check!")
      sample.idx.pre <- sapply(sample.names, function(x) {
        grep(pattern = paste0(x, ".*"), x = valid.count.files)
      })
      valid.sample.names <- sample.names[sapply(sample.idx.pre, length) > 0]
      meta.info <- meta.info[valid.sample.names, , drop = FALSE]
      sample.idx <- sample.idx.pre[valid.sample.names] %>% unlist()
      sample.names <- valid.sample.names
    } else {
      sample.idx <- sapply(sample.names, function(x) {
        grep(pattern = paste0(x, ".*"), x = valid.count.files)
      })
    }
    count.files <- valid.count.files[sample.idx]
    names(count.files) <- sample.names
    if (count.source == "htseq-count") {
      message("Load count matrix from files generated by htseq-count!")
      sample.table <- count.files %>%
        as.data.frame() %>%
        tibble::rownames_to_column(var = "Sample")
      colnames(sample.table) <- c("sampleName", "fileName")
      sample.table <- merge(sample.table, meta.info, by.x = "sampleName", by.y = 0)
      sample.table$fileName <- basename(sample.table$fileName)
      # load to DESeq2
      raw.dds <- DESeq2::DESeqDataSetFromHTSeqCount(
        sampleTable = sample.table,
        directory = count.folder,
        design = stats::as.formula(paste0("~", group.key))
      )
      if (return.dds) {
        out <- raw.dds
      } else {
        out.mat <- DESeq2::counts(raw.dds, normalized = FALSE)
        out.meta <- raw.dds@colData %>% as.data.frame()
        out <- list(mat = out.mat, meta = out.meta)
      }
    } else if (count.source == "featureCounts") {
      message("Load count matrix from files generated by featureCounts!")
      # create matrix
      count.list <- lapply(names(count.files), function(x) {
        # skip the command line
        x.df <- data.table::fread(count.files[x], skip = 1) %>%
          dplyr::select(-c("Chr", "Start", "End", "Strand", "Length")) %>%
          as.data.frame()
        names(x.df) <- c("Geneid", x)
        x.df
      })
      count.matrix <- Reduce(function(df1, df2) merge(df1, df2, by = "Geneid"), count.list) %>% tibble::column_to_rownames(var = "Geneid")
      count.matrix[is.na(count.matrix)] <- 0
      if (return.dds) {
        # create out dds
        out <- DESeq2::DESeqDataSetFromMatrix(
          countData = count.matrix,
          colData = meta.info,
          design = stats::as.formula(paste0("~", group.key))
        )
      } else {
        out <- list(mat = count.matrix, meta = meta.info)
      }
    } else if (count.source == "STAR") {
      message("Load count matrix from files generated by STAR!")
      count.list <- lapply(
        names(count.files),
        function(x) {
          x.df <- ReadFile(file.path = count.files[x], transpose = FALSE)
          x.df <- x.df[, count.col - 1, drop = FALSE] # the first column is gene id
          x.df <- x.df %>% tibble::rownames_to_column(var = "Geneid")
          colnames(x.df) <- c("Geneid", x)
          x.df
        }
      )
      count.matrix <- Reduce(function(df1, df2) merge(df1, df2, by = "Geneid"), count.list) %>% tibble::column_to_rownames(var = "Geneid")
      # rm unused rows: "N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"
      rm.rownames <- c("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous")
      count.matrix <- count.matrix[!(rownames(count.matrix) %in% rm.rownames), , drop = FALSE]
      count.matrix[is.na(count.matrix)] <- 0
      if (return.dds) {
        # create out dds
        out <- DESeq2::DESeqDataSetFromMatrix(
          countData = count.matrix,
          colData = meta.info,
          design = stats::as.formula(paste0("~", group.key))
        )
      } else {
        out <- list(mat = count.matrix, meta = meta.info)
      }
    }
  }
  return(out)
}

#' Conduct Differential Analysis with DESeq2.
#'
#' @param daobj Object created by DESeq2 or edgeR. Can be obtained through \code{Load2DDS}, \code{ParseGEORNA}, \code{ParseGEOPeak}.
#' @param group.key Column represents sample group information. Default: NULL (infer from the design of \code{daobj}).
#' @param ref.group Reference group name. When set NULL, select first element of groups. Default: NULL.
#' @param min.count A feature is considered to be detected if the corresponding number of read counts is > \code{min.count}. Default: 10.
#' @param data.type Input data type. Chosen from RNA, ChIP, ATAC. Default: RNA.
#' @param org.anno.list List contains OrgDB. Can be obtained through \code{PrepareOrgAnno}. Used for gene ID conversion. Default: NULL (skip gene ID conversion).
#' @param gene.type The gene name type of count matrix in \code{daobj}. For peak-related data, corresponding to the gene name type of second field (peak|(gene)|annoType).
#' Used for gene ID conversion. Valid values should be in \code{AnnotationDbi::columns(org.anno.list$OrgDB)}.
#' Possible values are ENSEMBL, ENTREZID, SYMBOL, GID. Default: "ENSEMBL".
#' @param target.gene.type Vector of target gene types (for gene ID conversion), should have overlaps with the columns of \code{org.anno.list$OrgDB}.
#' Default: c("ENSEMBL", "ENTREZID", "SYMBOL", "GENENAME", "GID").
#' @param peak.anno.key Peak location used to filter the differential analysis results, chosen from Promoter, 5' UTR, 3' UTR, Exon, Intron, Downstream, Distal Intergenic, All.
#' Used when \code{data.type} is ChIP, ATAC. Default: Promoter.
#' @param signif Significance criterion, chosen from padj, pvalue. Default: padj.
#' @param signif.threshold Significance threshold to get differentially expressed genes or accessible/binding peaks. Default: 0.05.
#' @param l2fc.threshold Log2 fold change threshold to get differentially expressed genes or accessible/binding peaks. Default: 1.
#'
#' @return List contains daobj, all differential analysis results, significant differential analysis results, up-regulated results, down-regulated results, and parameter list.
#' @importFrom magrittr %>%
#' @importFrom DEFormats as.DESeqDataSet
#' @importFrom DESeq2 counts DESeq results
#' @importFrom AnnotationDbi columns
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr distinct mutate select arrange desc
#' @importFrom clusterProfiler bitr
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotation
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
#' snon.dds <- Load2DDS(
#'   meta.file = meta.file, group.key = "condition", count.file = count.file,
#'   count.folder = NULL, return.dds = TRUE
#' )
#' # quality control on count matrix
#' CountQC(daobj = snon.dds, group.key = "condition", type = "cpm")
#' CountQC(daobj = snon.dds, group.key = "condition", type = "saturation")
#' # quality control on sample
#' SampleQC(daobj = snon.dds, transform.method = "rlog", group.key = "condition")
#' # PCA, outlier detection, and batch correction
#' pca.list <- QCPCA(
#'   daobj = snon.dds, var.feature.num = NULL, remove.sample = NULL, transform.method = "rlog",
#'   outlier.detection = TRUE, rpca.method = "PcaGrid", group.key = "condition"
#' )
#' # differential analysis
#' da.list <- ConductDA(pca.list$daobj,
#'   ref.group = "WT", min.count = 10,
#'   org.anno.list = mmu.anno.list, gene.type = "ENSEMBL",
#'   signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0.3
#' )
#' # all differential analysis results
#' da.list$AllResults
#' # significant differential analysis results
#' da.list$SigResults
#' # up-regulated results
#' da.list$UpSigResults
#' # down-regulated results
#' da.list$DownSigResults
ConductDA <- function(daobj, group.key = NULL, ref.group = NULL, min.count = 10, data.type = c("RNA", "ChIP", "ATAC"),
                      org.anno.list = NULL, gene.type = "ENSEMBL", target.gene.type = c("ENSEMBL", "ENTREZID", "SYMBOL", "GENENAME", "GID"),
                      peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All"),
                      signif = "padj", signif.threshold = 0.05, l2fc.threshold = 1) {
  # check parameters
  data.type <- match.arg(arg = data.type)
  peak.anno.key <- match.arg(arg = peak.anno.key)

  # identify analysis method
  if (class(daobj) == "DGEList") {
    message("The daobj is from edgeR (DGEList), convert to DESeq2 (DESeqDataSet) now!")
    # convert to DESeqDataSet
    daobj <- DEFormats::as.DESeqDataSet(daobj)
  } else if (class(daobj) == "DESeqDataSet") {
    message("The daobj is from DESeq2 (DESeqDataSet)!")
  } else {
    stop("Input object is either DESeq2 or edgeR results!")
  }

  # filter with counts and save results to dds
  message("Raw gene number: ", nrow(daobj))
  keep.genes <- rowSums(DESeq2::counts(daobj, normalized = FALSE)) >= min.count
  daobj <- daobj[keep.genes, ]
  message("Gene number after filtered with counts bigger than ", min.count, " : ", nrow(daobj))

  # get metadata
  meta.info <- daobj@colData %>% as.data.frame()
  # get group key
  if (is.null(group.key)) {
    dsg.vec <- daobj@design %>% as.character()
    dsg <- setdiff(dsg.vec, "~")[1]
    if (!(dsg %in% colnames(meta.info))) {
      stop("The group.key is NULL and the inferred group.key from design of daobj is invalid: ", dsg, ". Valid values: ", paste(colnames(meta.info), collapse = ", "))
    } else {
      message("The group.key is NULL, infer from design of daobj: ", dsg)
      group.key <- dsg
    }
  }
  groups <- unique(as.character(meta.info[, group.key]))
  if (length(groups) > 2) {
    stop("The group.key: ", group.key, " contains more than two categories: ", paste(groups, collapse = ", "), ". Please modify meta.file and re-run Load2DDS!")
  }
  if (is.null(ref.group)) {
    ref.group <- groups[1]
  } else if (!ref.group %in% groups) {
    stop("The ref.group you provided is not in ", paste(groups, collapse = ", "))
  }
  treat.group <- setdiff(groups, ref.group)
  # conduct differential expression analysis
  daobj <- DESeq2::DESeq(daobj)
  # extract results
  dds.results <- DESeq2::results(daobj, contrast = c(group.key, treat.group, ref.group))
  dds.results.ordered <- dds.results[order(dds.results$log2FoldChange, decreasing = TRUE), ]

  # gene ID conversion
  if (is.null(org.anno.list)) {
    message("The org.anno.list is NULL, skip gene ID conversion!")
  } else {
    org.anno.names <- names(org.anno.list)
    common.anno.names <- intersect(org.anno.names, c("OrgDB"))
    if (length(common.anno.names) != 1) {
      warning("The required OrgDB is not in org.anno.list, please check (use PrepareOrgAnno to generate org.anno.list). Skip gene ID conversion!")
    } else {
      message("Conduct Gene ID Conversion!")
      dds.results.ordered <- IDConversion(
        df = dds.results.ordered, gene.type = gene.type, org.anno.list = org.anno.list,
        data.type = data.type, target.gene.type = target.gene.type
      )
    }
  }
  # change rownames
  if (data.type != "RNA") {
    # filter region
    dds.results.ordered <- as.data.frame(dds.results.ordered) %>%
      tibble::rownames_to_column(var = "Peak") %>%
      dplyr::mutate(PeakRegion = gsub(pattern = ".*\\|.*\\|(.*)", replacement = "\\1", x = Peak))
    if (peak.anno.key == "All") {
      dds.results.ordered <- dds.results.ordered
    } else {
      anno.key.named <- c("P", "5U", "3U", "E", "I", "D", "DI")
      names(anno.key.named) <- c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic")
      dds.results.ordered <- dds.results.ordered[dds.results.ordered$PeakRegion == anno.key.named[peak.anno.key], ]
    }
    dds.results.ordered$PeakRegion <- NULL
    rownames(dds.results.ordered) <- dds.results.ordered$Peak
    dds.results.ordered$Peak <- NULL
    dds.results.selected <- as.data.frame(dds.results.ordered) %>% tibble::rownames_to_column(var = "Peak")
  } else {
    dds.results.selected <- as.data.frame(dds.results.ordered) %>% tibble::rownames_to_column(var = "Gene")
  }
  # remove na value in selected columns
  dds.results.selected <- dds.results.selected[!is.na(dds.results.selected[signif]), ]
  dds.results.selected <- dds.results.selected[!is.na(dds.results.selected["log2FoldChange"]), ]
  dds.results.sig <- dds.results.selected[dds.results.selected[signif] < signif.threshold & abs(dds.results.selected["log2FoldChange"]) > l2fc.threshold, ]
  # distinguish up and down regulated genes
  dds.results.upsig <- dds.results.sig[dds.results.sig$log2FoldChange > 0, ]
  dds.results.downsig <- dds.results.sig[dds.results.sig$log2FoldChange < 0, ]
  # get parameter list
  para.list <- list(
    group.key = group.key, ref.group = ref.group, min.count = min.count, data.type = data.type,
    gene.type = gene.type, org.anno.list = org.anno.list, target.gene.type = target.gene.type,
    peak.anno.key = peak.anno.key, signif = signif, signif.threshold = signif.threshold,
    l2fc.threshold = l2fc.threshold
  )

  # return
  return(list(
    daobj = daobj, AllResults = dds.results.ordered, SigResults = dds.results.sig,
    UpSigResults = dds.results.upsig, DownSigResults = dds.results.downsig, paras = para.list
  ))
}
