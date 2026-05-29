#' One-command Wrapper for Quality Control, Principal Component Analysis, Differential Analysis, Functional Enrichment Analysis, Gene Set Enrichment Analysis.
#'
#' @param meta.file File contains sample metadata (rownames: sample).
#' @param group.key Column in \code{meta.file} that represents sample group information. Default: NULL (the first column).
#' @param ref.group Reference group name. When set NULL, select first element of groups. Default: NULL.
#' @param batch Batch column to conduct batch correction. Default value is NULL (no batch correction).
#' @param count.file File contains count matrix of all samples, the colnames should be consistent with rownames of \code{meta.file}
#' (for count matrix file from featureCounts, delete the command line starting with #).
#' If provided, use this instead of \code{count.folder}. Default: NULL.
#' @param count.folder Folder contains sample count matrix files. The names of count matrix file should be consistent with rownames of \code{meta.file}.
#' Default: NULL. \code{count.file} and \code{count.folder} cannot be NULL at the same time.
#' @param count.source The source of count file, chosen from htseq-count, featureCounts, STAR. Default: htseq-count.
#' @param count.col The column index used when \code{count.source} is STAR. 2: counts for unstranded RNA-seq;
#' 3: counts for the 1st read strand aligned with RNA (htseq-count option -s yes);
#' 4: counts for the 2nd read strand aligned with RNA (htseq-count option -s reverse). Default: 2.
#' @param min.count A feature is considered to be detected if the corresponding number of read counts is > \code{min.count}. Default: 10.
#' @param out.folder Folder to save all results. Default: NULL (current wording directory).
#' @param data.type Input data type, choose from RNA, ChIP, ATAC. Default: RNA.
#' @param peak.anno.key Peak location, chosen from "Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic","All".
#' Used when \code{data.type} is ChIP, ATAC. Default: "Promoter".
#' @param transform.method Data transformation methods, chosen from rlog, vst and ntd. Default: rlog.
#' @param outlier.detection Logical value. If TRUE, conduct outlier detection with robust PCA.
#' @param rpca.method Robust PCA method, chosen from \code{\link{PcaGrid}}, \code{\link{PcaHubert}}. Used when \code{outlier.detection} is TRUE. Default: PcaGrid.
#' @param k Number of principal components to compute, for \code{\link{PcaGrid}}, \code{\link{PcaHubert}}. Used when \code{outlier.detection} is TRUE. Default: 2.
#' @param enrich.loading.pc Specify PC to conduct enrichment analysis. Default: 1:5.
#' @param enrich.loading.gene Specify gene number of PC to conduct enrichment analysis. Default: 200.
#' @param gene.type Gene name type. Chosen from ENSEMBL, ENTREZID,SYMBOL. Default: ENSEMBL.
#' @param org.db Organism database. Default: org.Mm.eg.db.
#' @param organism Supported organism listed in 'http://www.genome.jp/kegg/catalog/org_list.html'. Default: mmu.
#' @param signif Significance criterion, chosen from padj, pvalue. Default: padj.
#' @param signif.threshold Significance threshold to get differentially expressed genes or accessible/binding peaks. Default: 0.05.
#' @param l2fc.threshold Log2 fold change threshold to get differentially expressed genes or accessible/binding peaks. Default: 1.
#' @param gene.sets Gene sets information, containing two columns: gs_name, entrez_gene.
#' If provided, use this instead of \code{gmt.file}. Default: NULL.
#' @param gmt.file Gene Matrix Transposed file format. If \code{gene.sets} and \code{gmt.file} are both NULL, skip GSEA. Default: NULL.
#'
#' @return List contains quality control, principal component analysis, differential analysis results.
#' All results (quality control, principal component analysis, differential analysis results, functional enrichment analysis, gene set enrichment analysis are stored under \code{out.folder}.)
#' @importFrom tools file_ext
#' @importFrom readxl read_excel
#' @importFrom magrittr %>%
#' @importFrom data.table fread
#' @importFrom stats as.formula dist cor prcomp na.omit
#' @importFrom tibble rownames_to_column column_to_rownames deframe
#' @import ggplot2
#' @importFrom reshape2 melt
#' @importFrom purrr set_names
#' @importFrom scales comma
#' @importFrom grDevices colorRampPalette pdf dev.off
#' @importFrom RColorBrewer brewer.pal
#' @importFrom NOISeq readData dat
#' @importFrom ComplexHeatmap pheatmap draw
#' @importFrom ggplotify as.ggplot
#' @importFrom grid grid.grabExpr
#' @importFrom cowplot plot_grid
#' @importFrom SummarizedExperiment colData assay
#' @importFrom matrixStats rowVars
#' @importFrom DESeq2 rlog vst normTransform counts DESeqDataSetFromMatrix DESeq results DESeqDataSetFromHTSeqCount estimateSizeFactors
#' @importFrom PCAtools biplot
#' @importFrom sva ComBat_seq
#' @importFrom rrcov PcaGrid PcaHubert
#' @importFrom ggrepel geom_text_repel
#' @importFrom BiocManager install
#' @importFrom tidyr separate drop_na
#' @importFrom rlang .data
#' @importFrom DEFormats as.DESeqDataSet as.DGEList
#' @importFrom edgeR calcNormFactors cpm rpkm
#' @importFrom GenomicFeatures makeTxDbFromGFF exonsBy
#' @importFrom GenomicRanges reduce width
#' @importFrom utils read.table write.table write.csv
#' @importFrom dplyr select mutate case_when mutate_at filter distinct group_by top_n arrange desc
#' @import clusterProfiler
#' @importFrom enrichplot dotplot
#' @importFrom stringr str_wrap
#' @importFrom patchwork wrap_plots
#' @export
#'
#' @examples
#' # library(DESeq2)
#' # library(DEbPeak)
#' # count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' # meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
#' # gmt.file <- system.file("extdata", "m5.go.bp.v2022.1.Mm.entrez.gmt", package = "DEbPeak")
#' # snon.res = ConductDESeq2(meta.file = meta.file, group.key = "condition", ref.group = "WT",
#' #                          count.file = count.file, count.source = "htseq-count",
#' #                          out.folder = "F:/dev/DEbPeak_related/test/ConductDESeq2",
#' #                          gene.type = "ENSEMBL", org.db = "org.Mm.eg.db", organism = "mmu",
#' #                          signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0.3,
#' #                          gmt.file = gmt.file)
#' # # explore the results --- PCA
#' # pca.plots=PCABasic(snon.res$PCA$PCAInfo,colby="condition",legend.pos = "right")
#' # # distribution of explained variance across principal components
#' # pca.plots$scree
#' # # PC vs PC plot
#' # pca.plots$biplot
#' # # multiple PC vs PC plot
#' # pca.plots$pairs
#' # # explore the results --- Differential Analysis
#' # VolcanoPlot(deres = snon.res$DA$AllResults, signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0.3)
#' # MAPlot(deres = snon.res$DA$AllResults, signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0.3)
#' # RankPlot(deres = snon.res$DA$AllResults, signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0.3)
#' # ScatterPlot(
#' #   deobj = snon.res$DA$deobj, deres = snon.res$DA$AllResults, group.key = "condition", ref.group = "WT",
#' #   signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0.3
#' # )
#' # GenePlot(
#' #   deobj = snon.res$DA$deobj, deres = snon.res$DA$AllResults, group.key = "condition", ref.group = "WT",
#' #   signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0.3
#' # )
#' # DEHeatmap(
#' #   deobj = snon.res$DA$deobj, deres = snon.res$DA$AllResults, group.key = "condition", ref.group = "WT",
#' #   signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0.3
#' # )
ConductDESeq2 <- function(meta.file, group.key = NULL, ref.group = NULL, batch = NULL,
                          count.file = NULL, count.folder = NULL, count.source = c("htseq-count", "featureCounts", "STAR"), count.col = 2, min.count = 10,
                          out.folder = NULL, data.type = c("RNA", "ChIP", "ATAC"),
                          peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All"),
                          transform.method = c("rlog", "vst", "ntd"),
                          outlier.detection = TRUE, rpca.method = c("PcaGrid", "PcaHubert"), k = 2,
                          enrich.loading.pc = 1:5, enrich.loading.gene = 200,
                          gene.type = c("ENSEMBL", "ENTREZID", "SYMBOL"),
                          org.db = "org.Mm.eg.db", organism = "mmu",
                          signif = "padj", signif.threshold = 0.05, l2fc.threshold = 1,
                          gmt.file = NULL, gene.sets = NULL) {
  # check parameters
  count.source <- match.arg(arg = count.source)
  data.type <- match.arg(arg = data.type)
  peak.anno.key <- match.arg(arg = peak.anno.key)
  transform.method <- match.arg(arg = transform.method)
  rpca.method <- match.arg(arg = rpca.method)
  gene.type <- match.arg(arg = gene.type)

  # load count matrix to DESeqDataSet
  raw.dds <- Load2DDS(
    meta.file = meta.file, group.key = group.key, count.file = count.file, count.folder = count.folder,
    count.source = count.source, count.col = count.col, return.dds = TRUE
  )
  # set output folder
  if (is.null(out.folder)) {
    out.folder <- getwd()
  }

  # quality control on count matrix (raw dds)
  qc.out.folder <- file.path(out.folder, "1.QualityControl")
  dir.create(qc.out.folder, showWarnings = FALSE, recursive = TRUE)
  message("Conduct Quality Control on Count Matrix!")
  cpm.plot <- CountQC(deobj = raw.dds, group.key = group.key, type = "cpm")
  saturation.plot <- CountQC(deobj = raw.dds, group.key = group.key, type = "saturation", ndepth = 6, min.count = min.count)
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
  sample.correlation.plot <- SampleQC(deobj = dds, transform.method = transform.method, anno.key = group.key)
  grDevices::pdf(file.path(qc.out.folder, "SampleQC_ED_PCC.pdf"), width = 20, height = 10)
  print(sample.correlation.plot)
  grDevices::dev.off()

  # conduct PCA analysis
  message("Conduct PCA analysis (you can explore the PCA results with function PCABasic, LoadingPlot, and PCA3D)!")
  pca.results <- QCPCA(
    deobj = dds, var.genes = NULL, colby = group.key, transform.method = transform.method, batch = batch, raw.deobj = raw.dds, min.count = min.count,
    outlier.detection = outlier.detection, rpca.method = rpca.method, k = k
  )
  dds <- pca.results$deobj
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
  if (!require(org.db, quietly = TRUE, character.only = TRUE)) {
    message("Install org.db : ", org.db)
    BiocManager::install(org.db)
  }
  suppressWarnings(suppressMessages(library(org.db, character.only = TRUE)))
  # PC loading gene enrichment analysis
  message("Conduct Functional Enrichment on PC Loading genes!")
  pc.loading.gene.df <- ExportPCGenes(pca.info,
    data.type = data.type, peak.anno.key = peak.anno.key,
    pc = enrich.loading.pc, gene.num = enrich.loading.gene
  )
  # prepare genes for ChIP-seq and ATAC-seq
  if (data.type != "RNA") {
    pc.loading.gene.df$Gene <- gsub(pattern = ".*\\|(.*)\\|.*", replacement = "\\1", x = pc.loading.gene.df$Gene)
  }
  for (pc in paste0("PC", enrich.loading.pc)) {
    pc.gene.df <- pc.loading.gene.df[pc.loading.gene.df["PC"] == pc, ]
    # on PC positive genes
    pc.positive.genes <- pc.gene.df[pc.gene.df["Type"] == "Positive", "Gene"]
    pc.positive.folder <- file.path(pca.out.folder, pc, "Positive")
    dir.create(pc.positive.folder, showWarnings = FALSE, recursive = TRUE)
    SingleFE(
      genes = pc.positive.genes, out.folder = pc.positive.folder, regulation = paste0(pc, "_Positive"),
      gene.type = gene.type, enrich.type = "ALL", go.type = "ALL", enrich.pvalue = 0.05,
      enrich.qvalue = 0.2, org.db = org.db, organism = organism, padj.method = "BH",
      show.term = 15, str.width = 30
    )
    # on PC negative genes
    pc.negative.genes <- pc.gene.df[pc.gene.df["Type"] == "Negative", "Gene"]
    pc.negative.folder <- file.path(pca.out.folder, pc, "Negative")
    dir.create(pc.negative.folder, showWarnings = FALSE, recursive = TRUE)
    SingleFE(
      genes = pc.negative.genes, out.folder = pc.negative.folder, regulation = paste0(pc, "_Negative"),
      gene.type = gene.type, enrich.type = "ALL", go.type = "ALL", enrich.pvalue = 0.05,
      enrich.qvalue = 0.2, org.db = org.db, organism = organism, padj.method = "BH",
      show.term = 15, str.width = 30
    )
  }

  message("Conduct Differential Analysis (you can explore the DA results with function VolcanoPlot, ScatterPlot, MAPlot, RankPlot, GenePlot, and DEHeatmap.)!")
  da.list <- ConductDA(
    deobj = dds, group.key = group.key, ref.group = ref.group, min.count = min.count, data.type = data.type,
    gene.type = gene.type, org.db = org.db, peak.anno.key = peak.anno.key,
    signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold
  )
  dds <- da.list$deobj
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
  message("Export Log2 DESeq2 Normalized Count Matrix (you can change the normalization method (DESeq2, TMM, CPM, RPKM, TPM) via function NormalizedCount)!")
  normalized.counts <- NormalizedCount(deobj = dds, gtf.file = NULL, norm.type = "DESeq2")
  normalized.counts <- as.matrix(log2(normalized.counts + 1))
  utils::write.csv(as.data.frame(normalized.counts),
    file = file.path(deg.results.folder, "normalized_counts.csv")
  )

  message("Conduct Functional Enrichment Analysis!")
  # create output folder
  fe.results.folder <- file.path(out.folder, "4.FunctionalEnrichment")
  dir.create(fe.results.folder, showWarnings = FALSE, recursive = TRUE)
  ConductFE(
    deres = da.list$AllResults, out.folder = fe.results.folder, data.type = data.type, peak.anno.key = peak.anno.key,
    signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold,
    gene.key = NULL, gene.type = gene.type, enrich.type = "ALL", go.type = "ALL", enrich.pvalue = 0.05,
    enrich.qvalue = 0.2, org.db = org.db, organism = organism, padj.method = "BH", show.term = 15, str.width = 30
  )
  if (is.null(gmt.file) && is.null(gene.sets)) {
    message("gmt.file and gene.sets are both NULL, skip gene set enrichment analysis!")
  } else {
    if (data.type != "RNA") {
      message("Gene Set Enrichment Analysis is not available for ChIP-seq or ATAC-seq data!")
    } else {
      message("Conduct Gene Set Enrichment Analysis!")
      # create output folder
      gsea.results.folder <- file.path(out.folder, "5.GSEA")
      dir.create(gsea.results.folder, showWarnings = FALSE, recursive = TRUE)
      ConductGSEA(
        deres = da.list$AllResults, gene.sets = gene.sets, gmt.file = gmt.file, out.folder = gsea.results.folder, gene.key = NULL, gene.type = gene.type,
        org.db = org.db, minGSSize = 10, maxGSSize = 500, pvalue = 0.05, padj.method = "BH"
      )
    }
  }
  message("All Analysis Done!")
  return(list(
    QC = qc.li, PCA = list(PCAInfo = pca.info, PCLoadingGene = pc.loading.gene.df),
    DA = list(
      rawdeobj = raw.dds, deobj = dds, AllResults = da.list$AllResults, SigResults = da.list$SigResults,
      UpSig = da.list$UpSigResults, DownSig = da.list$DownSigResults, NormCounts = normalized.counts
    )
  ))
}

#' Load Count Matrix and Metadata to DESeq2.
#'
#' @param meta.file File contains sample metadata (rownames: sample).
#' @param group.key Column in \code{meta.file} that represents sample group information. Default: NULL (the first column).
#' @param count.file File contains count matrix of all samples, the colnames should be consistent with rownames of \code{meta.file}
#' (for count matrix file from featureCounts, delete the command line starting with #).
#' If provided, use this instead of \code{count.folder}. Default: NULL.
#' @param count.folder Folder contains sample count matrix files. The names of count matrix file should be consistent with rownames of \code{meta.file}.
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
  meta.info <- read.table(file = meta.file, header = TRUE)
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
#' @param deobj Object created by DESeq2 or edgeR. Can be obtained through \code{Load2DDS}.
#' @param group.key Column represents sample group information. Default: NULL (infer from the design of \code{deobj}).
#' @param ref.group Reference group name. When set NULL, select first element of groups. Default: NULL.
#' @param min.count A feature is considered to be detected if the corresponding number of read counts is > \code{min.count}. Default: 10.
#' @param data.type Input data type, choose from RNA, ChIP, ATAC. Default: RNA.
#' @param gene.type Gene name type, used for ID conversion. Chosen from ENSEMBL, ENTREZID,SYMBOL. Default: ENSEMBL.
#' @param org.db Organism database, used for ID conversion. Default: org.Mm.eg.db.
#' @param peak.anno.key Peak location, chosen from "Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic","All".
#' Used when \code{data.type} is ChIP, ATAC. Default: "Promoter".
#' @param signif Significance criterion, chosen from padj, pvalue. Default: padj.
#' @param signif.threshold Significance threshold to get differentially expressed genes or accessible/binding peaks. Default: 0.05.
#' @param l2fc.threshold Log2 fold change threshold to get differentially expressed genes or accessible/binding peaks. Default: 1.
#'
#' @return List contains deobj, all differential analysis results, significant differential analysis results, up-regulated results, down-regulated results.
#' @importFrom magrittr %>%
#' @importFrom DEFormats as.DESeqDataSet
#' @importFrom DESeq2 counts DESeq results
#' @importFrom BiocManager install
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr distinct mutate select arrange desc
#' @importFrom clusterProfiler bitr
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' library(DESeq2)
#' library(DEbPeak)
#' count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
#' snon.dds <- Load2DDS(
#'   meta.file = meta.file, group.key = "condition", count.file = count.file,
#'   count.folder = NULL, return.dds = TRUE
#' )
#' # quality control on count matrix
#' CountQC(deobj = snon.dds, group.key = "condition", type = "cpm")
#' CountQC(deobj = snon.dds, group.key = "condition", type = "saturation")
#' # quality control on sample
#' SampleQC(deobj = snon.dds, transform.method = "rlog", anno.key = "condition")
#' # PCA, outlier detection, and batch correction
#' pca.list <- QCPCA(
#'   deobj = snon.dds, var.genes = NULL, remove.sample = NULL, transform.method = "rlog",
#'   outlier.detection = TRUE, rpca.method = "PcaGrid", colby = "condition"
#' )
#' # differential analysis
#' da.list <- ConductDA(pca.list$deobj,
#'   ref.group = "WT", min.count = 10,
#'   gene.type = "ENSEMBL", org.db = "org.Mm.eg.db",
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
ConductDA <- function(deobj, group.key = NULL, ref.group = NULL, min.count = 10, data.type = c("RNA", "ChIP", "ATAC"),
                      gene.type = c("ENSEMBL", "ENTREZID", "SYMBOL"), org.db = "org.Mm.eg.db",
                      peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All"),
                      signif = "padj", signif.threshold = 0.05, l2fc.threshold = 1) {
  # check parameters
  data.type <- match.arg(arg = data.type)
  peak.anno.key <- match.arg(arg = peak.anno.key)
  gene.type <- match.arg(arg = gene.type)

  # identify analysis method
  if (class(deobj) == "DGEList") {
    message("The deobj is from edgeR (DGEList), convert to DESeq2 (DESeqDataSet) now!")
    # convert to DESeqDataSet
    deobj <- DEFormats::as.DESeqDataSet(deobj)
  } else if (class(deobj) == "DESeqDataSet") {
    message("The deobj is from DESeq2 (DESeqDataSet)!")
  } else {
    stop("Input object is either DESeq2 or edgeR results!")
  }

  # filter with counts and save results to dds
  message("Raw gene number: ", nrow(deobj))
  keep.genes <- rowSums(DESeq2::counts(deobj, normalized = FALSE)) >= min.count
  deobj <- deobj[keep.genes, ]
  message("Gene number after filtered with counts bigger than ", min.count, " : ", nrow(deobj))

  # get metadata
  meta.info <- deobj@colData %>% as.data.frame()
  # get group key
  if (is.null(group.key)) {
    dsg.vec <- deobj@design %>% as.character()
    dsg <- setdiff(dsg.vec, "~")[1]
    if (!(dsg %in% colnames(meta.info))) {
      stop("group.key is NULL and the inferred group.key from design of deobj is invalid: ", dsg)
    } else {
      message("group.key is NULL, infer from design of deobj: ", dsg)
      group.key <- dsg
    }
  }
  groups <- unique(as.character(meta.info[, group.key]))
  if (is.null(ref.group)) {
    ref.group <- groups[1]
  } else if (!ref.group %in% groups) {
    stop(paste0("ref.group you provided is not in ", groups))
  }
  treat.group <- setdiff(groups, ref.group)
  # conduct differential expression analysis
  deobj <- DESeq2::DESeq(deobj)
  # extract results
  dds.results <- DESeq2::results(deobj, contrast = c(group.key, treat.group, ref.group))
  dds.results.ordered <- dds.results[order(dds.results$log2FoldChange, decreasing = TRUE), ]

  message("Conduct Gene ID Conversion!")
  # prepare org db
  if (!require(org.db, quietly = TRUE, character.only = TRUE)) {
    message("Install org.db : ", org.db)
    BiocManager::install(org.db)
  }
  suppressWarnings(suppressMessages(library(org.db, character.only = TRUE)))
  if (data.type != "RNA") {
    dds.results.ordered <- IDConversionPeak(deres = dds.results.ordered, org.db = org.db, gene.map = NULL)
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
    dds.results.ordered <- IDConversion(deres = dds.results.ordered, gene.type = gene.type, org.db = org.db, gene.map = NULL)
    dds.results.selected <- as.data.frame(dds.results.ordered) %>% tibble::rownames_to_column(var = "Gene")
  }
  # remove na value in selected columns
  dds.results.selected <- dds.results.selected[!is.na(dds.results.selected[signif]), ]
  dds.results.selected <- dds.results.selected[!is.na(dds.results.selected["log2FoldChange"]), ]
  dds.results.sig <- dds.results.selected[dds.results.selected[signif] <= signif.threshold & abs(dds.results.selected["log2FoldChange"]) >= l2fc.threshold, ]
  # distinguish up and down regulated genes
  dds.results.upsig <- dds.results.sig[dds.results.sig$log2FoldChange > 0, ]
  dds.results.downsig <- dds.results.sig[dds.results.sig$log2FoldChange < 0, ]
  # return
  return(list(deobj = deobj, AllResults = dds.results.ordered, SigResults = dds.results.sig, UpSigResults = dds.results.upsig, DownSigResults = dds.results.downsig))
}
