#' Preprocess for Inferring Gene Regulatory Network.
#'
#' @param meta.file File contains sample metadata (rownames: sample, tab separated).
#' @param group.key Column in \code{meta.file} that represents sample group information. Default: NULL (the first column).
#' @param count.file File contains count matrix of all samples, the colnames should be consistent with rownames of \code{meta.file}
#' (for count matrix file from featureCounts, delete the command line starting with #).
#' If provided, use this instead of \code{count.folder}. Default: NULL.
#' @param count.folder Folder contains sample count matrix files. The names of count matrix file should be consistent with rownames of \code{meta.file}.
#' Default: NULL. \code{count.file} and \code{count.folder} cannot be NULL at the same time.
#' @param count.type The type of count matrix, chosen from raw, normalized. Default: raw.
#' When using normalized count matrix, skip quality control steps, only perform filtering.
#' @param count.source The source of count file, chosen from htseq-count, featureCounts, STAR. Default: htseq-count.
#' @param count.col The column index used when \code{count.source} is STAR. 2: counts for unstranded RNA-seq;
#' 3: counts for the 1st read strand aligned with RNA (htseq-count option -s yes);
#' 4: counts for the 2nd read strand aligned with RNA (htseq-count option -s reverse). Default: 2.
#' @param remove.sample Sample(s) to remove. Default: NULL.
#' @param outlier.detection Logical value, whether to conduct outlier detection with robust PCA. Default: TRUE.
#' @param rpca.method Robust PCA method, chosen from \code{\link{PcaGrid}}, \code{\link{PcaHubert}}. Used when \code{count.type} is raw and \code{outlier.detection} is TRUE. Default: PcaGrid.
#' @param rpca.pc.num Number of principal components to compute, for \code{\link{PcaGrid}}, \code{\link{PcaHubert}}. Used when \code{count.type} is raw and \code{outlier.detection} is TRUE. Default: 2.
#' @param batch Column in \code{meta.file} that represents batch information. Used when \code{count.type} is raw. Default value is NULL (do not conduct batch correction).
#' @param gene.count.filter Filter genes with total number of counts smaller than this value. Default: 0 (no filtering).
#' @param transform.method Data transformation methods, chosen from rlog, vst and ntd. Used when \code{count.type} is raw. Default: rlog.
#' @param gene.frac.filter Filter genes expressed in less than this percent of samples. Default: 0.8 (value bigger than 1 means no filtering).
#' @param gene.var.filter Filter genes with low variance (bottom: \code{gene.var.filter} * 100%) across samples. Default: 0.5 (value bigger than 1 means no filtering).
#' @param sample.frac.filter Filter samples with less than this percent of expressed genes. Default: 0.5 (value bigger than 1 means no filtering).
#' @param return.raw Logical value, whether to return count matrix without transformation. Used when \code{count.type} is raw. Used when \code{count.type} is raw.
#' Default: FALSE (transformed count matrix by \code{transform.method}).
#'
#' @return If \code{count.type} is normalized, return filtered count matrix; else return list contains quality control plots (CPM, saturation, sample correlation, PCA) and
#' filtered count matrix (if \code{return.raw} is FALSE, transformed count matrix; else count matrix without transformation).
#' @importFrom magrittr %>%
#' @importFrom tools file_ext
#' @importFrom readxl read_excel
#' @importFrom data.table fread
#' @importFrom DESeq2 DESeqDataSetFromMatrix DESeqDataSetFromHTSeqCount counts rlog vst normTransform
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom ggplot2 ggplot aes geom_line aes_string geom_point theme_classic theme element_line element_blank geom_segment scale_y_continuous scale_color_manual labs geom_bar geom_hline geom_vline scale_fill_manual geom_text theme_bw element_text coord_fixed margin arrow alpha
#' @importFrom reshape2 melt
#' @importFrom purrr set_names
#' @importFrom dplyr arrange select
#' @importFrom scales comma
#' @importFrom grDevices colorRampPalette
#' @importFrom RColorBrewer brewer.pal
#' @importFrom NOISeq readData dat
#' @importFrom DEFormats as.DESeqDataSet
#' @importFrom SummarizedExperiment colData assay
#' @importFrom stats as.formula dist cor prcomp
#' @importFrom ComplexHeatmap pheatmap draw
#' @importFrom ggplotify as.ggplot
#' @importFrom grid grid.grabExpr
#' @importFrom matrixStats rowVars
#' @importFrom sva ComBat_seq
#' @importFrom rrcov PcaGrid PcaHubert
#' @importFrom ggrepel geom_text_repel
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' # meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
#' # snon4grn <- PP4GRN(
#' #   meta.file = meta.file, group.key = "condition", count.file = count.file,
#' #   count.folder = NULL, count.type = "raw", gene.count.filter = 10,
#' #   transform.method = "vst", gene.frac.filter = 0.8,
#' #   gene.var.filter = 0.5, sample.frac.filter = 0.5
#' # )
PP4GRN <- function(meta.file, group.key = NULL, count.file = NULL, count.folder = NULL, count.type = c("raw", "normalized"),
                   count.source = c("htseq-count", "featureCounts", "STAR"), count.col = 2,
                   remove.sample = NULL, outlier.detection = TRUE, rpca.method = c("PcaGrid", "PcaHubert"), rpca.pc.num = 2, batch = NULL,
                   gene.count.filter = 0, transform.method = c("rlog", "vst", "ntd"), gene.frac.filter = 0.8,
                   gene.var.filter = 0.5, sample.frac.filter = 0.5, return.raw = FALSE) {
  # check parameters
  count.type <- match.arg(arg = count.type)
  count.source <- match.arg(arg = count.source)
  rpca.method <- match.arg(arg = rpca.method)
  transform.method <- match.arg(arg = transform.method)

  if (count.type == "normalized") {
    message("Skip quality control steps, only perform filtering.")
    # get count matrix
    load.list <- Load2DDS(
      meta.file = meta.file, group.key = group.key, count.file = count.file, count.folder = count.folder,
      count.source = count.source, count.col = count.col, return.dds = FALSE
    )
    count.mat <- load.list$mat
    # remove sample
    if (!is.null(remove.sample)) {
      message("Remove samples(s): ", paste0(remove.sample, collapse = ", "))
      valid.sample <- setdiff(colnames(count.mat), remove.sample)
      rmsample.cnt <- count.mat[, valid.sample]
    } else {
      rmsample.cnt <- count.mat
    }
    # filter gene by counts
    filterCount.cnt <- rmsample.cnt[rowSums(rmsample.cnt) >= gene.count.filter, ]
    message("Remove ", nrow(rmsample.cnt) - nrow(filterCount.cnt), " genes with total counts smaller than: ", gene.count.filter, ". Remain ", nrow(filterCount.cnt), " genes.")
    # filter gene by fraction
    if (gene.frac.filter > 1) {
      warning("The gene.frac.filter is bigger than 1, this will remove all genes, skip filtering genes based on gene expression ratio across samples!")
      filterFrac.cnt <- filterCount.cnt
    } else {
      filterCount.genes <- nrow(filterCount.cnt)
      filterFrac.cnt <- filterCount.cnt[rowSums(filterCount.cnt > 0) >= ceiling(gene.frac.filter * ncol(filterCount.cnt)), ]
      filterFrac.genes <- nrow(filterFrac.cnt)
      message("Remove ", filterCount.genes - filterFrac.genes, " genes expressed in less than: ", gene.frac.filter * 100, "% samples.", " Remain ", nrow(filterFrac.genes), " genes.")
    }
    # filter sample by fraction
    if (sample.frac.filter > 1) {
      warning("The sample.frac.filter is bigger than 1, this will remove all samples, skip filtering samples based on expressed gene ratio within sample!")
      filterSample.cnt <- filterFrac.cnt
    } else {
      filterFrac.samples <- ncol(filterFrac.cnt)
      filterSample.cnt <- filterFrac.cnt[, colSums(filterFrac.cnt > 0) >= ceiling(sample.frac.filter * nrow(filterFrac.cnt))]
      filterSample.samples <- ncol(filterSample.cnt)
      message("Remove ", filterFrac.samples - filterSample.samples, " samples with less than: ", sample.frac.filter * 100, "% expressed genes.", " Remain ", filterSample.samples, " samples.")
    }
    # filter gene variance
    if (gene.var.filter > 1) {
      warning("The gene.var.filter is bigger than 1, this will result in an error, skip filtering based on gene expression variance across samples!")
      filterVar.cnt <- filterSample.cnt
    } else {
      filterSample.genes <- nrow(filterSample.cnt)
      filterSample.gr <- apply(filterSample.cnt, 1, var)
      gr.threshold <- quantile(filterSample.gr, gene.var.filter)
      filterVar.cnt <- filterSample.cnt[filterSample.gr >= gr.threshold, ]
      filterVar.genes <- nrow(filterVar.cnt)
      message("Remove ", filterSample.genes - filterVar.genes, " genes with very low variance (bottom: ", gene.var.filter * 100, "%) across samples.", " Remain ", filterVar.genes, " genes.")
    }
    return(filterVar.cnt)
  } else {
    raw.dds <- Load2DDS(
      meta.file = meta.file, group.key = group.key, count.file = count.file, count.folder = count.folder,
      count.source = count.source, count.col = count.col, return.dds = TRUE
    )
    # quality control
    message("Conduct quality control on count matrix!")
    cpm.plot <- CountQC(daobj = raw.dds, group.key = group.key, type = "cpm")
    saturation.plot <- CountQC(daobj = raw.dds, group.key = group.key, type = "saturation", ndepth = 6, min.count = gene.count.filter)

    # filter with counts and save results to dds
    gc.keep.genes <- rowSums(DESeq2::counts(raw.dds, normalized = FALSE)) >= gene.count.filter
    dds <- raw.dds[gc.keep.genes, ]
    message("Remove ", nrow(raw.dds) - nrow(dds), " genes with total counts smaller than: ", gene.count.filter, ". Remain ", nrow(dds), " genes.")

    message("Conduct quality control on samples!")
    sample.correlation.plot <- SampleQC(daobj = dds, transform.method = transform.method, group.key = group.key)

    message("Conduct PCA analysis!")
    pca.results <- QCPCA(
      daobj = dds, var.feature.num = NULL, group.key = group.key, transform.method = transform.method,
      batch = batch, raw.daobj = raw.dds, min.count = gene.count.filter,
      outlier.detection = outlier.detection, rpca.method = rpca.method, rpca.pc.num = rpca.pc.num
    )
    dds <- pca.results$daobj
    pca.plot <- pca.results$plot

    # filter gene by fraction
    if (gene.frac.filter > 1) {
      warning("The gene.frac.filter is bigger than 1, this will remove all genes, skip filtering genes based on gene expression ratio across samples!")
      dds.rmgene <- dds
    } else {
      dds.cnt <- DESeq2::counts(dds, normalized = FALSE)
      dds.genes <- nrow(dds.cnt)
      keep.genes <- rowSums(dds.cnt > 0) >= ceiling(gene.frac.filter * ncol(dds.cnt))
      dds.rmgene <- dds[keep.genes, ]
      final.genes <- nrow(dds.rmgene)
      message("Remove ", dds.genes - final.genes, " genes expressed in less than: ", gene.frac.filter * 100, "% samples.", " Remain ", final.genes, " genes.")
    }
    # filter sample by fraction
    if (sample.frac.filter > 1) {
      warning("The sample.frac.filter is bigger than 1, this will remove all samples, skip filtering samples based on expressed gene ratio within sample!")
      dds.rmsample <- dds.rmgene
    } else {
      rmgene.cnt <- DESeq2::counts(dds.rmgene, normalized = FALSE)
      rmgene.samples <- ncol(rmgene.cnt)
      keep.samples <- colSums(rmgene.cnt > 0) >= ceiling(sample.frac.filter * nrow(rmgene.cnt))
      dds.rmsample <- dds.rmgene[, keep.samples]
      final.samples <- ncol(dds.rmsample)
      message("Remove ", rmgene.samples - final.samples, " samples with less than: ", sample.frac.filter * 100, "% expressed genes.", " Remain ", final.samples, " samples.")
    }
    # normalization
    transform.data <- DataTrans(dds.rmsample, transform.method)
    transform.cnt <- SummarizedExperiment::assay(transform.data)
    # filter gene variance
    if (gene.var.filter > 1) {
      warning("The gene.var.filter is bigger than 1, this will result in an error, skip filtering based on gene expression variance across samples!")
      rmgr.cnt <- transform.cnt
    } else {
      rmsample.genes <- nrow(transform.cnt)
      rmgene.gr <- apply(transform.cnt, 1, var)
      gr.threshold <- quantile(rmgene.gr, gene.var.filter)
      rmgr.cnt <- transform.cnt[rmgene.gr >= gr.threshold, ]
      rmgr.genes <- nrow(rmgr.cnt)
      message("Remove ", rmsample.genes - rmgr.genes, " genes with very low variance (bottom: ", gene.var.filter * 100, "%) across samples.", " Remain ", rmgr.genes, " genes.")
    }
    # return data
    if (return.raw) {
      message("Return raw count matrix (without normalization)!")
      final.dds <- dds[rownames(rmgr.cnt), colnames(rmgr.cnt)]
      final.cnt <- DESeq2::counts(final.dds, normalized = FALSE)
      # out
      out <- list(CPM = cpm.plot, Saturation = saturation.plot, SampleCorrelation = sample.correlation.plot, PCA = pca.plot, mat = as.data.frame(final.cnt))
      return(out)
    } else {
      message("Return normalized count matrix!")
      out <- list(CPM = cpm.plot, Saturation = saturation.plot, SampleCorrelation = sample.correlation.plot, PCA = pca.plot, mat = as.data.frame(rmgr.cnt))
      return(out)
    }
  }
}

#' Infer Gene Regulatory Network with ARACNe-AP.
#'
#' @param count.mat Normalized count matrix (row: gene, col: sample). Can be obtained through \code{PP4GRN} with \code{return.raw = FALSE}.
#' @param regulators Vector contains transcription factors of interest. Default: NULL (rownames of \code{count.mat}).
#' @param java.path Path to Java executable file.
#' @param out.folder Output folder. Default: NULL (current wording directory).
#' @param mi.pvalue The p-value threshold for the MI to be significant. Default: "1E-8".
#' @param bootstrap.num The number of reproducible bootstraps. Default: 100.
#' @param consolidate.pvalue The p-value threshold for the Poisson test of edge significance in multi-bootstrap mode. Default: "0.05".
#' @param consolidate.correction Logical value, whether to perform Bonferroni correction when consolidating bootstraps. Default: TRUE.
#' @param threads The number of threads. Default: 4.
#'
#' @return Dataframe contains significant interactions.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom data.table fread
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # aracneap.grn =
#' #   RunARACNeAP(count.mat = crm.norm.mat, regulators = Human.TFs, method = "ARACNe-AP",
#' #               java.path = "/path/to/jre1.8.0_77/bin/java",
#' #               out.folder = "/path/to/CRM_2024/ARACNeAP",
#' #               mi.pvalue = "1E-8", # p-value threshold for the MI to be significant
#' #               bootstrap.num = 100, # bootstrap number
#' #               consolidate.pvalue = "0.05", # p-value threshold for the Poisson test of edge significance in multi-bootstrap mode
#' #               consolidate.correction = TRUE, # whether to perform Bonferroni correction
#' #               threads = 4 # number of threads
#' #   )
RunARACNeAP <- function(count.mat, regulators = NULL, java.path, out.folder = NULL, mi.pvalue = "1E-8", bootstrap.num = 100,
                        consolidate.pvalue = "0.05", consolidate.correction = TRUE, threads = 4) {
  # prepare regulator
  if (is.null(regulators)) {
    message("With regulators provided (ARACNe-AP), treat all genes as regulators.")
    regulators <- rownames(count.mat)
  }
  # prepare output folder
  if (is.null(out.folder)) {
    out.folder <- getwd()
  }
  # create output folder
  if (!dir.exists(out.folder)) {
    message(out.folder, " does not exist, create automatically!")
    dir.create(out.folder, recursive = TRUE)
  }
  # prepare files
  count.mat <- as.data.frame(count.mat) %>% tibble::rownames_to_column(var = "gene")
  write.table(x = count.mat, file = file.path(out.folder, "matrix.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(x = regulators, file = file.path(out.folder, "TF.txt"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  # step1: calculate a threshold for Mutual Information
  aracne.jar <- file.path(system.file("extdata", package = "DEbPeak"), "Aracne.jar")
  calc.threshold.cmd <- paste(
    java.path, "-Xmx5G -jar", aracne.jar, "-e", file.path(out.folder, "matrix.txt"), "-o", out.folder,
    "--tfs", file.path(out.folder, "TF.txt"), "--pvalue", mi.pvalue, "--seed 1 --calculateThreshold --threads", threads
  )
  # run command
  message(paste("Step1 calculate a threshold for mutual information: ", calc.threshold.cmd))
  calc.threshold.status <- system(calc.threshold.cmd, intern = TRUE)
  calc.threshold.status.code <- attr(calc.threshold.status, "status")
  if (!is.null(calc.threshold.status.code)) {
    stop("Error when calculating a threshold for mutual information!")
  } else {
    message("Run successfully on step1 calculate a threshold for mutual information.")
    # step2: Run ARACNe on bootstraps of the input matrix
    bs.cmd <- paste(
      paste0("for i in {1..", bootstrap.num, "};do"), java.path, "-Xmx5G -jar", aracne.jar, "-e", file.path(out.folder, "matrix.txt"), "-o", out.folder,
      "--tfs", file.path(out.folder, "TF.txt"), "--pvalue", mi.pvalue, "--seed", "${i}", "--threads", threads, ";done"
    )
    # run command
    message(paste("Step2 run ARACNe on bootstraps of the input matrix: ", bs.cmd))
    bs.status <- system(bs.cmd, intern = TRUE)
    bs.status.code <- attr(bs.status, "status")
    if (!is.null(bs.status.code)) {
      stop("Error when running ARACNe on bootstraps of the input matrix!")
    } else {
      message("Run successfully on step2 run ARACNe on bootstraps of the input matrix.")
      # step3: Consolidate, i.e. combine the bootstraps into a final network file
      consolidate.cmd <- paste(
        java.path, "-Xmx5G -jar", aracne.jar, "-o", out.folder,
        "--consolidate --threads", threads, "--consolidatepvalue", consolidate.pvalue
      )
      if (isFALSE(consolidate.correction)) {
        consolidate.cmd <- paste(consolidate.cmd, "--nobonferroni")
      }
      # run command
      message(paste("Step3 consolidate, i.e. combine the bootstraps into a final network file: ", consolidate.cmd))
      consolidate.status <- system(consolidate.cmd, intern = TRUE)
      consolidate.status.code <- attr(consolidate.status, "status")
      if (!is.null(consolidate.status.code)) {
        stop("Error when combining the bootstraps into a final network file!")
      } else {
        message("Run successfully on step3 consolidate, i.e. combine the bootstraps into a final network file.")
        net.txt <- file.path(out.folder, "network.txt")
        reg.df <- data.table::fread(net.txt) %>% as.data.frame()
        return(reg.df)
      }
    }
  }
}

#' Infer Gene Regulatory Network with GENIE3/ARACNe-AP/ARACNe.
#'
#' @param count.mat Count matrix (row: gene, col: sample).
#' Can be obtained through \code{PP4GRN}(for \code{GENIE3}, use \code{return.raw = TRUE}, for \code{ARACNe-AP/ARACNe}, use \code{return.raw = FALSE}).
#' @param regulators Vector contains transcription factors of interest. Default: NULL (rownames of \code{count.mat}).
#' @param method Method used, chosen from GENIE3, ARACNe-AP, ARACNe. Default: GENIE3.
#' @param eps Numeric value indicating the threshold used when removing an edge in triplet. See \code{\link{aracne}}. Used when \code{method} is ARACNe. Default: 0.
#' @param java.path Path to Java executable file. Used when \code{method} is ARACNe-AP. Default: NULL.
#' @param out.folder Output folder. Used when \code{method} is ARACNe-AP. Default: NULL (current wording directory).
#' @param mi.pvalue The p-value threshold for the MI to be significant. Used when \code{method} is ARACNe-AP. Default: "1E-8".
#' @param bootstrap.num The number of reproducible bootstraps. Used when \code{method} is ARACNe-AP. Default: 100.
#' @param consolidate.pvalue The p-value threshold for the Poisson test of edge significance in multi-bootstrap mode. Used when \code{method} is ARACNe-AP. Default: "0.05".
#' @param consolidate.correction Logical value, whether to perform Bonferroni correction when consolidating bootstraps. Used when \code{method} is ARACNe-AP. Default: TRUE.
#' @param threads The number of threads. Used when \code{method} is ARACNe-AP. Default: 4.
#' @param select.top Select top N (N > 1) or N% (0 < N < 1) interactions. Default: NULL (no filtering).
#' @param select.threshold The threshold used to select interactions. Default: 0.
#' @param ... Parameters for \code{\link{GENIE3}} when \code{method} is GENIE3 or \code{\link{build.mim}} when \code{method} is ARACNe.
#'
#' @return Dataframe contains significant interactions.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom data.table fread
#' @importFrom GENIE3 GENIE3 getLinkList
#' @importFrom minet build.mim aracne
#' @importFrom dplyr arrange slice_head desc
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # # GENIE3
#' # genie3.grn =
#' #   InferGRN(count.mat = crm.raw.mat,
#' #            regulators = Human.TFs, # TFs
#' #            method = "GENIE3", nCores = 4 # parameter for GENIE3
#' #   )
#' # ARACNe
#' # aracne.grn =
#' #   InferGRN(count.mat = crm.norm.mat, regulators = Human.TFs,
#' #            method = "ARACNe", eps = 0 # threshold used when removing the weakest edge of triplet
#' #   )
#' # ARACNe-AP
#' # aracneap.grn =
#' #   InferGRN(count.mat = crm.norm.mat, regulators = Human.TFs, method = "ARACNe-AP",
#' #            java.path = "/path/to/jre1.8.0_77/bin/java",
#' #            out.folder = "/path/to/CRM_2024/ARACNeAP",
#' #            mi.pvalue = "1E-8", # p-value threshold for the MI to be significant
#' #            bootstrap.num = 100, # bootstrap number
#' #            consolidate.pvalue = "0.05", # p-value threshold for the Poisson test of edge significance in multi-bootstrap mode
#' #            consolidate.correction = TRUE, # whether to perform Bonferroni correction
#' #            threads = 4 # number of threads
#' #   )
InferGRN <- function(count.mat, regulators = NULL, method = c("GENIE3", "ARACNe-AP", "ARACNe"), eps = 0, java.path = NULL,
                     out.folder = NULL, mi.pvalue = "1E-8", bootstrap.num = 100, consolidate.pvalue = "0.05", consolidate.correction = TRUE, threads = 4,
                     select.top = NULL, select.threshold = 0, ...) {
  # check parameters
  method <- match.arg(arg = method)
  # convert count.mat to matrix
  count.mat <- as.matrix(count.mat)
  # check regulators
  if (!is.null(regulators)) {
    all.genes <- rownames(count.mat)
    valid.regulators <- intersect(all.genes, regulators)
    invalid.regulators <- setdiff(regulators, valid.regulators)
    if (length(valid.regulators) > 0) {
      if (length(invalid.regulators) > 0) {
        message("Detect invalid regulators: ", paste0(invalid.regulators, collapse = ", "))
      }
      regulators <- valid.regulators
    } else {
      warning("No valid regulators detected, please check. Change regulators to NULL.")
      regulators <- NULL
    }
  }
  if (method == "GENIE3") {
    count.mat <- as.matrix(count.mat)
    weight.mat <- GENIE3::GENIE3(exprMatrix = count.mat, regulators = regulators, ...)
    reg.df <- GENIE3::getLinkList(weight.mat)
  } else if (method == "ARACNe-AP") {
    if (is.null(java.path)) {
      stop("Run ARACNe-AP requires java.path, please set!")
    }
    reg.df <- RunARACNeAP(
      count.mat = count.mat, regulators = regulators, java.path = java.path, out.folder = out.folder,
      mi.pvalue = mi.pvalue, bootstrap.num = bootstrap.num,
      consolidate.pvalue = consolidate.pvalue, consolidate.correction = consolidate.correction, threads = threads
    )
    reg.df <- reg.df[, c("Regulator", "Target", "MI")] %>% as.data.frame()
    colnames(reg.df) <- c("regulatoryGene", "targetGene", "weight")
  } else if (method == "ARACNe") {
    # build.mim: columns contain variables/features and rows contain outcomes/samples.
    mi.mat <- minet::build.mim(t(count.mat), ...)
    weight.mat <- minet::aracne(mi.mat, eps = eps)
    reg.df <- GENIE3::getLinkList(weight.mat)
    if (!is.null(regulators)) {
      reg.df <- reg.df[reg.df$regulatoryGene %in% regulators, ]
    }
  }
  # select top edges
  if (is.null(select.top)) {
    reg.df.filtered <- reg.df
  } else if (select.top < 1) {
    reg.df.filtered <- reg.df %>%
      dplyr::arrange(dplyr::desc(.data[["weight"]])) %>%
      dplyr::slice_head(prop = select.top)
    message("Select ", nrow(reg.df.filtered), " edges from ", nrow(reg.df), " total edges (", select.top * 100, "%).")
  } else if (select.top >= 1) {
    reg.df.filtered <- reg.df %>%
      dplyr::arrange(dplyr::desc(.data[["weight"]])) %>%
      dplyr::slice_head(n = select.top)
    message("Select ", nrow(reg.df.filtered), " edges from ", nrow(reg.df), " total edges.")
  } else {
    warning("Unknown select.top!")
    reg.df.filtered <- reg.df
  }
  # select edges with weight
  reg.df.final <- reg.df.filtered[reg.df.filtered$weight >= select.threshold, ]
  return(reg.df.final)
}

#' Visualize the GRN Result.
#'
#' @param grn.res GRN result. Can be obtained through \code{InferGRN}, \code{ExportWGCNANetwork$OutData$Module}, \code{MapPeak2Motif}.
#' @param method Method to get the \code{grn.res}, chosen from GENIE3, ARACNe-AP, ARACNe, WGCNA, MapMotif. Default: GENIE3.
#' @param subset.genes Genes/Peaks (TFs or targets) used to extract a subset of the network (A-B, C-D, B-C, setting subset.genes = "B" can get A-B and B-C).
#' Default: NULL.
#' @param weight.threshold The weight/MI/matchScore/correlation threshold used to filter the links. Default: 0.
#' @param tf.vec Vector contains TFs, used when \code{method} is WGCNA.
#' If provided, the TFs and targets will be distinguished by size (\code{node.size.vec}) and color (\code{node.color.vec}). Default: NULL.
#' @param show.labels Genes/Peaks to show. If NULL, do not show any labels. If TRUE, show all labels. Default: NULL.
#' @param layout The network layout, valid values are igraph::layout_randomly, igraph::layout_in_circle, igraph::layout_on_sphere, igraph::layout_with_drl,
#' igraph::layout_with_fr, igraph::layout_with_kk, igraph::layout_with_lgl, igraph::layout_as_tree, igraph::layout_nicely. Default: igraph::layout_with_fr.
#' @param edge.width The width of the edge. Default: 0.6.
#' @param edge.color The color of the edge. Default: black.
#' @param edge.alpha The alpha of the edge. Default: 1.
#' @param node.size.vec The size vector for TFs and targets. Default: c(5, 4).
#' @param node.color.vec The color vector for TFs and targets. Default: c("red", "blue").
#' @param node.alpha The alpha of the node color. Default: 1.
#' @param node.label.size The size of the node label. Default: 2.5.
#' @param node.label.color The color of the node label. Default: navy.
#' @param node.label.len The line length of the node label. Default: 0.5.
#'
#' @return A ggplot2 object.
#' @importFrom magrittr %>%
#' @importFrom igraph graph_from_data_frame simplify delete.vertices degree layout_with_fr as_data_frame
#' @importFrom ggnetwork ggnetwork geom_edges geom_nodes theme_blank geom_nodelabel_repel
#' @importFrom ggplot2 ggplot aes_string scale_color_manual unit scale_size_manual
#' @importFrom dplyr filter
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # library(igraph)
#' # # GENIE3
#' # GRNPlot(grn.res = genie3.grn, method = "GENIE3",
#' #         subset.genes = c("E2F1", "MYBL2", "FOXM1", "ZNF367"),
#' #         weight.threshold = quantile(genie3.grn$weight, 0.99),
#' #         show.labels = c("E2F1", "MYBL2", "FOXM1", "ZNF367"))
#' # # ARACNe
#' # GRNPlot(grn.res = aracne.grn, method = "ARACNe",
#' #         subset.genes = c("E2F1", "MYBL2", "FOXM1", "ZNF367"),
#' #         weight.threshold = 0,
#' #         show.labels = c("E2F1", "MYBL2", "FOXM1", "ZNF367"))
#' # # ARACNe-AP
#' # GRNPlot(grn.res = aracneap.grn, method = "ARACNe-AP",
#' #         subset.genes = c("E2F1", "MYBL2", "FOXM1", "ZNF367"),
#' #         weight.threshold = quantile(aracneap.grn$weight, 0.9),
#' #         show.labels = c("E2F1", "MYBL2", "FOXM1", "ZNF367"))
#' # # WGCNA
#' # GRNPlot(grn.res = igraph.res$OutData$MEbrown, method = "WGCNA",
#' #         layout = "igraph::layout_with_lgl",
#' #         subset.genes = c("E2F1", "MYBL2", "FOXM1", "ZNF367"),
#' #         weight.threshold = quantile(E(igraph.res$OutData$MEbrown)$weight, 0.95),
#' #         tf.vec = c("E2F1", "MYBL2", "FOXM1", "ZNF367"),
#' #         show.labels = c("E2F1", "MYBL2", "FOXM1", "ZNF367"))
#' # # MapMotif
#' # GRNPlot(grn.res = ets.runx.peaks,
#' #         method = "MapMotif",
#' #         show.labels = unique(ets.runx.peaks$motif))
GRNPlot <- function(grn.res, method = c("GENIE3", "ARACNe-AP", "ARACNe", "WGCNA", "MapMotif"),
                    subset.genes = NULL, weight.threshold = 0,
                    tf.vec = NULL, show.labels = NULL, layout = "igraph::layout_with_fr",
                    edge.width = 0.6, edge.color = "black", edge.alpha = 1,
                    node.size.vec = c(5, 4), node.color.vec = c("red", "blue"), node.alpha = 1,
                    node.label.size = 2.5, node.label.color = "navy", node.label.len = 0.5) {
  # check parameters
  method <- match.arg(arg = method)
  # preprocess
  if (method %in% c("GENIE3", "ARACNe-AP", "ARACNe", "MapMotif")) {
    if (method == "MapMotif") {
      # check columns
      CheckColumns(grn.res, c("name", "matchScore", "motif"))
      grn.res <- grn.res[, c("motif", "name", "matchScore")]
      colnames(grn.res) <- c("regulatoryGene", "targetGene", "weight")
    }
    # check columns
    CheckColumns(grn.res, c("regulatoryGene", "targetGene", "weight"))
    # subset the network
    if (!is.null(subset.genes)) {
      message("Filter network based on genes (either node): ", paste(subset.genes, collapse = ", "))
      grn.res.used <- grn.res[grn.res$regulatoryGene %in% subset.genes | grn.res$targetGene %in% subset.genes, ]
    } else {
      grn.res.used <- grn.res
    }
    # filter weight
    grn.res.used <- grn.res.used[grn.res.used$weight > weight.threshold, ]
    if (nrow(grn.res.used) == 0) {
      stop("There is no valid edges, please check subset.genes!")
    }
    # convert to graph
    set.seed(123)
    net.gr <- igraph::graph_from_data_frame(grn.res.used[, c("regulatoryGene", "targetGene", "weight")], directed = FALSE)
    net.gr <- igraph::simplify(net.gr, remove.multiple = TRUE, remove.loops = FALSE)
    # remove zero degree node
    net.gr <- igraph::delete.vertices(
      net.gr,
      which(igraph::degree(net.gr) == 0)
    )
    # prepare layout
    if (class(layout) == "character") {
      layout <- eval(parse(text = paste0(layout, "(net.gr)")))
    } else {
      warning("The layout in not character, use igraph::layout_with_fr instead!")
      layout <- igraph::layout_with_fr(net.gr)
    }
    # prepare dataframe
    net.gr.df <- ggnetwork::ggnetwork(net.gr, layout = layout, cell.jitter = 0)
    # get TFs and targets
    net.gr.df$Type <- ifelse(net.gr.df$name %in% grn.res$regulatoryGene, "TF", "Target")
    net.gr.df$Type <- factor(net.gr.df$Type, levels = c("TF", "Target"))
    if (length(node.size.vec) == 1) {
      warning("The length of node.size.vec is 1, TF and target are the same size!")
      node.size.vec <- rep(node.size.vec, 2)
    }
    names(node.size.vec) <- c("TF", "Target")
    if (length(node.color.vec) == 1) {
      warning("The length of node.color.vec is 1, TF and target are the same color!")
      node.color.vec <- rep(node.color.vec, 2)
    }
    names(node.color.vec) <- c("TF", "Target")
  } else {
    if (class(grn.res) != "igraph") {
      stop("For WGCNA, you should run ExportWGCNANetwork first (grn.res = export.res$OutData$MEblack)!")
    }
    grn.edges <- igraph::as_data_frame(grn.res, what = "edges")
    # subset the network
    if (!is.null(subset.genes)) {
      message("Filter network based on genes (either node): ", paste(subset.genes, collapse = ", "))
      grn.edges.used <- grn.edges[grn.edges$from %in% subset.genes | grn.edges$to %in% subset.genes, ]
    } else {
      grn.edges.used <- grn.edges
    }
    # filter weight
    grn.edges.used <- grn.edges.used[grn.edges.used$weight > weight.threshold, ]
    if (nrow(grn.edges.used) == 0) {
      stop("There is no valid edges, please check subset.tf and subset.target!")
    }
    # convert to graph
    set.seed(123)
    net.gr <- igraph::graph_from_data_frame(grn.edges.used[, c("from", "to", "weight")], directed = FALSE)
    net.gr <- igraph::simplify(net.gr, remove.multiple = TRUE, remove.loops = FALSE)
    # remove zero degree node
    net.gr <- igraph::delete.vertices(
      net.gr,
      which(igraph::degree(net.gr) == 0)
    )
    # prepare layout
    if (class(layout) == "character") {
      layout <- eval(parse(text = paste0(layout, "(net.gr)")))
    } else {
      warning("The layout in not character, use igraph::layout_with_fr instead!")
      layout <- igraph::layout_with_fr(net.gr)
    }
    # prepare dataframe
    net.gr.df <- ggnetwork::ggnetwork(net.gr, layout = layout, cell.jitter = 0)
    # prepare Type
    if (is.null(tf.vec)) {
      net.gr.df$Type <- "Target"
    } else {
      valid.tf.vec <- intersect(tf.vec, unique(net.gr.df$name))
      net.gr.df$Type <- ifelse(net.gr.df$name %in% valid.tf.vec, "TF", "Target")
      net.gr.df$Type <- factor(net.gr.df$Type, levels = c("TF", "Target"))
      if (length(node.size.vec) == 1) {
        warning("The length of node.size.vec is 1, TF and target are the same size!")
        node.size.vec <- rep(node.size.vec, 2)
      }
      names(node.size.vec) <- c("TF", "Target")
      if (length(node.color.vec) == 1) {
        warning("The length of node.color.vec is 1, TF and target are the same color!")
        node.color.vec <- rep(node.color.vec, 2)
      }
      names(node.color.vec) <- c("TF", "Target")
    }
  }
  # plot
  net.plot <- ggplot(net.gr.df, aes_string(x = "x", y = "y", xend = "xend", yend = "yend")) +
    ggnetwork::geom_edges(
      color = edge.color, curvature = 0,
      linewidth = edge.width, alpha = edge.alpha
    ) +
    ggnetwork::geom_nodes(aes_string(x = "x", y = "y", color = "Type", size = "Type"),
      alpha = node.alpha
    ) +
    ggnetwork::theme_blank() +
    scale_color_manual(values = node.color.vec) +
    scale_size_manual(values = node.size.vec)
  # prepare net labels
  if (!is.null(show.labels)) {
    if (isTRUE(show.labels)) {
      net.plot <- net.plot +
        ggnetwork::geom_nodelabel_repel(aes_string(label = "name"),
          size = node.label.size, color = node.label.color,
          box.padding = unit(node.label.len, "lines")
        )
    } else {
      net.label.df <- net.gr.df %>% dplyr::filter(name %in% show.labels)
      if (nrow(net.label.df) >= 1) {
        net.plot <- net.plot +
          ggnetwork::geom_nodelabel_repel(
            data = net.label.df, aes_string(x = "x", y = "y", label = "name"),
            size = node.label.size, color = node.label.color,
            box.padding = unit(node.label.len, "lines")
          )
      }
    }
  }
  return(net.plot)
}

#' Run WGCNA.
#'
#' @param count.mat Count matrix (row: gene, col: sample). Can be obtained through \code{PP4GRN}(use \code{return.raw = FALSE}).
#' @param soft.threshold Soft-thresholding power used for network construction. Default: NULL (select with \code{WGCNA::pickSoftThreshold}).
#' @param power.vec Vector of soft-thresholding powers for which the scale free topology fit indices are to be calculated.
#' Used when \code{soft.threshold} is NULL. Corresponding to \code{powerVector} of \code{WGCNA::pickSoftThreshold}. Default: NULL (\code{c(c(1:10), seq(from = 12, to=20, by=2))}).
#' @param Rsquared.cut Desired minimum scale free topology fitting index R^2. Used when \code{soft.threshold} is NULL.
#' Corresponding to \code{RsquaredCut} of \code{WGCNA::pickSoftThreshold}. Default: 0.85.
#' @param cor.method Method used to calculate co-expression similarity for correlation networks. Chosen from pearson and bicor.
#' Corresponding to \code{corFnc} of \code{WGCNA::pickSoftThreshold}/\code{WGCNA::intramodularConnectivity.fromExpr} and \code{corType} of \code{WGCNA::blockwiseModules}. Default: pearson.
#' @param net.type Network type, chosen from unsigned, signed, signed hybrid.
#' Corresponding to \code{networkType} of \code{WGCNA::pickSoftThreshold}/\code{WGCNA::intramodularConnectivity.fromExpr}/\code{WGCNA::blockwiseModules}. Default: unsigned.
#' @param connectivity.threshold Connectivity threshold used for hub gene identification. If \code{connectivity.threshold} >= 1,
#' select top number (\code{connectivity.threshold}), descending order according to \code{kWithin} (intramodular connectivity). If 0 < \code{connectivity.threshold} < 1,
#' select top fraction (\code{connectivity.threshold}), descending order according to \code{kWithin}. If \code{connectivity.threshold} == 0, skip filtering based on connectivity. Default: 0.1.
#' @param mm.threshold Module membership threshold used for hub gene identification (filter out genes with module membership smaller than this value).
#' If \code{mm.threshold} == 0, skip filtering based on module membership. Default: 0.8.
#' @param mm.pvalue.threshold P value threshold (module membership) used for hub gene identification (filter out genes with P value bigger than this value).
#' If \code{mm.pvalue.threshold} == 0, skip filtering. Default: 0.05.
#' @param trait.mat Dataframe or matrix contains trait information. \code{trait.mat} has two forms: dataframe/matrix contains all numeric values (row: sample, col: group1, group2, ...);
#' dataframe/matrix contains sample matadata (row: sample, col: one column contains group information; require \code{trait.col} to generate 0-1 trait matrix).
#' Used to calculate gene significance and module-trait association. Default: NULL (skip calculating).
#' @param trait.col Column in \code{trait.mat} to generate 0-1 trait matrix. For multiple columns, prepare \code{trait.mat} on yourself. Default: NULL.
#' @param ... Parameters for \code{WGCNA::blockwiseModules}.
#'
#' @return List contains used count matrix (count.mat.used), plot for soft thresholding power (sft.threshold.plot), network (net), network statistics (net.stat),
#' genes in each module (module.gene.df), connectivity/module membership/gene significance (mm.connectivity.gs),
#' hub genes (hub.genes), module-trait association (module.trait), parameters for \code{WGCNA::blockwiseModules} (args).
#' @importFrom WGCNA cor pickSoftThreshold bicor blockwiseModules intramodularConnectivity.fromExpr corPvalueStudent blueWhiteRed
#' @importFrom magrittr %>%
#' @importFrom dplyr filter arrange desc group_by top_n top_frac
#' @importFrom rlang .data
#' @importFrom ggplot2 ggplot geom_text aes_string theme_classic theme element_text labs geom_hline aes geom_bar scale_y_continuous expansion coord_flip
#' @importFrom patchwork wrap_plots
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom purrr set_names
#' @importFrom stats cor model.matrix as.formula
#' @importFrom fastcluster hclust
#' @importFrom ComplexHeatmap pheatmap
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # trait.mat = as.data.frame(model.matrix( ~ 0 + Condition + ICC.Type , data = meta.data.used))
#' # wgcna.res =
#' #   RunWGCNA(count.mat = crm.norm.mat,
#' #            cor.method = "bicor", net.type = "signed",
#' #            maxPOutliers= 0.001, TOMType = "signed", minModuleSize = 250,
#' #            trait.mat = trait.mat)
RunWGCNA <- function(count.mat, soft.threshold = NULL, power.vec = NULL, Rsquared.cut = 0.85,
                     cor.method = c("pearson", "bicor"), net.type = c("unsigned", "signed", "signed hybrid"),
                     connectivity.threshold = 0.1, mm.threshold = 0.8, mm.pvalue.threshold = 0.05,
                     trait.mat = NULL, trait.col = NULL, ...) {
  # check parameters
  cor.method <- match.arg(arg = cor.method)
  net.type <- match.arg(arg = net.type)
  # setting
  cor <- WGCNA::cor
  bicor <- WGCNA::bicor
  # convert count.mat
  count.mat <- t(count.mat)
  # common paras
  args <- list(...)
  if (cor.method == "bicor") {
    if ("maxPOutliers" %in% names(args)) {
      maxPOutliers <- args$maxPOutliers
      bicor.options <- paste("use = 'p'", paste0("maxPOutliers = ", maxPOutliers), sep = ", ")
      bicor.options.list <- list(use = "p", maxPOutliers = maxPOutliers)
    } else {
      maxPOutliers <- 1 # default value
      bicor.options <- "use = 'p'"
      bicor.options.list <- list(use = "p")
    }
  }
  # pick soft threshold
  if (is.null(soft.threshold)) {
    if (is.null(power.vec)) {
      power.vec <- c(c(1:10), seq(from = 12, to = 20, by = 2))
    }
    if (cor.method == "pearson") {
      sft.threshold <- WGCNA::pickSoftThreshold(
        data = count.mat, powerVector = power.vec,
        RsquaredCut = Rsquared.cut, verbose = 5,
        corFnc = cor, corOptions = list(use = "p"),
        networkType = net.type
      )
    } else if (cor.method == "bicor") {
      sft.threshold <- WGCNA::pickSoftThreshold(
        data = count.mat, powerVector = power.vec,
        RsquaredCut = Rsquared.cut, verbose = 5,
        corFnc = WGCNA::bicor, corOptions = bicor.options.list,
        networkType = net.type
      )
    }
    soft.threshold <- sft.threshold$powerEstimate
    # plot
    sft.threshold.df <- data.frame(
      power = sft.threshold$fitIndices[, 1],
      fit = -sign(sft.threshold$fitIndices[, 3]) * sft.threshold$fitIndices[, 2],
      connectivity = sft.threshold$fitIndices[, 5]
    )
    sft.threshold.df.select <- sft.threshold.df %>% dplyr::filter(power == sft.threshold$powerEstimate)
    sft.threshold.df.bg <- sft.threshold.df %>% dplyr::filter(power != sft.threshold$powerEstimate)
    scale.independence.plot <-
      ggplot() +
      geom_text(
        data = sft.threshold.df.bg,
        mapping = aes_string(x = "power", y = "fit", label = "power")
      ) +
      geom_text(
        data = sft.threshold.df.select,
        mapping = aes_string(x = "power", y = "fit", label = "power"), color = "red"
      ) +
      theme_classic() +
      theme(plot.title = element_text(hjust = 0.5)) +
      labs(
        x = "Soft Threshold (power)", title = "Scale independence",
        y = expression(paste("Scale Free Topology Model Fit, signed ", R^{
          2
        }))
      ) +
      geom_hline(yintercept = Rsquared.cut, color = "red", linetype = "dashed")
    connectivity.plot <-
      ggplot() +
      geom_text(
        data = sft.threshold.df.bg,
        mapping = aes_string(x = "power", y = "connectivity", label = "power")
      ) +
      geom_text(
        data = sft.threshold.df.select,
        mapping = aes_string(x = "power", y = "connectivity", label = "power"), color = "red"
      ) +
      theme_classic() +
      theme(plot.title = element_text(hjust = 0.5)) +
      labs(
        x = "Soft Threshold (power)", title = "Mean Connectivity",
        y = "Mean Connectivity"
      )
    sft.threshold.plot <- patchwork::wrap_plots(scale.independence.plot, connectivity.plot, ncol = 2)
  } else {
    message("With given soft threshold, the related plots are NULL.")
    sft.threshold.plot <- NULL
  }
  # perform automatic network construction and module detection on large expression datasets in a block-wise manner (save memory)
  ## check args
  if ("corType" %in% names(args)) {
    if (args$corType != cor.method) {
      warning("The corType passed is different from cor.method, change to cor.method now!")
    }
    args$corType <- cor.method
  } else {
    args$corType <- cor.method
  }
  if ("networkType" %in% names(args)) {
    if (args$networkType != net.type) {
      warning("The networkType passed is different from net.type, change to net.type now!")
    }
    args$networkType <- net.type
  } else {
    args$networkType <- net.type
  }
  if ("numericLabels" %in% names(args)) {
    if (isTRUE(args$numericLabels)) {
      warning("The numericLabels passed is TRUE, change to FALSE now!")
    }
    args$numericLabels <- FALSE
  } else {
    args$numericLabels <- FALSE
  }
  args$power <- soft.threshold
  message("Run blockwiseModules with args: ", paste(names(unlist(args)), collapse = ", "), "; corresponding values: ", paste(unlist(args), collapse = ", "))
  args$datExpr <- count.mat
  net <- do.call(WGCNA::blockwiseModules, args)

  # module gene dataframe
  module.gene.df <- as.data.frame(net$colors) %>%
    tibble::rownames_to_column(var = "Gene") %>%
    purrr::set_names(c("Gene", "Module"))
  module.gene.df$Module <- paste0("ME", module.gene.df$Module)
  module.gene.df <- module.gene.df[, c("Module", "Gene")]

  # module genes, module correlation
  net.stat <- ModuleStat(net = net)

  # hub genes related metrics: Connectivity, Module Membership, Gene Significance
  ## Connectivity
  ### get weights
  if ("weights" %in% names(args)) {
    weights <- args$weights
  } else {
    weights <- NULL
  }
  ### calculate
  if (cor.method == "pearson") {
    connectivity.df <-
      WGCNA::intramodularConnectivity.fromExpr(
        datExpr = count.mat, colors = net$colors,
        networkType = net.type, weights = weights,
        corFnc = "cor", corOptions = "use = 'p'"
      )
  } else if (cor.method == "bicor") {
    connectivity.df <-
      WGCNA::intramodularConnectivity.fromExpr(
        datExpr = count.mat, colors = net$colors,
        networkType = net.type, weights = weights,
        corFnc = "bicor", corOptions = bicor.options
      )
  }
  rownames(connectivity.df) <- colnames(count.mat)
  connectivity.df$Module <- net$colors
  ### for consistency
  connectivity.df$Module <- paste0("ME", connectivity.df$Module)
  connectivity.df <- connectivity.df[connectivity.df$Module != "MEgrey", ]
  ## Module Membership
  modules <- setdiff(unique(net$colors), "grey")
  mm.df <- data.frame()
  for (mod in modules) {
    mod.mes <- paste0("ME", mod)
    if (cor.method == "pearson") {
      mod.mm <- WGCNA::cor(count.mat[, net$colors == mod],
        net$MEs[, mod.mes],
        use = "p"
      )
    } else if (cor.method == "bicor") {
      mod.mm <- WGCNA::bicor(count.mat[, net$colors == mod],
        net$MEs[, mod.mes],
        maxPOutliers = maxPOutliers,
        use = "p"
      )
    }
    # pvalue
    mod.mm.pvalues <- WGCNA::corPvalueStudent(mod.mm, nrow(net$MEs))
    mod.mm <- as.data.frame(mod.mm)
    colnames(mod.mm) <- "ModuleMembership"
    mod.mm$Module <- mod.mes
    mod.mm.pvalues <- as.data.frame(mod.mm.pvalues)
    colnames(mod.mm.pvalues) <- "ModuleMembership.pvalue"
    # merege
    mod.mm.pvalue <- merge(mod.mm, mod.mm.pvalues, by = 0, all = TRUE) %>%
      tibble::column_to_rownames(var = "Row.names")
    mm.df <- rbind(mm.df, mod.mm.pvalue)
  }
  # mm.df <- WGCNA::signedKME(count.mat, net$MEs, corFnc = cor.fnc, corOptions = "use = 'p'")
  ## merge Connectivity and Module Membership (add pvalue)
  mm.df <- mm.df %>% tibble::rownames_to_column(var = "Gene")
  connectivity.df <- connectivity.df %>% tibble::rownames_to_column(var = "Gene")
  mm.connectivity <- merge(mm.df, connectivity.df, by = c("Gene", "Module"), all = TRUE)
  mm.connectivity <- mm.connectivity %>%
    tibble::column_to_rownames(var = "Gene") %>%
    dplyr::arrange(.data[["Module"]], desc(.data[["ModuleMembership"]]), desc(.data[["kWithin"]]))
  ## Gene Significance
  if (!is.null(trait.mat)) {
    gs <- GeneSignificance(
      count.mat = count.mat, net = net,
      trait.mat = trait.mat, trait.col = trait.col
    )
    mm.connectivity.gs <- merge(mm.connectivity, gs, by = 0, all.x = T) %>%
      tibble::column_to_rownames(var = "Row.names") %>%
      dplyr::arrange(.data[["Module"]], desc(.data[["ModuleMembership"]]), desc(.data[["kWithin"]]))
  } else {
    mm.connectivity.gs <- mm.connectivity
  }
  # filter hub genes
  if (connectivity.threshold == 0) {
    mm.connectivity.gs.filtered <- mm.connectivity.gs
  } else if (connectivity.threshold >= 1) {
    mm.connectivity.gs.filtered <- mm.connectivity.gs %>%
      tibble::rownames_to_column(var = "Gene") %>%
      dplyr::group_by(.data[["Module"]]) %>%
      dplyr::arrange(desc(.data[["kWithin"]])) %>%
      dplyr::top_n(connectivity.threshold, wt = .data[["kWithin"]]) %>%
      tibble::column_to_rownames(var = "Gene")
  } else if (connectivity.threshold < 1) {
    mm.connectivity.gs.filtered <- mm.connectivity.gs %>%
      tibble::rownames_to_column(var = "Gene") %>%
      dplyr::group_by(.data[["Module"]]) %>%
      dplyr::arrange(desc(.data[["kWithin"]])) %>%
      dplyr::top_frac(connectivity.threshold, wt = .data[["kWithin"]]) %>%
      tibble::column_to_rownames(var = "Gene")
  }
  if (mm.threshold == 0) {
    mm.connectivity.gs.filtered <- mm.connectivity.gs.filtered
  } else {
    mm.connectivity.gs.filtered <- mm.connectivity.gs.filtered %>%
      dplyr::filter(abs(ModuleMembership) >= mm.threshold)
  }
  if (mm.pvalue.threshold == 0) {
    mm.connectivity.gs.filtered <- mm.connectivity.gs.filtered
  } else {
    mm.connectivity.gs.filtered <- mm.connectivity.gs.filtered %>%
      dplyr::filter(ModuleMembership.pvalue <= mm.pvalue.threshold)
  }

  # Module-Trait Correlations
  if (is.null(trait.mat)) {
    module.trait <- list()
  } else {
    module.trait <- ModuleTraitPCC(net = net, trait.mat = trait.mat, trait.col = trait.col)
  }

  # valid count matrix
  count.mat.used <- t(count.mat)[names(net$colors), rownames(net$MEs)]
  args$datExpr <- NULL

  # the standard cor() function
  cor <- stats::cor
  return(list(
    count.mat.used = count.mat.used, sft.threshold.plot = sft.threshold.plot, net = net, net.stat = net.stat,
    module.gene.df = module.gene.df, mm.connectivity.gs = mm.connectivity.gs, hub.genes = mm.connectivity.gs.filtered,
    module.trait = module.trait, args = args
  ))
}

# summarize and plot the number of genes in each module, calculate and plot the correlation between modules
ModuleStat <- function(net) {
  # get module genes
  module.gene.stat.df <- as.data.frame(table(net$colors))
  colnames(module.gene.stat.df) <- c("Module", "Num")
  module.gene.stat.df <- module.gene.stat.df %>% dplyr::arrange(desc(Num))
  unassigned.genes <- module.gene.stat.df[module.gene.stat.df$Module == "grey", "Num"]
  message("The number of unassigned genes (grey module): ", unassigned.genes)
  ## for consistency
  module.gene.stat.df$Module <- paste0("ME", module.gene.stat.df$Module)
  ## plot
  module.gene.stat.df$Module <- factor(module.gene.stat.df$Module, levels = rev(module.gene.stat.df$Module))
  module.gene.plot <-
    ggplot(data = module.gene.stat.df, aes(x = Module, y = Num)) +
    geom_bar(stat = "identity", fill = "black", color = "white") +
    theme_classic() +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1), add = c(0, 0))) +
    coord_flip() +
    labs(y = "Gene number")
  # module correlation
  ## extract module eigengenes
  mes <- net$MEs
  ## remove grey module
  mes.used <- mes[, !colnames(mes) %in% "MEgrey"]
  mes.cor <- stats::cor(mes.used)
  ## get cluster: https://rdrr.io/github/milescsmith/WGCNA/src/R/Functions.R
  dis.mes <- as.dist(1 - mes.cor)
  mes.cluster <- fastcluster::hclust(dis.mes, method = "average")
  ## plot
  mes.heatmap <- ComplexHeatmap::pheatmap(mes.cor,
    cluster_cols = mes.cluster,
    cluster_rows = mes.cluster,
    main = "Module Eigengene Correlation",
    name = "PCC"
  )
  return(list(
    module.gene.stat = module.gene.stat.df, module.gene.stat.plot = module.gene.plot,
    MEs.cor = mes.cor, MEs.cor.heatmap = mes.heatmap
  ))
}

# pearson correlation coefficient between module and trait, p value, module-trait association plot
ModuleTraitPCC <- function(net, trait.mat, trait.col = NULL) {
  # prepare trait matrix
  valid.samples <- rownames(net$MEs)
  check.samples <- intersect(valid.samples, rownames(trait.mat))
  if (length(check.samples) != length(valid.samples)) {
    stop(
      "trait.mat (rownames) may have lost some samples：",
      paste0(setdiff(valid.samples, check.samples), collapse = ", ")
    )
  }
  trait.mat <- trait.mat[valid.samples, , drop = FALSE]
  trait.mat <- PrepareTrait(trait.mat = trait.mat, trait.col = trait.col)
  ## correlation
  mes <- net$MEs
  all.module.trait.pcc <- WGCNA::cor(mes, trait.mat, use = "pairwise.complete.obs")
  all.module.trait.pvalue <- WGCNA::corPvalueStudent(all.module.trait.pcc, length(valid.samples))
  # remove MEgrey
  module.trait.pcc <- all.module.trait.pcc[rownames(all.module.trait.pcc) != "MEgrey", ]
  module.trait.pvalue <- all.module.trait.pvalue[rownames(all.module.trait.pvalue) != "MEgrey", ]
  ## plot
  disp.text <- paste(signif(module.trait.pcc, 2), "\n(",
    signif(module.trait.pvalue, 1), ")",
    sep = ""
  )
  dim(disp.text) <- dim(module.trait.pcc)
  anno.row <- data.frame(
    row.names = rownames(module.trait.pcc),
    Module = rownames(module.trait.pcc)
  )
  anno.colors.vec <- gsub(pattern = "ME", replacement = "", x = rownames(module.trait.pcc))
  names(anno.colors.vec) <- rownames(module.trait.pcc)
  anno.colors <- list(Module = anno.colors.vec)
  module.trait.plot <-
    ComplexHeatmap::pheatmap(module.trait.pcc,
      cluster_rows = FALSE, cluster_cols = FALSE,
      display_numbers = disp.text, number_color = "black",
      border_color = "grey", main = "Module-Trait Relationships",
      name = "PCC", color = WGCNA::blueWhiteRed(50), row_names_side = "left",
      annotation_row = anno.row, annotation_colors = anno.colors,
      annotation_legend = FALSE, annotation_names_row = FALSE
    )
  return(list(
    module.trait.pcc = all.module.trait.pcc, module.trait.pvalue = all.module.trait.pvalue,
    module.trait.plot = module.trait.plot
  ))
}

# create trait matrix
PrepareTrait <- function(trait.mat, trait.col = NULL) {
  ## generate trait matrix
  if (is.null(trait.col)) {
    # check value
    trait.values <- unlist(trait.mat)
    if (!all(is.numeric(trait.values))) {
      stop("The provided trait.mat contains non-numeric values! Please check or set trait.col.")
    }
  } else {
    # generate trait matrix
    fmu <- stats::as.formula(paste("~", "0 +", trait.col))
    trait.mat <- as.data.frame(stats::model.matrix(fmu, trait.mat))
    colnames(trait.mat) <- gsub(
      pattern = trait.col, replacement = "",
      x = colnames(trait.mat)
    )
  }
  return(trait.mat)
}

# calculate gene significance
GeneSignificance <- function(count.mat, net, trait.mat, trait.col = NULL) {
  # prepare trait matrix
  valid.samples <- rownames(net$MEs)
  check.samples <- intersect(valid.samples, rownames(trait.mat))
  if (length(check.samples) != length(valid.samples)) {
    stop(
      "trait.mat (rownames) may have lost some samples：",
      paste0(setdiff(valid.samples, check.samples), collapse = ", ")
    )
  }
  trait.mat <- trait.mat[valid.samples, , drop = FALSE]
  trait.mat <- PrepareTrait(trait.mat = trait.mat, trait.col = trait.col)
  # prepare count matrix
  count.mat <- count.mat[valid.samples, names(net$colors)]
  # calculate
  gs.list <- lapply(colnames(trait.mat), function(x) {
    gs.cor <- WGCNA::cor(
      count.mat, trait.mat[, x],
      use = "pairwise.complete.obs"
    )
    gs.pvalues <- WGCNA::corPvalueStudent(gs.cor, length(valid.samples))
    gs.cor <- as.data.frame(gs.cor)
    colnames(gs.cor) <- paste0(x, ".GS")
    gs.pvalues <- as.data.frame(gs.pvalues)
    colnames(gs.pvalues) <- paste0(x, ".GSpvalue")
    gs.df <- merge(gs.cor, gs.pvalues, by = 0, all = TRUE)
    return(gs.df)
  })
  gs.df <- Reduce(f = function(x, y) {
    merge(x, y, by = "Row.names", all = T)
  }, x = gs.list)
  gs.df <- gs.df %>% tibble::column_to_rownames(var = "Row.names")
  return(gs.df)
}


#' Export WGCNA Network to Cytoscape.
#'
#' @param wgcna.res WGCNA results. Can be obtained through \code{RunWGCNA}.
#' @param module.vec Vector contains modules to export. Default: NULL (all modules).
#' @param mode Export mode, chosen from separate (export edge and node files for every module) and merge (export single edge/node file). Default: separate.
#' @param out.to Export the network to which tools, chosen from cytoscape and igraph. Default: cytoscape.
#' @param out.folder Output folder to save exported results. Used when \code{out.to} is cytoscape. Default: NULL (current wording directory).
#' @param threshold Threshold for including edges in the output. Because we use TOM instead of the adjacency matrix, \code{threshold} should be smaller than that used for the adjacency matrix.
#' Default: 0.02.
#'
#' @return List contains TOM matrix and data for Cytoscape/igraph.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom WGCNA TOMsimilarityFromExpr exportNetworkToCytoscape
#' @importFrom igraph .igraph.status graph_from_adjacency_matrix subgraph.edges delete.vertices E degree V
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # # export to Cytoscape
#' # cyto.res =
#' #   ExportWGCNANetwork(wgcna.res = wgcna.res,
#' #                      module.vec = NULL, # NULL means all modules
#' #                      mode = "separate", # export files for each module
#' #                      out.to = "cytoscape",
#' #                      out.folder = "/path/to/CRM_2024/Export",
#' #                      threshold = 0.02 # threshold for including edges in the output
#' #   )
#' # # export to igraph
#' # library(igraph)
#' # igraph.res =
#' #   ExportWGCNANetwork(wgcna.res = wgcna.res,
#' #                      module.vec = NULL, # NULL means all modules
#' #                      mode = "separate", # export files for each module
#' #                      out.to = "igraph",
#' #                      threshold = 0.02 # threshold for including edges in the output
#' #   )
ExportWGCNANetwork <- function(wgcna.res, module.vec = NULL, mode = c("separate", "merge"),
                               out.to = c("cytoscape", "igraph"), out.folder = NULL, threshold = 0.02) {
  # check parameter
  mode <- match.arg(arg = mode)
  out.to <- match.arg(arg = out.to)
  # get used count matrix
  count.mat <- t(wgcna.res$count.mat.used)
  # get args for RunWGCNA
  args <- wgcna.res$args
  weights <- args$weights
  cor.method <- ifelse(is.null(args$corType), "pearson", args$corType)
  net.type <- ifelse(is.null(args$networkType), "unsigned", args$networkType)
  soft.threshold <- ifelse(is.null(args$power), 6, args$power)
  tom.type <- ifelse(is.null(args$TOMType), "signed", args$TOMType)
  TOMDenom <- ifelse(is.null(args$TOMDenom), "min", args$TOMDenom)
  maxPOutliers <- ifelse(is.null(args$maxPOutliers), 1, args$maxPOutliers)
  quickCor <- ifelse(is.null(args$quickCor), 0, args$quickCor)
  pearsonFallback <- ifelse(is.null(args$pearsonFallback), "individual", args$pearsonFallback)
  cosineCorrelation <- ifelse(is.null(args$cosineCorrelation), FALSE, args$cosineCorrelation)
  replaceMissingAdjacencies <- ifelse(is.null(args$replaceMissingAdjacencies), FALSE, args$replaceMissingAdjacencies)
  suppressTOMForZeroAdjacencies <- ifelse(is.null(args$suppressTOMForZeroAdjacencies), FALSE, args$suppressTOMForZeroAdjacencies)
  suppressNegativeTOM <- ifelse(is.null(args$suppressNegativeTOM), FALSE, args$suppressNegativeTOM)
  useInternalMatrixAlgebra <- ifelse(is.null(args$useInternalMatrixAlgebra), FALSE, args$useInternalMatrixAlgebra)
  nThreads <- ifelse(is.null(args$nThreads), 0, args$nThreads)
  verbose <- ifelse(is.null(args$verbose), 1, args$verbose)
  indent <- ifelse(is.null(args$indent), 0, args$indent)
  # filter module genes
  ## module-gene dataframe
  net <- wgcna.res$net
  module.gene.df <- as.data.frame(net$colors)
  colnames(module.gene.df) <- "Module"
  ## for consistency
  module.gene.df$Module <- paste0("ME", module.gene.df$Module)
  module.gene.df <- module.gene.df %>% tibble::rownames_to_column(var = "Gene")
  all.modules <- unique(module.gene.df$Module)
  # filter module
  if (!is.null(module.vec)) {
    valid.modules <- intersect(module.vec, all.modules)
    if (length(valid.modules) > 0) {
      message("Detect valid modules: ", paste0(valid.modules, collapse = ", "))
      sub.module.df <- module.gene.df[module.gene.df$Module %in% valid.modules, ]
    } else {
      stop("Invalid modules: ", paste0(module.vec, collapse = ", "), ". Available modules: ", paste0(all.modules, collapse = ", "))
    }
  } else {
    message("Use all modules: ", paste(all.modules, collapse = ", "))
    sub.module.df <- module.gene.df
  }
  # prepare output folder
  if (is.null(out.folder)) {
    out.folder <- getwd()
  }
  if (!dir.exists(out.folder)) {
    message(out.folder, " does not exist, create automatically!")
    dir.create(out.folder, recursive = TRUE)
  }
  # determine mode
  if (mode == "separate") {
    message("Export networks for each module!")
    module.genes.list <- split(sub.module.df$Gene, sub.module.df$Module)
    module.tom.list <- lapply(module.genes.list, function(x) {
      x.mat <- count.mat[, x]
      x.tom <- WGCNA::TOMsimilarityFromExpr(
        datExpr = x.mat, weights = weights, corType = cor.method, networkType = net.type,
        power = soft.threshold, TOMType = tom.type, TOMDenom = TOMDenom,
        maxPOutliers = maxPOutliers, quickCor = quickCor, pearsonFallback = pearsonFallback,
        cosineCorrelation = cosineCorrelation, replaceMissingAdjacencies = replaceMissingAdjacencies,
        suppressTOMForZeroAdjacencies = suppressTOMForZeroAdjacencies,
        suppressNegativeTOM = suppressNegativeTOM, useInternalMatrixAlgebra = useInternalMatrixAlgebra,
        nThreads = nThreads, verbose = verbose, indent = indent
      )
      rownames(x.tom) <- colnames(x.mat)
      colnames(x.tom) <- colnames(x.mat)
      x.tom
    })
    # export
    if (out.to == "cytoscape") {
      tom.out <- lapply(names(module.tom.list), function(x) {
        x.tom <- module.tom.list[[x]]
        x.edge.file <- file.path(out.folder, paste(x, "edges4cytoscape.txt", sep = "_"))
        x.node.file <- file.path(out.folder, paste(x, "nodes4cytoscape.txt", sep = "_"))
        x.node.color <- rep(gsub(pattern = "^ME", replacement = "", x = x), ncol(x.tom))
        WGCNA::exportNetworkToCytoscape(x.tom,
          edgeFile = x.edge.file,
          nodeFile = x.node.file, weighted = TRUE,
          threshold = threshold,
          nodeAttr = x.node.color
        )
      })
    } else {
      tom.out <- lapply(names(module.tom.list), function(x) {
        x.tom <- module.tom.list[[x]]
        set.seed(123)
        x.inet <- igraph::graph_from_adjacency_matrix(
          x.tom,
          mode = "upper", weighted = TRUE, diag = FALSE
        )
        # filter edges
        x.inet.filtered <- igraph::subgraph.edges(
          x.inet,
          which(igraph::E(x.inet)$weight > threshold)
        )
        # remove zero degree node
        x.inet.final <- igraph::delete.vertices(
          x.inet.filtered,
          which(igraph::degree(x.inet.filtered) == 0)
        )
        # change node color
        igraph::V(x.inet.final)$color <- gsub(pattern = "^ME", replacement = "", x = x)
        return(x.inet.final)
      })
    }
    names(tom.out) <- names(module.tom.list)
    return(list(TOM = module.tom.list, OutData = tom.out))
  } else if (mode == "merge") {
    message("Export networks for selected modules!")
    count.mat.used <- count.mat[, sub.module.df$Gene]
    tom <- WGCNA::TOMsimilarityFromExpr(
      datExpr = count.mat.used, weights = weights, corType = cor.method, networkType = net.type,
      power = soft.threshold, TOMType = tom.type, TOMDenom = TOMDenom,
      maxPOutliers = maxPOutliers, quickCor = quickCor, pearsonFallback = pearsonFallback,
      cosineCorrelation = cosineCorrelation, replaceMissingAdjacencies = replaceMissingAdjacencies,
      suppressTOMForZeroAdjacencies = suppressTOMForZeroAdjacencies,
      suppressNegativeTOM = suppressNegativeTOM, useInternalMatrixAlgebra = useInternalMatrixAlgebra,
      nThreads = nThreads, verbose = verbose, indent = indent
    )
    rownames(tom) <- colnames(count.mat.used)
    colnames(tom) <- colnames(count.mat.used)
    # get node color
    sub.module.vec <- sub.module.df$Module
    names(sub.module.vec) <- sub.module.df$Gene
    node.color <- gsub(pattern = "^ME", replacement = "", x = sub.module.vec[colnames(count.mat.used)])
    # export
    if (out.to == "cytoscape") {
      edge.file <- file.path(out.folder, paste(paste0(unique(sub.module.df$Module), collapse = "_"), "edges4cytoscape.txt", sep = "_"))
      node.file <- file.path(out.folder, paste(paste0(unique(sub.module.df$Module), collapse = "_"), "nodes4cytoscape.txt", sep = "_"))
      tom.out <- WGCNA::exportNetworkToCytoscape(tom,
        edgeFile = edge.file,
        nodeFile = node.file, weighted = TRUE,
        threshold = threshold,
        nodeAttr = node.color
      )
      return(list(TOM = tom, OutData = tom.out))
    } else {
      set.seed(123)
      inet <- igraph::graph_from_adjacency_matrix(
        tom,
        mode = "upper", weighted = TRUE, diag = FALSE
      )
      # filter edges
      inet.filtered <- igraph::subgraph.edges(
        inet,
        which(igraph::E(inet)$weight > threshold)
      )
      # remove zero degree node
      inet.final <- igraph::delete.vertices(
        inet.filtered,
        which(igraph::degree(inet.filtered) == 0)
      )
      # change node color
      igraph::V(inet.final)$color <- node.color[igraph::V(inet.final)$name]
      return(list(TOM = tom, OutData = inet.final))
    }
  }
}


#' Module Comparison/Preservation.
#'
#' @param wgcna.list List contains two or more WGCNA results (if \code{method} is Preservation, only use the first two WGCNA results). Each WGCNA results be obtained through \code{RunWGCNA}.
#' @param method Method used, chosen from Similarity (Jaccard similarity) and Preservation (\code{WGCNA::modulePreservation}). Default: Similarity.
#' @param ref.net The index of WGCNA network that is treated as a reference network. Default: 1.
#' @param ... Parameters for \code{WGCNA::modulePreservation}.
#'
#' @return List contains comparison/preservation results and plot.
#' @importFrom magrittr %>%
#' @importFrom purrr set_names
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr filter mutate arrange desc select
#' @importFrom tidyr spread
#' @importFrom ComplexHeatmap pheatmap
#' @importFrom WGCNA modulePreservation
#' @importFrom ggplot2 ggplot aes geom_point scale_fill_manual theme_classic theme labs element_text geom_hline
#' @importFrom ggrepel geom_text_repel
#' @importFrom patchwork wrap_plots
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # # Jaccard similarity
#' # compare.js.res =
#' #   ModuleComparison(wgcna.list = list(Control = ctrl.wgcna.res, AML = aml.wgcna.res),
#' #                    method = "Similarity", ref.net = 1)
#' # # modulePreservation
#' # compare.mp.res =
#' #   ModuleComparison(wgcna.list = list(Control = ctrl.wgcna.res, AML = aml.wgcna.res),
#' #                    method = "Preservation", ref.net = 1)
ModuleComparison <- function(wgcna.list, method = c("Similarity", "Preservation"), ref.net = 1, ...) {
  # check parameter
  method <- match.arg(arg = method)
  # prepare net.list
  net.list <- lapply(wgcna.list, function(x) {
    x$net
  })
  # prepare count matrix
  count.list <- lapply(wgcna.list, function(x) {
    list(data = t(x$count.mat.used))
  })
  # Jaccard Similarity
  if (method == "Similarity") {
    # for pvalue
    net.gene.list <- lapply(net.list, function(x) {
      unique(names(x$colors))
    })
    # for Jaccard Similarity
    net.module.ll <- lapply(net.list, function(x) {
      net.module.df <- as.data.frame(x$colors) %>%
        purrr::set_names("Module") %>%
        tibble::rownames_to_column(var = "Gene") %>%
        dplyr::filter(Module != "grey") %>%
        dplyr::mutate(Module = paste0("ME", Module))
      net.module.list <- split(net.module.df$Gene, net.module.df$Module)
      return(net.module.list)
    })
    net.module.ref <- net.module.ll[ref.net]
    net.module.trt <- net.module.ll[setdiff(1:length(net.module.ll), ref.net)]
    js.df <- data.frame()
    for (trt in names(net.module.trt)) {
      ref.module.list <- net.module.ref[[1]]
      ref.genes <- net.gene.list[ref.net][[1]]
      trt.modules.list <- net.module.trt[[trt]]
      trt.genes <- net.gene.list[[trt]]
      ref.trt.all.genes <- unique(c(ref.genes, trt.genes))
      ft.df <- data.frame(Gene = ref.trt.all.genes)
      for (rm in names(ref.module.list)) {
        rm.genes <- ref.module.list[[rm]]
        for (tm in names(trt.modules.list)) {
          tm.genes <- trt.modules.list[[tm]]
          rt.jaccard <- JaccardSimilarity(rm.genes, tm.genes)
          ft.df <- ft.df %>%
            dplyr::mutate(RefModule = ifelse(Gene %in% rm.genes, T, F)) %>%
            dplyr::mutate(TrtModule = ifelse(Gene %in% tm.genes, T, F))
          # use 'greater' to detect overlapping modules, 'less' to detect mutually exclusive modules, 'two-sided' to detect both
          ft.pvalue <- -log10(fisher.test(table(ft.df$RefModule, ft.df$TrtModule), alternative = "greater")$p.value)
          rt.jaccard.df <- data.frame(
            RefModule = paste(names(net.module.ref), rm, sep = "_"),
            TrtModule = paste(trt, tm, sep = "_"),
            JaccardSimilarity = rt.jaccard,
            JaccardSimilarityPvalue = ft.pvalue
          )
          js.df <- rbind(js.df, rt.jaccard.df)
        }
      }
    }
    js.df <- js.df %>% dplyr::arrange(desc(.data[["JaccardSimilarity"]]))
    # plot
    ## Jaccard Similarity
    js.df.wide <- js.df %>%
      dplyr::select(c(RefModule, TrtModule, JaccardSimilarity)) %>%
      tidyr::spread(key = TrtModule, value = JaccardSimilarity) %>%
      as.data.frame() %>%
      tibble::column_to_rownames(var = "RefModule") %>%
      as.matrix()
    js.df.wide.show <- round(js.df.wide, 2)
    js.df.wide.show[js.df.wide.show == 0] <- ""
    ## Jaccard Similarity Pvalue
    js.df.fill <- js.df
    js.pvalue.max <- max(js.df.fill[js.df.fill$JaccardSimilarityPvalue != Inf, "JaccardSimilarityPvalue"])
    js.df.fill[js.df.fill$JaccardSimilarityPvalue == Inf, "JaccardSimilarityPvalue"] <- js.pvalue.max + 1
    jspvalue.df.wide <- js.df.fill %>%
      dplyr::select(c(RefModule, TrtModule, JaccardSimilarityPvalue)) %>%
      tidyr::spread(key = TrtModule, value = JaccardSimilarityPvalue) %>%
      as.data.frame() %>%
      tibble::column_to_rownames(var = "RefModule") %>%
      as.matrix()
    js.df.wide.show <- js.df.wide.show[rownames(jspvalue.df.wide), colnames(jspvalue.df.wide)]
    js.plot <-
      ComplexHeatmap::pheatmap(jspvalue.df.wide,
        cluster_rows = FALSE, cluster_cols = FALSE,
        display_numbers = js.df.wide.show, number_color = "black",
        main = "Module Comparison (Jaccard Similarity)", name = "-log10(Pvalue)",
        color = circlize::colorRamp2(c(0, -log10(0.05), max(jspvalue.df.wide)), c("white", "lightblue", "red"))
      )
    return(list(JaccardSimilarity = js.df, JaccardSimilarity.plot = js.plot))
  } else if (method == "Preservation") {
    # check count matrix
    if (is.null(count.list)) {
      stop("Calculation of module preservation statistics requires count.list.")
    }
    if (length(count.list) > 2) {
      warning("The length of count.list is bigger than 2, use the first two: ", paste(names(count.list)[1:2], collapse = ", "))
      count.list <- count.list[1:2]
    }

    # prepare color list
    color.list <- lapply(net.list, function(x) {
      x$colors
    })
    color.list <- color.list[names(count.list)]
    # process
    args <- list(...)
    if ("referenceNetworks" %in% names(args)) {
      if (length(args$referenceNetworks) > 1) {
        warning("The length of referenceNetworks passed is bigger than 1, use the first one!")
        args$referenceNetworks <- args$referenceNetworks[1]
      }
      if (args$referenceNetworks != ref.net) {
        warning("The referenceNetworks passed is different from ref.net, change to ref.net now!")
      }
      args$referenceNetworks <- ref.net
    } else {
      args$referenceNetworks <- ref.net
    }
    message("Run modulePreservation with args: ", paste(names(unlist(args)), collapse = ", "), "; corresponding values: ", paste(unlist(args), collapse = ", "))
    if ("dataIsExpr" %in% names(args)) {
      if (isFALSE(args$dataIsExpr)) {
        warning("The dataIsExpr passed is FALSE, change to TRUE now!")
      }
      args$dataIsExpr <- TRUE
    } else {
      args$dataIsExpr <- TRUE
    }
    args$multiData <- count.list
    args$multiColor <- color.list
    module.preservation <- do.call(WGCNA::modulePreservation, args)
    # prepare plot
    test.net <- setdiff(1:2, ref.net)
    ref.name <- paste0("ref.", names(count.list)[ref.net])
    test.name <- paste0("inColumnsAlsoPresentIn.", names(count.list)[test.net])
    mp.used.data <- data.frame(
      Module = rownames(module.preservation$preservation$observed[[ref.name]][[test.name]]),
      ModuleSizes = module.preservation$preservation$Z[[ref.name]][[test.name]][, 1],
      Zsummary = module.preservation$preservation$Z[[ref.name]][[test.name]][, 2],
      MedianRank = module.preservation$preservation$observed[[ref.name]][[test.name]][, 2]
    )
    # filter grey and gold
    # The "gold" module is an artificial reference module automatically generated by WGCNA's modulePreservation() function as a technical control.
    mp.used.data <- mp.used.data %>%
      dplyr::filter(!.data[["Module"]] %in% c("grey", "gold")) %>%
      dplyr::mutate(ModuleColors = Module)
    # for consistency
    mp.used.data$Module <- paste0("ME", mp.used.data$Module)
    # plot
    medianrank.plot <- ggplot(mp.used.data, aes(x = ModuleSizes, y = MedianRank, label = Module, fill = Module)) +
      geom_point(color = "black", pch = 21) +
      scale_fill_manual(values = mp.used.data$ModuleColors) +
      ggrepel::geom_text_repel(color = "black") +
      theme_classic() +
      theme(legend.position = "none") +
      labs(x = "Module Size", y = "Median Rank", title = "Preservation Median Rank") +
      theme(plot.title = element_text(hjust = 0.5))
    zsummary.plot <-
      ggplot(mp.used.data, aes(x = ModuleSizes, y = Zsummary, label = Module, fill = Module)) +
      geom_point(color = "black", pch = 21) +
      scale_fill_manual(values = mp.used.data$ModuleColors) +
      ggrepel::geom_text_repel(color = "black") +
      theme_classic() +
      theme(legend.position = "none") +
      labs(x = "Module Size", y = "Zsummary", title = "Preservation Zsummary") +
      theme(plot.title = element_text(hjust = 0.5)) +
      geom_hline(yintercept = 2, linetype = "dashed", color = "red") + # Threshold line
      geom_hline(yintercept = 10, linetype = "dashed", color = "blue") # Strong preservation line
    module.preservation.plot <- patchwork::wrap_plots(medianrank.plot, zsummary.plot, ncol = 2)
    return(list(
      module.preservation = module.preservation,
      module.preservation.data = mp.used.data,
      module.preservation.plot = module.preservation.plot
    ))
  }
}

# calculate Jaccard similarity
JaccardSimilarity <- function(gene.vec1, gene.vec2) {
  common <- length(intersect(gene.vec1, gene.vec2))
  union <- length(union(gene.vec1, gene.vec2))
  jaccard.similarity <- common / union
  return(round(jaccard.similarity, 4))
}

#' Module Eigengene (Module Gene Expression) Plot.
#'
#' @param wgcna.res WGCNA results. Can be obtained through \code{RunWGCNA}.
#' @param trait.df Dataframe contains sample trait information.
#' @param trait.col Column in \code{trait.df} that represents sample trait information.
#' @param module.vec Vector contains modules to plot. Default: NULL (all modules).
#' @param type Plot type, chosen from boxplot, violin, ridge. Default: boxplot.
#' @param fill.color.vec Color to fill the plot, the length should be the same as the length of the value of \code{trait.df$trait.col}.
#' Default: NULL.
#' @param scale Logical value, whether to scale the MEs. Default: TRUE.
#'
#' @return A ggplot object.
#' @importFrom ggplot2 ggplot aes geom_boxplot theme_classic theme guides guide_legend geom_violin coord_cartesian labs element_blank scale_fill_manual scale_color_manual scale_discrete_manual
#' @importFrom scales rescale
#' @importFrom reshape2 melt
#' @importFrom ggridges geom_density_ridges position_points_jitter theme_ridges
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # # boxplot
#' # MEPlot(wgcna.res = wgcna.res, trait.df = meta.data.used,
#' #        trait.col = "Condition", # column in meta.data.used represents sample group
#' #        type = "boxplot")
#' # # violin plot
#' # MEPlot(wgcna.res = wgcna.res, trait.df = meta.data.used, trait.col = "Condition",
#' #        type = "violin")
#' # # ridge plot
#' # MEPlot(wgcna.res = wgcna.res, trait.df = meta.data.used, trait.col = "Condition",
#' #        type = "ridge")
MEPlot <- function(wgcna.res, trait.df, trait.col, module.vec = NULL,
                   type = c("boxplot", "violin", "ridge"), fill.color.vec = NULL, scale = TRUE) {
  # check parameter
  type <- match.arg(arg = type)
  # check columns
  if (!trait.col %in% colnames(trait.df)) {
    stop(trait.col, " does not exist. Available columns: ", paste(colnames(trait.df), collapse = ", "))
  }
  # MEs
  mes <- wgcna.res$net$MEs
  if (scale) {
    mes <- apply(mes, 2, scales::rescale)
  }
  # check samples
  valid.samples <- rownames(mes)
  check.samples <- intersect(valid.samples, rownames(trait.df))
  if (length(check.samples) != length(valid.samples)) {
    stop(
      "trait.df (rownames) may have lost some samples：",
      paste0(setdiff(valid.samples, check.samples), collapse = ", ")
    )
  }
  trait.df <- trait.df[valid.samples, trait.col, drop = FALSE]
  colnames(trait.df) <- c("Condition")
  # merge
  trait.me <- merge(trait.df, mes, by = 0, all = TRUE)
  colnames(trait.me) <- gsub(pattern = "Row.names", replacement = "Sample", x = colnames(trait.me))
  # long data
  trait.me.long <- reshape2::melt(trait.me,
    id.vars = c("Sample", "Condition"),
    variable.name = "Module", value.name = "ME"
  )
  all.modules <- unique(trait.me.long$Module)
  # filter module
  if (!is.null(module.vec)) {
    valid.modules <- intersect(module.vec, all.modules)
    if (length(valid.modules) > 0) {
      message("Detect valid modules: ", paste0(valid.modules, collapse = ", "))
      trait.me.used <- trait.me.long[trait.me.long$Module %in% valid.modules, ]
    } else {
      stop("Invalid modules: ", paste0(module.vec, collapse = ", "), ". Available modules: ", paste0(all.modules, collapse = ", "))
    }
  } else {
    trait.me.used <- trait.me.long
  }
  # remove MEgrey
  trait.me.used <- trait.me.used[trait.me.used$Module != "MEgrey", ]
  # plot
  if (type == "boxplot") {
    trait.me.plot <-
      ggplot(trait.me.used, aes(x = Module, y = ME, fill = Condition)) +
      geom_boxplot() +
      theme_classic() +
      theme(legend.position = "bottom") +
      guides(fill = guide_legend(title = trait.col))
  } else if (type == "violin") {
    trait.me.plot <-
      ggplot(trait.me.used, aes(x = Module, y = ME, fill = Condition)) +
      geom_violin() +
      theme_classic() +
      theme(legend.position = "bottom") +
      guides(fill = guide_legend(title = trait.col))
  } else if (type == "ridge") {
    trait.me.plot <-
      ggplot(trait.me.used, aes(x = ME, y = Module, color = Condition, fill = Condition)) +
      ggridges::geom_density_ridges(
        jittered_points = TRUE, scale = .95, rel_min_height = .01, point_shape = "|", point_size = 3,
        position = ggridges::position_points_jitter(height = 0), alpha = 0.75
      ) +
      coord_cartesian(clip = "off") +
      ggridges::theme_ridges(center = TRUE) +
      theme(
        legend.position = "bottom",
        axis.title.y = element_blank()
      ) +
      guides(fill = guide_legend(title = trait.col, override.aes = list(color = NA, point_color = NA)))
  }
  # prepare color
  if (!is.null(fill.color.vec)) {
    if (length(fill.color.vec) != length(unique(trait.me.used$Condition))) {
      warning("The length of fill.color.vec: ", length(fill.color.vec), " is different from the value length of trait.col: ", length(unique(trait.me.used$Condition)), ", use default colors.")
      trait.me.plot <- trait.me.plot
    } else {
      if (type %in% c("boxplot", "violin")) {
        trait.me.plot <- trait.me.plot + scale_fill_manual(values = fill.color.vec)
      } else {
        trait.me.plot <- trait.me.plot + scale_fill_manual(values = fill.color.vec) +
          scale_color_manual(values = fill.color.vec, guide = "none")
      }
    }
  } else {
    trait.me.plot <- trait.me.plot
  }
  return(trait.me.plot)
}

#' GO Enrichment on Module Genes.
#'
#' @param wgcna.res WGCNA results. Can be obtained through \code{RunWGCNA}.
#' @param org.anno.list List contains OrgDB. Can be obtained through \code{PrepareOrgAnno}.
#' @param module.vec Vector contains modules for GO enrichment analysis. Default: NULL (all modules).
#' @param gene.type Gene name type corresponding to \code{wgcna.res$module.gene.df$Gene}. Valid values should be in \code{AnnotationDbi::columns(org.anno.list$OrgDB)}.
#' Possible values are ENSEMBL, ENTREZID, SYMBOL, GID. For KEGG, Default: ENSEMBL.
#' @param go.type GO enrichment type, chosen from ALL, BP, MF, CC. Default: ALL.
#' @param enrich.pvalue Cutoff value of pvalue. Default: 0.05.
#' @param enrich.qvalue Cutoff value of qvalue. Default: 0.05.
#' @param padj.method One of "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none". Default: BH.
#' @param show.term Number of enrichment term to show. Default: 15.
#' @param str.width Length of enrichment term in plot. Default: 30.
#' @param save Logical value, whether to save all results. Default: TRUE.
#' @param plot.size Vector contains the width (first element) and height (second element) of saved plots. Used when \code{save} is TRUE. Default: c(7, 9).
#' @param out.folder Folder to save enrichment results. Used when \code{save} is TRUE. Default: NULL (current wording directory).
#'
#' @return If \code{save} is TRUE, return NULL (all results are in \code{out.folder}), else return list contains all results.
#' @importFrom magrittr %>%
#' @importFrom AnnotationDbi columns
#' @importFrom dplyr filter
#' @importFrom clusterProfiler enrichGO filter
#' @importFrom stats na.omit
#' @importFrom utils write.table
#' @importFrom enrichplot dotplot
#' @importFrom grDevices pdf dev.off
#' @importFrom ggplot2 scale_y_discrete theme element_text ggplot theme_void geom_text aes xlab ggsave
#' @importFrom stringr str_wrap
#' @importFrom patchwork wrap_plots
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # hsa.org.list = PrepareOrgAnno(org.db = "org.Hs.eg.db", txdb = "TxDb.Hsapiens.UCSC.hg38.knownGene", organism.code = "hsa")
#' # module.go.list =
#' #   ModuleFE(wgcna.res = wgcna.res, org.anno.list = hsa.org.list,
#' #            module.vec = NULL, # all modules
#' #            gene.type = "SYMBOL")
ModuleFE <- function(wgcna.res, org.anno.list, module.vec = NULL, gene.type = "ENSEMBL",
                     go.type = c("ALL", "BP", "MF", "CC"), enrich.pvalue = 0.05, enrich.qvalue = 0.05,
                     padj.method = c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY", "fdr", "none"),
                     show.term = 15, str.width = 30, save = FALSE, plot.size = c(7, 9), out.folder = NULL) {
  # check parameter
  go.type <- match.arg(arg = go.type)
  padj.method <- match.arg(arg = padj.method)
  # module-gene dataframe
  module.gene.df <- wgcna.res$module.gene.df
  all.modules <- unique(module.gene.df$Module)
  # filter module
  if (!is.null(module.vec)) {
    valid.modules <- intersect(module.vec, all.modules)
    if (length(valid.modules) > 0) {
      message("Detect valid modules: ", paste0(valid.modules, collapse = ", "))
      sub.module.df <- module.gene.df[module.gene.df$Module %in% valid.modules, ]
      module.genes.list <- split(sub.module.df$Gene, sub.module.df$Module)
    } else {
      stop("Invalid modules: ", paste0(module.vec, collapse = ", "), ". Available modules: ", paste0(all.modules, collapse = ", "))
    }
  } else {
    message("Perform GO enrichment analysis on all modules: ", paste0(all.modules, collapse = ", "))
    module.genes.list <- split(module.gene.df$Gene, module.gene.df$Module)
  }
  # functional enrichment
  if (save) {
    # set output folder
    if (is.null(out.folder)) {
      out.folder <- getwd()
    }
    module.fe.list <- lapply(names(module.genes.list), function(x) {
      x.out.folder <- file.path(out.folder, x)
      dir.create(x.out.folder, recursive = TRUE, showWarnings = FALSE)
      SingleFE(module.genes.list[[x]],
        out.folder = x.out.folder, regulation = x, org.anno.list = org.anno.list,
        gene.type = gene.type, enrich.type = "GO", go.type = go.type,
        enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
        padj.method = padj.method, show.term = show.term, str.width = str.width,
        plot.size = plot.size, save = save
      )
    })
    return(NULL)
  } else {
    module.fe.list <- lapply(names(module.genes.list), function(x) {
      x.go <- SingleFE(module.genes.list[[x]],
        out.folder = NULL, regulation = x, org.anno.list = org.anno.list,
        gene.type = gene.type, enrich.type = "GO", go.type = go.type,
        enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
        padj.method = padj.method, show.term = show.term, str.width = str.width,
        plot.size = plot.size, save = save
      )
      return(x.go$GO)
    })
    names(module.fe.list) <- names(module.genes.list)
    return(module.fe.list)
  }
}

#' Combine GENIE3/ARACNe/ARACNe-AP with WGCNA.
#'
#' @param wgcna.res WGCNA results. Can be obtained through \code{RunWGCNA}.
#' @param reg.res GENIE3/ARACNe/ARACNe-AP results. Can be obtained through \code{InferGRN}.
#' @param method How to process the gene weights in module. Chosen from sum, median, mean.
#' Default: sum.
#'
#' @return Dataframe contains TFs (row) and target genes sum/median/mean weight in modules (column).
#' @importFrom magrittr %>%
#' @importFrom dplyr filter pull
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # wgcna.genie3.res = ModuleTF(wgcna.res = wgcna.res, reg.res = genie3.grn, method = "median")
ModuleTF <- function(wgcna.res, reg.res, method = c("sum", "median", "mean")) {
  # check parameters
  method <- match.arg(arg = method)
  # checl columns
  CheckColumns(reg.res, c("regulatoryGene", "targetGene", "weight"))
  # get module-gene list
  mg.df <- wgcna.res$module.gene.df
  module.gene.list <- split(mg.df$Gene, f = mg.df$Module)
  # prepare dataframe
  tfs <- sort(levels(factor(reg.res$regulatoryGene)))
  tf.weight.df <- data.frame(row.names = tfs)
  for (idx in 1:nrow(tf.weight.df)) {
    TF <- rownames(tf.weight.df)[idx]
    # Calculate the median weight of the current TF in each module
    for (module in names(module.gene.list)) {
      tf.module.weights <- reg.res %>%
        dplyr::filter(regulatoryGene == TF) %>%
        dplyr::filter(targetGene %in% module.gene.list[[module]]) %>%
        dplyr::pull(weight)
      if (method == "sum") {
        tf.weight.df[TF, module] <- sum(tf.module.weights, na.rm = TRUE)
      } else if (method == "median") {
        tf.weight.df[TF, module] <- median(tf.module.weights, na.rm = TRUE)
      } else {
        tf.weight.df[TF, module] <- mean(tf.module.weights, na.rm = TRUE)
      }
    }
  }
  return(tf.weight.df)
}

#' Visualize the \code{ModuleTF} Results.
#'
#' @param combine.res The results of \code{ModuleTF}.
#' @param module Module name, should be one of \code{colnames(combine.res)}.
#' @param show.tf.num The number of top TFs to show, descending order according to \code{combine.res$module}. Default: 15.
#' @param plot.type The type of the plot, chosen from bar and dot. Default: bar.
#' @param fill.color Color used to color the geom when \code{signif} is NULL. Default: "red".
#'
#' @return A ggplot2 object.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr arrange desc
#' @importFrom ggplot2 ggplot geom_bar aes_string labs geom_point theme_classic theme element_text element_rect
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # ModuleTFPlot(combine.res = wgcna.genie3.res, module = "MEbrown",
#' #              show.tf.num = 15, plot.type = "bar")
#' # ModuleTFPlot(combine.res = wgcna.genie3.res, module = "MEbrown",
#' #              show.tf.num = 15, plot.type = "dot")
ModuleTFPlot <- function(combine.res, module, show.tf.num = 15, plot.type = c("bar", "dot"), fill.color = "red") {
  # check parameters
  plot.type <- match.arg(arg = plot.type)
  # check modules
  if (module %in% colnames(combine.res)) {
    module.combine.res <- combine.res[, module, drop = FALSE]
    colnames(module.combine.res) <- c("Module")
    module.combine.res <- module.combine.res %>%
      tibble::rownames_to_column(var = "TF") %>%
      dplyr::arrange(dplyr::desc(Module))
    # prepare show number
    if (show.tf.num < nrow(module.combine.res)) {
      module.combine.res <- module.combine.res[1:show.tf.num, ]
    } else {
      module.combine.res <- module.combine.res[1:nrow(module.combine.res), ]
    }
    module.combine.res$TF <- factor(module.combine.res$TF, levels = rev(module.combine.res$TF))
    if (plot.type == "bar") {
      rank.plot <- ggplot(module.combine.res) +
        geom_bar(aes_string(x = "Module", y = "TF"),
          stat = "identity", width = 0.6, fill = fill.color
        ) +
        labs(x = paste(module, "weight"), y = paste("Top", nrow(module.combine.res), "TFs"))
    } else if (plot.type == "dot") {
      rank.plot <- ggplot(module.combine.res) +
        geom_point(aes_string(x = "Module", y = "TF", size = "Module"),
          colour = fill.color
        ) +
        labs(x = paste(module, "weight"), y = paste("Top", nrow(module.combine.res), "TFs"))
    }
    # change theme
    rank.plot <- rank.plot +
      theme_classic() +
      theme(
        axis.text.x = element_text(color = "black"),
        axis.text.y = element_text(color = "black"),
        panel.border = element_rect(colour = "black", fill = NA, size = 1)
      )
    return(rank.plot)
  } else {
    stop("The module is not valid, valid values: ", paste(colnames(combine.res), collapse = ", "))
  }
}
