#' Preprocess for Inferring Gene Regulatory Network.
#'
#' @param meta.file File contains sample metadata (rownames: sample).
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
#' @param k Number of principal components to compute, for \code{\link{PcaGrid}}, \code{\link{PcaHubert}}. Used when \code{count.type} is raw and \code{outlier.detection} is TRUE. Default: 2.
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
#' @import ggplot2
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
#' @importFrom cowplot plot_grid
#' @importFrom matrixStats rowVars
#' @importFrom PCAtools biplot
#' @importFrom sva ComBat_seq
#' @importFrom rrcov PcaGrid PcaHubert
#' @importFrom ggrepel geom_text_repel
#' @export
#'
#' @examples
#' library(DEbPeak)
#' count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
#' snon4grn <- PP4GRN(
#'   meta.file = meta.file, group.key = "condition", count.file = count.file,
#'   count.folder = NULL, count.type = "raw", gene.count.filter = 10,
#'   transform.method = "vst", gene.frac.filter = 0.8,
#'   gene.var.filter = 0.5, sample.frac.filter = 0.5
#' )
PP4GRN <- function(meta.file, group.key = NULL, count.file = NULL, count.folder = NULL, count.type = c("raw", "normalized"),
                   count.source = c("htseq-count", "featureCounts", "STAR"), count.col = 2,
                   remove.sample = NULL, outlier.detection = TRUE, rpca.method = c("PcaGrid", "PcaHubert"), k = 2, batch = NULL,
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
    load.list <- Load2Matrix(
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
    message("Remove ", nrow(rmsample.cnt) - nrow(filterCount.cnt), " genes with total counts smaller than: ", gene.count.filter)
    # filter gene by fraction
    if (gene.frac.filter > 1) {
      warning("The gene.frac.filter is bigger than 1, this will remove all genes, skip filtering genes based on gene expression ratio across samples!")
      filterFrac.cnt <- filterCount.cnt
    } else {
      filterCount.genes <- nrow(filterCount.cnt)
      filterFrac.cnt <- filterCount.cnt[rowSums(filterCount.cnt > 0) >= ceiling(gene.frac.filter * ncol(filterCount.cnt)), ]
      filterFrac.genes <- nrow(filterFrac.cnt)
      message("Remove ", filterCount.genes - filterFrac.genes, " genes expressed in less than: ", gene.frac.filter * 100, "% samples.")
    }
    # filter sample by fraction
    if (sample.frac.filter > 1) {
      warning("The sample.frac.filter is bigger than 1, this will remove all samples, skip filtering samples based on expressed gene ratio within sample!")
      filterSample.cnt <- filterFrac.cnt
    } else {
      filterFrac.samples <- ncol(filterFrac.cnt)
      filterSample.cnt <- filterFrac.cnt[, colSums(filterFrac.cnt > 0) >= ceiling(sample.frac.filter * nrow(filterFrac.cnt))]
      filterSample.samples <- ncol(filterSample.cnt)
      message("Remove ", filterFrac.samples - filterSample.samples, " samples with less than: ", sample.frac.filter * 100, "% expressed genes.")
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
      message("Remove ", filterSample.genes - filterVar.genes, " genes with very low variance (bottom: ", gene.var.filter * 100, "%) across samples.")
    }
    return(filterVar.cnt)
  } else {
    raw.dds <- Load2Matrix(
      meta.file = meta.file, group.key = group.key, count.file = count.file, count.folder = count.folder,
      count.source = count.source, count.col = count.col, return.dds = TRUE
    )
    # quality control
    message("Conduct quality control on count matrix!")
    cpm.plot <- CountQC(deobj = raw.dds, group.key = group.key, type = "cpm")
    saturation.plot <- CountQC(deobj = raw.dds, group.key = group.key, type = "saturation", ndepth = 6, min.count = gene.count.filter)

    # filter with counts and save results to dds
    gc.keep.genes <- rowSums(DESeq2::counts(raw.dds, normalized = FALSE)) >= gene.count.filter
    dds <- raw.dds[gc.keep.genes, ]
    message("Remove ", nrow(raw.dds) - nrow(dds), " genes with total counts smaller than: ", gene.count.filter, ". Remain ", nrow(dds), " genes.")

    message("Conduct quality control on samples!")
    sample.correlation.plot <- SampleQC(deobj = dds, transform.method = transform.method, anno.key = group.key)

    message("Conduct PCA analysis!")
    pca.results <- QCPCA(
      deobj = dds, var.genes = NULL, colby = group.key, transform.method = transform.method,
      batch = batch, raw.deobj = raw.dds, min.count = gene.count.filter,
      outlier.detection = outlier.detection, rpca.method = rpca.method, k = k
    )
    dds <- pca.results$deobj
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
      out <- list(CPM = cpm.plot, Saturation = saturation.plot, SampleCorrelation = sample.correlation.plot, PCA = pca.plot, mat = final.cnt)
      return(out)
    } else {
      message("Return normalized count matrix!")
      out <- list(CPM = cpm.plot, Saturation = saturation.plot, SampleCorrelation = sample.correlation.plot, PCA = pca.plot, mat = rmgr.cnt)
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
runARACNeAP <- function(count.mat, regulators = NULL, java.path, out.folder = NULL, mi.pvalue = "1E-8", bootstrap.num = 100,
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
#' Can be obtained through \code{PP4GRN}(for \code{GENIE3}, use \code{return.raw = TRRUE}, for \code{ARACNe-AP/ARACNe}, use \code{return.raw = FALSE}).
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
    invalid.regulators <- setdiff(regulators, invalid.regulators)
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
    weight.mat <- GENIE3::GENIE3(exprMatrix = count.mat, regulators = regulators, ...)
    reg.df <- GENIE3::getLinkList(weight.mat)
  } else if (method == "ARACNe-AP") {
    if (is.null(java.path)) {
      stop("Run ARACNe-AP requires java.path, please set!")
    }
    reg.df <- runARACNeAP(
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
    # filter regulator
    if (is.null(regulators)) {
      message("No regulators provided, the output regulatory links are undirected.")
      weight.mat[lower.tri(weight.mat, diag = TRUE)] <- NA
      reg.df <- na.omit(as.data.frame(as.table(weight.mat)))
      colnames(reg.df) <- c("Node1", "Node2", "weight")
    } else {
      message("With regulators provided (ARACNe), the output regulatory links are directed (first col: regulatory, second col: target).")
      # undirected, symmetric
      both.reg.df <- GENIE3::getLinkList(weight.mat)
      # filter regulatory
      reg.df <- both.reg.df[both.reg.df$regulatoryGene %in% regulators, ]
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
