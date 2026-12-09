# data transformation
DataTrans <- function(obj, transform.method) {
  if (transform.method == "rlog") {
    trans.data <- DESeq2::rlog(obj)
  } else if (transform.method == "vst") {
    trans.data <- DESeq2::vst(obj)
  } else if (transform.method == "ntd") {
    trans.data <- DESeq2::normTransform(obj)
  }
  return(trans.data)
}

PreparePCA <- function(daobj, var.feature.num = NULL, remove.sample = NULL, transform.method = c("rlog", "vst", "ntd")) {
  # identify analysis method
  if (class(daobj) == "DGEList") {
    message("Differential expression analysis with edgeR!")
    # convert to DESeqDataSet
    daobj <- DEFormats::as.DESeqDataSet(daobj)
  } else if (class(daobj) == "DESeqDataSet") {
    message("Differential expression analysis with DESeq2!")
  } else {
    stop("Input object is either DESeq2 or edgeR results!")
  }
  # remove sample
  if (!is.null(remove.sample)) {
    valid.sample <- setdiff(colnames(daobj), remove.sample)
    daobj <- daobj[, valid.sample]
  }
  transform.data <- DataTrans(daobj, transform.method)
  # prepare metadata
  metadata <- SummarizedExperiment::colData(daobj)
  # prepare data for PCA
  trans.data <- SummarizedExperiment::assay(transform.data)
  td.rv <- matrixStats::rowVars(trans.data)
  if (is.null(var.feature.num)) {
    message("Use all features for PCA!")
    select <- order(td.rv, decreasing = TRUE)
  } else {
    message("Use Top: ", var.feature.num, " features for PCA!")
    var.feature.num <- as.integer(var.feature.num)
    select <- order(td.rv, decreasing = TRUE)[seq_len(min(var.feature.num, length(td.rv)))]
  }
  # get final transformed data
  trans.data.used <- t(trans.data[select, ])
  trans_list <- list(td = trans.data.used, metadata = metadata)
  return(trans_list)
}

#' Calculate PCA.
#'
#' @param daobj Object created by DESeq2 or edgeR. Can be obtained through \code{Load2DDS}, \code{ParseGEORNA}, \code{ParseGEOPeak}.
#' @param var.feature.num The number of features with larger variance for PCA. Default: NULL (all features).
#' @param remove.sample Sample(s) to remove. Default: NULL.
#' @param transform.method Data transformation methods, chosen from rlog, vst and ntd. Default: rlog.
#'
#' @return List contains rotated, loadings, variance, sdev, metadata, xvars, yvars, components.
#' @importFrom DEFormats as.DESeqDataSet
#' @importFrom SummarizedExperiment colData assay
#' @importFrom matrixStats rowVars
#' @importFrom DESeq2 rlog vst normTransform
#' @importFrom stats prcomp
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
#' keep.genes <- rowSums(DESeq2::counts(snon.dds, normalized = FALSE)) >= 10
#' snon.dds <- snon.dds[keep.genes, ]
#' pca.res <- PCA(daobj = snon.dds, transform.method = "rlog")
PCA <- function(daobj, var.feature.num = NULL, remove.sample = NULL, transform.method = c("rlog", "vst", "ntd")) {
  # check parameters, default：rlog
  transform.method <- match.arg(arg = transform.method)
  # calculate PCA
  prepare.list <- PreparePCA(daobj = daobj, var.feature.num = var.feature.num, remove.sample = remove.sample, transform.method = transform.method)
  trans.data.used <- prepare.list[["td"]]
  metadata <- prepare.list[["metadata"]]
  pca <- stats::prcomp(trans.data.used)
  percentVar <- pca$sdev^2 / sum(pca$sdev^2) * 100
  # modified from https://github.com/kevinblighe/PCAtools/blob/master/R/pca.R
  pcaobj <- list(
    rotated = data.frame(pca$x),
    loadings = data.frame(pca$rotation),
    variance = percentVar,
    sdev = pca$sdev,
    metadata = metadata,
    xvars = colnames(trans.data.used),
    yvars = rownames(trans.data.used),
    components = colnames(pca$x)
  )
  rownames(pcaobj$rotated) <- pcaobj$yvars
  rownames(pcaobj$loadings) <- pcaobj$xvars
  names(pcaobj$variance) <- pcaobj$components
  return(pcaobj)
}

#' Detect Outlier with Robust PCA.
#'
#' @param daobj Object created by DESeq2 or edgeR. Can be obtained through \code{Load2DDS}, \code{ParseGEORNA}, \code{ParseGEOPeak}.
#' @param var.feature.num The number of features with larger variance for PCA. Default: NULL (all features).
#' @param remove.sample Sample(s) to remove. Default: NULL.
#' @param transform.method Data transformation methods, chosen from rlog, vst and ntd. Default: rlog.
#' @param rpca.method Robust PCA method, chosen from \code{\link{PcaGrid}}, \code{\link{PcaHubert}}. Default: PcaGrid.
#' @param rpca.pc.num Number of principal components to compute, for \code{\link{PcaGrid}}, \code{\link{PcaHubert}}. Default: 2.
#' @param ... Parameter for \code{\link{PcaGrid}}, \code{\link{PcaHubert}}.
#'
#' @return List contains detected outliers and a ggplot2 object.
#' @importFrom DEFormats as.DESeqDataSet
#' @importFrom SummarizedExperiment colData assay
#' @importFrom matrixStats rowVars
#' @importFrom DESeq2 rlog vst normTransform
#' @importFrom rrcov PcaGrid PcaHubert
#' @importFrom ggplot2 ggplot aes geom_point geom_hline geom_vline theme_bw labs theme element_text
#' @importFrom ggrepel geom_text_repel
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
#' keep.genes <- rowSums(DESeq2::counts(snon.dds, normalized = FALSE)) >= 10
#' snon.dds <- snon.dds[keep.genes, ]
#' outlier.res <- OutlierDetection(daobj = snon.dds, var.feature.num = NULL, transform.method = "rlog")
#' outlier.res$outlier
#' outlier.res$plot
OutlierDetection <- function(daobj, var.feature.num = NULL, remove.sample = NULL, transform.method = c("rlog", "vst", "ntd"),
                             rpca.method = c("PcaGrid", "PcaHubert"), rpca.pc.num = 2, ...) {
  # check parameters, default：rlog
  transform.method <- match.arg(arg = transform.method)
  # check rPCA method used
  rpca.method <- match.arg(arg = rpca.method)
  # prepare PCA
  prepare.list <- PreparePCA(daobj = daobj, var.feature.num = var.feature.num, remove.sample = remove.sample, transform.method = transform.method)
  trans.data.used <- prepare.list[["td"]]
  # run PCA
  if (rpca.method == "PcaGrid") {
    pca <- rrcov::PcaGrid(trans.data.used, k = rpca.pc.num, ...)
  } else if (rpca.method == "PcaHubert") {
    pca <- rrcov::PcaHubert(trans.data.used, k = rpca.pc.num, ...)
  }
  # get outiler
  outliers.flag <- pca@flag
  outliers <- names(outliers.flag[which(outliers.flag == FALSE)])
  plot.df <- data.frame(score_distance = pca@sd, orthogonal_distance = pca@od)
  plot.df$SampleName <- rownames(plot.df)
  if (length(outliers) > 0) {
    outliers.df <- data.frame(SampleName = outliers, Type = "outlier")
    message("Detecting ", length(outliers), " outlier(s): ", paste(outliers, collapse = ","))
    plot.df <- as.data.frame(merge(plot.df, outliers.df, by = "SampleName", all.x = TRUE))
  } else {
    plot.df$Type <- NA
  }
  plot.df$Type <- as.character(plot.df$Type)
  plot.df$Type <- ifelse(is.na(plot.df$Type), "normal", plot.df$Type)
  rpca.plot <- ggplot(data = plot.df, aes(x = score_distance, y = orthogonal_distance, color = Type)) +
    geom_point(size = 2) +
    geom_hline(yintercept = pca@cutoff.od, color = "red") +
    geom_vline(xintercept = pca@cutoff.sd, color = "red") +
    theme_bw() +
    ggrepel::geom_text_repel(aes(label = SampleName), show.legend = FALSE) +
    labs(x = "Score distance", y = "Orthogonal distance", title = paste0("Outlier detection with ", rpca.method)) +
    theme(plot.title = element_text(hjust = 0.5))
  rpca.res <- list(outlier = outliers, plot = rpca.plot)
  return(rpca.res)
}

#' PCA for Quality Control, including Outlier Detection and Batch Correction.
#'
#' @param daobj Object created by DESeq2 or edgeR. Can be obtained through \code{Load2DDS}, \code{ParseGEORNA}, \code{ParseGEOPeak}.
#' @param var.feature.num The number of features with larger variance for PCA. Default: NULL (all features).
#' @param remove.sample Sample(s) to remove. Default: NULL.
#' @param transform.method Data transformation methods, chosen from rlog, vst and ntd. Default: rlog.
#' @param batch Batch column to conduct batch correction. Default: NULL (skip batch correction) .
#' @param raw.daobj Object created by DESeq2 or edgeR before filtering with counts. Required when \code{batch} is not NULL. Default: NULL.
#' @param min.count A feature is considered to be detected if the corresponding number of read counts is > \code{min.count}. By default, \code{min.count} = 10.
#' @param group.key Group information to color samples. Default: NULL.
#' @param outlier.detection Logical value. If TRUE, conduct outlier detection with robust PCA. Default: TRUE.
#' @param rpca.method Robust PCA method, chosen from \code{\link{PcaGrid}}, \code{\link{PcaHubert}}. Used when \code{outlier.detection} is TRUE. Default: PcaGrid.
#' @param rpca.pc.num Number of principal components to compute, for \code{\link{PcaGrid}}, \code{\link{PcaHubert}}. Used when \code{outlier.detection} is TRUE. Default: 2.
#' @param ... Parameter for \code{\link{PcaGrid}}, \code{\link{PcaHubert}}.
#'
#' @return List contains all plots, final PCA results, final daobj.
#' @importFrom DEFormats as.DESeqDataSet
#' @importFrom SummarizedExperiment colData assay
#' @importFrom matrixStats rowVars
#' @importFrom DESeq2 rlog vst normTransform counts DESeqDataSetFromMatrix
#' @importFrom stats prcomp
#' @importFrom sva ComBat_seq
#' @importFrom rrcov PcaGrid PcaHubert
#' @importFrom ggplot2 ggplot aes geom_point geom_hline geom_vline theme_bw labs theme element_text margin geom_segment arrow alpha
#' @importFrom ggrepel geom_text_repel
#' @importFrom patchwork wrap_plots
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
#' pca.list <- QCPCA(
#'   daobj = snon.dds, var.feature.num = NULL, remove.sample = NULL, transform.method = "rlog",
#'   outlier.detection = TRUE, rpca.method = "PcaGrid", group.key = "condition"
#' )
#' # for batch correction
#' pca.list <- QCPCA(
#'   daobj = snon.dds, var.feature.num = NULL, remove.sample = NULL, transform.method = "rlog",
#'   outlier.detection = TRUE, rpca.method = "PcaGrid", group.key = "condition",
#'   batch = "XXXXX", raw.daobj = snon.dds # unfiltered daobj
#' )
QCPCA <- function(daobj, var.feature.num = NULL, remove.sample = NULL, transform.method = c("rlog", "vst", "ntd"),
                  batch = NULL, raw.daobj = NULL, min.count = 10, group.key = NULL,
                  outlier.detection = TRUE, rpca.method = c("PcaGrid", "PcaHubert"), rpca.pc.num = 2, ...) {
  # check parameters
  transform.method <- match.arg(arg = transform.method)
  rpca.method <- match.arg(arg = rpca.method)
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
  # filter dds
  keep.genes <- rowSums(DESeq2::counts(daobj, normalized = FALSE)) >= min.count
  daobj <- daobj[keep.genes, ]
  message("Conduct PCA analysis!")
  plot.list <- list()
  raw.pca <- PCA(daobj = daobj, var.feature.num = var.feature.num, remove.sample = remove.sample, transform.method = transform.method)
  metadata <- raw.pca$metadata
  if ((!is.null(group.key)) && (!group.key %in% colnames(metadata))) {
    stop("The group.key: ", group.key, " is not valid, valid values: ", paste(colnames(metadata), collapse = ", "))
  }
  raw.pca.plot <- Biplot(pca = raw.pca, x = "PC1", y = "PC2", group.key = group.key, feature.vec = NULL, feature.num = 0, show.sample = TRUE) +
    labs(title = "PCA before processing") +
    theme(
      plot.title = element_text(hjust = 0.5, margin = margin(0, 0, 0, 0)),
      aspect.ratio = 1,
      legend.position = "bottom"
    )
  plot.list[["raw"]] <- raw.pca.plot
  plot.col <- 1
  pca.res <- raw.pca
  if (!is.null(batch)) {
    if (is.null(raw.daobj)) {
      stop("Batch correction needs dds before filtering!")
    }
    if (batch %in% colnames(raw.pca$metadata)) {
      message("Conduct batch correction!")
      # identify analysis method
      if (class(raw.daobj) == "DGEList") {
        # convert to DESeqDataSet
        raw.daobj <- DEFormats::as.DESeqDataSet(raw.daobj)
      } else if (class(raw.daobj) != "DESeqDataSet") {
        stop("Input object is either DESeq2 or edgeR results!")
      }
      # remove sample
      if (!is.null(remove.sample)) {
        valid.sample <- setdiff(colnames(raw.daobj), remove.sample)
        raw.daobj <- raw.daobj[, valid.sample]
      }
      # get raw counts for batch correction
      raw.counts <- DESeq2::counts(raw.daobj, normalized = FALSE)
      design <- raw.daobj@design
      adjusted.count <- sva::ComBat_seq(as.matrix(raw.counts), batch = as.character(metadata[, batch]), group = NULL)
      # create dds with corrected counts
      daobj <- DESeq2::DESeqDataSetFromMatrix(
        countData = adjusted.count,
        colData = metadata,
        design = design
      )
      # filter dds
      keep.genes <- rowSums(DESeq2::counts(daobj, normalized = FALSE)) >= min.count
      daobj <- daobj[keep.genes, ]
      # after batch correction
      batch.pca <- PCA(daobj = daobj, var.feature.num = var.feature.num, remove.sample = remove.sample, transform.method = transform.method)
      batch.pca.plot <- Biplot(pca = batch.pca, x = "PC1", y = "PC2", group.key = group.key, feature.vec = NULL, feature.num = 0, show.sample = TRUE) +
        labs(title = "PCA after batch correction") +
        theme(
          plot.title = element_text(hjust = 0.5, margin = margin(0, 0, 0, 0)),
          aspect.ratio = 1,
          legend.position = "bottom"
        )
      plot.list[["batch"]] <- batch.pca.plot
      pca.res <- batch.pca
      plot.col <- 2
    } else {
      stop("batch you provided is not in ", colnames(raw.pca$metadata))
    }
  }
  if (outlier.detection) {
    message("Conduct outlier detection!")
    outlier.res <- OutlierDetection(
      daobj = daobj, var.feature.num = var.feature.num, remove.sample = remove.sample,
      rpca.method = rpca.method, transform.method = transform.method, rpca.pc.num = rpca.pc.num, ...
    )
    samples.to.remove <- outlier.res$outlier
    outlier.plot <- outlier.res$plot +
      theme(
        plot.title = element_text(hjust = 0.5, margin = margin(0, 0, 0, 0)),
        aspect.ratio = 1,
        legend.position = "bottom"
      )
    plot.list[["rPCA"]] <- outlier.plot
    # after outliter removal
    outlier.pca <- PCA(daobj = daobj, var.feature.num = var.feature.num, remove.sample = samples.to.remove, transform.method = transform.method)
    outlier.pca.plot <- Biplot(pca = outlier.pca, x = "PC1", y = "PC2", group.key = group.key, feature.vec = NULL, feature.num = 0, show.sample = TRUE) +
      labs(title = "PCA after outliter removal") +
      theme(
        plot.title = element_text(hjust = 0.5, margin = margin(0, 0, 0, 0)),
        aspect.ratio = 1,
        legend.position = "bottom"
      )
    plot.list[["outlier"]] <- outlier.pca.plot
    pca.res <- outlier.pca
    # get dds
    valid.sample <- setdiff(colnames(daobj), samples.to.remove)
    daobj <- daobj[, valid.sample]
    # filter dds
    keep.genes <- rowSums(DESeq2::counts(daobj, normalized = FALSE)) >= min.count
    daobj <- daobj[keep.genes, ]
    plot.col <- 2
  }
  # final plot
  final.pca.plot <- patchwork::wrap_plots(plot.list, ncol = plot.col)
  final.res <- list(plot = final.pca.plot, daobj = daobj, pca = pca.res)
  return(final.res)
}

#' Visualize PCA Results (SCREE plot, biplot, and pairwise biplot).
#'
#' @param pca PCA results of \code{\link{PCA}} or \code{\link{QCPCA}}.
#' @param explain.threshold The threshold of cumulative explained variance (control the horizontal line). Used in SCREE plot. Default: 90.
#' @param line.size The line size for line plot of cumulative explained variance. Used in SCREE plot. Default: 1.
#' @param point.size The point size for point plot of cumulative explained variance, biplot, pairwise biplot. Default: 2.
#' @param x The principal component to display on the x axis. Used in biplot. Default: PC1.
#' @param y The principal component to display on the y axis. Used in biplot. Default: PC2.
#' @param group.key Group information to color samples. Used in biplot and pairwise biplot. Default: NULL.
#' @param label.size The label size for sample name of biplot. Used in biplot. Default: 3.
#' @param feature.vec Vector contains features (genes/peaks, with their influence on PC \code{x} and \code{y}) to show. Used in biplot. Default: NULL.
#' @param feature.num Top feature (gene/peak, descending order according to absolute value of loading, with their influence on PC \code{x} and \code{y}) number to show.
#' Used in biplot. Default: 2.
#' @param pair.pc Vector contains PCs for pairwise biplot. Default: 1:5.
#' @param pair.label.size The label size of principal component represented by each row. Used in pairwise biplot. Default: 4.
#' @param show.sub.labs Logical value, whether to show the x axis and y axis title of every subplot. Used in pairwise biplot. Default: FALSE.
#'
#' @return List of ggplot2 objects.
#' @importFrom ggplot2 ggplot aes geom_bar theme_bw geom_line geom_point labs theme element_text scale_y_continuous expansion geom_hline geom_segment arrow unit alpha annotate theme_void element_blank
#' @importFrom magrittr %>%
#' @importFrom patchwork wrap_plots
#' @importFrom ggrepel geom_label_repel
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
#' pca.list <- QCPCA(
#'   daobj = snon.dds, var.feature.num = NULL, remove.sample = NULL, transform.method = "rlog",
#'   outlier.detection = TRUE, rpca.method = "PcaGrid", group.key = "condition"
#' )
#' PCAPlot(pca.list$pca, group.key = "condition")
PCAPlot <- function(pca, explain.threshold = 90, line.size = 1, point.size = 2,
                    x = "PC1", y = "PC2", group.key = NULL, label.size = 3, feature.vec = NULL, feature.num = 2,
                    pair.pc = 1:5, pair.label.size = 4, show.sub.labs = FALSE) {
  plot.list <- list()
  # scree plot
  scree.plot <- Screeplot(pca = pca, explain.threshold = explain.threshold, point.size = point.size, line.size = line.size)
  plot.list[["scree"]] <- scree.plot
  # biplot
  if (!all(c(x, y) %in% pca$components)) {
    stop("The x: ", x, " and/or y: ", y, " are/is not valid, valid values: ", paste(pca$components, collapse = ", "))
  }
  if ((!is.null(group.key)) && (!group.key %in% colnames(pca$metadata))) {
    stop("The group.key: ", group.key, " is not valid, valid values: ", paste(colnames(pca$metadata), collapse = ", "))
  }
  bi.plot <- Biplot(
    pca = pca, x = x, y = y, group.key = group.key, feature.vec = feature.vec, feature.num = feature.num,
    show.sample = TRUE, point.size = point.size, label.size = label.size
  ) +
    theme(aspect.ratio = 1)
  plot.list[["biplot"]] <- bi.plot
  # pair plot
  pair.components <- paste0("PC", pair.pc)
  if (!all(pair.components %in% pca$components)) {
    stop("The pair.pc: ", pair.pc, " (", paste(pair.components, collapse = ", "), ") is not valid, valid values: ", paste(pca$components, collapse = ", "))
  }
  pair.plot <- Pairplot(
    pca = pca, components = pair.components, group.key = group.key, pair.label.size = pair.label.size,
    point.size = point.size, show.sub.labs = show.sub.labs
  )
  plot.list[["pairs"]] <- pair.plot
  return(plot.list)
}

# modified from https://github.com/kevinblighe/PCAtools/blob/devel/R/screeplot.R
Screeplot <- function(pca, explain.threshold, point.size = 2, line.size = 1) {
  # create a plot object (2-col df) of PC names and explained variance of each
  plot.df <- data.frame(pca$components, pca$variance[pca$components])
  colnames(plot.df) <- c("PC", "Variance")
  plot.df$PC <- factor(plot.df$PC,
    levels = plot.df$PC[seq_along(plot.df$PC)]
  )
  scree.plot <- ggplot(plot.df, aes(x = PC)) +
    geom_bar(aes(y = Variance),
      fill = "dodgerblue",
      width = 0.8, stat = "identity", show.legend = FALSE
    ) +
    theme_bw() +
    geom_line(aes(y = cumsum(Variance), group = 1),
      color = "red", size = line.size, show.legend = FALSE
    ) +
    geom_point(aes(y = cumsum(Variance)),
      color = "red", size = point.size, show.legend = FALSE
    ) +
    labs(x = "Principal component", y = "Explained variation (%)", title = "SCREE plot") +
    theme(plot.title = element_text(hjust = 0.5)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    geom_hline(
      yintercept = explain.threshold,
      linetype = "dashed", colour = "black", size = line.size
    )
  return(scree.plot)
}

# modified from https://github.com/kevinblighe/PCAtools/blob/devel/R/biplot.R
Biplot <- function(pca, x, y, group.key = "condition", feature.vec = NULL, feature.num = 5, show.sample = TRUE,
                   point.size = 2, label.size = 3) {
  plot.df <- data.frame(x = pca$rotated[, x], y = pca$rotated[, y])
  if (is.null(group.key)) {
    plot.df$group <- pca$yvars
    biplot <- ggplot(plot.df, aes(x = x, y = y)) +
      geom_point(aes(color = group), size = point.size, show.legend = FALSE) +
      labs(
        x = paste0(x, ", ", round(pca$variance[x], digits = 2), "% variation"),
        y = paste0(y, ", ", round(pca$variance[y], digits = 2), "% variation")
      )
  } else {
    plot.df$group <- pca$metadata[, group.key]
    biplot <- ggplot(plot.df, aes(x = x, y = y)) +
      geom_point(aes(color = group), size = point.size) +
      labs(
        x = paste0(x, ", ", round(pca$variance[x], digits = 2), "% variation"),
        y = paste0(y, ", ", round(pca$variance[y], digits = 2), "% variation"), color = group.key
      )
  }
  # get top feature.num to display, or use user-supplied feature.vec
  if (!is.null(feature.vec)) {
    # remove ENS gene version information
    if (all(grepl("^ENS", rownames(pca$loadings)))) {
      rownames(pca$loadings) <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = rownames(pca$loadings))
    }
    if (all(grepl("^ENS", feature.vec))) {
      feature.vec <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = feature.vec)
    }
    # validate provided names exist in loadings
    invalid.features <- setdiff(feature.vec, rownames(pca$loadings))
    if (length(invalid.features) > 0) {
      stop("The following features are not present in pca$loadings: ", paste(invalid.features, collapse = ", "))
    }
    valid.features <- intersect(feature.vec, rownames(pca$loadings)) %>% unique()
  } else if (feature.num > 0) {
    xidx <- order(abs(pca$loadings[, x]), decreasing = TRUE)
    yidx <- order(abs(pca$loadings[, y]), decreasing = TRUE)
    valid.features <- unique(c(
      rownames(pca$loadings)[xidx][seq_len(feature.num)],
      rownames(pca$loadings)[yidx][seq_len(feature.num)]
    ))
  } else {
    valid.features <- character()
  }
  if (length(valid.features) > 0) {
    # get scaling parameter to match between variable loadings and rotated loadings
    r <- min(
      (max(pca$rotated[, x]) - min(pca$rotated[, x]) /
        (max(pca$loadings[, x]) - min(pca$loadings[, x]))),
      (max(pca$rotated[, y]) - min(pca$rotated[, y]) /
        (max(pca$loadings[, y]) - min(pca$loadings[, y])))
    )
    biplot <- biplot +
      geom_segment(
        data = pca$loadings[valid.features, ],
        aes(
          x = 0, y = 0,
          xend = pca$loadings[valid.features, x] * r * 1.5,
          yend = pca$loadings[valid.features, y] * r * 1.5
        ),
        arrow = arrow(length = unit(1 / 2, "picas"), ends = "last"),
        show.legend = NA
      ) +
      ggrepel::geom_label_repel(
        data = pca$loadings[valid.features, ],
        aes(
          label = valid.features,
          x = pca$loadings[valid.features, x] * r * 1.5,
          y = pca$loadings[valid.features, y] * r * 1.5
        ),
        xlim = c(NA, NA), ylim = c(NA, NA),
        color = "red", size = label.size, fill = alpha("white", 1 / 4),
        segment.color = "grey50", segment.size = 0.5,
        direction = "both", max.overlaps = 15,
        min.segment.length = 0
      )
  }
  if (show.sample) {
    biplot <- biplot + ggrepel::geom_text_repel(
      data = plot.df,
      aes(label = rownames(pca$metadata)),
      xlim = c(NA, NA), ylim = c(NA, NA),
      size = label.size, segment.color = "grey50", segment.size = 0.5,
      direction = "both", max.overlaps = 15, min.segment.length = 0
    )
  }
  biplot <- biplot +
    theme_bw()
  return(biplot)
}

# modified from https://github.com/kevinblighe/PCAtools/blob/devel/R/pairsplot.R
Pairplot <- function(pca, components, group.key, pair.label.size = 4, point.size = 2, show.sub.labs = FALSE) {
  biplots <- list()
  nplots <- 0
  for (i in seq_along(components)) {
    nplots <- nplots + 1
    biplots[[nplots]] <- ggplot() +
      annotate("text",
        fontface = "bold",
        x = 1, y = 1, size = pair.label.size,
        label = paste0(components[i], "\n", round(pca$variance[components[i]], digits = 2), "% variation")
      ) +
      theme_void() +
      theme(aspect.ratio = 1)
    names(biplots)[nplots] <- "Label"
    for (j in seq_along(components)) {
      if (i != j && i < j) {
        nplots <- nplots + 1
        x <- components[i]
        y <- components[j]
        biplots[[nplots]] <- Biplot(
          pca = pca, x = x, y = y,
          group.key = group.key, feature.vec = NULL, feature.num = 0, show.sample = FALSE,
          point.size = point.size, label.size = 3
        ) +
          theme(
            legend.position = "none",
            aspect.ratio = 1
          )
        if (isFALSE(show.sub.labs)) {
          biplots[[nplots]] <- biplots[[nplots]] +
            theme(
              axis.title.x = element_blank(),
              axis.title.y = element_blank()
            )
        }
        names(biplots)[nplots] <- paste(components[i], "Vs", components[j])
      }
    }
  }
  # assemble plots
  ncol <- nrow <- length(components)
  biplots.final <- list()
  nplots.final <- 0
  nplots.original <- 0
  l <- 0
  for (k in seq_along(components)) {
    numplot <- length(grep(paste0("^", components[k]), names(biplots))) + 1
    l <- numplot
    while (l < length(components)) {
      nplots.final <- nplots.final + 1
      biplots.final[[nplots.final]] <- ggplot() +
        theme_void()
      l <- l + 1
    }
    for (m in seq_len(numplot)) {
      nplots.final <- nplots.final + 1
      nplots.original <- nplots.original + 1
      biplots.final[[nplots.final]] <- biplots[[nplots.original]]
    }
  }
  margin <- theme(
    plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"),
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.caption = element_blank()
  )
  biplots.final <- lapply(biplots.final, "+", margin)
  final.plot <- patchwork::wrap_plots(biplots.final, ncol = ncol, nrow = nrow)
  return(final.plot)
}

#' Export Features with Larger Loading (Feature's Contribution) on Given PCs.
#'
#' @param pca PCA results of \code{\link{PCA}} or \code{\link{QCPCA}}.
#' @param data.type Input data type, chosen from RNA, ChIP, ATAC. Default: RNA.
#' @param peak.anno.key Peak location used to filter peak (do not affect \code{feature.num}), chosen from Promoter, 5' UTR, 3' UTR, Exon, Intron, Downstream, Distal Intergenic, All.
#' Used when \code{data.type} is not RNA. Default: Promoter.
#' @param pc Vector contains PCs for exporting features (genes/peaks). Default: 1:5.
#' @param feature.num Top feature (gene/peak, descending order according to absolute value of loading) number to export for every PC (\code{feature.num} for positive and negative separately).
#' Default: 10.
#'
#' @return Dataframe contains PC, Gene/Peak and Type (Positive or Negative).
#' @importFrom tibble rownames_to_column
#' @importFrom reshape2 melt
#' @importFrom purrr set_names
#' @importFrom dplyr filter group_by top_n mutate arrange desc select
#' @importFrom magrittr %>%
#' @importFrom tidyr separate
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
#' pca.list <- QCPCA(
#'   daobj = snon.dds, var.feature.num = NULL, remove.sample = NULL, transform.method = "rlog",
#'   outlier.detection = TRUE, rpca.method = "PcaGrid", group.key = "condition"
#' )
#' ExportPCFeatures(pca = pca.list$pca, pc = 1:2, feature.num = 200)
ExportPCFeatures <- function(pca, data.type = c("RNA", "ChIP", "ATAC"),
                             peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All"),
                             pc = 1:5, feature.num = 10) {
  # check parameters
  data.type <- match.arg(arg = data.type)
  peak.anno.key <- match.arg(arg = peak.anno.key)

  # prepare pca for different data type
  anno.key.named <- c("P", "5U", "3U", "E", "I", "D", "DI")
  names(anno.key.named) <- c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic")
  if (data.type != "RNA") {
    pca.loading <- pca$loadings %>%
      tibble::rownames_to_column(var = "feature") %>%
      tidyr::separate(feature, sep = "\\|", into = c("peak", "Gene", "Type"))
    if (peak.anno.key == "All") {
      pca.loading <- pca.loading
    } else {
      pca.loading <- pca.loading[pca.loading$Type == anno.key.named[peak.anno.key], ]
    }
    pca.loading <- pca.loading %>%
      dplyr::mutate(name = paste(peak, Gene, Type, sep = "|")) %>%
      dplyr::select(-c(peak, Gene, Type))
    rownames(pca.loading) <- pca.loading$name
    pca.loading$name <- NULL
  } else {
    pca.loading <- as.data.frame(pca$loadings)
  }

  # get used PC
  pc.use <- paste0("PC", pc)
  if (!all(pc.use %in% pca$components)) {
    stop("The pc: ", pc, " (", paste(pc.use, collapse = ", "), ") is not valid, valid values: ", paste(pca$components, collapse = ", "))
  }
  pca.loading.used <- pca.loading[pc.use] %>%
    tibble::rownames_to_column(var = "Gene") %>%
    reshape2::melt(id = "Gene") %>%
    purrr::set_names(c("Gene", "PC", "Loadding"))
  pc_positive_top <- pca.loading.used %>%
    dplyr::filter(Loadding > 0) %>%
    dplyr::group_by(PC) %>%
    dplyr::top_n(feature.num) %>%
    dplyr::mutate(Type = "Positive") %>%
    dplyr::arrange(PC, dplyr::desc(Loadding))
  pc_negative_top <- pca.loading.used %>%
    dplyr::filter(Loadding < 0) %>%
    dplyr::group_by(PC) %>%
    dplyr::top_n(-feature.num) %>%
    dplyr::mutate(Type = "Negative") %>%
    dplyr::arrange(PC, Loadding)
  # combine pos and neg values
  pc_top_gene <- rbind(pc_positive_top, pc_negative_top) %>%
    as.data.frame() %>%
    dplyr::arrange(PC) %>%
    dplyr::select(c(PC, Gene, Loadding, Type))
  if (data.type != "RNA") {
    colnames(pc_top_gene) <- gsub(pattern = "^Gene$", replacement = "Peak", x = colnames(pc_top_gene))
  }
  return(pc_top_gene)
}

# bar plot for loading information
LoadingBar <- function(pca, data.type = c("RNA", "ChIP", "ATAC"),
                       peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All"),
                       pc = 1:5, feature.num = 10, plot.col = 2) {
  loading.info <- ExportPCFeatures(
    pca = pca, data.type = data.type, peak.anno.key = peak.anno.key,
    pc = pc, feature.num = feature.num
  )
  if (data.type != "RNA") {
    x.name <- "Peak"
  } else {
    x.name <- "Gene"
  }
  # get used PC
  pc.use <- paste0("PC", pc)
  plot.list <- list()
  for (pcu in pc.use) {
    pcu.loadding <- loading.info[loading.info$PC == pcu, ] %>% dplyr::arrange(dplyr::desc(Loadding))
    pcu.loadding[, x.name] <- factor(pcu.loadding[, x.name], levels = unique(pcu.loadding[, x.name]))
    plot.list[[pcu]] <- ggplot(pcu.loadding, aes_string(x = x.name, y = "Loadding", fill = "Type")) +
      geom_bar(stat = "identity", show.legend = FALSE) +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
      labs(title = paste0("Lodding info of ", pcu)) +
      theme(plot.title = element_text(hjust = 0.5))
  }
  loading.bar.plot <- patchwork::wrap_plots(plot.list, ncol = plot.col)
  return(loading.bar.plot)
}

# heatmap for loading
LoadingHeat <- function(daobj, pca, data.type = c("RNA", "ChIP", "ATAC"),
                        peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All"),
                        pc = 1:5, feature.num = 10, plot.col = 2) {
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
  # size factor or not
  metadata <- SummarizedExperiment::colData(daobj)
  if (!"sizeFactor" %in% colnames(metadata)) {
    daobj <- DESeq2::estimateSizeFactors(daobj)
  }
  # get normalized data
  normalized.counts <- DESeq2::counts(daobj, normalized = TRUE)
  norm.matrix <- t(as.matrix(log2(normalized.counts + 1)))
  # get loading features
  loading.info <- ExportPCFeatures(
    pca = pca, data.type = data.type, peak.anno.key = peak.anno.key,
    pc = pc, feature.num = feature.num
  )
  if (data.type != "RNA") {
    f.tag <- "Peak"
  } else {
    f.tag <- "Gene"
  }
  # get used PC
  pc.use <- paste0("PC", pc)
  plot.list <- list()
  for (pcu in pc.use) {
    pcu.loadding <- loading.info[loading.info$PC == pcu, ] %>% dplyr::arrange(desc(Loadding))
    pcu.norm.matrix <- norm.matrix[, pcu.loadding[, f.tag]]
    pcu.norm.matrix.scale <- scale(pcu.norm.matrix)
    pcu.norm.matrix.scale[pcu.norm.matrix.scale > 2] <- 2
    pcu.norm.matrix.scale[pcu.norm.matrix.scale <- 2] <- -2
    pcu.heat <- ComplexHeatmap::pheatmap(pcu.norm.matrix.scale,
      cluster_cols = FALSE, legend = FALSE, name = " ",
      main = paste0("Loading heatmap of ", pcu)
    )
    plot.list[[pcu]] <- ggplotify::as.ggplot(grid::grid.grabExpr(ComplexHeatmap::draw(pcu.heat)))
  }
  loading.heat.plot <- patchwork::wrap_plots(plot.list, ncol = plot.col)
  return(loading.heat.plot)
}

#' Visualize Features with Larger Loading (Feature's Contribution) on Given PCs.
#'
#' @param pca PCA results of \code{\link{PCA}} or \code{\link{QCPCA}}.
#' @param type Loading plot type, chosen from bar, heat. Default: bar.
#' @param daobj Object created by DESeq2 or edgeR. Required when \code{type} is heat. Default: NULL.
#' @param data.type Input data type, chosen from RNA, ChIP, ATAC. Default: RNA.
#' @param peak.anno.key Peak location, chosen from Promoter, 5' UTR, 3' UTR, Exon, Intron, Downstream, Distal Intergenic, All.
#' Used when  \code{data.type} is not RNA. Default: Promoter.
#' @param pc Vector contains PCs for plotting. Default: 1:5.
#' @param feature.num Top feature (gene/peak, descending order according to absolute value of loading) number of every PC to plot (\code{feature.num} for positive and negative separately).
#' Default: 10.
#' @param plot.col Column of final plots. Default: 2.
#'
#' @return Loading plot.
#' @importFrom tibble rownames_to_column
#' @importFrom reshape2 melt
#' @importFrom purrr set_names
#' @importFrom dplyr filter group_by top_n mutate arrange desc select
#' @importFrom magrittr %>%
#' @importFrom ggplot2 ggplot aes_string geom_bar theme_bw theme element_text labs
#' @importFrom DEFormats as.DESeqDataSet
#' @importFrom SummarizedExperiment colData assay
#' @importFrom DESeq2 counts estimateSizeFactors
#' @importFrom ComplexHeatmap pheatmap draw
#' @importFrom ggplotify as.ggplot
#' @importFrom grid grid.grabExpr
#' @importFrom patchwork wrap_plots
#' @importFrom tidyr separate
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
#' pca.list <- QCPCA(
#'   daobj = snon.dds, var.feature.num = NULL, remove.sample = NULL, transform.method = "rlog",
#'   outlier.detection = TRUE, rpca.method = "PcaGrid", group.key = "condition"
#' )
#' LoadingPlot(pca = pca.list$pca, type = "bar")
#' LoadingPlot(pca = pca.list$pca, type = "heat", daobj = dds)
LoadingPlot <- function(pca, type = c("bar", "heat"), daobj = NULL,
                        data.type = c("RNA", "ChIP", "ATAC"),
                        peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All"),
                        pc = 1:5, feature.num = 10, plot.col = 2) {
  # check plot type
  type <- match.arg(arg = type)
  data.type <- match.arg(arg = data.type)
  peak.anno.key <- match.arg(arg = peak.anno.key)

  if (type == "heat") {
    if (is.null(daobj)) {
      stop("Please provide daobj when creating loading heatmap!")
    } else {
      loading.plot <- LoadingHeat(
        daobj = daobj, pca = pca, data.type = data.type, peak.anno.key = peak.anno.key,
        pc = pc, feature.num = feature.num, plot.col = plot.col
      )
    }
  } else if (type == "bar") {
    loading.plot <- LoadingBar(
      pca = pca, data.type = data.type, peak.anno.key = peak.anno.key,
      pc = pc, feature.num = feature.num, plot.col = plot.col
    )
  }
  return(loading.plot)
}

#' GO Enrichment on Features with Larger Loading (Feature's Contribution) on Given PCs.
#'
#' @param pca PCA results of \code{\link{PCA}} or \code{\link{QCPCA}}.
#' @param org.anno.list List contains OrgDB. Can be obtained through \code{PrepareOrgAnno}.
#' @param pc Vector contains PCs for enrichment analysis. Default: 1:5.
#' @param feature.num Top feature (gene/peak, descending order according to absolute value of loading) number of every PC to perform enrichment analysis (\code{feature.num} for positive and negative separately).
#' Default: 200.
#' @param gene.type Gene name type. For peak-related data, corresponding to the gene name type of second field (peak|(gene)|annoType).
#' Valid values should be in \code{AnnotationDbi::columns(org.anno.list$OrgDB)}.
#' Possible values are ENSEMBL, ENTREZID, SYMBOL, GID. Default: ENSEMBL.
#' @param data.type Input data type, chosen from RNA, ChIP, ATAC. Default: RNA.
#' @param peak.anno.key Peak location used to filter peak (do not affect \code{feature.num}), chosen from Promoter, 5' UTR, 3' UTR, Exon, Intron, Downstream, Distal Intergenic, All.
#' Used when \code{data.type} is not RNA. Default: Promoter.
#' @param go.type GO enrichment type, chosen from ALL, BP, MF, CC. Default: ALL.
#' @param enrich.pvalue Cutoff value of pvalue. Default: 0.05.
#' @param enrich.qvalue Cutoff value of qvalue. Default: 0.05.
#' @param padj.method One of holm, hochberg, hommel, bonferroni, BH, BY, fdr, none. Default: BH.
#' @param show.term Number of enrichment term to show. Default: 15.
#' @param str.width Length of enrichment term in plot. Default: 30.
#' @param save Logical value, whether to save all results. Default: FALSE.
#' @param plot.size Vector contains the width (first element) and height (second element) of saved plots. Used when \code{save} is TRUE. Default: c(7, 9).
#' @param out.folder Folder to save enrichment results. Used when \code{save} is TRUE. Default: NULL (current wording directory).
#'
#' @return If \code{save} is TRUE, return NULL (all results are in \code{out.folder}), else return list contains all results.
#' @importFrom tibble rownames_to_column
#' @importFrom reshape2 melt
#' @importFrom purrr set_names
#' @importFrom dplyr filter group_by top_n mutate arrange desc select
#' @importFrom magrittr %>%
#' @importFrom clusterProfiler enrichGO filter
#' @importFrom enrichplot dotplot
#' @importFrom ggplot2 scale_y_discrete theme element_text ggplot theme_void geom_text aes xlab ggsave
#' @importFrom stringr str_wrap
#' @importFrom tidyr separate
#' @importFrom AnnotationDbi columns
#' @importFrom stats na.omit
#' @importFrom utils write.table
#' @importFrom grDevices pdf dev.off
#' @importFrom patchwork wrap_plots
#' @export
#'
#' @examples
#' library(DESeq2)
#' library(DEbPeak)
#' # prepare annotation
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
#' snon.dds <- Load2DDS(
#'   meta.file = meta.file, group.key = "condition", count.file = count.file,
#'   count.folder = NULL, return.dds = TRUE
#' )
#' pca.list <- QCPCA(
#'   daobj = snon.dds, var.feature.num = NULL, remove.sample = NULL, transform.method = "rlog",
#'   outlier.detection = TRUE, rpca.method = "PcaGrid", group.key = "condition"
#' )
#' loading.go.list <- LoadingGO(pca.list$pca, org.anno.list = mmu.anno.list, gene.type = "ENSEMBL", go.type = "BP", padj.method = "BH", save = FALSE)
LoadingGO <- function(pca, org.anno.list, pc = 1:5, feature.num = 200, gene.type = "ENSEMBL", data.type = c("RNA", "ChIP", "ATAC"),
                      peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All"),
                      go.type = c("ALL", "BP", "MF", "CC"), enrich.pvalue = 0.05, enrich.qvalue = 0.05,
                      padj.method = c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY", "fdr", "none"),
                      show.term = 15, str.width = 30, save = FALSE, plot.size = c(7, 9), out.folder = NULL) {
  # check parameter
  data.type <- match.arg(arg = data.type)
  peak.anno.key <- match.arg(arg = peak.anno.key)
  go.type <- match.arg(arg = go.type)
  padj.method <- match.arg(arg = padj.method)
  # get positive and negative genes
  pc.loading.genes <- ExportPCFeatures(
    pca = pca, data.type = data.type, peak.anno.key = peak.anno.key,
    pc = pc, feature.num = feature.num
  )
  # prepare genes for ChIP-seq and ATAC-seq
  if (data.type != "RNA") {
    pc.loading.genes$Gene <- gsub(pattern = ".*\\|(.*)\\|.*", replacement = "\\1", x = pc.loading.genes$Peak)
  }
  # prepare org db
  org.anno.names <- names(org.anno.list)
  if (!"OrgDB" %in% org.anno.names) {
    stop("The required OrgDB is not in org.anno.list. You can use PrepareOrgAnno to generate org.anno.list!")
  }
  if (save) {
    # set output folder
    if (is.null(out.folder)) {
      out.folder <- getwd()
    }
    if (!dir.exists(out.folder)) {
      message(out.folder, " does not exist, create automatically!")
      dir.create(out.folder, recursive = TRUE)
    }
    for (pce in paste0("PC", pc)) {
      pc.gene.df <- pc.loading.genes[pc.loading.genes$PC == pce, ]
      # on PC positive genes
      pc.positive.genes <- pc.gene.df[pc.gene.df$Type == "Positive", "Gene"] %>% unique()
      pc.positive.folder <- file.path(out.folder, pce, "Positive")
      dir.create(pc.positive.folder, showWarnings = FALSE, recursive = TRUE)
      SingleFE(
        genes = pc.positive.genes, out.folder = pc.positive.folder, regulation = paste0(pce, "_Positive"),
        org.anno.list = org.anno.list, gene.type = gene.type,
        enrich.type = "GO", go.type = go.type, enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
        padj.method = padj.method, show.term = show.term, str.width = str.width,
        plot.size = plot.size, save = save
      )
      # on PC negative genes
      pc.negative.genes <- pc.gene.df[pc.gene.df$Type == "Negative", "Gene"] %>% unique()
      pc.negative.folder <- file.path(out.folder, pce, "Negative")
      dir.create(pc.negative.folder, showWarnings = FALSE, recursive = TRUE)
      SingleFE(
        genes = pc.negative.genes, out.folder = pc.negative.folder, regulation = paste0(pce, "_Negative"),
        org.anno.list = org.anno.list, gene.type = gene.type,
        enrich.type = "GO", go.type = go.type, enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
        padj.method = padj.method, show.term = show.term, str.width = str.width,
        plot.size = plot.size, save = save
      )
    }
    return(NULL)
  } else {
    loading.go.results <- list()
    for (pce in paste0("PC", pc)) {
      pc.gene.df <- pc.loading.genes[pc.loading.genes$PC == pce, ]
      # on PC positive genes
      pc.positive.genes <- pc.gene.df[pc.gene.df$Type == "Positive", "Gene"] %>% unique()
      pc.positive.go <- SingleFE(
        genes = pc.positive.genes, out.folder = NULL, regulation = paste0(pce, "_Positive"),
        org.anno.list = org.anno.list, gene.type = gene.type,
        enrich.type = "GO", go.type = go.type, enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
        padj.method = padj.method, show.term = show.term, str.width = str.width,
        plot.size = plot.size, save = save
      )
      # on PC negative genes
      pc.negative.genes <- pc.gene.df[pc.gene.df$Type == "Negative", "Gene"] %>% unique()
      pc.negative.go <- SingleFE(
        genes = pc.negative.genes, out.folder = NULL, regulation = paste0(pce, "_Negative"),
        org.anno.list = org.anno.list, gene.type = gene.type,
        enrich.type = "GO", go.type = go.type, enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
        padj.method = padj.method, show.term = show.term, str.width = str.width,
        plot.size = plot.size, save = save
      )
      pc.go.results <- list(Positive = pc.positive.go$GO, Negative = pc.negative.go$GO)
      loading.go.results[[pce]] <- pc.go.results
    }
    return(loading.go.results)
  }
}

#' 3D PCA Plot.
#'
#' @param pca PCA results of \code{\link{PCA}} or \code{\link{QCPCA}}.
#' @param x The principal component to display on the x axis. Default: PC1.
#' @param y The principal component to display on the y axis. Default: PC2.
#' @param z The principal component to display on the z axis. Default: PC3.
#' @param group.key Group information to color the points. When set NULL, select first column of metadata. Default: NULL.
#' @param color Colors used. When set NULL, select color from Set1 of \code{RColorBrewer} package. Default: NULL.
#' @param cex Point size. Default: 1.5.
#' @param col Point edge color. Default: black.
#' @param ticktype Axis ticktype, chosen from: detailed and simple. Default: detailed.
#' @param bty The type of the box, the default draws only the back panels,
#' chosen from: f, b, b2, g, bl, bl2, u, n. Default: g.
#' @param box Should the bounding box for the surface be displayed. Default: TRUE.
#' @param theta Angles defining the viewing direction. \code{theta} gives the azimuthal direction. Default: 140.
#' @param phi Angles defining the viewing direction. \code{phi} gives the colatitude direction. Default: 20.
#' @param d a value which can be used to vary the strength of the perspective transformation.
#' Values of d greater than 1 will lessen the perspective effect and
#' values less and 1 will exaggerate it. Default: 3.
#' @param colkey \code{\link{colkey}}. Default: FALSE.
#' @param label.size Label font size. Default: 0.5.
#' @param legend.pos Legend position. Default: bottom.
#' @param legend.horiz Logical; if TRUE, set the legend horizontally rather than
#' vertically (specifying horiz overrides the ncol specification). Default: TRUE.
#' @param legend.inset Inset distance(s) from the margins as a fraction of the plot region when
#' legend is placed by keyword. Default: -0.1.
#' @param legend.bg The background color for the legend box.
#' Note that this is only used if bty != "n". Default: white.
#' @param legend.bty The type of box to be drawn around the legend,
#' chosen from 0 and n. Default: n.
#' @param legend.ncol The number of columns in which to set the legend items.
#' Default: NULL (set the legend horizontally).
#' @param main Title of the plot. Default: NULL.
#' @param ... Parameters for \code{\link{scatter3D}}.
#'
#' @return 3D PCA plot.
#' @importFrom grDevices colorRampPalette
#' @importFrom RColorBrewer brewer.pal
#' @importFrom plot3D scatter3D text3D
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
#' pca.list <- QCPCA(
#'   daobj = snon.dds, var.feature.num = NULL, remove.sample = NULL, transform.method = "rlog",
#'   outlier.detection = TRUE, rpca.method = "PcaGrid", group.key = "condition"
#' )
#' PCA3D(pca = pca.list$pca, group.key = "condition", main = "3D PCA")
PCA3D <- function(pca, x = "PC1", y = "PC2", z = "PC3", group.key = NULL,
                  color = NULL, cex = 1.5, col = "black", ticktype = "detailed", bty = "g",
                  box = TRUE, theta = 140, phi = 20, d = 3, colkey = FALSE, label.size = 0.5,
                  legend.pos = "bottom", legend.horiz = TRUE, legend.inset = -0.1,
                  legend.bg = "white", legend.bty = "n", legend.ncol = NULL, main = NULL, ...) {
  # get plot info and meta info
  pca.rotated <- pca$rotated
  pca.meta <- pca$metadata %>% as.data.frame()
  if (is.null(group.key)) {
    group.key <- colnames(pca.meta)[1]
  } else if (!group.key %in% colnames(pca.meta)) {
    stop("The group.key: ", group.key, " is not valid, valid values: ", paste(colnames(pca.meta), collapse = ", "))
  }
  if (!all(c(x, y, z) %in% pca$components)) {
    stop("The x: ", x, ", y: ", y, ", and/or z: ", z, " are/is not valid, valid values: ", paste(pca$components, collapse = ", "))
  }
  # get plot colors
  if (is.null(color)) {
    getPalette <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))
    color.len <- length(unique(as.character(pca.meta[, group.key])))
    color.used <- getPalette(color.len)
    point.colors <- color.used[as.integer(as.factor(pca.meta[, group.key]))]
  } else {
    color.len <- length(unique(as.character(pca.meta[, group.key])))
    if (color.len != length(color)) {
      stop("Color provided does not match ", group.key)
    }
    color.used <- color
    point.colors <- color.used[as.integer(as.factor(pca.meta[, group.key]))]
  }
  # create 3D plot
  plot3D::scatter3D(
    x = pca.rotated[, x], y = pca.rotated[, y], z = pca.rotated[, z],
    pch = 21, cex = cex, col = col, bg = point.colors,
    xlab = x, ylab = y, zlab = z,
    ticktype = ticktype, bty = bty, box = box,
    theta = theta, phi = phi, d = d, colkey = colkey, main = main, ...
  )
  plot3D::text3D(
    x = pca.rotated[, x], y = pca.rotated[, y], z = pca.rotated[, z], labels = rownames(pca.meta),
    add = TRUE, colkey = FALSE, cex = label.size
  )
  if (is.null(legend.ncol)) {
    graphics::legend(
      x = legend.pos, legend = levels(as.factor(pca.meta[, group.key])), pch = 21,
      pt.bg = color.used, bg = legend.bg, bty = legend.bty,
      inset = legend.inset, xpd = TRUE, horiz = legend.horiz
    )
  } else {
    graphics::legend(
      x = legend.pos, legend = levels(as.factor(pca.meta[, group.key])), pch = 21,
      pt.bg = color.used, bg = legend.bg, bty = legend.bty,
      inset = legend.inset, xpd = TRUE, ncol = legend.ncol
    )
  }
}

#' Interactive 3D PCA Plot.
#'
#' @param pca PCA results of \code{\link{PCA}} or \code{\link{QCPCA}}.
#' @param x The principal component to display on the x axis. Default: PC1.
#' @param y The principal component to display on the y axis. Default: PC2.
#' @param z The principal component to display on the z axis. Default: PC3.
#' @param group.key Group information to color the points. When set NULL, select first column of metadata. Default: NULL.
#' @param color Colors used. When set NULL, select color from Set1 of \code{RColorBrewer} package. Default: NULL.
#'
#' @return A plotly object.
#' @importFrom grDevices colorRampPalette
#' @importFrom RColorBrewer brewer.pal
#' @importFrom plotly plot_ly layout
#' @importFrom magrittr %>%
#' @importFrom purrr set_names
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
#' pca.list <- QCPCA(
#'   daobj = snon.dds, var.feature.num = NULL, remove.sample = NULL, transform.method = "rlog",
#'   outlier.detection = TRUE, rpca.method = "PcaGrid", group.key = "condition"
#' )
#' PCA3Di(pca = pca.list$pca, group.key = "condition")
PCA3Di <- function(pca, x = "PC1", y = "PC2", z = "PC3", group.key = NULL,
                   color = NULL) {
  # get plot info and meta info
  pca.rotated <- pca$rotated
  pca.meta <- pca$metadata %>% as.data.frame()
  if (is.null(group.key)) {
    group.key <- colnames(pca.meta)[1]
  } else if (!group.key %in% colnames(pca.meta)) {
    stop("group.key you provided is not in ", colnames(pca.meta))
  }
  # get plot colors
  if (is.null(color)) {
    getPalette <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))
    color.len <- length(unique(as.character(pca.meta[, group.key])))
    color.used <- getPalette(color.len)
    # point.colors <- color.used[as.integer(as.factor(pca.meta[, group.key]))]
  } else {
    color.len <- length(unique(as.character(pca.meta[, group.key])))
    if (color.len != length(color)) {
      stop("Color provided does not match ", group.key)
    }
    color.used <- color
    # point.colors <- color.used[as.integer(as.factor(pca.meta[, group.key]))]
  }
  # create 3D plot
  pca.used <- pca.rotated[c(x, y, z)]
  colnames(pca.used) <- c("x", "y", "z")
  # add metadata
  pca.plot <- merge(pca.used, pca.meta[, group.key, drop = FALSE], by = 0) %>%
    as.data.frame() %>%
    purrr::set_names(c("Sample", "x", "y", "z", "group"))
  # create plot
  pca3d <- plotly::plot_ly(pca.plot,
    x = ~x, y = ~y, z = ~z, color = ~group, colors = color.used,
    type = "scatter3d", mode = "markers", text = pca.plot$Sample, hoverinfo = "text"
  ) %>%
    plotly::layout(scene = list(
      xaxis = list(title = x),
      yaxis = list(title = y),
      zaxis = list(title = z),
      aspectratio = list(x = 1, y = 1, z = 1)
    ))
  pca3d
}
