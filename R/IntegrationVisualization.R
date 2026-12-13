# prepare venn plot dataframe
PrepareVenn <- function(key, named.vec) {
  if (key %in% names(named.vec)) {
    if (named.vec[key] >= 1) {
      return(paste0(key, 1:named.vec[key]))
    } else {
      return(NULL)
    }
  } else {
    return(NULL)
  }
}

#' Create Venn Diagram for Two Integration Results.
#'
#' @param inte.res Integration results. Can be obtained through \code{RNAbPeak}, \code{PeakbPeak}, \code{RNAbRNA}, \code{RNAbCA}.
#' @param inte.type The integration type, chosen from RNAbPeak, RNAbCA, RNAbRNA, PeakbPeak. Default: RNAbPeak.
#' @param peak.type Used when \code{inte.type} is RNAbPeak. The source of peaks, chosen from ATAC, ChIP. Default: ChIP.
#' @param peak.mode Used when \code{inte.type} is RNAbPeak or PeakbPeak. The source of peak results, chosen from consensus (peak annotation) and diff (differential analysis results).
#' Default: consensus.
#' @param gene.key Column name in \code{inte.res} that represents gene to stat. Default: NULL (the first column).
#' @param ... Parameters for \code{\link{ggvenn}}.
#'
#' @return A ggplot2 object.
#' @importFrom magrittr %>%
#' @importFrom tibble deframe
#' @importFrom dplyr distinct filter
#' @importFrom rlang .data
#' @importFrom tidyr separate_rows
#' @importFrom ggvenn ggvenn
#' @export
#'
#' @examples
#' library(holoReg)
#' # consensus mode
#' InteVenn(inte.res = consensus.df, inte.type = "RNAbPeak", peak.type = "ChIP", peak.mode = "consensus")
#' # diff mode
#' InteVenn(inte.res = diff.df, inte.type = "RNAbPeak", peak.type = "ATAC", peak.mode = "diff")
#' # enhancer
#' InteVenn(inte.res = enhancer.df, inte.type = "RNAbPeak", peak.type = "ChIP", peak.mode = "diff")
#' # RNA-seq, ChIP-seq, ATAC-seq
#' InteVenn(inte.res = rna.chip.atac, inte.type = "RNAbCA")
#' # RNA-seq, RNA-seq
#' InteVenn(inte.res = rna.inte, inte.type = "RNAbRNA")
#' # ChIP-seq, ATAC-seq
#' InteVenn(inte.res = chip.atac, inte.type = "PeakbPeak", peak.mode = "consensus")
InteVenn <- function(inte.res, inte.type = c("RNAbPeak", "RNAbCA", "RNAbRNA", "PeakbPeak"), peak.type = c("ChIP", "ATAC"),
                     peak.mode = c("consensus", "diff"), gene.key = NULL, ...) {
  # check parameters
  inte.type <- match.arg(arg = inte.type)
  peak.type <- match.arg(arg = peak.type)
  peak.mode <- match.arg(arg = peak.mode)
  # prepare gene.key
  if (is.null(gene.key)) {
    gene.key <- colnames(inte.res)[1]
  }
  if (!gene.key %in% colnames(inte.res)) {
    stop("The gene.key: ", gene.key, " you provided is not valid, valid values: ", paste(colnames(inte.res), collapse = ", "))
  }
  CheckColumns(inte.res, c("Type"))
  inte.res <- inte.res %>%
    tidyr::separate_rows(.data[[gene.key]], sep = ",,") %>%
    dplyr::filter(.data[[gene.key]] != "NA") %>%
    dplyr::filter(!is.na(.data[[gene.key]])) %>%
    dplyr::distinct(.data[[gene.key]], .data[["Type"]], .keep_all = TRUE)
  # get gene summary
  type.summary <- table(inte.res$Type) %>%
    as.data.frame() %>%
    tibble::deframe()
  # create venn plot
  if (inte.type == "RNAbPeak") {
    if (peak.mode == "consensus") {
      # create number vector
      Peak.vec <- c(
        PrepareVenn("Peak", type.summary), PrepareVenn("UPbPeak", type.summary),
        PrepareVenn("DOWNbPeak", type.summary)
      )
      UP.vec <- c(PrepareVenn("UP", type.summary), PrepareVenn("UPbPeak", type.summary))
      DOWN.vec <- c(PrepareVenn("DOWN", type.summary), PrepareVenn("DOWNbPeak", type.summary))
      # create plot list
      plot.list <- list()
      plot.list[[peak.type]] <- Peak.vec
      plot.list[["UP"]] <- UP.vec
      plot.list[["DOWN"]] <- DOWN.vec
    } else if (peak.mode == "diff") {
      # create number vector
      # peak up related
      Peak.up.vec <- c(
        PrepareVenn("Down_Up", type.summary), PrepareVenn("Up_Up", type.summary),
        PrepareVenn("PeakUp", type.summary)
      )
      # peak down related
      Peak.down.vec <- c(
        PrepareVenn("Down_Down", type.summary), PrepareVenn("Up_Down", type.summary),
        PrepareVenn("PeakDown", type.summary)
      )
      # RNA up related
      RNA.up.vec <- c(
        PrepareVenn("Up_Up", type.summary), PrepareVenn("Up_Down", type.summary),
        PrepareVenn("RNAUp", type.summary)
      )
      # RNA down related
      RNA.down.vec <- c(
        PrepareVenn("Down_Up", type.summary), PrepareVenn("Down_Down", type.summary),
        PrepareVenn("RNADown", type.summary)
      )
      # create plot list
      plot.list <- list()
      plot.list[[paste(peak.type, "UP", sep = " ")]] <- Peak.up.vec
      plot.list[[paste(peak.type, "DOWN", sep = " ")]] <- Peak.down.vec
      plot.list[["RNA UP"]] <- RNA.up.vec
      plot.list[["RNA DOWN"]] <- RNA.down.vec
    }
    plot <- ggvenn::ggvenn(plot.list, ...)
  } else if (inte.type == "RNAbCA") {
    # create number vector
    ChIP.vec <- c(
      PrepareVenn("ChIP", type.summary), PrepareVenn("ChIPbATAC", type.summary),
      PrepareVenn("UPbChIP", type.summary), PrepareVenn("DOWNbChIP", type.summary),
      PrepareVenn("UPbPeak", type.summary), PrepareVenn("DOWNbPeak", type.summary)
    )
    ATAC.vec <- c(
      PrepareVenn("ATAC", type.summary), PrepareVenn("ChIPbATAC", type.summary),
      PrepareVenn("UPbATAC", type.summary), PrepareVenn("DOWNbATAC", type.summary),
      PrepareVenn("UPbPeak", type.summary), PrepareVenn("DOWNbPeak", type.summary)
    )
    UP.vec <- c(
      PrepareVenn("UP", type.summary), PrepareVenn("UPbChIP", type.summary),
      PrepareVenn("UPbATAC", type.summary), PrepareVenn("UPbPeak", type.summary)
    )
    DOWN.vec <- c(
      PrepareVenn("DOWN", type.summary), PrepareVenn("DOWNbChIP", type.summary),
      PrepareVenn("DOWNbATAC", type.summary), PrepareVenn("DOWNbPeak", type.summary)
    )
    # create plot
    plot.list <- list()
    plot.list[["UP"]] <- UP.vec
    plot.list[["DOWN"]] <- DOWN.vec
    plot.list[["ChIP"]] <- ChIP.vec
    plot.list[["ATAC"]] <- ATAC.vec
    plot <- ggvenn::ggvenn(plot.list, ...)
  } else if (inte.type == "PeakbPeak") {
    if (peak.mode == "consensus") {
      peak1.vec <- c(
        PrepareVenn("Peak1", type.summary), PrepareVenn("Common", type.summary)
      )
      peak2.vec <- c(
        PrepareVenn("Peak2", type.summary), PrepareVenn("Common", type.summary)
      )
      # create plot list
      plot.list <- list()
      plot.list[["Peak1"]] <- peak1.vec
      plot.list[["Peak2"]] <- peak2.vec
    } else if (peak.mode == "diff") {
      # create number vector
      # Peak1 up related
      Peak1.up.vec <- c(
        PrepareVenn("Up_Up", type.summary), PrepareVenn("Up_Down", type.summary),
        PrepareVenn("Peak1_Up", type.summary)
      )
      # Peak1 down related
      Peak1.down.vec <- c(
        PrepareVenn("Down_Up", type.summary), PrepareVenn("Down_Down", type.summary),
        PrepareVenn("Peak1_Down", type.summary)
      )
      # Peak2 up related
      Peak2.up.vec <- c(
        PrepareVenn("Down_Up", type.summary), PrepareVenn("Up_Up", type.summary),
        PrepareVenn("Peak2_Up", type.summary)
      )
      # Peak2 down related
      Peak2.down.vec <- c(
        PrepareVenn("Down_Down", type.summary), PrepareVenn("Up_Down", type.summary),
        PrepareVenn("Peak2_Down", type.summary)
      )
      # create plot list
      plot.list <- list()
      plot.list[["Peak1 UP"]] <- Peak1.up.vec
      plot.list[["Peak1 DOWN"]] <- Peak1.down.vec
      plot.list[["Peak2 UP"]] <- Peak2.up.vec
      plot.list[["Peak2 DOWN"]] <- Peak2.down.vec
    }
    plot <- ggvenn::ggvenn(plot.list, ...)
  } else if (inte.type == "RNAbRNA") {
    # create number vector
    # DE1 up related
    DE1.up.vec <- c(
      PrepareVenn("Up_Up", type.summary), PrepareVenn("Up_Down", type.summary),
      PrepareVenn("RNA1_Up", type.summary)
    )
    # DE1 down related
    DE1.down.vec <- c(
      PrepareVenn("Down_Up", type.summary), PrepareVenn("Down_Down", type.summary),
      PrepareVenn("RNA1_Down", type.summary)
    )
    # DE2 up related
    DE2.up.vec <- c(
      PrepareVenn("Down_Up", type.summary), PrepareVenn("Up_Up", type.summary),
      PrepareVenn("RNA2_Up", type.summary)
    )
    # DE2 down related
    DE2.down.vec <- c(
      PrepareVenn("Down_Down", type.summary), PrepareVenn("Up_Down", type.summary),
      PrepareVenn("RNA2_Down", type.summary)
    )
    # create plot list
    plot.list <- list()
    plot.list[["RNA1 UP"]] <- DE1.up.vec
    plot.list[["RNA1 DOWN"]] <- DE1.down.vec
    plot.list[["RNA2 UP"]] <- DE2.up.vec
    plot.list[["RNA2 DOWN"]] <- DE2.down.vec
    plot <- ggvenn::ggvenn(plot.list, ...)
  }
  return(plot)
}

#' Create Quadrant Diagram for Two Differential Analysis Integration Results.
#'
#' @param inte.res Integration results. Can be obtained through \code{RNAbPeak}, \code{PeakbPeak}, \code{RNAbRNA}, \code{RNAbCA}.
#' @param inte.type The integration type, chosen from RNAbPeak, PeakbPeak, RNAbRNA. Default: RNAbPeak.
#' @param point.alpha Opacity of a geom. Default: 0.6.
#' @param point.size.vec Point size for regular and(or) labeled points (specified by \code{label.df} or \code{label.num}).
#' Default: 2 for regular and 4 for labeled points.
#' @param l2fc.threshold.x Log2 fold change threshold to show on x-axis. Default: 0.
#' @param l2fc.threshold.y Log2 fold change threshold to show on y-axis. Default: 0.
#' @param linetype Threshold linetype. Default: 2.
#' @param point.color.vec Point color for Down_Up, Up_Up, Down_Down, Up_Down.
#' Default: grey for Down_Up, red for Up_Up, blue for Down_Down and grey for Up_Down.
#' @param legend.pos Legend position. Default: top.
#' @param show.corr Logical value, whether to add pearson correlation coefficient and its significance. Default: TRUE.
#' @param label.num Top number of genes to label, descending order according to \code{abs(RNA_log2FoldChange)} and \code{abs(Peak_log2FoldChange)}.
#' When \code{label.df} is NULL, use this to determine genes to label. Default: NULL.
#' @param gene.key Column name in \code{inte.res} that represents gene to label. When \code{label.df} is not NULL, the Gene column in \code{label.df} and \code{gene.key} should be in same gene ID type.
#' Default: NULL (the first column).
#' @param label.df Dataframe contains gene to label, at least contains Gene column. Default: NULL(use \code{label.num}).
#' When provided, the second column should not be in \code{de.peak}.
#' @param label.key Column name in \code{label.df} that represents gene to label. Default: NULL (rownames of \code{inte.res}).
#' @param label.color Color for labels. Default: NULL (black).
#'
#' @return A ggplot2 object.
#' @importFrom magrittr %>%
#' @importFrom dplyr filter arrange desc
#' @importFrom utils head
#' @importFrom ggpubr stat_cor
#' @importFrom ggrepel geom_text_repel
#' @importFrom rlang .data
#' @importFrom tidyr separate_rows
#' @importFrom ggplot2 ggplot geom_point aes_string scale_color_manual geom_vline geom_hline theme_classic theme scale_y_continuous scale_x_continuous expansion
#' @export
#'
#' @examples
#' library(holoReg)
#' # RNA-seq and RNA-seq
#' rna.inte.quad <- InteDiffQuad(
#'   inte.res = rna.inte, inte.type = "RNAbRNA", l2fc.threshold.x = 1, l2fc.threshold.y = 1,
#'   show.corr = FALSE, label.num = 2
#' )
#' # RNA-seq and ATAC-seq (diff mode)
#' diff.label.df <- data.frame(Gene = c("Ccl3", "Ccl5", "Cd28", "Cx3cr1", "Prdm1", "Tcf7", "Slamf6", "Id3", "Cxcr5"))
#' diff.quad <- InteDiffQuad(
#'   inte.res = diff.df, inte.type = "RNAbPeak", l2fc.threshold.x = 0,
#'   l2fc.threshold.y = 0, show.corr = TRUE, label.df = diff.label.df
#' )
#' # enhancer (with gene ID conversion)
#' enhancer.df <- IDConversion(df = enhancer.df, gene.type = "ENTREZID", gene.key = "Near_Gene", org.anno.list = mmu.anno.list, sort.key = NULL)
#' label.df <- data.frame(Gene = c("Ripor2", "C4b", "Ccl12", "Fcgr2b", "Ly86", "Ccl5", "Ccr5"))
#' enhancer.quad <- InteDiffQuad(
#'   inte.res = enhancer.df, inte.type = "RNAbPeak",
#'   gene.key = "SYMBOL", label.df = label.df, label.color = "green"
#' )
InteDiffQuad <- function(inte.res, inte.type = c("RNAbPeak", "PeakbPeak", "RNAbRNA"),
                         point.alpha = 0.6, point.size.vec = c(2, 4),
                         l2fc.threshold.x = 0, l2fc.threshold.y = 0, linetype = 2,
                         point.color.vec = c("grey", "red", "blue", "grey"), legend.pos = "top", show.corr = TRUE,
                         label.num = NULL, gene.key = NULL, label.df = NULL, label.key = NULL, label.color = NULL) {
  # check parameters
  inte.type <- match.arg(arg = inte.type)
  # prepare gene
  if (is.null(gene.key)) {
    gene.key <- colnames(inte.res)[1]
  }
  if (!gene.key %in% colnames(inte.res)) {
    stop("The gene.key: ", gene.key, " you provided is not valid, valid values: ", paste(colnames(inte.res), collapse = ", "))
  }
  inte.res <- inte.res %>%
    tidyr::separate_rows(.data[[gene.key]], sep = ",,") %>%
    dplyr::filter(.data[[gene.key]] != "NA") %>%
    dplyr::filter(!is.na(.data[[gene.key]]))
  # prepare integrate dataframe: filter out single regulation
  if (inte.type == "RNAbRNA") {
    CheckColumns(inte.res, c("RNA1_regulation", "RNA2_regulation", "RNA1_log2FoldChange", "RNA2_log2FoldChange", "Type"))
    inte.res <- inte.res %>%
      dplyr::filter(!is.na(RNA1_regulation)) %>%
      dplyr::filter(!is.na(RNA2_regulation))
    ax.x <- "RNA1_log2FoldChange"
    ax.y <- "RNA2_log2FoldChange"
  } else if (inte.type == "PeakbPeak") {
    CheckColumns(inte.res, c("Peak1_regulation", "Peak2_regulation", "Peak1_log2FoldChange", "Peak2_log2FoldChange", "Type"))
    inte.res <- inte.res %>%
      dplyr::filter(!is.na(Peak1_regulation)) %>%
      dplyr::filter(!is.na(Peak2_regulation))
    ax.x <- "Peak1_log2FoldChange"
    ax.y <- "Peak2_log2FoldChange"
  } else if (inte.type == "RNAbPeak") {
    CheckColumns(inte.res, c("Peak_regulation", "RNA_regulation", "RNA_log2FoldChange", "Peak_log2FoldChange", "Type"))
    inte.res <- inte.res %>%
      dplyr::filter(!is.na(Peak_regulation)) %>%
      dplyr::filter(!is.na(RNA_regulation))
    ax.x <- "RNA_log2FoldChange"
    ax.y <- "Peak_log2FoldChange"
  }
  inte.res$Type <- droplevels(inte.res$Type)
  # prepare point size
  if (length(point.size.vec) == 1) {
    point.size.vec <- rep(point.size.vec, 2)
  }
  # prepare basic plot
  p <- ggplot() +
    geom_point(
      data = inte.res,
      aes_string(x = ax.x, y = ax.y, color = "Type"),
      size = point.size.vec[1], alpha = point.alpha
    ) +
    scale_color_manual(values = point.color.vec) +
    geom_vline(xintercept = c(-l2fc.threshold.x, l2fc.threshold.x), lty = linetype) +
    geom_hline(yintercept = c(-l2fc.threshold.y, l2fc.threshold.y), lty = linetype) +
    theme_classic(base_size = 14) +
    theme(legend.position = legend.pos) +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.1), add = c(0, 0))) +
    scale_x_continuous(expand = expansion(mult = c(0.1, 0.1), add = c(0, 0)))
  # add correlation
  if (show.corr) {
    p <- p + ggpubr::stat_cor(
      data = inte.res,
      aes_string(x = ax.x, y = ax.y), method = "pearson"
    )
  }
  # add label
  if (is.null(label.df)) {
    if (!is.null(label.num)) {
      label.data.up <- inte.res %>%
        dplyr::arrange(desc(.data[[ax.x]]), desc(.data[[ax.y]])) %>%
        head(label.num)
      label.data.down <- inte.res %>%
        dplyr::arrange(.data[[ax.x]], .data[[ax.y]]) %>%
        head(label.num)
      label.data <- as.data.frame(rbind(label.data.up, label.data.down))
      label.key <- gene.key
    } else {
      return(p)
    }
  } else if (nrow(label.df) >= 1) {
    label.data <- merge(inte.res, label.df, by.x = gene.key, by.y = "Gene") %>% as.data.frame()
    if (is.null(label.key)) {
      label.key <- gene.key
    } else {
      if (!label.key %in% colnames(label.df)) {
        stop("The label.key: ", label.key, " you provided is not valid, valid values: ", paste(setdiff(colnames(label.df), "Gene"), collapse = ", "))
      }
    }
    if (nrow(label.data) == 0) {
      i.len <- ifelse(length(inte.res[, gene.key]) > 5, 5, length(inte.res[, gene.key]))
      label.len <- ifelse(nrow(label.df) > 5, 5, nrow(label.df))
      stop(
        "There is no overlap between inte.res (", paste(inte.res[, gene.key][1:i.len], collapse = ", "), ") and label.df (", paste(label.df$Gene[1:label.len], collapse = ", "),
        "). Please set the proper gene.key and label.df, or check the data!"
      )
    }
  }
  if (is.null(label.color)) {
    p <- p +
      geom_point(
        data = label.data,
        aes_string(x = ax.x, y = ax.y),
        size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data,
        aes_string(x = ax.x, y = ax.y, label = label.key),
        segment.color = "grey50", segment.size = 0.5,
        direction = "both", max.overlaps = 15
      )
  } else {
    p <- p +
      geom_point(
        data = label.data,
        aes_string(x = ax.x, y = ax.y),
        color = label.color, size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data,
        aes_string(x = ax.x, y = ax.y, label = label.key),
        segment.color = "grey50", segment.size = 0.5,
        direction = "both", max.overlaps = 15
      )
  }
  return(p)
}

#' Create Interactive Quadrant Diagram for Two Differential Analysis Integration Results.
#'
#' @param inte.res Integration results. Can be obtained through \code{RNAbPeak}, \code{PeakbPeak}, \code{RNAbRNA}, \code{RNAbCA}.
#' @param inte.type The integration type, chosen from RNAbPeak, PeakbPeak, RNAbRNA. Default: RNAbPeak.
#' @param gene.key Column name in \code{inte.res} that represents gene to label. Default: NULL (the first column).
#' @param point.alpha Opacity of a geom. Default: 0.6.
#' @param point.size Point size. Default: 4.
#' @param l2fc.threshold.x Log2 fold change threshold to show on x-axis. Default: 0.
#' @param l2fc.threshold.y Log2 fold change threshold to show on y-axis. Default: 0.
#' @param linetype Threshold linetype. Default: 2.
#' @param point.color.vec Point color for Down_Up, Up_Up, Down_Down, Up_Down.
#' Default: grey for Down_Up, red for Up_Up, blue for Down_Down and grey for Up_Down.
#'
#' @return A plotly object.
#' @importFrom magrittr %>%
#' @importFrom dplyr filter arrange desc
#' @importFrom utils head
#' @importFrom plotly ggplotly
#' @importFrom rlang .data
#' @importFrom tidyr separate_rows
#' @importFrom ggplot2 ggplot geom_point aes_string scale_color_manual geom_vline geom_hline theme_classic scale_y_continuous scale_x_continuous expansion
#' @export
#'
#' @examples
#' library(holoReg)
#' # RNA-seq and RNA-seq
#' rna.inte.quad <- InteDiffQuad(
#'   inte.res = rna.inte, inte.type = "RNAbRNA", l2fc.threshold.x = 1, l2fc.threshold.y = 1,
#'   show.corr = FALSE, label.num = 2
#' )
#' # RNA-seq and ATAC-seq (diff mode)
#' diff.label.df <- data.frame(Gene = c("Ccl3", "Ccl5", "Cd28", "Cx3cr1", "Prdm1", "Tcf7", "Slamf6", "Id3", "Cxcr5"))
#' diff.quad <- InteDiffQuad(
#'   inte.res = diff.df, inte.type = "RNAbPeak", l2fc.threshold.x = 0,
#'   l2fc.threshold.y = 0, show.corr = TRUE, label.df = diff.label.df
#' )
#' # enhancer (with gene ID conversion)
#' enhancer.df <- IDConversion(df = enhancer.df, gene.type = "ENTREZID", gene.key = "Near_Gene", org.anno.list = mmu.anno.list, sort.key = NULL)
#' label.df <- data.frame(Gene = c("Ripor2", "C4b", "Ccl12", "Fcgr2b", "Ly86", "Ccl5", "Ccr5"))
#' InteDiffQuadi(
#'   inte.res = enhancer.df, inte.type = "RNAbPeak",
#'   gene.key = "SYMBOL"
#' )
InteDiffQuadi <- function(inte.res, inte.type = c("RNAbPeak", "PeakbPeak", "RNAbRNA"),
                          gene.key = NULL, point.alpha = 0.6, point.size = 4,
                          l2fc.threshold.x = 0, l2fc.threshold.y = 0, linetype = 2,
                          point.color.vec = c("grey", "red", "blue", "grey")) {
  # check parameters
  inte.type <- match.arg(arg = inte.type)
  # prepare gene
  if (is.null(gene.key)) {
    gene.key <- colnames(inte.res)[1]
  }
  if (!gene.key %in% colnames(inte.res)) {
    stop("The gene.key: ", gene.key, " you provided is not valid, valid values: ", paste(colnames(inte.res), collapse = ", "))
  }
  inte.res <- inte.res %>%
    tidyr::separate_rows(.data[[gene.key]], sep = ",,") %>%
    dplyr::filter(.data[[gene.key]] != "NA") %>%
    dplyr::filter(!is.na(.data[[gene.key]]))
  # prepare integrate dataframe: filter out single regulation
  if (inte.type == "RNAbRNA") {
    CheckColumns(inte.res, c("RNA1_regulation", "RNA2_regulation", "RNA1_log2FoldChange", "RNA2_log2FoldChange", "Type"))
    inte.res <- inte.res %>%
      dplyr::filter(!is.na(RNA1_regulation)) %>%
      dplyr::filter(!is.na(RNA2_regulation))
    ax.x <- "RNA1_log2FoldChange"
    ax.y <- "RNA2_log2FoldChange"
  } else if (inte.type == "PeakbPeak") {
    CheckColumns(inte.res, c("Peak1_regulation", "Peak2_regulation", "Peak1_log2FoldChange", "Peak2_log2FoldChange", "Type"))
    inte.res <- inte.res %>%
      dplyr::filter(!is.na(Peak1_regulation)) %>%
      dplyr::filter(!is.na(Peak2_regulation))
    ax.x <- "Peak1_log2FoldChange"
    ax.y <- "Peak2_log2FoldChange"
  } else if (inte.type == "RNAbPeak") {
    CheckColumns(inte.res, c("Peak_regulation", "RNA_regulation", "RNA_log2FoldChange", "Peak_log2FoldChange", "Type"))
    inte.res <- inte.res %>%
      dplyr::filter(!is.na(Peak_regulation)) %>%
      dplyr::filter(!is.na(RNA_regulation))
    ax.x <- "RNA_log2FoldChange"
    ax.y <- "Peak_log2FoldChange"
  }
  inte.res$Type <- droplevels(inte.res$Type)
  # prepare basic plot
  p <- ggplot(data = inte.res, aes_string(x = ax.x, y = ax.y, label = gene.key, color = "Type")) +
    geom_point(size = point.size, alpha = point.alpha) +
    scale_color_manual(values = point.color.vec) +
    geom_vline(xintercept = c(-l2fc.threshold.x, l2fc.threshold.x), lty = linetype) +
    geom_hline(yintercept = c(-l2fc.threshold.y, l2fc.threshold.y), lty = linetype) +
    theme_classic(base_size = 14) +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.1), add = c(0, 0))) +
    scale_x_continuous(expand = expansion(mult = c(0.1, 0.1), add = c(0, 0)))
  return(plotly::ggplotly(p))
}

#' Visualize the Enhancer-Gene Network.
#'
#' @param inte.res Dataframe contains integrated results. Can be obtained through \code{RNAbPeak} with \code{enhancer = FALSE}.
#' @param vis.key The type of integrated results ("Type" column of \code{inte.res}) to perform visualization.
#' @param gene.key Column name in \code{inte.res} to perform visualization. Useful when setting \code{subset.gene}, \code{subset.peak}, \code{show.labels}.
#' Default: NULL (Near_Gene column).
#' @param subset.gene Genes used to extract subset of the network. Default: NULL.
#' @param subset.peak Peaks used to extract subset of the network.
#' If \code{subset.gene} and \code{subset.peak} are both NULL, show the whole network.
#' IF \code{subset.gene} and \code{subset.peak} are both not NULL, use union instead of intersect. Default: NULL.
#' @param show.labels Genes/Peaks to show. If NULL, do not show any labels. If TRUE, show all labels. Default: NULL.
#' @param layout The network layout, valid values are igraph::layout_randomly, igraph::layout_in_circle, igraph::layout_on_sphere, igraph::layout_with_drl,
#' igraph::layout_with_fr, igraph::layout_with_kk, igraph::layout_with_lgl, igraph::layout_as_tree, igraph::layout_nicely. Default: igraph::layout_with_fr.
#' @param edge.width The width of the edge. Default: 0.6.
#' @param edge.color The color of the edge. Default: black.
#' @param edge.alpha The alpha of the edge. Default: 1.
#' @param node.size.vec The size vector for enhancer and gene. Default: c(3, 4).
#' @param node.color.vec The color vector for enhancer and gene. Default: c("red", "blue").
#' @param node.alpha The alpha of the node color. Default: 1.
#' @param node.label.size The size of the node label. Default: 2.5.
#' @param node.label.color The color of the node label. Default: navy.
#' @param node.label.len The line length of the node label. Default: 0.5.
#'
#' @return A ggplot2 object.
#' @importFrom dplyr select filter
#' @importFrom tidyr drop_na separate_rows
#' @importFrom magrittr %>%
#' @importFrom rlang .data
#' @importFrom igraph graph_from_data_frame layout_with_fr
#' @importFrom ggnetwork ggnetwork geom_edges geom_nodes theme_blank geom_nodelabel_repel
#' @importFrom ggplot2 ggplot aes_string scale_color_manual unit
#' @export
#'
#' @examples
#' library(holoReg)
#' # ChIP-seq data
#' enhancer.count.file <- system.file("extdata", "consensus_peak_matrix.txt", package = "holoReg")
#' enhancer.meta.file <- system.file("extdata", "peak_metadata.txt", package = "holoReg")
#' enhancer.dds <- Load2DDS(
#'   meta.file = enhancer.meta.file, group.key = "Condition", count.file = enhancer.count.file,
#'   count.folder = NULL, return.dds = TRUE
#' )
#' # differential analysis
#' peak.list <-
#'   ConductDA(enhancer.dds,
#'     group.key = "Condition", ref.group = "SHAM", min.count = 0,
#'     data.type = "ChIP", peak.anno.key = "All",
#'     org.anno.list = mmu.anno.list, gene.type = "SYMBOL",
#'     signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0
#'   )
#' # get nearby genes around peaks, to check the gene name type (Near_Gene column), useful for rna.merge.key selection
#' enhancer.res <- ProcessEnhancer(peak.list = peak.list, org.anno.list = mmu.anno.list, dis.threshold = 1000000)
#' # RNA-seq data
#' count.file <- system.file("extdata", "enhancer_RNA_count.txt", package = "holoReg")
#' meta.file <- system.file("extdata", "enhancer_RNA_meta.txt", package = "holoReg")
#' rna.dds <- Load2DDS(
#'   meta.file = meta.file, group.key = "condition", count.file = count.file,
#'   count.folder = NULL, return.dds = TRUE
#' )
#' # differential analysis
#' rna.list <-
#'   ConductDA(rna.dds,
#'     group.key = "condition", ref.group = "SHAM", min.count = 10,
#'     org.anno.list = mmu.anno.list, gene.type = "ENSEMBL",
#'     signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0
#'   )
#' enhancer.df <- RNAbPeak(
#'   rna.list = rna.list, peak.res = peak.list, peak.mode = "diff", enhancer = TRUE,
#'   org.anno.list = mmu.anno.list, rna.merge.key = "ENTREZID",
#'   dis.threshold = 250000, n.cores = 1
#' )
#' # gene ID conversion
#' enhancer.df <- IDConversion(df = enhancer.df, gene.type = "ENTREZID", gene.key = "Near_Gene", org.anno.list = mmu.anno.list, sort.key = NULL)
#' # whole network
#' InteNet(
#'   inte.res = enhancer.df, vis.key = "Up_Up", gene.key = "SYMBOL", subset.gene = NULL, subset.peak = NULL,
#'   show.labels = c("Ripor2", "C4b", "Ccl12", "Fcgr2b", "Ly86", "Ccl5", "Ccr5")
#' )
#' # subset with gene and peak
#' InteNet(
#'   inte.res = enhancer.df, vis.key = "Up_Up", gene.key = "SYMBOL",
#'   subset.gene = c("Ripor2", "C4b", "Ccl12", "Fcgr2b", "Ly86", "Ccl5", "Ccr5"),
#'   subset.peak = c("15:74931074-74931694|Ly6e|P", "9:124012191-124012495|Ccr3|P", "7:141122254-141122774|Ptdss2|P", "1:170985190-170986301|Fcgr2b|P"),
#'   show.labels = TRUE
#' )
InteNet <- function(inte.res, vis.key, gene.key = NULL, subset.gene = NULL, subset.peak = NULL,
                    show.labels = NULL, layout = "igraph::layout_with_fr",
                    edge.width = 0.6, edge.color = "black", edge.alpha = 1,
                    node.size.vec = c(3, 4), node.color.vec = c("red", "blue"), node.alpha = 1,
                    node.label.size = 2.5, node.label.color = "navy", node.label.len = 0.5) {
  # prepare gene
  if (is.null(gene.key)) {
    gene.key <- "Near_Gene"
  }
  if (!gene.key %in% colnames(inte.res)) {
    stop("The gene.key: ", gene.key, " you provided is not valid, valid values: ", paste(colnames(inte.res), collapse = ", "))
  }
  inte.res <- inte.res %>%
    tidyr::separate_rows(.data[[gene.key]], sep = ",,") %>%
    dplyr::filter(.data[[gene.key]] != "NA") %>%
    dplyr::filter(!is.na(.data[[gene.key]]))
  # check columns
  used.cols <- c(gene.key, "Peak_Peak", "Type")
  CheckColumns(inte.res, used.cols)
  # prepare used columns
  net.df <- inte.res %>%
    dplyr::select(used.cols) %>%
    tidyr::drop_na() %>%
    as.data.frame()
  net.df$Type <- as.character(net.df$Type)
  # select type
  net.df.used <- net.df[net.df$Type == vis.key, ]
  # rename colnames
  colnames(net.df.used) <- c("from", "to", "type")
  # subset the network
  if (is.null(subset.gene) && is.null(subset.peak)) {
    message("The subset.gene and subset.peak are both NULL, visualize the whole network!")
    net.df.used <- net.df.used
  } else if (!is.null(subset.gene) && !is.null(subset.peak)) {
    message("Visualize the subset network based on subset.gene and subset.peak!")
    net.df.used <- net.df.used[net.df.used$from %in% subset.gene | net.df.used$to %in% subset.peak, ]
  } else if (is.null(subset.gene)) {
    message("Visualize the subset network based on subset.peak!")
    net.df.used <- net.df.used[net.df.used$to %in% subset.peak, ]
  } else if (is.null(subset.peak)) {
    message("Visualize the subset network based on subset.gene!")
    net.df.used <- net.df.used[net.df.used$from %in% subset.gene, ]
  }
  if (nrow(net.df.used) == 0) {
    stop("There is no valid edges, please check vis.key, subset.gene, and subset.peak!")
  }
  # convert to graph
  set.seed(123)
  net.gr <- igraph::graph_from_data_frame(net.df.used[, c("from", "to")], directed = FALSE)
  net.gr <- igraph::simplify(net.gr, remove.multiple = TRUE, remove.loops = FALSE)
  # prepare layout
  if (class(layout) == "character") {
    layout <- eval(parse(text = paste0(layout, "(net.gr)")))
  } else {
    warning("The layout in not character, use igraph::layout_with_fr instead!")
    layout <- igraph::layout_with_fr(net.gr)
  }
  # prepare dataframe
  net.gr.df <- ggnetwork::ggnetwork(net.gr, layout = layout, cell.jitter = 0)
  # get gene and enhancer
  net.gr.df$Type <- ifelse(grepl(pattern = "\\|", x = net.gr.df$name), "Enhancer", "Gene")
  net.gr.df$Type <- factor(net.gr.df$Type, levels = c("Enhancer", "Gene"))
  if (length(node.size.vec) == 1) {
    warning("The length of node.size.vec is 1, TF and target are the same size!")
    node.size.vec <- rep(node.size.vec, 2)
  }
  names(node.size.vec) <- c("Enhancer", "Gene")
  if (length(node.color.vec) == 1) {
    warning("The length of node.color.vec is 1, TF and target are the same color!")
    node.color.vec <- rep(node.color.vec, 2)
  }
  names(node.color.vec) <- c("Enhancer", "Gene")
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

#' Heatmap for the Gene-Peak Correlation Results.
#'
#' @param cor.res The correlation results. Can be obtained through \code{GenePeakCor}.
#' @param mark.genes Vector contains genes to highlight. Default: NULL.
#' @param mark.peaks Vector contains peaks to highlight. Default: NULL.
#' @param group.color.vec Column annotation color for RNA-seq and peak samples. Default: c("blue", "red").
#' @param exp.range.vec Z-score range to plot. Default: c(-2,2) (represent min and max).
#' @param exp.color.vec Color map used for heatmap. Default: c("green","black","red") (represent min, 0, max).
#' @param heatmap.height The height of whole heatmap. Default: 20cm.
#' @param heatmap.width The width of whole heatmap. Default: 30cm.
#' @param col.gap Gap between column slices. Default: 2mm.
#' @param legend.height The height of legend. Default: 5cm.
#' @param link.height The height of the segments. Default: 4mm.
#'
#' @return A \code{\link{Heatmap-class}}.
#' @importFrom magrittr %>%
#' @importFrom tibble column_to_rownames
#' @importFrom dplyr arrange desc select mutate
#' @importFrom ComplexHeatmap HeatmapAnnotation Heatmap rowAnnotation anno_mark
#' @importFrom circlize colorRamp2
#' @export
#'
#' @examples
#' # library(holoReg)
#' # # without p-value
#' # rna.atac.cor =
#' #   GenePeakCor(rna.list = list(daobj = rna.sum.dds), peak.list = list(daobj = atac.sum.dds),
#' #              org.anno.list = rice.list, cor.method = "pearson", dis.threshold = 250000,
#' #               bg.method = "none", n.cores = 4)
#' # # filter the results
#' # rna.atac.cor.filtered = rna.atac.cor$cor %>%
#' # dplyr::filter(abs(Correlation) > 0.6) %>% dplyr::filter(Near_Distance < 10000) %>%
#' #   dplyr::arrange(desc(Correlation))
#' # # use the filtered resultz
#' # rna.atac.cor$cor = rna.atac.cor.filtered
#' # CorHeatmap(cor.res = rna.atac.cor, mark.genes = "OsMH_07G0384500")
CorHeatmap <- function(cor.res, mark.genes = NULL, mark.peaks = NULL, group.color.vec = c("blue", "red"),
                       exp.range.vec = c(-2, 2), exp.color.vec = c("green", "black", "red"), heatmap.height = 20,
                       heatmap.width = 30, col.gap = 2, legend.height = 5, link.height = 4) {
  # prepare count matrix
  rna.mat <- cor.res$mat$rna
  colnames(rna.mat) <- paste("rna", colnames(rna.mat), sep = "_")
  # log transform and scale
  log.rna.mat <- t(round(log2(rna.mat + 1), digits = 4))
  scale.rna.mat <- t(scale(log.rna.mat))
  peak.mat <- cor.res$mat$peak
  colnames(peak.mat) <- paste("peak", colnames(peak.mat), sep = "_")
  # log transform and scale
  log.peak.mat <- t(round(log2(peak.mat + 1), digits = 4))
  scale.peak.mat <- t(scale(log.peak.mat))
  cor.df <- cor.res$cor
  cor.df.used <- cor.df %>%
    dplyr::arrange(dplyr::desc(Correlation)) %>%
    dplyr::select(c("Range", "Near_Gene", "Peak_Peak"))
  cor.mat.df <- merge(cor.df.used, scale.rna.mat, by.x = "Near_Gene", by.y = 0)
  cor.mat.df <- merge(cor.mat.df, scale.peak.mat, by.x = "Range", by.y = 0)
  cor.mat.df <- cor.mat.df %>%
    dplyr::mutate(GenePeak = paste(Near_Gene, Peak_Peak, sep = "__"))
  # prepare marks
  if (is.null(mark.genes) && is.null(mark.peaks)) {
    marks <- NULL
  } else {
    if (is.null(mark.genes)) {
      marks.df <- cor.mat.df[cor.mat.df$Peak_Peak %in% mark.peaks, ]
    } else if (is.null(mark.peaks)) {
      marks.df <- cor.mat.df[cor.mat.df$Near_Gene %in% mark.genes, ]
    } else {
      marks.df <- cor.mat.df[cor.mat.df$Peak_Peak %in% mark.peaks | cor.mat.df$Near_Gene %in% mark.genes, ]
    }
    if (nrow(marks.df) > 0) {
      marks <- unique(marks.df$GenePeak)
    } else {
      marks <- NULL
    }
  }
  plot.matrix <- cor.mat.df %>%
    dplyr::select(-c(Range, Near_Gene, Peak_Peak)) %>%
    tibble::column_to_rownames(var = "GenePeak")
  plot.matrix <- as.matrix(plot.matrix)
  # adjust sample order
  plot.matrix <- plot.matrix[, c(colnames(rna.mat), colnames(peak.mat))]
  # adjust value range
  if (is.null(exp.range.vec)) {
    exp.range.vec <- c(-2, 2)
  } else if (length(exp.range.vec) == 1) {
    exp.range.vec <- c(-exp.range.vec, exp.range.vec)
  }
  plot.matrix[plot.matrix < exp.range.vec[1]] <- exp.range.vec[1]
  plot.matrix[plot.matrix > exp.range.vec[2]] <- exp.range.vec[2]
  # prepare annotation
  split <- data.frame(Type = rep(c("RNA", "Peak"), times = c(ncol(rna.mat), ncol(peak.mat))))
  split$Type <- factor(split$Type, levels = c("RNA", "Peak"))
  if (is.null(group.color.vec)) {
    group.color.vec <- c("blue", "red")
  } else if (length(group.color.vec) < 2) {
    stop("Length of group.color.vec is less than group number.")
  }
  names(group.color.vec) <- c("RNA", "Peak")
  col.anno <- ComplexHeatmap::HeatmapAnnotation(df = split, show_legend = F, col = list(Type = group.color.vec))
  # prepare color
  if (is.null(exp.color.vec)) {
    exp.color.vec <- c("green", "black", "red")
  } else if (length(exp.color.vec) < 3) {
    stop("Length of exp.color.vec should be 3.")
  }
  exp.color.vec.map <- circlize::colorRamp2(
    breaks = c(min(plot.matrix), 0, max(plot.matrix)),
    colors = exp.color.vec
  )
  if (is.null(marks)) {
    ht <- ComplexHeatmap::Heatmap(plot.matrix,
      show_row_names = FALSE,
      show_column_dend = FALSE, show_row_dend = FALSE,
      name = "Z-score", col = exp.color.vec.map,
      column_order = colnames(plot.matrix), row_names_side = "right",
      heatmap_width = unit(heatmap.width, "cm"), heatmap_height = unit(heatmap.height, "cm"),
      column_split = split, column_title = NULL, column_gap = unit(col.gap, "mm"),
      top_annotation = col.anno,
      heatmap_legend_param = list(
        color_bar = "continuous", legend_height = unit(legend.height, "cm"),
        title_position = "leftcenter-rot"
      )
    )
  } else {
    # mark gene position and annotation
    mark.pos <- match(marks, rownames(plot.matrix))
    row.anno <- ComplexHeatmap::rowAnnotation(link = ComplexHeatmap::anno_mark(
      at = mark.pos, labels = marks, link_height = unit(link.height, "mm")
    ))
    # create heatmap
    ht <- ComplexHeatmap::Heatmap(plot.matrix,
      show_row_names = FALSE,
      show_column_dend = FALSE, show_row_dend = FALSE,
      name = "Z-score", col = exp.color.vec.map,
      column_order = colnames(plot.matrix), row_names_side = "right",
      heatmap_width = unit(heatmap.width, "cm"), heatmap_height = unit(heatmap.height, "cm"),
      column_split = split, column_title = NULL, column_gap = unit(col.gap, "mm"),
      right_annotation = row.anno, top_annotation = col.anno,
      heatmap_legend_param = list(
        color_bar = "continuous", legend_height = unit(legend.height, "cm"),
        title_position = "leftcenter-rot"
      )
    )
  }
  return(ht)
}

#' Visualize the Gene-Peak Correlation.
#'
#' @param cor.res The correlation results. Can be obtained through \code{GenePeakCor}.
#' @param gene Gene to plot.
#' @param peak Peak to plot.
#'
#' @return A ggplot2 object.
#' @importFrom magrittr %>%
#' @importFrom reshape2 melt
#' @importFrom purrr set_names
#' @importFrom ggpubr ggscatter stat_cor
#' @export
#'
#' @examples
#' # library(holoReg)
#' # # without p-value
#' # rna.atac.cor =
#' #   GenePeakCor(rna.list = list(daobj = rna.sum.dds), peak.list = list(daobj = atac.sum.dds),
#' #              org.anno.list = rice.list, cor.method = "pearson", dis.threshold = 250000,
#' #               bg.method = "none", n.cores = 4)
#' # CorScatter(cor.res = rna.atac.cor, gene = "OsMH_07G0384500", peak = "Chr07:24743939-24744812|OsMH_07G0384500|P")
CorScatter <- function(cor.res, gene, peak) {
  # prepare count matrix
  rna.mat <- cor.res$mat$rna
  peak.mat <- cor.res$mat$peak
  # get valid gene and peak
  peak <- gsub(pattern = "(.*)\\|.*\\|.*", replacement = "\\1", x = peak)
  valid.gene <- intersect(rownames(rna.mat), gene)
  valid.peak <- intersect(rownames(peak.mat), peak)
  if (length(valid.gene) > 1) {
    message("The gene you provided contains more than one valid element, use the first one!")
    valid.gene <- valid.gene[1]
  } else if (length(valid.gene) == 0) {
    stop("No valid gene detected, please check gene!")
  }
  if (length(valid.peak) > 1) {
    message("The peak you provided contains more than one valid element, use the first one!")
    valid.peak <- valid.peak[1]
  } else if (length(valid.peak) == 0) {
    stop("No valid peak detected, please check peak!")
  }
  peak.select.cnt <- peak.mat[valid.peak, ] %>%
    reshape2::melt() %>%
    purrr::set_names(c("Sample", "Peak"))
  rna.select.cnt <- rna.mat[valid.gene, ] %>%
    reshape2::melt() %>%
    purrr::set_names(c("Sample", "RNA"))
  select.plot.df <- merge(peak.select.cnt, rna.select.cnt, by = "Sample")
  select.cor.plot <-
    ggpubr::ggscatter(select.plot.df, x = "RNA", y = "Peak", color = "black") +
    ggpubr::stat_cor(method = "pearson")
  return(select.cor.plot)
}
