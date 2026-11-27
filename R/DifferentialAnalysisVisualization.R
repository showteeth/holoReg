#' Extract Differential Analysis Results (change the signif, signif.threshold, l2fc.threshold).
#'
#' @param da.list List contains daobj, all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required). Can be obtained through \code{ConductDA}, \code{ConductDESeq2$DA$da.list}.
#' @param signif Significance criterion. For DESeq2 results, can be chosen from padj, pvalue.
#' For edgeR results, can be chosen from FDR, PValue. Default: padj.
#' @param signif.threshold Significance threshold to get differentially expressed genes or accessible/binding peaks. Default: 0.05.
#' @param l2fc.threshold Log2 fold change threshold to get differentially expressed genes or accessible/binding peaks. Default: 1.
#'
#' @return List contains the updated da.list and da.df (add a column regulation: Up_regulated, Down_regulated, Not_regulated).
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr mutate case_when mutate_at vars filter
#' @importFrom tidyr drop_na separate
#' @importFrom rlang :=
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
#' # change the threshold of signif, signif.threshold and l2fc.threshold
#' da.updated <- ExtractDA(
#'   da.list = da.list, signif = "padj", signif.threshold = 0.05, l2fc.threshold = 0.3
#' )
#' # updated da.list
#' names(da.updated$da.list)
#' # updated da.df, add a column: regulation
#' head(da.updated$da.df)
ExtractDA <- function(da.list, signif = "padj", signif.threshold = 0.05, l2fc.threshold = 1) {
  # check required data and paras
  CheckDataParas(da.list = da.list, rd = c("AllResults", "paras"), rp = c("data.type", "peak.anno.key"))
  # prepare the input
  deres <- da.list$AllResults %>% as.data.frame()
  data.type <- da.list$paras$data.type
  peak.anno.key <- da.list$paras$peak.anno.key
  # prepare for different data type
  if (data.type != "RNA") {
    # seperate the data
    deres <- deres %>%
      tibble::rownames_to_column(var = "Gene") %>%
      dplyr::filter(!is.na(Gene)) %>%
      dplyr::mutate(name = Gene) %>%
      tidyr::separate(col = Gene, into = c("Peak", "PeakGene", "Annotation"), sep = "\\|") %>%
      tidyr::separate(col = Peak, into = c("Chr", "region"), sep = ":") %>%
      tidyr::separate(col = region, into = c("Start", "End"), sep = "-")
    if (peak.anno.key == "All") {
      deres <- deres
    } else {
      # change annotation name
      anno.key.named <- c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic")
      names(anno.key.named) <- c("P", "5U", "3U", "E", "I", "D", "DI")
      deres$Annotation <- anno.key.named[deres$Annotation]
      # filter annotation
      deres <- deres[deres$Annotation == peak.anno.key, ]
    }
    # change row names
    rownames(deres) <- deres$name
    deres$name <- NULL
  }
  # extract the results
  if ("FDR" %in% colnames(deres)) {
    message("The daobj is from edgeR (DGEList)!")
    if (!signif %in% colnames(deres)) {
      stop(paste0(signif, " is not valid!"))
    }
    de.df <- deres %>% tibble::rownames_to_column(var = "Gene")
    # deal with pvalue or padj is zero, min(pvalue)*0.1 or min(padj)*0.1, https://github.com/kevinblighe/EnhancedVolcano/issues/43
    signif.min <- min(de.df[, signif][de.df[, signif] > 0], na.rm = TRUE)
    de.df <- de.df %>% dplyr::mutate(!!signif := ifelse(.data[[signif]] == 0,
      signif.min * 0.1, .data[[signif]]
    ))
    # classfy results
    de.df <- de.df %>%
      dplyr::mutate(regulation = dplyr::case_when(
        logFC > l2fc.threshold & .data[[signif]] < signif.threshold ~ "Up_regulated",
        logFC < -l2fc.threshold & .data[[signif]] < signif.threshold ~ "Down_regulated",
        abs(logFC) <= l2fc.threshold | .data[[signif]] >= signif.threshold ~ "Not_regulated"
      )) %>%
      dplyr::mutate_at(vars(regulation), as.factor) %>%
      tidyr::drop_na(regulation)
    de.df[[signif]] <- -log10(de.df[[signif]])
  } else if ("padj" %in% colnames(deres)) {
    message("The daobj is from DESeq2 (DESeqDataSet)!")
    if (!signif %in% colnames(deres)) {
      stop(paste0(signif, " is not valid!"))
    }
    de.df <- deres %>% tibble::rownames_to_column(var = "Gene")
    # deal with pvalue or padj is zero, min(pvalue)*0.1 or min(padj)*0.1, https://github.com/kevinblighe/EnhancedVolcano/issues/43
    signif.min <- min(de.df[, signif][de.df[, signif] > 0], na.rm = TRUE)
    de.df <- de.df %>% dplyr::mutate(!!signif := ifelse(.data[[signif]] == 0,
      signif.min * 0.1, .data[[signif]]
    ))
    # classfy results
    de.df <- de.df %>%
      dplyr::mutate(regulation = dplyr::case_when(
        log2FoldChange > l2fc.threshold & .data[[signif]] < signif.threshold ~ "Up_regulated",
        log2FoldChange < -l2fc.threshold & .data[[signif]] < signif.threshold ~ "Down_regulated",
        abs(log2FoldChange) <= l2fc.threshold | .data[[signif]] >= signif.threshold ~ "Not_regulated"
      )) %>%
      dplyr::mutate_at(vars(regulation), as.factor) %>%
      tidyr::drop_na(regulation)
    de.df[[signif]] <- -log10(de.df[[signif]])
  } else {
    stop("The deres is from either DESeq2 or edgeR!")
  }
  # modify colnames
  if (data.type != "RNA") {
    colnames(de.df) <- gsub(pattern = "^Gene$", replacement = "Peak", x = colnames(de.df))
  }
  # update paras
  da.list$paras$signif <- signif
  da.list$paras$signif.threshold <- signif.threshold
  da.list$paras$l2fc.threshold <- l2fc.threshold
  return(list(da.list = da.list, da.df = de.df))
}

# check required data and paras
CheckDataParas <- function(da.list, rd, rp, name = "da.list") {
  # check required data
  dn <- names(da.list)
  valid.dn <- intersect(rd, dn)
  if (length(valid.dn) != length(rd)) {
    lack.dn <- setdiff(rd, dn)
    stop("Require ", paste(rd, collapse = ", "), " in ", name, ", lack: ", paste(lack.dn, collapse = ", "), ". You should run ConductDA first!")
  }
  # check required paras
  para.list <- da.list$paras
  para.names <- names(para.list)
  valid.paras <- intersect(rp, para.names)
  if (length(valid.paras) != length(rp)) {
    lack.paras <- setdiff(rp, para.names)
    stop("Require ", paste(rp, collapse = ", "), " in ", name, "$paras, lack: ", paste(lack.paras, collapse = ", "), ". You should run ConductDA first!")
  }
}

# classify Up_regulated, Down_regulated and Not_regulated
PrepareDEPlot <- function(deres, signif = "padj", signif.threshold = 0.05, l2fc.threshold = 1, label.key = NULL) {
  deres <- as.data.frame(deres)
  if ("FDR" %in% colnames(deres)) {
    message("The daobj is from edgeR (DGEList)!")
    if (!signif %in% colnames(deres)) {
      stop(paste0(signif, " is not valid!"))
    }
    # modify edgeR results
    if (is.null(label.key)) {
      de.df <- deres %>%
        tibble::rownames_to_column(var = "Gene") %>%
        dplyr::select(c("Gene", "logFC", "logCPM", `signif`)) %>%
        purrr::set_names(c("Gene", "log2FoldChange", "abundance", "signif"))
    } else {
      de.df <- deres %>%
        tibble::rownames_to_column(var = "Gene") %>%
        dplyr::select(c("Gene", "logFC", "logCPM", `signif`, `label.key`)) %>%
        purrr::set_names(c("Gene", "log2FoldChange", "abundance", "signif", label.key))
    }
  } else if ("padj" %in% colnames(deres)) {
    message("The daobj is from DESeq2 (DESeqDataSet)!")
    if (!signif %in% colnames(deres)) {
      stop(paste0(signif, " is not valid!"))
    }
    if (is.null(label.key)) {
      de.df <- deres %>%
        tibble::rownames_to_column(var = "Gene") %>%
        dplyr::select(c("Gene", "log2FoldChange", "baseMean", `signif`)) %>%
        purrr::set_names(c("Gene", "log2FoldChange", "abundance", "signif"))
    } else {
      de.df <- deres %>%
        tibble::rownames_to_column(var = "Gene") %>%
        dplyr::select(c("Gene", "log2FoldChange", "baseMean", `signif`, `label.key`)) %>%
        purrr::set_names(c("Gene", "log2FoldChange", "abundance", "signif", label.key))
    }
  } else {
    stop("The deres is from either DESeq2 or edgeR!")
  }
  # deal with pvalue or padj is zero, min(pvalue)*0.1 or min(padj)*0.1, https://github.com/kevinblighe/EnhancedVolcano/issues/43
  signif.min <- min(de.df$signif[de.df$signif > 0])
  de.df <- de.df %>% dplyr::mutate(signif = ifelse(signif == 0, signif.min * 0.1, signif))
  # filter na
  de.df <- de.df %>%
    tidyr::drop_na(signif) %>%
    tidyr::drop_na(log2FoldChange)
  # anno the results
  de.df <- de.df %>%
    dplyr::mutate(regulation = dplyr::case_when(
      log2FoldChange > l2fc.threshold & signif < signif.threshold ~ "Up_regulated",
      log2FoldChange < -l2fc.threshold & signif < signif.threshold ~ "Down_regulated",
      abs(log2FoldChange) <= l2fc.threshold | signif >= signif.threshold ~ "Not_regulated"
    )) %>%
    dplyr::mutate_at(vars(regulation), as.factor) %>%
    tidyr::drop_na(regulation)
  de.df$signif <- -log10(de.df$signif)

  return(de.df)
}

#' Volcano Plot for Differential Analysis Results.
#'
#' @param da.list List contains daobj, all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required).
#' Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param point.alpha Transparency of points. Default: 0.6.
#' @param point.size.vec Point size for regular (all points) and(or) labeled points.
#' Default: 2 for regular and 4 for labeled points.
#' @param linetype Line type corresponding to (log2FoldChange and pvalue/padj) thresholds. Default: 2.
#' @param point.color.vec Point color for Down, Not, Up regulated results.
#' Default: red for Up, grey for Not and blue for Down.
#' @param legend.pos Legend position. Valid values: bottom, top, left, right, none. Default: top.
#' @param label.num Top number of genes/peaks to label, descending order according to \code{abs(log2FoldChange)} (\code{label.num} for Up_regulated and Down_regulated genes/peaks separately).
#' When \code{label.df} is set NULL, use this to determine genes/peaks to label. Default: NULL.
#' @param label.df Dataframe contains genes/peaks to label, at least contains Gene column (the values should match the rownames of \code{da.list$AllResults}). Default: NULL (use \code{label.num}).
#' @param label.key Which column to use as label. Can be columns of \code{da.list$AllResults} or \code{label.df}.
#' Default: NULL (use rownames of \code{da.list$AllResults} or Gene column of \code{label.df}).
#' @param label.color Color vector for labels. Default: NULL.
#' @param tick.trans Scale transformations for y axis. Default: sqrt.
#' @param ticklabel.break Y axis tick label break. Default: NULL.
#'
#' @return A ggplot2 object.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr select mutate case_when mutate_at filter top_n vars
#' @importFrom tidyr drop_na
#' @importFrom purrr set_names
#' @importFrom ggplot2 ggplot geom_point aes scale_color_manual geom_vline geom_hline theme_classic theme labs scale_y_continuous expansion
#' @importFrom ggrepel geom_text_repel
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
#' label.df <- data.frame(Gene = c("ENSMUSG00000022439.9", "ENSMUSG00000097814.5", "ENSMUSG00000061099.12", "ENSMUSG00000027849.18"))
#' # label.df <- data.frame(Gene = c("ENSMUSG00000022439", "ENSMUSG00000097814", "ENSMUSG00000061099", "ENSMUSG00000027849")) # ENSEMBL genes without the version is also supported
#' VolcanoPlot(da.list = da.list, label.df = label.df, label.key = "SYMBOL", point.alpha = 0.8, label.color = c("purple", "green"), tick.trans = NULL)
VolcanoPlot <- function(da.list, point.alpha = 0.6, point.size.vec = c(2, 4), linetype = 2,
                        point.color.vec = c("blue", "grey", "red"), legend.pos = "top",
                        label.num = NULL, label.df = NULL, label.key = NULL, label.color = NULL,
                        tick.trans = NULL, ticklabel.break = NULL) {
  # check required data and paras
  CheckDataParas(da.list = da.list, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"))
  # prepare the input
  deres <- da.list$AllResults %>% as.data.frame()
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold
  # preapare DE dataframe
  if (!is.null(label.key)) {
    if (!label.key %in% colnames(deres)) {
      if (is.null(label.df)) {
        stop("The label.df is NULL and label.key: ", label.key, " is not in the colnames of da.list$AllResults (", paste(colnames(deres), collapse = ", "))
      } else if (!label.key %in% colnames(label.df)) {
        stop("The label.key: ", label.key, " is not in the colnames of da.list$AllResults (", paste(colnames(deres), collapse = ", "), ") and label.df (", paste(colnames(label.df), collapse = ", "), ")")
      }
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
    } else {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = label.key)
    }
  } else {
    de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
  }
  # remove ENS gene version information
  if (all(grepl("^ENS", de.df$Gene))) {
    de.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df$Gene)
  }
  up.de.df <- de.df %>% dplyr::filter(regulation == "Up_regulated")
  down.de.df <- de.df %>% dplyr::filter(regulation == "Down_regulated")
  # plot
  if (length(point.size.vec) == 1) {
    point.size.vec <- rep(point.size.vec, 2)
  }
  p <- ggplot() +
    geom_point(
      data = de.df,
      aes(log2FoldChange, signif, color = regulation),
      size = point.size.vec[1], alpha = point.alpha
    ) +
    scale_color_manual(values = point.color.vec) +
    geom_vline(xintercept = c(-l2fc.threshold, l2fc.threshold), lty = linetype) +
    geom_hline(yintercept = -log10(signif.threshold), lty = linetype) +
    theme_classic(base_size = 14) +
    theme(legend.position = legend.pos) +
    labs(x = "log2FoldChange", y = paste0("-log10(", signif, ")"), color = "")
  if (!is.null(tick.trans)) {
    if (!is.null(ticklabel.break)) {
      p <- p +
        scale_y_continuous(
          expand = expansion(mult = c(0, 0.1), add = c(0, 0)),
          trans = tick.trans, breaks = ticklabel.break
        )
    } else {
      p <- p +
        scale_y_continuous(
          expand = expansion(mult = c(0, 0.1), add = c(0, 0)),
          trans = tick.trans
        )
    }
  } else {
    p <- p +
      scale_y_continuous(expand = expansion(mult = c(0, 0.1), add = c(0, 0)))
  }
  if (is.null(label.df)) {
    if (!is.null(label.num)) {
      label.data.up <- up.de.df %>% dplyr::top_n(n = label.num, wt = log2FoldChange)
      label.data.down <- down.de.df %>% dplyr::top_n(n = label.num, wt = -log2FoldChange)
      if (is.null(label.key) || (!label.key %in% colnames(up.de.df))) {
        label.key <- "Label"
        label.data.up[, label.key] <- label.data.up$Gene
        label.data.down[, label.key] <- label.data.down$Gene
      }
      label.data <- as.data.frame(rbind(label.data.up, label.data.down))
    } else {
      return(p)
    }
  } else if (nrow(label.df) >= 1) {
    if (is.null(label.key)) {
      label.key <- "Label"
      label.df[, label.key] <- label.df$Gene
    }
    # remove ENS gene version information
    if (all(grepl("^ENS", label.df$Gene))) {
      label.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = label.df$Gene)
    }
    label.data.up <- merge(up.de.df, label.df, by = "Gene") %>% as.data.frame()
    label.data.down <- merge(down.de.df, label.df, by = "Gene") %>% as.data.frame()
    label.data <- as.data.frame(rbind(label.data.up, label.data.down))
    if (nrow(label.data) == 0) {
      warning("No valid genes/peaks detected to label, please check label.df and the status of label.df$Gene (if up-regulated or down-regulated)!")
      return(p)
    }
  }
  if (is.null(label.color)) {
    p <- p +
      geom_point(
        data = label.data,
        aes(log2FoldChange, signif),
        size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data,
        aes(log2FoldChange, signif),
        label = label.data[, label.key]
      )
  } else if (length(label.color) == 1) {
    p <- p +
      geom_point(
        data = label.data,
        aes(log2FoldChange, signif),
        color = label.color, size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data,
        aes(log2FoldChange, signif),
        label = label.data[, label.key]
      )
  } else if (length(label.color) == 2) {
    p <- p +
      geom_point(
        data = label.data.up,
        aes(log2FoldChange, signif),
        color = label.color[1], size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data.up,
        aes(log2FoldChange, signif),
        label = label.data.up[, label.key]
      ) +
      geom_point(
        data = label.data.down,
        aes(log2FoldChange, signif),
        color = label.color[2], size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data.down,
        aes(log2FoldChange, signif),
        label = label.data.down[, label.key]
      )
  }
  return(p)
}

#' Interactive Volcano Plot for Differential Analysis Results.
#'
#' @param da.list List contains daobj, all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required).
#' Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param point.alpha Transparency of points. Default: 0.6.
#' @param point.size Point size. Default: 2.
#' @param linetype Line type corresponding to (log2FoldChange and pvalue/padj) thresholds. Default: 2.
#' @param point.color.vec Point color for Down, Not, Up regulated results.
#' Default: red for Up, grey for Not and blue for Down.
#' @param label.key Column of \code{da.list$AllResults}  to use as label. Default: NULL (use rownames of \code{da.list$AllResults}).
#' @param tick.trans Scale transformations for y axis. Default: sqrt.
#' @param ticklabel.break Y axis tick label break. Default: NULL.
#'
#' @return A plotly object.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr select mutate case_when mutate_at vars
#' @importFrom tidyr drop_na
#' @importFrom purrr set_names
#' @importFrom ggplot2 ggplot geom_point aes scale_color_manual geom_vline geom_hline theme_classic labs scale_y_continuous expansion
#' @importFrom plotly ggplotly partial_bundle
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
#' VolcanoPloti(da.list = da.list, label.key = "SYMBOL", point.alpha = 0.8, tick.trans = NULL)
VolcanoPloti <- function(da.list, point.alpha = 0.6, point.size = 2, linetype = 2,
                         point.color.vec = c("blue", "grey", "red"),
                         label.key = NULL, tick.trans = NULL, ticklabel.break = NULL) {
  # check required data and paras
  CheckDataParas(da.list = da.list, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"))
  # prepare the input
  deres <- da.list$AllResults %>% as.data.frame()
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold
  # preapare DE dataframe
  if (!is.null(label.key)) {
    if (!label.key %in% colnames(deres)) {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
    } else {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = label.key)
    }
  } else {
    de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
  }
  # remove ENS gene version information
  if (all(grepl("^ENS", de.df$Gene))) {
    de.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df$Gene)
  }
  # prepare label key
  if (is.null(label.key)) {
    label_key <- "Gene"
  } else {
    label_key <- label.key
  }
  # create plot
  p <- ggplot(
    data = de.df,
    aes_string(x = "log2FoldChange", y = "signif", color = "regulation", label = label_key)
  ) +
    geom_point(
      size = point.size, alpha = point.alpha
    ) +
    scale_color_manual(values = point.color.vec) +
    geom_vline(xintercept = c(-l2fc.threshold, l2fc.threshold), lty = linetype) +
    geom_hline(yintercept = -log10(signif.threshold), lty = linetype) +
    theme_classic(base_size = 14) +
    labs(x = "log2FoldChange", y = paste0("-log10(", signif, ")"), color = "")
  if (!is.null(tick.trans)) {
    if (!is.null(ticklabel.break)) {
      p <- p +
        scale_y_continuous(
          expand = expansion(mult = c(0, 0.1), add = c(0, 0)),
          trans = tick.trans, breaks = ticklabel.break
        )
    } else {
      p <- p +
        scale_y_continuous(
          expand = expansion(mult = c(0, 0.1), add = c(0, 0)),
          trans = tick.trans
        )
    }
  } else {
    p <- p +
      scale_y_continuous(expand = expansion(mult = c(0, 0.1), add = c(0, 0)))
  }
  return(plotly::ggplotly(p) %>% plotly::partial_bundle())
}

#' Scatter Plot for Differential Analysis Results.
#'
#' @param da.list List contains daobj (required), all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required).
#' Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param base The base of logarithms. Default: 10.
#' @param point.alpha Transparency of points. Default: 0.6.
#' @param point.size.vec Point size for regular (all points) and(or) labeled points. Default: 2 for regular and 4 for labeled points.
#' @param linetype The type of diagonal line. Default: 2.
#' @param point.color.vec Point color for Down, Not, Up regulated genes/peaks. Default: red for Up, grey for Not and blue for Down.
#' @param legend.pos Legend position. Valid values: bottom, top, left, right, none. Default: top.
#' @param label.num Top number of genes/peaks to label, descending order according to \code{abs(log2FoldChange)} (\code{label.num} for Up_regulated and Down_regulated genes/peaks separately).
#' When \code{label.df} is set NULL, use this to determine genes/peaks to label. Default: NULL.
#' @param label.df Dataframe contains genes/peaks to label, at least contains Gene column (the values should match the rownames of \code{da.list$AllResults}). Default: NULL(use \code{label.num}).
#' @param label.key Which column to use as label. Can be columns of \code{da.list$AllResults} or \code{label.df}.
#' Default: NULL (use rownames of \code{da.list$AllResults} or Gene column of \code{label.df}).
#' @param label.color Color vector for labels. Default: NULL.
#'
#' @return A ggplot2 object.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr select mutate case_when mutate_at pull filter top_n vars
#' @importFrom tidyr drop_na
#' @importFrom purrr set_names
#' @importFrom SummarizedExperiment colData
#' @importFrom DESeq2 estimateSizeFactors counts
#' @importFrom ggplot2 ggplot geom_point aes scale_color_manual theme_classic theme element_rect annotation_logticks labs geom_abline
#' @importFrom ggrepel geom_text_repel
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
#' label.df <- data.frame(Gene = c("ENSMUSG00000022439.9", "ENSMUSG00000097814.5", "ENSMUSG00000061099.12", "ENSMUSG00000027849.18"))
#' # label.df <- data.frame(Gene = c("ENSMUSG00000022439", "ENSMUSG00000097814", "ENSMUSG00000061099", "ENSMUSG00000027849")) # ENSEMBL genes without the version is also supported
#' ScatterPlot(da.list = da.list, label.df = label.df, label.key = "SYMBOL", point.alpha = 0.8, label.color = c("purple", "green"))
ScatterPlot <- function(da.list, base = 10, point.alpha = 0.6, point.size.vec = c(2, 4),
                        linetype = 2, point.color.vec = c("blue", "grey", "red"), legend.pos = "top",
                        label.num = NULL, label.df = NULL, label.key = NULL, label.color = NULL) {
  # check required data and paras
  CheckDataParas(
    da.list = da.list, rd = c("daobj", "AllResults", "paras"),
    rp = c("group.key", "ref.group", "signif", "signif.threshold", "l2fc.threshold")
  )
  # prepare the input
  daobj <- da.list$daobj
  deres <- da.list$AllResults %>% as.data.frame()
  group.key <- da.list$paras$group.key
  ref.group <- da.list$paras$ref.group
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold
  # get count matrix and metadata
  if (!"sizeFactor" %in% colnames(SummarizedExperiment::colData(daobj))) {
    daobj <- DESeq2::estimateSizeFactors(daobj)
  }
  counts.matrix <- DESeq2::counts(daobj, normalized = TRUE)
  metadata <- as.data.frame(SummarizedExperiment::colData(daobj)) %>% tibble::rownames_to_column(var = "Sample")
  # get ref condition
  groups <- unique(as.character(metadata[, group.key]))
  # get mean matrix
  treat.group <- setdiff(groups, ref.group)
  ref.samples <- metadata[metadata[, group.key] == ref.group, ] %>% dplyr::pull(Sample)
  treat.samples <- metadata[metadata[, group.key] == treat.group, ] %>% dplyr::pull(Sample)
  ref.matrix <- counts.matrix[, ref.samples]
  treat.matrix <- counts.matrix[, treat.samples]
  ref.mean.matrix <- apply(ref.matrix, 1, mean) %>%
    as.data.frame() %>%
    purrr::set_names(c("Group1"))
  treat.mean.matrix <- apply(treat.matrix, 1, mean) %>%
    as.data.frame() %>%
    purrr::set_names(c("Group2"))
  mean.matrix <- merge(ref.mean.matrix, treat.mean.matrix, by = 0) %>%
    as.data.frame() %>%
    tibble::column_to_rownames(var = "Row.names")
  # get log transformed matrix
  log.mean.matrix <- round(log(mean.matrix + 1, base = base), digits = 4)
  # preapare DE dataframe
  if (!is.null(label.key)) {
    if (!label.key %in% colnames(deres)) {
      if (is.null(label.df)) {
        stop("The label.df is NULL and label.key: ", label.key, " is not in the colnames of da.list$AllResults (", paste(colnames(deres), collapse = ", "))
      } else if (!label.key %in% colnames(label.df)) {
        stop("The label.key: ", label.key, " is not in the colnames of da.list$AllResults (", paste(colnames(deres), collapse = ", "), ") and label.df (", paste(colnames(label.df), collapse = ", "), ")")
      }
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
    } else {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = label.key)
    }
  } else {
    de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
  }
  # merge info
  de.df <- merge(de.df, log.mean.matrix, by.x = "Gene", by.y = 0)
  # remove ENS gene version information
  if (all(grepl("^ENS", de.df$Gene))) {
    de.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df$Gene)
  }
  # create basic plot
  if (length(point.size.vec) == 1) {
    point.size.vec <- rep(point.size.vec, 2)
  }
  p <- ggplot() +
    geom_point(
      data = de.df,
      aes(Group1, Group2, color = regulation),
      size = point.size.vec[1], alpha = point.alpha
    ) +
    scale_color_manual(values = point.color.vec) +
    theme_classic(base_size = 14) +
    theme(panel.background = element_rect(color = "black")) +
    annotation_logticks(base = base) +
    labs(
      x = paste0("Log", base, "(Mean of Normalized Counts (", ref.group, "))"),
      y = paste0("Log", base, "(Mean of Normalized Counts (", treat.group, "))"), color = ""
    ) +
    theme(legend.position = legend.pos) +
    geom_abline(intercept = 0, slope = 1, col = "black", linetype = linetype, size = 0.5)
  # get up and down regulated data
  up.de.df <- de.df %>% dplyr::filter(regulation == "Up_regulated")
  down.de.df <- de.df %>% dplyr::filter(regulation == "Down_regulated")
  if (is.null(label.df)) {
    if (!is.null(label.num)) {
      label.data.up <- up.de.df %>% dplyr::top_n(n = label.num, wt = log2FoldChange)
      label.data.down <- down.de.df %>% dplyr::top_n(n = label.num, wt = -log2FoldChange)
      if (is.null(label.key) || (!label.key %in% colnames(up.de.df))) {
        label.key <- "Label"
        label.data.up[, label.key] <- label.data.up$Gene
        label.data.down[, label.key] <- label.data.down$Gene
      }
      label.data <- as.data.frame(rbind(label.data.up, label.data.down))
    } else {
      return(p)
    }
  } else if (nrow(label.df) >= 1) {
    if (is.null(label.key)) {
      label.key <- "Label"
      label.df[, label.key] <- label.df$Gene
    }
    # remove ENS gene version information
    if (all(grepl("^ENS", label.df$Gene))) {
      label.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = label.df$Gene)
    }
    label.data.up <- merge(up.de.df, label.df, by = "Gene") %>% as.data.frame()
    label.data.down <- merge(down.de.df, label.df, by = "Gene") %>% as.data.frame()
    label.data <- as.data.frame(rbind(label.data.up, label.data.down))
    if (nrow(label.data) == 0) {
      warning("No valid genes/peaks detected to label, please check label.df and the status of label.df$Gene (if up-regulated or down-regulated)!")
      return(p)
    }
  }
  if (is.null(label.color)) {
    p <- p +
      geom_point(
        data = label.data,
        aes(Group1, Group2),
        size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data,
        aes(Group1, Group2),
        label = label.data[, label.key]
      )
  } else if (length(label.color) == 1) {
    p <- p +
      geom_point(
        data = label.data,
        aes(Group1, Group2),
        color = label.color, size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data,
        aes(Group1, Group2),
        label = label.data[, label.key]
      )
  } else if (length(label.color) == 2) {
    p <- p +
      geom_point(
        data = label.data.up,
        aes(Group1, Group2),
        color = label.color[1], size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data.up,
        aes(Group1, Group2),
        label = label.data.up[, label.key]
      ) +
      geom_point(
        data = label.data.down,
        aes(Group1, Group2),
        color = label.color[2], size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data.down,
        aes(Group1, Group2),
        label = label.data.down[, label.key]
      )
  }
  return(p)
}

#' Interactive Scatter Plot for Differential Analysis Results.
#'
#' @param da.list List contains daobj (required), all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required).
#' Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param base The base of logarithms. Default: 10.
#' @param point.alpha Transparency of points. Default: 0.6.
#' @param point.size Point color. Default: 2.
#' @param linetype The type of diagonal line. Default: 2.
#' @param point.color.vec Point color for Down, Not, Up regulated genes/peaks. Default: red for Up, grey for Not and blue for Down.
#' @param label.key Column of \code{da.list$AllResults}  to use as label. Default: NULL (use rownames of \code{da.list$AllResults}).
#'
#' @return A plotly object.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr select mutate case_when mutate_at pull vars
#' @importFrom tidyr drop_na
#' @importFrom purrr set_names
#' @importFrom SummarizedExperiment colData
#' @importFrom DESeq2 estimateSizeFactors counts
#' @importFrom ggplot2 ggplot geom_point aes scale_color_manual theme_classic theme element_rect labs geom_abline
#' @importFrom plotly ggplotly partial_bundle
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
#' ScatterPloti(da.list = da.list, label.key = "SYMBOL", point.alpha = 0.8)
ScatterPloti <- function(da.list, base = 10, point.alpha = 0.6, point.size = 2,
                         linetype = 2, point.color.vec = c("blue", "grey", "red"),
                         label.key = NULL) {
  # check required data and paras
  CheckDataParas(
    da.list = da.list, rd = c("daobj", "AllResults", "paras"),
    rp = c("group.key", "ref.group", "signif", "signif.threshold", "l2fc.threshold")
  )
  # prepare the input
  daobj <- da.list$daobj
  deres <- da.list$AllResults %>% as.data.frame()
  group.key <- da.list$paras$group.key
  ref.group <- da.list$paras$ref.group
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold
  # get count matrix and metadata
  if (!"sizeFactor" %in% colnames(SummarizedExperiment::colData(daobj))) {
    daobj <- DESeq2::estimateSizeFactors(daobj)
  }
  counts.matrix <- DESeq2::counts(daobj, normalized = TRUE)
  metadata <- as.data.frame(SummarizedExperiment::colData(daobj)) %>% tibble::rownames_to_column(var = "Sample")
  # get ref condition
  groups <- unique(as.character(metadata[, group.key]))
  # get mean matrix
  treat.group <- setdiff(groups, ref.group)
  ref.samples <- metadata[metadata[, group.key] == ref.group, ] %>% dplyr::pull(Sample)
  treat.samples <- metadata[metadata[, group.key] == treat.group, ] %>% dplyr::pull(Sample)
  ref.matrix <- counts.matrix[, ref.samples]
  treat.matrix <- counts.matrix[, treat.samples]
  ref.mean.matrix <- apply(ref.matrix, 1, mean) %>%
    as.data.frame() %>%
    purrr::set_names(c("Group1"))
  treat.mean.matrix <- apply(treat.matrix, 1, mean) %>%
    as.data.frame() %>%
    purrr::set_names(c("Group2"))
  mean.matrix <- merge(ref.mean.matrix, treat.mean.matrix, by = 0) %>%
    as.data.frame() %>%
    tibble::column_to_rownames(var = "Row.names")
  # get log transformed matrix
  log.mean.matrix <- round(log(mean.matrix + 1, base = base), digits = 4)
  # preapare DE dataframe
  if (!is.null(label.key)) {
    if (!label.key %in% colnames(deres)) {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
    } else {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = label.key)
    }
  } else {
    de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
  }
  # merge info
  de.df <- merge(de.df, log.mean.matrix, by.x = "Gene", by.y = 0)
  # remove ENS gene version information
  if (all(grepl("^ENS", de.df$Gene))) {
    de.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df$Gene)
  }
  # prepare label key
  if (is.null(label.key)) {
    label_key <- "Gene"
  } else {
    label_key <- label.key
  }
  p <- ggplot(
    data = de.df,
    aes_string(x = "Group1", y = "Group2", color = "regulation", label = label_key)
  ) +
    geom_point(
      size = point.size, alpha = point.alpha
    ) +
    scale_color_manual(values = point.color.vec) +
    theme_classic(base_size = 14) +
    theme(panel.background = element_rect(color = "black")) +
    labs(
      x = paste0("Log", base, "(Mean of Normalized Counts (", ref.group, "))"),
      y = paste0("Log", base, "(Mean of Normalized Counts (", treat.group, "))"), color = ""
    ) +
    geom_abline(intercept = 0, slope = 1, col = "black", linetype = linetype, size = 0.5)
  return(plotly::ggplotly(p) %>% plotly::partial_bundle())
}

#' MA Plot for Differential Analysis Results.
#'
#' @param da.list List contains daobj, all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required).
#' Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param point.alpha Transparency of points. Default: 0.6.
#' @param point.size.vec Point size for regular (all points) and(or) labeled points. Default: 2 for regular and 4 for labeled points.
#' @param linetype Line type corresponding to log2FoldChange thresholds. Default: 2.
#' @param point.color.vec Point color for Down, Not, Up regulated genes or peaks. Default: red for Up, grey for Not and blue for Down.
#' @param legend.pos Legend position. Valid values: bottom, top, left, right, none. Default: top.
#' @param label.num Top number of genes/peaks to label, descending order according to \code{abs(log2FoldChange)} (\code{label.num} for Up_regulated and Down_regulated genes/peaks separately).
#' When \code{label.df} is set NULL, use this to determine genes/peaks to label. Default: NULL.
#' @param label.df Dataframe contains genes/peaks to label, at least contains Gene column (the values should match the rownames of \code{da.list$AllResults}). Default: NULL (use \code{label.num}).
#' @param label.key Which column to use as label. Can be columns of \code{da.list$AllResults} or \code{label.df}.
#' Default: NULL (use rownames of \code{da.list$AllResults} or Gene column of \code{label.df}).
#' @param label.color Color vector for labels. Default: NULL.
#'
#' @return A ggplot2 object.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr select mutate case_when mutate_at filter top_n vars
#' @importFrom tidyr drop_na
#' @importFrom purrr set_names
#' @importFrom ggplot2 ggplot aes scale_color_manual geom_hline theme_classic theme labs element_rect geom_point
#' @importFrom ggrepel geom_text_repel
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
#' label.df <- data.frame(Gene = c("ENSMUSG00000022439.9", "ENSMUSG00000097814.5", "ENSMUSG00000061099.12", "ENSMUSG00000027849.18"))
#' # label.df <- data.frame(Gene = c("ENSMUSG00000022439", "ENSMUSG00000097814", "ENSMUSG00000061099", "ENSMUSG00000027849")) # ENSEMBL genes without the version is also supported
#' MAPlot(da.list = da.list, label.df = label.df, label.key = "SYMBOL", point.alpha = 0.8, label.color = c("purple", "green"))
MAPlot <- function(da.list, point.alpha = 0.6, point.size.vec = c(2, 4), linetype = 2,
                   point.color.vec = c("blue", "grey", "red"), legend.pos = "top",
                   label.num = NULL, label.df = NULL, label.key = NULL, label.color = NULL) {
  # check required data and paras
  CheckDataParas(da.list = da.list, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"))
  # prepare the input
  deres <- da.list$AllResults %>% as.data.frame()
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold
  # preapare DE dataframe
  if (!is.null(label.key)) {
    if (!label.key %in% colnames(deres)) {
      if (is.null(label.df)) {
        stop("The label.df is NULL and label.key: ", label.key, " is not in the colnames of da.list$AllResults (", paste(colnames(deres), collapse = ", "))
      } else if (!label.key %in% colnames(label.df)) {
        stop("The label.key: ", label.key, " is not in the colnames of da.list$AllResults (", paste(colnames(deres), collapse = ", "), ") and label.df (", paste(colnames(label.df), collapse = ", "), ")")
      }
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
    } else {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = label.key)
    }
  } else {
    de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
  }
  # remove ENS gene version information
  if (all(grepl("^ENS", de.df$Gene))) {
    de.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df$Gene)
  }
  # determine analysis method
  if ("FDR" %in% colnames(deres)) {
    x.label <- "Average log CPM"
  } else if ("padj" %in% colnames(deres)) {
    x.label <- "Log2(mean of normalized counts)"
    de.df$abundance <- round(log2(de.df$abundance + 1), digits = 4)
  } else {
    stop("The deres is from either DESeq2 or edgeR!")
  }
  up.de.df <- de.df %>% dplyr::filter(regulation == "Up_regulated")
  down.de.df <- de.df %>% dplyr::filter(regulation == "Down_regulated")
  # create plot
  if (length(point.size.vec) == 1) {
    point.size.vec <- rep(point.size.vec, 2)
  }
  p <- ggplot() +
    geom_point(
      data = de.df,
      aes(abundance, log2FoldChange, color = regulation),
      size = point.size.vec[1], alpha = point.alpha
    ) +
    scale_color_manual(values = point.color.vec) +
    geom_hline(yintercept = c(-l2fc.threshold, l2fc.threshold), lty = linetype) +
    theme_classic(base_size = 14) +
    theme(legend.position = legend.pos) +
    labs(x = x.label, color = "") +
    theme(panel.background = element_rect(color = "black"))
  if (is.null(label.df)) {
    if (!is.null(label.num)) {
      label.data.up <- up.de.df %>% dplyr::top_n(n = label.num, wt = log2FoldChange)
      label.data.down <- down.de.df %>% dplyr::top_n(n = label.num, wt = -log2FoldChange)
      if (is.null(label.key) || (!label.key %in% colnames(up.de.df))) {
        label.key <- "Label"
        label.data.up[, label.key] <- label.data.up$Gene
        label.data.down[, label.key] <- label.data.down$Gene
      }
      label.data <- as.data.frame(rbind(label.data.up, label.data.down))
    } else {
      return(p)
    }
  } else if (nrow(label.df) >= 1) {
    if (is.null(label.key)) {
      label.key <- "Label"
      label.df[, label.key] <- label.df$Gene
    }
    # remove ENS gene version information
    if (all(grepl("^ENS", label.df$Gene))) {
      label.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = label.df$Gene)
    }
    label.data.up <- merge(up.de.df, label.df, by = "Gene") %>% as.data.frame()
    label.data.down <- merge(down.de.df, label.df, by = "Gene") %>% as.data.frame()
    label.data <- as.data.frame(rbind(label.data.up, label.data.down))
    if (nrow(label.data) == 0) {
      warning("No valid genes/peaks detected to label, please check label.df and the status of label.df$Gene (if up-regulated or down-regulated)!")
      return(p)
    }
  }
  if (is.null(label.color)) {
    p <- p +
      geom_point(
        data = label.data,
        aes(abundance, log2FoldChange),
        size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data,
        aes(abundance, log2FoldChange),
        label = label.data[, label.key]
      )
  } else if (length(label.color) == 1) {
    p <- p +
      geom_point(
        data = label.data,
        aes(abundance, log2FoldChange),
        color = label.color, size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data,
        aes(abundance, log2FoldChange),
        label = label.data[, label.key]
      )
  } else if (length(label.color) == 2) {
    p <- p +
      geom_point(
        data = label.data.up,
        aes(abundance, log2FoldChange),
        color = label.color[1], size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data.up,
        aes(abundance, log2FoldChange),
        label = label.data.up[, label.key]
      ) +
      geom_point(
        data = label.data.down,
        aes(abundance, log2FoldChange),
        color = label.color[2], size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data.down,
        aes(abundance, log2FoldChange),
        label = label.data.down[, label.key]
      )
  }
  return(p)
}

#' Interactive MA Plot for Differential Analysis Results.
#'
#' @param da.list List contains daobj, all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required).
#' Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param point.alpha Transparency of points. Default: 0.6.
#' @param point.size Point size. Default: 2.
#' @param linetype Line type corresponding to log2FoldChange thresholds. Default: 2.
#' @param point.color.vec Point color for Down, Not, Up regulated genes or peaks. Default: red for Up, grey for Not and blue for Down.
#' @param label.key Column of \code{da.list$AllResults}  to use as label. Default: NULL (use rownames of \code{da.list$AllResults}).
#'
#' @return A plotly object.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr select mutate case_when mutate_at vars
#' @importFrom tidyr drop_na
#' @importFrom purrr set_names
#' @importFrom ggplot2 ggplot aes scale_color_manual geom_hline theme_classic theme labs element_rect geom_point
#' @importFrom plotly ggplotly partial_bundle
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
#' MAPloti(da.list = da.list, label.key = "SYMBOL", point.alpha = 0.8)
MAPloti <- function(da.list, point.alpha = 0.6, point.size = 2, linetype = 2,
                    point.color.vec = c("blue", "grey", "red"), label.key = NULL) {
  # check required data and paras
  CheckDataParas(da.list = da.list, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"))
  # prepare the input
  deres <- da.list$AllResults %>% as.data.frame()
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold
  # preapare DE dataframe
  if (!is.null(label.key)) {
    if (!label.key %in% colnames(deres)) {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
    } else {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = label.key)
    }
  } else {
    de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
  }
  # remove ENS gene version information
  if (all(grepl("^ENS", de.df$Gene))) {
    de.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df$Gene)
  }
  # determine analysis method
  if ("FDR" %in% colnames(deres)) {
    x.label <- "Average log CPM"
  } else if ("padj" %in% colnames(deres)) {
    x.label <- "Log2(mean of normalized counts)"
    de.df$abundance <- round(log2(de.df$abundance + 1), digits = 4)
  } else {
    stop("The deres is from either DESeq2 or edgeR!")
  }
  # prepare label key
  if (is.null(label.key)) {
    label_key <- "Gene"
  } else {
    label_key <- label.key
  }
  # create plot
  p <- ggplot(
    data = de.df,
    aes_string(x = "abundance", y = "log2FoldChange", color = "regulation", label = label_key)
  ) +
    geom_point(
      size = point.size, alpha = point.alpha
    ) +
    scale_color_manual(values = point.color.vec) +
    geom_hline(yintercept = c(-l2fc.threshold, l2fc.threshold), lty = linetype) +
    theme_classic(base_size = 14) +
    labs(x = x.label, color = "") +
    theme(panel.background = element_rect(color = "black"))
  return(plotly::ggplotly(p) %>% plotly::partial_bundle())
}

#' Rank Plot for Differential Analysis Results.
#'
#' @param da.list List contains daobj (required), all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required).
#' Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param point.alpha Transparency of points. Default: 0.6.
#' @param point.size.vec Point size for regular (all points) and(or) labeled points. Default: 2 for regular and 4 for labeled points.
#' @param point.color.vec Point color for Down, Up regulated genes or peaks. Default: red for Up and blue for Down.
#' @param legend.pos Legend position. Valid values: bottom, top, left, right, none. Default: top.
#' @param label.num Top number of genes/peaks to label, descending order according to \code{abs(log2FoldChange)} (\code{label.num} for Up_regulated and Down_regulated genes/peaks separately).
#' When \code{label.df} is set NULL, use this to determine genes/peaks to label. Default: NULL.
#' @param label.df Dataframe contains genes/peaks to label, at least contains Gene column (the values should match the rownames of \code{da.list$AllResults}). Default: NULL (use \code{label.num}).
#' @param label.key Which column to use as label. Can be columns of \code{da.list$AllResults} or \code{label.df}.
#' Default: NULL (use rownames of \code{da.list$AllResults} or Gene column of \code{label.df}).
#' @param label.color Color vector for labels. Default: NULL.
#'
#' @return A ggplot2 object.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr select mutate case_when mutate_at filter arrange desc top_n vars
#' @importFrom tidyr drop_na
#' @importFrom purrr set_names
#' @importFrom ggplot2 ggplot geom_point aes scale_color_manual theme_classic theme labs element_rect
#' @importFrom ggrepel geom_text_repel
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
#' label.df <- data.frame(Gene = c("ENSMUSG00000022439.9", "ENSMUSG00000097814.5", "ENSMUSG00000061099.12", "ENSMUSG00000027849.18"))
#' # label.df <- data.frame(Gene = c("ENSMUSG00000022439", "ENSMUSG00000097814", "ENSMUSG00000061099", "ENSMUSG00000027849")) # ENSEMBL genes without the version is also supported
#' RankPlot(da.list = da.list, label.df = label.df, label.key = "SYMBOL", point.alpha = 0.8, label.color = c("purple", "green"))
RankPlot <- function(da.list, point.alpha = 0.6, point.size.vec = c(2, 4),
                     point.color.vec = c("blue", "red"), legend.pos = "top",
                     label.num = NULL, label.df = NULL, label.key = NULL, label.color = NULL) {
  # check required data and paras
  CheckDataParas(da.list = da.list, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"))
  # prepare the input
  deres <- da.list$AllResults %>% as.data.frame()
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold
  # preapare DE dataframe
  if (!is.null(label.key)) {
    if (!label.key %in% colnames(deres)) {
      if (is.null(label.df)) {
        stop("The label.df is NULL and label.key: ", label.key, " is not in the colnames of da.list$AllResults (", paste(colnames(deres), collapse = ", "))
      } else if (!label.key %in% colnames(label.df)) {
        stop("The label.key: ", label.key, " is not in the colnames of da.list$AllResults (", paste(colnames(deres), collapse = ", "), ") and label.df (", paste(colnames(label.df), collapse = ", "), ")")
      }
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
    } else {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = label.key)
    }
  } else {
    de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
  }
  # remove ENS gene version information
  if (all(grepl("^ENS", de.df$Gene))) {
    de.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df$Gene)
  }
  up.de.df <- de.df %>% dplyr::filter(regulation == "Up_regulated")
  down.de.df <- de.df %>% dplyr::filter(regulation == "Down_regulated")
  deg.df <- as.data.frame(rbind(up.de.df, down.de.df)) %>% dplyr::arrange(dplyr::desc(log2FoldChange))
  deg.df$Order <- 1:nrow(deg.df)
  up.deg.df <- deg.df %>% dplyr::filter(regulation == "Up_regulated")
  down.deg.df <- deg.df %>% dplyr::filter(regulation == "Down_regulated")
  # create plot
  if (length(point.size.vec) == 1) {
    point.size.vec <- rep(point.size.vec, 2)
  }
  p <- ggplot() +
    geom_point(
      data = deg.df,
      aes(Order, log2FoldChange, color = regulation),
      size = point.size.vec[1], alpha = point.alpha
    ) +
    scale_color_manual(values = point.color.vec) +
    theme_classic(base_size = 14) +
    theme(legend.position = legend.pos) +
    labs(x = "Gene", color = "") +
    theme(panel.background = element_rect(color = "black"))
  if (is.null(label.df)) {
    if (!is.null(label.num)) {
      label.data.up <- up.deg.df %>% dplyr::top_n(n = label.num, wt = log2FoldChange)
      label.data.down <- down.deg.df %>% dplyr::top_n(n = label.num, wt = -log2FoldChange)
      if (is.null(label.key) || (!label.key %in% colnames(up.de.df))) {
        label.key <- "Label"
        label.data.up[, label.key] <- label.data.up$Gene
        label.data.down[, label.key] <- label.data.down$Gene
      }
      label.data <- as.data.frame(rbind(label.data.up, label.data.down))
    } else {
      return(p)
    }
  } else if (nrow(label.df) >= 1) {
    if (is.null(label.key)) {
      label.key <- "Label"
      label.df[, label.key] <- label.df$Gene
    }
    # remove ENS gene version information
    if (all(grepl("^ENS", label.df$Gene))) {
      label.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = label.df$Gene)
    }
    label.data.up <- merge(up.deg.df, label.df, by = "Gene") %>% as.data.frame()
    label.data.down <- merge(down.deg.df, label.df, by = "Gene") %>% as.data.frame()
    label.data <- as.data.frame(rbind(label.data.up, label.data.down))
    if (nrow(label.data) == 0) {
      warning("No valid genes/peaks detected to label, please check label.df and the status of label.df$Gene (if up-regulated or down-regulated)!")
      return(p)
    }
  }
  if (is.null(label.color)) {
    p <- p +
      geom_point(
        data = label.data,
        aes(Order, log2FoldChange),
        size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data,
        aes(Order, log2FoldChange),
        label = label.data[, label.key]
      )
  } else if (length(label.color) == 1) {
    p <- p +
      geom_point(
        data = label.data,
        aes(Order, log2FoldChange),
        color = label.color, size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data,
        aes(Order, log2FoldChange),
        label = label.data[, label.key]
      )
  } else if (length(label.color) == 2) {
    p <- p +
      geom_point(
        data = label.data.up,
        aes(Order, log2FoldChange),
        color = label.color[1], size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data.up,
        aes(Order, log2FoldChange),
        label = label.data.up[, label.key]
      ) +
      geom_point(
        data = label.data.down,
        aes(Order, log2FoldChange),
        color = label.color[2], size = point.size.vec[2]
      ) +
      ggrepel::geom_text_repel(
        data = label.data.down,
        aes(Order, log2FoldChange),
        label = label.data.down[, label.key]
      )
  }
  return(p)
}

#' Interactive Rank Plot for Differential Analysis Results.
#'
#' @param da.list List contains daobj (required), all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required).
#' Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param point.alpha Transparency of points. Default: 0.6.
#' @param point.size Point size. Default: 2.
#' @param point.color.vec Point color for Down, Up regulated genes or peaks. Default: red for Up and blue for Down.
#' @param label.key Column of \code{da.list$AllResults}  to use as label. Default: NULL (use rownames of \code{da.list$AllResults}).
#'
#' @return A plotly object.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr select mutate case_when mutate_at filter arrange desc vars
#' @importFrom tidyr drop_na
#' @importFrom purrr set_names
#' @importFrom ggplot2 ggplot geom_point aes scale_color_manual theme_classic theme labs element_rect
#' @importFrom plotly ggplotly partial_bundle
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
#' RankPloti(da.list = da.list, label.key = "SYMBOL", point.alpha = 0.8)
RankPloti <- function(da.list, point.alpha = 0.6, point.size = 2,
                      point.color.vec = c("blue", "red"), label.key = NULL) {
  # check required data and paras
  CheckDataParas(da.list = da.list, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"))
  # prepare the input
  deres <- da.list$AllResults %>% as.data.frame()
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold
  # preapare DE dataframe
  if (!is.null(label.key)) {
    if (!label.key %in% colnames(deres)) {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
    } else {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = label.key)
    }
  } else {
    de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
  }
  # remove ENS gene version information
  if (all(grepl("^ENS", de.df$Gene))) {
    de.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df$Gene)
  }
  up.de.df <- de.df %>% dplyr::filter(regulation == "Up_regulated")
  down.de.df <- de.df %>% dplyr::filter(regulation == "Down_regulated")
  deg.df <- as.data.frame(rbind(up.de.df, down.de.df)) %>% dplyr::arrange(dplyr::desc(log2FoldChange))
  deg.df$Order <- 1:nrow(deg.df)
  up.deg.df <- deg.df %>% dplyr::filter(regulation == "Up_regulated")
  down.deg.df <- deg.df %>% dplyr::filter(regulation == "Down_regulated")
  # prepare label key
  if (is.null(label.key)) {
    label_key <- "Gene"
  } else {
    label_key <- label.key
  }
  # create plot
  p <- ggplot(
    data = deg.df,
    aes_string(x = "Order", y = "log2FoldChange", color = "regulation", label = label_key)
  ) +
    geom_point(
      size = point.size, alpha = point.alpha
    ) +
    scale_color_manual(values = point.color.vec) +
    theme_classic(base_size = 14) +
    labs(x = "Rank", color = "") +
    theme(panel.background = element_rect(color = "black"))
  return(plotly::ggplotly(p) %>% plotly::partial_bundle())
}

#' Gene Expression or Peak Accessibility/Binding Plot.
#'
#' @param da.list List contains daobj (required), all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required).
#' Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param feature.df Dataframe contains genes/peaks (should be in the Gene column) to show.
#' @param feature.key Which column to use as label. Can be columns of \code{da.list$AllResults} or \code{feature.df}.
#' Default: NULL (use Gene column of \code{feature.df}).
#' @param base The base of logarithms. Default: 10.
#' @param fill.color.vec Color to fill the box, the length should be the same as the length of the value of \code{da.list$paras$group.key}.
#' Default: c("blue", "red").
#' @param fill.alpha Transparency of color to fill. Default: 0.6.
#' @param plot.col Column number of final plot. Default: 2.
#' @param scales Scales same as \code{\link{facet_wrap}}.
#' @param legend.pos Legend position. Valid values: bottom, top, left, right, none. Default: top.
#'
#' @return A ggplot2 object.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr select mutate case_when mutate_at filter vars
#' @importFrom tidyr drop_na
#' @importFrom purrr set_names
#' @importFrom SummarizedExperiment colData
#' @importFrom DESeq2 estimateSizeFactors counts
#' @importFrom reshape2 melt
#' @importFrom ggplot2 ggplot aes geom_boxplot theme_classic theme element_rect element_blank scale_fill_manual labs facet_wrap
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
#' # visualize
#' feature.df <- data.frame(Gene = c("ENSMUSG00000022439.9", "ENSMUSG00000097814.5", "ENSMUSG00000061099.12", "ENSMUSG00000027849.18"))
#' # feature.df <- data.frame(Gene = c("ENSMUSG00000022439", "ENSMUSG00000097814", "ENSMUSG00000061099", "ENSMUSG00000027849")) # ENSEMBL genes without the version is also supported
#' FeatureBoxPlot(da.list = da.list, feature.df = feature.df, feature.key = "SYMBOL")
FeatureBoxPlot <- function(da.list, feature.df, feature.key = NULL,
                           base = 10, fill.color.vec = c("blue", "red"), fill.alpha = 0.6,
                           plot.col = 2, scales = "free", legend.pos = "top") {
  # check required data and paras
  CheckDataParas(
    da.list = da.list, rd = c("daobj", "AllResults", "paras"),
    rp = c("group.key", "ref.group", "signif", "signif.threshold", "l2fc.threshold")
  )
  # prepare the input
  daobj <- da.list$daobj
  deres <- da.list$AllResults %>% as.data.frame()
  group.key <- da.list$paras$group.key
  ref.group <- da.list$paras$ref.group
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold
  # get count matrix and metadata
  if (!"sizeFactor" %in% colnames(SummarizedExperiment::colData(daobj))) {
    daobj <- DESeq2::estimateSizeFactors(daobj)
  }
  counts.matrix <- DESeq2::counts(daobj, normalized = TRUE)
  metadata <- as.data.frame(SummarizedExperiment::colData(daobj)) %>% tibble::rownames_to_column(var = "Sample")
  # get ref and treat condition
  groups <- unique(as.character(metadata[, group.key]))
  treat.group <- setdiff(groups, ref.group)
  # get log transformed matrix
  log.counts.matrix <- round(log(counts.matrix + 1, base = base), digits = 4)
  log.counts.matrix <- log.counts.matrix %>%
    as.data.frame() %>%
    tibble::rownames_to_column(var = "Gene") %>%
    as.data.frame()
  if (all(grepl("^ENS", log.counts.matrix$Gene))) {
    log.counts.matrix$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = log.counts.matrix$Gene)
  }
  # prepare feature dataframe
  if (!is.null(feature.key)) {
    if (!feature.key %in% colnames(deres)) {
      if (!feature.key %in% colnames(feature.df)) {
        warning("The feature.key: ", feature.key, " is not in the colnames of da.list$AllResults (", paste(colnames(deres), collapse = ", "), ") and feature.df (", paste(colnames(feature.df), collapse = ", "), "). Use the Gene column as feature.key!")
        feature.key <- "Label"
        feature.df[, feature.key] <- feature.df$Gene
      }
    } else {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = feature.key)
      if (all(grepl("^ENS", de.df$Gene))) {
        de.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df$Gene)
      }
      if (all(grepl("^ENS", feature.df$Gene))) {
        feature.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = feature.df$Gene)
      }
      feature.df <- merge(feature.df, de.df, by = "Gene")
    }
  } else {
    feature.key <- "Label"
    feature.df[, feature.key] <- feature.df$Gene
  }
  feature.df <- feature.df[, c("Gene", feature.key)] %>%
    dplyr::filter(.data[[feature.key]] != "NA") %>%
    dplyr::filter(!is.na(.data[[feature.key]])) %>%
    dplyr::distinct(.data[[feature.key]], .keep_all = TRUE)
  # remove ENS gene version information
  if (all(grepl("^ENS", feature.df$Gene))) {
    feature.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = feature.df$Gene)
  }
  # get plot matrix
  gene.matrix <- merge(log.counts.matrix, feature.df, by = "Gene") %>%
    tibble::column_to_rownames(var = "Gene") %>%
    reshape2::melt(id.vars = feature.key, variable.name = "Sample", value.name = "Expression")
  if (nrow(gene.matrix) == 0) {
    stop("No valid genes/peaks detected to plot, please check feature.df!")
  }
  # merge with metadata
  use.meta <- metadata[c("Sample", group.key)]
  colnames(use.meta) <- c("Sample", "Condition")
  plot.df <- merge(gene.matrix, use.meta, by = "Sample") %>%
    as.data.frame() %>%
    purrr::set_names(c("Sample", "Label", "Expression", "Condition"))
  plot.df$Label <- factor(plot.df$Label, levels = as.character(feature.df[, feature.key]))
  plot.df$Condition <- factor(plot.df$Condition, levels = c(ref.group, treat.group))
  # create basic plot
  p <- ggplot(plot.df, aes(x = Label, y = Expression, fill = Condition)) +
    geom_boxplot(alpha = fill.alpha) +
    theme_classic(base_size = 14) +
    theme(
      panel.background = element_rect(color = "black"), legend.position = legend.pos,
      axis.ticks.x = element_blank(),
      axis.text.x = element_blank()
    ) +
    scale_fill_manual(values = fill.color.vec) +
    labs(
      x = "Feature",
      y = paste0("Log", base, "(Normalized Counts)"), fill = ""
    ) +
    facet_wrap(~Label, scales = scales, ncol = plot.col)
  return(p)
}


#' Heatmap for Differential Analysis Results.
#'
#' @param da.list List contains daobj (required), all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required).
#' Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param label.df Dataframe contains genes/peaks (should be in the Gene column) to highlight (label). Default: NULL (without highlighting).
#' @param label.key Which column to use as label. Can be columns of \code{da.list$AllResults} or \code{feature.df}.
#' Default: NULL (use Gene column of \code{feature.df}).
#' @param group.color.vec Color for different sample group, the length should be the same as the length of the value of \code{da.list$paras$group.key}. Default: c("blue", "red").
#' @param exp.range.vec Z-score range to plot. Default: c(-2,2) (represent min and max).
#' @param exp.color.vec Color map used for heatmap. Default: c("green","black","red") (represent min, 0, max).
#' @param heatmap.height The height of whole heatmap. Default: 20cm.
#' @param heatmap.width The width of whole heatmap. Default: 20cm.
#' @param col.gap Gap between column slices. Default: 2mm.
#' @param legend.height The height of legend. Default: 5cm.
#' @param link.height The height of the segments. Default: 4mm.
#'
#' @return A \code{\link{Heatmap-class}}.
#' @importFrom SummarizedExperiment colData
#' @importFrom DESeq2 estimateSizeFactors counts
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr select mutate case_when mutate_at pull filter arrange desc vars
#' @importFrom tidyr drop_na
#' @importFrom purrr set_names
#' @importFrom ComplexHeatmap HeatmapAnnotation Heatmap rowAnnotation anno_mark
#' @importFrom circlize colorRamp2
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
#' label.df <- data.frame(Gene = c("ENSMUSG00000022439.9", "ENSMUSG00000097814.5", "ENSMUSG00000061099.12", "ENSMUSG00000027849.18"))
#' # label.df <- data.frame(Gene = c("ENSMUSG00000022439", "ENSMUSG00000097814", "ENSMUSG00000061099", "ENSMUSG00000027849")) # ENSEMBL genes without the version is also supported
#' DAHeatmap(da.list = da.list, label.df = label.df, label.key = "SYMBOL")
DAHeatmap <- function(da.list, label.df = NULL, label.key = NULL, group.color.vec = c("blue", "red"),
                      exp.range.vec = c(-2, 2), exp.color.vec = c("green", "black", "red"), heatmap.height = 20, heatmap.width = 20,
                      col.gap = 2, legend.height = 5, link.height = 4) {
  # check required data and paras
  CheckDataParas(
    da.list = da.list, rd = c("daobj", "AllResults", "paras"),
    rp = c("group.key", "ref.group", "signif", "signif.threshold", "l2fc.threshold")
  )
  # prepare the input
  daobj <- da.list$daobj
  deres <- da.list$AllResults %>% as.data.frame()
  group.key <- da.list$paras$group.key
  ref.group <- da.list$paras$ref.group
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold
  # get count matrix and metadata
  if (!"sizeFactor" %in% colnames(SummarizedExperiment::colData(daobj))) {
    daobj <- DESeq2::estimateSizeFactors(daobj)
  }
  counts.matrix <- DESeq2::counts(daobj, normalized = TRUE)
  counts.matrix <- counts.matrix %>%
    as.data.frame() %>%
    tibble::rownames_to_column(var = "Gene") %>%
    as.data.frame()
  # remove ENS gene version information
  if (all(grepl("^ENS", counts.matrix$Gene))) {
    counts.matrix$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = counts.matrix$Gene)
  }
  metadata <- as.data.frame(SummarizedExperiment::colData(daobj)) %>% tibble::rownames_to_column(var = "Sample")
  # get ref and treat condition
  groups <- unique(as.character(metadata[, group.key]))
  treat.group <- setdiff(groups, ref.group)
  ref.samples <- metadata[metadata[, group.key] == ref.group, ] %>% dplyr::pull(Sample)
  treat.samples <- metadata[metadata[, group.key] == treat.group, ] %>% dplyr::pull(Sample)
  # preapare DE dataframe
  if (!is.null(label.key)) {
    if (!label.key %in% colnames(deres)) {
      if (is.null(label.df)) {
        stop("The label.df is NULL and label.key: ", label.key, " is not in the colnames of da.list$AllResults (", paste(colnames(deres), collapse = ", "))
      } else if (!label.key %in% colnames(label.df)) {
        stop("The label.key: ", label.key, " is not in the colnames of da.list$AllResults (", paste(colnames(deres), collapse = ", "), ") and label.df (", paste(colnames(label.df), collapse = ", "), ")")
      }
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
    } else {
      de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = label.key)
    }
  } else {
    de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = NULL)
  }
  # remove ENS gene version information
  if (all(grepl("^ENS", de.df$Gene))) {
    de.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df$Gene)
  }
  deg.df <- de.df %>% dplyr::filter(regulation != "Not_regulated")
  # get plot genes
  if (is.null(label.df)) {
    selected.df <- deg.df
    if (is.null(label.key)) {
      label.key <- "Label"
      selected.df[, label.key] <- selected.df$Gene
      selected.df <- selected.df[c("Gene", "log2FoldChange", label.key)]
      mark.genes <- NULL
    }
  } else {
    # remove ENS gene version information
    if (all(grepl("^ENS", label.df$Gene))) {
      label.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = label.df$Gene)
    }
    plot.genes <- unique(c(deg.df$Gene, label.df$Gene))
    selected.df <- merge(de.df, label.df, by = "Gene", all = TRUE) %>%
      dplyr::filter(Gene %in% plot.genes)
    label.selected.df <- merge(de.df, label.df, by = "Gene", all.y = TRUE)
    valid.selected.df <- label.selected.df %>% tidyr::drop_na()
    if (nrow(valid.selected.df) == 0) {
      warning("No valid genes/peaks detected to label, please check label.df!")
    } else if (nrow(valid.selected.df) < nrow(label.df)) {
      message("Invalid genes/peaks (", paste(setdiff(label.df$Gene, valid.selected.df$Gene), collapse = ", "), ") detected to label, please check label.df!")
    }
    if (is.null(label.key)) {
      label.key <- "Label"
      selected.df <- selected.df[c("Gene", "log2FoldChange")]
      selected.df[, label.key] <- selected.df$Gene
      mark.genes <- label.df$Gene
    } else {
      if (label.key %in% colnames(selected.df)) {
        selected.df <- selected.df[c("Gene", "log2FoldChange", label.key)]
        selected.df[, label.key] <- ifelse(is.na(selected.df[, label.key]), selected.df[, "Gene"], selected.df[, label.key])
        mark.genes <- label.selected.df[, label.key]
      } else {
        label.key <- "Label"
        selected.df <- selected.df[c("Gene", "log2FoldChange")]
        selected.df[, label.key] <- selected.df$Gene
        mark.genes <- label.df$Gene
      }
    }
  }
  # get normalized counts and order
  selected.matrix <- merge(selected.df, counts.matrix, by = "Gene") %>%
    dplyr::arrange(dplyr::desc(abs(log2FoldChange))) %>%
    dplyr::filter(!is.na(.data[[label.key]])) %>%
    dplyr::distinct(.data[[label.key]], .keep_all = TRUE) %>%
    dplyr::arrange(dplyr::desc(log2FoldChange)) %>%
    dplyr::select(-c("Gene", "log2FoldChange")) %>%
    tibble::column_to_rownames(var = label.key)
  # log transform and scale
  log.selected.matrix <- t(round(log2(selected.matrix + 1), digits = 4))
  scale.selected.matrix <- scale(log.selected.matrix)
  # adjust sample order
  scale.selected.matrix <- scale.selected.matrix[c(ref.samples, treat.samples), ]
  # adjust value range
  if (is.null(exp.range.vec)) {
    exp.range.vec <- c(-2, 2)
  } else if (length(exp.range.vec) == 1) {
    exp.range.vec <- c(-exp.range.vec, exp.range.vec)
  }
  scale.selected.matrix[scale.selected.matrix < exp.range.vec[1]] <- exp.range.vec[1]
  scale.selected.matrix[scale.selected.matrix > exp.range.vec[2]] <- exp.range.vec[2]
  plot.matrix <- t(scale.selected.matrix)
  # prepare annotation
  split <- data.frame(Condition = rep(c(ref.group, treat.group), times = c(length(ref.samples), length(treat.samples))))
  split$Condition <- factor(split$Condition, levels = c(ref.group, treat.group))
  if (is.null(group.color.vec)) {
    group.color.vec <- c("blue", "red")
  } else if (length(group.color.vec) < 2) {
    stop("Length of group.color.vec is less than group number.")
  }
  names(group.color.vec) <- c(ref.group, treat.group)
  col.anno <- ComplexHeatmap::HeatmapAnnotation(df = split, show_legend = F, col = list(Condition = group.color.vec))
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
  if (is.null(mark.genes)) {
    ht <- ComplexHeatmap::Heatmap(plot.matrix,
      show_row_names = FALSE,
      show_column_dend = FALSE, show_row_dend = FALSE,
      name = "Z-score", col = exp.color.vec.map,
      row_order = rownames(plot.matrix), column_order = colnames(plot.matrix), row_names_side = "right",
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
    mark.pos <- match(mark.genes, rownames(plot.matrix))
    row.anno <- ComplexHeatmap::rowAnnotation(link = ComplexHeatmap::anno_mark(
      at = mark.pos,
      labels = mark.genes,
      link_height = unit(link.height, "mm")
    ))
    # create heatmap
    ht <- ComplexHeatmap::Heatmap(plot.matrix,
      show_row_names = FALSE,
      show_column_dend = FALSE, show_row_dend = FALSE,
      name = "Z-score", col = exp.color.vec.map,
      row_order = rownames(plot.matrix), column_order = colnames(plot.matrix), row_names_side = "right",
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

#' Stat Genomic Regions of Differential Peaks with Pie Plot.
#'
#' @param da.list List contains daobj, all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required).
#' Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#'
#' @return List contains ggplot2 objects.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr mutate case_when mutate_at vars filter
#' @importFrom tidyr drop_na separate
#' @importFrom rlang :=
#' @importFrom ggpie ggpie
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # # prepare annotation list
#' # mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
#' # # parse GEO
#' # GSE149836.meta <- ExtractGEOMeta(acce = "GSE149836", timeout = 3600)
#' # # process the metadata
#' # GSE149836.meta.used = GSE149836.meta[,c("geo_accession", "description")]
#' # GSE149836.meta.used$sample = gsub(pattern = "(.*?),.*", replacement = "\1", x = GSE149836.meta.used$description)
#' # # important !!! the rownames should match the colnames of count matrix (dds)
#' # rownames(GSE149836.meta.used) = gsub(pattern = ".*, (.*)", replacement = "\1", x = GSE149836.meta.used$description)
#' # GSE149836.meta.used$condition = c(rep("KO", 4), rep("WT", 2))
#' # # load the count matrix to DESeqDataSet
#' # GSE149836.dds <- ParseGEOPeak(
#' #   acce = "GSE149836", timeout = 3600,
#' #   data.type = "count", # specific the data type
#' #   load2dds = TRUE, # load the count matrix to DESeqDataSet
#' #   supp.idx = 2, # specify the index of used supplementary file
#' #   meta.data = GSE149836.meta.used, # provide the above metadata
#' #   group.key = "condition" # the group key
#' # )
#' # # annotate the peak count matrix
#' # GSE149836.dds.final =
#' #   PreparePeakMatrix(pm.obj = GSE149836.dds, org.anno.list = mmu.anno.list,
#' #                     up.dist = 2000, down.dist = 2000 # promoter region: TSS upstream/downstream 2000bp
#' #   )
#' # # differential analysis
#' # atac.da.list <-
#' #   ConductDA(GSE149836.dds.final,
#' #             group.key = "condition", # column in GSE149836.dds.final@colData contains sample group information
#' #             ref.group = "WT", # control group
#' #             min.count = 0, # skip filter peaks with counts
#' #             data.type = "ATAC", peak.anno.key = "All", # skip filter with peak annotated region.
#' #             org.anno.list = mmu.anno.list, # species specific annotations
#' #             gene.type = "ENTREZID", # gene ID type in rownames(GSE149836.dds.final): peak region, nearest gene, annotated region.
#' #             signif = "padj", signif.threshold = 0.05, # adjusted pvalue < 0.05
#' #             l2fc.threshold = 0 # |log2 foldchange| > 0
#' #   )
#' # # stat the differential peaks
#' # diff.peak.pie.list = DiffPeakPie(atac.da.list)
DiffPeakPie <- function(da.list) {
  # check required data and paras
  CheckDataParas(da.list = da.list, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"))
  # prepare the input
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold
  # extract differential analysis results
  da.list$paras$data.type <- "ATAC"
  da.list$paras$peak.anno.key <- "All"
  de.updated <- ExtractDA(
    da.list = da.list,
    signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold
  )
  de.res <- de.updated$da.df
  # change annotation information
  anno.key.named <- c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic")
  names(anno.key.named) <- c("P", "5U", "3U", "E", "I", "D", "DI")
  de.res$Annotation <- anno.key.named[de.res$Annotation]
  # filter not regulated
  de.degs <- de.res[de.res$regulation != "Not_regulated", ]
  de.degs$Annotation <- factor(de.degs$Annotation,
    levels = intersect(anno.key.named, unique(de.degs$Annotation))
  )
  de.up.degs <- de.degs[de.degs$regulation == "Up_regulated", ]
  de.down.degs <- de.degs[de.degs$regulation == "Down_regulated", ]
  # create plot
  ## total
  diff.peak.pie <-
    ggpie::ggpie(
      data = de.degs, group_key = "Annotation", count_type = "full",
      label_info = "ratio", label_type = "horizon", label_split = NULL,
      label_size = 4, label_pos = "in", label_threshold = 10
    )
  ## up-regulated
  up.peak.pie <-
    ggpie::ggpie(
      data = de.up.degs, group_key = "Annotation", count_type = "full",
      label_info = "ratio", label_type = "horizon", label_split = NULL,
      label_size = 4, label_pos = "in", label_threshold = 10
    )
  ## down-regulated
  down.peak.pie <-
    ggpie::ggpie(
      data = de.down.degs, group_key = "Annotation", count_type = "full",
      label_info = "ratio", label_type = "horizon", label_split = NULL,
      label_size = 4, label_pos = "in", label_threshold = 10
    )
  # all results
  pie.list <- list(diff.pie = diff.peak.pie, up.pie = up.peak.pie, down.pie = down.peak.pie)
  return(pie.list)
}
