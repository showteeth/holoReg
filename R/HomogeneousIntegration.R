#' Integrate Two Differential Expression Analysis Results of RNA-seq.
#'
#' @param rna1.list The first differential expression analysis results of RNA-seq. List contains daobj, all differential expression analysis results (required), significant differential expression analysis results,
#' up-regulated results, down-regulated results, and parameter list (required). Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param rna2.list The second differential expression analysis results of RNA-seq. List contains daobj, all differential expression analysis results (required), significant differential expression analysis results,
#' up-regulated results, down-regulated results, and parameter list (required). Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#'
#' @return Dataframe contains integration results, the 'Type' column contains "Down_Up", "Up_Up", "Down_Down", "Up_Down",
#' "RNA1_Up", "RNA1_Down", "RNA2_Up", "RNA2_Down", "Not_Not".
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr select mutate case_when mutate_at vars filter
#' @importFrom purrr set_names
#' @importFrom magrittr %>%
#' @importFrom tidyr drop_na
#' @export
#'
#' @examples
#' library(DEbPeak)
#' rna.diff.file <- system.file("extdata", "RA_RNA_diff.txt", package = "DEbPeak")
#' de1.res <- read.table(file = rna.diff.file, header = TRUE, sep = "\t")
#' rna1.list <- list(AllResults = de1.res, paras = list(signif = "padj", signif.threshold = 0.05, l2fc.threshold = 1))
#' # use same data as example
#' rna2.list <- rna1.list
#' # use same file as example
#' rna.inte <- RNAbRNA(rna1.list = rna1.list, rna2.list = rna2.list)
RNAbRNA <- function(rna1.list, rna2.list) {
  # check required data and paras
  CheckDataParas(da.list = rna1.list, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"), name = "rna1.list")
  # prepare the input
  de1.res <- rna1.list$AllResults %>% as.data.frame()
  de1.signif <- rna1.list$paras$signif
  de1.signif.threshold <- rna1.list$paras$signif.threshold
  de1.l2fc.threshold <- rna1.list$paras$l2fc.threshold
  message("Check required data and parameters in rna2.list!")
  # check required data and paras
  CheckDataParas(da.list = rna2.list, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"), name = "rna2.list")
  # prepare the input
  de2.res <- rna2.list$AllResults %>% as.data.frame()
  de2.signif <- rna2.list$paras$signif
  de2.signif.threshold <- rna2.list$paras$signif.threshold
  de2.l2fc.threshold <- rna2.list$paras$l2fc.threshold
  # prepare de1 dataframe
  de1.df <- PrepareDEPlot(
    deres = de1.res, signif = de1.signif, signif.threshold = de1.signif.threshold,
    l2fc.threshold = de1.l2fc.threshold, label.key = NULL
  )
  # extract de results
  de1.deg.df <- de1.df %>% dplyr::filter(regulation != "Not_regulated")
  # modify rownames
  colnames(de1.deg.df) <- gsub(pattern = "^", replacement = "RNA1_", x = colnames(de1.deg.df))
  # prepare de2 dataframe
  de2.df <- PrepareDEPlot(
    deres = de2.res, signif = de2.signif, signif.threshold = de2.signif.threshold,
    l2fc.threshold = de2.l2fc.threshold, label.key = NULL
  )
  # extract de results
  de2.deg.df <- de2.df %>% dplyr::filter(regulation != "Not_regulated")
  # modify rownames
  colnames(de2.deg.df) <- gsub(pattern = "^", replacement = "RNA2_", x = colnames(de2.deg.df))
  # merge
  de.de <- merge(de1.deg.df, de2.deg.df, by.x = "RNA1_Gene", by.y = "RNA2_Gene", all = TRUE)
  # anno the results
  de.de <- de.de %>% dplyr::mutate(Type = dplyr::case_when(
    RNA1_regulation == "Up_regulated" & RNA2_regulation == "Up_regulated" ~ "Up_Up",
    RNA1_regulation == "Up_regulated" & RNA2_regulation == "Down_regulated" ~ "Up_Down",
    RNA1_regulation == "Up_regulated" & is.na(RNA2_regulation) ~ "RNA1_Up",
    RNA1_regulation == "Down_regulated" & RNA2_regulation == "Up_regulated" ~ "Down_Up",
    RNA1_regulation == "Down_regulated" & RNA2_regulation == "Down_regulated" ~ "Down_Down",
    RNA1_regulation == "Down_regulated" & is.na(RNA2_regulation) ~ "RNA1_Down",
    is.na(RNA1_regulation) & RNA2_regulation == "Up_regulated" ~ "RNA2_Up",
    is.na(RNA1_regulation) & RNA2_regulation == "Down_regulated" ~ "RNA2_Down"
  ))
  de.de$Type <- factor(de.de$Type, levels = c(
    "Down_Up", "Up_Up", "Down_Down", "Up_Down",
    "RNA1_Up", "RNA1_Down", "RNA2_Up", "RNA2_Down"
  ))
  colnames(de.de) <- gsub(pattern = "^RNA1_Gene$", replacement = "Gene", colnames(de.de))
  return(de.de)
}

# check columns existence
CheckColumns <- function(df, columns) {
  if (!all(columns %in% colnames(df))) {
    miss.cols <- setdiff(columns, colnames(df))
    stop(paste0(paste(miss.cols, collapse = ", "), " does not exist, Please Check!"))
  }
}

#' Integrate Two Peak Annotation/Differential Analysis Results.
#'
#' @param peak1.res The first peak-related results contains all peak annotations (\code{peak.mode} is consensus, can be obtained through \code{PeakAnno$df}) or
#' differential analysis results (\code{peak.mode} is diff, can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}).
#' @param peak2.res The second peak-related results contains all peak annotations (\code{peak.mode} is consensus, can be obtained through \code{PeakAnno$df}) or
#' differential analysis results (\code{peak.mode} is diff, can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}).
#' @param peak.mode The source of peak-related results, chosen from consensus (peak annotation) and diff (differential analysis).
#' Default: consensus.
#' @param peak.anno.key Peak location used to filter peaks, chosen from "Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic","All".
#' Default: "Promoter".
#' @return Dataframe contains integration results. When \code{peak.mode} is 'diff', the 'Type' column contains "Down_Up", "Up_Up", "Down_Down", "Up_Down", "Peak1_Up", "Peak1_Down", "Peak2_Up", "Peak2_Down".
#' When \code{peak.mode} is 'consensus', the 'Type' column contains "Common", "Peak1", "Peak2".
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr select mutate case_when mutate_at vars filter
#' @importFrom purrr set_names
#' @importFrom magrittr %>%
#' @importFrom tidyr drop_na
#' @export
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotation
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' # ChIP-seq data
#' chip.file <- system.file("extdata", "debchip_peaks.bed", package = "DEbPeak")
#' chip.df <- GetConsensusPeak(peak.file = chip.file)
#' chip.anno <- PeakAnno(
#'   peak.df = chip.df, org.anno.list = mmu.anno.list,
#'   up.dist = 20000, down.dist = 20000
#' )
#' # ATAC-seq data
#' atac.file <- system.file("extdata", "debatac_peaks.bed", package = "DEbPeak")
#' atac.df <- GetConsensusPeak(peak.file = atac.file)
#' atac.anno <- PeakAnno(
#'   peak.df = atac.df, org.anno.list = mmu.anno.list,
#'   up.dist = 20000, down.dist = 20000
#' )
#' # integrate
#' chip.atac <- PeakbPeak(peak1.res = chip.anno$df, peak2.res = atac.anno$df, peak.mode = "consensus", peak.anno.key = "Promoter")
PeakbPeak <- function(peak1.res, peak2.res, peak.mode = c("consensus", "diff"),
                      peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All")) {
  # check parameters
  peak.mode <- match.arg(arg = peak.mode)
  peak.anno.key <- match.arg(arg = peak.anno.key)

  if (peak.mode == "consensus") {
    # check used columns
    used.columns <- c("anno", "seqnames", "start", "end", "geneId")
    CheckColumns(as.data.frame(peak1.res), used.columns)
    CheckColumns(as.data.frame(peak2.res), used.columns)
    # prepare peak1
    peak1.res.used <- peak1.res %>%
      dplyr::filter(anno == peak.anno.key) %>%
      dplyr::mutate(Region = paste(seqnames, paste(start, end, sep = "-"), sep = ":")) %>%
      dplyr::mutate(AnnoType = dplyr::case_when(
        anno == "Promoter" ~ "P",
        anno == "5' UTR" ~ "5U",
        anno == "3' UTR" ~ "3U",
        anno == "Exon" ~ "E",
        anno == "Intron" ~ "I",
        anno == "Downstream" ~ "D",
        anno == "Distal Intergenic" ~ "DI"
      )) %>%
      dplyr::mutate(Peak = paste(Region, geneId, AnnoType, sep = "|")) %>%
      dplyr::select(c("Peak", "geneId")) %>%
      purrr::set_names(c("Peak", "Gene"))
    colnames(peak1.res.used) <- gsub(pattern = "^", replacement = "P1_", x = colnames(peak1.res.used))
    # prepare peak2
    peak2.res.used <- peak2.res %>%
      dplyr::filter(anno == peak.anno.key) %>%
      dplyr::mutate(Region = paste(seqnames, paste(start, end, sep = "-"), sep = ":")) %>%
      dplyr::mutate(AnnoType = dplyr::case_when(
        anno == "Promoter" ~ "P",
        anno == "5' UTR" ~ "5U",
        anno == "3' UTR" ~ "3U",
        anno == "Exon" ~ "E",
        anno == "Intron" ~ "I",
        anno == "Downstream" ~ "D",
        anno == "Distal Intergenic" ~ "DI"
      )) %>%
      dplyr::mutate(Peak = paste(Region, geneId, AnnoType, sep = "|")) %>%
      dplyr::select(c("Peak", "geneId")) %>%
      purrr::set_names(c("Peak", "Gene"))
    colnames(peak2.res.used) <- gsub(pattern = "^", replacement = "P2_", x = colnames(peak2.res.used))
    # merge results
    peak.peak <- merge(peak1.res.used, peak2.res.used, by.x = "P1_Gene", by.y = "P2_Gene", all = TRUE)
    # anno the results
    peak.peak <- peak.peak %>% dplyr::mutate(Type = dplyr::case_when(
      !is.na(P1_Peak) & !is.na(P2_Peak) ~ "Common",
      !is.na(P1_Peak) & is.na(P2_Peak) ~ "Peak1",
      is.na(P1_Peak) & !is.na(P2_Peak) ~ "Peak2"
    ))
    peak.peak$Type <- factor(peak.peak$Type, levels = c("Common", "Peak1", "Peak2"))
    colnames(peak.peak) <- gsub(pattern = "^P1_Gene$", replacement = "Gene", colnames(peak.peak))
    colnames(peak.peak) <- gsub(pattern = "^P1_Peak$", replacement = "Peak1", colnames(peak.peak))
    colnames(peak.peak) <- gsub(pattern = "^P2_Peak$", replacement = "Peak2", colnames(peak.peak))
  } else if (peak.mode == "diff") {
    # check required data and paras
    CheckDataParas(da.list = peak1.res, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"), name = "peak1.res")
    # prepare the input
    peak1.all <- peak1.res$AllResults %>% as.data.frame()
    peak1.signif <- peak1.res$paras$signif
    peak1.signif.threshold <- peak1.res$paras$signif.threshold
    peak1.l2fc.threshold <- peak1.res$paras$l2fc.threshold
    # prepare peak1 dataframe
    peak1.df <- PrepareDEPlot(
      deres = peak1.all, signif = peak1.signif, signif.threshold = peak1.signif.threshold,
      l2fc.threshold = peak1.l2fc.threshold, label.key = NULL
    )
    colnames(peak1.df) <- gsub(pattern = "^Gene", replacement = "Peak", x = colnames(peak1.df))
    # check required data and paras
    CheckDataParas(da.list = peak2.res, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"), name = "peak2.res")
    # prepare the input
    peak2.all <- peak2.res$AllResults %>% as.data.frame()
    peak2.signif <- peak2.res$paras$signif
    peak2.signif.threshold <- peak2.res$paras$signif.threshold
    peak2.l2fc.threshold <- peak2.res$paras$l2fc.threshold
    # prepare peak2 dataframe
    peak2.df <- PrepareDEPlot(
      deres = peak2.all, signif = peak2.signif, signif.threshold = peak2.signif.threshold,
      l2fc.threshold = peak2.l2fc.threshold, label.key = NULL
    )
    colnames(peak2.df) <- gsub(pattern = "^Gene", replacement = "Peak", x = colnames(peak2.df))
    # filter with peak.anno.key
    if (peak.anno.key == "All") {
      # peak 1
      peak1.df <- peak1.df
      # peak 2
      peak2.df <- peak2.df
    } else {
      # extract peak annotated region
      peak1.df$PeakRegion <- gsub(pattern = ".*\\|.*\\|(.*)", replacement = "\\1", x = peak1.df$Peak)
      peak2.df$PeakRegion <- gsub(pattern = ".*\\|.*\\|(.*)", replacement = "\\1", x = peak2.df$Peak)
      anno.key.named <- c("P", "5U", "3U", "E", "I", "D", "DI")
      names(anno.key.named) <- c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic")
      peak1.df <- peak1.df[peak1.df$PeakRegion == anno.key.named[peak.anno.key], ]
      peak1.df$PeakRegion <- NULL
      peak2.df <- peak2.df[peak2.df$PeakRegion == anno.key.named[peak.anno.key], ]
      peak2.df$PeakRegion <- NULL
    }
    # extract de results
    peak1.deg.df <- peak1.df %>% dplyr::filter(regulation != "Not_regulated")
    # add gene info
    peak1.deg.df$Gene <- gsub(pattern = ".*\\|(.*)\\|.*", replacement = "\\1", x = peak1.deg.df$Peak)
    colnames(peak1.deg.df) <- gsub(pattern = "^", replacement = "Peak1_", x = colnames(peak1.deg.df))
    peak2.deg.df <- peak2.df %>% dplyr::filter(regulation != "Not_regulated")
    # add gene info
    peak2.deg.df$Gene <- gsub(pattern = ".*\\|(.*)\\|.*", replacement = "\\1", x = peak2.deg.df$Peak)
    colnames(peak2.deg.df) <- gsub(pattern = "^", replacement = "Peak2_", x = colnames(peak2.deg.df))
    # merge results
    peak.peak <- merge(peak1.deg.df, peak2.deg.df, by.x = "Peak1_Gene", by.y = "Peak2_Gene", all = TRUE)
    # anno the results
    peak.peak <- peak.peak %>% dplyr::mutate(Type = dplyr::case_when(
      Peak1_regulation == "Up_regulated" & Peak2_regulation == "Up_regulated" ~ "Up_Up",
      Peak1_regulation == "Up_regulated" & Peak2_regulation == "Down_regulated" ~ "Up_Down",
      Peak1_regulation == "Up_regulated" & is.na(Peak2_regulation) ~ "Peak1_Up",
      Peak1_regulation == "Down_regulated" & Peak2_regulation == "Up_regulated" ~ "Down_Up",
      Peak1_regulation == "Down_regulated" & Peak2_regulation == "Down_regulated" ~ "Down_Down",
      Peak1_regulation == "Down_regulated" & is.na(Peak2_regulation) ~ "Peak1_Down",
      is.na(Peak1_regulation) & Peak2_regulation == "Up_regulated" ~ "Peak2_Up",
      is.na(Peak1_regulation) & Peak2_regulation == "Down_regulated" ~ "Peak2_Down"
    ))
    peak.peak$Type <- factor(peak.peak$Type, levels = c(
      "Down_Up", "Up_Up", "Down_Down", "Up_Down",
      "Peak1_Up", "Peak1_Down", "Peak2_Up", "Peak2_Down"
    ))
    colnames(peak.peak) <- gsub(pattern = "^Peak1_Gene$", replacement = "Gene", colnames(peak.peak))
  }
  return(peak.peak)
}
