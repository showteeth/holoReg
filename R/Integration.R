#' Integrate Differential Expression Results with Peak Annotation/Differential Expression Results.
#'
#' @param rna.list Differential expression analysis results of RNA-seq. List contains daobj, all differential expression analysis results (required), significant differential expression analysis results,
#' up-regulated results, down-regulated results, and parameter list (required). Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param peak.res Peak-related results contains all peak annotations (\code{peak.mode} is consensus, can be obtained through \code{PeakAnno$df}) or
#' differential analysis results (\code{peak.mode} is diff, can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}).
#' @param peak.mode The source of peak-related results, chosen from consensus (peak annotation) and diff (differential analysis).
#' Default: consensus.
#' @param rna.merge.key Column name in \code{rna.list$AllResults} to perform integration. Before running, you'd better check the consistency between \code{rna.merge.key} and
#' \code{peak.merge.key}, make sure they are in same gene ID type. Default: NULL (use rownames of \code{rna.list$AllResults}).
#' @param peak.merge.key Column name in \code{peak.res} (\code{peak.mode} is consensus) or \code{peak.res$AllResults} (\code{peak.mode} is diff) to perform integration.
#' Before running, you'd better check the consistency between \code{rna.merge.key} and
#' \code{peak.merge.key}, make sure they are in same gene ID type. Not required when \code{enhancer} is TRUE.
#' Default: NULL (use geneId when \code{peak.mode} is consensus; use rownames of \code{peak.res$AllResults} when \code{peak.mode} is diff,
#' use gene ID in \code{org.anno.list$TxDb} when \code{enhancer} is TRUE).
#' @param peak.anno.key Peak location used to filter peaks, chosen from Promoter, 5' UTR, 3' UTR, Exon, Intron, Downstream, Distal Intergenic, All.
#' Not required when \code{enhancer} is TRUE. Default: Promoter.
#' @param enhancer Logical value. Whether the data is enhancer-related data. Default: FALSE.
#' @param org.anno.list List contains TxDb. Can be obtained through \code{PrepareOrgAnno}. Used when \code{enhancer} is TRUE. Default: NULL.
#' @param dis.threshold Distance threshold to identify nearby gene. Used when \code{enhancer} is TRUE. Default: 250000.
#' @param n.cores The number of cores to be used. Used when \code{enhancer} is TRUE. Default: 1.
#' @param peak.seqstyle The chromosome seqlevels style of \code{rownames(peak.res$AllResults)}. Used when \code{enhancer} is TRUE. Default: NULL (automatic identification).
#' @param txdb.seqstyle The chromosome seqlevels style of \code{org.anno.list$TxDb}. Used when \code{enhancer} is TRUE. Default: NULL (automatic identification).
#'
#' @return Dataframe contains integration results. The results will contain five categories: UPbPeak, DOWNbPeak, UP, DOWN, Peak when \code{peak.mode} is consensus
#' and Down_Up, Up_Up, Down_Down, Up_Down when \code{peak.mode} is diff or \code{enhancer} is TRUE. RNA in front.
#' @export
#' @importFrom magrittr %>%
#' @importFrom dplyr filter select distinct mutate case_when mutate_at vars arrange desc group_by summarise_all summarise
#' @importFrom purrr set_names
#' @importFrom rlang .data
#' @importFrom GenomicFeatures transcripts
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom tidyr drop_na separate separate_rows
#' @importFrom GenomeInfoDb seqlevels seqlevelsStyle keepSeqlevels
#' @importFrom GenomicRanges makeGRangesFromDataFrame resize
#' @importFrom IRanges distance
#' @importFrom BiocParallel register MulticoreParam bplapply
#'
#' @examples
#' library(DEbPeak)
#' ### consensus mode
#' # prepare annotations
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' # ChIP-seq
#' chip.file <- system.file("extdata", "debchip_peaks.bed", package = "DEbPeak")
#' chip.df <- GetConsensusPeak(peak.file = chip.file)
#' chip.anno <- PeakAnno(
#'   peak.df = chip.df, org.anno.list = mmu.anno.list,
#'   up.dist = 20000, down.dist = 20000
#' )
#' # RNA-seq data
#' count.file <- system.file("extdata", "debchip_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "debchip_meta.txt", package = "DEbPeak")
#' rna.dds <- Load2DDS(
#'   meta.file = meta.file, group.key = "condition", count.file = count.file
#' )
#' rna.list <-
#'   ConductDA(rna.dds,
#'     group.key = "condition", ref.group = "NF", min.count = 10,
#'     org.anno.list = mmu.anno.list, gene.type = "SYMBOL",
#'     signif = "padj", signif.threshold = 0.05, l2fc.threshold = 1
#'   )
#' consensus.df <- RNAbPeak(
#'   rna.list = rna.list, peak.res = chip.anno$df, peak.mode = "consensus", peak.anno.key = "Promoter",
#'   rna.merge.key = "ENTREZID", peak.merge.key = NULL
#' )
#' ### diff mode
#' # ATAC-seq data
#' peak.matrix.file <- system.file("extdata", "RA_ATAC_count.txt", package = "DEbPeak")
#' peak.meta.file <- system.file("extdata", "RA_ATAC_meta.txt", package = "DEbPeak")
#' peak.dds <- Load2DDS(
#'   meta.file = peak.meta.file, group.key = "condition", count.file = peak.matrix.file
#' )
#' peak.list <-
#'   ConductDA(peak.dds,
#'     group.key = "condition", ref.group = "WT", min.count = 0, data.type = "ATAC",
#'     org.anno.list = mmu.anno.list, gene.type = "SYMBOL", peak.anno.key = "All",
#'     signif = "padj", signif.threshold = 0.05, l2fc.threshold = 0
#'   )
#' # RNA-seq data
#' rna.diff.file <- system.file("extdata", "RA_RNA_diff.txt", package = "DEbPeak")
#' rna.diff <- read.table(file = rna.diff.file, header = TRUE, sep = "\t")
#' rna.list <- list(AllResults = rna.diff, paras = list(signif = "padj", signif.threshold = 0.05, l2fc.threshold = 0))
#' # integrate
#' diff.df <- RNAbPeak(
#'   rna.list = rna.list, peak.res = peak.list, peak.mode = "diff", peak.anno.key = "All",
#'   rna.merge.key = NULL, peak.merge.key = NULL
#' )
#' ### enhancer
#' # ChIP-seq data
#' enhancer.count.file <- system.file("extdata", "consensus_peak_matrix.txt", package = "DEbPeak")
#' enhancer.meta.file <- system.file("extdata", "peak_metadata.txt", package = "DEbPeak")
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
#' count.file <- system.file("extdata", "enhancer_RNA_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "enhancer_RNA_meta.txt", package = "DEbPeak")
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
RNAbPeak <- function(rna.list, peak.res, peak.mode = c("consensus", "diff"),
                     peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All"),
                     rna.merge.key = NULL, peak.merge.key = NULL, enhancer = FALSE,
                     org.anno.list = NULL, dis.threshold = 250000, n.cores = 1, peak.seqstyle = NULL, txdb.seqstyle = NULL) {
  # check parameters
  peak.mode <- match.arg(arg = peak.mode)
  peak.anno.key <- match.arg(arg = peak.anno.key)

  # check required data and paras
  CheckDataParas(da.list = rna.list, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"), name = "rna.list")
  # prepare the input
  deres <- rna.list$AllResults %>% as.data.frame()
  signif <- rna.list$paras$signif
  signif.threshold <- rna.list$paras$signif.threshold
  l2fc.threshold <- rna.list$paras$l2fc.threshold
  # process RNA results
  de.df <- PrepareDEPlot(
    deres = deres, signif = signif, signif.threshold = signif.threshold,
    l2fc.threshold = l2fc.threshold, label.key = rna.merge.key
  )
  # check merge key
  if (is.null(rna.merge.key)) {
    rna.merge.key <- "Gene"
  }
  # split rna.merge.key
  de.df <- de.df %>%
    tidyr::separate_rows(.data[[rna.merge.key]], sep = ",,") %>%
    dplyr::filter(.data[[rna.merge.key]] != "NA") %>%
    dplyr::filter(!is.na(.data[[rna.merge.key]])) %>%
    dplyr::arrange(desc(abs(log2FoldChange))) %>%
    dplyr::distinct(.data[[rna.merge.key]], .keep_all = TRUE) %>%
    as.data.frame()
  # remove ENS gene version information
  if (all(grepl("^ENS", de.df[, rna.merge.key]))) {
    de.df[, rna.merge.key] <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df[, rna.merge.key])
  }
  # get deg
  deg.df <- de.df %>% dplyr::filter(regulation != "Not_regulated")
  rna.degs <- deg.df[, rna.merge.key]
  if (peak.mode == "consensus") {
    # parepare peak results
    peak.res <- as.data.frame(peak.res)
    peak.alt.columns <- c("ENSEMBL", "SYMBOL", "GENENAME", "ENTREZID")
    peak.alt.valid <- intersect(colnames(peak.res), peak.alt.columns)
    if (length(peak.alt.valid) == 0) {
      sele.cols <- c("geneId", "Peak", "annotation", "anno")
    } else {
      sele.cols <- c("geneId", "Peak", "annotation", "anno", peak.alt.valid)
    }
    if (is.null(peak.merge.key)) {
      peak.merge.key <- "geneId"
    }
    # check peak.merge.key
    if (!peak.merge.key %in% colnames(peak.res)) {
      stop("The peak.merge.key: ", peak.merge.key, " you provided is not valid, valid values: ", paste(colnames(peak.res), collapse = ", "))
    }
    sele.cols <- unique(c(sele.cols, peak.merge.key))
    used.cols <- setdiff(sele.cols, "Peak")
    CheckColumns(peak.res, c(used.cols, "seqnames", "start", "end"))
    peak.df <- peak.res %>%
      dplyr::filter(anno == peak.anno.key) %>%
      dplyr::mutate(Peak = paste(seqnames, paste(start, end, sep = "-"), sep = ":")) %>%
      dplyr::select(sele.cols)
    # split peak.merge.key
    peak.df <- peak.df %>%
      tidyr::separate_rows(.data[[peak.merge.key]], sep = ",,") %>%
      dplyr::filter(.data[[peak.merge.key]] != "NA") %>%
      dplyr::filter(!is.na(.data[[peak.merge.key]])) %>%
      dplyr::distinct(.data[[peak.merge.key]], .data[["annotation"]], .data[["Peak"]], .keep_all = TRUE) %>%
      as.data.frame()
    peak.genes <- peak.df[, peak.merge.key]
    valid.genes <- intersect(rna.degs, peak.genes)
    if (length(valid.genes) == 0) {
      r.len <- ifelse(length(rna.degs) > 5, 5, length(rna.degs))
      p.len <- ifelse(length(peak.genes) > 5, 5, length(peak.genes))
      stop(
        "There is no overlap between RNA-seq differentially expressed genes (", paste(rna.degs[1:r.len], collapse = ", "), ") and peak-related genes (",
        paste(peak.genes[1:p.len], collapse = ", "),
        "). Please set the proper rna.merge.key and peak.merge.key or check the data!"
      )
    }
    all.gene.used <- union(rna.degs, peak.genes)
    de.df.used <- de.df[de.df[, rna.merge.key] %in% all.gene.used, ]
    # merge DE and Peak results
    de.peak <- merge(peak.df, de.df.used, by.x = peak.merge.key, by.y = rna.merge.key, all = TRUE)
    # five categories: UPbPeak, DOWNbPeak, UP, DOWN, Peak
    de.peak <- de.peak %>%
      dplyr::mutate(Type = dplyr::case_when(
        is.na(annotation) & regulation == "Up_regulated" ~ "UP",
        is.na(annotation) & regulation == "Down_regulated" ~ "DOWN",
        !is.na(annotation) & (regulation == "Not_regulated" | is.na(regulation)) ~ "Peak",
        !is.na(annotation) & regulation == "Up_regulated" ~ "UPbPeak",
        !is.na(annotation) & regulation == "Down_regulated" ~ "DOWNbPeak"
      ))
  } else if (peak.mode == "diff") {
    # check required data and paras
    CheckDataParas(da.list = peak.res, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"), name = "peak.res")
    # prepare the input
    peak.all <- peak.res$AllResults %>% as.data.frame()
    peak.signif <- peak.res$paras$signif
    peak.signif.threshold <- peak.res$paras$signif.threshold
    peak.l2fc.threshold <- peak.res$paras$l2fc.threshold
    if (enhancer) {
      peak.deg.df <- ProcessEnhancer(
        peak.list = peak.res, org.anno.list = org.anno.list,
        gene.key = NULL, dis.threshold = dis.threshold, n.cores = n.cores,
        peak.seqstyle = peak.seqstyle, txdb.seqstyle = txdb.seqstyle
      )
      peak.deg.df <- peak.deg.df %>% tibble::rownames_to_column(var = "Peak")
      # seperate Near_gene and distance
      peak.deg.df <- suppressWarnings(peak.deg.df %>%
        tidyr::separate_rows(Near_Gene, sep = ",,") %>%
        tidyr::separate(col = Near_Gene, into = c("Near_Gene", "Near_Distance"), sep = "\\|") %>%
        as.data.frame())
      # select used columns
      peak.deg.df <- peak.deg.df[c("Peak", "log2FoldChange", "abundance", "signif", "regulation", "Near_Gene", "Near_Distance")]
      colnames(peak.deg.df) <- gsub(pattern = "^", replacement = "Peak_", x = colnames(peak.deg.df))
      peak.merge.key <- "Near_Gene"
    } else {
      # prepare diff peak results
      peak.de.df <- PrepareDEPlot(
        deres = peak.all, signif = peak.signif, signif.threshold = peak.signif.threshold,
        l2fc.threshold = peak.l2fc.threshold, label.key = peak.merge.key
      )
      if (is.null(peak.merge.key)) {
        peak.merge.key <- "Gene"
      }
      # split peak.merge.key
      peak.de.df <- peak.de.df %>%
        tidyr::separate_rows(.data[[peak.merge.key]], sep = ",,") %>%
        dplyr::filter(.data[[peak.merge.key]] != "NA") %>%
        dplyr::filter(!is.na(.data[[peak.merge.key]])) %>%
        dplyr::arrange(desc(abs(log2FoldChange))) %>%
        dplyr::mutate(PeakAnno = gsub(pattern = "(.*)\\|.*\\|(.*)", replacement = "\\1|\\2", x = Gene)) %>%
        dplyr::distinct(.data[[peak.merge.key]], .data[["PeakAnno"]], .keep_all = TRUE) %>%
        dplyr::select(-PeakAnno) %>%
        as.data.frame()
      # remove ENS gene version information
      if (all(grepl("^ENS", peak.de.df[, peak.merge.key]))) {
        peak.de.df[, peak.merge.key] <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = peak.de.df[, peak.merge.key])
      }
      # filter with peak.anno.key
      if (peak.anno.key == "All") {
        peak.de.df <- peak.de.df
      } else {
        peak.de.df$PeakRegion <- gsub(pattern = ".*\\|.*\\|(.*)", replacement = "\\1", x = peak.de.df$Gene)
        anno.key.named <- c("P", "5U", "3U", "E", "I", "D", "DI")
        names(anno.key.named) <- c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic")
        peak.de.df <- peak.de.df[peak.de.df$PeakRegion == anno.key.named[peak.anno.key], ]
        peak.de.df$PeakRegion <- NULL
      }
      colnames(peak.de.df) <- gsub(pattern = "^Gene", replacement = "Peak", x = colnames(peak.de.df))
      peak.de.df$Gene <- gsub(pattern = ".*\\|(.*)\\|.*", replacement = "\\1", x = peak.de.df$Peak)
      # extract de results
      peak.deg.df <- peak.de.df %>% dplyr::filter(regulation != "Not_regulated")
      colnames(peak.deg.df) <- gsub(pattern = "^", replacement = "Peak_", x = colnames(peak.deg.df))
    }
    # change RNA-seq columns
    colnames(deg.df) <- gsub(pattern = "^", replacement = "RNA_", x = colnames(deg.df))
    # merge results
    de.peak <- merge(peak.deg.df, deg.df, by.x = paste0("Peak_", peak.merge.key), by.y = paste0("RNA_", rna.merge.key), all = TRUE)
    # # simplify enhancer with no degs out
    # if (enhancer) {
    # # with RNA regulation information
    # de.peak.rna <- de.peak %>% dplyr::filter(!is.na(RNA_regulation))
    # # without RNA regulation information
    # de.peak.norna <- de.peak %>% dplyr::filter(is.na(RNA_regulation))
    # # store levels
    # de.peak.norna.reg.levels <- levels(de.peak.norna$Peak_regulation)
    # # convert to string
    # de.peak.norna$Peak_regulation <- as.character(de.peak.norna$Peak_regulation)
    # # store colnames
    # de.peak.norna.cols <- colnames(de.peak.norna)
    # # merge rows with same peak
    # de.peak.norna <- de.peak.norna %>%
    #   dplyr::group_by(Peak_Peak) %>%
    #   dplyr::summarise_all(~ toString(unique(.))) %>%
    #   as.data.frame()
    # # convert NA
    # de.peak.norna[de.peak.norna == "NA"] <- NA
    # # restore cols
    # de.peak.norna <- de.peak.norna[de.peak.norna.cols]
    # # restore levels
    # de.peak.norna$Peak_regulation <- factor(de.peak.norna$Peak_regulation, levels = de.peak.norna.reg.levels)
    # # final out
    # de.peak <- rbind(de.peak.rna, de.peak.norna) %>% as.data.frame()
    # # change column type
    # de.peak$Peak_log2FoldChange <- suppressWarnings(as.numeric(de.peak$Peak_log2FoldChange))
    # de.peak$Peak_abundance <- suppressWarnings(as.numeric(de.peak$Peak_abundance))
    # de.peak$Peak_signif <- suppressWarnings(as.numeric(de.peak$Peak_signif))
    # de.peak$Peak_Near_Distance <- suppressWarnings(as.numeric(de.peak$Peak_Near_Distance))
    # de.peak$RNA_log2FoldChange <- suppressWarnings(as.numeric(de.peak$RNA_log2FoldChange))
    # de.peak$RNA_abundance <- suppressWarnings(as.numeric(de.peak$RNA_abundance))
    # de.peak$RNA_signif <- suppressWarnings(as.numeric(de.peak$RNA_signif))
    # }
    # anno the results
    de.peak <- de.peak %>% dplyr::mutate(Type = dplyr::case_when(
      RNA_regulation == "Up_regulated" & Peak_regulation == "Up_regulated" ~ "Up_Up",
      RNA_regulation == "Up_regulated" & Peak_regulation == "Down_regulated" ~ "Up_Down",
      RNA_regulation == "Up_regulated" & is.na(Peak_regulation) ~ "RNAUp",
      RNA_regulation == "Down_regulated" & Peak_regulation == "Up_regulated" ~ "Down_Up",
      RNA_regulation == "Down_regulated" & Peak_regulation == "Down_regulated" ~ "Down_Down",
      RNA_regulation == "Down_regulated" & is.na(Peak_regulation) ~ "RNADown",
      is.na(RNA_regulation) & Peak_regulation == "Up_regulated" ~ "PeakUp",
      is.na(RNA_regulation) & Peak_regulation == "Down_regulated" ~ "PeakDown"
    ))
    de.peak$Type <- factor(de.peak$Type, levels = c(
      "Down_Up", "Up_Up", "Down_Down", "Up_Down",
      "RNAUp", "RNADown", "PeakUp", "PeakDown"
    ))
    colnames(de.peak) <- gsub(pattern = paste0("^Peak_", peak.merge.key, "$"), replacement = peak.merge.key, x = colnames(de.peak))
  }
  # arrange distance
  if (enhancer) {
    de.peak <- de.peak %>%
      dplyr::group_by(Near_Gene) %>%
      dplyr::arrange(Peak_Near_Distance)
  }
  return(de.peak)
}

#' Get Genes Near Differential Peaks.
#'
#' @param peak.list List contains daobj, all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required). Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param org.anno.list List contains TxDb. Can be obtained through \code{PrepareOrgAnno}.
#' @param gene.key Column name in \code{peak.list$AllResults} to keep. Default: NULL.
#' @param dis.threshold Distance threshold to identify nearby gene. Default: 250000.
#' @param n.cores The number of cores to be used. Default: 1.
#' @param peak.seqstyle The chromosome seqlevels style of \code{rownames(peak.list$AllResults)}. Default: NULL (automatic identification).
#' @param txdb.seqstyle The chromosome seqlevels style of \code{org.anno.list$TxDb}. Default: NULL (automatic identification).
#'
#' @return Dataframe contains differential peaks and their near genes.
#' @export
#' @importFrom GenomicFeatures transcripts
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr select mutate case_when mutate_at vars filter group_by summarise
#' @importFrom purrr set_names
#' @importFrom tidyr drop_na separate separate_rows
#' @importFrom GenomeInfoDb seqlevels seqlevelsStyle keepSeqlevels
#' @importFrom GenomicRanges makeGRangesFromDataFrame resize
#' @importFrom IRanges distance
#' @importFrom BiocParallel register MulticoreParam bplapply
#' @importFrom rlang .data
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotation
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' # count.file <- system.file("extdata", "consensus_peak_matrix.txt", package = "DEbPeak")
#' count.file <- "F:/dev/DEbPeak/inst/extdata/consensus_peak_matrix.txt"
#' # meta.file <- system.file("extdata", "peak_metadata.txt", package = "DEbPeak")
#' meta.file <- "F:/dev/DEbPeak/inst/extdata/peak_metadata.txt"
#' enhancer.dds <- Load2DDS(
#'   meta.file = meta.file, group.key = "Condition", count.file = count.file,
#'   count.folder = NULL, return.dds = TRUE
#' )
#' # quality control on count matrix
#' CountQC(daobj = enhancer.dds, group.key = "Condition", type = "cpm")
#' CountQC(daobj = enhancer.dds, group.key = "Condition", type = "saturation")
#' # quality control on sample
#' SampleQC(daobj = enhancer.dds, transform.method = "rlog", group.key = "Condition")
#' # PCA, outlier detection, and batch correction
#' pca.list <- QCPCA(
#'   daobj = enhancer.dds, var.feature.num = NULL, remove.sample = NULL, transform.method = "rlog",
#'   outlier.detection = TRUE, rpca.method = "PcaGrid", group.key = "Condition"
#' )
#' # differential analysis
#' peak.list <-
#'   ConductDA(pca.list$daobj,
#'     group.key = "Condition", ref.group = "SHAM", min.count = 0,
#'     data.type = "ATAC", peak.anno.key = "All",
#'     org.anno.list = mmu.anno.list, gene.type = "SYMBOL",
#'     signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0
#'   )
#' enhancer.res <- ProcessEnhancer(peak.list = peak.list, org.anno.list = mmu.anno.list, dis.threshold = 1000000)
ProcessEnhancer <- function(peak.list, org.anno.list, gene.key = NULL, dis.threshold = 250000, n.cores = 1, peak.seqstyle = NULL, txdb.seqstyle = NULL) {
  # check required data and paras
  CheckDataParas(da.list = peak.list, rd = c("AllResults", "paras"), rp = c("signif", "signif.threshold", "l2fc.threshold"), name = "peak.list")
  # prepare the input
  peak.res <- peak.list$AllResults %>% as.data.frame()
  signif <- peak.list$paras$signif
  signif.threshold <- peak.list$paras$signif.threshold
  l2fc.threshold <- peak.list$paras$l2fc.threshold
  # get diff enhancer
  peak.de.df <- PrepareDEPlot(
    deres = peak.res, signif = signif, signif.threshold = signif.threshold,
    l2fc.threshold = l2fc.threshold, label.key = gene.key
  )
  # get diff enhancer
  diff.res <- peak.de.df %>%
    dplyr::filter(regulation != "Not_regulated") %>%
    dplyr::mutate(Range = gsub(pattern = "([^\\|]*)\\|.*", replacement = "\\1", x = Gene))
  diff.res.range.df <- Peak2NearbyGene(
    range.vec = diff.res$Range, org.anno.list = org.anno.list, dis.threshold = dis.threshold,
    n.cores = n.cores, peak.seqstyle = peak.seqstyle, txdb.seqstyle = txdb.seqstyle
  )
  # get final results
  diff.res.gene <- merge(diff.res, diff.res.range.df, by = "Range", all.x = TRUE) %>%
    as.data.frame() %>%
    dplyr::select(-Range) %>%
    tibble::column_to_rownames(var = "Gene")
  return(diff.res.gene)
}

# range.vec with no |
Peak2NearbyGene <- function(range.vec, org.anno.list, dis.threshold = 250000, n.cores = 1, peak.seqstyle = NULL, txdb.seqstyle = NULL) {
  # prepare and txdb
  org.anno.names <- names(org.anno.list)
  if (!"TxDb" %in% org.anno.names) {
    stop("The required TxDb is not in org.anno.list. You can use PrepareOrgAnno to generate org.anno.list!")
  }
  txdb.obj <- org.anno.list$TxDb
  # extract range
  range.df <- data.frame(Range = range.vec) %>%
    dplyr::mutate(SRange = Range) %>%
    tidyr::separate(col = SRange, into = c("chr", "region"), sep = ":") %>%
    tidyr::separate(col = region, into = c("start", "end"), sep = "-")
  # process sequence level: change seq levels
  peak.seqs <- unique(as.character(range.df$chr))
  peak.seqstyle <- ifelse(is.null(peak.seqstyle), GenomeInfoDb::seqlevelsStyle(peak.seqs)[1], peak.seqstyle)
  txdb.seqstyle <- ifelse(is.null(txdb.seqstyle), GenomeInfoDb::seqlevelsStyle(txdb.obj)[1], txdb.seqstyle)
  if (peak.seqstyle != txdb.seqstyle) {
    message("The sequence style is different between TxDb and peak.list$AllResults! Change TxDb sequence style.")
    GenomeInfoDb::seqlevelsStyle(txdb.obj) <- peak.seqstyle
  }
  # filter peak and txdb
  txdb.seqs <- GenomeInfoDb::seqlevels(txdb.obj)
  common.seqs <- intersect(peak.seqs, txdb.seqs)
  peak.uniq.seqs <- setdiff(peak.seqs, common.seqs)
  if (length(peak.uniq.seqs) > 0) {
    message("Remove peaks in peak.list$AllResults with chr(s): ", paste(peak.uniq.seqs, collapse = ", "))
    range.df <- range.df[range.df$chr %in% common.seqs, ]
  }
  txdb.uniq.seqs <- setdiff(txdb.seqs, common.seqs)
  if (length(txdb.uniq.seqs) > 0) {
    # to avoid Unable to find an inherited method for function 'NSBS' for signature '"SortedByQueryHits"'
    txdb.obj <- GenomeInfoDb::keepSeqlevels(x = txdb.obj, value = common.seqs)
  }
  # get gene region
  # gene.gr <- GenomicFeatures::genes(txdb.obj)
  # gene.df <- as.data.frame(gene.gr)
  # use TSS, for multiple TSSs, the dist is the smallest distance
  tss.df <- GenomicRanges::resize(GenomicFeatures::transcripts(txdb.obj, columns = c("tx_id", "tx_name", "gene_id"), filter = NULL, use.names = FALSE), width = 1, fix = "start") %>%
    as.data.frame()
  tss.df$gene_id <- sapply(tss.df$gene_id, function(x) {
    paste(x, collapse = ",,")
  })
  tss.df <- tss.df %>%
    tidyr::separate_rows(.data[["gene_id"]], sep = ",,") %>%
    as.data.frame()
  # remove transcripts without genes
  tss.df.used <- tss.df[tss.df$gene_id != "", ]
  # remove same tss
  tss.df.final <- tss.df.used %>%
    dplyr::distinct(gene_id, seqnames, start, end, strand)
  gene.gr <- GenomicRanges::makeGRangesFromDataFrame(tss.df.final, keep.extra.columns = TRUE)
  # get near genes
  if (is.null(n.cores) || n.cores == 1) {
    range.df.list <- lapply(1:nrow(range.df), function(x) {
      Region2Gene(x.df = range.df[x, ], gene.gr = gene.gr, dis.threshold = dis.threshold)
    })
  } else {
    # register
    bpparam <- BiocParallel::MulticoreParam(workers = n.cores)
    BiocParallel::register(bpparam, default = TRUE)
    range.df.sl <- split(range.df, range.df$Range)
    range.df.list <- BiocParallel::bplapply(range.df.sl, BPPARAM = bpparam, FUN = function(x) {
      Region2Gene(x.df = x, gene.gr = gene.gr, dis.threshold = dis.threshold)
    })
  }
  range.df.final <- do.call(rbind, range.df.list)
  range.df.final <- range.df.final %>%
    dplyr::mutate(Range = paste(chr, paste(start, end, sep = "-"), sep = ":")) %>%
    dplyr::select(-c(chr, start, end))
  return(range.df.final)
}

# get nearby genes of a peak; distance to TSS, for mutiple TSSs of a gene, use the smallest
Region2Gene <- function(x.df, gene.gr, dis.threshold) {
  # convert df to granges
  x.gr <- GenomicRanges::makeGRangesFromDataFrame(x.df, starts.in.df.are.0based = TRUE)
  # distance
  dis <- IRanges::distance(x.gr, gene.gr)
  valid.dis <- which(dis < dis.threshold)
  # convert gene granges to df
  gene.df <- as.data.frame(gene.gr)
  if (length(valid.dis) > 0) {
    x.dis <- gene.df[valid.dis, ]
    x.dis$dist <- dis[valid.dis]
    # use the smallest distance
    x.dis <- x.dis %>%
      dplyr::group_by(gene_id) %>%
      dplyr::summarise(dist = min(dist))
    x.dis$gene_id <- paste(x.dis$gene_id, x.dis$dist, sep = "|")
    x.df$Near_Gene <- paste0(x.dis$gene_id, collapse = ",,")
  } else {
    x.df$Near_Gene <- ""
  }
  return(x.df)
}

#' Gene-Peak Correlations based on Count Matrix.
#'
#' @param rna.list Differential expression analysis results of RNA-seq. List contains daobj (required), all differential expression analysis results, significant differential expression analysis results,
#' up-regulated results, down-regulated results, and parameter list. Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param peak.list Differential binding/accessibility analysis results of ChIP-seq/ATAC-seq. List contains daobj (required), all differential analysis results, significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list. Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param org.anno.list List contains TxDb and BSgenome. Can be obtained through \code{PrepareOrgAnno}.
#' The chromosome information of \code{org.anno.list$BSgenome} should match \code{peak.list$daobj}.
#' @param cor.method The method used to calculate correlation, chosen from pearson and spearman. Default: pearson.
#' @param cor.threshold The correlation threshold used to filter the results. Default: 0.2.
#' @param dis.threshold Distance threshold to identify nearby gene. Default: 250000.
#' @param n.cores The number of cores to be used. Used to extract nearby genes. Default: 1.
#' @param peak.seqstyle The chromosome seqlevels style of \code{rownames(peak.list$daobj)}. Used to extract nearby genes. Default: NULL (automatic identification).
#' @param txdb.seqstyle The chromosome seqlevels style of \code{org.anno.list$TxDb}. Used to extract nearby genes. Default: NULL (automatic identification).
#' @param bg.method The method used to generate background peaks for p-value calculation (permutation test).
#' Chosen from random, chromVAR (taking GC content and counts into consideration, \code{chromVAR::getBackgroundPeaks}), and none (do not calculate p-value).
#' Default: random.
#' @param bg.num The number of background peaks used for permutation test. Used when \code{bg.method} is random/chromVAR. Default: 5000.
#' @param padj.method The method used to adjust p value，Chosen from holm, hochberg, hommel, bonferroni, BH, BY, fdr, none.
#' Default: BH.
#'
#' @return List contains used normalized count matrix and gene-peak correlations.
#' @importFrom magrittr %>%
#' @importFrom SummarizedExperiment colData
#' @importFrom DESeq2 estimateSizeFactors counts
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr mutate distinct select group_by summarise filter
#' @importFrom tidyr separate separate_rows
#' @importFrom GenomeInfoDb seqlevelsStyle seqlevels keepSeqlevels
#' @importFrom GenomicRanges resize makeGRangesFromDataFrame
#' @importFrom GenomicFeatures transcripts
#' @importFrom BiocParallel register MulticoreParam bplapply
#' @importFrom IRanges distance
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @importFrom chromVAR addGCBias getBackgroundPeaks
#' @importFrom stats cor p.adjust
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # # without p-value
#' # rna.atac.cor =
#' #   GenePeakCor(rna.list = list(daobj = rna.sum.dds), peak.list = list(daobj = atac.sum.dds),
#' #               org.anno.list = rice.list, cor.method = "pearson", dis.threshold = 250000,
#' #               bg.method = "none", n.cores = 4)
#' # # randomly select background peaks
#' # rna.atac.cor.random =
#' #   GenePeakCor(rna.list = list(daobj = rna.sum.dds), peak.list = list(daobj = atac.sum.dds),
#' #               org.anno.list = rice.list, cor.method = "pearson", dis.threshold = 250000,
#' #               bg.method = "random", bg.num = 1000, n.cores = 4)
#' # # select background peaks via chromVAR
#' # rna.atac.cor.chromvar =
#' #   GenePeakCor(rna.list = list(daobj = rna.sum.dds), peak.list = list(daobj = atac.sum.dds),
#' #               org.anno.list = rice.list, cor.method = "pearson", dis.threshold = 250000,
#' #               bg.method = "chromVAR", bg.num = 500, n.cores = 4)
GenePeakCor <- function(rna.list, peak.list, org.anno.list, cor.method = c("pearson", "spearman"), cor.threshold = 0.2,
                        dis.threshold = 250000, n.cores = 1, peak.seqstyle = NULL, txdb.seqstyle = NULL,
                        bg.method = c("random", "chromVAR", "none"), bg.num = 5000,
                        padj.method = c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY", "fdr", "none")) {
  # check parameters
  cor.method <- match.arg(arg = cor.method)
  bg.method <- match.arg(arg = bg.method)
  padj.method <- match.arg(arg = padj.method)

  # check required data
  if (!("daobj" %in% names(rna.list))) {
    stop("Require daobj in rna.list. You should run ConductDA first!")
  }
  if (!("daobj" %in% names(peak.list))) {
    stop("Require daobj in peak.list. You should run ConductDA first!")
  }

  # prepare annotations
  org.anno.names <- names(org.anno.list)
  common.anno.names <- intersect(org.anno.names, c("BSgenome", "TxDb"))
  if (length(common.anno.names) != 2) {
    lack.names <- setdiff(c("BSgenome", "TxDb"), org.anno.names)
    stop("Require BSgenome and TxDb in org.anno.list, lack: ", paste(lack.names, collapse = ", "), ". You can use PrepareOrgAnno to generate org.anno.list!")
  }

  # extract count matrix
  rna.mat <- ExtractCount(daobj = rna.list$daobj) %>% tibble::column_to_rownames(var = "Gene")
  peak.mat <- ExtractCount(daobj = peak.list$daobj) %>% tibble::column_to_rownames(var = "Gene")
  # valid sample
  valid.samples <- intersect(colnames(rna.mat), colnames(peak.mat))
  peak.uniq.sample <- setdiff(colnames(peak.mat), colnames(rna.mat))
  rna.uniq.sample <- setdiff(colnames(rna.mat), colnames(peak.mat))
  if (length(valid.samples) < 2) {
    stop("There is no/one overlap between colnames(rna.list$daobj) and colnames(peak.list$daobj), please check or set peak.mode to diff.")
  } else if (length(valid.samples) < 30) {
    warning(
      "There are only ", length(valid.samples), " overlap samples between colnames(rna.list$daobj) and colnames(peak.list$daobj), which is smaller than 30, ",
      "it's better to choose strong correlation (r >= 0.50)!"
    )
  }
  if (length(peak.uniq.sample) > 0) {
    message("Remove sample(s) in peak.list only: ", paste(peak.uniq.sample, collapse = ", "))
  }
  if (length(rna.uniq.sample) > 0) {
    message("Remove sample(s) in rna.list only: ", paste(rna.uniq.sample, collapse = ", "))
  }
  rna.mat.used <- rna.mat[, valid.samples]
  peak.mat.used <- peak.mat[, valid.samples]
  # peak information
  peak.range.full <- rownames(peak.mat.used)
  # get peak nearby genes
  peak.range <- gsub(pattern = "([^\\|]*)\\|.*", replacement = "\\1", x = peak.range.full)
  names(peak.range.full) <- peak.range
  peak.range.df <- Peak2NearbyGene(
    range.vec = peak.range, org.anno.list = org.anno.list, dis.threshold = dis.threshold,
    n.cores = n.cores, peak.seqstyle = peak.seqstyle, txdb.seqstyle = txdb.seqstyle
  )
  # seperate
  peak.range.df.full <- suppressWarnings(peak.range.df %>%
    tidyr::separate_rows(Near_Gene, sep = ",,") %>%
    tidyr::separate(col = Near_Gene, into = c("Near_Gene", "Near_Distance"), sep = "\\|") %>%
    as.data.frame()) %>%
    dplyr::filter(Near_Gene != "")
  # get valid genes
  nearby.genes <- peak.range.df.full$Near_Gene %>% unique()
  valid.genes <- intersect(nearby.genes, rownames(rna.mat.used))
  rna.mat.used <- rna.mat.used[valid.genes, ]
  valid.peak <- unique(peak.range.df.full$Range)
  peak.mat.used$Range <- gsub(pattern = "([^\\|]*)\\|.*", replacement = "\\1", x = rownames(peak.mat.used))
  peak.mat.used <- peak.mat.used[peak.mat.used$Range %in% valid.peak, ]
  rownames(peak.mat.used) <- NULL
  peak.mat.used <- peak.mat.used %>% tibble::column_to_rownames(var = "Range")

  # prepare bg peaks
  if (bg.method == "random") {
    message("Generate background peaks via random selection!")
    set.seed(123)
    bg.peaks <- sample(names(peak.range.full), bg.num)
  } else if (bg.method == "chromVAR") {
    message("Generate background peaks via chromVAR!")
    mat4var <- peak.mat[, valid.samples]
    peak4var <- gsub(pattern = "([^\\|]*)\\|.*", replacement = "\\1", x = rownames(mat4var)) %>% as.data.frame()
    colnames(peak4var) <- "Peak"
    peak4var <- peak4var %>%
      dplyr::mutate(name = Peak) %>%
      tidyr::separate(col = Peak, into = c("seqnames", "region"), sep = ":") %>%
      tidyr::separate(col = region, into = c("start", "end"), sep = "-") %>%
      as.data.frame()
    peak4var.gr <- GenomicRanges::makeGRangesFromDataFrame(
      df = peak4var, keep.extra.columns = TRUE, ignore.strand = TRUE,
      seqnames.field = "seqnames", start.field = "start", end.field = "end",
      starts.in.df.are.0based = TRUE
    )
    # prepare count matrix
    rownames(mat4var) <- NULL
    mat4var <- as.matrix(mat4var)
    # create object
    var.obj <- SummarizedExperiment::SummarizedExperiment(
      assays = list(counts = mat4var),
      rowRanges = peak4var.gr
    )
    # check chromosome
    bsgenome.obj <- org.anno.list$BSgenome
    if (class(bsgenome.obj) == "BSgenome") {
      bsgenome.chrs <- rownames(as.data.frame(bsgenome.obj@seqinfo)) %>% unique()
    } else if (class(bsgenome.obj) == "DNAStringSet") {
      bsgenome.chrs <- names(bsgenome.obj) %>% unique()
    }
    peak.chrs <- unique(peak4var$seqnames)
    valid.chrs <- intersect(peak.chrs, bsgenome.chrs)
    peak.uniq.chrs <- setdiff(peak.chrs, valid.chrs)
    if (length(valid.chrs) == 0) {
      stop(
        "The chromosomes between org.anno.list$BSgenome and rownames of peak.list$daobj (chr:start-end|geneId|annoType) differ.",
        " Chromosomes in org.anno.list$BSgenome: ", paste(bsgenome.chrs, collapse = ", "),
        ". Chromosomes in rownames of peak.list$daobj: ", paste(peak.chrs, collapse = ", "), ". Please use the valid org.anno.list$BSgenome or set bg.method = 'random'!"
      )
    }
    # run chromVAR
    set.seed(1234)
    var.obj <- chromVAR::addGCBias(var.obj, genome = bsgenome.obj)
    bg.peaks <- chromVAR::getBackgroundPeaks(var.obj, niterations = bg.num)
    rownames(bg.peaks) <- var.obj@rowRanges$name
  }
  # calculate cor
  g.cor.list <- lapply(valid.genes, function(x) {
    g.dist.df <- peak.range.df.full[peak.range.df.full$Near_Gene == x, ]
    g.df <- rna.mat.used[x, , drop = FALSE]
    p.df <- peak.mat.used[g.dist.df$Range, , drop = FALSE]
    g.mat <- as.matrix(g.df) %>% t()
    p.mat <- as.matrix(p.df) %>% t()
    cor.mat <- stats::cor(x = g.mat, y = p.mat, method = cor.method)
    # extract cor
    g.p.pair <- cbind(g.dist.df$Near_Gene, g.dist.df$Range)
    g.dist.df$Correlation <- cor.mat[g.p.pair]
    # permutation test
    if (bg.method == "random") {
      # remove peaks around the gene
      valid.bg.peaks <- bg.peaks[!(bg.peaks %in% g.dist.df$Range)]
      bg.mat <- peak.mat[peak.range.full[valid.bg.peaks], valid.samples, drop = FALSE] %>%
        as.matrix() %>%
        t()
      bg.cor <- stats::cor(x = g.mat, y = bg.mat, method = cor.method)
      # calculate pvalue (two-tailed)
      g.dist.df$CorrelationPvalue <- sapply(g.dist.df$Correlation, function(x) {
        mean(abs(bg.cor) >= abs(x))
      })
      # calculate pvalue (two-tailed, add 1 to avoid 0)
      g.dist.df$CorrelationPvalue1 <- sapply(g.dist.df$Correlation, function(x) {
        (sum(abs(bg.cor) >= abs(x)) + 1) / (length(bg.cor) + 1)
      })
    } else if (bg.method == "chromVAR") {
      p.list <- lapply(1:nrow(g.dist.df), function(x) {
        x.df <- g.dist.df[x, ]
        x.range <- x.df$Range
        x.bg <- rownames(bg.peaks)[bg.peaks[x.range, ]]
        valid.x.bg <- x.bg[!(x.bg %in% g.dist.df$Range)]
        x.bg.mat <- peak.mat[peak.range.full[valid.x.bg], valid.samples, drop = FALSE] %>%
          as.matrix() %>%
          t()
        x.bg.cor <- stats::cor(x = g.mat, y = x.bg.mat, method = cor.method)
        # calculate pvalue (two-tailed)
        x.cor <- x.df$Correlation
        x.df$CorrelationPvalue <- mean(abs(x.bg.cor) >= abs(x.cor))
        # calculate pvalue (two-tailed, add 1 to avoid 0)
        x.df$CorrelationPvalue1 <- (sum(abs(x.bg.cor) >= abs(x.cor)) + 1) / (length(x.bg.cor) + 1)
        return(x.df)
      })
      g.dist.df <- do.call(rbind, p.list)
    }
    return(g.dist.df)
  })
  g.cor.df <- do.call(rbind, g.cor.list)
  # adjust p value
  if (bg.method %in% c("random", "chromVAR")) {
    # adjust p value
    g.cor.df$CorrelationPvalueAdj <- stats::p.adjust(g.cor.df$CorrelationPvalue, method = padj.method)
    # adjust p value (add 1 to avoid 0)
    g.cor.df$CorrelationPvalue1Adj <- stats::p.adjust(g.cor.df$CorrelationPvalue1, method = padj.method)
  }
  # filter the results
  g.cor.df <- g.cor.df[abs(g.cor.df$Correlation) > cor.threshold, ]
  # get type
  g.cor.df$Type <- ifelse(g.cor.df$Correlation > 0, "Positive", "Negative")
  g.cor.df$Peak_Peak <- peak.range.full[g.cor.df$Range]
  # remove NA
  g.cor.df <- g.cor.df[!is.na(g.cor.df$Correlation), ]
  rownames(g.cor.df) <- NULL
  res.list <- list(mat = list(rna = rna.mat.used, peak = peak.mat.used), cor = g.cor.df)
  return(res.list)
}

# extract count matrix from daobj
ExtractCount <- function(daobj, normalized = TRUE) {
  if (normalized) {
    if (!"sizeFactor" %in% colnames(SummarizedExperiment::colData(daobj))) {
      daobj <- DESeq2::estimateSizeFactors(daobj)
    }
    counts.matrix <- DESeq2::counts(daobj, normalized = TRUE)
  } else {
    counts.matrix <- DESeq2::counts(daobj, normalized = FALSE)
  }
  counts.matrix <- counts.matrix %>%
    as.data.frame() %>%
    tibble::rownames_to_column(var = "Gene") %>%
    as.data.frame()
  # remove ENS gene version information
  if (all(grepl("^ENS", counts.matrix$Gene))) {
    counts.matrix$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = counts.matrix$Gene)
  }
  return(counts.matrix)
}

#' Integrate Differential Expression Results and Peak Annotation Results of ChIP-seq and ATAC-seq.
#'
#' @param rna.list Differential expression analysis results of RNA-seq. List contains daobj, all differential expression analysis results (required), significant differential expression analysis results,
#' up-regulated results, down-regulated results, and parameter list (required). Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param chip.peak.res Dataframe contains peak annotation results of ChIP-seq data.
#' @param atac.peak.res Dataframe contains peak annotation results of ATAC-seq data.
#' @param rna.merge.key Column name in \code{rna.list$AllResults} to perform integration. Before running, you'd better check the consistency between \code{rna.merge.key}, \code{chip.merge.key}, and
#' \code{atac.merge.key}, make sure they are in same gene ID type. Default: NULL (use rownames of \code{rna.list$AllResults}).
#' @param chip.merge.key Column name in \code{chip.peak.res} to perform integration. Before running, you'd better check the consistency between \code{rna.merge.key}, \code{chip.merge.key},
#' \code{atac.merge.key}, make sure they are in same gene ID type. Default: NULL (use geneId).
#' @param atac.merge.key Column name in \code{atac.peak.res} to perform integration. Before running, you'd better check the consistency between \code{rna.merge.key}, \code{chip.merge.key},
#' \code{atac.merge.key}, make sure they are in same gene ID type. Default: NULL (use geneId).
#' @param peak.anno.key Peak location used to filter peaks, chosen from Promoter, 5' UTR, 3' UTR, Exon, Intron, Downstream, Distal Intergenic, All. Default: Promoter.
#'
#' @return Dataframe contains integrated results. The results will contain eleven categories: UP, DOWN, ChIP, ATAC, UPbChIP, DOWNbChIP
#' UPbATAC, DOWNbATAC, ChIPbATAC, UPbPeak, DOWNbPeak.
#' @export
#' @importFrom magrittr %>%
#' @importFrom dplyr filter select distinct mutate case_when mutate_at vars arrange desc group_by summarise_all summarise
#' @importFrom purrr set_names
#' @importFrom rlang .data
#' @importFrom GenomicFeatures transcripts
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom tidyr drop_na separate separate_rows
#' @importFrom GenomeInfoDb seqlevels seqlevelsStyle keepSeqlevels
#' @importFrom GenomicRanges makeGRangesFromDataFrame resize
#' @importFrom IRanges distance
#' @importFrom BiocParallel register MulticoreParam bplapply
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotations
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' # ChIP-seq
#' chip.file <- system.file("extdata", "debchip_peaks.bed", package = "DEbPeak")
#' chip.df <- GetConsensusPeak(peak.file = chip.file)
#' chip.anno <- PeakAnno(
#'   peak.df = chip.df, org.anno.list = mmu.anno.list,
#'   up.dist = 20000, down.dist = 20000
#' )
#' # gene id conversion
#' chip.anno.df <- IDConversion(df = chip.anno$df, gene.type = "ENTREZID", gene.key = "geneId", org.anno.list = mmu.anno.list, sort.key = NULL)
#' # RNA-seq data
#' count.file <- system.file("extdata", "debchip_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "debchip_meta.txt", package = "DEbPeak")
#' rna.dds <- Load2DDS(
#'   meta.file = meta.file, group.key = "condition", count.file = count.file
#' )
#' rna.list <-
#'   ConductDA(rna.dds,
#'     group.key = "condition", ref.group = "NF", min.count = 10,
#'     org.anno.list = mmu.anno.list, gene.type = "SYMBOL",
#'     signif = "padj", signif.threshold = 0.05, l2fc.threshold = 1
#'   )
#' # ATAC-seq data
#' atac.peak.file <- system.file("extdata", "debatac_peaks.bed", package = "DEbPeak")
#' atac.peak.df <- GetConsensusPeak(peak.file = atac.peak.file)
#' atac.peak.anno <- PeakAnno(
#'   peak.df = atac.peak.df, org.anno.list = mmu.anno.list,
#'   up.dist = 20000, down.dist = 20000
#' )
#' # gene id conversion
#' atac.peak.anno.df <- IDConversion(df = atac.peak.anno$df, gene.type = "ENTREZID", gene.key = "geneId", org.anno.list = mmu.anno.list, sort.key = NULL)
#' # integrate RNA-seq, ChIP-seq, and ATAC-seq
#' rna.chip.atac <- RNAbCA(
#'   rna.list = rna.list, chip.peak.res = chip.anno.df, atac.peak.res = atac.peak.anno.df,
#'   peak.anno.key = "Promoter", rna.merge.key = NULL,
#'   chip.merge.key = "SYMBOL", atac.merge.key = "SYMBOL"
#' )
RNAbCA <- function(rna.list, chip.peak.res, atac.peak.res,
                   rna.merge.key = NULL, chip.merge.key = NULL, atac.merge.key = NULL,
                   peak.anno.key = c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic", "All")) {
  # check parameters
  peak.anno.key <- match.arg(arg = peak.anno.key)

  # Integrate RNA-seq and ChIP-seq results
  debchip.res <- RNAbPeak(
    rna.list = rna.list, peak.res = chip.peak.res, peak.mode = "consensus",
    peak.anno.key = peak.anno.key, rna.merge.key = rna.merge.key, peak.merge.key = chip.merge.key
  )
  if (is.null(chip.merge.key)) {
    merge.gene.key <- "geneId"
  } else {
    merge.gene.key <- chip.merge.key
  }
  debchip.genes <- unique(debchip.res[, merge.gene.key])
  # parepare ATAC-seq results
  peak.res <- as.data.frame(atac.peak.res)
  peak.alt.columns <- c("ENSEMBL", "SYMBOL", "GENENAME", "ENTREZID")
  peak.alt.valid <- intersect(colnames(peak.res), peak.alt.columns)
  if (length(peak.alt.valid) == 0) {
    sele.cols <- c("geneId", "Peak", "annotation", "anno")
  } else {
    sele.cols <- c("geneId", "Peak", "annotation", "anno", peak.alt.valid)
  }
  if (is.null(atac.merge.key)) {
    atac.merge.key <- "geneId"
  }
  # check atac.merge.key
  if (!atac.merge.key %in% colnames(peak.res)) {
    stop("The atac.merge.key: ", atac.merge.key, " you provided is not valid, valid values: ", paste(colnames(peak.res), collapse = ", "))
  }
  sele.cols <- unique(c(sele.cols, atac.merge.key))
  used.cols <- setdiff(sele.cols, "Peak")
  CheckColumns(peak.res, c(used.cols, "seqnames", "start", "end"))
  peak.df <- peak.res %>%
    dplyr::filter(anno == peak.anno.key) %>%
    dplyr::mutate(Peak = paste(seqnames, paste(start, end, sep = "-"), sep = ":")) %>%
    dplyr::select(sele.cols)
  # split atac.merge.key
  peak.df <- peak.df %>%
    tidyr::separate_rows(.data[[atac.merge.key]], sep = ",,") %>%
    dplyr::filter(.data[[atac.merge.key]] != "NA") %>%
    dplyr::filter(!is.na(.data[[atac.merge.key]])) %>%
    dplyr::distinct(.data[[atac.merge.key]], .data[["annotation"]], .data[["Peak"]], .keep_all = TRUE) %>%
    as.data.frame()
  peak.genes <- peak.df[, atac.merge.key]
  # check the merge key
  valid.genes <- intersect(debchip.genes, peak.genes)
  if (length(valid.genes) == 0) {
    d.len <- ifelse(length(debchip.genes) > 5, 5, length(debchip.genes))
    p.len <- ifelse(length(peak.genes) > 5, 5, length(peak.genes))
    stop(
      "There is no overlap between genes of RNA-seq and ChIP-seq integration results (", paste(debchip.genes[1:d.len], collapse = ", "), ") and ATAC-seq peak-related genes (",
      paste(peak.genes[1:p.len], collapse = ", "),
      "). Please set the proper rna.merge.key, chip.merge.key, and atac.merge.key or check the data!"
    )
  }
  # Integrate with ATAC-seq
  # change debchip results name
  debchip.res[debchip.res$Type == "UPbPeak", "Type"] <- "UPbChIP"
  debchip.res[debchip.res$Type == "DOWNbPeak", "Type"] <- "DOWNbChIP"
  debchip.res[debchip.res$Type == "Peak", "Type"] <- "ChIP"
  colnames(debchip.res) <- gsub(pattern = "Type", replacement = "Type1", x = colnames(debchip.res))
  de.peak <- merge(debchip.res, peak.df, by.x = merge.gene.key, by.y = atac.merge.key, all = TRUE, suffixes = c("_ChIP", "_ATAC"))
  # eleven categories: UP, DOWN, ChIP, ATAC, UPbChIP, DOWNbChIP, UPbATAC, DOWNbATAC, ChIPbATAC, UPbPeak, DOWNbPeak
  de.peak <- de.peak %>%
    dplyr::mutate(Type = dplyr::case_when(
      is.na(annotation_ATAC) & Type1 == "UP" ~ "UP",
      is.na(annotation_ATAC) & Type1 == "DOWN" ~ "DOWN",
      is.na(annotation_ATAC) & Type1 == "ChIP" ~ "ChIP",
      is.na(annotation_ATAC) & Type1 == "UPbChIP" ~ "UPbChIP",
      is.na(annotation_ATAC) & Type1 == "DOWNbChIP" ~ "DOWNbChIP",
      !is.na(annotation_ATAC) & is.na(Type1) ~ "ATAC",
      !is.na(annotation_ATAC) & Type1 == "UP" ~ "UPbATAC",
      !is.na(annotation_ATAC) & Type1 == "DOWN" ~ "DOWNbATAC",
      !is.na(annotation_ATAC) & Type1 == "ChIP" ~ "ChIPbATAC",
      !is.na(annotation_ATAC) & Type1 == "UPbChIP" ~ "UPbPeak",
      !is.na(annotation_ATAC) & Type1 == "DOWNbChIP" ~ "DOWNbPeak"
    ))
  return(de.peak)
}

# prepare files for BETA
PrepareBETA <- function(rna.list, peak.res, gene.key = NULL, rna.status = c("activation", "knockdown"), use.peak.cols = 3, gtf.file = NULL) {
  # check peak
  ## peak column number
  peak.df <- peak.res %>% as.data.frame()
  peak.cols <- ifelse(ncol(peak.df) < use.peak.cols, ncol(peak.df), use.peak.cols)
  valid.col.types <- c("character", "integer", "integer", "character", "numeric")
  if (peak.cols < 3) {
    stop("The peak.res has less than 3 columns or use.peak.cols is smaller than 3, please check!")
  } else if (peak.cols >= 5) {
    message("Use the first 5 columns of peak.res!")
    peak.df <- peak.df[, 1:5]
    colnames(peak.df) <- c("chrom", "chromStart", "chromEnd", "name", "score")
    if (class(peak.df$chrom) == "factor") {
      peak.df$chrom <- as.character(peak.df$chrom)
    }
    if (class(peak.df$chromStart) == "numeric") {
      peak.df$chromStart <- as.integer(peak.df$chromStart)
    }
    if (class(peak.df$chromEnd) == "numeric") {
      peak.df$chromEnd <- as.integer(peak.df$chromEnd)
    }
    if (class(peak.df$score) == "integer") {
      peak.df$score <- as.numeric(peak.df$score)
    }
    # check data type
    peak.col.types <- sapply(peak.df, class)
    if (!all(peak.col.types == valid.col.types)) {
      stop("The data types of first 5 columns should be: ", paste(valid.col.types, collapse = ", "), ". Current data types: ", paste(peak.col.types, collapse = ", "))
    }
    ## replace inf with max value + 1
    peak.df[peak.df$score == "Inf", "score"] <- max(peak.df$score[is.finite(peak.df$score)]) + 1
  } else {
    message("Use the first 3 columns of peak.res!")
    peak.df <- peak.df[, 1:3]
    colnames(peak.df) <- c("chrom", "chromStart", "chromEnd")
    if (class(peak.df$chrom) == "factor") {
      peak.df$chrom <- as.character(peak.df$chrom)
    }
    if (class(peak.df$chromStart) == "numeric") {
      peak.df$chromStart <- as.integer(peak.df$chromStart)
    }
    if (class(peak.df$chromEnd) == "numeric") {
      peak.df$chromEnd <- as.integer(peak.df$chromEnd)
    }
    # check data type
    peak.col.types <- sapply(peak.df, class)
    if (!all(peak.col.types == valid.col.types[1:3])) {
      stop("The data types of first 3 columns should be: ", paste(valid.col.types[1:3], collapse = ", "), ". Current data types: ", paste(peak.col.types, collapse = ", "))
    }
  }
  ## chr info: process in gtf.file
  ## peak number
  peak.number <- nrow(peak.df)
  if (peak.number > 10000) {
    warning("Total number of peaks in peak.res: ", peak.number, " is bigger than 10000. Change the parameter --pn to use all peaks.")
  }
  # check RNA-seq
  ## check required data and paras
  CheckDataParas(da.list = rna.list, rd = c("AllResults", "paras"), rp = c("signif"), name = "rna.list")
  ## prepare the input
  deres <- rna.list$AllResults %>% as.data.frame()
  signif <- rna.list$paras$signif
  ## extract used columns
  if (!signif %in% colnames(deres)) {
    stop("The signif: ", signif, " is not in the colnames of rna.list$AllResults, please check!")
  }
  de.df <- deres %>% tibble::rownames_to_column(var = "Gene")
  if (is.null(gene.key)) {
    de.df <- de.df[, c("Gene", "log2FoldChange", signif)]
  } else if (gene.key %in% colnames(de.df)) {
    de.df <- de.df[, c(gene.key, "log2FoldChange", signif)]
  } else {
    stop("The gene.key: ", gene.key, " is not in the colnames of rna.list$AllResults, please check!")
  }
  colnames(de.df) <- c("Gene", "log2FC", "signif")
  de.df <- de.df %>%
    tidyr::separate_rows(Gene, sep = ",,") %>%
    dplyr::filter(Gene != "NA") %>%
    dplyr::filter(!is.na(Gene)) %>%
    dplyr::filter(log2FC != "NA") %>%
    dplyr::filter(!is.na(log2FC)) %>%
    dplyr::filter(signif != "NA") %>%
    dplyr::filter(!is.na(signif)) %>%
    dplyr::arrange(desc(abs(log2FC))) %>%
    dplyr::distinct(Gene, .keep_all = TRUE) %>%
    as.data.frame()
  ## check status
  if (rna.status == "knockdown") {
    message("This is differential expression analysis results from TF knockdown/knockout/inhibition vs control, now flip the sign of log2FC values.")
    de.df$log2FC <- -1 * de.df$log2FC
  }
  # check genome
  valid.chrs <- c(
    "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10",
    "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20",
    "chr21", "chr22", "chrX", "chrY"
  )
  if (!is.null(gtf.file)) {
    message("Process GTF file.")
    gff.gr <- rtracklayer::import(gtf.file, format = "gtf")
    gff.df <- as.data.frame(gff.gr)
    transcripts.df <- subset(gff.df, type == "mRNA" | type == "transcript")
    if (nrow(transcripts.df) == 0) {
      stop("There is no transcripts detected, please check the gtf.file!")
    }
    transcripts.used.df <- transcripts.df[, c("transcript_id", "seqnames", "strand", "start", "end", "gene_id")]
    # rename the chr names
    g.chrs <- transcripts.used.df$seqnames %>%
      unique() %>%
      stringr::str_sort(numeric = TRUE)
    common.chrs <- intersect(valid.chrs, g.chrs)
    if (length(common.chrs) == 0 || (length(common.chrs) != length(g.chrs))) {
      message("Not all chrs are valid, all chrs in gtf.file: ", paste0(g.chrs, collapse = ", "), "; valid chrs (supported by BETA): ", paste0(valid.chrs, collapse = ", "))
      message("Rename the chrs in gtf.file, from ", paste0(g.chrs, collapse = ", "), " to ", paste0(valid.chrs[1:length(g.chrs)], collapse = ", "))
      new.chrs <- valid.chrs[1:length(g.chrs)]
      names(new.chrs) <- g.chrs
      transcripts.used.df$chrom <- new.chrs[transcripts.used.df$seqnames]
      transcripts.used.df$seqnames <- NULL
      transcripts.used.df <- transcripts.used.df[, c("transcript_id", "chrom", "strand", "start", "end", "gene_id")]
      colnames(transcripts.used.df) <- c("#name", "chrom", "strand", "txStart", "txEnd", "name2")
      # rename peak.df
      peak.df$chr <- new.chrs[peak.df$chrom]
      peak.df$chrom <- NULL
      peak.df <- peak.df[, c("chr", setdiff(colnames(peak.df), "chr"))]
      colnames(peak.df) <- gsub(pattern = "chr", replacement = "chrom", x = colnames(peak.df))
    }
  } else {
    transcripts.used.df <- data.frame()
  }
  # check peak chr
  peak.chrs <- peak.df$chrom %>%
    unique() %>%
    stringr::str_sort(numeric = TRUE)
  peak.valid.chr <- intersect(valid.chrs, peak.chrs)
  if (length(peak.valid.chr) == 0 || (length(peak.valid.chr) != length(peak.chrs))) {
    stop(
      "Not all chrs in peak.res are valid, all chrs in peak.res: ", paste0(peak.chrs, collapse = ", "),
      "; valid chrs (supported by BETA): ", paste0(valid.chrs, collapse = ", "), ". You can provide gtf.file for custom genome!"
    )
  }
  return(list(peak = peak.df, de = de.df, genome = transcripts.used.df))
}

#' Integrate RNA-seq and ChIP-seq with BETA2.
#'
#' @param rna.list Differential expression analysis results of RNA-seq. List contains daobj, all differential expression analysis results (required), significant differential expression analysis results,
#' up-regulated results, down-regulated results, and parameter list (required). Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param peak.res Dataframe contains peaks. When \code{use.peak.cols} is 3, the first three columns should be "chrom", "chromStart", "chromEnd".
#' When \code{use.peak.cols} is 5, the first five columns should be chrom", "chromStart", "chromEnd", "name", "score".
#' Can be obtained through \code{GetConsensusPeak} (\code{use.peak.cols} is 3 or 5), \code{PeakAnno$df} (\code{use.peak.cols} is 3).
#' @param gene.key Column name in \code{rna.list$AllResults} to use.
#' For hg38/hg19/hg18/mm10/mm9, if rownames of \code{rna.list$AllResults} are not transcript names (e.g. ENSEMBL and ENTREZID), should set \code{gene.key} to column representing "SYMBOL" and add \code{--gname2} in \code{beta.paras}.
#' For other species, if rownames of \code{rna.list$AllResults} are not transcript names, should set \code{gene.key} to column matching gene ID type of gene_id in \code{--gtf.file} and
#' add \code{--gname2} in \code{beta.paras}. Default: NULL (use row names).
#' @param rna.status The type of RNA-seq, TF activation/overexpression/stimulation (activation) vs control or TF knockdown/knockout/inhibition (knockdown).
#' For knockdown, the sign of log2FC values is flipped. Default: activation.
#' @param use.peak.cols The number of \code{peak.res} columns to use. Default: 3 (first three columns).
#' @param beta.path BART2 path. Default: NULL (conduct automatic detection).
#' @param genome Genome used, chosen from hg38, hg19, hg18, mm10, mm9, custom.
#' For hg38/hg19/hg18/mm10/mm9, valid chromosomes are: chr1-22, chrX, chrY. For other species, please use custom and provide \code{gtf.file}. Default: hg38.
#' @param gtf.file The GTF file used to extract transcripts, should contain mRNA or transcript in the third column. Required when \code{genome} is custom. Default: NULL.
#' @param out.folder Folder to save results. Default: NULL (current wording directory).
#' @param beta.paras Parameters for BETA2 basic. Default: "--da 500".
#'
#' @return List contains up-regulated direct target genes, up-targets associate peaks, down-regulated direct target genes, down-targets associate peaks.
#' @importFrom data.table fread
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom rtracklayer import
#' @importFrom stringr str_sort
#' @importFrom tidyr separate_rows
#' @importFrom dplyr filter arrange distinct desc
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # # custom genome
#' # beta.res =
#' #   RunBETA(rna.list = da.list, peak.res = peak.df, rna.status = "knockdown",
#' #           beta.path = "~/anaconda3/bin/beta", beta.paras = "--gname2 -d 3000 --cutoff 0.05 --da 500",
#' #           genome = "custom", gtf.file = "/path/to/gtf", out.folder = "./BETA")
#' # # hg38/hg19/hg18/mm10/mm9
#' # beta.res =
#' #   RunBETA(rna.list = da.list, peak.res = peak.df, rna.status = "knockdown",
#' #           beta.path = "~/anaconda3/bin/beta", beta.paras = "--gname2 -d 3000 --cutoff 0.05 --da 500",
#' #           genome = "hg38", out.folder = "./BETA")
RunBETA <- function(rna.list, peak.res, gene.key = NULL, rna.status = c("activation", "knockdown"), use.peak.cols = 3,
                    beta.path = NULL, genome = c("hg38", "hg19", "hg18", "mm10", "mm9", "custom"), gtf.file = NULL, out.folder = NULL,
                    beta.paras = "--da 500") {
  # check parameters
  rna.status <- match.arg(arg = rna.status)
  genome <- match.arg(arg = genome)
  # check genome
  if (genome == "custom" && is.null(gtf.file)) {
    stop("Please provide gtf.file for custom genome!")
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
  # get BETA path
  if (is.null(beta.path)) {
    # specify beta path
    beta.path <- Sys.which("beta")
    if (beta.path == "") {
      stop("Can not find beta automatically, please specify the path!")
    }
  } else {
    beta.path <- beta.path
  }
  # prepare files
  f.list <- PrepareBETA(rna.list = rna.list, peak.res = peak.res, gene.key = gene.key, rna.status = rna.status, use.peak.cols = use.peak.cols, gtf.file = gtf.file)
  write.table(x = f.list$de, file = file.path(out.folder, "rna_res.txt"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(x = f.list$peak, file = file.path(out.folder, "peak.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  # prepare beta cmd
  beta.cmd <- paste(
    beta.path, "basic", "-p", file.path(out.folder, "peak.bed"), "-e", file.path(out.folder, "rna_res.txt"), "-k BSF",
    "-o", out.folder, beta.paras
  )
  if (genome == "custom") {
    if (nrow(f.list$genome) > 0) {
      write.table(x = f.list$genome, file = file.path(out.folder, "genome.txt"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    } else {
      stop("No valid transcripts in gtf.file, please check!")
    }
    beta.cmd <- paste(beta.cmd, "-r", file.path(out.folder, "genome.txt"))
  } else {
    beta.cmd <- paste(beta.cmd, "-g", genome)
  }
  # # run command
  message(paste("Running BETA: ", beta.cmd))
  beta.status <- system(beta.cmd, intern = TRUE)
  beta.status.code <- attr(beta.status, "status")
  if (!is.null(beta.status.code)) {
    stop("Run BETA error!")
  } else {
    out.pdf <- list.files(path = out.folder, pattern = "function_prediction.pdf")
    if (length(out.pdf) == 0) {
      stop("No function_prediction.pdf file detected, run BETA error!")
    }
    up.file <- list.files(path = out.folder, pattern = "uptarget.txt", full.names = TRUE)
    up.associate.file <- list.files(path = out.folder, pattern = "uptarget_associate_peaks.bed", full.names = TRUE)
    if (length(up.file) == 0) {
      message("No up targets detected!")
      up.df <- data.frame()
      up.associate.bed <- data.frame()
    } else {
      up.df <- data.table::fread(up.file) %>% as.data.frame()
      up.associate.bed <- data.table::fread(up.associate.file) %>% as.data.frame()
    }
    down.file <- list.files(path = out.folder, pattern = "downtarget.txt", full.names = TRUE)
    down.associate.file <- list.files(path = out.folder, pattern = "downtarget_associate_peaks.bed", full.names = TRUE)
    if (length(down.file) == 0) {
      message("No down targets detected!")
      down.df <- data.frame()
      down.associate.bed <- data.frame()
    } else {
      down.df <- data.table::fread(down.file) %>% as.data.frame()
      down.associate.bed <- data.table::fread(down.associate.file) %>% as.data.frame()
    }
    message("Run BETA successfully!")
    return(list(UpTargets = up.df, UpTargetsPeak = up.associate.bed, DownTargets = down.df, DownTargetsPeak = down.associate.bed))
  }
}

#' GO Enrichment on Integrated Results.
#'
#' @param inte.res Integration results. Can be obtained through \code{RNAbPeak}, \code{PeakbPeak}, \code{RNAbRNA}, \code{RNAbCA}.
#' @param fe.key The type of integrated results ("Type" column in \code{inte.res}) to perform functional enrichment.
#' @param org.anno.list List contains OrgDB. Can be obtained through \code{PrepareOrgAnno}.
#' @param gene.key Column name in \code{inte.res} to conduct functional enrichment. Default: NULL (the first column of \code{inte.res}).
#' @param gene.type Gene name type corresponding to \code{gene.key}. Valid values should be in \code{AnnotationDbi::columns(org.anno.list$OrgDB)}.
#' Possible values are ENSEMBL, ENTREZID, SYMBOL, GID. Default: ENSEMBL.
#' @param go.type GO enrichment type, chosen from ALL, BP, MF, CC. Default: ALL.
#' @param enrich.pvalue Cutoff value of pvalue. Default: 0.05.
#' @param enrich.qvalue Cutoff value of qvalue. Default: 0.05.
#' @param padj.method One of holm, hochberg, hommel, bonferroni, BH, BY, fdr, none. Default: BH.
#' @param show.term Number of enrichment term to show. Default: 15.
#' @param str.width Length of enrichment term in plot. Default: 30.
#' @param save Logical value, whether to save all results. Default: TRUE.
#' @param plot.size Vector contains the width (first element) and height (second element) of saved plots. Used when \code{save} is TRUE. Default: c(7, 9).
#' @param out.folder Folder to save enrichment results. Used when \code{save} is TRUE. Default: NULL (current wording directory).
#'
#' @return If \code{save} is TRUE, return NULL (all results are in \code{out.folder}), else return result dataframe.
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
#' @importFrom tidyr separate_rows
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotations
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' # RNA-seq and RNA-seq
#' rna.inte.up.go <- InteFE(inte.res = rna.inte, fe.key = "Up_Up", org.anno.list = mmu.anno.list, gene.type = "SYMBOL")
#' # consensus mode
#' consensus.up.go <- InteFE(inte.res = consensus.df, fe.key = "UPbPeak", org.anno.list = mmu.anno.list, gene.type = "ENTREZID")
InteFE <- function(inte.res, fe.key, org.anno.list, gene.key = NULL, gene.type = "ENSEMBL",
                   go.type = c("ALL", "BP", "MF", "CC"), enrich.pvalue = 0.05, enrich.qvalue = 0.05,
                   padj.method = c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY", "fdr", "none"),
                   show.term = 15, str.width = 30, save = FALSE, plot.size = c(7, 9), out.folder = NULL) {
  # check parameter
  go.type <- match.arg(arg = go.type)
  padj.method <- match.arg(arg = padj.method)
  # valid parameter value
  CheckColumns(inte.res, c("Type"))
  if (!fe.key %in% as.character(unique(inte.res$Type))) {
    stop("The fe.key: ", fe.key, " you provided is not valid, valid values: ", paste(as.character(unique(inte.res$Type)), collapse = ", "))
  }
  # get genes
  if (is.null(gene.key)) {
    gene.key <- colnames(inte.res)[1]
  }
  if (!gene.key %in% colnames(inte.res)) {
    stop("The gene.key: ", gene.key, " you provided is not valid, valid values: ", paste(colnames(inte.res), collapse = ", "))
  }
  inte.res.fe <- inte.res %>%
    dplyr::filter(Type == fe.key) %>%
    tidyr::separate_rows(.data[[gene.key]], sep = ",,") %>%
    dplyr::filter(.data[[gene.key]] != "NA") %>%
    dplyr::filter(!is.na(.data[[gene.key]])) %>%
    as.data.frame()
  inte.genes <- as.character(unique(inte.res.fe[, gene.key]))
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
    SingleFE(
      genes = inte.genes, out.folder = out.folder, regulation = fe.key, org.anno.list = org.anno.list, gene.type = gene.type,
      enrich.type = "GO", go.type = go.type, enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
      padj.method = padj.method, show.term = show.term, str.width = str.width,
      plot.size = plot.size, save = save
    )
    return(NULL)
  } else {
    inte.go.results <- SingleFE(
      genes = inte.genes, out.folder = out.folder, regulation = fe.key, org.anno.list = org.anno.list, gene.type = gene.type,
      enrich.type = "GO", go.type = go.type, enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
      padj.method = padj.method, show.term = show.term, str.width = str.width,
      plot.size = plot.size, save = save
    )
    return(inte.go.results$GO)
  }
}
