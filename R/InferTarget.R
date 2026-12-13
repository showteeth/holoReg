#' Identify Peaks with Given Motif (Create TF-CRE network).
#'
#' @param motif.list A PWMatrixList or PFMatrixList with names. Can be obtained through \code{PrepareMotif}.
#' @param org.anno.list List contains BSgenome. Can be obtained through \code{PrepareOrgAnno}.
#' @param peak.vec Vector contains peaks (chr:start-end|geneId|annoType).
#' Can be the Peak column of differential analysis results of peak-related data, e.g. \code{ConductDA$UpSigResults$Peak}.
#' \code{peak.vec} and \code{peak.df} cannot be NULL at the same time. Default: NULL.
#' @param peak.df Dataframe contains peaks (require columns: chr/seqnames, start, end/stop).
#' Can be obtained through \code{GetConsensusPeak}. \code{peak.vec} and \code{peak.df} cannot be NULL at the same time. Default: NULL.
#' @param pvalue Cutoff value of pvalue. Parameter of \code{\link{matchMotifs}}. Default: 5e-05.
#' @param ... Parameters for \code{\link{matchMotifs}}.
#'
#' @return A dataframe contains motifs and corresponding genes.
#' @importFrom magrittr %>%
#' @importFrom dplyr mutate select filter if_any everything
#' @importFrom tidyr separate
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @importFrom motifmatchr matchMotifs motifMatches
#' @importFrom Biostrings getSeq
#' @importFrom IRanges mergeByOverlaps
#' @export
#'
#' @examples
#' # library(holoReg)
#' # # prepare annotation list
#' # mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
#' # # prepare motifs
#' # ets.runx.motifs = PrepareMotif(source = "chromVARmotifs", set.name = "homer_pwms")[c(80, 76, 77, 247, 248)]
#' # # map peaks to motifs
#' # ets.runx.peaks =
#' #   MapPeak2Motif(motif.list = ets.runx.motifs, # motif list
#' #                 org.anno.list = mmu.anno.list, # annotation list
#' #                 peak.vec = GSE149836.res$DA$da.list$UpSigResults$Peak, # differential peaks
#' #                 pvalue = 5e-06 # p-value threshold for matching motifs
#' #   )
MapPeak2Motif <- function(motif.list, org.anno.list, peak.vec = NULL, peak.df = NULL, pvalue = 5e-05, ...) {
  if (is.null(peak.vec) && is.null(peak.df)) {
    stop("Please provide one of peak.vec (can be the Peak column of differential analysis results of peak-related data, e.g. ConductDA$UpSigResults$Peak) and peak.df (can be the output of GetConsensusPeak)!")
  } else if (is.null(peak.vec)) {
    # check peak.df
    colnames(peak.df) <- colnames(peak.df) %>% tolower()
    valid.chr <- intersect(c("seqnames", "seqname", "chromosome", "chrom", "chr", "chromosome_name", "seqid"), colnames(peak.df))
    if (length(valid.chr) == 0) {
      stop("The peak.df does not contain chromosome column, valid colnames (case-insensitive): seqnames, seqname, chromosome, chrom, chr, chromosome_name, seqid.")
    }
    valid.start <- intersect(c("start"), colnames(peak.df))
    if (length(valid.start) == 0) {
      stop("The peak.df does not contain start (case-insensitive) column.")
    }
    valid.end <- intersect(c("end", "stop"), colnames(peak.df))
    if (length(valid.end) == 0) {
      stop("The peak.df does not contain end column, valid colnames (case-insensitive): end, stop.")
    }
    peak.df <- peak.df[, c(valid.chr[1], valid.start, valid.end[1])]
    colnames(peak.df) <- c("chr", "start", "end")
    peak.df$name <- paste(peak.df$chr, paste(peak.df$start, peak.df$end, sep = "-"), sep = ":")
  } else if (is.null(peak.df)) {
    peak.df <- data.frame(name = unique(peak.vec))
    peak.df <- peak.df %>%
      dplyr::mutate(Peak = name) %>%
      tidyr::separate(col = Peak, into = c("Peak", "Peak_Gene", "Peak_Type"), sep = "\\|") %>%
      dplyr::select(c(Peak, name)) %>%
      tidyr::separate(col = Peak, into = c("chr", "region"), sep = ":") %>%
      tidyr::separate(col = region, into = c("start", "end"), sep = "-") %>%
      dplyr::select(c("chr", "start", "end", "name"))
    peak.df <- peak.df %>% dplyr::filter(!dplyr::if_any(dplyr::everything(), is.na))
    if (nrow(peak.df) == 0) {
      stop("There is no valid peaks, please check peak.vec (chr:start-end|geneId|annoType). You can use PeakMatrix to generate the count matrix!")
    }
  }
  # prepare annotations
  org.anno.names <- names(org.anno.list)
  if (!"BSgenome" %in% org.anno.names) {
    stop("The required BSgenome is not in org.anno.list. You can use PrepareOrgAnno to generate org.anno.list!")
  }
  bsgenome.obj <- org.anno.list$BSgenome
  # check chromosome
  if (class(bsgenome.obj) == "BSgenome") {
    bsgenome.chrs <- rownames(as.data.frame(bsgenome.obj@seqinfo)) %>% unique()
  } else if (class(bsgenome.obj) == "DNAStringSet") {
    bsgenome.chrs <- names(bsgenome.obj) %>% unique()
  }
  peak.chrs <- peak.df$chr %>% unique()
  valid.chrs <- intersect(peak.chrs, bsgenome.chrs)
  peak.uniq.chrs <- setdiff(peak.chrs, valid.chrs)
  if (length(valid.chrs) == 0) {
    stop(
      "The chromosomes between org.anno.list$BSgenome and peak.df differ.",
      " Chromosomes in org.anno.list$BSgenome: ", paste(bsgenome.chrs, collapse = ", "),
      ". Chromosomes in peak.df: ", paste(peak.chrs, collapse = ", "), ". Please use the valid org.anno.list$BSgenome!"
    )
  } else if (length(peak.uniq.chrs) > 0) {
    message("Remove peaks with chr(s): ", paste(peak.uniq.chrs, collapse = ", "))
    peak.df <- peak.df[peak.df$chr %in% valid.chrs, ]
  }
  peaks.gr <- GenomicRanges::makeGRangesFromDataFrame(
    df = peak.df, keep.extra.columns = TRUE, ignore.strand = TRUE,
    starts.in.df.are.0based = TRUE
  )
  # check motif
  valid.motif.class <- c("PFMatrixList", "PWMatrixList") # require names
  if (!(class(motif.list) %in% valid.motif.class)) {
    stop("The motif.list is not valid, valid classes of motif.list are: ", paste(valid.motif.class, collapse = ", "))
  }
  # motif match
  # motif.ix <- motifmatchr::matchMotifs(motif.list, peaks.gr, genome = bsgenome.obj, out = "scores", p.cutoff = pvalue, ...)
  motif.ix <- motifmatchr::matchMotifs(motif.list, peaks.gr, genome = bsgenome.obj, out = "positions", p.cutoff = pvalue, ...)
  # peak.motif.df = Match2Motif(match.res = motif.ix, name = peaks.gr$name)
  peak.motif.df <- Match2MotifPosition(match.res = motif.ix, genome = bsgenome.obj, peaks.gr = peaks.gr)
  return(peak.motif.df)
}

# process the motif match results (out = "scores")
Match2Motif <- function(match.res, name) {
  motif.mat <- motifmatchr::motifMatches(match.res)
  rownames(motif.mat) <- name
  motif.mat <- as.matrix(motif.mat)
  # get motif-peak
  peak.motif.list <- list()
  for (m in colnames(motif.mat)) {
    m.m <- motif.mat[, m]
    m.g <- which(m.m == TRUE) %>% names()
    if (length(m.g) == 0) {
      m.o <- data.frame()
    } else {
      m.o <- data.frame(Peak = m.g) %>%
        dplyr::mutate(name = Peak) %>%
        tidyr::separate(col = Peak, into = c("chr", "region"), sep = ":") %>%
        tidyr::separate(col = region, into = c("start", "end"), sep = "-") %>%
        dplyr::select(c("chr", "start", "end", "name")) %>%
        dplyr::mutate(motif = m)
    }
    peak.motif.list[[m]] <- m.o
  }
  # create dataframe
  peak.motif.df <- do.call(rbind, peak.motif.list)
  rownames(peak.motif.df) <- NULL
  return(peak.motif.df)
}

# process the motif match results (out = "positions")
Match2MotifPosition <- function(match.res, genome, peaks.gr) {
  peak.motif.list <- lapply(names(match.res), function(x) {
    x.uniq <- unique(match.res[[x]])
    x.uniq$sequence <- Biostrings::getSeq(genome, x.uniq)
    if (length(x.uniq) == 0) {
      data.frame()
    } else {
      x.merge <- IRanges::mergeByOverlaps(peaks.gr, x.uniq)
      x.merge.df <- x.merge %>% as.data.frame()
      x.merge.df.used <- x.merge.df[, c("peaks.gr.name", "x.uniq.seqnames", "x.uniq.start", "x.uniq.end", "x.uniq.strand", "x.uniq.score", "x.uniq.sequence")]
      colnames(x.merge.df.used) <- c("name", "matchChr", "matchStart", "matchEnd", "matchStrand", "matchScore", "matchSequence")
      x.merge.df.used$motif <- x
      x.merge.df.used
    }
  })
  # create dataframe
  peak.motif.df <- do.call(rbind, peak.motif.list)
  rownames(peak.motif.df) <- NULL
  return(peak.motif.df)
}

#' Identify Genes with Given Motif in Their Promoter Regions.
#'
#' @param genes Vector contains genes (the gene ID type should match that in \code{org.anno.list$TxDb}, otherwise, perform \code{IDConversion} first),
#' can be a set of differentially expressed genes.
#' @param motif.list A PWMatrixList or PFMatrixList with names. Can be obtained through \code{PrepareMotif}.
#' @param org.anno.list List contains BSgenome and TxDb. Can be obtained through \code{PrepareOrgAnno}.
#' @param up.dist The upstream distance from the TSS, used to extract promoter. Default: 3000bp.
#' @param down.dist The downstream distance from the TSS, used to extract promoter. Default: 3000bp.
#' @param pvalue Cutoff value of pvalue. Parameter of \code{\link{matchMotifs}}. Default: 5e-05.
#' @param ... Parameters for \code{\link{matchMotifs}}.
#'
#' @return A dataframe contains motifs and corresponding genes.
#' @importFrom magrittr %>%
#' @importFrom GenomicFeatures promoters
#' @importFrom dplyr mutate select filter if_any everything
#' @importFrom tidyr separate separate_rows
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @importFrom motifmatchr matchMotifs motifMatches
#' @importFrom Biostrings getSeq
#' @importFrom IRanges mergeByOverlaps
#' @importFrom rlang .data
#' @importFrom GenomeInfoDb seqlengths
#' @export
#'
#' @examples
#' # library(holoReg)
#' # # prepare annotation list
#' # mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
#' # # identify targets
#' # runx.up.targets = MapGene2Motif(up.degs.df$ENTREZID, # the gene ID type should match that of mmu.anno.list$TxDb
#' #                                 motif.list = runx.motif, # input motif list
#' #                                 org.anno.list = mmu.anno.list, # should contain TxDb
#' #                                 up.dist = 20000, down.dist = 20000, # extract TSS upstream/downstream 20000 to match motif
#' #                                 pvalue = 5e-07 # p-value threshold
#' # )
#' # # gene ID conversion
#' # runx.up.targets <- IDConversion(df = runx.up.targets, gene.type = "ENTREZID", gene.key = "gene_id", org.anno.list = mmu.anno.list, sort.key = NULL)
MapGene2Motif <- function(genes, motif.list, org.anno.list, up.dist = 3000, down.dist = 3000, pvalue = 5e-05, ...) {
  # extract promoter
  valid.pro.df <- ExtractPromoter(genes = genes, org.anno.list = org.anno.list, up.dist = up.dist, down.dist = down.dist)
  # motif
  peak.motif.df <- MapPeak2Motif(peak.df = valid.pro.df, motif.list = motif.list, org.anno.list = org.anno.list, pvalue = pvalue, ...)
  if (nrow(peak.motif.df) > 0) {
    # add gene
    peak.motif.final <- merge(peak.motif.df, valid.pro.df[, c("name", "gene_id")], by = "name")
    return(peak.motif.final)
  } else {
    message("There is no genes with given motif in their promoter regions!")
    return(NULL)
  }
}

# extract promoter
ExtractPromoter <- function(genes, org.anno.list, up.dist = 3000, down.dist = 3000) {
  # check annotations
  org.anno.names <- names(org.anno.list)
  common.anno.names <- intersect(org.anno.names, c("TxDb", "BSgenome"))
  if (length(common.anno.names) != 2) {
    lack.names <- setdiff(c("TxDb", "BSgenome"), org.anno.names)
    stop("Require TxDb and BSgenome in org.anno.list, lack: ", paste(lack.names, collapse = ", "), ". You can use PrepareOrgAnno to generate org.anno.list!")
  }
  txdb.obj <- org.anno.list$TxDb
  bsgenome.obj <- org.anno.list$BSgenome
  # get promoter
  pro.gr <- GenomicFeatures::promoters(txdb.obj, upstream = up.dist, downstream = down.dist, use.names = FALSE, columns = c("tx_id", "tx_name", "gene_id"))
  pro.df <- as.data.frame(pro.gr)
  pro.df$gene_id <- sapply(pro.df$gene_id, function(x) {
    paste(x, collapse = ",,")
  })
  pro.df <- pro.df %>%
    tidyr::separate_rows(.data[["gene_id"]], sep = ",,") %>%
    as.data.frame()
  # check genes
  valid.genes <- intersect(unique(pro.df$gene_id), unique(genes))
  if (length(valid.genes) == 0) {
    g.len <- ifelse(length(genes) > 5, 5, length(genes))
    stop(
      "There is no overlap between gene_id in org.anno.list$TxDb (", paste(unique(pro.df$gene_id)[1:5], collapse = ", "), ") and genes (", paste(genes[1:g.len], collapse = ", "),
      "). Please check the gene ID type and perform IDConversion!"
    )
  }
  valid.pro.df <- pro.df %>%
    dplyr::filter(gene_id %in% valid.genes)
  valid.pro.df <- valid.pro.df[, c("seqnames", "start", "end", "gene_id")]
  # convert to 0-based and deal with the negative region
  valid.pro.df$start <- ifelse(valid.pro.df$start <= 0, 0, valid.pro.df$start - 1)
  # deal with out-range region
  bsgenome.len.df <- GenomeInfoDb::seqlengths(bsgenome.obj) %>% as.data.frame()
  colnames(bsgenome.len.df) <- "Len"
  valid.pro.df <- merge(valid.pro.df, bsgenome.len.df, by.x = "seqnames", by.y = 0)
  valid.pro.df$end <- ifelse(valid.pro.df$end < valid.pro.df$Len, valid.pro.df$end, valid.pro.df$Len)
  valid.pro.df$Len <- NULL
  valid.pro.df$name <- paste(valid.pro.df$seqnames, paste(valid.pro.df$start, valid.pro.df$end, sep = "-"), sep = ":")
  return(valid.pro.df)
}
