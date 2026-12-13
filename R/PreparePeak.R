#' Prepare Count Matrix and Sample Metadata for Peak-related data.
#'
#' @param meta.file Sample metadata contains peak-related information (\code{count.matrix} is FALSE, required columns: SampleID, bamReads (path), bamControl (path), Peaks (path), PeakCaller) or
#' peak count matrix file (\code{count.matrix} is TRUE, should contain columns representing chr, start, end, sample1.count, samplexxx.count). Should be tab-separated.
#' @param org.anno.list List contains TxDb. Used for peak annotation. Can be obtained through \code{PrepareOrgAnno}.
#' @param count.matrix Logical value, whether the \code{meta.file} is a count matrix file. Default: FALSE.
#' @param min.overlap Only include peaks in at least this many peaksets in the main binding matrix.
#' Parameter of \code{\link{dba}}. Used when \code{count.matrix} is FALSE. Default: 2.
#' @param summits If the value of \code{summits} is TRUE (or 0), the summits will be calculated but the peaksets will be unaffected.
#' If the value is greater than zero, all consensus peaks will be re-centered around a consensus summit,
#' with the value of \code{summits} indicating how many base pairs to include upstream and downstream of the
#' summit (so all consensus peaks will be of the same width, namely \code{2 * summits + 1}).
#' Parameter of \code{\link{dba.count}}. Used when \code{count.matrix} is FALSE. Default: 200.
#' @param use.summarizeOverlaps Logical value, indicating that \code{\link{summarizeOverlaps}} should be used for counting
#' instead of the built-in counting code. Parameter of \code{\link{dba.count}}. Used when \code{count.matrix} is FALSE. Default: TRUE.
#' @param filter Filter intervals with low read counts based on RPKM values.
#' Parameter of \code{\link{dba.count}}. Used when \code{count.matrix} is FALSE. Default: 1.
#' @param blacklist Species-specific abnormal regions to be removed. If TRUE, automatically detect the genome based on bam files and apply a available blacklist
#' (DBA_BLACKLIST_HG19, DBA_BLACKLIST_HG38, DBA_BLACKLIST_GRCH37, DBA_BLACKLIST_GRCH38, DBA_BLACKLIST_MM9, DBA_BLACKLIST_MM10, DBA_BLACKLIST_CE10, DBA_BLACKLIST_CE11, DBA_BLACKLIST_DM3, DBA_BLACKLIST_DM6).
#' \code{blacklist} can also be a GRanges object containing the blacklisted regions or one of the above available blacklists (e.g. `blacklist = DiffBind::DBA_BLACKLIST_CE10`). If NULL, skip removing.
#' Parameter of \code{\link{dba.blacklist}}. Used when \code{count.matrix} is FALSE. Default: TRUE.
#' @param sub.control Logical value, whether Control read counts are subtracted for each site in each sample.
#' Parameter of \code{\link{dba.count}}. Used when \code{count.matrix} is FALSE. Default: TRUE.
#' @param used.cols Used columns used to create sample metadata. If specified, sampleID should be placed first.
#' Used when \code{count.matrix} is FALSE. Default: c("SampleID", "Condition").
#' @param out.folder Output folder to save created count matrix and sample metadata. Default: NULL (current working directory).
#' @param up.dist The upstream distance from the TSS. Used for peak annotation. Default: 3000bp.
#' @param down.dist The downstream distance from the TSS. Used for peak annotation. Default: 3000bp.
#' @param ... Parameters for \code{\link{annotatePeak}}. Used for peak annotation.
#'
#' @return A dataframe contains count matrix, peak annotation and sample metadata (if provided \code{used.cols}). And
#' all save the corresponding results to consensus_peak_matrix.txt, consensus_peak_anno.txt and peak_metadata.txt files.
#' @importFrom utils read.table write.table
#' @importFrom magrittr %>%
#' @importFrom dplyr mutate select case_when
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @importFrom GenomeInfoDb seqlevels seqlevelsStyle keepSeqlevels
#' @importFrom ChIPseeker annotatePeak plotAnnoPie upsetplot plotDistToTSS
#' @importFrom DiffBind dba dba.count dba.blacklist DBA_SCORE_READS_MINUS DBA_SCORE_READS dba.peakset DBA_DATA_FRAME
#'
#' @keywords internal
#'
#' @examples
#' # library(holoReg)
#' # library(DESeq2)
#' # prepare annotation list
#' # mmu.anno.list = PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' # metadata file contains peak and bam information
#' # beaware of the PeakCaller type (determine the score column)
#' # meta.file = 'path/to/metadata'
#' # PeakMatrix(meta.file = meta.file, org.anno.list = mmu.anno.list,
#' #            up.dist = 20000, down.dist = 20000)
PeakMatrix <- function(meta.file, org.anno.list, count.matrix = FALSE, min.overlap = 2, summits = 200, use.summarizeOverlaps = TRUE,
                       filter = 1, blacklist = TRUE, sub.control = TRUE, used.cols = c("SampleID", "Condition"),
                       out.folder = NULL, up.dist = 3000, down.dist = 3000, ...) {
  # load sample meta info
  sample.info <- read.table(meta.file, sep = "\t", header = TRUE, check.names = FALSE)
  if (count.matrix) {
    # check columns
    valid.chr.idx <- which(tolower(colnames(sample.info)) %in% c("seqnames", "seqname", "chromosome", "chrom", "chr", "chromosome_name", "seqid"))
    valid.chr <- colnames(sample.info)[valid.chr.idx]
    # valid.chr <- intersect(c("seqnames", "seqname", "chromosome", "chrom", "chr", "chromosome_name", "seqid"), colnames(sample.info))
    if (length(valid.chr) == 0) {
      stop("The sample.info does not contain chromosome column, valid colnames (case-insensitive): seqnames, seqname, chromosome, chrom, chr, chromosome_name, seqid.")
    }
    valid.start.idx <- which(tolower(colnames(sample.info)) %in% c("start"))
    valid.start <- colnames(sample.info)[valid.start.idx]
    # valid.start <- intersect(c("start"), colnames(sample.info))
    if (length(valid.start) == 0) {
      stop("The sample.info does not contain start (case-insensitive) column.")
    }
    valid.end.idx <- which(tolower(colnames(sample.info)) %in% c("end", "stop"))
    valid.end <- colnames(sample.info)[valid.end.idx]
    # valid.end <- intersect(c("end", "stop"), colnames(sample.info))
    if (length(valid.end) == 0) {
      stop("The sample.info does not contain end column, valid colnames (case-insensitive): end, stop.")
    }
    count.df <- sample.info
    # prepare peak dataframe for peak annotation
    peak.df <- count.df[, c(valid.chr[1], valid.start, valid.end[1])]
    # merge count columns
    count.df$name <- paste(count.df[, valid.chr[1]], paste(count.df[, valid.start], count.df[, valid.end[1]], sep = "-"), sep = ":")
    count.df[, valid.chr[1]] <- NULL
    count.df[, valid.start] <- NULL
    count.df[, valid.end[1]] <- NULL
  } else {
    # check columns
    required.cols <- c("SampleID", "bamReads", "bamControl", "Peaks", "PeakCaller")
    if (!all(intersect(colnames(sample.info), required.cols) == required.cols)) {
      stop("The metadata should contain SampleID, bamReads, bamControl, Peaks, PeakCaller columns!")
    }
    # create dba object
    dbaObj <- DiffBind::dba(sampleSheet = sample.info, minOverlap = min.overlap)
    # count
    suppressWarnings(suppressMessages(library(parallel)))
    dbaObj <- DiffBind::dba.count(dbaObj,
      minOverlap = min.overlap, filter = filter,
      bUseSummarizeOverlaps = use.summarizeOverlaps, summits = summits
    )
    # remove blacklist region
    if (!is.null(blacklist)) {
      dbaObj <- DiffBind::dba.blacklist(dbaObj, blacklist = blacklist, greylist = FALSE)
    }
    # extract count
    if (sub.control) {
      dbaObj <- DiffBind::dba.count(dbaObj,
        peaks = NULL,
        score = DiffBind::DBA_SCORE_READS_MINUS,
        minOverlap = min.overlap, filter = filter,
        bUseSummarizeOverlaps = use.summarizeOverlaps, summits = summits
      )
    } else {
      dbaObj <- DiffBind::dba.count(dbaObj,
        peaks = NULL,
        score = DiffBind::DBA_SCORE_READS,
        minOverlap = min.overlap, filter = filter,
        bUseSummarizeOverlaps = use.summarizeOverlaps, summits = summits
      )
    }
    count.df <- DiffBind::dba.peakset(dbaObj, bRetrieve = TRUE, minOverlap = min.overlap, DataType = DiffBind::DBA_DATA_FRAME)
    # prepare peak dataframe for peak annotation
    peak.df <- count.df[c("CHR", "START", "END")]
    # merge count columns
    count.df <- count.df %>%
      dplyr::mutate(name = paste(CHR, paste(START, END, sep = "-"), sep = ":")) %>%
      dplyr::select(-c(CHR, START, END))
  }
  colnames(peak.df) <- c("chr", "start", "end")
  peak.df$name <- paste(peak.df$chr, paste(peak.df$start, peak.df$end, sep = "-"), sep = ":")
  # peak annotation
  peak.anno <- PeakAnno(peak.df = peak.df, org.anno.list = org.anno.list, up.dist = up.dist, down.dist = down.dist, ...)
  peak.anno.df <- peak.anno$df
  # change anno type
  peak.anno.df <- peak.anno.df %>%
    dplyr::mutate(AnnoType = dplyr::case_when(
      anno == "Promoter" ~ "P",
      anno == "5' UTR" ~ "5U",
      anno == "3' UTR" ~ "3U",
      anno == "Exon" ~ "E",
      anno == "Intron" ~ "I",
      anno == "Downstream" ~ "D",
      anno == "Distal Intergenic" ~ "DI"
    )) %>%
    dplyr::mutate(FullName = paste(name, geneId, AnnoType, sep = "|")) %>%
    dplyr::select(c("name", "FullName"))
  # merge paek annotation and count
  count.df <- merge(count.df, peak.anno.df, by = "name", all.x = TRUE)
  # filter no peak annotation info, usually abnormal chromosome, eg: chr1_GL456211_random
  count.df <- count.df[!is.na(count.df$FullName), ]
  rownames(count.df) <- count.df$FullName
  count.df$name <- NULL
  count.df$FullName <- NULL
  # save data
  if (is.null(out.folder)) {
    out.folder <- getwd()
  }
  if (!dir.exists(out.folder)) {
    message(out.folder, " does not exist, create automatically!")
    dir.create(out.folder, recursive = TRUE)
  }
  # write count matrix
  write.table(
    x = count.df, file = file.path(out.folder, "consensus_peak_matrix.txt"),
    sep = "\t", quote = FALSE, col.names = TRUE
  )
  # write peak annotation results
  write.table(
    x = peak.anno$df, file = file.path(out.folder, "consensus_peak_anno.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE
  )
  # create metadata
  if (count.matrix) {
    return(list(count = count.df, peak_anno = peak.anno$df))
  } else {
    if (!is.null(used.cols)) {
      valid.used.cols <- intersect(colnames(sample.info), used.cols)
      if (!all(valid.used.cols == used.cols)) {
        stop("The metadata does not contain all columns specified by used.cols!")
      }
      sample.meta <- sample.info[used.cols]
      rownames(sample.meta) <- sample.meta[, 1]
      sample.meta[, 1] <- NULL
      # write sample meta
      write.table(
        x = sample.meta, file = file.path(out.folder, "peak_metadata.txt"),
        sep = "\t", quote = FALSE, row.names = TRUE, col.names = TRUE
      )
      return(list(count = count.df, meta = sample.meta, peak_anno = peak.anno$df))
    } else {
      return(list(count = count.df, peak_anno = peak.anno$df))
    }
  }
}

#' Create Peak Count Matrix from bam Files and Load to DESeq2.
#'
#' @param meta.file Sample metadata contains peak-related information, required columns: SampleID, bamReads (path), Peaks (path), PeakCaller.
#' Should be tab-separated. Column bamControl (path) is generally required for ChIP-seq.
#' @param min.overlap Only include peaks in at least this many peaksets in the main binding matrix.
#' Parameter of \code{\link{dba}}. Default: 2.
#' @param summits If the value of \code{summits} is TRUE (or 0), the summits will be calculated but the peaksets will be unaffected.
#' If the value is greater than zero, all consensus peaks will be re-centered around a consensus summit,
#' with the value of \code{summits} indicating how many base pairs to include upstream and downstream of the
#' summit (so all consensus peaks will be of the same width, namely \code{2 * summits + 1}).
#' Parameter of \code{\link{dba.count}}. Default: 200.
#' @param use.summarizeOverlaps Logical value, indicating that \code{\link{summarizeOverlaps}} should be used for counting
#' instead of the built-in counting code. Parameter of \code{\link{dba.count}}. Default: TRUE.
#' @param filter Filter intervals with low read counts based on RPKM values.
#' Parameter of \code{\link{dba.count}}. Default: 1.
#' @param blacklist Species-specific abnormal regions to be removed. If TRUE, automatically detect the genome based on bam files and apply a available blacklist
#' (DBA_BLACKLIST_HG19, DBA_BLACKLIST_HG38, DBA_BLACKLIST_GRCH37, DBA_BLACKLIST_GRCH38, DBA_BLACKLIST_MM9, DBA_BLACKLIST_MM10, DBA_BLACKLIST_CE10, DBA_BLACKLIST_CE11, DBA_BLACKLIST_DM3, DBA_BLACKLIST_DM6).
#' \code{blacklist} can also be a GRanges object containing the blacklisted regions or one of the above available blacklists (e.g. `blacklist = DiffBind::DBA_BLACKLIST_CE10`). If NULL, skip removing.
#' Parameter of \code{\link{dba.blacklist}}. Default: TRUE.
#' @param sub.control Logical value, whether Control read counts are subtracted for each site in each sample.
#' If \code{meta.file} does not contain bamControl column, \code{meta.file} is FALSE by default. Parameter of \code{\link{dba.count}}. Default: TRUE.
#' @param load2dds Logical value, whether to load the count matrix to DESeq2. Default: TRUE.
#' @param group.key Column of \code{meta.file} contains group information. Default: NULL (use the SampleID column).
#'
#' @return If \code{load2dds} is FALSE, return count matrix, else return DESeqDataSet.
#' @importFrom magrittr %>%
#' @importFrom dplyr mutate select distinct
#' @importFrom tibble column_to_rownames
#' @importFrom stats formula
#' @importFrom DESeq2 DESeqDataSetFromMatrix
#' @importFrom DiffBind dba dba.count dba.blacklist DBA_SCORE_READS_MINUS DBA_SCORE_READS dba.peakset DBA_DATA_FRAME
#' @export
#'
#' @examples
#' # library(holoReg)
#' # metadata file contains peak and bam information
#' # beaware of the PeakCaller type (determine the score column)
#' # meta.file = 'path/to/metadata'
#' # CreatePeakMatrix(meta.file = meta.file)
CreatePeakMatrix <- function(meta.file, min.overlap = 2, summits = 200, use.summarizeOverlaps = TRUE,
                             filter = 1, blacklist = TRUE, sub.control = TRUE,
                             load2dds = TRUE, group.key = NULL) {
  # load sample meta info
  sample.info <- read.table(meta.file, sep = "\t", header = TRUE, check.names = FALSE)
  # check columns: bamControl for ChIP-seq
  required.cols <- c("SampleID", "bamReads", "Peaks", "PeakCaller")
  if (!all(intersect(colnames(sample.info), required.cols) == required.cols)) {
    stop("The metadata should contain SampleID, bamReads, Peaks, PeakCaller columns!")
  }
  if (!"bamControl" %in% colnames(sample.info)) {
    message("There is no bamControl in meta.file, set sub.control = FALSE!")
    sub.control <- FALSE
  }
  # create dba object
  dbaObj <- DiffBind::dba(sampleSheet = sample.info, minOverlap = min.overlap)
  # count
  suppressWarnings(suppressMessages(library(parallel)))
  dbaObj <- DiffBind::dba.count(dbaObj,
    minOverlap = min.overlap, filter = filter,
    bUseSummarizeOverlaps = use.summarizeOverlaps, summits = summits
  )
  # remove blacklist region
  if (!is.null(blacklist)) {
    dbaObj <- DiffBind::dba.blacklist(dbaObj, blacklist = blacklist, greylist = FALSE)
  }
  # extract count
  if (sub.control) {
    dbaObj <- DiffBind::dba.count(dbaObj,
      peaks = NULL,
      score = DiffBind::DBA_SCORE_READS_MINUS,
      minOverlap = min.overlap, filter = filter,
      bUseSummarizeOverlaps = use.summarizeOverlaps, summits = summits
    )
  } else {
    dbaObj <- DiffBind::dba.count(dbaObj,
      peaks = NULL,
      score = DiffBind::DBA_SCORE_READS,
      minOverlap = min.overlap, filter = filter,
      bUseSummarizeOverlaps = use.summarizeOverlaps, summits = summits
    )
  }
  count.df <- DiffBind::dba.peakset(dbaObj, bRetrieve = TRUE, minOverlap = min.overlap, DataType = DiffBind::DBA_DATA_FRAME)
  rownames(count.df) <- NULL
  # merge count columns
  count.df <- count.df %>%
    dplyr::mutate(name = paste(CHR, paste(START, END, sep = "-"), sep = ":")) %>%
    dplyr::select(-c(CHR, START, END)) %>%
    dplyr::distinct(name, .keep_all = TRUE) %>%
    tibble::column_to_rownames(var = "name")
  # load to DESeq2
  if (load2dds) {
    if (is.null(group.key)) {
      meta.data <- NULL
      message("The group.key is NULL, use condition (values are sample names) as group.key!")
    } else {
      meta.data <- sample.info
      rownames(meta.data) <- meta.data$SampleID
      meta.data <- meta.data[colnames(count.df), , drop = FALSE]
    }
    de.obj <- suppressMessages(Loading2DESeq2(mat = count.df, meta = meta.data, group.key = group.key))
    return(de.obj)
  } else {
    return(count.df)
  }
}

#' Annotate the Peaks in Peak Count Matrix and Load to DESeq2.
#'
#' @param pm.obj Object contains peak count matrix (data.frame or matrix) or DESeqDataSet.
#' @param org.anno.list List contains TxDb. Used for peak annotation. Can be obtained through \code{PrepareOrgAnno}.
#' @param meta.data Dataframe contains sample information for DESeqDataSet. Default: NULL (use sample name as group information).
#' @param group.key Column of \code{meta.data} contains group information. Default: NULL (use the first column).
#' @param up.dist The upstream distance from the TSS. Used for peak annotation. Default: 3000bp.
#' @param down.dist The downstream distance from the TSS. Used for peak annotation. Default: 3000bp.
#' @param peak.seqstyle The chromosome seqlevels style of \code{rownames(pm.obj)}. Default: NULL (automatic identification).
#' @param txdb.seqstyle The chromosome seqlevels style of \code{org.anno.list$TxDb}. Default: NULL (automatic identification).
#' @param ... Parameters for \code{\link{annotatePeak}}. Used for peak annotation.
#'
#' @return DESeqDataSet.
#' @importFrom stats formula
#' @importFrom DESeq2 DESeqDataSetFromMatrix
#' @importFrom magrittr %>%
#' @importFrom dplyr mutate n case_when select arrange
#' @importFrom tidyr separate drop_na
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @importFrom GenomeInfoDb seqlevels seqlevelsStyle keepSeqlevels
#' @importFrom ChIPseeker annotatePeak plotAnnoPie upsetplot plotDistToTSS
#' @export
#'
#' @examples
#' library(holoReg)
#' # prepare annotation list
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
#' GSE149836.meta <- ExtractGEOMeta(acce = "GSE149836", timeout = 3600)
#' # process the metadata
#' GSE149836.meta.used <- GSE149836.meta[, c("geo_accession", "description")]
#' GSE149836.meta.used$sample <- gsub(pattern = "(.*?),.*", replacement = "\\1", x = GSE149836.meta.used$description)
#' rownames(GSE149836.meta.used) <- gsub(pattern = ".*, (.*)", replacement = "\\1", x = GSE149836.meta.used$description)
#' GSE149836.meta.used$condition <- c(rep("KO", 4), rep("WT", 2))
#' # parse to DESeqDataSet
#' GSE149836.dds <- ParseGEOPeak(
#'   acce = "GSE149836", timeout = 3600,
#'   data.type = "count", # specific the data type
#'   load2dds = TRUE, # load the count matrix to DESeqDataSet
#'   supp.idx = 2, # specify the index of used supplementary file
#'   meta.data = GSE149836.meta.used, # provide the above metadata
#'   group.key = "condition" # the group key
#' )
#' # annotate peak count matrix
#' GSE149836.dds.final <-
#'   PreparePeakMatrix(
#'     pm.obj = GSE149836.dds, org.anno.list = mmu.anno.list,
#'     up.dist = 2000, down.dist = 2000 # promoter region: TSS upstream/downstream 2000bp
#'   )
PreparePeakMatrix <- function(pm.obj, org.anno.list, meta.data = NULL, group.key = NULL, up.dist = 3000, down.dist = 3000,
                              peak.seqstyle = NULL, txdb.seqstyle = NULL, ...) {
  if (is.matrix(pm.obj)) {
    pm.obj <- as.data.frame(pm.obj)
  }
  if (class(pm.obj) == "data.frame") {
    # check rownames
    if (all(grepl(pattern = "([^:]*):([0-9]*)-([0-9]*)$", x = rownames(pm.obj)))) {
      pm.obj <- Loading2DESeq2(mat = pm.obj, meta = meta.data, group.key = group.key)
    } else {
      stop("The rownames of pm.obj should be chr:start-end, please check!")
    }
  }
  if (class(pm.obj) != "DESeqDataSet") {
    stop("The pm.obj is not a valid object, valid objects: data.frame, matrix, DESeqDataSet!")
  }
  # process peak
  peak.df <- data.frame(Peak = rownames(pm.obj)) %>%
    dplyr::mutate(name = Peak) %>%
    tidyr::separate(col = Peak, into = c("chr", "region"), sep = ":") %>%
    tidyr::separate(col = region, into = c("start", "end"), sep = "-") %>%
    dplyr::mutate(order = 1:n())
  # peak annotation
  peak.anno <- PeakAnno(
    peak.df = peak.df, org.anno.list = org.anno.list, up.dist = up.dist, down.dist = down.dist,
    peak.seqstyle = peak.seqstyle, txdb.seqstyle = txdb.seqstyle, ...
  )
  peak.anno.df <- peak.anno$df
  # change anno type
  peak.anno.df <- peak.anno.df %>%
    dplyr::mutate(AnnoType = dplyr::case_when(
      anno == "Promoter" ~ "P",
      anno == "5' UTR" ~ "5U",
      anno == "3' UTR" ~ "3U",
      anno == "Exon" ~ "E",
      anno == "Intron" ~ "I",
      anno == "Downstream" ~ "D",
      anno == "Distal Intergenic" ~ "DI"
    )) %>%
    dplyr::mutate(FullName = paste(name, geneId, AnnoType, sep = "|")) %>%
    dplyr::select(c("name", "FullName"))
  peak.df.final <- merge(peak.df, peak.anno.df, by = "name", all.x = TRUE) %>%
    dplyr::arrange(order) %>%
    dplyr::select(c("name", "FullName"))
  # remove na
  peak.df.valid <- peak.df.final %>%
    tidyr::drop_na()
  valid.pm.obj <- pm.obj[peak.df.valid$name, ]
  # change rownames
  rownames(valid.pm.obj) <- peak.df.valid$FullName[match(rownames(valid.pm.obj), peak.df.valid$name)]
  return(valid.pm.obj)
}

#' Get Consensus Peak with MSPC.
#'
#' @param peak.file Peak files (two or more files: get consensus peaks, the peak files should contains at least five columns and the fifth column represents the p-value,
#' if empty, skip; one file: read directly)
#' obtained from peak caller, eg: MACS2.
#' @param peak.folder The folder contains peak files. Default: NULL.
#' @param mspc.path MSPC path. Default: NULL (conduct automatic detection).
#' @param rep.type Replicate type, chosen from bio (biological) and tec (technical).
#' @param stringency.threshold Set a threshold on p-values, where peaks with p-value lower than this threshold, are considered stringent. Default: 1e-8.
#' @param weak.threshold Set a threshold on p-values, such that peaks with p-value between this and stringency threshold, are considered weak peaks. Default: 1e-4.
#' @param gamma Set the combined stringency threshold. Peaks with combined p-value below this threshold are confirmed. Default: 1e-8.
#' @param alpha Set the threshold for Benjamini-Hochberg multiple testing correction. Default: 0.05.
#' @param min.overlap.num Set the minimum number of overlapping peaks required before MSPC combines their p-value. Default: 1.
#' @param multiple.intersections When multiple peaks from a sample overlap with a given peak,
#' this argument defines which of the peaks to be considered: the one with lowest p-value, or the one with highest p-value?
#' Chosen from Lowest and Highest. Default: Lowest.
#' @param parallelism.degree Set the number of parallel threads MSPC can utilize simultaneously when processing data. Default: 1.
#'
#' @return A dataframe contains all consensus peak.
#' @importFrom data.table fread
#' @importFrom magrittr %>%
#' @export
#'
#' @examples
#' library(holoReg)
#' peak.file <- system.file("extdata", "debchip_peaks.bed", package = "holoReg")
#' peak.df <- GetConsensusPeak(peak.file = peak.file)
GetConsensusPeak <- function(peak.file, peak.folder = NULL, mspc.path = NULL, rep.type = c("bio", "tec"), stringency.threshold = 1e-8,
                             weak.threshold = 1e-4, gamma = 1e-8, alpha = 0.05, min.overlap.num = 1,
                             multiple.intersections = c("Lowest", "Highest"), parallelism.degree = 1) {
  # check parameters
  rep.type <- match.arg(arg = rep.type)
  multiple.intersections <- match.arg(arg = multiple.intersections)
  # prepare input files
  if (!is.null(peak.folder)) {
    peak.file <- list.files(path = peak.folder, full.names = TRUE)
  }
  # check peak file number
  if (length(peak.file) < 1) {
    stop("Peak file number is less than or equal to one!")
  } else if (length(peak.file) == 1) {
    # read file directly, do not get consensus peaks
    # peak.df <- data.table::fread(file = peak.file) %>% as.data.frame()
    # peak.df <- CheckPeak(peak.df = peak.df, peak.file = peak.file)
    peak.df <- ReadFilePeak(file.path = peak.file, data.type = "peak")
    return(peak.df)
  } else {
    # peak file para
    input.para <- paste0("-i ", paste(peak.file, collapse = " -i "))
    # get mspc path
    if (is.null(mspc.path)) {
      # detect MSPC path
      mspc.path <- Sys.which("mspc")
      if (mspc.path == "") {
        stop("Can not find MSPC automatically, please specify the path!")
      }
    } else {
      mspc.path <- mspc.path
    }
    # get tmp folder
    out.folder <- tempdir()
    # full command
    mspc.cmd <- paste(
      mspc.path, input.para, "-r", rep.type, "-s", stringency.threshold,
      "-w", weak.threshold, "-g", gamma, "-a", alpha, "-c", min.overlap.num, "-m", multiple.intersections,
      "-d", parallelism.degree, "-o", out.folder
    )
    # change language information
    full.mspc.cmd <- paste0("export LC_ALL=en_US.UTF-8;", mspc.cmd)
    # run command
    message(paste("Calling MSPC: ", full.mspc.cmd))
    mspc.status <- system(full.mspc.cmd, intern = TRUE)
    mspc.status.code <- attr(mspc.status, "status")
    if (!is.null(mspc.status.code)) {
      stop("Run MSPC error!")
    }
    # obtain results
    if (!file.exists(file.path(out.folder, "ConsensusPeaks.bed"))) {
      out.base <- basename(out.folder)
      all.tmp.dirs <- sort(dir(path = dirname(out.folder), pattern = out.base, full.names = TRUE))
      out.folder <- all.tmp.dirs[length(all.tmp.dirs)]
    }
    consensus.peak.file <- file.path(out.folder, "ConsensusPeaks.bed")
    consensus.peak.df <- data.table::fread(file = consensus.peak.file) %>% as.data.frame()
    colnames(consensus.peak.df) <- c("chr", "start", "end", "name", "score")
    return(consensus.peak.df)
  }
}

# check and select the columns of peak.df
CheckPeak <- function(peak.df, peak.file) {
  peak.cols <- ncol(peak.df)
  valid.col.types <- c("character", "integer", "integer", "character", "numeric")
  if (peak.cols < 3) {
    stop("The peak.file (", peak.file, ") has less than 3 columns, please check!")
  } else if (peak.cols >= 5) {
    message("Use the first 5 columns of peak.file (", peak.file, ")!")
    peak.df <- peak.df[, 1:5]
    colnames(peak.df) <- c("chr", "start", "end", "name", "score")
    if (class(peak.df$chr) == "factor") {
      peak.df$chr <- as.character(peak.df$chr)
    }
    if (class(peak.df$start) == "numeric") {
      peak.df$start <- as.integer(peak.df$start)
    }
    if (class(peak.df$end) == "numeric") {
      peak.df$end <- as.integer(peak.df$end)
    }
    if (class(peak.df$score) == "integer") {
      peak.df$score <- as.numeric(peak.df$score)
    }
    # check data type
    peak.col.types <- sapply(peak.df, class)
    if (!all(peak.col.types == valid.col.types)) {
      stop("The data types of first 5 columns should be: ", paste(valid.col.types, collapse = ", "), ". Current data types: ", paste(peak.col.types, collapse = ", "))
    }
  } else {
    message("Use the first 3 columns of peak.file (", peak.file, ")!")
    peak.df <- peak.df[, 1:3]
    colnames(peak.df) <- c("chr", "start", "end")
    if (class(peak.df$chr) == "factor") {
      peak.df$chr <- as.character(peak.df$chr)
    }
    if (class(peak.df$start) == "numeric") {
      peak.df$start <- as.integer(peak.df$start)
    }
    if (class(peak.df$end) == "numeric") {
      peak.df$end <- as.integer(peak.df$end)
    }
    # check data type
    peak.col.types <- sapply(peak.df, class)
    if (!all(peak.col.types == valid.col.types[1:3])) {
      stop("The data types of first 3 columns should be: ", paste(valid.col.types[1:3], collapse = ", "), ". Current data types: ", paste(peak.col.types, collapse = ", "))
    }
  }
  return(peak.df)
}
