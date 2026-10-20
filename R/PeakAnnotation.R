# get txdb and orgdb for species
GetSpeciesAnno <- function(species) {
  spe_names <- c(
    "Human", "Mouse", "Rat", "Fly", "Arabidopsis", "Yeast", "Zebrafish", "Worm", "Bovine", "Pig", "Chicken", "Rhesus",
    "Canine", "Xenopus", "Anopheles", "Chimp", "E coli strain Sakai", "Myxococcus xanthus DK 1622"
  )
  # Genome wide annotation
  spe_db <- c(
    "org.Hs.eg.db", "org.Mm.eg.db", "org.Rn.eg.db", "org.Dm.eg.db", "org.At.tair.db", "org.Sc.sgd.db", "org.Dr.eg.db", "org.Ce.eg.db", "org.Bt.eg.db", "org.Ss.eg.db",
    "org.Gg.eg.db", "org.Mmu.eg.db", "org.Cf.eg.db", "org.Xl.eg.db", "org.Ag.eg.db", "org.Pt.eg.db", "org.EcSakai.eg.db", "org.Mxanthus.db"
  )
  # KEGG organism
  spe_organ <- c("hsa", "mmu", "rno", "dme", "ath", "sce", "dre", "cel", "bta", "ssc", "gga", "mcc", "cfa", "xla", "aga", "ptr", "ecs", "mxa")
  # txdb
  spe_txdb <- c(
    "TxDb.Hsapiens.UCSC.hg38.knownGene", "TxDb.Mmusculus.UCSC.mm10.knownGene", "TxDb.Rnorvegicus.UCSC.rn6.refGene",
    "TxDb.Dmelanogaster.UCSC.dm6.ensGene", "TxDb.Athaliana.BioMart.plantsmart28", "TxDb.Scerevisiae.UCSC.sacCer3.sgdGene",
    "TxDb.Drerio.UCSC.danRer11.refGene", "TxDb.Celegans.UCSC.ce11.refGene", "TxDb.Btaurus.UCSC.bosTau9.refGene",
    "TxDb.Sscrofa.UCSC.susScr11.refGene", "TxDb.Ggallus.UCSC.galGal6.refGene", "TxDb.Mmulatta.UCSC.rheMac10.refGene",
    "TxDb.Cfamiliaris.UCSC.canFam3.refGene", "", "", "TxDb.Ptroglodytes.UCSC.panTro6.refGene", "", ""
  )
  names(spe_db) <- spe_names
  names(spe_organ) <- spe_names
  names(spe_txdb) <- spe_names
  species_info <- list(
    OrgDb = as.character(spe_db[species]),
    Organism = as.character(spe_organ[species]),
    txdb = as.character(spe_txdb[species])
  )
  return(species_info)
}

#' Visualize Peak Binding Profile.
#'
#' @param peak.df Dataframe contains all peaks. Can be obtained through \code{GetConsensusPeak}.
#' @param org.anno.list List contains TxDb. Can be obtained through \code{PrepareOrgAnno}.
#' @param weight.col The column name of weight. Parameter of \code{\link{peakHeatmap}},
#' \code{\link{plotAvgProf2}}, \code{\link{plotPeakProf2}}. Default: NULL.
#' @param up.dist The upstream distance from the TSS. Default: 3000bp.
#' @param down.dist The downstream distance from the TSS. Default: 3000bp.
#' @param color The color/palette used for heatmap. Parameter of \code{\link{peakHeatmap}}. Default: red.
#' @param conf The confidence interval. Parameter of \code{\link{plotAvgProf2}}, \code{\link{plotPeakProf2}}. Default: 0.95.
#' @param up.rel The percentage of total length of body regions used as upstream distance from the TSS.
#' Parameter of \code{\link{plotPeakProf2}}. When set NULL, use \code{up.dist}. Default: 0.2.
#' @param down.rel The percentage of total length of body regions used as downstream distance from the TSS.
#' Parameter of \code{\link{plotPeakProf2}}. When set NULL, use \code{down.dist}. Default: 0.2.
#' @param by One of gene, transcript, exon, intron, 3UTR, 5UTR. Parameter of \code{\link{plotPeakProf2}}. Default: gene.
#' @param region.type One of start_site, end_site, body. Parameter of \code{\link{plotPeakProf2}}. Default: start_site.
#' @param nbin The bin number. Parameter of \code{\link{plotPeakProf2}}. Default: NULL.
#'
#' @return List contains all profile plots.
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @importFrom ggplotify as.ggplot
#' @importFrom ChIPseeker peakHeatmap plotAvgProf2 plotPeakProf2
#' @importFrom methods formalArgs
#' @importFrom ggplot2 ggplot theme_void geom_text aes xlab
#' @export
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotation list
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
#' peak.file <- system.file("extdata", "debchip_peaks.bed", package = "DEbPeak")
#' peak.df <- GetConsensusPeak(peak.file = peak.file)
#' peak.profile <- PeakProfile(peak.df, org.anno.list = mmu.anno.list, by = "gene", region.type = "body", nbin = 800)
PeakProfile <- function(peak.df, org.anno.list, weight.col = NULL, up.dist = 3000, down.dist = 3000,
                        color = "red", conf = 0.95, up.rel = 0.2, down.rel = 0.2, by = c("gene", "transcript", "exon", "intron", "3UTR", "5UTR"),
                        region.type = c("start_site", "end_site", "body"), nbin = NULL) {
  # check parameters
  by <- match.arg(arg = by)
  region.type <- match.arg(arg = region.type)

  # prepare org db
  org.anno.names <- names(org.anno.list)
  if (!"TxDb" %in% org.anno.names) {
    stop("The required TxDb is not in org.anno.list, please check (use PrepareOrgAnno to generate org.anno.list)!")
  }

  # preare peak information used
  # notice that the output file of MSPC is in bed format
  peak.gr <- GenomicRanges::makeGRangesFromDataFrame(
    df = peak.df, keep.extra.columns = TRUE, ignore.strand = TRUE,
    # seqnames.field = "chr", start.field = "start", end.field = "stop",
    starts.in.df.are.0based = TRUE
  )

  # create heatmap plot
  # check parameters for peakHeatmap
  peakHeatmap.paras <- methods::formalArgs(ChIPseeker::peakHeatmap)
  if (all(c("palette", "by", "type", "nbin") %in% peakHeatmap.paras)) {
    peak.heatmap <- ChIPseeker::peakHeatmap(
      peak = peak.gr, weightCol = weight.col,
      TxDb = org.anno.list$TxDb, upstream = up.dist, downstream = down.dist,
      title = "Heatmap of Peak binding to TSS regions", palette = color,
      by = by, type = region.type, nbin = nbin
    )
  } else if ("color" %in% peakHeatmap.paras) {
    # https://github.com/YuLab-SMU/ChIPseeker/commit/0f4acc78e8c72011745b2942eab66e3b7a3cb732
    # by="gene", type="start_site"
    peak.heatmap <- ggplotify::as.ggplot(function() {
      ChIPseeker::peakHeatmap(
        peak = peak.gr, weightCol = weight.col,
        TxDb = org.anno.list$TxDb, upstream = up.dist, downstream = down.dist,
        title = "Heatmap of Peak binding to TSS regions", color = color
      )
    })
  } else {
    warning("The color and palette/by/type are not valid parameters for ChIPseeker::peakHeatmap, skip creating heatmap!")
    peak.heatmap <-
      ggplot() +
      theme_void() +
      geom_text(aes(0, 0, label = "N/A")) +
      xlab(NULL)
  }

  # create Average Profile
  avg.profile.plot <- ChIPseeker::plotAvgProf2(peak.gr,
    TxDb = org.anno.list$TxDb, upstream = up.dist, downstream = down.dist,
    conf = conf, weightCol = weight.col,
    xlab = "Genomic Region (5'->3')", ylab = "Read Count Frequency"
  )
  # Profile of ChIP peaks binding to body regions
  if (is.null(up.rel) | is.null(down.rel)) {
    peak.type.profile <- ChIPseeker::plotPeakProf2(
      peak = peak.gr, upstream = up.dist, downstream = down.dist, conf = conf,
      weightCol = weight.col, by = by, type = region.type, nbin = nbin,
      TxDb = org.anno.list$TxDb
    )
  } else if (up.rel <= 1 & up.rel > 0 & down.rel > 0 & down.rel <= 1) {
    peak.type.profile <- ChIPseeker::plotPeakProf2(
      peak = peak.gr, upstream = rel(up.rel), downstream = rel(down.rel), conf = conf,
      weightCol = weight.col, by = by, type = region.type, nbin = nbin,
      TxDb = org.anno.list$TxDb
    )
  }

  # merge plot
  # profile.plot <- cowplot::plot_grid(peak.heatmap, cowplot::plot_grid(avg.profile.plot, peak.type.profile, ncol = 1))
  plot.list <- list(
    peak.heatmap = peak.heatmap,
    avg.profile.plot = avg.profile.plot, peak.type.profile = peak.type.profile
  )
  return(plot.list)
}

#' Peak Annotation.
#'
#' @param peak.df Dataframe contains all peaks. Can be obtained through \code{GetConsensusPeak}.
#' @param org.anno.list List contains TxDb. Can be obtained through \code{PrepareOrgAnno}.
#' @param up.dist The upstream distance from the TSS. Default: 3000bp.
#' @param down.dist The downstream distance from the TSS. Default: 3000bp.
#' @param peak.seqstyle The seqlevels style of \code{peak.df$chr}. Default: NULL (automatic identification).
#' @param txdb.seqstyle The seqlevels style of \code{org.anno.list$TxDb}. Default: NULL (automatic identification).
#' @param ... Parameters for \code{\link{annotatePeak}}.
#'
#' @return List contains peak annotation dataframe and plots.
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @importFrom GenomeInfoDb seqlevels seqlevelsStyle keepSeqlevels
#' @importFrom ChIPseeker annotatePeak plotAnnoPie upsetplot plotDistToTSS
#' @export
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotation list
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
#' peak.file <- system.file("extdata", "debchip_peaks.bed", package = "DEbPeak")
#' peak.df <- GetConsensusPeak(peak.file = peak.file)
#' peak.profile <- PeakProfile(peak.df, org.anno.list = mmu.anno.list, by = "gene", region.type = "body", nbin = 800)
#' peak.anno <- PeakAnno(
#'   peak.df = peak.df, org.anno.list = mmu.anno.list,
#'   up.dist = 20000, down.dist = 20000
#' )
#' # gene ID conversion
#' peak.anno.df <- IDConversion(df = peak.anno$df, gene.type = "ENTREZID", gene.key = "geneId", org.anno.list = mmu.anno.list, sort.key = NULL)
PeakAnno <- function(peak.df, org.anno.list, up.dist = 3000, down.dist = 3000, peak.seqstyle = NULL, txdb.seqstyle = NULL, ...) {
  # prepare org.db and txdb
  org.anno.names <- names(org.anno.list)
  if (!"TxDb" %in% org.anno.names) {
    stop("The required OrgDB is not in org.anno.list. You can use PrepareOrgAnno to generate org.anno.list!")
  }
  txdb.obj <- org.anno.list$TxDb

  # process sequence level: change seq levels
  peak.seqs <- unique(as.character(peak.df$chr))
  peak.seqstyle <- ifelse(is.null(peak.seqstyle), GenomeInfoDb::seqlevelsStyle(peak.seqs)[1], peak.seqstyle)
  txdb.seqstyle <- ifelse(is.null(txdb.seqstyle), GenomeInfoDb::seqlevelsStyle(txdb.obj)[1], txdb.seqstyle)
  if (peak.seqstyle != txdb.seqstyle) {
    message("The sequence style is different between TxDb and peak.df! Change TxDb sequence style.")
    GenomeInfoDb::seqlevelsStyle(txdb.obj) <- peak.seqstyle
  }
  # filter peak and txdb
  txdb.seqs <- GenomeInfoDb::seqlevels(txdb.obj)
  common.seqs <- intersect(peak.seqs, txdb.seqs)
  peak.uniq.seqs <- setdiff(peak.seqs, common.seqs)
  if (length(peak.uniq.seqs) > 0) {
    message("Remove peaks in peak.df with chr(s): ", paste(peak.uniq.seqs, collapse = ", "))
    peak.df <- peak.df[peak.df$chr %in% common.seqs, ]
  }
  txdb.uniq.seqs <- setdiff(txdb.seqs, common.seqs)
  if (length(txdb.uniq.seqs) > 0) {
    # to avoid Unable to find an inherited method for function 'NSBS' for signature '"SortedByQueryHits"'
    txdb.obj <- keepSeqlevels(x = txdb.obj, value = common.seqs)
  }

  # preare peak information used
  # notice that the output file of MSPC is in bed format
  peak.gr <- GenomicRanges::makeGRangesFromDataFrame(
    df = peak.df, keep.extra.columns = TRUE, ignore.strand = TRUE,
    # seqnames.field = "chr", start.field = "start", end.field = "stop",
    starts.in.df.are.0based = TRUE
  )
  peak.anno <- ChIPseeker::annotatePeak(peak.gr,
    tssRegion = c(-up.dist, down.dist),
    TxDb = txdb.obj, annoDb = NULL, ...
  )

  # anno dataframe
  anno.df <- data.frame(peak.anno@anno)
  # modify annotaion
  anno.df$anno <- gsub(pattern = "[[:space:]]+\\(.*\\)", replacement = "", x = anno.df$annotation)

  # plot
  # anno.pie <- ggplotify::as.ggplot(function() ChIPseeker::plotAnnoPie(peak.anno))
  anno.pie <- PeakAnnoPie(peak.anno)
  anno.upset <- ChIPseeker::upsetplot(peak.anno)
  anno.distribution <- ChIPseeker::plotDistToTSS(peak.anno, title = "Distribution of binding loci relative to TSS")
  # merge plots
  # anno.plots <- patchwork::wrap_plots(anno.pie, anno.distribution, anno.upset, ncol = 1, heights = c(1,0.2,1), guides = "keep")

  # get return results
  anno.res <- list(
    anno.obj = peak.anno, df = anno.df, plots = list(pie = anno.pie, distribution = anno.distribution, upset = anno.upset)
  )
  return(anno.res)
}

#' Visualize Peak Annotation Results with Pie Plot.
#'
#' @param peak.obj Peak annotation object. Can be obtained through \code{PeakAnno}.
#' @param ... Parameters for \code{\link{ggpie}}.
#'
#' @return A ggplot2 object.
#' @importFrom ggpie ggpie
#' @export
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotation list
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
#' peak.file <- system.file("extdata", "debchip_peaks.bed", package = "DEbPeak")
#' peak.df <- GetConsensusPeak(peak.file = peak.file)
#' peak.profile <- PeakProfile(peak.df, org.anno.list = mmu.anno.list, by = "gene", region.type = "body", nbin = 800)
#' peak.anno <- PeakAnno(
#'   peak.df = peak.df, org.anno.list = mmu.anno.list,
#'   up.dist = 20000, down.dist = 20000
#' )
#' PeakAnnoPie(peak.anno$anno.obj)
PeakAnnoPie <- function(peak.obj, ...) {
  freq.stat <- peak.obj@annoStat
  colnames(freq.stat) <- c("group", "count")
  freq.stat$count <- round(freq.stat$count, 2)
  pie.plot <- ggpie::ggpie(
    data = freq.stat, count_type = "count", label_pos = "out",
    label_type = "horizon", label_info = "ratio", ...
  ) +
    theme(legend.title = element_blank())
  return(pie.plot)
}

#' Generate Reads Profile with deepTools.
#'
#' @param bw.folder Folder contains bigWig files.
#' @param org.anno.list List contains TxDb. Can be obtained through \code{PrepareOrgAnno}.
#' @param up.dist The upstream distance from the TSS. Default: 3000bp.
#' @param down.dist The downstream distance from the TSS. Default: 3000bp.
#' @param compute.matrix.paras Parameters for deepTools \code{computeMatrix}. Default: "-p 2".
#' @param plot.heatmap.paras Parameters for deepTools \code{plotHeatmap}. Default: "--whatToShow 'heatmap and colorbar'".
#' @param deeptools.path Path contains \code{computeMatrix} and \code{plotHeatmap}. Default: NULL (conduct automatic detection).
#' @param out.folder Output folder. Default: NULL (current working directory).
#' @param out.format Output heatmap format. Choose from pdf, png, eps and svg. Default: pdf.
#'
#' @return NULL.
#' @importFrom GenomicFeatures transcripts
#' @importFrom GenomicRanges resize
#' @importFrom magrittr %>%
#' @importFrom dplyr arrange
#' @importFrom utils write.table
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
#' # ReadProfile(bw.folder = path/to/bigWigs, org.anno.list = mmu.anno.list, deeptools.path = "~/anaconda3/bin")
ReadProfile <- function(bw.folder, org.anno.list, up.dist = 3000, down.dist = 3000,
                        compute.matrix.paras = "-p 2", plot.heatmap.paras = "--whatToShow 'heatmap and colorbar'",
                        deeptools.path = NULL, out.folder = NULL, out.format = c("pdf", "png", "eps", "svg")) {
  # check parameters
  out.format <- match.arg(arg = out.format)
  # prepare bw files
  bw.files <- list.files(path = bw.folder, pattern = "bw$|bigwig$", full.names = TRUE, ignore.case = TRUE)
  if (length(bw.files) == 0) {
    stop("There is no bigWig files available!")
  }
  # prepare output folder
  if (is.null(out.folder)) {
    out.folder <- getwd()
  }
  if (!dir.exists(out.folder)) {
    message(out.folder, " does not exist, create automatically!")
    dir.create(out.folder, recursive = TRUE)
  }

  # prepare txdb
  org.anno.names <- names(org.anno.list)
  if (!"TxDb" %in% org.anno.names) {
    stop("The required TxDb is not in org.anno.list, please check (use PrepareOrgAnno to generate org.anno.list)!")
  }
  txdb.obj <- org.anno.list$TxDb

  # # extract all transcripts
  # tx.gr <- GenomicFeatures::transcripts(txdb.obj, columns = c("tx_id", "tx_name", "gene_id"), filter = NULL, use.names = FALSE)
  # tx.df <- as.data.frame(tx.gr)
  # # extract tss region
  # plus.tx.df <- tx.df[tx.df$strand == "+", ]
  # minus.tx.df <- tx.df[tx.df$strand == "-", ]
  # plus.tx.df$end <- plus.tx.df$start
  # # convert to 0-based
  # plus.tx.df$start <- plus.tx.df$start - 1
  # minus.tx.df$start <- minus.tx.df$end
  # # convert to 0-based
  # minus.tx.df$start <- minus.tx.df$start - 1
  # # tss dataframe
  # tss.df <- rbind(plus.tx.df, minus.tx.df) %>%
  #   as.data.frame() %>%
  #   dplyr::arrange(seqnames, start)
  # tss.df$score <- "."
  # tss.df <- tss.df[c(1, 2, 3, 7, 9, 5)]
  tss.df <- GenomicRanges::resize(GenomicFeatures::transcripts(txdb.obj, columns = c("tx_id", "tx_name", "gene_id"), filter = NULL, use.names = FALSE), width = 1, fix = "start") %>%
    as.data.frame() %>%
    dplyr::arrange(seqnames, start)
  tss.df$start <- tss.df$start - 1
  tss.df$score <- "."
  tss.df <- tss.df[c(1, 2, 3, 7, 9, 5)]
  # write to tmp file
  tss.file <- tempfile(pattern = "deeptools_tss_", tmpdir = tempdir(), fileext = ".bed")
  utils::write.table(x = tss.df, file = tss.file, quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
  # get deeptools path
  if (is.null(deeptools.path)) {
    # detect computeMatrix path
    computeMatrix.path <- Sys.which("computeMatrix")
    if (computeMatrix.path == "") {
      stop("Can not find computeMatrix automatically, please specify the path!")
    }
    # detect plotHeatmap path
    plotHeatmap.path <- Sys.which("plotHeatmap")
    if (plotHeatmap.path == "") {
      stop("Can not find plotHeatmap automatically, please specify the path!")
    }
  } else {
    computeMatrix.path <- file.path(deeptools.path, "computeMatrix")
    plotHeatmap.path <- file.path(deeptools.path, "plotHeatmap")
  }
  # prepare computeMatrix cmd
  matrix.file <- file.path(out.folder, "matrix_tss.gz")
  computeMatrix.cmd <- paste(
    computeMatrix.path, "reference-point --referencePoint TSS", "-b", up.dist, "-a", down.dist,
    "-R", tss.file, "--skipZeros --missingDataAsZero", "-S", paste0(bw.files, collapse = " "), "-o", matrix.file, compute.matrix.paras
  )
  # run computeMatrix command
  message(paste("Running computeMatrix: ", computeMatrix.cmd))
  computeMatrix.status <- system(computeMatrix.cmd, intern = TRUE)
  computeMatrix.status.code <- attr(computeMatrix.status, "status")
  if (!is.null(computeMatrix.status.code)) {
    stop("Run computeMatrix error!")
  }
  # prepare plotHeatmap cmd
  heatmap.file <- file.path(out.folder, paste0("matrix_tss.", out.format))
  plotHeatmap.cmd <- paste(
    plotHeatmap.path, "-m", matrix.file, "-out", heatmap.file, plot.heatmap.paras
  )
  # run plotHeatmap command
  message(paste("Running plotHeatmap: ", plotHeatmap.cmd))
  plotHeatmap.status <- system(plotHeatmap.cmd, intern = TRUE)
  plotHeatmap.status.code <- attr(plotHeatmap.status, "status")
  if (!is.null(plotHeatmap.status.code)) {
    stop("Run plotHeatmap error!")
  }
}
