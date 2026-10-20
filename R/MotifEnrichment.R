#' Motif Discovery with MEMEChIP (de novo motif discovery) and HOMER (known motif enrichment/de novo motif discovery).
#'
#' @param genome Genome FASTA files (suitable for both HOMER and MEMEChIP) or pre-build genome info (e.g. mm10, suitable for HOMER).
#' @param peak.df Peaks or peak annotations. Can be obtained through \code{GetConsensusPeak}, \code{PeakAnno$df}.
#' \code{peak.df}, \code{diff.list}, and \code{inte.res} cannot be NULL at the same time. Default: NULL.
#' @param diff.list List contains daobj, all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required). Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' \code{peak.df}, \code{diff.list}, and \code{inte.res} cannot be NULL at the same time. Default: NULL.
#' @param inte.res Integration results. Can be obtained through \code{RNAbPeak}, \code{PeakbPeak}, \code{RNAbCA}.
#' \code{peak.df}, \code{diff.list}, and \code{inte.res} cannot be NULL at the same time. Default: NULL.
#' @param motif.key The type of integrated results ("Type" column in \code{inte.res}) or regulation (\code{diff.list}) of  to perform analysis.
#' Not required when \code{peak.df} is not NULL. Default: NULL.
#' @param peakbpeak Logical value, whether the \code{inte.res} is from \code{PeakPeak}. Default: FALSE.
#' @param rnabca Logical value, whether the \code{inte.res} is from \code{RNAbCA}. Default: FALSE.
#' @param peak.mode The source of peak-related data to perform integration, chosen from consensus (peak annotation) and diff (differential analysis).
#' Used when \code{inte.res} is not NULL and \code{rnabca} is FALSE. Default: consensus.
#' @param peak.col The peak column used. Used when \code{inte.res} is not NULL and \code{rnabca}/\code{peakbpeak} is TRUE. For \code{rnabca} is TRUE, valid values: Peak_ChIP, Peak_ATAC.
#' For \code{peakbpeak} is TRUE, valid values when \code{peak.mode} is "consensus": Peak1, Peak2, valid values when \code{peak.mode} is "diff": Peak1_Peak, Peak2_Peak. Default: NULL.
#' @param method Method to perform motif discovery, chosen from HOMER (\code{findMotifsGenome.pl}) and MEMEChIP (\code{meme-chip}). Default: HOMER.
#' @param method.path Path to \code{findMotifsGenome.pl} or \code{meme-chip}. Default: NULL (conduct automatic detection).
#' @param method.paras Parameters for \code{findMotifsGenome.pl} or \code{meme-chip}. Possible values: "-len 8,10,12 -size -100,50 -S 25" (\code{findMotifsGenome.pl}) and
#' "-minw 4 -meme-nmotifs 25 -meme-p 4" for \code{meme-chip}.
#' @param motif.db Known motif database (map the discovered motifs to this known motif database), should be in meme format. Used when \code{method} is MEMEChIP.
#' For multiple databases, use databaseA -db databaseB -db databaseC. Default: NULL (skip mapping).
#' @param bedtools.path Path to bedtools, required when \code{method} is MEMEChIP. Default: NULL (conduct automatic detection).
#' @param perl.lib.path Path to Perl modules (\code{PERL5LIB}), used when \code{method} is MEMEChIP. Default: NULL.
#' @param out.folder Folder to save motif discovery results. Default: NULL (current wording directory).
#' @param show.html Logical value, whether to show the results with pop-up window. Default: TRUE.
#'
#' @return Dataframe contains known motif enrichment results (\code{method} is HOMER) or motif discovery results (\code{method} is MEMEChIP).
#' @importFrom dplyr mutate select filter distinct case_when mutate_at vars
#' @importFrom tidyr separate drop_na
#' @importFrom utils write.table
#' @importFrom data.table fread
#' @importFrom purrr set_names
#' @importFrom tibble rownames_to_column
#' @importFrom magrittr %>%
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # # differential peaks
#' # upsig.homer =
#' #   MotifDiscovery(genome = "/path/to/fasta",
#' #                  diff.list = da.list, motif.key = "Up_regulated",
#' #                  method = "HOMER", method.path = "~/anaconda3/bin/findMotifsGenome.pl",
#' #                  method.paras = "-len 8,10,12 -size -100,50 -S 25", show.html = FALSE,
#' #                  out.folder = "/path/to/output")
#' # # peak set
#' # peakset.homer =
#' #   MotifDiscovery(genome = "/path/to/fasta",
#' #                  peak.df = peak.anno$df,
#' #                  method = "HOMER", method.path = "~/anaconda3/bin/findMotifsGenome.pl",
#' #                  method.paras = "-len 8,10,12 -size -100,50 -S 25", show.html = FALSE,
#' #                  out.folder = "/path/to/output")
#' # # integration results
#' # inte.homer =
#' #   MotifDiscovery(genome = "/path/to/fasta",
#' #                  inte.res = debchip.df, motif.key = "UPbPeak", peak.mode = "consensus",
#' #                  method = "HOMER", method.path = "~/anaconda3/bin/findMotifsGenome.pl",
#' #                  method.paras = "-len 8,10,12 -size -100,50 -S 25", show.html = FALSE,
#' #                  out.folder = "/path/to/output")
#' # # integration results (RNA-seq, ChIP-seq, and ATAC-seq)
#' # rnbca.homer =
#' #   MotifDiscovery(genome = "/path/to/fasta",
#' #                  inte.res = rna.chip.atac, motif.key = "DOWNbPeak", rnabca = TRUE,
#' #                  peak.col = "Peak_ChIP", peak.mode = "consensus",
#' #                  method = "HOMER", method.path = "~/anaconda3/bin/findMotifsGenome.pl",
#' #                  method.paras = "-len 8,10,12 -size -100,50 -S 25", show.html = FALSE,
#' #                  out.folder = "/path/to/output")
MotifDiscovery <- function(genome, peak.df = NULL, diff.list = NULL, inte.res = NULL, motif.key = NULL, peakbpeak = FALSE, rnabca = FALSE,
                           peak.mode = c("consensus", "diff"), peak.col = NULL, method = c("HOMER", "MEMEChIP"),
                           method.path = NULL, method.paras = NULL, motif.db = NULL, bedtools.path = NULL, perl.lib.path = NULL,
                           out.folder = NULL, show.html = TRUE) {
  # check parameters
  peak.mode <- match.arg(arg = peak.mode)
  method <- match.arg(arg = method)

  # prepare peak
  peak.ls <- PrepareMotifPeak(
    peak.df = peak.df, diff.list = diff.list, inte.res = inte.res, motif.key = motif.key,
    peakbpeak = peakbpeak, rnabca = rnabca,
    peak.mode = peak.mode, peak.col = peak.col
  )
  used.peak <- peak.ls$peak
  name <- peak.ls$name
  # run
  if (method == "HOMER") {
    motif.df <- RunHOMER(
      genome = genome, used.peak = used.peak, name = name,
      homer.path = method.path, homer.paras = method.paras, out.folder = out.folder, show.html = show.html
    )
  } else {
    motif.df <- RunMEMEChIP(
      genome = genome, used.peak = used.peak, name = name,
      meme.chip.path = method.path, meme.chip.paras = method.paras, motif.db = motif.db,
      bedtools.path = bedtools.path, perl.lib.path = perl.lib.path,
      out.folder = out.folder, show.html = show.html
    )
  }
  return(motif.df)
}

# run HOMER
RunHOMER <- function(genome, used.peak, name,
                     homer.path = NULL, homer.paras = "-len 8,10,12 -size -100,50 -S 25", out.folder = NULL, show.html = TRUE) {
  # prepare output folder
  if (is.null(out.folder)) {
    out.folder <- getwd()
  }
  if (!dir.exists(out.folder)) {
    message(out.folder, " does not exist, create automatically!")
    dir.create(out.folder, recursive = TRUE)
  }
  # get findMotifsGenome.pl path
  if (is.null(homer.path)) {
    # detect findMotifsGenome.pl path
    homer.path <- Sys.which("findMotifsGenome.pl")
    if (homer.path == "") {
      stop("Can not find findMotifsGenome.pl automatically, please specify the path!")
    }
  } else {
    homer.path <- homer.path
  }
  export.path <- paste0('export PATH="$PATH:', dirname(homer.path), '";')
  # write bed
  peak.bed.file <- file.path(out.folder, paste0("HOMER_", name, ".txt"))
  write.table(
    x = used.peak, file = peak.bed.file, quote = FALSE, sep = "\t",
    col.names = FALSE, row.names = FALSE
  )
  # command used
  peak.out.folder <- file.path(out.folder, paste0("HOMER_", name))
  peak.homer.motif.cmd <- paste(homer.path, peak.bed.file, genome, peak.out.folder, homer.paras)
  # add path
  peak.homer.motif.cmd <- paste0(export.path, peak.homer.motif.cmd)
  # run command
  message(paste("Calling findMotifsGenome.pl on", name, ":", peak.homer.motif.cmd))
  peak.homer.motif.status <- system(peak.homer.motif.cmd, intern = TRUE)
  peak.homer.motif.status.code <- attr(peak.homer.motif.status, "status")
  if (!is.null(peak.homer.motif.status.code)) {
    stop("Run findMotifsGenome.pl error!")
  }
  # read peak known motif
  peak.known.motif <- data.table::fread(file = file.path(peak.out.folder, "knownResults.txt"), sep = "\t") %>%
    as.data.frame()
  if (show.html) {
    # open result html
    browseURL(file.path(peak.out.folder, "knownResults.html"))
  }
  return(peak.known.motif)
}

# run meme-chip
RunMEMEChIP <- function(genome, used.peak, name,
                        meme.chip.path = NULL, meme.chip.paras = "-minw 4 -meme-nmotifs 25 -meme-p 4", motif.db = NULL,
                        bedtools.path = NULL, perl.lib.path = NULL,
                        out.folder = NULL, show.html = TRUE) {
  # prepare output folder
  if (is.null(out.folder)) {
    out.folder <- getwd()
  }
  if (!dir.exists(out.folder)) {
    message(out.folder, " does not exist, create automatically!")
    dir.create(out.folder, recursive = TRUE)
  }
  # prepare software path
  # get bedtools path
  if (is.null(bedtools.path)) {
    # detect bedtools path
    bedtools.path <- Sys.which("bedtools")
    if (bedtools.path == "") {
      stop("Can not find bedtools automatically, please specify the path!")
    }
  } else {
    bedtools.path <- bedtools.path
  }
  # get meme-chip path
  if (is.null(meme.chip.path)) {
    # detect meme-chip path
    meme.chip.path <- Sys.which("meme-chip")
    if (meme.chip.path == "") {
      stop("Can not find meme-chip automatically, please specify the path!")
    }
  } else {
    meme.chip.path <- meme.chip.path
  }
  export.path <- paste0('export PATH="', dirname(meme.chip.path), ':$PATH";')
  if (is.null(perl.lib.path)) {
    warning("The perl.lib.path is NULL, if an error related to loading Perl modules occurred, you can set this.")
  } else {
    export.path <- paste0(export.path, 'export PERL5LIB="', perl.lib.path, ':$PERL5LIB";')
  }
  # write region file
  peak.region.file <- file.path(out.folder, paste0("MEMEChIP_", name, ".txt"))
  write.table(x = used.peak, file = peak.region.file, quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)
  # extract region fasta
  peak.fasta.file <- file.path(out.folder, paste0("MEMEChIP_", name, ".fa"))
  # run bedtools command
  bedtools.cmd <- paste(bedtools.path, "getfasta -fi", genome, "-bed", peak.region.file, ">", peak.fasta.file)
  message(paste("Calling bedtools on", name, ":", bedtools.cmd))
  bedtools.cmd.status <- system(bedtools.cmd, intern = TRUE)
  bedtools.cmd.status.code <- attr(bedtools.cmd.status, "status")
  if (!is.null(bedtools.cmd.status.code)) {
    stop("Run bedtools faidx error!")
  }
  # command used
  meme.chip.cmd <- paste(meme.chip.path, "-oc", file.path(out.folder, paste0("MEMEChIP_", name)), meme.chip.paras)
  if (is.null(motif.db) && (!grepl(pattern = "-db", x = meme.chip.paras))) {
    warning("The motif.db is NULL and meme.chip.paras does not contain -db, mapping motifs against a known motif database will not be performed!")
  } else if (!grepl(pattern = "-db", x = meme.chip.paras)) {
    meme.chip.cmd <- paste(meme.chip.cmd, "-db", motif.db)
  }
  if (!grepl(pattern = "-dna", x = meme.chip.paras)) {
    meme.chip.cmd <- paste(meme.chip.cmd, "-dna")
  }
  meme.chip.cmd <- paste(meme.chip.cmd, peak.fasta.file)
  # add path
  meme.chip.cmd <- paste0(export.path, meme.chip.cmd)
  # run meme-chip
  message(paste("Calling meme-chip on", name, ":", meme.chip.cmd))
  meme.chip.cmd.status <- system(meme.chip.cmd, intern = TRUE)
  meme.chip.cmd.status.code <- attr(meme.chip.cmd.status, "status")
  if (!is.null(meme.chip.cmd.status.code)) {
    stop("Run meme-chip error!")
  }
  if (show.html) {
    # open result html
    browseURL(file.path(out.folder, paste0("MEMEChIP_", name), "meme-chip.html"))
  }
  # read peak motif
  motif.summary.file <- file.path(out.folder, paste0("MEMEChIP_", name), "summary.tsv")
  if (file.exists(motif.summary.file)) {
    motif.df <- suppressWarnings(data.table::fread(file = motif.summary.file, sep = "\t")) %>%
      as.data.frame()
    return(motif.df)
  } else {
    warning(motif.summary.file, " is not available, return NULL.")
    return(NULL)
  }
}

PrepareMotifPeak <- function(peak.df = NULL, diff.list = NULL, inte.res = NULL, motif.key = NULL, peakbpeak = FALSE, rnabca = FALSE,
                             peak.mode = c("consensus", "diff"), peak.col = NULL) {
  # prepare peak
  if (is.null(peak.df) && is.null(inte.res) && is.null(diff.list)) {
    stop("Please provide one of peak.df, diff.list and inte.res!")
  }
  if (!is.null(peak.df)) {
    message("Run motif discovery on consensus peaks (output by GetConsensusPeak/PeakAnno$df)!")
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
    used.peak <- peak.df %>%
      dplyr::mutate(Peak = paste(chr, paste(start, end, sep = "-"), sep = ":")) %>%
      dplyr::select(Peak) %>%
      dplyr::distinct()
    name.tag <- "consensus"
  } else if (!is.null(diff.list)) {
    message("Run motif discovery on differential peaks!")
    # check required data and paras
    CheckDataParas(
      da.list = diff.list, rd = c("AllResults", "paras"),
      rp = c("signif", "signif.threshold", "l2fc.threshold"), name = "diff.list"
    )
    # prepare the input
    diff.peak <- diff.list$AllResults %>% as.data.frame()
    signif <- diff.list$paras$signif
    signif.threshold <- diff.list$paras$signif.threshold
    l2fc.threshold <- diff.list$paras$l2fc.threshold
    # prepare used dataframe
    diff.peak.df <- PrepareDEPlot(
      deres = diff.peak, signif = signif, signif.threshold = signif.threshold,
      l2fc.threshold = l2fc.threshold, label.key = NULL
    )
    # check motif.key
    if (is.null(motif.key)) {
      stop("Please provide motif.key, valid values: ", paste(as.character(unique(diff.peak.df$regulation)), collapse = ", "))
    }
    CheckColumns(diff.peak.df, c("regulation"))
    if (!motif.key %in% as.character(unique(diff.peak.df$regulation))) {
      stop("The motif.key: ", motif.key, " you provided is not valid, valid values: ", paste(as.character(unique(diff.peak.df$regulation)), collapse = ", "))
    }
    # get used peak
    used.peak <- diff.peak.df %>%
      dplyr::filter(regulation == motif.key) %>%
      dplyr::select(Gene) %>%
      dplyr::filter(!is.na(Gene)) %>%
      tidyr::separate(col = Gene, into = c("Peak", "Peak_Gene", "Peak_Type"), sep = "\\|") %>%
      dplyr::select(Peak) %>%
      dplyr::distinct()
    name.tag <- paste("diff", motif.key, sep = "_")
  } else if (!is.null(inte.res)) {
    # check motif.key
    if (is.null(motif.key)) {
      stop("Please provide motif.key, valid values: ", paste(as.character(unique(inte.res$Type)), collapse = ", "))
    }
    if (isTRUE(peakbpeak)) {
      if (peak.mode == "consensus") {
        message("Run motif discovery on integration results (PeakbPeak consensus mode)!")
        if (is.null(peak.col)) {
          stop("The peakbpeak is TRUE, please provide peak.col, valid values: Peak1, Peak2.")
        } else if (!peak.col %in% c("Peak1", "Peak2")) {
          stop("The peak.col: ", peak.col, " you provided is not valid, valid values: : Peak1, Peak2.")
        }
        CheckColumns(inte.res, c("Type", "Peak1", "Peak2"))
      } else if (peak.mode == "diff") {
        message("Run motif discovery on integration results (PeakbPeak diff mode)!")
        if (is.null(peak.col)) {
          stop("The peakbpeak is TRUE, please provide peak.col, valid values: Peak1_Peak, Peak2_Peak.")
        } else if (!peak.col %in% c("Peak1_Peak", "Peak2_Peak")) {
          stop("The peak.col: ", peak.col, " you provided is not valid, valid values: : Peak1_Peak, Peak2_Peak.")
        }
        CheckColumns(inte.res, c("Type", "Peak1_Peak", "Peak2_Peak"))
      }
      used.peak <- inte.res %>%
        dplyr::filter(Type == motif.key) %>%
        dplyr::select(peak.col) %>%
        purrr::set_names(c("Gene")) %>%
        dplyr::filter(!is.na(Gene)) %>%
        tidyr::separate(col = Gene, into = c("Peak", "Peak_Gene", "Peak_Type"), sep = "\\|") %>%
        dplyr::select(Peak) %>%
        dplyr::distinct()
      name.tag <- paste("PeakbPeak", peak.mode, motif.key, peak.col, sep = "_")
    } else if (isTRUE(rnabca)) {
      message("Run motif discovery on integration results (RNAbCA)!")
      CheckColumns(inte.res, c("Type", "Peak_ChIP", "Peak_ATAC"))
      if (is.null(peak.col)) {
        stop("The rnabca is TRUE, please provide peak.col, valid values: Peak_ChIP, Peak_ATAC.")
      } else if (!peak.col %in% c("Peak_ChIP", "Peak_ATAC")) {
        stop("The peak.col: ", peak.col, " you provided is not valid, valid values: : Peak_ChIP, Peak_ATAC.")
      }
      used.peak <- inte.res %>%
        dplyr::filter(Type == motif.key) %>%
        dplyr::select(peak.col) %>%
        purrr::set_names(c("Peak")) %>%
        dplyr::filter(!is.na(Peak)) %>%
        dplyr::distinct()
      name.tag <- paste("RNAbCA", motif.key, peak.col, sep = "_")
    } else {
      if (peak.mode == "consensus") {
        message("Run motif discovery on integration results (consensus mode)!")
        CheckColumns(inte.res, c("Type", "Peak"))
        used.peak <- inte.res %>%
          dplyr::filter(Type == motif.key) %>%
          dplyr::filter(!is.na(Peak)) %>%
          dplyr::select(Peak) %>%
          dplyr::distinct()
      } else if (peak.mode == "diff") {
        message("Run motif discovery on integration results (diff mode)!")
        CheckColumns(inte.res, c("Type", "Peak_Peak"))
        used.peak <- inte.res %>%
          dplyr::filter(Type == motif.key) %>%
          dplyr::filter(!is.na(Peak_Peak)) %>%
          dplyr::select(Peak_Peak) %>%
          tidyr::separate(col = Peak_Peak, into = c("Peak", "Peak_Gene", "Peak_Type"), sep = "\\|") %>%
          dplyr::select(Peak) %>%
          dplyr::distinct()
      }
      name.tag <- paste("RNAbPeak", peak.mode, motif.key, sep = "_")
    }
  }
  used.peak.final <- used.peak %>%
    dplyr::mutate(name = Peak) %>%
    tidyr::separate(col = Peak, into = c("seqnames", "region"), sep = ":") %>%
    tidyr::separate(col = region, into = c("start", "end"), sep = "-") %>%
    dplyr::select(c("seqnames", "start", "end", "name"))
  return(list(peak = used.peak.final, name = name.tag))
}

#' Compare a Motif Set with Another Motif Set.
#'
#' @param source.motif Motif file (source) in meme format.
#' @param target.motif Motif file (target) in meme format.
#' @param tomtom.path The path to MEME's \code{tomtom}. Default: NULL (conduct automatic detection).
#' @param tomtom.paras Parameter for MEME's \code{tomtom}. Default: "-no-ssc -min-overlap 5 -dist pearson -evalue -thresh 10.0".
#' @param out.folder Output folder. Default: NULL (current working directory).
#' @param show.html Logical value, whether to show the results with pop-up window. Default: TRUE.
#'
#' @return Dataframe contains motif mapping results.
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # compare.df =
#' #   MotifComparison(source.motif = "/path/to/combined.meme",
#' #                   target.motif = "/path/to/YEASTRACT_20130918.meme",
#' #                   tomtom.path = "~/data/software/meme-5.5.2/bin/tomtom",
#' #                   tomtom.paras = "-no-ssc -min-overlap 5 -dist pearson -evalue -thresh 10.0",
#' #                   out.folder = "/path/to/output", show.html = FALSE)
MotifComparison <- function(source.motif, target.motif, tomtom.path = NULL,
                            tomtom.paras = "-no-ssc -min-overlap 5 -dist pearson -evalue -thresh 10.0",
                            out.folder = NULL, show.html = TRUE) {
  # get tomtom path
  if (is.null(tomtom.path)) {
    # detect tomtom path
    tomtom.path <- Sys.which("tomtom")
    if (tomtom.path == "") {
      stop("Can not find tomtom automatically, please specify the path!")
    }
  } else {
    tomtom.path <- tomtom.path
  }
  # prepare output folder
  if (is.null(out.folder)) {
    out.folder <- getwd()
  }
  if (!dir.exists(out.folder)) {
    message(out.folder, " does not exist, create automatically!")
    dir.create(out.folder, recursive = TRUE)
  }
  # run tomtom
  tomtom.cmd <- paste(tomtom.path, "-oc", file.path(out.folder, "tomtom"), tomtom.paras, source.motif, target.motif)
  message(paste("Calling tomtom:", tomtom.cmd))
  tomtom.cmd.status <- system(tomtom.cmd, intern = TRUE)
  tomtom.cmd.status.code <- attr(tomtom.cmd.status, "status")
  if (!is.null(tomtom.cmd.status.code)) {
    stop("Run tomtom error!")
  }
  tomtom.res <- utils::read.table(file = file.path(out.folder, "tomtom", "tomtom.tsv"), header = TRUE)
  if (show.html) {
    # open result html
    browseURL(file.path(out.folder, "tomtom", "tomtom.html"))
  }
  return(tomtom.res)
}
