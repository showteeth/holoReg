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
#' Default: NULL (skip mapping).
#' @param samtools.path Path to samtools (the version should >=1.9), required when \code{method} is MEMEChIP. Default: NULL (conduct automatic detection).
#' @param out.folder Folder to save motif discovery results. Default: NULL (current wording directory).
#' @param show.html Logical value, whether to show the results with pop-up window. Default: TRUE.
#'
#' @return Dataframe contains known motif enrichment results (\code{method} is HOMER) or NULL (\code{method} is MEMEChIP).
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
MotifDiscovery <- function(genome, peak.df = NULL, diff.list = NULL, inte.res = NULL, motif.key = NULL, peakbpeak = FALSE, rnabca = FALSE,
                           peak.mode = c("consensus", "diff"), peak.col = NULL, method = c("HOMER", "MEMEChIP"),
                           method.path = NULL, method.paras = NULL, motif.db = NULL, samtools.path = NULL,
                           out.folder = NULL, show.html = TRUE) {
  # check prameters
  peak.mode <- match.arg(arg = peak.mode)
  method <- match.arg(arg = method)

  # prepare tools path
  if (method == "HOMER") {
    motif.df <- RunHOMER(
      genome = genome, peak.df = peak.df, diff.list = diff.list, inte.res = inte.res,
      motif.key = motif.key, peakbpeak = peakbpeak, rnabca = rnabca, peak.mode = peak.mode, peak.col = peak.col,
      homer.path = method.path, homer.paras = method.paras, out.folder = out.folder, show.html = show.html
    )
  } else {
    motif.df <- RunMEMEChIP(
      genome = genome, peak.df = peak.df, diff.list = diff.list, inte.res = inte.res,
      motif.key = motif.key, peakbpeak = peakbpeak, rnabca = rnabca, peak.mode = peak.mode, peak.col = peak.col,
      meme.chip.path = method.path, meme.chip.paras = method.paras, motif.db = motif.db, samtools.path = samtools.path,
      out.folder = out.folder, show.html = show.html
    )
  }
  return(motif.df)
}

RunHOMER <- function(genome, peak.df = NULL, diff.list = NULL, inte.res = NULL,
                     motif.key = NULL, peakbpeak = FALSE, rnabca = FALSE, peak.mode = c("consensus", "diff"), peak.col = NULL,
                     homer.path = NULL, homer.paras = "-len 8,10,12 -size -100,50 -S 25", out.folder = NULL, show.html = TRUE) {
  # check prameters
  peak.mode <- match.arg(arg = peak.mode)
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
  # prepare input
  peak.ls <- PrepareMotifPeak(
    peak.df = peak.df, diff.list = diff.list, inte.res = inte.res, motif.key = motif.key,
    peakbpeak = peakbpeak, rnabca = rnabca,
    peak.mode = peak.mode, peak.col = peak.col
  )
  used.peak <- peak.ls$peak
  name <- peak.ls$name
  # split
  used.peak.final <- used.peak %>%
    dplyr::mutate(name = Peak) %>%
    tidyr::separate(col = Peak, into = c("seqnames", "region"), sep = ":") %>%
    tidyr::separate(col = region, into = c("start", "end"), sep = "-") %>%
    dplyr::select(c("seqnames", "start", "end", "name"))
  used.peak.final$score <- 1
  used.peak.final$strand <- "+"
  # write bed
  peak.bed.file <- file.path(out.folder, paste0("HOMER_", name, ".txt"))
  write.table(
    x = used.peak.final, file = peak.bed.file, quote = FALSE, sep = "\t",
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

RunSTREME <- function(genome, peak.df = NULL, diff.list = NULL, inte.res = NULL,
                      motif.key = NULL, peakbpeak = FALSE, rnabca = FALSE, peak.mode = c("consensus", "diff"), peak.col = NULL,
                      streme.path = NULL, streme.paras = "--nmotifs 50 --minw 8 --maxw 15 --thresh 0.05 --align center", samtools.path = NULL,
                      out.folder = NULL, show.html = TRUE) {
  # check prameters
  peak.mode <- match.arg(arg = peak.mode)
  # prepare output folder
  if (is.null(out.folder)) {
    out.folder <- getwd()
  }
  if (!dir.exists(out.folder)) {
    message(out.folder, " does not exist, create automatically!")
    dir.create(out.folder, recursive = TRUE)
  }
  # prepare software path
  # get samtools path
  if (is.null(samtools.path)) {
    # detect samtools path
    samtools.path <- Sys.which("samtools")
    if (samtools.path == "") {
      stop("Can not find samtools automatically, please specify the path!")
    }
  } else {
    samtools.path <- samtools.path
  }
  # check samtools version
  samtools.faidx.run <- system(paste0(samtools.path, " faidx -h"), intern = TRUE)
  samtools.faidx.run.code <- attr(samtools.faidx.run, "status")
  if (!is.null(samtools.faidx.run.code)) {
    stop("Run samtools version error!")
  }
  if (!grepl(pattern = "region-file", x = paste0(samtools.faidx.run, collapse = " "))) {
    stop("Please update you samtools to support --region-file parameter (faidx)!")
  }
  # get streme path
  if (is.null(streme.path)) {
    # detect streme path
    streme.path <- Sys.which("streme")
    if (streme.path == "") {
      stop("Can not find streme automatically, please specify the path!")
    }
  } else {
    streme.path <- streme.path
  }
  # prepare input
  peak.ls <- PrepareMotifPeak(
    peak.df = peak.df, diff.list = diff.list, inte.res = inte.res, motif.key = motif.key,
    peakbpeak = peakbpeak, rnabca = rnabca,
    peak.mode = peak.mode, peak.col = peak.col
  )
  used.peak <- peak.ls$peak
  name <- peak.ls$name
  # write region file
  peak.region.file <- file.path(out.folder, paste0("STREME_", name, ".txt"))
  write.table(x = used.peak, file = peak.region.file, quote = FALSE, col.names = FALSE, row.names = FALSE)
  # extract region fasta
  peak.fasta.file <- file.path(out.folder, paste0("STREME_", name, ".fa"))
  # run samtools command
  samtools.faidx.cmd <- paste(samtools.path, "faidx", genome, "--region-file", peak.region.file, ">", peak.fasta.file)
  message(paste("Calling samtools on", name, ":", samtools.faidx.cmd))
  samtools.faidx.cmd.status <- system(samtools.faidx.cmd, intern = TRUE)
  samtools.faidx.cmd.status.code <- attr(samtools.faidx.cmd.status, "status")
  if (!is.null(samtools.faidx.cmd.status.code)) {
    stop("Run samtools faidx error!")
  }
  # run streme
  streme.cmd <- paste(streme.path, "--p", peak.fasta.file, "--dna --oc", file.path(out.folder, paste0("STREME_", name)), streme.paras)
  message(paste("Calling streme on", name, ":", streme.cmd))
  streme.cmd.status <- system(streme.cmd, intern = TRUE)
  streme.cmd.status.code <- attr(streme.cmd.status, "status")
  if (!is.null(streme.cmd.status.code)) {
    stop("Run streme error!")
  }
  if (show.html) {
    # open result html
    browseURL(file.path(out.folder, paste0("STREME_", name), "streme.html"))
  }
  return(NULL)
}

# run meme-chip
RunMEMEChIP <- function(genome, peak.df = NULL, diff.list = NULL, inte.res = NULL,
                        motif.key = NULL, peakbpeak = FALSE, rnabca = FALSE, peak.mode = c("consensus", "diff"), peak.col = NULL,
                        meme.chip.path = NULL, meme.chip.paras = "-minw 4 -meme-nmotifs 25 -meme-p 4", motif.db = NULL, samtools.path = NULL,
                        out.folder = NULL, show.html = TRUE) {
  # check prameters
  peak.mode <- match.arg(arg = peak.mode)
  # prepare output folder
  if (is.null(out.folder)) {
    out.folder <- getwd()
  }
  if (!dir.exists(out.folder)) {
    message(out.folder, " does not exist, create automatically!")
    dir.create(out.folder, recursive = TRUE)
  }
  # prepare software path
  # get samtools path
  if (is.null(samtools.path)) {
    # detect samtools path
    samtools.path <- Sys.which("samtools")
    if (samtools.path == "") {
      stop("Can not find samtools automatically, please specify the path!")
    }
  } else {
    samtools.path <- samtools.path
  }
  # check samtools version
  samtools.faidx.run <- system(paste0(samtools.path, " faidx -h"), intern = TRUE)
  samtools.faidx.run.code <- attr(samtools.faidx.run, "status")
  if (!is.null(samtools.faidx.run.code)) {
    stop("Run samtools version error!")
  }
  if (!grepl(pattern = "region-file", x = paste0(samtools.faidx.run, collapse = " "))) {
    stop("Please update you samtools to support --region-file parameter (faidx)!")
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
  # prepare input
  peak.ls <- PrepareMotifPeak(
    peak.df = peak.df, diff.list = diff.list, inte.res = inte.res, motif.key = motif.key,
    peakbpeak = peakbpeak, rnabca = rnabca,
    peak.mode = peak.mode, peak.col = peak.col
  )
  used.peak <- peak.ls$peak
  name <- peak.ls$name
  # write region file
  peak.region.file <- file.path(out.folder, paste0("MEMEChIP_", name, ".txt"))
  write.table(x = used.peak, file = peak.region.file, quote = FALSE, col.names = FALSE, row.names = FALSE)
  # extract region fasta
  peak.fasta.file <- file.path(out.folder, paste0("MEMEChIP_", name, ".fa"))
  # run samtools command
  samtools.faidx.cmd <- paste(samtools.path, "faidx", genome, "--region-file", peak.region.file, ">", peak.fasta.file)
  message(paste("Calling samtools on", name, ":", samtools.faidx.cmd))
  samtools.faidx.cmd.status <- system(samtools.faidx.cmd, intern = TRUE)
  samtools.faidx.cmd.status.code <- attr(samtools.faidx.cmd.status, "status")
  if (!is.null(samtools.faidx.cmd.status.code)) {
    stop("Run samtools faidx error!")
  }
  # run meme-chip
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
  return(NULL)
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
    valid.chr <- intersect(c("seqnames", "seqname", "chromosome", "chrom", "chr", "chromosome_name", "seqid"), colnames(peak.df))
    if (length(valid.chr) == 0) {
      stop("The peak.df does not contain chromosome column, valid colnames: seqnames, seqname, chromosome, chrom, chr, chromosome_name, seqid.")
    }
    valid.start <- intersect(c("start"), colnames(peak.df))
    if (length(valid.start) == 0) {
      stop("The peak.df does not contain start column.")
    }
    valid.end <- intersect(c("end", "stop"), colnames(peak.df))
    if (length(valid.end) == 0) {
      stop("The peak.df does not contain end column, valid colnames: end, stop.")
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
  return(list(peak = used.peak, name = name.tag))
}

#' Map Motifs against a Motif Database.
#'
#' @param motif.folder Folder contains motif discovery results. Can be obtained through \code{MotifDiscovery} (\code{method} is STREME).
#' @param known.motif Motif database, should be in meme format.
#' @param tomtom.path The path to MEME's tomtom. Default: NULL (conduct automatic detection).
#' @param tomtom.paras Parameter for MEME's tomtom. Default: "-no-ssc -min-overlap 5 -dist pearson -evalue -thresh 10.0".
#' @param out.folder Output folder. Default: NULL (current working directory).
#' @param show.html Logical value, whether to show the results with pop-up window. Default: TRUE.
#'
#' @return Dataframe contains motif mapping results.
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # motif.cmp = MotifCompare(motif.folder = "/path/to/streme/out", known.motif = "/path/to/database.meme",
#' #                          tomtom.path = '/path/to/tomtom', out.folder = "/path/to/output")
MotifCompare <- function(motif.folder, known.motif, tomtom.path = NULL,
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
  # detect motif files
  if (file.exists(file.path(motif.folder, "streme.txt"))) {
    motif.file <- file.path(motif.folder, "streme.txt")
  } else {
    stop("There is no streme.txt detected!")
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
  tomtom.cmd <- paste(tomtom.path, "-oc", file.path(out.folder, "tomtom"), tomtom.paras, motif.file, known.motif)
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
