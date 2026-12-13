#' Download Matrix from GEO and Load to DESeq2.
#'
#' @param acce GEO accession number.
#' @param platform Platform information/field. Disable when \code{down.supp} is TRUE. Default: NULL (disable).
#' @param down.supp Logical value, whether to download supplementary files to create count matrix. If TRUE, always
#' download supplementary files. If FALSE, use \code{ExpressionSet} (If contains non-integer or empty,
#' download supplementary files automatically). Default: FALSE.
#' @param supp.idx The index of supplementary files to download. This should be consistent with \code{platform}. Default: 1.
#' @param timeout Timeout for \code{\link{download.file}}. Default: 3600.
#' @param file.regex The regex to extract correct count matrix files.
#' Default: NULL (when multiple file extensions are available in the downloaded tar file, use the first file extension).
#' @param extra.cols Extra columns to remove (case-insensitive), e.g., "Chr", "Start", "End", "Strand", "Length" (featureCounts).
#' Default: c("chr", "start", "end", "strand", "length", "width", "chromosome", "seqnames", "seqname", "chrom", "chromosome_name", "seqid", "stop").
#' @param count.col The column index used when the count matrix is from STAR. 2: counts for unstranded RNA-seq;
#' 3: counts for the 1st read strand aligned with RNA (htseq-count option -s yes);
#' 4: counts for the 2nd read strand aligned with RNA (htseq-count option -s reverse). Default: 2.
#' @param transpose Logical value, whether to transpose the matrix. Used when the number of rows is less than the number of columns. Default: TRUE.
#' @param load2dds Logical value, whether to load the count matrix to R. Default: TRUE.
#' @param meta.data Dataframe contains sample information for DESeqDataSet. Default: NULL (use sample name as group information).
#' @param group.key Column of \code{meta.data} contains group information. Default: NULL (use the first column).
#' @param ... Parameters for \code{\link{getGEO}}. Used when \code{down.supp} is FALSE.
#'
#' @return If \code{load2dds} is FALSE, return count matrix, else return DESeqDataSet.
#' @importFrom magrittr %>%
#' @importFrom GEOquery getGEO getGEOSuppFiles
#' @importFrom xml2 read_html xml_text xml_find_all
#' @importFrom Biobase annotation experimentData pData phenoData notes sampleNames exprs
#' @importFrom tools file_ext
#' @importFrom utils untar
#' @importFrom data.table fread
#' @importFrom readxl read_excel
#' @importFrom methods new
#' @importFrom stats formula
#' @importFrom DESeq2 DESeqDataSetFromMatrix
#' @export
#'
#' @examples
#' \dontrun{
#' # supplementary file (subfile) format: tar.gz (txt.gz)
#' GSE223226.dds <- ParseGEORNA(
#'   acce = "GSE223226",
#'   down.supp = TRUE, # extract count matrix from supplementary file
#'   supp.idx = 1 # specify the index of used supplementary file
#' )
#' # supplementary file (subfile) format: csv.gz
#' GSE214129.dds <- ParseGEORNA(
#'   acce = "GSE214129",
#'   down.supp = TRUE, supp.idx = 1,
#'   timeout = 36000
#' )
#' # supplementary file (subfile) format: csv.gz; transposed matrix (row: cell, column: gene)
#' GSE292261.dds <- ParseGEORNA(
#'   acce = "GSE292261",
#'   down.supp = TRUE, supp.idx = 2,
#'   timeout = 36000
#' )
#' # supplementary file (subfile) format: tar.gz (tab.gz); mixture of files
#' GSE192616.dds <- ParseGEORNA(
#'   acce = "GSE192616",
#'   down.supp = TRUE, supp.idx = 3,
#'   file.regex = "ReadsPerGene.out.tab", # extract correct count matrix files
#'   count.col = 2, # use counts for unstranded RNA-seq
#'   timeout = 36000
#' )
#' # supplementary file (subfile) format: xlsx; output by featureCounts, with useless columns ("Chr", "Start", "End", "Strand", "Length")
#' GSE182219.dds <- ParseGEORNA(
#'   acce = "GSE182219",
#'   down.supp = TRUE, supp.idx = 1,
#'   timeout = 36000
#' )
#' }
ParseGEORNA <- function(acce, platform = NULL, down.supp = FALSE, supp.idx = 1, timeout = 3600,
                        file.regex = NULL, extra.cols = c(
                          "chr", "start", "end", "strand", "length",
                          "width", "chromosome", "seqnames", "seqname",
                          "chrom", "chromosome_name", "seqid", "stop"
                        ), count.col = 2,
                        transpose = TRUE, load2dds = TRUE, meta.data = NULL, group.key = NULL, ...) {
  # check platform
  if (down.supp) {
    message("Download supplementary files to generate matrix!")
    pf.obj <- NULL
  } else {
    message("Extract expression data from eSets!")
    if (is.null(platform)) {
      stop("Platform is required to extract expression data!")
    }
    # get GEO object
    pf.obj <- GEOobj(acce = acce, platform = platform, ...)
  }

  # extract count matrix
  pf.count <- ExtractGEOExp(
    pf.obj = pf.obj, acce = acce, supp.idx = supp.idx, down.supp = down.supp,
    timeout = timeout, file.regex = file.regex,
    extra.cols = extra.cols, transpose = transpose
  )
  # process count matrix: fill na with 0
  pf.count[is.na(pf.count)] <- 0
  # process count matrix: htseq-count and STAR special rows
  rm.rownames <- c(
    "__no_feature", "__ambiguous", "__too_low_aQual", "__not_aligned", "__alignment_not_unique",
    "N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"
  )
  pf.count <- pf.count[!(rownames(pf.count) %in% rm.rownames), , drop = FALSE]
  # process count matrix: extract used counts for STAR
  if (all(grepl(pattern = "_col[1-3]$", x = colnames(pf.count)))) {
    message("Detect STAR generated count matrix, extract used column: ", count.col)
    used.col <- paste0("col", count.col - 1)
    pf.count <- pf.count %>% dplyr::select(dplyr::ends_with(used.col))
    colnames(pf.count) <- gsub(pattern = paste0("_", used.col, "$"), replacement = "", colnames(pf.count))
  }

  # load to R
  if (load2dds) {
    de.obj <- Loading2DESeq2(mat = pf.count, meta = meta.data, group.key = group.key)
    return(de.obj)
  } else {
    return(pf.count)
  }
}

# load count matrix to DESeq2
Loading2DESeq2 <- function(mat, meta, group.key) {
  # loadding into DESeq2
  if (is.null(meta)) {
    meta <- data.frame(condition = colnames(mat))
    rownames(meta) <- colnames(mat)
    meta$condition <- as.factor(meta$condition)
    group.key <- "condition"
  } else {
    if (all(rownames(meta) != colnames(mat))) {
      stop("The columns of the count matrix and the rows of the meta.data are not in the same order!")
    }
  }
  if (is.null(group.key)) {
    message("The group.key is NULL, use the first column!")
    group.key <- colnames(meta)[1]
  }
  if (!group.key %in% colnames(meta)) {
    stop("The group.key: ", group.key, " is not valid, valid values: ", paste(colnames(meta), collapse = ", "))
  }
  fmu.used <- stats::formula(paste("~", group.key))
  de.obj <- DESeq2::DESeqDataSetFromMatrix(
    countData = mat,
    colData = meta, design = fmu.used
  )
  return(de.obj)
}

# connect to GEO, extract GEO object, extract platform object
GEOobj <- function(acce, platform, ...) {
  # obtain GEO object
  geo.obj <- GEOquery::getGEO(GEO = acce, ...)

  # extract platform
  pfs <- sapply(geo.obj, function(x) {
    Biobase::annotation(x)
  })
  if (!platform %in% pfs) {
    stop(paste("The platform you provides is not valid!", paste(pfs, collapse = ", ")))
  }
  # extract platform data
  pf.idx <- which(pfs == platform[1])
  pf.obj <- geo.obj[[pf.idx]]
  return(pf.obj)
}

# merge cols into one
SimpleCol <- function(df, col) {
  cols <- grep(pattern = col, x = colnames(df), value = T)
  df.cols <- df[cols]
  value <- paste(c(t(df.cols)), collapse = ". ")
  return(value)
}

#' Extract Sample Metadata from GEO.
#'
#' @param acce GEO accession number.
#' @param platform Platform information/field. Default: NULL (all platforms).
#' @param down.supp Logical value, whether to download supplementary files to extract sample metadata. If TRUE, always
#' download supplementary files. If FALSE, extract GEO sample metadata. Default: FALSE.
#' @param supp.idx The index of supplementary files to download. Default: 1.
#' @param timeout Timeout for \code{\link{download.file}}. Default: 3600.
#' @param ... Parameters for \code{\link{getGEO}}.
#'
#' @return Dataframe contains all metadata of provided GEO accession number.
#' @importFrom magrittr %>%
#' @importFrom GEOquery getGEO
#' @importFrom Biobase annotation experimentData pData phenoData notes sampleNames exprs
#' @importFrom tools file_ext
#' @importFrom readxl read_excel
#' @importFrom data.table fread rbindlist
#' @importFrom xml2 read_html xml_text xml_find_all
#' @export
#'
#' @examples
#' \donttest{
#' # users may need to set the size of the connection buffer
#' # Sys.setenv("VROOM_CONNECTION_SIZE" = 131072 * 60)
#' # extract GEO sample metadata of specified platform
#' GSE223226.meta <- ExtractGEOMeta(acce = "GSE223226", platform = "GPL24995")
#' # extract sample metadata from supplementary files
#' GSE292261.meta.supp <- ExtractGEOMetaSupp(acce = "GSE292261", supp.idx = 4)
#' }
ExtractGEOMeta <- function(acce, platform = NULL, down.supp = FALSE, supp.idx = 1, timeout = 3600, ...) {
  if (down.supp) {
    message("Download supplementary files to extract sample metadata!")
    geo.meta.df <- ExtractGEOMetaSupp(acce = acce, timeout = timeout, supp.idx = supp.idx)
  } else {
    # get GEO object
    if (is.null(platform)) {
      geo.obj <- GEOquery::getGEO(GEO = acce, ...)
      pfs <- sapply(geo.obj, function(x) {
        Biobase::annotation(x)
      })
      names(geo.obj) <- pfs
    } else {
      geo.obj <- list()
      pf.obj <- GEOobj(acce = acce, platform = platform, ...)
      geo.obj[[platform]] <- pf.obj
    }
    # extract metadata
    geo.meta.list <- lapply(names(geo.obj), function(x) {
      # extract general information
      pf.info <- ExtractGEOInfo(pf.obj = geo.obj[[x]], sample.wise = FALSE)
      pf.info$Platform <- x
      # select meta data
      pf.meta <- ExtractGEOSubMeta(pf.obj = geo.obj[[x]])
      pf.meta$Platform <- x
      # merge all dataframe
      pf.all <- merge(pf.meta, pf.info, by = "Platform", all.x = TRUE) %>% as.data.frame()
      pf.all
    })
    # all metadta
    if (length(geo.meta.list) > 1) {
      geo.meta.df <- data.table::rbindlist(geo.meta.list, fill = TRUE) %>% as.data.frame()
    } else {
      geo.meta.df <- geo.meta.list[[1]]
    }
  }
  return(geo.meta.df)
}

#' Extract Sample Metadata from Supplementary Files.
#'
#' @param acce GEO accession number.
#' @param timeout Timeout for \code{\link{download.file}}. Default: 3600.
#' @param supp.idx The index of supplementary files to download. Default: 1.
#'
#' @return A dataframe.
#' @keywords internal
ExtractGEOMetaSupp <- function(acce, timeout = 3600, supp.idx = 1) {
  # create tmp folder
  tmp.folder <- tempdir()
  # get current timeout
  if (!is.null(timeout)) {
    message("Change Timeout to: ", timeout)
    env.timeout <- getOption("timeout")
    on.exit(options(timeout = env.timeout)) # restore timeout
    options(timeout = timeout)
  }
  # download supplementary file
  supp.down.log <- tryCatch(
    expr = {
      getGEOSuppFilesInner(GEO = acce, baseDir = tmp.folder, index = supp.idx)
    },
    error = function(e) {
      print(e)
      stop("Please check the supp.idx or change the timeout with a larger value.")
    }
  )
  supp.file.path <- rownames(supp.down.log)
  # file unzip
  file.ext <- tools::file_ext(supp.file.path) %>% tolower()
  if (file.ext == "gz") {
    # gunzip file
    Gunzip(supp.file.path, overwrite = TRUE)
    supp.file.path <- gsub(pattern = "\\.gz", replacement = "", x = supp.file.path)
    # update file extension
    file.ext <- tools::file_ext(supp.file.path) %>% tolower()
  }
  # read metatada
  if (file.ext %in% c("xlsx", "xls")) {
    # read excel file
    sample.meta <- tryCatch(
      {
        readxl::read_excel(path = supp.file.path, col_names = TRUE) %>% as.data.frame()
      },
      error = function(e) {
        message(e)
        # empty dataframe
        data.frame()
      }
    )
  } else if (file.ext %in% c("csv", "tsv", "txt", "tab")) {
    # read text file
    sample.meta <- tryCatch(
      {
        data.table::fread(file = supp.file.path, header = T) %>% as.data.frame()
      },
      error = function(e) {
        message(e)
        # empty dataframe
        data.frame()
      }
    )
  }
  return(sample.meta)
}

#' Extract GEO Study Information.
#'
#' @param pf.obj GEO object of platform.
#' @param sample.wise Logical value, whether to extract sample-wise information. Default: FALSE.
#'
#' @return A dataframe.
#' @keywords internal
ExtractGEOInfo <- function(pf.obj, sample.wise = FALSE) {
  # platform information
  pf.info <- Biobase::experimentData(pf.obj)
  # additional information
  pf.info.add.df <- as.data.frame(Biobase::pData(Biobase::phenoData(pf.obj)))
  if (sample.wise) {
    pf.info.final <- cbind(data.frame(
      Title = pf.info@title,
      Type = Biobase::notes(pf.info)$type,
      Abstract = pf.info@abstract,
      Design = pf.info@other$overall_design,
      SampleCount = length(Biobase::sampleNames(pf.obj)),
      SupplementaryFile = gsub(pattern = "\n", replacement = ", ", pf.info@other$supplementary_file),
      PMID = gsub(pattern = "\n", replacement = ", ", pf.info@pubMedIds), pf.info.add.df
    )) %>%
      as.data.frame()
  } else {
    used.cols <- c("organism", "molecule", "strategy", "extract_protocol", "data_processing")
    pf.info.add.used <- pf.info.add.df[, grep(pattern = paste(used.cols, collapse = "|"), colnames(pf.info.add.df), value = T)]
    pf.info.add.sim <- apply(pf.info.add.used, 2, function(x) {
      paste(unique(x), collapse = ", ")
    }) %>%
      t() %>%
      as.data.frame()
    # final information
    pf.info.final <- data.frame(
      Title = pf.info@title,
      Type = Biobase::notes(pf.info)$type,
      Organism = SimpleCol(df = pf.info.add.sim, col = "organism"),
      Abstract = pf.info@abstract,
      Design = pf.info@other$overall_design,
      SampleCount = length(Biobase::sampleNames(pf.obj)),
      Molecule = SimpleCol(df = pf.info.add.sim, col = "molecule"),
      ExtractProtocol = SimpleCol(df = pf.info.add.sim, col = "extract_protocol"),
      LibraryStrategy = SimpleCol(df = pf.info.add.sim, col = "strategy"),
      DataProcessing = SimpleCol(df = pf.info.add.sim, col = "data_processing"),
      SupplementaryFile = gsub(pattern = "\n", replacement = ", ", pf.info@other$supplementary_file),
      Contact = paste(pf.info@name, pf.info@contact, sep = "; "),
      PMID = gsub(pattern = "\n", replacement = ", ", pf.info@pubMedIds)
    )
  }
  return(pf.info.final)
}

#' Extract Sample Metadata.
#'
#' @param pf.obj GEO object of platform.
#'
#' @return A dataframe.
#' @keywords internal
ExtractGEOSubMeta <- function(pf.obj) {
  # extract sample detail information
  pf.info <- as.data.frame(Biobase::pData(Biobase::phenoData(pf.obj)))
  # select used basic cols
  # valid.cols <- intersect(colnames(pf.info), c(c("title", "geo_accession", "source_name_ch1", "description")))
  valid.cols <- intersect(colnames(pf.info), c(c("title", "geo_accession", "source_name_ch1")))
  pf.info.used <- pf.info[valid.cols]
  # process description
  pf.info.des <- pf.info[grep(pattern = "^description", x = colnames(pf.info))]
  pf.info.des <- pf.info.des %>% tidyr::unite(col = "description", dplyr::everything(), sep = ", ")
  # process characteristics
  pf.info.charac <- pf.info[grep(pattern = "^characteristics", x = colnames(pf.info))]
  ## modify colnames
  pf.info.charac.colnames <-
    apply(pf.info.charac, 2, function(x) {
      x.head <- gsub(pattern = "(.*?): (.*)", replacement = "\\1", x = x)
      paste(unique(x.head), collapse = ",")
    })
  colnames(pf.info.charac) <- pf.info.charac.colnames
  ## modify values
  pf.info.charac <- apply(pf.info.charac, 2, function(x) {
    gsub(pattern = "(.*?): (.*)", replacement = "\\2", x = x)
  })
  ## final meta
  pf.meta <- cbind(pf.info.used, pf.info.des, pf.info.charac) %>% as.data.frame()

  return(pf.meta)
}

# modified from https://github.com/seandavi/GEOquery/blob/c85b1115cdee87515ed0d72bfde86f3986a0b2b7/R/getGEOSuppFiles.R
getDirListing <- function(url) {
  # Takes a URL and returns a character vector of filenames
  a <- xml2::read_html(url)
  fnames <- grep("^G", xml2::xml_text(xml2::xml_find_all(a, "//a/@href")), value = TRUE)
  return(fnames)
}
# get file name and url
getGEOFileIndexName <- function(GEO, index) {
  geotype <- toupper(substr(GEO, 1, 3))
  stub <- gsub("\\d{1,3}$", "nnn", GEO, perl = TRUE)
  if (geotype == "GSM") {
    url <- sprintf(
      "https://ftp.ncbi.nlm.nih.gov/geo/samples/%s/%s/suppl/",
      stub, GEO
    )
  }
  if (geotype == "GSE") {
    url <- sprintf(
      "https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/suppl/",
      stub, GEO
    )
  }
  if (geotype == "GPL") {
    url <- sprintf(
      "https://ftp.ncbi.nlm.nih.gov/geo/platform/%s/%s/suppl/",
      stub, GEO
    )
  }
  fnames <- try(getDirListing(url), silent = TRUE)
  # check status
  if (inherits(fnames, "try-error")) {
    stop("No supplemental files found. Check URL manually if in doubt: ", url)
  }
  # check index
  if (index > length(fnames)) {
    stop("Please provide valid supplementary file index. Total length: ", length(fnames))
  }
  used.fnames <- fnames[index]
  return(c(used.fnames, url))
}
# https://github.com/seandavi/GEOquery/blob/c85b1115cdee87515ed0d72bfde86f3986a0b2b7/R/getGEOSuppFiles.R
getGEOSuppFilesInner <- function(GEO, makeDirectory = TRUE, baseDir = getwd(), index = 1) {
  # get used file
  index.url <- getGEOFileIndexName(GEO = GEO, index = index)
  storedir <- baseDir
  fileinfo <- list()
  # create output folder
  if (makeDirectory) {
    suppressWarnings(dir.create(storedir <- file.path(baseDir, GEO)))
  }
  # download
  destfile <- file.path(storedir, index.url[1])
  result <- tryCatch(
    {
      if (!file.exists(destfile)) {
        res <- download.file(
          paste(file.path(index.url[2], index.url[1]),
            "tool=geoquery",
            sep = "?"
          ),
          destfile = destfile,
          mode = "wb", method = getOption("download.file.method.GEOquery")
        )
      } else {
        message(sprintf(
          "Using locally cached version of supplementary file(s) %s found here:\n%s ",
          GEO, destfile
        ))
        res <- 0
      }
      res == 0
    },
    error = function(e) {
      return(FALSE)
    },
    warning = function(w) {
      return(FALSE)
    }
  )
  if (!result) {
    if (file.exists(destfile)) {
      file.remove(destfile)
    }
    stop(sprintf("Failed to download %s!", destfile))
  }
  return(file.info(destfile))
}

# gunzip a file
# source: https://github.com/seandavi/GEOquery/blob/026c655561dbcf1b99551a8093642750c48ed038/R/getGEOfile.R
Gunzip <- function(filename, destname = gsub("[.]gz$", "", filename), overwrite = FALSE, remove = TRUE, BFR.SIZE = 1e7) {
  if (filename == destname) {
    stop(sprintf("Argument 'filename' and 'destname' are identical: %s", filename))
  }
  if (!overwrite && file.exists(destname)) {
    stop(sprintf("File already exists: %s", destname))
  }

  inn <- gzfile(filename, "rb")
  on.exit(if (!is.null(inn)) close(inn))

  out <- file(destname, "wb")
  on.exit(close(out), add = TRUE)

  nbytes <- 0
  repeat {
    bfr <- readBin(inn, what = raw(0), size = 1, n = BFR.SIZE)
    n <- length(bfr)
    if (n == 0) {
      break
    }
    nbytes <- nbytes + n
    writeBin(bfr, con = out, size = 1)
  }

  if (remove) {
    close(inn)
    inn <- NULL
    file.remove(filename)
  }

  invisible(nbytes)
}

# extract file extension without compression
getExtWithoutCompression <- function(filename) {
  # Define common compression extensions
  compression.exts <- c("gz", "bz2", "xz", "zip", "tgz", "tar.gz") # expanded list
  # Iterate and remove compression extensions
  for (ext in compression.exts) {
    if (grepl(paste0("\\.", ext, "$"), filename)) {
      filename <- sub(paste0("\\.", ext, "$"), "", filename)
    }
  }
  # Now, extract the remaining extension using tools::file_ext
  return(tolower(tools::file_ext(filename)))
}

# used in ParseGEO, read count matrix file of bulk and smart-seq2 RNA-seq.
ReadFile <- function(
  file.path, extra.cols = c(
    "chr", "start", "end", "strand", "length",
    "width", "chromosome", "seqnames", "seqname",
    "chrom", "chromosome_name", "seqid", "stop"
  ),
  transpose = TRUE
) {
  file.ext <- tools::file_ext(file.path) %>% tolower()
  if (file.ext %in% c("xlsx", "xls")) {
    # read excel file
    count.mat <- tryCatch(
      {
        readxl::read_excel(path = file.path) %>% as.data.frame()
      },
      error = function(e) {
        message(e)
        # empty dataframe
        data.frame()
      }
    )
  } else if (file.ext %in% c("csv", "tsv", "txt", "tab")) {
    # read text file
    count.mat <- tryCatch(
      {
        data.table::fread(file = file.path) %>% as.data.frame()
      },
      error = function(e) {
        message(e)
        # empty dataframe
        data.frame()
      }
    )
  }
  if (nrow(count.mat) > 0) {
    # the first column must be gene
    # check unique
    if (length(count.mat[, 1]) != length(unique(count.mat[, 1]))) {
      message(
        "The row names are not unique, run 'make.unique'.", "\n",
        "You can extract duplicated gene names with grep(pattern = '_dup', x = rownames(count.mat), value = T)."
      )
      # ensure unique
      count.mat[, 1] <- make.unique(count.mat[, 1], sep = "_dup")
    }
    rownames(count.mat) <- count.mat[, 1]
    count.mat[, 1] <- NULL
    # remove extra columns
    count.mat.cols <- colnames(count.mat) %>% tolower()
    extra.cols.idx <- sapply(count.mat.cols, function(x) {
      x %in% extra.cols
    })
    extra.cols.remove <- count.mat.cols[extra.cols.idx]
    if (length(extra.cols.remove) > 0) {
      message("Detect and remove extra columns: ", paste(extra.cols.remove, collapse = ", "))
    }
    count.mat <- count.mat[, !extra.cols.idx, drop = FALSE]
    # check col type
    count.mat.ct <- sapply(count.mat, class)
    # get character columns
    count.mat.ct.c <- count.mat.ct[count.mat.ct == "character"] %>% names()
    if (length(count.mat.ct.c) > 0) {
      message("Detect and remove character columns: ", paste(count.mat.ct.c, collapse = ", "))
      count.mat[count.mat.ct.c] <- NULL
    }
    # check row and col number
    if (nrow(count.mat) < ncol(count.mat)) {
      warning(
        "The number of rows: ", nrow(count.mat), "(", paste(head(rownames(count.mat)), collapse = ", "), ")",
        " is smaller than the number of columns: ", ncol(count.mat), ". May be a transposed matrix, please check and set parameter transpose (Default: TRUE)!"
      )
      if (isTRUE(transpose)) {
        message("The transpose is set to TRUE, transpose the matrix!")
        count.mat <- t(count.mat) %>% as.data.frame()
      }
    }
  }
  return(count.mat)
}

#' Extract Raw Count Matrix from Supplementary Files.
#'
#' @param acce GEO accession number.
#' @param timeout Timeout for \code{\link{download.file}}. Default: 3600.
#' @param supp.idx The index of supplementary files to download. Default: 1.
#' @param file.regex The regex to extract correct count matrix files. Default: NULL.
#' @param extra.cols Extra columns to remove, e.g., "Chr", "Start", "End", "Strand", "Length" (featureCounts).
#' @param transpose Logical value, whether to transpose the matrix. Used when the number of rows is less than the number of columns.
#'
#' @return A dataframe.
#' @keywords internal
ExtractGEOExpSupp <- function(acce, timeout = 3600, supp.idx = 1, file.regex = NULL,
                              extra.cols = c(
                                "chr", "start", "end", "strand", "length",
                                "width", "chromosome", "seqnames", "seqname",
                                "chrom", "chromosome_name", "seqid", "stop"
                              ),
                              transpose = TRUE) {
  # create tmp folder
  tmp.folder <- tempdir()
  # get current timeout
  if (!is.null(timeout)) {
    message("Change Timeout to: ", timeout)
    env.timeout <- getOption("timeout")
    on.exit(options(timeout = env.timeout)) # restore timeout
    options(timeout = timeout)
  }
  # download supplementary file
  supp.down.log <- tryCatch(
    expr = {
      getGEOSuppFilesInner(GEO = acce, baseDir = tmp.folder, index = supp.idx)
    },
    error = function(e) {
      print(e)
      stop("Please check the supp.idx or change the timeout with a larger value.")
    }
  )
  supp.file.path <- rownames(supp.down.log)
  # file unzip
  file.ext <- tools::file_ext(supp.file.path) %>% tolower()
  if (file.ext == "gz") {
    # gunzip file
    Gunzip(supp.file.path, overwrite = TRUE)
    supp.file.path <- gsub(pattern = "\\.gz", replacement = "", x = supp.file.path)
    # update file extension
    file.ext <- tools::file_ext(supp.file.path) %>% tolower()
  }
  if (file.ext == "tar") {
    # untar
    utils::untar(supp.file.path, exdir = file.path(tmp.folder, acce, "sample"))
    # detect file extension
    all.files <- list.files(file.path(tmp.folder, acce, "sample"), full.names = TRUE)
    all.file.exts <- sapply(all.files, getExtWithoutCompression)
    if (length(unique(all.file.exts)) > 1) {
      message(
        "Detect more than one file extension: ", paste(unique(all.file.exts), collapse = ", "),
        ".", "\n", "Please make sure you have set parameter file.regex to extract the correct file."
      )
      if (is.null(file.regex)) {
        message("The file.regex is NULL, use the first file extension: ", unique(all.file.exts)[1])
        file.regex <- unique(all.file.exts)[1]
        # subset files
        all.files <- all.file.exts[all.file.exts == file.regex] %>% names()
      } else {
        # subset files
        all.files <- list.files(file.path(tmp.folder, acce, "sample"), full.names = TRUE, pattern = file.regex)
      }
    } else {
      all.files <- list.files(file.path(tmp.folder, acce, "sample"), full.names = TRUE, pattern = file.regex)
    }
    # unzip
    unzip.log <- sapply(
      grep(pattern = "gz$", x = all.files, value = T),
      function(x) {
        Gunzip(x, overwrite = TRUE)
      }
    )
    all.files <- gsub(pattern = ".gz", replacement = "", x = all.files)
    # read files
    count.list <- lapply(
      all.files,
      function(x) {
        sample.count <- ReadFile(file.path = x, extra.cols = extra.cols, transpose = transpose) %>% tibble::rownames_to_column(var = "GeneName")
        sample.name <- gsub(pattern = "(GSM[0-9]*).*", replacement = "\\1", x = basename(x))
        if (ncol(sample.count) > 2) {
          message(
            "The count matrix has multiple columns, which may be output by STAR!", "\n",
            "Adding colnames with col1, col2, col3..., you can use dplyr::select(dplyr::ends_with('col2')) to extract the correct count matrix (use 'col2' as example)."
          )
          count.col.names <- paste(sample.name, paste0("col", 1:(ncol(sample.count) - 1)), sep = "_")
        } else {
          count.col.names <- sample.name
        }
        colnames(sample.count) <- c("GeneName", count.col.names)
        sample.count
      }
    )
    # create count matrix
    count.mat <- Reduce(f = function(x, y) {
      merge.mat <- merge(x, y, by = "GeneName", all = T)
    }, x = count.list)
    rownames(count.mat) <- count.mat$GeneName
    count.mat$GeneName <- NULL
  } else if (file.ext %in% c("xlsx", "xls", "csv", "tsv", "txt", "tab")) {
    count.mat <- ReadFile(file.path = supp.file.path, extra.cols = extra.cols, transpose = transpose)
  } else {
    stop("Unsupported file extension: ", file.ext)
  }
  return(count.mat)
}

#' Extract Raw Count Matrix.
#'
#' @param pf.obj GEO object of platform.
#' @param acce GEO accession number.
#' @param supp.idx The index of supplementary files to download. Default: 1.
#' @param down.supp Logical value, whether to download supplementary files to create count matrix. If TRUE, always
#' download supplementary files. If FALSE, use \code{ExpressionSet} (If contains non-integer or emoty,
#' download supplementary files automatically). Default: FALSE.
#' @param timeout Timeout for \code{\link{download.file}}. Default: 3600.
#' @param file.regex The regex to extract correct count matrix files. Default: NULL.
#' @param extra.cols Extra columns to remove, e.g., "Chr", "Start", "End", "Strand", "Length" (featureCounts).
#' Default: "chr", "start", "end", "strand", "length", "width", "chromosome", "seqnames", "seqname", "chrom", "chromosome_name", "seqid", "stop".
#' @param transpose Logical value, whether to transpose the matrix. Used when the number of rows is less than the number of columns. Default: TRUE.
#'
#' @return Count matrix.
#' @keywords internal
ExtractGEOExp <- function(pf.obj, acce, supp.idx = 1, down.supp = FALSE, timeout = 3600,
                          file.regex = NULL, extra.cols = c(
                            "chr", "start", "end", "strand", "length",
                            "width", "chromosome", "seqnames", "seqname",
                            "chrom", "chromosome_name", "seqid", "stop"
                          ),
                          transpose = TRUE) {
  # download supplementary files
  if (down.supp) {
    exp.data <- ExtractGEOExpSupp(
      acce = acce, supp.idx = supp.idx, timeout = timeout, file.regex = file.regex,
      extra.cols = extra.cols, transpose = transpose
    )
  } else {
    expr.mat <- Biobase::exprs(pf.obj)
    if (nrow(expr.mat) == 0) {
      message("Matrix not available! Downloading supplementary files.")
      exp.data <- ExtractGEOExpSupp(
        acce = acce, supp.idx = supp.idx, timeout = timeout, file.regex = file.regex,
        extra.cols = extra.cols, transpose = transpose
      )
    } else {
      if (all(expr.mat %% 1 == 0)) {
        exp.data <- expr.mat
      } else {
        message("Matrix contains non-integer values! Downloading supplementary files.")
        exp.data <- ExtractGEOExpSupp(
          acce = acce, supp.idx = supp.idx, timeout = timeout, file.regex = file.regex,
          extra.cols = extra.cols, transpose = transpose
        )
      }
    }
  }
  return(exp.data)
}


# read peak file: for count matrix, rownames are peak (chr:start-end); for peak, chr, start, end, (name, score) columns
ReadFilePeak <- function(file.path, data.type = c("count", "peak"), extra.cols = c("length", "width")) {
  file.ext <- tools::file_ext(file.path) %>% tolower()
  if (file.ext %in% c("narrowpeak", "bed", "broadpeak", "gappedpeak")) {
    # read peak specific file, use first 3 or 5 columns, not valid for peak count matrix
    peak.df <- tryCatch(
      {
        data.table::fread(file = file.path) %>% as.data.frame()
      },
      error = function(e) {
        message(e)
        # empty dataframe
        data.frame()
      }
    )
    if (data.type == "count") {
      stop("The file extension: ", file.ext, ' is only valid for data.type = "peak"!')
    } else {
      if (nrow(peak.df) > 0) {
        peak.df <- CheckPeak(peak.df = peak.df, peak.file = file.path)
      }
      return(peak.df)
    }
  } else {
    # for peak, use chr, start, end columns only; for peak count matrix, use valid chr, start, end columns
    if (file.ext %in% c("xlsx", "xls")) {
      # read excel file
      peak.df <- tryCatch(
        {
          readxl::read_excel(path = file.path) %>% as.data.frame()
        },
        error = function(e) {
          message(e)
          # empty dataframe
          data.frame()
        }
      )
    } else if (file.ext %in% c("csv", "tsv", "txt", "tab")) {
      # read text file
      peak.df <- tryCatch(
        {
          data.table::fread(file = file.path) %>% as.data.frame()
        },
        error = function(e) {
          message(e)
          # empty dataframe
          data.frame()
        }
      )
    } else {
      stop(
        "The file extension: ", file.ext, " is not valid, valid values: ",
        paste(c("xlsx", "xls", "csv", "tsv", "txt", "tab", "narrowpeak", "bed", "broadpeak", "gappedpeak"), collapse = ", ")
      )
    }
    if (nrow(peak.df) > 0) {
      # check columns: chromosome, start, end
      valid.chr.idx <- which(tolower(colnames(peak.df)) %in% c("seqnames", "seqname", "chromosome", "chrom", "chr", "chromosome_name", "seqid"))
      valid.chr <- colnames(peak.df)[valid.chr.idx]
      valid.start.idx <- which(tolower(colnames(peak.df)) %in% c("start"))
      valid.start <- colnames(peak.df)[valid.start.idx]
      valid.end.idx <- which(tolower(colnames(peak.df)) %in% c("end", "stop"))
      valid.end <- colnames(peak.df)[valid.end.idx]
      # peak column: chr:start-end
      peak.col.idx <- sapply(1:ncol(peak.df), function(x) {
        all(grepl(pattern = "([^:]*):([0-9]*)-([0-9]*)$", x = peak.df[, x]))
      })
      peak.col <- colnames(peak.df)[peak.col.idx]
      if (length(peak.col) == 0 && (length(valid.chr) == 0 || length(valid.start) == 0 || length(valid.end) == 0)) {
        stop("The ", file.path, "does not contain peak column (chr:start-end) and chromosome (seqnames/seqname/chromosome/chrom/chr/chromosome_name/seqid), start, end (end/stop) columns!")
      } else if (length(peak.col) == 0) {
        peak.flag <- FALSE
      } else {
        peak.flag <- TRUE
      }
      if (data.type == "count") {
        if (isTRUE(peak.flag)) {
          peak.df$Peak <- peak.df[, peak.col[1]]
        } else {
          peak.df$Peak <- paste(peak.df[, valid.chr[1]], paste(peak.df[, valid.start], peak.df[, valid.end[1]], sep = "-"), sep = ":")
        }
        peak.df[, peak.col] <- NULL
        peak.df[, valid.chr] <- NULL
        peak.df[, valid.start] <- NULL
        peak.df[, valid.end] <- NULL
        if (length(peak.df$Peak) != length(unique(peak.df$Peak))) {
          warning("The peak is not unique, only take the first one!")
          peak.df <- peak.df %>%
            dplyr::distinct(Peak, .keep_all = TRUE)
        }
        rownames(peak.df) <- peak.df$Peak
        peak.df$Peak <- NULL
        # remove extra columns
        peak.df.cols <- colnames(peak.df) %>% tolower()
        extra.cols.idx <- sapply(peak.df.cols, function(x) {
          x %in% extra.cols
        })
        extra.cols.remove <- peak.df.cols[extra.cols.idx]
        if (length(extra.cols.remove) > 0) {
          message("Detect and remove extra columns: ", paste(extra.cols.remove, collapse = ", "))
        }
        peak.df <- peak.df[, !extra.cols.idx, drop = FALSE]
        # check col type
        peak.df.ct <- sapply(peak.df, class)
        # get character columns
        peak.df.ct.c <- peak.df.ct[peak.df.ct == "character"] %>% names()
        if (length(peak.df.ct.c) > 0) {
          message("Detect and remove character columns: ", paste(peak.df.ct.c, collapse = ", "))
          peak.df[peak.df.ct.c] <- NULL
        }
      } else {
        if (isTRUE(peak.flag)) {
          peak.df$Peak <- peak.df[, peak.col[1]]
          peak.df <- peak.df %>%
            tidyr::separate(col = Peak, into = c("chr", "region"), sep = ":") %>%
            tidyr::separate(col = region, into = c("start", "end"), sep = "-") %>%
            dplyr::select(c("chr", "start", "end"))
        } else {
          peak.df <- peak.df[, c(valid.chr[1], valid.start, valid.end[1])]
        }
        colnames(peak.df) <- c("chr", "start", "end")
      }
    }
    return(peak.df)
  }
}

#' Extract Count Matrix and Peak(s) from Supplementary Files.
#'
#' @param acce GEO accession number.
#' @param timeout Timeout for \code{\link{download.file}}. Default: 3600.
#' @param supp.idx The index of supplementary files to download. Default: 1.
#' @param file.regex The regex to extract correct files. Default: NULL.
#' @param data.type The data type of files to download, chosen from count and peak. Default: count.
#' @param extra.cols Extra columns to remove. Default: c("length", "width").
#' @param out.folder Output folder used to save multiple peak files.
#' Used when \code{supp.idx} is tar/tar.gz containing more than one file. Default: NULL (current wording directory).
#'
#' @return Dataframe when \code{supp.idx} only contains one file,
#' logical vector (when \code{supp.idx} contains multiple files) indicating the file status.
#' @keywords internal
#' @examples
#' GSE149836.mat <- ExtractGEOPeak(acce = "GSE149836", timeout = 3600, supp.idx = 2, data.type = "count")
#' GSE298228.peak <- ExtractGEOPeak(acce = "GSE298228", timeout = 3600, supp.idx = 2, data.type = "peak")
#' GSE318435.mat <- ExtractGEOPeak(acce = "GSE318435", timeout = 3600, supp.idx = 1, data.type = "count")
#' GSE149836.peakset <- ExtractGEOPeak(
#'   acce = "GSE149836", timeout = 3600, supp.idx = 1,
#'   data.type = "peak", out.folder = "/path/to/out"
#' )
ExtractGEOPeak <- function(acce, timeout = 3600, supp.idx = 1, file.regex = NULL,
                           data.type = c("count", "peak"), extra.cols = c("length", "width"), out.folder = NULL) {
  # create tmp folder
  tmp.folder <- tempdir()
  # get current timeout
  if (!is.null(timeout)) {
    message("Change Timeout to: ", timeout)
    env.timeout <- getOption("timeout")
    on.exit(options(timeout = env.timeout)) # restore timeout
    options(timeout = timeout)
  }
  # download supplementary file
  supp.down.log <- tryCatch(
    expr = {
      getGEOSuppFilesInner(GEO = acce, baseDir = tmp.folder, index = supp.idx)
    },
    error = function(e) {
      print(e)
      stop("Please check the supp.idx or change the timeout with a larger value.")
    }
  )
  supp.file.path <- rownames(supp.down.log)
  # file unzip
  file.ext <- tools::file_ext(supp.file.path) %>% tolower()
  if (file.ext == "gz") {
    # gunzip file
    Gunzip(supp.file.path, overwrite = TRUE)
    supp.file.path <- gsub(pattern = "\\.gz", replacement = "", x = supp.file.path)
    # update file extension
    file.ext <- tools::file_ext(supp.file.path) %>% tolower()
  }
  if (file.ext == "tar") {
    # untar
    utils::untar(supp.file.path, exdir = file.path(tmp.folder, acce, "sample"))
    # detect file extension
    all.files <- list.files(file.path(tmp.folder, acce, "sample"), full.names = TRUE)
    all.file.exts <- sapply(all.files, getExtWithoutCompression)
    if (length(unique(all.file.exts)) > 1) {
      message(
        "Detect more than one file extension: ", paste(unique(all.file.exts), collapse = ", "),
        ".", "\n", "Please make sure you have set parameter file.regex to extract the correct file."
      )
      if (is.null(file.regex)) {
        message("The file.regex is NULL, use the first file extension: ", unique(all.file.exts)[1])
        file.regex <- unique(all.file.exts)[1]
        # subset files
        all.files <- all.file.exts[all.file.exts == file.regex] %>% names()
      } else {
        # subset files
        all.files <- list.files(file.path(tmp.folder, acce, "sample"), full.names = TRUE, pattern = file.regex)
      }
    } else {
      all.files <- list.files(file.path(tmp.folder, acce, "sample"), full.names = TRUE, pattern = file.regex)
    }
    # unzip
    unzip.log <- sapply(
      grep(pattern = "gz$", x = all.files, value = T),
      function(x) {
        Gunzip(x, overwrite = TRUE)
      }
    )
    all.files <- gsub(pattern = ".gz", replacement = "", x = all.files)
    if (length(all.files) == 1) {
      peak.df <- ReadFilePeak(file.path = all.files, data.type = data.type, extra.cols = extra.cols)
      return(peak.df)
    } else if (length(all.files) > 1) {
      # set output folder
      if (is.null(out.folder)) {
        out.folder <- getwd()
      }
      if (!dir.exists(out.folder)) {
        message(out.folder, " does not exist, create automatically!")
        dir.create(out.folder, recursive = TRUE)
      }
      message("Detect more than one file, move the files to ", out.folder, ". You can run GetConsensusPeak!")
      copy.flag <- sapply(all.files, function(x) {
        file.copy(from = x, to = file.path(out.folder, basename(x)))
      })
      return(copy.flag)
    } else {
      stop("No valid file detected, please check acce or file.regex!")
    }
  } else if (file.ext %in% c("xlsx", "xls", "csv", "tsv", "txt", "tab", "narrowpeak", "bed", "broadpeak", "gappedpeak")) {
    peak.df <- ReadFilePeak(file.path = supp.file.path, data.type = data.type, extra.cols = extra.cols)
    return(peak.df)
  } else {
    stop("Unsupported file extension: ", file.ext)
  }
}

#' Parse Peak-related Data from GEO and Load to DESeq2.
#'
#' @param acce GEO accession number.
#' @param timeout Timeout for \code{\link{download.file}}. Default: 3600.
#' @param supp.idx The index of supplementary files to download. Default: 1.
#' @param file.regex The regex to extract correct peak-related files.
#' Default: NULL (when multiple file extensions are available in the downloaded tar file, use the first file extension).
#' @param data.type The data type of files to download, chosen from count (peak count matrix) and peak. Default: count.
#' @param extra.cols Extra columns to remove (case-insensitive), e.g., "length", "width".
#' Default: c("length", "width").
#' @param out.folder Output folder used to save multiple peak files.
#' Used when \code{supp.idx} is tar/tar.gz containing more than one file. Default: NULL (current wording directory).
#' @param load2dds Logical value, whether to load the peak count matrix to R. Default: TRUE.
#' @param meta.data Dataframe contains sample information for DESeqDataSet. Default: NULL (use sample name as group information).
#' @param group.key Column of \code{meta.data} contains group information. Default: NULL (use the first column).
#'
#' @return If \code{load2dds} is TRUE and \code{data.type} is count (not multiple files), return DESeqDataSet; else return dataframe when \code{supp.idx} only contains one file,
#' logical vector (when \code{supp.idx} contains multiple files) indicating the file status.
#'
#' @export
#' @importFrom xml2 read_html xml_text xml_find_all
#' @importFrom magrittr %>%
#' @importFrom tools file_ext
#' @importFrom utils untar
#' @importFrom data.table fread
#' @importFrom readxl read_excel
#' @importFrom dplyr distinct select
#' @importFrom tidyr separate
#' @importFrom stats formula
#' @importFrom DESeq2 DESeqDataSetFromMatrix
#' @examples
#' # peak set
#' GSE298228.peak <- ParseGEOPeak(acce = "GSE298228", timeout = 3600, supp.idx = 2, data.type = "peak")
#' # peak set (multiple files)
#' GSE149836.peakset <- ParseGEOPeak(
#'   acce = "GSE149836", timeout = 3600, supp.idx = 1,
#'   data.type = "peak", out.folder = "/home/songyabing/Gaolab/07_dev/debpeak/tmp/test"
#' )
#' # count matrix with metadata
#' GSE149836.meta <- ExtractGEOMeta(acce = "GSE149836")
#' GSE149836.meta.used <- GSE149836.meta %>%
#'   dplyr::select(description) %>%
#'   tidyr::separate(col = description, into = c("sample_name", "sample"), sep = ", ") %>%
#'   dplyr::mutate(condition = gsub(pattern = "_rep.*", replacement = "", x = sample_name)) %>%
#'   tibble::column_to_rownames(var = "sample")
#' GSE149836.dds <- ParseGEOPeak(
#'   acce = "GSE149836", timeout = 3600, supp.idx = 2, data.type = "count",
#'   meta.data = GSE149836.meta.used, group.key = "condition"
#' )
#' # count matrix with default metadata
#' GSE318435.dds <- ParseGEOPeak(acce = "GSE318435", timeout = 3600, supp.idx = 1, data.type = "count")
ParseGEOPeak <- function(acce, timeout = 3600, supp.idx = 1, file.regex = NULL,
                         data.type = c("count", "peak"), extra.cols = c("length", "width"), out.folder = NULL,
                         load2dds = TRUE, meta.data = NULL, group.key = NULL) {
  # check parameters
  data.type <- match.arg(arg = data.type)
  # extract peak
  peak.df <- ExtractGEOPeak(
    acce = acce, timeout = timeout, supp.idx = supp.idx, file.regex = file.regex,
    data.type = data.type, extra.cols = extra.cols, out.folder = out.folder
  )
  # check the data
  if (isTRUE(load2dds)) {
    if (class(peak.df) == "logical") {
      out.folder <- ifelse(is.null(out.folder), getwd(), out.folder)
      warning("The load2dds is not available when mutiple files deteced, please check the folder: ", out.folder)
      return(peak.df)
    } else {
      if (data.type == "count") {
        de.obj <- Loading2DESeq2(mat = peak.df, meta = meta.data, group.key = group.key)
        return(de.obj)
      } else {
        warning("The load2dds is not available when data.type is peak, return data frame contains peaks!")
        return(peak.df)
      }
    }
  } else {
    return(peak.df)
  }
}
