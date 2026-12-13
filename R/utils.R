# internal ID conversion function
IDConversion_internal <- function(df2convert, gene.type, org.anno.list, sort.key = "log2FoldChange",
                                  target.gene.type = c("ENSEMBL", "ENTREZID", "SYMBOL", "GENENAME", "GID")) {
  # remove ENS gene version information
  if (all(grepl("^ENS", df2convert[, "Gene"]))) {
    df2convert[, "Gene2Convert"] <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = df2convert[, "Gene"])
  } else {
    df2convert[, "Gene2Convert"] <- df2convert[, "Gene"]
  }
  # all available gene keys
  ava.gene.cols <- AnnotationDbi::columns(org.anno.list$OrgDB)
  valid.gene.cols <- intersect(ava.gene.cols, target.gene.type)
  if (length(valid.gene.cols) == 0) {
    warning(
      "No ", paste(target.gene.type, collapse = ", "), " columns in org.anno.list$OrgDB, availble columns: ",
      paste(ava.gene.cols, collapse = ", "), ". Skip Gene ID Conversion, please change target.gene.type and re-run!"
    )
    if (!is.null(sort.key)) {
      if (sort.key %in% colnames(df2convert)) {
        df2convert <- df2convert %>% dplyr::arrange(dplyr::desc(.data[[sort.key]]))
      } else {
        message(sort.key, " is not valid, skip sorting!")
      }
    }
    return(df2convert)
  } else {
    message("Detect valid gene columns for conversion in org.anno.list$OrgDB: ", paste(valid.gene.cols, collapse = ", "))
    convert.types <- setdiff(valid.gene.cols, gene.type)
    convert.df <- clusterProfiler::bitr(df2convert[, "Gene2Convert"],
      fromType = gene.type,
      toType = convert.types,
      OrgDb = org.anno.list$OrgDB, drop = FALSE
    )
    # # remove duplicates
    # convert.df <- convert.df %>% dplyr::distinct(.data[[gene.type]], .keep_all = TRUE)
    # instead of removing duplicates, merge duplicates
    convert.df <- convert.df %>%
      dplyr::group_by(.data[[gene.type]]) %>%
      dplyr::summarise(dplyr::across(dplyr::everything(), function(x) {
        paste(x, collapse = ",,")
      }))
    final.df <- merge(df2convert, convert.df, by.x = "Gene2Convert", by.y = gene.type, all.x = TRUE) %>%
      as.data.frame() %>%
      dplyr::select(-Gene2Convert)
    if (!is.null(sort.key)) {
      if (sort.key %in% colnames(final.df)) {
        final.df <- final.df %>% dplyr::arrange(dplyr::desc(.data[[sort.key]]))
      } else {
        message(sort.key, " is not valid, skip sorting!")
      }
    }
    # # remove duplicated
    # final.df <- final.df %>% dplyr::distinct(Gene, .keep_all = TRUE)
    return(final.df)
  }
}

#' Gene ID Conversion.
#'
#' @param df Dataframe or count matrix for ID conversion. Rownames are genes/peaks(peak|geneId|annoType) to convert, otherwise, set \code{gene.key}.
#' @param gene.type Gene name type corresponding to the rownames of \code{df}.
#' @param org.anno.list List contains OrgDB. Can be obtained through \code{PrepareOrgAnno}.
#' @param gene.key Column name in \code{df} to convert, instead of using rownames of \code{df}. Useful when duplicates exist. Default: NULL (use rownames of \code{df}).
#' @param data.type Input data type. Chosen from RNA, ChIP, ATAC. Default: RNA.
#' @param target.gene.type Vector of target gene types, should have overlaps with the columns of \code{org.anno.list$OrgDB}.
#' Default: c("ENSEMBL", "ENTREZID", "SYMBOL", "GENENAME", "GID").
#' @param sort.key Column to sort the results. Default: log2FoldChange.
#'
#' @return Data frame contains gene id conversion results.
#' @importFrom magrittr %>%
#' @importFrom AnnotationDbi columns
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr distinct select arrange desc mutate
#' @importFrom clusterProfiler bitr
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' library(holoReg)
#' # prepare annotation list
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' count.file <- system.file("extdata", "snon_count.txt", package = "holoReg")
#' count.matrix <- read.table(file = count.file, header = TRUE, sep = "\t")
#' convert.id.df <- IDConversion(df = count.matrix, org.anno.list = mmu.anno.list, gene.type = "ENSEMBL", sort.key = NULL)
IDConversion <- function(df, gene.type, org.anno.list, gene.key = NULL, data.type = c("RNA", "ChIP", "ATAC"),
                         target.gene.type = c("ENSEMBL", "ENTREZID", "SYMBOL", "GENENAME", "GID"),
                         sort.key = "log2FoldChange") {
  # check parameters
  data.type <- match.arg(arg = data.type)
  # prepare org db
  org.anno.names <- names(org.anno.list)
  if (!"OrgDB" %in% org.anno.names) {
    stop("The required OrgDB is not in org.anno.list, please check (use PrepareOrgAnno to generate org.anno.list)!")
  }
  if (is.null(gene.key)) {
    if (data.type != "RNA") {
      # prepare dataframe
      df2convert <- as.data.frame(df) %>%
        tibble::rownames_to_column(var = "FullGene") %>%
        dplyr::mutate(Gene = gsub(pattern = ".*\\|(.*)\\|.*", replacement = "\\1", x = FullGene))
      # ID conversion
      final.df <- IDConversion_internal(
        df2convert = df2convert, gene.type = gene.type, org.anno.list = org.anno.list,
        sort.key = sort.key, target.gene.type = target.gene.type
      )
      final.df <- final.df %>% tibble::column_to_rownames(var = "FullGene")
      final.df$Gene <- NULL
    } else {
      # prepare df2convert
      df2convert <- as.data.frame(df) %>% tibble::rownames_to_column(var = "Gene")
      # ID conversion
      final.df <- IDConversion_internal(
        df2convert = df2convert, gene.type = gene.type, org.anno.list = org.anno.list,
        sort.key = sort.key, target.gene.type = target.gene.type
      )
      final.df <- final.df %>% tibble::column_to_rownames(var = "Gene")
    }
  } else {
    df <- as.data.frame(df) %>% dplyr::mutate(order = 1:n())
    if (gene.key %in% colnames(df)) {
      df.used <- df[, gene.key, drop = F] %>%
        dplyr::distinct(.keep_all = T) %>%
        purrr::set_names(c("Gene"))
      df.c <- IDConversion_internal(
        df2convert = df.used, gene.type = gene.type, org.anno.list = org.anno.list,
        sort.key = sort.key, target.gene.type = target.gene.type
      )
      final.df <- merge(df, df.c, by.x = gene.key, by.y = "Gene", all.x = T)
      final.df <- final.df %>%
        dplyr::arrange(order) %>%
        dplyr::select(-order)
    } else {
      message(gene.key, " is not valid, skip converting!")
      final.df <- df
    }
  }
  return(final.df)
}

#' Get Gene Length from GTF.
#'
#' @param org.anno.list List contains TxDb. Can be obtained through \code{PrepareOrgAnno}.
#' @param save Logical value, whether to save the dataframe. Default: FALSE.
#' @param out.file File to save gene length, used when \code{save} is TRUE. Default: NULL.
#'
#' @return A dataframe or NULL.
#' @importFrom GenomicFeatures exonsBy
#' @importFrom GenomicRanges reduce width
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom purrr set_names
#' @importFrom utils write.table
#' @export
#'
#' @examples
#' # prepare annotation list
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' mmu.geneLength.df <- GetGeneLength(org.anno.list = mmu.anno.list, save = FALSE)
GetGeneLength <- function(org.anno.list, save = FALSE, out.file = NULL) {
  # prepare txdb
  org.anno.names <- names(org.anno.list)
  if (!"TxDb" %in% org.anno.names) {
    stop("The required TxDb is not in org.anno.list, please check (use PrepareOrgAnno to generate org.anno.list)!")
  }
  txdb.obj <- org.anno.list$TxDb
  # get exons
  exons.list <- GenomicFeatures::exonsBy(txdb.obj, by = "gene")
  reduce.exons.list <- GenomicRanges::reduce(exons.list)
  gene.length <- sum(GenomicRanges::width(reduce.exons.list))
  gene.length.df <- as.data.frame(gene.length) %>%
    tibble::rownames_to_column(var = "Gene") %>%
    purrr::set_names(c("Gene", "Length"))
  # remove ENS gene version information
  if (all(grepl("^ENS", gene.length.df$Gene))) {
    gene.length.df$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = as.character(gene.length.df$Gene))
  }
  if (save) {
    if (is.null(out.file)) {
      utils::write.table(x = gene.length.df, file = "DEbPeak_geneLength.txt", sep = "\t", quote = FALSE, row.names = F)
    } else {
      utils::write.table(x = gene.length.df, file = out.file, sep = "\t", quote = FALSE, row.names = F)
    }
  } else {
    return(gene.length.df)
  }
}

# convert RPKM to TPM
RPKM2TPM <- function(RPKM) {
  exp(log(RPKM) - log(sum(RPKM)) + log(1e6))
}

#' Perform Counts Normalization.
#'
#' @param daobj Object created by DESeq2 or edgeR. Can be obtained through \code{ConductDA}.
#' @param org.anno.list List contains TxDb. Can be obtained through \code{PrepareOrgAnno}.
#' Used if \code{norm.type=="RPKM"} or \code{norm.type=="TPM"}. The gene ID type should match that of \code{rownames(daobj)}. Default: NULL.
#' @param gene.length.file Gene length file, tab-separated, should contains "Gene" (the gene ID type should match that of \code{rownames(daobj)}) and "Length" columns.
#' Used if \code{norm.type=="RPKM"} or \code{norm.type=="TPM"}. Default: NULL.
#' @param norm.type Normalization method, chosen from DESeq2, TMM, CPM, RPKM, TPM. Default: DESeq2.
#'
#' @return Matrix contains normalized counts.
#' @importFrom magrittr %>%
#' @importFrom DEFormats as.DESeqDataSet as.DGEList
#' @importFrom SummarizedExperiment colData
#' @importFrom DESeq2 estimateSizeFactors counts
#' @importFrom edgeR calcNormFactors cpm rpkm
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr select
#' @importFrom GenomicFeatures exonsBy
#' @importFrom GenomicRanges reduce width
#' @importFrom purrr set_names
#' @importFrom utils read.table
#' @export
#'
#' @examples
#' library(DESeq2)
#' library(holoReg)
#' count.file <- system.file("extdata", "snon_count.txt", package = "holoReg")
#' meta.file <- system.file("extdata", "snon_meta.txt", package = "holoReg")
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
#' cpm.normalized.counts <- CountNormalization(da.list$daobj, norm.type = "CPM")
CountNormalization <- function(daobj, org.anno.list = NULL, gene.length.file = NULL,
                               norm.type = c("DESeq2", "TMM", "CPM", "RPKM", "TPM")) {
  # check parameters
  norm.type <- match.arg(arg = norm.type)

  # identify analysis method
  if (class(daobj) == "DGEList") {
    if (norm.type == "DESeq2") {
      # convert to DESeqDataSet
      daobj <- DEFormats::as.DESeqDataSet(daobj)
      if (!"sizeFactor" %in% colnames(SummarizedExperiment::colData(daobj))) {
        daobj <- DESeq2::estimateSizeFactors(daobj)
      }
      normalized.matrix <- DESeq2::counts(daobj, normalized = TRUE)
      return(normalized.matrix)
    }
  } else if (class(daobj) == "DESeqDataSet") {
    if (norm.type == "DESeq2") {
      if (!"sizeFactor" %in% colnames(SummarizedExperiment::colData(daobj))) {
        daobj <- DESeq2::estimateSizeFactors(daobj)
      }
      normalized.matrix <- DESeq2::counts(daobj, normalized = TRUE)
      return(normalized.matrix)
    } else {
      # convert to DGEList
      daobj <- DEFormats::as.DGEList(daobj)
    }
  } else {
    stop("Input object is either DESeq2 or edgeR results!")
  }
  # use edgeR to calculate TMM, CPM, TPM and RPKM
  if (norm.type == "TMM") {
    if (all(daobj$samples$norm.factors == 1)) {
      daobj <- edgeR::calcNormFactors(daobj)
    }
    normalized.matrix <- edgeR::cpm(daobj, normalized.lib.sizes = TRUE)
  } else if (norm.type == "CPM") {
    normalized.matrix <- edgeR::cpm(daobj$counts)
  } else if (norm.type %in% c("RPKM", "TPM")) {
    if (!is.null(org.anno.list)) {
      gene.length <- GetGeneLength(org.anno.list = org.anno.list)
    } else if (!is.null(gene.length.file)) {
      gene.length <- utils::read.table(file = gene.length.file, header = TRUE, sep = "\t")
      if (!all(c("Gene", "Length") %in% colnames(gene.length))) {
        stop("gene length file should contains 'Gene' and 'Length' columns!")
      }
    } else {
      stop("Calculate RPKM/TPM needs org.anno.list (use PrepareOrgAnno to generate org.anno.list) or gene length file!")
    }
    raw.counts <- daobj$counts %>%
      as.data.frame() %>%
      tibble::rownames_to_column(var = "Gene")
    # remove ENS gene version information
    if (all(grepl("^ENS", raw.counts$Gene))) {
      raw.counts$Gene <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = as.character(raw.counts$Gene))
    }
    # check genes
    valid.genes <- intersect(unique(raw.counts$Gene), unique(gene.length$Gene))
    if (length(valid.genes) == 0) {
      rg.len <- ifelse(length(unique(raw.counts$Gene)) > 5, 5, length(unique(raw.counts$Gene)))
      g.len <- ifelse(length(unique(gene.length$Gene)) > 5, 5, length(unique(gene.length$Gene)))
      stop(
        "There is no overlap between genes in org.anno.list$TxDb (", paste(unique(gene.length$Gene)[1:g.len], collapse = ", "), ") and rownames(daobj) (", paste(unique(raw.counts$Gene)[1:rg.len], collapse = ", "),
        "). Please check the gene ID type and perform IDConversion!"
      )
    }
    raw.counts.length <- merge(raw.counts, gene.length, by = "Gene")
    raw.counts.length.vec <- as.numeric(raw.counts.length$Length)
    raw.counts.new <- raw.counts.length %>%
      dplyr::select(-Length) %>%
      tibble::column_to_rownames(var = "Gene") %>%
      as.matrix()
    normalized.matrix <- edgeR::rpkm(y = raw.counts.new, gene.length = raw.counts.length.vec)
    if (norm.type == "TPM") {
      normalized.matrix <- RPKM2TPM(normalized.matrix)
    }
  }
  return(normalized.matrix)
}
