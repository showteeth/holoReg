#' Identify TFs from Gene Expression Results.
#'
#' @param genes Input genes, can be a set of differentially expressed genes. When \code{method} is ChEA3/BART2,
#' the genes should be human/mouse genes (if not SYMBOL, automatically convert to SYMBOL). When \code{method} is TFEA.ChIP, the genes should be
#' human genes (if not ENTREZID, automatically convert to ENTREZID).
#' @param org.anno.list List contains OrgDB. Can be obtained through \code{PrepareOrgAnno}. Required when \code{method} is ChEA3/BART2. Default: NULL.
#' @param control.genes Human genes (if not ENTREZID, automatically convert to ENTREZID) as control set, can be a set of non-differentially expressed genes.
#' Required when \code{method} is TFEA.ChIP. Default: NULL.
#' @param method The method used to identify TFs, chosen from ChEA3, BART2, TFEA.ChIP. Default: ChEA3.
#' @param projet.name The name of the project. Default: NULL (DEbPeak).
#' @param library The output library type, chosen from meanRank, topRank, GTEx, ReMap,
#' Enrichr, ENCODE, ARCHS4, Literature. Used when \code{method} is ChEA3. Default: meanRank.
#' @param bart2.path BART2 path. Used when \code{method} is BART2. Default: NULL (conduct automatic detection).
#' @param filter.threshold The threshold used to filter the results. When \code{method} is ChEA3, filter on Score column.
#' When \code{method} is BART2, filter on pvalue column. When \code{method} is TFEA.ChIP, filter on pVal column. Default: NULL.
#'
#' @return Dataframe contains identified TFs.
#' @export
#' @importFrom S4Vectors metadata
#' @importFrom httr POST content
#' @importFrom jsonlite fromJSON
#' @importFrom utils read.table
#' @importFrom magrittr %>%
#' @importFrom AnnotationDbi columns
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr distinct select arrange desc mutate filter
#' @importFrom clusterProfiler bitr
#' @importFrom tidyr separate_rows
#' @importFrom rlang .data
#' @importFrom TFEA.ChIP GeneID2entrez contingency_matrix getCMstats rankTFs
#'
#' @examples
#' # library(DEbPeak)
#' # InferRegulator(genes = c("SMAD9","FOXO1","MYC","STAT1",'STAT3',"SMAD3"), method = "ChEA3", species = "Human")
InferRegulator <- function(genes, org.anno.list = NULL, control.genes = NULL,
                           method = c("ChEA3", "BART2", "TFEA.ChIP"), projet.name = NULL,
                           library = c(
                             "meanRank", "topRank", "GTEx", "ReMap",
                             "Enrichr", "ENCODE", "ARCHS4", "Literature"
                           ), bart2.path = NULL, filter.threshold = NULL) {
  # check parameters
  method <- match.arg(arg = method)
  library <- match.arg(arg = library)
  # obtain results
  if (method == "ChEA3") {
    if (is.null(org.anno.list)) {
      stop("ChEA3 requires org.anno.list, please provide (use PrepareOrgAnno to generate org.anno.list)!")
    }
    infer.res <- RunChEA3(genes = genes, org.anno.list = org.anno.list, projet.name = projet.name, library = library)
    # filter the results
    if (!is.null(filter.threshold)) {
      infer.res <- infer.res[infer.res$Score < filter.threshold, ]
    }
  } else if (method == "BART2") {
    if (is.null(org.anno.list)) {
      stop("BART2 requires org.anno.list, please provide (use PrepareOrgAnno to generate org.anno.list)!")
    }
    infer.res <- RunBART2(genes = genes, org.anno.list = org.anno.list, projet.name = projet.name, bart2.path = bart2.path)
    # filter the results
    if (!is.null(filter.threshold)) {
      infer.res <- infer.res[infer.res$pvalue < filter.threshold, ]
    }
  } else if (method == "TFEA.ChIP") {
    if (is.null(control.genes)) {
      stop("TFEA.ChIP requires control.genes, please provide!")
    }
    infer.res <- RunTFEA(genes = genes, control.genes = control.genes)
    # filter the results
    if (!is.null(filter.threshold)) {
      infer.res <- infer.res[infer.res$pVal < filter.threshold, ]
    }
  }
  return(infer.res)
}

CheckGeneType <- function(genes) {
  if (all(grepl("^ENS", genes))) {
    gene.type <- "ENSEMBL"
  } else if (all(grepl("^\\d+$", genes))) {
    gene.type <- "ENTREZID"
  } else {
    gene.type <- "SYMBOL"
  }
  return(gene.type)
}

#' Identify TFs from Gene Expression Results with ChEA3.
#'
#' @param genes Human/Mouse genes (if not SYMBOL, automatically convert to SYMBOL), can be a set of differentially expressed genes.
#' @param org.anno.list List contains OrgDB. Can be obtained through \code{PrepareOrgAnno}.
#' @param projet.name The name of the project used as Query Name. Default: NULL (DEbPeak).
#' @param library The output library type, choose from "meanRank", "topRank", "GTEx", "ReMap",
#' "Enrichr", "ENCODE", "ARCHS4", "Literature". Default: "meanRank".
#'
#' @return Dataframe contains identified TFs.
#' @export
#' @importFrom S4Vectors metadata
#' @importFrom httr POST content
#' @importFrom jsonlite fromJSON
#' @importFrom utils read.table
#' @importFrom magrittr %>%
#' @importFrom AnnotationDbi columns
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr distinct select arrange desc mutate filter
#' @importFrom clusterProfiler bitr
#' @importFrom tidyr separate_rows
#' @importFrom rlang .data
#' @examples
#' library(DEbPeak)
#' # # prepare annotation
#' # hsa.anno.list <- PrepareOrgAnno(org.db = "org.Hs.eg.db", txdb = "TxDb.Hsapiens.UCSC.hg38.knownGene", organism.code = "hsa")
#' # RunChEA3(genes = c("SMAD9","FOXO1","MYC","STAT1",'STAT3',"SMAD3"), org.anno.list = hsa.anno.list)
RunChEA3 <- function(genes, org.anno.list, projet.name = NULL,
                     library = c(
                       "meanRank", "topRank", "GTEx", "ReMap",
                       "Enrichr", "ENCODE", "ARCHS4", "Literature"
                     )) {
  # check parameters
  library <- match.arg(arg = library)
  # prepare org db
  org.anno.names <- names(org.anno.list)
  if (!"OrgDB" %in% org.anno.names) {
    stop("The required OrgDB is not in org.anno.list, please check (use PrepareOrgAnno to generate org.anno.list)!")
  }
  # check metadata
  org.anno.meta <- S4Vectors::metadata(org.anno.list$OrgDB)
  org.names <- org.anno.meta[org.anno.meta$name == "ORGANISM", "value"]
  org.species <- org.anno.meta[org.anno.meta$name == "SPECIES", "value"]
  if ((org.names %in% c("Mus musculus", "Homo sapiens")) || (org.species %in% c("Mouse", "Human"))) {
    gene.type <- CheckGeneType(genes)
    if (gene.type != "SYMBOL") {
      warning("The input genes are ", gene.type, ", ChEA3 requires SYMBOL as input. Now perform gene ID conversion with IDConversion!")
      gene.df <- data.frame(Gene = unique(genes))
      convert.id.df <- IDConversion(df = gene.df, org.anno.list = org.anno.list, gene.type = gene.type, gene.key = "Gene")
      convert.id.df <- convert.id.df %>%
        tidyr::separate_rows(.data[["SYMBOL"]], sep = ",,") %>%
        dplyr::filter(.data[["SYMBOL"]] != "NA") %>%
        dplyr::filter(!is.na(.data[["SYMBOL"]])) %>%
        dplyr::distinct(.data[["SYMBOL"]], .keep_all = TRUE) %>%
        as.data.frame()
      genes <- convert.id.df$SYMBOL
    }
    # prepare project name
    if (is.null(projet.name)) {
      projet.name <- "DEbPeak"
    }
    payload <- list(query_name = projet.name, gene_set = genes)
    # POST to ChEA3 server
    response <- httr::POST(
      url = "https://maayanlab.cloud/chea3/api/enrich/",
      body = payload, encode = "json"
    )
    json <- httr::content(response, "text")
    # results as list of R dataframes
    results <- jsonlite::fromJSON(json)
    # named vector
    result.vec <- c(
      "Integrated--meanRank", "Integrated--topRank", "GTEx--Coexpression", "ReMap--ChIP-seq",
      "Enrichr--Queries", "ENCODE--ChIP-seq", "ARCHS4--Coexpression", "Literature--ChIP-seq"
    )
    names(result.vec) <- c(
      "meanRank", "topRank", "GTEx", "ReMap",
      "Enrichr", "ENCODE", "ARCHS4", "Literature"
    )
    # select results
    select.result <- results[[result.vec[library]]]
    return(select.result)
  } else {
    stop("The ORGANISM of org.anno.list$OrgDB is not Mus musculus/Homo sapiens and the SPECIES of org.anno.list$OrgDB is not Mouse/Human.")
  }
}

#' Identify TFs from Gene Expression Results with BART2.
#'
#' @param genes Human/Mouse genes (if not SYMBOL, automatically convert to SYMBOL), can be a set of differentially expressed genes.
#' @param org.anno.list List contains OrgDB. Can be obtained through \code{PrepareOrgAnno}.
#' @param bart2.path BART2 path. Default: NULL (conduct automatic detection).
#' @param projet.name The name of the project used as Query Name. Default: NULL (DEbPeak).
#'
#' @return Dataframe contains identified TFs.
#' @export
#' @importFrom S4Vectors metadata
#' @importFrom magrittr %>%
#' @importFrom AnnotationDbi columns
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom dplyr distinct select arrange desc mutate filter
#' @importFrom clusterProfiler bitr
#' @importFrom tidyr separate_rows
#' @importFrom rlang .data
#' @importFrom utils read.table
#'
#' @examples
#' # library(DEbPeak)
#' # # prepare annotation
#' # hsa.anno.list <- PrepareOrgAnno(org.db = "org.Hs.eg.db", txdb = "TxDb.Hsapiens.UCSC.hg38.knownGene", organism.code = "hsa")
#' # RunBART2(genes = c("SMAD9","FOXO1","MYC","STAT1",'STAT3',"SMAD3"), org.anno.list = hsa.anno.list,
#' #          bart2.path = "~/anaconda3/envs/bart2/bin/bart2")
RunBART2 <- function(genes, org.anno.list, bart2.path = NULL, projet.name = NULL) {
  # prepare org db
  org.anno.names <- names(org.anno.list)
  if (!"OrgDB" %in% org.anno.names) {
    stop("The required OrgDB is not in org.anno.list, please check (use PrepareOrgAnno to generate org.anno.list)!")
  }
  # check metadata
  org.anno.meta <- S4Vectors::metadata(org.anno.list$OrgDB)
  org.names <- org.anno.meta[org.anno.meta$name == "ORGANISM", "value"]
  org.species <- org.anno.meta[org.anno.meta$name == "SPECIES", "value"]
  if ((org.names %in% c("Mus musculus", "Homo sapiens")) || (org.species %in% c("Mouse", "Human"))) {
    # check gene type
    gene.type <- CheckGeneType(genes)
    if (gene.type != "SYMBOL") {
      warning("The input genes are ", gene.type, ", BART2 requires SYMBOL as input. Now perform gene ID conversion with IDConversion!")
      gene.df <- data.frame(Gene = unique(genes))
      convert.id.df <- IDConversion(df = gene.df, org.anno.list = org.anno.list, gene.type = gene.type, gene.key = "Gene")
      convert.id.df <- convert.id.df %>%
        tidyr::separate_rows(.data[["SYMBOL"]], sep = ",,") %>%
        dplyr::filter(.data[["SYMBOL"]] != "NA") %>%
        dplyr::filter(!is.na(.data[["SYMBOL"]])) %>%
        dplyr::distinct(.data[["SYMBOL"]], .keep_all = TRUE) %>%
        as.data.frame()
      genes <- convert.id.df$SYMBOL
    }
    # get species
    if (org.names == "Mus musculus" || org.species == "Mouse") {
      spe.anno <- "mm10"
    } else if (org.names == "Homo sapiens" || org.species == "Human") {
      spe.anno <- "hg38"
    }
    # prepare tmp folder
    tmp.folder <- tempdir()
    # write genes to tmp file
    bart2.gene.file <- tempfile(pattern = "bart2_genes_", tmpdir = tmp.folder, fileext = ".txt")
    write.table(x = genes, file = bart2.gene.file, quote = FALSE, col.names = FALSE, row.names = FALSE)
    # get bart2 path
    if (is.null(bart2.path)) {
      # detect bart2 path
      bart2.path <- Sys.which("bart2")
      if (bart2.path == "") {
        stop("Can not find bart2 automatically, please specify the path!")
      }
    } else {
      bart2.path <- bart2.path
    }
    # prepare project name
    if (is.null(projet.name)) {
      projet.name <- "DEbPeak"
    }
    # prepare BART2 cmd
    out.folder <- file.path(tmp.folder, "bart2")
    bart2.cmd <- paste(
      bart2.path, "geneset", "-i", bart2.gene.file, "-s", spe.anno,
      "--outdir", out.folder, "-o", projet.name
    )
    # run command
    message(paste("Running BART2: ", bart2.cmd))
    bart2.status <- system(bart2.cmd, intern = TRUE)
    bart2.status.code <- attr(bart2.status, "status")
    if (!is.null(bart2.status.code)) {
      stop("Run BART2 error!")
    } else {
      message("Run BART2 successfully!")
    }
    # obtain results
    bart2.results.file <- file.path(out.folder, paste0(projet.name, "_bart_results.txt"))
    if (!file.exists(bart2.results.file)) {
      out.base <- basename(out.folder)
      all.tmp.dirs <- sort(dir(path = dirname(out.folder), pattern = out.base, full.names = TRUE))
      out.folder <- all.tmp.dirs[length(all.tmp.dirs)]
    }
    bart2.results.df <- read.table(file = bart2.results.file, sep = "\t", header = TRUE)
    # add rank, default rank: average rank of Wilcoxon P-value, Z-score and the maximum AUC among datasets
    # https://academic.oup.com/bioinformatics/article/34/16/2867/4956015?login=false
    bart2.results.df$Rank <- 1:nrow(bart2.results.df)
    return(bart2.results.df)
  } else {
    stop("The ORGANISM of org.anno.list$OrgDB is not Mus musculus/Homo sapiens and the SPECIES of org.anno.list$OrgDB is not Mouse/Human.")
  }
}

#' Identify TFs from Gene Expression Results with TFEA.ChIP.
#'
#' @param genes Human genes (if not ENTREZID, automatically convert to ENTREZID), can be a set of differentially expressed genes.
#' @param control.genes Human genes (if not ENTREZID, automatically convert to ENTREZID) as control set, can be a set of non-differentially expressed genes.
#'
#' @return Dataframe contains identified TFs with GSEA enrichment score.
#' @importFrom TFEA.ChIP GeneID2entrez contingency_matrix getCMstats rankTFs
#' @importFrom dplyr arrange desc
#' @importFrom magrittr %>%
#' @export
#'
#' @examples
#' # library(DEbPeak)
#' # genes = c("EGLN3","NFYA","ALS2","MYC","ARNT" )
#' # control.genes = c("MTX1", "OSTF1", "HDAC3", "MTG2", "OPA3")
#' # RunTFEA(genes = genes, control.genes = control.genes)
RunTFEA <- function(genes, control.genes) {
  # check input gene type
  gene.type <- CheckGeneType(genes)
  # control gene type
  control.gene.type <- CheckGeneType(control.genes)
  # gene id conversion
  if (gene.type != "ENTREZID") {
    message("Convert ", gene.type, " to ENTREZID (genes)!")
    genes.id <- TFEA.ChIP::GeneID2entrez(gene.IDs = genes, mode = "h2h")
  } else {
    genes.id <- genes
  }
  if (control.gene.type != "ENTREZID") {
    message("Convert ", control.gene.type, " to ENTREZID (control.genes)!")
    control.genes.id <- TFEA.ChIP::GeneID2entrez(gene.IDs = control.genes, mode = "h2h")
  } else {
    control.genes.id <- control.genes
  }
  # analysis
  contingency.matrix <- TFEA.ChIP::contingency_matrix(test_list = genes.id, control_list = control.genes.id)
  contingency.matrix.stats <- TFEA.ChIP::getCMstats(contMatrix_list = contingency.matrix)
  # rank TF
  TF.ranking <- TFEA.ChIP::rankTFs(resultsTable = contingency.matrix.stats, rankMethod = "gsea")
  # sort by ES
  TF.ranking <- TF.ranking %>% dplyr::arrange(desc(ES), arg.ES)
  return(TF.ranking)
}

#' Visualize the Identified TFs.
#'
#' @param infer.res The identidied result dataframe, can be the output of \code{\link{InferRegulator}}.
#' @param method The method used to identify TFs, choose from "ChEA3", "BART2", "TFEA.ChIP". Default: "ChEA3".
#' @param label.gene The highlight genes. Default: NULL.
#' @param point.alpha The point alpha of identify TFs. Default: 0.5.
#' @param label.color The text/point color for the highlight genes. Default: "red".
#'
#' @return A ggplot2 object.
#' @export
#' @importFrom ggplot2 aes_string ggplot geom_point theme_classic theme element_rect
#' @importFrom ggrepel geom_text_repel
#'
#' @examples
#' # library(DEbPeak)
#' # infer.res = InferRegulator(genes = c("SMAD9","FOXO1","MYC","STAT1",'STAT3',"SMAD3"),
#' #                            method = "ChEA3", species = "Human")
#' # infer.plot = RegulatorPlot(infer.res = infer.res, method = "ChEA3")
RegulatorPlot <- function(infer.res, method = c("ChEA3", "BART2", "TFEA.ChIP"), label.gene = NULL,
                          point.alpha = 0.5, label.color = "red") {
  # check parameters
  method <- match.arg(arg = method)
  # prepare data and mapping
  if (method == "ChEA3") {
    mapping <- aes_string(x = "Rank", y = "Score")
    label.mapping <- aes_string(x = "Rank", y = "Score", label = "TF")
    infer.res$Rank <- as.numeric(infer.res$Rank)
    infer.res$Score <- as.numeric(infer.res$Score)
  } else if (method == "BART2") {
    infer.res$Rank <- 1:nrow(infer.res)
    mapping <- aes_string(x = "Rank", y = "re_rank")
    label.mapping <- aes_string(x = "Rank", y = "re_rank", label = "TF")
    infer.res$Rank <- as.numeric(infer.res$Rank)
    infer.res$re_rank <- as.numeric(infer.res$re_rank)
  } else if (method == "TFEA.ChIP") {
    infer.res$Rank <- 1:nrow(infer.res)
    mapping <- aes_string(x = "Rank", y = "ES")
    label.mapping <- aes_string(x = "Rank", y = "ES", label = "TF")
    infer.res$Rank <- as.numeric(infer.res$Rank)
    infer.res$ES <- as.numeric(infer.res$ES)
  }
  # create basic plot
  basic.plot <- ggplot() +
    geom_point(data = infer.res, mapping = mapping, alpha = point.alpha) +
    theme_classic(base_size = 14) +
    theme(panel.background = element_rect(color = "black"))
  # label gene
  if (!is.null(label.gene)) {
    label.data <- infer.res[infer.res$TF %in% label.gene, ]
    final.plot <- basic.plot +
      geom_point(data = label.data, mapping = mapping, color = label.color) +
      geom_text_repel(
        data = label.data,
        color = label.color,
        mapping = label.mapping,
        box.padding = 1,
        nudge_y = 1, angle = 90, direction = "y"
      )
  } else {
    final.plot <- basic.plot
  }
  return(final.plot)
}
