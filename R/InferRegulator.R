#' Identify TFs from Gene Expression Results.
#'
#' @param genes Input genes, can be differentially expressed genes. When \code{method} is ChEA3/BART2,
#' the genes should be human/mouse genes (if not SYMBOL, automatically convert to SYMBOL). When \code{method} is TFEA.ChIP, the genes should be
#' human genes (if not ENTREZID, automatically convert to ENTREZID).
#' @param org.anno.list List contains OrgDB. Can be obtained through \code{PrepareOrgAnno}. Used when \code{method} is ChEA3/BART2. Default: NULL.
#' @param control.genes Human genes (if not ENTREZID, automatically convert to ENTREZID) as control set, can be a set of non-differentially expressed genes.
#' Required when \code{method} is TFEA.ChIP. Default: NULL.
#' @param method The method used to identify TFs, chosen from ChEA3, BART2, TFEA.ChIP. Default: ChEA3.
#' @param projet.name The name of the project. Default: NULL (holoReg).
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
#' # library(holoReg)
#' # # prepare annotation
#' # hsa.anno.list <- PrepareOrgAnno(org.db = "org.Hs.eg.db", txdb = "TxDb.Hsapiens.UCSC.hg38.knownGene", organism.code = "hsa")
#' # InferRegulator(genes = c("SMAD9","FOXO1","MYC","STAT1",'STAT3',"SMAD3"), method = "ChEA3", org.anno.list = hsa.anno.list)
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
      stop("TFEA.ChIP requires control.genes, please provide (can be non-DEGs)!")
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
#' @param projet.name The name of the project used as Query Name. Default: NULL (holoReg).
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
#' library(holoReg)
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
      projet.name <- "holoReg"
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
#' @param projet.name The name of the project used as Query Name. Default: NULL (holoReg).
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
#' # library(holoReg)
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
      projet.name <- "holoReg"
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
#' # library(holoReg)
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
  contingency.matrix.stats <- TFEA.ChIP::getCMstats(contingency.matrix)
  # rank TF
  TF.ranking <- TFEA.ChIP::rankTFs(resultsTable = contingency.matrix.stats, rankMethod = "gsea")
  # sort by ES
  TF.ranking <- TF.ranking %>% dplyr::arrange(desc(ES), arg.ES)
  return(TF.ranking)
}

#' Motif Discovery for RNA-seq.
#'
#' @param genes Input genes, can be a set of differentially expressed genes.
#' @param org.anno.list List contains BSgenome and TxDb. Can be obtained through \code{PrepareOrgAnno}.
#' @param genome Genome FASTA files (suitable for both HOMER and MEMEChIP) or pre-build genome info (e.g. mm10, suitable for HOMER).
#' @param up.dist The upstream distance from the TSS, used to extract promoter. Default: 3000bp.
#' @param down.dist The downstream distance from the TSS, used to extract promoter. Default: 3000bp.
#' @param method Method to perform motif discovery, chosen from HOMER (\code{findMotifsGenome.pl}) and MEMEChIP (\code{meme-chip}). Default: HOMER.
#' @param method.path Path to \code{findMotifsGenome.pl} or \code{meme-chip}. Default: NULL (conduct automatic detection).
#' @param method.paras Parameters for \code{findMotifsGenome.pl} or \code{meme-chip}. Possible values: "-len 8,10,12 -size -100,50 -S 25" (\code{findMotifsGenome.pl}) and
#' "-minw 4 -meme-nmotifs 25 -meme-p 4" for \code{meme-chip}.
#' @param motif.db Known motif database (map the discovered motifs to this known motif database), should be in meme format. Used when \code{method} is MEMEChIP.
#' Default: NULL (skip mapping).
#' @param bedtools.path Path to bedtools, required when \code{method} is MEMEChIP. Default: NULL (conduct automatic detection).
#' @param perl.lib.path Path to Perl modules (\code{PERL5LIB}), used when \code{method} is MEMEChIP. Default: NULL.
#' @param out.folder Folder to save motif discovery results. Default: NULL (current wording directory).
#' @param show.html Logical value, whether to show the results with pop-up window. Default: TRUE.
#'
#' @return Dataframe contains known motif enrichment results (\code{method} is HOMER) or motif discovery results (\code{method} is MEMEChIP).
#' @importFrom rlang .data
#' @importFrom magrittr %>%
#' @importFrom GenomicFeatures promoters
#' @importFrom tidyr separate_rows
#' @importFrom dplyr filter
#' @importFrom GenomeInfoDb seqlengths
#' @importFrom data.table fread
#' @export
#'
#' @examples
#' # library(holoReg)
#' # # prepare annotation
#' # mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
#' # the genes should match the gene ID type of org.anno.list$TxDb
# homer.res =
#' #   MD4RNA(genes = upsig.df$ENTREZID, org.anno.list = mmu.anno.list,
#' #          genome = "/path/to/mm10.fa",
#' #          method = "HOMER", up.dist = 3000, down.dist = 3000, # used to extract promoters
#' #          method.path = "~/anaconda3/bin/findMotifsGenome.pl",
#' #          method.paras = "-len 8,10,12 -size -100,50 -S 25", show.html = FALSE,
#' #          out.folder = "/path/to/MD4RNA_HOMER")
MD4RNA <- function(genes, org.anno.list, genome, up.dist = 3000, down.dist = 3000, method = c("HOMER", "MEMEChIP"),
                   method.path = NULL, method.paras = NULL, motif.db = NULL, bedtools.path = NULL, perl.lib.path = NULL,
                   out.folder = NULL, show.html = TRUE) {
  # check parameters
  method <- match.arg(arg = method)
  # extract promoter
  valid.pro.df <- ExtractPromoter(genes = genes, org.anno.list = org.anno.list, up.dist = up.dist, down.dist = down.dist)
  valid.pro.df$name <- paste(valid.pro.df$gene_id, valid.pro.df$name, sep = "|")
  valid.pro.df$gene_id <- NULL
  name <- "RNA"
  # run
  if (method == "HOMER") {
    motif.df <- RunHOMER(
      genome = genome, used.peak = valid.pro.df, name = name,
      homer.path = method.path, homer.paras = method.paras, out.folder = out.folder, show.html = show.html
    )
  } else {
    motif.df <- RunMEMEChIP(
      genome = genome, used.peak = valid.pro.df, name = name,
      meme.chip.path = method.path, meme.chip.paras = method.paras, motif.db = motif.db,
      bedtools.path = bedtools.path, perl.lib.path = perl.lib.path,
      out.folder = out.folder, show.html = show.html
    )
  }
  return(motif.df)
}

#' Prepare Motifs for chromVAR.
#'
#' @param source The source of motifs. Chosen from chromVARmotifs and JASPAR. Default: chromVARmotifs.
#' @param set.name The name of the motif set. Valid values: human_pwms_v1 (curated collection of human motifs from cisBP database),
#' mouse_pwms_v1 (curated collection of mouse motifs from cisBP database), human_pwms_v2 (filtered collection of human motifs from cisBP database),
#' mouse_pwms_v2 (filtered collection of mouse motifs from cisBP database), homer_pwms (motifs from HOMER), encode_pwms (motifs from ENCODE).
#' Required when \code{source}) is chromVARmotifs. Default: NULL.
#' @param JASPAR.db The used JASPAR database, e.g. JASPAR2020::JASPAR2020. Can be a string or object. Required when \code{source}) is JASPAR. Default: NULL.
#' @param motif.id The motif ID (Matrix ID), e.g. MA0373.1. If provided, ignore \code{species} and \code{collection}. Default: NULL.
#' @param species The species to get motifs, e.g. "Homo sapiens" or 9606 (TaxId). Used when \code{source}) is JASPAR. Default: NULL (all available motifs).
#' @param collection The motif collection. Valid values: CORE, CNE, PHYLOFACTS, SPLICE, POLII, FAM, PBM, PBM_HOMEO, PBM_HLH, UNVALIDATED. Default: CORE.
#'
#' @return A PWMatrixList.
#' @importFrom chromVAR getJasparMotifs
#' @importFrom TFBSTools getMatrixByID PFMatrixList
#' @export
#'
#' @examples
#' # motif set from chromVARmotifs
#' PrepareMotif(source = "chromVARmotifs", set.name = "mouse_pwms_v1")
#' # motif set from JASPAR2020 R package
#' PrepareMotif(source = "JASPAR", JASPAR.db = JASPAR2020::JASPAR2020)
#' PrepareMotif(source = "JASPAR", JASPAR.db = "JASPAR2020::JASPAR2020")
#' PrepareMotif(source = "JASPAR", JASPAR.db = "JASPAR2020::JASPAR2020", species = "Homo sapiens")
#' PrepareMotif(source = "JASPAR", JASPAR.db = "JASPAR2020::JASPAR2020", species = 9606)
#' # specific motifs
#' PrepareMotif(source = "JASPAR", JASPAR.db = "JASPAR2020::JASPAR2020", motif.id = "MA0373.1")
PrepareMotif <- function(source = c("chromVARmotifs", "JASPAR"), set.name = NULL, JASPAR.db = NULL,
                         motif.id = NULL, species = NULL, collection = "CORE") {
  # check parameters
  source <- match.arg(arg = source)
  # get motifs
  if (source == "chromVARmotifs") {
    if (!requireNamespace("chromVARmotifs", quietly = TRUE)) {
      stop(
        "Package 'chromVARmotifs' is required for source = 'chromVARmotifs'. ",
        "Please install it with: devtools::install_github('GreenleafLab/chromVARmotifs')."
      )
    }
    valid.name <- c("human_pwms_v1", "mouse_pwms_v1", "human_pwms_v2", "mouse_pwms_v2", "homer_pwms", "encode_pwms")
    if (is.null(set.name)) {
      stop("Please provide set.name, valid values: ", paste(valid.name, collapse = ", "))
    } else {
      if (set.name %in% valid.name) {
        var.env <- new.env()
        data(list = set.name, package = "chromVARmotifs", envir = var.env)
        motifs <- get(set.name, envir = var.env)
      } else {
        stop("The provided set.name: ", set.name, " is not valid, valid values: ", paste(valid.name, collapse = ", "))
      }
    }
  } else {
    if (is.null(JASPAR.db)) {
      stop("Please provide JASPAR.db, e.g. JASPAR2020::JASPAR2020.")
    } else {
      if (class(JASPAR.db) == "character") {
        JASPAR.db <- eval(parse(text = JASPAR.db))
      }
      if (is.null(motif.id)) {
        motifs <- chromVAR::getJasparMotifs(jaspar_db = JASPAR.db, species = species, collection = collection)
        if (length(motifs) == 0) {
          stop("There is no valid motif, please check species and collection.")
        }
      } else {
        motifs <- TFBSTools::getMatrixByID(JASPAR.db, ID = motif.id)
        if (length(motif.id) == 1) {
          motifs <- TFBSTools::PFMatrixList(motifs)
          names(motifs) <- motif.id
        }
      }
    }
  }
  return(motifs)
}

#' Run chromVAR to Identify Motifs Associated with Variability in Chromatin Accessibility.
#'
#' @param daobj Object created by DESeq2 or edgeR. Can be obtained through \code{Load2DDS}.
#' Rownames should be chr:start-end|geneId|annoType (the count matrix can be obtained through \code{PeakMatrix}).
#' @param org.anno.list List contains BSgenome. Can be obtained through \code{PrepareOrgAnno}.
#' @param motif A PWMatrixList. Can be obtained through \code{PrepareMotif}.
#' @param min.count A peak is considered to be detected if the corresponding number of read counts is >= \code{min.count}. Default: 1.
#' @param group.key Column represents sample group information. Default: NULL (infer from the design of \code{daobj}).
#' @param ref.group Reference group name. When set NULL, select first element of groups. Default: NULL.
#' @param signif Significance criterion to get motifs with differential deviations, chosen from padj, pvalue. Default: padj.
#' @param signif.threshold Significance threshold to get motifs with differential deviations. Default: 0.05.
#'
#' @return List contains chromVARDeviations object, deviation Z-scores, bias corrected deviations, variability of motif sets across samples,
#' differential analysis of deviations between groups (all results, significant results, up/down results).
#' @importFrom DESeq2 counts
#' @importFrom magrittr %>%
#' @importFrom dplyr mutate arrange select filter if_any everything n
#' @importFrom tidyr separate
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @importFrom tibble rownames_to_column column_to_rownames
#' @importFrom SummarizedExperiment SummarizedExperiment rowData
#' @importFrom chromVAR addGCBias filterPeaks computeDeviations deviationScores deviations computeVariability differentialDeviations
#' @importFrom motifmatchr matchMotifs
#' @export
#'
#' @examples
#' library(holoReg)
#' # prepare annotations
#' mmu.anno.list <- PrepareOrgAnno(
#'   org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene",
#'   organism.code = "mmu", bsgenome = "BSgenome.Mmusculus.UCSC.mm10"
#' )
#' # metadata contains sample group information
#' atac.meta.file <- system.file("extdata", "RA_ATAC_meta.txt", package = "holoReg")
#' # processed peak count matrix, the feature is consist of peak region, gene, and annotated region.
#' atac.counts.file <- system.file("extdata", "RA_ATAC_count.txt", package = "holoReg")
#' dds.atac <- Load2DDS(
#'   meta.file = atac.meta.file, # sample metadata
#'   group.key = "condition", # column in meta.file contains sample group information
#'   count.file = atac.counts.file, # single file contains count matrix of all samples
#'   count.folder = NULL, # folder contains count matrix file of every sample
#'   return.dds = TRUE
#' )
#' # prepare motif
#' motif <- PrepareMotif(source = "chromVARmotifs", name = "homer_pwms")
#' # run chromVAR
#' chromvar.list <- RunchromVAR(
#'   daobj = dds.atac, org.anno.list = mmu.anno.list, motif = motif,
#'   group.key = "condition", ref.group = "WT"
#' )
RunchromVAR <- function(daobj, org.anno.list, motif, min.count = 1, group.key = NULL, ref.group = NULL,
                        signif = "padj", signif.threshold = 0.05) {
  # identify analysis method
  if (class(daobj) == "DGEList") {
    message("The daobj is from edgeR (DGEList)!")
    count.df <- daobj$counts
    meta.df <- daobj$samples %>% as.data.frame()
  } else if (class(daobj) == "DESeqDataSet") {
    count.df <- DESeq2::counts(daobj, normalized = FALSE)
    meta.df <- daobj@colData %>% as.data.frame()
  } else {
    stop("Input object is either DESeq2 or edgeR results!")
  }
  # prepare annotations
  org.anno.names <- names(org.anno.list)
  if (!"BSgenome" %in% org.anno.names) {
    stop("The required BSgenome is not in org.anno.list. You can use PrepareOrgAnno to generate org.anno.list!")
  }
  bsgenome.obj <- org.anno.list$BSgenome
  # check motif
  valid.motif.class <- c("PFMatrix", "PFMatrixList", "PWMatrix", "PWMatrixList")
  if (!(class(motif) %in% valid.motif.class)) {
    stop("The motif is not valid, valid classes of motif are: ", paste(valid.motif.class, collapse = ", "))
  }
  # prepare peaks
  peaks.df <- data.frame(Peak = rownames(count.df), order = 1:nrow(count.df)) %>%
    dplyr::mutate(name = Peak) %>%
    tidyr::separate(col = Peak, into = c("Peak", "Peak_Gene", "Peak_Type"), sep = "\\|") %>%
    dplyr::arrange(order) %>%
    dplyr::select(c(Peak, name)) %>%
    tidyr::separate(col = Peak, into = c("seqnames", "region"), sep = ":") %>%
    tidyr::separate(col = region, into = c("start", "end"), sep = "-") %>%
    dplyr::select(c("seqnames", "start", "end", "name"))
  peaks.df <- peaks.df %>% dplyr::filter(!dplyr::if_any(dplyr::everything(), is.na))
  if (nrow(peaks.df) == 0) {
    stop("There is no valid peaks, please check the rownames of daobj (chr:start-end|geneId|annoType). You can use PeakMatrix to generate the count matrix!")
  }
  # check chromosome
  if (class(bsgenome.obj) == "BSgenome") {
    bsgenome.chrs <- rownames(as.data.frame(bsgenome.obj@seqinfo)) %>% unique()
  } else if (class(bsgenome.obj) == "DNAStringSet") {
    bsgenome.chrs <- names(bsgenome.obj) %>% unique()
  }
  peak.chrs <- peaks.df$seqnames %>% unique()
  valid.chrs <- intersect(peak.chrs, bsgenome.chrs)
  peak.uniq.chrs <- setdiff(peak.chrs, valid.chrs)
  if (length(valid.chrs) == 0) {
    stop(
      "The chromosomes between org.anno.list$BSgenome and rownames of daobj (chr:start-end|geneId|annoType) differ.",
      " Chromosomes in org.anno.list$BSgenome: ", paste(bsgenome.chrs, collapse = ", "),
      ". Chromosomes in rownames of daobj: ", paste(peak.chrs, collapse = ", "), ". Please use the valid org.anno.list$BSgenome!"
    )
  } else if (length(peak.uniq.chrs) > 0) {
    message("Remove peaks with chr(s): ", paste(peak.uniq.chrs, collapse = ", "))
    peaks.df <- peaks.df[peaks.df$seqnames %in% valid.chrs, ]
  }
  peaks.gr <- GenomicRanges::makeGRangesFromDataFrame(
    df = peaks.df, keep.extra.columns = TRUE, ignore.strand = TRUE,
    seqnames.field = "seqnames", start.field = "start", end.field = "end",
    starts.in.df.are.0based = TRUE
  )
  # prepare count matrix
  rownames(count.df) <- NULL
  count.mat <- as.matrix(count.df)
  # prepare sample annotation
  metadata <- meta.df %>%
    tibble::rownames_to_column(var = "SYBsampleSYB") %>%
    dplyr::mutate(order = 1:n())
  sample.depth <- data.frame(depth = apply(count.df, 2, sum)) %>% tibble::rownames_to_column(var = "SYBsampleSYB")
  sample.anno <- merge(metadata, sample.depth, by = "SYBsampleSYB") %>%
    tibble::column_to_rownames(var = "SYBsampleSYB") %>%
    dplyr::arrange(order) %>%
    dplyr::select(-order)
  # create object
  range.obj <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = count.mat),
    rowRanges = peaks.gr,
    colData = sample.anno
  )
  # run chromVAR
  set.seed(1234)
  range.obj <- chromVAR::addGCBias(range.obj, genome = bsgenome.obj)
  range.filtered <- chromVAR::filterPeaks(range.obj, min_fragments_per_peak = min.count)
  motif.ix <- motifmatchr::matchMotifs(motif, range.filtered, genome = bsgenome.obj)
  dev <- chromVAR::computeDeviations(object = range.filtered, annotations = motif.ix)
  z.scores <- chromVAR::deviationScores(dev)
  dev.scores <- chromVAR::deviations(dev)
  variability <- chromVAR::computeVariability(dev)
  # get metadata
  meta.info <- dev@colData %>% as.data.frame()
  # get group key
  if (is.null(group.key)) {
    dsg.vec <- daobj@design %>% as.character()
    dsg <- setdiff(dsg.vec, "~")[1]
    if (!(dsg %in% colnames(meta.info))) {
      stop("The group.key is NULL and the inferred group.key from design of daobj is invalid: ", dsg, ". Valid values: ", paste(setdiff(colnames(meta.info), "depth"), collapse = ", "))
    } else {
      message("The group.key is NULL, infer from design of daobj: ", dsg)
      group.key <- dsg
    }
  }
  groups <- unique(as.character(meta.info[, group.key]))
  if (length(groups) > 2) {
    stop("The group.key: ", group.key, " contains more than two categories: ", paste(groups, collapse = ", "), ". Please modify meta.file and re-run Load2DDS!")
  }
  # differential analysis: modified from https://github.com/GreenleafLab/ChrAccR/blob/43d010896dc95cedac3a8ea69aae3f67b2ced910/R/report_atac_differential.R#L312
  diff.dev <- chromVAR::differentialDeviations(dev, groups = group.key, alternative = "two.sided", parametric = TRUE)
  # prepare differential result table
  diff.df <- data.frame(
    motif = rownames(z.scores),
    name = SummarizedExperiment::rowData(dev)$name,
    stringsAsFactors = FALSE
  )
  rownames(diff.df) <- NULL
  # prepare ref group and treat group
  if (is.null(ref.group)) {
    ref.group <- groups[1]
  } else if (!ref.group %in% groups) {
    stop("The ref.group you provided is not in ", paste(groups, collapse = ", "))
  }
  treat.group <- setdiff(groups, ref.group)
  # get ref and treat samples
  ref.samples <- meta.info[meta.info[, group.key] == ref.group, ] %>% rownames()
  treat.samples <- meta.info[meta.info[, group.key] == treat.group, ] %>% rownames()
  # get mean Deviation Z-Score
  ref.zscores <- z.scores[, ref.samples, drop = FALSE]
  treat.zscores <- z.scores[, treat.samples, drop = FALSE]
  ref.zscores.col <- paste0("meanDeviationZScore_", ref.group)
  treat.zscores.col <- paste0("meanDeviationZScore_", treat.group)
  diff.df[, ref.zscores.col] <- rowMeans(ref.zscores, na.rm = TRUE)
  diff.df[, treat.zscores.col] <- rowMeans(treat.zscores, na.rm = TRUE)
  diff.df[, "meanDeviationZScoreDiff"] <- diff.df[, treat.zscores.col] - diff.df[, ref.zscores.col]
  # get mean Deviation
  ref.dev <- dev.scores[, ref.samples, drop = FALSE]
  treat.dev <- dev.scores[, treat.samples, drop = FALSE]
  ref.dev.col <- paste0("meanDeviation_", ref.group)
  treat.dev.col <- paste0("meanDeviation_", treat.group)
  diff.df[, ref.dev.col] <- rowMeans(ref.dev, na.rm = TRUE)
  diff.df[, treat.dev.col] <- rowMeans(treat.dev, na.rm = TRUE)
  diff.df[, "meanDeviationDiff"] <- diff.df[, treat.dev.col] - diff.df[, ref.dev.col]
  # get p value
  diff.df[, "pvalue"] <- diff.dev[, "p_value"]
  diff.df[, "padj"] <- diff.dev[, "p_value_adjusted"]
  diff.df <- diff.df[order(abs(diff.df$meanDeviationZScoreDiff), decreasing = T), ]
  rownames(diff.df) <- diff.df$motif
  diff.df$motif <- NULL
  diff.sig <- diff.df[diff.df[signif] < signif.threshold, ]
  # distinguish up and down
  diff.upsig <- diff.sig[diff.sig$meanDeviationZScoreDiff > 0, ]
  diff.downsig <- diff.sig[diff.sig$meanDeviationZScoreDiff < 0, ]

  return(list(
    devobj = dev, DeviationZScore = z.scores, Deviation = dev.scores, Variability = variability,
    DiffDeviationAll = diff.df, SigResults = diff.sig,
    UpSigResults = diff.upsig, DownSigResults = diff.downsig
  ))
}

#' Visualize the Identified TFs.
#'
#' @param infer.res Dataframe (output by \code{\link{InferRegulator}}) or list (output by \code{\link{RunchromVAR}}) contains identified TFs.
#' @param method The method used to identify TFs, chosen from ChEA3, BART2, TFEA.ChIP, chromVAR. Default: ChEA3.
#' @param reg The regulation type, used when \code{infer.res} is output by \code{\link{RunchromVAR}}. Chosen from Up and Down. Default: Up.
#' @param point.alpha Transparency of points. Default: 0.5.
#' @param label.tf Vector contains TFs to label.
#' The TFs should match the \code{TF}/\code{name} column when \code{infer.res} is output by \code{\link{InferRegulator}}/\code{\link{RunchromVAR}},
#' Default: NULL (use \code{label.num}).
#' @param label.num Top number of TFs to label. When \code{label.tf} is NULL, use this to determine TFs to label. Default: NULL.
#' @param label.color The text/point color for the labeled TFs. Default: red.
#'
#' @return A ggplot2 object.
#' @export
#' @importFrom ggplot2 aes_string ggplot geom_point theme_classic theme element_rect
#' @importFrom ggrepel geom_text_repel
#'
#' @examples
#' # library(holoReg)
#' # prepare annotations
#' # hsa.anno.list <- PrepareOrgAnno(org.db = "org.Hs.eg.db", txdb = "TxDb.Hsapiens.UCSC.hg38.knownGene", organism.code = "hsa")
#' # infer.res = InferRegulator(genes = c("SMAD9","FOXO1","MYC","STAT1",'STAT3',"SMAD3"),
#' #                            method = "ChEA3", org.anno.list = hsa.anno.list)
#' # infer.plot = RegulatorPlot(infer.res = infer.res, method = "ChEA3")
RegulatorPlot <- function(infer.res, method = c("ChEA3", "BART2", "TFEA.ChIP", "chromVAR"),
                          reg = c("Up", "Down"), point.alpha = 0.5,
                          label.tf = NULL, label.num = NULL, label.color = "red") {
  # check parameters
  method <- match.arg(arg = method)
  reg <- match.arg(arg = reg)
  # prepare data and mapping
  if (method == "ChEA3") {
    CheckColumns(df = infer.res, columns = c("Rank", "Score", "TF"))
    mapping <- aes_string(x = "Rank", y = "Score")
    label.mapping <- aes_string(x = "Rank", y = "Score", label = "TF")
    infer.res$Rank <- as.numeric(infer.res$Rank)
    infer.res$Score <- as.numeric(infer.res$Score)
  } else if (method == "BART2") {
    infer.res$Rank <- 1:nrow(infer.res)
    CheckColumns(df = infer.res, columns = c("Rank", "re_rank", "TF"))
    mapping <- aes_string(x = "Rank", y = "re_rank")
    label.mapping <- aes_string(x = "Rank", y = "re_rank", label = "TF")
    infer.res$Rank <- as.numeric(infer.res$Rank)
    infer.res$re_rank <- as.numeric(infer.res$re_rank)
  } else if (method == "TFEA.ChIP") {
    infer.res$Rank <- 1:nrow(infer.res)
    CheckColumns(df = infer.res, columns = c("Rank", "ES", "TF"))
    mapping <- aes_string(x = "Rank", y = "ES")
    label.mapping <- aes_string(x = "Rank", y = "ES", label = "TF")
    infer.res$Rank <- as.numeric(infer.res$Rank)
    infer.res$ES <- as.numeric(infer.res$ES)
  } else if (method == "chromVAR") {
    if (reg == "Up") {
      if ("UpSigResults" %in% names(infer.res)) {
        infer.res <- infer.res$UpSigResults
      } else {
        stop("UpSigResults is not in infer.res, please check infer.res (should be the output of RunchromVAR, a list)!")
      }
    } else if (reg == "Down") {
      if ("DownSigResults" %in% names(infer.res)) {
        infer.res <- infer.res$DownSigResults
      } else {
        stop("DownSigResults is not in infer.res, please check infer.res (should be the output of RunchromVAR, a list)!")
      }
    }
    infer.res$Rank <- 1:nrow(infer.res)
    CheckColumns(df = infer.res, columns = c("Rank", "meanDeviationZScoreDiff", "name"))
    mapping <- aes_string(x = "Rank", y = "meanDeviationZScoreDiff")
    label.mapping <- aes_string(x = "Rank", y = "meanDeviationZScoreDiff", label = "name")
    infer.res$Rank <- as.numeric(infer.res$Rank)
    infer.res$meanDeviationZScoreDiff <- as.numeric(infer.res$meanDeviationZScoreDiff)
  }
  # create basic plot
  basic.plot <- ggplot() +
    geom_point(data = infer.res, mapping = mapping, alpha = point.alpha) +
    theme_classic(base_size = 14) +
    theme(panel.background = element_rect(color = "black"))
  if (is.null(label.tf)) {
    if (!is.null(label.num)) {
      label.data <- infer.res[1:label.num, ]
    } else {
      return(basic.plot)
    }
  } else if (length(label.tf) >= 1) {
    label.var <- lapply(label.mapping, all.vars)$label
    label.data <- infer.res[infer.res[, label.var] %in% label.tf, ]
    if (nrow(label.data) == 0) {
      warning("No valid TF detected to label, please check label.tf!")
      return(basic.plot)
    }
  }
  final.plot <- basic.plot +
    geom_point(data = label.data, mapping = mapping, color = label.color) +
    ggrepel::geom_text_repel(
      data = label.data,
      color = label.color,
      mapping = label.mapping,
      box.padding = 1,
      nudge_y = 1, angle = 90, direction = "y"
    )
  return(final.plot)
}

#' Visualize the Identified TFs Interactively.
#'
#' @param infer.res Dataframe (output by \code{\link{InferRegulator}}) or list (output by \code{\link{RunchromVAR}}) contains identified TFs.
#' @param method The method used to identify TFs, chosen from ChEA3, BART2, TFEA.ChIP, chromVAR. Default: ChEA3.
#' @param reg The regulation type, used when \code{infer.res} is output by \code{\link{RunchromVAR}}. Chosen from Up and Down. Default: Up.
#' @param point.alpha Transparency of points. Default: 0.5.
#'
#' @return A plotly object.
#' @export
#' @importFrom ggplot2 aes_string ggplot geom_point theme_classic theme element_rect
#' @importFrom plotly ggplotly
#'
#' @examples
#' # library(holoReg)
#' # prepare annotations
#' # hsa.anno.list <- PrepareOrgAnno(org.db = "org.Hs.eg.db", txdb = "TxDb.Hsapiens.UCSC.hg38.knownGene", organism.code = "hsa")
#' # infer.res = InferRegulator(genes = c("SMAD9","FOXO1","MYC","STAT1",'STAT3',"SMAD3"),
#' #                            method = "ChEA3", org.anno.list = hsa.anno.list)
#' RegulatorPloti(infer.res = infer.res, method = "ChEA3")
RegulatorPloti <- function(infer.res, method = c("ChEA3", "BART2", "TFEA.ChIP", "chromVAR"),
                           reg = c("Up", "Down"), point.alpha = 0.5) {
  # check parameters
  method <- match.arg(arg = method)
  reg <- match.arg(arg = reg)
  # prepare data and mapping
  if (method == "ChEA3") {
    CheckColumns(df = infer.res, columns = c("Rank", "Score", "TF"))
    mapping <- aes_string(x = "Rank", y = "Score", label = "TF")
    infer.res$Rank <- as.numeric(infer.res$Rank)
    infer.res$Score <- as.numeric(infer.res$Score)
  } else if (method == "BART2") {
    infer.res$Rank <- 1:nrow(infer.res)
    CheckColumns(df = infer.res, columns = c("Rank", "re_rank", "TF"))
    mapping <- aes_string(x = "Rank", y = "re_rank", label = "TF")
    infer.res$Rank <- as.numeric(infer.res$Rank)
    infer.res$re_rank <- as.numeric(infer.res$re_rank)
  } else if (method == "TFEA.ChIP") {
    infer.res$Rank <- 1:nrow(infer.res)
    CheckColumns(df = infer.res, columns = c("Rank", "ES", "TF"))
    mapping <- aes_string(x = "Rank", y = "ES", label = "TF")
    infer.res$Rank <- as.numeric(infer.res$Rank)
    infer.res$ES <- as.numeric(infer.res$ES)
  } else if (method == "chromVAR") {
    if (reg == "Up") {
      if ("UpSigResults" %in% names(infer.res)) {
        infer.res <- infer.res$UpSigResults
      } else {
        stop("UpSigResults is not in infer.res, please check infer.res (should be the output of RunchromVAR, a list)!")
      }
    } else if (reg == "Down") {
      if ("DownSigResults" %in% names(infer.res)) {
        infer.res <- infer.res$DownSigResults
      } else {
        stop("DownSigResults is not in infer.res, please check infer.res (should be the output of RunchromVAR, a list)!")
      }
    }
    infer.res$Rank <- 1:nrow(infer.res)
    CheckColumns(df = infer.res, columns = c("Rank", "meanDeviationZScoreDiff", "name"))
    mapping <- aes_string(x = "Rank", y = "meanDeviationZScoreDiff", label = "name")
    infer.res$Rank <- as.numeric(infer.res$Rank)
    infer.res$meanDeviationZScoreDiff <- as.numeric(infer.res$meanDeviationZScoreDiff)
  }
  # create basic plot
  basic.plot <- ggplot(data = infer.res, mapping = mapping) +
    geom_point(alpha = point.alpha) +
    theme_classic(base_size = 14) +
    theme(panel.background = element_rect(color = "black"))
  return(plotly::ggplotly(basic.plot))
}
