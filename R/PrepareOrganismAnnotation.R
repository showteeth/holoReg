#' Extract Existing Organism Annotations (OrgDB, TxDb, BSgenome) from AnnotationHub/Bioconductor.
#'
#' @param species Scientific name (case-insensitive). For example, the scientific name of Human is Homo sapiens. Default: NULL.
#' @param tax.id Taxonomy ID. For example, the taxonomy ID of Homo sapiens is 9606.
#' When \code{species} and \code{tax.id} are NULL, output all available annotation resources. Default: NULL.
#' @param BioC.maintain Logical value, whether to remove non-Bioconductor-maintained annotation resources. Default: TRUE.
#'
#' @return List contains OrgDB, TxDb, and BSgenome.
#' @importFrom magrittr %>%
#' @importFrom AnnotationHub AnnotationHub mcols query
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr filter
#' @importFrom BSgenome available.genomes
#' @export
#'
#' @examples
#' # get all available annotation resources
#' all.anno.list <- ExistOrgAnno()
#' # get human annotation resources
#' hs.anno.list <- ExistOrgAnno(species = "homo sapiens")
#' hs.anno.list <- ExistOrgAnno(tax.id = 9606)
ExistOrgAnno <- function(species = NULL, tax.id = NULL, BioC.maintain = TRUE) {
  ah <- AnnotationHub::AnnotationHub()
  org.db <- AnnotationHub::query(ah, "OrgDb")
  org.db.df <- AnnotationHub::mcols(org.db) %>%
    as.data.frame() %>%
    tibble::rownames_to_column(var = "ah_id")
  txdb.db <- AnnotationHub::query(ah, "TxDb")
  txdb.db.df <- AnnotationHub::mcols(txdb.db) %>%
    as.data.frame() %>%
    tibble::rownames_to_column(var = "ah_id")
  bsgenome.df <- BSgenome::available.genomes(splitNameParts = TRUE) %>%
    as.data.frame()
  if (isTRUE(BioC.maintain)) {
    message("BioC.maintain is TRUE, only keep annotation resources maintained by Bioconductor (BSgenome does not support filtering).")
    org.db.df <- org.db.df %>%
      dplyr::filter(grepl(pattern = "maintainer@bioconductor.org", x = maintainer))
    txdb.db.df <- txdb.db.df %>%
      dplyr::filter(grepl(pattern = "maintainer@bioconductor.org", x = maintainer))
  }
  if (is.null(species) && is.null(tax.id)) {
    message("Both species and tax.id are NULL, return all available annotation resources.")
    return(list(OrgDB = org.db.df, TxDb = txdb.db.df, BSgenome = bsgenome.df))
  } else {
    if (is.null(tax.id)) {
      org.valid.idx <- grepl(pattern = species, x = org.db.df$species, ignore.case = TRUE)
      org.db.used <- org.db.df[org.valid.idx, ]
      txdb.valid.idx <- grepl(pattern = species, x = txdb.db.df$species, ignore.case = TRUE)
      txdb.db.used <- txdb.db.df[txdb.valid.idx, ]
    } else {
      org.db.used <- org.db.df[org.db.df$taxonomyid == tax.id, ]
      txdb.db.used <- txdb.db.df[txdb.db.df$taxonomyid == tax.id, ]
    }
    if (nrow(org.db.used) == 0) {
      message("There is no OrgDB for species: ", species)
    } else if (nrow(org.db.used) > 1) {
      message("There are more than one OrgDB for species: ", species, ". Please select one!")
    }
    if (nrow(txdb.db.used) == 0) {
      message("There is no TxDb for species: ", species)
    } else if (nrow(txdb.db.used) > 1) {
      message("There are more than one TxDb for species: ", species, ". Please select one!")
    }
    message("BSgenome does not support filtering based on species or tax.id!")
    return(list(OrgDB = org.db.used, TxDb = txdb.db.used, BSgenome = bsgenome.df))
  }
}

# create OrgDb from AnnotationHub or eggNOG-mapper
CreateOrgDb <- function(ah.orgdb.df = NULL, emapper.out = NULL, gene.map = NULL, tax.id = NULL, species = NULL, out.folder = NULL) {
  if (!is.null(emapper.out)) {
    # prepare species information
    if (is.null(species)) {
      stop("Please provide species (scientific name), such as Homo sapiens!")
    }
    if (is.null(tax.id)) {
      message("tax.id is NULL, set to 1234567")
      tax.id <- 1234567
    }
    species.vec <- strsplit(species, split = " +")[[1]]
    genus <- species.vec[1]
    species.used <- paste(species.vec[2:length(species.vec)], collapse = "_")
    # prepare output folder
    if (is.null(out.folder)) {
      out.folder <- getwd()
    }
    # create output folder
    if (!dir.exists(out.folder)) {
      message(out.folder, " does not exist, create automatically!")
      dir.create(out.folder, recursive = TRUE)
    }
    # read emapper out
    emapper.df <- data.table::fread(emapper.out) %>% as.data.frame()
    CheckColumns(emapper.df, c("#query", "GOs", "KEGG_ko"))
    # GO information
    emapper.go <- emapper.df[, c("#query", "GOs")] %>%
      purrr::set_names(c("GID", "GO")) %>%
      dplyr::distinct(.keep_all = TRUE) %>%
      tidyr::separate_rows(GO, sep = ",") %>%
      dplyr::distinct(.keep_all = TRUE) %>%
      dplyr::filter(!grepl("-", GO)) %>%
      dplyr::filter(!is.na(GO)) %>%
      dplyr::mutate(EVIDENCE = "IEA")
    # KEGG information
    emapper.kegg <- emapper.df[, c("#query", "KEGG_ko")] %>%
      purrr::set_names(c("GID", "KEGG")) %>%
      dplyr::distinct(.keep_all = TRUE) %>%
      tidyr::separate_rows(KEGG, sep = ",") %>%
      dplyr::distinct(.keep_all = TRUE) %>%
      dplyr::filter(!grepl("-", KEGG)) %>%
      dplyr::filter(!is.na(KEGG)) %>%
      dplyr::mutate(KEGG = gsub("ko:", "", KEGG))
    # Gene information
    if (!is.null(gene.map)) {
      emapper.gene <- emapper.df[, c("#query"), drop = FALSE]
      colnames(emapper.gene) <- "GID"
      # check common genes
      gene.map.genes <- gene.map[, 1]
      common.genes <- intersect(gene.map.genes, emapper.gene$GID)
      # check valid columns: used in PeakAnno
      valid.columns <- c("ENTREZID", "ENSEMBL", "SYMBOL", "GENENAME")
      common.columns <- intersect(valid.columns, colnames(gene.map)[2:ncol(gene.map)])
      if (length(common.genes) == 0 || length(common.columns) == 0) {
        if (length(common.genes) == 0) {
          warnings("The first column of gene.map does not match GID in emapper.out, skip gene.map.")
        }
        if (length(common.columns) == 0) {
          warnings("There is no valid column (ENTREZID/ENSEMBL/SYMBOL/GENENAME) detected in gene.map, skip gene.map.")
        }
        emapper.gene <- emapper.df[, c("#query", "Description", "Preferred_name")] %>%
          purrr::set_names(c("GID", "GENENAME", "SYMBOL")) %>%
          dplyr::mutate(SYMBOL = ifelse(grepl(pattern = "-", x = SYMBOL), GID, paste(GID, SYMBOL, sep = "|")))
      } else {
        emapper.gene <- merge(emapper.gene, gene.map, by.x = "GID", by.y = colnames(gene.map)[1], all.x = TRUE)
        emapper.gene[is.na(emapper.gene)] <- ""
      }
    } else {
      emapper.gene <- emapper.df[, c("#query", "Description", "Preferred_name")] %>%
        purrr::set_names(c("GID", "GENENAME", "SYMBOL")) %>%
        dplyr::mutate(SYMBOL = ifelse(grepl(pattern = "-", x = SYMBOL), GID, paste(GID, SYMBOL, sep = "|")))
    }
    # check the existence of orgdb
    specStr <- paste0(toupper(substr(genus, 1, 1)), species.used)
    org.db.name <- paste0("org.", specStr, ".eg.db")
    message(org.db.name)
    if (!require(org.db.name, quietly = TRUE, character.only = TRUE)) {
      org.db.path <-
        AnnotationForge::makeOrgPackage(
          gene_info = emapper.gene,
          go = emapper.go,
          kegg = emapper.kegg,
          version = "1.0",
          maintainer = "holoReg <songyb0519@gmail.com>",
          author = "holoReg <songyb0519@gmail.com>",
          outputDir = out.folder,
          tax_id = tax.id,
          genus = genus,
          species = species.used,
          goTable = "go"
        )
      install.packages(org.db.path, repos = NULL, type = "source")
      suppressWarnings(suppressMessages(library(basename(org.db.path), character.only = TRUE)))
      org.db <- get(basename(org.db.path))
    } else {
      message(org.db.name, " exists, skip building!")
      suppressWarnings(suppressMessages(library(org.db.name, character.only = TRUE)))
      org.db <- get(org.db.name)
    }
    return(org.db)
  } else if (!is.null(ah.orgdb.df)) {
    if (nrow(ah.orgdb.df) > 0) {
      if (nrow(ah.orgdb.df) > 1) {
        message("The ah.orgdb.df contains more than one OrgDB, use the first one.")
        org.db.df <- ah.orgdb.df[1, ]
      } else {
        org.db.df <- ah.orgdb.df
      }
      ah <- AnnotationHub::AnnotationHub()
      org.db <- ah[[org.db.df$ah_id]]
      return(org.db)
    } else {
      stop("There is no OrgDB in ah.orgdb.df, please provide emapper.out to create OrgDB.")
    }
  } else {
    stop("Both ah.orgdb.df and emapper.out are NULL, please provide at least one.")
  }
}

# create TxDb from AnnotationHub or GTF file
CreateTxDb <- function(ah.txdb.df = NULL, gtf.file = NULL) {
  if (!is.null(gtf.file)) {
    bioc.version <- BiocManager::version() %>%
      as.character() %>%
      as.numeric()
    if (bioc.version > 3.19) {
      if (!require("txdbmaker", quietly = TRUE, character.only = TRUE)) {
        message("Install txdbmaker!")
        BiocManager::install("txdbmaker", update = FALSE)
      }
      txdb <- txdbmaker::makeTxDbFromGFF(gtf.file)
    } else {
      txdb <- GenomicFeatures::makeTxDbFromGFF(gtf.file)
    }
    return(txdb)
  } else if (!is.null(ah.txdb.df)) {
    if (nrow(ah.txdb.df) > 0) {
      if (nrow(ah.txdb.df) > 1) {
        message("The anno.list contains more than one TxDb, use the first one.")
        txdb.df <- ah.txdb.df[1, ]
      } else {
        txdb.df <- ah.txdb.df
      }
      ah <- AnnotationHub::AnnotationHub()
      txdb <- ah[[txdb.df$ah_id]]
      return(txdb)
    } else {
      stop("There is no TxDb in ah.txdb.df, please provide gtf.file to create TxDb.")
    }
  } else {
    stop("Both ah.txdb.df and gtf.file are NULL, please provide at least one.")
  }
}

#' Prepare Organism Annotations from Bioconductor, AnnotationHub, eggNOG-mapper results (OrgDB)/GTF file (TxDb)/FASTA file (BSgenome).
#'
#' @param organism.code Organism code used for KEGG. Available species and codes: https://www.genome.jp/kegg/tables/br08606.html.
#' For species not available, use "ko" (get KEGG information from \code{emapper.out}).
#' @param ah.orgdb.df Selected dataframe contains existing OrgDB from AnnotationHub. For \code{nrow(ah.orgdb.df)} > 1, only use the first row.
#' Can be obtained through \code{ExistOrgAnno}. Default: NULL.
#' @param emapper.out The output of eggNOG-mapper in tab-separated format (XXXX.emapper.annotations), used to create OrgDB.
#' The first column should be Gene ID. Default: NULL.
#' @param gene.map Dataframe contains gene information, the first column should match the first column of \code{emapper.out},
#' and remain columns should be in ENTREZID/ENSEMBL/SYMBOL/GENENAME. Used when \code{emapper.out} is not NULL.
#' Default: NULL (use Description in \code{emapper.out} as GENENAME and Preferred_name in \code{emapper.out} as SYMBOL).
#' @param tax.id Taxonomy ID. For example, the taxonomy ID of Homo sapiens is 9606. Used when \code{emapper.out} is not NULL. Default: NULL (1234567).
#' @param species Scientific name. For example, the scientific name of Human is Homo sapiens. Required when \code{emapper.out} is not NULL. Default: NULL.
#' @param out.folder Output folder to store the created OrgDB. Used when \code{emapper.out} is not NULL. Default: NULL (current wording directory).
#' @param org.db The name of existing OrgDB from Bioconductor. Available resources: https://bioconductor.org/packages/release/BiocViews.html#___OrgDb.
#' \code{ah.orgdb.df}, \code{emapper.out}, \code{org.db} are three methods to load/create OrgDB, they cannot be NULL at the same time. Default: NULL.
#' @param ah.txdb.df Selected dataframe contains existing TxDb from AnnotationHub. For \code{nrow(ah.txdb.df)} > 1, only use the first row.
#' Can be obtained through \code{ExistOrgAnno}. Default: NULL.
#' @param gtf.file The GTF/GFF file used to create TxDb. Default: NULL.
#' @param txdb The name of existing TxDb from Bioconductor. Available resources: https://bioconductor.org/packages/devel/BiocViews.html#___AnnotationData.
#' \code{ah.txdb.df}, \code{gtf.file}, \code{txdb} are three methods to load/create TxDb, they cannot be NULL at the same time. Default: NULL.
#' @param bsgenome.df Selected dataframe contains existing BSgenome from Bioconductor. For \code{nrow(bsgenome.df)} > 1, only use the first row.
#' Can be obtained through \code{ExistOrgAnno}. Default: NULL.
#' @param bsgenome The name of existing BSgenome from Bioconductor. Available resources: https://bioconductor.org/packages/release/BiocViews.html#___BSgenome.
#' \code{bsgenome.df}/\code{bsgenome}, \code{fa.file} are two methods to load/create BSgenome, they cannot be NULL at the same time. Default: NULL.
#' @param fa.file The FASTA file used to create BSgenome. Default: NULL.
#'
#' @return List contains OrgDB and TxDb.
#' @importFrom magrittr %>%
#' @importFrom data.table fread
#' @importFrom purrr set_names
#' @importFrom dplyr distinct filter mutate
#' @importFrom tidyr separate_rows
#' @importFrom AnnotationForge makeOrgPackage
#' @importFrom AnnotationHub AnnotationHub
#' @importFrom BiocManager version install
#' @importFrom Biostrings readDNAStringSet
#' @export
#'
#' @examples
#' # load from Bioconductor
#' bioc.list <- PrepareOrgAnno(organism.code = "hsa", org.db = "org.Hs.eg.db", txdb = "TxDb.Hsapiens.UCSC.hg38.knownGene", bsgenome = "BSgenome.Hsapiens.UCSC.hg38")
#' bioc.list$OrgDB
#' bioc.list$TxDb
#' bioc.list$BSgenome
#' bioc.list$Code
#' # load from AnnotationHub/Bioconductor
#' hs.anno.list <- ExistOrgAnno(species = "homo sapiens")
#' ah.list <-
#'   PrepareOrgAnno(
#'     organism.code = "hsa",
#'     ah.orgdb.df = hs.anno.list$OrgDB, # hs.anno.list$OrgDB only has one row
#'     ah.txdb.df = hs.anno.list$TxDb[hs.anno.list$TxDb$ah_id == "AH117076", ], # hs.anno.list$TxDb has multiple rows
#'     bsgenome.df = hs.anno.list$BSgenome[hs.anno.list$BSgenome$pkgname == "BSgenome.Hsapiens.UCSC.hg38", ]
#'   )
#' # create from eggNOG-mapper results (OrgDB), GTF file (TxDb), and FASTA file (BSgenome)
#' emapper.file <- "/path/to/Galaxy-[eggNOG Mapper on dataset 1_ annotations]_candida_glabrata.tabular"
#' gtf.file <- "/path/to/C_glabrata_CBS138_current_features.gff"
#' fa.file <- "/path/to/C_glabrata_CBS138_current_chromosomes.fasta"
#' denovo.list <-
#'   PrepareOrgAnno(
#'     organism.code = "ko", # to use KEGG information in emapper.out, set organism.code to "ko"
#'     emapper.out = emapper.file, tax.id = 5478, species = "Candida glabrata",
#'     out.folder = "/path/to/CreateDB/tmp",
#'     gtf.file = gtf.file,
#'     fa.file = fa.file
#'   )
PrepareOrgAnno <- function(organism.code, ah.orgdb.df = NULL, emapper.out = NULL, gene.map = NULL,
                           tax.id = NULL, species = NULL, out.folder = NULL, org.db = NULL,
                           ah.txdb.df = NULL, gtf.file = NULL, txdb = NULL,
                           bsgenome.df = NULL, bsgenome = NULL, fa.file = NULL) {
  orgdb.flag <- TRUE
  txdb.flag <- TRUE
  bsgenome.flag <- TRUE
  # check required parameters
  if (is.null(ah.orgdb.df) && is.null(emapper.out) && is.null(org.db)) {
    warning("The ah.orgdb.df, emapper.out, org.db are NULL, skip loading/creating OrgDB!")
    orgdb.flag <- FALSE
  }
  if (is.null(ah.txdb.df) && is.null(gtf.file) && is.null(txdb)) {
    warning("The ah.txdb.df, gtf.file, txdb are NULL, skip loading/creating TxDb!")
    txdb.flag <- FALSE
  }
  if (is.null(bsgenome.df) && is.null(bsgenome) && is.null(fa.file)) {
    warning("The bsgenome.df, bsgenome, fa.file are NULL, skip loading/creating BSgenome!")
    bsgenome.flag <- FALSE
  }
  if (orgdb.flag) {
    # get OrgDB
    if (!is.null(org.db)) {
      message("Load existing OrgDB from Bioconductor.")
      if (!require(org.db, quietly = TRUE, character.only = TRUE)) {
        message("Install OrgDB: ", org.db)
        BiocManager::install(org.db, update = FALSE)
      }
      suppressWarnings(suppressMessages(library(org.db, character.only = TRUE)))
      org.db.obj <- get(org.db)
    } else if (!is.null(ah.orgdb.df)) {
      message("Load existing OrgDB from AnnotationHub.")
      org.db.obj <- CreateOrgDb(ah.orgdb.df = ah.orgdb.df, emapper.out = NULL, gene.map = NULL, tax.id = NULL, species = NULL, out.folder = NULL)
    } else {
      message("Create OrgDB with results from eggNOG-mapper.")
      org.db.obj <- CreateOrgDb(ah.orgdb.df = NULL, emapper.out = emapper.out, gene.map = gene.map, tax.id = tax.id, species = species, out.folder = out.folder)
    }
  } else {
    org.db.obj <- NULL
  }
  if (txdb.flag) {
    # get TxDb
    if (!is.null(txdb)) {
      message("Load existing txdb from Bioconductor.")
      if (!require(txdb, quietly = TRUE, character.only = TRUE)) {
        message("Install TxDb: ", txdb)
        BiocManager::install(txdb, update = FALSE)
      }
      suppressWarnings(suppressMessages(library(txdb, character.only = TRUE)))
      txdb.obj <- get(txdb)
    } else if (!is.null(ah.txdb.df)) {
      message("Load existing TxDb from AnnotationHub.")
      txdb.obj <- CreateTxDb(ah.txdb.df = ah.txdb.df, gtf.file = NULL)
    } else {
      message("Create TxDb with GTF file.")
      txdb.obj <- CreateTxDb(ah.txdb.df = NULL, gtf.file = gtf.file)
    }
  } else {
    txdb.obj <- NULL
  }
  if (bsgenome.flag) {
    # get BSgenome
    if ((!is.null(bsgenome)) || (!is.null(bsgenome.df))) {
      if (is.null(bsgenome) && (!is.null(bsgenome.df))) {
        if (nrow(bsgenome.df) > 1) {
          message("The bsgenome.df contains more than one BSgenome, use the first one.")
        }
        bsgenome <- bsgenome.df[1, 1]
      }
      message("Load existing BSgenome from Bioconductor.")
      if (!require(bsgenome, quietly = TRUE, character.only = TRUE)) {
        message("Install BSgenome: ", bsgenome)
        BiocManager::install(bsgenome, update = FALSE)
      }
      suppressWarnings(suppressMessages(library(bsgenome, character.only = TRUE)))
      bsgenome.obj <- get(bsgenome)
    } else {
      message("Create BSgenome with FASTA file.")
      bsgenome.obj <- Biostrings::readDNAStringSet(fa.file)
      # remove possible chromosome length information
      names(bsgenome.obj) <- gsub(pattern = "(\\S*)\\s*.*", replacement = "\\1", x = names(bsgenome.obj))
    }
  } else {
    bsgenome.obj <- NULL
  }
  return(list(OrgDB = org.db.obj, TxDb = txdb.obj, BSgenome = bsgenome.obj, Code = organism.code))
}
