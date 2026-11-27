# function for GO analysis
runGO <- function(genes, org.db, GO.type, gene.type, pvalue, qvalue, padj.method) {
  erich.go <- clusterProfiler::enrichGO(
    gene = genes,
    OrgDb = org.db,
    ont = GO.type,
    keyType = gene.type,
    pvalueCutoff = pvalue,
    qvalueCutoff = qvalue,
    pAdjustMethod = padj.method,
    readable = TRUE
  )
  return(erich.go)
}
# function for KEGG analysis
runKEGG <- function(genes, organism, pvalue, qvalue, padj.method, org.db, gene.type) {
  if (organism == "ko") {
    # check keytype
    valid.kt <- AnnotationDbi::columns(org.db)
    valid.kegg <- grep(pattern = "^KEGG$", x = valid.kt, ignore.case = TRUE, value = TRUE)
    if (length(valid.kegg) == 0) {
      stop("There is no kegg/KEGG in columns of OrgDB, please check or generate OrgDB via PrepareOrgAnno!")
    }
    kegg.info <- AnnotationDbi::select(org.db, keys = AnnotationDbi::keys(org.db), columns = c(gene.type, valid.kegg)) %>% stats::na.omit()
    genes <- kegg.info[kegg.info[, gene.type] %in% genes, valid.kegg]
    key.type <- valid.kegg
  } else {
    key.type <- gene.type
  }
  enrich.kegg <- clusterProfiler::enrichKEGG(
    gene = genes,
    organism = organism,
    keyType = "kegg",
    pvalueCutoff = pvalue,
    qvalueCutoff = qvalue,
    pAdjustMethod = padj.method
  )
  if (!is.null(enrich.kegg)) {
    enrich.kegg <- clusterProfiler::setReadable(enrich.kegg, OrgDb = org.db, keyType = key.type)
  }
  return(enrich.kegg)
}

SingleFE <- function(genes, out.folder, regulation, org.anno.list, gene.type,
                     enrich.type = c("ALL", "GO", "KEGG"), go.type = c("ALL", "BP", "MF", "CC"),
                     enrich.pvalue = 0.05, enrich.qvalue = 0.05,
                     padj.method = c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY", "fdr", "none"),
                     show.term = 15, str.width = 30, plot.size = c(7, 9), save = FALSE) {
  # remove ENS gene version information
  if (all(grepl("^ENS", genes))) {
    genes <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = genes)
  }
  # check keytype
  valid.kt <- AnnotationDbi::columns(org.anno.list$OrgDB)
  if (!(gene.type %in% valid.kt)) {
    stop("gene.type is not valid, valid columns in org.anno.list$OrgDB: ", paste(valid.kt, collapse = ", "))
  }
  all.results <- list()
  # conduct enrichment analysis
  if (enrich.type == "ALL") {
    if (go.type == "ALL") {
      message("conduct ALL GO enrichment analysis on: ", regulation)
      GO.enrich <- runGO(
        genes = genes, org.db = org.anno.list$OrgDB,
        GO.type = "ALL", gene.type = gene.type,
        pvalue = enrich.pvalue, qvalue = enrich.qvalue,
        padj.method = padj.method
      )
      BP.enrich <- clusterProfiler::filter(GO.enrich, ONTOLOGY == "BP")
      MF.enrich <- clusterProfiler::filter(GO.enrich, ONTOLOGY == "MF")
      CC.enrich <- clusterProfiler::filter(GO.enrich, ONTOLOGY == "CC")
      # write GO enrich results
      GO.enrich.df <- stats::na.omit(as.data.frame(GO.enrich))
      if (save) {
        go.out.file <- file.path(out.folder, paste0(regulation, "_ALL_GO.csv"))
        utils::write.table(GO.enrich.df, file = go.out.file, row.names = FALSE, quote = FALSE, sep = ",")
      } else {
        all.results[["GO"]][["table"]] <- GO.enrich.df
      }
      message("conduct KEGG enrichment analysis: ", regulation)
      KEGG.enrich <- runKEGG(
        genes = genes, organism = org.anno.list$Code,
        pvalue = enrich.pvalue, qvalue = enrich.qvalue,
        padj.method = padj.method, org.db = org.anno.list$OrgDB,
        gene.type = gene.type
      )
      result.KEGG <- stats::na.omit(as.data.frame(KEGG.enrich))
      if (save) {
        kegg.out.file <- file.path(out.folder, paste0(regulation, "_KEGG.csv"))
        utils::write.table(result.KEGG, file = kegg.out.file, row.names = FALSE, quote = FALSE, sep = ",")
      } else {
        all.results[["KEGG"]][["table"]] <- result.KEGG
      }
      if (nrow(stats::na.omit(as.data.frame(BP.enrich))) >= 1) {
        p1 <- enrichplot::dotplot(BP.enrich, showCategory = show.term, title = paste0("Biological Process of ", regulation, " Genes")) +
          theme(plot.title = element_text(hjust = 0.5)) +
          scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
      } else {
        p1 <- ggplot() +
          theme_void() +
          geom_text(aes(0, 0, label = "N/A")) +
          xlab(NULL)
      }
      if (nrow(stats::na.omit(as.data.frame(MF.enrich))) >= 1) {
        p2 <- enrichplot::dotplot(MF.enrich, showCategory = show.term, title = paste0("Molecular Function of ", regulation, " Genes")) +
          theme(plot.title = element_text(hjust = 0.5)) +
          scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
      } else {
        p2 <- ggplot() +
          theme_void() +
          geom_text(aes(0, 0, label = "N/A")) +
          xlab(NULL)
      }
      if (nrow(stats::na.omit(as.data.frame(CC.enrich))) >= 1) {
        p3 <- enrichplot::dotplot(CC.enrich, showCategory = show.term, title = paste0("Cellular Component of ", regulation, " Genes")) +
          theme(plot.title = element_text(hjust = 0.5)) +
          scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
      } else {
        p3 <- ggplot() +
          theme_void() +
          geom_text(aes(0, 0, label = "N/A")) +
          xlab(NULL)
      }
      if (nrow(stats::na.omit(as.data.frame(KEGG.enrich))) >= 1) {
        p4 <- enrichplot::dotplot(KEGG.enrich, showCategory = show.term, title = paste0("KEGG Enrichment of ", regulation, " Genes")) +
          theme(plot.title = element_text(hjust = 0.5)) +
          scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
      } else {
        p4 <- ggplot() +
          theme_void() +
          geom_text(aes(0, 0, label = "N/A")) +
          xlab(NULL)
      }
      if (save) {
        # save png
        ggsave(file.path(out.folder, paste(regulation, "Biological_Process.png", sep = "_")),
          plot = p1, dpi = 300, width = plot.size[1], height = plot.size[2]
        )
        ggsave(file.path(out.folder, paste(regulation, "Molecular_Function.png", sep = "_")),
          plot = p2, dpi = 300, width = plot.size[1], height = plot.size[2]
        )
        ggsave(file.path(out.folder, paste(regulation, "Cellular_Component.png", sep = "_")),
          plot = p3, dpi = 300, width = plot.size[1], height = plot.size[2]
        )
        ggsave(file.path(out.folder, paste(regulation, "KEGG_Enrichment.png", sep = "_")),
          plot = p4, dpi = 300, width = plot.size[1], height = plot.size[2]
        )
        # save pdf file
        grDevices::pdf(file.path(out.folder, paste(regulation, "Functional_Enrichment.pdf", sep = "_")), width = plot.size[1], height = plot.size[2])
        print(p1)
        print(p2)
        print(p3)
        print(p4)
        grDevices::dev.off()
      } else {
        all.results[["GO"]][["plot"]] <- patchwork::wrap_plots(p1, p2, p3, ncol = 1)
        all.results[["KEGG"]][["plot"]] <- p4
      }
    } else {
      message("conduct GO ", go.type, " enrichment analysis.")
      part.go <- runGO(
        genes = genes, org.db = org.anno.list$OrgDB,
        GO.type = go.type, gene.type = gene.type,
        pvalue = enrich.pvalue, qvalue = enrich.qvalue,
        padj.method = padj.method
      )
      go.df <- stats::na.omit(as.data.frame(part.go))
      message("conduct KEGG enrichment analysis.")
      KEGG.enrich <- runKEGG(
        genes = genes, organism = org.anno.list$Code,
        pvalue = enrich.pvalue, qvalue = enrich.qvalue,
        padj.method = padj.method, org.db = org.anno.list$OrgDB,
        gene.type = gene.type
      )
      result.KEGG <- stats::na.omit(as.data.frame(KEGG.enrich))
      if (save) {
        go.out.file <- file.path(out.folder, paste0(regulation, "_", go.type, "_GO.csv"))
        utils::write.table(go.df, file = go.out.file, row.names = FALSE, quote = FALSE, sep = ",")
        kegg.out.file <- file.path(out.folder, paste0(regulation, "_KEGG.csv"))
        utils::write.table(result.KEGG, file = kegg.out.file, row.names = FALSE, quote = FALSE, sep = ",")
      } else {
        all.results[["GO"]][["table"]] <- go.df
        all.results[["KEGG"]][["table"]] <- result.KEGG
      }
      if (go.type == "BP") {
        go.png.file <- file.path(out.folder, paste(regulation, "Biological_Process.png", sep = "_"))
        plot.title <- paste0("Biological Process of ", regulation, " Genes")
      } else if (go.type == "MF") {
        go.png.file <- file.path(out.folder, paste(regulation, "Molecular_Function.png", sep = "_"))
        plot.title <- paste0("Molecular Function of ", regulation, " Genes")
      } else if (go.type == "CC") {
        go.png.file <- file.path(out.folder, paste(regulation, "Cellular_Component.png", sep = "_"))
        plot.title <- paste0("Cellular Component of ", regulation, " Genes")
      }
      if (nrow(stats::na.omit(as.data.frame(part.go))) >= 1) {
        p1 <- enrichplot::dotplot(part.go, showCategory = show.term, title = plot.title) +
          theme(plot.title = element_text(hjust = 0.5)) +
          scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
      } else {
        p1 <- ggplot() +
          theme_void() +
          geom_text(aes(0, 0, label = "N/A")) +
          xlab(NULL)
      }
      if (nrow(stats::na.omit(as.data.frame(KEGG.enrich))) >= 1) {
        p2 <- enrichplot::dotplot(KEGG.enrich, showCategory = show.term, title = paste0("KEGG Enrichment of ", regulation, " Genes")) +
          theme(plot.title = element_text(hjust = 0.5)) +
          scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
      } else {
        p2 <- ggplot() +
          theme_void() +
          geom_text(aes(0, 0, label = "N/A")) +
          xlab(NULL)
      }
      if (save) {
        # save png
        ggsave(go.png.file, plot = p1, dpi = 300, width = plot.size[1], height = plot.size[2])
        ggsave(file.path(out.folder, paste(regulation, "KEGG_Enrichment.png", sep = "_")),
          plot = p2, dpi = 300, width = plot.size[1], height = plot.size[2]
        )
        # save pdf file
        grDevices::pdf(file.path(out.folder, paste(regulation, "Functional_Enrichment.pdf", sep = "_")), width = plot.size[1], height = plot.size[2])
        print(p1)
        print(p2)
        grDevices::dev.off()
      } else {
        all.results[["GO"]][["plot"]] <- p1
        all.results[["KEGG"]][["table"]] <- p2
      }
    }
  } else if (enrich.type == "GO") {
    if (go.type == "ALL") {
      message("conduct ALL GO enrichment analysis on: ", regulation)
      GO.enrich <- runGO(
        genes = genes, org.db = org.anno.list$OrgDB,
        GO.type = "ALL", gene.type = gene.type,
        pvalue = enrich.pvalue, qvalue = enrich.qvalue,
        padj.method = padj.method
      )
      BP.enrich <- clusterProfiler::filter(GO.enrich, ONTOLOGY == "BP")
      MF.enrich <- clusterProfiler::filter(GO.enrich, ONTOLOGY == "MF")
      CC.enrich <- clusterProfiler::filter(GO.enrich, ONTOLOGY == "CC")
      # write GO enrich results
      GO.enrich.df <- stats::na.omit(as.data.frame(GO.enrich))
      if (save) {
        go.out.file <- file.path(out.folder, paste0(regulation, "_ALL_GO.csv"))
        utils::write.table(GO.enrich.df, file = go.out.file, row.names = FALSE, quote = FALSE, sep = ",")
      } else {
        all.results[["GO"]][["table"]] <- GO.enrich.df
      }
      if (nrow(stats::na.omit(as.data.frame(BP.enrich))) >= 1) {
        p1 <- enrichplot::dotplot(BP.enrich, showCategory = show.term, title = paste0("Biological Process of ", regulation, " Genes")) +
          theme(plot.title = element_text(hjust = 0.5)) +
          scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
      } else {
        p1 <- ggplot() +
          theme_void() +
          geom_text(aes(0, 0, label = "N/A")) +
          xlab(NULL)
      }
      if (nrow(stats::na.omit(as.data.frame(MF.enrich))) >= 1) {
        p2 <- enrichplot::dotplot(MF.enrich, showCategory = show.term, title = paste0("Molecular Function of ", regulation, " Genes")) +
          theme(plot.title = element_text(hjust = 0.5)) +
          scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
      } else {
        p2 <- ggplot() +
          theme_void() +
          geom_text(aes(0, 0, label = "N/A")) +
          xlab(NULL)
      }
      if (nrow(stats::na.omit(as.data.frame(CC.enrich))) >= 1) {
        p3 <- enrichplot::dotplot(CC.enrich, showCategory = show.term, title = paste0("Cellular Component of ", regulation, " Genes")) +
          theme(plot.title = element_text(hjust = 0.5)) +
          scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
      } else {
        p3 <- ggplot() +
          theme_void() +
          geom_text(aes(0, 0, label = "N/A")) +
          xlab(NULL)
      }
      if (save) {
        # save png
        ggsave(file.path(out.folder, paste(regulation, "Biological_Process.png", sep = "_")),
          plot = p1, dpi = 300, width = plot.size[1], height = plot.size[2]
        )
        ggsave(file.path(out.folder, paste(regulation, "Molecular_Function.png", sep = "_")),
          plot = p2, dpi = 300, width = plot.size[1], height = plot.size[2]
        )
        ggsave(file.path(out.folder, paste(regulation, "Cellular_Component.png", sep = "_")),
          plot = p3, dpi = 300, width = plot.size[1], height = plot.size[2]
        )
        # save pdf file
        grDevices::pdf(file.path(out.folder, paste(regulation, "Functional_Enrichment.pdf", sep = "_")), width = plot.size[1], height = plot.size[2])
        print(p1)
        print(p2)
        print(p3)
        grDevices::dev.off()
      } else {
        all.results[["GO"]][["plot"]] <- patchwork::wrap_plots(p1, p2, p3, ncol = 1)
      }
    } else {
      message("conduct GO ", go.type, " enrichment analysis.")
      part.go <- runGO(
        genes = genes, org.db = org.anno.list$OrgDB,
        GO.type = go.type, gene.type = gene.type,
        pvalue = enrich.pvalue, qvalue = enrich.qvalue,
        padj.method = padj.method
      )
      go.df <- stats::na.omit(as.data.frame(part.go))
      if (save) {
        go.out.file <- file.path(out.folder, paste0(regulation, "_", go.type, "_GO.csv"))
        utils::write.table(go.df, file = go.out.file, row.names = FALSE, quote = FALSE, sep = ",")
      } else {
        all.results[["GO"]][["table"]] <- go.df
      }
      if (go.type == "BP") {
        go.png.file <- file.path(out.folder, paste(regulation, "Biological_Process.png", sep = "_"))
        plot.title <- paste0("Biological Process of ", regulation, " Genes")
      } else if (go.type == "MF") {
        go.png.file <- file.path(out.folder, paste(regulation, "Molecular_Function.png", sep = "_"))
        plot.title <- paste0("Molecular Function of ", regulation, " Genes")
      } else if (go.type == "CC") {
        go.png.file <- file.path(out.folder, paste(regulation, "Cellular_Component.png", sep = "_"))
        plot.title <- paste0("Cellular Component of ", regulation, " Genes")
      }
      if (nrow(stats::na.omit(as.data.frame(part.go))) >= 1) {
        p1 <- enrichplot::dotplot(part.go, showCategory = show.term, title = plot.title) +
          theme(plot.title = element_text(hjust = 0.5)) +
          scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
      } else {
        p1 <- ggplot() +
          theme_void() +
          geom_text(aes(0, 0, label = "N/A")) +
          xlab(NULL)
      }
      if (save) {
        ggsave(go.png.file, plot = p1, dpi = 300, width = plot.size[1], height = plot.size[2])
        grDevices::pdf(file.path(out.folder, paste(regulation, "Functional_Enrichment.pdf", sep = "_")), width = plot.size[1], height = plot.size[2])
        print(p1)
        grDevices::dev.off()
      } else {
        all.results[["GO"]][["plot"]] <- p1
      }
    }
  } else if (enrich.type == "KEGG") {
    message("conduct KEGG enrichment analysis.")
    KEGG.enrich <- runKEGG(
      genes = genes, organism = org.anno.list$Code,
      pvalue = enrich.pvalue, qvalue = enrich.qvalue,
      padj.method = padj.method, org.db = org.anno.list$OrgDB,
      gene.type = gene.type
    )
    result.KEGG <- stats::na.omit(as.data.frame(KEGG.enrich))
    if (save) {
      kegg.out.file <- file.path(out.folder, paste0(regulation, "_KEGG.csv"))
      utils::write.table(result.KEGG, file = kegg.out.file, row.names = FALSE, quote = FALSE, sep = ",")
    } else {
      all.results[["KEGG"]][["table"]] <- result.KEGG
    }
    if (nrow(stats::na.omit(as.data.frame(KEGG.enrich))) >= 1) {
      p1 <- enrichplot::dotplot(KEGG.enrich, showCategory = show.term, title = paste0("KEGG Enrichment of ", regulation, " Genes")) +
        theme(plot.title = element_text(hjust = 0.5)) +
        scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
    } else {
      p1 <- ggplot() +
        theme_void() +
        geom_text(aes(0, 0, label = "N/A")) +
        xlab(NULL)
    }
    if (save) {
      ggsave(file.path(out.folder, paste(regulation, "KEGG_Enrichment.png", sep = "_")),
        plot = p1, dpi = 300, width = plot.size[1], height = plot.size[2]
      )
      grDevices::pdf(file.path(out.folder, paste(regulation, "Functional_Enrichment.pdf", sep = "_")), width = plot.size[1], height = plot.size[2])
      print(p1)
      grDevices::dev.off()
    } else {
      all.results[["KEGG"]][["plot"]] <- p1
    }
  }
  return(all.results)
}

#' Conduct Functional Enrichment Analysis.
#'
#' @param da.list List contains daobj, all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list (required). Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param org.anno.list List contains OrgDB, Code. Can be obtained through \code{PrepareOrgAnno}.
#' @param gene.key Column name in \code{da.list$AllResults} to conduct analysis. For KEGG enrichment, you'd better check the gene ID type stored in KEGG.
#' For example, the genes of mouse-related terms (https://rest.kegg.jp/link/mmu/pathway) are ENTREZID, then you should set \code{gene.key} to ENTREZID (if not, skip KEGG).
#' Default: NULL (use rownames of \code{da.list$AllResults}, for peak-related data where rownames are peak|geneId|annoType, use geneId).
#' @param gene.type Gene name type corresponding to \code{gene.key}. Valid values should be in \code{AnnotationDbi::columns(org.anno.list$OrgDB)}.
#' Possible values are ENSEMBL, ENTREZID, SYMBOL, GID. For KEGG, Default: ENSEMBL.
#' @param enrich.type Enrichment type, chosen from ALL, GO, KEGG. Default: ALL.
#' @param go.type GO enrichment type, chosen from ALL, BP, MF, CC. Default: ALL.
#' @param enrich.pvalue Cutoff value of pvalue. Default: 0.05.
#' @param enrich.qvalue Cutoff value of qvalue. Default: 0.05.
#' @param padj.method One of holm, hochberg, hommel, bonferroni, BH, BY, fdr, none. Default: BH.
#' @param show.term Number of enrichment term to show. Default: 15.
#' @param str.width Length of enrichment term in plot. Default: 30.
#' @param save Logical value, whether to save all results. Default: FALSE.
#' @param plot.size Vector contains the width (first element) and height (second element) of saved plots. Used when \code{save} is TRUE. Default: c(7, 9).
#' @param out.folder Folder to save enrichment results. Used when \code{save} is TRUE. Default: NULL (current wording directory).
#'
#' @return If \code{save} is TRUE, return NULL (all results are in \code{out.folder}), else return list contains all results.
#' @importFrom magrittr %>%
#' @importFrom tibble rownames_to_column
#' @importFrom dplyr select mutate case_when mutate_at filter distinct
#' @importFrom tidyr drop_na separate_rows
#' @importFrom purrr set_names
#' @importFrom clusterProfiler download_KEGG enrichGO enrichKEGG setReadable filter
#' @importFrom enrichplot dotplot
#' @importFrom ggplot2 scale_y_discrete theme element_text ggplot theme_void geom_text aes xlab ggsave
#' @importFrom stringr str_wrap
#' @importFrom patchwork wrap_plots
#' @importFrom stats na.omit
#' @importFrom utils write.table
#' @importFrom grDevices pdf dev.off
#' @importFrom AnnotationDbi columns select keys
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotation
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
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
#' # functional enrichment
#' fe.res <- ConductFE(da.list = da.list, org.anno.list = mmu.anno.list, gene.key = "ENTREZID", gene.type = "ENTREZID")
#' # fe.res = ConductFE(da.list = da.list, org.anno.list = mmu.anno.list, gene.type = "ENSEMBL") # rownames of da.list$AllResults are ENSEMBL
ConductFE <- function(da.list, org.anno.list, gene.key = NULL, gene.type = "ENSEMBL",
                      enrich.type = c("ALL", "GO", "KEGG"), go.type = c("ALL", "BP", "MF", "CC"),
                      enrich.pvalue = 0.05, enrich.qvalue = 0.05,
                      padj.method = c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY", "fdr", "none"),
                      show.term = 15, str.width = 30, save = FALSE, plot.size = c(7, 9), out.folder = NULL) {
  # check parameter
  enrich.type <- match.arg(arg = enrich.type)
  go.type <- match.arg(arg = go.type)
  padj.method <- match.arg(arg = padj.method)

  # check required data and paras
  CheckDataParas(
    da.list = da.list, rd = c("AllResults", "paras"),
    rp = c("data.type", "peak.anno.key", "signif", "signif.threshold", "l2fc.threshold")
  )
  # prepare the input
  deres <- da.list$AllResults %>% as.data.frame()
  data.type <- da.list$paras$data.type
  peak.anno.key <- da.list$paras$peak.anno.key
  signif <- da.list$paras$signif
  signif.threshold <- da.list$paras$signif.threshold
  l2fc.threshold <- da.list$paras$l2fc.threshold

  # check gene.key
  if (!is.null(gene.key)) {
    if (!gene.key %in% colnames(deres)) {
      stop("The gene.key you provided: ", gene.key, " is not valid, valid values: ", paste(colnames(deres), collapse = ", "))
    }
  }

  # prepare org db
  org.anno.names <- names(org.anno.list)
  common.anno.names <- intersect(org.anno.names, c("OrgDB", "Code"))
  if (length(common.anno.names) != 2) {
    lack.names <- setdiff(c("OrgDB", "Code"), org.anno.names)
    stop("Require OrgDB and Code in org.anno.list, lack: ", paste(lack.names, collapse = ", "), ". You can use PrepareOrgAnno to generate org.anno.list!")
  }
  if (is.null(org.anno.list$Code)) {
    warning("org.anno.list$Code is NULL, skip KEGG!")
    if (enrich.type == "ALL") {
      enrich.type <- "GO"
    } else if (enrich.type == "KEGG") {
      return(NULL)
    }
  }
  # prepare deres
  if (data.type != "RNA") {
    # filter dataframe based on region
    anno.key.named <- c("P", "5U", "3U", "E", "I", "D", "DI")
    names(anno.key.named) <- c("Promoter", "5' UTR", "3' UTR", "Exon", "Intron", "Downstream", "Distal Intergenic")
    deres <- as.data.frame(deres)
    deres$Type <- gsub(pattern = ".*\\|.*\\|(.*)", replacement = "\\1", x = rownames(deres))
    if (peak.anno.key == "All") {
      deres <- deres
    } else {
      deres <- deres[deres$Type == anno.key.named[peak.anno.key], ]
    }
    deres <- deres %>%
      dplyr::select(-c(Type))
    # preapare DE dataframe
    de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = gene.key)
    colnames(de.df) <- gsub(pattern = "^Gene$", replacement = "Peak", x = colnames(de.df))
    de.df$Gene <- gsub(pattern = ".*\\|(.*)\\|.*", replacement = "\\1", x = de.df$Peak)
  } else {
    # preapare DE dataframe
    de.df <- PrepareDEPlot(deres = deres, signif = signif, signif.threshold = signif.threshold, l2fc.threshold = l2fc.threshold, label.key = gene.key)
  }
  # prepare up and down genes
  if (is.null(gene.key)) {
    gene.key <- "Gene"
  }
  up.de.df <- de.df %>%
    dplyr::filter(regulation == "Up_regulated") %>%
    tidyr::separate_rows(.data[[gene.key]], sep = ",,") %>%
    dplyr::filter(.data[[gene.key]] != "NA") %>%
    dplyr::filter(!is.na(.data[[gene.key]])) %>%
    dplyr::distinct(.data[[gene.key]], .keep_all = TRUE) %>%
    as.data.frame()
  down.de.df <- de.df %>%
    dplyr::filter(regulation == "Down_regulated") %>%
    tidyr::separate_rows(.data[[gene.key]], sep = ",,") %>%
    dplyr::filter(.data[[gene.key]] != "NA") %>%
    dplyr::filter(!is.na(.data[[gene.key]])) %>%
    dplyr::distinct(.data[[gene.key]], .keep_all = TRUE) %>%
    as.data.frame()
  up.degs <- as.character(stats::na.omit(up.de.df[, gene.key]))
  down.degs <- as.character(stats::na.omit(down.de.df[, gene.key]))

  # check KEGG gene
  if (enrich.type %in% c("ALL", "KEGG") && org.anno.list$Code != "ko") {
    dk <- clusterProfiler::download_KEGG(species = org.anno.list$Code)
    gs <- dk$KEGGPATHID2EXTID
    kegg.valid.id <- gs$to
    all.sig.genes <- c(up.degs, down.degs)
    valid.sig.genes <- intersect(kegg.valid.id, all.sig.genes)
    if (length(valid.sig.genes) == 0) {
      sig.len <- ifelse(length(all.sig.genes) > 5, 5, length(all.sig.genes))
      kid.len <- ifelse(length(kegg.valid.id) > 5, 5, length(kegg.valid.id))
      warning(
        "No valid gene detected for KEGG analysis, KEGG needs genes like: ", paste(kegg.valid.id[1:kid.len], collapse = ", "), ". The genes you provided are like: ",
        paste(all.sig.genes[1:sig.len], collapse = ", "), ". You can check the genes in da.list$AllResults and set gene.key to the correct genes!"
      )
      if (enrich.type == "ALL") {
        enrich.type <- "GO"
      } else if (enrich.type == "KEGG") {
        return(NULL)
      }
    }
  }
  if (save) {
    # set output folder
    if (is.null(out.folder)) {
      out.folder <- getwd()
    }
    if (!dir.exists(out.folder)) {
      message(out.folder, " does not exist, create automatically!")
      dir.create(out.folder, recursive = TRUE)
    }
    # conduct GO and KEGG analysis for UP regulated genes
    SingleFE(
      genes = up.degs, out.folder = out.folder, regulation = "Up", org.anno.list = org.anno.list, gene.type = gene.type,
      enrich.type = enrich.type, go.type = go.type, enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
      padj.method = padj.method, show.term = show.term, str.width = str.width,
      plot.size = plot.size, save = save
    )
    # conduct GO and KEGG analysis for DOWN regulated genes
    SingleFE(
      genes = down.degs, out.folder = out.folder, regulation = "Down", org.anno.list = org.anno.list, gene.type = gene.type,
      enrich.type = enrich.type, go.type = go.type, enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
      padj.method = padj.method, show.term = show.term, str.width = str.width,
      plot.size = plot.size, save = save
    )
    return(NULL)
  } else {
    go.results <- list()
    # conduct GO and KEGG analysis for UP regulated genes
    up.go.results <- SingleFE(
      genes = up.degs, out.folder = out.folder, regulation = "Up", org.anno.list = org.anno.list, gene.type = gene.type,
      enrich.type = enrich.type, go.type = go.type, enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
      padj.method = padj.method, show.term = show.term, str.width = str.width,
      plot.size = plot.size, save = save
    )
    # conduct GO and KEGG analysis for DOWN regulated genes
    down.go.results <- SingleFE(
      genes = down.degs, out.folder = out.folder, regulation = "Down", org.anno.list = org.anno.list, gene.type = gene.type,
      enrich.type = enrich.type, go.type = go.type, enrich.pvalue = enrich.pvalue, enrich.qvalue = enrich.qvalue,
      padj.method = padj.method, show.term = show.term, str.width = str.width,
      plot.size = plot.size, save = save
    )
    go.results[["Up"]] <- up.go.results
    go.results[["Down"]] <- down.go.results
    return(go.results)
  }
}

#' Visualize the Functional Enrichment Analysis Results.
#'
#' @param fe.res Functional enrichment analysis results to plot, usually selected from raw results.
#' Can be obtained through \code{ConductFE}.
#' @param signif Significance criterion of the results, choose from p.adjust, pvalue, qvalue,
#' NULL (do not show significance information). Default: p.adjust.
#' @param show.num The number of terms to show, select in descending order of the FoldEnrichment. Default: 10.
#' @param grad.col.vec Two color gradient vector (low, high) for \code{signif}.
#' Used when \code{signif} is not NULL. Default: c("grey", "red").
#' @param fill.color Color used to color the geom when \code{signif} is NULL. Default: "red".
#' @param str.width Length of enrichment term in plot. If NULL, use raw length. Default: 30.
#' @param plot.type The type of the plot, choose from bar and dot. Default: bar.
#' @param save Logical value, whether to save all results. Default: FALSE.
#' @param plot.size Vector contains the width (first element) and height (second element) of saved plots. Used when \code{save} is TRUE. Default: c(7, 9).
#' @param out.folder Folder to save enrichment results. Used when \code{save} is TRUE. Default: NULL (current wording directory).
#'
#' @return If \code{save} is TRUE, return NULL, else return a ggplot2 object.
#' @importFrom magrittr %>%
#' @importFrom dplyr arrange desc select
#' @importFrom ggplot2 ggplot geom_bar aes_string labs geom_point scale_fill_gradient scale_y_discrete theme_classic theme element_text element_rect ggsave theme_void geom_text aes xlab scale_color_gradient
#' @importFrom stringr str_wrap
#' @importFrom grDevices pdf dev.off
#' @export
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotation
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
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
#' # functional enrichment
#' fe.res <- ConductFE(da.list = da.list, org.anno.list = mmu.anno.list, gene.key = "ENTREZID", gene.type = "ENTREZID")
#' # fe.res = ConductFE(da.list = da.list, org.anno.list = mmu.anno.list, gene.type = "ENSEMBL") # rownames of da.list$AllResults are ENSEMBL
#' # show p.adjust
#' EnrichPlot(fe.res = fe.res$Up$GO$table, grad.col.vec = c("grey", "red"))
#' EnrichPlot(fe.res = fe.res$Up$GO$table, grad.col.vec = c("grey", "red"), plot.type = "dot")
#' # do not show signif
#' EnrichPlot(fe.res = fe.res$Up$GO$table, signif = NULL, fill.color = "red")
#' EnrichPlot(fe.res = fe.res$Up$GO$table, signif = NULL, fill.color = "red", plot.type = "dot")
EnrichPlot <- function(fe.res, signif = "p.adjust", show.num = 10, grad.col.vec = c("grey", "red"),
                       fill.color = "red", str.width = 30, plot.type = c("bar", "dot"),
                       save = FALSE, plot.size = c(7, 9), out.folder = NULL) {
  # check parameters
  plot.type <- match.arg(arg = plot.type)
  # create dataframe
  fe.res <- as.data.frame(fe.res)
  # check dataframe
  if (nrow(fe.res) < 1) {
    warning("The functional enrichment dataframe is empty!")
    enrich.plot <- ggplot() +
      theme_void() +
      geom_text(aes(0, 0, label = "N/A")) +
      xlab(NULL)
  } else {
    # calculated fold enrichment
    fe.res$BgRatio <- sapply(X = fe.res$BgRatio, FUN = function(x) {
      eval(parse(text = x))
    })
    fe.res$GeneRatio <- sapply(X = fe.res$GeneRatio, FUN = function(x) {
      eval(parse(text = x))
    })
    fe.res$FoldEnrichment <- round(fe.res$GeneRatio / fe.res$BgRatio, 4)
    fe.res <- fe.res %>% dplyr::arrange(desc(FoldEnrichment))
    # prepare show number
    if (show.num < nrow(fe.res)) {
      fe.res.used <- fe.res[1:show.num, ]
    } else {
      fe.res.used <- fe.res[1:nrow(fe.res), ]
    }
    fe.res.used$Description <- factor(fe.res.used$Description, levels = rev(fe.res.used$Description))
    if (is.null(signif)) {
      # process functional enrichment results
      fe.res.used <- fe.res.used %>% dplyr::select(c("ID", "Description", "FoldEnrichment", "Count"))
      # create plot
      if (plot.type == "bar") {
        enrich.plot <- ggplot(fe.res.used) +
          geom_bar(aes_string(x = "FoldEnrichment", y = "Description"),
            stat = "identity", width = 0.6, fill = fill.color
          ) +
          labs(x = "Fold Enrichment", y = "Enriched Terms")
      } else if (plot.type == "dot") {
        enrich.plot <- ggplot(fe.res.used) +
          geom_point(aes_string(x = "FoldEnrichment", y = "Description", size = "Count"),
            colour = fill.color
          ) +
          labs(x = "Fold Enrichment", y = "Enriched Terms")
      }
    } else {
      # process functional enrichment results
      fe.res.used <- fe.res.used %>% dplyr::select(c("ID", "Description", "FoldEnrichment", signif, "Count"))
      # calculated -log10(pvalue)
      colnames(fe.res.used) <- c("ID", "Description", "FoldEnrichment", "signif", "Count")
      fe.res.used$signif <- -1 * log10(fe.res.used$signif)
      # create plot
      if (plot.type == "bar") {
        enrich.plot <- ggplot(fe.res.used) +
          geom_bar(aes_string(x = "FoldEnrichment", y = "Description", fill = "signif"),
            stat = "identity", width = 0.6
          ) +
          scale_fill_gradient(low = grad.col.vec[1], high = grad.col.vec[2]) +
          labs(fill = paste0("-log10 (", signif, ")"), x = "Fold Enrichment", y = "Enriched Terms")
      } else if (plot.type == "dot") {
        enrich.plot <- ggplot(fe.res.used) +
          geom_point(aes_string(x = "FoldEnrichment", y = "Description", size = "Count", color = "signif")) +
          labs(x = "FoldEnrichment", y = "Enriched Terms") +
          scale_color_gradient(low = grad.col.vec[1], high = grad.col.vec[2]) +
          labs(color = paste0("-log10 (", signif, ")"), x = "Fold Enrichment", y = "Enriched Terms")
      }
    }
  }
  # chenge term length
  if (!is.null(str.width)) {
    enrich.plot <- enrich.plot +
      scale_y_discrete(labels = function(enrich) stringr::str_wrap(enrich, width = str.width))
  }
  # change theme
  enrich.plot <- enrich.plot +
    theme_classic() +
    theme(
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black"),
      panel.border = element_rect(colour = "black", fill = NA, size = 1)
    )
  # plot
  if (save) {
    # set output folder
    if (is.null(out.folder)) {
      out.folder <- getwd()
    }
    if (!dir.exists(out.folder)) {
      message(out.folder, " does not exist, create automatically!")
      dir.create(out.folder, recursive = TRUE)
    }
    # save png
    ggsave(file.path(out.folder, "Enrichment_plot.png"), plot = enrich.plot, dpi = 300, width = plot.size[1], height = plot.size[2])
    # save pdf
    grDevices::pdf(file.path(out.folder, "Enrichment_plot.pdf"), width = plot.size[1], height = plot.size[2])
    print(enrich.plot)
    grDevices::dev.off()
    return(NULL)
  } else {
    return(enrich.plot)
  }
}

#' Conduct Gene Set Enrichment Analysis (GSEA).
#'
#' @param da.list List contains daobj, all differential analysis results (required), significant differential analysis results,
#' up-regulated results, down-regulated results, and parameter list. Can be obtained through \code{ConductDA}, \code{ExtractDA$da.list}, \code{ConductDESeq2$DA$da.list}.
#' @param gene.key Column name in \code{da.list$AllResults} to conduct analysis. Before running, you'd better check the consistency between \code{gene.key} and
#' the gene column in \code{gene.sets} or \code{gmt.file}, make sure they are in same gene ID type.
#' Default: NULL (use rownames of \code{da.list$AllResults}).
#' @param gene.sets Dataframe of gene sets, should contain two columns: term, gene.
#' If provided, use this instead of \code{gmt.file}. Default: NULL.
#' @param gmt.file Gene Matrix Transposed file format. \code{gene.sets} and \code{gmt.file} cannot be NULL at the same time. Default: NULL.
#' @param minGSSize Minimal size of each geneSet for analyzing. Default: 10.
#' @param maxGSSize Maximal size of genes annotated for testing. Default: 500.
#' @param pvalue Cutoff value of pvalue. Default: 0.05.
#' @param padj.method One of holm, hochberg, hommel, bonferroni, BH, BY, fdr, none. Default: BH.
#' @param save Logical value, whether to save results. Default: FALSE.
#' @param out.folder Folder to save enrichment results. Used when \code{save} is TRUE. Default: NULL (current wording directory).
#' @param ... Parameters for \code{\link{GSEA}}. For example, add "seed = TRUE" to make result reproducible.
#'
#' @return NULL or list contains GSEA object ('gsea'), GSEA table (table), sorted genes for GSEA (geneSorted) (\code{save} is FALSE)
#' @importFrom tibble rownames_to_column deframe
#' @importFrom dplyr select filter arrange desc distinct
#' @importFrom purrr set_names
#' @importFrom tidyr separate_rows drop_na
#' @importFrom clusterProfiler GSEA read.gmt
#' @importFrom utils write.csv
#' @importFrom magrittr %>%
#' @importFrom rlang .data
#' @export
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotation
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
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
#' # get gene sets
#' m_t2g <- msigdbr::msigdbr(species = "Mus musculus") %>% dplyr::select(gs_name, ncbi_gene) # dplyr::select(gs_name, entrez_gene) for older version
#' # GSEA add "seed = TRUE" to make result reproducible
#' gsea.results <- ConductGSEA(
#'   da.list = da.list, gene.sets = m_t2g, gene.key = "ENTREZID",
#'   pvalue = 0.05, save = FALSE, seed = TRUE
#' )
ConductGSEA <- function(da.list, gene.key = NULL, gene.sets = NULL, gmt.file = NULL,
                        minGSSize = 10, maxGSSize = 500, pvalue = 0.05, padj.method = c("BH", "holm", "hochberg", "hommel", "bonferroni", "BY", "fdr", "none"),
                        save = FALSE, out.folder = NULL, ...) {
  # check parameter
  padj.method <- match.arg(arg = padj.method)
  # check required data
  if (!"AllResults" %in% names(da.list)) {
    stop("The required AllResults is not in da.list. You should run ConductDA first!")
  }
  # prepare the input
  deres <- da.list$AllResults %>% as.data.frame()

  # get gene and log2foldchange info
  if (is.null(gene.key)) {
    gene.key <- "Gene"
  }
  all_results <- list()
  if ("FDR" %in% colnames(deres)) {
    message("The daobj is from edgeR (DGEList)!")
    # modify edgeR results
    de.df <- deres %>%
      tibble::rownames_to_column(var = "Gene") %>%
      dplyr::select(c(`gene.key`, "logFC")) %>%
      purrr::set_names(c(gene.key, "log2FoldChange"))
  } else if ("padj" %in% colnames(deres)) {
    message("The daobj is from DESeq2 (DESeqDataSet)!")
    de.df <- deres %>%
      tibble::rownames_to_column(var = "Gene") %>%
      dplyr::select(c(`gene.key`, "log2FoldChange")) %>%
      purrr::set_names(c(gene.key, "log2FoldChange"))
  } else {
    stop("The deres is from either DESeq2 or edgeR!")
  }
  # remove ENS gene version information
  if (all(grepl("^ENS", de.df[, gene.key]))) {
    de.df[, gene.key] <- gsub(pattern = "\\.[0-9]*$", replacement = "", x = de.df[, gene.key])
  }
  # drop na and remove duplicates
  de.df <- de.df %>%
    tidyr::separate_rows(.data[[gene.key]], sep = ",,") %>%
    dplyr::filter(.data[[gene.key]] != "NA") %>%
    tidyr::drop_na() %>%
    dplyr::arrange(desc(abs(log2FoldChange))) %>%
    dplyr::distinct(.data[[gene.key]], .keep_all = TRUE) %>%
    as.data.frame()
  # deframe and sort
  gene.list <- de.df %>% tibble::deframe()
  gene.list.sort <- sort(gene.list, decreasing = TRUE)
  if (is.null(gene.sets)) {
    if (is.null(gmt.file)) {
      stop("Please provide either gene.sets or gmt.file!")
    }
    # read gmt info
    gmt.info <- clusterProfiler::read.gmt(gmt.file)
  } else {
    gmt.info <- gene.sets
  }
  colnames(gmt.info) <- c("term", "gene")
  # check genes
  valid.genes <- intersect(gmt.info$gene, de.df[, gene.key])
  if (length(valid.genes) == 0) {
    d.len <- ifelse(length(de.df[, gene.key]) > 5, 5, length(de.df[, gene.key]))
    g.len <- ifelse(length(gmt.info$gene) > 5, 5, length(gmt.info$gene))
    stop(
      "There is no common genes between deres[, gene.key] (", paste(de.df[, gene.key][1:d.len], collapse = ", "), ") and gmt.file/gene.sets (",
      paste(gmt.info$gene[1:g.len], collapse = ", "), "). Please check!"
    )
  }
  # conduct GSEA analysis
  message("conduct GSEA anaysis.")
  gsea <- clusterProfiler::GSEA(gene.list.sort,
    TERM2GENE = gmt.info, minGSSize = minGSSize,
    maxGSSize = maxGSSize, pvalueCutoff = pvalue,
    pAdjustMethod = padj.method, ...
  )
  gsea.info <- as.data.frame(gsea)
  if (save) {
    # set output folder
    if (is.null(out.folder)) {
      out.folder <- getwd()
    }
    if (!dir.exists(out.folder)) {
      message(out.folder, " does not exist, create automatically!")
      dir.create(out.folder, recursive = TRUE)
    }
    # save results
    gsea.out.file <- file.path(out.folder, "GSEA_enrich_result.csv")
    utils::write.csv(gsea.info, file = gsea.out.file, row.names = FALSE)
    return(NULL)
  } else {
    all_results[["gsea"]] <- gsea
    all_results[["table"]] <- gsea.info
    all_results[["geneSorted"]] <- gene.list.sort
    return(all_results)
  }
}

#' Visualize GSEA Results.
#'
#' @param gsea.res GSEA results. Can be obtained through \code{ConductGSEA}.
#' @param gs.id Gene set ID name(s) used to create plot, can be single or multiple. Default: NULL.
#' @param ... Parameters for \code{\link{gseaplot2}}.
#'
#' @return A ggplot2 object or list of ggplot2 objects.
#' @export
#'
#' @importFrom enrichplot gseaplot2
#' @importFrom ggplot2 ggplot theme_void geom_text xlab aes
#'
#' @examples
#' library(DEbPeak)
#' # prepare annotation
#' mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", organism.code = "mmu")
#' count.file <- system.file("extdata", "snon_count.txt", package = "DEbPeak")
#' meta.file <- system.file("extdata", "snon_meta.txt", package = "DEbPeak")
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
#' # get gene sets
#' m_t2g <- msigdbr::msigdbr(species = "Mus musculus") %>% dplyr::select(gs_name, ncbi_gene) # dplyr::select(gs_name, entrez_gene) for older version
#' # GSEA add "seed = TRUE" to make result reproducible
#' gsea.results <- ConductGSEA(
#'   da.list = da.list, gene.sets = m_t2g, gene.key = "ENTREZID",
#'   pvalue = 0.05, save = FALSE, seed = TRUE
#' )
#' # visualize the results
#' GSEAPlot(gsea.res = gsea.results$gsea, gs.id = c("GOBP_RESPONSE_TO_CHEMOKINE", "GOBP_EPITHELIAL_CELL_PROLIFERATION"))
GSEAPlot <- function(gsea.res, gs.id = NULL, ...) {
  # check results
  if (is.null(gs.id)) {
    stop("Please provide gene set id with gs.id!")
  }
  # check gsea
  if (nrow(gsea.res) >= 1) {
    gsea.df <- as.data.frame(gsea.res)
    if (length(intersect(gs.id, gsea.df$ID)) >= 1) {
      gs.id <- intersect(gs.id, gsea.df$ID)
      if (length(gs.id) == 1) {
        gs.idx <- which(gsea.df$ID == gs.id)
        gsea.plot <- enrichplot::gseaplot2(gsea.res, geneSetID = gs.id, title = paste(
          gsea.df$ID[gs.idx],
          paste0("NES:", round(gsea.df$NES[gs.idx], 4)),
          paste0("pvalue:", round(gsea.df$pvalue[gs.idx], 4))
        ), ...)
        return(gsea.plot)
      } else if (length(gs.id) > 1) {
        gsea.plot.list <- lapply(gs.id, function(x) {
          x.idx <- which(gsea.df$ID == x)
          enrichplot::gseaplot2(gsea.res, geneSetID = x, title = paste(
            gsea.df$ID[x.idx],
            paste0("NES:", round(gsea.df$NES[x.idx], 4)),
            paste0("pvalue:", round(gsea.df$pvalue[x.idx], 4))
          ), ...)
        })
        names(gsea.plot.list) <- gs.id
        # gsea.plot <- patchwork::wrap_plots(gsea.plot.list, ncol = ncol)
        return(gsea.plot.list)
      }
    } else {
      stop("Please provide valid gene set id(s)!")
    }
  } else {
    gsea.plot <- ggplot() +
      theme_void() +
      geom_text(aes(0, 0, label = "N/A")) +
      xlab(NULL)
    return(gsea.plot)
  }
}
