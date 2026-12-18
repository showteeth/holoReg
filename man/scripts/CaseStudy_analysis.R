# library ----------------
library(tidyverse)
library(holoReg)

# Figure1 -- GRN based on RNA-seq only --------------------
# paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC12490039/, https://www.sciencedirect.com/science/article/pii/S2666379125000060

# * prepare input ---------------
# ** metadata ----------------
# used in build_vignettes.R
setwd("/Gaolab1/songyabing/07_dev/holoReg/build_vignettes/CRM_2024")
# prepare metadata
meta.data = read.csv("Data/RNASeq/InHouse/Metadata/Samples_Metadata.csv")
meta.data.used = meta.data[, c("Patient.ID", "Condition", "ICC.classification")]
meta.data.used = meta.data.used %>%
  dplyr::mutate(ICC.classification =
                  dplyr::case_when(ICC.classification == "AML with CEBPA" ~ "AML: CEBPA",
                                   ICC.classification == "AML with MDS-related cytogenetic abnormalities" ~ "AML: MDS-cyto",
                                   ICC.classification == "AML with MDS-related gene mutations" ~ "AML: MDS-mut",
                                   ICC.classification == "AML with NPM1" ~ "AML: NPM1",
                                   ICC.classification == "AML not otherwise specified" ~ "AML: NOS",
                                   ICC.classification == "BPDCN" ~ "BPDCN",
                                   ICC.classification == "Control" ~ "Control")) %>%
  dplyr::mutate(Patient.ID = paste0("S", Patient.ID)) %>%
  tibble::column_to_rownames(var = "Patient.ID")
colnames(meta.data.used) = c("Condition", "ICC.Type")
meta.file = "/Gaolab1/songyabing/07_dev/holoReg/build_vignettes/CRM_2024/CRM_2024_meta.txt"
write.table(meta.data.used, file = meta.file,
            quote = F, row.names = T, col.names = T, sep = "\t")

# ** raw count matrix ------------
# prepare raw count matrix (the sample names are number, error occurs when reading directly)
raw.mat = read.csv("./Data/RNASeq/InHouse/Counts/Raw_counts/Grouped/Tximport_raw_countmat.csv",
                   row.names = 1, check.names = F)
colnames(raw.mat) = paste0("S", colnames(raw.mat))
raw.mat = round(raw.mat) # convert to integer
raw.count.file = "/Gaolab1/songyabing/07_dev/holoReg/build_vignettes/CRM_2024/CRM_2024_rawCount.txt"
write.table(raw.mat, file = raw.count.file,
            quote = F, row.names = T, col.names = T, sep = "\t")
# raw.mat.final = merge(raw.mat, anno.info[, c("gene_id", "gene_name")], by.x = 0, by.y = "gene_id") %>%
#   dplyr::select(-Row.names) %>%
#   dplyr::group_by(gene_name) %>%
#   dplyr::summarise(across(where(is.numeric), sum, na.rm = TRUE)) %>%
#   tibble::column_to_rownames(var = "gene_name") %>% as.data.frame()
# write.table(raw.mat.final, file = "/Gaolab1/songyabing/07_dev/holoReg/build_vignettes/CRM_2024/CRM_2024_rawCount_symbol.txt",
#             quote = F, row.names = T, col.names = T, sep = "\t")
# preprocess
crm.raw.grn <- PP4GRN(
  meta.file = meta.file, group.key = "Condition", count.file = raw.count.file,
  count.type = "raw", # the input is raw count matrix
  outlier.detection = FALSE, # the BPDCN samples are identified as outliers
  gene.count.filter = 10, # filter genes with total raw counts smaller than 10
  transform.method = "vst", # data transform method: DESeq2's varianceStabilizingTransformation
  gene.frac.filter = 0.5, # filter genes with percent expressed < 50%
  gene.var.filter = 0.5, # filter genes with bottom 50% variance
  sample.frac.filter = 0.5, # filter samples with expressed gene percent < 50%
  return.raw = TRUE # return raw count matrix
)

# ** normalized count matrix -----------------
# prepare normalized count matrix (the sample names are number, error occurs when reading directly)
normalized.mat = read.csv("./Data/RNASeq/InHouse/Counts/Processed_counts/Grouped/DESeq2_vst_normalised_countmat.csv",
                          row.names = 1, check.names = F)
normalized.mat = normalized.mat %>% dplyr::select(-c(GeneSymbol, GeneBiotype))
colnames(normalized.mat) = paste0("S", colnames(normalized.mat))
normalized.count.file = "/Gaolab1/songyabing/07_dev/holoReg/build_vignettes/CRM_2024/CRM_2024_normCount.txt"
write.table(normalized.mat, file = normalized.count.file,
            quote = F, row.names = T, col.names = T, sep = "\t")
# preprocess
crm.normalized.grn <- PP4GRN(
  meta.file = meta.file, group.key = "Condition", count.file = normalized.count.file,
  count.type = "normalized", # the input is normalized count matrix
  gene.count.filter = 10, # filter genes with total normalized counts smaller than 10
  gene.frac.filter = 0.5, # filter genes with percent expressed < 50%
  gene.var.filter = 0.75, # filter genes with bottom 75% variance
  sample.frac.filter = 0.5 # filter samples with expressed gene percent < 50%
)

# ** convert gene ID --------------
# convert gene ID type, you can also use IDConversion, here in line with CRM paper
anno.info = read.csv("./Data/Resources/RNASeq/Annotation_files/GENCODE_v42.gene_metadata.csv")
crm.raw.mat = merge(crm.raw.grn$mat, anno.info[, c("gene_id", "gene_name")],
                    by.x = 0, by.y = "gene_id") %>%
  dplyr::select(-Row.names) %>%
  dplyr::group_by(gene_name) %>%
  dplyr::summarise(across(where(is.numeric), sum, na.rm = TRUE)) %>%
  tibble::column_to_rownames(var = "gene_name") %>% as.data.frame()
crm.norm.mat = merge(crm.normalized.grn, anno.info[, c("gene_id", "gene_name")],
                     by.x = 0, by.y = "gene_id") %>%
  dplyr::select(-Row.names) %>%
  dplyr::group_by(gene_name) %>%
  dplyr::summarise(across(where(is.numeric), sum, na.rm = TRUE)) %>%
  tibble::column_to_rownames(var = "gene_name") %>% as.data.frame()
# load TF list
Human.TFs <- read.table('./Data/Resources/RNASeq/Gene_Metadata/Lambert2018_TFs.txt' , sep = '\t', header = F) %>%
  dplyr::pull(V1)

# save(crm.raw.grn, crm.normalized.grn, crm.raw.mat, crm.norm.mat, Human.TFs, meta.data.used,
#      file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/crm.input.RData")
load("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/crm.input.RData")

# * WGCNA ------------------
# prepare trait matrix
meta.data.used = read.table(meta.file, sep = "\t")
trait.mat = as.data.frame(model.matrix( ~ 0 + Condition + ICC.Type , data = meta.data.used))
wgcna.res =
  RunWGCNA(count.mat = crm.norm.mat,
           cor.method = "bicor", net.type = "signed",
           maxPOutliers= 0.001, TOMType = "signed", minModuleSize = 250,
           trait.mat = trait.mat)

# * GENIE3/ARACNe-AP -------------
genie3.grn =
  InferGRN(count.mat = crm.raw.mat,
           regulators = Human.TFs, # TFs
           method = "GENIE3", nCores = 4 # parameter for GENIE3
  )
aracneap.grn =
  InferGRN(count.mat = crm.norm.mat, regulators = Human.TFs, method = "ARACNe-AP",
           java.path = "/home/songyabing/data/software/jre1.8.0_77/bin/java",
           out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/GRN/ARACNeAP",
           mi.pvalue = "1E-8", # p-value threshold for the MI to be significant
           bootstrap.num = 100, # bootstrap number
           consolidate.pvalue = "0.05", # p-value threshold for the Poisson test of edge significance in multi-bootstrap mode
           consolidate.correction = TRUE, # whether to perform Bonferroni correction
           threads = 4 # number of threads
  )
# save(wgcna.res, genie3.grn, aracneap.grn,
#      file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/crm.grn.RData")
load("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/crm.grn.RData")

# * visualize ----------------------
setwd("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM")
# ** module gene number --------
module.gene.df = wgcna.res$net.stat$module.gene.stat %>%
  dplyr::filter(Module != "MEgrey")
module.gene.df$Module <- droplevels(module.gene.df$Module)
module.gene.plot <-
  ggplot(data = module.gene.df, aes(x = Module, y = Num)) +
  geom_bar(stat = "identity", fill = "black", color = "white") +
  theme_classic() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1), add = c(0, 0))) +
  coord_flip() +
  labs(y = "Gene number")
ggsave(filename = "plots/1.crm_module_gene_stat.pdf", plot = module.gene.plot, width = 4, height = 3)
# ** module correlation ---------
wgcna.res$net.stat$MEs.cor.heatmap@matrix_color_mapping <- ComplexHeatmap::ColorMapping(
  col_fun = circlize::colorRamp2(c(-1, 0, 1), c("blue", "white", "red")),
  name = "PCC"
)
pdf(file = "plots/2.crm_module_me_heatmap.pdf", width = 5, height = 5)
wgcna.res$net.stat$MEs.cor.heatmap
dev.off()
# ** module-trait correlation -------
pdf(file = "plots/3.crm_module_trait_correlation.pdf", width = 6, height = 6)
wgcna.res$module.trait$module.trait.plot
dev.off()
# ** functional enrichment analysis --------
hsa.org.list = PrepareOrgAnno(org.db = "org.Hs.eg.db", txdb = "TxDb.Hsapiens.UCSC.hg38.knownGene", organism.code = "hsa")
module.go.list =
  ModuleFE(wgcna.res = wgcna.res, org.anno.list = hsa.org.list,
           module.vec = NULL, # all modules
           gene.type = "SYMBOL")
# saveRDS(module.go.list, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/crm.module.fe.rds")
module.go.list = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/crm.module.fe.rds")
# ME1 was associated with proliferation and activation of G2/M cell cycle (transcription factors [TFs]: E2F1, MYBL2, and FOXM1)
MEbrown.select.go = module.go.list$MEbrown$table %>%
  dplyr::filter(Description %in% c("DNA replication", "chromosome segregation", "cell cycle DNA replication", "cell cycle G1/S phase transition", "cell cycle G2/M phase transition"))
MEbrown.select.go.plot = EnrichPlot(fe.res = MEbrown.select.go, grad.col.vec = c("grey", "red")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05), add = c(0, 0)))
ggsave(filename = "plots/4.crm_MEbrown_go_plot.pdf", plot = MEbrown.select.go.plot, width = 5, height = 2)
# ME4 with activation of AP1 complex and inflammation (JUN, JUNB, and NFBK2)
MEgreen.select.go = module.go.list$MEgreen$table %>%
  dplyr::filter(Description %in% c("positive regulation of cytokine production", "cellular response to interleukin-1", "T cell activation", "regulation of inflammatory response", "cellular response to hypoxia"))
MEgreen.select.go.plot = EnrichPlot(fe.res = MEgreen.select.go, grad.col.vec = c("grey", "red")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05), add = c(0, 0)))
ggsave(filename = "plots/4.crm_MEgreen_go_plot.pdf", plot = MEgreen.select.go.plot, width = 5, height = 2)
# ME5 with myeloid differentiation and regulation (SPI1, MAFB, and KLF4)
MEturquoise.select.go = module.go.list$MEturquoise$table %>%
  dplyr::filter(Description %in% c("neutrophil activation involved in immune response", "positive regulation of interleukin-6 production", "macrophage activation", "myeloid leukocyte differentiation", "myeloid leukocyte migration"))
MEturquoise.select.go.plot = EnrichPlot(fe.res = MEturquoise.select.go, grad.col.vec = c("grey", "red")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05), add = c(0, 0))) +
  scale_fill_gradient(low = "grey", high = "red", limits = c(NA, 10), oob = scales::squish)
ggsave(filename = "plots/4.crm_MEturquoise_go_plot.pdf", plot = MEturquoise.select.go.plot, width = 5, height = 2)
# ** ME plot ----------
me.ridge.plot =
  MEPlot(wgcna.res = wgcna.res, trait.df = meta.data.used, trait.col = "Condition",
         type = "ridge")
ggsave(filename = "plots/5.crm_module_me_condition.pdf", plot = me.ridge.plot, width = 4, height = 4)
# ** module membership and gene significance -------------
control.gs.filtered = wgcna.res$mm.connectivity.gs %>%
  dplyr::filter(ModuleMembership >= 0.8) %>%
  dplyr::filter(ConditionControl.GS >= 0.5)
# bpcmml.gs.filtered = wgcna.res$mm.connectivity.gs %>%
#   dplyr::filter(ModuleMembership >= 0.8) %>%
#   dplyr::filter(`ConditionBP-CMML.GS` >= 0.3)
MEbrown.mm.connectivity.gs = wgcna.res$mm.connectivity.gs %>%
  dplyr::filter(Module == "MEbrown")
MEbrown.mm.gs.label = MEbrown.mm.connectivity.gs %>%
  dplyr::filter(ModuleMembership >= 0.8) %>%
  dplyr::filter(ConditionControl.GS >= 0.5) %>%
  dplyr::arrange(desc(ConditionControl.GS), desc(ModuleMembership))
library(ggpubr)
MEbrown.mm.gs.plot =
  ggscatter(MEbrown.mm.connectivity.gs, x = "ModuleMembership", y = "ConditionControl.GS",
          color = "brown", size = 4, shape = 21,
          add = "reg.line", # linear fit
          conf.int = TRUE, # 95% confidence band
          add.params = list(color = "red", fill = "blue")) +
  stat_cor(method = "pearson") +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  geom_vline(xintercept = 0.8, linetype = "dashed")
ggsave(filename = "plots/6.crm_MEbrown_mm_vs_gs_plot.pdf", plot = MEbrown.mm.gs.plot, width = 4, height = 4)
# ** module membership and connectivity --------------
MEbrown.hub.genes = wgcna.res$hub.genes %>%
  dplyr::filter(Module == "MEbrown")
MEbrown.mm.connectivity.pd = MEbrown.mm.connectivity.gs
MEbrown.mm.connectivity.pd$Type = ifelse(rownames(MEbrown.mm.connectivity.pd) %in% rownames(MEbrown.hub.genes), "HubGenes", "Others")
MEbrown.mm.connectivity.plot =
  ggscatter(MEbrown.mm.connectivity.pd, x = "ModuleMembership", y = "kWithin",
            color = "Type", size = 4, shape = 21,
            add = "reg.line", # linear fit
            conf.int = TRUE, # 95% confidence band
            add.params = list(color = "red", fill = "blue")) +
  stat_cor(method = "pearson") +
  scale_color_manual(values = c("Others" = "brown", "HubGenes" = "black"))
ggsave(filename = "plots/6.crm_MEbrown_hubgene_plot.pdf", plot = MEbrown.mm.connectivity.plot, width = 4, height = 4.5)
# ** TF --------------
# combine GENIE3 and WGCNA
wgcna.genie3.res = ModuleTF(wgcna.res = wgcna.res, reg.res = genie3.grn, method = "median")
# saveRDS(wgcna.genie3.res, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/crm.wgcna.genie3.rds")
wgcna.genie3.res = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/crm.wgcna.genie3.rds")
MEbrown.genie3.toptfs =
  ModuleTFPlot(combine.res = wgcna.genie3.res, module = "MEbrown",
               show.tf.num = 15, plot.type = "dot")
ggsave(filename = "plots/7.crm_MEbrown_genie3_toptfs.pdf", plot = MEbrown.genie3.toptfs, width = 4, height = 3.5)
MEgreen.genie3.toptfs =
  ModuleTFPlot(combine.res = wgcna.genie3.res, module = "MEgreen",
               show.tf.num = 15, plot.type = "dot")
ggsave(filename = "plots/7.crm_MEgreen_genie3_toptfs.pdf", plot = MEgreen.genie3.toptfs, width = 4, height = 3.5)
MEturquoise.genie3.toptfs =
  ModuleTFPlot(combine.res = wgcna.genie3.res, module = "MEturquoise",
               show.tf.num = 15, plot.type = "dot")
ggsave(filename = "plots/7.crm_MEturquoise_genie3_toptfs.pdf", plot = MEturquoise.genie3.toptfs, width = 4, height = 3.5)
# ** network ------------
library(igraph)
igraph.res =
  ExportWGCNANetwork(wgcna.res = wgcna.res,
                     module.vec = NULL, # NULL means all modules
                     mode = "separate", # export files for each module
                     out.to = "igraph",
                     threshold = 0.02 # threshold for including edges in the output
  )
MEbrown.network =
  GRNPlot(grn.res = igraph.res$OutData$MEbrown, # visualize the MEbrown module
          method = "WGCNA",
          layout = "igraph::layout_with_lgl", # the layout
          subset.genes = c("E2F1", "MYBL2", "FOXM1", "ZNF367"), # select edges with genes
          weight.threshold = quantile(E(igraph.res$OutData$MEbrown)$weight, 0.95), # filter by weight
          tf.vec = c("E2F1", "MYBL2", "FOXM1", "ZNF367"), # mark these genes as TFs
          show.labels = c("E2F1", "MYBL2", "FOXM1", "ZNF367") # show label
  )
ggsave(filename = "plots/8.crm_MEbrown_network.pdf", plot = MEbrown.network, width = 4, height = 3.2)

# ** module compare ---------------
exp_SP <- readRDS("/home/songyabing/Gaolab/07_dev/holoReg/rnagrn/data/exp_SP.rds")
exp_UP <- readRDS("/home/songyabing/Gaolab/07_dev/holoReg/rnagrn/data/exp_UP.rds")
up.wgcna = RunWGCNA(count.mat = t(exp_UP), soft.threshold = 6,
                    cor.method = "pearson", net.type = "unsigned",
                    minModuleSize = 30, TOMType = "unsigned", mergeCutHeight = 0.25)
sp.wgcna = RunWGCNA(count.mat = t(exp_SP), soft.threshold = 6,
                    cor.method = "pearson", net.type = "unsigned",
                    minModuleSize = 30, TOMType = "unsigned", mergeCutHeight = 0.25)
# save(up.wgcna, sp.wgcna, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/MC/GM.wgcna.RData")
load("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/MC/GM.wgcna.RData")
compare.js.res =
  ModuleComparison(wgcna.list = list(UP = up.wgcna, SP = sp.wgcna),
                   method = "Similarity", ref.net = 1)
compare.mp.res =
  ModuleComparison(wgcna.list = list(UP = up.wgcna, SP = sp.wgcna),
                   method = "Preservation", ref.net = 1)
# save(compare.js.res, compare.mp.res, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/MC/GM.module.compare.RData")
load("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/MC/GM.module.compare.RData")
setwd("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM")
pdf(file = "plots/9.gm_module_compare_js.pdf", width = 14, height = 8)
compare.js.res$JaccardSimilarity.plot
dev.off()
compare.mp.res.label = compare.mp.res$module.preservation.data %>%
  dplyr::filter(ModuleSizes >= 250)
compare.mp.plot = ggplot() +
  geom_point(data = compare.mp.res$module.preservation.data,
             aes(x = MedianRank, y = Zsummary, fill = Module),
             color = "black", size = 4, pch = 21) +
  scale_fill_manual(values = compare.mp.res$module.preservation.data$ModuleColors) +
  ggrepel::geom_text_repel(data = compare.mp.res.label,
                           aes(x = MedianRank, y = Zsummary, label = Module),
                           color = "black") +
  theme_classic() +
  theme(legend.position = "none") +
  labs(x = "Median Rank", y = "Zsummary", title = "Module Preservation") +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_hline(yintercept = 2, linetype = "dashed", color = "red") + # Threshold line
  geom_hline(yintercept = 10, linetype = "dashed", color = "blue") # Strong preservation line
ggsave(filename = "plots/9.gm_module_compare_mp.pdf", plot = compare.mp.plot, width = 4, height = 4)
# functional enrichment analysis
hsa.org.list = PrepareOrgAnno(org.db = "org.Hs.eg.db", txdb = "TxDb.Hsapiens.UCSC.hg38.knownGene", organism.code = "hsa")
gm.module.go.list =
  ModuleFE(wgcna.res = up.wgcna, org.anno.list = hsa.org.list,
           module.vec = NULL, # all modules
           gene.type = "SYMBOL")
# saveRDS(gm.module.go.list, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/gm.module.fe.rds")
gm.module.go.list = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/gm.module.fe.rds")
MEsalmon.select.go = gm.module.go.list$MEsalmon$table %>%
  dplyr::filter(Description %in% c("T cell activation", "positive regulation of leukocyte cell-cell adhesion", "positive regulation of T cell activation", "T cell receptor signaling pathway", "lymphocyte differentiation", "positive regulation of leukocyte activation", "T cell differentiation", "positive regulation of lymphocyte activation"))
MEsalmon.select.go.plot = EnrichPlot(fe.res = MEsalmon.select.go, grad.col.vec = c("grey", "red"), plot.type = "dot") +
  scale_color_gradient(low = "grey", high = "red", limits = c(5, NA), oob = scales::squish)
ggsave(filename = "plots/9.gm_MEsalmon_go_plot.pdf", plot = MEsalmon.select.go.plot, width = 5, height = 2.5)

# ** 保存结果 ----------------
# save.image("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/Figure1_CRM.RData")
load("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure1_CRM/Figure1_CRM.RData")

# Figure2 -- infer targets --------------
# paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC6482019/, https://pmc.ncbi.nlm.nih.gov/articles/PMC11785376/

# * differential analysis ------------
# set the timeout
options(timeout = 3600)
rna.count.file <- system.file("extdata", "debchip_count.txt", package = "holoReg")
rna.meta.file <- system.file("extdata", "debchip_meta.txt", package = "holoReg")
# prepare annotation list
mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
# for mouse, KEGG require ENTREZID, the gene ID type of count matrix in count.file is ENSEMBL, so skip KEGG
sa.rna.da.res <- ConductDESeq2(
  meta.file = rna.meta.file, org.anno.list = mmu.anno.list, gene.type = "SYMBOL", # the gene ID type of count matrix in count.file
  group.key = "condition", ref.group = "NF",
  count.file = rna.count.file, count.source = "htseq-count", # the source of count matrix
  out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/DA",
  signif = "padj", signif.threshold = 0.05, l2fc.threshold = 1
)
# saveRDS(sa.rna.da.res, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sa.rna.da.res.rds")
sa.rna.da.res = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sa.rna.da.res.rds")
# openxlsx::write.xlsx(x = sa.rna.da.res$DA$AllResults, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sa.rna.da.all.xlsx", row.names = T)

# * visualization ------------------
setwd("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA")
# ** quality control -------------
ggsave(filename = "plots/1.sa_qc_cpm.pdf", plot = sa.rna.da.res$QC$CPM, width = 5, height = 3.5)
ggsave(filename = "plots/1.sa_qc_saturation.pdf", plot = sa.rna.da.res$QC$Saturation, width = 4.5, height = 3.5)
pdf(file = "plots/1.sa_qc_correlation.pdf", width = 9.5, height = 3.5)
sa.rna.da.res$QC$SampleCorrelation
dev.off()
# sa.rawdds = sa.rna.da.res$DA$rawdaobj
# sa.keep.genes <- rowSums(DESeq2::counts(sa.rawdds, normalized = FALSE)) >= 10
# sa.dds <- sa.rawdds[sa.keep.genes, ]
# sa.sc.plot <- SampleQC(daobj = sa.dds, transform.method = "rlog", group.key = "condition")
# setwd("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA")
# pdf(file = "plots/1.sa_qc_correlation.pdf", width = 9.5, height = 3.5)
# sa.sc.plot
# dev.off()
ggsave(filename = "plots/1.sa_qc_pca.pdf", plot = sa.rna.da.res$QC$PCA, width = 6, height = 6)
# ** PCA ----------------
pc1.loading.plot = LoadingPlot(pca = sa.rna.da.res$PCA$PCAInfo, type = "bar", pc = 1, plot.col = 1)
ggsave(filename = "plots/2.sa_pca_loading.pdf", plot = pc1.loading.plot, width = 4, height = 3)
# positive
pc1.positive.go.res = read.csv("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/DA/2.PCA/PC1/Positive/PC1_Positive_ALL_GO.csv")
pc1.positive.go.plot = EnrichPlot(fe.res = pc1.positive.go.res[1:5, ], grad.col.vec = c("grey", "red"), plot.type = "bar") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05), add = c(0, 0))) +
  scale_fill_gradient(low = "grey", high = "red", limits = c(9, NA), oob = scales::squish)
ggsave(filename = "plots/2.sa_pc1_positive_go_plot.pdf", plot = pc1.positive.go.plot, width = 5, height = 2.5)
# negative
pc1.negative.go.res = read.table("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/DA/2.PCA/PC1/Negative/PC1_Negative_ALL_GO.csv", sep = ",", nrows = 20, header = T)
pc1.negative.go.plot = EnrichPlot(fe.res = pc1.negative.go.res[1:5, ], grad.col.vec = c("grey", "red"), plot.type = "bar") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05), add = c(0, 0))) +
  scale_fill_gradient(low = "grey", high = "red", limits = c(14, NA), oob = scales::squish)
ggsave(filename = "plots/2.sa_pc1_negative_go_plot.pdf", plot = pc1.negative.go.plot, width = 5, height = 2.5)
# ** DEA ---------
volcano.plot =
  VolcanoPlot(da.list = sa.rna.da.res$DA$da.list, point.alpha = 1,
              label.num = 2, label.color = c("purple", "green"), tick.trans = NULL)
ggsave(filename = "plots/3.sa_da_volcano.pdf", plot = volcano.plot, width = 3.5, height = 4)
# ** FEA ------------
# up
up.go.res = read.csv("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/DA/4.FunctionalEnrichment/Up_ALL_GO.csv")
up.select.go = up.go.res %>%
  dplyr::filter(Description %in% c("oxidative phosphorylation", "diacylglycerol metabolic process", "regulation of cation transmembrane transport", "myelination in peripheral nervous system", "Schwann cell development", "positive regulation of ion transport", "positive regulation of neuron differentiation", "positive regulation of neuron projection development", "negative regulation of neuron apoptotic process"))
up.select.go$p.adjust = as.numeric(up.select.go$p.adjust)
up.select.go.plot = EnrichPlot(fe.res = up.select.go, grad.col.vec = c("grey", "red"), plot.type = "bar") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05), add = c(0, 0))) +
  scale_fill_gradient(low = "grey", high = "red", limits = c(1.4, NA), oob = scales::squish)
ggsave(filename = "plots/4.sa_fea_up_go.pdf", plot = up.select.go.plot, width = 5, height = 3)
# down
down.go.res = read.csv("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/DA/4.FunctionalEnrichment/Down_ALL_GO.csv")
down.select.go = down.go.res %>%
  dplyr::filter(Description %in% c("positive regulation of innate immune response", "positive regulation of T cell activation", "positive regulation of cytokine production", "positive regulation of cell adhesion", "cytokine-mediated signaling pathway"))
down.select.go$p.adjust = as.numeric(down.select.go$p.adjust)
# KEGG
options(timeout = 3600)
# return list
sa.rna.kegg.results <- ConductFE(
  da.list = sa.rna.da.res$DA$da.list, # output by ConductDA, ExtractDA$da.list, ConductDESeq2$DA$da.list
  org.anno.list = mmu.anno.list, # species specific annotations
  gene.key = "ENTREZID", # column in da.list$AllResults to perform enrichment analysis, default: rownames(da.list$AllResults)
  gene.type = "ENTREZID", # gene ID type corresponding to gene.key
  enrich.type = "KEGG" # enrichment type
)
# saveRDS(sa.rna.kegg.results, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sa.rna.kegg.rds")
sa.rna.kegg.results = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sa.rna.kegg.rds")
down.select.kegg = sa.rna.kegg.results$Down$KEGG$table %>%
  dplyr::filter(Description %in% c("PI3K-Akt signaling pathway - Mus musculus (house mouse)", "JAK-STAT signaling pathway - Mus musculus (house mouse)", "NF-kappa B signaling pathway - Mus musculus (house mouse)")) %>%
  dplyr::mutate(Description = gsub(pattern = " - Mus musculus \\(house mouse\\)", replacement = "", x = Description))
down.select.go.kegg = rbind(down.select.go %>% dplyr::select(-ONTOLOGY), down.select.kegg)
down.select.go.kegg.plot = EnrichPlot(fe.res = down.select.go.kegg, grad.col.vec = c("grey", "red"), plot.type = "bar") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05), add = c(0, 0))) +
  scale_fill_gradient(low = "grey", high = "red", limits = c(3, NA), oob = scales::squish)
ggsave(filename = "plots/4.sa_fea_down_go_kegg.pdf", plot = down.select.go.kegg.plot, width = 5, height = 3)

# ** GESA -------------
# create gene sets: the gene ID type is ENTREZID
m_t2g <- msigdbr::msigdbr(species = "Mus musculus") %>%
  dplyr::select(gs_name, entrez_gene)
gsea.results <- ConductGSEA(
  da.list = sa.rna.da.res$DA$da.list, gene.sets = m_t2g, # dataframe contains gene sets
  gene.key = "ENTREZID", # column in da.list$AllResults that matches the gene ID type of gene.sets
  pvalue = 0.05, # significance threshold
  save = FALSE, # return list contains results
  seed = TRUE # additional parameter for GSEA, make result reproducible
)
# saveRDS(gsea.results, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sa.rna.gesa.rds")
gsea.results = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sa.rna.gesa.rds")
gsea.results$table %>% dplyr::filter(ID %in% c("REACTOME_NEURONAL_SYSTEM", "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION", "GOBP_CYTOKINE_MEDIATED_SIGNALING_PATHWAY", "GOBP_POSITIVE_REGULATION_OF_INNATE_IMMUNE_RESPONSE")) %>% View()
gsea.plots = GSEAPlot(gsea.res = gsea.results$gsea, gs.id = c("REACTOME_NEURONAL_SYSTEM", "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION", "GOBP_CYTOKINE_MEDIATED_SIGNALING_PATHWAY", "GOBP_POSITIVE_REGULATION_OF_INNATE_IMMUNE_RESPONSE"))
ggsave(filename = "plots/4.sa_gsea_neuronal_syatem.pdf", plot = gsea.plots$REACTOME_NEURONAL_SYSTEM, width = 3.5, height = 3)
ggsave(filename = "plots/4.sa_gsea_ecm_organization.pdf", plot = gsea.plots$REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION, width = 3.5, height = 3)
ggsave(filename = "plots/4.sa_gsea_cytokine.pdf", plot = gsea.plots$GOBP_CYTOKINE_MEDIATED_SIGNALING_PATHWAY, width = 3.5, height = 3)
ggsave(filename = "plots/4.sa_gsea_innate.pdf", plot = gsea.plots$GOBP_POSITIVE_REGULATION_OF_INNATE_IMMUNE_RESPONSE, width = 3.5, height = 3)

# * ChIP-seq and ATAC-seq ---------------
# ChIP-seq
peak.file <- system.file("extdata", "debchip_peaks.bed", package = "holoReg")
peak.df <- GetConsensusPeak(peak.file = peak.file)
# prepare annotation list
mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
peak.profile <- PeakProfile(peak.df, org.anno.list = mmu.anno.list,
                            by = "gene", # One of gene, transcript, exon, intron, 3UTR, 5UTR.
                            region.type = "body", # One of start_site, end_site, body
                            nbin = 800)
pdf(file = "plots/5.sa_chip_heatmap.pdf", width = 3, height = 4)
peak.profile$peak.heatmap
dev.off()
ggsave(filename = "plots/5.sa_chip_profile.pdf", plot = peak.profile$peak.type.profile, width = 4, height = 2.5)
# assign peaks to nearest genes and genomic regions
peak.anno <- PeakAnno(
  peak.df = peak.df, org.anno.list = mmu.anno.list,
  up.dist = 20000, down.dist = 20000 # TSS +- 20kb -> promoter
)
# openxlsx::write.xlsx(x = peak.anno$df, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sa.chip.anno.xlsx", row.names = F)
ggsave(filename = "plots/5.sa_chip_anno_distribution.pdf", plot = peak.anno$plots$distribution, width = 5, height = 1.5)

chip.pos.region = ggplot2::ggplot_build(peak.anno$plots$distribution)$data[[1]] %>%
  dplyr::mutate(Frac = y - ymin) %>% dplyr::select(c(fill, y, ymin, Frac))
chip.neg.region = ggplot2::ggplot_build(peak.anno$plots$distribution)$data[[2]] %>%
  dplyr::mutate(Frac = y - ymin) %>% dplyr::select(c(fill, y, ymin, Frac))
chip.pos.region$Frac + chip.neg.region$Frac
cumsum(chip.pos.region$Frac + chip.neg.region$Frac)

# ATAC-seq
atac.peak.file <- system.file("extdata", "debatac_peaks.bed", package = "holoReg")
atac.peak.df <- GetConsensusPeak(peak.file = atac.peak.file)
atac.peak.profile <-
  PeakProfile(atac.peak.df, org.anno.list = mmu.anno.list,
              by = "gene", # One of gene, transcript, exon, intron, 3UTR, 5UTR.
              region.type = "body", # One of start_site, end_site, body
              nbin = 800)
pdf(file = "plots/5.sa_atac_heatmap.pdf", width = 3, height = 4)
atac.peak.profile$peak.heatmap
dev.off()
ggsave(filename = "plots/5.sa_atac_profile.pdf", plot = atac.peak.profile$peak.type.profile, width = 4, height = 2.5)
atac.peak.anno <- PeakAnno(
  peak.df = atac.peak.df, org.anno.list = mmu.anno.list,
  up.dist = 20000, down.dist = 20000
)
# openxlsx::write.xlsx(x = atac.peak.anno$df, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sa.atac.anno.xlsx", row.names = F)
ggsave(filename = "plots/5.sa_atac_anno_distribution.pdf", plot = atac.peak.anno$plots$distribution, width = 5, height = 1.5)

atac.pos.region = ggplot2::ggplot_build(atac.peak.anno$plots$distribution)$data[[1]] %>%
  dplyr::mutate(Frac = y - ymin) %>% dplyr::select(c(fill, y, ymin, Frac))
atac.neg.region = ggplot2::ggplot_build(atac.peak.anno$plots$distribution)$data[[2]] %>%
  dplyr::mutate(Frac = y - ymin) %>% dplyr::select(c(fill, y, ymin, Frac))
atac.pos.region$Frac + atac.neg.region$Frac
cumsum(atac.pos.region$Frac + atac.neg.region$Frac)

# * integration ---------------
sa.rna.chip.atac <- RNAbCA(
  rna.list = sa.rna.da.res$DA$da.list,
  chip.peak.res = peak.anno$df,
  atac.peak.res = atac.peak.anno$df,
  peak.anno.key = "Promoter",
  rna.merge.key = "ENTREZID",
  chip.merge.key = NULL,
  atac.merge.key = NULL
)
inte.venn.plot = InteVenn(inte.res = sa.rna.chip.atac, inte.type = "RNAbCA", show_percentage = FALSE)
ggsave(filename = "plots/6.sa_inte_venn.pdf", plot = inte.venn.plot, width = 4, height = 4)
# confirmed by qRT-PCR
sa.rna.chip.atac %>% dplyr::filter(Gene %in% c("Mbp", "Pmp22", "Deptor", "Rnf157", "Syt6"))
sa.rna.chip.atac %>%
  dplyr::filter(Gene %in% c("Bcl3", "Stk17b", "Ccnd1", "Ern1", "Sdc4", "Il4ra", "Col8a1", "Fbln2", "Pstpip1"))
# functional enrichment analysis
downbpeak.go.res =
  InteFE(inte.res = sa.rna.chip.atac,
         org.anno.list = mmu.anno.list, # annotation list
         fe.key = "DOWNbPeak", # the category in Type column to perform GO enrichment
         gene.key = "Gene", # the column in rna.chip.atac to perform GO enrichment
         gene.type = "SYMBOL" # the gene ID type of gene.key
  )
# saveRDS(downbpeak.go.res, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sa.inte.go.rds")
downbpeak.go.res = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sa.inte.go.rds")
downbpeak.select.go = downbpeak.go.res$table %>%
  dplyr::filter(Description %in% c("T-helper 2 cell differentiation", "positive regulation of cell-substrate adhesion", "type 2 immune response", "cell activation involved in immune response", "extracellular matrix organization"))
downbpeak.select.go.plot = EnrichPlot(fe.res = downbpeak.select.go, grad.col.vec = c("grey", "red"), plot.type = "dot") +
  scale_color_gradient(low = "grey", high = "red", limits = c(1.4, NA), oob = scales::squish, breaks = c(1.4, 1.6, 1.8)) +
  scale_size(range = c(2, 4), breaks = c(2, 2.5, 3))
ggsave(filename = "plots/6.sa_inte_go.pdf", plot = downbpeak.select.go.plot, width = 5, height = 2.5)

# * 保存结果 -----------------------
# save.image("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/Figure2_SA.RData")
load("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/Figure2_SA.RData")

# * BETA --------------
# sma9.da.res = openxlsx::read.xlsx("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/elife/elife-99394-supp2.xlsx", sheet = 2)
# sma9.da.res = sma9.da.res %>% tibble::column_to_rownames(var = "GeneID") %>%
#   dplyr::select(c(logFC, FDR)) %>%
#   purrr::set_names(c("log2FoldChange", "padj"))
# openxlsx::write.xlsx(x = sma9.da.res, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/elife/sma9.da.res.xlsx", row.names = T)
# sma9.peaks = openxlsx::read.xlsx("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/elife/elife-99394-supp1.xlsx", sheet = 2)
# sma9.peaks$start = as.integer(sma9.peaks$start)
# sma9.peaks$end = as.integer(sma9.peaks$end)
# openxlsx::write.xlsx(x = sma9.peaks, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/elife/sma9.peaks.xlsx", row.names = F)
# RNA-seq
sma9.da.res = openxlsx::read.xlsx("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/elife/elife-99394-supp2.xlsx", sheet = 2)
sma9.da.res = sma9.da.res %>% tibble::column_to_rownames(var = "GeneID") %>%
  dplyr::select(c(logFC, FDR)) %>%
  purrr::set_names(c("log2FoldChange", "FDR"))
sma9.da.list = list(AllResults = sma9.da.res, paras = list(signif = "FDR"))
# ChIP-seq
sma9.peaks = openxlsx::read.xlsx("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/elife/elife-99394-supp1.xlsx", sheet = 2)
sma9.peaks$start = as.integer(sma9.peaks$start)
sma9.peaks$end = as.integer(sma9.peaks$end)
# gtf file
# https://ftp.ebi.ac.uk/pub/databases/wormbase/releases/WS245/species/c_elegans/PRJNA13758/annotation/
# gffread c_elegans.PRJNA13758.WS245.annotations.gff3 -T -o c_elegans.PRJNA13758.WS245.annotations.gtf
ce.gtf.raw = rtracklayer::import("/Gaolab1/songyabing/07_dev/holoReg/beta/C_elegans/c_elegans.PRJNA13758.WS245.annotations.gtf", format = "gtf")
ce.gtf = ce.gtf.raw %>% as.data.frame() %>%
  dplyr::mutate(gene_id = gsub(pattern = "Gene:", replacement = "", x = gene_id)) %>%
  dplyr::mutate(transcript_id = gsub(pattern = "Transcript:", replacement = "", x = transcript_id)) %>%
  dplyr::filter(grepl(pattern = "^WBGene", x = gene_id)) %>%
  dplyr::filter(seqnames!="MtDNA")
# mismatch between seqnames in gtf file and sma9.peaks
ce.gtf$seqnames = as.character(ce.gtf$seqnames)
ce.gtf$seqnames = gsub(pattern = "^III$", replacement = "chr3", x = ce.gtf$seqnames)
ce.gtf$seqnames = gsub(pattern = "^IV$", replacement = "chr4", x = ce.gtf$seqnames)
ce.gtf$seqnames = gsub(pattern = "^V$", replacement = "chr5", x = ce.gtf$seqnames)
ce.gtf$seqnames = gsub(pattern = "^II$", replacement = "chr2", x = ce.gtf$seqnames)
ce.gtf$seqnames = gsub(pattern = "^I$", replacement = "chr1", x = ce.gtf$seqnames)
ce.gtf$seqnames = gsub(pattern = "^X$", replacement = "chrX", x = ce.gtf$seqnames)
ce.gtf.gr = GenomicRanges::makeGRangesFromDataFrame(ce.gtf, keep.extra.columns = T)
rtracklayer::export(object = ce.gtf.gr, con = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/elife/c_elegans.PRJNA13758.WS245.annotations.used.gtf", format = "gtf")
# run BETA
sma9.beta =
  RunBETA(rna.list = sma9.da.list, peak.res = sma9.peaks, rna.status = "knockdown",
          beta.path = "~/anaconda3/bin/beta", beta.paras = "--gname2 -n sma9 -d 3000 --cutoff 0.05 --da 500",
          genome = "custom", gtf.file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/elife/c_elegans.PRJNA13758.WS245.annotations.used.gtf",
          out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/elife/BETA")
# saveRDS(sma9.beta, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sma9.beta.rds")
sma9.beta = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/sma9.beta.rds")
# variables from sma9_function_prediction.R
load("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure2_SA/elife/sma9.beta.plot.RData")
sma9.beta.plot.df = data.frame(Rank = x, background = cbg, upregulate = chs[["upregulate"]], downregulate = chs[["downregulate"]])
sma9.beta.plot.df.used = reshape::melt(sma9.beta.plot.df, id = "Rank")
sma9.beta.plot = ggplot() +
  geom_line(data = sma9.beta.plot.df.used, mapping = aes(x = Rank, y = value, color = variable, linetype = variable)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02), add = c(0, 0))) +
  scale_y_continuous(expand = c(0,0)) +
  theme_classic() +
  theme(panel.background = element_rect(color = "black"),
        legend.position = c(0.2, 0.5)) +
  scale_linetype_manual(values = c("background" = 2, "upregulate" = 1, "downregulate" = 1),
                        labels = c("background", paste("upregulate (", format(p_values[["upregulate"]], digits=3), ")", sep=""),
                                   paste("downregulate (", format(p_values[["downregulate"]], digits=3), ")", sep=""))) +
  scale_color_manual(values = c("background" = "black", "upregulate" = "red", "downregulate" = "blue"),
                     labels = c("background", paste("upregulate (", format(p_values[["upregulate"]], digits=3), ")", sep=""),
                                paste("downregulate (", format(p_values[["downregulate"]], digits=3), ")", sep=""))) +
  labs(y = "Cumulative Fraction of Genes%", x = "Rank of genes based on Regulatory Potential Score (from high to low)")
ggsave(filename = "plots/7.elife_sma9_beta.pdf", plot = sma9.beta.plot, width = 4, height = 3.5)
# stat
sma9.beta.targets =
  data.frame(Targets = c(unique(sma9.beta$UpTargets$GeneSymbol), unique(sma9.beta$DownTargets$GeneSymbol)),
             Type = c(rep("UpTargets", length(unique(sma9.beta$UpTargets$GeneSymbol))),
                      rep("DownTargets", length(unique(sma9.beta$DownTargets$GeneSymbol)))))
sma9.beta.targets.stat = sma9.beta.targets %>%
  dplyr::group_by(Type) %>%
  dplyr::summarise(Num = n()) %>%
  purrr::set_names(c("group", "count"))
sma9.beta.targets.stat.plot =
  ggpie::ggpie(
    data = sma9.beta.targets.stat, count_type = "count", label_pos = "out",
    label_type = "horizon", label_info = "ratio"
  ) +
  theme(legend.title = element_blank())
ggsave(filename = "plots/7.elife_sma9_target_stat.pdf", plot = sma9.beta.targets.stat.plot, width = 3, height = 3)

# Figure3 -- infer TFs --------------------
# paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC8054351/

# * RNA-seq only ---------------
# ** differential analysis -----------
GSE149838.dds <- ParseGEORNA(
  acce = "GSE149838",
  load2dds = TRUE, # load the count matrix to DESeqDataSet
  down.supp = TRUE, # extract count matrix from supplementary file
  supp.idx = 1
)
GSE149838.dds@colData$condition = factor(c(rep("KO", 5), rep("WT", 3)))
# prepare annotation list
mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
# set the timeout
options(timeout = 3600)
# quality control, principal component analysis, differential analysis, functional enrichment analysis
GSE149838.res <- ConductDESeq2(
  daobj = GSE149838.dds, org.anno.list = mmu.anno.list, gene.type = "SYMBOL", # the gene ID type of count matrix in count.file
  group.key = "condition", ref.group = "WT", outlier.detection = TRUE, # remove outlier
  out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838/DA",
  signif = "padj", signif.threshold = 0.05, l2fc.threshold = 0.5
)
# saveRDS(GSE149838.res, file="/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838.res.rds")
GSE149838.res = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838.res.rds")
# openxlsx::write.xlsx(x = GSE149838.res$DA$AllResults, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838_da_all.xlsx", row.names = T)
# PCA
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/plots/1.cell_rna_qc_pca.pdf",
       plot = GSE149838.res$QC$PCA, width = 6, height = 6)

# ** TF enrichment analysis ------------
# up-regulated genes
GSE149838.upsig.df <- GSE149838.res$DA$UpSig
# non-DEGs (used in TFEA.ChIP)
GSE149838.contorl.df <- GSE149838.res$DA$AllResults %>%
  dplyr::filter(padj > 0.5 & abs(log2FoldChange) < 0.25)
# write.table(x = GSE149838.upsig.df$Gene, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838_upsigs.txt", row.names = F, col.names = F, quote = F)
# write.table(x = GSE149838.upsig.df$ENTREZID, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838_upsigs_entrez.txt", row.names = F, col.names = F, quote = F)
# write.table(x = rownames(GSE149838.contorl.df), file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838_controlgenes.txt", row.names = F, col.names = F, quote = F)
# convert mouse gene symbol to human entrez id (used in TFEA.ChIP)
mouse2human.all = data.table::fread("https://raw.githubusercontent.com/AllenInstitute/GeneOrthology/refs/heads/main/csv/mouse_human_marmoset_macaque_orthologs_20231113.csv")
GSE149838.upsig.ids <- mouse2human.all %>%
  dplyr::filter(mouse_Symbol %in% GSE149838.upsig.df$Gene) %>%
  dplyr::pull(human_geneid)
GSE149838.contorl.ids <- mouse2human.all %>%
  dplyr::filter(mouse_Symbol %in% rownames(GSE149838.contorl.df)) %>%
  dplyr::pull(human_geneid)
# ChEA3
chea3.res <- InferRegulator(genes = GSE149838.upsig.df$Gene, org.anno.list = mmu.anno.list, method = "ChEA3")
chea3.plot = RegulatorPlot(infer.res = chea3.res, method = "ChEA3", label.tf = c("RUNX1", "RUNX2", "RUNX3"))
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/plots/2.cell.rna.chea3.pdf",
       plot = chea3.plot, width = 4, height = 4)
# BART2
bart2.res <- InferRegulator(
  genes = GSE149838.upsig.df$Gene, org.anno.list = mmu.anno.list, method = "BART2",
  bart2.path = "~/anaconda3/bin/bart2"
)
bart2.plot = RegulatorPlot(infer.res = bart2.res, method = "BART2", label.tf = c("RUNX1", "RUNX2", "RUNX3"))
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/plots/2.cell.rna.bart2.pdf",
       plot = bart2.plot, width = 4, height = 4)
# TFEA.ChIP
tfea.res <- InferRegulator(genes = GSE149838.upsig.ids, control.genes = GSE149838.contorl.ids,
                           method = "TFEA.ChIP")
tfea.res.plot = tfea.res %>% dplyr::filter(ES > 0)
tfea.plot = RegulatorPlot(infer.res = tfea.res.plot, method = "TFEA.ChIP", label.tf = c("RUNX1", "RUNX2", "RUNX3"))
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/plots/2.cell.rna.tfea.pdf",
       plot = tfea.plot, width = 4, height = 4)
# save(chea3.res, bart2.res, tfea.res, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838.tf.enrichment.RData")
load("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838.tf.enrichment.RData")

# ** motif enrichment analysis ---------------
# Homer
GSE149838.upsig.homer =
  MD4RNA(genes = GSE149838.upsig.df$ENTREZID, org.anno.list = mmu.anno.list,
         genome = "/data/BioII/toC/songyabing/genome/Mus_musculus/UCSC/mm10.fa",
         up.dist = 3000, down.dist = 3000, method = "HOMER",
         method.path = "~/anaconda3/bin/findMotifsGenome.pl",
         method.paras = "-len 8,10,12 -size -100,50 -S 25", show.html = FALSE,
         out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838/MD4RNA_HOMER")
# MEME-ChIP
GSE149838.upsig.memechip =
  MD4RNA(genes = GSE149838.upsig.df$ENTREZID, org.anno.list = mmu.anno.list,
         genome = "/data/BioII/toC/songyabing/genome/Mus_musculus/UCSC/mm10.fa",
         method = "MEMEChIP", show.html = FALSE, up.dist = 3000, down.dist = 3000, # used to extract promoters
         method.path = "~/data/software/meme-5.5.2/bin/meme-chip",
         method.paras = "-minw 4 -meme-nmotifs 25 -meme-p 4",
         motif.db = "/home/songyabing/Gaolab/07_dev/holoReg/build_vignettes/motif_databases/MOUSE/HOCOMOCOv11_full_MOUSE_mono_meme_format.meme -db /home/songyabing/Gaolab/07_dev/holoReg/build_vignettes/motif_databases/MOUSE/uniprobe_mouse.meme", # two databases
         bedtools.path = "~/anaconda3/bin/bedtools", perl.lib.path = "/home/songyabing/perl5/lib/perl5",
         out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838/MD4RNA_MEMEChIP")
# save(GSE149838.upsig.homer, GSE149838.upsig.memechip, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149838.motif.discovery.RData")

# * ATAC-seq only -------------
# ** differential analysis --------------
GSE149836.meta <- ExtractGEOMeta(acce = "GSE149836", timeout = 3600)
# process the metadata
GSE149836.meta.used = GSE149836.meta[,c("geo_accession", "description")]
GSE149836.meta.used$sample = gsub(pattern = "(.*?),.*", replacement = "\\1", x = GSE149836.meta.used$description)
# important !!! the rownames should match the colnames of count matrix (dds)
rownames(GSE149836.meta.used) = gsub(pattern = ".*, (.*)", replacement = "\\1", x = GSE149836.meta.used$description)
GSE149836.meta.used$condition = c(rep("KO", 4), rep("WT", 2))
# load the count matrix to DESeqDataSet
GSE149836.dds <- ParseGEOPeak(
  acce = "GSE149836", timeout = 3600,
  data.type = "count", # specific the data type
  load2dds = TRUE, # load the count matrix to DESeqDataSet
  supp.idx = 2, # specify the index of used supplementary file
  meta.data = GSE149836.meta.used, # provide the above metadata
  group.key = "condition" # the group key
)
# GSE149836.mat = DESeq2::counts(GSE149836.dds, normalized = FALSE)
# write.table(x = GSE149836.mat, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836_rawCount_noAnno.txt",
#             row.names = T, col.names = T, quote = F, sep = "\t")
# annotate the peak count matrix
GSE149836.dds.final =
  PreparePeakMatrix(pm.obj = GSE149836.dds, org.anno.list = mmu.anno.list,
                    up.dist = 2000, down.dist = 2000 # promoter region: TSS upstream/downstream 2000bp
  )
saveRDS(GSE149836.dds.final, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836.dds.rds")
GSE149836.dds.final = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836.dds.rds")
# GSE149836.raw.mat = DESeq2::counts(GSE149836.dds.final, normalized = FALSE)
# write.table(x = as.data.frame(GSE149836.dds.final@colData), file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836_meta.txt",
#             row.names = T, col.names = T, quote = F, sep = "\t")
# write.table(x = GSE149836.raw.mat, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836_rawCount.txt",
#             row.names = T, col.names = T, quote = F, sep = "\t")
# set the timeout
options(timeout = 3600)
GSE149836.res <- ConductDESeq2(
  daobj = GSE149836.dds.final, org.anno.list = mmu.anno.list, gene.type = "ENTREZID", # gene ID type in rownames(dds.atac): peak region, **gene**, annotated region.
  data.type = "ATAC", peak.anno.key = "All", outlier.detection = FALSE, min.count = 10,
  group.key = "condition", ref.group = "WT",
  out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836/DA",
  signif = "padj", signif.threshold = 0.05, l2fc.threshold = 0.25
)
# saveRDS(GSE149836.res, file="/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836.res.rds")
GSE149836.res = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836.res.rds")
# openxlsx::write.xlsx(x = GSE149836.res$DA$AllResults, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836_da_all.xlsx", row.names = T)
# write.table(x = GSE149836.res$DA$da.list$UpSigResults$Peak,
#             file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836_UpPeak.txt",
#             row.names = F, col.names = F, quote = F, sep = "\t")
# PCA
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/plots/3.cell_atac_qc_pca.pdf",
       plot = GSE149836.res$QC$PCA, width = 3, height = 3)
# stat the differential peaks
diff.peak.pie.list = DiffPeakPie(GSE149836.res$DA$da.list)
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/plots/3.cell_atac_da_up_pie.pdf",
       plot = diff.peak.pie.list$up.pie, width = 4, height = 4)
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/plots/3.cell_atac_da_down_pie.pdf",
       plot = diff.peak.pie.list$down.pie, width = 4, height = 4)

# ** chromVAR ------------
motif = PrepareMotif(source = "chromVARmotifs", set.name = "homer_pwms")
GSE149836.chromvar.res =
  RunchromVAR(daobj = GSE149836.dds.final, org.anno.list = mmu.anno.list, motif = motif,
              group.key = "condition", ref.group = "WT")
# saveRDS(GSE149836.chromvar.res, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836.chromvar.rds")
GSE149836.chromvar.res = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836.chromvar.rds")
chromvar.plot = RegulatorPlot(infer.res = GSE149836.chromvar.res, method = "chromVAR", reg = "Up",
                              label.tf = c("ETS:RUNX(ETS,Runt)", "ETS1(ETS)", "RUNX1(Runt)"), point.alpha = 1)
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/plots/4.cell.atac.chromvar.pdf",
       plot = chromvar.plot, width = 4, height = 4)

# ** motif enrichment analysis -----------------
GSE149836.upsig.homer =
  MotifDiscovery(genome = "/data/BioII/toC/songyabing/genome/Mus_musculus/UCSC/mm10.fa",
                 diff.list = GSE149836.res$DA$da.list, motif.key = "Up_regulated",
                 method = "HOMER", method.path = "~/anaconda3/bin/findMotifsGenome.pl",
                 method.paras = "-len 8,10,12 -size -100,50 -S 25", show.html = FALSE,
                 out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836/MD_HOMER")
GSE149836.upsig.memechip =
  MotifDiscovery(genome = "/data/BioII/toC/songyabing/genome/Mus_musculus/UCSC/mm10.fa",
                 diff.list = GSE149836.res$DA$da.list, motif.key = "Up_regulated",
                 method = "MEMEChIP", show.html = FALSE,
                 method.path = "~/data/software/meme-5.5.2/bin/meme-chip",
                 method.paras = "-minw 4 -meme-nmotifs 25 -meme-p 4",
                 motif.db = "/home/songyabing/Gaolab/07_dev/holoReg/build_vignettes/motif_databases/MOUSE/HOCOMOCOv11_full_MOUSE_mono_meme_format.meme -db /home/songyabing/Gaolab/07_dev/holoReg/build_vignettes/motif_databases/MOUSE/uniprobe_mouse.meme", # two databases
                 bedtools.path = "~/anaconda3/bin/bedtools", perl.lib.path = "/home/songyabing/perl5/lib/perl5",
                 out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836/MD_MEMEChIP")
# save(GSE149836.upsig.homer, GSE149836.upsig.memechip, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836.motif.discovery.RData")

# ** TFs-CREs network ------------
ets.runx.motifs = PrepareMotif(source = "chromVARmotifs", set.name = "homer_pwms")[c(80, 76, 77, 247, 248)]
ets.runx.peaks =
  MapPeak2Motif(motif.list = ets.runx.motifs,
                org.anno.list = mmu.anno.list,
                peak.vec = GSE149836.res$DA$da.list$UpSigResults$Peak,
                pvalue = 5e-06)
# saveRDS(ets.runx.peaks, file="/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836.upsig.motifMatch.rds")
# visualize
ets.runx.peaks = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/GSE149836.upsig.motifMatch.rds")
# modify the motif name
ets.runx.peaks$motif = gsub(pattern = "/.*", replacement = "", x = ets.runx.peaks$motif)
ets.runx.peaks = ets.runx.peaks %>% dplyr::filter(motif != "Ets1-distal(ETS)")
library(igraph)
ets.runx.plot =
  GRNPlot(grn.res = ets.runx.peaks, method = "MapMotif",
          edge.alpha = 0.6, node.size.vec = c(3,2),
          show.labels = c(unique(ets.runx.peaks$motif), "chr17:47376841-47377112|64657|P"))
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/plots/4.cell.atac.network.pdf",
       plot = ets.runx.plot, width = 5, height = 4)

# * RNA-seq and ATAC-seq ---------------
# integrate
cell.inte.res =
  RNAbPeak(rna.list = GSE149838.res$DA$da.list,
           peak.res = GSE149836.res$DA$da.list,
           peak.mode = "diff",
           peak.anno.key = "All",
           rna.merge.key = NULL,
           peak.merge.key = "SYMBOL"
  )
# saveRDS(cell.inte.res, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/cell.inte.res.rds")
cell.inte.res = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/cell.inte.res.rds")
cell.inte.venn = InteVenn(inte.res = cell.inte.res, inte.type = "RNAbPeak", peak.type = "ATAC", peak.mode = "diff", show_percentage = FALSE)
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/plots/5.cell.inte.venn.pdf",
       plot = cell.inte.venn, width = 5, height = 4)
# label.df <- data.frame(Gene = c("Ccl3", "Ccl5", "Cd28", "Cx3cr1", "Prdm1", "Tcf7", "Slamf6", "Id3", "Cxcr5"))
# label.df <- data.frame(Gene = c("Ccl3", "Ccl5", "Cd28", "Cx3cr1", "Prdm1", "Tcf7", "Slamf6", "Id3", "Cxcr5"))

cell.inte.quad = InteDiffQuad(
  inte.res = cell.inte.res, inte.type = "RNAbPeak", l2fc.threshold.x = 0.5,
  l2fc.threshold.y = 0.25, show.corr = TRUE, point.alpha = 1
  # point.size.vec = c(6, 8), label.df = label.df
)
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/plots/5.cell.inte.quad.pdf",
       plot = cell.inte.quad, width = 4, height = 4.6)
# functional enrichment
up.up.fe.results <-
  InteFE(inte.res = cell.inte.res, fe.key = "Up_Up", org.anno.list = mmu.anno.list,
         gene.key = NULL, gene.type = "SYMBOL")
# saveRDS(up.up.fe.results, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/cell.inte.up.up.res.rds")
# motif enrichment
cell.inte.up.up.homer =
  MotifDiscovery(genome = "/data/BioII/toC/songyabing/genome/Mus_musculus/UCSC/mm10.fa",
                 inte.res = cell.inte.res, # the integration result
                 motif.key = "Up_Up", # the category in Type column to perform motif enrichment
                 peak.mode = "diff", # the source of peak.res when performing integration, consensus means the peak.res is peak annotation results (not differential analysis results)
                 method = "HOMER", method.path = "~/anaconda3/bin/findMotifsGenome.pl",
                 method.paras = "-len 8,10,12 -size -100,50 -S 25", show.html = FALSE,
                 out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/Inte/MD_HOMER")
cell.inte.up.up.memechip =
  MotifDiscovery(genome = "/data/BioII/toC/songyabing/genome/Mus_musculus/UCSC/mm10.fa",
                 inte.res = cell.inte.res, # the integration result
                 motif.key = "Up_Up", # the category in Type column to perform motif enrichment
                 peak.mode = "diff", # the source of peak.res when performing integration, consensus means the peak.res is peak annotation results (not differential analysis results)
                 method = "MEMEChIP", show.html = FALSE,
                 method.path = "~/data/software/meme-5.5.2/bin/meme-chip",
                 method.paras = "-minw 4 -meme-nmotifs 25 -meme-p 4",
                 motif.db = "/home/songyabing/Gaolab/07_dev/holoReg/build_vignettes/motif_databases/MOUSE/HOCOMOCOv11_full_MOUSE_mono_meme_format.meme -db /home/songyabing/Gaolab/07_dev/holoReg/build_vignettes/motif_databases/MOUSE/uniprobe_mouse.meme", # two databases
                 bedtools.path = "~/anaconda3/bin/bedtools", perl.lib.path = "/home/songyabing/perl5/lib/perl5",
                 out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/Inte/MD_MEMEChIP")
# save(cell.inte.up.up.homer, cell.inte.up.up.memechip, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/cell.inte.up.up.motif.discovery.RData")
load("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure3_Cell/cell.inte.up.up.motif.discovery.RData")

# Figure4 -- GRN based on multi-omics --------------------
# * RNA-seq, histone ChIP-seq ------------------
# paper: https://doi.org/10.1016/j.celrep.2016.04.063

# ** prepare input ---------------
count.file = system.file("extdata", "enhancer_RNA_count.txt", package = "holoReg")
meta.file = system.file("extdata", "enhancer_RNA_meta.txt", package = "holoReg")
cr.rna.dds <- Load2DDS(
  meta.file = meta.file, group.key = "condition", count.file = count.file
)
# prepare annotation list
mmu.anno.list <- PrepareOrgAnno(org.db = "org.Mm.eg.db", txdb = "TxDb.Mmusculus.UCSC.mm10.knownGene", bsgenome = "BSgenome.Mmusculus.UCSC.mm10", organism.code = "mmu")
options(timeout = 3600)
cr.rna.res <- ConductDESeq2(
  daobj = cr.rna.dds, org.anno.list = mmu.anno.list, gene.type = "ENSEMBL", # the gene ID type of count matrix in count.file
  group.key = "condition", ref.group = "SHAM", min.count = 10, outlier.detection = FALSE,
  out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/CR/RNA",
  signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0
)
saveRDS(cr.rna.res, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/cr.rna.res.rds")
# cr.rna.res = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/cr.rna.res.rds")

# ChIP-seq
# create peak count matrix from bam files
cr.chip.samples = c("SNL27", "SNL45", "SHAM24", "SHAM35")
cr.path = "/Gaolab2/songyabing/Dev/holoReg/workstation/results_mm10/ChIP-seq"
# ChIP bam files
cr.bam.files = file.path(cr.path, paste0(cr.chip.samples, "_ChIP"), "mapping", paste0(cr.chip.samples, "_ChIP_sorted.bam"))
# control (input) bam files
cr.bam.control.files = file.path(cr.path, paste0(cr.chip.samples, "_input"), "mapping", paste0(cr.chip.samples, "_input_sorted.bam"))
# narrow peak files
cr.narrow.peak.files = file.path(cr.path, "peaks", cr.chip.samples, paste0(cr.chip.samples, "_peaks.narrowPeak"))
# generate metadata
cr.chip.peak.meta =
  data.frame(SampleID = cr.chip.samples,
             Condition = c("SNL", "SNL", "SHAM", "SHAM"),
             bamReads = cr.bam.files,
             ControlID = paste0(cr.chip.samples, "_input"),
             bamControl = cr.bam.control.files,
             Peaks = cr.narrow.peak.files,
             PeakCaller = "narrow")
# save metadata
cr.chip.peak.meta.file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/cr.ChIP_peak_meta.txt"
write.table(x = cr.chip.peak.meta,
            file = cr.chip.peak.meta.file,
            sep = "\t", quote=FALSE)
cr.chip.dds =
  CreatePeakMatrix(meta.file = cr.chip.peak.meta.file,
                   summits = 0, # the summits will be calculated but the peaksets will be unaffected
                   group.key = "Condition" # column in meta.file contains sample group information
  )
# annotate the peak count matrix
cr.chip.dds.final = PreparePeakMatrix(pm.obj = cr.chip.dds, org.anno.list = mmu.anno.list,
                                            up.dist = 250000, down.dist = 250000, peak.seqstyle = "Ensembl")
saveRDS(cr.chip.dds.final, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/cr.chip.dds.final.rds")
# cr.chip.dds.final = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/cr.chip.dds.final.rds")
options(timeout = 3600)
cr.chip.res <- ConductDESeq2(
  daobj = cr.chip.dds.final, org.anno.list = mmu.anno.list, gene.type = "ENTREZID", # the gene ID type of count matrix in count.file
  group.key = "Condition", ref.group = "SHAM", min.count = 0, outlier.detection = FALSE,
  data.type = "ATAC", peak.anno.key = "All",
  out.folder = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/CR/ChIP",
  signif = "pvalue", signif.threshold = 0.05, l2fc.threshold = 0.5
)
saveRDS(cr.chip.res, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/cr.chip.res.rds")
# cr.chip.res = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/cr.chip.res.rds")

# ** integrate -------------
cr.inte.res <- RNAbPeak(
  rna.list = cr.rna.res$DA$da.list, peak.res = cr.chip.res$DA$da.list,
  peak.mode = "diff", enhancer = TRUE,
  rna.merge.key = "ENTREZID",
  org.anno.list = mmu.anno.list, dis.threshold = 250000, n.cores = 4, peak.seqstyle = "Ensembl"
)
cr.inte.res = IDConversion(df = cr.inte.res, gene.type = "ENTREZID", gene.key = "Near_Gene", org.anno.list = mmu.anno.list, sort.key = NULL)
saveRDS(cr.inte.res, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/cr.inte.res.rds")
# cr.inte.res = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/cr.inte.res.rds")

cr.inte.res %>% dplyr::filter(Type == "Up_Up") %>%
  dplyr::filter(SYMBOL %in% c("Ripor2", "C4b", "Ccl12", "Fcgr2b", "Ly86", "Ccl5", "Ccr5"))
# ** visualize ----------------
# enhancer-gene pair distance
# get enhancer-gene pairs within 1MB
cr.eg.pair =
  ProcessEnhancer(peak.list = cr.chip.res$DA$da.list, org.anno.list = mmu.anno.list,
                  dis.threshold = 1000000, n.cores = 4, peak.seqstyle = "Ensembl")
# saveRDS(cr.eg.pair, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/cr.eg.pair.rds")
cr.eg.pair = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/cr.eg.pair.rds")
# process the data
cr.eg.pair.long = cr.eg.pair %>%
  tibble::rownames_to_column(var = "Peak") %>%
  dplyr::filter(Near_Gene != "") %>%
  tidyr::separate_rows(Near_Gene, sep = ",,") %>%
  tidyr::separate(Near_Gene, c("Gene", "Dist"))
cr.eg.pair.long$Dist = as.numeric(cr.eg.pair.long$Dist)
cr.eg.pair.long$Type =
  cut(cr.eg.pair.long$Dist,
      breaks = c(0, 10000, 20000, 50000, 100000, 250000, 500000, 1000000), include.lowest = T)
# visualize
cr.eg.pair.plot =
  ggpie::ggpie(data = cr.eg.pair.long, group_key = "Type", count_type = "full",
               label_info = "ratio", label_type = "horizon", label_split = NULL,
               label_size = 4, label_pos = "in", label_threshold = 10)
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/plots/1.cr.enhancer_gene_pair_pie.pdf",
       plot = cr.eg.pair.plot, width = 4.5, height = 4)
# integration
cr.inte.venn = InteVenn(inte.res = cr.inte.res, inte.type = "RNAbPeak",
                        peak.type = "ChIP", peak.mode = "diff",
                        gene.key = "SYMBOL", show_percentage = FALSE)
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/plots/2.cr.inte.venn.pdf",
       plot = cr.inte.venn, width = 5, height = 4)
# network
library(igraph)
cr.inte.network = InteNet(
  inte.res = cr.inte.res, vis.key = "Up_Up", gene.key = "SYMBOL",
  subset.gene = c("Ripor2", "C4b", "Ccl12", "Fcgr2b", "Ly86", "Ccl5", "Ccr5"),
  subset.peak = c("7:141122254-141122774|27388|P"),
  show.labels = TRUE
)
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/plots/3.cr.inte.network.pdf",
       plot = cr.inte.network, width = 5, height = 4)
# track
library(ggcoverage)
# ChIP-seq
chip.sample.meta =
  data.frame(SampleName = c("SHAM_input_merged", "SNL_input_merged", "SNL_ChIP_merged", "SHAM_ChIP_merged"),
             Type = c("SHAM_input", "SNL_input", "SNL_ChIP", "SHAM_ChIP"), Group = c("SHAM", "SNL", "SNL", "SHAM"))
chip.track.files = file.path("/Gaolab2/songyabing/Dev/holoReg/workstation/results_mm10/bigwig/all", paste(chip.sample.meta$SampleName, ".bw", sep = ""))
chip.track.df <- LoadTrackFile(
  track.file = chip.track.files, format = "bw",
  region = "17:34728380-34743882", extend = 5000,
  meta.info = chip.sample.meta
)
cr.gtf.file <- "/data/BioII/toC/songyabing/genome/Mus_musculus/Mus_musculus.gtf"
cr.gtf.gr <- rtracklayer::import.gff(con = cr.gtf.file, format = "gtf")
cr.mark.region <- data.frame( start = c(34746004), end = c(34746984), label = c("17:34746004-34746984|12268|P"))
cr.c4b.chip.trackplot = ggcoverage(
  data = chip.track.df, plot.type = "facet",
  range.position = "out", facet.y.scale = "fixed", mark.region = cr.mark.region) +
  geom_gene(gtf.gr = cr.gtf.gr)
# RNA-seq
rna.sample.meta =
  data.frame(SampleName = c("SNL_merged", "SHAM_merged"), Type = c("RNA_SNL", "RNA_SHAM"), Group = c("RNA", "RNA"))
rna.track.files = file.path("/Gaolab2/songyabing/Dev/holoReg/workstation/results_mm10/bigwig/all", paste(rna.sample.meta$SampleName, ".bw", sep = ""))
rna.track.df <- LoadTrackFile(
  track.file = rna.track.files, format = "bw",
  region = "17:34728380-34743882", extend = 5000, meta.info = rna.sample.meta
)
cr.c4b.rna.trackplot = ggcoverage(
  data = rna.track.df, plot.type = "facet",
  facet.y.scale = "fixed", range.position = "out"
)
cr.c4b.trackplot =
  patchwork::wrap_plots(cr.c4b.chip.trackplot[[1]],
                        cr.c4b.rna.trackplot + theme(plot.margin = margin(t = 0.1, b = 0.1)),
                        cr.c4b.chip.trackplot[[2]],
                        ncol = 1, heights = c(1, 0.5, 0.2))
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/plots/4.cr.c4b.track.pdf",
       plot = cr.c4b.trackplot, width = 5, height = 4)

# ** 保存结果 ----------------
# save.image("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/Figure4_CR.RData")
load("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/Figure4_CR.RData")

# * RNA-seq and ATAC-seq --------------
# paper: https://onlinelibrary.wiley.com/doi/full/10.1111/tpj.70141

# ** prepare input ----------------
# RNA-seq
setwd("/Gaolab2/songyabing/Dev/holoReg/workstation/Rice/results/RNA-seq")
rna.samples = c("rna_7gl_rp3", "rna_7gl_rp1", "rna_6gl_rp2",
                "rna_5gl_rp3", "rna_5gl_rp1", "rna_4gl_rp2",
                "rna_3gl_rp3", "rna_3gl_rp1", "rna_2gl_rp2",
                "rna_1gl_rp3", "rna_1gl_rp1", "rna_7gl_rp2",
                "rna_6gl_rp3", "rna_6gl_rp1", "rna_5gl_rp2",
                "rna_4gl_rp3", "rna_4gl_rp1", "rna_3gl_rp2",
                "rna_2gl_rp3", "rna_2gl_rp1", "rna_1gl_rp2")
rna.cnt.files = paste(".", rna.samples, "counts", paste0(rna.samples, ".counts"), sep = "/")
rna.cnt.condition = gsub(pattern = "_rp[1-3]", replacement = "", x = rna.samples)
rna.cnt.st <- data.frame(sampleName = rna.samples,
                         fileName = rna.cnt.files,
                         condition = rna.cnt.condition) %>%
  dplyr::arrange(sampleName)
rna.cnt.st$condition <- factor(rna.cnt.st$condition)
rna.dds <-
  DESeq2::DESeqDataSetFromHTSeqCount(sampleTable = rna.cnt.st,
                                     directory = "./",
                                     design= ~ condition)
rna.cnt = DESeq2::counts(rna.dds)
rna.cnt.sum = data.frame(Gene = rownames(rna.cnt))
# sum the counts from same group
for (grp in unique(rna.cnt.st$condition)){
  rna.grp.s = rna.cnt.st[rna.cnt.st$condition == grp, "sampleName"]
  rna.grp.s.cnt = rowSums(rna.cnt[, rna.grp.s, drop = FALSE], na.rm = TRUE) %>% as.data.frame()
  colnames(rna.grp.s.cnt) = grp
  rna.grp.s.cnt = rna.grp.s.cnt %>% tibble::rownames_to_column(var = "Gene")
  rna.cnt.sum = merge(rna.cnt.sum, rna.grp.s.cnt, by = "Gene")
}
rna.cnt.sum = rna.cnt.sum %>% tibble::column_to_rownames(var = "Gene")
rna.sum.dds = Loading2DESeq2(mat = rna.cnt.sum, meta = NULL, group.key = NULL)
# saveRDS(rna.sum.dds, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/tpj.rna.sum.dds.rds")
rna.sum.dds = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/tpj.rna.sum.dds.rds")

# ATAC-seq
# prepare metadata
atac.samples = c("atac_7gl_rp2", "atac_6gl_rp2", "atac_5gl_rp2",
                 "atac_4gl_rp2", "atac_3gl_rp2", "atac_2gl_rp2",
                 "atac_1gl_rp2", "atac_7gl_rp1", "atac_6gl_rp1",
                 "atac_5gl_rp1", "atac_4gl_rp1", "atac_3gl_rp1",
                 "atac_2gl_rp1", "atac_1gl_rp1")
# ATAC bam files
atac.bam.files = file.path("/Gaolab2/songyabing/Dev/holoReg/workstation/Rice/results/ATAC-seq",
                           atac.samples, "mapping", paste0(atac.samples, "_rmdup.bam"))
# narrow peak files
atac.peak.files = file.path("/Gaolab2/songyabing/Dev/holoReg/workstation/Rice/results/ATAC-seq",
                            atac.samples, "callpeak", paste0(atac.samples, "_peaks.narrowPeak"))
# generate metadata
atac.peak.meta = data.frame(SampleID = atac.samples,
                            Condition = gsub(pattern = "_rp[1-2]", replacement = "", x = atac.samples),
                            bamReads = atac.bam.files,
                            Peaks = atac.peak.files,
                            PeakCaller = "narrow")
# save metadata
atac.peak.meta.file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/tpj.ATAC_peak_meta.txt"
write.table(x = atac.peak.meta,
            file = atac.peak.meta.file,
            sep = "\t", quote=FALSE)
# load to DESeq2
atac.dds =
  CreatePeakMatrix(meta.file = atac.peak.meta.file,
                   summits = 0, # the summits will be calculated but the peaksets will be unaffected
                   group.key = "Condition" # column in meta.file contains sample group information
  )
atac.cnt = DESeq2::counts(atac.dds)
atac.cnt.sum = data.frame(Gene = rownames(atac.cnt))
# sum the counts from same group
for (grp in unique(atac.peak.meta$Condition)){
  atac.grp.s = atac.peak.meta[atac.peak.meta$Condition == grp, "SampleID"]
  atac.grp.s.cnt = rowSums(atac.cnt[, atac.grp.s, drop = FALSE], na.rm = TRUE) %>% as.data.frame()
  colnames(atac.grp.s.cnt) = grp
  atac.grp.s.cnt = atac.grp.s.cnt %>% tibble::rownames_to_column(var = "Gene")
  atac.cnt.sum = merge(atac.cnt.sum, atac.grp.s.cnt, by = "Gene")
}
atac.cnt.sum = atac.cnt.sum %>% tibble::column_to_rownames(var = "Gene")
rice.list <-
  PrepareOrgAnno(
    organism.code = "ko", # to avoid error
    fa.file = "/Gaolab2/songyabing/Dev/holoReg/workstation/Rice/genome/MH63RS3.fasta",
    gtf.file = "/Gaolab2/songyabing/Dev/holoReg/workstation/Rice/genome/MH63RS3.gff3"
  )
atac.sum.dds =
  PreparePeakMatrix(pm.obj = atac.cnt.sum, org.anno.list = rice.list,
                    up.dist = 3000, down.dist = 3000 # promoter region: TSS upstream/downstream 3000bp
  )
# saveRDS(atac.sum.dds, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/tpj.atac.sum.dds.rds")
atac.sum.dds = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/tpj.atac.sum.dds.rds")
# atac.sum.cnt = DESeq2::counts(atac.sum.dds, normalized = FALSE)
# atac.sum.cnt = atac.sum.cnt %>% as.data.frame() %>% tibble::rownames_to_column(var = "Gene")

# ** correlation -----------
# change the sample names
colnames(rna.sum.dds) = gsub(pattern = "^rna", replacement = "rna_atac", x = colnames(rna.sum.dds))
colnames(atac.sum.dds) = gsub(pattern = "^atac", replacement = "rna_atac", x = colnames(atac.sum.dds))
rna.sum.cnt = DESeq2::counts(rna.sum.dds, normalized = FALSE)
# write.table(x = rna.sum.cnt, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/rna_rawCount.txt",
#             row.names = T, col.names = T, quote = F, sep = "\t")
# atac.sum.cnt = DESeq2::counts(atac.sum.dds, normalized = FALSE)
# write.table(x = atac.sum.cnt, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/atac_rawCount.txt",
#             row.names = T, col.names = T, quote = F, sep = "\t")
# correlation
rna.atac.cor =
  GenePeakCor(rna.list = list(daobj = rna.sum.dds), peak.list = list(daobj = atac.sum.dds),
              org.anno.list = rice.list, cor.method = "pearson", dis.threshold = 250000,
              bg.method = "none", n.cores = 4)
# saveRDS(rna.atac.cor, file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/tpj.rna.atac.cor.rds")
rna.atac.cor = readRDS("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/tpj.rna.atac.cor.rds")
# ** visualize ------------
# heatmap
rna.atac.cor4plot = rna.atac.cor
rna.atac.cor4plot$cor = rna.atac.cor4plot$cor %>%
  dplyr::filter(abs(Correlation) > 0.6) %>% dplyr::filter(Near_Distance < 10000) %>%
  dplyr::arrange(desc(Correlation))
rna.atac.cor.heatmap = CorHeatmap(cor.res = rna.atac.cor4plot, mark.genes = "OsMH_07G0384500")
pdf(file = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/plots/5.tpj.cor.heatmap.pdf", width = 14, height = 8)
rna.atac.cor.heatmap
dev.off()
# network
library(igraph)
BZR1.cres.plot = InteNet(
  inte.res = rna.atac.cor$cor, vis.key = "Negative",
  subset.gene = "OsMH_07G0384500", show.labels = TRUE
)
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/plots/6.tpj.cor.network.pdf",
       plot = BZR1.cres.plot, width = 5, height = 4)
# correlation
BZR1.cor.plot = CorScatter(cor.res = rna.atac.cor,
                           gene = "OsMH_07G0384500",
                           peak = "Chr07:24743939-24744812|OsMH_07G0384500|P")
ggsave(filename = "/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/plots/7.tpj.bzr1.cor.pdf",
       plot = BZR1.cor.plot, width = 4, height = 4)

rna.atac.cor$cor %>%
  dplyr::filter(Near_Gene == "OsMH_07G0384500") %>%
  dplyr::filter(Type == "Negative") %>% View()

# ** 保存结果 ----------------
# save.image("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/Figure4_TPJ.RData")
load("/home/songyabing/Gaolab/07_dev/holoReg/examples/Figure4/Figure4_TPJ.RData")
