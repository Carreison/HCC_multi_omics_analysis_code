# immune states 

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(pheatmap)
library(plyr)
library(tidyr)
library(dplyr)
library(clusterProfiler)
library(GSVA)
library(Biobase)
library(genefilter)
library(org.Hs.eg.db)
library(xCell)
library(estimate)
library(limma)

# load data
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, sample_tb, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, txi_rsem)

# 冷/热肿瘤
# 参考：Gene expression markers of Tumor Infiltrating Leukocytes
# 蛋白数据中免疫相关的marker很少，直接放对应基因的蛋白和磷酸化强度
# 参考：Gene expression markers of Tumor Infiltrating Leukocytes
cell_makers <- read.xlsx("./data/references/40425_2017_215_MOESM1_ESM.xlsx", 
                         sheet = "S4. Selected markers")
all(cell_makers$Gene %in% rownames(fpkm_mt))
cell_makers[!(cell_makers$Gene %in% rownames(fpkm_mt)),]
table(cell_makers$Cell.Type)
# 以dds_fpkm计算冷热肿瘤
cell_score <- data.frame(Samples=colnames(fpkm_mt))
for (i in unique(cell_makers$Cell.Type)) {
  tmp_gene <- cell_makers[cell_makers$Cell.Type == i,"Gene"]
  tmp_gene <- tmp_gene[tmp_gene %in% rownames(fpkm_mt)]
  tmp_fpkm <- as.data.frame(t(fpkm_mt[tmp_gene,]))
  tmp_score <- data.frame(V1=rowMeans(tmp_fpkm), Samples=rownames(tmp_fpkm))
  colnames(tmp_score)[1] <- i
  cell_score <- merge(cell_score, tmp_score, by="Samples")
  rm(tmp_fpkm, tmp_score, tmp_gene)
};rm(i)
cell_score$Tissues <- gsub("Tumor","PT",gsub("P","PVTT", gsub("N","NAT", gsub("T","Tumor", gsub("[0-9]","", cell_score$Samples)))))
cell_score$Tissues <- factor(cell_score$Tissues, levels = c("NAT","PT","PVTT"))
cell_score$Cases <- gsub("[A-Z]","",cell_score$Samples)
# 与CD45的相关性
CD45_correlation <- data.frame()
for(i in unique(cell_makers$Cell.Type)){
  tmp_cor <- cor.test(cell_score[,"CD45"], cell_score[,i], method="pearson")
  CD45_correlation <- rbind(CD45_correlation, data.frame(scores=i, pval=tmp_cor$p.value, cor=tmp_cor$estimate))
  rm(tmp_cor)
};rm(i)
CD45_correlation <- CD45_correlation[CD45_correlation$scores != "CD45",]
cell_score$TILs <- rowMeans(cell_score[,CD45_correlation[CD45_correlation$cor > 0.5,"scores"]])
rownames(cell_score) <- cell_score$Samples
ggplot(cell_score, aes(x=Tissues, y=TILs))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("NAT","PT"), c("NAT","PVTT"), c("PVTT","PT")), method = "wilcox")
#save(cell_score, CD45_correlation, file = "./data/processed/06_immune_states/dds_fpkm_TILs.Rdata")
rm(list = ls());gc()

# 用k-means将肿瘤分成冷肿瘤和热肿瘤
# k-means分类
load(file = "./data/processed/06_immune_states/dds_fpkm_TILs.Rdata")
rm(CD45_correlation)
cell_score_for_kmeans <- subset(cell_score, Tissues != "NAT", select=c(colnames(cell_score)[!(colnames(cell_score) %in% c("Samples","Tissues","Cases"))]))
immune_state_kmeans <- kmeans(scale(cell_score_for_kmeans), iter.max=10000, centers=2, nstart=12)
immune_state <- data.frame(Samples=names(immune_state_kmeans$cluster),states=immune_state_kmeans$cluster)
immune_state$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",immune_state$Samples)))))
immune_state$Tissues <- factor(immune_state$Tissues, levels = c("NAT","PT","PVTT"))
pheatmap(t(cell_score_for_kmeans), scale = "row",
         annotation_col = immune_state[,c(2,3)])
xtabs(~ Tissues + states, data = immune_state)
immune_state$states <- gsub("2","cold",gsub("1","hot",immune_state$states))
immune_state$states <- factor(immune_state$states, levels = c("cold","hot"))
immune_state <- merge(immune_state, cell_score[,c("Samples","TILs")],by="Samples")
rownames(immune_state) <- immune_state$Samples
immune_state <- immune_state[order(immune_state$states, immune_state$TILs),]
immune_state$Samples <- factor(immune_state$Samples, levels = immune_state$Samples)
immune_state$Cases <- gsub("[A-Z]","",immune_state$Samples)
immune_state$Cases <- factor(immune_state$Cases, levels = rev(unique(immune_state$Cases)))
rm(immune_state_kmeans)
# plotting
cell_score_for_kmeans <- cell_score_for_kmeans[as.character(immune_state$Samples),]
pheatmap(t(cell_score_for_kmeans), show_colnames = F, cluster_cols = F, cluster_rows = F, scale = "row",
         annotation_col = immune_state[,c("Tissues","states")], border_color = "white")
ggplot(immune_state, aes(x=Samples,y=Cases))+
  geom_point(aes(col=states))+
  geom_point(data = subset(immune_state, Tissues == "PVTT"), col="gray60")+
  geom_line(aes(group=Cases))
rm(cell_score)
# 免疫类型的转换：PT中21个是cold，其中两个在PVTT中变成hot，PT中有9个是hot，其中4个在PVTT中变成cold。比较这9个PT中变cold和不变cold的表达差异(2个从Tumor的cold变成PVTT的hot)
immune_keep <- intersect(immune_state[immune_state$Tissues == "PT" & immune_state$states == "hot","Cases"],
                         immune_state[immune_state$Tissues == "PVTT" & immune_state$states == "hot","Cases"])
immune_trans <- intersect(immune_state[immune_state$Tissues == "PT" & immune_state$states == "hot","Cases"],
                          immune_state[immune_state$Tissues == "PVTT" & immune_state$states == "cold","Cases"])
immune_keep_trans <- rbind(data.frame(Cases=immune_keep, type="keep"),data.frame(Cases=immune_trans, type="trans"))
rm(immune_keep, immune_trans)
#save(cell_score_for_kmeans, immune_state, immune_keep_trans, file = "./data/processed/06_immune_states/immune_hot_cold.Rdata")
rm(list = ls());gc()

# GEP
# 参考：IFN-γ–related mRNA profile predicts clinical response to PD-1 blockade
# 使用EaSIeR分析肿瘤的治疗响应：Interpretable systems biomarkers predict response to immune-checkpoint inhibitors
# 没有安装，参考其代码，用均值计算
# Predictability of B cell clonal persistence and immunosurveillance in breast cancer中也是求的(TPM)均值
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, sample_tb, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, txi_rsem)
genes_tls <- c("CCL19", "CCL21", "CXCL13", "CCR7", "CXCR5", "SELL", "LAMP3")
genes_cyt <- c("GZMA", "PRF1")
genes_ifng <- c("IFNG", "STAT1", "IDO1", "CXCL10", "CXCL9", "HLA-DRA")
genes_inflamed <- c("TIGIT", "CD27", "CD8A", "PDCD1LG2", "LAG3", "CD274", 
                    "CXCR6", "CMKLR1", "NKG7", "CCL5", "PSMB10", "IDO1", 
                    "CXCL9", "HLA-DQA1", "CD276", "STAT1", "HLA-DRB1", "HLA-E")
all(c(genes_tls,genes_cyt,genes_ifng,genes_inflamed) %in% rownames(fpkm_mt))
# 用两种方法，均值和gsva
tme_mean <- data.frame(Samples=colnames(fpkm_mt),
                        tls=colMeans(fpkm_mt[genes_tls,]),
                        cyt=colMeans(fpkm_mt[genes_cyt,]),
                        ifng=colMeans(fpkm_mt[genes_ifng,]),
                        inflamed=colMeans(fpkm_mt[genes_inflamed,]))
cor.test(tme_mean$cyt, tme_mean$inflamed)
tme_geneset <- list(tls=genes_tls, cyt=genes_cyt, ifng=genes_ifng, inflamed=genes_inflamed)
#tme_ssgsea <- gsva(as.matrix(fpkm_mt), tme_geneset, method="ssgsea", kcdf="Gaussian", abs.ranking=T)
#save(tme_ssgsea, file="./data/processed/06_immune_states/tme_ssgsea.Rdata")
load("./data/processed/06_immune_states/tme_ssgsea.Rdata")
tme_ssgsea <- as.data.frame(t(tme_ssgsea))
tme_ssgsea$Samples <- rownames(tme_ssgsea)
all(tme_mean$Samples == tme_ssgsea$Samples)
cor.test(tme_mean$inflamed, tme_ssgsea$inflamed)
# 相关性0.99以上
tme_ssgsea$Tissues <- gsub("Tumor","PT",gsub("P","PVTT", gsub("N","NAT", gsub("T","Tumor", gsub("[0-9]","", tme_ssgsea$Samples)))))
tme_ssgsea$Tissues <- factor(tme_ssgsea$Tissues, levels = c("NAT","PT","PVTT"))
ggplot(tme_ssgsea, aes(x=Tissues,y=tls))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("NAT","PT"), c("NAT","PVTT"), c("PVTT","PT")), method = "wilcox")
ggplot(tme_ssgsea, aes(x=Tissues,y=cyt))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("NAT","PT"), c("NAT","PVTT"), c("PVTT","PT")), method = "wilcox")
ggplot(tme_ssgsea, aes(x=Tissues,y=ifng))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("NAT","PT"), c("NAT","PVTT"), c("PVTT","PT")), method = "wilcox")
ggplot(tme_ssgsea, aes(x=Tissues,y=inflamed))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("NAT","PT"), c("NAT","PVTT"), c("PVTT","PT")), method = "wilcox")
#save(tme_mean, tme_ssgsea, file = "./data/processed/06_immune_states/GEP_TME_scores.Rdata")
rm(list = ls());gc()

# xCell
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, txi_rsem)
dds_fpkm_xcell <- xCellAnalysis(fpkm_mt)
dds_fpkm_beta <- xCellSignifcanceRandomMatrix(scores=dds_fpkm_xcell,expr=fpkm_mt,spill=NULL,
                                              file.name="./data/processed/15_new_RNA_samples/05_immune_states/xCell/dds_fpkm_xCellSignifcanceRandomMatrix.txt")
dds_fpkm_dist <- xCellSignifcanceBetaDist(scores=dds_fpkm_xcell, beta_params=NULL, rnaseq=T, 
                                          file.name="./data/processed/06_immune_states/xCell/dds_fpkm_xCellSignifcanceBetaDist.txt")
dds_fpkm_xcell_res <- list(xcell=as.data.frame(dds_fpkm_xcell),RandomMatrix=dds_fpkm_beta,BetaDist=as.data.frame(dds_fpkm_dist))
rm(dds_fpkm_xcell,dds_fpkm_beta,dds_fpkm_dist,fpkm_mt)
# 差异分析
dds_fpkm_xcell_TP <- dds_fpkm_xcell_res[["xcell"]]
load("./data/processed/06_immune_states/xCell/xCell_res.Rdata")
source("./05_shared_library/Kruskal_wilcox_test.R")
# tissues
ann_xcell_TP <- data.frame(Samples=colnames(dds_fpkm_xcell_TP), Cases=gsub("[A-Z]","",colnames(dds_fpkm_xcell_TP)))
ann_xcell_TP$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",ann_xcell_TP$Samples)))))
ann_xcell_TP$Tissues <- factor(ann_xcell_TP$Tissues, levels = c("NAT","PT","PVTT"))
rownames(ann_xcell_TP) <- ann_xcell_TP$Samples
ann_xcell_TP <- ann_xcell_TP[colnames(dds_fpkm_xcell_TP),]
xcell_diff_TP_tissues <- kruskal_wilcox_test(dds_fpkm_xcell_TP,ann_xcell_TP,"Tissues",wlst=list(c("PVTT","PT")))
xcell_diff_TP_tissues <- xcell_diff_TP_tissues$wilcox
rownames(xcell_diff_TP_tissues) <- xcell_diff_TP_tissues$term
rm(ann_xcell_TP,kruskal_wilcox_test)
# 免疫相关细胞和基质相关细胞
cells_families <- read.table(fill=T, header=T, sep="\t", "./data/references/cells_families.txt")
table(cells_families$Type)
xcell_lymp <- cells_families[cells_families$Type == "Lymphoid","Cells"]
xcell_myel <- cells_families[cells_families$Type == "Myeloid","Cells"]
xcell_stroma <- c("Fibroblasts","Endothelial cells","ly Endothelial cells","mv Endothelial cells")
xcell_family <- rbind(data.frame(family="Lymphoid", xcell=xcell_lymp),
                      data.frame(family="Myeloid", xcell=xcell_myel),
                      data.frame(family="Stroma", xcell=xcell_stroma))
rm(xcell_lymp,xcell_myel,xcell_stroma,cells_families)
dds_fpkm_xcell_ls <- list(res=dds_fpkm_xcell_res, 
                          xcell=dds_fpkm_xcell_TP, 
                          diff=xcell_diff_TP_tissues,
                          family=xcell_family)
rm(xcell_family, xcell_diff_TP_tissues, dds_fpkm_xcell_TP, dds_fpkm_xcell_res)
#save(dds_fpkm_xcell_ls, file = "./data/processed/06_immune_states/xCell/dds_fpkm_xcell_ls.Rdata")
rm(list = ls());gc()

# estimate
estimate_dir <- "data/processed/06_immune_states/estimate/"
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, txi_rsem)
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/phosphoprotein.Rdata")
omics_Exp <- list(RNA=fpkm_mt,protein=LQ_human_qnt,phosphoprotein=phosphoprotein)
rm(fpkm_mt,LQ_human_qnt,phosphoprotein)
omics_expr_estimate <- list()
for (i in names(omics_Exp)) {
  input.f <- paste0(estimate_dir,i,"_estimate_input.txt")
  output.f <- paste0(estimate_dir,i,"_estimate_gene.gct")
  output.ds <- paste0(estimate_dir,i,"_estimate_score.gct")
  write.table(omics_Exp[[i]], file=input.f, sep="\t",quote=F)
  filterCommonGenes(input.f=input.f, output.f=output.f, id="GeneSymbol")
  estimateScore(input.ds=output.f, output.ds=output.ds, platform="illumina") 
  scores <- read.table(output.ds, skip=2, header=T)
  rownames(scores) <- scores[,1]
  scores <- t(scores[,3:ncol(scores)])
  scores <- data.frame(scores)
  rownames(scores) <- gsub("^X","",rownames(scores))
  omics_expr_estimate[[i]] <- scores
  rm(input.f,output.f,output.ds,scores)
};rm(i)
rm(estimate_dir,omics_Exp)
# RNA,protein,phosphoprotein分别有9855,5019,2168个基因匹配
#save(omics_expr_estimate, file = "./data/processed/06_immune_states/estimate/omics_expr_estimate.Rdata")
rm(list = ls());gc()

# immPort库中免疫相关的差异转录本，蛋白质和磷酸化位点
BCR_genes <- read.table("./data/references/BCR_Signaling_Pathway.txt",sep = "\t",header = T)
TCR_genes <- read.table("./data/references/TCR_Signaling_Pathway.txt",sep = "\t",header = T)
APP_genes <- read.table("./data/references/Antigen_Processing_and_Presentation.txt",sep = "\t",header = T)
# ICP:Expression profile of immune checkpoint genes and their roles in predicting immunotherapy response
ICP_genes <- read.xlsx("./data/references/table_s1_bbaa176.xlsx")
colnames(ICP_genes) <- ICP_genes[1,]
ICP_genes <- ICP_genes[-1,]
IATB_genes <- merge(data.frame(gene=unique(ICP_genes$Symbol),ICP="ICP"),data.frame(gene=unique(APP_genes$Symbol),APP="APP"),by="gene",all=T)
IATB_genes <- merge(IATB_genes,data.frame(gene=unique(TCR_genes$Symbol),TCR="TCR"),by="gene",all=T)
IATB_genes <- merge(IATB_genes,data.frame(gene=unique(BCR_genes$Symbol),BCR="BCR"),by="gene",all=T)
IATB_genes_ls <- list(TCR=TCR_genes$Symbol,BCR=BCR_genes$Symbol,APP=APP_genes$Symbol,ICP=ICP_genes$Symbol)
rm(TCR_genes,BCR_genes,APP_genes,ICP_genes)
# 这些免疫相关基因的表达和差异
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, txi_rsem)
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/phosphoprotein.Rdata")
omics_expr <- list(RNA=fpkm_mt,
                   protein=LQ_human_qnt,
                   phosphoprotein=phosphoprotein)
rm(fpkm_mt,LQ_human_qnt,phosphoprotein)
nrow(subset(IATB_genes, gene %in% rownames(omics_expr$phosphoprotein) & !is.na(APP)))
# RNA/protein/phosphoprotein中TCR/BCR/ICP/APP基因的数量：93/65/67/128, 46/97/27/86, 28/22/9/26
# gsva
IATB_genes_gsva <- list()
for (i in names(omics_expr)) {
  tmp_dt <- omics_expr[[i]]
  tmp_gsva <- gsva(as.matrix(tmp_dt), IATB_genes_ls, method="ssgsea", kcdf="Gaussian", abs.ranking=T)
  tmp_gsva <- as.data.frame(t(tmp_gsva))
  tmp_gsva$Samples <- rownames(tmp_gsva)
  tmp_gsva$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",tmp_gsva$Samples)))))
  tmp_gsva$Tissues <- factor(tmp_gsva$Tissues, levels = c("NAT","PT","PVTT"))
  tmp_gsva$Cases <- gsub("[A-Z]","",tmp_gsva$Tissues)
  tmp_gsva <- tmp_gsva[,c("Samples","Cases","Tissues","TCR","BCR","APP","ICP")]
  IATB_genes_gsva[[i]] <- tmp_gsva
  rm(tmp_gsva, tmp_dt)
};rm(i)
#save(IATB_genes, IATB_genes_gsva, file = "./data/processed/06_immune_states/IATB_genes_gsva.Rdata")
rm(list = ls());gc()



