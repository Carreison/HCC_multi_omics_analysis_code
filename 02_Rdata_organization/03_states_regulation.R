# tumor states regulation

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(DESeq2)
library(maftools)
library(clusterProfiler)
library(org.Hs.eg.db)
library(genefilter)
library(GSVA)
library(Biobase)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(pheatmap)
library(plyr)
library(tidyr)
library(dplyr)
library(optparse)
library(getopt)
library(MatrixGenerics)

# 转录，翻译，蛋白降解相关通路
CP_KEGG <- read.gmt("./data/references/c2.cp.kegg.v7.5.1.entrez.gmt")
unique(CP_KEGG$term) # KEGG_RNA_POLYMERASE,KEGG_RNA_DEGRADATION,KEGG_RIBOSOME,KEGG_PROTEASOME,KEGG_LYSOSOME 
GO_BP <- read.gmt("./data/references/c5.go.bp.v7.5.1.entrez.gmt")
unique(GO_BP[grep("PHOSPHORYLAT",GO_BP$term),"term"]) # GOBP_PHOSPHORYLATION,GOBP_DEPHOSPHORYLATION 
unique(GO_BP[grep("TRANSLATION",GO_BP$term),"term"]) # GOBP_TRANSLATIONAL_INITIATION,GOBP_TRANSLATIONAL_ELONGATION,GOBP_TRANSLATIONAL_TERMINATION
CP_KEGG_Exp <- CP_KEGG[CP_KEGG$term %in% c("KEGG_RNA_POLYMERASE","KEGG_RNA_DEGRADATION",
                                           "KEGG_RIBOSOME","KEGG_PROTEASOME","KEGG_LYSOSOME",
                                           "KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS","KEGG_CELL_CYCLE"),]
GO_BP_Exp <- GO_BP[GO_BP$term %in% c("GOBP_PHOSPHORYLATION","GOBP_DEPHOSPHORYLATION",
                                     "GOBP_TRANSLATIONAL_INITIATION","GOBP_TRANSLATIONAL_ELONGATION",
                                     "GOBP_TRANSLATIONAL_TERMINATION"),]
KEGG_GO_Exp <- rbind(CP_KEGG_Exp, GO_BP_Exp)
KEGG_GO_Exp$term <- factor(KEGG_GO_Exp$term)
table(KEGG_GO_Exp$term)
rm(CP_KEGG, GO_BP, CP_KEGG_Exp, GO_BP_Exp)
# ssgsea
KEGG_GO_Exp_ss <- list()
for (i in unique(KEGG_GO_Exp$term)) {
  KEGG_GO_Exp_ss[[i]] <- KEGG_GO_Exp[KEGG_GO_Exp$term == i, "gene"]
};rm(i)
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
LQ_ss_dt <- LQ_human_qnt
LQ_ss_dt$SYMBOL <- rownames(LQ_ss_dt)
IDchange <- bitr(geneID = rownames(LQ_ss_dt), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
LQ_ss_dt <- merge(IDchange, LQ_ss_dt, by="SYMBOL")
LQ_ss_dt <- LQ_ss_dt[order(rowMeans(LQ_ss_dt[,!(colnames(LQ_ss_dt) %in% c("SYMBOL","ENTREZID"))])),]
LQ_ss_dt <- LQ_ss_dt[!duplicated(LQ_ss_dt$ENTREZID),]
rownames(LQ_ss_dt) <- LQ_ss_dt$ENTREZID
LQ_ss_dt <- LQ_ss_dt[,!(colnames(LQ_ss_dt) %in% c("SYMBOL","ENTREZID"))]
LQ_gp1 <- gsvaParam(as.matrix(LQ_ss_dt), KEGG_GO_Exp_ss, minSize = 5)
LQ_Exp_gsva <- gsva(LQ_gp1)
LQ_Exp_gsva <- as.data.frame(LQ_Exp_gsva)
LQ_Exp_gsva <- as.data.frame(t(LQ_Exp_gsva))
LQ_Exp_gsva$Samples <- rownames(LQ_Exp_gsva)
LQ_Exp_gsva$Tissues <- gsub("Tumor","PT",gsub("P","PVTT", gsub("N","NAT", gsub("T","Tumor", gsub("[0-9]","",LQ_Exp_gsva$Samples)))))
LQ_Exp_gsva$Tissues <- factor(LQ_Exp_gsva$Tissues, levels = c("NAT","PT","PVTT"))
LQ_Exp_gsva$Cases <- gsub("[A-Z]","",LQ_Exp_gsva$Samples)
cor.test(LQ_Exp_gsva$KEGG_RIBOSOME,LQ_Exp_gsva$KEGG_PROTEASOME)
cor.test(LQ_Exp_gsva$KEGG_RNA_DEGRADATION,LQ_Exp_gsva$KEGG_RNA_POLYMERASE)
cor.test(LQ_Exp_gsva$GOBP_PHOSPHORYLATION,LQ_Exp_gsva$GOBP_DEPHOSPHORYLATION)
rm(KEGG_GO_Exp_ss, KEGG_GO_Exp, LQ_ss_dt, IDchange, LQ_gp1)
source("./05_shared_library/iCorrelationNekwork.R")
LQ_TP_gsva_cor <- iCorrelation(subset(LQ_Exp_gsva, Tissues != "NAT")[1:12], c1=1:11)
cor.test(subset(LQ_Exp_gsva, Tissues != "NAT")$KEGG_PROTEASOME, 
         subset(LQ_Exp_gsva, Tissues != "NAT")$KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS)
# KEGG_PROTEASOME与KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS显著正相关
cor.test(subset(LQ_Exp_gsva, Tissues != "NAT")$KEGG_RIBOSOME, 
         subset(LQ_Exp_gsva, Tissues != "NAT")$GOBP_TRANSLATIONAL_INITIATION)
# KEGG_RIBOSOME与GOBP_TRANSLATIONAL_INITIATION显著正相关
# 泛素-蛋白酶体系统(UPS)调控多种功能，如细胞周期，免疫等
cor.test(subset(LQ_Exp_gsva, Tissues != "NAT")$KEGG_PROTEASOME, 
         subset(LQ_Exp_gsva, Tissues != "NAT")$KEGG_CELL_CYCLE)
cor.test(subset(LQ_Exp_gsva, Tissues != "NAT")$KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS, 
         subset(LQ_Exp_gsva, Tissues != "NAT")$KEGG_CELL_CYCLE)
cor.test(subset(LQ_Exp_gsva, Tissues != "NAT")$KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS, 
         subset(LQ_Exp_gsva, Tissues != "NAT")$GOBP_TRANSLATIONAL_INITIATION)
# KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS与GOBP_TRANSLATIONAL_INITIATION显著正相关
ggplot(LQ_Exp_gsva, aes(x=Tissues, y=KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("PT","PVTT")))
#save(LQ_Exp_gsva, LQ_TP_gsva_cor, file = "./data/processed/03_states_regulation/LQ_Exp_gsva.Rdata")
rm(list = ls());gc()

##############
# 蛋白酶体与细胞周期和免疫调控的相关性
HALLMARK <- read.gmt("./data/references/h.all.v7.5.1.entrez.gmt")
unique(HALLMARK$term) # HALLMARK_INTERFERON_GAMMA_RESPONSE,HALLMARK_INTERFERON_ALPHA_RESPONSE
CP_KEGG <- read.gmt("./data/references/c2.cp.kegg.v7.5.1.entrez.gmt")
unique(CP_KEGG$term) # KEGG_RNA_POLYMERASE,KEGG_RNA_DEGRADATION,KEGG_RIBOSOME,KEGG_PROTEASOME,KEGG_LYSOSOME,KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION 
GO_BP <- read.gmt("./data/references/c5.go.bp.v7.5.1.entrez.gmt")
unique(GO_BP[grep("PHOSPHORYLAT",GO_BP$term),"term"]) # GOBP_PHOSPHORYLATION,GOBP_DEPHOSPHORYLATION 
unique(GO_BP[grep("TRANSLATION",GO_BP$term),"term"]) # GOBP_TRANSLATIONAL_INITIATION,GOBP_TRANSLATIONAL_ELONGATION,GOBP_TRANSLATIONAL_TERMINATION
HALLMARK_Exp <- HALLMARK[HALLMARK$term %in% c("HALLMARK_INTERFERON_GAMMA_RESPONSE",
                                              "HALLMARK_INTERFERON_ALPHA_RESPONSE",
                                              "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                                              "HALLMARK_INFLAMMATORY_RESPONSE"),]
CP_KEGG_Exp <- CP_KEGG[CP_KEGG$term %in% c("KEGG_RNA_POLYMERASE","KEGG_RNA_DEGRADATION",
                                           "KEGG_RIBOSOME","KEGG_PROTEASOME","KEGG_LYSOSOME",
                                           "KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS","KEGG_CELL_CYCLE",
                                           "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION"),]
GO_BP_Exp <- GO_BP[GO_BP$term %in% c("GOBP_PHOSPHORYLATION","GOBP_DEPHOSPHORYLATION",
                                     "GOBP_TRANSLATIONAL_INITIATION","GOBP_TRANSLATIONAL_ELONGATION",
                                     "GOBP_TRANSLATIONAL_TERMINATION"),]
KEGG_GO_Exp <- rbind(CP_KEGG_Exp, GO_BP_Exp, HALLMARK_Exp)
KEGG_GO_Exp$term <- factor(KEGG_GO_Exp$term)
table(KEGG_GO_Exp$term)
rm(CP_KEGG, GO_BP, CP_KEGG_Exp, GO_BP_Exp, HALLMARK, HALLMARK_Exp)
# ssgsea
KEGG_GO_Exp_ss <- list()
for (i in unique(KEGG_GO_Exp$term)) {
  KEGG_GO_Exp_ss[[i]] <- KEGG_GO_Exp[KEGG_GO_Exp$term == i, "gene"]
};rm(i)
rm(KEGG_GO_Exp)
# RNA
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, rsem_id_change, txi_rsem)
# protein
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt,LQ_id_change_new)
RNA_protein_Expr <- list(RNA=fpkm_mt, protein=LQ_human_qnt)
rm(fpkm_mt, LQ_human_qnt)
RNA_protein_TT_gsva <- list()
for (i in names(RNA_protein_Expr)) {
  tmp_ss_dt <- RNA_protein_Expr[[i]]
  tmp_ss_dt$SYMBOL <- rownames(tmp_ss_dt)
  IDchange <- bitr(geneID = rownames(tmp_ss_dt), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
  tmp_ss_dt <- merge(IDchange, tmp_ss_dt, by="SYMBOL")
  tmp_ss_dt <- tmp_ss_dt[order(rowMeans(tmp_ss_dt[,!(colnames(tmp_ss_dt) %in% c("SYMBOL","ENTREZID"))])),]
  tmp_ss_dt <- tmp_ss_dt[!duplicated(tmp_ss_dt$ENTREZID),]
  rownames(tmp_ss_dt) <- tmp_ss_dt$ENTREZID
  tmp_ss_dt <- tmp_ss_dt[,!(colnames(tmp_ss_dt) %in% c("SYMBOL","ENTREZID"))]
  tmp_gp1 <- gsvaParam(as.matrix(tmp_ss_dt), KEGG_GO_Exp_ss, minSize = 5)
  tmp_Exp_gsva <- gsva(tmp_gp1)
  tmp_Exp_gsva <- as.data.frame(tmp_Exp_gsva)
  tmp_Exp_gsva <- as.data.frame(t(tmp_Exp_gsva))
  tmp_Exp_gsva$Samples <- rownames(tmp_Exp_gsva)
  tmp_Exp_gsva$Tissues <- gsub("Tumor","PT",gsub("P","PVTT", gsub("N","NAT", gsub("T","Tumor", gsub("[0-9]","",tmp_Exp_gsva$Samples)))))
  tmp_Exp_gsva$Tissues <- factor(tmp_Exp_gsva$Tissues, levels = c("NAT","PT","PVTT"))
  tmp_Exp_gsva$Cases <- gsub("[A-Z]","",tmp_Exp_gsva$Samples)
  RNA_protein_TT_gsva[[i]] <- tmp_Exp_gsva
  rm(IDchange,tmp_ss_dt,tmp_Exp_gsva,tmp_gp1)
};rm(i)
rm(RNA_protein_Expr, KEGG_GO_Exp_ss)
##
ggplot(RNA_protein_TT_gsva$RNA, aes(x=Tissues, y=KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("PT","PVTT")))
cor.test(subset(RNA_protein_TT_gsva$protein, Tissues != "NAT")$KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS, 
         subset(RNA_protein_TT_gsva$protein, Tissues != "NAT")$HALLMARK_INTERFERON_ALPHA_RESPONSE)
RNA_protein_TT_gsva$protein$HALLMARK_INTERFERON_ALPHA_RESPONSE
#save(RNA_protein_TT_gsva, file = "./data/processed/03_states_regulation/RNA_protein_TT_gsva.Rdata")
rm(list = ls());gc()

##############
# expression spearman's correlation
source("./05_shared_library/iRNA_protein_cor.R")
# RNA
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, rsem_id_change, txi_rsem)
# protein
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt,LQ_id_change_new)
# RNA-protein 
co_genes <- intersect(rownames(LQ_human_qnt), rownames(fpkm_mt))
co_samples <- intersect(colnames(LQ_human_qnt), colnames(fpkm_mt))
dds_fpkm_co <- fpkm_mt[co_genes, co_samples]
LQ_qnt_co <- LQ_human_qnt[co_genes, co_samples]
RNA_protein_cor <- list()
for (i in c("N","T","P")) {
  tmp_RNA <- dds_fpkm_co[,gsub("[0-9]","",colnames(dds_fpkm_co)) == i]
  tmp_protein <- LQ_qnt_co[rownames(tmp_RNA),colnames(tmp_RNA),]
  tmp_cor <- iRNA_protein_cor(tmp_RNA, tmp_protein)
  tmp_cor$genes <- rownames(tmp_cor)
  tmp_cor <- tmp_cor[,c("genes","rho","p.value","adj.P.Val")]
  RNA_protein_cor[[i]] <- tmp_cor
  rm(tmp_RNA, tmp_protein, tmp_cor)
};rm(i)
names(RNA_protein_cor) <- gsub("Tumor","PT",gsub("P","PVTT", gsub("N","NAT", gsub("T","Tumor", names(RNA_protein_cor)))))
rm(co_genes, co_samples, dds_fpkm_co, LQ_qnt_co)
# protein-phosphoprotein
load("./data/processed/01_tidy_data/phosphoprotein.Rdata")
co_genes <- intersect(rownames(LQ_human_qnt), rownames(phosphoprotein))
co_samples <- intersect(colnames(LQ_human_qnt), colnames(phosphoprotein))
phosphoprotein_co <- phosphoprotein[co_genes, co_samples]
LQ_qnt_co <- LQ_human_qnt[co_genes, co_samples]
protein_phosphoprotein_cor <- list()
for (i in c("N","T","P")) {
  tmp_phosphoprotein <- phosphoprotein_co[,gsub("[0-9]","",colnames(phosphoprotein_co)) == i]
  tmp_protein <- LQ_qnt_co[rownames(tmp_phosphoprotein),colnames(tmp_phosphoprotein),]
  tmp_cor <- iRNA_protein_cor(tmp_phosphoprotein, tmp_protein)
  tmp_cor$genes <- rownames(tmp_cor)
  tmp_cor <- tmp_cor[,c("genes","rho","p.value","adj.P.Val")]
  protein_phosphoprotein_cor[[i]] <- tmp_cor
  rm(tmp_phosphoprotein, tmp_protein, tmp_cor)
};rm(i)
names(protein_phosphoprotein_cor) <- gsub("Tumor","PT",gsub("P","PVTT", gsub("N","NAT", gsub("T","Tumor", names(protein_phosphoprotein_cor)))))
rm(co_genes, co_samples, phosphoprotein_co, LQ_qnt_co)
##
Expr_correlation <- list(RNA_protein=RNA_protein_cor,
                         protein_phosphoprotein=protein_phosphoprotein_cor)
rm(RNA_protein_cor, protein_phosphoprotein_cor)
#save(Expr_correlation, file = "./data/processed/03_states_regulation/Expr_correlation.Rdata")
rm(list = ls());gc()

load(file = "./data/processed/03_states_regulation/Expr_correlation.Rdata")
hallmark <- read.gmt("./data/references/h.all.v7.5.1.symbols.gmt")
RNA_protein_cor_geneset <- data.frame()
for (i in names(Expr_correlation$RNA_protein)) {
  tmp_cor <- Expr_correlation$RNA_protein[[i]]
  tmp_cor <- tmp_cor[!is.na(tmp_cor$rho),]
  for (j in as.character(unique(hallmark$term))) {
    tmp_cor_j <- tmp_cor
    hallmark_j <- hallmark[hallmark$term == j,]
    tmp_cor_j$term <- as.character(tmp_cor_j$genes %in% hallmark_j$gene)
    tmp_num_T <- sum(tmp_cor_j$term == "TRUE")
    tmp_wilcox <- wilcox.test(tmp_cor_j[tmp_cor_j$term == "TRUE","rho"],
                              tmp_cor_j[tmp_cor_j$term == "FALSE","rho"])
    tmp_pval <- tmp_wilcox$p.value
    tmp_rho_T <- median(tmp_cor_j[tmp_cor_j$term == "TRUE","rho"])
    tmp_rho_F <- median(tmp_cor_j[tmp_cor_j$term == "FALSE","rho"])
    tmp_df <- data.frame(Tissues=i, term=j, num_T=tmp_num_T, pval=tmp_pval, rho_T=tmp_rho_T, rho_F=tmp_rho_F)
    RNA_protein_cor_geneset <- rbind(RNA_protein_cor_geneset, tmp_df)
    rm(tmp_df, tmp_rho_F, tmp_rho_T, tmp_num_T, tmp_pval, tmp_wilcox, tmp_cor_j, hallmark_j)
  };rm(j)
  rm(tmp_cor)
};rm(i)
#save(RNA_protein_cor_geneset, file = "./data/processed/03_states_regulation/RNA_protein_cor_geneset.Rdata")
rm(list = ls());gc()

# 不同组织样本中基因集相关基因表达相关性的差异
load(file = "./data/processed/03_states_regulation/Expr_correlation.Rdata")
hallmark <- read.gmt("./data/references/h.all.v7.5.1.symbols.gmt")
RNA_protein_cor_ts <- rbind(data.frame(Expr_correlation$RNA_protein$NAT, Tissues="NAT"),
                            data.frame(Expr_correlation$RNA_protein$PT, Tissues="PT"),
                            data.frame(Expr_correlation$RNA_protein$PVTT, Tissues="PVTT"))
RNA_protein_cor_ts <- RNA_protein_cor_ts[!is.na(RNA_protein_cor_ts$rho),]
RNA_protein_cor_ts$Tissues <- factor(RNA_protein_cor_ts$Tissues, levels = c("NAT","PT","PVTT"))
RNA_protein_cor_geneset_ts <- data.frame()
for (i in as.character(unique(hallmark$term))) {
  tmp_term_genes <- subset(hallmark, term == i)
  tmp_cor <- data.frame(genes=tmp_term_genes$gene)
  rm(tmp_term_genes)
  for (j in as.character(unique(RNA_protein_cor_ts$Tissues))) {
    tmp_cor_ts <- subset(RNA_protein_cor_ts, Tissues == j)[,c("genes","rho")]
    colnames(tmp_cor_ts) <- c("genes",j)
    tmp_cor <- merge(tmp_cor, tmp_cor_ts, by="genes")
    rm(tmp_cor_ts)
  };rm(j)
  rownames(tmp_cor) <- tmp_cor$genes
  tmp_cor <- tmp_cor[,-1]
  tmp_wilcox_NT <- wilcox.test(tmp_cor$NAT, tmp_cor$PT, paired = T)
  tmp_wilcox_TP <- wilcox.test(tmp_cor$PT, tmp_cor$PVTT, paired = T)
  tmp_wilcox_NP <- wilcox.test(tmp_cor$NAT, tmp_cor$PVTT, paired = T)
  tmp_dt <- data.frame(term=i, num_genes=nrow(tmp_cor), 
                       pval_NT=tmp_wilcox_NT$p.value,
                       pval_NP=tmp_wilcox_NP$p.value,
                       pval_TP=tmp_wilcox_TP$p.value,
                       median_N=median(tmp_cor$NAT),
                       median_T=median(tmp_cor$PT),
                       median_P=median(tmp_cor$PVTT))
  RNA_protein_cor_geneset_ts <- rbind(RNA_protein_cor_geneset_ts, tmp_dt)
  rm(tmp_cor,tmp_wilcox_NT,tmp_wilcox_TP,tmp_wilcox_NP,tmp_dt)
};rm(i)
#save(RNA_protein_cor_geneset_ts, file = "./data/processed/03_states_regulation/RNA_protein_cor_geneset_ts.Rdata")
rm(list = ls());gc()
################

# Tumor和PVTT中转录翻译的调控，以及对肿瘤状态的影响
load("./data/processed/03_states_regulation/LQ_Exp_gsva.Rdata")
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, rsem_id_change, txi_rsem)
##
co_genes <- intersect(rownames(fpkm_mt), rownames(LQ_human_qnt))
co_samples <- intersect(colnames(fpkm_mt), colnames(LQ_human_qnt))
co_samples <- co_samples[gsub("[0-9]","",co_samples) != "N"]
#save.image(file = "./data/processed/03_states_regulation/data_for_LQ_TT_Exp_cor.Rdata")
# 服务器后台运行
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
load("data_for_LQ_TT_Exp_cor.Rdata")
LQ_TT_Exp_cor <- list()
for (m in c("pearson","spearman")) {
  for (k in 20:30) {
    tmp_res <- data.frame()
    for (i in 1:1000) {
      tmp_sp <- sample(co_samples, k, replace = F)
      tmp_TT_ITH_dis <- LQ_Exp_gsva[tmp_sp, 1:(ncol(LQ_Exp_gsva) - 3)]
      tmp_TT_ITH_dis_mean <- data.frame(gsva=colMeans(tmp_TT_ITH_dis))
      tmp_TT_ITH_dis_mean <- as.data.frame(t(tmp_TT_ITH_dis_mean))
      rm(tmp_TT_ITH_dis)
      RNA_expr <- fpkm_mt[co_genes, tmp_sp]
      protein_expr <- LQ_human_qnt[co_genes, tmp_sp]
      tmp_cor_df <- data.frame()
      for (j in co_genes) {
        tmp_cor <- cor.test(unlist(RNA_expr[j,]), unlist(protein_expr[j,]), method=m)
        tmp_cor_df <- rbind(tmp_cor_df, data.frame(gene=j, pval=tmp_cor$p.value, cor=tmp_cor$estimate))
        rm(tmp_cor)
      };rm(j)
      tmp_cor_idx <- sum(tmp_cor_df$cor > 0.5) / (sum(tmp_cor_df$cor < 0.5) + 1)
      tmp_res <- rbind(tmp_res, data.frame(idx=i, expr_cor=tmp_cor_idx, tmp_TT_ITH_dis_mean))
      rm(tmp_cor_idx, tmp_sp, RNA_expr, protein_expr, tmp_cor_df, tmp_TT_ITH_dis_mean)
    };rm(i)
    LQ_TT_Exp_cor[[m]][[paste0("s",k)]] <- tmp_res
    rm(tmp_res)
  };rm(k)
};rm(m)
save(LQ_TT_Exp_cor, file = "LQ_TT_Exp_cor.Rdata")
# nohup Rscript test_cor.R > test_cor.log 2>&1 &
load("./data/processed/03_states_regulation/LQ_TT_Exp_cor.Rdata")
##
cor.test(LQ_TT_Exp_cor$KEGG_RIBOSOME, LQ_TT_Exp_cor$expr_cor)
cor.test(LQ_TT_Exp_cor$KEGG_PROTEASOME, LQ_TT_Exp_cor$expr_cor)
rm(list = ls());gc()

################
# 具体基因转录翻译的调控
load(file = "./data/processed/03_states_regulation/data_for_LQ_TT_Exp_cor.Rdata")
co_RNA_expr <- fpkm_mt[co_genes, co_samples]
co_RNA_expr <- co_RNA_expr + abs(min(co_RNA_expr)) + 1
co_protein_expr <- LQ_human_qnt[co_genes, co_samples]
co_protein2RNA_ratio <- co_protein_expr / co_RNA_expr
co_protein2RNA_ratio <- as.data.frame(t(co_protein2RNA_ratio))
co_protein2RNA_ratio$Samples <- rownames(co_protein2RNA_ratio)
co_protein2RNA_ratio <- merge(co_protein2RNA_ratio, LQ_Exp_gsva, by="Samples")
rm(co_RNA_expr, co_protein_expr)
##
co_protein2RNA_TT_cor <- data.frame()
for (i in co_genes) {
  for (j in names(LQ_Exp_gsva)[1:(ncol(LQ_Exp_gsva) - 3)]) {
    tmp_cor <- cor.test(co_protein2RNA_ratio[,i], 
                        co_protein2RNA_ratio[,j], 
                        method="spearman")
    co_protein2RNA_TT_cor <- rbind(co_protein2RNA_TT_cor, 
                                   data.frame(gene=i, 
                                              term=j,
                                              cor=tmp_cor$estimate, 
                                              pval=tmp_cor$p.value))
    rm(tmp_cor)
  };rm(j)
};rm(i)
#save(co_protein2RNA_TT_cor, co_protein2RNA_ratio, file = "./data/processed/03_states_regulation/co_protein2RNA_TT_cor.Rdata")
##
subset(co_protein2RNA_TT_cor, term == "KEGG_PROTEASOME" & gene == "COMP")
cor.test(co_protein2RNA_ratio$COMP, co_protein2RNA_ratio$KEGG_PROTEASOME, method="spearman")
##
hallmark <- read.gmt("./data/references/h.all.v7.5.1.symbols.gmt")
table(hallmark$term)
ggplot(subset(co_protein2RNA_TT_cor, term == "KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS"), 
       aes(x=as.character(gene %in% subset(hallmark, term == "HALLMARK_OXIDATIVE_PHOSPHORYLATION")[,"gene"]),y=cor))+
  labs(x=NULL)+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("FALSE","TRUE")))
rm(list = ls());gc()





