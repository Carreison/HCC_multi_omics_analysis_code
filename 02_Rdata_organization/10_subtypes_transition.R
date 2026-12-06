
# 血管转移中的亚型转变及其调控机制

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(dplyr)
library(tidyr)
library(MatrixGenerics)
library(survival)
library(survminer)
library(DESeq2)
library(reshape2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(GSVA)

# 亚型在Tumor和PVTT中的分布
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
RNA_sub3$Tissues <- factor(RNA_sub3$Tissues, levels = c("PT","PVTT"))
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, omics_gsva, paired_smps)
RNA_sub3_PT_tab <- xtabs(~sub3 + Tissues, data = RNA_sub3)
RNA_sub_PT_chisq <- chisq.test(RNA_sub3_PT_tab)
RNA_sub3_PT_tab_plot <- as.data.frame(RNA_sub3_PT_tab)
RNA_sub3_PT_tab_plot$Tissues <- factor(RNA_sub3_PT_tab_plot$Tissues,levels=c("PT","PVTT"))
RNA_sub3_PT_tab_plot$Number <- RNA_sub3_PT_tab_plot$Freq
for (i in c("PT","PVTT")) {
  RNA_sub3_PT_tab_plot[RNA_sub3_PT_tab_plot$Tissues == i,'Freq'] <- 
    RNA_sub3_PT_tab_plot[RNA_sub3_PT_tab_plot$Tissues == i,'Number'] / 
    sum(RNA_sub3_PT_tab_plot[RNA_sub3_PT_tab_plot$Tissues == i,'Number']) * 100
};rm(i)
rm(RNA_sub3_PT_tab)
###
paired_samples <- names(which(table(gsub("[A-Z]","",RNA_sub3$Samples)) == 2))
RNA_sub3_paired <- RNA_sub3
RNA_sub3_paired$Cases <- gsub("[A-Z]","",RNA_sub3_paired$Samples)
RNA_sub3_paired <- subset(RNA_sub3_paired, Cases %in% paired_samples)
rm(paired_samples)
# 总共93对样本，33对有亚型变化，
# 8对有Ie->Id，9对Ie->Ie，6对Ie->Mb，
# 4对Id-Mb，4对Id-Ie，28对Id->Id，
# 10对Mb->Id，5对Mb->Ie，19对Mb->Mb
T_Me <- subset(RNA_sub3_paired, Tissues == "PT" & sub3 == "Ie")
P_Pf <- subset(RNA_sub3_paired, Tissues == "PVTT" & sub3 == "Id")
Me2Pf_trans_Cases <- intersect(T_Me$Cases, P_Pf$Cases)
rm(T_Me, P_Pf)
T_Me <- subset(RNA_sub3_paired, Tissues == "PT" & sub3 == "Ie")
P_Me <- subset(RNA_sub3_paired, Tissues == "PVTT" & sub3 == "Ie")
Me2Pf_keep_Cases <- intersect(T_Me$Cases, P_Me$Cases)
rm(T_Me, P_Me)
Me2Pf_Cases <- rbind(data.frame(Cases=Me2Pf_keep_Cases, States="keep"),
                     data.frame(Cases=Me2Pf_trans_Cases, States="trans"))
Me2Pf_Cases$States <- factor(Me2Pf_Cases$States, levels = c("keep","trans"))
rownames(Me2Pf_Cases) <- Me2Pf_Cases$Cases
rm(Me2Pf_keep_Cases, Me2Pf_trans_Cases)
RNA_sub3_TP_distribution <- list(dt=RNA_sub3_PT_tab_plot, 
                                 chisq=RNA_sub_PT_chisq,
                                 paired=RNA_sub3_paired,
                                 Me2Pf=Me2Pf_Cases)
#save(RNA_sub3_TP_distribution, file = "./data/processed/10_subtypes_transition/RNA_sub3_TP_distribution.Rdata")
rm(list = ls());gc()

############
# 免疫状态相关的基因
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
RNA_sub3$Tissues <- factor(RNA_sub3$Tissues, levels = c("PT","PVTT"))
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, paired_smps)
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, txi_rsem, rsem_id_change, sample_tb)
fpkm_genes <- as.data.frame(t(fpkm_mt))
fpkm_genes$Samples <- rownames(fpkm_genes)
fpkm_genes <- merge(fpkm_genes, RNA_sub3, by="Samples")
gsva_mt <- as.data.frame(t(omics_gsva$mt))
gsva_mt$Samples <- rownames(gsva_mt)
fpkm_genes <- merge(fpkm_genes, gsva_mt, by="Samples")
rm(gsva_mt, omics_gsva, RNA_sub3)
##
ifn_alpha_cor <- data.frame()
ifn_gamma_cor <- data.frame()
for (i in rownames(fpkm_mt)) {
  tmp_alpha_cor <- cor.test(fpkm_genes$INTERFERON_ALPHA_RESPONSE, fpkm_genes[,i], method = "spearman")
  ifn_alpha_cor <- rbind(ifn_alpha_cor, data.frame(gene=i, rho=tmp_alpha_cor$estimate, pval=tmp_alpha_cor$p.value))
  tmp_gamma_cor <- cor.test(fpkm_genes$INTERFERON_GAMMA_RESPONSE, fpkm_genes[,i], method = "spearman")
  ifn_gamma_cor <- rbind(ifn_gamma_cor, data.frame(gene=i, rho=tmp_gamma_cor$estimate, pval=tmp_gamma_cor$p.value))
  rm(tmp_alpha_cor, tmp_gamma_cor)
};rm(i)
ifn_alpha_cor <- ifn_alpha_cor[order(ifn_alpha_cor$rho,decreasing = F),]
ifn_gamma_cor <- ifn_gamma_cor[order(ifn_gamma_cor$rho,decreasing = F),]
##
# 选择ifna和ifng都top50相关性的基因
ifn_alpha_cor_top50 <- ifn_alpha_cor[1:50,]
ifn_gamma_cor_top50 <- ifn_gamma_cor[1:50,]
ifn_neg_cor_genes <- intersect(ifn_alpha_cor_top50$gene, ifn_gamma_cor_top50$gene)
#save(fpkm_genes, ifn_neg_cor_genes, ifn_alpha_cor, ifn_gamma_cor, file = "./data/processed/10_subtypes_transition/ifn_neg_cor_genes.Rdata")
rm(list = ls());gc()

###
# 相关基因在不同组织，不同亚型中的表达差异
load("./data/processed/10_subtypes_transition/ifn_neg_cor_genes.Rdata")
rm(fpkm_genes, ifn_alpha_cor, ifn_gamma_cor)
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
RNA_sub3$Tissues <- factor(RNA_sub3$Tissues, levels = c("PT","PVTT"))
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, paired_smps)
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, txi_rsem, rsem_id_change, sample_tb)
fpkm_genes_all_sp <- as.data.frame(t(fpkm_mt))
fpkm_genes_all_sp$Samples <- rownames(fpkm_genes_all_sp)
fpkm_genes_all_sp <- merge(fpkm_genes_all_sp, RNA_sub3, all.x=T, by="Samples")
fpkm_genes_all_sp$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",fpkm_genes_all_sp$Samples)))))
fpkm_genes_all_sp$Tissues <- factor(fpkm_genes_all_sp$Tissues, levels = c("NAT","PT","PVTT"))
fpkm_ifn_genes <- fpkm_genes_all_sp[,c("Samples","Tissues","sub3",ifn_neg_cor_genes)]
fpkm_ifn_genes_gg <- gather(fpkm_ifn_genes, key = "Genes", value = "Expr", -c("Samples","Tissues","sub3"))
ggplot(fpkm_ifn_genes_gg, aes(x=Tissues, y=Expr))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("NAT","PT"),c("PVTT","PT"),c("NAT","PVTT")))+
  facet_grid(. ~ Genes)
# 11个PT/PVTT表达高于NAT
tumor_over_normal_genes <- c("CNOT11","CNPY2","DHX30","DIPK1B","FOXP4","FOXRED2","PAK4","SNRPE","SREBF2","TRIM24","ZNF768")
ggplot(subset(fpkm_ifn_genes_gg, Genes %in% tumor_over_normal_genes), aes(x=sub3, y=Expr))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("Mb","Ie"),c("Id","Ie"),c("Mb","Id"),c("Ie",NA)))+
  facet_grid(. ~ Genes)
# 8个Id表达高于Ie/Mb
Id_over_other_genes <- c("CNOT11","DHX30","DIPK1B","FOXP4","PAK4","SNRPE","SREBF2","TRIM24")
#save(fpkm_ifn_genes, fpkm_ifn_genes_gg, tumor_over_normal_genes, Id_over_other_genes, file = "./data/processed/10_subtypes_transition/fpkm_ifn_genes_diff_gg.Rdata")
rm(list = ls());gc()

############
# 差异基因的作用机制，肿瘤存活和免疫逃逸两方面
# 与hallmark通路的相关性
load("./data/processed/10_subtypes_transition/fpkm_ifn_genes_diff_gg.Rdata")
rm(fpkm_ifn_genes, fpkm_ifn_genes_gg, tumor_over_normal_genes)
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, txi_rsem, rsem_id_change)
Me2Pf_degs_fpkm <- fpkm_mt[Id_over_other_genes,]
Me2Pf_degs_fpkm <- as.data.frame(t(Me2Pf_degs_fpkm))
Me2Pf_degs_fpkm <- Me2Pf_degs_fpkm[gsub("[0-9]","",rownames(Me2Pf_degs_fpkm)) != "N",]
rm(fpkm_mt, Id_over_other_genes)
load("./data/processed/07_omics_integration/mutation_driver_expr_gsva.Rdata")
RNA_gsva <- mutation_driver_expr_gsva$gsva$RNA
RNA_gsva <- subset(RNA_gsva, Tissues != "NAT")
RNA_gsva <- RNA_gsva[rownames(Me2Pf_degs_fpkm),!(colnames(RNA_gsva) %in% c("Samples","Tissues","Cases"))]
rm(mutation_driver_expr_gsva)
all(rownames(Me2Pf_degs_fpkm) == rownames(RNA_gsva))
# cor函数对应cor.test
Me2Pf_degs_gsva_cor <- cor(x=RNA_gsva, y=Me2Pf_degs_fpkm, use = "everything", method = "spearman")
Me2Pf_degs_gsva_cor <- as.data.frame(Me2Pf_degs_gsva_cor)
n1=rownames(Me2Pf_degs_gsva_cor)[1];n2=colnames(Me2Pf_degs_gsva_cor)[2]
cor.test(RNA_gsva[,n1], Me2Pf_degs_fpkm[,n2],method = "spearman")
Me2Pf_degs_gsva_cor[n1,n2]
rm(n1,n2)
rm(RNA_gsva, Me2Pf_degs_fpkm)
Me2Pf_degs_gsva_cor_rowMads <- data.frame(term=rownames(Me2Pf_degs_gsva_cor),
                                          mads=MatrixGenerics::rowMads(as.matrix(Me2Pf_degs_gsva_cor)))
Me2Pf_degs_gsva_cor_rowMads <- Me2Pf_degs_gsva_cor_rowMads[order(Me2Pf_degs_gsva_cor_rowMads$mads, decreasing = T),]
Me2Pf_degs_gsva_cor_colMads <- data.frame(term=colnames(Me2Pf_degs_gsva_cor),
                                          mads=MatrixGenerics::colMads(as.matrix(Me2Pf_degs_gsva_cor)))
Me2Pf_degs_gsva_cor_colMads <- Me2Pf_degs_gsva_cor_colMads[order(Me2Pf_degs_gsva_cor_colMads$mads, decreasing = T),]
plot(Me2Pf_degs_gsva_cor_rowMads$mads)
plot(Me2Pf_degs_gsva_cor_colMads$mads)
Me2Pf_degs_gsva_cor_ls <- list(corr=Me2Pf_degs_gsva_cor, 
                               col_mads=Me2Pf_degs_gsva_cor_colMads,
                               row_mads=Me2Pf_degs_gsva_cor_rowMads)
#save(Me2Pf_degs_gsva_cor_ls, file = "./data/processed/10_subtypes_transition/Me2Pf_degs_gsva_cor_ls.Rdata")
rm(list = ls());gc()

##############
# 与微环境及治疗响应的相关性
# expression
load("./data/processed/10_subtypes_transition/fpkm_ifn_genes_diff_gg.Rdata")
rm(fpkm_ifn_genes, fpkm_ifn_genes_gg, tumor_over_normal_genes)
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, txi_rsem, rsem_id_change)
Me2Pf_degs_fpkm <- fpkm_mt[Id_over_other_genes,]
Me2Pf_degs_fpkm <- as.data.frame(t(Me2Pf_degs_fpkm))
Me2Pf_degs_fpkm <- Me2Pf_degs_fpkm[gsub("[0-9]","",rownames(Me2Pf_degs_fpkm)) != "N",]
# estimate
load("./data/processed/06_immune_states/estimate/omics_expr_estimate.Rdata")
RNA_estimate <- omics_expr_estimate$RNA
RNA_estimate <- RNA_estimate[rownames(Me2Pf_degs_fpkm),c("StromalScore","ImmuneScore")]
rm(omics_expr_estimate)
Me2Pf_degs_estimate_cor <- cor(x=RNA_estimate, y=Me2Pf_degs_fpkm, use = "everything", method = "spearman")
Me2Pf_degs_estimate_cor <- as.data.frame(t(Me2Pf_degs_estimate_cor))
n1=rownames(Me2Pf_degs_estimate_cor)[1];n2=colnames(Me2Pf_degs_estimate_cor)[2]
cor.test(RNA_estimate[,n2], Me2Pf_degs_fpkm[,n1],method = "spearman")
Me2Pf_degs_estimate_cor[n1,n2]
rm(n1,n2)
rm(RNA_estimate)
cor.test(Me2Pf_degs_estimate_cor$StromalScore, Me2Pf_degs_estimate_cor$ImmuneScore)
# xcell
load("./data/processed/06_immune_states/xCell/dds_fpkm_xcell_ls.Rdata")
RNA_xcell <- as.data.frame(t(dds_fpkm_xcell_ls$xcell))
RNA_xcell <- RNA_xcell[rownames(Me2Pf_degs_fpkm),colnames(RNA_xcell) %in% dds_fpkm_xcell_ls$family$xcell]
rm(dds_fpkm_xcell_ls)
Me2Pf_degs_xcell_cor <- cor(x=RNA_xcell, y=Me2Pf_degs_fpkm, use = "everything", method = "spearman")
Me2Pf_degs_xcell_cor <- as.data.frame(t(Me2Pf_degs_xcell_cor))
n1=rownames(Me2Pf_degs_xcell_cor)[1];n2=colnames(Me2Pf_degs_xcell_cor)[2]
cor.test(RNA_xcell[,n2], Me2Pf_degs_fpkm[,n1],method = "spearman")
Me2Pf_degs_xcell_cor[n1,n2]
rm(n1,n2)
rm(RNA_xcell)
cor.test(Me2Pf_degs_xcell_cor$aDC, Me2Pf_degs_xcell_cor$Tregs)
Me2Pf_degs_xcell_cor_rowMads <- data.frame(term=rownames(Me2Pf_degs_xcell_cor),
                                           mads=MatrixGenerics::rowMads(as.matrix(Me2Pf_degs_xcell_cor)))
Me2Pf_degs_xcell_cor_rowMads <- Me2Pf_degs_xcell_cor_rowMads[order(Me2Pf_degs_xcell_cor_rowMads$mads, decreasing = T),]
Me2Pf_degs_xcell_cor_colMads <- data.frame(term=colnames(Me2Pf_degs_xcell_cor),
                                           mads=MatrixGenerics::colMads(as.matrix(Me2Pf_degs_xcell_cor)))
Me2Pf_degs_xcell_cor_colMads <- Me2Pf_degs_xcell_cor_colMads[order(Me2Pf_degs_xcell_cor_colMads$mads, decreasing = T),]
plot(Me2Pf_degs_xcell_cor_rowMads$mads)
plot(Me2Pf_degs_xcell_cor_colMads$mads)
Me2Pf_degs_xcell_cor_ls <- list(corr=Me2Pf_degs_xcell_cor, 
                                col_mads=Me2Pf_degs_xcell_cor_colMads,
                                row_mads=Me2Pf_degs_xcell_cor_rowMads)
rm(Me2Pf_degs_xcell_cor, Me2Pf_degs_xcell_cor_colMads, Me2Pf_degs_xcell_cor_rowMads)
# TCR/BCR/APP/ICP相关信号
load("./data/processed/06_immune_states/IATB_genes_gsva.Rdata")
RNA_IATB <- IATB_genes_gsva$RNA
RNA_IATB <- RNA_IATB[rownames(Me2Pf_degs_fpkm),c("TCR","BCR","APP","ICP")]
rm(IATB_genes_gsva, IATB_genes)
Me2Pf_degs_IATB_cor <- cor(x=RNA_IATB, y=Me2Pf_degs_fpkm, use = "everything", method = "spearman")
Me2Pf_degs_IATB_cor <- as.data.frame(t(Me2Pf_degs_IATB_cor))
n1=rownames(Me2Pf_degs_IATB_cor)[1];n2=colnames(Me2Pf_degs_IATB_cor)[2]
cor.test(RNA_IATB[,n2], Me2Pf_degs_fpkm[,n1],method = "spearman")
Me2Pf_degs_IATB_cor[n1,n2]
rm(n1,n2)
rm(RNA_IATB)
cor.test(Me2Pf_degs_IATB_cor$TCR, Me2Pf_degs_IATB_cor$BCR)
# 蛋白酶体，MHC信号，Me2Pf信号(上调基因)
kegg_symbol <- read.gmt("./data/references/c2.cp.kegg.v7.5.1.symbols.gmt")
table(kegg_symbol$term)
Me2Pf_signature <- list(Me2Pf=Id_over_other_genes,
                       Proteasome=kegg_symbol[kegg_symbol$term == "KEGG_PROTEASOME","gene"],
                       kegg_APP=kegg_symbol[kegg_symbol$term == "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION","gene"],
                       kegg_TCR=kegg_symbol[kegg_symbol$term == "KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY","gene"],
                       kegg_BCR=kegg_symbol[kegg_symbol$term == "KEGG_B_CELL_RECEPTOR_SIGNALING_PATHWAY","gene"],
                       MHCI=paste0("HLA-",c("A","B","C","E","F","G","H")),
                       MHCII=paste0("HLA-D",c("MA","MB","OA","OB","PA1","PB1","QA1","QA2","QB1","RA","RB1","RB3","RB4","RB5")))
rm(kegg_symbol)
tmp_sp1 <- ssgseaParam(as.matrix(fpkm_mt), Me2Pf_signature)
Me2Pf_signature <- gsva(tmp_sp1)
rm(tmp_sp1)
Me2Pf_signature <- as.data.frame(t(Me2Pf_signature))
#save(Me2Pf_signature, file = "./data/processed/10_subtypes_transition/Me2Pf_signature.Rdata")
RNA_Me2Pf_signature <- Me2Pf_signature[rownames(Me2Pf_degs_fpkm),]
rm(Me2Pf_signature)
Me2Pf_degs_Me2Pf_signature_cor <- cor(x=RNA_Me2Pf_signature, y=Me2Pf_degs_fpkm, use = "everything", method = "spearman")
Me2Pf_degs_Me2Pf_signature_cor <- as.data.frame(t(Me2Pf_degs_Me2Pf_signature_cor))
n1=rownames(Me2Pf_degs_Me2Pf_signature_cor)[1];n2=colnames(Me2Pf_degs_Me2Pf_signature_cor)[2]
cor.test(RNA_Me2Pf_signature[,n2], Me2Pf_degs_fpkm[,n1],method = "spearman")
Me2Pf_degs_Me2Pf_signature_cor[n1,n2]
rm(n1,n2)
rm(RNA_Me2Pf_signature)
cor.test(Me2Pf_degs_Me2Pf_signature_cor$Me2Pf, Me2Pf_degs_Me2Pf_signature_cor$MHCI)
cor.test(Me2Pf_degs_IATB_cor$TCR, Me2Pf_degs_Me2Pf_signature_cor$kegg_TCR)
# TIDE和TA(ABRS,Teff,CD274)
load("./data/processed/09_RNA_subtypes/RNA_sub3_therapy_response.Rdata")
RNA_TA_1 <- RNA_sub3_therapy_response$TA$hp$anno_col
RNA_TA_1$Samples <- rownames(RNA_TA_1)
RNA_TA_2 <- as.data.frame(t(RNA_sub3_therapy_response$TA$hp$mtx))
RNA_TA_2$Samples <- rownames(RNA_TA_2)
RNA_TA <- merge(RNA_TA_1[,c("ABRS","Teff","Samples")], RNA_TA_2[,c("CD274","Samples")], by="Samples")
rm(RNA_TA_1, RNA_TA_2, RNA_sub3_therapy_response)
rownames(RNA_TA) <- RNA_TA$Samples
RNA_TA <- RNA_TA[,-1]
RNA_TA <- RNA_TA[rownames(Me2Pf_degs_fpkm),]
Me2Pf_degs_therapy_cor <- cor(x=RNA_TA, y=Me2Pf_degs_fpkm, use = "everything", method = "spearman")
Me2Pf_degs_therapy_cor <- as.data.frame(t(Me2Pf_degs_therapy_cor))
n1=rownames(Me2Pf_degs_therapy_cor)[1];n2=colnames(Me2Pf_degs_therapy_cor)[2]
cor.test(RNA_TA[,n2], Me2Pf_degs_fpkm[,n1],method = "spearman")
Me2Pf_degs_therapy_cor[n1,n2]
rm(n1,n2)
rm(RNA_TA)
###
rm(fpkm_mt, Id_over_other_genes, Me2Pf_degs_fpkm)
Me2Pf_degs_tme_therapy_cor <- list(estimate=Me2Pf_degs_estimate_cor,
                                   xcell=Me2Pf_degs_xcell_cor_ls,
                                   IATB=Me2Pf_degs_IATB_cor,
                                   MHC=Me2Pf_degs_Me2Pf_signature_cor,
                                   therapy=Me2Pf_degs_therapy_cor)
#save(Me2Pf_degs_tme_therapy_cor, file = "./data/processed/10_subtypes_transition/Me2Pf_degs_tme_therapy_cor.Rdata")
rm(list = ls());gc()







##############
# 生存相关
source("./05_shared_library/survival_KM_coxph.R")
source("./05_shared_library/Survival_coxph.R")
# 风险因素
load("./data/processed/10_subtypes_transition/fpkm_ifn_genes_diff_gg.Rdata")
rm(fpkm_ifn_genes, fpkm_ifn_genes_gg, tumor_over_normal_genes)
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, txi_rsem, rsem_id_change)
Me2Pf_degs_fpkm <- fpkm_mt[Id_over_other_genes,]
Me2Pf_degs_fpkm <- as.data.frame(t(Me2Pf_degs_fpkm))
Me2Pf_degs_fpkm <- Me2Pf_degs_fpkm[gsub("[0-9]","",rownames(Me2Pf_degs_fpkm)) != "N",]
Me2Pf_degs_fpkm$Samples <- rownames(Me2Pf_degs_fpkm)
rm(fpkm_mt, Id_over_other_genes)
##
load("./data/processed/10_subtypes_transition/Me2Pf_signature.Rdata")
Me2Pf_signature$Samples <- rownames(Me2Pf_signature)
RNA_risk <- merge(Me2Pf_degs_fpkm, 
                  Me2Pf_signature[,c("Samples","Me2Pf","Proteasome","MHCI","MHCII")],
                  by="Samples")
load("./data/processed/06_immune_states/IATB_genes_gsva.Rdata")
RNA_IATB <- IATB_genes_gsva$RNA
RNA_risk <- merge(RNA_risk, 
                  RNA_IATB[,c("Samples","TCR","BCR","APP","ICP")],
                  by="Samples")
RNA_risk$Cases <- gsub("[A-Z]","",RNA_risk$Samples)
RNA_risk <- RNA_risk[gsub("[0-9]","",RNA_risk$Samples) == "T",]
RNA_risk <- RNA_risk[,-1]
###
rm(IATB_genes_gsva, IATB_genes, RNA_IATB, Me2Pf_signature, Me2Pf_degs_fpkm)
# 临床信息
load("./data/clinical/clinical_clean_PTN.Rdata")
colnames(clinical_clean_PTN)
clinical_data <- clinical_clean_PTN[,c(1,14,15,2:13)]
clinical_data$Samples <- gsub("[A-Z]","",clinical_data$Samples)
colnames(clinical_data)[c(1,2,3,7,8,10:14)] <- c("Cases","fustat","futime","cirrhosis","volume","AFP","ALT","gGT","TB","encapsulation")
rm(clinical_clean_PTN)
clinical_data <- clinical_data[!duplicated(clinical_data$Cases),]
RNA_risk_clinic <- merge(RNA_risk, clinical_data, by="Cases")
colnames(RNA_risk_clinic)
RNA_risk_clinic <- RNA_risk_clinic[,c(1,41,40,42:47,52,53,48:51,32:39,2:31)]
rm(RNA_risk, clinical_data)
# cox风险
colnames(RNA_risk_clinic) # 有些变了变异太低，做不了分组:13,25,28,29,31,39,45,47,53
# Warning:11
cox_survival_single <- my_survival(survidf=RNA_risk_clinic[,c(1:12,14:24,26:27,30,32:38,40:44,46,48:52)],n=0.5,multi=4)
cox_survival_single_res <- data.frame()
for (i in names(cox_survival_single$cut$results)) {
  cox_survival_single_res <- rbind(cox_survival_single_res, 
                                   data.frame(term=i, cox_survival_single$cut$results[[i]]))
};rm(i)
cox_survival_multi <- my_survival(survidf=RNA_risk_clinic[,c(1:12,14:24,26:27,30,32:38,40:44,46,48:52)],n=0.5,multi=6)
# APP,ICP,TCR,Age,(KRTAP5-7xianz)
iUniSurvival(idf=RNA_risk_clinic, igroup="APP", ititle=NULL, n=0.5, iscox=F)
##
Me2Pf_degs_cox_survival <- list(dt=RNA_risk_clinic,
                                single=list(ls=cox_survival_single, 
                                            df=cox_survival_single_res),
                                multiple=cox_survival_multi)
#save(Me2Pf_degs_cox_survival, file = "./data/processed/10_subtypes_transition/Me2Pf_degs_cox_survival.Rdata")
rm(list = ls());gc()

##############
# 差异基因与肝脏功能，肿瘤微环境，细胞增殖gsva得分的相关性以及与风险基因gsva的相关性
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, sampleTable)
load(file = "./data/references/functional_genes.Rdata")
sum(rownames(dds_fpkm) %in% gene_changes$gene_new)
sum(functional_genesets$genes %in% gene_changes$gene_new)
rm(gene_changes)
functional_ssgenesets <- list()
for (i in c(unique(functional_genesets$term))) {
  functional_ssgenesets[[i]] <- subset(functional_genesets, term == i)$genes
};rm(i)
rm(functional_genesets)
load("./data/references/NCIP_geneset.Rdata")
NCIP_sub <- NCIP_geneset[c("GENE","HR")]
NCIP_sub <- NCIP_sub[!is.na(NCIP_sub$GENE),]
NCIP_sub <- NCIP_sub[!duplicated(NCIP_sub$GENE),]
NCIP_sub$risk <- gsub("FALSE","No",gsub("TRUE","Yes",as.character(NCIP_sub$HR > 1)))
functional_ssgenesets$`high risk` <- subset(NCIP_sub, risk == "Yes")$GENE
functional_ssgenesets$`low risk` <- subset(NCIP_sub, risk == "No")$GENE
rm(NCIP_sub, NCIP_geneset)
# gsva
functional_gsva <- gsva(as.matrix(dds_fpkm),functional_ssgenesets,method='ssgsea',kcdf='Gaussian',abs.ranking=TRUE) %>%
  as.data.frame()
functional_gsva <- functional_gsva[,gsub("[0-9]","",colnames(functional_gsva)) != "N"]
functional_gsva <- as.data.frame(t(functional_gsva))
# correlation
load("./data/processed/10_subtypes_transition/Me2Pf_Tumor_DEGs.Rdata")
Me2Pf_degs <- subset(Me2Pf_Tumor_DEGs$degs, padj < 0.05 & abs(log2FoldChange) > 1)
rm(Me2Pf_Tumor_DEGs)
Me2Pf_degs_fpkm <- dds_fpkm[rownames(dds_fpkm) %in% rownames(Me2Pf_degs),]
Me2Pf_degs_fpkm <- as.data.frame(t(Me2Pf_degs_fpkm))
Me2Pf_degs_fpkm <- Me2Pf_degs_fpkm[gsub("[0-9]","",rownames(Me2Pf_degs_fpkm)) != "N",]
Me2Pf_degs_fpkm <- Me2Pf_degs_fpkm[rownames(functional_gsva),]
Me2Pf_degs_functional_gsva_cor <- cor(x=functional_gsva, y=Me2Pf_degs_fpkm, use = "everything", method = "spearman")
Me2Pf_degs_functional_gsva_cor <- as.data.frame(t(Me2Pf_degs_functional_gsva_cor))
cor.test(functional_gsva$`cell cycle`, Me2Pf_degs_fpkm$IGSF1, method = "spearman")
Me2Pf_degs_function_gsva_cor_ls <- list(genesets=functional_ssgenesets,
                                        functional_gsva=functional_gsva, 
                                        Me2Pf_degs_fpkm=Me2Pf_degs_fpkm,
                                        corr=Me2Pf_degs_functional_gsva_cor)
#save(Me2Pf_degs_function_gsva_cor_ls, file = "./data/processed/10_subtypes_transition/Me2Pf_degs_function_gsva_cor_ls.Rdata")
rm(list = ls());gc()

##############
# 差异基因相关性在LIHC数据中的验证
load("./data/processed/09_RNA_subtypes/LIHC/LIHC_dds_fpkm_nmf.Rdata")
rm(LIHC_dds, LIHC_Expr_nmf)
load("./data/processed/09_RNA_subtypes/LIHC/LIHC_subtype_gsva_pca.Rdata")
LIHC_gsva_df <- LIHC_gsva$gsva
rm(LIHC_gsva, LIHC_sub3_pca_ls, LIHC_subtype)
load("./data/processed/10_subtypes_transition/Me2Pf_Tumor_DEGs.Rdata")
Me2Pf_degs <- subset(Me2Pf_Tumor_DEGs$degs, padj < 0.05 & abs(log2FoldChange) > 1)
rm(Me2Pf_Tumor_DEGs)
LIHC_fpkm <- LIHC_fpkm[,colnames(LIHC_gsva_df)]
rownames(Me2Pf_degs)[!(rownames(Me2Pf_degs) %in% rownames(LIHC_fpkm))]
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, sampleTable)
rsem_id_change[rsem_id_change$new_gene_name %in% rownames(Me2Pf_degs)[!(rownames(Me2Pf_degs) %in% rownames(LIHC_fpkm))],]
sum(rownames(LIHC_fpkm) %in% c("VCY1B","MUM1L1","FAM69B","AL603965.1","RP11-169F17.1",rownames(Me2Pf_degs)))
LIHC_Me2Pf_degs_fpkm <- LIHC_fpkm[rownames(LIHC_fpkm) %in% c("VCY1B","MUM1L1","FAM69B","AL603965.1","RP11-169F17.1",rownames(Me2Pf_degs)),]
rownames(LIHC_Me2Pf_degs_fpkm) <- gsub("MUM1L1","PWWP3B",gsub("FAM69B","DIPK1B",rownames(LIHC_Me2Pf_degs_fpkm)))
rm(Me2Pf_degs, rsem_id_change)
LIHC_Me2Pf_degs_fpkm <- as.data.frame(t(LIHC_Me2Pf_degs_fpkm))
LIHC_gsva_df <- as.data.frame(t(LIHC_gsva_df))
all(rownames(LIHC_gsva_df) == rownames(LIHC_Me2Pf_degs_fpkm))
LIHC_Me2Pf_degs_gsva_cor <- cor(x=LIHC_gsva_df, y=LIHC_Me2Pf_degs_fpkm, use = "everything", method = "spearman")
LIHC_Me2Pf_degs_gsva_cor <- as.data.frame(t(LIHC_Me2Pf_degs_gsva_cor))
cor.test(LIHC_gsva_df$HALLMARK_TNFA_SIGNALING_VIA_NFKB, LIHC_Me2Pf_degs_fpkm$GPC3, method = "spearman")
##functional geneset
load("./data/processed/10_subtypes_transition/Me2Pf_degs_function_gsva_cor_ls.Rdata")
functional_ssgenesets <- Me2Pf_degs_function_gsva_cor_ls$genesets
rm(Me2Pf_degs_function_gsva_cor_ls)
# gsva
LIHC_functional_gsva <- gsva(as.matrix(LIHC_fpkm),functional_ssgenesets,method='ssgsea',kcdf='Gaussian',abs.ranking=TRUE) %>%
  as.data.frame()
LIHC_functional_gsva <- as.data.frame(t(LIHC_functional_gsva))
all(rownames(LIHC_functional_gsva) == rownames(LIHC_Me2Pf_degs_fpkm))
LIHC_Me2Pf_degs_functional_gsva_cor <- cor(x=LIHC_functional_gsva, y=LIHC_Me2Pf_degs_fpkm, use = "everything", method = "spearman")
LIHC_Me2Pf_degs_functional_gsva_cor <- as.data.frame(t(LIHC_Me2Pf_degs_functional_gsva_cor))
cor.test(LIHC_functional_gsva$microenvironment, LIHC_Me2Pf_degs_fpkm$DIPK1B, method = "spearman")
##
LIHC_Me2Pf_degs_gsva_cor_ls <- list(Me2Pf_degs_fpkm=LIHC_Me2Pf_degs_fpkm,
                                    hallmark_cor=LIHC_Me2Pf_degs_gsva_cor,
                                    functional_gsva=LIHC_functional_gsva,
                                    functional_gsva_cor=LIHC_Me2Pf_degs_functional_gsva_cor)
#save(LIHC_Me2Pf_degs_gsva_cor_ls, file = "./data/processed/10_subtypes_transition/LIHC_Me2Pf_degs_gsva_cor_ls.Rdata")
rm(list = ls());gc()

##############
# 差异基因的生存相关性
source("./04_shared_library/survival_KM_coxph.R")
load("./data/processed/09_RNA_subtypes/LIHC_clinical_surv.Rdata")
rm(LIHC_clinical)
load("./data/processed/09_RNA_subtypes/LIHC/LIHC_dds_fpkm_nmf.Rdata")
rm(LIHC_dds, LIHC_Expr_nmf)
LIHC_fpkm_t <- as.data.frame(t(LIHC_fpkm[c("KEL","CRISP3","GRID1","MUM1L1","C6orf141","SLC29A4","GPC3","MSI1","FAM69B","UPK3A","KRTAP5-7"),]))
LIHC_fpkm_t$Samples <- rownames(LIHC_fpkm_t)
LIHC_fpkm_surv <- merge(LIHC_clinical_surv, LIHC_fpkm_t, by="Samples")
iUniSurvival(subset(LIHC_fpkm_surv, PVTT_sub == "Me"),igroup="FAM69B",ititle="",n=0.5,iscox=F)
#save("LIHC_fpkm_surv", file = "./data/processed/10_subtypes_transition/Me2Pf_degs_LIHC_surv.Rdata")
rm(list = ls());gc()

##############
# 肿瘤组织中GPC3基因表达相关的基因
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, sampleTable)
dds_fpkm_TP <- dds_fpkm[,gsub("[0-9]","",colnames(dds_fpkm)) != "N"]
GPC3_TP_fpkm_cor <- data.frame()
for (i in rownames(dds_fpkm_TP)) {
  tmp_dt_j <- as.data.frame(t(dds_fpkm_TP[c(i,"GPC3"),]))
  tmp_cor_GPC3 <- cor.test(tmp_dt_j[,1], tmp_dt_j[,2], method="spearman")
  GPC3_TP_fpkm_cor <- rbind(GPC3_TP_fpkm_cor, data.frame(gene=i, pval=tmp_cor_GPC3$p.value, rho=tmp_cor_GPC3$estimate))
  rm(tmp_dt_j, tmp_cor_GPC3, tmp_cor_FAM69B, tmp_cor_MSI1)
};rm(i)
GPC3_TP_fpkm_cor <- GPC3_TP_fpkm_cor[GPC3_TP_fpkm_cor$gene != "GPC3",]
GPC3_TP_fpkm_cor[grep("IGF2BP",GPC3_TP_fpkm_cor$gene),]
# GPC3表达相关的蛋白
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
LQ_human_qnt_TP <- LQ_human_qnt[,gsub("[0-9]","",colnames(LQ_human_qnt)) != "N"]
GPC3_TP_LQ_cor <- data.frame()
for (i in rownames(LQ_human_qnt_TP)) {
  tmp_dt <- as.data.frame(t(LQ_human_qnt_TP[c(i, "GPC3"),]))
  tmp_cor <- cor.test(tmp_dt[,1], tmp_dt[,2], method = "spearman")
  GPC3_TP_LQ_cor <- rbind(GPC3_TP_LQ_cor, data.frame(gene=i, pval=tmp_cor$p.value, rho=tmp_cor$estimate))
  rm(tmp_dt, tmp_cor)
};rm(i)
GPC3_TP_LQ_cor <- GPC3_TP_LQ_cor[GPC3_TP_LQ_cor$gene != "GPC3",]
GPC3_TP_LQ_cor[grep("IGF2BP",GPC3_TP_LQ_cor$gene),]
#save(GPC3_TP_fpkm_cor, GPC3_TP_LQ_cor, file = "./data/processed/10_subtypes_transition/Me2Pf_GPC3_cor_genes.Rdata")
rm(list = ls());gc()

