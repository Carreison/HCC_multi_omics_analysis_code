
# 根据转录组数据进行亚型分析

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(pheatmap)
library(dplyr)
library(tidyr)
library(survival)
library(survminer)
library(NMF)
library(MatrixGenerics)
library(DESeq2)
library(maftools)
library(reshape2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(genefilter)
library(GSVA)
library(KSEAapp)
library(limma)
library(Biobase)
library(lmtest)
library(circlize)

# 亚型PCA
load("./data/processed/02_tumor_states/tumor_states.Rdata")
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
RNA_sub3_pca <- prcomp(data.frame(t(Expr_nneg_ls$mt)), scale. = TRUE)
x_per <- round(summary(RNA_sub3_pca)$importance[2, 1]*100, 1)
y_per <- round(summary(RNA_sub3_pca)$importance[2, 2]*100, 1)
RNA_sub3_pca_res <- data.frame(Samples=rownames(RNA_sub3_pca$x),RNA_sub3_pca$x)
RNA_sub3_pca_res <- merge(RNA_sub3, RNA_sub3_pca_res, by = "Samples")
ggplot(RNA_sub3_pca_res, aes(x = PC1, y = PC2, col = sub3)) +
  labs(fill="subs", col="subs")+
  stat_density_2d(geom = "polygon", aes(alpha = ..level.., fill = sub3))+
  geom_point(aes(col=sub3),size=0.5) +
  stat_ellipse(aes(group=sub3), level = 0.95, size = 0.2)
RNA_sub3_pca_ls <- list(res=RNA_sub3_pca, df=RNA_sub3_pca_res, x=x_per, y=y_per)
#save(RNA_sub3_pca_ls, file = "./data/processed/09_RNA_subtypes/RNA_sub3_PCA.Rdata")
rm(list = ls());gc()

###########
# 基因/通路/微环境特征
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, omics_gsva, paired_smps)
load("./data/processed/07_omics_integration/mutation_driver_expr_gsva.Rdata")
omics_gsva <- mutation_driver_expr_gsva$gsva
rm(mutation_driver_expr_gsva)
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(rsem_id_change, sample_tb, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, txi_rsem)
# 功能基因
load(file = "./data/references/functional_genes.Rdata")
dds_fpkm_gt <- as.data.frame(t(scale(t(fpkm_mt[gsub("[0-9]","",colnames(fpkm_mt)) != "N"]))))
dds_fpkm_gt <- dds_fpkm_gt[rownames(dds_fpkm_gt) %in% functional_genesets$genes,]
rowMeans(dds_fpkm_gt)
rowSds(as.matrix(dds_fpkm_gt))
dds_fpkm_gt$genes <- rownames(dds_fpkm_gt)
dds_fpkm_gt <- merge(functional_genesets, dds_fpkm_gt, by="genes")
dds_fpkm_gt <- gather(dds_fpkm_gt, key = "Samples", value = "Expr", -c(genes, term))
#dds_fpkm_gt$Samples <- factor(dds_fpkm_gt$Samples, levels = colnames(dds_sub3_feature_order))
table(dds_fpkm_gt$term)
range(dds_fpkm_gt$Expr)
# DESeq2
dds_sub3 <- dds[,rownames(RNA_sub3)]
all(dds_sub3$Samples == rownames(RNA_sub3))
dds_sub3$sub3 <- RNA_sub3$sub3
dds_sub3 <- dds_sub3[,!is.na(dds_sub3$sub3)]
dds_sub3$Batches <- factor(dds_sub3$Batches)
dds_sub3$Tissues <- factor(dds_sub3$Tissues, levels=c("PT","PVTT"))
dds_sub3$Radiotherapy <- factor(gsub("\\+","Yes",gsub("-","No",dds_sub3$Radiotherapy)), levels = c("No","Yes"))
design(dds_sub3) <- ~ Batches + Radiotherapy + Tissues + perc.MT + sub3
dds_sub3 <- DESeq(dds_sub3,parallel=F)
plotDispEsts(dds_sub3)
resultsNames(dds_sub3)
dds_sub3_res <- list()
for (i in c("Mb_Ie","Ie_Id","Id_Mb")) {
  tmp_var1 <- strsplit(i, split="_")[[1]][1]
  tmp_var2 <- strsplit(i, split="_")[[1]][2]
  tmp_res <- results(dds_sub3, contrast=c("sub3",tmp_var1,tmp_var2), alpha=0.05)
  print(DESeq2::plotMA(tmp_res, alpha=0.05, main="raw"))
  tmp_Ashr <- lfcShrink(dds_sub3, res=tmp_res, type="ashr") # ashr, normal, apeglm
  print(DESeq2::plotMA(tmp_Ashr, alpha=0.05, main="ashr"))
  dds_sub3_res[[paste0(tmp_var1,"_",tmp_var2)]][["res"]] <- tmp_res
  dds_sub3_res[[paste0(tmp_var1,"_",tmp_var2)]][["ashr"]] <- as.data.frame(tmp_Ashr)
  rm(tmp_var1, tmp_var2, tmp_res, tmp_Ashr)
};rm(i)
# GSEA
h.all.v7.5.1.entrez <- read.gmt("./data/references/h.all.v7.5.1.entrez.gmt")
dds_sub3_gsea <- list()
for (i in names(dds_sub3_res)) {
  tmp_logFC <- dds_sub3_res[[i]][["ashr"]] 
  tmp_logFC$SYMBOL <- rownames(tmp_logFC)
  tmp_logFC <- tmp_logFC[,c("SYMBOL", "log2FoldChange")]
  IDchange <- bitr(geneID=tmp_logFC$SYMBOL,
                   fromType="SYMBOL",
                   toType="ENTREZID",
                   OrgDb="org.Hs.eg.db")
  tmp_logFC <- merge(tmp_logFC,IDchange,by="SYMBOL")
  tmp_logFC <- tmp_logFC[order(tmp_logFC$log2FoldChange,decreasing = T),]
  tmp_logFC <- tmp_logFC[!duplicated(tmp_logFC$ENTREZID),]
  tmp_logFC <- tmp_logFC[!is.na(tmp_logFC$ENTREZID),]
  tmp_logFC <- tmp_logFC[!is.na(tmp_logFC$log2FoldChange),]
  geneList <- tmp_logFC$log2FoldChange
  names(geneList) <- tmp_logFC$ENTREZID
  tmp_gsea <- GSEA(geneList, TERM2GENE=h.all.v7.5.1.entrez, seed = T)
  dds_sub3_gsea[[i]] <- tmp_gsea
  rm(tmp_logFC,IDchange,geneList,tmp_gsea)
};rm(i)
dds_sub3_gsea$Id_Mb@result[,c("NES","p.adjust")]
rm(h.all.v7.5.1.entrez)
# gsva
source("./05_shared_library/Kruskal_wilcox_test.R")
load("./data/processed/07_omics_integration/mutation_driver_expr_gsva.Rdata")
gsva_sub3 <- mutation_driver_expr_gsva$gsva$RNA
gsva_sub3 <- gsva_sub3[,!(colnames(gsva_sub3) %in% c("Samples","Cases","Tissues"))]
gsva_sub3 <- as.data.frame(t(gsva_sub3))
gsva_sub3 <- gsva_sub3[,rownames(RNA_sub3)]
rm(mutation_driver_expr_gsva)
all(colnames(gsva_sub3) == rownames(RNA_sub3))
gsva_sub3_diff <- kruskal_wilcox_test(gsva_sub3, RNA_sub3, "sub3",
                                      wlst=list(c("Mb","Ie"),c("Ie","Id"),c("Id","Mb")))
# xCell
load("./data/processed/06_immune_states/xCell/dds_fpkm_xcell_ls.Rdata")
xcell_sub3 <- as.data.frame(dds_fpkm_xcell_ls$xcell)
xcell_sub3 <- xcell_sub3[dds_fpkm_xcell_ls$family$xcell,rownames(RNA_sub3)]
all(colnames(xcell_sub3) == rownames(RNA_sub3))
xcell_sub3_diff <- kruskal_wilcox_test(xcell_sub3, RNA_sub3, "sub3",
                                       wlst=list(c("Mb","Ie"),c("Ie","Id"),c("Id","Mb")))
rm(kruskal_wilcox_test)
# immPort库中免疫相关的差异转录本，蛋白质和磷酸化蛋白相关性
load("./data/processed/06_immune_states/IATB_genes_gsva.Rdata")
IATB_gsva_TP_cor <- data.frame()
for (i in c("RNA_protein","protein_phosphoprotein")) {
  tmp_var1 <- strsplit(i, split="_")[[1]][1]
  tmp_var2 <- strsplit(i, split="_")[[1]][2]
  tmp_gsva1 <- IATB_genes_gsva[[tmp_var1]]
  tmp_gsva1 <- subset(tmp_gsva1, Tissues != "NAT")
  rownames(tmp_gsva1) <- tmp_gsva1$Samples
  tmp_gsva2 <- IATB_genes_gsva[[tmp_var2]]
  tmp_gsva2 <- subset(tmp_gsva2, Tissues != "NAT")
  rownames(tmp_gsva2) <- tmp_gsva2$Samples
  co_sample <- intersect(tmp_gsva1$Samples, tmp_gsva2$Samples)
  tmp_gsva1 <- tmp_gsva1[co_sample,c("TCR","BCR", "APP","ICP")]
  tmp_gsva2 <- tmp_gsva2[co_sample,c("TCR","BCR", "APP","ICP")]
  for (j in c("TCR","BCR", "APP","ICP")) {
    tmp_cor <- cor.test(tmp_gsva1[,j], tmp_gsva2[,j], method="spearman")
    IATB_gsva_TP_cor <- rbind(IATB_gsva_TP_cor, 
                              data.frame(comp=paste0(tmp_var1,"_",tmp_var2), 
                                         term=j, 
                                         cor=tmp_cor$estimate, 
                                         pval=tmp_cor$p.value))
    rm(tmp_cor)
  };rm(j)
  rm(tmp_var1,tmp_var2,tmp_gsva1,tmp_gsva2,co_sample)
};rm(i)
# TILs/estimate/GEP/hot_cold
load("./data/processed/06_immune_states/estimate/omics_expr_estimate.Rdata")
RNA_estimate <- omics_expr_estimate$RNA
RNA_estimate$Samples <- rownames(RNA_estimate)
rm(omics_expr_estimate)
load("./data/processed/06_immune_states/GEP_TME_scores.Rdata")
rm(tme_mean)
load("./data/processed/06_immune_states/immune_hot_cold.Rdata")
rm(cell_score_for_kmeans, immune_keep_trans)
sub3_immune_state <- merge(RNA_estimate[,c("Samples","StromalScore","ImmuneScore")], immune_state, by="Samples")
sub3_immune_state <- merge(sub3_immune_state, tme_ssgsea[,c("Samples","tls","cyt","ifng","inflamed")], by="Samples")
rm(RNA_estimate, immune_state, tme_ssgsea)
sub3_immune_state <- merge(sub3_immune_state, RNA_sub3[,c("Samples","sub3")], by="Samples")
sub3_immune_state <- sub3_immune_state[,c("Samples","Cases","Tissues","sub3","StromalScore","ImmuneScore","states","TILs","tls","cyt","ifng","inflamed")]
sub3_immune_state$Tissues <- factor(sub3_immune_state$Tissues, levels = c("PT","PVTT"))
sub3_immune_state <- sub3_immune_state[order(sub3_immune_state$Samples),]
table(sub3_immune_state$Tissues, sub3_immune_state$sub3)
table(sub3_immune_state$sub3, sub3_immune_state$states)
ggplot(sub3_immune_state, aes(x=sub3, y=tls))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("Mb","Ie"),c("Ie","Id"),c("Id","Mb")))
##
RNA_sub3_tme <- list(degs=dds_sub3_res, 
                     gsea=dds_sub3_gsea,
                     gsva=gsva_sub3_diff,
                     xcell=xcell_sub3_diff,
                     functional_gene=dds_fpkm_gt,
                     IATB=IATB_gsva_TP_cor,
                     tme=sub3_immune_state)
#save(RNA_sub3_tme, file = "./data/processed/09_RNA_subtypes/RNA_sub3_tme.Rdata")
rm(list = ls());gc()

#############
# 与已报道亚型的相关性
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, omics_gsva, paired_smps)
load("./data/processed/02_tumor_states/published_subgroup.Rdata")
RNA_NCIP_risk <- NCIP_risk$RNA
rm(published_sub, NCIP_risk)
RNA_sub3 <- RNA_sub3[rownames(RNA_NCIP_risk$anno_col),]
RNA_NCIP_risk$anno_col$sub3 <- RNA_sub3$sub3
RNA_NCIP_risk$anno_col <- RNA_NCIP_risk$anno_col[,c(6:2,1,7)]
##
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, rsem_id_change, txi_rsem)
RNA_NCIP <- fpkm_mt[,gsub("[0-9]","",colnames(fpkm_mt)) != "N"]
RNA_NCIP_gt <- as.data.frame(t(scale(t(RNA_NCIP))))
NCIP_ann_gt <- RNA_NCIP_risk$anno_row
NCIP_ann_gt$Gene <- rownames(NCIP_ann_gt)
RNA_NCIP_gt$Gene <- rownames(RNA_NCIP_gt)
RNA_NCIP_gt <- merge(NCIP_ann_gt, RNA_NCIP_gt, by="Gene")
RNA_NCIP_gt <- gather(RNA_NCIP_gt, key = "Samples", value = "Expr", -c(Gene, risk))
RNA_NCIP_gt$Samples <- factor(RNA_NCIP_gt$Samples, levels = colnames(RNA_NCIP_risk$expr))
RNA_published_sub <- list(published_sub=RNA_NCIP_risk,
                          NCIP_gt=RNA_NCIP_gt)
#save(RNA_published_sub, file = "./data/processed/09_RNA_subtypes/RNA_published_sub.Rdata")
rm(list = ls());gc()

###############
# 治疗响应
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
RNA_sub3$Tissues <- factor(RNA_sub3$Tissues, levels = c("PT","PVTT"))
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, omics_gsva, paired_smps)
# TA signature
# (参考：Andrew X. Zhu, et al. 2022. Nature Medicine)对给定基因集的signatures的计算方式：mean(log2(cpm))，为给定基因的log2(cpm)的算术平均值
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, rsem_id_change, txi_rsem)
RNA_sub3 <- merge(RNA_sub3, data.frame(Samples=colnames(fpkm_mt)), all.y=T, by="Samples")
RNA_sub3$Tissues <- as.character(RNA_sub3$Tissues)
RNA_sub3[is.na(RNA_sub3$Tissues),"Tissues"] <- "NAT"
RNA_sub3$Tissues <- factor(RNA_sub3$Tissues, levels = c("NAT","PT","PVTT"))
# 对T+A治疗响应与不响应
# Signatures: ABRS, Teff
# Genes: CD274
# IHC: CD8+T cells, MHC-I+ tumor cells, CD3+T cells, PD-L1+ cells, CD3+GZMB+T cells
ABRS <- c("CXCR2P1","ICOS","TIMD4","CTLA4","PAX5","KLRC3","FCRL3","AIM2","GBP5","CCL4")
Teff <- c("CXCL9","PRF1","GZMB")
c(ABRS,Teff,"CD274") %in% rownames(fpkm_mt)
c("CXCR2P1", "CXCR2P", "IL8RBP") %in% rownames(fpkm_mt)
# 没有CXCR2P1,CXCR2P,IL8RBP
ABRS_signature <- colMeans(fpkm_mt[ABRS[ABRS %in% rownames(fpkm_mt)],])
Teff_signature <- colMeans(fpkm_mt[Teff[Teff %in% rownames(fpkm_mt)],])
CD274 <- colMeans(fpkm_mt["CD274",])
TA_RP_signatures <- rbind(data.frame(Samples=names(ABRS_signature),Signatures="ABRS",values=ABRS_signature),
                          data.frame(Samples=names(Teff_signature),Signatures="Teff",values=Teff_signature),
                          data.frame(Samples=names(CD274),Signatures="CD274",values=CD274))
TA_RP_signatures <- merge(RNA_sub3,TA_RP_signatures,all.y=T,by="Samples")
ggplot(subset(TA_RP_signatures,!is.na(sub3)),aes(x=sub3,y=values))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("Mb","Ie"),c("Ie","Id"),c("Id","Mb")),
                     show.legend = F,
                     method = "wilcox.test",
                     paired = F,size=3)+
  facet_wrap(.~Signatures,scales = "free")
# 比较T+A和Sorafenib治疗的差异
# Signatures: ABRS, Teff, Treg/Teff
# Genes: CD274, GPC3, AFP
# IHC: CD8
Treg <- c("CCR8", "BATF", "CTSC", "TNFRSF4", "FOXP3", "TNFRSF18", "IKZF2", "IL2RA")
c(Treg,"GPC3","AFP") %in% rownames(fpkm_mt)
Treg_signature <- colMeans(fpkm_mt[Treg[Treg %in% rownames(fpkm_mt)],])
Treg2Teff_signature <- Treg_signature / Teff_signature
GPC3 <- colMeans(fpkm_mt["GPC3",])
AFP <- colMeans(fpkm_mt["AFP",])
TA_Sora_signatures <- rbind(data.frame(Samples=names(ABRS_signature),Signatures="ABRS",values=ABRS_signature),
                            data.frame(Samples=names(Teff_signature),Signatures="Teff",values=Teff_signature),
                            data.frame(Samples=names(Treg2Teff_signature),Signatures="Treg2Teff",values=Treg2Teff_signature),
                            data.frame(Samples=names(CD274),Signatures="CD274",values=CD274),
                            data.frame(Samples=names(GPC3),Signatures="GPC3",values=GPC3),
                            data.frame(Samples=names(AFP),Signatures="AFP",values=AFP))
TA_Sora_signatures <- merge(RNA_sub3,TA_Sora_signatures,all.y=T,by="Samples")
ggplot(subset(TA_Sora_signatures,!is.na(sub3)),aes(x=sub3,y=values))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("Mb","Ie"),c("Ie","Id"),c("Id","Mb")),
                     show.legend = F,
                     method = "wilcox.test",
                     paired = F,size=3)+
  facet_wrap(.~Signatures,scales = "free")
# 比较T+A和单用atezolizumab治疗的差异
# Signatures: Teff, Treg, Myeloid
# Genes: KDR
# IHC: CD31 vessel density
Myeloid <- c("CXCL1", "CXCL2", "CXCL3", "CXCL8", "IL6", "PTGS1")
c(Myeloid,"KDR") %in% rownames(fpkm_mt)
Myeloid_signature <- colMeans(fpkm_mt[Myeloid[Myeloid %in% rownames(fpkm_mt)],])
KDR <- colMeans(fpkm_mt["KDR",])
TA_atezo_signatures <- rbind(data.frame(Samples=names(Treg_signature),Signatures="Treg",values=Treg_signature),
                             data.frame(Samples=names(Teff_signature),Signatures="Teff",values=Teff_signature),
                             data.frame(Samples=names(Myeloid_signature),Signatures="Myeloid",values=Myeloid_signature),
                             data.frame(Samples=names(KDR),Signatures="KDR",values=KDR))
TA_atezo_signatures <- merge(RNA_sub3,TA_atezo_signatures,all.y=T,by="Samples")
ggplot(subset(TA_atezo_signatures,!is.na(sub3)),aes(x=sub3,y=values))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("Mb","Ie"),c("Ie","Id"),c("Id","Mb")),
                     show.legend = F,
                     method = "wilcox.test",
                     paired = F,size=3)+
  facet_wrap(.~Signatures,scales = "free")
# 以上基因的热图
anno_row <- rbind(data.frame(Signature="ABRS",genes=ABRS),
                  data.frame(Signature="Teff",genes=Teff),
                  data.frame(Signature="Treg",genes=Treg),
                  data.frame(Signature="Myeloid",genes=Myeloid),
                  data.frame(Signature=NA,genes="CD274"),
                  data.frame(Signature=NA,genes="GPC3"),
                  data.frame(Signature=NA,genes="AFP"),
                  data.frame(Signature=NA,genes="KDR"))
anno_row <- anno_row[anno_row$genes %in% rownames(fpkm_mt),]
rownames(anno_row) <- anno_row$genes
anno_row <- subset(anno_row,select = "Signature")
anno_col <- RNA_sub3[order(RNA_sub3$sub3,RNA_sub3$Tissues),c("Samples","sub3","Tissues")]
anno_col <- merge(anno_col,data.frame(Samples=names(ABRS_signature),ABRS=ABRS_signature),by="Samples")
anno_col <- merge(anno_col,data.frame(Samples=names(Teff_signature),Teff=Teff_signature),by="Samples")
anno_col <- merge(anno_col,data.frame(Samples=names(Treg_signature),Treg=Treg_signature),by="Samples")
anno_col <- merge(anno_col,data.frame(Samples=names(Myeloid_signature),Myeloid=Myeloid_signature),by="Samples")
anno_col <- merge(anno_col,data.frame(Samples=names(Treg2Teff_signature),Treg2Teff=Treg2Teff_signature),by="Samples")
rownames(anno_col) <- anno_col$Samples
anno_col <- anno_col[,c("Treg2Teff","Treg","Teff","Myeloid","ABRS","sub3","Tissues")]
anno_col <- anno_col[order(anno_col$sub3,anno_col$ABRS,anno_col$Myeloid,anno_col$Teff,anno_col$Treg,anno_col$Treg2Teff,decreasing = F),]
dds_fpkm_TA_hp <- fpkm_mt[rownames(anno_row),rownames(anno_col)]
pheatmap(dds_fpkm_TA_hp,annotation_row = anno_row,annotation_col = anno_col,scale = "row",
         cluster_rows = F,cluster_cols = F,show_colnames = F)
RNA_sub3_therapy_response <- list(TA=list(RP=TA_RP_signatures,
                                          vsAtezo=TA_atezo_signatures,
                                          vsSora=TA_Sora_signatures,
                                          hp=list(mtx=dds_fpkm_TA_hp,
                                                  anno_col=anno_col,
                                                  anno_row=anno_row)))
#save(RNA_sub3_therapy_response, file = "./data/processed/09_RNA_subtypes/RNA_sub3_therapy_response.Rdata")
rm(list = ls());gc()

##############
# 生存相关性
# TCGA数据验证
load("./data/processed/09_RNA_subtypes/LIHC/TCGA_LIHC_counts.Rdata")
assay(data,"raw_count") <- round(assay(data,"raw_count"))
data <- data[!(duplicated(sapply((strsplit(rownames(data),split="\\|")), "[", 1))),]
rownames(data) <- sapply((strsplit(rownames(data),split="\\|")), "[", 1)
#save(data,file="./data/processed/09_RNA_subtypes/LIHC/TCGA_LIHC_round_raw_count.Rdata")
LIHC_dds <- DESeqDataSet(data, design = ~ 1)
LIHC_dds@colData$shortLetterCode <- factor(LIHC_dds@colData$shortLetterCode,levels=c("NT","TP"))
LIHC_dds <- LIHC_dds[rowSums(counts(LIHC_dds)) > 1,]
dim(LIHC_dds)
LIHC_ntd <- normTransform(LIHC_dds)
LIHC_ntd_df <- as.data.frame(assay(LIHC_ntd))
# 计算Mad
madDt <- data.frame(genes=rownames(LIHC_ntd_df), Mads=MatrixGenerics::rowMads(as.matrix(LIHC_ntd_df)))
madDt <- madDt[order(madDt$Mads,decreasing = T),]
plot(madDt$Mads)
madDt_used <- madDt[1:3000,]
range(LIHC_ntd_df) # 没有负值
table(substring(colnames(LIHC_ntd_df),14,15))
mat_mad <- LIHC_ntd_df[madDt_used$genes,(substring(colnames(LIHC_ntd_df),14,15) %in% c("01"))]
# multi_nmf
# 服务器上运行，随机重复100次，取不同NMF随机数和特征基因
# data for multiple nmf
dt <- list(RNA=mat_mad)
n_feature <- list(RNA=2000:3000)
#save(dt, n_feature, file = "./data/processed/09_RNA_subtypes/LIHC/LIHC_data_for_multiple_nmf.Rdata")
rm(dt, n_feature)
rm(data)
#save.image(file = "./data/processed/09_RNA_subtypes/LIHC/before_nmf.Rdata")
# 本地运行1次
# RNA:3000
# 第一轮NMF
LIHC_NMF1 <- nmf(mat_mad,rank=2:6,nrun=50,seed=123, .options=list(parallel=F))
# 第二轮NMF
LIHC_NMF2 <- list()
for (j in 2:6) {
  LIHC_NMF2[[paste0("sub",j)]] <- nmf(mat_mad, rank=j, nrun=300, seed=123, .options=list(parallel=F))
};rm(j)
#save.image(file = "./data/processed/09_RNA_subtypes/LIHC/after_nmf.Rdata")
#load(file = "./data/processed/09_RNA_subtypes/LIHC/after_nmf.Rdata")
# 提取亚型信息
LIHC_subgroup <- data.frame(Samples=colnames(mat_mad))
for (k in names(LIHC_NMF2)) {
  tmp_sub <- data.frame(sub=predict(LIHC_NMF2[[k]]))
  tmp_sub$Samples <- rownames(tmp_sub)
  tmp_sub$sub <- as.character(tmp_sub$sub)
  colnames(tmp_sub) <- c(k, "Samples")
  LIHC_subgroup <- merge(LIHC_subgroup, tmp_sub, by="Samples")
  rm(tmp_sub)
};rm(k)
LIHC_subgroup$Tissues <- as.character(substring(LIHC_subgroup$Samples,14,15))
LIHC_subgroup$Tissues <- gsub("11","NAT",gsub("01","Tumor",LIHC_subgroup$Tissues))
LIHC_subgroup <- LIHC_subgroup[order(LIHC_subgroup$Tissues, 
                                     LIHC_subgroup$sub2,
                                     LIHC_subgroup$sub3,
                                     LIHC_subgroup$sub4,
                                     LIHC_subgroup$sub5,
                                     LIHC_subgroup$sub6,
                                     decreasing = F),]
LIHC_Expr_nmf <-list(NMF1=LIHC_NMF1, NMF2=LIHC_NMF2, subtype=LIHC_subgroup)
rm(LIHC_NMF1, LIHC_NMF2, LIHC_subgroup)
plot(LIHC_Expr_nmf$NMF1)
consensusmap(LIHC_Expr_nmf$NMF1)
plot(silhouette(LIHC_Expr_nmf$NMF2$sub3))
plot(silhouette(LIHC_Expr_nmf$NMF2$sub4))
# 分成3个亚型效果好
# PCA
data.frame(Samples=rownames(prcomp(data.frame(t(mat_mad)), scale. = TRUE) $x), 
           prcomp(data.frame(t(mat_mad)), scale. = TRUE) $x) %>%
  left_join(LIHC_Expr_nmf$subtype[,c("Samples","sub3")], by = "Samples") %>%
  ggplot(aes(x = PC1, y = PC2, col = sub3)) +
  stat_density_2d(geom = "polygon", aes(alpha = ..level.., fill = sub3))+
  geom_point(aes(col=sub3),size=0.5) +
  stat_ellipse(aes(group=sub3), level = 0.95, size = 0.2)
# 亚型特征
LIHC_fpkm <- as.data.frame(fpkm(LIHC_dds, robust = TRUE))
min(rowSums(LIHC_fpkm))
LIHC_fpkm <- log2(LIHC_fpkm+1)
range(LIHC_fpkm)
# 得到421x19501的表达矩阵
#save(LIHC_dds, LIHC_fpkm, LIHC_Expr_nmf, file = "./data/processed/09_RNA_subtypes/LIHC/LIHC_dds_fpkm_nmf.Rdata")
# gsva
h.all.v7.5.1.entrez <- read.gmt("./data/references/h.all.v7.5.1.entrez.gmt")
ssGeneset<-list()
for (i in unique(h.all.v7.5.1.entrez$term)) {
  ssGeneset[[i]] <- unlist(h.all.v7.5.1.entrez[h.all.v7.5.1.entrez$term == i,"gene"])
};rm(i)
ssfpkm <- LIHC_fpkm
ssfpkm$mean <- rowMeans(ssfpkm)
ssfpkm$SYMBOL <- rownames(ssfpkm)
IDchange <- bitr(geneID=ssfpkm$SYMBOL,fromType="SYMBOL",toType="ENTREZID",OrgDb="org.Hs.eg.db")
ssfpkm <- merge(ssfpkm,IDchange,by="SYMBOL")
ssfpkm <- ssfpkm[order(ssfpkm$mean,decreasing = T),]
ssfpkm <- ssfpkm[!duplicated(ssfpkm$ENTREZID),]
rownames(ssfpkm) <- ssfpkm$ENTREZID
ssfpkm <- ssfpkm[,(substring(colnames(ssfpkm),1,4) == "TCGA")]
gsva_matrix <- gsva(as.matrix(ssfpkm),ssGeneset,method='ssgsea',kcdf='Gaussian',abs.ranking=TRUE)
gsva_matrix <- as.data.frame(gsva_matrix)
anno_col <- LIHC_Expr_nmf$subtype[,c("Samples","sub3","sub4")]
rownames(anno_col) <- anno_col$Samples
anno_col <- anno_col[,-1]
anno_col <- anno_col[order(anno_col$sub3, anno_col$sub4),]
gsva_matrix <- gsva_matrix[,rownames(anno_col)]
pheatmap(gsva_matrix,scale = "row",annotation_col = anno_col,
         cluster_rows = T,cluster_cols = F,show_colnames = F)
# 1富集增殖通路，2富集免疫通路，3富集代谢通路
LIHC_subtype <- LIHC_Expr_nmf$subtype[,c("Samples","sub2","sub3","sub4","sub5")]
LIHC_subtype$sub3 <- gsub("1","Pf",gsub("2","Me",gsub("3","Mb",LIHC_subtype$sub3)))
LIHC_subtype$sub3 <- factor(LIHC_subtype$sub3,levels = c("Mb","Me","Pf"))
LIHC_gsva <- list(gsva=gsva_matrix, anno_col=anno_col)
# PCA
LIHC_sub3_pca <- prcomp(data.frame(t(mat_mad)), scale. = TRUE)
x_per <- round(summary(LIHC_sub3_pca)$importance[2, 1]*100, 1)
y_per <- round(summary(LIHC_sub3_pca)$importance[2, 2]*100, 1)
LIHC_sub3_pca_res <- data.frame(Samples=rownames(LIHC_sub3_pca$x),LIHC_sub3_pca$x)
LIHC_sub3_pca_res <- merge(LIHC_subtype[,c("Samples","sub3")], LIHC_sub3_pca_res, by = "Samples")
ggplot(LIHC_sub3_pca_res, aes(x = PC1, y = PC2, col = sub3)) +
  labs(fill="subs", col="subs")+
  stat_density_2d(geom = "polygon", aes(alpha = ..level.., fill = sub3))+
  geom_point(aes(col=sub3),size=0.5) +
  stat_ellipse(aes(group=sub3), level = 0.95, size = 0.2)
LIHC_sub3_pca_ls <- list(res=LIHC_sub3_pca, df=LIHC_sub3_pca_res, x=x_per, y=y_per)
#save(LIHC_subtype, LIHC_gsva, LIHC_sub3_pca_ls, file = "./data/processed/09_RNA_subtypes/LIHC/LIHC_subtype_gsva_pca.Rdata")
rm(list = ls());gc()

# 根据AHCC_PVTT中分型的特征基因进行k-means分型
# HCC_PVTT中RNA_sub3亚型的特征基因
load("./data/processed/09_RNA_subtypes/RNA_sub3_tme.Rdata")
dds_diff_Mb2Ie <- RNA_sub3_tme$degs$Mb_Ie$ashr
dds_diff_Mb2Ie <- subset(dds_diff_Mb2Ie, padj < 0.0000001 & abs(log2FoldChange) > 2.5)
dds_diff_Ie2Id <- RNA_sub3_tme$degs$Ie_Id$ashr
dds_diff_Ie2Id <- subset(dds_diff_Ie2Id, padj < 0.0000001 & abs(log2FoldChange) > 2.5)
dds_diff_Id2Mb <- RNA_sub3_tme$degs$Id_Mb$ashr
dds_diff_Id2Mb <- subset(dds_diff_Id2Mb, padj < 0.0000001 & abs(log2FoldChange) > 2.5)
dds_sub3_diff_genes <- unique(c(rownames(dds_diff_Mb2Ie),rownames(dds_diff_Ie2Id),rownames(dds_diff_Id2Mb)))
rm(dds_diff_Mb2Ie, dds_diff_Ie2Id, dds_diff_Id2Mb, RNA_sub3_tme)
# 原数据验证
load("./data/processed/02_tumor_states/data_for_nmf.Rdata")
ntd_df <- Expr_ls$mt
rm(Expr_mads, Expr_mads_used, Expr_nneg_ls, Expr_ls)
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
RNA_sub3$Tissues <- factor(RNA_sub3$Tissues, levels = c("PT","PVTT"))
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, omics_gsva, paired_smps)
all(dds_sub3_diff_genes %in% rownames(ntd_df))
# PCA
RNA_sub3_feature_pca <- prcomp(data.frame(t(ntd_df[dds_sub3_diff_genes,])), scale. = TRUE)
x_per <- round(summary(RNA_sub3_feature_pca)$importance[2, 1]*100, 1)
y_per <- round(summary(RNA_sub3_feature_pca)$importance[2, 2]*100, 1)
RNA_sub3_feature_pca_res <- data.frame(Samples=rownames(RNA_sub3_feature_pca$x),RNA_sub3_feature_pca$x)
RNA_sub3_feature_pca_res <- merge(RNA_sub3, RNA_sub3_feature_pca_res, all.y = T, by = "Samples")
RNA_sub3_feature_pca_res$sub3 <- as.character(RNA_sub3_feature_pca_res$sub3)
RNA_sub3_feature_pca_res[is.na(RNA_sub3_feature_pca_res$sub3),"sub3"] <- "NAT"
RNA_sub3_feature_pca_res$sub3 <- factor(RNA_sub3_feature_pca_res$sub3, levels = c("NAT","Mb","Ie","Id"))
ggplot(RNA_sub3_feature_pca_res, aes(x = PC1, y = PC2, col = sub3)) +
  labs(fill="subs", col="subs")+
  stat_density_2d(geom = "polygon", aes(alpha = ..level.., fill = sub3))+
  geom_point(aes(col=sub3),size=0.5) +
  stat_ellipse(aes(group=sub3), level = 0.95, size = 0.2)
RNA_sub3_feature_pca_ls <- list(res=RNA_sub3_feature_pca, df=RNA_sub3_feature_pca_res, x=x_per, y=y_per)
rm(RNA_sub3_feature_pca, x_per, y_per, RNA_sub3_feature_pca_res)
# 原数据k-means
RNA_geneset_kmeans <- ntd_df[dds_sub3_diff_genes,gsub("[0-9]","",colnames(ntd_df)) != "N"]
RNA_geneset_fit2 <- kmeans(scale(t(RNA_geneset_kmeans)), iter.max=10000, centers=3, nstart=12)
RNA_geneset_co_sub <- data.frame(Samples=names(RNA_geneset_fit2$cluster),PVTT_sub=RNA_geneset_fit2$cluster)
RNA_geneset_co_sub <- merge(RNA_geneset_co_sub,RNA_sub3,by="Samples")
rownames(RNA_geneset_co_sub) <- RNA_geneset_co_sub$Samples
RNA_geneset_co_sub$PVTT_sub <- factor(RNA_geneset_co_sub$PVTT_sub,levels = c("1","2","3"))
RNA_geneset_co_sub <- RNA_geneset_co_sub[order(RNA_geneset_co_sub$PVTT_sub,RNA_geneset_co_sub$sub3,RNA_geneset_co_sub$Tissues),]
xtabs(~ PVTT_sub + sub3, data = RNA_geneset_co_sub)
RNA_geneset_co_sub$PVTT_sub <- factor(gsub(1,"Id",gsub(2,"Mb",gsub(3,"Ie",RNA_geneset_co_sub$PVTT_sub))), levels = c("Mb","Ie","Id"))
# 匹配率：80.2%
# 以下面our_geneset_in_LIHC的基因进行我们数据的k-means，匹配率为90.9%，差1个样本
# LIHC数据k-means
load("./data/processed/09_RNA_subtypes/LIHC/before_nmf.Rdata")
rm(LIHC_dds, LIHC_ntd, madDt, madDt_used, mat_mad)
load("./data/processed/09_RNA_subtypes/LIHC/LIHC_subtype_gsva_pca.Rdata")
LIHC_sub3 <- LIHC_subtype[,c("Samples","sub3")]
rm(LIHC_subtype, LIHC_gsva, LIHC_sub3_pca_ls)
our_geneset_in_LIHC <- dds_sub3_diff_genes[dds_sub3_diff_genes %in% rownames(LIHC_ntd_df)]
LIHC_geneset_kmeans <- LIHC_ntd_df[our_geneset_in_LIHC,substring(colnames(LIHC_ntd_df),14,15) == "01"]
LIHC_geneset_fit2 <- kmeans(scale(t(LIHC_geneset_kmeans)), iter.max=10000, centers=3, nstart=12)
LIHC_geneset_co_sub <- data.frame(Samples=names(LIHC_geneset_fit2$cluster),PVTT_sub=LIHC_geneset_fit2$cluster)
LIHC_geneset_co_sub <- merge(LIHC_geneset_co_sub,LIHC_sub3,by="Samples")
LIHC_geneset_co_sub <- LIHC_geneset_co_sub[order(LIHC_geneset_co_sub$PVTT_sub,LIHC_geneset_co_sub$sub3),]
rownames(LIHC_geneset_co_sub) <- LIHC_geneset_co_sub$Samples
LIHC_geneset_co_sub$PVTT_sub <- factor(LIHC_geneset_co_sub$PVTT_sub, levels = c("1","2","3"))
xtabs(~ PVTT_sub + sub3, data = LIHC_geneset_co_sub)
LIHC_geneset_co_sub$PVTT_sub <- factor(gsub(1,"Mb",gsub(2,"Ie",gsub(3,"Id",LIHC_geneset_co_sub$PVTT_sub))), levels = c("Mb","Ie","Id"))
# 匹配率：51.5%
HCC_PVTT_kmeans <- list(dt=RNA_geneset_kmeans, 
                        fit2=RNA_geneset_fit2,
                        res=RNA_geneset_co_sub)
TCGA_LIHC_kmeans <- list(dt=LIHC_geneset_kmeans, 
                         fit2=LIHC_geneset_fit2,
                         res=LIHC_geneset_co_sub)
AHCC_LIHC_sub3_kmeans <- list(genes=dds_sub3_diff_genes,
                              pca=RNA_sub3_feature_pca_ls,
                              kmeans=list(AHCC=HCC_PVTT_kmeans,
                                          LIHC=TCGA_LIHC_kmeans))
#save(AHCC_LIHC_sub3_kmeans, file = "./data/processed/09_RNA_subtypes/AHCC_LIHC_sub3_kmeans.Rdata")
rm(list = ls());gc()

# 生存分析
source("./05_shared_library/survival_KM_coxph.R")
load("./data/processed/09_RNA_subtypes/AHCC_LIHC_sub3_kmeans.Rdata")
LIHC_sub3 <- AHCC_LIHC_sub3_kmeans$kmeans$LIHC$res
LIHC_sub3$sub3 <- gsub("Me","Ie",gsub("Pf","Id",LIHC_sub3$sub3))
LIHC_sub3$sub3 <- factor(LIHC_sub3$sub3, levels = c("Mb","Ie","Id"))
rm(AHCC_LIHC_sub3_kmeans)
# LIHC临床信息
load("./data/processed/09_RNA_subtypes/LIHC/TCGA_LIHC_round_raw_count.Rdata")
LIHC_clinical <- as.data.frame(colData(data))
rm(data)
LIHC_clinical_surv <- LIHC_clinical[,c("shortLetterCode","vital_status","days_to_last_follow_up","days_to_death")]
LIHC_clinical_surv <- LIHC_clinical_surv[LIHC_clinical_surv$shortLetterCode == "TP",]
table(LIHC_clinical_surv$vital_status)
LIHC_clinical_surv <- LIHC_clinical_surv[LIHC_clinical_surv$vital_status %in% c("Alive","Dead"),]
LIHC_clinical_surv$fustat <- NA
LIHC_clinical_surv$futime <- NA
for (i in 1:nrow(LIHC_clinical_surv)) {
  if(LIHC_clinical_surv[i,"vital_status"] == "Alive"){
    LIHC_clinical_surv[i,"fustat"] <- 0
    LIHC_clinical_surv[i,"futime"] <- LIHC_clinical_surv[i,"days_to_last_follow_up"]
  }else if(LIHC_clinical_surv[i,"vital_status"] == "Dead"){
    LIHC_clinical_surv[i,"fustat"] <- 1
    LIHC_clinical_surv[i,"futime"] <- LIHC_clinical_surv[i,"days_to_death"]
  }
};rm(i)
LIHC_clinical_surv$Samples <- rownames(LIHC_clinical_surv)
LIHC_clinical_surv <- merge(LIHC_sub3,LIHC_clinical_surv,by="Samples")
LIHC_clinical_surv <- LIHC_clinical_surv[,c("Samples","fustat","futime","PVTT_sub","sub3")]
LIHC_clinical_surv$futime <- LIHC_clinical_surv$futime / 30
iUniSurvival(idf=LIHC_clinical_surv,igroup = "sub3",ititle="LIHC-sub",n=0.5,iscox=F)
iUniSurvival(idf=LIHC_clinical_surv,igroup = "PVTT_sub",ititle="LIHC-PVTTsub",n=0.5,iscox=F)
#save(LIHC_clinical, LIHC_clinical_surv, file = "./data/processed/09_RNA_subtypes/LIHC_clinical_surv.Rdata")
rm(list = ls());gc()






#############
# 相关性网络分析
# RNA-TH(n=30), immune-TH(n=30), DNA/蛋白/磷酸化位点异质性(n=20)
# RNA-subtype(99), immune-type(99), TME(immune score, stromal score)(n=99), 驱动突变/突变特征(n=40)
# features: 9 clinical(Gender,Age,Volume,AFP,ALT,gGT,TB,Radiotherapy,Tissue), 
### 异质性
# RNA TH和immune TH这两个需要配对样本，单独分析
# RNA TH (n=30)
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, rsem_id_change, sample_tb, txi_rsem)
RNA_meta <- data.frame(Samples=colnames(fpkm_mt))
RNA_meta$Tissues <- gsub("Tumor","PT",gsub("P","PVTT", gsub("N","NAT", gsub("T","Tumor", gsub("[0-9]","", RNA_meta$Samples)))))
RNA_meta$Tissues <- factor(RNA_meta$Tissues, levels = c("NAT","PT","PVTT"))
RNA_meta$Cases <- gsub("[A-Z]", "", RNA_meta$Samples)
Tumor_paired <- names(which(table(subset(RNA_meta, Tissues != "NAT")[,"Cases"]) == 2))
Tumor_paired_meta <- subset(RNA_meta, Tissues != "NAT" & Cases %in% Tumor_paired)
Tumor_paired_meta <- Tumor_paired_meta[order(Tumor_paired_meta$Cases, Tumor_paired_meta$Tissues),]
dds_fpkm_TP_paired <- fpkm_mt[, Tumor_paired_meta$Samples]
dds_fpkm_TP_paired <- as.data.frame(scale(dds_fpkm_TP_paired)) # 对样本列进行scale和原数据的结果一致，fpkm数据进行过标准化处理
colMeans(dds_fpkm_TP_paired)
colSds(as.matrix(dds_fpkm_TP_paired))
RNA_TH <- data.frame()
for (i in unique(Tumor_paired_meta$Cases)) {
  tmp_cor <- cor.test(x=dds_fpkm_TP_paired[,paste0(i,"T")], 
                      y=dds_fpkm_TP_paired[,paste0(i,"P")],
                      method="spearman")
  tmp_p <- tmp_cor$p.value
  tmp_rho <- tmp_cor$estimate
  tmp_th <- 1 - tmp_rho
  RNA_TH <- rbind(RNA_TH, data.frame(Cases=i, pval=tmp_p, cor=tmp_rho, TH=tmp_th))
  rm(tmp_p, tmp_rho, tmp_th, tmp_cor)
};rm(i)
colnames(RNA_TH)[4] <- "RNA_TH"
rm(fpkm_mt, dds_fpkm_TP_paired, RNA_meta, Tumor_paired)
# DNA/蛋白/磷酸化位点 TH已有了 (n=20)
load("./data/processed/08_omics_TH/Omics_TH_corNet.Rdata")
DNA_p_pp_TH <- Omics_TH[,c("Cases","DNA_TH","protein_TH","phosphosite_TH")]
rm(Omics_TH, Omics_TH_corNet)
# immune TH (n=30)
load("./data/processed/06_immune_states/dds_fpkm_TILs.Rdata")
rm(CD45_correlation)
cell_score_for_TH <- subset(cell_score, Tissues != "NAT")
cell_score_for_TH <- cell_score_for_TH[,!(colnames(cell_score_for_TH) %in% c("Samples","Tissues","Cases"))]
immune_TH <- data.frame()
for (i in unique(Tumor_paired_meta$Cases)) {
  tmp_cor <- cor.test(x=unlist(cell_score_for_TH[paste0(i,"T"),]), 
                      y=unlist(cell_score_for_TH[paste0(i,"P"),]),
                      method="spearman")
  tmp_p <- tmp_cor$p.value
  tmp_rho <- tmp_cor$estimate
  tmp_TH <- 1 - tmp_rho
  immune_TH <- rbind(immune_TH, data.frame(Cases=i, pval=tmp_p, cor=tmp_rho, TH=tmp_TH))
  rm(tmp_p, tmp_rho, tmp_TH, tmp_cor)
};rm(i)
colnames(immune_TH)[4] <- "immune_TH"
rm(cell_score_for_TH, cell_score, Tumor_paired_meta)
### 驱动突变/突变特征
load("./data/processed/04_mutational_signature/mutation_sub3_cor.Rdata")
rm(mutation_sub3_cor)
###
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
RNA_sub3$Tissues <- factor(RNA_sub3$Tissues, levels = c("PT","PVTT"))
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, omics_gsva, paired_smps)
load("./data/processed/06_immune_states/immune_hot_cold.Rdata")
rm(immune_keep_trans, cell_score_for_kmeans)
load("./data/processed/06_immune_states/estimate/omics_expr_estimate.Rdata")
RNA_estimate <- omics_expr_estimate$RNA
RNA_estimate <- RNA_estimate[gsub("[0-9]","",rownames(RNA_estimate)) != "N",]
RNA_estimate$Samples <- rownames(RNA_estimate)
rm(omics_expr_estimate)
### 临床信息
load("./data/clinical/clinical_info.Rdata")
colnames(clinical)[1] <- "Cases"
# HCV,BCLC.stage,TNM.Stage,Tumor.number,Portal.vein.tumor.thrombus,Bile.duct.thrombus,Hepatic.venous.thrombus,Vena.cava.thrombus,TACE,分组有一组少于5个样
clinical_info <- clinical[,c(1,24,22,3:6,10,16,17:20,11,21)] 
colnames(clinical_info)
colnames(clinical_info)[c(2,3,7:14)] <- c("futime","fustat","cirrhosis","Volume","MVI","AFP","ALT","gGT","TB","encapsulation")
clinical_info$Gender <- factor(clinical_info$Gender, levels = c("female","male"))
clinical_info$HBsAg <- factor(clinical_info$HBsAg, levels = c("-","+"))
clinical_info$cirrhosis <- factor(clinical_info$cirrhosis, levels = c("No","Yes"))
clinical_info$MVI <- factor(clinical_info$MVI, levels = c("M0","M1","M2"))
clinical_info$AFP <- factor(gsub("FALSE","low",gsub("TRUE","high",as.character(as.numeric(gsub(">","",clinical_info$AFP)) > 800))), levels = c("low","high"))
clinical_info$encapsulation <- factor(gsub("1","Yes",gsub("0","No",gsub("2","1",clinical_info$encapsulation))), levels = c("No","Yes"))
clinical_info$Radiotherapy <- factor(clinical_info$Radiotherapy, levels = c("-","+"))
### merge
sum(clinical_info$Cases %in% immune_state$Cases)
data_for_cornet1 <- merge(clinical_info, DNA_p_pp_TH, all=T, by="Cases") %>%
  merge(RNA_TH[,c("Cases","RNA_TH")], all=T, by="Cases") %>%
  merge(immune_TH[,c("Cases","immune_TH")], all=T, by="Cases") 
data_for_cornet2 <- merge(immune_state[,c("Samples","states")], 
                          RNA_estimate[,c("Samples","StromalScore","ImmuneScore")], all=T, by="Samples") %>%
  merge(RNA_sub3[,c("Samples","sub3")], all=T, by="Samples") %>%
  merge(mutation_data_for_fisher[,c(1,5:ncol(mutation_data_for_fisher))], all=T, by="Samples") 
data_for_cornet2$Cases <- gsub("[A-Z]","",data_for_cornet2$Samples)
data_for_cornet <- merge(data_for_cornet1, data_for_cornet2, all.y=T, by="Cases")
rm(data_for_cornet1, data_for_cornet2)
data_for_cornet$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("T","Tumor",gsub("[0-9]","",data_for_cornet$Samples))))
data_for_cornet$Tissues <- factor(data_for_cornet$Tissues, levels = c("PT","PVTT"))
data_for_cornet <- data_for_cornet[,c(21,1,ncol(data_for_cornet),2:20,22:(ncol(data_for_cornet) - 1))]
data_for_cornet$
rm(clinical_info, DNA_p_pp_TH, RNA_TH, immune_TH, immune_state, RNA_estimate, RNA_sub3, mutation_data_for_fisher)


# 这个地方报错，因为肝硬化阳性太少，DNA等20个患者都是阴性，不能分组
### correlation
source("./05_shared_library/iCorrelationNekwork.R")
colnames(data_for_cornet)
cornet_case_cor <- iCorrelation(subset(data_for_cornet, !duplicated(Cases) & !is.na(Cases))[,c(6:22)], 
                                   c1=c(1:16), c2="others")



n=subset(data_for_cornet, !duplicated(Cases) & !is.na(Cases));cor.test(n$Volume, n$gGT)
sum(!is.na(n$DNA_TH))
# clinical and TH correlation network (140 patients, DNA TH 20, RNA TH 93)
rm(n)
# Student’s t-test of the linear regression coefficient的p值与cor.test的Pearson检验p值(数值型)一样
coeftest(lm(Volume ~ gGT, data=data_for_cornet))
summary(lm(Volume ~ gGT, data=data_for_cornet))
colnames(data_for_cornet)
cornet_tumor_cor <- iCorrelation(subset(data_for_cornet, Tissues == "PT")[,c(6:ncol(data_for_cornet))], 
                                 c1=c(1:(ncol(data_for_cornet) - 1)), c2="others")
n=subset(data_for_cornet, Tissues == "PT" & !is.na(sub3));cor.test(n$Volume, n$gGT)
# Tumor correlation network (122 patients)
rm(n)
colnames(data_for_cornet)
cornet_pvtt_cor <- iCorrelation(subset(data_for_cornet, Tissues == "PVTT")[,c(6:ncol(data_for_cornet))], 
                                 c1=c(1:(ncol(data_for_cornet) - 1)), c2="others")
n=subset(data_for_cornet, Tissues == "PVTT" & !is.na(sub3));cor.test(n$Volume, n$gGT)
# PVTT correlation network (111 patients)
rm(n)
# PvsT (93 patients)
# x是Tumor, y是PVTT
cornat_tumor_dt <- subset(data_for_cornet, Tissues == "PT")[,c(2,23:ncol(data_for_cornet))]
cornat_pvtt_dt <- subset(data_for_cornet, Tissues == "PVTT")[,c(2,23:ncol(data_for_cornet))]
cornat_pvst_dt <- merge(cornat_tumor_dt, cornat_pvtt_dt, by='Cases')
rm(cornat_tumor_dt, cornat_pvtt_dt)
colnames(cornat_pvst_dt)
cornet_pvst_cor <- iCorrelation(cornat_pvst_dt, c1=c(2:(ncol(cornat_pvst_dt) - 1)), c2="others")
cornet_pvst_cor <- subset(cornet_pvst_cor, sapply(strsplit(x, split="\\."), "[", 2) != 
                            sapply(strsplit(y, split="\\."), "[", 2))
cornet_pvst_cor$x <- gsub("\\.x","",cornet_pvst_cor$x)
cornet_pvst_cor$y <- gsub("\\.y","",cornet_pvst_cor$y)
cor.test(cornat_pvst_dt$StromalScore.x, cornat_pvst_dt$ImmuneScore.y)
rm(cornat_pvst_dt)
### 合并
subset(cornet_case_cor, x == "DNA_TH" & y == "RNA_TH")
cases_paired_term <- union(cornet_case_cor$x, cornet_case_cor$y)
cornet_cor <- rbind(data.frame(data="Cases",cornet_case_cor), 
                    data.frame(data="TvsP",cornet_pvst_cor), 
                    data.frame(data="PT",subset(cornet_tumor_cor, !((x %in% cases_paired_term) & (y %in% cases_paired_term)))),
                    data.frame(data="PVTT",subset(cornet_pvtt_cor, !((x %in% cases_paired_term) & (y %in% cases_paired_term)))))
rm(cases_paired_term, cornet_case_cor, cornet_tumor_cor, cornet_pvtt_cor, cornet_pvst_cor)
union(cornet_cor$x, cornet_cor$y) %>% length()
subset(cornet_cor, pval < 0.05) %>% nrow()
subset(cornet_cor, pval < 0.05 & !(x %in% c("ALT","gGT","TB")) & !(y %in% c("ALT","gGT","TB"))) %>% nrow()
rm(iCorrelation, iCircosNet)
### 生存分析
source("./05_shared_library/survival_coxph.R")
source("./05_shared_library/survival_KM_coxph.R")
# cases
survival_cases_dt <- subset(data_for_cornet, !duplicated(Cases) & !is.na(Cases))[,c(2,4:22)]
cases_survival <- my_survival(survival_cases_dt,n=0.485,multi=4) 
cases_survival <- as.data.frame(t(sapply(cases_survival$cut$results, function(x){rbind(unlist(x))})))
colnames(cases_survival) <- c("p.val","HR","up95","low95")
cases_survival$term <- rownames(cases_survival)
# tumor
survival_tumor_dt <- subset(data_for_cornet, Tissues == "PT")[,c(2,4,5,23:ncol(data_for_cornet))]
tumor_survival <- my_survival(survival_tumor_dt,n=0.485,multi=4) 
tumor_survival <- as.data.frame(t(sapply(tumor_survival$cut$results, function(x){rbind(unlist(x))})))
colnames(tumor_survival) <- c("p.val","HR","up95","low95")
tumor_survival$term <- rownames(tumor_survival)
# pvtt
survival_pvtt_dt <- subset(data_for_cornet, Tissues == "PVTT")[,c(2,4,5,23:ncol(data_for_cornet))]
pvtt_survival <- my_survival(survival_pvtt_dt,n=0.485,multi=4) 
pvtt_survival <- as.data.frame(t(sapply(pvtt_survival$cut$results, function(x){rbind(unlist(x))})))
colnames(pvtt_survival) <- c("p.val","HR","up95","low95")
pvtt_survival$term <- rownames(pvtt_survival)
##
rm(iUniSurvival, my_survival)
### 合并
cornet_survival <- rbind(data.frame(data="Cases",cases_survival), 
                         data.frame(data="PT",tumor_survival),
                         data.frame(data="PVTT",pvtt_survival))
cornet_survival <- cornet_survival[,c("term","data","p.val","HR","up95","low95")]
rm(survival_cases_dt, survival_tumor_dt, survival_pvtt_dt, cases_survival, tumor_survival, pvtt_survival)
AHCC_Correlation_Network <- list(dt=data_for_cornet, cornet=cornet_cor, survival=cornet_survival)
#save(AHCC_Correlation_Network, file = "./data/processed/09_RNA_subtypes/Correlation_Network.Rdata")
rm(list = ls());gc()


























