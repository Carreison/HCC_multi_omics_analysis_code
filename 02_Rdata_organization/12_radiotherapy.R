
# 放疗对肿瘤状态的调节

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
library(KSEAapp)

# 放疗与不放疗样本间亚型的分布
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
RNA_sub3$Tissues <- factor(RNA_sub3$Tissues, levels = c("PT","PVTT"))
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, omics_gsva, paired_smps)
load("./data/clinical/clinical_clean_PTN.Rdata")
RNA_sub3 <- merge(RNA_sub3, clinical_clean_PTN[,c("Samples","Radiotherapy")], by="Samples")
RNA_sub3$Radiotherapy <- factor(gsub("\\-", "No", gsub("\\+", "Yes", RNA_sub3$Radiotherapy)), levels = c("No", "Yes"))
rm(clinical_clean_PTN)
xtabs(~sub3 + Radiotherapy, data = subset(RNA_sub3, Tissues == "PT"))
xtabs(~sub3 + Radiotherapy, data = subset(RNA_sub3, Tissues == "PVTT"))
RNA_sub3_RT_tab <- list()
for (i in c("PT","PVTT","all")) {
  tmp_ts <- i
  if(i == "all"){ tmp_ts <- c("PT","PVTT") }
  tmp_dt <- subset(RNA_sub3, Tissues %in% tmp_ts)
  tmp_tab <- xtabs(~sub3 + Radiotherapy, data = tmp_dt)
  tmp_fisher <- fisher.test(tmp_tab)
  tmp_plot <- as.data.frame(tmp_tab)
  tmp_plot$Radiotherapy <- factor(tmp_plot$Radiotherapy,levels=c("No","Yes"))
  tmp_plot$Number <- tmp_plot$Freq
  for (j in c("No","Yes")) {
    tmp_plot[tmp_plot$Radiotherapy == j,'Freq'] <- 
      tmp_plot[tmp_plot$Radiotherapy == j,'Number'] / 
      sum(tmp_plot[tmp_plot$Radiotherapy == j,'Number']) * 100
  };rm(j)
  RNA_sub3_RT_tab[[i]][["tb"]] <- tmp_plot
  RNA_sub3_RT_tab[[i]][["fisher"]] <- tmp_fisher
  rm(tmp_ts, tmp_dt, tmp_tab, tmp_fisher, tmp_plot)
};rm(i)
#save(RNA_sub3_RT_tab, file = "./data/processed/12_radiotherapy/RNA_sub3_RT_tab.Rdata")
rm(list = ls());gc()

#############
# 放疗与不放疗样本间肿瘤冷热状态的差异
load("./data/processed/06_immune_states/immune_hot_cold.Rdata")
rm(cell_score_for_kmeans, immune_keep_trans)
load("./data/clinical/clinical_clean_PTN.Rdata")
immune_state_RT <- merge(immune_state, clinical_clean_PTN[,c("Samples", "Radiotherapy")], by="Samples")
immune_state_RT$Radiotherapy <- factor(gsub("\\-", "No", gsub("\\+", "Yes", immune_state_RT$Radiotherapy)), levels = c("No", "Yes"))
rm(immune_state, clinical_clean_PTN)
immune_state_RT_tab <- xtabs(~states + Radiotherapy, data = immune_state_RT)
immune_state_RT_fisher <- fisher.test(immune_state_RT_tab)
immune_state_RT_plot <- as.data.frame(immune_state_RT_tab)
immune_state_RT_plot$Radiotherapy <- factor(immune_state_RT_plot$Radiotherapy,levels=c("No","Yes"))
immune_state_RT_plot$Number <- immune_state_RT_plot$Freq
for (j in c("No","Yes")) {
  immune_state_RT_plot[immune_state_RT_plot$Radiotherapy == j,'Freq'] <- 
    immune_state_RT_plot[immune_state_RT_plot$Radiotherapy == j,'Number'] / 
    sum(immune_state_RT_plot[immune_state_RT_plot$Radiotherapy == j,'Number']) * 100
};rm(j)
immune_state_RT_plot$states <- factor(immune_state_RT_plot$states, levels = c("hot","cold"))
immune_state_RT_ls <- list(dt=immune_state_RT, 
                           tb=immune_state_RT_tab,
                           fisher=immune_state_RT_fisher,
                           pt=immune_state_RT_plot)
#save(immune_state_RT_ls, file = "./data/processed/12_radiotherapy/immune_state_RT_ls.Rdata")
rm(list = ls());gc()

############
# pvtt比tumor对放疗更敏感，分开分析
# 放疗相关通路gsea/ksea
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds_fpkm, fpkm_bt, fpkm_mt, rsem_id_change, sample_tb, txi_rsem, pca_res_bt, pca_res_mt, pca_res_raw)
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/clean_LPST_data.Rdata")
rm(LPST_human_idt, LPST_human_qnt_fusion, LPST_id_change_new)
load("./data/processed/01_tidy_data/phosphoprotein.Rdata")
# DESeq2
dds_RT <- list()
for (i in c("NAT","PT","PVTT")) {
  dds_pa <- dds[,dds$Tissues == i]
  dds_pa$Batches <- factor(dds_pa$Batches)
  dds_pa$Cases <- factor(dds_pa$Cases)
  dds_pa$Tissues <- factor(dds_pa$Tissues)
  dds_pa$Radiotherapy <- factor(gsub("\\-", "No", gsub("\\+", "Yes", dds_pa$Radiotherapy)), levels = c("No", "Yes"))
  design(dds_pa) <- ~ Batches + perc.MT + Radiotherapy
  dds_pa <- DESeq(dds_pa,parallel=F)
  plotDispEsts(dds_pa)
  resultsNames(dds_pa)
  dds_RT_res <- results(dds_pa, contrast=c("Radiotherapy","Yes","No"), alpha=0.05)
  DESeq2::plotMA(dds_RT_res, alpha=0.05, main="raw")
  dds_RT_resAshr <- lfcShrink(dds_pa, res=dds_RT_res, type="ashr") # ashr, normal, apeglm
  DESeq2::plotMA(dds_RT_resAshr, alpha=0.05, main="ashr")
  dds_RT_resAshr_df <- as.data.frame(dds_RT_resAshr)
  dds_RT_resAshr_df <- dds_RT_resAshr_df[order(dds_RT_resAshr_df$padj, decreasing = F),]
  colnames(dds_RT_resAshr_df) <- c("AveExpr","logFC","lfcSE","P.Value","adj.P.Val")
  dds_RT[[i]][["dds"]] <- dds_pa
  dds_RT[[i]][["res"]] <- dds_RT_res
  dds_RT[[i]][["ashr"]] <- dds_RT_resAshr
  dds_RT[[i]][["degs"]] <- dds_RT_resAshr_df
  rm(dds_pa, dds_RT_res, dds_RT_resAshr, dds_RT_resAshr_df)
};rm(i)
rm(dds)
# limma
source("./05_shared_library/ilimma2.R")
all(colnames(LQ_human_qnt) == colnames(LPST_human_qnt))
all(colnames(phosphoprotein) == colnames(LPST_human_qnt))
load("./data/clinical/clinical_clean_PTN.Rdata")
rownames(clinical_clean_PTN) <- clinical_clean_PTN$Samples
clinical_clean_PTN$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",clinical_clean_PTN$Samples)))))
LQ_RT_anno <- clinical_clean_PTN[colnames(LQ_human_qnt),c("Samples","Tissues","Radiotherapy")]
LQ_RT_anno$Radiotherapy <- factor(gsub("\\-", "No", gsub("\\+", "Yes", LQ_RT_anno$Radiotherapy)), levels = c("No", "Yes"))
LQ_RT_anno$Tissues <- factor(LQ_RT_anno$Tissues, levels = c("NAT","PT","PVTT"))
rownames(LQ_RT_anno) <- LQ_RT_anno$Samples
Expr_for_limma <- list(protein=LQ_human_qnt, 
                       phosphosite=LPST_human_qnt, 
                       phosphoprotein=phosphoprotein)
rm(LQ_human_qnt, LPST_human_qnt, phosphoprotein)
Expr_RT_limma_res <- list()
for (i in names(Expr_for_limma)) {
  tmp_dt <- Expr_for_limma[[i]]
  for (j in c("NAT","PT","PVTT")) {
    tmp_dt_ts <- tmp_dt[,gsub("[0-9]","",colnames(tmp_dt)) == substring(j,1,1)]
    tmp_anno <- LQ_RT_anno[colnames(tmp_dt_ts),]
    tmp_limma <- ilimma(tmp_dt_ts, tmp_anno, "Radiotherapy", lst=c("Yes-No"), ipaired=NULL)
    tmp_limma <- tmp_limma$limma_t$`Yes-No`
    Expr_RT_limma_res[[i]][[j]] <- tmp_limma
    rm(tmp_dt_ts, tmp_anno, tmp_limma)
  };rm(j)
  rm(tmp_dt)
};rm(i)
rm(ilimma, Expr_for_limma)
expr_RT_DEGs_ls <- list(RNA=dds_RT, 
                        protein=Expr_RT_limma_res$protein,
                        phosphosite=Expr_RT_limma_res$phosphosite,
                        phosphoprotein=Expr_RT_limma_res$phosphoprotein)
rm(dds_RT, Expr_RT_limma_res)
# GSEA/KSEA
h.all.v7.5.1.entrez <- read.gmt("./data/references/h.all.v7.5.1.entrez.gmt")
expr_RT_gsea_ksea <- list()
for (i in names(expr_RT_DEGs_ls)) {
  tmp_dt <- expr_RT_DEGs_ls[[i]]
  for (j in names(tmp_dt)) {
    if(i == "RNA"){
      tmp_dt_ts <- tmp_dt[[j]]$degs
    } else{
      tmp_dt_ts <- tmp_dt[[j]]
    }
    tmp_dt_ts$gene <- rownames(tmp_dt_ts)
    ## GSEA/KSEA
    if(i == "phosphosite"){
      tmp_FC <- data.frame(Sites=tmp_dt_ts$gene,logFC=tmp_dt_ts$logFC)
      tmp_FC$Protein <- "NULL"
      tmp_FC$Peptide <- "NULL"
      tmp_FC$p <- "NULL"
      tmp_FC$`Residue.Both` <- sapply(strsplit(tmp_FC$Sites, split="_"), function(x){x[2]})
      tmp_FC$`Gene` <- sapply(strsplit(tmp_FC$Sites, split="_"), function(x){x[1]})
      tmp_FC$FC <- tmp_FC$logFC
      tmp_FC <- tmp_FC[,c("Protein","Gene","Peptide","Residue.Both","p","FC")]
      tmp_FC$FC <- 2^(tmp_FC$FC)
      tmp_KS_table <- KSEA.KS_table(KSData, tmp_FC, NetworKIN=TRUE, NetworKIN.cutoff=5)
      tmp_scores <- KSEA.Scores(KSData, tmp_FC, NetworKIN=TRUE, NetworKIN.cutoff=5)
      expr_RT_gsea_ksea[[i]][[j]][["KS_table"]] <- tmp_KS_table
      expr_RT_gsea_ksea[[i]][[j]][["scores"]] <- tmp_scores
      rm(tmp_FC, tmp_KS_table, tmp_scores)
    }else{
      tmp_FC <- as.data.frame(tmp_dt_ts) %>% transform(SYMBOL=rownames(.))
      tmp_FC <- tmp_FC[,c("SYMBOL", "logFC")]
      IDchange <- bitr(geneID=tmp_FC$SYMBOL,
                       fromType="SYMBOL",
                       toType="ENTREZID",
                       OrgDb="org.Hs.eg.db")
      tmp_FC <- merge(tmp_FC,IDchange,by="SYMBOL")
      tmp_FC <- tmp_FC[!is.na(tmp_FC$SYMBOL),]
      tmp_FC <- tmp_FC[!is.na(tmp_FC$logFC),]
      tmp_FC <- tmp_FC[!is.na(tmp_FC$ENTREZID),]
      tmp_FC <- tmp_FC[order(tmp_FC$logFC,decreasing = T),]
      tmp_FC <- tmp_FC[!duplicated(tmp_FC$ENTREZID),]
      geneList <- tmp_FC$logFC
      names(geneList) <- tmp_FC$ENTREZID
      tmp_gsea <- GSEA(geneList, TERM2GENE=h.all.v7.5.1.entrez, seed = T)
      expr_RT_gsea_ksea[[i]][[j]] <- tmp_gsea
      rm(tmp_FC,IDchange,geneList,tmp_gsea)
    }
    rm(tmp_dt_ts)
  };rm(j)
  rm(tmp_dt)
};rm(i)
##
#save(expr_RT_DEGs_ls, expr_RT_gsea_ksea, file = "./data/processed/12_radiotherapy/expr_RT_DEGs_GSEA_KSEA.Rdata")
rm(list = ls());gc()

##############
# gsva
source("./05_shared_library/Kruskal_wilcox_test.R")
load("./data/processed/07_omics_integration/mutation_driver_expr_gsva.Rdata")
load("./data/clinical/clinical_clean_PTN.Rdata")
all(mutation_driver_expr_gsva$gsva$RNA$Samples %in% clinical_clean_PTN$Samples)
all(mutation_driver_expr_gsva$gsva$protein$Samples %in% clinical_clean_PTN$Samples)
clinical_clean_PTN$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",clinical_clean_PTN$Samples)))))
clinical_clean_RT <- clinical_clean_PTN[,c("Samples","Tissues","Radiotherapy")]
clinical_clean_RT$Radiotherapy <- factor(gsub("\\-", "No", gsub("\\+", "Yes", clinical_clean_RT$Radiotherapy)), levels = c("No", "Yes"))
rownames(clinical_clean_RT) <- clinical_clean_RT$Samples
rm(clinical_clean_PTN)
expr_gsva_RT_diff <- list()
for (i in names(mutation_driver_expr_gsva$gsva)) {
  tmp_gsva <- mutation_driver_expr_gsva$gsva[[i]]
  tmp_gsva <- tmp_gsva[,!(colnames(tmp_gsva) %in% c("Samples","Tissues","Cases"))]
  tmp_gsva <- as.data.frame(t(tmp_gsva))
  for (j in c("NAT","PT","PVTT")) {
    tmp_gsva_ts <- tmp_gsva[,gsub("[0-9]","",colnames(tmp_gsva)) == substring(j,1,1)]
    tmp_anno <- clinical_clean_RT[colnames(tmp_gsva_ts),]
    tmp_diff <- kruskal_wilcox_test(tmp_gsva_ts, tmp_anno, "Radiotherapy", wlst=list(c("Yes","No")))
    tmp_diff <- tmp_diff$wilcox
    tmp_diff <- tmp_diff[order(tmp_diff$`adj.P.Val`, decreasing = F),]
    expr_gsva_RT_diff[[i]][[j]][["gsva"]] <- tmp_gsva_ts
    expr_gsva_RT_diff[[i]][[j]][["diff"]] <- tmp_diff
    rm(tmp_gsva_ts, tmp_diff, tmp_anno)
  };rm(j)
  rm(tmp_gsva)
};rm(i)
rm(mutation_driver_expr_gsva, kruskal_wilcox_test, clinical_clean_RT)
#save(expr_gsva_RT_diff, file = "./data/processed/12_radiotherapy/expr_gsva_RT_diff.Rdata")
rm(list = ls());gc()

###############
# 放疗对肿瘤微环境的影响(xcell)
source("./05_shared_library/Kruskal_wilcox_test.R")
load("./data/processed/06_immune_states/xCell/dds_fpkm_xcell_ls.Rdata")
fpkm_xcell <- dds_fpkm_xcell_ls$xcell[dds_fpkm_xcell_ls$family$xcell,]
rm(dds_fpkm_xcell_ls)
load("./data/clinical/clinical_clean_PTN.Rdata")
all(colnames(fpkm_xcell) %in% clinical_clean_PTN$Samples)
clinical_clean_PTN$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",clinical_clean_PTN$Samples)))))
clinical_clean_RT <- clinical_clean_PTN[,c("Samples","Tissues","Radiotherapy")]
clinical_clean_RT$Radiotherapy <- factor(gsub("\\-", "No", gsub("\\+", "Yes", clinical_clean_RT$Radiotherapy)), levels = c("No", "Yes"))
rownames(clinical_clean_RT) <- clinical_clean_RT$Samples
rm(clinical_clean_PTN)
fpkm_xcell_RT_diff <- list(xcell=fpkm_xcell, anno=clinical_clean_RT)
for (i in c("NAT","PT","PVTT")) {
  tmp_dt <- fpkm_xcell[,gsub("[0-9]","",colnames(fpkm_xcell)) == substring(i,1,1)]
  tmp_anno <- clinical_clean_RT[colnames(tmp_dt),]
  tmp_diff <- kruskal_wilcox_test(tmp_dt, tmp_anno, "Radiotherapy", wlst=list(c("Yes","No")))
  tmp_diff <- tmp_diff$wilcox
  tmp_diff <- tmp_diff[order(tmp_diff$`adj.P.Val`, decreasing = F),]
  fpkm_xcell_RT_diff[["diff"]][[i]] <- tmp_diff
  rm(tmp_dt,tmp_anno,tmp_diff)
};rm(i)
#save(fpkm_xcell_RT_diff, file = "./data/processed/12_radiotherapy/fpkm_xcell_RT_diff.Rdata")
rm(list = ls());gc()

# 放疗对免疫治疗响应的影响
load("./data/processed/09_RNA_subtypes/RNA_sub3_therapy_response.Rdata")
TA_signature <- RNA_sub3_therapy_response$TA$hp$anno_col
TA_signature$Samples <- rownames(TA_signature)
TA_signature_2 <- RNA_sub3_therapy_response$TA$hp$mtx[c("CD274","GPC3","AFP","KDR"),]
TA_signature_2 <- as.data.frame(t(TA_signature_2))
TA_signature_2$Samples <- rownames(TA_signature_2)
TA_signature <- merge(TA_signature, TA_signature_2, by="Samples")
rm(TA_signature_2)
load("./data/clinical/clinical_clean_PTN.Rdata")
TA_signature_RT <- merge(TA_signature, clinical_clean_PTN[,c("Samples","Radiotherapy")], by="Samples")
TA_signature_RT$Radiotherapy <- factor(gsub("\\-", "No", gsub("\\+", "Yes", TA_signature_RT$Radiotherapy)), levels = c("No", "Yes"))
TA_signature_RT <- TA_signature_RT[order(TA_signature_RT$Tissues, TA_signature_RT$sub3),]
TA_signature_RT <- TA_signature_RT[,c(1,7,8,13,2:6,9:12)]
rm(clinical_clean_PTN)
ggplot(subset(TA_signature_RT, Tissues != "NAT"), aes(x=Radiotherapy, y=ABRS))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("Yes","No")))+
  facet_grid(. ~ Tissues)
# PVTT的Teff，Treg，ABRS都显著上升
#save(TA_signature_RT, file = "./data/processed/12_radiotherapy/TA_signature_RT.Rdata")
rm(list = ls());gc()

