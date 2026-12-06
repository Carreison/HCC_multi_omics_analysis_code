# 分析内因和外因对肝癌状态的调节

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(maftools)
#library(WGCNA)
library(MatrixGenerics)
library(tidyr)
library(clusterProfiler)
library(GSVA)
library(limma)
library(DESeq2) 
library(KSEAapp)
library(pheatmap)
library(ggplot2)
library(ggpubr)
library(ggrepel)

######
# 驱动突变在Tumor和PVTT中引起的变化差异
source("./05_shared_library/ilimma2.R")
h.all.v7.5.1.entrez <- read.gmt("./data/references/h.all.v7.5.1.entrez.gmt")
# 整理数据
load("./data/processed/04_mutational_signature/HCC_PVTT_wes.Rdata")
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds_fpkm, fpkm_bt, fpkm_mt, pca_res_bt, pca_res_mt, pca_res_raw, rsem_id_change, sample_tb, txi_rsem)
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/clean_LPST_data.Rdata")
rm(LPST_human_idt, LPST_human_qnt_fusion, LPST_id_change_new)
load("./data/processed/01_tidy_data/phosphoprotein.Rdata")
###
driver_mutation <- HCC_PVTT_wes$mutation$driver
for (i in colnames(driver_mutation)) {
  driver_mutation[driver_mutation[,i] == "0",i] <- ""
  driver_mutation[driver_mutation[,i] != "",i] <- "mutant"
  driver_mutation[driver_mutation[,i] == "",i] <- "wildtype"
};rm(i)
driver_mutation <- as.data.frame(t(driver_mutation))
driver_mutation$Samples <- rownames(driver_mutation)
driver_mutation <- merge(HCC_PVTT_wes$mutation$TMB, driver_mutation, all=T, by="Samples")
rownames(driver_mutation) <- driver_mutation$Samples
driver_mutation$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",rownames(driver_mutation))))))
driver_mutation$Tissues <- factor(driver_mutation$Tissues, levels = c("NAT","PT","PVTT"))
driver_mutation <- driver_mutation[,c("Samples","Tissues","TP53","CTNNB1","RB1","ARID1A","MCM3","APBB3")]
###
omics_expr <- list(RNA=dds,
                   protein=LQ_human_qnt, 
                   phosphosite=LPST_human_qnt,
                   phosphoprotein=phosphoprotein)
rm(dds, LQ_human_qnt, LPST_human_qnt, phosphoprotein)
omics_mutant_degs <- list()
for (i in names(omics_expr)) {
  tmp_expr <- omics_expr[[i]]
  co_samples <- intersect(colnames(tmp_expr),rownames(driver_mutation))
  tmp_expr <- tmp_expr[,co_samples]
  tmp_anno <- driver_mutation[co_samples,]
  for (j in c("PT","PVTT")) {
    tmp_anno_j <- subset(tmp_anno, Tissues == j)
    for (k in c("TP53","CTNNB1","RB1")) {
      tmp_expr_j <- tmp_expr[, rownames(tmp_anno_j)]
      if(i == "RNA"){
        tmp_expr_j$mutation <- factor(tmp_anno_j[,k], levels = c("wildtype","mutant"))
        tmp_expr_j$Batches <- factor(tmp_expr_j$Batches)
        design(tmp_expr_j) <- ~Batches+mutation
        tmp_expr_j <- DESeq(tmp_expr_j,parallel=F)
        tmp_res <- results(tmp_expr_j, contrast=c("mutation","mutant","wildtype"), alpha=0.05)
        print(DESeq2::plotMA(tmp_res, alpha=0.05, main="raw"))
        tmp_resAshr <- lfcShrink(tmp_expr_j, res=tmp_res, type="ashr") # ashr, normal, apeglm
        print(DESeq2::plotMA(tmp_resAshr, alpha=0.05, main="ashr"))
        tmp_resAshr_df <- as.data.frame(tmp_resAshr)
        tmp_resAshr_df$gene <- rownames(tmp_resAshr_df)
        tmp_resAshr_df <- tmp_resAshr_df[,c("gene","baseMean","log2FoldChange","pvalue","padj")]
        colnames(tmp_resAshr_df) <- c("gene","AveExpr","logFC","pvalue","padj")
        omics_mutant_degs[[i]][[j]][[k]][["res"]] <- tmp_res
        omics_mutant_degs[[i]][[j]][[k]][["degs"]] <- tmp_resAshr_df
        tmp_degs <- tmp_resAshr_df
        rm(tmp_res, tmp_resAshr, tmp_expr_j, tmp_resAshr_df)
      }else{
        tmp_limma <- ilimma(tmp_expr_j, tmp_anno_j, k, ipaired=NULL, lst=c("mutant-wildtype"))
        tmp_limma <- tmp_limma$limma_t_df
        tmp_limma <- tmp_limma[,c("gene","AveExpr","logFC","P.Value","adj.P.Val")]
        colnames(tmp_limma) <- c("gene","AveExpr","logFC","pvalue","padj")
        omics_mutant_degs[[i]][[j]][[k]][["degs"]] <- tmp_limma
        tmp_degs <- tmp_limma
        rm(tmp_limma, tmp_expr_j)
      }
      if(i == "phosphosite"){
        tmp_FC <- data.frame(Sites=tmp_degs$gene,logFC=tmp_degs$logFC)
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
        omics_mutant_degs[[i]][[j]][[k]][["ksea"]][["KS_table"]] <- tmp_KS_table
        omics_mutant_degs[[i]][[j]][[k]][["ksea"]][["scores"]] <- tmp_scores
        rm(tmp_FC, tmp_KS_table, tmp_scores, tmp_degs)
      }else{
        tmp_FC <- as.data.frame(tmp_degs) %>% transform(SYMBOL=tmp_degs$gene)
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
        omics_mutant_degs[[i]][[j]][[k]][["gsea"]] <- tmp_gsea
        rm(tmp_FC,IDchange,geneList,tmp_gsea,tmp_degs)
      }
    };rm(k)
    rm(tmp_anno_j)
  };rm(j)
  rm(tmp_anno, tmp_expr, co_samples)
};rm(i)
rm(ilimma, h.all.v7.5.1.entrez)
###
#save(omics_mutant_degs, file = "./data/processed/07_omics_integration/omics_mutant_degs.Rdata")
omics_mutant_degs$protein$PT$RB1$gsea@result[,c("NES","p.adjust")]
omics_mutant_degs$protein$PVTT$RB1$gsea@result[,c("NES","p.adjust")]
rm(list = ls());gc()

#########
# gsva
# 整理数据
h.all.v7.5.1.entrez <- read.gmt("./data/references/h.all.v7.5.1.entrez.gmt")
load("./data/processed/04_mutational_signature/HCC_PVTT_wes.Rdata")
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, rsem_id_change, txi_rsem)
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/phosphoprotein.Rdata")
###
# ssgsea
hallmark_genesets <- list()
for (i in unique(h.all.v7.5.1.entrez$term)) {
  hallmark_genesets[[i]] <- h.all.v7.5.1.entrez[h.all.v7.5.1.entrez$term == i, "gene"]
};rm(i)
rm(h.all.v7.5.1.entrez)
omics_expr <- list(RNA=fpkm_mt,
                   protein=LQ_human_qnt,
                   phosphoprotein=phosphoprotein)
rm(fpkm_mt,LQ_human_qnt,phosphoprotein)
omics_gsva <- list()
for (i in names(omics_expr)) {
  tmp_dt <- omics_expr[[i]]
  tmp_dt$SYMBOL <- rownames(tmp_dt)
  IDchange <- bitr(geneID = rownames(tmp_dt), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
  tmp_dt <- merge(IDchange, tmp_dt, by="SYMBOL")
  tmp_dt <- tmp_dt[order(rowMeans(tmp_dt[,!(colnames(tmp_dt) %in% c("SYMBOL","ENTREZID"))])),]
  tmp_dt <- tmp_dt[!duplicated(tmp_dt$ENTREZID),]
  rownames(tmp_dt) <- tmp_dt$ENTREZID
  tmp_dt <- tmp_dt[,!(colnames(tmp_dt) %in% c("SYMBOL","ENTREZID"))]
  tmp_gp1 <- gsvaParam(as.matrix(tmp_dt), hallmark_genesets, minSize = 5)
  tmp_gsva <- gsva(tmp_gp1)
  tmp_gsva <- as.data.frame(tmp_gsva)
  tmp_gsva <- as.data.frame(t(tmp_gsva))
  tmp_gsva$Samples <- rownames(tmp_gsva)
  tmp_gsva$Tissues <- gsub("Tumor","PT",gsub("P","PVTT", gsub("N","NAT", gsub("T","Tumor", gsub("[0-9]","",tmp_gsva$Samples)))))
  tmp_gsva$Tissues <- factor(tmp_gsva$Tissues, levels = c("NAT","PT","PVTT"))
  tmp_gsva$Cases <- gsub("[A-Z]","",tmp_gsva$Samples)
  omics_gsva[[i]] <- tmp_gsva
  rm(IDchange, tmp_dt, tmp_gp1, tmp_gsva)
};rm(i)
ggplot(omics_gsva$phosphoprotein, aes(x=Tissues, y=HALLMARK_E2F_TARGETS))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("PT","PVTT")))
##
driver_mutation <- HCC_PVTT_wes$mutation$driver
driver_mutation <- as.data.frame(t(driver_mutation))
driver_mutation$Samples <- rownames(driver_mutation)
driver_mutation <- merge(driver_mutation, HCC_PVTT_wes$mutation$TMB, all=TRUE, by="Samples")
rownames(driver_mutation) <- driver_mutation$Samples
driver_mutation <- driver_mutation[,!(colnames(driver_mutation) %in% c("Samples","TMB"))]
for (i in colnames(driver_mutation)) {
  driver_mutation[is.na(driver_mutation[,i]),i] <- ""
  driver_mutation[driver_mutation[,i] == "0",i] <- ""
  driver_mutation[driver_mutation[,i] != "",i] <- "mutant"
  driver_mutation[driver_mutation[,i] == "",i] <- "wildtype"
  driver_mutation[,i] <- factor(driver_mutation[,i], levels = c("wildtype","mutant"))
};rm(i)
driver_mutation$Samples <- rownames(driver_mutation)
driver_mutation$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",driver_mutation$Samples)))))
driver_mutation$Tissues <- factor(driver_mutation$Tissues, levels = c("PT","PVTT"))
driver_mutation <- driver_mutation[,c("Samples","Tissues","TP53","CTNNB1","RB1")]
omics_gsva_driver <- list()
for (i in names(omics_gsva)) {
  tmp_dt <- omics_gsva[[i]]
  tmp_dt <- tmp_dt[,!(colnames(tmp_dt) %in% c("Tissues","Cases"))]
  tmp_dt <- merge(driver_mutation, tmp_dt, all.x=TRUE, by="Samples")
  omics_gsva_driver[[i]] <- tmp_dt
  rm(tmp_dt)
};rm(i)
ggplot(subset(omics_gsva_driver$phosphoprotein, Tissues == "PVTT"), 
       aes(x=RB1, y=HALLMARK_E2F_TARGETS))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("wildtype","mutant")))
ggplot(subset(omics_gsva_driver$protein),
       aes(x=gsub("[A-Z]","",Samples), y=HALLMARK_E2F_TARGETS))+
  geom_point(aes(col=RB1))+
  facet_grid(Tissues ~ ., scales = "fixed")
omics_gsva_RB1_E2F <- data.frame()
for (i in names(omics_gsva)) {
  tmp_dt <- omics_gsva_driver[[i]]
  tmp_dt <- tmp_dt[!(is.na(tmp_dt$HALLMARK_E2F_TARGETS)),]
  for (j in c("PT","PVTT")) {
    tmp_wt_tumor_mean <- mean(subset(tmp_dt, Tissues == j & RB1 == "wildtype")$HALLMARK_E2F_TARGETS)
    tmp_mut_tumor <- subset(tmp_dt, Tissues == j & RB1 == "mutant")
    tmp_mut_tumor <- tmp_mut_tumor[,c("Samples","Tissues","HALLMARK_E2F_TARGETS")]
    tmp_mut_tumor$HALLMARK_E2F_TARGETS <- tmp_mut_tumor$HALLMARK_E2F_TARGETS / tmp_wt_tumor_mean
    tmp_mut_tumor$omics <- i
    tmp_mut_tumor$Cases <- gsub("[A-Z]","",tmp_mut_tumor$Samples)
    omics_gsva_RB1_E2F <- rbind(omics_gsva_RB1_E2F, tmp_mut_tumor[,c("omics","Samples","Tissues","Cases","HALLMARK_E2F_TARGETS")])
    rm(tmp_wt_tumor_mean, tmp_mut_tumor)
  };rm(j)
  rm(tmp_dt)
};rm(i)
omics_gsva_RB1_E2F$omics <- factor(omics_gsva_RB1_E2F$omics, levels = c("RNA","protein","phosphoprotein"))
omics_gsva_RB1_E2F$Tissues <- factor(omics_gsva_RB1_E2F$Tissues, levels = c("PT","PVTT"))
omics_gsva_RB1_E2F <- omics_gsva_RB1_E2F[order(omics_gsva_RB1_E2F$omics, omics_gsva_RB1_E2F$Tissues, omics_gsva_RB1_E2F$Cases),]
ggplot(subset(omics_gsva_RB1_E2F, omics == "RNA"),
       aes(x=Tissues, y=HALLMARK_E2F_TARGETS))+
  geom_boxplot()+
  geom_line(aes(group=Cases))+
  stat_compare_means(comparisons = list(c("PT","PVTT")), method = "t.test", paired = T)
mutation_driver_expr_gsva <- list(gsva=omics_gsva, expr2driver=omics_gsva_driver, RB1_E2F=omics_gsva_RB1_E2F)
#save(mutation_driver_expr_gsva, file = "./data/processed/07_omics_integration/mutation_driver_expr_gsva.Rdata")
rm(omics_gsva, omics_gsva_driver, omics_gsva_RB1_E2F)
rm(list = ls());gc()



