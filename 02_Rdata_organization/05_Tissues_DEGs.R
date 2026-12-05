# tumor states regulation

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(DESeq2)
library(limma)
library(maftools)
library(clusterProfiler)
library(org.Hs.eg.db)
library(genefilter)
library(GSVA)
library(Biobase)
library(KSEAapp)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(pheatmap)
library(plyr)
library(tidyr)
library(dplyr)
library(optparse)
library(getopt)

# load data
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds_fpkm, fpkm_bt, fpkm_mt, pca_res_bt, pca_res_mt, pca_res_raw, rsem_id_change, sample_tb, txi_rsem)
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/clean_LPST_data.Rdata")
rm(LPST_human_idt, LPST_human_qnt_fusion, LPST_id_change_new)
load("./data/processed/01_tidy_data/phosphoprotein.Rdata")
# DESeq2
dds_pa <- dds[, colnames(dds) %in% colnames(LQ_human_qnt)]
dds_pa$Batches <- factor(dds_pa$Batches)
dds_pa$Cases <- factor(dds_pa$Cases)
dds_pa$Tissues
dds_pa$Radiotherapy
design(dds_pa) <- ~ Batches + Cases + perc.MT + Tissues
dds_pa <- DESeq(dds_pa,parallel=F)
plotDispEsts(dds_pa)
resultsNames(dds_pa)
dds_pa_resAshr_ls <- list()
for (i in c("PT_NAT", "PVTT_NAT", "PVTT_PT")) {
  tmp_s1 <- strsplit(i, split="_")[[1]][1]
  tmp_s2 <- strsplit(i, split="_")[[1]][2]
  tmp_res <- results(dds_pa, contrast=c("Tissues",tmp_s1,tmp_s2), alpha=0.05)
  print(DESeq2::plotMA(tmp_res, alpha=0.05, main="raw"))
  tmp_resAshr <- lfcShrink(dds_pa, res=tmp_res, type="ashr") # ashr, normal, apeglm
  print(DESeq2::plotMA(tmp_resAshr, alpha=0.05, main="ashr"))
  tmp_resAshr_df <- as.data.frame(tmp_resAshr)
  dds_pa_resAshr_ls[[i]][["res"]] <- tmp_res
  dds_pa_resAshr_ls[[i]][["ashr"]] <- tmp_resAshr_df
  rm(tmp_s1, tmp_s2, tmp_res, tmp_resAshr, tmp_resAshr_df)
};rm(i)
rm(dds, dds_pa)
# limma
source("./05_shared_library/ilimma2.R")
Expr_for_limma <- list(protein=LQ_human_qnt, 
                       phosphosite=LPST_human_qnt, 
                       phosphoprotein=phosphoprotein)
rm(LQ_human_qnt, LPST_human_qnt, phosphoprotein)
Expr_limma_res <- list()
for (i in names(Expr_for_limma)) {
  tmp_dt <- Expr_for_limma[[i]]
  tmp_anno <- data.frame(Samples=colnames(tmp_dt), Cases=gsub("[A-Z]","",colnames(tmp_dt)))
  tmp_anno$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",tmp_anno$Samples)))))
  tmp_anno$Tissues <- factor(tmp_anno$Tissues, levels = c("NAT","PT","PVTT"))
  rownames(tmp_anno) <- tmp_anno$Samples
  tmp_limma <- ilimma(tmp_dt, tmp_anno, "Tissues", "Cases", lst=c("PT-NAT","PVTT-NAT","PVTT-PT"))
  tmp_limma <- tmp_limma$limma_t
  names(tmp_limma) <- gsub("-", "_", names(tmp_limma))
  Expr_limma_res[[i]] <- tmp_limma
  rm(tmp_dt, tmp_anno, tmp_limma)
};rm(i)
rm(ilimma, Expr_for_limma)
omics_expr_DEGs_ls <- list(RNA=dds_pa_resAshr_ls, 
                           protein=Expr_limma_res$protein,
                           phosphosite=Expr_limma_res$phosphosite,
                           phosphoprotein=Expr_limma_res$phosphoprotein)
rm(dds_pa_resAshr_ls, Expr_limma_res)

# GSEA/KSEA
h.all.v7.5.1.entrez <- read.gmt("./data/references/h.all.v7.5.1.entrez.gmt")
omics_expr_gsea_ksea <- list()
for (i in names(omics_expr_DEGs_ls)) {
  tmp_ls <- omics_expr_DEGs_ls[[i]]
  for (j in names(tmp_ls)) {
    tmp_dt <- tmp_ls[[j]]
    if(i == "RNA"){
      tmp_dt <- tmp_dt$ashr
      colnames(tmp_dt) <- c("AveExpr","logFC","B","P.Value","adj.P.Val")
      tmp_dt$gene <- rownames(tmp_dt)
    }else{
      tmp_dt$gene <- rownames(tmp_dt)
    }
    ## GSEA/KSEA
    if(i == "phosphosite"){
      tmp_FC <- data.frame(Sites=tmp_dt$gene,logFC=tmp_dt$logFC)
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
      omics_expr_gsea_ksea[[i]][[j]][["KS_table"]] <- tmp_KS_table
      omics_expr_gsea_ksea[[i]][[j]][["scores"]] <- tmp_scores
      rm(tmp_FC, tmp_KS_table, tmp_scores)
    }else{
      tmp_FC <- as.data.frame(tmp_dt) %>% transform(SYMBOL=rownames(.))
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
      omics_expr_gsea_ksea[[i]][[j]] <- tmp_gsea
      rm(tmp_FC,IDchange,geneList,tmp_gsea)
    }
    rm(tmp_dt)
  };rm(j)
  rm(tmp_ls)
};rm(i)
##
#save(omics_expr_DEGs_ls, omics_expr_gsea_ksea, file = "./data/processed/05_Tissues_DEGs/omics_expr_pairedDEGs_GSEA_KSEA.Rdata")
rm(list = ls());gc()

##################
# 胞外基质和紧密连接的变化
load("./data/processed/05_Tissues_DEGs/omics_expr_pairedDEGs_GSEA_KSEA.Rdata")
rm(omics_expr_gsea_ksea)
c5_go <- read.gmt("./data/references/c5.go.v7.5.1.entrez.gmt")
unique(c5_go[grep("EXTRACELLULAR_MATRIX",c5_go$term),"term"])
unique(c5_go[grep("TIGHT_JUNCTION",c5_go$term),"term"])
c5_go_ECM <- c5_go[grep("EXTRACELLULAR_MATRIX",c5_go$term),]
c5_go_TJ <- c5_go[grep("TIGHT_JUNCTION",c5_go$term),]
ecm_tj_geneset <- rbind(c5_go_ECM, c5_go_TJ)
# KEGG有KEGG_ECM_RECEPTOR_INTERACTION，在磷酸化蛋白的PvsT中是激活的
# KEGG_ECM_RECEPTOR_INTERACTION 
# KEGG_TIGHT_JUNCTION
# GSEA
omics_expr_gsea_ecm_tj <- list()
for (i in names(omics_expr_DEGs_ls)[c(1,2,4)]) {
  tmp_ls <- omics_expr_DEGs_ls[[i]]
  for (j in names(tmp_ls)) {
    tmp_dt <- tmp_ls[[j]]
    if(i == "RNA"){
      tmp_dt <- tmp_dt$ashr
      colnames(tmp_dt) <- c("AveExpr","logFC","B","P.Value","adj.P.Val")
      tmp_dt$gene <- rownames(tmp_dt)
    }else{
      tmp_dt$gene <- rownames(tmp_dt)
    }
    ## GSEA
    tmp_FC <- as.data.frame(tmp_dt) %>% transform(SYMBOL=rownames(.))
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
    tmp_gsea <- GSEA(geneList, TERM2GENE=ecm_tj_geneset, seed = T)
    omics_expr_gsea_ecm_tj[[i]][[j]] <- tmp_gsea
    rm(tmp_FC,IDchange,geneList,tmp_gsea,tmp_dt)
  };rm(j)
  rm(tmp_ls)
};rm(i)
##
#save(omics_expr_gsea_ecm_tj, file = "./data/processed/05_Tissues_DEGs/omics_expr_pairedDEGs_GSEA_GO_ECM_TIGHT_JUNCTION.Rdata")
rm(list = ls());gc()


