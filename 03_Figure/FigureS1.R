# 基本临床信息，多组学数据信息
# FigureS1

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(maftools)
library(clusterProfiler)
library(tidyr)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(ComplexHeatmap)
library(RColorBrewer)
library(pheatmap)
library(enrichplot)
library(DESeq2)
library(venn)

## 绘图设置
figure_dir <- "./results/figures/FigureS1/"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic()+
            theme(text = element_text(size = 12),
                  axis.text.x = element_text(size = 12),
                  axis.text.y = element_text(size = 12),
                  title = element_text(size = 12),
                  axis.title = element_text(size = 12),
                  axis.ticks = element_line(linewidth = 0.5),
                  legend.text = element_text(size = 11),
                  legend.title = element_text(size = 12),
                  panel.grid = element_blank(),
                  plot.background = element_blank(),
                  plot.title = element_text(size = 12)))

# Figure S1B
# 基本临床信息
load("./data/processed/my_colors.Rdata")
load("./data/processed/01_tidy_data/1/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, sample_tb, dds_fpkm, fpkm_bt, txi_rsem, pca_res_bt, pca_res_mt, pca_res_raw)
load("./data/processed/01_tidy_data/1/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/1/clean_LPST_data.Rdata")
rm(LPST_human_idt, LPST_human_qnt_fusion, LPST_id_change_new)
# 取样分布
Samples_RNA <- data.frame(Samples=colnames(fpkm_mt), RNA="RNA")
Samples_RNA$Tissues <- gsub("[0-9]", "", Samples_RNA$Samples)
Samples_RNA$Cases <- gsub("[A-Z]", "", Samples_RNA$Samples)
Samples_RNA_df <- merge(data.frame(Cases=Samples_RNA[Samples_RNA$Tissues == "N","Cases"], RNA_N=1),
                        data.frame(Cases=Samples_RNA[Samples_RNA$Tissues == "T","Cases"], RNA_T=1),
                        all=T, by="Cases") %>%
  merge(data.frame(Cases=Samples_RNA[Samples_RNA$Tissues == "P","Cases"], RNA_P=1),
        all=T, by="Cases")
Samples_LQ <- data.frame(Samples=colnames(LQ_human_qnt), Protein="Protein")
Samples_LQ$Tissues <- gsub("[0-9]", "", Samples_LQ$Samples)
Samples_LQ$Cases <- gsub("[A-Z]", "", Samples_LQ$Samples)
Samples_LQ_df <- merge(data.frame(Cases=Samples_LQ[Samples_LQ$Tissues == "N","Cases"], Protein_N=1),
                       data.frame(Cases=Samples_LQ[Samples_LQ$Tissues == "T","Cases"], Protein_T=1),
                       all=T, by="Cases") %>%
  merge(data.frame(Cases=Samples_LQ[Samples_LQ$Tissues == "P","Cases"], Protein_P=1),
        all=T, by="Cases")
Samples_LPST_df <- Samples_LQ_df
colnames(Samples_LPST_df) <- gsub("Protein", "Phosphosite", colnames(Samples_LPST_df))
Samples_WES_df <- Samples_LQ_df
colnames(Samples_WES_df) <- gsub("Protein", "WES", colnames(Samples_WES_df))
# 合并
Samples_all <- merge(Samples_RNA_df, Samples_LQ_df, all=T, by="Cases") %>%
  merge(Samples_LPST_df, all=T, by="Cases") %>%
  merge(Samples_WES_df, all=T, by="Cases")
# 临床信息
load("./data/clinical/clinical_clean_PTN.Rdata")
clinical_clean_PTN$Cases <- gsub("[A-Z]","",clinical_clean_PTN$Samples)
clinical_clean_PTN <- clinical_clean_PTN[!duplicated(clinical_clean_PTN$Cases),]
Samples_all <- merge(Samples_all, clinical_clean_PTN[,-c(1,14,15)], all.x=T, by="Cases")
rm(clinical_clean_PTN)
#Samples_all <- Samples_all[order(Samples_all$Protein_N,Samples_all$RNA_P,Samples_all$RNA_T,Samples_all$RNA_N),]
Samples_all <- Samples_all[order(Samples_all$RNA_N,Samples_all$RNA_T,Samples_all$RNA_P),]
Samples_all$Cases <- factor(Samples_all$Cases, levels = Samples_all$Cases)
rownames(Samples_all) <- Samples_all$Cases
Samples_all[Samples_all$`Tumor.volume` > 1000 & !is.na(Samples_all$`Tumor.volume`),"Tumor.volume"] <- 1000
Samples_all[Samples_all$`ALT(U/L)` > 100 & !is.na(Samples_all$`ALT(U/L)`),"ALT(U/L)"] <- 100
Samples_all[Samples_all$`γ-GT(U/L)` > 500 & !is.na(Samples_all$`γ-GT(U/L)`),"γ-GT(U/L)"] <- 500
Samples_all[Samples_all$`TB(µmol/L)` > 50 & !is.na(Samples_all$`TB(µmol/L)`),"TB(µmol/L)"] <- 50
Samples_all[Samples_all$`AFP(ng/mL)` > 1210 & !is.na(Samples_all$`AFP(ng/mL)`),"TB(µmol/L)"] <- 1210
Samples_all$Radiotherapy <- factor(gsub('\\-','No',gsub('\\+','Yes',Samples_all$Radiotherapy)), levels = c("No","Yes"))
Samples_all$HBsAg <- factor(gsub('\\-','negative',gsub('\\+','positive',Samples_all$HBsAg)), levels = c("negative","positive"))
rm(Samples_RNA, Samples_RNA_df, Samples_LQ, Samples_LQ_df, Samples_LPST_df, Samples_WES_df)
dt <- as.data.frame(t(data.frame(a=rep(1,nrow(Samples_all)), b=1:nrow(Samples_all))))
colnames(dt) <- rownames(Samples_all)
ann_color <- list(RNA_N=tissues_col[['NAT']],
                  RNA_T=tissues_col[['PT']],
                  RNA_P=tissues_col[['PVTT']],
                  `Gender`=c(male=cnv_col[['Del']], female=cnv_col[['Amp']]),
                  `HBsAg`=c(positive=pubSub_col[['Yes']], negative=pubSub_col[['No']]),
                  `Liver.cirrhosis`=c(Yes=pubSub_col[['Yes']], No=pubSub_col[['No']]),
                  `AFP(ng/mL)`=colorRampPalette((brewer.pal(9,"Greys")))(255),
                  `Radiotherapy`=c(Yes=pubSub_col[['Yes']], No=pubSub_col[['No']]),
                  `MVI`=c(M0="#CCCCCC",M1="#666666",M2="#000000"),
                  `Tumor.encapsulation`=c(without="#CCCCCC",partial="#666666",intact="#000000"),
                  `Age`=colorRampPalette((brewer.pal(9,"Greys")))(255),
                  `Tumor.volume`=colorRampPalette((brewer.pal(9,"Greys")))(255),
                  `TB(µmol/L)`=colorRampPalette((brewer.pal(9,"Greys")))(255),
                  `γ-GT(U/L)`=colorRampPalette((brewer.pal(9,"Greys")))(255),
                  `ALT(U/L)`=colorRampPalette((brewer.pal(9,"Greys")))(255))
clinical_data_hp <- list(dt=dt, anno_color=ann_color, anno_col=Samples_all)
pheatmap::pheatmap(clinical_data_hp$dt,cluster_rows = F,cluster_cols = F,
                   annotation_col = clinical_data_hp$anno_col[,c(25,23:19,24,18:14,4,3,2)],
                   annotation_colors = clinical_data_hp$anno_color,border_color = "white",
                   filename = paste0(figure_dir,"S1B.pdf"),
                   cellwidth = 2,cellheight = 450,fontsize = 11)
save(clinical_data_hp, file = "./data/processed/FigureS1/S1B.Rdata")
rm(list = ls());gc()

##############
# Figure S1D
# 测序数据均一化分布
figure_dir <- "./results/figures/FigureS1/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/01_tidy_data/1/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, sample_tb, fpkm_bt, dds_fpkm, pca_res_bt, pca_res_mt, pca_res_raw, txi_rsem)
load("./data/processed/01_tidy_data/1/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/1/clean_LPST_data.Rdata")
rm(LPST_human_idt, LPST_human_qnt_fusion, LPST_id_change_new)
expr_ls <- list(RNA=fpkm_mt, 
                protein=LQ_human_qnt, 
                phosphosite=LPST_human_qnt)
rm(fpkm_mt, LQ_human_qnt, LPST_human_qnt)
expr_gather_ls <- list()
for (i in names(expr_ls)) {
  tmp_dt <- expr_ls[[i]]
  tmp_dt$gene <- rownames(tmp_dt)
  tmp_gather <- gather(tmp_dt, key="Samples", value="fpkm", -gene)
  tmp_gather$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","", tmp_gather$Samples)))))
  tmp_gather$Tissues <- factor(tmp_gather$Tissues, levels = c("NAT","PT","PVTT"))
  tmp_gather <- tmp_gather[order(tmp_gather$Tissues, decreasing = F),]
  tmp_gather$Samples <- factor(tmp_gather$Samples, levels = unique(tmp_gather$Samples))
  expr_gather_ls[[i]] <- tmp_gather
  rm(tmp_dt, tmp_gather)
};rm(i)
# 
for (i in names(expr_gather_ls)) {
  tmp_p <- ggplot(expr_gather_ls[[i]], aes(x=Samples, y=fpkm))+
    labs(x=NULL, y="log2(expression)")+
    geom_boxplot(aes(fill=Tissues), size=0.1, outlier.size = 0.01)+
    scale_fill_manual(values = tissues_col)+
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank())
  tmp_w <- ifelse(i == "RNA", 12, 6.5)
  pdf(paste0(figure_dir, "S1D/",i,".pdf"), tmp_w, 2.5)
  print(tmp_p)
  dev.off()
  rm(tmp_p)
};rm(i)
save(expr_gather_ls, file = "./data/processed/FigureS1/S1D.Rdata")
rm(list = ls());gc()

##############
# Figure S1C
# 测序数据基因/蛋白数量
figure_dir <- "./results/figures/FigureS1/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/01_tidy_data/1/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, sample_tb, txi_rsem, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw)
load("./data/processed/01_tidy_data/1/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/1/phosphoprotein.Rdata")
expr_genes <- list(RNA=rownames(fpkm_mt),
                   protein=rownames(LQ_human_qnt),
                   phosphoprotein=rownames(phosphoprotein))
rm(fpkm_mt, LQ_human_qnt, phosphoprotein)
pdf(paste0(figure_dir, "S1C.pdf"), 2.5, 2.5)
venn(x=expr_genes, box=F, zcol=paste(omics_col, collapse = ", "), 
     plotsize=3, opacity=0.8, ilcs=1, sncs=1, ilabels = "counts")
dev.off()
save(expr_genes, file = "./data/processed/FigureS1/S1C.Rdata")
rm(list = ls());gc()

##############
# Figure S1E
# 测序数据PCA
figure_dir <- "./results/figures/FigureS1/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/01_tidy_data/1/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, sample_tb, txi_rsem, pca_res_bt, pca_res_mt, pca_res_raw, dds_fpkm, fpkm_bt)
load("./data/processed/01_tidy_data/1/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/1/clean_LPST_data.Rdata")
rm(LPST_human_idt, LPST_human_qnt_fusion, LPST_id_change_new)
expr_ls <- list(RNA=fpkm_mt, 
                protein=LQ_human_qnt, 
                phosphosite=LPST_human_qnt)
rm(fpkm_mt, LQ_human_qnt, LPST_human_qnt)
expr_pca <- list()
for (i in names(expr_ls)) {
  tmp_dt <- expr_ls[[i]]
  tmp_anno <- data.frame(Samples=colnames(tmp_dt), Tissues=gsub("[0-9]","",colnames(tmp_dt)))
  tmp_anno$Tissues <- gsub("Tumor","PT",gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor", tmp_anno$Tissues))))
  tmp_anno$Tissues <- factor(tmp_anno$Tissues, levels = c("NAT","PT","PVTT"))
  tmp_pca <- prcomp(data.frame(t(tmp_dt)), scale. = TRUE)
  x_per <- round(summary(tmp_pca)$importance[2, 1]*100, 1)
  y_per <- round(summary(tmp_pca)$importance[2, 2]*100, 1)
  pca_PC1_PC2 <- data.frame(Samples=rownames(tmp_pca$x), tmp_pca$x)
  pca_PC1_PC2 <- merge(tmp_anno[,c("Samples","Tissues")], pca_PC1_PC2, by = "Samples")
  expr_pca[[i]][["dt"]] <- pca_PC1_PC2
  expr_pca[[i]][["x"]] <- x_per
  expr_pca[[i]][["y"]] <- y_per
  rm(tmp_dt, tmp_anno, tmp_pca, x_per, y_per, pca_PC1_PC2)
};rm(i)
for (i in "RNA") {
  tmp_p <- ggplot(expr_pca[[i]]$dt, aes(x=PC1,y=PC2)) + 
    xlab(paste("PC1","(", expr_pca[[i]]$x,"%)",sep=" ")) +
    ylab(paste("PC2","(", expr_pca[[i]]$y,"%)",sep=" ")) +
    labs(fill="Tissues",col="Tissues") +
    stat_density_2d(geom = "polygon", aes(alpha = ..level.., fill = Tissues))+
    geom_point(aes(col=Tissues),size=0.7,show.legend=F)+
    scale_color_manual(values = tissues_col) +
    scale_fill_manual(values = tissues_col) 
  pdf(paste0(figure_dir,"S1E/",i,".pdf"),3.8,2.5)
  print(tmp_p)
  dev.off()
  rm(tmp_p)
};rm(i)
save(expr_pca, file = "./data/processed/FigureS1/S1E.Rdata")
rm(list = ls());gc()







