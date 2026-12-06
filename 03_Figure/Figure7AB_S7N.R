# 放疗作用机制
# Figure7

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(clusterProfiler)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(RColorBrewer)
library(pheatmap)
library(enrichplot)
library(venn)

## 绘图设置
figure_dir <- "./results/figures/Figure7/"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic()+
            theme(text = element_text(size = 12),
                  axis.text.x = element_text(size = 12),
                  axis.text.y = element_text(size = 12),
                  title = element_text(size = 12),
                  axis.title = element_text(size = 12),
                  axis.ticks = element_line(size = 0.5),
                  legend.text = element_text(size = 11),
                  legend.title = element_text(size = 12),
                  panel.grid = element_blank(),
                  plot.background = element_blank(),
                  plot.title = element_text(size = 12)))

################
# Figure 7A_B
# 放疗对亚型转换基因的影响
figure_dir <- "./results/figures/Figure7/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/10_subtypes_transition/Me2Pf_Tumor_DEGs.Rdata")
Me2Pf_genes <- subset(Me2Pf_Tumor_DEGs$degs, padj < 0.05 & abs(log2FoldChange) > 1)
Me2Pf_genes$gene <- rownames(Me2Pf_genes)
rm(Me2Pf_Tumor_DEGs)
load("./data/processed/12_radiotherapy/expr_RT_DEGs_GSEA_KSEA.Rdata")
rm(expr_RT_gsea_ksea)
expr_RT_DEGs_RNA_tumor <- expr_RT_DEGs_ls$RNA$PT$degs
expr_RT_DEGs_RNA_tumor$gene <- rownames(expr_RT_DEGs_RNA_tumor)
expr_RT_DEGs_RNA_tumor <- expr_RT_DEGs_RNA_tumor[,c("gene","logFC","P.Value")]
colnames(expr_RT_DEGs_RNA_tumor) <- c("gene","logFC_T","pval_T")
expr_RT_DEGs_RNA_pvtt <- expr_RT_DEGs_ls$RNA$PVTT$degs
expr_RT_DEGs_RNA_pvtt$gene <- rownames(expr_RT_DEGs_RNA_pvtt)
expr_RT_DEGs_RNA_pvtt <- expr_RT_DEGs_RNA_pvtt[,c("gene","logFC","P.Value")]
colnames(expr_RT_DEGs_RNA_pvtt) <- c("gene","logFC_P","pval_P")
##
expr_RT_Me2Pf_DEGs_RNA <- merge(expr_RT_DEGs_RNA_tumor, expr_RT_DEGs_RNA_pvtt, by="gene")
rm(expr_RT_DEGs_RNA_pvtt, expr_RT_DEGs_RNA_tumor, expr_RT_DEGs_ls)
pdf(paste0(figure_dir,"7A_B/Me2Pf_degs.pdf"),2.5,2.5)
ggplot(expr_RT_Me2Pf_DEGs_RNA, aes(x=(-log10(pval_T) * ((as.numeric(logFC_T) > 0) - 0.5) * 2 ), 
                                   y=(-log10(pval_P) * ((as.numeric(logFC_P) > 0) - 0.5) * 2 )))+
  labs(x="Signed -log10(p) in PT",y="Signed -log10(p) in PVTT")+
  geom_point(col="gray80", size=0.5)+
  geom_hline(yintercept = 0, lty=4)+
  geom_vline(xintercept = 0, lty=4)+
  geom_point(data=subset(expr_RT_Me2Pf_DEGs_RNA, gene %in% 
                           subset(Me2Pf_genes, log2FoldChange > 0)$gene), 
             col="#F08080", size=1)+
  geom_point(data=subset(expr_RT_Me2Pf_DEGs_RNA, gene %in% 
                           subset(Me2Pf_genes, log2FoldChange < 0)$gene), 
             col="#6495ED", size=1)
dev.off()
# DIPK1B
load("./data/processed/01_tidy_data/4/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, sampleTable)
fpkm_Me2Pf <- as.data.frame(t(dds_fpkm[Me2Pf_genes$gene,]))
fpkm_Me2Pf$Samples <- rownames(fpkm_Me2Pf)
fpkm_Me2Pf$Tissues <- gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",fpkm_Me2Pf$Samples))))
fpkm_Me2Pf$Tissues <- factor(fpkm_Me2Pf$Tissues, levels = c("NAT","Tumor","PVTT"))
load("./data/clinical_clean_for_analysis_PTN.Rdata")
fpkm_Me2Pf_RT <- merge(clinical_clean_PTN[,c("Samples","Radiotherapy")], fpkm_Me2Pf, by="Samples")
rm(clinical_clean_PTN, fpkm_Me2Pf, dds_fpkm)
pdf(paste0(figure_dir,"7A_B/DIPK1B_TP.pdf"),2.5,1.8)
ggplot(subset(fpkm_Me2Pf_RT, Tissues != "NAT"), aes(x=Radiotherapy, y=DIPK1B))+
  labs(x=NULL)+
  geom_boxplot(aes(fill=Radiotherapy))+
  stat_compare_means(comparisons = list(c("Yes","No")))+
  scale_fill_manual(values = radio_col)
dev.off()
#
#save(expr_RT_Me2Pf_DEGs_RNA, fpkm_Me2Pf_RT, file = "./data/processed/Figure7/7A_B.Rdata")
rm(list = ls());gc()


###############
# Figure 7C
# 放疗对通路的影响
figure_dir <- "./results/figures/Figure7/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/12_radiotherapy/expr_RT_DEGs_GSEA_KSEA.Rdata")
rm(expr_RT_DEGs_ls)
expr_RT_gsea <- data.frame()
for (i in c("RNA","protein","phosphoprotein")) {
  tmp_gsea <- expr_RT_gsea_ksea[[i]]
  for (j in names(tmp_gsea)) {
    tmp_dt <- as.data.frame(tmp_gsea[[j]])
    tmp_dt$data <- i
    tmp_dt$Tissues <- j
    expr_RT_gsea <- rbind(expr_RT_gsea, tmp_dt)
    rm(tmp_dt)
  };rm(j)
  rm(tmp_gsea)
};rm(i)
rm(expr_RT_gsea_ksea)
expr_RT_gsea$data <- factor(expr_RT_gsea$data, levels = c("RNA","protein","phosphoprotein"))
expr_RT_gsea$Tissues <- factor(expr_RT_gsea$Tissues, levels = c("NAT","Tumor","PVTT"))
expr_RT_gsea <- expr_RT_gsea[order(expr_RT_gsea$data,expr_RT_gsea$NES, decreasing = F),]
expr_RT_gsea$ID <- tolower(gsub("_"," ",gsub("HALLMARK_","",expr_RT_gsea$ID)))
expr_RT_gsea$ID <- factor(expr_RT_gsea$ID, levels = unique(expr_RT_gsea$ID))
pdf(paste0(figure_dir,"7C.pdf"),5,7.5)
ggplot(subset(expr_RT_gsea, Tissues != "NAT"), aes(x=data, y=ID))+
  labs(x=NULL, y=NULL, size="adjusted p")+
  geom_point(aes(col=NES, size=-log10(`p.adjust`)))+
  scale_colour_gradient2(low = brewer.pal(9,"RdBu")[9],mid = "white",high = brewer.pal(9,"RdBu")[1],midpoint = 0)+
  facet_grid(. ~ Tissues)+
  theme(axis.text.x = element_text(angle = 90))
dev.off()
#save(expr_RT_gsea, file = "./data/processed/Figure7/7C.Rdata")
rm(list = ls());gc()



################
# Figure 7J/S7N/7L
# 临床实验
# PVTT患者RT+TA治疗响应
figure_dir <- "./results/figures/Figure7/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/11_experiment_data/clinical_RT_TA.Rdata")
# 治疗最优响应
pdf(paste0(figure_dir,"S7N.pdf"),3,3.5)
ggplot(validated_clinical_OR[!(is.na(validated_clinical_OR$Best_changes)),],aes(x=Patients,y=Best_changes,col=RECIST))+
  labs(y="Change from baseline (%)",title = "Best tumor response")+
  geom_col(aes(fill=RECIST),width = 0.85)+
  geom_hline(yintercept = 0,lty=1)+
  geom_hline(yintercept = -30,lty=2)+
  scale_fill_manual(values = c(PR=as.character(col[1]),SD=as.character(col[7])))+
  scale_color_manual(values = c(PR=as.character(col[1]),SD=as.character(col[7])))+
  theme(legend.position = "top")
dev.off()
rm(list = ls());gc()

