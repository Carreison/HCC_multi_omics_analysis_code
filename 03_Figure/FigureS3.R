# AHCC转录组亚型分析NMF结果
# FigureS3

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(clusterProfiler)
library(tidyr)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(RColorBrewer)
library(pheatmap)
library(enrichplot)
library(DESeq2)
library(venn)
library(NMF)
library(ggsci)

## 绘图设置
figure_dir <- "./results/figures/FigureS3/"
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

# NMF结果作图
figure_dir <- "./results/figures/FigureS3/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/02_tumor_states/tumor_states.Rdata")
rm(Expr_nneg_ls)
RNA_nmf <- Expr_nmf$mt
rm(Expr_nmf)
# nmf_survey
pdf(paste0(figure_dir, "S3A.pdf"),13,7)
plot(RNA_nmf$NMF1)
dev.off()
pdf(paste0(figure_dir, "S3B_1.pdf"),12,7)
consensusmap(RNA_nmf$NMF1)
dev.off()
pdf(paste0(figure_dir, "S3B_2.pdf"),12,12)
consensusmap(RNA_nmf$NMF1)
dev.off()
for (i in c(3,4,5)) {
  pdf(paste0(figure_dir, "S3C/rank",i,".pdf"),6,5)
  plot(silhouette(RNA_nmf$NMF2[[paste0("sub",i)]]),
       col = pal_nejm("default")(i), 
       main = paste0(i," clusters"), 
       cex = 1.2,
       cex.axis = 1.2,
       cex.lab = 1.2,
       cex.main = 1.2,
       cex.sub = 1.2)
  dev.off()
};rm(i)
#save(RNA_nmf, file = "./data/processed/FigureS3/S3.Rdata")
rm(list = ls());gc()






