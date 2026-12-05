# DIPK1B功能验证
# FigureS6; FigureS7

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
figure_dir <- "./results/figures/FigureS6_S7/"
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

# DIPK1B敲降与过表达对PSMB表达的影响，qPCR实验
load("./data/processed/my_colors.Rdata")
load("./data/processed/11_experiment_data/DIPK1B_KD_OE_qPCR.Rdata")
DIPK1B_KD_OE_qPCR$KD$sd$Gene <- factor(DIPK1B_KD_OE_qPCR$KD$sd$Gene, levels = c("PSMB5","PSMB6","PSMB7","PSMB8","PSMB9","PSMB10"))
#
for (i in c("KD","OE")) {
  tmp_col <- c(as.character(high_low_col["low"]),as.character(high_low_col["high"]))
  names(tmp_col) <- c("Ctrl",i)
  for (j in c("Hepa1-6","Huh7")) {
    for (k in c("PSMB5_PSMB6_PSMB7","PSMB8_PSMB9_PSMB10")) {
      tmp_pdf <- paste0(figure_dir,"01_DIPK1B_",i,"_",j,"_",k,".pdf")
      tmp_genes <- strsplit(k, split="_")[[1]]
      tmp_dt <- subset(DIPK1B_KD_OE_qPCR[[i]]$sd, Cell == j & Gene %in% tmp_genes)
      tmp_dt$Gene <- factor(tmp_dt$Gene, levels = tmp_genes)
      tmp_p <- ggplot(tmp_dt,aes(x=Group,y=(Expr / 3),col=Group)) +
        labs(y="Expression",x=NULL) +
        geom_col(aes(fill=Group,col=Group),width=0.7,show.legend = F)+
        stat_compare_means(comparisons = list(c("Ctrl",i)),
                           show.legend = F,
                           method = "t.test",
                           paired = F)+
        scale_fill_manual(values=tmp_col)+
        scale_color_manual(values=tmp_col)+
        geom_errorbar(aes(x = Group, ymin = m.mean-(m.sd), ymax = m.mean+(m.sd)),col="black",
                      width= 0.2,show.legend = F)+
        facet_grid(. ~ Gene,scales = "fixed")
      pdf(tmp_pdf, 3.5, 2.5)
      print(tmp_p)
      dev.off()
      rm(tmp_pdf, tmp_genes, tmp_p, tmp_dt)
    };rm(k)
  };rm(j)
  rm(tmp_col)
};rm(i)

# 放疗的qPCR
load("./data/processed/11_experiment_data/RT_qPCR_main_sd.Rdata")
for (i in c("RT")) {
  tmp_col <- c(as.character(high_low_col["low"]),as.character(high_low_col["high"]))
  names(tmp_col) <- c("Ctrl",i)
  for (j in c("Hepa1-6","Huh7","organoids")) {
    for (k in c("AFP_DIPK1B_GPC3")) {
      tmp_pdf <- paste0(figure_dir,"02_DIPK1B_",i,"_",j,"_",k,".pdf")
      tmp_genes <- strsplit(k, split="_")[[1]]
      tmp_dt <- subset(RT_qPCR_main_sd$sd, Cell == j & Gene %in% tmp_genes)
      tmp_dt$Gene <- factor(tmp_dt$Gene, levels = tmp_genes)
      tmp_p <- ggplot(tmp_dt,aes(x=Group,y=(Expr / 3),col=Group)) +
        labs(y="Expression",x=NULL) +
        geom_col(aes(fill=Group,col=Group),width=0.7,show.legend = F)+
        stat_compare_means(comparisons = list(c("Ctrl",i)),
                           show.legend = F,
                           method = "t.test",
                           paired = F)+
        scale_fill_manual(values=tmp_col)+
        scale_color_manual(values=tmp_col)+
        geom_errorbar(aes(x = Group, ymin = m.mean-(m.sd), ymax = m.mean+(m.sd)),col="black",
                      width= 0.2,show.legend = F)+
        facet_grid(. ~ Gene,scales = "fixed")
      pdf(tmp_pdf, 3.5, 2.5)
      print(tmp_p)
      dev.off()
      rm(tmp_pdf, tmp_genes, tmp_p, tmp_dt)
    };rm(k)
  };rm(j)
  rm(tmp_col)
};rm(i)
#
for (i in c("RT")) {
  tmp_col <- c(as.character(high_low_col["low"]),as.character(high_low_col["high"]))
  names(tmp_col) <- c("Ctrl",i)
  for (j in c("Hepa1-6","Huh7","organoids")) {
    for (k in c("MHCI","PD-L1")) {
      tmp_pdf <- paste0(figure_dir,"02_DIPK1B_",i,"_",j,"_",k,".pdf")
      tmp_genes <- strsplit(k, split="_")[[1]]
      tmp_dt <- subset(RT_qPCR_main_sd$sd, Cell == j & Gene %in% tmp_genes)
      tmp_dt$Gene <- factor(tmp_dt$Gene, levels = tmp_genes)
      tmp_p <- ggplot(tmp_dt,aes(x=Group,y=(Expr / 3),col=Group)) +
        labs(y="Expression",x=NULL) +
        geom_col(aes(fill=Group,col=Group),width=0.7,show.legend = F)+
        stat_compare_means(comparisons = list(c("Ctrl",i)),
                           show.legend = F,
                           method = "t.test",
                           paired = F)+
        scale_fill_manual(values=tmp_col)+
        scale_color_manual(values=tmp_col)+
        geom_errorbar(aes(x = Group, ymin = m.mean-(m.sd), ymax = m.mean+(m.sd)),col="black",
                      width= 0.2,show.legend = F)+
        facet_grid(. ~ Gene,scales = "fixed")
      pdf(tmp_pdf, 1.7, 2.5)
      print(tmp_p)
      dev.off()
      rm(tmp_pdf, tmp_genes, tmp_p, tmp_dt)
    };rm(k)
  };rm(j)
  rm(tmp_col)
};rm(i)

#
for (i in c("OE")) {
  tmp_col <- c(as.character(high_low_col["low"]),as.character(high_low_col["high"]))
  names(tmp_col) <- c("Ctrl",i)
  for (j in c("Hepa1-6","Huh7")) {
    for (k in c("MHCI","PD-L1")) {
      tmp_pdf <- paste0(figure_dir,"03_DIPK1B_",i,"_",j,"_",k,".pdf")
      tmp_genes <- strsplit(k, split="_")[[1]]
      tmp_dt <- subset(DIPK1B_KD_OE_qPCR[[i]]$sd, Cell == j & Gene %in% tmp_genes)
      tmp_dt$Gene <- factor(tmp_dt$Gene, levels = tmp_genes)
      tmp_p <- ggplot(tmp_dt,aes(x=Group,y=(Expr / 3),col=Group)) +
        labs(y="Expression",x=NULL) +
        geom_col(aes(fill=Group,col=Group),width=0.7,show.legend = F)+
        stat_compare_means(comparisons = list(c("Ctrl",i)),
                           show.legend = F,
                           method = "t.test",
                           paired = F)+
        scale_fill_manual(values=tmp_col)+
        scale_color_manual(values=tmp_col)+
        geom_errorbar(aes(x = Group, ymin = m.mean-(m.sd), ymax = m.mean+(m.sd)),col="black",
                      width= 0.2,show.legend = F)+
        facet_grid(. ~ Gene,scales = "fixed")
      pdf(tmp_pdf, 1.7, 2.5)
      print(tmp_p)
      dev.off()
      rm(tmp_pdf, tmp_genes, tmp_p, tmp_dt)
    };rm(k)
  };rm(j)
  rm(tmp_col)
};rm(i)








