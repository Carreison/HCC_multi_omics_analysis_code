# DIPK1B功能验证
# FigureS5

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
figure_dir <- "./results/figures/FigureS5/"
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

# DIPK1B过表达和敲降细胞
load("./data/processed/my_colors.Rdata")
load("./data/processed/11_experiment_data/DIPK1B_OE_KD_cells.Rdata")
# 细胞实验
for (i in names(DIPK1B_OE_KD_cells)) {
  # 首先创建当前i对应的子目录
  sub_dir <- paste0(figure_dir, "DIPK1B_", i, "_growth/")
  dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
  tmp_col <- c(as.character(high_low_col["low"]),as.character(high_low_col["high"]))
  names(tmp_col) <- c("Ctrl",i)
  # CrystalViolet图
  pdf(paste0(figure_dir,"DIPK1B_",i,"_growth/","DIPK1B_",i,"_CrystalViolet.pdf"),2.2,2.2)
  p1 <- ggplot(DIPK1B_OE_KD_cells[[i]]$CrystalViolet$sd,aes(x=Groups,y=(OD_600nm / 3),col=Groups)) +
    labs(y="Crystal violet",x=NULL) +
    geom_col(aes(fill=Groups,col=Groups),width=0.7,show.legend = F)+
    stat_compare_means(comparisons = list(c("Ctrl",i)),
                       show.legend = F,
                       method = "t.test",
                       paired = F,size=3)+
    scale_fill_manual(values=tmp_col)+
    scale_color_manual(values=tmp_col)+
    geom_errorbar(aes(x = Groups, ymin = m.mean-(m.sd), ymax = m.mean+(m.sd)),col="black",
                  width= 0.2,show.legend = F)+
    facet_grid(.~Cells,scales = "free")
  print(p1)
  dev.off()
  # Huh7
  pdf(paste0(figure_dir,"DIPK1B_",i,"_growth/","DIPK1B_",i,"_MTT_Huh7.pdf"),3.7,1.5)
  p2 <- ggplot(DIPK1B_OE_KD_cells[[i]]$Huh7$sd, aes(x=Days, y=OD_490nm, color=Groups))+ 
    labs(y = "MTT OD(490nm)")+
    geom_errorbar(aes(x = Days, ymin = m.mean-(m.sd), ymax = m.mean+(m.sd), col=Groups),
                  width= 0.2,show.legend = F)+
    geom_line(aes(y=`m.mean`)) + 
    geom_point(aes(y=`m.mean`),shape=15)+
    scale_x_continuous(breaks = c(1,2,3,4,5,6,7))+
    scale_y_continuous(breaks = seq(0.2,1.0,0.2))+
    scale_color_manual(values=tmp_col) 
  print(p2)
  dev.off()
  #
  pdf(paste0(figure_dir,"DIPK1B_",i,"_growth/","DIPK1B_",i,"_MTT_Huh7_2.pdf"),5,5)
  p3 <- ggplot(DIPK1B_OE_KD_cells[[i]]$Huh7$sd,aes(x=Groups,y=OD_490nm,col=Groups))+
    geom_boxplot(position = "identity")+
    stat_compare_means(comparisons = list(c("Ctrl",i)),
                       show.legend = F,
                       method = "t.test",
                       paired = F,size=3)+
    facet_grid(.~Days,scales = "free") 
  print(p3)
  dev.off()
  # Hepa1-6
  pdf(paste0(figure_dir,"DIPK1B_",i,"_growth/","DIPK1B_",i,"_MTT_Hepa1_6.pdf"),3.7,1.5)
  p4 <- ggplot(DIPK1B_OE_KD_cells[[i]]$Hepa1_6$sd, aes(x=Days, y=OD_490nm, color=Groups))+ 
    labs(y = "MTT OD(490nm)")+
    geom_errorbar(aes(x = Days, ymin = m.mean-(m.sd), ymax = m.mean+(m.sd), col=Groups),
                  width= 0.2,show.legend = F)+
    geom_line(aes(y=`m.mean`)) + 
    geom_point(aes(y=`m.mean`),shape=15)+
    scale_x_continuous(breaks = c(1,2,3,4,5,6,7))+
    scale_y_continuous(breaks = seq(0.2,1.0,0.2))+
    scale_color_manual(values=tmp_col) 
  print(p4)
  dev.off()
  #
  pdf(paste0(figure_dir,"DIPK1B_",i,"_growth/","DIPK1B_",i,"_MTT_Hepa1_6_2.pdf"),5,5)
  p5 <- ggplot(DIPK1B_OE_KD_cells[[i]]$Hepa1_6$sd,aes(x=Groups,y=OD_490nm,col=Groups))+
    geom_boxplot(position = "identity")+
    stat_compare_means(comparisons = list(c("Ctrl",i)),
                       show.legend = F,
                       method = "t.test",
                       paired = F,size=3)+
    facet_grid(.~Days,scales = "free") 
  print(p5)
  dev.off()
  rm(tmp_col,p1,p2,p3,p4,p5)
};rm(i)
rm(list = ls());gc()


