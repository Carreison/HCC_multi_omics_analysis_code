# RT+TA治疗的临床和实验验证
# FigureS8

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


# Figure S7O/7J
# PVTT患者RT+TA治疗响应
figure_dir <- "./results/figures/Figure7/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/11_experiment_data/clinical_RT_TA.Rdata")
validated_clinical_AFP_size[validated_clinical_AFP_size$Data == "AFP(ng/mL)", "Measure"] <- 
  log10(validated_clinical_AFP_size[validated_clinical_AFP_size$Data == "AFP(ng/mL)", "Measure"])
# AFP和肿瘤大小
pdf(paste0(figure_dir,"S7O.pdf"),4.5,5.5)
ggplot(validated_clinical_AFP_size,aes(x=Time,y=Measure,col=Patients))+
  labs(x="Time since treatment start (days)")+
  geom_point(aes(fill=Patients))+
  geom_line(aes(group=Patients))+
  geom_hline(yintercept = log10(200), lty=4, col="black")+
  #geom_smooth(formula = 'y ~ x', col="black",method = "loess")+
  theme(legend.position = "top")+
  facet_grid(Data ~ ., scales = "free")
dev.off()
# DIPK1B与PVTT患者RT+TA治疗响应的相关性
validated_clinical_OS_DIPK1B_cor <- cor.test(subset(validated_clinical_OS_PFS, !is.na(DIPK1B))$DIPK1B, 
                                             subset(validated_clinical_OS_PFS, !is.na(DIPK1B))$OS, method = "pearson")
validated_clinical_PFS_DIPK1B_cor <- cor.test(subset(validated_clinical_OS_PFS, !is.na(DIPK1B))$DIPK1B, 
                                              subset(validated_clinical_OS_PFS, !is.na(DIPK1B))$PFS, method = "pearson")
pdf(paste0(figure_dir,"7J_OS.pdf"),3,2.8)
ggplot(subset(validated_clinical_OS_PFS, !is.na(DIPK1B)), aes(x=DIPK1B, y=OS))+
  labs(x="DIPK1B", y="OS (days)")+
  geom_point(size=1)+
  geom_smooth(formula = 'y ~ x', method = "lm", se=FALSE)+
  annotate(geom="text", x=4, y=400, size=5, 
           label=paste0("Pearson's correlation",";",
                        "n=",nrow(subset(validated_clinical_OS_PFS, !is.na(DIPK1B))),";",
                        "p=",signif(validated_clinical_OS_DIPK1B_cor$p.value, digits = 2),";",
                        "cor=",signif(validated_clinical_OS_DIPK1B_cor$estimate, digits = 2)))
dev.off()
pdf(paste0(figure_dir,"7J_PFS.pdf"),3,2.8)
ggplot(subset(validated_clinical_OS_PFS, !is.na(DIPK1B)), aes(x=DIPK1B, y=PFS))+
  labs(x="DIPK1B", y="PFS (days)")+
  geom_point(size=1)+
  geom_smooth(formula = 'y ~ x', method = "lm", se=FALSE)+
  annotate(geom="text", x=4, y=400, size=5, 
           label=paste0("Pearson's correlation",";",
                        "n=",nrow(subset(validated_clinical_OS_PFS, !is.na(DIPK1B))),";",
                        "p=",signif(validated_clinical_PFS_DIPK1B_cor$p.value, digits = 2),";",
                        "cor=",signif(validated_clinical_PFS_DIPK1B_cor$estimate, digits = 2)))
dev.off()

rm(list = ls());gc()






