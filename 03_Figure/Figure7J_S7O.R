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
figure_dir <- "./results/figures/FigureS8/"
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

# 野生肝癌细胞对RT+TA治疗的响应
# Figure S8A/S8B
load("./data/processed/my_colors.Rdata")
load("./data/processed/11_experiment_data/validated_mouse_wt_hepa16.Rdata")
# 转移
validated_mouse_metastasis$sd$groups <- factor(validated_mouse_metastasis$sd$groups, levels=c("Ctrl","RT","TA","RT_TA"))
pdf(paste0(figure_dir,"S8A.pdf"),2.2,2.8)
ggplot(validated_mouse_metastasis$sd, aes(x=groups,y=(number / 8),fill=groups)) +
  labs(x=NULL,y="Number of metastasis") +
  geom_col(aes(fill=groups, col=groups),width=0.7,show.legend = F)+
  scale_fill_manual(values=c(Ctrl=as.character("#FDBF6F"),
                             RT=as.character("#00CCFF"),
                             TA=as.character("#FF6633"),
                             RT_TA=as.character("#33A02C")))+
  scale_color_manual(values=c(Ctrl=as.character("#FDBF6F"),
                             RT=as.character("#00CCFF"),
                             TA=as.character("#FF6633"),
                             RT_TA=as.character("#33A02C")))+
  geom_errorbar(aes(x = groups, ymin = m.mean-(m.sd), ymax = m.mean+(m.sd)),col="black",
                width= 0.2,show.legend = F)+
  stat_compare_means(comparisons = list(c("TA","RT_TA"),c("RT","TA"),c("RT","RT_TA"),
                                        c("Ctrl","RT"),c("Ctrl","TA"),c("Ctrl","RT_TA")),
                     show.legend = F,
                     method = "t.test",
                     paired = F,size=3)
dev.off()
# 生存
source("./05_shared_library/survival_KM_coxph.R")
pdf(paste0(figure_dir,"S8B.pdf"),7,4)
iUniSurvival(validated_mouse_OS,igroup="groups",ititle=NULL,n=0.5,iscox=F)$plot +
  labs(x="Time (days)")+
  theme(legend.position = "right",
        line = element_line(size = 1),
        text = element_text(size = 24),
        title = element_text(size = 24),
        axis.title.x = element_text(size = 24),
        axis.title.y = element_text(size = 24),
        axis.ticks.x = element_line(size = 1),
        axis.ticks.y = element_line(size = 1),
        axis.line.x = element_line(size = 1),
        axis.line.y = element_line(size = 1),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        legend.text = element_text(size = 20),
        legend.title = element_text(size = 22),
        panel.grid = element_blank(),
        plot.background = element_blank(),
        plot.title = element_text(size = 24))
dev.off()
# 两两生存分析
pdf(paste0(figure_dir,"S8B_pair.pdf"),6,4)
iUniSurvival(validated_mouse_OS_pair$ctr_RT,igroup="groups",ititle=NULL,n=0.5,iscox=F)$plot
iUniSurvival(validated_mouse_OS_pair$ctr_TA,igroup="groups",ititle=NULL,n=0.5,iscox=F)$plot
iUniSurvival(validated_mouse_OS_pair$ctr_cb,igroup="groups",ititle=NULL,n=0.5,iscox=F)$plot
iUniSurvival(validated_mouse_OS_pair$RT_TA,igroup="groups",ititle=NULL,n=0.5,iscox=F)$plot
iUniSurvival(validated_mouse_OS_pair$RT_cb,igroup="groups",ititle=NULL,n=0.5,iscox=F)$plot
iUniSurvival(validated_mouse_OS_pair$TA_cb,igroup="groups",ititle=NULL,n=0.5,iscox=F)$plot
dev.off()
##
rm(list = ls());gc()

# Figure S7O/7J
# PVTT患者RT+TA治疗响应
figure_dir <- "./results/figures/FigureS8/"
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
# RT+TA治疗与TA治疗的生存时间比较
RT_TA_vs_TA_OS_sd$sd$groups <- factor(RT_TA_vs_TA_OS_sd$sd$groups, levels = c("TA","RT_TA"))
pdf(paste0(figure_dir,"07_RT_TA_vs_TA_OS.pdf"),1.7,2.0)
ggplot(RT_TA_vs_TA_OS_sd$sd,aes(x=groups,y=futime,fill=groups)) +
  labs(x=NULL,y="OS (days)") +
  geom_boxplot(aes(fill=groups),width=0.7,show.legend = F)+
  scale_fill_manual(values=c(TA=as.character(high_low_col["low"]),
                             RT_TA=as.character(high_low_col["high"])))+
  stat_compare_means(comparisons = list(c("TA","RT_TA")),
                     show.legend = F,
                     method = "wilcox.test",
                     paired = F)
dev.off()
rm(list = ls());gc()






