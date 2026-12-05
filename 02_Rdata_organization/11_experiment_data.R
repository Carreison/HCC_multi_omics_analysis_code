# 整理实验验证数据

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(tidyr)
library(dplyr)
library(ggplot2)
library(ggpubr)

# 响应T+A治疗的免疫组化数据
MPF_P1 <- read.xlsx("./results/tables/IHC_P1.xlsx", sheet=1, colNames = T, rowNames = T)
MPF_P1 <- as.data.frame(t(MPF_P1))
colnames(MPF_P1) <- c("MHCI+cells","CD8+cells","PDL1+cells","CD3+cells","CD3+GZMB+cells","T:%MHCI","HepPar1+cells","GZMB+cells")
MPF_P1$AXTC <- rownames(MPF_P1)
MPF_P1_codes <- read.xlsx("./results/tables/IHC_P1.xlsx", sheet=2, colNames = T, rowNames = F)
colnames(MPF_P1_codes) <- c("AXTC", "Case.no.")
MPF_P1 <- merge(MPF_P1_codes, MPF_P1, by="AXTC")
clinic_info <- read.xlsx("./results/tables/clinical_code.xlsx", sheet = 1)
clinic_info <- clinic_info[,c("Sample.no.","Case.no.")]
load("./data/clinical/clinical_info.Rdata")
clinic_Rd <- clinical
clinic_info <- merge(clinic_info, clinic_Rd[,c("Sample.no.","Radiotherapy")], by="Sample.no.")
colnames(clinic_info) <- c("Samples", "Case.no.", "Radiotherapy")
MPF_P1 <- merge(clinic_info, MPF_P1, by="Case.no.")
MPF_P1$Samples <- paste0(MPF_P1$Samples, "T")
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
RNA_sub3$Tissues <- factor(RNA_sub3$Tissues, levels = c("PT","PVTT"))
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, omics_gsva, paired_smps)
all(MPF_P1$Samples %in% RNA_sub3$Samples)
MPF_P1 <- merge(RNA_sub3[,c("Samples","sub3")], MPF_P1, by="Samples")
# AXTC068P1T51931, AXTC068P1T51932, AXTC068P1T51809, AXTC068P1T51874这四个样本GZMB染色异常
# 其中AXTC068P1T51931的CD3其实也很高，可能是正确的，但AXTC068P1T51932, AXTC068P1T51809, AXTC068P1T51874这三个就基本没有CD3，而GZMB在肿瘤细胞上
MPF_P1[MPF_P1$AXTC %in% c("AXTC068P1T51931", "AXTC068P1T51932", "AXTC068P1T51809", "AXTC068P1T51874"),c("CD3+GZMB+cells","GZMB+cells")] <- NA
MPF_P1$sub3 <- factor(MPF_P1$sub3,levels = c("Mb","Ie","Id"))
#save(MPF_P1, file = "./data/processed/11_experiment_data/MPF_P1.Rdata")
rm(list = ls());gc()

############
# 对一部分实验验证的数据进行整理
# FAM69B对荷瘤小鼠生存和T+A治疗的抵抗
# 转移结节数
FAM69B_mouse_metastasis <- read.xlsx("./results/tables/mouse_metastasis.xlsx")
FAM69B_mouse_metastasis_sm<-data.frame()
for (ttm in unique(FAM69B_mouse_metastasis$treatment)) {
  tmp_dt <- FAM69B_mouse_metastasis[FAM69B_mouse_metastasis$treatment == ttm,]
  for (i in unique(tmp_dt$groups)) {
    tmp <- tmp_dt[tmp_dt$groups == i,]
    FAM69B_mouse_metastasis_sm <- rbind(FAM69B_mouse_metastasis_sm,data.frame(treatment=ttm,
                                                                              groups=i,
                                                                              m.means=mean(tmp[,"number"]),
                                                                              m.sd=sd(tmp[,"number"])))
    rm(tmp)
  };rm(i)
  rm(tmp_dt)
};rm(ttm)
FAM69B_mouse_metastasis_sd <- merge(FAM69B_mouse_metastasis,FAM69B_mouse_metastasis_sm,by=c("treatment","groups"))
FAM69B_mouse_metastasis_sd$groups <- factor(FAM69B_mouse_metastasis_sd$groups,levels = c("Ctrl","KD","OE","Ctrl_Anti_IFNG","KD_Anti_IFNG"))
ggplot(subset(FAM69B_mouse_metastasis_sd, treatment == "KnockDown"),
       aes(x=groups,y=number,col=groups)) +
  geom_boxplot(outlier.size = 0.5,width=0.7,show.legend = F)+
  stat_compare_means(comparisons = list(c("Ctrl","KD")),
                     show.legend = F,
                     method = "t.test",
                     paired = F,size=3)
ggplot(subset(FAM69B_mouse_metastasis_sd, treatment == "OverExpressed"),
       aes(x=groups,y=number,col=groups)) +
  geom_boxplot(outlier.size = 0.5,width=0.7,show.legend = F)+
  stat_compare_means(comparisons = list(c("Ctrl","OE")),
                     show.legend = F,
                     method = "t.test",
                     paired = F,size=3)
ggplot(subset(FAM69B_mouse_metastasis_sd, treatment == "AntiIFNG"),
       aes(x=groups,y=number,col=groups)) +
  geom_boxplot(outlier.size = 0.5,width=0.7,show.legend = F)+
  stat_compare_means(comparisons = list(c("Ctrl","KD"),c("Ctrl_Anti_IFNG","KD_Anti_IFNG")),
                     show.legend = F,
                     method = "t.test",
                     paired = F,size=3)
FAM69B_mouse_metastasis_ls <- list(num=FAM69B_mouse_metastasis, 
                                   sd=FAM69B_mouse_metastasis_sd,
                                   sm=FAM69B_mouse_metastasis_sm)
# 生存分析
FAM69B_mouse_OS <- read.xlsx("./results/tables/mouse_OS.xlsx")
colnames(FAM69B_mouse_OS) <- c("futime","fustat","groups","treatment")
FAM69B_mouse_OS$groups <- factor(FAM69B_mouse_OS$groups,levels = c("Ctrl","KD","OE","Ctrl_Anti_IFNG","KD_Anti_IFNG"))
# 分别计算两两比较的p值
# Knock down
FAM69B_mouse_OS_KD_ctrl_KD <- FAM69B_mouse_OS[FAM69B_mouse_OS$treatment %in% c("KnockDown"),]
FAM69B_mouse_OS_KD_ctrl_KD$groups <- factor(FAM69B_mouse_OS_KD_ctrl_KD$groups,levels = c("Ctrl","KD"))
# Over-expression
FAM69B_mouse_OS_OE_ctrl_OE <- FAM69B_mouse_OS[FAM69B_mouse_OS$treatment %in% c("OverExpressed"),]
FAM69B_mouse_OS_OE_ctrl_OE$groups <- factor(FAM69B_mouse_OS_OE_ctrl_OE$groups,levels = c("Ctrl","OE"))
# AntiIFNG
# 分别计算两两比较的p值
FAM69B_mouse_AntiIFNG <- FAM69B_mouse_OS[FAM69B_mouse_OS$treatment == "AntiIFNG",]
#
FAM69B_mouse_AntiIFNG_ctrl_KD <- FAM69B_mouse_AntiIFNG[FAM69B_mouse_AntiIFNG$groups %in% c("Ctrl","KD"),]
FAM69B_mouse_AntiIFNG_ctrl_KD$groups <- factor(FAM69B_mouse_AntiIFNG_ctrl_KD$groups,levels = c("Ctrl","KD"))
#
FAM69B_mouse_AntiIFNG_ctrlA_KDA <- FAM69B_mouse_AntiIFNG[FAM69B_mouse_AntiIFNG$groups %in% c("Ctrl_Anti_IFNG","KD_Anti_IFNG"),]
FAM69B_mouse_AntiIFNG_ctrlA_KDA$groups <- factor(FAM69B_mouse_AntiIFNG_ctrlA_KDA$groups,levels = c("Ctrl_Anti_IFNG","KD_Anti_IFNG"))
#
FAM69B_mouse_AntiIFNG_ctrl_ctrlA <- FAM69B_mouse_AntiIFNG[FAM69B_mouse_AntiIFNG$groups %in% c("Ctrl","Ctrl_Anti_IFNG"),]
FAM69B_mouse_AntiIFNG_ctrl_ctrlA$groups <- factor(FAM69B_mouse_AntiIFNG_ctrl_ctrlA$groups,levels = c("Ctrl","Ctrl_Anti_IFNG"))
#
FAM69B_mouse_AntiIFNG_KD_KDA <- FAM69B_mouse_AntiIFNG[FAM69B_mouse_AntiIFNG$groups %in% c("KD","KD_Anti_IFNG"),]
FAM69B_mouse_AntiIFNG_KD_KDA$groups <- factor(FAM69B_mouse_AntiIFNG_KD_KDA$groups,levels = c("KD","KD_Anti_IFNG"))
##
FAM69B_mouse_OS_pair <- list(ctrl_KD=FAM69B_mouse_AntiIFNG_ctrl_KD,
                             ctrlA_KDA=FAM69B_mouse_AntiIFNG_ctrlA_KDA,
                             ctrl_ctrlA=FAM69B_mouse_AntiIFNG_ctrl_ctrlA,
                             KD_KDA=FAM69B_mouse_AntiIFNG_KD_KDA)
rm(FAM69B_mouse_AntiIFNG_ctrl_KD,FAM69B_mouse_AntiIFNG_ctrlA_KDA,FAM69B_mouse_AntiIFNG_ctrl_ctrlA,FAM69B_mouse_AntiIFNG_KD_KDA)
FAM69B_mouse_OS_ls <- list(KD=FAM69B_mouse_OS_KD_ctrl_KD,
                           OE=FAM69B_mouse_OS_OE_ctrl_OE,
                           antiIFNG=FAM69B_mouse_AntiIFNG,
                           antiIFNG_paired=FAM69B_mouse_OS_pair)
##
FAM69B_mouse <- list(metastasis=FAM69B_mouse_metastasis_ls,
                     OS=FAM69B_mouse_OS_ls)
#save(FAM69B_mouse, file = "./data/processed/11_experiment_data/FAM69B_mouse.Rdata")
rm(list = ls());gc()

# DIPK1B pulldown
FAM69B_res <- read.xlsx("./data/rawdata/FAM69B_pulldown/XB02440DI_结题报告/FAM69B/2-Basic_analysis/MS_identified_information.xlsx",
                        sheet = "Protein_ident", colNames = T)
FAM69B_res$norm_int <- FAM69B_res$Intensity.FAM69B / sum(FAM69B_res$Intensity.FAM69B) * 1000
control_res <- read.xlsx("./data/rawdata/FAM69B_pulldown/XB02440DI_结题报告/control/2-Basic_analysis/MS_identified_information.xlsx",
                         sheet = "Protein_ident", colNames = T)
control_res$norm_int <- control_res$Intensity.contral / sum(control_res$Intensity.contral) * 1000
FAM69B_res <- FAM69B_res[order(FAM69B_res$norm_int, decreasing = F),]
FAM69B_res$ind <- 1:nrow(FAM69B_res)
FAM69B_res$log_int <- log2(FAM69B_res$norm_int)
control_res <- control_res[order(control_res$norm_int, decreasing = F),]
control_res$ind <- 1:nrow(control_res)
control_res$log_int <- log2(control_res$norm_int)
FAM69B_control <- merge(control_res, FAM69B_res, all=T, by="Gene.name")
FAM69B_control[is.na(FAM69B_control$ind.y),"ind.y"] <- 0
FAM69B_control[is.na(FAM69B_control$ind.x),"ind.x"] <- 0
FAM69B_control[is.na(FAM69B_control$log_int.x),"log_int.x"] <- min(FAM69B_control[!is.na(FAM69B_control$log_int.x),"log_int.x"]) - 1
FAM69B_control[is.na(FAM69B_control$log_int.y),"log_int.y"] <- min(FAM69B_control[!is.na(FAM69B_control$log_int.y),"log_int.y"]) - 1
FAM69B_control[grep("ANP32",FAM69B_control$Gene.name),"Gene.name"]
#save(FAM69B_control, file = "./data/processed/11_experiment_data/DIPK1B_pulldown.Rdata")
rm(list = ls());gc()

# DIPK1B过表达PVTT小鼠模型，TA+RT治疗
# 转移结节数
FAM69B_mouse_metastasis <- read.xlsx("./results/tables/FAM69B_cells_PVTT_mouse_metastasis.xlsx")
FAM69B_mouse_metastasis_sm<-data.frame()
for (i in unique(FAM69B_mouse_metastasis$groups)) {
  tmp <- FAM69B_mouse_metastasis[FAM69B_mouse_metastasis$groups == i,]
  FAM69B_mouse_metastasis_sm <- rbind(FAM69B_mouse_metastasis_sm,data.frame(groups=i,
                                                                            m.means=mean(tmp[,"number"]),
                                                                            m.sd=sd(tmp[,"number"])))
  rm(tmp)
};rm(i)
FAM69B_mouse_metastasis_sd <- merge(FAM69B_mouse_metastasis,FAM69B_mouse_metastasis_sm,by="groups")
FAM69B_mouse_metastasis_sd$groups <- factor(FAM69B_mouse_metastasis_sd$groups,levels = c("P23","FAM69B","P23_TA","FAM69B_TA","FAM69B_RT_TA"))
FAM69B_mouse_metastasis_lst <- list(c("P23","FAM69B"),c("P23","P23_TA"),c("FAM69B","FAM69B_TA"),c("P23_TA","FAM69B_TA"),c("FAM69B_TA","FAM69B_RT_TA"))
ggplot(FAM69B_mouse_metastasis_sd,aes(x=groups,y=number,col=groups)) +
  geom_boxplot(outlier.size = 0.5,width=0.7,show.legend = F)+
  stat_compare_means(comparisons = FAM69B_mouse_metastasis_lst,
                     show.legend = F,
                     method = "wilcox.test",
                     paired = F,size=3)
FAM69B_mouse_metastasis_ls <- list(dt=FAM69B_mouse_metastasis,
                                   sd=FAM69B_mouse_metastasis_sd,
                                   sm=FAM69B_mouse_metastasis_sm,
                                   wlst=FAM69B_mouse_metastasis_lst)
rm(FAM69B_mouse_metastasis,FAM69B_mouse_metastasis_sd,FAM69B_mouse_metastasis_sm,FAM69B_mouse_metastasis_lst)
# 生存分析
FAM69B_mouse_OS <- read.xlsx("./results/tables/FAM69B_cells_PVTT_mouse_OS.xlsx")
colnames(FAM69B_mouse_OS) <- c("futime","fustat","groups")
FAM69B_mouse_OS$groups <- factor(FAM69B_mouse_OS$groups,levels = c("P23","FAM69B","P23_TA","FAM69B_TA","FAM69B_RT_TA"))
# 分别计算两两比较的p值
FAM69B_mouse_OS_ctr_FAM69B <- FAM69B_mouse_OS[FAM69B_mouse_OS$groups %in% c("P23","FAM69B"),]
FAM69B_mouse_OS_ctr_FAM69B$groups <- factor(FAM69B_mouse_OS_ctr_FAM69B$groups,levels = c("P23","FAM69B"))
FAM69B_mouse_OS_ctr_FAM69B_TA <- FAM69B_mouse_OS[FAM69B_mouse_OS$groups %in% c("FAM69B","FAM69B_TA"),]
FAM69B_mouse_OS_ctr_FAM69B_TA$groups <- factor(FAM69B_mouse_OS_ctr_FAM69B_TA$groups,levels = c("FAM69B","FAM69B_TA"))
FAM69B_mouse_OS_ctr_FAM69B_RT <- FAM69B_mouse_OS[FAM69B_mouse_OS$groups %in% c("FAM69B_TA","FAM69B_RT_TA"),]
FAM69B_mouse_OS_ctr_FAM69B_RT$groups <- factor(FAM69B_mouse_OS_ctr_FAM69B_RT$groups,levels = c("FAM69B_TA","FAM69B_RT_TA"))
FAM69B_mouse_OS_P23_TA <- FAM69B_mouse_OS[FAM69B_mouse_OS$groups %in% c("P23","P23_TA"),]
FAM69B_mouse_OS_P23_TA$groups <- factor(FAM69B_mouse_OS_P23_TA$groups,levels = c("P23","P23_TA"))
FAM69B_mouse_OS_P23_FAM69B <- FAM69B_mouse_OS[FAM69B_mouse_OS$groups %in% c("P23_TA","FAM69B_TA"),]
FAM69B_mouse_OS_P23_FAM69B$groups <- factor(FAM69B_mouse_OS_P23_FAM69B$groups,levels = c("P23_TA","FAM69B_TA"))
##
FAM69B_mouse_OS_pair <- list(ctr_FAM69B=FAM69B_mouse_OS_ctr_FAM69B,ctr_FAM69B_TA=FAM69B_mouse_OS_ctr_FAM69B_TA,
                             ctr_FAM69B_RT=FAM69B_mouse_OS_ctr_FAM69B_RT,P23_TA=FAM69B_mouse_OS_P23_TA,
                             P23_FAM69B=FAM69B_mouse_OS_P23_FAM69B)
rm(FAM69B_mouse_OS_ctr_FAM69B,FAM69B_mouse_OS_ctr_FAM69B_TA,FAM69B_mouse_OS_ctr_FAM69B_RT,FAM69B_mouse_OS_P23_TA,FAM69B_mouse_OS_P23_FAM69B)
FAM69B_mouse_OS_ls <- list(all=FAM69B_mouse_OS,
                           paired=FAM69B_mouse_OS_pair)
#
FAM69B_mouse_TA_RT <- list(metastasis=FAM69B_mouse_metastasis_ls,
                           OS=FAM69B_mouse_OS_ls)
#save(FAM69B_mouse_TA_RT, file = "./data/processed/11_experiment_data/FAM69B_mouse_TA_RT.Rdata")
rm(list = ls());gc()

##########################
# 20241020
# DIPK1B对OT1细胞杀伤能力的影响
source("./05_shared_library/iProcessExperimentalData_v2.R")
DIPK1B_OT1_killing <- read.xlsx("./results/tables/a05_DIPK1B_OT1_killing/OT1_killing.xlsx")
DIPK1B_OT1_killing_sd <- f_sd_mean(idf=DIPK1B_OT1_killing, igroups=c("groups", "Tcell2Tumor"), ivalue="number")
DIPK1B_OT1_killing_sd$sd$groups <- factor(DIPK1B_OT1_killing_sd$sd$groups,levels = c("Ctrl_OT1","Ctrl_OVA_OT1","DIPK1B_OT1","DIPK1B_OVA_OT1"))
DIPK1B_OT1_killing_sd$sd$Tcell2Tumor <- factor(DIPK1B_OT1_killing_sd$sd$Tcell2Tumor, levels = c("0:1","1:9","1:3","1:1"))
#save(DIPK1B_OT1_killing_sd, file="./data/processed/11_experiment_data/DIPK1B_OT1_killing_sd.Rdata")
rm(list = ls());gc()

# PIAS1(1-50aa)对DIPK1B的拮抗作用的小鼠实验
# 转移
source("./05_shared_library/iProcessExperimentalData_v2.R")
DIPK1B_PIAS1_50aa_metastasis <- read.xlsx("./results/tables/b11_PIAS1_1_50_DIPK1B_OS/FAM69B_PIAS1_50aa_PVTT_mouse_metastasis.xlsx")
DIPK1B_PIAS1_50aa_metastasis_sd <- f_sd_mean(idf=DIPK1B_PIAS1_50aa_metastasis, igroups=c("groups"), ivalue="number")
DIPK1B_PIAS1_50aa_metastasis_sd$sd$groups <- factor(DIPK1B_PIAS1_50aa_metastasis_sd$sd$groups,levels = c("Ctrl","DIPK1B","DIPK1B_PIAS1_50aa"))
#生存
DIPK1B_PIAS1_50aa_OS <- read.xlsx("./results/tables/b11_PIAS1_1_50_DIPK1B_OS/FAM69B_PIAS1_50aa_PVTT_mouse_OS.xlsx")
colnames(DIPK1B_PIAS1_50aa_OS) <- c("futime","fustat","groups")
DIPK1B_PIAS1_50aa_OS$groups <- factor(DIPK1B_PIAS1_50aa_OS$groups,levels = c("Ctrl","DIPK1B","DIPK1B_PIAS1_50aa"))
# 分别计算两两比较的p值
DIPK1B_PIAS1_50aa_OS_ctr_DIPK1B <- DIPK1B_PIAS1_50aa_OS[DIPK1B_PIAS1_50aa_OS$groups %in% c("Ctrl","DIPK1B"),]
DIPK1B_PIAS1_50aa_OS_ctr_DIPK1B$groups <- factor(DIPK1B_PIAS1_50aa_OS_ctr_DIPK1B$groups,levels = c("Ctrl","DIPK1B"))
DIPK1B_PIAS1_50aa_OS_DIPK1B_50aa <- DIPK1B_PIAS1_50aa_OS[DIPK1B_PIAS1_50aa_OS$groups %in% c("DIPK1B","DIPK1B_PIAS1_50aa"),]
DIPK1B_PIAS1_50aa_OS_DIPK1B_50aa$groups <- factor(DIPK1B_PIAS1_50aa_OS_DIPK1B_50aa$groups,levels = c("DIPK1B","DIPK1B_PIAS1_50aa"))
DIPK1B_PIAS1_50aa_OS_ctr_50aa <- DIPK1B_PIAS1_50aa_OS[DIPK1B_PIAS1_50aa_OS$groups %in% c("Ctrl","DIPK1B_PIAS1_50aa"),]
DIPK1B_PIAS1_50aa_OS_ctr_50aa$groups <- factor(DIPK1B_PIAS1_50aa_OS_ctr_50aa$groups,levels = c("Ctrl","DIPK1B_PIAS1_50aa"))
##
DIPK1B_PIAS1_50aa_OS_pair <- list(ctr_DIPK1B=DIPK1B_PIAS1_50aa_OS_ctr_DIPK1B,
                                  DIPK1B_50aa=DIPK1B_PIAS1_50aa_OS_DIPK1B_50aa,
                                  ctr_50aa=DIPK1B_PIAS1_50aa_OS_ctr_50aa)
rm(DIPK1B_PIAS1_50aa_OS_ctr_DIPK1B,DIPK1B_PIAS1_50aa_OS_DIPK1B_50aa,DIPK1B_PIAS1_50aa_OS_ctr_50aa)
DIPK1B_PIAS1_50aa_OS_ls <- list(all=DIPK1B_PIAS1_50aa_OS,
                                paired=DIPK1B_PIAS1_50aa_OS_pair)
#
DIPK1B_PIAS1_50aa_mouse <- list(metastasis=DIPK1B_PIAS1_50aa_metastasis_sd,
                                OS=DIPK1B_PIAS1_50aa_OS_ls)
#save(DIPK1B_PIAS1_50aa_mouse, file="./data/processed/11_experiment_data/DIPK1B_PIAS1_50aa_mouse.Rdata")
rm(list = ls());gc()

# PIAS1敲降对DIPK1B的拮抗作用的小鼠实验
# 转移
source("./05_shared_library/iProcessExperimentalData_v2.R")
DIPK1B_PIAS1_KD_metastasis <- read.xlsx("./results/tables/b12_DIPK1B_OE_PIAS1_KD_mouse/FAM69B_OE_PIAS1_KD_PVTT_mouse_metastasis.xlsx")
DIPK1B_PIAS1_KD_metastasis_sd <- f_sd_mean(idf=DIPK1B_PIAS1_KD_metastasis, igroups=c("groups"), ivalue="number")
DIPK1B_PIAS1_KD_metastasis_sd$sd$groups <- factor(DIPK1B_PIAS1_KD_metastasis_sd$sd$groups,levels = c("Ctrl","Ctrl_PIAS1_KD","DIPK1B","DIPK1B_PIAS1_KD"))
#生存
DIPK1B_PIAS1_KD_OS <- read.xlsx("./results/tables/b12_DIPK1B_OE_PIAS1_KD_mouse/FAM69B_OE_PIAS1_KD_PVTT_mouse_OS.xlsx")
colnames(DIPK1B_PIAS1_KD_OS) <- c("futime","fustat","groups")
DIPK1B_PIAS1_KD_OS$groups <- factor(DIPK1B_PIAS1_KD_OS$groups,levels = c("Ctrl","Ctrl_PIAS1_KD","DIPK1B","DIPK1B_PIAS1_KD"))
# 分别计算两两比较的p值
DIPK1B_PIAS1_KD_OS_ctr_DIPK1B <- DIPK1B_PIAS1_KD_OS[DIPK1B_PIAS1_KD_OS$groups %in% c("Ctrl","DIPK1B"),]
DIPK1B_PIAS1_KD_OS_ctr_DIPK1B$groups <- factor(DIPK1B_PIAS1_KD_OS_ctr_DIPK1B$groups,levels = c("Ctrl","DIPK1B"))
DIPK1B_PIAS1_KD_OS_ctr_KD <- DIPK1B_PIAS1_KD_OS[DIPK1B_PIAS1_KD_OS$groups %in% c("Ctrl","Ctrl_PIAS1_KD"),]
DIPK1B_PIAS1_KD_OS_ctr_KD$groups <- factor(DIPK1B_PIAS1_KD_OS_ctr_KD$groups,levels = c("Ctrl","Ctrl_PIAS1_KD"))
DIPK1B_PIAS1_KD_OS_DIPK1B_KD <- DIPK1B_PIAS1_KD_OS[DIPK1B_PIAS1_KD_OS$groups %in% c("DIPK1B","DIPK1B_PIAS1_KD"),]
DIPK1B_PIAS1_KD_OS_DIPK1B_KD$groups <- factor(DIPK1B_PIAS1_KD_OS_DIPK1B_KD$groups,levels = c("DIPK1B","DIPK1B_PIAS1_KD"))
DIPK1B_PIAS1_KD_OS_KD_DIPK1B_KD <- DIPK1B_PIAS1_KD_OS[DIPK1B_PIAS1_KD_OS$groups %in% c("Ctrl_PIAS1_KD","DIPK1B_PIAS1_KD"),]
DIPK1B_PIAS1_KD_OS_KD_DIPK1B_KD$groups <- factor(DIPK1B_PIAS1_KD_OS_KD_DIPK1B_KD$groups,levels = c("Ctrl_PIAS1_KD","DIPK1B_PIAS1_KD"))
##
DIPK1B_PIAS1_KD_OS_pair <- list(ctr_DIPK1B=DIPK1B_PIAS1_KD_OS_ctr_DIPK1B,
                                ctr_KD=DIPK1B_PIAS1_KD_OS_ctr_KD,
                                DIPK1B_KD=DIPK1B_PIAS1_KD_OS_DIPK1B_KD,
                                KD_DIPK1B_KD=DIPK1B_PIAS1_KD_OS_KD_DIPK1B_KD)
rm(DIPK1B_PIAS1_KD_OS_ctr_DIPK1B,DIPK1B_PIAS1_KD_OS_ctr_KD,DIPK1B_PIAS1_KD_OS_DIPK1B_KD,DIPK1B_PIAS1_KD_OS_KD_DIPK1B_KD)
DIPK1B_PIAS1_KD_OS_ls <- list(all=DIPK1B_PIAS1_KD_OS,
                              paired=DIPK1B_PIAS1_KD_OS_pair)
#
DIPK1B_PIAS1_KD_mouse <- list(metastasis=DIPK1B_PIAS1_KD_metastasis_sd,
                                OS=DIPK1B_PIAS1_KD_OS_ls)
#save(DIPK1B_PIAS1_KD_mouse, file="./data/processed/11_experiment_data/DIPK1B_PIAS1_KD_mouse.Rdata")
rm(list = ls());gc()

# DIPK1B过表达和敲降细胞的生长
source("./05_shared_library/iProcessExperimentalData_v2.R")
DIPK1B_OE_KD_cells <- list()
tmp_dir <- "./results/tables/"
for (i in c("OE","KD")) {
  tmp_file <- paste0(tmp_dir,"/DIPK1B_",i,"_growth/DIPK1B_",i,"_MTT_CrystalViolet.xlsx")
  DIPK1B_OE_KD_cells[[i]] <- list()
  for (j in c("Hepa1_6","Huh7","CrystalViolet")) {
    tmp_dt <- read.xlsx(tmp_file,sheet = j)
    colnames(tmp_dt) <- gsub("\\)","",gsub("\\(","_",colnames(tmp_dt)))
    tmp_groups <- colnames(tmp_dt)[!grepl("OD",colnames(tmp_dt))]
    tmp_value <- colnames(tmp_dt)[grepl("OD",colnames(tmp_dt))]
    tmp_sd <- f_sd_mean(tmp_dt, igroups=tmp_groups, ivalue=tmp_value)
    DIPK1B_OE_KD_cells[[i]][[j]] <- tmp_sd
    rm(tmp_dt,tmp_groups,tmp_value,tmp_sd)
  };rm(j)
  rm(tmp_file)
};rm(i)
rm(tmp_dir)
#save(DIPK1B_OE_KD_cells, file="./data/processed/11_experiment_data/DIPK1B_OE_KD_cells.Rdata")
rm(list = ls());gc()

# qPCR检测
source("./05_shared_library/iProcessExperimentalData_v2.R")
# OE/KD的检测，分析：MHCI, PD-L1, PSMB5, PSMB6, PSMB7, PSMB8, PSMB9, PSMB10这几个基因
oekd__genes <- c("MHCI", "PD-L1", "PSMB5", "PSMB6", "PSMB7", "PSMB8", "PSMB9", "PSMB10")
DIPK1B_KD_qPCR <- read.xlsx("./results/tables/DIPK1B_KD_PSMB_qPCR.xlsx")
DIPK1B_KD_qPCR <- subset(DIPK1B_KD_qPCR, Gene %in% oekd__genes)
DIPK1B_OE_qPCR <- read.xlsx("./results/tables/DIPK1B_OE_qPCR.xlsx")
DIPK1B_OE_qPCR <- subset(DIPK1B_OE_qPCR, Gene %in% oekd__genes)
##
DIPK1B_KD_OE_qPCR <- list()
DIPK1B_KD_OE_qPCR$KD <- f_sd_mean(DIPK1B_KD_qPCR, igroups = c("Cell","Group","Gene"), ivalue = "Expr")
DIPK1B_KD_OE_qPCR$OE <- f_sd_mean(DIPK1B_OE_qPCR, igroups = c("Cell","Group","Gene"), ivalue = "Expr")
#save(DIPK1B_KD_OE_qPCR, file="./data/processed/11_experiment_data/DIPK1B_KD_OE_qPCR.Rdata")
rm(list = ls());gc()
# 放疗相关的qPCR检测
source("./05_shared_library/iProcessExperimentalData_v2.R")
# 分析：MHCI, PD-L1, AFP, GPC3, DIPK1B这几个基因
rt_main_genes <- c("AFP", "GPC3", "DIPK1B", "MHCI", "PD-L1")
RT_qPCR <- read.xlsx("./results/tables/Cell_RT_qPCR.xlsx")
table(RT_qPCR$Group,RT_qPCR$Gene)
RT_qPCR_main <- subset(RT_qPCR, Gene %in% rt_main_genes)
RT_qPCR_main_sd <- f_sd_mean(RT_qPCR_main, igroups = c("Cell","Group","Gene"), ivalue = "Expr")
#save(RT_qPCR_main_sd, file="./data/processed/11_experiment_data/RT_qPCR_main_sd.Rdata")
rm(list = ls());gc()

# 更新的临床数据(8个RT+TA治疗的PVTT患者)
source("./05_shared_library/iProcessExperimentalData_v2.R")
# AFP
validated_clinical_AFP <- read.xlsx("./results/tables/new_validate_TA_RT/validated_clinical_AFP.xlsx")
validated_clinical_AFP <- f_clinical_process(idf=validated_clinical_AFP, imeasure="AFP(ng/mL)")
colnames(validated_clinical_AFP)[2] <- "Measure"
validated_clinical_AFP$Data <- "AFP(ng/mL)"
# 肿瘤大小
validated_clinical_size <- read.xlsx("./results/tables/new_validate_TA_RT/validated_clinical_OR.xlsx")
validated_clinical_size <- validated_clinical_size[,c("Patients","Size(mm)","Evaluation","Duration(days)")]
validated_clinical_size <- f_clinical_process(idf=validated_clinical_size, imeasure="Size(mm)")
colnames(validated_clinical_size)[2] <- "Measure"
validated_clinical_size$Data <- "Size(mm)"
# 合并
validated_clinical_AFP_size <- rbind(validated_clinical_AFP, validated_clinical_size)
rm(validated_clinical_AFP, validated_clinical_size)
# OR
validated_clinical_OR <- read.xlsx("./results/tables/new_validate_TA_RT/validated_clinical_OR.xlsx")
# 生存
validated_clinical_OS_PFS <- read.xlsx("./results/tables/new_validate_TA_RT/new_OS_PFS.xlsx")
# RT+TA治疗与TA治疗的生存时间比较
DIPK1B_cells_OS <- read.xlsx("./results/tables/a06_DIPK1B_OS_cor/FAM69B OS  TA correlation.xlsx")
colnames(DIPK1B_cells_OS) <- c("OS","DIPK1B+cells","death")
RT_TA_vs_TA_OS <- rbind(data.frame(futime=DIPK1B_cells_OS$OS, groups="TA"), 
                        data.frame(futime=validated_clinical_OS_PFS$OS, groups="RT_TA"))
RT_TA_vs_TA_OS_sd <- f_sd_mean(idf=RT_TA_vs_TA_OS, igroups="groups", ivalue="futime")
RT_TA_vs_TA_OS_survival <- rbind(data.frame(DIPK1B_cells_OS[,c("OS","death")], groups="TA"), 
                                 data.frame(validated_clinical_OS_PFS[,c("OS","death")], groups="RT_TA"))
# 保存
#save(validated_clinical_AFP_size, validated_clinical_OR, validated_clinical_OS_PFS, RT_TA_vs_TA_OS_sd, RT_TA_vs_TA_OS_survival, file="./data/processed/11_experiment_data/clinical_RT_TA.Rdata")
rm(list = ls());gc()

# 野生肝癌细胞荷瘤小鼠对RT+TA治疗的响应
source("./05_shared_library/iProcessExperimentalData_v2.R")
# 转移结节数
validated_mouse_metastasis <- read.xlsx("./results/tables/validated_mouse_metastasis.xlsx")
validated_mouse_metastasis <- f_sd_mean(idf=validated_mouse_metastasis, igroups="groups", ivalue="number")
#validated_mouse_metastasis_lst <- list(c("RT_TA","TA"),c("TA","RT"),c("RT_TA","RT"),c("RT","Ctrl"),c("TA","Ctrl"),c("RT_TA","Ctrl"))
# 生存分析
validated_mouse_OS <- read.xlsx("./results/tables/validated_mouse_OS.xlsx")
colnames(validated_mouse_OS) <- c("futime","fustat","groups")
validated_mouse_OS$groups <- factor(validated_mouse_OS$groups,levels = c("Ctrl","RT","TA","RT_TA"))
# 分别计算两两比较的p值
validated_mouse_OS_ctr_RT <- validated_mouse_OS[validated_mouse_OS$groups %in% c("Ctrl","RT"),]
validated_mouse_OS_ctr_RT$groups <- factor(validated_mouse_OS_ctr_RT$groups,levels = c("Ctrl","RT"))
validated_mouse_OS_ctr_TA <- validated_mouse_OS[validated_mouse_OS$groups %in% c("Ctrl","TA"),]
validated_mouse_OS_ctr_TA$groups <- factor(validated_mouse_OS_ctr_TA$groups,levels = c("Ctrl","TA"))
validated_mouse_OS_ctr_cb <- validated_mouse_OS[validated_mouse_OS$groups %in% c("Ctrl","RT_TA"),]
validated_mouse_OS_ctr_cb$groups <- factor(validated_mouse_OS_ctr_cb$groups,levels = c("Ctrl","RT_TA"))
validated_mouse_OS_RT_TA <- validated_mouse_OS[validated_mouse_OS$groups %in% c("RT","TA"),]
validated_mouse_OS_RT_TA$groups <- factor(validated_mouse_OS_RT_TA$groups,levels = c("RT","TA"))
validated_mouse_OS_RT_cb <- validated_mouse_OS[validated_mouse_OS$groups %in% c("RT","RT_TA"),]
validated_mouse_OS_RT_cb$groups <- factor(validated_mouse_OS_RT_cb$groups,levels = c("RT","RT_TA"))
validated_mouse_OS_TA_cb <- validated_mouse_OS[validated_mouse_OS$groups %in% c("TA","RT_TA"),]
validated_mouse_OS_TA_cb$groups <- factor(validated_mouse_OS_TA_cb$groups,levels = c("TA","RT_TA"))
# 合并
validated_mouse_OS_pair <-list(ctr_RT=validated_mouse_OS_ctr_RT,ctr_TA=validated_mouse_OS_ctr_TA,
                               ctr_cb=validated_mouse_OS_ctr_cb,RT_TA=validated_mouse_OS_RT_TA,
                               RT_cb=validated_mouse_OS_RT_cb,TA_cb=validated_mouse_OS_TA_cb)
# 保存
#save(validated_mouse_metastasis, validated_mouse_OS, validated_mouse_OS_pair, file="./data/processed/11_experiment_data/validated_mouse_wt_hepa16.Rdata")
rm(list = ls());gc()





