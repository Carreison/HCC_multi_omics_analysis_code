
# 整理补充文件

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(maftools)
library(dplyr)
library(tidyr)

####
out_dir <- "./data/processed/13_supplementary_data/"
# 临床信息
load("./data/clinical/clinical_info.Rdata")
write.xlsx(clinical, file = paste0(out_dir,"./Supplementary Table 1.xlsx"))
# 测序定量数据
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, sampleTable)
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/clean_LPST_data.Rdata")
rm(LPST_human_idt, LPST_human_qnt_fusion, LPST_id_change_new)
expr_tbs <- list("RNA(fpkm)"=dds_fpkm,
                 "Protein(iBAQ)"=LQ_human_qnt,
                 "Phosphosite(intensity)"=LPST_human_qnt)
write.xlsx(expr_tbs, file = paste0(out_dir,"./Supplementary Table 2.xlsx"), colNames = TRUE, rowNames = TRUE)
rm(dds_fpkm, LQ_human_qnt, LPST_human_qnt)
# 亚型
load("./data/processed/09_RNA_subtypes/RNA_sub3_PCA.Rdata")
AHCC_RNA_sub3 <- RNA_sub3_pca_ls$df[,c("Samples","Tissues","sub3")]
colnames(AHCC_RNA_sub3) <- c("Samples","Tissues","Subgroups")
AHCC_RNA_sub3$Tissues <- gsub("Tumor","PT",AHCC_RNA_sub3$Tissues)
AHCC_RNA_sub3$Subgroups <- gsub("Me","Ie", gsub("Pf","Id",AHCC_RNA_sub3$Subgroups))
write.xlsx(AHCC_RNA_sub3, file = paste0(out_dir,"./Supplementary Table 3.xlsx"))
rm(RNA_sub3_pca_ls)
# hallmark ssGSEA
load("./data/processed/07_omics_integration/mutation_driver_expr_gsva.Rdata")
RNA_ssgseq <- mutation_driver_expr_gsva$gsva$RNA
RNA_ssgseq <- RNA_ssgseq[,grep("HALLMARK",colnames(RNA_ssgseq))]
colnames(RNA_ssgseq) <- gsub("_"," ", gsub("HALLMARK_","",colnames(RNA_ssgseq)))
RNA_ssgseq$Samples <- rownames(RNA_ssgseq)
RNA_ssgseq <- RNA_ssgseq[,c(ncol(RNA_ssgseq),1:(ncol(RNA_ssgseq) - 1))]
write.xlsx(RNA_ssgseq, file = paste0(out_dir,"./Supplementary Table 4.xlsx"))
rm(mutation_driver_expr_gsva)
# Me2Pf差异基因与hallmark相关性
load("./data/processed/10_subtypes_transition/Me2Pf_degs_gsva_cor_ls.Rdata")
Me2Pf_gsva_cor <- Me2Pf_degs_gsva_cor_ls$corr
rownames(Me2Pf_gsva_cor) <- gsub("_"," ", gsub("HALLMARK_","",rownames(Me2Pf_gsva_cor)))
Me2Pf_gsva_cor$`Hallmark term` <- rownames(Me2Pf_gsva_cor)
Me2Pf_gsva_cor <- Me2Pf_gsva_cor[,c(ncol(Me2Pf_gsva_cor),1:(ncol(Me2Pf_gsva_cor) - 1))]
write.xlsx(Me2Pf_gsva_cor, file = paste0(out_dir,"./Supplementary Table 5.xlsx"))
rm(Me2Pf_degs_gsva_cor_ls)
# AHCC亚型特征基因
load("./data/processed/09_RNA_subtypes/AHCC_LIHC_sub3_kmeans.Rdata")
AHCC_sub3_sigGenes <- AHCC_LIHC_sub3_kmeans$genes
write.xlsx(AHCC_sub3_sigGenes, file = paste0(out_dir,"./Supplementary Table 6.xlsx"))
rm(AHCC_LIHC_sub3_kmeans)
# 非同义短突变
load("./data/processed/04_mutational_signature/HCC_PVTT_wes.Rdata")
AHCC_mutations <- HCC_PVTT_wes$maf@data
AHCC_mutations <- AHCC_mutations[,c("Hugo_Symbol","Tumor_Sample_Barcode","Chromosome",
                                    "Start_Position","End_Position","Reference_Allele","Tumor_Seq_Allele2",
                                    "Variant_Classification","Variant_Type","aaChange","Func.refGene",
                                    "ExonicFunc.refGene","tumor_VAF_alt")]
colnames(AHCC_mutations) <- c("Genes","Samples","Chromosome","Start","End","Reference","Alteration",
                              "Classification","Type","Amino acid change","Function in refGene","Exonic function in refGene","VAF")
write.xlsx(AHCC_mutations, file = paste0(out_dir,"./Supplementary Table 7.xlsx"))
rm(HCC_PVTT_wes)
# COSMIC突变特征
load("./data/processed/04_mutational_signature/HCC_PVTT_wes.Rdata")
AHCC_WES_cosmic_weight <- HCC_PVTT_wes$cosmic$weight
AHCC_WES_cosmic_weight$Samples <- rownames(AHCC_WES_cosmic_weight)
AHCC_WES_cosmic_weight <- AHCC_WES_cosmic_weight[,c(ncol(AHCC_WES_cosmic_weight),1:(ncol(AHCC_WES_cosmic_weight) - 1))]
write.xlsx(AHCC_WES_cosmic_weight, file = paste0(out_dir,"./Supplementary Table 8.xlsx"))
rm(HCC_PVTT_wes)
# 多色荧光定量
load("./data/processed/11_experiment_data/MPF_P1.Rdata")
MPF_P1_df <- MPF_P1[,c(1,grep("\\+",colnames(MPF_P1)))]
colnames(MPF_P1_df)
write.xlsx(MPF_P1_df, file = paste0(out_dir,"./Supplementary Table 9.xlsx"))
rm(MPF_P1)
###
#save.image(file = "./data/processed/13_supplementary_data/Supplementary_Table.Rdata")
rm(list = ls());gc()

####
out_dir <- "./data/processed/13_supplementary_data/"
# 亚型特征
# 突变特征：Mb:S#4,Me:MCM3,Pf:RB1
load("./data/processed/FigureS4/01_mutation_cor.Rdata")
Mb_S4 <- table(mutation_data_for_fisher$sub3_RNA, mutation_data_for_fisher$Signature.4) %>% as.data.frame()
Mb_S4 <- subset(Mb_S4, Var1 == "Mb")
rownames(Mb_S4) <- Mb_S4$Var2
pie(Mb_S4[,"Freq"], labels="")
#
Me_MCM3 <- table(mutation_data_for_fisher$sub3_RNA, mutation_data_for_fisher$MCM3) %>% as.data.frame()
Me_MCM3 <- subset(Me_MCM3, Var1 == "Me")
rownames(Me_MCM3) <- Me_MCM3$Var2
pie(Me_MCM3[,"Freq"], labels="")
#
Pf_RB1 <- table(mutation_data_for_fisher$sub3_RNA, mutation_data_for_fisher$RB1) %>% as.data.frame()
Pf_RB1 <- subset(Pf_RB1, Var1 == "Pf")
rownames(Pf_RB1) <- Pf_RB1$Var2
pie(Pf_RB1[,"Freq"], labels="")
sub3_muts <- list(Mb_S4=Mb_S4, Me_MCM3=Me_MCM3, Pf_RB1=Pf_RB1)
rm(mutation_cor, mutation_cor_ts_sub3, mutation_data_for_fisher, mut_col, Pf_RB1, Me_MCM3, Mb_S4)
# 免疫状态：
load("./data/processed/Figure3/02_immune.Rdata")
sub3_immune_states <- RNA_sub3_state$sub3$gg
pie(subset(sub3_immune_states, sub3 == "Pf")[,"Freq"], labels="")
rm(RNA_sub3_state, RNA_sub3_tils_diff_gg, RNA_sub3_tme_df, sub3_col, tissues_col)
# 亚型转变：
load("./data/processed/02_omics_states/RNA_protein_sub3.Rdata")
RNA_sub3_paired <- RNA_protein_sub3$RNA
RNA_sub3_paired$Cases <- gsub("[A-Z]","",RNA_sub3_paired$Samples)
RNA_sub3_paired <- subset(RNA_sub3_paired, Cases %in% names(which(table(Cases) == 2)))
RNA_sub3_paired_state_change <- list()
for (i in c("Mb","Me","Pf")) {
  RNA_sub3_paired_PT <- RNA_sub3_paired[RNA_sub3_paired$Cases %in% 
                                             subset(RNA_sub3_paired, Tissues == "Tumor" & sub3 == i)[,"Cases"],]
  RNA_sub3_paired_PT <- subset(RNA_sub3_paired_PT, Tissues == "PVTT")
  RNA_sub3_paired_PT
  RNA_sub3_paired_PT_trans <- data.frame(state="trans", Freq=sum(RNA_sub3_paired_PT$sub3 != i) / nrow(RNA_sub3_paired_PT))
  RNA_sub3_paired_PT_keep <- (data.frame(state="keep", Freq=sum(RNA_sub3_paired_PT$sub3 == i) / nrow(RNA_sub3_paired_PT)))
  RNA_sub3_paired_PT_state <- rbind(RNA_sub3_paired_PT_keep, RNA_sub3_paired_PT_trans)
  RNA_sub3_paired_state_change[[i]] <- RNA_sub3_paired_PT_state
  rm(RNA_sub3_paired_PT_state,RNA_sub3_paired_PT,RNA_sub3_paired_PT_trans,RNA_sub3_paired_PT_keep)
};rm(i)
pie(RNA_sub3_paired_state_change$Pf$Freq, labels="")
rm(RNA_protein_sub3, RNA_sub3_paired)
# 生存时间：
load("./data/processed/09_RNA_subtypes/LIHC_clinical_surv.Rdata")
LIHC_5y_survival <- list()
for (i in c("Mb","Me","Pf")) {
  LIHC_surv <- subset(LIHC_clinical_surv, PVTT_sub == i & !is.na(futime))
  fit_sub <- survfit(Surv(futime,fustat)~1, data=LIHC_surv)
  print(fit_sub, print.rmean = T)
  fit_surv <- summary(fit_sub,times = 60)
  fit_5y_df <- rbind(data.frame(stat="dead",Freq=(1 - fit_surv$surv)),
                     data.frame(stat="survival",Freq=fit_surv$surv))
  LIHC_5y_survival[[i]] <- fit_5y_df
  rm(fit_5y_df, fit_surv, fit_sub, LIHC_surv)
};rm(i)
pie(LIHC_5y_survival$Mb[,"Freq"], labels="")
rm(LIHC_clinical_surv, LIHC_clinical)
###
#save.image(file = "./data/processed/13_supplementary_data/Graphical_Abstract.Rdata")
rm(list = ls());gc()

