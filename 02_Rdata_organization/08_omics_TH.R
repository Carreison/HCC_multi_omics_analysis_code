
# 参考：Dynamic phenotypic heterogeneity and the evolution of multiple RNA subtypes in hepatocellular carcinoma: the PLANET study
# 基于WES,RNA,protein,phosphosite,以及免疫侵润数据计算肿瘤的异质性，以及进行预后分析
# 使用20组(P,T,N)配对的WES，RNA，蛋白和磷酸化数据

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(dplyr)
library(tidyr)
library(survival)
library(survminer)
library(lmtest)
library(circlize)
library(DESeq2)
library(maftools)
library(reshape2)

# data
load("./data/processed/04_mutational_signature/HCC_PVTT_wes.Rdata")
HCC_PVTT_maf <- HCC_PVTT_wes$maf
rm(HCC_PVTT_wes)
load("./data/processed/01_tidy_data/clean_WES_data.Rdata")
gistic_all_gene <- cna_focal_genes_uniq
rm(cna_id_change, cna_broad_arm, cna_focal_genes_uniq)
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, sample_tb, rsem_id_change, txi_rsem)
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
load("./data/processed/01_tidy_data/clean_LPST_data.Rdata")
rm(LPST_human_idt, LPST_human_qnt_fusion, LPST_id_change_new)
load("./data/processed/01_tidy_data/phosphoprotein.Rdata")
load("./data/processed/06_immune_states/dds_fpkm_TILs.Rdata")
rm(CD45_correlation)
# 
source("./05_shared_library/survival_coxph.R")
source("./05_shared_library/survival_KM_coxph.R")
source("./05_shared_library/iCorrelationNekwork.R")

# DNA-TH
mutation_df <- HCC_PVTT_maf@data[,c("Tumor_Sample_Barcode","Chromosome","POS","REF","ALT","normal_AD_alt",
                                    "normal_DP_alt","tumor_AD_alt","tumor_AF_alt","tumor_VAF_alt")]
colnames(mutation_df)[1] <- "Samples"
mutation_df$Cases <- gsub("[A-Z]","",mutation_df$Samples)
mutation_df$mutation <- paste0(mutation_df$Cases,"_",mutation_df$Chromosome,"_",mutation_df$POS,"_",mutation_df$REF,"_",mutation_df$ALT)
unique(mutation_df$Samples)
DNA_TH <- data.frame()
for (i in unique(mutation_df$Cases)) {
  tmp_mut_T <- subset(mutation_df, Samples == paste0(i,"T"))
  tmp_mut_P <- subset(mutation_df, Samples == paste0(i,"P"))
  tmp_same <- intersect(tmp_mut_T$mutation, tmp_mut_P$mutation)
  tmp_mut_Tuniq <- tmp_mut_T[!(tmp_mut_T$mutation %in% tmp_same),]
  tmp_mut_Puniq <- tmp_mut_P[!(tmp_mut_P$mutation %in% tmp_same),]
  tmp_mut_uniq <- rbind(tmp_mut_Tuniq, tmp_mut_Puniq)
  tmp_TH <- unique(tmp_mut_uniq$POS)
  DNA_TH <- rbind(DNA_TH, data.frame(Cases=i, mut_same=length(tmp_same), mut_uniq=length(tmp_TH)))
  rm(tmp_mut_T, tmp_mut_P, tmp_same, tmp_mut_Tuniq, tmp_mut_Puniq, tmp_mut_uniq, tmp_TH)
};rm(i)
rm(mutation_df, HCC_PVTT_maf)

# CNV-TH
CNV_TH <- data.frame()
for (i in unique(gsub("[A-Z]","",colnames(gistic_all_gene)))) {
  tmp_cor <- cor.test(x=gistic_all_gene[,paste0(i,"T")], 
                      y=gistic_all_gene[,paste0(i,"P")],
                      method="spearman")
  tmp_p <- tmp_cor$p.value
  tmp_rho <- tmp_cor$estimate
  tmp_TH <- 1 - tmp_rho
  CNV_TH <- rbind(CNV_TH, data.frame(Cases=i, pval=tmp_p, cor=tmp_rho, TH=tmp_TH))
  rm(tmp_p, tmp_rho, tmp_TH, tmp_cor)
};rm(i)
rm(gistic_all_gene)

# RNA/protein/phosphosite TH
fpkm_mt <- fpkm_mt[,colnames(fpkm_mt) %in% colnames(LQ_human_qnt)]
Expr_list <- list(RNA=fpkm_mt, 
                  protein=LQ_human_qnt, 
                  phosphosite=LPST_human_qnt, 
                  phosphoprotein=phosphoprotein)
rm(fpkm_mt, LQ_human_qnt, LPST_human_qnt, phosphoprotein)
Expr_TH_list <- list()
for (i in names(Expr_list)) {
  tmp_expr <- Expr_list[[i]]
  tmp_meta <- data.frame(Samples=colnames(tmp_expr))
  tmp_meta$Tissues <- gsub("Tumor","PT",gsub("P","PVTT", gsub("N","NAT", gsub("T","Tumor", gsub("[0-9]","", tmp_meta$Samples)))))
  tmp_meta$Tissues <- factor(tmp_meta$Tissues, levels = c("NAT","PT","PVTT"))
  tmp_meta$Cases <- gsub("[A-Z]", "", tmp_meta$Samples)
  tmp_Tumor_paired <- names(which(table(subset(tmp_meta, Tissues != "NAT")[,"Cases"]) == 2))
  tmp_Tumor_paired_meta <- subset(tmp_meta, Tissues != "NAT" & Cases %in% tmp_Tumor_paired)
  tmp_Tumor_paired_meta <- tmp_Tumor_paired_meta[order(tmp_Tumor_paired_meta$Cases, tmp_Tumor_paired_meta$Tissues),]
  tmp_TP_paired <- tmp_expr[, tmp_Tumor_paired_meta$Samples]
  tmp_TP_paired <- as.data.frame(scale(tmp_TP_paired)) # 对样本列进行scale和原数据的结果一致，fpkm数据进行过标准化处理
  tmp_res <- data.frame()
  for (j in unique(tmp_Tumor_paired_meta$Cases)) {
    tmp_cor <- cor.test(x=tmp_TP_paired[,paste0(j,"T")], 
                        y=tmp_TP_paired[,paste0(j,"P")],
                        method="spearman")
    tmp_p <- tmp_cor$p.value
    tmp_rho <- tmp_cor$estimate
    tmp_TH <- 1 - tmp_rho
    tmp_res <- rbind(tmp_res, data.frame(Cases=j, pval=tmp_p, cor=tmp_rho, TH=tmp_TH))
    rm(tmp_p, tmp_rho, tmp_TH, tmp_cor)
  }
  rm(j)
  Expr_TH_list[[i]] <- tmp_res
  rm(tmp_res, tmp_TP_paired, tmp_Tumor_paired_meta, tmp_Tumor_paired, tmp_meta, tmp_expr)
};rm(i)
rm(Expr_list)

# Immune TH
cell_score_for_TH <- subset(cell_score, Tissues != "NAT")
cell_score_for_TH <- cell_score_for_TH[,!(colnames(cell_score_for_TH) %in% c("Samples","Tissues","Cases"))]
immune_TH <- data.frame()
for (i in unique(Expr_TH_list$RNA$Cases)) {
  tmp_cor <- cor.test(x=unlist(cell_score_for_TH[paste0(i,"T"),]), 
                      y=unlist(cell_score_for_TH[paste0(i,"P"),]),
                      method="spearman")
  tmp_p <- tmp_cor$p.value
  tmp_rho <- tmp_cor$estimate
  tmp_TH <- 1 - tmp_rho
  immune_TH <- rbind(immune_TH, data.frame(Cases=i, pval=tmp_p, cor=tmp_rho, TH=tmp_TH))
  rm(tmp_p, tmp_rho, tmp_TH, tmp_cor)
};rm(i)
all(Expr_TH_list$RNA$Cases == immune_TH$Cases);cor.test(Expr_TH_list$RNA$TH, immune_TH$TH, method="pearson")
rm(cell_score_for_TH, cell_score)

# all TH
Omics_TH <- DNA_TH[,c("Cases","mut_uniq")]
colnames(Omics_TH)[2] <- "DNA_TH"
Omics_TH <- merge(Omics_TH, CNV_TH[,c("Cases","TH")], all.x=T, by="Cases")
colnames(Omics_TH)[ncol(Omics_TH)] <- "CNV_TH"
for (i in names(Expr_TH_list)) {
  tmp_dt <- Expr_TH_list[[i]]
  tmp_dt <- tmp_dt[,c("Cases","TH")]
  colnames(tmp_dt)[2] <- paste0(i,"_TH")
  Omics_TH <- merge(Omics_TH, tmp_dt, all.x=T, by="Cases")
  rm(tmp_dt)
};rm(i)
Omics_TH <- merge(Omics_TH, immune_TH[,c("Cases","TH")], all.x=T, by="Cases")
colnames(Omics_TH)[ncol(Omics_TH)] <- "Immune_TH"
cor.test(Omics_TH$DNA_TH, Omics_TH$CNV_TH)
# CNV 有异常
Omics_TH <- Omics_TH[,!(colnames(Omics_TH) %in% c("CNV_TH","phosphoprotein_TH"))]
rm(CNV_TH, DNA_TH, Expr_TH_list, immune_TH)

# 生存分析
# 临床数据
load("./data/clinical/clinical_info.Rdata")
clinical_info <- clinical[,c("Sample.no.","Survial(1:death,0:alive)","OS(day)")]
colnames(clinical_info) <- c("Cases","fustat","futime")
Omics_TH_survdata <- merge(clinical_info, Omics_TH, by="Cases")
# survival
Omics_TH_survival <- my_survival(Omics_TH_survdata,n=0.4,multi=4) # 16(ALT)不行
Omics_TH_survival <- as.data.frame(t(sapply(Omics_TH_survival$cut$results, function(x){rbind(unlist(x))})))
colnames(Omics_TH_survival) <- c("p.val","HR","up95","low95")
rm(clinical, clinical_info, Omics_TH_survdata)
# 样本太少，生存没有意义，不用于作图
ipoints <- data.frame()
n=1
for (i in rownames(Omics_TH_survival)) {
  if(Omics_TH_survival[i,"HR"] > 1){tmp_pch=16} else{tmp_pch=17}
  tmp_cex <- abs(log2(Omics_TH_survival[i,"HR"])) * 1 + 0.5
  tmp_sig <- Omics_TH_survival[i,"p.val"] < 0.05
  ipoints <- rbind(ipoints, data.frame(n=n, ipch=tmp_pch, icex=tmp_cex, isig=tmp_sig, icol="red"))
  rm(tmp_pch,tmp_cex,tmp_sig)
  n=n+1
};rm(i,n)
Omics_TH_cor <- iCorrelation(df=subset(Omics_TH, !is.na(RNA_TH)), c1=c(2:(ncol(Omics_TH)-1)), c2="others")
Omics_TH_net <- subset(Omics_TH_cor, select = c(x,y,pval))
colnames(Omics_TH_net) <- c("p1","p2","ilwd")
Omics_TH_net$ilwd <- -log10(Omics_TH_net$ilwd)
Omics_TH_net[Omics_TH_net$ilwd > 4,"ilwd"] <- 4
Omics_TH_net$p1 <- factor(Omics_TH_net$p1, levels = unique(c(Omics_TH_net$p1, Omics_TH_net$p2)))
Omics_TH_net$p2 <- factor(Omics_TH_net$p2, levels = levels(Omics_TH_net$p1))
iCircosNet(ilabels=as.character(levels(Omics_TH_net$p1)), 
           ilinks=Omics_TH_net, 
           ipoints=data.frame(n=1:length(levels(Omics_TH_net$p1)),
                              ipch=rep(16,length(levels(Omics_TH_net$p1))),
                              icex=rep(1,length(levels(Omics_TH_net$p1))),
                              icol=rep("red",length(levels(Omics_TH_net$p1))),
                              isig=rep(F,length(levels(Omics_TH_net$p1)))))
iCircosNet(ilabels=as.character(levels(Omics_TH_net$p1)), 
           ilinks=Omics_TH_net, ipoints=ipoints)
Omics_TH_corNet <- list(cor=Omics_TH_cor, 
                        net=Omics_TH_net, 
                        survival=Omics_TH_survival, 
                        point=ipoints)
#save(Omics_TH, Omics_TH_corNet, file = "./data/processed/08_omics_TH/Omics_TH_corNet.Rdata")
rm(list = ls());gc()







