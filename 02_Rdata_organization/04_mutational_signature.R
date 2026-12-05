# mutation data analysis

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(maftools)
library("BSgenome.Hsapiens.UCSC.hg19", quietly = TRUE)
library(tidyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(limma)
library(DESeq2)
library(KSEAapp)
library(pheatmap)
library(ggplot2)
library(ggpubr)
library(ggrepel)

# 整理临床数据
load("./data/clinical/clinical_clean_PTN.Rdata")
Samples <- dir("./data/alignment/WES/b37_10_annovar")
Samples <- unique(sapply(strsplit(Samples,split="\\."), function(x){x[1]}))
clinic_info <- clinical_clean_PTN[clinical_clean_PTN$Samples %in% Samples,]
colnames(clinic_info)[1] <- "Tumor_Sample_Barcode"
colnames(clinic_info)[14] <- "OS.status"
rm(clinical_clean_PTN)

# 亚型数据
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
expr_sub3 <- omics_sub3[,c("Samples","Tissues","sub3_mt")]
colnames(expr_sub3) <- c("Tumor_Sample_Barcode","Tissues","sub3_RNA")
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, omics_gsva, paired_smps)
expr_sub3$Tissues <- factor(expr_sub3$Tissues, levels = c("PT","PVTT"))
clinic_info <- merge(clinic_info,expr_sub3[,c("Tissues","sub3_RNA","Tumor_Sample_Barcode")],by="Tumor_Sample_Barcode",all.x=T)
rm(expr_sub3)
clinic_info$Cases <- gsub("[A-Z]","",clinic_info$Tumor_Sample_Barcode)

# 读取maf
mydir <- "./data/alignment/WES/b37_10_annovar/"
maf_df <- data.frame()
for (i in Samples) {
  tmp <- annovarToMaf(annovar=paste0(mydir,i,".hg19_multianno.txt"), Center="NA", refBuild="hg19", table="refGene", sep="\t")
  tmp <- tmp[as.numeric((tmp$`1000g2015aug_all`)) < 0.01 | tmp$`1000g2015aug_all` == ".",] 
  # 去除TTN和MUC16
  tmp <- tmp[tmp$Hugo_Symbol != "TTN",]
  tmp <- tmp[tmp$Hugo_Symbol != "MUC16",]
  maf_df <- rbind(maf_df,tmp)
  rm(tmp)
};rm(i)
rm(mydir, Samples)
colnames(maf_df)[24:34] <- c("CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","normal_sample","tumor_sample")
# normal
maf_df$normal_AD_alt <- sapply(strsplit(maf_df$normal_sample,split=":"), "[", 2)
maf_df$normal_AD_alt <- as.numeric(sapply(strsplit(maf_df$normal_AD_alt,split=","), "[", 2))
maf_df$normal_AF_alt <- as.numeric(sapply(strsplit(maf_df$normal_sample,split=":"), "[", 3))
maf_df$normal_DP_alt <- as.numeric(sapply(strsplit(maf_df$normal_sample,split=":"), "[", 4))
# tumor
maf_df$tumor_AD_alt <- sapply(strsplit(maf_df$tumor_sample,split=":"), "[", 2)
maf_df$tumor_AD_alt <- as.numeric(sapply(strsplit(maf_df$tumor_AD_alt,split=","), "[", 2))
maf_df$tumor_AF_alt <- as.numeric(sapply(strsplit(maf_df$tumor_sample,split=":"), "[", 3))
maf_df$tumor_DP_alt <- as.numeric(sapply(strsplit(maf_df$tumor_sample,split=":"), "[", 4))
# vaf
maf_df$tumor_VAF_alt <- maf_df$tumor_AD_alt / maf_df$tumor_DP_alt
# maf
HCC_PVTT_maf <- read.maf(maf=maf_df,clinicalData=clinic_info)
rm(maf_df)

# 突变总览
plotmafSummary(maf = HCC_PVTT_maf, rmOutlier = TRUE, addStat = 'median')
# 驱动突变
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
oncoplot(maf=HCC_PVTT_maf,genes=c("TP53","CTNNB1","RB1","ARID1A","MCM3","APBB3"),fontSize=0.6,
         showTumorSampleBarcodes=F,clinicalFeatures=c("Tissues"),sortByAnnotation=T,writeMatrix=T) 
HCC_PVTT_driver <- read.table("./onco_matrix.txt",sep="\t",fill=T)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
colnames(HCC_PVTT_driver) <- gsub("X","",colnames(HCC_PVTT_driver))
# TMB
HCC_PVTT_TMB <- as.data.frame(HCC_PVTT_maf@variant.classification.summary)
rownames(HCC_PVTT_TMB) <- as.character(HCC_PVTT_TMB$Tumor_Sample_Barcode)
HCC_PVTT_TMB <- HCC_PVTT_TMB[,c(-1,-10)]
TMB_total <- HCC_PVTT_TMB
TMB_total$TMB <- rowSums(TMB_total)
TMB_total$Samples <- rownames(TMB_total)
TMB_total <- TMB_total[,c("TMB","Samples")]
rm(HCC_PVTT_TMB)

# vaf
HCC_PVTT_vaf <- as.data.frame(HCC_PVTT_maf@data)
HCC_PVTT_vaf <- HCC_PVTT_vaf[,c("Tumor_Sample_Barcode","Hugo_Symbol","Chromosome","Start_Position","End_Position","Reference_Allele","Reference_Allele","Tumor_Seq_Allele2","Variant_Classification","tumor_VAF_alt")]
HCC_PVTT_vaf <- merge(HCC_PVTT_vaf, clinic_info[,c("Tumor_Sample_Barcode","Tissues","Cases")], by="Tumor_Sample_Barcode")
HCC_PVTT_vaf$Muts <- paste0(HCC_PVTT_vaf$Chromosome,"_",HCC_PVTT_vaf$Start_Position,"_",HCC_PVTT_vaf$End_Position,"_",HCC_PVTT_vaf$Reference_Allele,"_",HCC_PVTT_vaf$Tumor_Seq_Allele2)
HCC_PVTT_vaf <- HCC_PVTT_vaf[,c("Tumor_Sample_Barcode","Hugo_Symbol","Tissues","Cases","Muts","tumor_VAF_alt")]
HCC_PVTT_vaf$tags <- paste0(HCC_PVTT_vaf$Cases,"_",HCC_PVTT_vaf$Muts)
sum(HCC_PVTT_vaf[HCC_PVTT_vaf$Tissues == "PT","tags"] %in% HCC_PVTT_vaf[HCC_PVTT_vaf$Tissues == "PVTT","tags"])
# matched
HCC_PVTT_vaf_T <- HCC_PVTT_vaf[HCC_PVTT_vaf$Tissues == "PT",]
HCC_PVTT_vaf_P <- HCC_PVTT_vaf[HCC_PVTT_vaf$Tissues == "PVTT",]
mutation_shared <- unique(subset(HCC_PVTT_vaf_T, Muts %in% HCC_PVTT_vaf_P$Muts)$Hugo_Symbol)
mutation_tumor <- unique(subset(HCC_PVTT_vaf_T, !(Muts %in% HCC_PVTT_vaf_P$Muts))$Hugo_Symbol)
mutation_pvtt <- unique(subset(HCC_PVTT_vaf_P, !(Muts %in% HCC_PVTT_vaf_T$Muts))$Hugo_Symbol)
HCC_PVTT_vaf_T <- HCC_PVTT_vaf_T[HCC_PVTT_vaf_T$tags %in% HCC_PVTT_vaf_P$tags,]
HCC_PVTT_vaf_P <- HCC_PVTT_vaf_P[HCC_PVTT_vaf_P$tags %in% HCC_PVTT_vaf_T$tags,]
HCC_PVTT_vaf_match <- rbind(HCC_PVTT_vaf_T,HCC_PVTT_vaf_P)
HCC_PVTT_vaf_match <- HCC_PVTT_vaf_match[order(HCC_PVTT_vaf_match$tags),]
rm(HCC_PVTT_vaf_T,HCC_PVTT_vaf_P)
HCC_PVTT_vaf <- list(all=HCC_PVTT_vaf, match=HCC_PVTT_vaf_match)
rm(HCC_PVTT_vaf_match)
mutation_gene_ls <- list(shared=mutation_shared,
                         tumor=mutation_tumor,
                         pvtt=mutation_pvtt)
rm(mutation_shared,mutation_tumor,mutation_pvtt)
mutation_gene_go <- list()
for (i in names(mutation_gene_ls)) {
  tmp_gene <- mutation_gene_ls[[i]]
  tmp_gene_id <- bitr(tmp_gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
  tmp_go <- enrichGO(
    tmp_gene_id$ENTREZID,
    OrgDb = "org.Hs.eg.db",
    keyType = "ENTREZID",
    ont = "ALL",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.2,
    minGSSize = 10,
    maxGSSize = 500,
    readable = TRUE,
    pool = FALSE
  ) %>% as.data.frame()
  mutation_gene_go[[i]][["gene"]] <- tmp_gene_id
  mutation_gene_go[[i]][["go"]] <- tmp_go
  rm(tmp_gene_id, tmp_gene, tmp_go)
};rm(i)
subset(mutation_gene_go$pvtt$go,ONTOLOGY == "MF")[,c("Description","GeneRatio","p.adjust")]
HCC_PVTT_vaf$go <- mutation_gene_go
rm(mutation_gene_ls, mutation_gene_go)
##
HCC_PVTT_wes <- list(clinic=clinic_info, maf=HCC_PVTT_maf, 
                     mutation=list(TMB=TMB_total, driver=HCC_PVTT_driver),
                     vaf=HCC_PVTT_vaf)
#save(HCC_PVTT_wes, file = "./data/processed/04_mutational_signature/HCC_PVTT_wes.Rdata")
rm(list = ls());gc()

#######
# 亚群分布
source("./05_shared_library//iCorrelationNekwork.R")
load(file = "./data/processed/04_mutational_signature/HCC_PVTT_wes.Rdata")
RNA_protein_sub3_co <- HCC_PVTT_wes$clinic[,c("Tumor_Sample_Barcode","Cases","Tissues","sub3_RNA")]
colnames(RNA_protein_sub3_co)[1] <- "Samples"
## TMB
total_TMB <- HCC_PVTT_wes$mutation$TMB
mutation_data_for_fisher <- merge(RNA_protein_sub3_co, total_TMB, all.x=T, by="Samples")
kruskal.test(formula = TMB ~ sub3_RNA, data=mutation_data_for_fisher)
## driver
driver_mutation <- as.data.frame(t(HCC_PVTT_wes$mutation$driver))
driver_mutation[driver_mutation == "0"] <- ""
driver_mutation[driver_mutation != ""] <- "mutant"
driver_mutation[driver_mutation == ""] <- "wildtype"
driver_mutation$Samples <- rownames(driver_mutation)
mutation_data_for_fisher <- merge(mutation_data_for_fisher, driver_mutation, all.x=T, by="Samples")
for (i in colnames(driver_mutation)[colnames(driver_mutation) != "Samples"]) {
  mutation_data_for_fisher[,i] <- factor(mutation_data_for_fisher[,i], levels = c("wildtype","mutant"))
};rm(i)
fisher.test(table(mutation_data_for_fisher$sub3_RNA, mutation_data_for_fisher$TP53))
kruskal.test(formula = TMB ~ CTNNB1, data=mutation_data_for_fisher)
mutation_sub3_cor <- iCorrelation(mutation_data_for_fisher, c1=c(3:(ncol(mutation_data_for_fisher) - 1)))
#save(mutation_data_for_fisher, mutation_sub3_cor, file = "./data/processed/04_mutational_signature/mutation_sub3_cor.Rdata")
ggplot(mutation_data_for_fisher, aes(x=CTNNB1, y=TMB))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c("wildtype","mutant")))+
  facet_grid(. ~ Tissues)
rm(list = ls());gc()

#####
# 驱动突变的vaf变化
load("./data/processed/04_mutational_signature/HCC_PVTT_wes.Rdata")
driver_mutation_vaf <- HCC_PVTT_wes$vaf$all
driver_mutation_vaf <- driver_mutation_vaf[driver_mutation_vaf$Hugo_Symbol %in% rownames(HCC_PVTT_wes$mutation$driver),]
driver_mutation_vaf$Hugo_Symbol <- factor(driver_mutation_vaf$Hugo_Symbol, levels = c("RB1","ARID1A","TP53","APBB3","CTNNB1","MCM3"))
ggplot(driver_mutation_vaf, aes(x=Hugo_Symbol, y=tumor_VAF_alt))+
  geom_boxplot()+
  labs(x=NULL, y=NULL)
#save(driver_mutation_vaf, file = "./data/processed/04_mutational_signature/driver_mutation_vaf.Rdata")
rm(list = ls());gc()



