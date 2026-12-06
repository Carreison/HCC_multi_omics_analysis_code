# clean the omics data

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(tximport)
library(openxlsx)
library(maftools)
library(clusterProfiler)
library(org.Hs.eg.db)
library(impute)
library(DESeq2)
library(limma)
library(tidyr)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(ggrepel)

########################
## WES
########################
load("./data/clinical/clinical_clean_for_analysis_PTN.Rdata")
wes_dir <- "./data/alignment/WES/b37_10_annovar/"
Samples <- dir(wes_dir)
Samples <- unique(sapply(strsplit(Samples,split="\\."), function(x){x[1]}))
clinic_info <- clinical_clean_PTN[clinical_clean_PTN$Samples %in% Samples,]
clinic_info$Tumor.encapsulation <- factor(clinic_info$Tumor.encapsulation,levels = c("without", "partial"))
colnames(clinic_info)[1] <- "Tumor_Sample_Barcode"
colnames(clinic_info)[14] <- "OS.status"
clinic_info$Tissues <- gsub("P","PVTT",gsub("T","Tumor",gsub("[0-9]","",clinic_info$Tumor_Sample_Barcode)))
clinic_info$Tissues <- factor(clinic_info$Tissues,levels=c("Tumor","PVTT"))
# maf
maf_df <- data.frame()
for (i in Samples) {
  tmp <- annovarToMaf(annovar=paste0(wes_dir,i,".hg19_multianno.txt"), Center="NA", refBuild="hg19", table="refGene", sep="\t")
  tmp <- tmp[as.numeric((tmp$`1000g2015aug_all`)) < 0.01 | tmp$`1000g2015aug_all` == ".",] 
  # 去除TTN和MUC16
  tmp <- tmp[tmp$Hugo_Symbol != "TTN",]
  tmp <- tmp[tmp$Hugo_Symbol != "MUC16",]
  maf_df <- rbind(maf_df,tmp)
  rm(tmp)
};rm(i)
colnames(maf_df)[24:34] <- c("CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","normal_sample","tumor_sample")
maf_df$normal_AD_alt <- sapply(strsplit(maf_df$normal_sample,split=":"),"[",2)
maf_df$normal_AD_alt <- as.numeric(sapply(strsplit(maf_df$normal_AD_alt,split=","),"[",2))
maf_df$normal_AF_alt <- as.numeric(sapply(strsplit(maf_df$normal_sample,split=":"),"[",3))
maf_df$normal_DP_alt <- as.numeric(sapply(strsplit(maf_df$normal_sample,split=":"),"[",4))
maf_df$tumor_AD_alt <- sapply(strsplit(maf_df$tumor_sample,split=":"),"[",2)
maf_df$tumor_AD_alt <- as.numeric(sapply(strsplit(maf_df$tumor_AD_alt,split=","),"[",2))
maf_df$tumor_AF_alt <- as.numeric(sapply(strsplit(maf_df$tumor_sample,split=":"),"[",3))
maf_df$tumor_DP_alt <- as.numeric(sapply(strsplit(maf_df$tumor_sample,split=":"),"[",4))
maf_df$tumor_VAF_alt <- maf_df$tumor_AD_alt / maf_df$tumor_DP_alt
length(unique(maf_df$Hugo_Symbol))
cor.test(maf_df$tumor_AF_alt, maf_df$tumor_VAF_alt)
load("./data/references/GRCh37_GRCh38_id.Rdata")
sum(unique(maf_df$Hugo_Symbol) %in% GRCh37_GRCh38_id$grch37_gene_name)
sum(unique(maf_df$Hugo_Symbol) %in% GRCh37_GRCh38_id$grch38_gene_name)
GRCh37_GRCh38_id_maf <- subset(GRCh37_GRCh38_id, grch38_gene_name %in% unique(maf_df$Hugo_Symbol))
GRCh37_GRCh38_id_maf[GRCh37_GRCh38_id_maf$grch38_gene_name %in% GRCh37_GRCh38_id_maf[duplicated(GRCh37_GRCh38_id_maf$grch38_gene_name),"grch38_gene_name"], ]
GRCh37_GRCh38_id_maf <- GRCh37_GRCh38_id_maf[!duplicated(GRCh37_GRCh38_id_maf$grch38_gene_name),]
# 突变的分析很多涉及染色体位置，需要对应的参考基因组(hg19/hg38)，因此不修改gene名
HCC_PVTT_maf <- read.maf(maf=maf_df,clinicalData=clinic_info)
# cna
cna_dir <- "./data/alignment/WES/cna/"
cna_focal_genes <- read.table(paste0(cna_dir, "focal_data_by_genes.txt"), fill = T, header = T, sep = "\t")
colnames(cna_focal_genes) <- gsub("X","",colnames(cna_focal_genes))
colnames(cna_focal_genes)[c(1:2)] <- c("SYMBOL","ENTREZID")
cna_id_change <- cna_focal_genes[,1:3]
IDchange <- bitr(cna_id_change$ENTREZID, fromType = "ENTREZID", toType = "SYMBOL", OrgDb = "org.Hs.eg.db")
cna_id_dup <- cna_id_change[cna_id_change$ENTREZID %in% cna_id_change[duplicated(cna_id_change$ENTREZID),"ENTREZID"],1:3]
cna_id_uniq <- cna_id_change[!(cna_id_change$ENTREZID %in% cna_id_dup$ENTREZID), 1:3]
cna_id_dup_bitr <- bitr(cna_id_dup$ENTREZID, fromType = "ENTREZID", toType = "SYMBOL", OrgDb = "org.Hs.eg.db")
cna_id_dup[!(cna_id_dup$ENTREZID %in% cna_id_dup_bitr$ENTREZID),]
cna_id_dup_dehsa <- cna_id_dup[!(grepl("hsa-", cna_id_dup$SYMBOL)),]
cna_id_dup_dehsa <- cna_id_dup_dehsa[order(cna_id_dup_dehsa$ENTREZID),]
cna_id_dup_dehsa <- cna_id_dup_dehsa[cna_id_dup_dehsa$SYMBOL %in% c("DUX4|chr4","DUX2|chr4","OR4F3|chr5","OR4F16|chr1","TISP43","RNF5P1|chr8","FAM138F|chr19","DUX4L6|chr4",
                                                                    "DUX4L5|chr4","DUX4L3|chr4","SNORA59B|chr17","SNORA59A|chr1","DUX4L2|chr4","OR4F29|chr1","LOC100132062|chr5",
                                                                    "LOC100132287|chr1","DDX11L1|chr1","MIR1244-1|chr2","MIR1244-3|chr12","MIR1244-2|chr5","MIR4444-1|chr2"),]
cna_id_uniq_rbind <- rbind(cna_id_dup_dehsa,cna_id_uniq)
cna_id_change$used <- paste0(cna_id_change$SYMBOL,cna_id_change$ENTREZID) %in% paste0(cna_id_uniq_rbind$SYMBOL,cna_id_uniq_rbind$ENTREZID)
cna_focal_genes_uniq <- cna_focal_genes[cna_focal_genes$SYMBOL %in% cna_id_change[cna_id_change$used,"SYMBOL"],]
#rownames(cna_focal_genes_uniq) <- sapply(strsplit(cna_focal_genes_uniq$SYMBOL, split="\\|"), "[", 1)
cna_focal_genes_uniq[grep("TTL",cna_focal_genes_uniq$SYMBOL),1:3]
cna_focal_genes_uniq <- cna_focal_genes_uniq[cna_focal_genes_uniq$ENTREZID != "646982",]
cna_id_change[cna_id_change$ENTREZID == "646982","used"] <- FALSE
rownames(cna_focal_genes_uniq) <- sapply(strsplit(cna_focal_genes_uniq$SYMBOL, split="\\|"), "[", 1)
cna_focal_genes_uniq <- cna_focal_genes_uniq[,4:ncol(cna_focal_genes_uniq)]
boxplot(cna_focal_genes_uniq)
# arm cna
cna_broad_arm <- read.table(paste0(cna_dir, "broad_values_by_arm.txt"), fill = T, header = T, sep = "\t")
rownames(cna_broad_arm) <- cna_broad_arm$Chromosome.Arm
cna_broad_arm <- cna_broad_arm[,-1]
colnames(cna_broad_arm) <- gsub("X","",colnames(cna_broad_arm))
save(HCC_PVTT_maf, cna_focal_genes_uniq, cna_id_change, cna_broad_arm, file = "./data/processed/01_tidy_data/clean_WES_data.Rdata")
rm(list = ls());gc()

########################
## protein
########################
LQ_dir <- "./data/alignment/MS/WD061LQ01/"
LQ_human <- as.data.frame(read.xlsx(sheet=1, colNames=T, rowNames=F, paste0(LQ_dir, "LQ_human.xlsx")))
# 去除无基因名或重复的蛋白
LQ_human <- LQ_human[LQ_human$Gene.name != "--",]
LQ_human <- LQ_human[!(LQ_human$Protein.accession %in% c('O96033','P42167','L0R8F8')),]
nrow(LQ_human[duplicated(LQ_human$Protein.accession),])
nrow(LQ_human[duplicated(LQ_human$Gene.name),])
LQ_id_change <- LQ_human[,c("Protein.accession","Gene.name")]
rm(LQ_dir)
# change ID
# fusion protein
LQ_id_change[grep("/",LQ_id_change$Gene.name),]
# Protein.accession > GRCh38
load("./data/references/GRCh37_GRCh38_id.Rdata")
sum(LQ_id_change$Gene.name %in% c(GRCh37_GRCh38_id$grch37_gene_name,GRCh37_GRCh38_id$grch38_gene_name))
LQ_id_change[(LQ_id_change$Gene.name %in% GRCh37_GRCh38_id$grch37_gene_name) & !(LQ_id_change$Gene.name %in% GRCh37_GRCh38_id$grch38_gene_name),]
LQ_in37_not38 <- LQ_id_change[(LQ_id_change$Gene.name %in% GRCh37_GRCh38_id$grch37_gene_name) & !(LQ_id_change$Gene.name %in% GRCh37_GRCh38_id$grch38_gene_name),]
LQ_in37_not38$grch37_gene_name <- LQ_in37_not38$Gene.name
LQ_in37_not38 <- merge(LQ_in37_not38, GRCh37_GRCh38_id, by="grch37_gene_name")
LQ_in38 <- LQ_id_change[(LQ_id_change$Gene.name %in% GRCh37_GRCh38_id$grch38_gene_name),]
LQ_in38$grch38_gene_name <- LQ_in38$Gene.name
LQ_in38 <- merge(LQ_in38, GRCh37_GRCh38_id, by="grch38_gene_name")
LQ_in38[LQ_in38$grch38_gene_name %in% LQ_in38[duplicated(LQ_in38$grch38_gene_name),"grch38_gene_name"],]
LQ_in38 <- LQ_in38[!(LQ_in38$grch38_gene_id %in% c("ENSG00000271858.5","ENSG00000280987.4","ENSG00000289685.1","ENSG00000228741.2","ENSG00000285053.1","ENSG00000105501.13")),]
LQ_in38 <- LQ_in38[!duplicated(LQ_in38$ENTREZID),]
LQ_not37_not38 <- LQ_id_change[!(LQ_id_change$Gene.name %in% c(GRCh37_GRCh38_id$grch37_gene_name,GRCh37_GRCh38_id$grch38_gene_name)),]
LQ_not37_not38$gene_name <- c("C19orf38","C11orf58","RBMY1C","U2AF1","CBS","IGHV3-30-5","IGHV3-43D","IGHV4-38-2","GATD3","TRB","HLA-DRB4","ATP5MJ","SMIM11","ERVK-7","HLA-DRB3",
                              "UQCC4","UQCC6","BARGIN","C17orf49","METTL13","C5orf15","C12orf75","C12orf43","ATP5MK","C1orf35","C15orf48","C10orf88","L1RE1")
LQ_not37_not38$ENTREZID <- c("ENSG00000214212","ENSG00000110696",NA,"ENSG00000160201","ENSG00000160200",NA,NA,NA,
                             "ENSG00000160221",NA,NA,"ENSG00000156411","ENSG00000205670",NA,NA,"ENSG00000174109",
                             "ENSG00000204954",NA,"ENSG00000258315","ENSG00000010165","ENSG00000113583","ENSG00000235162",
                             "ENSG00000157895","ENSG00000173915","ENSG00000143793","ENSG00000166920","ENSG00000119965",NA)
LQ_not37_not38$grch38_gene_name <- LQ_not37_not38$gene_name
LQ_not37_not38 <- merge(LQ_not37_not38, GRCh37_GRCh38_id, all.x=T, by="grch38_gene_name")
LQ_not37_not38 <- LQ_not37_not38[,colnames(LQ_not37_not38) != "ENTREZID.y"]
colnames(LQ_not37_not38) <- gsub("ENTREZID.x","ENTREZID",colnames(LQ_not37_not38))
LQ_not37_not38[LQ_not37_not38$gene_name %in% LQ_in38$grch38_gene_name,]
LQ_not37_not38[LQ_not37_not38$gene_name %in% LQ_in37_not38$grch38_gene_name,]
colnames(LQ_in37_not38)
##
LQ_id_change_new <- rbind(LQ_not37_not38[,c("Protein.accession","Gene.name","ENTREZID","grch37_gene_id","grch37_gene_name","grch37_gene_type","grch38_gene_id","grch38_gene_name","grch38_gene_type")],
                          LQ_in38[,c("Protein.accession","Gene.name","ENTREZID","grch37_gene_id","grch37_gene_name","grch37_gene_type","grch38_gene_id","grch38_gene_name","grch38_gene_type")],
                          LQ_in37_not38[,c("Protein.accession","Gene.name","ENTREZID","grch37_gene_id","grch37_gene_name","grch37_gene_type","grch38_gene_id","grch38_gene_name","grch38_gene_type")])
sum(LQ_id_change_new$Protein.accession %in% LQ_id_change$Protein.accession)
sum(LQ_id_change$Protein.accession %in% LQ_id_change_new$Protein.accession)
sum(is.na(LQ_id_change_new$grch38_gene_name))
LQ_id_change_new$new_gene_name <- LQ_id_change_new$grch38_gene_name
LQ_id_change_new[is.na(LQ_id_change_new$new_gene_name),"new_gene_name"] <- LQ_id_change_new[is.na(LQ_id_change_new$new_gene_name),"grch37_gene_name"]
LQ_id_change_new[duplicated(LQ_id_change_new$new_gene_name),]
##
LQ_human_new <- merge(LQ_human, LQ_id_change_new[,c("Gene.name","new_gene_name")], by="Gene.name")
LQ_human_new <- LQ_human_new[order(rowMeans(LQ_human_new[,grep("iBAQ.",colnames(LQ_human_new))]),decreasing = T),]
LQ_human_new <- LQ_human_new[!duplicated(LQ_human_new$new_gene_name),]
rownames(LQ_human_new) <- LQ_human_new$new_gene_name
# 鉴定到的蛋白，iBAQ>0
LQ_human_idt <- LQ_human_new[,grep("iBAQ.",colnames(LQ_human_new))]
colnames(LQ_human_idt) <- gsub("_","",sapply(strsplit(colnames(LQ_human_idt),split="\\."), function(x){x[2]}))
colnames(LQ_human_idt) <- paste0(gsub("[A-Z]","",colnames(LQ_human_idt)),gsub("[0-9]","",colnames(LQ_human_idt)))
# 剔除iBAQ为NA的蛋白(SLC31A2)
LQ_human_idt[is.na(LQ_human_idt[,1]),]
LQ_human_idt <- LQ_human_idt[!is.na(LQ_human_idt[,1]),]
# 57P号样本高丰度蛋白占比较强，且鉴定到的蛋白数量明显低于其它样本。剔除57号相关样本
LQ_human_idt <- LQ_human_idt[,gsub('[A-Z]','',colnames(LQ_human_idt)) != "57"]
dim(LQ_human_idt)
# 60x8666
# 可定量蛋白，iBAQ>0的样本不低于一半
LQ_human_qnt <- LQ_human_idt
idx <- rowSums(LQ_human_qnt == 0) <= ncol(LQ_human_qnt)*0.5
table(idx)
LQ_human_qnt <- LQ_human_qnt[idx,]
# 用limma进行分位数标准化
LQ_human_qnt[LQ_human_qnt == 0] <- NA
LQ_human_qnt <- normalizeQuantiles(LQ_human_qnt)
# log2()转换
LQ_human_qnt <- log2(LQ_human_qnt)
# 缺失值插补
imp <- impute.knn(as.matrix(LQ_human_qnt))
LQ_human_qnt <- as.data.frame(imp$data)
rm(imp,idx)
dim(LQ_human_qnt)
# 得到60x7503的蛋白表达矩阵
# PCA，使用全部基因
# 批次效应
pca_anno <- data.frame(Samples=colnames(LQ_human_qnt), Tissues=gsub("[0-9]","",colnames(LQ_human_qnt)))
pca_anno <- pca_anno[order(pca_anno$Tissues),]
pca_data <- prcomp(data.frame(t(LQ_human_qnt)), scale. = TRUE)
pca_x <- round(summary(pca_data)$importance[2, 1]*100, 1)
pca_y <- round(summary(pca_data)$importance[2, 2]*100, 1)
pca_gg <- data.frame(Samples=rownames(pca_data$x), pca_data$x) %>%
  left_join(pca_anno, by = "Samples")
ggplot(pca_gg, aes(x = PC1, y = PC2)) +
  geom_point(aes(color=Tissues,shape=Tissues),size=0.5) +
  labs(title="fpkm-remove-batches",
       x=paste("PC1","(", pca_x,"%)",sep=" "),
       y=paste("PC2","(", pca_y,"%)",sep=" ")) +
  stat_ellipse(aes(group=Tissues), level = 0.95, size = 0.2) +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))
boxplot(LQ_human_qnt[,pca_anno$Samples])
range(LQ_human_qnt)
save(LQ_human_idt, LQ_human_qnt, LQ_id_change_new, file = "./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(list = ls()[!(ls() %in% c("LQ_id_change_new"))]);gc()

########################
## phosphosite
########################
LPST_dir <- "./data/alignment/MS/WD061LPST01/"
LPST_human <- as.data.frame(read.xlsx(sheet=1, colNames=T, rowNames=F, paste0(LPST_dir, "LPST_human.xlsx")))
# 去除无基因名或重复的蛋白
LPST_human <- LPST_human[LPST_human$Gene.name != "--",]
LPST_human <- LPST_human[!(LPST_human$Protein.accession %in% c('P42167','P39880','P84996','P0DP91','Q6EEV4')),]
LPST_id_change <- LPST_human[,c("Names","Protein.accession","Gene.name")]
nrow(LPST_id_change[duplicated(LPST_id_change$Gene.name),])
rm(LPST_dir)
save(LPST_id_change, file = "./data/processed/01_tidy_data/LPST_id_change.Rdata")
# Protein.accession > GRCh38
load("./data/references/GRCh37_GRCh38_id.Rdata")
unique(LPST_id_change$Gene.name)
unique(LPST_id_change[!(LPST_id_change$Gene.name %in% c(GRCh37_GRCh38_id$grch37_gene_name,GRCh37_GRCh38_id$grch38_gene_name)),"Protein.accession"])
unique(LPST_id_change[!(LPST_id_change$Gene.name %in% c(GRCh37_GRCh38_id$grch37_gene_name)),"Protein.accession"])
unique(LPST_id_change[!(LPST_id_change$Gene.name %in% c(GRCh37_GRCh38_id$grch38_gene_name)),"Protein.accession"])
# fusion protein
LPST_id_change[grep("/",LPST_id_change$Gene.name),]
##
LPST_in37_not38 <- LPST_id_change[(LPST_id_change$Gene.name %in% GRCh37_GRCh38_id$grch37_gene_name) & !(LPST_id_change$Gene.name %in% GRCh37_GRCh38_id$grch38_gene_name),]
LPST_in37_not38$grch37_gene_name <- LPST_in37_not38$Gene.name
LPST_in37_not38 <- merge(LPST_in37_not38, GRCh37_GRCh38_id, by="grch37_gene_name")
LPST_in38 <- LPST_id_change[(LPST_id_change$Gene.name %in% GRCh37_GRCh38_id$grch38_gene_name),]
LPST_in38$grch38_gene_name <- LPST_in38$Gene.name
LPST_in38 <- merge(LPST_in38, GRCh37_GRCh38_id, by="grch38_gene_name")
LPST_in38[LPST_in38$Names %in% LPST_in38[duplicated(LPST_in38$Names),"Names"],]
LPST_in38 <- LPST_in38[!(LPST_in38$ENTREZID %in% c("ENSG00000280987","ENSG00000254093","ENSG00000105501","ENSG00000228741","ENSG00000285053")),]
LPST_in38 <- LPST_in38[!duplicated(LPST_in38$Names),]
LPST_not37_not38 <- LPST_id_change[!(LPST_id_change$Gene.name %in% c(GRCh37_GRCh38_id$grch37_gene_name,GRCh37_GRCh38_id$grch38_gene_name)),]
LPST_not37_not38[!duplicated(LPST_not37_not38$Protein.accession),]
LPST_not37_not38 <- merge(LPST_not37_not38, LQ_id_change_new[,c("Protein.accession","Gene.name","ENTREZID","new_gene_name")], all.x=T, by=c("Protein.accession","Gene.name"))
LPST_not37_not38[is.na(LPST_not37_not38$new_gene_name),]
# 注意融合蛋白gene1/gene2
LPST_not37_not38[is.na(LPST_not37_not38$new_gene_name),"new_gene_name"] <- c(rep("SIK1B",5),rep("CNK3/IPCEF1",3),"KIR2DS1",rep("TRAPPC14",5),rep("C1orf56",3),"C1orf116")
LPST_not37_not38[is.na(LPST_not37_not38$new_gene_name),"ENTREZID"] <- c(rep(NA,5),rep("ENSG00000288520",3),NA,rep("ENSG00000146826",5),rep("ENSG00000143443",3),"ENSG00000182795")
LPST_not37_not38$grch38_gene_name <- LPST_not37_not38$new_gene_name
LPST_not37_not38 <- merge(LPST_not37_not38, GRCh37_GRCh38_id, all.x=T, by="grch38_gene_name")
LPST_not37_not38 <- LPST_not37_not38[,colnames(LPST_not37_not38) != "ENTREZID.y"]
colnames(LPST_not37_not38) <- gsub("ENTREZID.x", "ENTREZID", colnames(LPST_not37_not38))
LPST_not37_not38[LPST_not37_not38$new_gene_name %in% LPST_in38$grch38_gene_name,]
LPST_not37_not38[LPST_not37_not38$new_gene_name %in% LPST_in37_not38$grch38_gene_name,]
colnames(LPST_in37_not38)
##
LPST_id_change_new <- rbind(LPST_not37_not38[,c("Names","Protein.accession","Gene.name","ENTREZID","grch37_gene_id","grch37_gene_name","grch37_gene_type","grch38_gene_id","grch38_gene_name","grch38_gene_type")],
                            LPST_in38[,c("Names","Protein.accession","Gene.name","ENTREZID","grch37_gene_id","grch37_gene_name","grch37_gene_type","grch38_gene_id","grch38_gene_name","grch38_gene_type")],
                            LPST_in37_not38[,c("Names","Protein.accession","Gene.name","ENTREZID","grch37_gene_id","grch37_gene_name","grch37_gene_type","grch38_gene_id","grch38_gene_name","grch38_gene_type")])
sum(LPST_id_change_new$Protein.accession %in% LPST_id_change$Protein.accession)
sum(LPST_id_change$Protein.accession %in% LPST_id_change_new$Protein.accession)
sum(is.na(LPST_id_change_new$grch38_gene_name))
LPST_id_change_new$new_gene_name <- LPST_id_change_new$grch38_gene_name
LPST_id_change_new[is.na(LPST_id_change_new$new_gene_name),"new_gene_name"] <- LPST_id_change_new[is.na(LPST_id_change_new$new_gene_name),"grch37_gene_name"]
sum(is.na(LPST_id_change_new$new_gene_name))
LPST_id_change_new[duplicated(LPST_id_change_new$Names),]
LPST_id_change_new$new_Names <- paste0(LPST_id_change_new$new_gene_name, "_", sapply(strsplit(LPST_id_change_new$Names, split="_"), "[", 2))
####
LPST_human_new <- merge(LPST_human, LPST_id_change_new[,c("Names","new_Names")], by="Names")
LPST_human_new <- LPST_human_new[order(rowMeans(LPST_human_new[,grep("Intensity.",colnames(LPST_human_new))]),decreasing = T),]
LPST_human_new <- LPST_human_new[!duplicated(LPST_human_new$Names),]
rownames(LPST_human_new) <- LPST_human_new$new_Names
# 鉴定到的磷酸化位点，Intensity>0
LPST_human_idt <- LPST_human_new[,grep("Intensity.",colnames(LPST_human_new))]
colnames(LPST_human_idt) <- gsub("_","",sapply(strsplit(colnames(LPST_human_idt),split="\\."), function(x){x[2]}))
colnames(LPST_human_idt) <- paste0(gsub("[A-Z]","",colnames(LPST_human_idt)),gsub("[0-9]","",colnames(LPST_human_idt)))
# 融合蛋白
LPST_human_idt[grep("/",rownames(LPST_human_idt)),]
# 没有Intensity为NA的位点
LPST_human_idt[is.na(LPST_human_idt[,1]),]
# 剔除57号相关样本
LPST_human_idt <- LPST_human_idt[,gsub('[A-Z]','',colnames(LPST_human_idt)) != "57"]
dim(LPST_human_idt)
# 60x31853
# 可定量磷酸化位点，Intensity>0的样本不低于一半
LPST_human_qnt <- LPST_human_idt
idx <- rowSums(LPST_human_qnt == 0) <= ncol(LPST_human_qnt)*0.5
LPST_human_qnt <- LPST_human_qnt[idx,]
dim(LPST_human_qnt)
# 得到60x7657的磷酸化位点矩阵
# 用limma进行分位数标准化
LPST_human_qnt[LPST_human_qnt == 0] <- NA
LPST_human_qnt <- normalizeQuantiles(LPST_human_qnt)
# log2()转换
LPST_human_qnt <- log2(LPST_human_qnt)
# 缺失值插补
imp <- impute.knn(as.matrix(LPST_human_qnt))
LPST_human_qnt <- as.data.frame(imp$data)
# 融合蛋白
LPST_human_qnt[grep("/",rownames(LPST_human_qnt)),]
LPST_human_qnt_fusion <- LPST_human_qnt[grep("/",rownames(LPST_human_qnt)),]
LPST_human_qnt <- LPST_human_qnt[!(grepl("/",rownames(LPST_human_qnt))),]
rm(imp, idx)
# PCA，使用全部位点
# 批次效应
pca_anno <- data.frame(Samples=colnames(LPST_human_qnt), Tissues=gsub("[0-9]","",colnames(LPST_human_qnt)))
pca_anno <- pca_anno[order(pca_anno$Tissues),]
pca_data <- prcomp(data.frame(t(LPST_human_qnt)), scale. = TRUE)
pca_x <- round(summary(pca_data)$importance[2, 1]*100, 1)
pca_y <- round(summary(pca_data)$importance[2, 2]*100, 1)
pca_gg <- data.frame(Samples=rownames(pca_data$x), pca_data$x) %>%
  left_join(pca_anno, by = "Samples")
ggplot(pca_gg, aes(x = PC1, y = PC2)) +
  geom_point(aes(color=Tissues,shape=Tissues),size=0.5) +
  labs(title="fpkm-remove-batches",
       x=paste("PC1","(", pca_x,"%)",sep=" "),
       y=paste("PC2","(", pca_y,"%)",sep=" ")) +
  stat_ellipse(aes(group=Tissues), level = 0.95, size = 0.2) +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))
boxplot(LPST_human_qnt[,pca_anno$Samples])
range(LPST_human_qnt)
save(LPST_human_idt, LPST_human_qnt, LPST_human_qnt_fusion, LPST_id_change_new, file = "./data/processed/01_tidy_data/clean_LPST_data.Rdata")
rm(list = ls()[!(ls() %in% c("LPST_human_qnt"))]);gc()

########################
## phosphoprotein
########################
LPST_human_protein <- LPST_human_qnt
LPST_human_protein$protein <- sapply(strsplit(rownames(LPST_human_protein),split="_"), function(x){x[1]})
phosphoprotein <- stats::aggregate(. ~ protein, data=LPST_human_protein, median)
rownames(phosphoprotein) <- phosphoprotein$protein
phosphoprotein <- phosphoprotein[,-1]
# PCA，使用全部位点
# 批次效应
pca_anno <- data.frame(Samples=colnames(phosphoprotein), Tissues=gsub("[0-9]","",colnames(phosphoprotein)))
pca_anno <- pca_anno[order(pca_anno$Tissues),]
pca_data <- prcomp(data.frame(t(phosphoprotein)), scale. = TRUE)
pca_x <- round(summary(pca_data)$importance[2, 1]*100, 1)
pca_y <- round(summary(pca_data)$importance[2, 2]*100, 1)
pca_gg <- data.frame(Samples=rownames(pca_data$x), pca_data$x) %>%
  left_join(pca_anno, by = "Samples")
ggplot(pca_gg, aes(x = PC1, y = PC2)) +
  geom_point(aes(color=Tissues,shape=Tissues),size=0.5) +
  labs(title="fpkm-remove-batches",
       x=paste("PC1","(", pca_x,"%)",sep=" "),
       y=paste("PC2","(", pca_y,"%)",sep=" ")) +
  stat_ellipse(aes(group=Tissues), level = 0.95, size = 0.2) +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))
boxplot(phosphoprotein[,pca_anno$Samples])
range(phosphoprotein)
save(phosphoprotein, file = "./data/processed/01_tidy_data/phosphoprotein.Rdata")
rm(list = ls());gc()











