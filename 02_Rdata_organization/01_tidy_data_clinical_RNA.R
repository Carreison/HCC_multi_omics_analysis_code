## 整理临床信息，使其标准化，用于后续分析。
# 记录中1为男性(male)，0为女性(female)；
# HBV相关的记录比较杂乱，这里只保留HBsAg作为乙肝诊断的标准。HBsAg诊断的阈值为1，小于等于1为阴性，大于1为阳性；
# HCV的诊断阈值为1，小于等于1为阴性，大于1为阳性；
# Liver.cirrhosis记录为S4/S3-4/任何结节都表示患有肝硬化，记录为0/无/其它S期的表示没有患肝硬化；
# 肿瘤直径的组数对应肿瘤个数，分析时取体积较大的一个。有的直径记录有2个有的有3个，计算时取较大的2个直径。体积计算公式：长径x短径x短径x0.5；
# 记录的4个thrombus参数中，0表示没有，1表示有；
# Microvasular.invasion中记录M0和0都是指没有MVI；
# AFP阈值为200，分为小于等于200，和大于200两组。记录为"无"的设为缺失；
# Tumor.encapsulation记录为0表示没有，记录为1表示部分完整，2表示完整；
# Preoperative.treatment中记录为"无"指临床病例没看到治疗记录；
# 最后合并临床生存数据，记录的是OS天数，除以30后变为月数。
## 整理RNA测序数据

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(tximport)
library(openxlsx)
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
## clinical information
########################
clinical <- as.data.frame(read.xlsx("./02data/ClinicalInfo/HCC_PVTT_clinical_combined.xlsx", sheet = 1, colNames = T, rowNames = F))
colnames(clinical)
clinical <- clinical[,c(1:4,6,13:31)]
# Gender
table(clinical$`Gender(male.1.female.0)`)
clinical$`Gender(male.1.female.0)` <- gsub(1,"male",clinical$`Gender(male.1.female.0)`)
clinical$`Gender(male.1.female.0)` <- gsub(0,"female",clinical$`Gender(male.1.female.0)`)
table(clinical$`Gender(male.1.female.0)`)
colnames(clinical)[which(colnames(clinical) == 'Gender(male.1.female.0)')] <- "Gender"
# Age
clinical$Age <- as.numeric(clinical$Age)
# HBsAg
table(clinical$HBsAg)
clinical$HBsAgn <- as.numeric(gsub("肝外五科查不到","",
                                   gsub("无","",
                                        gsub("阴","0.01",
                                             gsub("阳","250",
                                                  gsub("＋","",
                                                       gsub("\\+","",
                                                            gsub(">","",
                                                                 gsub("<","",
                                                                      gsub("－","",
                                                                           gsub("-","",
                                                                                gsub("/","",clinical$HBsAg))))))))))))
clinical$HBsAg <- gsub('FALSE','-',gsub('TRUE','+',as.character(clinical$HBsAgn > 1)))
clinical$HBsAg <- factor(clinical$HBsAg, levels = c('-','+'))
clinical <- clinical[,1:24]
table(clinical$HBsAg)
# Liver.cirrhosis
table(clinical$Liver.cirrhosis)
clinical[grep("S4|S3-4|结节",clinical$Liver.cirrhosis),"Liver.cirrhosis"] <- "Yes"
clinical[((!grepl("Yes",clinical$Liver.cirrhosis)) & (!is.na(clinical$Liver.cirrhosis))),"Liver.cirrhosis"] <- "No"
clinical$Liver.cirrhosis <- factor(clinical$Liver.cirrhosis, levels = c('No','Yes'))
table(clinical$Liver.cirrhosis)
# BCLC
table(clinical$BCLC.stage)
# TNM
table(clinical$TNM.Stage)
# Tumor number
table(clinical$Tumor.number)
# Diameter.of.tumor(cm)
table(clinical$`Diameter.of.tumor(cm)`)
clinical$`Diameter.of.tumor(cm)` <- gsub("；","; ",clinical$`Diameter.of.tumor(cm)`)
clinical$`Diameter.of.tumor(cm)` <- gsub("; ",";",clinical$`Diameter.of.tumor(cm)`)
clinical$`Diameter.of.tumor(cm)` <- gsub(";","; ",clinical$`Diameter.of.tumor(cm)`)
clinical$`Diameter.of.tumor(cm)` <- gsub("cm","",clinical$`Diameter.of.tumor(cm)`)
clinical$`Diameter.of.tumor(cm)` <- gsub("×","x",clinical$`Diameter.of.tumor(cm)`)
clinical$`Diameter.of.tumor(cm)` <- gsub("X","x",clinical$`Diameter.of.tumor(cm)`)
clinical$`Diameter.of.tumor(cm)` <- gsub("x","x",clinical$`Diameter.of.tumor(cm)`)
clinical$`Diameter.of.tumor(cm)` <- gsub("\\*","x",clinical$`Diameter.of.tumor(cm)`)
clinical[grep(";",clinical$`Diameter.of.tumor(cm)`),"Diameter.of.tumor(cm)"]
# Volume.of.tumor(cm3)
source("/Users/hpd/Documents/toolbox/library/RFunction/dia2vol.R")
clinical$`Volume.of.tumor(cm3)` <- sapply(dia2vol(clinical$`Diameter.of.tumor(cm)`), function(x){max(as.numeric(unlist(strsplit(x,split = ";"))))})
# Portal.vein.tumor.thrombus
table(clinical$Portal.vein.tumor.thrombus)
clinical$Portal.vein.tumor.thrombus <- gsub('1','+',gsub('0','-',clinical$Portal.vein.tumor.thrombus))
clinical$Portal.vein.tumor.thrombus <- factor(clinical$Portal.vein.tumor.thrombus, levels = c('-','+'))
# Bile.duct.thrombus
table(clinical$Bile.duct.thrombus)
clinical$Bile.duct.thrombus <- gsub('1','+',gsub('0','-',clinical$Bile.duct.thrombus))
clinical$Bile.duct.thrombus <- factor(clinical$Bile.duct.thrombus, levels = c('-','+'))
# Hepatic.venous.thrombus
table(clinical$Hepatic.venous.thrombus)
clinical$Hepatic.venous.thrombus <- gsub('1','+',gsub('0','-',clinical$Hepatic.venous.thrombus))
clinical$Hepatic.venous.thrombus <- factor(clinical$Hepatic.venous.thrombus, levels = c('-','+'))
# Vena.cava.thrombus
table(clinical$Vena.cava.thrombus) # 这个8是标错了，实际是0
clinical$Vena.cava.thrombus <- gsub('8','-',gsub('1','+',gsub('0','-',clinical$Vena.cava.thrombus)))
clinical$Vena.cava.thrombus <- factor(clinical$Vena.cava.thrombus, levels = c('-','+'))
# MVI
table(clinical$Microvasular.invasion)
clinical$Microvasular.invasion <- gsub(" ","",clinical$Microvasular.invasion)
clinical$Microvasular.invasion <- gsub("无","0",clinical$Microvasular.invasion)
clinical$Microvasular.invasion <- gsub("M0","0",clinical$Microvasular.invasion)
clinical$Microvasular.invasion <- gsub("0","M0",clinical$Microvasular.invasion)
clinical$Microvasular.invasion <- factor(clinical$Microvasular.invasion, levels = c('M0','M1','M2'))
# AFP
table(clinical$`AFP(ng/ml)`)
clinical$`AFP(ng/ml)` <- gsub("无",NA,clinical$`AFP(ng/ml)`)
clinical$`AFP(ng/ml)` <- gsub(">","",clinical$`AFP(ng/ml)`)
clinical$`AFP(ng/ml)` <- gsub("＞","",clinical$`AFP(ng/ml)`)
clinical$`AFP(ng/ml)` <- round(as.numeric(clinical$`AFP(ng/ml)`), 1)
clinical$`AFP(ng/ml)`[(clinical$`AFP(ng/ml)` > 1210) & !is.na(clinical$`AFP(ng/ml)`)] <- 1210
# ALT,.aminoleucine.transferase.(U/L)
table(clinical$`ALT,.aminoleucine.transferase.(U/L)`)
# g-GT
table(clinical$`γ-GT,.γ-glutamyltransferase.(U/L)`)
# TB,.Total.bilirubin.(µmol/L)
table(clinical$`TB,.Total.bilirubin.(µmol/L)`)
# Tumor.encapsulation(0:without;1:partial;2:intact)
table(clinical$`Tumor.encapsulation（无0.部分完整.1.完整.2）`)
# Radiotherapy
table(clinical$Preoperative.treatment)
clinical$Radiotherapy <- "-"
table(clinical$Radiotherapy)
clinical[grep("放疗",clinical$Preoperative.treatment),"Radiotherapy"] <- "+"
table(clinical$Radiotherapy)
# survival
table(clinical$`Death（1）or.live(0)`)
table(clinical$DFS)
table(clinical$OS)
##
colnames(clinical)
clinical <- clinical[,c(1:9,25,20,11:19,26,22:24)]
colnames(clinical)
colnames(clinical)[11] <- "Tumor.encapsulation(0:without;1:partial;2:intact)"
colnames(clinical)[17] <- "AFP(ng/mL)"
colnames(clinical)[22] <- "Survial(1:death,0:alive)"
colnames(clinical)[23] <- "DFS(day)"
colnames(clinical)[24] <- "OS(day)"
colnames(clinical)
save(clinical,file = "./02data/ClinicalInfo/clinical_info.Rdata")
# 整理临床数据
load("./data/clinical/clinical_info.Rdata")
colnames(clinical)[1] <- "Samples"
colnames(clinical)[10] <- "Tumor.volume"
colnames(clinical)[11] <- "Tumor.encapsulation"
colnames(clinical)[16] <- "MVI"
colnames(clinical)[18] <- "ALT(U/L)"
colnames(clinical)[19] <- "γ-GT(U/L)"
colnames(clinical)[20] <- "TB(µmol/L)"
colnames(clinical)[22] <- "Survial"
clinical <- clinical[,c("Samples","Gender","Age","HBsAg","Liver.cirrhosis","Tumor.volume","MVI","AFP(ng/mL)",
                        "ALT(U/L)","γ-GT(U/L)","TB(µmol/L)","Tumor.encapsulation","Radiotherapy","Survial","OS(day)")]
clinical_N <- clinical
clinical_N$Samples <- paste0(clinical_N$Samples,"N")
clinical_T <- clinical
clinical_T$Samples <- paste0(clinical_T$Samples,"T")
clinical_P <- clinical
clinical_P$Samples <- paste0(clinical_P$Samples,"P")
clinical_clean_PTN <- rbind(clinical_N, clinical_T, clinical_P)
rm(clinical_N, clinical_T, clinical_P)
save(clinical_clean_PTN,file = "./data/clinical/clinical_clean_PTN.Rdata")
rm(list = ls())

########################
## RNA-服务器上
########################
sample_tb <- data.frame()
for (i in dir('./rawdata')) {
  for (j in dir(file.path('./rawdata',i))) {
    for (k in dir(file.path('./rawdata',i,j))) {
      tmp_sample <- gsub('PVTT','P',k)
      tmp_path <- file.path('./results/01_alignment',j,tmp_sample,'RSEM',paste0(tmp_sample,'.genes.results'))
      sample_tb <- rbind(sample_tb, data.frame(Batches=i, Samples=tmp_sample, Path=tmp_path))
      rm(tmp_path, tmp_sample)
    };rm(k)
  };rm(j)
};rm(i)
# 检查样本重复
table(sample_tb$Batches)
sample_tb <- subset(sample_tb, Batches != 'batchC_2')
sample_tb <- sample_tb[order(sample_tb$Samples),]
sample_tb_dup <- sample_tb[sample_tb$Samples %in% sample_tb[duplicated(sample_tb$Samples),'Samples'],]
sample_tb_dup$Batches <- factor(sample_tb_dup$Batches, levels = c('batchA','batchC','batchB'))
sample_tb_dup <- sample_tb_dup[order(sample_tb_dup$Samples, sample_tb_dup$Batches),]
sample_tb_redup <- sample_tb_dup[duplicated(sample_tb_dup$Samples),]
sample_tb <- sample_tb[!(sample_tb$Path %in% sample_tb_redup$Path),]
sample_tb[(sample_tb$Samples %in% sample_tb_dup$Samples),]
rm(sample_tb_dup, sample_tb_redup)
# 校对样本名
# batchC-121和batchA/B-74是同一个，batchC-124和batchA-66是同一个
sample_tb[(sample_tb$Samples %in% c('121N','121T','121P','74N','74T','74P','124N','124T','124P','66N','66T','66P')),]
sample_tb <- sample_tb[!grepl('^121[N|T|P]',sample_tb$Samples),]
sample_tb <- sample_tb[!grepl('^124[N|T|P]',sample_tb$Samples),]
##
sample_tb$Tissues <- gsub('Tumor','PT',gsub('P','PVTT',gsub('N','NAT',gsub('T','Tumor',gsub('[0-9]','',sample_tb$Samples)))))
sample_tb$Tissues <- factor(sample_tb$Tissues, levels = c('NAT','PT','PVTT'))
table(sample_tb$Tissues)
sample_tb$Cases <- as.numeric(gsub('[A-Z]','',sample_tb$Samples))
sum(table(sample_tb$Cases) == 3)
sample_tb <- sample_tb[,c("Batches","Tissues","Cases","Samples","Path")]
# tximport
rsem_files <- sample_tb$Path
names(rsem_files) <- sample_tb$Samples
all(file.exists(rsem_files)) # 检查路径是否正确
txi_rsem <- tximport(rsem_files, type = "rsem", txIn = FALSE, txOut = FALSE)
rm(rsem_files)
# 过滤样本和基因：保留protein_coding基因，并过滤掉所有样本表达为0的基因。
load("./data/references/gtf_v19_df_pcGENEs.Rdata")
txi_rsem$counts <- round(txi_rsem$counts[gtf_v19_df$id_name,])
txi_rsem$abundance <- txi_rsem$abundance[gtf_v19_df$id_name,]
txi_rsem$length <- txi_rsem$length[gtf_v19_df$id_name,]
txi_rsem$counts <- txi_rsem$counts[rowSums(txi_rsem$counts) > 0,]
txi_rsem$abundance <- txi_rsem$abundance[rownames(txi_rsem$counts),]
txi_rsem$length <- txi_rsem$length[rownames(txi_rsem$counts),]
# 对length进行knn插补，参考：https://support.bioconductor.org/p/92763/。DESeq2导入时会使用average transcript lengths
txi_rsem$length[txi_rsem$length == 0] <- NA
# 剔除超过一半样本length为0的基因(12个)
idx <- rowSums(is.na(txi_rsem$length)) > nrow(sample_tb)*0.5
table(idx)
txi_rsem$length <- txi_rsem$length[!idx,]
txi_rsem$abundance <- txi_rsem$abundance[!idx,]
txi_rsem$counts <- txi_rsem$counts[!idx,]
length_imp <- impute.knn(txi_rsem$length)
txi_rsem$length <- length_imp$data
rm(length_imp,idx)
# 剔除SYMBOL名重复的基因(98个)
rsem_counts <- as.data.frame(txi_rsem$counts)
rsem_counts <- rsem_counts[order(rowSums(rsem_counts),decreasing = T),]
rsem_counts$SYMBOL <- sapply(strsplit(rownames(rsem_counts),split = "_"), function(x){x[2]})
rsem_counts <- rsem_counts[!(duplicated(rsem_counts$SYMBOL)),]
txi_rsem$abundance <- txi_rsem$abundance[rownames(rsem_counts),]
rsem_id_change <- data.frame(rsem_id=rownames(rsem_counts),
                             gene_name=rsem_counts$SYMBOL)
rsem_id_change$gene_id <- sapply(strsplit(rsem_id_change$rsem_id,split = "_"),function(x){x[1]})
# change ID
# GRCh37 > GRCh38
load("./data/references/GRCh37_GRCh38_id.Rdata")
sum(rsem_id_change$gene_id %in% GRCh37_GRCh38_id$grch37_gene_id)
sum(GRCh37_GRCh38_id$grch37_gene_id %in% rsem_id_change$gene_id)
GRCh37_GRCh38_id_rsem <- subset(GRCh37_GRCh38_id, grch37_gene_id %in% rsem_id_change$gene_id)
GRCh37_GRCh38_id_rsem[GRCh37_GRCh38_id_rsem$grch37_gene_id %in% GRCh37_GRCh38_id_rsem[duplicated(GRCh37_GRCh38_id_rsem$grch37_gene_id),"grch37_gene_id"], ]
GRCh37_GRCh38_id_rsem <- GRCh37_GRCh38_id_rsem[!duplicated(GRCh37_GRCh38_id_rsem$grch37_gene_id),]
sum(rsem_id_change$gene_id %in% GRCh37_GRCh38_id_rsem$grch37_gene_id)
sum(GRCh37_GRCh38_id_rsem$grch37_gene_id %in% rsem_id_change$gene_id)
rsem_id_change$grch37_gene_id <- rsem_id_change$gene_id
rsem_id_change <- merge(GRCh37_GRCh38_id_rsem, rsem_id_change, by="grch37_gene_id")
sum(is.na(rsem_id_change$grch38_gene_name))
rsem_id_change$new_gene_name <- rsem_id_change$grch38_gene_name
rsem_id_change[is.na(rsem_id_change$new_gene_name),"new_gene_name"] <- rsem_id_change[is.na(rsem_id_change$new_gene_name),"grch37_gene_name"]
rsem_id_change_dup <- rsem_id_change[rsem_id_change$new_gene_name %in% rsem_id_change[duplicated(rsem_id_change$new_gene_name),"new_gene_name"],]
# 13个new_gene_name重复
sum(rsem_id_change$grch37_gene_name == rsem_id_change$new_gene_name)
sum(rsem_id_change$rsem_id %in% rownames(rsem_counts))
sum(rownames(rsem_counts) %in% rsem_id_change$rsem_id)
sum(is.na(rsem_id_change$new_gene_name))
rsem_id_change[duplicated(rsem_id_change$new_gene_name),]
# 13个new_gene_name重复，保留GRCh38中为protein_coding的 
rsem_counts$rsem_id <- rownames(rsem_counts)
rsem_counts <- merge(rsem_counts, rsem_id_change[,c("rsem_id","grch38_gene_type","new_gene_name")], by="rsem_id")
rsem_counts <- rsem_counts[!(rsem_counts$rsem_id %in% (rsem_id_change_dup[is.na(rsem_id_change_dup$grch38_gene_type),"rsem_id"])),]
txi_rsem$abundance <- txi_rsem$abundance[rsem_counts$rsem_id,]
rownames(txi_rsem$abundance) <- rsem_counts$new_gene_name
txi_rsem$counts <- txi_rsem$counts[rsem_counts$rsem_id,]
rownames(txi_rsem$counts) <- rsem_counts$new_gene_name
txi_rsem$length <- txi_rsem$length[rsem_counts$rsem_id,]
rownames(txi_rsem$length) <- rsem_counts$new_gene_name
dim(txi_rsem$abundance)
# 得到360x19853的表达矩阵
rm(rsem_counts)

# 计算线粒体和血细胞比例
iFilter_HB_MT<-function(df,colgene){
  MT_genes<-df[,colgene][grepl('^MT-', df[,colgene], ignore.case = T)]
  HB_genes<-c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ")
  HB_genes<-intersect(HB_genes,df[,colgene][grepl('^HB', df[,colgene], ignore.case = T)])
  res<-data.frame()
  for (i in 2:ncol(df)) {
    df<-df[order(df[,i],decreasing = T),]
    res<-rbind(res,data.frame(Samples=colnames(df)[i],
                              top1=df[,colgene][1],
                              top2=df[,colgene][2],
                              top3=df[,colgene][3],
                              perc.HB=sum(df[(df[,colgene] %in% HB_genes),i]) / sum(df[,i]),
                              perc.MT=sum(df[(df[,colgene] %in% MT_genes),i]) / sum(df[,i])))
  }
  return(res)
}
# 用count值
rsem_cnts <- as.data.frame(txi_rsem$counts)
range(rsem_cnts)
rsem_cnts$gene <- rownames(rsem_cnts)
rsem_cnts <- rsem_cnts[,c(ncol(rsem_cnts),1:(ncol(rsem_cnts) - 1))]
mt_hb_prec <- iFilter_HB_MT(rsem_cnts, 'gene')
sample_tb <- merge(mt_hb_prec, sample_tb, by='Samples')
table(sample_tb$Batches)
table(sample_tb$Batches, sample_tb$perc.MT < 0.2)
table(sample_tb$Batches, sample_tb$perc.HB < 0.01)
ggplot(sample_tb, aes(x=Batches, y=`perc.MT`))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c('batchA','batchB'),
                                        c('batchA','batchC'),
                                        c('batchC','batchB')))

# 导入批次信息
rownames(sample_tb) <- sample_tb$Samples
# 导入临床信息
load("./results/02_tidy_data/clinical_info.Rdata")
clinical_N <- clinical
clinical_N$Samples <- paste0(clinical_N$`Sample.no.`, 'N')
clinical_T <- clinical
clinical_T$Samples <- paste0(clinical_T$`Sample.no.`, 'T')
clinical_P <- clinical
clinical_P$Samples <- paste0(clinical_P$`Sample.no.`, 'P')
clinical_NTP <- rbind(clinical_N, clinical_T, clinical_P)
rm(clinical_N, clinical_T, clinical_P, clinical)
##
sum(sample_tb$Samples %in% clinical_NTP$Samples)
sample_tb[!(sample_tb$Samples %in% clinical_NTP$Samples),"Samples"]
sample_tb <- merge(sample_tb[,1:9], clinical_NTP[,3:ncol(clinical_NTP)], by="Samples", all.x=TRUE)
colnames(sample_tb)
rownames(sample_tb) <- sample_tb$Samples
sample_tb <- sample_tb[colnames(txi_rsem$counts),]
# DESeq2
dds <- DESeqDataSetFromTximport(txi_rsem, sample_tb, ~1)
dim(dds)
# 剔除mt基因比例高于50%(含)的样本
dds <- dds[,dds$perc.MT < 0.5]
dim(dds)
# 预过滤表达之和<=1的基因
dds <- dds[rowSums(counts(dds)) > 1,]
dim(dds)
# 先过滤样本，再过滤基因，不然可能有全为0的样本，导致报错

# fpkm
dds_fpkm <- as.data.frame(fpkm(dds, robust = TRUE))
min(rowSums(dds_fpkm))
dds_fpkm <- dds_fpkm[,dds@colData$Samples]
dds_fpkm <- log2(dds_fpkm+1)
range(dds_fpkm)
all(dds@colData$Samples == colnames(dds_fpkm))
# https://support.bioconductor.org/p/83286/
# 确保输入数据已经scale了
boxplot(dds_fpkm)
# 对线粒体进行校正
design <- model.matrix(~Tissues + perc.MT + Batches, data=dds@colData[,c("Samples","Batches","Cases","Tissues","perc.MT")])
treatment_design <- design[,1:3]
batch_design <- design[,-(1:3)]
fpkm_mt <- limma::removeBatchEffect(dds_fpkm,design=treatment_design,covariates=batch_design)
fpkm_mt <- as.data.frame(fpkm_mt)
range(fpkm_mt)
boxplot(fpkm_mt)
# 不对线粒体进行校正
mm1 <- model.matrix(~Tissues, data=dds@colData[,c("Samples","Batches","Cases","Tissues")])
fpkm_bt <- limma::removeBatchEffect(dds_fpkm, batch=dds@colData$Batches, design=mm1)
fpkm_bt <- as.data.frame(fpkm_bt)
range(fpkm_bt)
boxplot(fpkm_bt)

# PCA，使用全部基因
f_run_pca <- function(in_anno, in_data){
  pca_data <- prcomp(data.frame(t(in_data)), scale. = TRUE)
  pca_x <- round(summary(pca_data)$importance[2, 1]*100, 1)
  pca_y <- round(summary(pca_data)$importance[2, 2]*100, 1)
  pca_gg <- data.frame(Samples=rownames(pca_data$x), pca_data$x) %>%
    left_join(in_anno, by = "Samples")
  res <- list(res=pca_data, x=pca_x, y=pca_y, gg=pca_gg)
  rm(pca_data, pca_x, pca_y, pca_gg)
  return(res)
}

# 批次效应
pca_anno <- as.data.frame(dds@colData[,c("Samples","Batches","Tissues","perc.MT")])
pca_anno <- pca_anno[order(pca_anno$Tissues),]
pca_res_raw <- f_run_pca(pca_anno, dds_fpkm)
pca_res_bt <- f_run_pca(pca_anno, fpkm_bt)
pca_res_mt <- f_run_pca(pca_anno, fpkm_mt)
# 绘图
p1 <- ggplot(pca_res_raw$gg, aes(x = PC1, y = PC2, col = Batches)) +
  geom_point(aes(color=Batches,shape=Tissues),size=0.5) +
  labs(title="fpkm-remove-batches",
       x=paste("PC1","(", pca_res_raw$x,"%)",sep=" "),
       y=paste("PC2","(", pca_res_raw$y,"%)",sep=" ")) +
  stat_ellipse(aes(group=Batches), level = 0.95, size = 0.2) +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))

p2 <- ggplot(pca_res_bt$gg, aes(x = PC1, y = PC2, col = Batches)) +
  geom_point(aes(color=Batches,shape=Tissues),size=0.5) +
  labs(title="fpkm-remove-batches",
       x=paste("PC1","(", pca_res_bt$x,"%)",sep=" "),
       y=paste("PC2","(", pca_res_bt$y,"%)",sep=" ")) +
  stat_ellipse(aes(group=Batches), level = 0.95, size = 0.2) +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))

p3 <- ggplot(pca_res_mt$gg, aes(x = PC1, y = PC2, col = Batches)) +
  geom_point(aes(color=Batches,shape=Tissues),size=0.5) +
  labs(title="fpkm-remove-mt",
       x=paste("PC1","(", pca_res_mt$x,"%)",sep=" "),
       y=paste("PC2","(", pca_res_mt$y,"%)",sep=" ")) +
  stat_ellipse(aes(group=Batches), level = 0.95, size = 0.2) +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))

p1|p2|p3

# 不校正线粒体时的影响
p4 <- ggplot(pca_res_bt$gg, aes(x = PC1, y = PC2, col = `perc.MT`)) +
  geom_point(aes(color=`perc.MT`,shape=Tissues),size=0.5) +
  labs(title="fpkm-remove-bt-col",
       x=paste("PC1","(", pca_res_bt$x,"%)",sep=" "),
       y=paste("PC2","(", pca_res_bt$y,"%)",sep=" ")) +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))

p5 <- ggplot(pca_res_bt$gg, aes(x = PC1, y = `perc.MT`, col = Batches)) +
  geom_point(aes(color=Batches,shape=Tissues),size=0.5) +
  geom_smooth(formula = 'y ~ x', method = "lm", se = TRUE, color = "blue") +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))

p6 <- ggplot(pca_res_bt$gg, aes(x = PC2, y = `perc.MT`, col = Batches)) +
  geom_point(aes(color=Batches,shape=Tissues),size=0.5) +
  geom_smooth(formula = 'y ~ x', method = "lm", se = TRUE, color = "blue") +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))

p7 <- ggplot(pca_res_mt$gg, aes(x = PC1, y = `perc.MT`, col = Batches)) +
  geom_point(aes(color=Batches,shape=Tissues),size=0.5) +
  geom_smooth(formula = 'y ~ x', method = "lm", se = TRUE, color = "blue") +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))

p8 <- ggplot(pca_res_mt$gg, aes(x = PC2, y = `perc.MT`, col = Batches)) +
  geom_point(aes(color=Batches,shape=Tissues),size=0.5) +
  geom_smooth(formula = 'y ~ x', method = "lm", se = TRUE, color = "blue") +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))

p4|p5|p6|p7|p8
# 线粒体对C2有显著的影响
cor.test(pca_res_bt$gg$PC1, pca_res_bt$gg$perc.MT)
cor.test(pca_res_bt$gg$PC2, pca_res_bt$gg$perc.MT)
cor.test(pca_res_mt$gg$PC1, pca_res_bt$gg$perc.MT)
cor.test(pca_res_mt$gg$PC2, pca_res_bt$gg$perc.MT)

save(dds, dds_fpkm, fpkm_bt, fpkm_mt, rsem_id_change, pca_res_raw, pca_res_bt, pca_res_mt, sample_tb, txi_rsem, file = "./results/02_tidy_data/clean_RNA_data.Rdata")
rm(list = ls());gc()
###############

