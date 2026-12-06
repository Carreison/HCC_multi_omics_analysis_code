# tumor states

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(maftools)
library(NMF)
library(DESeq2)
library(limma)
library(MatrixGenerics)
library(clusterProfiler)
library(org.Hs.eg.db)
library(genefilter)
library(GSVA)
library(Biobase)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(pheatmap)
library(plyr)
library(tidyr)
library(dplyr)
library(optparse)
library(getopt)

# load data
load("./results/02_tidy_data/clean_RNA_data.Rdata")
rm(pca_res_raw, pca_res_bt, pca_res_mt, rsem_id_change, sample_tb, txi_rsem)

# nmf
## RNA
ntd <- normTransform(dds)
# 去批次效应
ntd_df <- assay(ntd)
range(ntd_df)
all(dds@colData$Samples == colnames(ntd_df))
# 确保输入数据已经scale了
boxplot(ntd_df)

# 不对线粒体进行校正
mm <- model.matrix(~Tissues, colData(ntd))
ntd_bt <- limma::removeBatchEffect(ntd_df, batch=ntd$Batches, design=mm)
ntd_bt <- as.data.frame(ntd_bt)
range(ntd_bt)
boxplot(ntd_bt)

# 对线粒体进行校正
# https://support.bioconductor.org/p/83286/
design <- model.matrix(~Tissues + perc.MT + Batches, data=colData(ntd))
treatment_design <- design[,1:3]
batch_design <- design[,-(1:3)]
ntd_mt <- limma::removeBatchEffect(ntd_df,design=treatment_design,covariates=batch_design)
ntd_mt <- as.data.frame(ntd_mt)
range(ntd_mt)
boxplot(ntd_mt)

# 批次效应评估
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
pca_res_raw <- f_run_pca(pca_anno, ntd_df)
pca_res_bt <- f_run_pca(pca_anno, ntd_bt)
pca_res_mt <- f_run_pca(pca_anno, ntd_mt)
# 绘图
p1 <- ggplot(pca_res_raw$gg, aes(x = PC1, y = PC2, col = Batches)) +
  geom_point(aes(color=Batches,shape=Tissues),size=0.5) +
  labs(title="ntd-remove-batches",
       x=paste("PC1","(", pca_res_raw$x,"%)",sep=" "),
       y=paste("PC2","(", pca_res_raw$y,"%)",sep=" ")) +
  stat_ellipse(aes(group=Batches), level = 0.95, size = 0.2) +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))

p2 <- ggplot(pca_res_bt$gg, aes(x = PC1, y = PC2, col = Batches)) +
  geom_point(aes(color=Batches,shape=Tissues),size=0.5) +
  labs(title="ntd-remove-batches",
       x=paste("PC1","(", pca_res_bt$x,"%)",sep=" "),
       y=paste("PC2","(", pca_res_bt$y,"%)",sep=" ")) +
  stat_ellipse(aes(group=Batches), level = 0.95, size = 0.2) +
  theme_bw()+
  theme(panel.grid=element_blank(),
        text = element_text(size = 6))

p3 <- ggplot(pca_res_mt$gg, aes(x = PC1, y = PC2, col = Batches)) +
  geom_point(aes(color=Batches,shape=Tissues),size=0.5) +
  labs(title="ntd-remove-mt",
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
# 线粒体对C2有显著的影响，结果与fpkm的一致
cor.test(pca_res_bt$gg$PC1, pca_res_bt$gg$perc.MT)
cor.test(pca_res_bt$gg$PC2, pca_res_bt$gg$perc.MT)
cor.test(pca_res_mt$gg$PC1, pca_res_bt$gg$perc.MT)
cor.test(pca_res_mt$gg$PC2, pca_res_bt$gg$perc.MT)

# 计算Mad
Expr_ls <- list(df=as.data.frame(ntd_df), bt=ntd_bt, mt=ntd_mt)
Expr_mads <- list()
for (i in names(Expr_ls)) {
  tmp_madDt <- data.frame(genes=rownames(Expr_ls[[i]]), 
                          Mads=MatrixGenerics::rowMads(as.matrix(Expr_ls[[i]]), useNames = TRUE))
  tmp_madDt <- tmp_madDt[order(tmp_madDt$Mads,decreasing = T),]
  Expr_mads[[i]] <- tmp_madDt
  rm(tmp_madDt)
};rm(i)
plot(Expr_mads$mt$Mads)
# RNA:2000-3000, protein:1000-1500, phoshpsite:1000-1500, phosphoprotein:700-1000
Expr_mads_used <- lapply(Expr_mads, function(x){x[1:3000,]})
# 校正负值
range(Expr_ls$bt)
Expr_nneg_ls <- list()
for (i in names(Expr_ls)) {
  tmp_nneg <- nneg(as.matrix(Expr_ls[[i]]))
  tmp_nneg <- tmp_nneg[Expr_mads_used[[i]]$genes,(gsub("[0-9]","",colnames(tmp_nneg)) != "N")]
  Expr_nneg_ls[[i]] <- tmp_nneg
  rm(tmp_nneg)
};rm(i)
# NMF
# 服务器可随机重复运行几次，取不同NMF随机数和特征基因
#save(Expr_ls, Expr_mads, Expr_mads_used, Expr_nneg_ls, file = "./results/03_tumor_states/data_for_nmf.Rdata")
rm(list = ls())

# 运行nmf
load("./results/03_tumor_states/data_for_nmf.Rdata")
rm(Expr_ls, Expr_mads, Expr_mads_used)
# RNA:3000, protein:1500, phoshpsite:1500, phosphoprotein:1000
Expr_nmf <- list()
for (i in names(Expr_nneg_ls)) {
  # 第一轮NMF
  tmp_NMF1 <- nmf(Expr_nneg_ls[[i]],rank=2:6,nrun=50,seed=123, .options=list(parallel=F))
  # 第二轮NMF
  tmp_NMF2 <- list()
  for (j in 2:6) {
    tmp_NMF2[[paste0("sub",j)]] <- nmf(Expr_nneg_ls[[i]], rank=j, nrun=300, seed=123, .options=list(parallel=F))
  };rm(j)
  # 提取亚型信息
  tmp_subgroup <- data.frame(Samples=colnames(Expr_nneg_ls[[i]]))
  for (k in names(tmp_NMF2)) {
    tmp_sub <- data.frame(sub=predict(tmp_NMF2[[k]]))
    tmp_sub$Samples <- rownames(tmp_sub)
    tmp_sub$sub <- as.character(tmp_sub$sub)
    colnames(tmp_sub) <- c(k, "Samples")
    tmp_subgroup <- merge(tmp_subgroup, tmp_sub, by="Samples")
    rm(tmp_sub)
  };rm(k)
  tmp_subgroup$Tissues <- gsub("[0-9]","",tmp_subgroup$Samples)
  tmp_subgroup$Tissues <- gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",tmp_subgroup$Tissues)))
  tmp_subgroup$Tissues <- factor(tmp_subgroup$Tissues,levels=c("NAT","Tumor","PVTT"))
  tmp_subgroup <- tmp_subgroup[order(tmp_subgroup$Tissues, 
                                     tmp_subgroup$sub2,
                                     tmp_subgroup$sub3,
                                     tmp_subgroup$sub4,
                                     tmp_subgroup$sub5,
                                     tmp_subgroup$sub6,
                                     decreasing = F),]
  Expr_nmf[[i]][["NMF1"]] <- tmp_NMF1
  Expr_nmf[[i]][["NMF2"]] <- tmp_NMF2
  Expr_nmf[[i]][["subtype"]] <- tmp_subgroup
  rm(tmp_NMF1, tmp_NMF2, tmp_subgroup)
};rm(i)
#save.image("./results/03_tumor_states/tumor_states.Rdata")
rm(list = ls());gc()

# 亚型选择
load("./results/03_tumor_states/tumor_states.Rdata")
plot(Expr_nmf$mt$NMF1)
consensusmap(Expr_nmf$mt$NMF1)
plot(silhouette(Expr_nmf$mt$NMF2$sub3))
plot(silhouette(Expr_nmf$mt$NMF2$sub4))
# silhouette的结果是3个亚型效果比4个好
# 合并分群
omics_subs <- merge(Expr_nmf$df$subtype[,1:6], Expr_nmf$bt$subtype[,1:6], all.y=T, by="Samples")
colnames(omics_subs) <- gsub(".x", "_df", gsub(".y", "_bt", colnames(omics_subs)))
omics_subs <- merge(omics_subs, Expr_nmf$mt$subtype[,1:6], all.y=T, by="Samples")
colnames(omics_subs)[12:16] <- paste0(colnames(omics_subs)[12:16], "_mt")
table(omics_subs$sub3_df, omics_subs$sub3_bt)
table(omics_subs$sub3_bt, omics_subs$sub3_mt)
# 
# 三个亚型间PCA
n=names(Expr_nneg_ls)[3]
subn="sub4_"
data.frame(Samples=rownames(prcomp(data.frame(t(Expr_nneg_ls[[n]])), scale. = TRUE) $x), 
           prcomp(data.frame(t(Expr_nneg_ls[[n]])), scale. = TRUE) $x) %>%
  left_join(omics_subs[,c("Samples",paste0(subn,n))], by = "Samples") %>%
  ggplot(aes(x = PC1, y = PC2, col = eval(parse(text=paste0(subn,n))))) +
  labs(fill="subs", col="subs") +
  stat_density_2d(geom = "polygon", aes(alpha = ..level.., fill = eval(parse(text=paste0(subn,n))))) +
  geom_point(aes(col=eval(parse(text=paste0(subn,n)))),size=0.5) +
  stat_ellipse(aes(group=eval(parse(text=paste0(subn,n)))), level = 0.95, size = 0.2)
rm(n, subn)

# 亚型特征
load("./results/02_tidy_data/clean_RNA_data.Rdata")
rm(dds, pca_res_bt, pca_res_raw, pca_res_mt, sample_tb, rsem_id_change, txi_rsem)
h.all.v7.5.1.entrez <- read.gmt("./results/03_tumor_states/h.all.v7.5.1.entrez.gmt")
ssGeneset<-list()
for (i in unique(h.all.v7.5.1.entrez$term)) {
  ssGeneset[[i]] <- unlist(h.all.v7.5.1.entrez[h.all.v7.5.1.entrez$term == i,"gene"])
};rm(i)
# gsva 
Expr_for_gsva <- list(df=dds_fpkm, bt=fpkm_bt, mt=fpkm_mt)
omics_gsva <- list()
for (i in names(Expr_for_gsva)) {
  tmp_dt <- as.data.frame(Expr_for_gsva[[i]])
  tmp_dt$SYMBOL <- rownames(tmp_dt)
  suppressWarnings({
    IDchange <- bitr(geneID=tmp_dt$SYMBOL,fromType="SYMBOL",toType="ENTREZID",OrgDb="org.Hs.eg.db")
  })
  tmp_dt <- merge(tmp_dt,IDchange,by="SYMBOL")
  tmp_dt <- tmp_dt[order(rowMeans(tmp_dt[,!(colnames(tmp_dt) %in% c("SYMBOL","ENTREZID"))]),decreasing = T),]
  tmp_dt <- tmp_dt[!duplicated(tmp_dt$ENTREZID),]
  rownames(tmp_dt) <- tmp_dt$ENTREZID
  tmp_dt <- tmp_dt[,!(colnames(tmp_dt) %in% c("SYMBOL","ENTREZID"))]
  suppressWarnings({
    gsva_matrix <- gsva(as.matrix(tmp_dt),ssGeneset,method='ssgsea',kcdf='Gaussian',abs.ranking=TRUE)
  }) 
  # 好几个函数都报warning转成error，导致运行中断。有哪个包的版本冲突了
  gsva_matrix <- as.data.frame(gsva_matrix)
  rownames(gsva_matrix) <- gsub("HALLMARK_","",rownames(gsva_matrix))
  omics_gsva[[i]] <- gsva_matrix
  rm(tmp_dt, IDchange, gsva_matrix)
};rm(i)
rm(Expr_for_gsva)
n=names(omics_gsva)[3]
pheatmap(omics_gsva[[n]][,Expr_nmf[[n]]$subtype[order(Expr_nmf[[n]]$subtype$sub3, decreasing = F),"Samples"]], 
         cluster_rows = T, cluster_cols = F, scale = "row")
rm(n)
# gsea
# 亚型差异分析
source("./scripts/ilimma2.R")
Expr_for_limma <- list(df=dds_fpkm[,Expr_nmf$df$subtype$Samples],
                       bt=fpkm_bt[,Expr_nmf$bt$subtype$Samples],
                       mt=fpkm_mt[,Expr_nmf$mt$subtype$Samples])
Expr_limma <- list()
for (i in names(Expr_for_limma)) {
  tmp_anno <- Expr_nmf[[i]]$subtype
  tmp_anno$Cases <- gsub("[A-Z]","",tmp_anno$Samples)
  tmp_anno$sub3 <- paste0("S", tmp_anno$sub3)
  tmp_anno$sub3 <- factor(tmp_anno$sub3, levels = c("S1","S2","S3"))
  rownames(tmp_anno) <- tmp_anno$Samples
  Expr_limma[[i]] <- suppressWarnings({
    ilimma(dt_mat=Expr_for_limma[[i]],
           dt_anno=tmp_anno,
           idesign="sub3",
           ipaired="Cases",
           lst=list(c("S1-S2"),c("S2-S3"),c("S3-S1")))
  })
  rm(tmp_anno)
};rm(i)
rm(ilimma, Expr_for_limma, dds_fpkm)
# GSEA
Expr_gsea <- list()
for (i in (names(Expr_limma))) {
  tmp_diff <- Expr_limma[[i]]$limma_t_df
  for (j in unique(tmp_diff$contrast)) {
    tmp_logFC <- subset(tmp_diff, contrast == j) %>% transform(SYMBOL=gene)
    tmp_logFC <- tmp_logFC[,c("SYMBOL", "logFC")]
    IDchange <- suppressWarnings({
      bitr(geneID=tmp_logFC$SYMBOL,fromType="SYMBOL",toType="ENTREZID",OrgDb="org.Hs.eg.db")
    })
    tmp_logFC <- merge(tmp_logFC,IDchange,by="SYMBOL")
    tmp_logFC <- tmp_logFC[order(tmp_logFC$logFC,decreasing = T),]
    tmp_logFC <- tmp_logFC[!is.na(tmp_logFC$logFC),]
    tmp_logFC <- tmp_logFC[!duplicated(tmp_logFC$ENTREZID),]
    geneList <- tmp_logFC$logFC
    names(geneList) <- tmp_logFC$ENTREZID
    tmp_gsea <- suppressWarnings({
      GSEA(geneList, TERM2GENE=h.all.v7.5.1.entrez, seed = T)
    })
    Expr_gsea[[i]][[j]] <- tmp_gsea
    rm(tmp_logFC,IDchange,geneList,tmp_gsea)
  };rm(j)
  rm(tmp_diff)
};rm(i)
rm(h.all.v7.5.1.entrez, ssGeneset)
ggplot(Expr_gsea$mt$`S3-S1`@result, aes(x=NES, y=ID))+
  geom_point(aes(size=-log10(p.adjust)))+
  geom_vline(xintercept = 0)
# df:S1:Mb-S2:Id-S3:Ie
# bt:S1:Ie-S2:Mb-S3:Id
# mt:S1:Id-S2:Mb-S3:Ie
omics_sub3 <- omics_subs[,c("Samples","sub3_df","sub3_bt","sub3_mt")]
omics_sub3$sub3_df <- gsub("3","Ie", gsub("1","Mb", gsub("2","Id", omics_sub3$sub3_df))) %>%
  factor(levels = c("Mb", "Ie", "Id"))
omics_sub3$sub3_bt <- gsub("3","Id", gsub("1","Ie", gsub("2","Mb", omics_sub3$sub3_bt))) %>%
  factor(levels = c("Mb", "Ie", "Id"))
omics_sub3$sub3_mt <- gsub("3","Ie", gsub("1","Id", gsub("2","Mb", omics_sub3$sub3_mt))) %>%
  factor(levels = c("Mb", "Ie", "Id"))
table(omics_sub3$sub3_df, omics_sub3$sub3_bt)
table(omics_sub3$sub3_bt, omics_sub3$sub3_mt)
table(omics_sub3$sub3_mt, omics_sub3$sub3_df)
omics_sub3$Tissues <- gsub("Tumor","PT",gsub("P","PVTT", gsub("T","Tumor", gsub("[0-9]","",omics_sub3$Samples)))) %>%
  factor(levels = c("PT", "PVTT"))
omics_sub3$Cases <- gsub("[A-Z]","",omics_sub3$Samples)
omics_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_df","sub3_bt","sub3_mt")]
rownames(omics_sub3) <- omics_sub3$Samples
omics_sub3 <- omics_sub3[order(omics_sub3$Tissues, omics_sub3$sub3_mt, omics_sub3$Cases),]
pheatmap(t(as.data.frame(matrix(rpois(3*nrow(omics_sub3), lambda=2),
                                nrow=nrow(omics_sub3),ncol=3,byrow=TRUE),
                         row.names = rownames(omics_sub3))), 
         cluster_rows = F, cluster_cols = F, 
         annotation_colors = list(sub3_mt=c(Mb="red",Ie="green",Id="blue")),
         annotation_col = omics_sub3[,c("Tissues","sub3_mt")])
# 亚型转变
table(omics_sub3$Tissues, omics_sub3$sub3_bt)
table(omics_sub3$Tissues, omics_sub3$sub3_mt)
paired_smps <- subset(omics_sub3, Cases %in% names(which(table(omics_sub3$Cases) == 2)))
paired_smps <- paired_smps[order(paired_smps$Cases, paired_smps$Tissues, paired_smps$sub3_mt),]
table(paired_smps$Cases)
table(paired_smps$Tissues)
##
tmp_smps <- subset(paired_smps, Tissues == "PT" & sub3_mt == "Id")$Cases
tmp_df <- subset(paired_smps, Cases  %in% tmp_smps)
table(tmp_df$Tissues, tmp_df$sub3_mt)
rm(tmp_smps, tmp_df)
#save(omics_subs, omics_sub3, Expr_gsea, Expr_limma, omics_gsva, paired_smps, file = "./results/03_tumor_states/omics_subgroups.Rdata")
rm(list = ls());gc()

# 与已发表论文中的HCC分型比较
load("./data/processed/15_new_RNA_samples/03_tumor_states/omics_subgroups.Rdata")
rm(Expr_gsea, Expr_limma, omics_gsva, paired_smps, omics_subs)
load("./data/processed/15_new_RNA_samples/03_tumor_states/data_for_nmf.Rdata")
rm(Expr_mads, Expr_mads_used, Expr_nneg_ls)
source("./05_shared_library/iSubtype_cluster.R")
# chiang: CTNNB1_class, Proliferation_class，Interferon_class
load(file = "./data/references/chiang_sub.Rdata")
# chiang-markers
chiang_markers <- list()
for (i in c("CTNNB1_class","Proliferation_class","Interferon_class")) {
  tmp_chiang <- subset(chiang_sub, subgroups == i)
  tmp_chiang <- tmp_chiang[!(duplicated(tmp_chiang$gene_name)),]
  rownames(tmp_chiang) <- tmp_chiang$gene_name
  tmp_chiang <- tmp_chiang[,c("subgroups","regu")]
  chiang_markers[[i]] <- tmp_chiang
  rm(tmp_chiang)
};rm(i)
# RNA:S1:rPf-S2:rMb-S3:rMe
# protein:S1:pPf-S2:pMb-S3:pMe
RNA_subs <- omics_sub3[,c("Samples","Tissues","sub3_mt")]
colnames(RNA_subs) <- c("Samples","Tissues","sub3")
table(RNA_subs$sub3)
RNA_subs$sub3 <- factor(RNA_subs$sub3, levels = c("Mb","Ie","Id"))
rownames(RNA_subs) <- RNA_subs$Samples
# k-means
RNA_chiang_ctnnb1 <- iSubtype_cluster(RNA_subs[!is.na(RNA_subs$sub3),c("Tissues","sub3")],
                                      "sub3",
                                      chiang_markers$CTNNB1_class,
                                      Expr_ls$mt[,(gsub("[0-9]","",colnames(Expr_ls$mt)) %in% c("P", "T"))],2)
RNA_chiang_ctnnb1$subtypes$matched_sub <- gsub("1","ctnnb1",gsub("2","other",RNA_chiang_ctnnb1$subtypes$matched_sub))
RNA_chiang_prol <- iSubtype_cluster(RNA_subs[!is.na(RNA_subs$sub3),c("Tissues","sub3")],
                                    "sub3",
                                    chiang_markers$Proliferation_class,
                                    Expr_ls$mt[,(gsub("[0-9]","",colnames(Expr_ls$mt)) %in% c("P", "T"))],
                                    2)
RNA_chiang_prol$subtypes$matched_sub <- gsub("1","other",gsub("2","proliferation",RNA_chiang_prol$subtypes$matched_sub))
RNA_chiang_ifn <- iSubtype_cluster(RNA_subs[!is.na(RNA_subs$sub3),c("Tissues","sub3")],
                                   "sub3",
                                   chiang_markers$Interferon_class,
                                   Expr_ls$mt[,(gsub("[0-9]","",colnames(Expr_ls$mt)) %in% c("P", "T"))],2)
RNA_chiang_ifn$subtypes$matched_sub <- gsub("1","interferon",gsub("2","other",RNA_chiang_ifn$subtypes$matched_sub))
rm(chiang_markers, chiang_sub)
# Hoshida
load("./data/references/Hoshida_geneset.Rdata")
hoshida_sub <- Hoshida_geneset[,c("Subtype","GeneID","Symbol")]
rownames(hoshida_sub) <- hoshida_sub$Symbol
hoshida_sub$regu <- "up"
hoshida_sub <- hoshida_sub[,c("Subtype","regu")]
RNA_hoshida <- iSubtype_cluster(RNA_subs[!is.na(RNA_subs$sub3),c("Tissues","sub3")],
                                "sub3",
                                hoshida_sub,
                                Expr_ls$mt[,(gsub("[0-9]","",colnames(Expr_ls$mt)) %in% c("P", "T"))],
                                3)
RNA_hoshida$subtypes$matched_sub <- gsub("3","c",gsub("2","b",gsub("1","a",RNA_hoshida$subtypes$matched_sub)))
RNA_hoshida$subtypes$matched_sub <- gsub("c","S2",gsub("b","S1",gsub("a","S3",RNA_hoshida$subtypes$matched_sub)))
rm(hoshida_sub, Hoshida_geneset)
# Fan-protein
load(file = "./data/references/fanJ_protein_sub_1274genes.Rdata")
GAOprotein_sub <- tmp
rm(tmp)
rownames(GAOprotein_sub) <- GAOprotein_sub$probe
GAOprotein_sub$regu <- "up"
GAOprotein_sub <- GAOprotein_sub[,c("class","regu")]
# RNA
RNA_GAOprotein <- iSubtype_cluster(RNA_subs[!is.na(RNA_subs$sub3),c("Tissues","sub3")],
                                   "sub3",
                                   GAOprotein_sub,
                                   Expr_ls$mt[,(gsub("[0-9]","",colnames(Expr_ls$mt)) %in% c("P", "T"))],
                                   3)
RNA_GAOprotein$subtypes$matched_sub <- gsub("1","Pf",gsub("2","Mb",gsub("3","Me",RNA_GAOprotein$subtypes$matched_sub)))
rm(GAOprotein_sub)
# 合并各个亚型
# all RNA  
published_sub_RNA <- merge(RNA_chiang_ctnnb1$subtypes[,c("Samples","matched_sub")], 
                           RNA_chiang_prol$subtypes[,c("Samples","matched_sub")], 
                           by="Samples") %>%
  merge(RNA_chiang_ifn$subtypes[,c("Samples","matched_sub")], by="Samples") %>%
  merge(RNA_hoshida$subtypes[,c("Samples","matched_sub")], by="Samples") %>%
  merge(RNA_GAOprotein$subtypes[,c("Samples","matched_sub")], by="Samples")
colnames(published_sub_RNA)[2:6] <- c("chiang_ctnnb1","chiang_proliferation","chiang_interferon","hoshida","Qiang_protein")
rownames(published_sub_RNA) <- published_sub_RNA$Samples
# 排序
published_sub_RNA$Tissues <- gsub("P","PVTT", gsub("T","Tumor", gsub("[0-9]","",published_sub_RNA$Samples))) %>%
  factor(levels = c("Tumor", "PVTT"))
published_sub_RNA <- published_sub_RNA[,c("Samples","Tissues","chiang_ctnnb1","chiang_proliferation","chiang_interferon","hoshida","Qiang_protein")]
published_sub_RNA <- published_sub_RNA[order(published_sub_RNA$Tissues, 
                                             published_sub_RNA$chiang_ctnnb1,
                                             published_sub_RNA$chiang_proliferation,
                                             published_sub_RNA$chiang_interferon,
                                             published_sub_RNA$hoshida,
                                             published_sub_RNA$Qiang_protein),]
published_sub <- list(RNA=published_sub_RNA)
rm(RNA_chiang_ctnnb1,RNA_chiang_prol,RNA_chiang_ifn,RNA_GAOprotein,RNA_hoshida,
   iSubtype_cluster,RNA_subs,published_sub_RNA)

# NCIP
load("./data/references/NCIP_geneset.Rdata")
NCIP_sub <- NCIP_geneset[c("GENE","HR")]
NCIP_sub <- NCIP_sub[!is.na(NCIP_sub$GENE),]
NCIP_sub <- NCIP_sub[!duplicated(NCIP_sub$GENE),]
rownames(NCIP_sub) <- NCIP_sub$GENE
NCIP_sub$risk <- gsub("FALSE","No",gsub("TRUE","Yes",as.character(NCIP_sub$HR > 1)))
NCIP_sub <- NCIP_sub[order(NCIP_sub$HR,decreasing = F),]
NCIP_sub <- NCIP_sub[,c("risk","HR")]
NCIP_sub$risk <- factor(NCIP_sub$risk,levels = c("No","Yes"))
NCIP_risk <- list()
for (i in names(published_sub)) {
  NCIP_sub_tmp <- NCIP_sub[rownames(NCIP_sub) %in% rownames(Expr_ls$mt),]
  NCIP_ann_tmp <- data.frame(risk=NCIP_sub_tmp$risk)
  rownames(NCIP_ann_tmp) <- rownames(NCIP_sub_tmp)
  tmp_NCIP <- as.data.frame(Expr_ls$mt)
  tmp_NCIP <- tmp_NCIP[rownames(NCIP_sub_tmp),rownames(published_sub[[i]])]
  tmp_NCIP_ls <- list(expr=tmp_NCIP, anno_row=NCIP_ann_tmp, anno_col=published_sub[[i]][,2:ncol(published_sub[[i]])])
  NCIP_risk[[i]] <- tmp_NCIP_ls
  rm(NCIP_sub_tmp, NCIP_ann_tmp, tmp_NCIP, tmp_NCIP_ls)
};rm(i)
n="RNA"
pheatmap(NCIP_risk[[n]]$expr,scale = "row",
         cluster_rows = F,cluster_cols = F,
         show_rownames = F,show_colnames = F,
         annotation_row = NCIP_risk[[n]]$anno_row, 
         annotation_col = NCIP_risk[[n]]$anno_col,
         width = 14 ,height = 7);rm(n)
rm(NCIP_geneset,NCIP_sub)
#save(published_sub, NCIP_risk, file = "./data/processed/15_new_RNA_samples/04_tumor_public_states/published_subgroup.Rdata")
rm(list = ls());gc()











