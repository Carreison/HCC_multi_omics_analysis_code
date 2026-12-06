# 肿瘤亚型特征
# FigureS4

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(DESeq2)
library(clusterProfiler)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(RColorBrewer)
library(pheatmap)
library(enrichplot)
library(venn)
library(circlize)
library(survival)
library(survminer)

## 绘图设置
figure_dir <- "./results/figures/FigureS4/"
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

################
# Figure S4A/S4B/S4C
# 亚型的通路特征及与已发表的亚型比较
figure_dir <- "./results/figures/FigureS4/"
load("./data/processed/my_colors.Rdata")
load("./data/clinical/clinical_info.Rdata")
clinical_info <- clinical
rm(clinical)
colnames(clinical_info)[1] <- "Cases"
colnames(clinical_info)
clinical_info <- clinical_info[,c(1,24,22,3:6,10,16:20,11,21)] 
colnames(clinical_info)[c(2,3,7:14)] <- c("futime","fustat","Cirrhosis","Volume","MVI","AFP","ALT","gGT","TB","Encapsulation")
clinical_info$Gender <- factor(clinical_info$Gender, levels = c("female","male"))
clinical_info$HBsAg <- factor(clinical_info$HBsAg, levels = c("-","+"))
clinical_info$Cirrhosis <- factor(clinical_info$Cirrhosis, levels = c("No","Yes"))
clinical_info$MVI <- factor(clinical_info$MVI, levels = c("M0","M1","M2"))
clinical_info$AFP <- factor(gsub("FALSE","low",gsub("TRUE","high",as.character(as.numeric(gsub(">","",clinical_info$AFP)) > 800))), levels = c("low","high"))
clinical_info$Encapsulation <- factor(gsub("1","Yes",gsub("0","No",gsub("2","1",clinical_info$Encapsulation))), levels = c("No","Yes"))
clinical_info$Radiotherapy <- factor(gsub("\\-","No",gsub("\\+","Yes",clinical_info$Radiotherapy)), levels = c("No","Yes"))
clinical_data_T <- clinical_info
clinical_data_T$Samples <- paste0(clinical_data_T$Cases, "T")
clinical_data_P <- clinical_info
clinical_data_P$Samples <- paste0(clinical_data_P$Cases, "P")
clinical_data_N <- clinical_info
clinical_data_N$Samples <- paste0(clinical_data_N$Cases, "N")
clinical_data <- rbind(clinical_data_T, clinical_data_P)
clinical_data <- rbind(clinical_data, clinical_data_N)
rm(clinical_data_T, clinical_data_P, clinical_data_N, clinical_info)
# RNA_sub3亚型
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Tissues","sub3_mt")]
colnames(RNA_sub3) <- c("Samples","Tissues","sub3" )
rm(omics_sub3, Expr_gsea, Expr_limma, omics_subs, omics_gsva, paired_smps)
# dds_fpkm
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(rsem_id_change, sample_tb, dds, dds_fpkm, fpkm_bt, txi_rsem, pca_res_bt, pca_res_mt, pca_res_raw)
# gsva
load("./data/processed/07_omics_integration/mutation_driver_expr_gsva.Rdata")
RNA_gsva <- mutation_driver_expr_gsva$gsva$RNA
RNA_gsva <- RNA_gsva[,!(colnames(RNA_gsva) %in% c("Samples","Cases","Tissues"))]
RNA_gsva <- as.data.frame(t(RNA_gsva))
rm(mutation_driver_expr_gsva)
# xcell
load("./data/processed/06_immune_states/xCell/dds_fpkm_xcell_ls.Rdata")
RNA_xcell <- dds_fpkm_xcell_ls$xcell[dds_fpkm_xcell_ls$family$xcell,]
rm(dds_fpkm_xcell_ls)
# 特征gene/gsva/xcell
load("./data/processed/09_RNA_subtypes/AHCC_LIHC_sub3_kmeans.Rdata")
sub3_gene <- AHCC_LIHC_sub3_kmeans$genes
rm(AHCC_LIHC_sub3_kmeans)
load("./data/processed/09_RNA_subtypes/RNA_sub3_tme.Rdata")
sub3_gsva <- subset(RNA_sub3_tme$gsva$kruskal, adj.P.Val < 0.000001)
sub3_xcell <- subset(RNA_sub3_tme$xcell$kruskal, adj.P.Val < 0.000001)
sub3_xcell <- sub3_xcell[!grepl("Fibroblasts",sub3_xcell$term),]
sub3_xcell <- sub3_xcell[!grepl("Endothelial",sub3_xcell$term),]
rm(RNA_sub3_tme)
##
all(sub3_gene %in% rownames(fpkm_mt))
RNA_fpkm <- fpkm_mt[sub3_gene, RNA_sub3$Samples]
all(sub3_gsva$term %in% rownames(RNA_gsva))
RNA_gsva <- RNA_gsva[sub3_gsva$term, RNA_sub3$Samples]
all(sub3_xcell$term %in% rownames(RNA_xcell))
RNA_xcell <- RNA_xcell[sub3_xcell$term, RNA_sub3$Samples]
rm(fpkm_mt, sub3_gene, sub3_gsva, sub3_xcell)
RNA_hp_mtx_ls <- list(fpkm=RNA_fpkm, gsva=RNA_gsva, xcell=RNA_xcell)
rm(RNA_fpkm, RNA_gsva, RNA_xcell)
# 合并gene/gsva/xcell
anno_sub3 <- merge(clinical_data[,2:ncol(clinical_data)], RNA_sub3, by="Samples")
anno_sub3 <- anno_sub3[order(anno_sub3$sub3, anno_sub3$Tissues),]
rownames(anno_sub3) <- anno_sub3$Samples
anno_sub3 <- anno_sub3[,c(1:3,15:17,4:14)]
# 注释颜色
anno_sub3_color <- list(Tissues=c(NAT=tissues_col[['NAT']],
                                  PT=tissues_col[['PT']],
                                  PVTT=tissues_col[['PVTT']]),
                        sub3=c(Mb=sub3_col[['Mb']],
                               Ie=sub3_col[['Ie']],
                               Id=sub3_col[['Id']]),
                        term=c(gene=ext3_col[1], gsva=ext3_col[2], xcell=ext3_col[3]))
# 排序
anno_sub3 <- anno_sub3[order(anno_sub3$sub3, anno_sub3$Tissues),]
RNA_hp_mtx_order <- list()
for (i in names(RNA_hp_mtx_ls)) {
  tmp_dt <- RNA_hp_mtx_ls[[i]]
  tmp_hc <- hclust(dist(tmp_dt))
  plot(tmp_hc)
  tmp_od <- tmp_dt[tmp_hc$labels[tmp_hc$order],anno_sub3$Samples]
  RNA_hp_mtx_order[[i]] <- list(hc=tmp_hc, mtx=tmp_od)
  rm(tmp_dt, tmp_hc, tmp_od)
};rm(i)
rm(RNA_hp_mtx_ls)
# 按亚型顺序和功能调整排序
fpkm_order <- rownames(RNA_hp_mtx_order$fpkm$mtx)
gsva_order <- rownames(RNA_hp_mtx_order$gsva$mtx)[c(c(26,27,30,33), # 代谢
                                                    c(1:5,9), # 免疫
                                                    c(6,8,10,20:25))] # 增殖
xcell_order <- rownames(RNA_hp_mtx_order$xcell$mtx)[c(4,6,3,5,8,1,2,10,9,7)]
RNA_hp_mtx_order$fpkm$mtx <- RNA_hp_mtx_order$fpkm$mtx[fpkm_order,]
RNA_hp_mtx_order$gsva$mtx <- RNA_hp_mtx_order$gsva$mtx[gsva_order,]
rownames(RNA_hp_mtx_order$gsva$mtx) <- tolower(gsub("_"," ",gsub("HALLMARK_","",rownames(RNA_hp_mtx_order$gsva$mtx))))
RNA_hp_mtx_order$xcell$mtx <- RNA_hp_mtx_order$xcell$mtx[xcell_order,]
rm(fpkm_order, gsva_order, xcell_order)
RNA_hp_mtx_order$anno <- anno_sub3
RNA_hp_mtx_order$anno_color <- anno_sub3_color
rm(anno_sub3, RNA_sub3, anno_sub3_color)
# 作图
all(colnames(RNA_hp_mtx_order$fpkm$mtx) == colnames(RNA_hp_mtx_order$xcell$mtx))
pdf(paste0(figure_dir,"S4A.pdf"), 10, 30)
pheatmap(RNA_hp_mtx_order$gsva$mtx,
         scale = "row",
         cluster_col = F,cluster_rows = F,
         show_colnames = F, show_rownames = T,
         col = colorRampPalette(rev(brewer.pal(9,"RdBu")))(255),
         annotation_col = RNA_hp_mtx_order$anno[,c(5,6)], 
         annotation_colors = RNA_hp_mtx_order$anno_color,
         fontsize=12,fontsize_row=11,cellwidth=1,cellheight=12.2)
dev.off()
pdf(paste0(figure_dir,"S4C.pdf"), 10, 30)
pheatmap(RNA_hp_mtx_order$xcell$mtx,
         scale = "row",
         cluster_col = F,cluster_rows = F,
         show_colnames = F, show_rownames = T,
         col = colorRampPalette(rev(brewer.pal(9,"RdBu")))(255),
         annotation_col = RNA_hp_mtx_order$anno[,c(5,6)], 
         annotation_colors = RNA_hp_mtx_order$anno_color,
         fontsize=12,fontsize_row=11,cellwidth=1,cellheight=12.2)
dev.off()
#save(RNA_hp_mtx_order, file = "./data/processed/FigureS4/S4A-S4C.Rdata")
rm(list = ls());gc()

# 已发表的亚型比较
figure_dir <- "./results/figures/FigureS4/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/09_RNA_subtypes/RNA_published_sub.Rdata")
pubSub_ann_col <- list(Tissues=c(PT=tissues_col[['PT']],
                                 PVTT=tissues_col[['PVTT']]),
                       sub3=c(Mb=sub3_col[['Mb']],
                              Ie=sub3_col[['Ie']],
                              Id=sub3_col[['Id']]),
                       chiang_ctnnb1=c(ctnnb1=pubSub_col[['Yes']], other=pubSub_col[['No']]),
                       chiang_interferon=c(interferon=pubSub_col[['Yes']], other=pubSub_col[['No']]),
                       chiang_proliferation=c(proliferation=pubSub_col[['Yes']], other=pubSub_col[['No']]),
                       hoshida=c(S3=sub3_col[['Mb']],
                                 S1=sub3_col[['Ie']],
                                 S2=sub3_col[['Id']]),
                       Qiang_protein=c(`Mb`=sub3_col[['Mb']],
                                       `Me`=sub3_col[['Id']],
                                       `Pf`=sub3_col[['Ie']]),
                       risk=c(Yes=risk_col[['up']],
                              No=risk_col[['down']]))
NCIP_mtx <- RNA_published_sub$published_sub$expr
NCIP_hp_anno_col <- RNA_published_sub$published_sub$anno_col
NCIP_hp_anno_col$Tissues <- factor(gsub("Tumor","PT",NCIP_hp_anno_col$Tissues),levels = c("PT","PVTT"))
NCIP_hp_anno_col <- NCIP_hp_anno_col[order(NCIP_hp_anno_col$sub3, NCIP_hp_anno_col$Tissues),]
NCIP_mtx <- NCIP_mtx[,rownames(NCIP_hp_anno_col)]
NCIP_hp_anno_row <- RNA_published_sub$published_sub$anno_row
RNA_sub3_pubSubtype <- list(mtx=NCIP_mtx, anno_col=NCIP_hp_anno_col, anno_row=NCIP_hp_anno_row, anno_color=pubSub_ann_col)
rm(NCIP_mtx, NCIP_hp_anno_col, NCIP_hp_anno_row, pubSub_ann_col)

# 1. 关闭所有图形设备
graphics.off()

# 2. 确认没有遗留设备
dev.list()
# 应该是 NULL

pdf(paste0(figure_dir,"S4B.pdf"), 10, 15)
pheatmap(2^(RNA_sub3_pubSubtype$mtx), scale = "row",
         cluster_col = F, cluster_rows = F,
         show_colnames = F, show_rownames = F, 
         col = colorRampPalette(rev(brewer.pal(9,"RdBu")))(255),
         annotation_row = RNA_sub3_pubSubtype$anno_row, 
         annotation_col = RNA_sub3_pubSubtype$anno_col[,c(6:7)],
         annotation_colors = RNA_sub3_pubSubtype$anno_color,
         fontsize=12,fontsize_row=11,cellwidth=1,cellheight=0.6)
dev.off()
#save(RNA_sub3_pubSubtype, file = "./data/processed/FigureS4/S4B.Rdata")
rm(list = ls());gc()

#############
# Figure S4D-I
# 亚型微环境状态
figure_dir <- "./results/figures/FigureS4/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/09_RNA_subtypes/RNA_sub3_tme.Rdata")
RNA_sub3_tme_df <- RNA_sub3_tme$tme
for (i in c("sub3")) {
  for (j in c("TILs","tls","cyt","inflamed","ifng")) {
    if(i == "Tissues"){
      comp_lst <- list(c("PVTT","PT"))
      tmp_col <- tissues_col[c("PT","PVTT")]
      tmp_w <- c(1.8,1.7,1.2,1.7,1.6,1.5,1.5); tmp_h <- 1.7
    }else if(i == "sub3"){
      comp_lst <- list(c("Mb","Ie"),c("Ie","Id"),c("Id","Mb"))
      tmp_col <- sub3_col
      tmp_w <- c(1.7,1.6,1.3,1.6,1.5,1.4,1.4); tmp_h <- 1.7
    }
    names(tmp_w) <- c("StromalScore","ImmuneScore","TILs","tls","cyt","ifng","inflamed")
    tmp_p <- ggplot(RNA_sub3_tme_df, aes(x=eval(parse(text = i)), y=eval(parse(text = j))))+
      labs(x=NULL, y=j)+
      geom_boxplot(aes(fill=eval(parse(text = i))), show.legend = F, size=0.2, outlier.size = 0.3)+
      scale_fill_manual(values = tmp_col)+
      stat_compare_means(comparisons = comp_lst, method = "wilcox", paired = F)
    pdf(paste0(figure_dir, "S4E_I/",i,"_",j,".pdf"),tmp_w[j],tmp_h)
    print(tmp_p)
    dev.off()
    rm(tmp_p, comp_lst, tmp_col, tmp_w, tmp_h)
  };rm(j)
};rm(i)
## states
hot_cold_col <- c(hot=as.character(high_low_col["high"]), cold=as.character(high_low_col["low"]))
RNA_sub3_state <- list()
for (i in c("Tissues","sub3")) {
  if(i == "Tissues"){
    tmp_lv <- c("PT","PVTT")
  }else{
    tmp_lv <- c("Mb","Ie","Id")
  }
  tme_states_tab <- xtabs(eval(parse(text = paste0("~ states + ",i))), data = RNA_sub3_tme$tme)
  tme_states_chisq <- chisq.test(tme_states_tab)
  tme_states_gg <- as.data.frame(tme_states_tab)
  tme_states_gg[,i] <- factor(tme_states_gg[,i],levels=tmp_lv)
  tme_states_gg$states <- factor(tme_states_gg$states,levels=c("hot","cold"))
  tme_states_gg$Number <- tme_states_gg$Freq
  for (j in tmp_lv) {
    tme_states_gg[tme_states_gg[,i] == j,'Freq'] <- 
      tme_states_gg[tme_states_gg[,i] == j,'Number'] / 
      sum(tme_states_gg[tme_states_gg[,i] == j,'Number']) * 100
  };rm(j)
  tmp_tb <- table(RNA_sub3_tme$tme[,i])
  RNA_sub3_state[[i]] <- list(chisq=tme_states_chisq, 
                              gg=tme_states_gg, 
                              col=hot_cold_col,
                              sp_num=tmp_tb)
  rm(tmp_lv, tme_states_chisq, tme_states_gg, tmp_tb)
};rm(i)
for (i in "sub3") {
  tmp_w <- ifelse(i == "Tissues", 2.5, 2.5)
  tmp_p <- ggplot(RNA_sub3_state[[i]]$gg,aes(x=eval(parse(text = i)),
                                             weight=Freq,fill=states))+
    labs(y="Percent",x=NULL,fill="State")+
    geom_bar(position = "stack")+
    scale_fill_manual(values=RNA_sub3_state[[i]]$col)+
    geom_text(data = RNA_sub3_state[[i]]$gg[1,],
              aes(x=2,y=100*1.15,
                  label=paste0('p=',
                               signif(RNA_sub3_state[[i]]$chisq$p.value,digits = 3))),
              size = 3.5)+
    geom_text(data = RNA_sub3_state[[i]]$gg[1,],
              aes(x=2,y=100*1.05,label=paste("n=",
                                             RNA_sub3_state[[i]]$sp_num,
                                             collapse = "   ")),
              size = 3.5)
  pdf(paste0(figure_dir, "S4E_I/",i,"_states.pdf"),tmp_w,1.9)
  print(tmp_p)
  dev.off()
  rm(tmp_p, tmp_w)
};rm(i)
#save(RNA_sub3_tme_df, tissues_col, sub3_col, hot_cold_col, RNA_sub3_state, file = "./data/processed/FigureS4/S4E_I.Rdata")
rm(list = ls());gc()

# hot and cold tumor heatmap
figure_dir <- "./results/figures/FigureS4/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/06_immune_states/immune_hot_cold.Rdata")
rm(immune_keep_trans)
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Tissues","sub3_mt")]
colnames(RNA_sub3) <- c("Samples","Tissues","sub3")
rm(omics_sub3, Expr_gsea, Expr_limma, omics_subs, omics_gsva, paired_smps)
RNA_sub3_state_hp_anno <- merge(RNA_sub3[,c("Samples","Tissues","sub3")], 
                                immune_state[,c("Samples","states","TILs")], 
                                by="Samples")
rm(RNA_sub3, immune_state)
RNA_sub3_state_hp_anno <- RNA_sub3_state_hp_anno[order(RNA_sub3_state_hp_anno$states, RNA_sub3_state_hp_anno$TILs),]
rownames(RNA_sub3_state_hp_anno) <- RNA_sub3_state_hp_anno$Samples
cell_score_for_kmeans <- as.data.frame(t(cell_score_for_kmeans))
cell_score_for_kmeans <- cell_score_for_kmeans[,RNA_sub3_state_hp_anno$Samples]
cell_score_for_kmeans <- cell_score_for_kmeans[c(15,2,1,12,3,4,6,13,14,11,10,5,7,9,8),]
pdf(paste0(figure_dir, "S4D.pdf"),8,4)
pheatmap(cell_score_for_kmeans, 
         show_colnames = F, cluster_cols = F, cluster_rows = F, scale = "row",
         annotation_col = RNA_sub3_state_hp_anno[,c("Tissues","sub3","states")], 
         col = colorRampPalette(rev(brewer.pal(9,"RdBu")))(255),
         annotation_colors = list(Tissues=tissues_col[2:3],
                                  sub3=sub3_col,
                                  states=c(hot=as.character(ext3_col[1]),cold=as.character(sub_trans_col[1]))),
         fontsize=12,fontsize_row=11,cellwidth=1,cellheight=11)
dev.off()
#save(cell_score_for_kmeans, RNA_sub3_state_hp_anno, file = "./data/processed/FigureS4/S4D.Rdata")
rm(list = ls());gc()





