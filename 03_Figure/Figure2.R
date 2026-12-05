# 肿瘤分型
# Figure2; 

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
library(cowplot)


## 绘图设置
figure_dir <- "./results/figures/Figure2/"
theme_set(theme_classic()+
            theme(text = element_text(size = 12),
                  axis.text.x = element_text(size = 12),
                  axis.text.y = element_text(size = 12),
                  title = element_text(size = 12),
                  axis.title = element_text(size = 12),
                  axis.ticks = element_line(linewidth = 0.5),
                  legend.text = element_text(size = 11),
                  legend.title = element_text(size = 12),
                  panel.grid = element_blank(),
                  plot.background = element_blank(),
                  plot.title = element_text(size = 12)))

# Figure 2A
# 亚型PCA
figure_dir <- "./results/figures/Figure2/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/09_RNA_subtypes/RNA_sub3_PCA.Rdata")
pdf(paste0(figure_dir,"2A.pdf"),3.3,2)
ggplot(RNA_sub3_pca_ls$df, aes(x=PC1,y=PC2)) + 
  xlab(paste("PC1","(", RNA_sub3_pca_ls$x,"%)",sep=" ")) +
  ylab(paste("PC2","(", RNA_sub3_pca_ls$y,"%)",sep=" ")) +
  labs(fill="Subgroups",col="Subgroups") +
  stat_density_2d(geom = "polygon", aes(alpha = ..level.., fill = sub3))+
  geom_point(aes(col=sub3),size=0.7,show.legend=F)+
  scale_color_manual(values = sub3_col) +
  scale_fill_manual(values = sub3_col) 
dev.off()
#save(RNA_sub3_pca_ls, sub3_col, file = "./data/processed/Figure2/2A.Rdata")
rm(list = ls());gc()

#############
# Figure 2C/2D/2E
# 亚型微环境状态
figure_dir <- "./results/figures/Figure2/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/09_RNA_subtypes/RNA_sub3_tme.Rdata")
RNA_sub3_tme_df <- RNA_sub3_tme$tme
for (i in c("Tissues","sub3")) {
  for (j in c("StromalScore","ImmuneScore","TILs","tls","cyt","ifng","inflamed")) {
    if(i == "Tissues"){
      comp_lst <- list(c("PVTT","PT"))
      tmp_col <- tissues_col[c("PT","PVTT")]
      tmp_w <- 0.8; tmp_h <- 1.7
    }else if(i == "sub3"){
      comp_lst <- list(c("Mb","Ie"),c("Ie","Id"),c("Id","Mb"))
      tmp_col <- sub3_col
      tmp_w <- 1.0; tmp_h <- 1.7
    }
    tmp_p <- ggplot(RNA_sub3_tme_df, aes(x=eval(parse(text = i)), y=eval(parse(text = j))))+
      labs(x=NULL, y=j)+
      geom_boxplot(aes(fill=eval(parse(text = i))), show.legend = F, size=0.2, outlier.size = 0.3)+
      scale_fill_manual(values = tmp_col)+
      stat_compare_means(comparisons = comp_lst, method = "wilcox", paired = F)+
      theme(axis.text.y = element_blank())
    pdf(paste0(figure_dir, "2C_2D_2E/",i,"_",j,".pdf"),tmp_w,tmp_h)
    print(tmp_p)
    dev.off()
    rm(tmp_p, comp_lst, tmp_col, tmp_w, tmp_h)
  };rm(j)
};rm(i)
RNA_sub3_tils <- RNA_sub3_tme_df[,c("Tissues","sub3","TILs","tls","cyt","inflamed","ifng")]
RNA_sub3_tils_diff <- list()
for (i in c("Tissues","sub3")){
  tmp_df <- data.frame()
  for (j in c("TILs","tls","cyt","inflamed","ifng")) {
    tmp_diff <- kruskal.test(eval(parse(text = paste0(j, " ~ ", i))), data=RNA_sub3_tils)
    tmp_med <- aggregate(eval(parse(text = paste0(j, " ~ ", i))), data=RNA_sub3_tils, median)
    rownames(tmp_med) <- tmp_med[,1]
    tmp_df <- rbind(tmp_df, data.frame(term=j,pval=tmp_diff$p.value, t(tmp_med[2])))
    rm(tmp_diff, tmp_med)
  };rm(j)
  RNA_sub3_tils_diff[[i]] <- tmp_df
  rm(tmp_df)
};rm(i)
RNA_sub3_tils_diff_gg <- RNA_sub3_tils_diff
for (i in c("Tissues","sub3")) {
  tmp_df <- RNA_sub3_tils_diff_gg[[i]]
  tmp_df[,3:ncol(tmp_df)] <- as.data.frame(t(scale(t(tmp_df[,3:ncol(tmp_df)]))))
  tmp_df$sign <- gsub("TRUE","*",gsub("FALSE","ns",as.character(tmp_df$pval < 0.05)))
  tmp_df$term <- paste0(tmp_df$term, "(", tmp_df$sign, ")")
  tmp_df$term <- factor(tmp_df$term, levels = rev(tmp_df$term))
  tmp_df <- gather(tmp_df, key="group", value="score", -c(term,pval,sign))
  if(i == "Tissues"){
    tmp_df$group <- factor(tmp_df$group, levels = c("PT","PVTT"))
  }else{
    tmp_df$group <- factor(tmp_df$group, levels = c("Mb","Ie","Id"))
  }
  RNA_sub3_tils_diff_gg[[i]] <- tmp_df
  rm(tmp_df)
};rm(i)
pdf(paste0(figure_dir, "2C_2D_2E/2E.pdf"),2.9,1.9)
ggplot(RNA_sub3_tils_diff_gg$sub3, aes(x=group, y=term))+
  labs(x=NULL, y=NULL)+
  geom_point(aes(col=score), shape=15, size=8)+
  scale_colour_gradient2(low = brewer.pal(9,"RdBu")[9],mid = "gray",high = brewer.pal(9,"RdBu")[1],midpoint = 0)
dev.off()
pdf(paste0(figure_dir, "2C_2D_2E/tissues_all_TILs.pdf"),2.45,1.9)
ggplot(RNA_sub3_tils_diff_gg$Tissues, aes(x=group, y=term))+
  labs(x=NULL, y=NULL)+
  geom_point(aes(col=score), shape=15, size=7)+
  scale_colour_gradient2(low = brewer.pal(9,"RdBu")[9],mid = "gray",high = brewer.pal(9,"RdBu")[1],midpoint = 0)+
  theme(axis.text.x = element_text(angle = 90))
dev.off()
# estimate
ggsh <- ggscatterhist(RNA_sub3_tme_df, x = "StromalScore", y = "ImmuneScore", 
                      shape = "Tissues", color = "sub3", fill = "sub3", 
                      alpha = 0.8, size = 1,
                      margin.plot =  "density",
                      margin.params = list(fill = "sub3", color = "sub3", size = 0.2),
                      legend = c(0.9,0.15))
ggsh$sp <- ggsh$sp+
  scale_color_manual(values = sub3_col)
ggsh$xplot <- ggsh$xplot+
  scale_color_manual(values = sub3_col)+
  scale_fill_manual(values = sub3_col)
ggsh$yplot <- ggsh$yplot+
  scale_color_manual(values = sub3_col)+
  scale_fill_manual(values = sub3_col)

pdf(paste0(figure_dir, "2C_2D_2E/2C.pdf"),2.6,2.3, onefile = FALSE)
ggsh
dev.off()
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
      sum(tme_states_gg[tme_states_gg[,i] == j,'Number'], na.rm = TRUE) * 100
  };rm(j)
  tmp_tb <- table(RNA_sub3_tme$tme[,i])
  RNA_sub3_state[[i]] <- list(chisq=tme_states_chisq, 
                              gg=tme_states_gg, 
                              col=hot_cold_col,
                              sp_num=tmp_tb)
  rm(tmp_lv, tme_states_chisq, tme_states_gg, tmp_tb)
};rm(i)
for (i in names(RNA_sub3_state)) {
  tmp_w <- ifelse(i == "Tissues", 2.15, 2.5)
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
  pdf(paste0(figure_dir, "2C_2D_2E/",i,"_states.pdf"),tmp_w,1.9) # sub3_states.pdf为2D
  print(tmp_p)
  dev.off()
  rm(tmp_p, tmp_w)
};rm(i)
#save(RNA_sub3_tme_df, tissues_col, sub3_col, RNA_sub3_state, RNA_sub3_tils_diff_gg, file = "./data/processed/Figure2/2C_2D_2E.Rdata")
rm(list = ls());gc()

################
# Figure 2B
# 临床特征及与已发表的亚型比较
figure_dir <- "./results/figures/Figure2/"
load("./data/processed/my_colors.Rdata")
load("./data/clinical/clinical_info.Rdata")
clinical_info <- clinical
rm(clinical)
colnames(clinical_info)[1] <- "Cases"
n=2;table(clinical_info[,n]);colnames(clinical_info)[n];rm(n) # HCV,BCLC.stage,TNM.Stage,Tumor.number,Portal.vein.tumor.thrombus,Bile.duct.thrombus,Hepatic.venous.thrombus,Vena.cava.thrombus,TACE,分组有一组少于5个样
colnames(clinical_info)
#clinical_info <- clinical_info[,c(1,24,23,2:4,6,10,15:21)] 
clinical_info <- clinical_info[,c(1,24,22,3:6,10,16:20,11)] 
colnames(clinical_info)[c(2,3,7:14)] <- c("futime","fustat","Cirrhosis","Volume","MVI","AFP","ALT","gGT","TB","encapsulation")
clinical_info$Gender <- factor(clinical_info$Gender, levels = c("female","male"))
clinical_info$HBsAg <- factor(clinical_info$HBsAg, levels = c("-","+"))
clinical_info$Cirrhosis <- factor(clinical_info$Cirrhosis, levels = c("No","Yes"))
clinical_info$MVI <- factor(clinical_info$MVI, levels = c("M0","M1","M2"))
clinical_info$AFP <- factor(gsub("FALSE","low",gsub("TRUE","high",as.character(as.numeric(gsub(">","",clinical_info$AFP)) > 800))), levels = c("low","high"))
clinical_info$encapsulation <- factor(gsub("1","Yes",gsub("0","No",gsub("2","1",clinical_info$encapsulation))), levels = c("No","Yes"))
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
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3)[4] <- "sub3"
rm(omics_sub3, Expr_gsea, Expr_limma, omics_gsva, omics_subs, paired_smps)
# fpkm_mt
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(rsem_id_change, sample_tb, txi_rsem, dds_fpkm, fpkm_bt, pca_res_bt, pca_res_mt, pca_res_raw, dds)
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
sub3_gsva <- subset(RNA_sub3_tme$gsva$kruskal, adj.P.Val < 0.0001)
sub3_xcell <- subset(RNA_sub3_tme$xcell$kruskal, adj.P.Val < 0.0001)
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
load("./data/processed/09_RNA_subtypes/Correlation_Network.Rdata")
anno_sub3_diff_T <- subset(AHCC_Correlation_Network$cornet, data == "PT")
anno_sub3_diff_T <- subset(anno_sub3_diff_T, x == "sub3" | y == "sub3")
anno_sub3_diff_T <- subset(anno_sub3_diff_T, y == "sub3")[,c("x","y","pval","padj")]
source("./05_shared_library/iCorrelationNekwork.R")
anno_sub3_diff_T_Cirrhosis <- iCorrelation(subset(anno_sub3, Tissues == "PT"), c1=c(6), c2=c(10))
anno_sub3_diff_T_Cirrhosis <- anno_sub3_diff_T_Cirrhosis[,c("y","x","pval","padj")]
colnames(anno_sub3_diff_T_Cirrhosis) <- c("x","y","pval","padj")
anno_sub3_diff_T <- rbind(anno_sub3_diff_T, anno_sub3_diff_T_Cirrhosis)
rownames(anno_sub3_diff_T) <- anno_sub3_diff_T$x
anno_sub3_diff_T <- anno_sub3_diff_T[colnames(anno_sub3)[7:ncol(anno_sub3)],]
colnames(anno_sub3)[7:ncol(anno_sub3)] <- paste0(colnames(anno_sub3)[7:ncol(anno_sub3)], ";p(PT)=", as.character(signif(anno_sub3_diff_T$pval, digits = 2)))
rownames(anno_sub3) <- anno_sub3$Samples
# Tumor的AFP/Volume/Age有差异:Age是Ie最高，Id最低; Volume和AFP都是Id最高
colnames(anno_sub3)
table(anno_sub3$sub3, anno_sub3$`Cirrhosis;p(PT)=0.011`)
table(anno_sub3$sub3, anno_sub3$`MVI;p(PT)=0.01`)
table(anno_sub3$sub3, anno_sub3$`AFP;p(PT)=6.8e-05`)
aggregate(`Volume;p(PT)=0.07` ~ `sub3`, data=anno_sub3, mean)
# AFP(以800为界)有NA，会影响其余两个的计算，检验一下
table(anno_sub3$sub3, anno_sub3$`AFP;p(PT)=6.8e-05`) %>% fisher.test()
xtabs(formula = ~ sub3 + `AFP;p(PT)=6.8e-05`, 
      data = anno_sub3, 
      subset = (!is.na(`AFP;p(PT)=6.8e-05`) & (Tissues == "PT"))) %>% 
  fisher.test()
rm(iCircosNet, iCorrelation, anno_sub3_diff_T, clinical_data)
# 注释颜色
anno_sub3_color <- list(Tissues=c(NAT=tissues_col[['NAT']],
                                  PT=tissues_col[['PT']],
                                  PVTT=tissues_col[['PVTT']]),
                        sub3=c(Mb=sub3_col[['Mb']],
                               Ie=sub3_col[['Ie']],
                               Id=sub3_col[['Id']]),
                        `Gender;p(PT)=0.22`=c(male=cnv_col[['Del']], female=cnv_col[['Amp']]),
                        `Age;p(PT)=0.11`=colorRampPalette((brewer.pal(9,"Greys")[1:9]))(255),
                        `Cirrhosis;p(PT)=0.011`=c(Yes=pubSub_col[['Yes']], No=pubSub_col[['No']]),
                        `Volume;p(PT)=0.07`=colorRampPalette((brewer.pal(9,"Greys")[1:9]))(255),
                        `AFP;p(PT)=6.8e-05`= c(high=brewer.pal(9,"Greys")[9], low=brewer.pal(9,"Greys")[2]),
                        `TB;p(PT)=0.69`=colorRampPalette((brewer.pal(9,"Greys")[1:9]))(255),
                        `gGT;p(PT)=0.89`=colorRampPalette((brewer.pal(9,"Greys")[1:9]))(255),
                        `ALT;p(PT)=0.69`=colorRampPalette((brewer.pal(9,"Greys")[1:9]))(255),
                        term=c(gene=ext3_col[1], gsva=ext3_col[2], xcell=ext3_col[3]))
# 排序
anno_sub3 <- anno_sub3[order(anno_sub3$sub3, anno_sub3$Tissues),]
RNA_hp_mtx_order <- list(anno = anno_sub3, anno_color = anno_sub3_color)
rm(anno_sub3, RNA_sub3, anno_sub3_color)
#save(RNA_hp_mtx_order, file = "./data/processed/Figure2/2B_1.Rdata")
rm(list = ls());gc()

# 功能基因集
figure_dir <- "./results/figures/Figure2/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/09_RNA_subtypes/RNA_sub3_tme.Rdata")
load("./data/processed/Figure2/2B_1.Rdata")
RNA_sub3_gt <- RNA_sub3_tme$functional_gene
RNA_sub3_gt$Samples <- factor(RNA_sub3_gt$Samples, levels = RNA_hp_mtx_order$anno$Samples)
table(RNA_sub3_gt$term)
range(RNA_sub3_gt$Expr)
pdf(paste0(figure_dir,"2B/RNA_sub3_functional_gene.pdf"), 5.85, 1.5)
ggplot(RNA_sub3_gt, aes(x=as.numeric(Samples), y=Expr, group=term))+
  labs(x=NULL, y="Scores")+
  geom_smooth(formula = y ~ x, method = "loess", se = FALSE, aes(col=term), size=0.5)+
  scale_color_manual(values = c(`liver function`=as.character(sub3_col[1]),
                                `microenvironment`=as.character(sub3_col[2]),
                                `cell cycle`=as.character(sub3_col[3])))
dev.off()
#save(RNA_sub3_gt, sub3_col, file="./data/processed/Figure2/2B_2.Rdata")
rm(list = ls());gc()

# 已发表的亚型比较
figure_dir <- "./results/figures/Figure2/"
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
NCIP_hp_anno_col$Tissues <- factor(gsub("Tumor","PT",NCIP_hp_anno_col$Tissues), levels = c("PT","PVTT"))
load("./data/processed/Figure2/2B_1.Rdata")
load("./data/processed/Figure2/2B_2.Rdata")
load("./data/processed/Figure2/2B_3.Rdata")
NCIP_hp_anno_col <- NCIP_hp_anno_col[RNA_hp_mtx_order$anno$Samples,]
rm(RNA_hp_mtx_order)
NCIP_mtx <- NCIP_mtx[,rownames(NCIP_hp_anno_col)]
NCIP_hp_anno_row <- RNA_published_sub$published_sub$anno_row
# RNA_sub3_pubSubtype <- list(mtx=NCIP_mtx, anno_col=NCIP_hp_anno_col, anno_row=NCIP_hp_anno_row, anno_color=pubSub_ann_col)
rm(NCIP_mtx, NCIP_hp_anno_col, NCIP_hp_anno_row, pubSub_ann_col)
pdf(paste0(figure_dir,"2B/RNA_sub3_pubSubtype.pdf"), 10, 15)
pheatmap(2^(RNA_sub3_pubSubtype$mtx), scale = "row",
         cluster_col = F, cluster_rows = F,
         show_colnames = F, show_rownames = F,
         col = colorRampPalette(rev(brewer.pal(9,"RdBu")))(255),
         annotation_row = RNA_sub3_pubSubtype$anno_row, 
         annotation_col = RNA_sub3_pubSubtype$anno_col[,c(1:7)],
         annotation_colors = RNA_sub3_pubSubtype$anno_color,
         legend_breaks = c(-2,2), legend_labels = c('low','high'),
         fontsize=12,fontsize_row=11,cellwidth=1,cellheight=0.5,width=7,height=10)
dev.off()
# gather
NCIP_gt <- RNA_published_sub$NCIP_gt
NCIP_gt$Samples <- factor(NCIP_gt$Samples, levels = colnames(RNA_sub3_pubSubtype$mtx))
pdf(paste0(figure_dir,"2B/RNA_sub3_NCIP_HR.pdf"), 4.9, 1.5)
ggplot(NCIP_gt, aes(x=as.numeric(Samples), y=Expr, group=risk))+
  labs(x=NULL, y="Scores")+
  geom_smooth(formula = y ~ x, method = "loess", se = FALSE, aes(col=risk), size=0.5)+
  scale_color_manual(values = c(Yes="#FF6633",No="#33CCFF"))
dev.off()
#save(RNA_sub3_pubSubtype, NCIP_gt, file = "./data/processed/Figure2/2B_3.Rdata")
rm(list = ls());gc()

#############
# Figure 2F
# 相关性网络
figure_dir <- "./results/figures/Figure2/"
load("./data/processed/my_colors.Rdata")
source("./05_shared_library/iCorrelationNekwork.R")
load("./data/processed/09_RNA_subtypes/Correlation_Network.Rdata")
# 使用以下特征作图
ilabels <- c("immune_TH","RNA_TH","DNA_TH",
             "states","sub3","StromalScore","TMB","TP53","CTNNB1","RB1","ARID1A","MCM3",
             "Age","HBsAg","Volume","cirrhosis","AFP","Radiotherapy",
             "MCM3","ARID1A","RB1","CTNNB1","TP53","TMB","StromalScore","sub3","states")
cornet_used <- subset(AHCC_Correlation_Network$cornet, (x %in% ilabels) & (y %in% ilabels))
cornet_used$x <- factor(cornet_used$x, levels = unique(ilabels))
cornet_used$y <- factor(cornet_used$y, levels = unique(ilabels))
subset(cornet_used, pval < 0.05) %>% dim()
survival_used <- subset(AHCC_Correlation_Network$survival, term %in% ilabels)
survival_used$term <- factor(survival_used$term, levels = unique(ilabels))
survival_used[survival_used$term %in% c("immune_TH","RNA_TH","DNA_TH"),"data"] <- "TH"
ilinks <- data.frame()
for (i in 1:nrow(cornet_used)) {
  if(cornet_used[i,"pval"] < 0.05){
    tmp_x <- as.numeric(cornet_used[i,"x"])
    tmp_y <- as.numeric(cornet_used[i,"y"])
    if((cornet_used[i,"data"] == "PVTT") & 
       (cornet_used[i,"x"] %in% c("states","sub3","StromalScore","TMB","TP53","CTNNB1","RB1","ARID1A","MCM3","APBB3"))){
      tmp_x <- (length(ilabels) + length(grep("_TH",ilabels)) + 1) - as.numeric(cornet_used[i,"x"])
    }
    if((cornet_used[i,"data"] == "PVTT") & 
       (cornet_used[i,"y"] %in% c("states","sub3","StromalScore","TMB","TP53","CTNNB1","RB1","ARID1A","MCM3","APBB3"))){
      tmp_y <- (length(ilabels) + length(grep("_TH",ilabels)) + 1) - as.numeric(cornet_used[i,"y"])
    }
    if((cornet_used[i,"data"] == "TvsP") & 
       (cornet_used[i,"y"] %in% c("states","sub3","StromalScore","TMB","TP53","CTNNB1","RB1","ARID1A","MCM3","APBB3"))){
      tmp_y <- (length(ilabels) + length(grep("_TH",ilabels)) + 1) - as.numeric(cornet_used[i,"y"])
    }
    ilinks <- rbind(ilinks, data.frame(p1=tmp_x, p2=tmp_y, ilwd=-log10(cornet_used[i,"pval"]), icol="gray60"))
    rm(tmp_x, tmp_y)
  }
};rm(i)
ipoints <- data.frame()
for (i in c("TH","PT","Cases","PVTT")) {
  tmp_dt <- subset(survival_used, data == i)
  if(i == "PVTT"){
    tmp_dt <- tmp_dt[order(tmp_dt$term, decreasing = T),]
  }else{
    tmp_dt <- tmp_dt[order(tmp_dt$term, decreasing = F),]
  }
  for (j in 1:nrow(tmp_dt)) {
    if(tmp_dt[j,"HR"] > 1){tmp_pch=16} else{tmp_pch=17}
    tmp_cex <- abs(log2(tmp_dt[j,"HR"])) * 2 + 0.5
    tmp_sig <- tmp_dt[j,"p.val"] < 0.05
    ipoints <- rbind(ipoints, data.frame(n=(nrow(ipoints)+1), ipch=tmp_pch, icex=tmp_cex, isig=tmp_sig, icol=i))
    rm(tmp_pch,tmp_cex,tmp_sig)
  };rm(j)
  rm(tmp_dt)
};rm(i)
ipoints$icol <- gsub("PVTT",tissues_col["PVTT"],ipoints$icol)
ipoints$icol <- gsub("PT",tissues_col["PT"],ipoints$icol)
ipoints$icol <- gsub("TH",ext3_col[3],ipoints$icol)
ipoints$icol <- gsub("Cases","orange",ipoints$icol)
ipoints$icex <- ipoints$icex / 2
ilinks$ilwd <- ilinks$ilwd / 2
# 生存不显著，不用生存数据
ipoints$ipch <- 16
ipoints$icex <- 1.5
ipoints$isig <- FALSE
##

# 在调用iCircosNet之前，先修改函数
iCircosNet <- function(ilabels, ilinks, ipoints){
  circos.clear()
  circos.par("canvas.xlim" = c(-1.5, 1.5),  # 增加画布大小
             "canvas.ylim" = c(-1.5, 1.5),
             "track.margin" = c(0.05, 0.05))  # 增加边距
  
  circos.initialize("cor_net", xlim = c(0,length(ilabels)))
  circos.track(ylim = c(0, 1), panel.fun = function(x, y) {
    # 将文字位置从y=2改为y=3，让文字更靠外
    circos.text(x=c(1:length(ilabels)), y=3, labels=ilabels, facing = "downward", cex = 1.0)
  }, bg.border = NA, track.height = 0.1)
  
  for (i in 1:nrow(ilinks)) {
    tmp_x <- as.numeric(ilinks[i,"p1"])
    tmp_y <- as.numeric(ilinks[i,"p2"])
    tmp_lwd <- ilinks[i,"ilwd"]
    if(abs(tmp_y - tmp_x) == 1 | abs(tmp_y - tmp_x) == (length(ilabels) - 1)){
      circos.link(sector.index1="cor_net", point1=tmp_x, 
                  sector.index2="cor_net", point2=tmp_y, 
                  lwd=tmp_lwd, col="gray60", h.ratio=0.95)
    }else if(abs(tmp_y - tmp_x) == 2 | abs(tmp_y - tmp_x) == (length(ilabels) - 2)){
      circos.link(sector.index1="cor_net", point1=tmp_x, 
                  sector.index2="cor_net", point2=tmp_y, 
                  lwd=tmp_lwd, col="gray60", h.ratio=0.8) 
    }else{
      circos.link(sector.index1="cor_net", point1=tmp_x, 
                  sector.index2="cor_net", point2=tmp_y, 
                  lwd=tmp_lwd, col="gray60", h.ratio=0.75) 
    }
  }
  rm(i)
  
  for (i in 1:nrow(ipoints)) {
    tmp_n <- ipoints[i,"n"]
    tmp_pch <- ipoints[i,"ipch"]
    tmp_cex <- ipoints[i,"icex"]
    tmp_sig <- ipoints[i,"isig"]
    tmp_col <- ipoints[i,"icol"]
    circos.points(x=tmp_n, y=0, pch=tmp_pch, cex=tmp_cex, col=tmp_col)
    if(tmp_sig) {
      circos.points(x=tmp_n, y=0, pch=(tmp_pch - 15), cex=tmp_cex, col="black")
    }
    rm(tmp_n,tmp_pch,tmp_cex,tmp_sig,tmp_col)
  }
  rm(i)
}


pdf(paste0(figure_dir,"2F.pdf"), 6, 9)
iCircosNet(ilabels, ilinks, ipoints)
if(T){
  circos.points(x=4, y=4, pch=16, cex=(log2(1)*2+0.5)/2, col="gray30")
  circos.text(x=3.5, y=4.8, labels="1", facing = "downward", cex = 0.8)
  circos.points(x=4.01, y=5.5, pch=16, cex=(log2(2)*2+0.5)/2, col="gray30")
  circos.text(x=3.5, y=6.8, labels="2", facing = "downward", cex = 0.8)
  circos.points(x=4.05, y=8, pch=16, cex=(log2(3)*2+0.5)/2, col="gray30")
  circos.text(x=3.5, y=9.5, labels="3", facing = "downward", cex = 0.8)
  circos.points(x=6, y=7, pch=1, cex=3, col="black")
  circos.text(x=5.3, y=5, labels="p<0.05", facing = "downward", cex = 0.8)
  circos.points(x=6, y=9.5, pch=17, cex=2, col="black")
  circos.text(x=5.3, y=8, labels="HR < 1", facing = "downward", cex = 0.8)
  circos.points(x=5.8, y=11, pch=16, cex=2, col="black")
  circos.text(x=5.3, y=10.5, labels="HR > 1", facing = "downward", cex = 0.8)
  circos.points(x=3.5, y=13, pch=16, cex=2, col="orange")
  circos.text(x=3, y=13, labels="Clinical", facing = "downward", cex = 0.8)
  circos.points(x=4.5, y=13, pch=16, cex=2, col=tissues_col["Tumor"])
  circos.text(x=4, y=13, labels="PT", facing = "downward", cex = 0.8)
  circos.points(x=5.5, y=13, pch=16, cex=2, col=tissues_col["PVTT"])
  circos.text(x=5, y=13, labels="PVTT", facing = "downward", cex = 0.8)
  circos.points(x=6.5, y=13, pch=16, cex=2, col=ext3_col[3])
  circos.text(x=6, y=13, labels="Heterogeneity", facing = "downward", cex = 0.8)
  # 找两个没有连线的点
  circos.link(sector.index1="cor_net", point1=16,  sector.index2="cor_net", point2=17, lwd=(-log10(0.05))/2, col="gray60", h.ratio=0.95)
  circos.link(sector.index1="cor_net", point1=16,  sector.index2="cor_net", point2=17, lwd=3/2, col="gray60", h.ratio=0.95)
  circos.link(sector.index1="cor_net", point1=16,  sector.index2="cor_net", point2=17, lwd=5/2, col="gray60", h.ratio=0.95)
  circos.link(sector.index1="cor_net", point1=16,  sector.index2="cor_net", point2=17, lwd=7/2, col="gray60", h.ratio=0.95)
}
dev.off()
#save(ilabels, ilinks, ipoints, tissues_col, ext3_col, file = "./data/processed/Figure2/06_correlation_network.Rdata")
rm(list = ls());gc()

##############
# Figure 2G/2H
# LIHC验证及生存分析
figure_dir <- "./results/figures/Figure2/"
# 创建必要的文件夹
if(!dir.exists(paste0(figure_dir, "2G_2H/"))) {
  dir.create(paste0(figure_dir, "2G_2H/"), recursive = TRUE)
  cat("创建文件夹:", paste0(figure_dir, "2G_2H/"), "\n")
}

# 检查文件夹是否创建成功
if(dir.exists(paste0(figure_dir, "2G_2H/"))) {
  cat("文件夹已存在，可以继续执行...\n")
} else {
  stop("无法创建文件夹，请检查权限")
}
load("./data/processed/my_colors.Rdata")
load("./data/processed/09_RNA_subtypes/LIHC/LIHC_subtype_gsva_pca.Rdata")
rm(LIHC_gsva, LIHC_subtype)
# LIHC pca
pdf(paste0(figure_dir,"2G_2H/LIHC_sub3_PCA.pdf"),3,1.7)
ggplot(LIHC_sub3_pca_ls$df, aes(x=PC1,y=PC2)) + 
  xlab(paste("PC1","(", LIHC_sub3_pca_ls$x,"%)",sep=" ")) +
  ylab(paste("PC2","(", LIHC_sub3_pca_ls$y,"%)",sep=" ")) +
  labs(fill="Subgroups",col="Subgroups") +
  stat_density_2d(geom = "polygon", aes(alpha = ..level.., fill = sub3))+
  geom_point(aes(col=sub3),size=0.3,show.legend=F)+
  scale_color_manual(values = sub3_col) +
  scale_fill_manual(values = sub3_col) 
dev.off()
# kmean亚型
load("./data/processed/09_RNA_subtypes/AHCC_LIHC_sub3_kmeans.Rdata")
AHCC_LIHC_co_sub3 <- AHCC_LIHC_sub3_kmeans$kmeans
rm(AHCC_LIHC_sub3_kmeans)
for (i in names(AHCC_LIHC_co_sub3)) {
  tmp_df <- AHCC_LIHC_co_sub3[[i]][["res"]]
  tmp_tab <- xtabs(~ PVTT_sub + sub3, data = tmp_df)
  tmp_chisq <- chisq.test(tmp_tab)
  tmp_gg <- as.data.frame(tmp_tab)
  tmp_gg$PVTT_sub <- as.character(tmp_gg$PVTT_sub)
  tmp_gg$sub3 <- as.character(tmp_gg$sub3)
  tmp_gg$Number <- tmp_gg$Freq
  for (j in c("Mb","Ie","Id")) {
    tmp_gg[tmp_gg$sub3 == j,'Freq'] <- tmp_gg[tmp_gg$sub3 == j,'Number'] / sum(tmp_gg[tmp_gg$sub3 == j,'Number']) * 100
  };rm(j)
  tmp_plot <- ggplot(tmp_gg,aes(x=sub3,weight=Freq,fill=PVTT_sub))+
    labs(y="Percent",x=NULL,fill="Genesets")+
    geom_bar(position = "stack")+
    scale_fill_manual(values=sub3_col)+
    geom_text(data = tmp_gg[1,],
              aes(x=2,y=100*1.15,label=paste0('p=',signif(tmp_chisq$p.value,digits = 3))),
              size = 3.5)+
    geom_text(data = tmp_gg[1,],
              aes(x=2,y=100*1.05,label=paste("n=",table(tmp_df$sub3),collapse = "   ")),
              size = 3.5)
  pdf(paste0(figure_dir,"2G_2H/kmeans_subtypes_",i,".pdf"), 2.6, 1.9)
  print(tmp_plot)
  dev.off()
  rm(tmp_df,tmp_tab,tmp_chisq,tmp_gg,tmp_plot)
};rm(i)
# 两种亚型结果的生存比较
source("./05_shared_library/survival_KM_coxph.R")
load("./data/processed/09_RNA_subtypes/LIHC_clinical_surv.Rdata")
pdf(paste0(figure_dir,"2G_2H/LIHC_nmf_subtypes_survival.pdf"), 4.3, 4.5)
iUniSurvival(idf=LIHC_clinical_surv,igroup = "sub3",ititle="LIHC-NMF",n=0.5,iscox=F)$plot+
  scale_color_manual(values=as.character(sub3_col))+
  theme(legend.position = "top")+
  theme(axis.line = element_line(size = 1))
dev.off()
pdf(paste0(figure_dir,"2G_2H/LIHC_kmeans_subtypes_survival.pdf"), 4.3, 4.5)
iUniSurvival(idf=LIHC_clinical_surv,igroup = "PVTT_sub",ititle="LIHC-PVTT-genesets",n=0.5,iscox=F)$plot+
  scale_color_manual(values=as.character(sub3_col))+
  theme(legend.position = "top")+
  theme(axis.line = element_line(size = 1))
dev.off()
#save(LIHC_sub3_pca_ls, AHCC_LIHC_co_sub3, LIHC_clinical_surv, sub3_col, file = "./data/processed/Figure2/2G_2H.Rdata")
rm(list = ls());gc()








