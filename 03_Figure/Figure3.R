# 肿瘤免疫状态
# Figure3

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
library(circlize)

## 绘图设置
figure_dir <- "./results/figures/Figure3/"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
if(!dir.exists(figure_dir)) {
  dir.create(figure_dir, recursive = TRUE)
  cat("创建文件夹:", figure_dir, "\n")
}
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

# Figure 3A
# TA response markers
load("./data/processed/my_colors.Rdata")
load("./data/processed/09_RNA_subtypes/RNA_sub3_therapy_response.Rdata")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
# TA响应相关基因表达热图
RNA_TA_RP_marker <- RNA_sub3_therapy_response$TA$hp
Signature_col <- as.character(col[c(1,3,5,7)])
names(Signature_col) <- unique(RNA_TA_RP_marker$anno_row[!is.na(RNA_TA_RP_marker$anno_row$Signature),"Signature"])
# 明确关闭所有设备后再创建新PDF
graphics.off()  # 关闭所有图形设备

pdf(paste0(figure_dir, "3A.pdf"), 8, 10)
pheatmap(RNA_TA_RP_marker$mtx,scale = "row",
         col = colorRampPalette(rev(brewer.pal(9,"RdBu")))(255),
         border_color = "white",
         annotation_col = RNA_TA_RP_marker$anno_col,
         annotation_row = RNA_TA_RP_marker$anno_row,
         cluster_rows = F,cluster_cols = F,
         show_rownames = T,show_colnames = F,
         annotation_colors = list(Tissues=tissues_col,sub3=sub3_col,
                                  ABRS=colorRampPalette((brewer.pal(9,"Greys")))(255),
                                  Myeloid=colorRampPalette((brewer.pal(9,"Greys")))(255),
                                  Teff=colorRampPalette((brewer.pal(9,"Greys")))(255),
                                  Treg=colorRampPalette((brewer.pal(9,"Greys")))(255),
                                  Treg2Teff=colorRampPalette((brewer.pal(9,"Greys")))(255),
                                  Signature=Signature_col),
         gaps_row = c(9,12,20,26),
         fontsize = 10,fontsize_row = 11,cellheight = 11,width = 8,height = 10)
dev.off()

# Figure 3B
# 1. 首先明确关闭所有图形设备
graphics.off()
# 2. 检查当前设备状态
print(paste("当前图形设备数量:", dev.cur()))
# 3. 确保目录存在
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(figure_dir, "3B"), recursive = TRUE, showWarnings = FALSE)
# TA相关信号差异分析
load("./data/processed/my_colors.Rdata")
load("./data/processed/09_RNA_subtypes/RNA_sub3_therapy_response.Rdata")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
TA_atezo_signatures <- RNA_sub3_therapy_response$TA$vsAtezo
TA_RP_signatures <- RNA_sub3_therapy_response$TA$RP
TA_Sora_signatures <- RNA_sub3_therapy_response$TA$vsSora
##
table(TA_atezo_signatures$Signatures)
table(TA_RP_signatures$Signatures)
table(TA_Sora_signatures$Signatures)
TA_all_signatures <- rbind(TA_atezo_signatures, TA_RP_signatures) %>% rbind(TA_Sora_signatures)
TA_all_signatures <- TA_all_signatures[!duplicated(paste0(TA_all_signatures$Samples, TA_all_signatures$Signatures)),]
table(TA_all_signatures$Signatures)
TA_all_signatures$Tissues <- factor(TA_all_signatures$Tissues, levels = c("NAT","PT","PVTT"))
TA_all_signatures$sub3 <- factor(TA_all_signatures$sub3, levels = c("Mb","Ie","Id"))
# 统计检验后，修改列名
TA_all_signatures_diff <- list()

for (i in c("Tissues","sub3")) {
  tmp_dt_i <- TA_all_signatures[,c("Samples","Signatures","values",i)]
  tmp_dt_i <- tmp_dt_i[!is.na(tmp_dt_i[,i]),]
  tmp_obj <- levels(tmp_dt_i[,i])
  tmp_combn <- combn(tmp_obj, 2)
  tmp_res <- data.frame(Signatures=unique(TA_all_signatures$Signatures))
  
  for (k in 1:ncol(tmp_combn)) {
    tmp_comp <- tmp_combn[,k]
    tmp_k <- data.frame()
    
    for (j in unique(TA_all_signatures$Signatures)) {
      tmp_dt_j <- tmp_dt_i[tmp_dt_i$Signatures == j,]
      
      # 使用tryCatch避免错误
      tryCatch({
        tmp_wilcox <- wilcox.test(tmp_dt_j[tmp_dt_j[,i] == tmp_comp[2], "values"], 
                                  tmp_dt_j[tmp_dt_j[,i] == tmp_comp[1], "values"], 
                                  alternative = "two.sided")
        tmp_diff <- mean(tmp_dt_j[tmp_dt_j[,i] == tmp_comp[2], "values"]) - mean(tmp_dt_j[tmp_dt_j[,i] == tmp_comp[1], "values"])
        tmp_pval <- tmp_wilcox$p.value
      }, error = function(e) {
        tmp_pval <<- NA
        tmp_diff <<- NA
      })
      
      tmp_k <- rbind(tmp_k, data.frame(Signatures=j, pval=tmp_pval, diffe=tmp_diff))
    }
    
    # 创建列名（注意：如果用的是"PT"，这里会是"pval_PVTT_PT"等）
    colnames(tmp_k)[2:3] <- paste0(colnames(tmp_k)[2:3], "_", tmp_comp[2], "_", tmp_comp[1])
    
    # 将"PT"替换为"Tumor"以匹配绘图代码
    colnames(tmp_k)[2:3] <- gsub("_PT_", "_Tumor_", colnames(tmp_k)[2:3])
    colnames(tmp_k)[2:3] <- gsub("_PVTT_PT", "_PVTT_Tumor", colnames(tmp_k)[2:3])
    colnames(tmp_k)[2:3] <- gsub("_PT_NAT", "_Tumor_NAT", colnames(tmp_k)[2:3])
    
    tmp_res <- merge(tmp_res, tmp_k, by="Signatures")
  }
  
  tmp_res <- tmp_res[order(tmp_res$Signatures),]
  TA_all_signatures_diff[[i]] <- tmp_res
}
table(TA_RP_signatures$Signatures)
table(TA_atezo_signatures$Signatures)
table(TA_Sora_signatures$Signatures)
# 在绘图前创建3B目录
dir.create(paste0(figure_dir, "3B"), recursive = TRUE, showWarnings = FALSE)

# 检查目录是否创建成功
if(dir.exists(paste0(figure_dir, "3B"))) {
  print(paste("目录创建成功:", paste0(figure_dir, "3B")))
} else {
  print("目录创建失败，尝试其他方法")
  # 尝试用系统命令创建
  system(paste("mkdir -p", paste0(figure_dir, "3B")))
}
pdf(paste0(figure_dir, "3B/tissues.pdf"), 5, 3)
ggplot(TA_all_signatures_diff$Tissues, aes(x=(-log10(pval_Tumor_NAT) * (as.numeric(diffe_Tumor_NAT > 0) - 0.5) * 2), 
                                        y=(-log10(pval_PVTT_NAT) * (as.numeric(diffe_PVTT_NAT > 0) - 0.5) * 2)))+
  geom_point(aes(col=(-log10(pval_PVTT_Tumor) * (as.numeric(diffe_PVTT_Tumor < 0) - 0.5) * 2)), size=3)+
  geom_point(data = subset(TA_all_signatures_diff$Tissues, pval_PVTT_Tumor < 0.05), shape=1, size=3)+
  labs(x="Signed p(PT - NAT)",y="Signed p(PVTT - NAT)",col="Signed p(PVTT - PT)")+
  geom_hline(yintercept=c(-log10(0.05), log10(0.05)), lty=4, col="gray")+
  geom_vline(xintercept=c(-log10(0.05), log10(0.05)), lty=4, col="gray")+
  coord_fixed()+
  geom_text_repel(aes(label=Signatures), size=3)+
  scale_colour_gradient2(low = brewer.pal(9,"RdBu")[9],mid = "gray",high = brewer.pal(9,"RdBu")[1],midpoint = 0)
dev.off()
pdf(paste0(figure_dir, "3B/tissues_2.pdf"), 5, 3)
ggplot(TA_all_signatures_diff$Tissues, aes(x=diffe_PVTT_Tumor, y=-log10(pval_PVTT_Tumor)))+
  geom_point(aes(col=(-log10(pval_PVTT_Tumor) * (as.numeric(diffe_PVTT_Tumor < 0) - 0.5) * 2)), size=3)+
  geom_point(data = subset(TA_all_signatures_diff$Tissues, pval_PVTT_Tumor < 0.05), shape=1, size=3)+
  labs(x="-log10(p)",y="diff of means",col="Signed p value")+
  geom_hline(yintercept=c(0,-log10(0.05)), lty=4, col="gray")+
  geom_vline(xintercept=c(-1,0,1), lty=4, col="gray")+
  geom_text_repel(aes(label=Signatures), size=3)+
  scale_colour_gradient2(low = brewer.pal(9,"RdBu")[9],mid = "gray",high = brewer.pal(9,"RdBu")[1],midpoint = 0)
dev.off()
pdf(paste0(figure_dir, "3B/sub3.pdf"), 5, 3)
ggplot(TA_all_signatures_diff$sub3, aes(x=(-log10(pval_Ie_Mb) * (as.numeric(diffe_Ie_Mb > 0) - 0.5) * 2), 
                                        y=(-log10(pval_Id_Ie) * (as.numeric(diffe_Id_Ie < 0) - 0.5) * 2)))+
  geom_point(aes(col=(-log10(pval_Id_Mb) * (as.numeric(diffe_Id_Mb < 0) - 0.5) * 2)), size=3)+
  geom_point(data = subset(TA_all_signatures_diff$sub3, pval_Id_Mb < 0.05), shape=1, size=3)+
  labs(x="Signed p(Ie - Mb)",y="Signed p(Ie - Id)",col="Signed p(Mb - Id)")+
  geom_hline(yintercept=c(-log10(0.05), log10(0.05)), lty=4, col="gray")+
  geom_vline(xintercept=c(-log10(0.05), log10(0.05)), lty=4, col="gray")+
  coord_fixed()+
  geom_text_repel(aes(label=Signatures), size=3)+
  scale_colour_gradient2(low = brewer.pal(9,"RdBu")[9],mid = "gray",high = brewer.pal(9,"RdBu")[1],midpoint = 0)
dev.off()
#save(RNA_TA_RP_marker, TA_all_signatures_diff, Signature_col, tissues_col, sub3_col, file = "./data/processed/Figure3/3A_3B.Rdata")
rm(list = ls());gc()

# Figure 3D
# 1. 首先明确关闭所有图形设备
graphics.off()
# 2. 检查当前设备状态
print(paste("当前图形设备数量:", dev.cur()))
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(figure_dir, "3D"), recursive = TRUE, showWarnings = FALSE)
# 多色免疫荧光数据
figure_dir <- "./results/figures/Figure3/"
load("./data/processed/my_colors.Rdata")
load("./data/processed//11_experiment_data/MPF_P1.Rdata")
MPF_P1_gg <- MPF_P1
colnames(MPF_P1_gg)[6:13] <- c("MHCI","CD8","PDL1","CD3","CD3_GZMB","T:%MHCI","Hep","GZMB")
pdf_w <- c(1.5,1.4,1.4,1.3,1.3,1.3,1.4)
names(pdf_w) <- c("MHCI","CD8","CD3","CD3_GZMB","PDL1","GZMB","Hep")
for (i in c("MHCI","CD8","CD3","CD3_GZMB","PDL1","GZMB","Hep")) {
  tmp_plot <- ggplot(MPF_P1_gg,aes(x=sub3,y=log2(eval(parse(text=i)) + 1))) +
    labs(x = NULL,y = i)+
    geom_boxplot(aes(fill=sub3), show.legend = F, size=0.2, outlier.size = 0.3)+
    scale_fill_manual(values = sub3_col)+
    stat_compare_means(comparisons = list(c("Mb","Me"),c("Me","Pf"),c("Pf","Mb")),
                       show.legend = F,
                       method = "wilcox.test",
                       paired = F)
  pdf(paste0(figure_dir, "3D/sub3_mpf_",i,".pdf"), pdf_w[i], 1.4)
  print(tmp_plot)
  dev.off()
  rm(tmp_plot)
};rm(i)
#save(MPF_P1_gg, sub3_col, pdf_w, file = "./data/processed/Figure3/3D.Rdata")
rm(list = ls());gc()











