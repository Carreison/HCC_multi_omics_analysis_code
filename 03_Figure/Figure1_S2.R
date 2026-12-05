# 基本临床信息，多组学肿瘤状态
# Figure1; FigureS2

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(maftools)
library(clusterProfiler)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(ComplexHeatmap)
library(RColorBrewer)
library(pheatmap)
library(enrichplot)
library(DESeq2)
library(venn)
library(patchwork)
library(stringr)
library(ggh4x)

## 绘图设置
figure_dir <- "./results/figures/Figure1/"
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

# Figure 1B
# PvsT差异GSEA作图
figure_dir <- "./results/figures/Figure1/"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
load("./data/processed/my_colors.Rdata")
load("./data/processed/05_Tissues_DEGs/omics_expr_pairedDEGs_GSEA_KSEA.Rdata")
rm(omics_expr_DEGs_ls)
LQ_paired_gsea_PT <- as.data.frame(omics_expr_gsea_ksea$protein$PVTT_PT@result)
LQ_paired_gsea_PT$ID <- gsub("_", " ", gsub("HALLMARK_", "", LQ_paired_gsea_PT$ID))
LQ_paired_gsea_PT$ID <- tolower(LQ_paired_gsea_PT$ID)
LQ_paired_gsea_PT <- LQ_paired_gsea_PT[order(LQ_paired_gsea_PT$NES, decreasing = F),]
LQ_paired_gsea_PT$ID <- factor(LQ_paired_gsea_PT$ID, levels = LQ_paired_gsea_PT$ID)
pdf(paste0(figure_dir,"1B.pdf"), 3.8, 2.8)
ggplot(LQ_paired_gsea_PT, aes(x=NES, y=ID))+
  labs(x="Normalized enrichment score                  ", y=NULL)+
  geom_col(aes(fill=(NES < 0)),width=0.8,col="black",size=0.2,show.legend = F)+
  geom_vline(xintercept = 0, lty=4)
dev.off()
#save(LQ_paired_gsea_PT, file = "./data/processed/Figure1/1B.Rdata")
rm(list = ls());gc()

# Figure 1C
# 突变瀑布图
figure_dir <- "./results/figures/Figure1/"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
load("./data/processed/my_colors.Rdata")
load("./data/processed/04_mutational_signature/HCC_PVTT_wes.Rdata")
# clinic
HCC_PVTT_clinic <- HCC_PVTT_wes$clinic[,c("Tumor_Sample_Barcode","Tissues","sub3_RNA")]
colnames(HCC_PVTT_clinic)[1] <- "Samples"
HCC_PVTT_mut_driver_order <- as.data.frame(t(HCC_PVTT_wes$mutation$driver))
HCC_PVTT_mut_driver_order[HCC_PVTT_mut_driver_order == ""] <- NA
HCC_PVTT_mut_driver_order$Samples <- rownames(HCC_PVTT_mut_driver_order)
for (i in colnames(HCC_PVTT_mut_driver_order)[-ncol(HCC_PVTT_mut_driver_order)]) {
  HCC_PVTT_mut_driver_order[,i] <- factor(HCC_PVTT_mut_driver_order[,i], levels = c("Missense_Mutation","Nonsense_Mutation","Splice_Site","Multi_Hit","Frame_Shift_Del"))
};rm(i)
HCC_PVTT_clinic <- merge(HCC_PVTT_clinic, HCC_PVTT_mut_driver_order, all.x=T, by="Samples")
HCC_PVTT_clinic <- HCC_PVTT_clinic[order(HCC_PVTT_clinic$Tissues, 
                                         HCC_PVTT_clinic$TP53, HCC_PVTT_clinic$CTNNB1, HCC_PVTT_clinic$RB1,
                                         HCC_PVTT_clinic$ARID1A, HCC_PVTT_clinic$MCM3, HCC_PVTT_clinic$APBB3),]
rownames(HCC_PVTT_clinic) <- HCC_PVTT_clinic$Samples
HCC_PVTT_clinic <- HCC_PVTT_clinic[,c("Tissues","sub3_RNA")]
rm(HCC_PVTT_mut_driver_order)
# ti/tv
HCC_PVTT_titv <- titv(maf=HCC_PVTT_wes$maf, plot = T, useSyn = F)
HCC_PVTT_titv <- as.data.frame(HCC_PVTT_titv$fraction.contribution)
rownames(HCC_PVTT_titv) <- as.character(HCC_PVTT_titv$Tumor_Sample_Barcode)
HCC_PVTT_titv <- HCC_PVTT_titv[,-1]
HCC_PVTT_titv <- HCC_PVTT_titv[rownames(HCC_PVTT_clinic),]
# driver
HCC_PVTT_mut_driver <- HCC_PVTT_wes$mutation$driver
# 将所有的 0 转换为空字符串
HCC_PVTT_mut_driver[HCC_PVTT_mut_driver == "0"] <- ""
HCC_PVTT_mut_driver[HCC_PVTT_mut_driver == 0] <- ""  # 也处理数值型的0
HCC_PVTT_mut_driver[,33:40] <- ""
# colnames(HCC_PVTT_mut_driver)[33:40] <- setdiff(HCC_PVTT_wes$mutation$TMB$Samples, colnames(HCC_PVTT_mut_driver))
# 1. 首先，确保列顺序与TMB样本一致
all_samples <- HCC_PVTT_wes$mutation$TMB$Samples

# 检查当前列顺序是否与TMB样本一致
current_order <- colnames(HCC_PVTT_mut_driver)
if(!identical(current_order, all_samples)) {
  print("列顺序不一致，正在重新排序...")
  print(paste("当前顺序:", paste(current_order, collapse=", ")))
  print(paste("TMB顺序:", paste(all_samples, collapse=", ")))
  
  # 重新排序列
  HCC_PVTT_mut_driver <- HCC_PVTT_mut_driver[, all_samples, drop = FALSE]
}
# TMB
HCC_PVTT_TMB <- as.data.frame(HCC_PVTT_wes$maf@variant.classification.summary)
rownames(HCC_PVTT_TMB) <- as.character(HCC_PVTT_TMB$Tumor_Sample_Barcode)
HCC_PVTT_TMB <- HCC_PVTT_TMB[,c(-1,-11)]
HCC_PVTT_TMB <- HCC_PVTT_TMB[rownames(HCC_PVTT_clinic),]
# signature
# HCC_PVTT_signature <- data.frame(Signature.4 = HCC_PVTT_wes$cosmic$weight$Signature.4, 
#                                  row.names = rownames(HCC_PVTT_wes$cosmic$weight))
# HCC_PVTT_signature[HCC_PVTT_signature$Signature.4 == 0,"Signature.4"] <- "No"
# HCC_PVTT_signature[HCC_PVTT_signature$Signature.4 != "No","Signature.4"] <- "Yes"
# HCC_PVTT_signature <- HCC_PVTT_signature[rownames(HCC_PVTT_clinic),]
##
col["Nonsense_Mutation"] <- "#6B8E23"
col["Frame_Shift_Del"] <- "#20B2AA"
names(sub3_col) <- gsub("r","",names(sub3_col))
alter_fun = list(
  background = alter_graphic("rect", width = 0.6, fill = "#CCCCCC"),   
  Missense_Mutation = alter_graphic("rect", width = 0.6, fill = col["Missense_Mutation"]),
  Nonsense_Mutation = alter_graphic("rect", width = 0.6, fill = col["Nonsense_Mutation"]),
  Nonstop_Mutation = alter_graphic("rect", width = 0.6, fill = col["Nonstop_Mutation"]),
  Splice_Site = alter_graphic("rect", width = 0.6, fill = col["Splice_Site"]),
  Translation_Start_Site = alter_graphic("rect", width = 0.6, fill = col["Translation_Start_Site"]),
  Multi_Hit = alter_graphic("rect", height = 0.33, width = 0.6, fill = col["Multi_Hit"]),
  Frame_Shift_Del = alter_graphic("rect", height = 0.33, width = 0.6, fill = col["Frame_Shift_Del"]),
  Frame_Shift_Ins = alter_graphic("rect", height = 0.33, width = 0.6, fill = col["Frame_Shift_Ins"]),
  In_Frame_Del = alter_graphic("rect", height = 0.33, width = 0.6, fill = col["In_Frame_Del"]),
  In_Frame_Ins = alter_graphic("rect", height = 0.33, width = 0.6, fill = col["In_Frame_Ins"])
)
col_titv <- c("#1497F3", "#3D51B5", "#F53E35", "#FFC000", "#4BB050", "#FF9600")
names(col_titv) <- colnames(HCC_PVTT_titv)
driver_mutation_plot <- list(mutation=HCC_PVTT_mut_driver, alter_fun=alter_fun, 
                             col=col, TMB=HCC_PVTT_TMB, TMB_col=col[colnames(HCC_PVTT_TMB)],
                             anno_top=HCC_PVTT_clinic,tissues_col=tissues_col, sub3_col=sub3_col,
                             titv=HCC_PVTT_titv, titv_col=col_titv[colnames(HCC_PVTT_titv)])
rm(HCC_PVTT_mut_driver, alter_fun, HCC_PVTT_TMB, HCC_PVTT_clinic, HCC_PVTT_titv, HCC_PVTT_wes)
pdf(paste0(figure_dir,"1C_1.pdf"),5.5,2.5)
# 确保使用 mutation 的列顺序作为基准
base_samples <- colnames(driver_mutation_plot$mutation)

# 重新排序所有注释数据
ordered_tissues <- driver_mutation_plot$anno_top$Tissues[match(base_samples, rownames(driver_mutation_plot$anno_top))]
ordered_tmb <- driver_mutation_plot$TMB[match(base_samples, rownames(driver_mutation_plot$TMB)), , drop = FALSE]
ordered_titv <- driver_mutation_plot$titv[match(base_samples, rownames(driver_mutation_plot$titv)), , drop = FALSE]

# 确保 TMB 是数值向量
tmb_values <- rowSums(ordered_tmb)

oncoPrint(
  driver_mutation_plot$mutation,
  alter_fun = driver_mutation_plot$alter_fun,
  alter_fun_is_vectorized = FALSE,
  col = driver_mutation_plot$col,
  pct_gp = gpar(fontsize = 10, col = "#4D4D4D"),
  column_order = 1:ncol(driver_mutation_plot$mutation),
  top_annotation = HeatmapAnnotation(
    TMB = anno_barplot(
      tmb_values,
      bar_width = 0.4,
      height = unit(1.5, "cm"),
      border = FALSE,
      gp = gpar(fill = "#1F78B4", col = "#1F78B4")
    ),
    Tissues = anno_simple(
      ordered_tissues,
      col = driver_mutation_plot$tissues_col,
      gp = gpar(lwd = 1.8, col = "white"),
      border = TRUE,
      height = unit(0.38, "cm")
    )
  ),
  bottom_annotation = HeatmapAnnotation(
    TiTv = anno_barplot(
      as.matrix(ordered_titv),
      bar_width = 0.4,
      height = unit(1.0, "cm"),
      border = FALSE,
      gp = gpar(fill = driver_mutation_plot$titv_col,
                col = driver_mutation_plot$titv_col)
    )
  )
)

dev.off()

###
load("./data/processed/04_mutational_signature/mutation_sub3_cor.Rdata")
rm(mutation_data_for_fisher)

# 筛选数据
mutation_sub3_cor <- mutation_sub3_cor[mutation_sub3_cor$x %in% c("sub3_RNA"),]
mutation_sub3_cor <- mutation_sub3_cor[mutation_sub3_cor$y %in% c("TP53","CTNNB1","RB1","ARID1A","MCM3","APBB3","Signature.4"),]

print("筛选后的 mutation_sub3_cor:")
print(mutation_sub3_cor)

# 检查是否有 Signature.4 数据
if(!"Signature.4" %in% mutation_sub3_cor$y) {
  print("警告: mutation_sub3_cor 中没有 Signature.4 数据")
  # 添加一个空的 Signature.4 行
  signature_row <- data.frame(
    x = "sub3_RNA",
    y = "Signature.4",
    pval = NA,
    padj = NA
  )
  mutation_sub3_cor <- rbind(mutation_sub3_cor, signature_row)
}

# 创建 driver_sub3_cor
driver_sub3_cor <- data.frame(
  mutation = mutation_sub3_cor$y,
  RNA = -log10(mutation_sub3_cor$pval),
  Protein = NA  # 暂时设为NA
)

print("driver_sub3_cor:")
print(driver_sub3_cor)

# 计算 n，只使用有效的 RNA 值
valid_rna <- driver_sub3_cor$RNA[is.finite(driver_sub3_cor$RNA) & !is.na(driver_sub3_cor$RNA)]
n <- ifelse(length(valid_rna) > 0, max(valid_rna, na.rm = TRUE), 3)
print(paste("n =", n))

# 创建 HCC_PVTT_driver_hp 基础数据框
HCC_PVTT_driver_hp_base <- data.frame(
  mutation = c("TP53","CTNNB1","RB1","ARID1A","MCM3","APBB3"),
  dNdScv = c(n, 0, n, 0, 0, 0), 
  MutSigCV = c(n, n, n, 0, n, n), 
  MutPanning = c(n, n, n, n, 0, 0), 
  CGC = c(n, n, n, n, 0, 0), 
  Reported = c(n, n, n, n, 0, 0),
  stringsAsFactors = FALSE
)

print("HCC_PVTT_driver_hp_base:")
print(HCC_PVTT_driver_hp_base)

# 合并数据 - 确保所有需要的 mutation 都在结果中
all_mutations <- c("TP53","CTNNB1","RB1","ARID1A","MCM3","APBB3","Signature.4")

# 创建一个包含所有 mutation 的完整数据框
HCC_PVTT_driver_hp <- data.frame(
  mutation = all_mutations,
  stringsAsFactors = FALSE
)

# 合并基础数据
HCC_PVTT_driver_hp <- merge(HCC_PVTT_driver_hp, HCC_PVTT_driver_hp_base, 
                            all.x = TRUE, by = "mutation")

# 合并 RNA 和 Protein 数据
HCC_PVTT_driver_hp <- merge(HCC_PVTT_driver_hp, driver_sub3_cor, 
                            all.x = TRUE, by = "mutation")

print("合并后的 HCC_PVTT_driver_hp:")
print(HCC_PVTT_driver_hp)

# 确保行顺序正确
HCC_PVTT_driver_hp <- HCC_PVTT_driver_hp[match(all_mutations, HCC_PVTT_driver_hp$mutation), ]

# 设置行名（现在应该没有 NA 了）
rownames(HCC_PVTT_driver_hp) <- HCC_PVTT_driver_hp$mutation

# 移除 mutation 列
HCC_PVTT_driver_hp <- HCC_PVTT_driver_hp[, -1, drop = FALSE]

print("最终 HCC_PVTT_driver_hp:")
print(HCC_PVTT_driver_hp)

# 准备绘图数据
if(nrow(HCC_PVTT_driver_hp) > 0 && ncol(HCC_PVTT_driver_hp) > 0) {
  # 转换为矩阵
  plot_matrix <- as.matrix(HCC_PVTT_driver_hp)
  
  # 处理 NA 和 Inf 值
  plot_matrix[is.infinite(plot_matrix)] <- NA
  plot_matrix[is.na(plot_matrix)] <- 0  # 将 NA 替换为 0
  
  print("绘图矩阵:")
  print(plot_matrix)
  
  # 确保figure_dir存在
  if(!dir.exists(figure_dir)) {
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  # 完整的文件路径
  pdf_file <- paste0(figure_dir, "1C_2.pdf")
  print(paste("保存到:", pdf_file))
  
  # 明确关闭任何可能打开的图形设备
  while(dev.cur() > 1) {
    dev.off()
  }
  
  # 使用 tryCatch 确保设备正确关闭
  tryCatch({
    # 打开新的PDF设备
    pdf(pdf_file, width = 2.3, height = 2.3)
    
    pheatmap::pheatmap(
      plot_matrix,
      legend = TRUE,
      gaps_col = c(5, 7),  # 在第5列（Reported）和第7列（Protein）后加分隔线
      na_col = "white",
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      border_color = "white",
      color = colorRampPalette(rev(brewer.pal(n = 11, name = "RdGy")[2:6]))(100),
      main = "",
      show_rownames = TRUE,
      show_colnames = TRUE
    )
  }, finally = {
    # 确保设备关闭
    if(dev.cur() > 1) {
      dev.off()
    }
    print("PDF设备已关闭")
  })
  
  # 再次检查
  if(file.exists(pdf_file)) {
    print(paste("文件已成功创建:", pdf_file, "大小:", file.size(pdf_file), "字节"))
  } else {
    print("警告: 文件未创建")
  }
  
} else {
  print("警告: 数据为空，无法绘制热图")
}

rm(driver_sub3_cor, mutation_sub3_cor)

# Figure 1D/S2A
figure_dir <- "./results/figures/Figure1/"
load("./data/processed/my_colors.Rdata")
# 驱动突变对肿瘤状态的影响
load('./data/processed/14_omics_states_regulation/driver_to_states.Rdata')
load('./data/processed/01_tidy_data/clean_WES_data.Rdata')
rm(cna_broad_arm, cna_focal_genes_uniq, cna_id_change)
# 突变位点分布
pt_samples <- subset(HCC_PVTT_maf@data, gsub('[0-9]','',Tumor_Sample_Barcode) == "T")$Tumor_Sample_Barcode %>% 
  unique() %>%
  as.character()
pt_maf <- subsetMaf(HCC_PVTT_maf, tsb = pt_samples)
pvtt_samples <- subset(HCC_PVTT_maf@data, gsub('[0-9]','',Tumor_Sample_Barcode) == "P")$Tumor_Sample_Barcode %>% 
  unique() %>%
  as.character()
pvtt_maf <- subsetMaf(HCC_PVTT_maf, tsb = pvtt_samples)
rm(pt_samples, pvtt_samples, HCC_PVTT_maf)
pdf(paste0(figure_dir,"S2A_2.pdf"),7,3)
lollipopPlot2(m1 = pt_maf, 
              m2 = pvtt_maf, 
              gene = "TP53", 
              AACol1 = "aaChange", 
              AACol2 = "aaChange", 
              m1_name = "Primary", 
              m2_name = "Metastasis")
dev.off()
pdf(paste0(figure_dir,"S2A_1.pdf"),7,3)
lollipopPlot2(m1 = pt_maf, 
              m2 = pvtt_maf, 
              gene = "CTNNB1", 
              AACol1 = "aaChange", 
              AACol2 = "aaChange", 
              m1_name = "Primary", 
              m2_name = "Metastasis")
dev.off()
##
pdf(paste0(figure_dir,"S2A_3.pdf"),7,0.8)
ggplot(driver_samples, aes(x=Tissues, y=Driver))+
  geom_point(aes(col=Tissues))+
  scale_color_manual(values = tissues_col[c("Tumor","PVTT")])+
  labs(y='Driver mutations', x=NULL)+
  facet_grid(.~Cases, scales = "free")+
  theme_bw()+
  theme(text = element_text(size = 12),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 12),
        title = element_text(size = 12),
        axis.title = element_text(size = 12),
        axis.ticks = element_line(size = 0.5),
        axis.ticks.x = element_blank(),
        legend.text = element_text(size = 11),
        legend.title = element_text(size = 12),
        plot.title = element_text(size = 12))
dev.off()
##
##
pdf(paste0(figure_dir,"1D_3.pdf"),10,2)
ggplot(subset(driver_to_states, Data != 'phosphosite'), aes(x=Data, y=Tissues))+
  geom_point(aes(col=Score, shape=Data))+
  scale_colour_gradient2(low = brewer.pal(9,"RdBu")[9],mid = "white",high = brewer.pal(9,"RdBu")[1],midpoint = 0)+
  labs(y='Driver mutations', x=NULL)+
  facet_grid(Driver~term_cls+EnrichedTerm, scales = "free")+
  theme_bw()+
  theme(text = element_text(size = 12),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 12),
        title = element_text(size = 12),
        axis.title = element_text(size = 12),
        axis.ticks = element_line(size = 0.5),
        axis.ticks.x = element_blank(),
        legend.text = element_text(size = 11),
        legend.title = element_text(size = 12),
        plot.title = element_text(size = 12))
dev.off()
pdf(paste0(figure_dir,"1D_2.pdf"),10,3)
ggplot(subset(driver_to_states, Data != 'phosphosite'), aes(x=Data, y=Tissues))+
  geom_point(aes(col=Score, shape=Data))+
  scale_colour_gradient2(low = brewer.pal(9,"RdBu")[9],mid = "white",high = brewer.pal(9,"RdBu")[1],midpoint = 0)+
  labs(y='Driver mutations', x=NULL)+
  facet_grid(Driver~term_cls+EnrichedTerm, scales = "free")+
  theme_bw()+
  theme(text = element_text(size = 12),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 12),
        title = element_text(size = 12),
        axis.title = element_text(size = 12),
        axis.ticks = element_line(size = 0.5),
        axis.ticks.x = element_blank(),
        legend.text = element_text(size = 11),
        legend.title = element_text(size = 12),
        plot.title = element_text(size = 12))
dev.off()

#save(driver_samples, driver_to_states, pt_maf, pvtt_maf, file = './data/processed/Figure1/1D_S2A.Rdata')
rm(list = ls());gc()

# Figure 1E/1G/S2D/1H/1I
# 表达翻译相关性与肿瘤状态调控
figure_dir <- "./results/figures/Figure1/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/03_states_regulation/Expr_correlation.Rdata")
load("./data/processed/14_omics_states_regulation/Expr_cor_states.Rdata")
pdf(paste0(paste0(figure_dir,"1E.pdf")),4,3)
ggplot(data=RNA_protein_cor_gg, aes(x=rho)) + 
  geom_density(aes(group=Tissues,fill=Tissues)) +
  geom_vline(xintercept=median(RNA_protein_cor_gg[RNA_protein_cor_gg$Tissues == "NAT",'rho'], na.rm=T),
             color=tissues_col[1], linetype="dashed", size=0.5) +
  geom_vline(xintercept=median(RNA_protein_cor_gg[RNA_protein_cor_gg$Tissues == "PT",'rho'], na.rm=T),
             color=tissues_col[2], linetype="dashed", size=0.5) +
  geom_vline(xintercept=median(RNA_protein_cor_gg[RNA_protein_cor_gg$Tissues == "PVTT",'rho'], na.rm=T),
             color=tissues_col[3], linetype="dashed", size=0.5) +
  labs(x = "Spearman's correlation",y="Density") +
  scale_fill_manual(values=paste0(tissues_col,"99"))+
  scale_color_manual(values=tissues_col)+
  theme(legend.position = 'top')
dev.off()
###
# rho>0.5的基因韦恩图
# 在绘制1G图之前添加这些代码
graphics.off()  # 关闭所有图形设备
while (dev.cur() > 1) dev.off()  # 确保所有设备都关闭
# 
# # 重置图形参数
# par(mar = c(5, 4, 4, 2) + 0.1)  # 重置边距
# par(mfrow = c(1, 1))  # 重置图形布局
# par(bg = "white")  # 重置背景色
pdf(paste0(figure_dir,"1G.pdf"),3,3)
venn(x=list(NAT=subset(Expr_correlation$RNA_protein$NAT, rho > 0.5)$genes, 
            PT=subset(Expr_correlation$RNA_protein$PT, rho > 0.5)$genes, 
            PVTT=subset(Expr_correlation$RNA_protein$PVTT, rho > 0.5)$genes),
     snames = "", ilabels = T, ellipse = F, zcolor = tissues_col, opacity = 0.7, 
     plotsize = 14, ilcs = 0.9, sncs = 1.2, borders = T, box = T, par = T, ggplot = F)
dev.off()
# 相关性rho>0.5的基因GO富集
p1 <- ggplot(RNA_protein_cor05_go$go$PT[1:15,], 
             aes(x=-log10(p.adjust), 
                 y=factor(Description, levels = rev(Description))))+
  geom_col(fill=col[8],width=0.8,col="black",size=0.2,show.legend = F)+
  labs(x='-log10(adjusted p)', y=NULL)
p2 <- ggplot(RNA_protein_cor05_go$go$PVTT[1:15,], 
             aes(x=-log10(p.adjust), 
                 y=factor(Description, levels = rev(Description))))+
  geom_col(fill=col[8],width=0.8,col="black",size=0.2,show.legend = F)+
  labs(x='-log10(adjusted p)', y=NULL)
# 合并结果
P1_p2 <- p1 + p2 +
  plot_layout(design = c(area(1, 1, 1, 1),area(2, 1, 2, 1)), 
              nrow = 2, ncol = 1, widths = c(1), heights = c(1,1)) +
  plot_annotation(tag_levels = 'A')  
pdf(paste0(figure_dir,"S2D.pdf"),6.5,6)
print(P1_p2)
dev.off()
####
# OXPHOS相关基因的RNA-protein相关性rho
RNA_protein_cor_oxphos_gg <- gather(RNA_protein_cor_oxphos, key = 'Tissues', value = 'rho', -c("genes","ENTREZID"))
RNA_protein_cor_oxphos_gg$Tissues <- factor(RNA_protein_cor_oxphos_gg$Tissues, levels = c("NAT","PT","PVTT"))
RNA_protein_cor_oxphos_gg <- RNA_protein_cor_oxphos_gg[order(RNA_protein_cor_oxphos_gg$genes, RNA_protein_cor_oxphos_gg$Tissues),]
pdf(paste0(figure_dir,"1H.pdf"), 1.7, 2)
ggplot(subset(RNA_protein_cor_oxphos_gg, Tissues != 'NAT'), 
       aes(x=Tissues, y=rho))+
  geom_boxplot(aes(fill=Tissues), show.legend = F, size=0.2, outlier.size = 0.3)+
  geom_line(aes(group=genes), col='gray', size=0.2)+
  stat_compare_means(comparisons = list(c('PT','PVTT')), 
                     method = 'wilcox.test', paired = T)+
  scale_fill_manual(values = tissues_col)+
  labs(x=NULL, y="Spearman's correlation") +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.2)))
dev.off()
# OXPHOS在PVTT和PT间的差异
oxphos_gsva <- oxphos_gsva[order(oxphos_gsva$Tissues, oxphos_gsva$Samples), ]
pdf(paste0(figure_dir,"1I.pdf"), 3, 2)
ggplot(subset(oxphos_gsva, Tissues != 'NAT' & Data != 'Phosphoprotein'), 
       aes(x=Tissues, y=OXPHOS))+
  geom_boxplot(aes(fill=Tissues), show.legend = F, size=0.2, outlier.size = 0.3)+
  geom_line(aes(group=Cases), col='gray', size=0.2)+
  stat_compare_means(comparisons = list(c('PT','PVTT')), 
                     method = 'wilcox.test', paired = T)+
  scale_fill_manual(values = tissues_col)+
  labs(x=NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.2)))+
  facet_wrap(Data ~ ., scale="free")
dev.off()
###
rm(list = ls());gc()

# Figure 1F/S2C
# 表达翻译相关性与肿瘤状态调控
figure_dir <- "./results/figures/Figure1/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/14_omics_states_regulation/protein_sys_degra_to_RNA_protein_cor.Rdata")
####
# RNA-protein相关性与蛋白质翻译和降解的关系
LQ_TT_Exp_cor_sp_sys_degra <- subset(LQ_TT_Exp_cor_sp, term %in% c('KEGG_RIBOSOME','KEGG_PROTEASOME','KEGG_LYSOSOME'))
LQ_TT_Exp_cor_sp_sys_degra$term <- str_to_title(gsub('KEGG_', '', LQ_TT_Exp_cor_sp_sys_degra$term))
LQ_TT_Exp_cor_sp_sys_degra$term <- factor(LQ_TT_Exp_cor_sp_sys_degra$term, levels = c('Ribosome','Proteasome','Lysosome'))
pdf(paste0(figure_dir,"S2C.pdf"), 4.5, 4)
ggplot(subset(LQ_TT_Exp_cor_sp_sys_degra, cor_method == "spearman"), 
       aes(x=sample_num, y=cor))+
  labs(x="Number of sample", y="Spearman's correlation")+
  geom_point(aes(col=term))+
  geom_line(aes(group=term, col=term))+
  theme_classic()+
  theme(legend.position = 'top')
dev.off()
# 选s25作为代表
pdf(paste0(figure_dir,"1F.pdf"), 3.5, 3.2)
ggplot(LQ_TT_Exp_cor_s25_gt, aes(x=expr_cor, y=mean, group=term))+
  labs(x="RNA-protein correlation", y="Mean score of ssGSEA")+
  geom_smooth(formula = 'y ~ x', method = "loess")+
  geom_text_repel(data=subset(LQ_TT_Exp_cor_s25_gt, term == "Ribosome")[1,], x=0.35, y=0.725, label = "cor=0.49,p<0.0001", size=4)+
  geom_text_repel(data=subset(LQ_TT_Exp_cor_s25_gt, term == "Proteasome")[1,], x=0.35, y=0.564, label = "cor=0.049,p=0.12", size=4)+
  geom_text_repel(data=subset(LQ_TT_Exp_cor_s25_gt, term == "Lysosome")[1,], x=0.35, y=0.205, label = "cor=-0.37,p<0.0001", size=4)+
  facet_grid(term ~ ., scales = "free")
dev.off()
##
rm(list = ls());gc()

# Figure S2B
### 
# 取'Ribosome','Proteasome','Lysosome'前1/3和后1/3的肿瘤样本，比较RNA-protein相关性差异
figure_dir <- "./results/figures/Figure1/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/14_omics_states_regulation/sysn_degra_RNA_protein_cor_res.Rdata")
sysn_degra_RNA_protein_cor_res$pos <- factor(sysn_degra_RNA_protein_cor_res$pos, levels = c('top', 'middle', 'bottom'))
sysn_degra_group_col <- c(col[2], col[4], col[8])
##
p1 <- ggplot(data=subset(sysn_degra_RNA_protein_cor_res, term == 'Ribosome'), 
             aes(x=rho)) + 
  geom_density(aes(group=pos,fill=pos))+
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == 'Ribosome' & pos == 'top')$rho, na.rm=T),
             color=sysn_degra_group_col[1], linetype="dashed", size=0.5) +
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == 'Ribosome' & pos == 'middle')$rho, na.rm=T),
             color=sysn_degra_group_col[2], linetype="dashed", size=0.5) +
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == 'Ribosome' & pos == 'bottom')$rho, na.rm=T),
             color=sysn_degra_group_col[3], linetype="dashed", size=0.5)+
  labs(x = "Spearman's correlation",y="Density") +
  scale_fill_manual(values=paste0(sysn_degra_group_col,"99"))+
  scale_color_manual(values=sysn_degra_group_col)+
  theme(legend.position = 'top')
##
p2 <- ggplot(data=subset(sysn_degra_RNA_protein_cor_res, term == 'Proteasome'), 
             aes(x=rho)) + 
  geom_density(aes(group=pos,fill=pos))+
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == 'Proteasome' & pos == 'top')$rho, na.rm=T),
             color=sysn_degra_group_col[1], linetype="dashed", size=0.5) +
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == 'Proteasome' & pos == 'middle')$rho, na.rm=T),
             color=sysn_degra_group_col[2], linetype="dashed", size=0.5) +
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == 'Proteasome' & pos == 'bottom')$rho, na.rm=T),
             color=sysn_degra_group_col[3], linetype="dashed", size=0.5)+
  labs(x = "Spearman's correlation",y="Density") +
  scale_fill_manual(values=paste0(sysn_degra_group_col,"99"))+
  scale_color_manual(values=sysn_degra_group_col)+
  theme(legend.position = 'top')
##
p3 <- ggplot(data=subset(sysn_degra_RNA_protein_cor_res, term == 'Lysosome'), 
             aes(x=rho)) + 
  geom_density(aes(group=pos,fill=pos))+
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == 'Lysosome' & pos == 'top')$rho, na.rm=T),
             color=sysn_degra_group_col[1], linetype="dashed", size=0.5) +
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == 'Lysosome' & pos == 'middle')$rho, na.rm=T),
             color=sysn_degra_group_col[2], linetype="dashed", size=0.5) +
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == 'Lysosome' & pos == 'bottom')$rho, na.rm=T),
             color=sysn_degra_group_col[3], linetype="dashed", size=0.5)+
  labs(x = "Spearman's correlation",y="Density") +
  scale_fill_manual(values=paste0(sysn_degra_group_col,"99"))+
  scale_color_manual(values=sysn_degra_group_col)+
  theme(legend.position = 'top')
# 合并结果
P1_p2_p3 <- p1 + p2 + p3 +
  plot_layout(design = c(area(1, 1, 1, 1),area(2, 1, 2, 1),area(3, 1, 3, 1)), 
              nrow = 3, ncol = 1, widths = c(1), heights = c(1,1,1)) +
  plot_annotation(tag_levels = 'A')  
pdf(paste0(figure_dir,"S2B.pdf"),5,8)
print(P1_p2_p3)
dev.off()
###
rm(list = ls());gc()

# Figure 1J
# 肿瘤异质性
figure_dir <- "./results/figures/Figure1/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/08_omics_TH/Omics_TH_corNet.Rdata")
###
immune_cor <- data.frame()
for (i in colnames(Omics_TH)[2:5]) {
  tmp_cor <- cor.test(Omics_TH[,"Immune_TH"], Omics_TH[,i], method="spearman")
  immune_cor <- rbind(immune_cor, data.frame(term=i, pval=tmp_cor$p.value, cor=tmp_cor$estimate))
  rm(tmp_cor)
};rm(i)
pdf(paste0(figure_dir,"1J.pdf"),2,2.5)
ggplot(immune_cor, aes(x=cor, y=-log10(pval)))+
  geom_point(aes(size=cor, col=term), show.legend = F)+
  geom_point(data=subset(immune_cor, pval < 0.05), aes(size=cor), shape=1, col="black", show.legend = F)+
  scale_color_manual(values = as.character(col[c(2,4,3,8)]))+
  geom_text_repel(aes(label=term))+
  # 扩大y轴范围
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.1)))+
  # 扩大x轴范围
  scale_x_continuous(expand = expansion(mult = c(0.1, 0.1)))
dev.off()
#save(Omics_TH_corNet, immune_cor, file = "./data/processed/Figure1/1J.Rdata")
rm(list = ls());gc()

# Figure 1K
# GEP, ssgsea计算
figure_dir <- "./results/figures/Figure1/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/06_immune_states/GEP_TME_scores.Rdata")
rm(tme_mean)
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
# 创建1K子目录
dir.create(paste0(figure_dir, "1K/"), recursive = TRUE, showWarnings = FALSE)
###
tme_ssgsea_paired <- subset(tme_ssgsea, Samples %in% colnames(LQ_human_qnt))
tme_ssgsea_paired <- subset(tme_ssgsea_paired, !(Samples %in% c("58N","73N","58P","73P")))
# 提取样本ID（正确的方法）
tme_ssgsea_paired$SampleID <- gsub("[NPT]$", "", tme_ssgsea_paired$Samples)

# 排序：先按SampleID，再按Tissues
tme_ssgsea_paired <- tme_ssgsea_paired[order(tme_ssgsea_paired$SampleID, 
                                             tme_ssgsea_paired$Tissues), ]
for (i in c("tls","cyt","ifng","inflamed")) {
  y_max <- max(tme_ssgsea_paired[[i]], na.rm = TRUE)
  y_min <- min(tme_ssgsea_paired[[i]], na.rm = TRUE)
  y_range <- y_max - y_min
  
  # 设置P值位置（避免重叠）
  p_positions <- c(
    y_max + y_range * 0.2,  # NAT vs PVTT（完全配对）
    y_max + y_range * 0.35,  # NAT vs PT（非配对）
    y_max + y_range * 0.5   # PVTT vs PT（非配对）
  )
  
  tmp_p <- ggplot(tme_ssgsea_paired, aes(x = Tissues, y = eval(parse(text = i)))) +
    labs(x = NULL, y = paste0(toupper(i), " score")) +
    geom_boxplot(aes(fill = Tissues), show.legend = FALSE, 
                 size = 0.2, outlier.size = 0.3, width = 0.6) +
    geom_line(aes(group = SampleID), size = 0.1, col = "gray", alpha = 0.6) +
    scale_fill_manual(values = tissues_col[c("NAT", "PT", "PVTT")]) +
    
    # 第一组：NAT vs PVTT（配对检验）
    ggpubr::stat_compare_means(
      comparisons = list(c("NAT", "PVTT")),
      method = "wilcox.test",
      paired = TRUE,
      label = "p.format",
      label.y = p_positions[1],
      size = 2.5,
      tip.length = 0.02,
      bracket.size = 0.3
    ) +
    
    # 第二组：NAT vs PT（非配对检验）
    ggpubr::stat_compare_means(
      comparisons = list(c("NAT", "PT")),
      method = "wilcox.test",
      paired = FALSE,
      label = "p.format",
      label.y = p_positions[2],
      size = 2.5,
      tip.length = 0.02,
      bracket.size = 0.3
    ) +
    
    # 第三组：PVTT vs PT（非配对检验）
    ggpubr::stat_compare_means(
      comparisons = list(c("PVTT", "PT")),
      method = "wilcox.test",
      paired = FALSE,
      label = "p.format",
      label.y = p_positions[3],
      size = 2.5,
      tip.length = 0.02,
      bracket.size = 0.3
    ) +
    
    # 确保P值不被裁剪
    coord_cartesian(
      ylim = c(y_min - y_range * 0.1, 
               y_max + y_range * 0.65),
      clip = "off"
    ) +
    
    theme_classic() +
    theme(
      text = element_text(size = 8),
      axis.text.x = element_text(angle = 0, hjust = 0.5, size = 7),
      axis.text.y = element_text(size = 7),
      axis.title.y = element_text(size = 8),
      axis.line = element_line(size = 0.2),
      axis.ticks = element_line(size = 0.2)
    )
  
  pdf(paste0(figure_dir, "1K/", i, "_separate.pdf"), width = 1.7, height = 2.7)
  print(tmp_p)
  dev.off()
}; rm(i)
#save(tme_ssgsea_paired, tissues_col, file = "./data/processed/Figure1/1K.Rdata")
rm(list = ls());gc()

# Figure 1L
# xCell
figure_dir <- "./results/figures/Figure1/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/06_immune_states/xCell/dds_fpkm_xcell_ls.Rdata")
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)

# 创建1L子目录
dir.create(paste0(figure_dir, "1L/"), recursive = TRUE, showWarnings = FALSE)

xcell_paired <- dds_fpkm_xcell_ls$xcell[subset(dds_fpkm_xcell_ls$family, family != "Stroma")$xcell,]
xcell_paired <- as.data.frame(t(xcell_paired))
xcell_paired$Samples <- rownames(xcell_paired)
xcell_paired <- subset(xcell_paired, Samples %in% colnames(LQ_human_qnt))
xcell_paired <- subset(xcell_paired, !(Samples %in% c("58N","73N","58P","73P")))
xcell_paired$Tissues <- gsub("P","PVTT",gsub("N","NAT",gsub("T","Tumor",gsub("[0-9]","",xcell_paired$Samples))))
xcell_paired$Tissues <- factor(xcell_paired$Tissues, levels = c("NAT","Tumor","PVTT"))
xcell_paired$Cases <- gsub("[A-Z]","",xcell_paired$Samples)
xcell_paired <- xcell_paired[order(xcell_paired$Samples),]
xcell_paired_PvsT_diff <- data.frame()
for (i in subset(dds_fpkm_xcell_ls$family, family != "Stroma")$xcell) {
  tmp_dt <- xcell_paired[,c("Cases","Tissues",i)]
  tmp_dt_N <- subset(tmp_dt, Tissues == "NAT")[,c("Cases",i)]
  colnames(tmp_dt_N) <- c("Cases","NAT")
  tmp_dt_T <- subset(tmp_dt, Tissues == "Tumor")[,c("Cases",i)]
  colnames(tmp_dt_T) <- c("Cases","Tumor")
  tmp_dt_P <- subset(tmp_dt, Tissues == "PVTT")[,c("Cases",i)]
  colnames(tmp_dt_P) <- c("Cases","PVTT")
  tmp_dt <- merge(tmp_dt_N, tmp_dt_T, by="Cases")
  tmp_dt <- merge(tmp_dt, tmp_dt_P, by="Cases")
  tmp_wilcox_PT <- wilcox.test(tmp_dt$PVTT, tmp_dt$Tumor, paired = T)
  tmp_FC_PT <- log2(mean(tmp_dt$PVTT) / mean(tmp_dt$Tumor))
  xcell_paired_PvsT_diff <- rbind(xcell_paired_PvsT_diff, 
                                  data.frame(xcell=i, pval=tmp_wilcox_PT$p.value, logFC=tmp_FC_PT))
  rm(tmp_dt, tmp_dt_N, tmp_dt_T, tmp_dt_P, tmp_wilcox_PT, tmp_FC_PT)
};rm(i)
xcell_paired_PvsT_diff <- xcell_paired_PvsT_diff[order(xcell_paired_PvsT_diff$pval, decreasing = F),]
xcell_paired_PvsT_diff[xcell_paired_PvsT_diff$logFC > 2,"logFC"] <- 2
pdf(paste0(figure_dir,"1L/all_xcell_PvsT.pdf"),2.5,2.2)
ggplot(xcell_paired_PvsT_diff, aes(x=logFC, y=-log10(pval)))+
  labs(x="logFC", y="-log10(p value)")+
  geom_point(col="gray60", size=0.7)+
  geom_point(data=subset(xcell_paired_PvsT_diff, pval < 0.05), col="red")+
  geom_vline(xintercept = 0, lty=4, col="gray30")+
  geom_text_repel(data=subset(xcell_paired_PvsT_diff, pval < 0.05), aes(label=xcell))
dev.off()
for (i in c("aDC","CD8_T_cells","Plasma_cells")) {
  tmp_xcell_paired <- xcell_paired
  tmp_xcell_paired <- tmp_xcell_paired[order(tmp_xcell_paired$Samples),]
  colnames(tmp_xcell_paired) <- gsub(" ","_",gsub("\\+","",gsub("\\-","_",colnames(tmp_xcell_paired))))
  tmp_p <- ggplot(tmp_xcell_paired, aes(x=Tissues, y=eval(parse(text = i))))+
    labs(x=NULL, y=i)+
    geom_boxplot(aes(fill=Tissues), show.legend = F, size=0.2, outlier.size = 0.3)+
    geom_line(aes(group=gsub("[A-Z]","",Samples)), size=0.1, col="gray")+
    scale_fill_manual(values = tissues_col)+
    stat_compare_means(comparisons = list(c("Tumor","NAT"),c("PVTT","Tumor"),c("PVTT","NAT")), 
                       method = "wilcox", paired = T)
  pdf(paste0(figure_dir,"1L/",i,"_PvsT.pdf"),1.5,1.7)
  print(tmp_p)
  dev.off()
  rm(tmp_p, tmp_xcell_paired)
};rm(i)
#save(xcell_paired_PvsT_diff, xcell_paired, tissues_col, file = "./data/processed/Figure1/1L.Rdata")
rm(list = ls());gc()



