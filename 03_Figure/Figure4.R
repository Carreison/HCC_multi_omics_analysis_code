# 肿瘤状态转换


rm(list = ls())
set.seed(123)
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
library(networkD3) 
library(webshot)
library(dplyr)

## 绘图设置
figure_dir <- "./results/figures/Figure4/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/10_subtypes_transition/fpkm_ifn_genes_diff_gg.Rdata")

## 绘图设置
figure_dir <- "./results/figures/Figure4/"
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

# Figure 4A
# 亚型分布
# correlation network中的是fisher.test(sub3_tumor, sub3_pvtt), 这里是fisher.test(Tissues, RNA_sub3)
load("./data/processed/my_colors.Rdata")
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3) <- c("Samples","Cases","Tissues","sub3")
RNA_sub3$Tissues <- factor(RNA_sub3$Tissues, levels = c("PT","PVTT"))
table(RNA_sub3$Tissues, RNA_sub3$sub3) %>% fisher.test()
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, omics_gsva, paired_smps)
TP_paired_samples <- names(which(table(gsub("[A-Z]","",RNA_sub3$Samples)) == 2))
RNA_sub3_paired <- RNA_sub3 %>% transform(Cases=gsub("[A-Z]","",Samples))
RNA_sub3_paired <- subset(RNA_sub3_paired, Cases %in% TP_paired_samples)
table(RNA_sub3_paired$Tissues, RNA_sub3_paired$sub3) %>% fisher.test()
# plotting
RNA_sub3_tab <- xtabs(~sub3 + Tissues, data = RNA_sub3)
RNA_sub3_fisher <- fisher.test(RNA_sub3_tab)
RNA_sub3_tab_plot <- as.data.frame(RNA_sub3_tab)
RNA_sub3_tab_plot$Tissues <- factor(RNA_sub3_tab_plot$Tissues,levels=c("PT","PVTT"))
RNA_sub3_tab_plot$Number <- RNA_sub3_tab_plot$Freq
for (i in c("PT","PVTT")) {
  RNA_sub3_tab_plot[RNA_sub3_tab_plot$Tissues == i,'Freq'] <- RNA_sub3_tab_plot[RNA_sub3_tab_plot$Tissues == i,'Number'] / 
    sum(RNA_sub3_tab_plot[RNA_sub3_tab_plot$Tissues == i,'Number']) * 100
};rm(i)
table(RNA_sub3$Tissues)
pdf(paste0(figure_dir,"4A.pdf"),2.5,2)
ggplot(RNA_sub3_tab_plot,aes(x=Tissues,weight=Freq,fill=sub3))+
  labs(y="Percent",x=NULL,fill="Subgroups")+
  geom_bar(position = "stack")+
  scale_fill_manual(values=sub3_col)+
  geom_text(data = RNA_sub3_tab_plot[1,],
            aes(x=1.5,y=100*1.15,label=paste0('p=',signif(RNA_sub3_fisher$p.value,digits = 3))),
            size = 3.5)+
  geom_text(data = RNA_sub3_tab_plot[1,],
            aes(x=1.5,y=100*1.05,label="n:122  111"),
            size = 3.5)
dev.off()
#save(RNA_sub3_tab_plot, RNA_sub3_fisher, sub3_col, file = "./data/processed/Figure4/4A.Rdata")
rm(list = ls());gc()

###############
# Figure 4A
# 亚型转变
figure_dir <- "./results/figures/Figure4/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/02_tumor_states/omics_subgroups.Rdata")
RNA_sub3 <- omics_sub3[,c("Samples","Cases","Tissues","sub3_mt")]
colnames(RNA_sub3) <- c("Samples","Cases","Tissues","sub3")
RNA_sub3$Tissues <- factor(RNA_sub3$Tissues, levels = c("PT","PVTT"))
table(RNA_sub3$Tissues, RNA_sub3$sub3) %>% fisher.test()
rm(Expr_gsea, Expr_limma, omics_sub3, omics_subs, omics_gsva, paired_smps)
TP_paired_samples <- names(which(table(gsub("[A-Z]","",RNA_sub3$Samples)) == 2))
RNA_sub3_paired <- RNA_sub3 %>% transform(Cases=gsub("[A-Z]","",Samples))
RNA_sub3_paired <- subset(RNA_sub3_paired, Cases %in% TP_paired_samples)
table(RNA_sub3_paired$Tissues, RNA_sub3_paired$sub3) %>% fisher.test()
rm(RNA_sub3)
# 配对数据
xtabs(~sub3+Cases,data=RNA_sub3_paired)
# sankey数据
RNA_sub3_paired_tabs <- data.frame(Tissues=c("PT","PVTT"))
for (i in unique(RNA_sub3_paired[,"Cases"])) {
  tmp_sankey <- RNA_sub3_paired[RNA_sub3_paired[,"Cases"] == i,c("Tissues","sub3")]
  colnames(tmp_sankey)[colnames(tmp_sankey) != "Tissues"] <- i
  RNA_sub3_paired_tabs <- merge(RNA_sub3_paired_tabs,tmp_sankey,by="Tissues",all.y=T)
  rm(tmp_sankey)
};rm(i)
rownames(RNA_sub3_paired_tabs) <- RNA_sub3_paired_tabs$Tissues
RNA_sub3_paired_tabs <- RNA_sub3_paired_tabs[,-1]
RNA_sub3_paired_tabs <- as.data.frame(t(RNA_sub3_paired_tabs))
RNA_sub3_paired_tabs <- data.frame(xtabs(~PT + PVTT, data = RNA_sub3_paired_tabs))
RNA_sub3_paired_tabs <- RNA_sub3_paired_tabs[RNA_sub3_paired_tabs$Freq > 0,]
RNA_sub3_paired_tabs$PT <- paste0(RNA_sub3_paired_tabs$PT,"_T")
RNA_sub3_paired_tabs$PVTT <- paste0(RNA_sub3_paired_tabs$PVTT,"_P")
colnames(RNA_sub3_paired_tabs)[3] <- "Percent"
sankey_col <- c(sub3_col,sub3_col)
names(sankey_col) <- c("Mb_P","Ie_P","Id_P","Mb_T","Ie_T","Id_T")
RNA_sub3_paired_tabs[,"PT"] <- factor(RNA_sub3_paired_tabs[,"PT"])
RNA_sub3_paired_tabs[,"PVTT"] <- factor(RNA_sub3_paired_tabs[,"PVTT"])
factor_list <- sort(unique(c(levels(RNA_sub3_paired_tabs[,"PT"]), levels(RNA_sub3_paired_tabs[,"PVTT"]))))
sankey_col <- sankey_col[factor_list]
icolor <- paste0('d3.scaleOrdinal().domain([',paste0("'",paste(factor_list,collapse = "','"),"'"),'])',
                 '.range([',paste0("'",paste(sankey_col,collapse = "','"),"'"),'])')
num_list <- 0:(length(factor_list)-1)
levels(RNA_sub3_paired_tabs[,"PT"]) <- num_list[factor_list %in% levels(RNA_sub3_paired_tabs[,"PT"])]
levels(RNA_sub3_paired_tabs[,"PVTT"]) <- num_list[factor_list %in% levels(RNA_sub3_paired_tabs[,"PVTT"])]
RNA_sub3_paired_tabs[,"PT"] <- as.numeric(as.character(RNA_sub3_paired_tabs[,"PT"]))
RNA_sub3_paired_tabs[,"PVTT"] <- as.numeric(as.character(RNA_sub3_paired_tabs[,"PVTT"]))
Sankeynodes <- data.frame(names=c(factor_list))
sankey_p <- sankeyNetwork(Links=RNA_sub3_paired_tabs,Nodes=Sankeynodes, Source ="PT",  
                          Target = "PVTT", Value = "Percent", NodeID = "names", fontFamily="Arial",
                          fontSize = 12, nodeWidth = 30,nodePadding=3,width=200,height = 140,
                          colourScale = icolor)
saveNetwork(sankey_p,paste0(figure_dir,"4A/paired_sub_sankey.html"))
webshot(paste0(figure_dir,"4A/paired_sub_sankey.html"),
        paste0(figure_dir,"4A/paired_sub_sankey.pdf"),
        vwidth=200,vheight=140)
#save(RNA_sub3_paired_tabs, Sankeynodes, icolor, sankey_p, file = "./data/processed/Figure4/4B.Rdata")
rm(list = ls());gc()

##############
# Figure 4B
# 筛选免疫抑制基因
figure_dir <- "./results/figures/Figure4/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/10_subtypes_transition/fpkm_ifn_genes_diff_gg.Rdata")
rm(fpkm_ifn_genes, fpkm_ifn_genes_gg, tumor_over_normal_genes)
load("./data/processed/10_subtypes_transition/ifn_neg_cor_genes.Rdata")
colnames(ifn_alpha_cor) <- c("gene","ifna_rho","ifna_pval")
colnames(ifn_gamma_cor) <- c("gene","ifng_rho","ifng_pval")
ifn_alpha_gamma_cor <- merge(ifn_alpha_cor, ifn_gamma_cor, by="gene")
pdf(paste0(figure_dir,"4B.pdf"),2.5,2.5)
ggplot(ifn_alpha_gamma_cor, aes(x=ifna_rho, y=ifng_rho))+
  geom_point(aes(colour = as.character(gene %in% ifn_neg_cor_genes),
                 size = as.character(gene %in% ifn_neg_cor_genes)), show.legend = F)+
  scale_color_manual(values = c(`FALSE`="#A9A9A9", `TRUE`="#F08080"))+
  scale_size_manual(values = c(`FALSE`=0, `TRUE`=1))+
  geom_text_repel(data = subset(ifn_alpha_gamma_cor, gene %in% Id_over_other_genes), 
                  aes(label = gene), size = 3, max.overlaps = Inf) +
  xlim(-1, 1) +
  ylim(-1, 1) +
  labs(x="Interferon alpha response", y="Interferon gamma response")
dev.off()
#save(ifn_alpha_gamma_cor, ifn_neg_cor_genes, Id_over_other_genes, file = "./data/processed/Figure4/4C.Rdata")
rm(list = ls());gc()


# ========== 第一部分：4D/4E 分析（来自 Figure4 08.R） ==========
# 重命名组织类型
fpkm_ifn_genes_gg$Tissues <- gsub("NAT","N",gsub("PT","T",gsub("PVTT","P",fpkm_ifn_genes_gg$Tissues)))
fpkm_ifn_genes_gg$Tissues <- factor(fpkm_ifn_genes_gg$Tissues, levels = c("N","T","P"))

# 检查Expression的值范围
cat("Expression值范围:\n")
print(summary(fpkm_ifn_genes_gg$Expr))

# 关键：以每个基因N组的中位数为基准进行归一化（减法）
fpkm_ifn_genes_gg <- fpkm_ifn_genes_gg %>%
  group_by(Genes) %>%
  mutate(
    median_N = median(Expr[Tissues == "N"], na.rm = TRUE),
    Expr_normalized = Expr - median_N
  ) %>%
  ungroup()

# 验证归一化结果
cat("\n归一化后验证（N组的中位数应为0）:\n")
validation <- fpkm_ifn_genes_gg %>%
  filter(Tissues == "N") %>%
  group_by(Genes) %>%
  summarise(
    original_median = median(Expr, na.rm = TRUE),
    normalized_median = median(Expr_normalized, na.rm = TRUE),
    n_samples = n()
  )
print(validation)

# === 计算P/N比值并排序基因 ===
gene_ratios <- fpkm_ifn_genes_gg %>%
  group_by(Genes, Tissues) %>%
  summarise(
    median_expr = median(Expr_normalized, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  pivot_wider(
    names_from = Tissues,
    values_from = median_expr
  ) %>%
  mutate(
    log2_P_N_ratio = P - N,
    linear_P_N_ratio = 2^(log2_P_N_ratio)
  ) %>%
  arrange(desc(linear_P_N_ratio))

cat("\n基因按P/N比值排序（从高到低）:\n")
print(gene_ratios)

gene_order <- gene_ratios$Genes
fpkm_ifn_genes_gg$Genes <- factor(fpkm_ifn_genes_gg$Genes, levels = gene_order)

# 重新计算统计检验（基于归一化后的数据）
fpkm_ifn_genes_stat <- data.frame()
for (i in unique(fpkm_ifn_genes_gg$Genes)) {
  tmp_df <- subset(fpkm_ifn_genes_gg, Genes == i)
  tmp_res <- compare_means(Expr_normalized ~ Tissues, data = tmp_df, method = "wilcox.test")
  tmp_res <- as.data.frame(tmp_res)
  tmp_res <- subset(tmp_res, group1 == 'N' | group2 == 'N')
  tmp_res$Genes <- i
  tmp_res <- tmp_res[,c("Genes","group1","group2","p.format")]
  colnames(tmp_res) <- c("Genes","group1","group2","pval")
  tmp_res$pval <- gsub("<","",tmp_res$pval)
  tmp_res$pval <- as.numeric(tmp_res$pval)
  fpkm_ifn_genes_stat <- rbind(fpkm_ifn_genes_stat, tmp_res)
  rm(tmp_df, tmp_res)
};rm(i)

colnames(fpkm_ifn_genes_stat) <- c("Genes","group1","Tissues","pval")
fpkm_ifn_genes_stat <- fpkm_ifn_genes_stat[,c("Genes","Tissues","pval")]
fpkm_ifn_genes_stat$pval2 <- -log10(fpkm_ifn_genes_stat$pval)

fpkm_ifn_genes_gg <- merge(fpkm_ifn_genes_gg, fpkm_ifn_genes_stat, all.x=T, by=c("Genes","Tissues"))

# ==================== 热图版本 ====================
heatmap_data <- fpkm_ifn_genes_gg %>%
  group_by(Genes, Tissues) %>%
  summarise(
    median_expr = median(Expr_normalized, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  pivot_wider(
    names_from = Tissues,
    values_from = median_expr
  ) %>%
  mutate(Genes = factor(Genes, levels = gene_order)) %>%
  arrange(Genes) %>%
  as.data.frame()

heatmap_matrix <- as.matrix(heatmap_data[, c("N", "T", "P")])
rownames(heatmap_matrix) <- heatmap_data$Genes

sig_matrix <- matrix("", nrow = nrow(heatmap_matrix), ncol = ncol(heatmap_matrix))
rownames(sig_matrix) <- rownames(heatmap_matrix)
colnames(sig_matrix) <- colnames(heatmap_matrix)

for (gene in rownames(heatmap_matrix)) {
  for (tissue in c("T", "P")) {
    pval <- fpkm_ifn_genes_stat %>%
      filter(Genes == gene & Tissues == tissue) %>%
      pull(pval)
    
    if (length(pval) > 0 && !is.na(pval)) {
      if (pval < 0.05) {
        sig_matrix[gene, tissue] <- "*"
      }
    }
  }
}

color_palette <- colorRampPalette(rev(brewer.pal(9, "RdBu")))(255)
heatmap_matrix_t <- t(heatmap_matrix)
sig_matrix_t <- t(sig_matrix)

# 绘制热图
pdf(paste0(figure_dir, "4C_heatmap_horizontal_sorted_log.pdf"), 16, 4)
pheatmap(heatmap_matrix_t,
         show_colnames = TRUE,
         show_rownames = TRUE,
         cluster_cols = FALSE,
         cluster_rows = FALSE,
         col = color_palette,
         display_numbers = sig_matrix_t,
         number_color = "black",
         fontsize = 12,
         fontsize_row = 12,
         fontsize_col = 11,
         cellwidth = 15,
         cellheight = 15,
         main = paste("Gene expression heatmap\nSorted by P/N ratio (Highest:", 
                      gene_ratios$Genes[1], "=", round(gene_ratios$linear_P_N_ratio[1], 2), ")"),
         angle_col = 45,
         gaps_row = NULL,
         gaps_col = NULL,
         border_color = "gray60",
         na_col = "white")
dev.off()

# ==================== ggplot2 绘制横版热图 ====================
pdf(paste0(figure_dir, "4C_heatmap_ggplot2_horizontal_sorted_log.pdf"), 16, 4)
heatmap_data_t <- as.data.frame(heatmap_matrix_t)
heatmap_data_t$Tissue <- rownames(heatmap_data_t)

heatmap_data_long_t <- heatmap_data_t %>%
  pivot_longer(cols = -Tissue, names_to = "Genes", values_to = "Expression") %>%
  mutate(Tissue = factor(Tissue, levels = c("N", "T", "P")),
         Genes = factor(Genes, levels = gene_order))

sig_data_t <- as.data.frame(sig_matrix_t)
sig_data_t$Tissue <- rownames(sig_data_t)

sig_data_long_t <- sig_data_t %>%
  pivot_longer(cols = -Tissue, names_to = "Genes", values_to = "Significance") %>%
  mutate(Tissue = factor(Tissue, levels = c("N", "T", "P")),
         Genes = factor(Genes, levels = gene_order))

heatmap_plot_data_t <- heatmap_data_long_t %>%
  left_join(sig_data_long_t, by = c("Tissue", "Genes"))

expr_range <- range(heatmap_plot_data_t$Expression, na.rm = TRUE)
max_abs <- max(abs(expr_range))

print(
  ggplot(heatmap_plot_data_t, aes(x = Genes, y = Tissue, fill = Expression)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = Significance), color = "black", size = 6, vjust = 0.8) +
    scale_fill_gradientn(colors = rev(brewer.pal(9, "RdBu")),
                         limits = c(-max_abs, max_abs),
                         name = "Expression\n(relative to N)") +
    labs(title = paste("Gene expression heatmap\nSorted by P/N ratio (Highest:", 
                       gene_ratios$Genes[1], "=", round(gene_ratios$linear_P_N_ratio[1], 2), ")"),
         x = NULL, y = NULL) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(size = 11, angle = 45, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 12),
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.position = "right",
      panel.grid = element_blank(),
      aspect.ratio = nrow(heatmap_matrix_t) / ncol(heatmap_matrix_t) * 0.5
    ) +
    scale_x_discrete(position = "bottom") +
    scale_y_discrete(limits = rev(levels(heatmap_plot_data_t$Tissue)))
)
dev.off()

# ==================== 方法3：使用pheatmap不转置 ====================
pdf(paste0(figure_dir, "4C_heatmap_alternative_sorted_log.pdf"), 14, 6)
pheatmap(heatmap_matrix,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         col = colorRampPalette(rev(brewer.pal(9, "RdBu")))(255),
         display_numbers = sig_matrix,
         number_color = "black",
         fontsize = 12,
         fontsize_row = 11,
         fontsize_col = 12,
         cellwidth = 30,
         cellheight = 11,
         main = paste("Gene expression heatmap\nSorted by P/N ratio (Highest:", 
                      gene_ratios$Genes[1], "=", round(gene_ratios$linear_P_N_ratio[1], 2), ")"),
         angle_col = 0,
         border_color = "gray60")
dev.off()

# 保存数据
write.csv(gene_ratios, paste0(figure_dir, "gene_P_N_ratios.csv"), row.names = FALSE)
write.csv(heatmap_matrix, paste0(figure_dir, "heatmap_expression_matrix.csv"), row.names = TRUE)
write.csv(sig_matrix, paste0(figure_dir, "heatmap_significance_matrix.csv"), row.names = TRUE)

# ========== 4D图部分 ==========
if(!exists("tumor_over_normal_genes")) {
  tumor_over_normal_genes <- unique(fpkm_ifn_genes_gg$Genes)
}
if(!exists("sub3_col")) {
  sub3_col <- c("Mb" = "#1f77b4", "Id" = "#ff7f0e", "Ie" = "#2ca02c")
}

tumor_data <- subset(fpkm_ifn_genes_gg, sub3 %in% c("Mb", "Id", "Ie"))
tumor_data <- tumor_data %>%
  group_by(Genes) %>%
  mutate(
    median_Mb = median(Expr[sub3 == "Mb"], na.rm = TRUE),
    Expr_normalized = Expr - median_Mb
  ) %>%
  ungroup()

tumor_subset <- subset(tumor_data, Genes %in% tumor_over_normal_genes)

gene_ratios_Ie_Id <- tumor_subset %>%
  filter(sub3 %in% c("Id", "Ie")) %>%
  group_by(Genes, sub3) %>%
  summarise(
    median_expr = median(Expr_normalized, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  pivot_wider(
    names_from = sub3,
    values_from = median_expr
  ) %>%
  mutate(
    log2_Ie_Id_ratio = Ie - Id,
    linear_Ie_Id_ratio = 2^(log2_Ie_Id_ratio)
  ) %>%
  arrange(linear_Ie_Id_ratio)

gene_order_Ie_Id <- gene_ratios_Ie_Id$Genes
tumor_subset$Genes <- factor(tumor_subset$Genes, levels = gene_order_Ie_Id)
tumor_over_normal_genes <- gene_order_Ie_Id

write.csv(gene_ratios_Ie_Id, paste0(figure_dir, "gene_Ie_Id_ratios.csv"), row.names = FALSE)

# 绘制 4E 箱线图
pdf(paste0(figure_dir, "4D_stars_normalized_sorted_log.pdf"), 9, 2.5)
print(
  ggplot(tumor_subset, aes(x = sub3, y = Expr_normalized)) +
    geom_boxplot(aes(fill = sub3), show.legend = F) +
    labs(x = NULL, y = "log2 Expression (relative to Mb median)",
         title = paste("Genes sorted by Ie/Id ratio (Lowest:", 
                       gene_ratios_Ie_Id$Genes[1], "=", round(gene_ratios_Ie_Id$linear_Ie_Id_ratio[1], 2), ")")) +
    scale_fill_manual(values = sub3_col) +
    stat_compare_means(comparisons = list(c("Mb", "Ie"), c("Id", "Ie"), c("Mb", "Id")), label = "p.signif") +
    facet_grid(. ~ Genes) +
    theme_classic() +
    theme(
      axis.text.x = element_text(size = 10, angle = 0, hjust = 0.5),
      axis.text.y = element_text(size = 9),
      axis.title.y = element_text(size = 11),
      strip.text = element_text(size = 10, face = "bold"),
      plot.title = element_text(size = 12, hjust = 0.5, margin = margin(b = 10)),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(size = 0.5, color = "black"),
      strip.background = element_rect(fill = "gray95", color = NA)
    )
)
dev.off()

pdf(paste0(figure_dir, "4D_stars_normalized_sorted_notitle_log.pdf"), 9, 2.5)
print(
  ggplot(tumor_subset, aes(x = sub3, y = Expr_normalized)) +
    geom_boxplot(aes(fill = sub3), show.legend = F) +
    labs(x = NULL, y = "log2 Expression (relative to Mb median)") +
    scale_fill_manual(values = sub3_col) +
    stat_compare_means(comparisons = list(c("Mb", "Ie"), c("Id", "Ie"), c("Mb", "Id")), label = "p.signif") +
    facet_grid(. ~ Genes) +
    theme_classic() +
    theme(
      axis.text.x = element_text(size = 10, angle = 0, hjust = 0.5),
      axis.text.y = element_text(size = 9),
      axis.title.y = element_text(size = 11),
      strip.text = element_text(size = 10, face = "bold"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(size = 0.5, color = "black"),
      strip.background = element_rect(fill = "gray95", color = NA)
    )
)
dev.off()

rm(list = ls());gc()

# ========== 第二部分：重复的 4D/4E 分析（来自 Figure4 08.R） ==========
figure_dir <- "./results/figures/Figure4/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/10_subtypes_transition/fpkm_ifn_genes_diff_gg.Rdata")

fpkm_ifn_genes_gg$Tissues <- gsub("NAT","N",gsub("PT","T",gsub("PVTT","P",fpkm_ifn_genes_gg$Tissues)))
fpkm_ifn_genes_gg$Tissues <- factor(fpkm_ifn_genes_gg$Tissues, levels = c("N","T","P"))
fpkm_ifn_genes_stat <- data.frame()
for (i in unique(fpkm_ifn_genes_gg$Genes)) {
  tmp_df <- subset(fpkm_ifn_genes_gg, Genes == i)
  tmp_res <- compare_means(Expr ~ Tissues, data = tmp_df, method = "wilcox.test")
  tmp_res <- as.data.frame(tmp_res)
  tmp_res <- subset(tmp_res, group1 == 'N' | group2 == 'N')
  tmp_res$Genes <- i
  tmp_res <- tmp_res[,c("Genes","group1","group2","p.format")]
  colnames(tmp_res) <- c("Genes","group1","group2","pval")
  tmp_res$pval <- gsub("<","",tmp_res$pval)
  tmp_res$pval <- as.numeric(tmp_res$pval)
  fpkm_ifn_genes_stat <- rbind(fpkm_ifn_genes_stat, tmp_res)
  rm(tmp_df, tmp_res)
};rm(i)
colnames(fpkm_ifn_genes_stat) <- c("Genes","group1","Tissues","pval")
fpkm_ifn_genes_stat <- fpkm_ifn_genes_stat[,c("Genes","Tissues","pval")]
fpkm_ifn_genes_stat$pval2 <- -log10(fpkm_ifn_genes_stat$pval)
fpkm_ifn_genes_gg <- merge(fpkm_ifn_genes_gg, fpkm_ifn_genes_stat, all.x=T, by=c("Genes","Tissues"))

pdf(paste0(figure_dir,"4D.pdf"),18,3)
print(
  ggplot(fpkm_ifn_genes_gg, aes(x=Tissues, y=Expr))+
    geom_boxplot(aes(fill = pval2, colour = as.character(pval2 > (-log10(0.05)))))+
    labs(x=NULL, y="Expression", fill="-log10(p) of PT/PVTT vs NAT")+
    scale_color_manual(values = c(`FALSE`="#A9A9A9", `TRUE`="#F08080"))+
    facet_grid(. ~ Genes)
)
dev.off()

pdf(paste0(figure_dir,"4E.pdf"),9,2.5)
print(
  ggplot(subset(fpkm_ifn_genes_gg, (Genes %in% tumor_over_normal_genes) & (Tissues != "N")), aes(x=sub3, y=Expr))+
    geom_boxplot(aes(fill=sub3), show.legend = F)+
    labs(x=NULL, y="Expression")+
    scale_fill_manual(values = sub3_col)+
    stat_compare_means(comparisons = list(c("Mb","Ie"),c("Id","Ie"),c("Mb","Id")))+
    facet_grid(. ~ Genes)
)
dev.off()

rm(list = ls());gc()

# ========== 第三部分：4E 热图 ==========
figure_dir <- "./results/figures/Figure4/"
load("./data/processed/my_colors.Rdata")
load("./data/processed/10_subtypes_transition/Me2Pf_degs_gsva_cor_ls.Rdata")

Me2Pf_degs_gsva_corr <- Me2Pf_degs_gsva_cor_ls$corr
rownames(Me2Pf_degs_gsva_corr) <- tolower(gsub("_", " ", gsub("HALLMARK_", "", rownames(Me2Pf_degs_gsva_corr))))
Me2Pf_degs_gsva_corr <- as.data.frame(t(Me2Pf_degs_gsva_corr))

pdf(paste0(figure_dir, "4E.pdf"),15,6)
pheatmap(Me2Pf_degs_gsva_corr, 
         show_colnames = T, cluster_cols = T, cluster_rows = T,
         col = colorRampPalette(rev(brewer.pal(9,"RdBu")))(255),
         fontsize=12,fontsize_row=11,cellwidth=13,cellheight=11)
dev.off()

rm(list = ls());gc()

# ========== 第四部分：4G 及 4E_4F 相关性图 + 并入 Figure4 10.R 的绘图逻辑 ==========
figure_dir <- "./results/figures/Figure4/"
load("./data/processed/my_colors.Rdata")
load(file = "./data/processed/10_subtypes_transition/Me2Pf_degs_tme_therapy_cor.Rdata")

# ----- 并入 Figure4 10.R: 4F_G_couple 柱状图 -----
# 获取MHC数据
AHCC_MHC_cor <- Me2Pf_degs_tme_therapy_cor$MHC
AHCC_MHC_cor$gene <- rownames(AHCC_MHC_cor)

# 筛选high_gene
high_gene <- c("SREBF2","CNOT11","TRIM24","PAK4","SNRPE","DHX30","DIPK1B","FOXP4")

# 从两个数据集中提取数据
app_data <- Me2Pf_degs_IATB_gg %>%
  filter(Genes %in% high_gene) %>%
  select(Genes, APP)

mhc_data <- AHCC_MHC_cor %>%
  filter(gene %in% high_gene) %>%
  select(gene, MHCI, Proteasome, MHCII)

# 合并数据
combined_data <- merge(app_data, mhc_data, by.x = "Genes", by.y = "gene")

# --- 第一段 (来自 Figure4 10.R 上半部分) ---
combined_data_1 <- combined_data %>% arrange(APP)
combined_data_1$Genes <- factor(combined_data_1$Genes, levels = combined_data_1$Genes)
combined_long_1 <- combined_data_1 %>% 
  pivot_longer(cols = c(APP, MHCI, Proteasome, MHCII), names_to = "Category", values_to = "Correlation")
combined_long_1$Category <- factor(combined_long_1$Category, levels = c("APP", "MHCI", "Proteasome", "MHCII"))

colors <- c("APP" = "#F08080", "MHCI" = ext3_col[1], "Proteasome" = ext3_col[3], "MHCII" = ext3_col[2])

pdf(paste0(figure_dir, "4F_G_couple_horizontal.pdf"), 10, 4)
print(
  ggplot(combined_long_1, aes(x = Genes, y = Correlation, fill = Category)) +
    geom_col(width = 0.7, position = position_dodge(width = 0.8)) +
    labs(x = NULL, y = "Spearman's correlation", fill = "Category") +
    scale_fill_manual(values = colors) +
    scale_y_reverse() +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      axis.text.y = element_text(size = 9),
      axis.title.y = element_text(size = 10),
      legend.position = "bottom",
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank()
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5)
)
dev.off()
save(combined_long_1, file = paste0(figure_dir, "4F_G_couple_data.Rdata"))

# --- 第二段 (来自 Figure4 10.R 下半部分) ---
combined_data_2 <- combined_data %>% arrange(APP)
combined_data_2$Genes <- factor(combined_data_2$Genes, levels = rev(combined_data_2$Genes))
combined_long_2 <- combined_data_2 %>% 
  pivot_longer(cols = c(APP, MHCI, Proteasome, MHCII), names_to = "Category", values_to = "Correlation")
combined_long_2$Category <- factor(combined_long_2$Category, levels = c("MHCII", "Proteasome", "MHCI", "APP"))

pdf(paste0(figure_dir, "4F_horizontal.pdf"), 12, 5)
print(
  ggplot(combined_long_2, aes(x = Correlation, y = Genes, fill = Category)) +
    geom_col(width = 0.7, position = position_dodge(width = 0.9)) +
    labs(x = "Spearman's correlation", y = "Genes", fill = "Category") +
    scale_fill_manual(values = colors) +
    theme_classic() +
    theme(
      axis.text.y = element_text(size = 12, face = "bold", hjust = 1, margin = margin(r = 10)),
      axis.text.x = element_text(size = 10),
      axis.title.x = element_text(size = 12, margin = margin(t = 10)),
      axis.title.y = element_text(size = 12, margin = margin(r = 15)),
      legend.position = "bottom",
      legend.title = element_text(size = 11),
      legend.text = element_text(size = 10),
      legend.key.size = unit(0.6, "cm"),
      panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3),
      panel.grid.minor.x = element_blank(),
      plot.margin = margin(15, 15, 15, 15)
    ) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5) +
    scale_x_continuous(expand = expansion(mult = c(0.1, 0.1)), breaks = scales::pretty_breaks(n = 8)) +
    geom_blank(aes(x = 0))
)
dev.off()
save(combined_long_2, file = paste0(figure_dir, "4F_G_couple_data_revised.Rdata"))

# ----- 继续 4E_4F 相关性图 (来自 Figure4 08.R 结尾) -----
# estimate
AHCC_estimate_cor <- Me2Pf_degs_tme_therapy_cor$estimate
AHCC_estimate_cor$gene <- rownames(AHCC_estimate_cor)
pdf(paste0(figure_dir,"4E_4F/AHCC_estimate_cor.pdf"),4,4)
print(
  ggplot(AHCC_estimate_cor, aes(x=StromalScore, y=ImmuneScore))+
    geom_point(col="gray60")+
    geom_point(data=subset(AHCC_estimate_cor, StromalScore > 0.2 & ImmuneScore > 0.2), col="#6495ED")+
    geom_point(data=subset(AHCC_estimate_cor, StromalScore < -0.2 & ImmuneScore < -0.2), col="#F08080")+
    geom_text_repel(aes(label=gene))
)
dev.off()

# xcell
AHCC_xcell_cor <- Me2Pf_degs_tme_therapy_cor$xcell$corr
xcell_bk <- c(seq(-(ceiling(max(abs(AHCC_xcell_cor))*10)*0.1),-0.01,by=0.005),seq(0,ceiling(max(abs(AHCC_xcell_cor))*10)*0.1,by=0.005))
pdf(paste0(figure_dir,"4E_4F/AHCC_xcell_cor.pdf"),10,9)
pheatmap(AHCC_xcell_cor, scale = "none",
         border_color = "white",
         color = c(colorRampPalette(colors = c(brewer.pal(9,"RdBu")[9],"white"))(length(xcell_bk)/2),
                   colorRampPalette(colors = c("white",brewer.pal(9,"RdBu")[1]))(length(xcell_bk)/2)),
         legend_breaks=seq(min(xcell_bk),max(xcell_bk),max(xcell_bk)),breaks=xcell_bk,
         fontsize=11,fontsize_row=11,cellwidth=11,cellheight=11,fontsize_number = 13)
dev.off()

# IATB - 简化版本
AHCC_IATB_cor <- Me2Pf_degs_tme_therapy_cor$IATB
min_val <- min(AHCC_IATB_cor)
max_val <- 0  
n_breaks <- 100
IATB_bk <- seq(min_val, max_val, length.out = n_breaks)
blue_colors <- c("#08306B", "#2171B5", "#6BAED6", "#BDD7E7")
blue_palette <- colorRampPalette(blue_colors)(n_breaks - 1)

pdf(paste0(figure_dir, "4E_4F/AHCC_IATB_cor.pdf"), 3, 3)
pheatmap(AHCC_IATB_cor[c(high_gene), c("APP", "BCR", "TCR", "ICP")], 
         scale = "none",
         border_color = "white", 
         cluster_rows = F, 
         cluster_cols = F,
         color = blue_palette,
         breaks = IATB_bk,
         legend_breaks = c(-0.5, 0), 
         fontsize = 11,
         fontsize_row = 11,
         cellwidth = 11,
         cellheight = 11,
         fontsize_number = 13)
dev.off()

# MHC
AHCC_MHC_cor <- Me2Pf_degs_tme_therapy_cor$MHC
AHCC_MHC_cor$gene <- rownames(AHCC_MHC_cor)
AHCC_MHC_cor$idx <- rowSums(AHCC_MHC_cor[,c("Proteasome","MHCI","MHCII")])
AHCC_MHC_cor <- AHCC_MHC_cor[order(AHCC_MHC_cor$idx, decreasing = T),]
AHCC_MHC_cor$gene <- factor(AHCC_MHC_cor$gene, levels = AHCC_MHC_cor$gene)
AHCC_MHC_cor <- AHCC_MHC_cor[,c("gene","Proteasome","MHCI","MHCII")]
AHCC_MHC_cor <- gather(AHCC_MHC_cor, key="term", value="corr", -gene)

pdf(paste0(figure_dir,"4E_4F/AHCC_MHC_cor.pdf"),4,2.7)
print(
  ggplot(data=subset(AHCC_MHC_cor, gene %in% c(high_gene)),
         aes(x=gene,weight=corr,fill=term))+
    labs(y="spearman' correlation",x=NULL,fill="APP")+
    geom_bar(position = "stack", width = 0.7)+
    geom_hline(yintercept = 0, lty=4, col="black")+
    scale_fill_manual(values=c(MHCI=ext3_col[1], MHCII=ext3_col[2], Proteasome=ext3_col[3]))+
    coord_flip()+
    theme(axis.text.x = element_text(angle = 90))
)
dev.off()

# therapy response
AHCC_TR_cor <- Me2Pf_degs_tme_therapy_cor$therapy
AHCC_TR_cor$gene <- rownames(AHCC_TR_cor)
pdf(paste0(figure_dir,"4E_4F/AHCC_TR_cor.pdf"),4,4)
print(
  ggplot(AHCC_TR_cor, aes(x=Teff, y=ABRS))+
    geom_point(aes(col=CD274))+
    geom_text_repel(aes(label=gene))+
    scale_colour_gradient2(low = brewer.pal(9,"RdBu")[1],mid = "gray80",high = brewer.pal(9,"RdBu")[9],midpoint = 0)
)
dev.off()

## 保存最终列表
Me2Pf_degs_tme_therapy_cor_ls <- list(gene=list(high=high_gene),
                                      estimate=AHCC_estimate_cor,
                                      xcell=list(mtx=AHCC_xcell_cor,bk=xcell_bk),
                                      IATB=list(mtx=AHCC_IATB_cor,bk=IATB_bk),
                                      MHC=AHCC_MHC_cor,
                                      therapy=AHCC_TR_cor)
# save(Me2Pf_degs_tme_therapy_cor_ls, file = "./data/processed/Figure4/4E_4F.Rdata")
rm(list = ls());gc()

# Figure 4I
# DIPK1B+cells数量与患者生存的相关性
figure_dir <- "./results/figures/Figure4/"
DIPK1B_cells_OS <- read.xlsx("./results/figures/Figure4/4I/FAM69B OS  TA correlation.xlsx")
DIPK1B_cells_OS_cor <- cor.test(DIPK1B_cells_OS$`OS(days)`, DIPK1B_cells_OS$`DIPK1B+cells`, method = "pearson")
pdf(paste0(figure_dir,"4I/DIPK1B_cells_OS.pdf"),2.5,2.3)
ggplot(DIPK1B_cells_OS, aes(x=`DIPK1B+cells`, y=`OS(days)`))+
  labs(x="Number of DIPK1B+ cells", y="OS (days)")+
  geom_point(size=1)+
  geom_smooth(formula = 'y ~ x', method = "lm", se=FALSE)+
  annotate(geom="text", x=25, y=350, size=5, 
           label=paste0("Pearson's correlation",";",
                        "n=",nrow(DIPK1B_cells_OS),";",
                        "p=",signif(DIPK1B_cells_OS_cor$p.value, digits = 2),";",
                        "cor=",signif(DIPK1B_cells_OS_cor$estimate, digits = 2)))
dev.off()
rm(list = ls());gc()