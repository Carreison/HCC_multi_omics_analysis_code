 
# 突变对肿瘤状态的调控
# 转录翻译过程对肿瘤状态的调控

rm(list = ls())
set.seed(123)
source("./06_config/project_config.R")
setwd(PROJECT_ROOT)
library(openxlsx)
library(stringr)
library(maftools)
library(DESeq2)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(venn)
library(clusterProfiler)
library(org.Hs.eg.db)

########################################
########################################
# 驱动突变TP53/CTNNB1对肿瘤状态的调控
load("./data/processed/04_mutational_signature/driver_mutation_vaf.Rdata")
load("./data/processed/07_omics_integration/omics_mutant_degs.Rdata")
#
driver_to_states <- data.frame()
for (i in c('RNA','protein','phosphosite')) {
  for (j in c('Tumor','PVTT')) {
    for (k in c('TP53','CTNNB1')) {
      if(i == 'phosphosite'){
        tmp_df <- omics_mutant_degs[[i]][[j]][[k]]$ksea$scores %>% subset(m>5 & FDR < 0.05)
        tmp_df <- tmp_df[,c('Kinase.Gene','z.score','p.value')]
        colnames(tmp_df) <- c('EnrichedTerm','Score','pvalue')
      }else{
        tmp_df <- omics_mutant_degs[[i]][[j]][[k]]$gsea@result
        tmp_df <- tmp_df[,c('ID','NES','pvalue')]
        colnames(tmp_df) <- c('EnrichedTerm','Score','pvalue')
      }
      if(nrow(tmp_df) > 0){
        tmp_df$Data <- i
        tmp_df$Tissues <- j
        tmp_df$Driver <- k
        driver_to_states <- rbind(driver_to_states, tmp_df)
      }
      rm(tmp_df)
    };rm(k)
  };rm(j)
};rm(i)
driver_to_states$EnrichedTerm <- gsub('HALLMARK_','',driver_to_states$EnrichedTerm)
driver_to_states$EnrichedTerm <- gsub('_',' ',driver_to_states$EnrichedTerm)
driver_to_states[driver_to_states$Data != 'phosphosite','EnrichedTerm'] <- 
  str_to_title(tolower(driver_to_states[driver_to_states$Data != 'phosphosite','EnrichedTerm'] ))
driver_to_states$EnrichedTerm <- factor(driver_to_states$EnrichedTerm, 
                                        levels = driver_to_states$EnrichedTerm[c(24,15,13,48,1,5,2,27,3,6,7,8,20,29,52:57,61,62,22,45,42,18,37,40,43,9,39,47,51,28)])
rownames(driver_to_states) <- 1:nrow(driver_to_states)
driver_to_states$Data <- factor(driver_to_states$Data, levels = c('RNA','protein','phosphosite'))
driver_to_states$Tissues <- factor(driver_to_states$Tissues, levels = c("PVTT","Tumor"))
driver_to_states$Driver <- factor(driver_to_states$Driver, levels = c('TP53',"CTNNB1"))
cls <- c('Immunity','Metabolism','Proliferation','Other')
driver_to_states$term_cls <- cls[c(2,2,3,4,2,3,3,3,4,3,3,3,1,4,1,4,1,4,2,3,
                                   4,4,3,1,1,2,2,4,3,2,2,2,3,3,3,3,4,1,4,4,
                                   4,4,4,1,4,1,4,1,4,1,4,3,3,3,3,3,3,3,3,3,3,3)]
driver_to_states$term_cls <- factor(driver_to_states$term_cls, levels = cls)
ggplot(driver_to_states, aes(x=Data, y=Driver))+
  geom_point(aes(col=Score))+
  facet_grid(Driver+Tissues~EnrichedTerm, scales = "free")+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
# 突变分布
driver_samples <- driver_mutation_vaf[,c("Hugo_Symbol","Tissues","Cases")]
colnames(driver_samples) <- c('Driver','Tissues','Cases')
driver_samples <- subset(driver_samples,Driver %in% c('TP53','CTNNB1'))
driver_samples$Driver <- factor(driver_samples$Driver, levels = c('CTNNB1','TP53'))
driver_samples <- driver_samples[order(driver_samples$Driver, decreasing = T),]
driver_samples$Cases <- factor(driver_samples$Cases, levels = c('33','34','56','58','60','62','66','73','54','74','53','7','68'))
ggplot(driver_samples, aes(x=Tissues, y=Driver))+
  geom_point()+
  facet_grid(.~Cases, scales = "free")+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
##
#save(driver_to_states, driver_samples, file = './data/processed/14_omics_states_regulation/driver_to_states.Rdata')
rm(list = ls());gc()

# 转录翻译过程对肿瘤状态的调控
load("./data/processed/03_states_regulation/Expr_correlation.Rdata")
# 表达相关性
RNA_protein_cor_gg <- rbind(data.frame(Expr_correlation$RNA_protein$NAT,Tissues='NAT'),
                         data.frame(Expr_correlation$RNA_protein$Tumor,Tissues='Tumor'),
                         data.frame(Expr_correlation$RNA_protein$PVTT,Tissues='PVTT'))
RNA_protein_cor_gg$Tissues <- factor(RNA_protein_cor_gg$Tissues, levels = c("NAT","Tumor","PVTT"))
# 修饰相关性
protein_phosp_cor_gg <- rbind(data.frame(Expr_correlation$protein_phosphoprotein$NAT,Tissues='NAT'),
                         data.frame(Expr_correlation$protein_phosphoprotein$Tumor,Tissues='Tumor'),
                         data.frame(Expr_correlation$protein_phosphoprotein$PVTT,Tissues='PVTT'))
protein_phosp_cor_gg$Tissues <- factor(protein_phosp_cor_gg$Tissues, levels = c("NAT","Tumor","PVTT"))
## plotting
ggplot(protein_phosp_cor_gg, aes(x=rho, group=Tissues))+
  geom_density(aes(fill=Tissues))
####
# 高相关性的基因存在较大差异
venn(x=list(NAT=subset(Expr_correlation$RNA_protein$NAT, rho > 0.5)$genes, 
            Tumor=subset(Expr_correlation$RNA_protein$Tumor, rho > 0.5)$genes, 
            PVTT=subset(Expr_correlation$RNA_protein$PVTT, rho > 0.5)$genes))
# 合并
all(Expr_correlation$RNA_protein$NAT$genes == Expr_correlation$RNA_protein$PVTT$genes)
all(Expr_correlation$RNA_protein$Tumor$genes == Expr_correlation$RNA_protein$PVTT$genes)
RNA_protein_cor <- data.frame(genes=Expr_correlation$RNA_protein$NAT$genes, 
                              NAT=Expr_correlation$RNA_protein$NAT$rho,
                              Tumor=Expr_correlation$RNA_protein$Tumor$rho,
                              PVTT=Expr_correlation$RNA_protein$PVTT$rho)
gene_ids <- bitr(RNA_protein_cor$genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb='org.Hs.eg.db')
colnames(gene_ids)[1] <- 'genes'
gene_ids[duplicated(gene_ids$genes),'genes']
gene_ids[gene_ids$genes %in% gene_ids[duplicated(gene_ids$genes),'genes'],] # HBD:3045,MEMO1:51072
gene_ids <- gene_ids[!(gene_ids$ENTREZID %in% c('100187828','7795')),]
RNA_protein_cor <- merge(gene_ids, RNA_protein_cor, by='genes')
RNA_protein_cor[duplicated(RNA_protein_cor$genes),]
rm(gene_ids)
# GO
RNA_protein_cor05_go <- list()
for (i in c("NAT","Tumor","PVTT")) {
  tmp_df <- RNA_protein_cor[RNA_protein_cor[,i] > 0.5,]
  for (j in setdiff(c("NAT","Tumor","PVTT"), i)) {
    tmp_df <- tmp_df[tmp_df[,j] < 0.5,]
  };rm(j)
  tmp_go <- enrichGO(
    gene=tmp_df$ENTREZID,
    OrgDb='org.Hs.eg.db',
    keyType = "ENTREZID",
    ont = "BP",
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.2,
    minGSSize = 10,
    maxGSSize = 500,
    readable = TRUE,
    pool = FALSE
  )
  tmp_go <- as.data.frame(tmp_go)
  RNA_protein_cor05_go[['dt']][[i]] <- tmp_df
  RNA_protein_cor05_go[['go']][[i]] <- tmp_go
  rm(tmp_df, tmp_go)
};rm(i)
# PT和PVTT富集通路的差异
RNA_protein_cor05_go$go$Tumor[1:10,'Description']
RNA_protein_cor05_go$go$PVTT[1:10,'Description']
# 线粒体呼吸相关的通路在PVTT中翻译相关性更高
hallmark <- read.gmt("./data/references/h.all.v7.5.1.symbols.gmt")
RNA_protein_cor_oxphos <- subset(RNA_protein_cor, genes %in% subset(hallmark, term == "HALLMARK_OXIDATIVE_PHOSPHORYLATION")$gene)
boxplot(RNA_protein_cor_oxphos$NAT, RNA_protein_cor_oxphos$Tumor, RNA_protein_cor_oxphos$PVTT)
wilcox.test(RNA_protein_cor_oxphos$Tumor, RNA_protein_cor_oxphos$PVTT, paired = T)
median(RNA_protein_cor_oxphos$PVTT)
sum(Expr_correlation$protein_phosphoprotein$PVTT$genes %in% RNA_protein_cor_oxphos$genes)
# OXPHOS在RNA和蛋白中NAT/PT/PVTT的变化
load("./data/processed/07_omics_integration/mutation_driver_expr_gsva.Rdata")
protein_gsva <- mutation_driver_expr_gsva$gsva$protein
phosp_gsva <- mutation_driver_expr_gsva$gsva$phosphoprotein
RNA_gsva <- mutation_driver_expr_gsva$gsva$RNA
RNA_gsva <- subset(RNA_gsva, Cases %in% names(which(table(Cases) == 3)))
RNA_gsva <- RNA_gsva[RNA_gsva$Cases %in% protein_gsva$Cases,]
ggplot(RNA_gsva, aes(x=Tissues, y=HALLMARK_OXIDATIVE_PHOSPHORYLATION))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c('NAT','Tumor'),c('NAT','PVTT'),c('Tumor','PVTT')))
oxphos_gsva <- rbind(data.frame(RNA_gsva[,c("Samples","Tissues","Cases","HALLMARK_OXIDATIVE_PHOSPHORYLATION")], Data="RNA"),
                     data.frame(protein_gsva[,c("Samples","Tissues","Cases","HALLMARK_OXIDATIVE_PHOSPHORYLATION")], Data="Protein"),
                     data.frame(phosp_gsva[,c("Samples","Tissues","Cases","HALLMARK_OXIDATIVE_PHOSPHORYLATION")], Data="Phosphoprotein"))
colnames(oxphos_gsva)[4] <- "OXPHOS"
oxphos_gsva$Tissues <- factor(oxphos_gsva$Tissues, levels = c("NAT","Tumor","PVTT"))
oxphos_gsva$Data <- factor(oxphos_gsva$Data, levels = c("RNA","Protein","Phosphoprotein"))
ggplot(oxphos_gsva, aes(x=Tissues, y=OXPHOS))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c('NAT','Tumor'),c('NAT','PVTT'),c('Tumor','PVTT')))+
  facet_grid(Data ~ ., scale="free")
rm(protein_gsva, phosp_gsva, RNA_gsva, mutation_driver_expr_gsva, hallmark)
##
#save(oxphos_gsva, RNA_protein_cor_oxphos, RNA_protein_cor05_go, RNA_protein_cor, RNA_protein_cor_gg, protein_phosp_cor_gg, file = "./data/processed/14_omics_states_regulation/Expr_cor_states.Rdata")
rm(list = ls());gc()
##########

# 蛋白合成与降解相关通路与RNA-protein相关性的关系
# 03_states_regulation.R中有相关分析
load("./data/processed/03_states_regulation/LQ_TT_Exp_cor.Rdata")
LQ_TT_Exp_cor_sp <- data.frame()
for (i in names(LQ_TT_Exp_cor)) {
  tmp_df <- LQ_TT_Exp_cor[[i]]
  for (j in names(tmp_df)) {
    tmp_dt <- tmp_df[[j]]
    for (k in colnames(tmp_dt)[3:14]) {
      tmp_cor <- cor.test(tmp_dt[,2], tmp_dt[,k])
      LQ_TT_Exp_cor_sp <- rbind(LQ_TT_Exp_cor_sp, data.frame(cor_method=i, 
                                                             sample_num=as.numeric(gsub("s","",j)), 
                                                             term=k, 
                                                             pval=tmp_cor$p.value,
                                                             cor=tmp_cor$estimate))
      rm(tmp_cor)
    };rm(k)
    rm(tmp_dt)
  };rm(j)
  rm(tmp_df)
};rm(i)
table(LQ_TT_Exp_cor_sp$term)
LQ_TT_Exp_cor_sp <- subset(LQ_TT_Exp_cor_sp, term %in% c("KEGG_RIBOSOME","GOBP_TRANSLATIONAL_INITIATION",
                                                         "GOBP_TRANSLATIONAL_ELONGATION","GOBP_TRANSLATIONAL_TERMINATION",
                                                         "KEGG_LYSOSOME","KEGG_PROTEASOME","KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS"))
LQ_TT_Exp_cor_sp$term <- factor(LQ_TT_Exp_cor_sp$term, levels = c("KEGG_RIBOSOME","GOBP_TRANSLATIONAL_INITIATION",
                                                                  "GOBP_TRANSLATIONAL_ELONGATION","GOBP_TRANSLATIONAL_TERMINATION",
                                                                  "KEGG_LYSOSOME","KEGG_PROTEASOME","KEGG_UBIQUITIN_MEDIATED_PROTEOLYSIS"))
ggplot(subset(LQ_TT_Exp_cor_sp, cor_method == "spearman"), 
       aes(x=sample_num, y=cor))+
  labs(x="Number of sample", y="Spearman's correlation")+
  geom_point(aes(col=term))+
  geom_line(aes(group=term, col=term))
# 选s25作为代表
LQ_TT_Exp_cor_s25 <- LQ_TT_Exp_cor$spearman$s25
cor.test(LQ_TT_Exp_cor_s25$expr_cor, LQ_TT_Exp_cor_s25$KEGG_LYSOSOME)
LQ_TT_Exp_cor_s25_gt <- gather(LQ_TT_Exp_cor_s25, key="term", value="mean", -c("idx","expr_cor"))
LQ_TT_Exp_cor_s25_gt <- subset(LQ_TT_Exp_cor_s25_gt, term %in% c("KEGG_RIBOSOME","KEGG_PROTEASOME","KEGG_LYSOSOME"))
LQ_TT_Exp_cor_s25_gt$term <- str_to_title(gsub('KEGG_', '', LQ_TT_Exp_cor_s25_gt$term))
LQ_TT_Exp_cor_s25_gt$term <- factor(LQ_TT_Exp_cor_s25_gt$term, levels = c('Ribosome','Proteasome','Lysosome'))
table(LQ_TT_Exp_cor_s25_gt$term)
ggplot(LQ_TT_Exp_cor_s25_gt, aes(x=expr_cor, y=mean, group=term))+
  labs(x="RNA-protein correlation", y="Mean score of ssGSEA")+
  geom_smooth(formula = 'y ~ x', method = "loess")+
  geom_text_repel(data=subset(LQ_TT_Exp_cor_s25_gt, term == "Ribosome")[1,], x=0.35, y=0.725, label = "cor=0.49,p<0.0001", size=4)+
  geom_text_repel(data=subset(LQ_TT_Exp_cor_s25_gt, term == "Proteasome")[1,], x=0.35, y=0.564, label = "cor=0.049,p=0.12", size=4)+
  geom_text_repel(data=subset(LQ_TT_Exp_cor_s25_gt, term == "Lysosome")[1,], x=0.35, y=0.205, label = "cor=-0.37,p<0.0001", size=4)+
  facet_grid(term ~ ., scales = "free")
####
# 蛋白合成与降解相关通路在NAT/PT/PVTT间的差异
load("./data/processed/03_states_regulation/LQ_Exp_gsva.Rdata")
LQ_gsva_protein_sys_degra <- LQ_Exp_gsva[,c("Samples","Tissues","Cases","KEGG_RIBOSOME","KEGG_LYSOSOME","KEGG_PROTEASOME")]
LQ_gsva_protein_sys_degra <- gather(LQ_gsva_protein_sys_degra, key='term',value='Score', -c("Samples","Tissues","Cases"))
LQ_gsva_protein_sys_degra$term <- str_to_title(gsub('KEGG_', '', LQ_gsva_protein_sys_degra$term))
LQ_gsva_protein_sys_degra$term <- factor(LQ_gsva_protein_sys_degra$term, levels = c('Ribosome','Proteasome','Lysosome'))
LQ_gsva_protein_sys_degra <- LQ_gsva_protein_sys_degra[order(LQ_gsva_protein_sys_degra$Samples),]
ggplot(LQ_gsva_protein_sys_degra, aes(x=Tissues, y=Score))+
  geom_boxplot()+
  stat_compare_means(comparisons = list(c('NAT','Tumor'),c('NAT','PVTT'),c('Tumor','PVTT')), paired = T)+
  facet_wrap(.~term, scales = 'free')
###
#save(LQ_TT_Exp_cor_sp, LQ_TT_Exp_cor_s25, LQ_TT_Exp_cor_s25_gt, LQ_gsva_protein_sys_degra, file = "./data/processed/14_omics_states_regulation/protein_sys_degra_to_RNA_protein_cor.Rdata")
rm(list = ls());gc()

# 取'Ribosome','Proteasome','Lysosome'前1/3和后1/3的肿瘤样本，比较RNA-protein相关性差异
load("./data/processed/03_states_regulation/LQ_Exp_gsva.Rdata")
rm(LQ_TP_gsva_cor)
load("./data/processed/01_tidy_data/clean_RNA_data.Rdata")
rm(dds, rsem_id_change, sampleTable)
load("./data/processed/01_tidy_data/clean_LQ_data.Rdata")
rm(LQ_human_idt, LQ_id_change_new)
comm_samples <- intersect(colnames(dds_fpkm), colnames(LQ_human_qnt))
comm_samples <- comm_samples[gsub('[0-9]','',comm_samples) != 'N']
comm_genes <- intersect(rownames(dds_fpkm), rownames(LQ_human_qnt))
fpkm_paired_tumor <- dds_fpkm[comm_genes, comm_samples]
LQ_paired_tumor <- LQ_human_qnt[comm_genes, comm_samples]
rm(dds_fpkm, LQ_human_qnt, comm_genes, comm_samples)
## 
LQ_Exp_gsva_paired <- LQ_Exp_gsva[colnames(LQ_paired_tumor),]
sysn_degra_group <- list()
for (i in c('KEGG_RIBOSOME','KEGG_PROTEASOME','KEGG_LYSOSOME')) {
  tmp_ii <- str_to_title(gsub('KEGG_', '', i))
  tmp_df <- LQ_Exp_gsva_paired[order(LQ_Exp_gsva_paired[,i], decreasing = T),]
  sysn_degra_group[[tmp_ii]][['top']] <- rownames(tmp_df)[1:13]
  sysn_degra_group[[tmp_ii]][['middle']] <- rownames(tmp_df)[14:25]
  sysn_degra_group[[tmp_ii]][['bottom']] <- rownames(tmp_df)[26:38]
  rm(tmp_ii, tmp_df)
};rm(i)
## RNA-protein相关性
sysn_degra_RNA_protein_cor_res <- data.frame()
for (i in names(sysn_degra_group)) {
  tmp_i <- sysn_degra_group[[i]]
  for (j in names(tmp_i)) {
    tmp_samples <- tmp_i[[j]]
    tmp_RNA <- fpkm_paired_tumor[,tmp_samples]
    tmp_LQ <- LQ_paired_tumor[,tmp_samples]
    for (k in rownames(tmp_RNA)) {
      tmp_cor <- cor.test(unlist(tmp_RNA[k,]), unlist(tmp_LQ[k,]), method='spearman')
      sysn_degra_RNA_protein_cor_res <- rbind(sysn_degra_RNA_protein_cor_res, 
                                              data.frame(term=i, pos=j, gene=k, pval=tmp_cor$p.value, rho=tmp_cor$estimate))
      rm(tmp_cor)
    };rm(k)
    rm(tmp_samples, tmp_RNA, tmp_LQ)
  };rm(j)
  rm(tmp_i)
};rm(i)
tmp_term <- names(table(sysn_degra_RNA_protein_cor_res$term))[3];tmp_term
ggplot(data=subset(sysn_degra_RNA_protein_cor_res, term == tmp_term), 
       aes(x=rho)) + 
  geom_density(aes(group=pos,fill=pos))+
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == tmp_term & pos == 'top')$rho, na.rm=T),
             color='blue', linetype="dashed", size=0.5) +
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == tmp_term & pos == 'middle')$rho, na.rm=T),
             color='green', linetype="dashed", size=0.5) +
  geom_vline(xintercept=median(subset(sysn_degra_RNA_protein_cor_res, term == tmp_term & pos == 'bottom')$rho, na.rm=T),
             color='red', linetype="dashed", size=0.5)
##
ggplot(data=sysn_degra_RNA_protein_cor_res, aes(x=pos, y=rho)) + 
  geom_boxplot(aes(fill=pos))+
  facet_wrap(term~., scales = 'free')
##
#save(sysn_degra_RNA_protein_cor_res, file = "./data/processed/14_omics_states_regulation/sysn_degra_RNA_protein_cor_res.Rdata")
###########





