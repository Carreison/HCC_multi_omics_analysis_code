# submap
# 整理数据
# genepattern的数据格式：https://www.genepattern.org/file-formats-guide#gsc.tab=0
# cls, 第三行从1开始
# cls用spaces or tabs分隔
# gct用tabs分隔
# 输入：cls_gct_dir为文件保存位置，icls为分组数据框(两列分别为要比较的分组，行名为样本名)，两分组可以不一样，但必须为因子
# igct为列表，元素分别为icls两组的表达数据框，名字与icls列名一致，数据框的行名为基因名，应保证两数据框中有足够的相同基因

library(ggplot2)
library(ggrepel)
# 需要先source源代码
# source(file.path("~/Documents/HuPingdong/01knowledge/02.Techniques/02.ConfigUsage.Config/SubMap/SubMap-4/src", "submap.R"))

iSubMap <- function(cls_gct_dir, icls, igct, 
                    intag=100,
                    inperm=100,
                    inperm.fisher=1000,
                    iweighted.score.type=1,
                    inull.dist="pool",
                    ip.corr="Bonferroni",
                    iclust.row=1,
                    iclust.col=1,
                    inom.p.mat="F",
                    icreate.legend="T",
                    irnd.seed=47365321){
  cls_gct_dir <- paste0(cls_gct_dir, "/")
  icls <- icls[!is.na(icls[,1]),]
  icls <- icls[!is.na(icls[,2]),]
  gct_dt_1 <- as.data.frame(igct[[colnames(icls)[1]]])
  gct_dt_1$GeneID <- rownames(gct_dt_1)
  gct_dt_1$description <- "na"
  gct_dt_2 <- as.data.frame(igct[[colnames(icls)[2]]])
  gct_dt_2$GeneID <- rownames(gct_dt_2)
  gct_dt_2$description <- "na"
  co_genes <- intersect(gct_dt_1$GeneID, gct_dt_2$GeneID)
  gct_dt_1 <- gct_dt_1[co_genes,]
  gct_dt_2 <- gct_dt_2[co_genes,]
  gct_dt <- list(gct_dt_1, gct_dt_2)
  rm(gct_dt_1, gct_dt_2, co_genes)
  names(gct_dt) <- colnames(icls)
  ##
  for (k in c(1,2)) {
    tmp_dt <- icls[order(icls[,k],decreasing = F),]
    cls_tb <- as.data.frame(table(tmp_dt[,k]))
    cls_1 <- c(nrow(tmp_dt), nrow(cls_tb), 1)
    cls_2 <- c("#", cls_tb[,1])
    cls_3 <- c()
    for (l in 1:nrow(cls_tb)) {
      cls_3 <- c(cls_3, rep(cls_tb[l,1], cls_tb[l,2]))
    };rm(l)
    cls_res <- plyr::rbind.fill(data.frame(t(cls_1)), data.frame(t(cls_2)), data.frame(t(cls_3)))
    write.table(cls_res, quote=FALSE, na=" ", col.names=FALSE, row.names=FALSE, sep=" ",
                file=paste0(cls_gct_dir, colnames(tmp_dt)[k], ".cls"))
    rm(cls_tb, cls_1, cls_2, cls_3, cls_res)
    gct_dt_tmp <- gct_dt[[colnames(tmp_dt)[k]]]
    gct_dt_tmp <- gct_dt_tmp[,c("GeneID","description",rownames(tmp_dt))]
    gct_1 <- c(GeneID="#1.2")
    gct_2 <- c(GeneID=nrow(gct_dt_tmp), description=(ncol(gct_dt_tmp) - 2))
    gct_3 <- c(colnames(gct_dt_tmp))
    names(gct_3) <- gct_3
    gct_res <- plyr::rbind.fill(data.frame(t(gct_1)), data.frame(t(gct_2)), data.frame(t(gct_3)))
    colnames(gct_res) <- gct_3
    gct_res <- rbind(gct_res, gct_dt_tmp)
    write.table(gct_res, quote=FALSE, na=" ", col.names=FALSE, row.names=FALSE, sep="\t",
                file=paste0(cls_gct_dir, colnames(tmp_dt)[k], ".gct"))
    rm(gct_dt_tmp, gct_1, gct_2, gct_3, gct_res, tmp_dt)
  };rm(k)
  rm(gct_dt)
  ### 分析
  present_dir <- getwd()
  setwd(cls_gct_dir)
  ## 
  opts <- list(
    input.data.A=paste0(cls_gct_dir, colnames(icls)[1], ".gct"),
    input.data.B=paste0(cls_gct_dir, colnames(icls)[2], ".gct"),
    input.cls.A=paste0(cls_gct_dir, colnames(icls)[1], ".cls"),
    input.cls.B=paste0(cls_gct_dir, colnames(icls)[2], ".cls"),
    output.filename=paste(colnames(icls), collapse = "_"),
    ntag=intag,
    nperm=inperm,
    nperm.fisher=inperm.fisher,
    weighted.score.type=iweighted.score.type,
    null.dist=inull.dist,
    p.corr=ip.corr,
    clust.row=iclust.row,
    clust.col=iclust.col,
    nom.p.mat=inom.p.mat,
    create.legend=icreate.legend,
    rnd.seed=irnd.seed
  )
  ##
  submap.main(
    opts$input.data.A,  opts$input.data.B,  opts$input.cls.A,
    opts$input.cls.B,  opts$output.filename,  opts$ntag,  opts$nperm,  
    opts$nperm.fisher,  opts$weighted.score.type,  opts$null.dist,
    opts$p.corr,  opts$clust.row,  opts$clust.col,  opts$nom.p.mat,  
    opts$create.legend,  opts$rnd.seed
  )
  rm(opts)
  setwd(present_dir)
  rm(present_dir)
  ## 读取结果并绘图
  tmp_submap_res <- read.table(paste0(cls_gct_dir, paste(colnames(icls), collapse = "_"), "_Bonferroni_SAmatrix.gct"), fill = T)
  tmp_submap_res <- tmp_submap_res[-1,-1]
  colnames(tmp_submap_res) <- tmp_submap_res[1,]
  tmp_submap_res <- tmp_submap_res[-1,]
  tmp_submap_res <- gather(tmp_submap_res, key="Names", value="pval", -Description)
  tmp_submap_res <- tmp_submap_res[,c("Description","Names","pval")]
  colnames(tmp_submap_res)[1:2] <- c("group1","group2")
  tmp_submap_res[,"group1"] <- gsub("A", colnames(icls)[1], tmp_submap_res[,"group1"])
  tmp_submap_res[,"group2"] <- gsub("B", colnames(icls)[2], tmp_submap_res[,"group2"])
  tmp_submap_res[,"pval"] <- as.numeric(tmp_submap_res[,"pval"])
  ## plotting
  p1 <- ggplot(tmp_submap_res, aes(x=group1, y=group2))+
    geom_point(aes(col=-log10(pval)), shape=15, size=15, show.legend=F)+
    scale_color_gradient(low = "blue", high = "red")+
    geom_text_repel(aes(label=signif(pval, digits=1)), force=0)+
    theme(axis.text.y = element_text(angle = 90))
  print(p1)
  return(tmp_submap_res)
}

