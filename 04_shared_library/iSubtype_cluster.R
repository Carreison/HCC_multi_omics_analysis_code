

# 使用hclust聚类将样本与已发表文章中的亚型进行匹配。hclust参数："euclidean"，"complete"。
# my_sub为需要匹配的亚型，行名为样本名，其中一列为sub指定的列，是亚型信息；
# match_sub是已发表文章中亚型的特征基因(高表达或低表达)，行名为特征基因名，"subgroups"列为已发表亚型信息，"regulate"列为上调或下调；
# epx为表达矩阵，行名为基因，列名为样本；
# n为选择聚类的亚型数量。
# 其中my_sub和match_sub分别作为热图的列注释和行注释。

library(pheatmap)

iSubtype_cluster<-function(my_sub,sub,match_sub,epx,n,rowCluster=F,cmethod="k-means"){
  match_sub<-match_sub[rownames(match_sub) %in% rownames(epx),]
  epx<-epx[,rownames(my_sub)[order(my_sub[[sub]])]]
  epx<-epx[rownames(match_sub),]
  
  if(cmethod == "hclust"){
    # hclust
    d <- dist(scale(t(epx)), method = "euclidean") # 计算各个样本点之间的欧氏距离
    fit2 <- hclust(d, method="complete") #进行Ward层次聚类
    plot(fit2) # 绘制树状图展示聚类结果
    # 给聚成的几个类别加上红色边框
    rect.hclust(fit2, k=n, border="red")
    subtypes <- data.frame(Samples=names(cutree(fit2, k=n)), matched_sub=as.character(cutree(fit2, k=n)))
  }else if(cmethod == "k-means"){
    # k-means
    fit2 <- kmeans(scale(t(epx)), iter.max=10000, centers=n, nstart=12) # 设定聚类个数为n
    # 返回聚类的结果
    res <- data.frame(scale(t(epx)), fit2$cluster)
    subtypes <- data.frame(Samples=names(fit2$cluster), matched_sub=as.character(fit2$cluster))
  }
  rownames(subtypes)<-subtypes$Samples
  subtypes<-subtypes[rownames(my_sub),]
  subtypes<-cbind(subtypes,my_sub)
  subtypes<-subtypes[order(subtypes$matched_sub),]
  epx<-epx[,subtypes$Samples]
  pheatmap(epx,scale = "row",show_rownames = F,
           cluster_rows = rowCluster,cluster_cols = F,
           annotation_col = subtypes[,2:ncol(subtypes)],annotation_row = match_sub)
  res<-list()
  res$fit<-fit2
  res$subtypes<-subtypes
  return(res)
}
