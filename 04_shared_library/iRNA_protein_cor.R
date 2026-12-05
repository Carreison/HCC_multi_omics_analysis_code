
# 分析转录组和蛋白质组表达相关性
# 输入数据为：dfA和dfB分别为两个表达矩阵，它们的行名和列名必须对应，行名为基因，列名为样本。

# RNA和Protein的相关性spearman correlation
iRNA_protein_cor<-function(dfA,dfB,imethod="spearman"){
  dfA<-dfA[rownames(dfB),colnames(dfB)]
  res<-data.frame()
  for (i in 1:nrow(dfA)) {
    speardata<-data.frame(t(dfA[i,]),t(dfB[i,]))
    colnames(speardata)<-c("dtA","dtB")
    correlation<-cor.test( ~ dtA + dtB, 
                           data=speardata,
                           method = imethod,
                           continuity = FALSE,
                           conf.level = 0.95)
    res<-rbind(res,c(correlation[["p.value"]],correlation[["estimate"]]))
  }
  rownames(res)<-rownames(dfA)
  if(imethod == "spearman"){
    colnames(res)<-c("p.value","rho")
  }else if(imethod == "pearson"){
    colnames(res)<-c("p.value","cor")
  }
  res$adj.P.Val=p.adjust(res$p.value, "BH")
  return(res)
}