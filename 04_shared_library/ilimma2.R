# 用于两组或两组以上log2()转换后的数据进行limma差异比较
# 输入数据为：dt_mat：表达矩阵；dt_anno：包含设计design的列，行名与dt_mat的列名一致；
# idesign：dt_anno中用于design的列名；ipaired用于配对分析的列名
# lst：用于makeContrasts的两两比较的c()，形式为lst=c("A-B","B-C")，其中A，B，C为design中的元素，'-'前的为logFC的分子

library(limma)
ilimma<-function(dt_mat,dt_anno,idesign,ipaired,lst){
  res=list()
  if(is.null(ipaired)){
    design<-model.matrix(as.formula(paste("~ 0",idesign, sep = " + ")), dt_anno)
    colnames(design)<-gsub(idesign,"",colnames(design))
  } else{
    design<-model.matrix(as.formula(paste("~ 0",idesign,ipaired, sep = " + ")), dt_anno)
    colnames(design)<-gsub(idesign,"",colnames(design))
  }
  rownames(design)<-rownames(dt_anno)
  head(design)
  gfit<-lmFit(dt_mat, design)
  plotSA(gfit)
  contrast_matrix<-makeContrasts(contrasts=lst,levels = design)
  fit2<-contrasts.fit(gfit,contrast_matrix)
  efit<-eBayes(fit2)
  summary(decideTests(efit))
  tempOutput<-topTable(efit,n=Inf,adjust.method="BH")
  limma_F<-na.omit(tempOutput)
  res[["data"]]<-dt_mat
  res[["gfit"]]<-gfit
  res[["limma_F"]]<-limma_F
  rm(contrast_matrix,fit2,efit,tempOutput)
  res[["limma_t"]]<-list()
  res[["limma_t_df"]]<-data.frame()
  for (i in lst) {
    contrast_matrix<-makeContrasts(contrasts = i,levels = design)
    fit2<-contrasts.fit(gfit,contrast_matrix)
    efit<-eBayes(fit2)
    summary(decideTests(efit))
    tempOutput<-topTable(efit,coef=1,n=Inf,adjust.method="BH")
    res[["limma_t"]][[i]]<-na.omit(tempOutput)
    res[["limma_t_df"]]<-rbind(res[["limma_t_df"]],
                               data.frame(na.omit(tempOutput),
                                          contrast=i,
                                          gene=rownames(na.omit(tempOutput))))
    rm(contrast_matrix,fit2,efit,tempOutput)
  }
  return(res)
}

