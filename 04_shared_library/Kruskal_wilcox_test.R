
# 进行kruskal.test非参数多因素分析和wilcox.test两两比较
# 输入数据为dt表达矩阵：行名为要比较的term名，列名为样本名。
# ann_df为分组信息的data.frame，其中icomp为要比较的一列，行名与dt的列名完全一致(顺序一致)。
# wlst为进行两两比较时的分组，形式为wlst=list(c("A","B"),c("A","C"))，结果中的fc为:mean("A") / mean("B")


kruskal_wilcox_test<-function(dt,ann_df,icomp,wlst){
  res<-list()
  k_diff<-data.frame()
  w_diff<-data.frame()
  for (i in rownames(dt)) {
    imean<-mean(unlist(dt[i,]))
    yk<-kruskal.test(unlist(dt[i,]), ann_df[,icomp])
    k_diff<-rbind(k_diff,data.frame(term=i,AveExpr=imean,p.val=yk$p.value))
    rm(yk,imean)
    
    for (j in 1:length(wlst)) {
      wcomp<-wlst[[j]]
      dt_wx<-unlist(dt[i,(rownames(ann_df)[ann_df[,icomp] %in% wcomp[1]])])
      dt_wy<-unlist(dt[i,(rownames(ann_df)[ann_df[,icomp] %in% wcomp[2]])])
      pw<-wilcox.test(x=dt_wx,y=dt_wy)
      pw<-pw$p.value
      imeanw<-mean(c(dt_wx,dt_wy))
      fcw<-mean(dt_wx) / mean(dt_wy)
      w_diff<-rbind(w_diff,
                    data.frame(term=i,
                               AveExpr=imeanw,
                               contrast=paste0(wcomp[1],"-",wcomp[2]),
                               p.val=pw,
                               logFC=log2(fcw)))
      
      rm(wcomp,dt_wx,dt_wy,pw,fcw,imeanw)
    }
    rm(j)
  }
  rm(i)
  k_diff$adj.P.Val<-p.adjust(k_diff$p.val,method = "BH")
  w_diff$adj.P.Val<-NA
  for (j in 1:length(wlst)) {
    wcomp<-wlst[[j]]
    w_diff[(w_diff$contrast == paste0(wcomp[1],"-",wcomp[2])),"adj.P.Val"]<-p.adjust(w_diff[(w_diff$contrast == paste0(wcomp[1],"-",wcomp[2])),"p.val"],method = "BH")
  }
  res[["kruskal"]]<-k_diff
  res[["wilcox"]]<-w_diff
  return(res)
}


