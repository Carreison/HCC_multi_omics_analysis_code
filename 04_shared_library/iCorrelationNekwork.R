
# 计算相关性网络
# 对输入数据指定的列进行相关性分析，数值型为numeric，分类型为factor
# 数值型-数值型变量使用Pearson相关性，数值型-分类型用kruskal.test，分类型-分类型用fisher.test检验
# Student’s t-test of the linear regression coefficient的p值与cor.test的Pearson检验p值(数值型)一样
# 输入数据df为要比较的data.frame，c1为相互比较的第一列，c2为第二列，如果c2="others"，则比较c1以后的所有列，此时c1应小于ncol(df)
# 绘图数据中ilinks为3列的data.frame，第一列为p1，是circos.link中的point1，第二列是p2，对应point2，第三列是ilwd，对应lwd
# 绘图数据中的ipoints为5列的data.frame，列名分别为：n,ipch,icex,icol，对应circos.points中的x,pch,cex,col，还有一列是isig，如果为真，则该点附加黑边。ipch最好为16或17

library(circlize)

iCorrelation <- function(df, c1, c2="others", imethod="pearson"){
  tmp_res <- data.frame()
  for (i in c1) {
    for (j in suppressWarnings(if(c2 == "others"){(i + 1):ncol(df)} else{c2})) {
      if(all(c(class(df[,i]), class(df[,j])) %in% c("numeric","integer"))){
        tmp_cor <- cor.test(x=df[,i], y=df[,j], method=imethod)
      } else if(all(c(class(df[,i]), class(df[,j])) %in% c("factor"))){
        tmp_cor <- fisher.test(table(df[,i], df[,j]))
      } else if(all(c(class(df[,i]), class(df[,j])) %in% c("numeric","integer","factor"))){
        if(class(df[,i]) == "factor"){
          tmp_cor <- kruskal.test(x=df[,j],g=df[,i])
        }else{
          tmp_cor <- kruskal.test(x=df[,i],g=df[,j])
        }
      }
      tmp_res <- rbind(tmp_res, data.frame(x=colnames(df)[i], y=colnames(df)[j], pval=tmp_cor$p.value))
      rm(tmp_cor)
    }
    rm(j)
  }
  rm(i)
  tmp_res$padj <- p.adjust(tmp_res$pval)
  return(tmp_res)
}

# plotting
iCircosNet <- function(ilabels, ilinks, ipoints){
  circos.clear()
  circos.initialize("cor_net", xlim = c(0,length(ilabels)))
  circos.track(ylim = c(0, 1), panel.fun = function(x, y) {
    circos.text(x=c(1:length(ilabels)), y=2, labels=ilabels, facing = "downward", cex = 1.0)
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
  #circos.clear()
}



