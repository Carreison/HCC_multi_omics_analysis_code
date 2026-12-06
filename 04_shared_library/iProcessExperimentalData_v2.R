
# 处理实验数据以及作图
# aggregate更新，formula参数变成x

library(openxlsx)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(RColorBrewer)

##################################
# 分析
##################################
# 计算sm和sd，用于t.test作图
f_sd_mean <- function(idf, igroups, ivalue){
  tmp_formula <- paste0(ivalue, " ~ ", paste(igroups, collapse = " + "))
  tmp_mean <- aggregate(x=as.formula(tmp_formula), data=idf[,c(igroups, ivalue)], FUN=mean)
  colnames(tmp_mean)[colnames(tmp_mean) == ivalue] <- "m.mean"
  tmp_sd <- aggregate(x=as.formula(tmp_formula), data=idf[,c(igroups, ivalue)], FUN=sd)
  colnames(tmp_sd)[colnames(tmp_sd) == ivalue] <- "m.sd"
  tmp_mean_sd <- merge(tmp_mean, tmp_sd, by=igroups)
  tmp_dt_mean_sd <- merge(idf, tmp_mean_sd, by=igroups)
  res <- list(num=idf, sm=tmp_mean_sd, sd=tmp_dt_mean_sd)
  rm(tmp_formula, tmp_mean, tmp_sd, tmp_mean_sd, tmp_dt_mean_sd)
  return(res)
}

# 整理临床治疗评估的结果
f_clinical_process <- function(idf, imeasure, ipatient="Patients", ievalue="Evaluation", iduration="Duration(days)"){
  tmp_res <- idf
  tmp_res$Time <- 0
  tmp_res$Change <- 0
  for (i in unique(tmp_res[,ipatient])) {
    tmp_i <- tmp_res[tmp_res[,ipatient] == i,]
    tmp_evalue <- sort(unique(tmp_i[,ievalue]), decreasing = FALSE)
    for (j in 2:length(tmp_evalue)) {
      tmp_res[tmp_res[,ipatient] == i & tmp_res[,ievalue] == tmp_evalue[j],"Time"] <- 
        sum(tmp_i[tmp_i[,ievalue] %in% tmp_evalue[1:(j-1)],iduration])
      tmp_res[tmp_res[,ipatient] == i & tmp_res[,ievalue] == tmp_evalue[j],"Change"] <- 
        tmp_i[tmp_i[,ievalue] == tmp_evalue[j],imeasure] - tmp_i[tmp_i[,ievalue] == tmp_evalue[j-1],imeasure]
    };rm(j)
    rm(tmp_i, tmp_evalue)
  };rm(i)
  return(tmp_res)
}



##################################
# 绘图
##################################
# 基于f_sd_mean的结果绘制柱状图
f_plot_histogram <- function(idf, inum, ix, iy, ilabs=NULL, icompList=NULL, icolor=NULL, ifacet=NULL){
  tmp_p <- ggplot(idf,aes(x=eval(parse(text=ix)),y=(eval(parse(text=iy)) / inum), col=eval(parse(text=ix)))) +
    labs(x=ix,y=iy)+
    geom_col(aes(fill=eval(parse(text=ix)),col=eval(parse(text=ix))),width=0.7,show.legend = F)+
    geom_errorbar(aes(x = eval(parse(text=ix)), ymin = m.mean-(m.sd), ymax = m.mean+(m.sd)),col="black",
                  width= 0.2,show.legend = F)
  if(!is.null(ilabs)){
    tmp_p <- tmp_p+
      eval(parse(text = paste0("labs(",ilabs,")")))
  }
  if(!is.null(icompList)){
    tmp_p <- tmp_p+
      stat_compare_means(comparisons = icompList,
                         show.legend = F,
                         method = "t.test",
                         paired = F)
  }
  if(!is.null(icolor)){
    tmp_p <- tmp_p+
      scale_fill_manual(values=icolor)+
      scale_color_manual(values=icolor)
  }
  if(!is.null(ifacet)){
    tmp_p <- tmp_p+
      facet_grid(as.formula(paste0(ifacet[1]," ~ ",ifacet[2])),scales = "fixed")
  }
  print(tmp_p)
}





