# 分别对不同分组的数据进行生存分析
# 输入为：idf为生存数据加要进行生存分析的变量在igroup列，包含(Samples),fustat,futime三列；n为进行cutoff时的比例；iscox用于选择是否显示coxph计算的HR和logrank p值；ititle为图的标题
# igroup列只能为数值或factor，为factor时，如果超过3组，iscox设为F。
library(dplyr)
library(ggpubr)
library(survival)
library(survminer)

iUniSurvival<-function(idf,igroup,ititle,n,iscox=F){
  legend_title=igroup
  in_data<-idf[,c("futime","fustat",igroup)]
  colnames(in_data)[which(colnames(in_data) == igroup)] <- "vari"
  
  if(class(in_data[,"vari"]) == "numeric"){
    # cutoff分组
    res.cut <- surv_cutpoint(in_data, 
                             time = "futime", 
                             event = "fustat", 
                             variables = "vari", 
                             minprop = n) 
    risk <- surv_categorize(res.cut)
    rm(res.cut)
    risk[,"vari"]<-factor(risk[,"vari"],levels = c("low","high"))
    rttt<-in_data
    rttt$risk<-risk[,"vari"]
    rttt<-rttt[order(rttt$risk),]
    cutoff <- sort(rttt[,"vari"])[sum(rttt$risk=="low")]
    rm(rttt)
    legend_lab<-paste(names(table(risk[,"vari"]))," (",table(risk[,"vari"]),")",sep="")
    legend_lab<-gsub("low",paste0("<=",round(cutoff,2)),legend_lab)
    legend_lab<-gsub("high",paste0(">",round(cutoff,2)),legend_lab)
    rm(cutoff)
    
    # coxph分险比例模型
    x = summary(coxph(as.formula(paste0("Surv(futime, fustat) ~ ","vari")), data = risk))
    p.val = signif(x$logtest, digits=3)["pvalue"]
    HR = signif(x$coefficients[,'exp(coef)'], digits=3)
    up95 = signif(x$conf.int[,'upper .95'], digits=3)
    low95 = signif(x$conf.int[,'lower .95'], digits=3)
    HR <- paste("Hazard Ratio = ", round(HR,3), sep = "")
    CI <- paste("95% CI: ", paste(round(low95,3), round(up95,3), sep = " - "), sep = "")
    rm(x,up95,low95)
    
    # K-M curve
    fit<- survfit(as.formula(paste0("Surv(futime, fustat) ~ ","vari")), data = risk)
    if(iscox){
      res<-ggsurvplot(fit, data = risk,
                      conf.int = F,
                      censor = T, 
                      #palette = c("#D95F02","#1B9E77"), 
                      font.legend = 11,
                      font.title = 12,font.x = 12,font.y = 12,
                      surv.median.line = "hv",
                      legend.labs=legend_lab,
                      legend.title=legend_title,
                      xlab="Time (month)",
                      pval = paste(pval = ifelse(p.val < 0.001, "p < 0.001", 
                                                 paste("p = ",signif(p.val,3), sep = "")),
                                   HR, CI, sep = "\n"))
      res$plot <- res$plot + labs(title = ititle)
    }else{
      res<-ggsurvplot(fit, data = risk,
                      conf.int = F,
                      censor = T, 
                      #palette = c("#D95F02","#1B9E77"), 
                      font.legend = 11,
                      font.title = 12,font.x = 12,font.y = 12,
                      surv.median.line = "hv",
                      legend.labs=legend_lab,
                      legend.title=legend_title,
                      xlab="Time (month)",
                      pval = T)
      res$plot <- res$plot + labs(title = ititle)
    }
  }else if(class(in_data[,"vari"]) == "factor"){
    # coxph分险比例模型
    x = summary(coxph(as.formula(paste0("Surv(futime, fustat) ~ ","vari")), data = in_data))
    p.val = signif(x$logtest, digits=3)["pvalue"]
    HR = signif(x$coefficients[,'exp(coef)'], digits=3)
    up95 = signif(x$conf.int[,'upper .95'], digits=3)
    low95 = signif(x$conf.int[,'lower .95'], digits=3)
    HR <- paste("Hazard Ratio = ", round(HR,3), sep = "")
    CI <- paste("95% CI: ", paste(round(low95,3), round(up95,3), sep = " - "), sep = "")
    rm(x,up95,low95)
    
    # K-M curve
    fit<- survfit(as.formula(paste0("Surv(futime, fustat) ~ ","vari")), data = in_data)
    if(iscox){
      res<-ggsurvplot(fit, data = in_data,
                      conf.int = F,
                      censor = T, 
                      #palette = c("#D95F02","#1B9E77"), 
                      font.legend = 11,
                      font.title = 12,font.x = 12,font.y = 12,
                      surv.median.line = "hv",
                      legend.labs=paste(names(table(in_data[,"vari"]))," (",table(in_data[,"vari"]),")",sep=""),
                      legend.title=legend_title,
                      xlab="Time (month)",
                      pval = paste(pval = ifelse(p.val < 0.001, "p < 0.001", 
                                                 paste("p = ",signif(p.val,3), sep = "")),
                                   HR, CI, sep = "\n"))
      res$plot <- res$plot + labs(title = ititle)
    }else{
      res<-ggsurvplot(fit, data = in_data,
                      conf.int = F,
                      censor = T, 
                      #palette = c("#D95F02","#1B9E77"), 
                      font.legend = 11,
                      font.title = 12,font.x = 12,font.y = 12,
                      surv.median.line = "hv",
                      legend.labs=paste(names(table(in_data[,"vari"]))," (",table(in_data[,"vari"]),")",sep=""),
                      legend.title=legend_title,
                      xlab="Time (month)",
                      pval = T)
      res$plot <- res$plot + labs(title = ititle)
    }
  }
  return(res)
}




