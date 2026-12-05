# 生存分析
# 输入数据前三列分别为：样本名("Samples"),"futime","fustat"，其中"futime"单位为month，"fustat"存活为0，死亡为1
# 第4列开始为要进行生存分析的变量，可以是分类变量或数值变量，分类变量必须为factor，R中summary(coxph)给出的HR结果是因子的后者比上前者的，因此在设置因子时实验组放在后面，对照组在前面
# n为计算数值型生存变量的最优分隔时的最小比例
# multi设置用于多因素生存分析的列，第4到第(multi-1)列与第multi到最后的每一列进行多因素cox分析，如果multi为4则是单因素cox分析
# 注意输入数据中不能有完全正相关的数据，会导致coxph计算时其中一个会为NA，因此去除冗余列

library(dplyr)
library(survival)
library(survminer)
# cox回归
my_survival<-function(survidf,n=0.5,multi=4){
  cutoff<-data.frame()
  surv_cut<-survidf
  for (i in names(surv_cut)[4:ncol(surv_cut)]) {
    rt <- surv_cut[,c("futime","fustat",i)]
    names(rt)[3]<-"gene"
    cutn<-c()
    if(class(rt$gene) == "factor"){
      risk<-rt
      risk$gene<-as.numeric(risk$gene)
      mterm<-paste0(i,"(",paste(names(table(risk$gene)),levels(rt$gene),sep=":",collapse = "; "),")")
      cutn<-as.data.frame(t(c(mterm,table(risk$gene))))
    } else{
      res.cut <- surv_cutpoint(rt, 
                               time = "futime", 
                               event = "fustat", 
                               variables = "gene", 
                               minprop = n)  
      ##按照bestSeparation分高低表达
      risk <- surv_categorize(res.cut)
      risk$gene<-gsub("low",1,risk$gene)
      risk$gene<-gsub("high",2,risk$gene)
      risk$gene<-as.numeric(risk$gene)
      risk$riskScore <- rt$gene
      mterm<-paste0(i,"(1:<=",format(sort(risk$riskScore)[sum(risk$gene==1,na.rm = T)],format = "e", digits = 2),"; ",
                    "2:>=",format(sort(risk$riskScore)[sum(risk$gene==1,na.rm = T) + 1],format = "e", digits = 2),")")
      cutn<-as.data.frame(t(c(mterm,table(risk[risk$gene == 1,"gene"]),table(risk[risk$gene == 2,"gene"]))))
      rm(res.cut)
    }
    cutoff<-dplyr::bind_rows(cutoff,cutn)
    surv_cut[,i] <- as.numeric(risk$gene)
    rm(rt,cutn,risk,mterm)
  }
  rm(i)
  colnames(cutoff)[1]<-"term"
  for (i in 2:ncol(cutoff)) {
    cutoff[,i]<-as.numeric(cutoff[,i])
  }
  rm(i)
  
  # raw
  raw_surv_df<-list()
  raw_cox_model<-list()
  raw_modtest<-list()
  raw_res_zph<-list()
  for (i in names(survidf)[multi:ncol(survidf)]) {
    rt <- survidf[,c(names(survidf)[2:(multi - 1)],i)]
    colnames(rt)<-gsub("-","\\.",colnames(rt))
    ##计算HR以及95%CI
    ##修改分组参照
    res.cox = coxph(as.formula(paste("Surv(futime, fustat) ~ ",paste(colnames(rt)[3:ncol(rt)],collapse = "+"))),data = rt)
    raw_res_zph[[i]]<-cox.zph(res.cox)
    raw_cox_model[[i]]<-res.cox
    x=summary(res.cox)
    raw_modtest[[i]] = as.data.frame(base::rbind(x$logtest,x$sctest,x$waldtest))
    rownames(raw_modtest[[i]])<-c("logtest","sctest","waldtest")
    ip.val = x$coefficients[,"Pr(>|z|)"]
    iHR = x$coefficients[,"exp(coef)"]
    iup95 = x$conf.int[,"upper .95"]
    ilow95 = x$conf.int[,"lower .95"]
    tmp<-data.frame(p.val=ip.val,HR=iHR,up95=iup95,low95=ilow95)
    raw_surv_df[[i]]<-tmp
    rm(rt,res.cox,x,ip.val,iHR,iup95,ilow95,tmp)
  }
  rm(i)
  
  # cut
  cut_surv_df<-list()
  cut_cox_model<-list()
  cut_modtest<-list()
  cut_res_zph<-list()
  for (i in names(surv_cut)[multi:ncol(surv_cut)]) {
    rt <- surv_cut[,c(names(surv_cut)[2:(multi - 1)],i)]
    colnames(rt)<-gsub("-","\\.",colnames(rt))
    ##计算HR以及95%CI
    ##修改分组参照
    res.cox = coxph(as.formula(paste("Surv(futime, fustat) ~ ",paste(colnames(rt)[3:ncol(rt)],collapse = "+"))),data = rt)
    cut_res_zph[[i]]<-cox.zph(res.cox)
    cut_cox_model[[i]]<-res.cox
    x=summary(res.cox)
    cut_modtest[[i]] = as.data.frame(base::rbind(x$logtest,x$sctest,x$waldtest))
    rownames(cut_modtest[[i]])<-c("logtest","sctest","waldtest")
    ip.val = x$coefficients[,"Pr(>|z|)"]
    iHR = x$coefficients[,"exp(coef)"]
    iup95 = x$conf.int[,"upper .95"]
    ilow95 = x$conf.int[,"lower .95"]
    tmp<-data.frame(p.val=ip.val,HR=iHR,up95=iup95,low95=ilow95)
    cut_surv_df[[i]]<-tmp
    rm(rt,res.cox,x,ip.val,iHR,iup95,ilow95,tmp)
  }
  rm(i)
  
  res<-list()
  res[["rawdata"]]<-survidf
  res[["cutoff"]][["data"]]<-surv_cut
  res[["cutoff"]][["threshold"]]<-cutoff
  
  res[["raw"]][["cox.model"]]<-raw_cox_model
  res[["raw"]][["res.zph"]]<-raw_res_zph
  res[["raw"]][["model.test"]]<-raw_modtest
  res[["raw"]][["results"]]<-raw_surv_df
  
  res[["cut"]][["cox.model"]]<-cut_cox_model
  res[["cut"]][["res.zph"]]<-cut_res_zph
  res[["cut"]][["model.test"]]<-cut_modtest
  res[["cut"]][["results"]]<-cut_surv_df
  
  return(res)
}

