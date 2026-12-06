# 将临床记录的肿瘤直径大小计算成肿瘤体积，计算公式：长径x短径x短径x0.5
# 输入数据为一列数据，同一个肿瘤表示为：长径x短径，一个病人不同肿瘤的数据用"; "隔开，注意空格。数据不带单位，需事先统一单位。

dia2vol<-function(dt){
  dt_ls<-list()
  vol<-list()
  n=1
  for (i in dt) {
    dt_ls[n]<-strsplit(i,split = "; ")
    vol[[n]]<-vector()
    for (j in 1:length(dt_ls[[n]])) {
      ld<-max(as.numeric(unlist(strsplit(dt_ls[[n]][j],split = "x"))))
      sd<-min(as.numeric(unlist(strsplit(dt_ls[[n]][j],split = "x"))))
      vol[[n]][j]<-round(ld*sd*sd*0.5,1)
      rm(ld,sd)
    }
    vol[[n]]<-paste(vol[[n]],collapse = "; ")
    n=n+1
  }
  res<-as.character(vol)
  return(res)
}

