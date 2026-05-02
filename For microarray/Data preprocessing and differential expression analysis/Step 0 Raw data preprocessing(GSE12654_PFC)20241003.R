rm(list = ls())
options(stringsAsFactors = F)
getwd()
setwd("F:/Human_array/GSE12654(PFC)/")
studyID='GSE12654'
R_history_data <- paste0(studyID,'.Rdata')
if (file.exists(R_history_data)){
  load(R_history_data)
}else{
  library(oligo)
  ## the directory data should have raw CEL files 
  getwd()
  dat.dir<-"./GSE12654_RAW/"
  celfiles<-list.files(dat.dir,"\\.gz$")
  data.raw  <- read.celfiles(filenames = file.path(dat.dir,celfiles))
  data.eset<-rma(data.raw)
  data.exprs <- exprs(data.eset)
}
str(data.exprs)
head(data.exprs)
colnames(data.exprs)
new.colname<-as.data.frame(t(as.data.frame(strsplit(colnames(data.exprs),".CEL"))))
colnames(data.exprs)<-new.colname$V1
##############################
library(AnnoProbe)
library(GEOquery)
gse_number = "GSE12654"
#geoChina(gse = "GSE12654", mirror = "tencent", destdir = getwd())
load("GSE12654_eSet.Rdata")
class(gset)
length(gset)
eSet = gset[[1]]
#exp <- exprs(eSet)
dim(data.exprs)
#[1] 12625    26
data.exprs[1:4,1:4]
range(data.exprs)
#[1]  2.089394 13.615825
boxplot(data.exprs,las = 2)#异常值,因此需要进行对数处理
#exp=log2(exp+1)
#boxplot(exp, las = 2)
data.exprs=limma::normalizeBetweenArrays(data.exprs)#进行校正
boxplot(data.exprs, las = 2)#确认校正效果
dir.create("Data")
pdf(file = "Data/boxplot.pdf",width = 20,height = 8)
boxplot(data.exprs, las = 2)
dev.off()
pd <- pData(eSet)#提取临床信息
pd<-pd[str_detect(pd$source_name_ch1,"depression") | str_detect(pd$source_name_ch1,"control"),]
p = identical(rownames(pd),colnames(data.exprs));p#让exp列名与pd的行名顺序完全一致
table(pd$source_name_ch1)
#   control depression 
#        15         11
gpl_number <- eSet@annotation;gpl_number#提取芯片平台编号，并查询所需要的注释包,GPL8300对应hgu95av2
if(!require(hgu95av2.db))BiocManager::install("hgu95av2.db")
library(hgu95av2.db)
ls("package:hgu95av2.db")#查看可注释成哪些
ids <- toTable(hgu95av2SYMBOL)#选择基因名symbol的那个
head(ids)
table(rownames(data.exprs) %in% ids$probe_id)#查看能被注释的探针数量
data.exprs=data.exprs[rownames(data.exprs) %in% ids$probe_id,]#取子集，能被注释的探针
ids=ids[match(rownames(data.exprs),ids$probe_id),]#让ids根据exp数据集的的行名排序
all(rownames(data.exprs)==ids$probe_id)#确认ids和exp的排序一致
ids$sum=apply(data.exprs,1,sum)
ids=ids[order(ids$symbol,ids$sum,decreasing = T),]#先对symbol排序，其次对sum进行排序
ids=ids[!duplicated(ids$symbol),]#去重，留下最大
data.exprs=data.exprs[ids$probe_id,]#根据剩下的探针名取数据子集
rownames(data.exprs)=ids$symbol
data.exprs[1:4,1:4]

library(stringr)
group_list=ifelse(str_detect(pd$title,"control"),
                  "CTRL",
                  "MDD")#从样本信息中提取分组信息
group_list = factor(group_list,levels = c("CTRL","MDD"))# 需要把Group转换成因子，并设置参考水平，指定levels，对照组在前，处理组在后，一定要记得修改分组变量
group_list
save(data.exprs,group_list,gse_number,gpl_number,file = paste0(gse_number,".Rdata"))#获得了数据集名称，临床信息，表达矩阵和平台信息