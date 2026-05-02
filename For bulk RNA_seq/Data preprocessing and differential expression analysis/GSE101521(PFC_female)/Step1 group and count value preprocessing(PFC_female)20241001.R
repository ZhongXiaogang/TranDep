rm(list = ls())
options(stringsAsFactors = F)
getwd()
library(rio)
library(dplyr)
library(tidyverse)
setwd("F:/Human/GSE101521/GSE101521(PFC_female)/")
#dir.create("Data")
datameta <- import("./datameta_PFC_female_Mus20241001.csv")
table(datameta$diagnosis)
#DSM-IV major depressive disorder non-suicides (MDD) 
#                                                  3 
#  DSM-IV major depressive disorder suicides (MDD-S) 
#                                                  8 
#                     non-psychiatric controls (CON) 
#                                                  6

# Count value processing --------------------------------------------------
rawcount <- import("./raw_counts.txt")
rawcount <- column_to_rownames(rawcount, "Geneid")
colnames(rawcount)#61487
# [1] "SRR5831944" "SRR5831945" "SRR5831946" "SRR5831947" "SRR5831948" "SRR5831949"
# [7] "SRR5831950" "SRR5831951" "SRR5831952" "SRR5831953" "SRR5831954" "SRR5831955"
#[13] "SRR5831956" "SRR5831957" "SRR5831958" "SRR5831959" "SRR5831960" "SRR5831961"
#[19] "SRR5831962" "SRR5831963" "SRR5831964" "SRR5831965" "SRR5831966" "SRR5831967"
#[25] "SRR5831968" "SRR5831969" "SRR5831970" "SRR5831971" "SRR5831972" "SRR5831973"
#[31] "SRR5831974" "SRR5831975" "SRR5831976" "SRR5831977" "SRR5831978" "SRR5831979"
#[37] "SRR5831980" "SRR5831981" "SRR5831982" "SRR5831983" "SRR5831984" "SRR5831985"
#[43] "SRR5831986" "SRR5831987" "SRR5831988" "SRR5831989" "SRR5831990" "SRR5831991"
#[49] "SRR5831992" "SRR5831993" "SRR5831994" "SRR5831995" "SRR5831996" "SRR5831997"
#[55] "SRR5831998" "SRR5831999" "SRR5832000" "SRR5832001" "SRR5832002"
rawcount <- rawcount[,colnames(rawcount) %in% datameta$SRR]
identical(colnames(rawcount),  datameta$SRR)
#TRUE

#导出count matrix到数据库
#rawcount_export <- tibble::rownames_to_column(rawcount, var = "Geneid")
#export(rawcount_export,"F:/20250213文章系列/05 总体数据库（基本完成，等待数据库建立）/投稿/20251124Molecular psychiatry/20231229修回/count matrix/Study H002.txt")

keep <- rowSums(rawcount > 5) > floor(0.75*ncol(rawcount))#构建单个值大于5，且多于75%的列
table(keep)#22847
rawcount = rawcount[keep,]
library(edgeR)
express_cpm <- cpm(rawcount)
express_cpm[1:6,1:6]
table(datameta$diagnosis)
#DSM-IV major depressive disorder non-suicides (MDD) 
#                                                  3 
#  DSM-IV major depressive disorder suicides (MDD-S) 
#                                                  8 
#                     non-psychiatric controls (CON) 
#                                                  6
datameta_Suc <- datameta
filter_count_Suc <- rawcount 
filter_cpm_Suc <- express_cpm

save(filter_count_Suc,filter_cpm_Suc,datameta_Suc,file = "./Data/Step01-SUS-ProcessedData.Rdata")
