rm(list = ls())
options(stringsAsFactors = F)
getwd()
library(rio)
setwd("F:/Human/GSE101521/")
datameta<-read.table("SraRunTable.txt",header = T,row.names = 1,sep = ",")
table(datameta$Assay.Type,datameta$diagnosis)
#            DSM-IV major depressive disorder non-suicides (MDD) DSM-IV major depressive disorder suicides (MDD-S) non-psychiatric controls (CON)
#  miRNA-Seq                                                   9                                                 9                              9
#  RNA-Seq                                                     9                                                21                             29
datameta <- datameta[datameta$Assay.Type=="RNA-Seq",]#提取RNA测序数据集
table(datameta$sex, datameta$diagnosis)
#         DSM-IV major depressive disorder non-suicides (MDD)
#  female                                                   3
#  male                                                     6
#        
#         DSM-IV major depressive disorder suicides (MDD-S) non-psychiatric controls (CON)
#  female                                                 8                              6
#  male                                                  13                             23

# 提取female dorsal lateral prefrontal cortex (Brodmann Area 9)的SRR号码 ------------------------------------------------------------
datameta_PFC_female <-datameta[datameta$sex=="female",]
table(datameta_PFC_female$diagnosis)
#DSM-IV major depressive disorder non-suicides (MDD) 
#                                                  3 
#  DSM-IV major depressive disorder suicides (MDD-S) 
#                                                  8 
#                     non-psychiatric controls (CON) 
#                                                  6

table(duplicated(datameta_PFC_female$GEO_Accession..exp.))
#FALSE
#17
datameta_PFC_female <- tibble::rownames_to_column(datameta_PFC_female,"SRR")
export(datameta_PFC_female,"./GSE101521(PFC_female)/datameta_PFC_female_Mus20241001.csv")

# 提取male dorsal lateral prefrontal cortex (Brodmann Area 9)的SRR号码 ------------------------------------------------------------
datameta_PFC_male <-datameta[datameta$sex=="male",]
table(datameta_PFC_male$diagnosis)
#DSM-IV major depressive disorder non-suicides (MDD) 
#                                                  6 
#  DSM-IV major depressive disorder suicides (MDD-S) 
#                                                 13 
#                     non-psychiatric controls (CON) 
#                                                 23

table(duplicated(datameta_PFC_male$GEO_Accession..exp.))
#FALSE
#42
datameta_PFC_male <- tibble::rownames_to_column(datameta_PFC_male,"SRR")
export(datameta_PFC_male,"./GSE101521(PFC_male)/datameta_PFC_male_Mus20241001.csv")
