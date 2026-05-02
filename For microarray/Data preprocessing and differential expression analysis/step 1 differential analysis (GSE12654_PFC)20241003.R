rm(list = ls()) 
getwd()
setwd("F:/Human_array/GSE12654(PFC)")
#dir.create("Results")
load(file = "GSE12654.Rdata")#差异分析，用limma包来做，需要表达矩阵和Group，

library(limma)
exp <- data.exprs
design=model.matrix(~group_list)
fit=lmFit(exp,design)
fit=eBayes(fit)
DEG_Limma=topTable(fit,adjust.method = "BH", coef=2,number = Inf)
library(dplyr)
logFC_t =0
P.Value_t = 0.05
k1 = (DEG_Limma$P.Value < P.Value_t)&(DEG_Limma$logFC < -logFC_t)#下调基因
k2 = (DEG_Limma$P.Value < P.Value_t)&(DEG_Limma$logFC > logFC_t)#上调基因
DEG_Limma_Gene <- mutate(DEG_Limma,change = ifelse(k1,"down",ifelse(k2,"up","stable")))
table(DEG_Limma_Gene$change)#查看基因数量
#down stable     up 
#116   8526    134

boxplot(exp[rownames(DEG_Limma_Gene)[1],]~group_list)#检验分组是否搞反，拿第一个基因画boxplot查看

library(tidyverse)
DEG_Limma_Gene_Sig <- filter(DEG_Limma_Gene,change!="stable")
DEG_Limma_Gene_Sig <- cbind(external_gene_name=rownames(DEG_Limma_Gene_Sig),DEG_Limma_Gene_Sig)

# 保存
write.csv(DEG_Limma_Gene_Sig,"Results/DEG_Limma_Sig(SUS).csv", row.names = F)
save(DEG_Limma_Gene_Sig,file = "Results/DEG_Limma_Sig(SUS).Rdata")

