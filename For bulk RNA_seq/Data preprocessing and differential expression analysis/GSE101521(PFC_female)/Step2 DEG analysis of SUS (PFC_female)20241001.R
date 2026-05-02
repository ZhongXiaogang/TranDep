rm(list = ls())
options(stringsAsFactors = F)
setwd("F:/Human/GSE101521/GSE101521(PFC_female)")
#dir.create("Results")
# 加载包
library(edgeR)
library(ggplot2)
# 读取基因表达矩阵信息并查看分组信息和表达矩阵数据
lname <- load(file = "Data/Step01-SUS-ProcessedData.Rdata")
lname
# 分组信息
library(stringr)
group_list <- ifelse(str_detect(datameta_Suc$diagnosis,"control"),
                     "CON",
                     "SUS")
group_list <- factor(group_list,levels = c("SUS","CON"))
table(group_list)

if(F){
  PH <- wilcox.test(datameta_Suc$Brain_pH ~ group_list);PH#0.9599
  RIN <- wilcox.test(datameta_Suc$RIN ~ group_list);RIN#0.7249
  PMI <- wilcox.test(datameta_Suc$pmi ~ group_list);PMI#0.663
  PMI <- aggregate(datameta_Suc$pmi, 
                   by=list(type=group_list),mean);PMI
}

# 构建线性模型。0代表x线性模型的截距为0
design <- model.matrix(~0+group_list)
rownames(design) <- colnames(filter_count_Suc)
colnames(design) <- levels(factor(group_list))
design
# 构建edgeR的DGEList对象
DEG <- DGEList(counts=filter_count_Suc, 
               group=factor(group_list))
# 归一化基因表达分布
DEG <- calcNormFactors(DEG)
# 计算线性模型的参数
DEG <- estimateGLMCommonDisp(DEG,design)
DEG <- estimateGLMTrendedDisp(DEG, design)
DEG <- estimateGLMTagwiseDisp(DEG, design)
# 拟合线性模型
fit <- glmFit(DEG, design)
# 进行差异分析
lrt <- glmLRT(fit, contrast=c(1,-1)) 
# 提取过滤差异分析结果
DEG_edgeR <- as.data.frame(topTags(lrt, n=nrow(DEG),adjust.method = "BH"))
head(DEG_edgeR)
# 筛选上下调，设定阈值
library(dplyr)
logFC_t = 0
P.Value_t = 0.05
k1 = (DEG_edgeR$PValue < P.Value_t)&(DEG_edgeR$logFC < -logFC_t)#下调基因
k2 = (DEG_edgeR$PValue < P.Value_t)&(DEG_edgeR$logFC > logFC_t)#上调基因
DEG_edgeR <- mutate(DEG_edgeR,change = ifelse(k1,"down",ifelse(k2,"up","stable")))
table(DEG_edgeR$change)#查看基因数量
#  down stable     up 
#   235  22323    289
boxplot(as.matrix(filter_count_Suc)[rownames(DEG_edgeR)[1],]~group_list)#检验分组是否搞反，拿第一个基因画boxplot查看
DEG_edgeR <- cbind(GeneID=rownames(DEG_edgeR),DEG_edgeR)

# 基因注释方法1 -----------------------------------------------------------------
library(biomaRt)
ensembl <- useMart("ensembl")
ensembl = useDataset("hsapiens_gene_ensembl",mart=ensembl)
filters<-rownames(DEG_edgeR)
annotation.table <- getBM(attributes=c('ensembl_gene_id', 
                                       'external_gene_name',
                                       'gene_biotype'),
                          values = filters,
                          mart = ensembl)
annotation.table <- annotation.table[annotation.table$gene_biotype =="protein_coding",]
annotation.table <- annotation.table[annotation.table$external_gene_name != "",]
DEG_edgeR_Gene <- merge(annotation.table,DEG_edgeR,
                        by.x="ensembl_gene_id",by.y="GeneID",all.y=T)
head(DEG_edgeR_Gene)
DEG_edgeR_Gene <- na.omit(DEG_edgeR_Gene)
table(DEG_edgeR_Gene$change)
#  down stable     up 
#   150  14628    143

# 选择显著差异表达的结果
library(tidyverse)
DEG_edgeR_Gene_Sig <- filter(DEG_edgeR_Gene,change!="stable")

# 保存
write.csv(DEG_edgeR_Gene_Sig,"Results/DEG_edgeR_Sig(SUS).csv", row.names = F)
save(DEG_edgeR_Gene_Sig,file = "Results/DEG_edgeR_Sig(SUS).Rdata")
