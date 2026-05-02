#清空环境加载R包----
rm(list=ls())
options(stringsAsFactors = F) 
source('scRNA_scripts/lib.R')

#step1:导入数据----  
dir='GSE161045_RAW/outputs/'
samples=list.files( dir )
samples 

sceList = lapply(samples,function(pro){ 
  #pro=samples[1] 
  print(pro)  
  tmp = Read10X(file.path(dir,pro )) 
  if(length(tmp)==2){
    ct = tmp[[1]] 
  }else{ct = tmp}
  sce =CreateSeuratObject(counts =  ct ,
                          project =  pro  ,
                          min.cells = 5,
                          min.features = 300 )
  return(sce)
}) 

do.call(rbind,lapply(sceList, dim))

sce.all=merge(x=sceList[[1]],
              y=sceList[ -1 ],
              add.cell.ids = samples  ) 

names(sce.all@assays$RNA@layers)
sce.all[["RNA"]]$counts 

# Alternate accessor function with the same result
LayerData(sce.all, assay = "RNA", layer = "counts")
sce.all <- JoinLayers(sce.all)

dim(sce.all[["RNA"]]$counts )

as.data.frame(sce.all@assays$RNA$counts[1:10, 1:2])
head(sce.all@meta.data, 10)
table(sce.all$orig.ident) 

##整理分组信息----
#分组信息，通常是隐含在文件名，样品名字里面

sce.all$group=toupper( substring(colnames(sce.all),12,13))

table(sce.all@meta.data$group)
table(sce.all@meta.data$orig.ident)


#step2:QC质控----
dir.create("./1-QC")
setwd("./1-QC")
# 如果过滤的太狠，就需要去修改这个过滤代码
source('../scRNA_scripts/qc.R')
sce.all.filt = basic_qc(sce.all)
#查看质控前后的数据变化
print(dim(sce.all))
print(dim(sce.all.filt))
setwd('../')


sp='human'

#step3: harmony整合多个单细胞样品----
dir.create("2-harmony")
getwd()
setwd("2-harmony")
source('../scRNA_scripts/harmony.R')

sce.all.int = run_harmony(sce.all.filt)
setwd('../')

##harmony与否区别----
seuratObj <- RunUMAP(sce.all.int,  dims = 1:15, 
                     reduction = "pca")

DimPlot(seuratObj, reduction = "umap", group.by = "orig.ident")

DimPlot(sce.all.int, reduction = "umap", group.by = "orig.ident")

#step4: 降维聚类分群和看标记基因库----
# 原则上分辨率是需要自己肉眼判断，取决于个人经验
# 为了省力，我们直接看  0.1和0.8即可
table(Idents(sce.all.int))
table(sce.all.int$seurat_clusters)
table(sce.all.int$RNA_snn_res.0.1) 
table(sce.all.int$RNA_snn_res.0.8) 


getwd()
dir.create('check-by-0.1')
setwd('check-by-0.1')
sel.clust = "RNA_snn_res.0.1"
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident) 

source('../scRNA_scripts/check-all-markers.R')
setwd('../') 
getwd()

dir.create('check-by-0.8')
setwd('check-by-0.8')
sel.clust = "RNA_snn_res.0.8"
sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
table(sce.all.int@active.ident) 
source('../scRNA_scripts/check-all-markers.R')
setwd('../') 
getwd()

last_markers_to_check

#step5: 确定单细胞亚群生物学名字----
# 一般来说，为了节省工作量，我们选择0.1的分辨率进行命名
# 因为命名这个步骤是纯人工 操作
# 除非0.1确实分群太粗狂了，我们就选择0.8 
source('scRNA_scripts/lib.R')
#sce.all.int = readRDS('2-harmony/sce.all_int.rds')
colnames(sce.all.int@meta.data)
DimPlot(sce.all.int,group.by = "RNA_snn_res.0.1"  )

##取出marker基因去ACT官网注释----

load(file =  'check-by-0.1/qc-_marker_cosg.Rdata')
table(sce.all.int$RNA_snn_res.0.1)
head(marker_cosg)
## Top10 genes
library(dplyr)  
cat(paste0('cluster',0:10,':',
           unlist(apply(marker_cosg$names,2,function(x){
             paste(head(x),collapse=',')
           })),'\n'))

##可视化文献整理marker基因集----
astrocytes = c("AQP4", "ADGRV1", "GPC5", "RYR3") 
endothelial = c("CLDN5", "ABCB1", "EBF1") 
excitatory = c("CAMK2A", "CBLN2", "LDB2") 
inhibitory = c("GAD1", "LHFPL3", "PCDH15") 
microglia = c("C3", "LRMDA", "DOCK8") 
oligodendrocytes = c("MBP", "PLP1", "ST18") 
OPC='Tnr,Igsf21,Neu4,Gpr17'
Ependymal='Cfap126,Fam183b,Tmem212,pifo,Tekt1,Dnah12'
pericyte=c(  'DCN', 'LUM',  'GSN' ,'FGF7','MME', 'ACTA2','RGS5')
Neurons= c("RBFOX1", "RBFOX3", "SYT1")

gene_list = list(
  Astro = astrocytes,
  Endo = endothelial,
  Excit = excitatory,
  Inhib = inhibitory,
  Mic = microglia,
  Oligo = oligodendrocytes,
  OPC= str_to_upper(trimws(strsplit(OPC,',')[[1]])),
  Ependymal= str_to_upper(trimws(strsplit(Ependymal,',')[[1]])) ,
  peri = pericyte ,
  Neur = Neurons
)

gene_list = lapply(gene_list,function(x){
  unique( c(str_to_title(x),str_to_upper(x)))
} )

gene_list

p1=DotPlot(sce.all.int, assay = "RNA", features = gene_list, 
           group.by = 'RNA_snn_res.0.1'
) + theme(axis.text.x = element_text(angle = 45, 
                                     vjust = 0.5, hjust=0.5));p1

ggsave('makers_brain_RNA_snn_res.0.1.pdf',width = 9)

table(sce.all.int$RNA_snn_res.0.1)

##细胞亚群手动注释----
if(T){
  sce.all.int
  celltype=data.frame(ClusterID=0:10 ,
                      celltype= 0:10) 
  #定义细胞亚群        
  celltype[celltype$ClusterID %in% c( 2 ),2]='astrocytes'
  celltype[celltype$ClusterID %in% c(4),2]='endothelial' 
  celltype[celltype$ClusterID %in% c( 3),2]='microglia'  
  celltype[celltype$ClusterID %in% c( 0 ),2]='oligodendrocytes'
  celltype[celltype$ClusterID %in% c( 7 ),2]='OPC'
  celltype[celltype$ClusterID %in% c( 1,5,6,8,10 ),2]='Neurons' 
  celltype[celltype$ClusterID %in% c( 9 ),2]='Ependymal'  
  
  head(celltype)
  celltype
  table(celltype$celltype)
  sce.all.int@meta.data$celltype = "NA"
  
  for(i in 1:nrow(celltype)){
    sce.all.int@meta.data[which(sce.all.int@meta.data$RNA_snn_res.0.1 == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
  Idents(sce.all.int)=sce.all.int$celltype
  
  sel.clust = "celltype"
  sce.all.int <- SetIdent(sce.all.int, value = sel.clust)
  table(sce.all.int@active.ident) 
  
  dir.create('check-by-celltype')
  setwd('check-by-celltype')
  source('../scRNA_scripts/check-all-markers.R')
  setwd('../') 
  getwd()
}

library(tidydr)

DimPlot(sce.all.int, reduction = "umap",raster = F,
        label = T,repel = T)  +
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())

phe=sce.all.int@meta.data
save(phe,file = 'phe.Rdata')

##singleR自动注释----
library(celldex)
library(SingleR)

#hpca.se <- HumanPrimaryCellAtlasData()
# save(hpca.se,file = 'hpca.RData')
#bpe.se <- BlueprintEncodeData()
#save(bpe.se,file = 'bpe.RData')

load('hpca.RData')
load('bpe.RData')
unique(hpca.se$label.main)
unique(hpca.se$label.fine)
unique(bpe.se$label.main)
unique(bpe.se$label.fine)

sce = sce.all.int
str(sce)
anno <- SingleR(sce@assays$RNA$data,
                ref = list(BP=bpe.se,HPCA=hpca.se),
                labels = list(bpe.se$label.fine,hpca.se$label.main),
                clusters = sce@meta.data$seurat_clusters
)

plotScoreHeatmap(anno,clusters = anno@rownames,show_colnames = T)
table(anno$labels)

celltype = data.frame(ClusterID=rownames(anno), 
                      celltype=anno$labels, 
                      stringsAsFactors = F) 

sce@meta.data$singleR = celltype[match(sce@meta.data$seurat_clusters,celltype$ClusterID),'celltype']
table(sce$singleR)

DimPlot(sce, reduction = "umap",pt.size = 0.8,
                        group.by = "singleR",label = T)  +
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())


