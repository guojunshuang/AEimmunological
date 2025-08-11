
library(rhdf5)
library(Matrix)
library(Seurat)
setwd("~/singlecell/GSE281176_RAW")
naive_files <- c("GSM8612249.h5", "GSM8612250.h5", "GSM8612251.h5", "GSM8612252.h5")
eae_files <- c("GSM8612256.h5", "GSM8612257.h5", "GSM8612258.h5", "GSM8612259.h5")
h5ls(naive_files[1])
read_h5_file <- function(file_path, group_name) {
  h5_data <- rhdf5::h5read(file_path, name = "/matrix")
  features <- tryCatch({
    h5read(file_path, name = "/matrix/features/name")
  }, error = function(e) {
    tryCatch({
      h5read(file_path, name = "/matrix/gene_names")
    }, error = function(e) {
      paste0("gene_", seq_len(h5_data$shape[1]))
    })
  })
  barcodes <- h5read(file_path, name = "/matrix/barcodes")
  sparse_matrix <- Matrix::sparseMatrix(
    i = h5_data$indices + 1,
    j = rep(seq_along(h5_data$indptr[-1]), diff(h5_data$indptr)),
    x = h5_data$data,
    dims = h5_data$shape
  )
  rownames(sparse_matrix) <- features
  colnames(sparse_matrix) <- paste0(group_name, "_", barcodes)
  return(sparse_matrix)
}
read_and_merge <- function(file_list, group_name) {
  matrices <- list()
  for (file in file_list) {
    tryCatch({
      mat <- read_h5_file(file, group_name)
      matrices[[file]] <- mat
    }, error = function(e) {
      message(paste("Error processing", file, ":", e$message))
    })
  }
  do.call(cbind, matrices)
}
naive_matrix <- read_and_merge(naive_files, "naive")
eae_matrix <- read_and_merge(eae_files, "eae")
metadata <- data.frame(
  cell_id = colnames(combined_matrix),
  group = rep(c("naive", "eae"), 
              times = c(ncol(naive_matrix), ncol(eae_matrix))),
  row.names = colnames(combined_matrix)
)
sc_data <- CreateSeuratObject(
  counts = combined_matrix,
  meta.data = metadata,
  project = "EAE_Study"
)
saveRDS(sc_data, "GSE281176_seurat_object.rds")
seurat_obj <- readRDS("GSE281176_seurat_object.rds")
seurat_obj <- sc_data
seurat_obj[["species"]] <- "Mus musculus"
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")
seurat_obj <- subset(seurat_obj, 
                     subset = nFeature_RNA > 200 & 
                       nFeature_RNA < 6000 & 
                       percent.mt < 20)

"Npm1" %in% seurat_obj@assays[["RNA"]]@counts@Dimnames[[1]]
seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj)
ElbowPlot(seurat_obj)
seurat_obj <- RunUMAP(seurat_obj, dims = 1:30)
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:30)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.1)
"Npm1" %in% seurat_obj@assays[["RNA"]]@counts@Dimnames[[1]]
saveRDS(seurat_obj, "GSE281176_seurat_processed.rds")
p1 <- DimPlot(seurat_obj, reduction = "umap", group.by = "group")
p2 <- DimPlot(seurat_obj, reduction = "umap", label = TRUE)
if (!exists("seurat_obj")) {
  seurat_obj <- readRDS("GSE281176_seurat_processed.rds")
}
eae_subset <- subset(seurat_obj, subset = group == "eae")
if ("Npm1" %in% rownames(eae_subset)) {
  npm1_expression <- GetAssayData(eae_subset, slot = "data")["Npm1", ]
  threshold <- median(npm1_expression)
  eae_subset$npm1_group <- ifelse(npm1_expression > threshold, 
                                  "Npm1_high", 
                                  "Npm1_low")
  table(eae_subset$npm1_group)
  p <- FeaturePlot(eae_subset, features = "Npm1", split.by = "npm1_group", 
                   reduction = "umap", pt.size = 0.5) +
    plot_annotation(title = "Npm1 expression in EAE cells")
  print(p)
  saveRDS(eae_subset, "EAE_Npm1_grouped.rds")
  markers <- FindMarkers(eae_subset,
                         ident.1 = "Npm1_high",
                         ident.2 = "Npm1_low",
                         group.by = "npm1_group")
  head(markers)
  
} else {
  warning("Npm1 gene not found in the EAE subset!")
  possible_names <- grep("Npm1|npm1|NPM1", rownames(eae_subset), value = TRUE)
  if (length(possible_names) > 0) {
    message("Found possible alternative names: ", paste(possible_names, collapse = ", "))
  }
}

seurat_obj <- readRDS("EAE_Npm1_grouped.rds")
sce.all.int <- seurat_obj
levels(sce.all.int) 
neuron_markers <- c("Snap25", "Tubb3", "Elavl3", "Syp", "Slc17a6", "Gad1")
FeaturePlot(seurat_obj, features = neuron_markers, reduction = "umap")
DotPlot(seurat_obj,features = neuron_markers)
VlnPlot(seurat_obj, features = neuron_markers,stack = T)
ependymal_markers <- c("Foxj1", "Dnah5", "Cd24a", "Spag6")
VlnPlot(seurat_obj, features = ependymal_markers,stack = T)
astro_markers <- c("Gfap", "Aqp4", "Aldh1l1", "Slc1a3")
VlnPlot(seurat_obj, features = astro_markers,stack = T)
oligo_markers <- c("Mbp", "Plp1", "Mag", "Pdgfra", "Sox10")
VlnPlot(seurat_obj, features = oligo_markers,stack = T)
opc_markers <- c("Pdgfra", "Cspg4", "Sox10", "Olig2")
VlnPlot(seurat_obj, features = opc_markers,stack = T)
microglia_markers <- c("Tmem119", "P2ry12", "Cx3cr1", "Hexb")
VlnPlot(seurat_obj, features = microglia_markers,stack = T)
Tcells_markers <- c("Cd3g", "Gzma", "Nkg7", "Klre1")
VlnPlot(seurat_obj, features = Tcells_markers,stack = T)
levels(sce.all.int) 
new.cluster.ids <- c("Neuron", "Neuron", "Neuron","Neuron", "Oligo","Oligo", 
                     "Neuron", "Neuron", "Astrocytes","Neuron","Microglia",
                     "Astrocytes","Neuron", "OPCs","Neuron","Neuron",
                     "Tcells","Ependymal", "Neuron","Neuron")
names(new.cluster.ids) <- levels(sce.all.int)
sce.all.int <- RenameIdents(sce.all.int, new.cluster.ids)
sce.all.int$celltype <- Idents(sce.all.int)  
class(sce.all.int)
DimPlot(sce.all.int)
DimPlot(sce.all.int, reduction = "umap")
DimPlot(sce.all.int, reduction = "umap", split.by = "npm1_group", group.by = "celltype")
saveRDS(sce.all.int, "GSE281176_EAE_cluster.rds")
sce_TC <- sce.all.int
clus_freq <-data.frame(clus=Idents(sce_TC),sname=sce_TC$orig.ident,
                       group=sce_TC$npm1_group)
head(clus_freq)
table(clus_freq$clus)
df <- as.data.frame(xtabs(~clus+sname+group,data=clus_freq))
colnames(df)
head(df)
table(sce_TC$orig.ident)

df$group<-factor(df$group,levels = c("Npm1_low","Npm1_high"))
cplt<-c("#E97171","#FBD46D","#4F8A8B","#AD9D9D",
        "#005086","#318FB5","#F7D6BF","#B0CAC7",
        "skyblue","goldenrod","#FA8072","#ca7497")
f1c <- ggplot(df, aes(fill=clus, y=Freq, x=group)) + 
  geom_bar(position="fill", stat="identity")+
  scale_fill_manual(values = cplt[1:10])+xlab("Samples")+ylab("Percentage")+
  theme_classic()+theme(axis.text=element_text(size=10,color = "black"))+coord_flip()
f1c

df$group<-factor(df$group,levels = c("Npm1_low","Npm1_high"))
cplt1 <-c("#E97171","#FBD46D","#4F8A8B","#AD9D9D",
          "#005086","#318FB5","#F7D6BF","#B0CAC7",
          "skyblue","goldenrod","#FA8072","#ca7497")
f11 <- ggplot(df, aes(fill=clus, y=group, x=Freq)) + 
  geom_bar(position="fill", stat="identity")+
  scale_fill_manual(values = cplt1[1:11])+xlab("Percentage")+ylab("Samples")+
  theme_classic()+theme(axis.text=element_text(size=10,color = "black"))+
  coord_flip()+RotatedAxis()
f11

colnames(df)[colnames(df) == "group"] <- "Samples"
cplt1 <- c("#7DC69B","#F2A1A7","#9BD7F3","#FBDDDD")
p2 <- ggplot(df,aes(x=clus,weight=Freq,fill=Samples))+  
  geom_bar(position="fill",width = 0.7,size = 0.5,colour = '#222222')+  
  scale_fill_manual(values = cplt1) +   theme(panel.grid = element_blank(),        
                                              panel.background = element_rect(fill = "transparent",colour = NA), 
                                              axis.line.x = element_line(colour = "black") , 
                                              axis.line.y = element_line(colour = "black") , 
                                              plot.title = element_text(lineheight=.8, face="bold", hjust=0.5, size =16))+
  xlab("Cell type")+ylab("Percentage")+RotatedAxis()
p2

cplt1 <- c("#7DC69B","#F2A1A7","#9BD7F3","#FBDDDD")
p3 <- ggplot(df,aes(x=clus,weight=Freq,fill=Samples))+  
  geom_bar(position="identity",width = 0.7,size = 0.5,colour = '#222222')+  
  scale_fill_manual(values = cplt1) +   theme(panel.grid = element_blank(),        
                                              panel.background = element_rect(fill = "transparent",colour = NA), 
                                              axis.line.x = element_line(colour = "black") , 
                                              axis.line.y = element_line(colour = "black") , 
                                              plot.title = element_text(lineheight=.8, face="bold", hjust=0.5, size =16))+
  xlab("Cell type")+ylab("Cell number")+RotatedAxis()
p3
colnames(df)[colnames(df) == "clus"] <- "Cluster"

cplt1 <-c("#E97171","#FBD46D","#4F8A8B","#AD9D9D",
          "#005086","#318FB5","#F7D6BF","#B0CAC7",
          "skyblue","goldenrod","#FA8072","#ca7497")
p4 <- ggplot(df,aes(x=Samples,weight=Freq,fill=Cluster))+  
  geom_bar(position="identity",width = 0.7,size = 0.5,colour = '#222222')+  
  scale_fill_manual(values = cplt1) +   
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = "transparent",colour = NA), 
        axis.line.x = element_line(colour = "black") , 
        axis.line.y = element_line(colour = "black") , 
        plot.title = element_text(lineheight=.8, face="bold", hjust=0.5, size =16))+
  xlab("Samples")+ylab("Cell number")+RotatedAxis()
p4


sce.all.int <- seurat_obj
setwd("~/singlecell")
library(data.table)
Gene <- data.table::fread("GeneList.txt")
gene1 <- Gene$Symbol
geneset=list(gene1) 
sce.all.int=AddModuleScore(sce.all.int,features = geneset,name = 'Add')
FeaturePlot(sce.all.int,features = 'Add1', label = T,reduction = 'umap')
VlnPlot(sce.all.int,features = 'Add1', pt.size = 0)
sce.all.int@meta.data$group_add <- ifelse(sce.all.int@meta.data$Add1> median(sce.all.int@meta.data$Add1),"score_UP","score_DOWN")
Idents(sce.all.int)=sce.all.int@meta.data$group_add
DimPlot(sce.all.int, reduction = 'umap', label = F, pt.size = 0.5) 
DimPlot(sce.all.int,split.by = 'npm1_group',label = F,label.box = T)
VlnPlot(sce.all.int,features = 'Npm1', pt.size = 0)

library(monocle)
sce.all.int@meta.data$celltype = unname(new.cluster.ids[sce.all.int@meta.data$seurat_clusters])
imm_all_EP <- subset(sce.all.int,celltype=="Microglia") 
data=as.matrix(imm_all_EP@assays$RNA@counts)
data <- as(data, 'sparseMatrix')
library(Biobase)
pdata <- new('AnnotatedDataFrame', data = imm_all_EP@meta.data)
fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fdata <- new('AnnotatedDataFrame', data = fData)
mndata <- newCellDataSet(data,
                         phenoData = pdata,
                         featureData = fdata,
                         expressionFamily = negbinomial.size())

mndata <- estimateSizeFactors(mndata)
mndata <- estimateDispersions(mndata, cores=4, relative_expr = TRUE)
disp_table <- dispersionTable(mndata)
disp.genes <- subset(disp_table, mean_expression >= 0.1 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
mndata <- setOrderingFilter(mndata, disp.genes)
plot_ordering_genes(mndata)
mndata <- reduceDimension(mndata, max_components = 2, method = 'DDRTree')
mndata <- orderCells(mndata)
plot_cell_trajectory(mndata, color_by = "Pseudotime")
plot_cell_trajectory(mndata, color_by = "celltype",
                     show_backbone=T,cell_size=0.8)+
  facet_wrap(~celltype,nrow=1)
gene1 <- c("Npm1") 
plot_genes_in_pseudotime(mndata[gene1,],
                         color_by = "Pseudotime",
                         ncol=3)
library(tidyverse)
library(CellChat)
library(ggplot2)
library(patchwork)
library(ggalluvial)
library(igraph)
library(dplyr)
library(SeuratData)
library(ggplot2)
library(svglite)
library(ggalluvial)
library(NMF)
library(ComplexHeatmap)
library(patchwork)
eae_Npm1_high <- subset(sce.all.int, subset = npm1_group == "Npm1_high")
eae_Npm1_low <- subset(sce.all.int, subset = npm1_group == "Npm1_low")
# eae_Npm1_high  eae_Npm1_low
meta.data1 <- eae_Npm1_high@meta.data
meta.data1$group <- meta.data1$celltype
meta.data1$celltype1 <- meta.data1$celltype
head(meta.data1)
meta <- as.data.frame(eae_Npm1_high@active.ident)
colnames(meta) <- "meta" 
unique(meta$meta)
head(meta)
cellchat1 <- createCellChat(object = eae_Npm1_high, 
                            meta =meta.data1, 
                            group.by = "celltype1")
levels(cellchat1@idents)
CellChatDB <- CellChatDB.mouse
showDatabaseCategory(CellChatDB)
str(CellChatDB$interaction)
CellChatDB.use <- subsetDB(CellChatDB,search = "Secreted Signaling")
cellchat1@DB <- CellChatDB.use
options(future.globals.maxSize = 10 * 1024^3) 
future::plan("multicore", workers = 10)
cellchat1 <- subsetData(cellchat1) 
cellchat1 <- identifyOverExpressedGenes(cellchat1)
cellchat1 <- identifyOverExpressedInteractions(cellchat1)
cellchat1 <- projectData(cellchat1, PPI.mouse) 
cellchat1 <- computeCommunProb(cellchat1, raw.use = TRUE)
cellchat1 <- filterCommunication(cellchat1, min.cells = 10)
cellchat1 <- computeCommunProbPathway(cellchat1)
cellchat1 <- aggregateNet(cellchat1)
groupSize <- as.numeric(table(cellchat1@idents))
class(cellchat1)
eae_Npm1_high <- cellchat1
class(eae_Npm1_high)
# eae_Npm1_high  eae_Npm1_low cellchat object
eae_Npm1_high <- updateCellChat(eae_Npm1_high) 
eae_Npm1_low <- updateCellChat(eae_Npm1_low)

levels(eae_Npm1_high@ident)
levels(eae_Npm1_low@active.ident)
identical(levels(eae_Npm1_high@active.ident),levels(eae_Npm1_low@active.ident))
object.list <- list(eae_Npm1_low = eae_Npm1_low, 
                    eae_Npm1_high = eae_Npm1_high) 
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
cellchat
p1<- compareInteractions(cellchat, show.legend = F, group = c(1,2))
p2<- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- computeNetPairwiseAssociation(cellchat)
netDiffs <- cellchat@net$prob  
dim(netDiffs)  
par(mfrow = c(1,2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")
p3<- netVisual_heatmap(cellchat)
p4<- netVisual_heatmap(cellchat, measure = "weight")
p5<- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE)
p6<- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE)
levels(cellchat@idents$joint) 
netVisual_bubble(cellchat, 
                 sources.use = c(1:7), 
                 targets.use = c(1:7), 
                 comparison= c(1, 2), 
                 angle.x = 90)