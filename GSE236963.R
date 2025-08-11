library(TOAST)
library(CARD)
library(MuSiC)
library(Seurat)
library(patchwork)
library(tidyverse)
scRNA <- readRDS("~/singlecell/GSE281176_RAW/GSE281176_EAE_cluster.rds")
scRNA
sc_count <- scRNA@assays$RNA@counts
scRNA$celltype=scRNA@active.ident

sc_meta <- scRNA@meta.data %>%   
  rownames_to_column("cellID") %>%  
  dplyr::select(cellID,orig.ident,celltype) %>%   
  mutate(CB = cellID) %>%   
  column_to_rownames("CB")
head(sc_meta)

load('~/singlecell/GSE236963/b2_1C_veh.rdata')
spe1 <- b2_1C_veh
spatial_count <-  spe1@assays$Spatial@counts
spatial_count[1:4,1:4]

spatial_loca <-spe1@images[["slice1_b2_1C_veh"]]@coordinates
spatial_location <- spatial_loca[,2:3]
colnames(spatial_location) <- c("x","y")
spatial_location[1:3,]

CARD_obj = createCARDObject(   
  sc_count = sc_count,   
  sc_meta = sc_meta,   
  spatial_count = spatial_count,   
  spatial_location = spatial_location,   
  ct.varname = "celltype",   
  ct.select = unique(sc_meta$celltype),
  sample.varname = "orig.ident")

CARD_obj = CARD_deconvolution(CARD_object = CARD_obj)

library(RColorBrewer)
colors<-c(brewer.pal(12, "Set3"),brewer.pal(n = 8, name = "Dark2"),"#FDB462",
          "#0000CD","#7B68EE","#4682B4","#808000","#7CFC00") 
p1<-CARD.visualize.pie(proportion = CARD_obj@Proportion_CARD,                         
                       spatial_location = CARD_obj@spatial_location,                          
                       colors = colors)
p1
p2<-SpatialPlot(spe1)
p2
SpatialDimPlot(spe1, label = TRUE, label.size = 3)

table(scRNA$celltype)

ct.visualize = c("Neuron","Oligodendrocytes","Astrocytes","Microglia","oligo","Tcells","Ependymal")

p3 <- CARD.visualize.prop(proportion = CARD_obj@Proportion_CARD,          
                          spatial_location = CARD_obj@spatial_location,   
                          ct.visualize = ct.visualize,                  
                          colors = c("lightblue","lightyellow","red"),   
                          NumCols = 7,pointSize = 0.2)

p4 <- CARD.visualize.gene(  
  spatial_expression = CARD_obj@spatial_countMat,  
  spatial_location = CARD_obj@spatial_location,  
  gene.visualize = c("Npm1"),  
  colors = NULL,  NumCols =3)
p4

p5 = CARD.visualize.prop.2CT(  
  proportion = CARD_obj@Proportion_CARD,  
  spatial_location = CARD_obj@spatial_location, 
  ct2.visualize = c("Neuron","Astrocytes"),  
  colors = list(c("lightblue","lightyellow","red"),
                c("lightblue","lightyellow","black")))       
p6 = CARD.visualize.prop.2CT(  
  proportion = CARD_obj@Proportion_CARD,  
  spatial_location = CARD_obj@spatial_location,  
  ct2.visualize = c("Neuron","Astrocytes"),  
  colors = list(c("lightblue","lightyellow","red"),
                c("lightblue","lightyellow","black")))     
p5+p6

p7 <- CARD.visualize.Cor(CARD_obj@Proportion_CARD,colors = NULL) 
p7       
